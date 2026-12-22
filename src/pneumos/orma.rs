//! Orma — contact-patch geometry, pressure and normal-load deformation.
//!
//! Obtains the footprint from the membrane or tensioned-ring geometry, optional structural
//! pressure redistribution and roll. Publishes the area [m²], dimensions [m], rib loads [N],
//! local pressure [Pa] and shell-flattening input to the brush.

mod casing;
mod footprint;
mod lateral_mesh;
use footprint::ContactGeometry;
pub use footprint::{ContactFootprint, ContactPassage, ContactRib};
use lateral_mesh::LateralMesh;
mod pressure;
mod profile;
pub(super) mod projection;
mod remap;
mod strategy;
mod tensioned_ring;

pub use self::pressure::LongitudinalPressure;
use self::profile::{AreaMap, Crown};
pub(super) use self::projection::belt_shear_compliance;
use self::projection::ShellProjection;
use self::strategy::{
    ConstructionReaction, FootprintChoice, FootprintStrategy, ProjectedPressure, ProjectionChoice,
    RingBoundary,
};
use self::tensioned_ring::{FootprintTolerance, NormalLaw, SectionPatch};
use super::{
    parameters::{DEFAULT_BELT_DENSITY, DEFAULT_BELT_THICKNESS, DEFAULT_FRONT_BELT_WIDTH},
    CornerSetup, NaturalConstruction, NaturalSection,
};
use crate::bus::{TyreData, CACHED_CONTACT_RIBS};
use fabrica::ModelType;
use prodeodiff::Scalar;
use std::sync::{Arc, Mutex};

const PRESSURE_SOFTENING_PA: f64 = 1.0; // [Pa] pressure regularization scale
const AREA_SOFTENING_M2: f64 = 1.0e-12; // [m²] rounding of the geometry at lift-off
const MAX_ROWS: usize = 128; // [-] legacy maximum rib count
const DEFAULT_ROWS: usize = 4; // [-] number of equal-width strips
/// Number of equal-width contact ribs, shared by the two Orma strategies.
/// Preserve the historical clamp and integer conversion of the setup value.
fn configured_rows(setup: &CornerSetup<'_>) -> usize {
    setup
        .get("nrows", DEFAULT_ROWS as f64)
        .clamp(1.0, MAX_ROWS as f64) as usize
}

const FRONT_CROWN: Crown = Crown {
    coefficients: [0.003, 0.004, 0.014],
};
const REAR_CROWN: Crown = Crown {
    coefficients: [0.001, 0.002, 0.014],
};

/// Membrane footprint from the even hexic tread crown.
#[derive(Debug, Clone)]
pub struct Orma {
    pub nrows: usize,                  // [-] number of contact ribs
    lateral_mesh: Option<LateralMesh>, // None preserves uniform spacing
    belt_width: f64,                   // [m] full tread width
    crown: Crown,
    area_map: AreaMap,
    footprint_strategy: FootprintStrategy,
    longitudinal_pressure: LongitudinalPressure,
    projection: Option<ProjectedPressure>,
    uniform_membrane_pressure: bool, // [-] independent choice of rib load distribution
    footprint_tolerance: FootprintTolerance,
    nominal_cache: NominalCache,
    belt_mass_per_area: f64,
    camber_sign: f64, // [-] sign of camber convention
}

// The unrolled footprint and its unit lateral roll influence depend only
// on the prescribed contact inputs. A cache hit still solves rolled contact.
#[derive(Debug, Default)]
struct NominalCache(Mutex<Option<NominalFootprint>>);

impl Clone for NominalCache {
    /// Clone the contact configuration and share immutable precomputed shell operators.
    fn clone(&self) -> Self {
        Self::default()
    }
}

#[derive(Debug, PartialEq)]
struct FootprintKey {
    inputs: [u64; 5],
    rows: usize,
    construction: bool,
}

#[derive(Debug)]
struct NominalFootprint {
    key: FootprintKey,
    geometry: ContactGeometry<f64>,
    ribs: Vec<ContactRib<f64>>,
    roll: f64,
}

impl Default for Orma {
    /// Initialize the default footprint settings without precomputed construction operators.
    fn default() -> Self {
        Self {
            nrows: DEFAULT_ROWS,
            lateral_mesh: None,
            belt_width: DEFAULT_FRONT_BELT_WIDTH,
            crown: FRONT_CROWN,
            area_map: AreaMap::new(FRONT_CROWN),
            footprint_strategy: FootprintStrategy::Geometric,
            longitudinal_pressure: LongitudinalPressure::default(),
            projection: None,
            uniform_membrane_pressure: false,
            footprint_tolerance: FootprintTolerance::default(),
            nominal_cache: NominalCache::default(),
            belt_mass_per_area: 1.2,
            camber_sign: 1.0,
        }
    }
}

impl Orma {
    /// Tread height drop [m] from centre to a point y [m] across the full tread.
    pub fn crown_drop<M: ModelType>(&self, y: M::Value) -> M::Value {
        Crown::drop(
            self.crown.coefficients.map(M::c),
            y / M::c(0.5 * self.belt_width),
        )
    }

    /// Read the footprint and pressure settings, resolve the strategy and initialize its
    /// construction-dependent operators.
    pub(crate) fn parametrise<M: ModelType>(
        &mut self,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        belt_width: f64, // [m] shared structural belt width
        natural: Option<&NaturalSection>,
        meridian: Option<&super::natural::ContactMeridian>,
    ) {
        self.nominal_cache = NominalCache::default();
        let default = FootprintTolerance::default();
        let load_relative = setup.get(
            "footprint_load_relative_tolerance",
            default.load_relative,
        );
        let edge_step_m = setup.get("footprint_edge_tolerance_m", default.edge_step_m); // [m] footprint edge regularisation length
        assert!(
            load_relative.is_finite() && load_relative > 0.0,
            "footprint_load_relative_tolerance must be finite and positive"
        );
        assert!(
            edge_step_m.is_finite() && edge_step_m > 0.0,
            "footprint_edge_tolerance_m must be finite and positive"
        );
        let shoulder_transition_m = setup.get("footprint_shoulder_transition_m", 0.0); // [m] shoulder transition width
        assert!(
            shoulder_transition_m.is_finite() && shoulder_transition_m >= 0.0,
            "footprint_shoulder_transition_m must be finite and nonnegative"
        );
        self.footprint_tolerance = FootprintTolerance {
            load_relative,
            edge_step_m,
            shoulder_transition_m,
        };
        self.nrows = configured_rows(setup);
        self.belt_width = belt_width;
        self.camber_sign = if setup.corner.is_left() { 1.0 } else { -1.0 };
        self.belt_mass_per_area = setup
            .get("belt_density", DEFAULT_BELT_DENSITY)
            .max(0.0)
            * setup
                .get("belt_thickness", DEFAULT_BELT_THICKNESS)
                .max(1.0e-9);
        let choice = FootprintChoice::from_setup(setup, natural.is_some(), self.nrows);
        self.uniform_membrane_pressure = setup.get("use_uniform_membrane_pressure", 0.0) >= 0.5;
        assert!(
            !self.uniform_membrane_pressure
                || (matches!(choice.geometry, strategy::GeometryChoice::ConstructionMembrane { .. })
                    && matches!(choice.projection, ProjectionChoice::Projected { coupled: false, .. })),
            "uniform membrane pressure requires a construction membrane footprint and uncoupled shell projection"
        );
        let refinement = setup.get("rib_shoulder_refinement", 0.0); // [-] degree of lateral shoulder refinement
        assert!(
            (0.0..=1.0).contains(&refinement),
            "rib_shoulder_refinement must be in [0, 1]"
        );
        assert!(
            refinement == 0.0
                || matches!(
                    choice.projection,
                    ProjectionChoice::Projected { .. }
                ),
            "rib_shoulder_refinement currently requires projected shell contact"
        );
        self.lateral_mesh = (refinement > 0.0).then(|| LateralMesh::new(self.nrows, refinement));
        self.longitudinal_pressure = LongitudinalPressure::from_setup(setup);
        self.crown = natural.map_or_else(
            || read_crown(setup),
            |section| Crown {
                coefficients: section.crown,
            },
        );
        self.footprint_strategy = choice
            .geometry
            .prepare(setup, natural, belt_width, self.crown);
        let flattening_enabled = [
            setup.get("shell_flattening_x", 0.0) >= 0.5,
            setup.get("shell_flattening_y", 0.0) >= 0.5,
        ];
        assert!(
            !flattening_enabled.iter().any(|x| *x)
                || !matches!(choice.projection, ProjectionChoice::Membrane),
            "shell_flattening requires projected shell pressure"
        );
        self.projection = match choice.projection {
            ProjectionChoice::Membrane => None,
            ProjectionChoice::Projected { coupled, roll } => {
                let section = natural.expect("projected shell pressure requires construction geometry");
                let computed;
                let meridian = match meridian {
                    Some(meridian) => meridian,
                    None => {
                        let tread = section.radius - section.inflated[0][0];
                        let construction = NaturalConstruction::from_setup(setup, tread);
                        computed = construction
                            .contact_meridian(section)
                            .expect("could not initialise the contact meridian");
                        &computed
                    }
                };
                let modes = projection::ProjectionResolution::from_setup(setup);
                let shell = Arc::new(
                    ShellProjection::new(
                        meridian,
                        section,
                        modes.pressure,
                        modes.roll,
                        setup.get("tabulate_shell_contact_kernel", 0.0) >= 0.5,
                        setup.get("compress_shell_pressure", 1.0) >= 0.5,
                        coupled.then(|| {
                            let tread = section.radius - section.inflated[0][0];
                            let construction = NaturalConstruction::from_setup(setup, tread);
                            projection::reduced::ReducedShell::new(
                                &construction,
                                section,
                                self.nrows,
                                self.lateral_mesh.clone(),
                            )
                            .expect("could not initialise coupled shell contact")
                        }),
                        flattening_enabled,
                        setup
                            .get("shell_flattening_modes", 32.0)
                            .clamp(1.0, 32.0) as usize,
                        setup
                            .get("shell_pressure_smoothing", 0.0)
                            .clamp(0.0, 1.0),
                    )
                    .expect("could not initialise projected shell pressure"),
                );
                Some(ProjectedPressure { shell, roll })
            }
        };
        self.area_map = AreaMap::new(self.crown);
        reset_contact::<M>(data, setup);
    }

    /// Pressure projection is independent of the footprint law except for
    /// the validated compatibility rules in the setup resolver.
    fn shell_projection(&self) -> Option<&ShellProjection> {
        self.projection.as_ref().map(|p| p.shell.as_ref())
    }

    /// Evaluate the normal-pressure-induced belt roll for the current footprint and bus state.
    fn shell_roll(&self) -> bool {
        self.projection.as_ref().is_some_and(|p| p.roll)
    }

    /// Calculate the selected footprint and publish contact geometry, optionally retaining the rib
    /// passage.
    pub(crate) fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepare_passage: bool,
    ) -> Option<ContactPassage<M::Value>> {
        self.evaluate_for::<M, false>(data, prepare_passage)
    }

    /// Evaluate the footprint for a specified scalar/model representation.
    fn evaluate_for<M: ModelType, const CONSTRUCTION: bool>(
        &self,
        data: &mut TyreData<M>,
        prepare_passage: bool,
    ) -> Option<ContactPassage<M::Value>> {
        let passage = self.evaluate_unrolled::<M, CONSTRUCTION>(data, prepare_passage);
        // Freeze the nominal chord for Tiber even if subsequent shear roll
        // changes contact_patch_length. Both public evaluation schedules
        // must use the same force/state stiffness.
        data.contact_patch_length_unrolled = data.contact_patch_length;
        passage
    }

    /// Solve the nominal footprint, before any carcass-force-induced roll.
    fn evaluate_unrolled<M: ModelType, const CONSTRUCTION: bool>(
        &self,
        data: &mut TyreData<M>,
        prepare_passage: bool,
    ) -> Option<ContactPassage<M::Value>> {
        data.contact_patch_shear_roll = M::c(0.0);
        data.contact_patch_shell_roll = M::c(0.0);
        // Cache only ordinary f64 calls. Tangent and nested scalars must
        // evaluate the footprint and roll influence with their live inputs.
        if prepare_passage
            && self.shell_roll()
            && M::DIRECTIONS == 0
            && std::any::type_name::<M::Value>() == "f64"
            && data.f_z > M::c(0.0)
        {
            if let Ok(mut cache) = self.nominal_cache.0.try_lock() {
                if let Some(section) = self.build_section::<M, CONSTRUCTION>(data) {
                    let key = FootprintKey {
                        inputs: [data.r, data.omega, data.inflation_pressure, data.camber, data.f_z]
                            .map(|x| x.to_f64().to_bits()),
                        rows: self.nrows,
                        construction: CONSTRUCTION,
                    };
                    if let Some(saved) = cache.as_ref().filter(|saved| saved.key == key) {
                        let c = M::c;
                        saved.geometry.map(c).publish::<M>(data);
                        let ribs = saved.ribs.iter().map(|&rib| rib.map(c)).collect();
                        if self.shell_projection().is_some() && self.nrows <= CACHED_CONTACT_RIBS {
                            data.projected_rib_loads = std::array::from_fn(|i| {
                                saved
                                    .ribs
                                    .get(i)
                                    .map_or(c(0.0), |rib| c(rib.normal_force))
                            });
                        }
                        let mut passage = ContactPassage::from_ribs(ribs, Self::pressure_curvature(&section));
                        passage.section = Some(section);
                        passage.nominal_roll = Some(c(saved.roll));
                        return Some(passage);
                    }
                    let mut passage = self.solve_section::<M>(data, section, true, false, None)?;
                    let roll = self.pressure_weighted_roll::<M>(&section, &passage, true);
                    passage.nominal_roll = Some(roll);
                    *cache = Some(NominalFootprint {
                        key,
                        geometry: ContactGeometry::from_bus::<M>(data).map(|x| x.to_f64()),
                        ribs: passage
                            .ribs
                            .iter()
                            .map(|&rib| rib.map(|x| x.to_f64()))
                            .collect(),
                        roll: roll.to_f64(),
                    });
                    return Some(passage);
                }
            }
        }
        // The roll model uses the membrane's rib loads. Project the
        // shell pressure once on the corrected geometry in the force stage.
        self.solve::<M, CONSTRUCTION>(
            data,
            prepare_passage,
            !prepare_passage || !self.shell_roll(),
        )
    }

    /// Compute the pressure-weighted shell roll contribution using the rib normal loads.
    fn pressure_weighted_roll<M: ModelType>(
        &self,
        section: &SectionPatch<M::Value>,
        passage: &ContactPassage<M::Value>,
        lateral: bool,
    ) -> M::Value {
        self.shell_projection().map_or_else(
            || M::c(0.0),
            |shell| {
                shell.pressure_weighted_roll::<M>(
                    section,
                    &passage.ribs,
                    lateral,
                    M::DIRECTIONS != 0 && super::primitive_base::<M>(),
                )
            },
        )
    }

    /// Solve the contact geometry and prepare the ribs for the selected strategy.
    fn solve<M: ModelType, const CONSTRUCTION: bool>(
        &self,
        data: &mut TyreData<M>,
        prepare_passage: bool,
        project_pressure: bool,
    ) -> Option<ContactPassage<M::Value>> {
        if let Some(ring) = self.build_section::<M, CONSTRUCTION>(data) {
            return self.solve_section::<M>(
                data,
                ring,
                prepare_passage,
                project_pressure,
                None,
            );
        }
        let footprint = self.footprint::<M>(data.f_z, data.inflation_pressure, data.r);
        ContactGeometry::new(
            M::c(0.0),
            footprint.length,
            footprint.width,
            footprint.area,
        )
        .publish::<M>(data);
        prepare_passage.then(|| ContactPassage::from_ribs(footprint.ribs(self.nrows, data.f_z), None))
    }

    /// Solve the current footprint section from wheel load, camber and inflated geometry.
    fn solve_section<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        ring: SectionPatch<M::Value>,
        prepare_passage: bool,
        project_pressure: bool,
        initial_depth: Option<f64>,
    ) -> Option<ContactPassage<M::Value>> {
        if project_pressure {
            if let Some(shell) = self
                .shell_projection()
                .and_then(|s| s.reduced.as_ref())
            {
                let result = shell.solve(
                    &ring,
                    data.f_z,
                    data.inflation_pressure,
                    M::DIRECTIONS != 0 && super::primitive_base::<M>(),
                );
                let area = result // [m²] contact area
                    .passage
                    .ribs
                    .iter()
                    .fold(M::c(0.0), |area, rib| area + rib.area());
                ContactGeometry::new(result.depth, result.length, result.width, area).publish::<M>(data);
                return prepare_passage.then_some(result.passage);
            }
        }
        let (depth, mut ribs, length, width) = ring.solve_footprint(data.f_z, self.nrows, initial_depth);
        if let Some(mesh) = &self.lateral_mesh {
            ribs = ring.refine_ribs(depth, data.f_z, ribs, mesh);
        }
        if self.uniform_membrane_pressure {
            Self::uniform_rib_loads(data.f_z, &mut ribs);
        }
        if let Some(shell) = self.shell_projection() {
            if !self.uniform_membrane_pressure
                && project_pressure
                && (prepare_passage || self.nrows <= CACHED_CONTACT_RIBS)
            {
                shell.distribute(
                    &ring,
                    depth,
                    data.f_z,
                    &mut ribs,
                    self.lateral_mesh.as_ref(),
                    M::DIRECTIONS != 0 && super::primitive_base::<M>(),
                );
            }
            if self.nrows <= CACHED_CONTACT_RIBS {
                data.projected_rib_loads = std::array::from_fn(|i| {
                    ribs.get(i)
                        .map_or(M::c(0.0), |rib| rib.normal_force)
                });
            }
        }
        let area = ribs
            .iter()
            .fold(M::c(0.0), |area, rib| area + rib.area()); // [m²] contact area
        ContactGeometry::new(depth, length, width, area).publish::<M>(data);
        prepare_passage.then(|| {
            let mut passage = ContactPassage::from_ribs(ribs, Self::pressure_curvature(&ring));
            if !project_pressure && self.shell_roll() {
                passage.section = Some(ring);
            }
            passage
        })
    }

    /// Membrane-only pressure on the existing footprint. Every rib has the
    /// same mean pressure p = Fz / sum(A_i) [Pa], and carries F_i = p*A_i [N].
    /// The longitudinal unit-mean exponent law is applied by the brush.
    /// This changes only load distribution, not footprint, casing, roll,
    /// shell flattening or the unloaded radius.
    fn uniform_rib_loads<V: Scalar>(force: V, ribs: &mut [ContactRib<V>]) {
        let area = ribs
            .iter()
            .fold(V::ZERO, |sum, rib| sum + rib.area()); // [m²] total footprint area integrated across ribs
        let mean = if area > V::ZERO && force > V::ZERO {
            // [Pa] mean contact pressure
            force / area // [Pa] uniform widthwise mean pressure
        } else {
            V::ZERO
        };
        for rib in ribs {
            rib.normal_force = mean * rib.area(); // [N] normal force assigned to the rib
        }
    }

    /// Local longitudinal contact pressure [Pa]. Its area integral is the rib load
    /// when `mean_pressure` is that load divided by the rib area.
    pub fn normal_pressure<M: ModelType>(
        &self,
        mean_pressure: M::Value, // [Pa] pressure averaged over the rib
        half_length: M::Value,   // [m] rib half-length a
        position: M::Value,      // [m] longitudinal coordinate x, positive towards the leading edge
    ) -> M::Value {
        if mean_pressure <= M::c(0.0) || half_length <= M::c(0.0) || position.abs() >= half_length {
            return M::c(0.0);
        }
        mean_pressure
            * self
                .longitudinal_pressure
                .shape_at(position / half_length)
    }

    /// Pressure at x = 0 [Pa] in each contact rib, before longitudinal panel averaging.
    pub fn midspan_pressure<M: ModelType>(
        &self,
        data: &TyreData<M>,
    ) -> Vec<(ContactRib<M::Value>, M::Value)> {
        ContactModel::midspan_pressure::<M>(self, data)
    }

    /// Return the current longitudinal pressure curvature contribution.
    fn pressure_curvature<V: Scalar>(patch: &SectionPatch<V>) -> Option<V> {
        match patch.law {
            NormalLaw::Tensioned { casing, .. } => {
                Some(V::from_f64(0.5) * casing * patch.camber_cos / patch.radius)
            }
            NormalLaw::Membrane { .. } | NormalLaw::LoadClosed { .. } | NormalLaw::CltBending { .. } => None,
        }
    }

    /// Panel-average pressure for the equivalent constant-width ring rib.
    pub(crate) fn passage_pressure<M: ModelType>(
        mean: M::Value,        // [Pa] mean contact pressure
        half_length: M::Value, // [m] contact half-chord
        midpoint: M::Value,
        step: M::Value,
        pressure_shape: f64,
        ring_curvature: Option<M::Value>,
    ) -> M::Value {
        match ring_curvature {
            Some(curvature) => {
                let a2 = half_length * half_length;
                let curvature = curvature.min(M::c(1.5) * mean / a2);
                mean + curvature * (a2 / M::c(3.0) - midpoint * midpoint - step * step / M::c(12.0))
            }
            None => M::c(pressure_shape) * mean,
        }
    }

    /// A = Fz/p, with a 1 Pa regularisation at zero inflation pressure.
    pub fn area<M: ModelType>(
        &self,
        normal_force: M::Value,       // [N] normal contact force
        inflation_pressure: M::Value, // [Pa] inflation pressure
    ) -> M::Value {
        normal_force.max(M::c(0.0)) / Self::membrane_pressure::<M>(inflation_pressure)
    }

    /// Average membrane contact stress [Pa], including the pressure floor.
    pub(crate) fn membrane_pressure<M: ModelType>(inflation_pressure: M::Value) -> M::Value {
        let pressure_softness = M::c(PRESSURE_SOFTENING_PA); // [Pa] pressure regularisation scale
        (inflation_pressure * inflation_pressure + pressure_softness * pressure_softness).sqrt()
    }

    /// Compute a footprint using x²/(2R) as the rolling-direction drop.
    pub fn footprint<M: ModelType>(
        &self,
        normal_force: M::Value,       // [N] normal contact force
        inflation_pressure: M::Value, // [Pa] inflation pressure
        radius: M::Value,             // [m] unloaded rolling radius R
    ) -> ContactFootprint<M::Value> {
        let area = self.area::<M>(normal_force, inflation_pressure); // [m²] membrane contact area
        let radius = radius.max(M::c(1.0e-6)); // [m] match the wheel radius lower bound
        let length_scale = (M::c(2.0 * self.crown.shoulder_drop()) * radius).sqrt(); // [m] sqrt(2*R*H)
        let area_scale = M::c(2.0 * self.belt_width) * length_scale; // [m²] area conversion scale in the footprint geometry
        let root = geometry_root_area(area) / area_scale.sqrt(); // [-] sqrt(S)
        let scale = (M::c(1.0) + root * root).sqrt(); // [-] sqrt(1+S)
                                                      // The lookup returns dimensionless width and a scaled square root of contact depth.
        let (width_fraction, depth_scale) = self.area_map.at::<M>(root / scale);
        let length = M::c(2.0) * length_scale * depth_scale * root * scale; // [m] centre chord
        let width = M::c(self.belt_width) * width_fraction; // [m] contact width
        self.footprint_from_dimensions::<M>(area, length, width, radius)
    }

    /// Reconstruct the passage for callers using the public stages separately.
    pub(crate) fn passage<M: ModelType>(&self, data: &TyreData<M>) -> ContactPassage<M::Value> {
        if let Some(ring) = self.section_patch::<M>(data) {
            return self.section_passage::<M>(data, ring);
        }
        ContactPassage::from_ribs(
            self.footprint_from_dimensions::<M>(
                data.contact_patch_area,
                data.contact_patch_length,
                data.contact_patch_width,
                data.r,
            )
            .ribs(self.nrows, data.f_z),
            None,
        )
    }

    /// Convert a solved section and its pressure law into a brush-facing passage.
    fn section_passage<M: ModelType>(
        &self,
        data: &TyreData<M>,
        ring: SectionPatch<M::Value>,
    ) -> ContactPassage<M::Value> {
        if let Some(shell) = self
            .shell_projection()
            .and_then(|s| s.reduced.as_ref())
        {
            return shell
                .solve(
                    &ring,
                    data.f_z,
                    data.inflation_pressure,
                    M::DIRECTIONS != 0 && super::primitive_base::<M>(),
                )
                .passage;
        }
        let depth = data.contact_patch_ring_depth; // [m] normal approach of the footprint
        let mut ribs = ring.ribs(depth, data.f_z, self.nrows);
        if let Some(mesh) = &self.lateral_mesh {
            ribs = ring.refine_ribs(depth, data.f_z, ribs, mesh);
        }
        if self.uniform_membrane_pressure {
            Self::uniform_rib_loads(data.f_z, &mut ribs);
        } else if let Some(shell) = self.shell_projection() {
            if self.nrows <= CACHED_CONTACT_RIBS {
                for (rib, &force) in ribs.iter_mut().zip(&data.projected_rib_loads) {
                    rib.normal_force = force;
                }
            } else {
                shell.distribute(
                    &ring,
                    depth,
                    data.f_z,
                    &mut ribs,
                    self.lateral_mesh.as_ref(),
                    M::DIRECTIONS != 0 && super::primitive_base::<M>(),
                );
            }
        }
        ContactPassage::from_ribs(ribs, Self::pressure_curvature(&ring))
    }

    /// Calculate the lateral normal-pressure centre [m] of the solved footprint.
    pub(crate) fn pressure_centre<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: &ContactPassage<M::Value>,
    ) {
        pressure_centre::<M>(data, passage, self.camber_sign);
    }

    /// Construct the contact geometry and load distribution of the solved section.
    fn section_patch<M: ModelType>(&self, data: &TyreData<M>) -> Option<SectionPatch<M::Value>> {
        self.build_section::<M, false>(data)
    }

    /// Build a cambered physical section from the selected normal reaction.
    /// Tension per unit width [N/m] combines pressure and centrifugal force.
    /// Construction geometry uses precomputed spin² tangents;
    /// for the CLT law, edge length = sqrt(D/T) [m].
    fn build_section<M: ModelType, const CONSTRUCTION: bool>(
        &self,
        data: &TyreData<M>,
    ) -> Option<SectionPatch<M::Value>> {
        let mut radius = data.r.max(M::c(1.0e-6)); // [m] physical radius
        let mut half_width = M::c(self.belt_width * 0.5); // [m] lateral half-width
        let mut crown = self.crown.coefficients.map(M::c);
        let mut project_road_area = false;
        let mut pressure_taper = 0.0;
        let law = match self.footprint_strategy {
            FootprintStrategy::NaturalRing(support) => {
                let speed = data.omega * radius;
                let tension = data.inflation_pressure.max(M::c(0.0)) * M::c(support.tension_per_pa_and_width)
                    + M::c(support.mass_per_area) * speed * speed;
                let tension = tension.max(M::c(1.0));
                let casing = M::c(support.casing);
                match support.boundary {
                    RingBoundary::FreeArc => NormalLaw::Tensioned { tension, casing },
                    RingBoundary::LoadClosed => NormalLaw::LoadClosed { tension, casing },
                }
            }
            FootprintStrategy::ConstructionMembrane { support, taper } => {
                let pressure = Self::membrane_pressure::<M>(data.inflation_pressure); // [Pa] inflation pressure
                if let Some(support) = support {
                    project_road_area = true;
                    let spin_squared = data.omega * data.omega; // [rad²/s²] squared angular speed
                    radius = radius + M::c(support.radius_rate) * spin_squared;
                    half_width = half_width + M::c(support.half_width_rate) * spin_squared;
                    for (value, rate) in crown.iter_mut().zip(support.crown_rate) {
                        *value = *value + M::c(rate) * spin_squared;
                    }
                    match support.reaction {
                        ConstructionReaction::Casing { stiffness, spin_rate } => NormalLaw::Membrane {
                            pressure,
                            casing: (M::c(stiffness) + M::c(spin_rate) * spin_squared).max(M::c(0.0)),
                        },
                        ConstructionReaction::CltBending {
                            rigidity,
                            tension_per_pa,
                            mass_per_area,
                        } => {
                            let speed = data.omega * radius;
                            let tension =
                                pressure * M::c(tension_per_pa) + M::c(mass_per_area) * speed * speed;
                            NormalLaw::CltBending {
                                pressure,
                                rigidity: M::c(rigidity),
                                edge_length: (M::c(rigidity) / tension).sqrt(),
                            }
                        }
                    }
                } else {
                    pressure_taper = taper;
                    NormalLaw::Membrane {
                        pressure,
                        casing: M::c(0.0),
                    }
                }
            }
            // Retain the pre-parametrisation default of the typed shell.
            _ if CONSTRUCTION => NormalLaw::Membrane {
                pressure: Self::membrane_pressure::<M>(data.inflation_pressure),
                casing: M::c(0.0),
            },
            FootprintStrategy::PrescribedRing { foundation, casing } => {
                let casing = casing.map_or(M::c(foundation), |support| {
                    M::c(support.wall) + M::c(support.air) * data.inflation_pressure.max(M::c(0.0))
                });
                let speed = data.omega * radius;
                let tension = data.inflation_pressure.max(M::c(0.0)) * radius
                    + M::c(self.belt_mass_per_area) * speed * speed;
                NormalLaw::Tensioned {
                    tension: tension.max(M::c(1.0)),
                    casing,
                }
            }
            FootprintStrategy::Geometric => return None,
        };
        let camber = (data.camber * M::c(self.camber_sign)) // [rad] wheel camber in the tyre frame
            .max(M::c(-1.0))
            .min(M::c(1.0));
        Some(SectionPatch {
            radius,
            half_width,
            crown,
            camber_sin: camber.sin(),
            camber_cos: camber.cos(),
            shear_roll: data.contact_patch_shear_roll,
            law,
            project_road_area,
            nested_scalar: !super::primitive_base::<M>(),
            tolerance: self.footprint_tolerance,
            pressure_taper,
        })
    }

    /// Pressure-work, flexural and circumferential support coefficients per
    /// tread width. The third term is for the §5.2 inextensible-ring benchmark.
    pub fn casing_support_coefficients(&self) -> Option<[f64; 3]> {
        match self.footprint_strategy {
            FootprintStrategy::PrescribedRing {
                casing: Some(support),
                ..
            } => Some([support.air, support.wall, support.shear]),
            _ => None,
        }
    }

    /// Sample the experimental ring or construction-based membrane footprint. Each entry is lateral tread
    /// coordinate [m], full contact length [m], and normal line load [N/m].
    pub fn tensioned_ring_outline<M: ModelType>(
        &self,
        data: &TyreData<M>,
        intervals: usize,
    ) -> Vec<(M::Value, M::Value, M::Value)> {
        if data.f_z <= M::c(0.0) {
            return Vec::new();
        }
        self.section_patch::<M>(data)
            .map_or_else(Vec::new, |ring| {
                if self
                    .shell_projection()
                    .is_some_and(|s| s.reduced.is_some())
                {
                    return self
                        .section_passage::<M>(data, ring)
                        .ribs
                        .into_iter()
                        .map(|rib| {
                            (
                                rib.center,
                                rib.length,
                                rib.normal_force / rib.width,
                            )
                        })
                        .collect();
                }
                let mut outline = ring.outline(
                    data.contact_patch_ring_depth,
                    data.f_z,
                    intervals.clamp(1, 1024),
                    self.nrows,
                );
                if self.shell_projection().is_some() {
                    let ribs = self.passage::<M>(data).ribs;
                    if let Some(first) = ribs.first() {
                        let left = first.center - M::c(0.5) * first.width;
                        for (y, chord, line_load) in &mut outline {
                            let i = if self.lateral_mesh.is_some() {
                                ribs.partition_point(|rib| rib.center + M::c(0.5) * rib.width < *y)
                            } else {
                                ((*y - left) / first.width).to_f64() as usize
                            };
                            *line_load = *chord
                                * ring.area_jacobian(*y)
                                * ribs[i.min(ribs.len() - 1)].mean_contact_pressure();
                        }
                    }
                }
                outline
            })
    }

    /// Construct the shared footprint from the solved contact dimensions.
    fn footprint_from_dimensions<M: ModelType>(
        &self,
        area: M::Value,   // [m²] membrane area
        length: M::Value, // [m] full centre chord
        width: M::Value,  // [m] full contact width
        radius: M::Value, // [m] unloaded rolling radius
    ) -> ContactFootprint<M::Value> {
        ContactFootprint {
            area,
            length,
            width,
            belt_half_width: M::c(0.5 * self.belt_width),
            radius,
            crown: self.crown.coefficients.map(M::c),
        }
    }
}

/// Below the microscopic cutoff, use area*v³*(4-3v), v=area/cutoff.
/// Factoring its root gives zero slope at lift-off and matches sqrt(area)
/// in value and slope at the cutoff.
fn geometry_root_area<V: Scalar>(area: V) -> V {
    let cutoff = V::from_f64(AREA_SOFTENING_M2); // [m²] area scale rounding contact onset
    if area < cutoff {
        let v = area / cutoff; // [-] fraction of lift-off cutoff
        cutoff.sqrt() * v * v * (V::from_f64(4.0) - V::from_f64(3.0) * v).sqrt()
    } else {
        area.sqrt()
    }
}

/// Read the unloaded crown polynomial coefficients from the corner setup.
fn read_crown(setup: &CornerSetup<'_>) -> Crown {
    let defaults = if setup.corner.is_front() {
        FRONT_CROWN
    } else {
        REAR_CROWN
    };
    let coefficients = ["tread_profile_c2", "tread_profile_c4", "tread_profile_c6"];
    Crown {
        coefficients: std::array::from_fn(|i| {
            let minimum = if i == 0 { 1e-6 } else { 0.0 };
            setup
                .get(coefficients[i], defaults.coefficients[i])
                .max(minimum)
        }),
    }
}

/// Reset the published contact outputs when the tyre is unloaded.
fn reset_contact<M: ModelType>(data: &mut TyreData<M>, setup: &CornerSetup<'_>) {
    data.inflation_pressure = M::c(
        setup
            .get("inflation_pressure", 200_000.0)
            .max(1.0),
    );
    data.projected_rib_loads = [M::c(0.0); CACHED_CONTACT_RIBS];
    data.contact_patch_shear_roll = M::c(0.0);
    data.contact_patch_shell_roll = M::c(0.0);
    data.contact_patch_pressure_centre = M::c(0.0);
    data.contact_patch_length_unrolled = M::c(0.0);
}

/// Calculate the lateral normal-pressure centre [m] of the solved footprint.
fn pressure_centre<M: ModelType>(
    data: &mut TyreData<M>,
    passage: &ContactPassage<M::Value>,
    camber_sign: f64, // [-] sign of camber convention
) {
    let zero = M::c(0.0);
    if data.f_z <= zero {
        data.contact_patch_pressure_centre = zero;
        return;
    }
    let centre = passage.ribs.iter().fold(zero, |sum, rib| {
        sum + rib.center * rib.normal_force
    }) / data.f_z;
    // Convert from tread coordinates to the road plane at hub height h.
    let camber = (M::c(camber_sign) * data.camber) // [rad] wheel camber in the tyre frame
        .max(M::c(-1.0))
        .min(M::c(1.0));
    let height = data.r_loaded.max(zero);
    data.contact_patch_pressure_centre = data.dy + (centre + height * camber.sin()) / camber.cos();
}

/// Return the midspan normal pressure [Pa] for each contact rib.
fn midspan_pressures<M: ModelType, C: ContactModel>(
    passage: ContactPassage<M::Value>,
    midspan_factor: f64,
) -> Vec<(ContactRib<M::Value>, M::Value)> {
    let zero = M::c(0.0);
    passage
        .ribs
        .iter()
        .copied()
        .enumerate()
        .map(|(i, rib)| {
            let pressure = passage
                .resolved_pressure(i, zero)
                .unwrap_or_else(|| {
                    // [Pa] inflation pressure
                    C::panel_pressure::<M>(
                        rib.mean_contact_pressure(),
                        M::c(0.5) * rib.length,
                        zero,
                        zero,
                        midspan_factor,
                        passage.pressure_curvature,
                    )
                });
            (rib, pressure)
        })
        .collect()
}

mod variants;
pub use variants::{ConstructionContact, ContactModel, CrownContact, OrmaCrown, OrmaModel, OrmaShell};

pub use self::Orma as ContactPatch;
