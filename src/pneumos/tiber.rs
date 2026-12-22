//! Tiber — carcass stiffness, force memory and spatial belt motion.
//!
//! Initialises structural parameters from a crown or natural construction, updates stiffness
//! and contact geometry using the current pressure/spin/load on the bus, and returns the belt
//! profile driving Stria. Translations are in m, yaw in rad, forces in N and moments in N m.
//! Tread adhesion and relaxation are separate from shell elasticity.

use super::{
    parameters::{
        DEFAULT_BELT_DENSITY, DEFAULT_BELT_THICKNESS, DEFAULT_FRONT_BELT_WIDTH,
        DEFAULT_REAR_BELT_WIDTH,
    },
    CornerSetup, NaturalConstruction, NaturalSection, STANDSTILL_SPEED,
};
use crate::bus::{Corner, TyreData};
use fabrica::ModelType;
use prodeodiff::Scalar;

mod dynamics;
mod fourier;
mod longitudinal;
mod passage;
mod variants;
pub use dynamics::RelaxationModel;
#[doc(hidden)]
pub use fourier::RingCompliance;
pub use fourier::{FourierBending, LaminateShear};
use fourier::{LiveShear, ShearCoefficients, WidthShear};
pub use longitudinal::LongitudinalBelt;
use longitudinal::LongitudinalCompliance;
pub(crate) use passage::BeltPassage;
pub use variants::{
    BeltProperties, CrownTiber, FlexuralRingStructure, ForceArms, LumpedStructure, StructureModel,
    TiberLumped, TiberModel, TiberRing,
};

/// Setup-less Tiber has 0.5 m lengths for standalone examples. Historical
/// JSON setups without explicit lengths use these [lateral, longitudinal, yaw]
/// fallbacks [m]. Keep the two behaviours deliberately distinct.
const LEGACY_SETUP_RELAXATION: [f64; 3] = [0.30, 0.25, 0.20];

/// Linear carcass elasticity and relaxation lengths.
#[derive(Debug, Clone)]
pub struct Tiber {
    /// Zero-pressure intercepts in `K(p) = k_0 + p * k_1`.
    pub k_lateral: f64, // [N/m] lateral k_0 (legacy setup key)
    /// Annular casing foundation; also the lumped stiffness for the legacy model.
    pub k_longitudinal: f64, // [N/m] longitudinal k_0 (legacy setup key)
    /// Pressure slopes in `K(p) = k_0 + p * k_1`.
    pub k_lateral_pressure_slope: f64, // [N/m/Pa] lateral k_1
    pub k_longitudinal_pressure_slope: f64, // [N/m/Pa] longitudinal k_1
    pub belt_thickness: f64, // [m] belt thickness
    pub belt_width: f64,     // [m] belt cross-section width
    pub belt_e: f64,         // [Pa] effective hoop modulus, legacy setup key belt_E
    pub belt_bending_rigidity_factor: f64, // [-] reduction of the full-width beam EI
    pub belt_density: f64,   // [kg/m^3] effective density of the belt material
    pub belt_axial_stiffness_factor: f64, // [-] calibration multiplier applied to belt EA
    pub belt_strain_factor: f64, // [-] calibration multiplier applied to Fx/EA
    pub use_longitudinal_belt_foundation: bool,
    pub ply_steer_angle: f64, // [rad] unloaded belt slope from ply steer
    pub conicity_camber_angle: f64, // [rad] equivalent conicity camber
    pub camber_radius_reduction: f64, // [-] eps_gamma_x, longitudinal spin-slip reduction
    pub camber_curvature_reduction: f64, // [-] eps_gamma_y, lateral spin-slip reduction
    pub camber_lateral_roll_factor: f64, // [-] lateral rolling offset per sin(camber) and half-width
    pub lateral_force_arm_reduction: f64, // [-] reduction of lateral-deflection moment arm
    pub longitudinal_force_yaw_arm_reduction: f64, // [-] reduction of longitudinal-force yaw arm
    pub lateral_offset: f64,             // [m] fixed longitudinal-force moment arm
    /// Select prescribed or full-adhesion-stiffness-derived translational rates.
    pub relaxation_model: RelaxationModel,
    /// Lower bound on the rolling relaxation length [m] near contact loss.
    pub relaxation_minimum_length: f64, // [m] minimum rolling relaxation distance
    /// Prescribed relaxation lengths [m], also used by the low-speed blend.
    pub relaxation_length_lateral: f64, // [m] lateral relaxation length
    pub relaxation_length_longitudinal: f64, // [m] longitudinal relaxation length
    pub relaxation_length_torsional: f64,    // [m] torsional relaxation length
    /// Scale on the effective lateral state stiffness.
    pub lateral_stiffness_scale: f64, // [-] lateral stiffness multiplier
    /// Scale on the belt yaw stiffness and inverse yaw compliance.
    pub torsional_stiffness_scale: f64, // [-] yaw stiffness multiplier
    /// Scale on the spatial belt response to lateral force.
    pub bending_compliance_scale: f64, // [-] belt bending compliance multiplier
    /// Ratio of hoop force to gauge pressure from the initialised shell [m²].
    pub natural_tension_per_pa: Option<f64>, // [N/Pa] circumferential belt tension per inflation pressure
    /// Condensed laminate response cached during construction initialisation.
    pub laminate_shear: Option<std::sync::Arc<LaminateShear>>,
    /// Smooth lower speed scale for finite relaxation at standstill, in m/s.
    pub standstill_speed: f64, // [m/s] minimum speed scale
}

impl Default for Tiber {
    /// Initialize the prescribed carcass and belt parameters with their reference defaults.
    fn default() -> Self {
        Self {
            k_lateral: 5.0e4,                       // [N/m] dFy/dy
            k_longitudinal: 1.0e5,                  // [N/m] dFx/dx
            k_lateral_pressure_slope: 0.0,          // [N/m/Pa] default lateral pressure slope
            k_longitudinal_pressure_slope: 0.0,     // [N/m/Pa] default longitudinal pressure slope
            belt_thickness: DEFAULT_BELT_THICKNESS, // [m] illustrative belt thickness
            belt_width: DEFAULT_FRONT_BELT_WIDTH,   // [m] default front belt width
            belt_e: 2.0e8,                          // [Pa] illustrative belt modulus
            belt_bending_rigidity_factor: 1.0,      // [-] full-width section by default
            belt_density: DEFAULT_BELT_DENSITY,     // [kg/m^3] illustrative effective belt density
            belt_axial_stiffness_factor: 5.0,       // [-] existing axial stiffness calibration
            belt_strain_factor: 0.5,                // [-] existing strain calibration
            use_longitudinal_belt_foundation: false,
            ply_steer_angle: 0.0,                      // [rad] ply steer
            conicity_camber_angle: 0.0,                // [rad] conicity
            camber_radius_reduction: 0.5,              // [-] TreadSim epsdrgam
            camber_curvature_reduction: 0.5,           // [-] TreadSim epsgamma
            camber_lateral_roll_factor: 4.0,           // [-] TreadSim epsyrgamma
            lateral_force_arm_reduction: 0.0,          // [-] TreadSim epsyFy
            longitudinal_force_yaw_arm_reduction: 0.0, // [-] TreadSim epsyprime
            lateral_offset: 0.0,                       // [m] TreadSim y0
            relaxation_model: RelaxationModel::Prescribed,
            relaxation_minimum_length: dynamics::DEFAULT_MINIMUM_LENGTH,
            relaxation_length_lateral: 0.50, // [m] lateral relaxation length
            relaxation_length_longitudinal: 0.50, // [m] longitudinal relaxation length
            relaxation_length_torsional: 0.50, // [m] torsional relaxation length
            lateral_stiffness_scale: 1.0,
            torsional_stiffness_scale: 1.0,
            bending_compliance_scale: 1.0,
            natural_tension_per_pa: None,
            laminate_shear: None,
            standstill_speed: STANDSTILL_SPEED, // [m/s] minimum speed scale
        }
    }
}

/// Current carcass and patch inputs for the TreadSim belt geometry.
#[derive(Debug, Clone, Copy)]
pub struct BeltInput<V> {
    pub lateral_deflection: V,   // [m] lateral carcass deflection
    pub lateral_stiffness: V,    // [N/m] runtime carcass centre stiffness
    pub belt_tension: V,         // [N] total circumferential tensile force
    pub torsional_deflection: V, // [rad] carcass yaw deflection
    pub lateral_force: V,        // [N] current lateral carcass force
    pub longitudinal_force: V,   // [N] current longitudinal carcass force
    pub camber: V,               // [rad] camber in the common tyre frame
    pub radius: V,               // [m] rolling radius
    pub half_length: V,          // [m] contact patch half-length
    pub half_width: V,           // [m] contact patch half-width
}

/// Shared belt geometry at the contact patch in the tyre coordinate frame.
#[derive(Debug, Clone, Copy)]
pub struct BeltProfile<V> {
    pub center: V,                     // [m] belt lateral position at x=0
    pub slope: V,                      // [rad] belt yaw slope at x=0
    pub curvature: V,                  // [1/m] lateral belt curvature
    pub load_curvature: V,             // [1/m] positive Fy/cbend contribution before subtraction
    pub bending: FourierBending<V>,    // Periodic point-load shape relative to the centre
    pub effective_center: V,           // [m] effective arm for longitudinal shear
    pub camber_longitudinal_factor: V, // [-] (1-epsdrgam)*sin(effective camber)
    pub longitudinal_strain: V,        // [-] legacy uniform belt strain
    pub longitudinal_belt: Option<LongitudinalBelt<V>>,
}

impl<V: Scalar> BeltProfile<V> {
    /// Lateral belt position at a patch coordinate.
    pub fn position(&self, x: V) -> V {
        // [m] Patch coordinate positive towards the leading edge
        self.center
            + self.slope * x
            + V::from_f64(0.5) * self.curvature * x * x
            + self.bending_offset(x)
    }

    /// Effective lateral force arm at a patch coordinate.
    pub fn effective_position(&self, x: V) -> V {
        // [m] Patch coordinate relative to centre
        self.effective_center
            + self.slope * x
            + V::from_f64(0.5) * self.curvature * x * x
            + self.bending_offset(x)
    }

    /// Dimensionless dy_b/dx in the small-angle convention.
    pub fn slope_at(&self, x: V) -> V {
        self.slope + self.curvature * x + self.bending.slope(x)
    }

    /// Additional fore-aft and lateral displacement due to width warp [m].
    pub fn warp_displacement(&self, x: V, y: V) -> [V; 2] {
        self.bending.warp_displacement(x, y)
    }

    /// Return the additional width-dependent lateral displacement [m], slope [-] and longitudinal
    /// strain [-].
    pub(super) fn width_at(&self, x: V, y: V) -> [V; 3] {
        self.bending.width_at(x, y)
    }

    /// Crown rotation gradient for shoulder-wise circumferential motion.
    pub(super) fn rotation_gradient_at(&self, x: V) -> V {
        self.bending.rotation_gradient_at(x)
    }

    /// Elastic displacement of a crown material point in the small-angle
    /// contact coordinates. dx fixes the mean longitudinal state, with the
    /// additional axial extension measured from x=0.
    pub fn in_plane_displacement(&self, x: V, y: V, dx: V, direction: V) -> [V; 2] {
        let [warp_x, warp_y] = self.warp_displacement(x, y);
        let extension = self
            .longitudinal_belt
            .as_ref()
            .map_or(-x * self.longitudinal_strain, |belt| {
                belt.offset(x, direction)
            });
        [
            dx + extension - y * self.bending.rotation_at(x) + warp_x,
            self.position(x) + warp_y,
        ]
    }

    /// Convective longitudinal strain at x for the current rolling direction (±1).
    pub fn longitudinal_strain_at(&self, x: V, direction: V) -> V {
        match &self.longitudinal_belt {
            Some(belt) => belt.strain(x, direction),
            None => self.longitudinal_strain,
        }
    }

    /// Ring displacement relative to its centre; the centre is the carcass state.
    fn bending_offset(&self, x: V) -> V {
        self.bending.offset(x)
    }
}

impl Tiber {
    /// Effective axial rigidity `factor * E * thickness * width` [N].
    pub fn belt_axial_rigidity(&self) -> f64 {
        self.belt_axial_stiffness_factor * self.belt_e * self.belt_thickness * self.belt_width
    }

    /// Centroidal lateral second moment of a rectangular belt section [m^4].
    pub fn belt_second_moment(&self) -> f64 {
        self.belt_thickness * self.belt_width.powi(3) / 12.0
    }

    /// Effective in-plane bending rigidity of the Fourier ring [N m²].
    pub fn belt_bending_rigidity(&self) -> f64 {
        self.belt_bending_rigidity_factor * self.belt_e * self.belt_second_moment()
    }

    /// Read carcass stiffness, belt geometry/material, spin-slip factors and relaxation parameters.
    pub(crate) fn parametrise<M: ModelType>(
        &mut self,
        d: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
    ) {
        passage::initialise();
        let defaults = Self::default();
        self.natural_tension_per_pa = None;
        self.laminate_shear = None;
        self.belt_bending_rigidity_factor = 1.0;
        self.lateral_stiffness_scale = setup.modifier("k_lat");
        self.torsional_stiffness_scale = setup.modifier("k_tors");
        self.bending_compliance_scale = 1.0 / setup.modifier("k_bend");
        self.k_lateral = setup.get("k_lateral", defaults.k_lateral).max(1.0e-9); // [N/m] lateral stiffness
        self.k_longitudinal = setup
            .get("k_longitudinal", defaults.k_longitudinal)
            .max(1.0e-9); // [N/m] longitudinal stiffness
        self.k_lateral_pressure_slope = setup.get(
            "k_lateral_pressure_slope",
            defaults.k_lateral_pressure_slope,
        ); // [N/m/Pa] lateral k_1
        self.k_longitudinal_pressure_slope = setup.get(
            "k_longitudinal_pressure_slope",
            defaults.k_longitudinal_pressure_slope,
        ); // [N/m/Pa] longitudinal k_1
        self.belt_thickness = setup
            .get("belt_thickness", defaults.belt_thickness)
            .max(1.0e-9); // [m] belt thickness
        let default_width = if setup.corner.is_front() {
            DEFAULT_FRONT_BELT_WIDTH
        } else {
            DEFAULT_REAR_BELT_WIDTH
        }; // [m] axle width
        self.belt_width = setup.get("belt_width", default_width).max(1.0e-9); // [m] belt width
        self.belt_e = setup.get("belt_E", defaults.belt_e).max(1.0e-9); // [Pa] belt modulus
        self.belt_density = setup.get("belt_density", defaults.belt_density).max(0.0); // [kg/m^3] effective belt density
        self.belt_axial_stiffness_factor = setup
            .get(
                "belt_axial_stiffness_factor",
                defaults.belt_axial_stiffness_factor,
            )
            .max(1.0e-9); // [-] axial rigidity calibration
        self.belt_strain_factor = setup
            .get("belt_strain_factor", defaults.belt_strain_factor)
            .max(0.0); // [-] strain calibration
        self.use_longitudinal_belt_foundation = setup.get(
            "use_longitudinal_belt_foundation",
            f64::from(defaults.use_longitudinal_belt_foundation),
        ) >= 0.5;
        self.ply_steer_angle = setup.get("ply_steer_angle", defaults.ply_steer_angle); // [rad] ply steer
        self.conicity_camber_angle =
            setup.get("conicity_camber_angle", defaults.conicity_camber_angle); // [rad] conicity
        self.camber_radius_reduction = setup.get(
            "eps_gamma_x",
            setup.get("camber_radius_reduction", defaults.camber_radius_reduction),
        );
        self.camber_curvature_reduction = setup.get(
            "eps_gamma_y",
            setup.get(
                "camber_curvature_reduction",
                defaults.camber_curvature_reduction,
            ),
        );
        self.camber_lateral_roll_factor = setup.get(
            "camber_lateral_roll_factor",
            defaults.camber_lateral_roll_factor,
        ); // [-] epsyrgamma
        self.lateral_force_arm_reduction = setup.get(
            "lateral_force_arm_reduction",
            defaults.lateral_force_arm_reduction,
        ); // [-] epsyFy
        self.longitudinal_force_yaw_arm_reduction = setup.get(
            "longitudinal_force_yaw_arm_reduction",
            defaults.longitudinal_force_yaw_arm_reduction,
        ); // [-] epsyprime
        self.lateral_offset = setup.get("lateral_offset", defaults.lateral_offset); // [m] y0
        self.relaxation_model = RelaxationModel::from_setup(setup);
        self.relaxation_minimum_length = setup.get_shared(
            "relaxation_minimum_length",
            defaults.relaxation_minimum_length,
        );
        assert!(
            self.relaxation_minimum_length.is_finite() && self.relaxation_minimum_length > 0.0,
            "relaxation_minimum_length must be positive and finite [m]"
        );
        self.relaxation_length_lateral = setup
            .get("relaxation_length_lateral", LEGACY_SETUP_RELAXATION[0])
            .max(1.0e-9); // [m] lateral relaxation
        self.relaxation_length_longitudinal = setup
            .get("relaxation_length_longitudinal", LEGACY_SETUP_RELAXATION[1])
            .max(1.0e-9); // [m] longitudinal relaxation
        self.relaxation_length_torsional = setup
            .get("relaxation_length_torsional", LEGACY_SETUP_RELAXATION[2])
            .max(1.0e-9); // [m] yaw relaxation
        self.standstill_speed = setup
            .get("standstill_speed", defaults.standstill_speed)
            .max(1.0e-9); // [m/s] speed regularisation
        d.relaxation_length_lateral = M::c(self.relaxation_length_lateral);
        d.relaxation_length_longitudinal = M::c(self.relaxation_length_longitudinal);
        d.relaxation_length_torsional = M::c(self.relaxation_length_torsional);
    }

    /// Replace prescribed belt and casing properties with those from the inflated natural section
    /// and optional shell modal response.
    pub(crate) fn use_natural_section(
        &mut self,
        section: &NaturalSection,
        construction: &NaturalConstruction,
        setup: &CornerSetup<'_>,
        meridian: Option<&super::natural::ContactMeridian>,
    ) {
        self.belt_width = section.belt_width;
        self.belt_thickness = 2.0 * construction.belt.thickness;
        self.belt_e = section.belt_ea / (self.belt_width * self.belt_thickness);
        let use_width = meridian.is_some() && setup.get("use_belt_width_warp", 0.0) >= 0.5;
        let bending_factor = setup.get("construction.belt.bending_rigidity_factor", 1.0);
        self.belt_bending_rigidity_factor = if use_width {
            setup.get(
                "construction.belt.warp_bending_rigidity_factor",
                bending_factor,
            )
        } else {
            bending_factor
        };
        assert!(
            self.belt_bending_rigidity_factor > 0.0 && self.belt_bending_rigidity_factor <= 1.0,
            "construction.belt.bending_rigidity_factor must be in (0, 1]"
        );
        self.belt_density = construction.belt.density;
        self.belt_strain_factor = 1.0;
        self.belt_axial_stiffness_factor = 1.0;
        self.k_longitudinal = section.longitudinal_stiffness;
        self.k_longitudinal_pressure_slope = 0.0;
        // Invert the existing infinite-beam conversion solely to pass the
        // condensed foundation to exactly the same periodic ring operator.
        let rigidity = self.belt_bending_rigidity();
        self.k_lateral =
            8.0 * rigidity * (section.lateral_foundation / (4.0 * rigidity)).powf(0.75);
        self.k_lateral_pressure_slope = 0.0;
        self.natural_tension_per_pa = Some(section.hoop_tension / section.pressure);
        let use_longitudinal_shell = match setup
            .get_shared_string("longitudinal_stiffness_model", "annular")
            .as_str()
        {
            "annular" => false,
            "fourier_shell" => true,
            other => panic!("unknown longitudinal_stiffness_model: {other}"),
        };
        assert!(
            !use_longitudinal_shell || meridian.is_some(),
            "fourier_shell longitudinal stiffness requires the laminate shell"
        );
        if let Some(meridian) = meridian {
            let project = |section: &NaturalSection,
                           meridian: &super::natural::ContactMeridian,
                           width_modes,
                           longitudinal_modes| {
                let response = super::contact_patch::belt_shear_compliance(
                    meridian,
                    section.pressure,
                    section.shoulder_index,
                    fourier::MOMENT_HARMONICS,
                    width_modes,
                    longitudinal_modes,
                )
                .expect("could not condense the belt shear response");
                response
            };
            let modes = if use_width { fourier::HARMONICS } else { 0 };
            let longitudinal_modes = if use_longitudinal_shell {
                fourier::HARMONICS
            } else {
                0
            };
            let response = project(section, meridian, modes, longitudinal_modes);
            let longitudinal = use_longitudinal_shell
                .then(|| LongitudinalCompliance::from_shell(&response.longitudinal));
            let reference = ShearCoefficients::from_shell(&response.primary);
            let width = use_width.then(|| {
                WidthShear::new(section.belt_width * 0.5, &response.primary, &response.width)
            });
            let live = (setup.get("use_live_belt_shear", 0.0) >= 0.5).then(|| {
                let p = section.pressure; // [Pa] reference inflation pressure
                // Initialisation-only pressure and road-speed secants.
                const PRESSURE_FRACTION: f64 = 0.2; // [-] relative pressure sample step for live shear
                const PROBE_SPEED_KPH: f64 = 200.0; // [km/h] rolling speed for the centrifugal-stiffness sample
                let pressure_step = PRESSURE_FRACTION * p; // [Pa] pressure increment for live compliance
                let omega = (PROBE_SPEED_KPH / 3.6) / section.radius; // [rad/s] angular speed
                let evaluate = |pressure, omega| {
                    let free = construction
                        .solve_at_spin(pressure, omega)
                        .expect("could not solve the perturbed belt shape");
                    let meridian = construction
                        .contact_meridian_at_spin(&free, omega)
                        .expect("could not linearize the perturbed belt shell");
                    ShearCoefficients::from_shell(&project(&free, &meridian, 0, 0).primary)
                };
                let lo = evaluate(p - pressure_step, 0.0);
                let hi = evaluate(p + pressure_step, 0.0);
                let spin = evaluate(p, omega);
                LiveShear::new(p, pressure_step, omega * omega, &reference, &lo, &hi, &spin)
            });
            self.laminate_shear = Some(std::sync::Arc::new(LaminateShear {
                reference,
                live,
                width,
                longitudinal,
            }));
        }
    }

    /// Compute hoop tension from gauge pressure and rotating belt mass.
    /// A thin cylindrical membrane gives p*r*width; a rotating ring gives
    /// mass_per_length*(omega*r)^2. Radius is the unloaded rolling radius.
    fn belt_tension<M: ModelType>(
        &self,
        pressure: M::Value, // [Pa] current inflation pressure
        radius: M::Value, // [m] unloaded rolling radius
        omega: M::Value, // [rad/s] angular speed
    ) -> M::Value {
        let pressure = pressure.max(M::c(0.0)); // [Pa] gauge inflation pressure
        let radius = radius.max(M::c(0.0)); // [m] unloaded belt radius
        let belt_speed = omega * radius; // [m/s] circumferential belt speed
        let mass_per_length = M::c(self.belt_density * self.belt_width * self.belt_thickness); // [kg/m] belt linear density
        let pneumatic = match self.natural_tension_per_pa { // [N] pressure-induced hoop tension
            Some(tension_per_pa) => pressure * M::c(tension_per_pa),
            None => pressure * radius * M::c(self.belt_width),
        };
        pneumatic + mass_per_length * belt_speed * belt_speed
    }

    /// Refresh the carcass stiffnesses on the bus from the current pressure and contact geometry.
    pub(crate) fn stiffness<M: ModelType>(&self, d: &mut TyreData<M>) {
        let mut response = self.update_stiffness::<M>(d);
        response.distribute_moment(d.contact_patch_length * M::c(0.5));
        d.k_torsional = self.ring_yaw_stiffness(&response);
    }

    /// Annular casing foundation K(p)=K0+p*K1 [N/m]; p [Pa], K1 [N/(m Pa)].
    /// This is the shear foundation of the periodic longitudinal strain
    /// equation, not the effective ground-level shell stiffness.
    fn longitudinal_foundation<M: ModelType>(&self, pressure: M::Value) -> M::Value {
        M::c(self.k_longitudinal)
            + pressure.max(M::c(0.0)) * M::c(self.k_longitudinal_pressure_slope)
    }

    /// Publish the lumped force-to-state stiffnesses [N/m]. The Fourier
    /// option replaces (does not augment) the annular longitudinal spring.
    /// Use the unrolled Orma chord so that the Fx-dependent contact roll
    /// does not create an implicit force/stiffness loop.
    fn publish_spring_stiffnesses<M: ModelType>(&self, d: &mut TyreData<M>) -> M::Value {
        let pressure = d.inflation_pressure.max(M::c(0.0)); // [Pa] non-negative inflation pressure
        d.k_lateral = M::c(self.k_lateral) + pressure * M::c(self.k_lateral_pressure_slope);
        d.k_longitudinal = match self
            .laminate_shear
            .as_deref()
            .and_then(|shell| shell.longitudinal.as_ref())
        {
            Some(shell) => shell.stiffness(d.r, d.contact_patch_length_unrolled * M::c(0.5)),
            None => self.longitudinal_foundation::<M>(pressure),
        };
        pressure
    }

    /// Update the structural spring stiffnesses and return the current lateral/yaw modal
    /// compliance.
    fn update_stiffness<M: ModelType>(&self, d: &mut TyreData<M>) -> RingCompliance<M::Value> {
        let pressure = self.publish_spring_stiffnesses::<M>(d); // [Pa] current inflation pressure
        let ring = match self.laminate_shear.as_deref() {
            Some(shell) => RingCompliance::from_shell(d.r, shell, pressure, d.omega),
            None => RingCompliance::new(
                d.r,
                d.k_lateral,
                self.belt_tension::<M>(d.inflation_pressure, d.r, d.omega),
                self.belt_bending_rigidity(),
            ),
        };
        d.k_lateral_effective = M::c(self.lateral_stiffness_scale) / ring.centre;
        if self.laminate_shear.is_some() {
            d.k_lateral = d.k_lateral_effective;
        }
        d.k_torsional = self.ring_yaw_stiffness(&ring);
        ring
    }

    /// Resolve the current carcass loads before choosing the footprint.
    pub(super) fn update_carcass<M: ModelType>(
        &self,
        d: &mut TyreData<M>,
    ) -> RingCompliance<M::Value> {
        let ring = self.update_stiffness::<M>(d);
        d.f_x = d.k_longitudinal * d.dx; // [N] Carcass force in the longitudinal direction
        d.f_y = d.k_lateral_effective * d.dy; // [N] Carcass force including lateral tension stiffening
        ring
    }

    /// Yaw stiffness is calibrated inverse rotational compliance [N m/rad].
    fn ring_yaw_stiffness<V: Scalar>(&self, ring: &RingCompliance<V>) -> V {
        V::from_f64(self.torsional_stiffness_scale) / ring.rotation
    }

    /// Convert the current force [N] and moment [N m] into the spatial belt bending profile.
    fn ring_deflection<V: Scalar>(
        &self,
        ring: &RingCompliance<V>,
        fy: V, // [N] carried lateral carcass force
        mz: V, // [N m] carried carcass yaw moment
    ) -> FourierBending<V> {
        // The two loads drive separate modal responses. Keep the Fy scale
        // out of the yaw response, including the shell's chord-average gain.
        ring.deflect(
            fy * V::from_f64(self.bending_compliance_scale),
            mz / V::from_f64(self.torsional_stiffness_scale),
        )
    }

    /// Use the state-dependent harmonic response on the solved footprint.
    pub(super) fn update_contact_profile<M: ModelType>(
        &self,
        d: &mut TyreData<M>,
        corner: Corner,
        ring: &RingCompliance<M::Value>,
    ) -> BeltProfile<M::Value> {
        let elastic_moment = d.k_torsional * d.dtheta; // [N m] carcass yaw spring moment
        let bending = self.ring_deflection(ring, d.f_y, elastic_moment);
        let camber_sign = if corner.is_left() { 1.0 } else { -1.0 }; // [-] sign of camber convention
        let half_length = d.contact_patch_length * M::c(0.5); // [m] contact half-length
        let belt = self.belt_profile::<M>(
            BeltInput {
                lateral_deflection: d.dy,
                lateral_stiffness: d.k_lateral,
                belt_tension: self.belt_tension::<M>(d.inflation_pressure, d.r, d.omega),
                torsional_deflection: d.dtheta,
                lateral_force: d.f_y,
                longitudinal_force: d.f_x,
                camber: d.camber * M::c(camber_sign),
                radius: d.r,
                half_length,
                half_width: d.contact_patch_width * M::c(0.5),
            },
            bending,
            self.longitudinal_foundation::<M>(d.inflation_pressure),
        );
        self.publish_contact_profile::<M>(d, &belt, half_length, elastic_moment);

        belt
    }

    /// Correct the elastic yaw moment by the longitudinal force arm:
    /// Mz = Ktheta*dtheta - Fx*(eps_y*y_eff + y0) [N m].
    /// Lateral bending diagnostic is the centre-to-edge Fy displacement [m].
    fn publish_contact_profile<M: ModelType>(
        &self,
        d: &mut TyreData<M>,
        belt: &BeltProfile<M::Value>,
        half_length: M::Value, // [m] contact half-chord
        elastic_moment: M::Value, // [N m] carcass yaw spring moment
    ) {
        d.m_z = elastic_moment
            - d.f_x
                * (belt.effective_center * M::c(self.longitudinal_force_yaw_arm_reduction)
                    + M::c(self.lateral_offset));
        d.belt_bending_deflection_lateral = -belt.bending.force_offset(half_length); // [m] Centre-to-edge displacement under Fy
        d.belt_deflection_lateral = belt.center;
        d.belt_deflection_longitudinal = d.dx;
        d.belt_deflection_torsional = d.dtheta;
    }

    /// Evaluate the belt profile at the construction reference tangent.
    pub fn treadsim_belt<M: ModelType>(&self, input: BeltInput<M::Value>) -> BeltProfile<M::Value> {
        let mut ring = match self.laminate_shear.as_deref() {
            Some(shell) => {
                let pressure = shell // [Pa] current inflation pressure
                    .live
                    .as_ref()
                    .map_or(M::c(0.0), |live| M::c(live.pressure));
                RingCompliance::from_shell(input.radius, shell, pressure, M::c(0.0))
            }
            None => RingCompliance::new(
                input.radius,
                input.lateral_stiffness,
                input.belt_tension,
                self.belt_bending_rigidity(),
            ),
        };
        ring.distribute_moment(input.half_length);
        let elastic_moment = self.ring_yaw_stiffness(&ring) * input.torsional_deflection; // [N m] carcass yaw spring moment
        let bending = self.ring_deflection(&ring, input.lateral_force, elastic_moment);
        self.belt_profile::<M>(input, bending, M::c(self.k_longitudinal))
    }

    /// Superpose carcass translation, camber, ply steer, belt bending and
    /// longitudinal strain in the frozen contact frame. Effective camber
    /// is gamma+conicity [rad], curvature = (1-eps_y)*sin(gamma_eff)/R [1/m].
    /// The camber centre offset is -curvature*a²/2 [m].
    /// Mean axial strain is scale*Fx/EA [-]; the optional periodic
    /// foundation adds its spatial strain. No brush-force prediction.
    fn belt_profile<M: ModelType>(
        &self,
        input: BeltInput<M::Value>,
        bending: FourierBending<M::Value>,
        casing_stiffness: M::Value, // [N/m] total longitudinal casing support stiffness
    ) -> BeltProfile<M::Value> {
        let BeltInput {
            lateral_deflection,
            longitudinal_force,
            camber,
            radius,
            half_length,
            half_width,
            ..
        } = input;
        let effective_camber = camber + M::c(self.conicity_camber_angle); // [rad] gamma + conicity
        let sine_camber = effective_camber.sin(); // [-] camber sine
        let safe_radius = (radius * radius + M::c(1.0e-18)).sqrt(); // [m] guarded radius
        let camber_curvature = // [1/m] camber-induced lateral curvature
            M::c(1.0 - self.camber_curvature_reduction) * sine_camber / safe_radius; // [1/m] cc0
        let initial_center = -M::c(0.5) * camber_curvature * half_length * half_length; // [m] camber position ym0
        let center = initial_center + lateral_deflection; // [m] total centreline lateral belt position (ym)
        let camber_roll = (M::c(self.camber_lateral_roll_factor) * sine_camber * half_width) // [m] lateral centre shift from camber
            .max(-half_width)
            .min(half_width); // [m] ygamroll
        let scaled_force = M::c(self.belt_strain_factor) * longitudinal_force; // [N] longitudinal force used by the belt strain model
        let ea = self.belt_axial_rigidity(); // [N] circumferential extensional rigidity
        BeltProfile {
            center,
            slope: M::c(self.ply_steer_angle),
            curvature: camber_curvature,
            load_curvature: bending.load_curvature(),
            bending,
            longitudinal_strain: scaled_force / M::c(ea),
            longitudinal_belt: self.use_longitudinal_belt_foundation.then(|| {
                LongitudinalBelt::new(
                    radius,
                    half_length,
                    casing_stiffness,
                    ea,
                    longitudinal_force,
                )
            }),
            camber_longitudinal_factor: M::c(1.0 - self.camber_radius_reduction) * sine_camber,
            effective_center: center + camber_roll
                - M::c(self.lateral_force_arm_reduction) * lateral_deflection,
        }
    }

    /// Apply the shared three-state carcass relaxation law to the bus.
    /// The external vehicle integrator owns the states.
    pub(crate) fn dynamics<M: ModelType>(&self, d: &mut TyreData<M>) {
        dynamics::evaluate::<M>(d, self.standstill_speed);
    }

    /// Relaxation time in seconds from a physical length and smoothed speed:
    /// tau = sqrt(length^2 + epsilon^2) / u_safe.
    pub fn relaxation_time<M: ModelType>(
        relaxation_length: M::Value, // [m] relaxation length
        u_safe: M::Value,            // [m/s] smoothed longitudinal speed
    ) -> M::Value {
        (relaxation_length * relaxation_length + M::c(1.0e-18)).sqrt() / u_safe
    }

    /// First-order carcass-state derivative: (target - state) / tau. Linear
    /// state derivatives are in m/s and the torsional derivative in rad/s.
    pub fn state_derivative<M: ModelType>(
        target: M::Value,          // [m or rad] target deflection
        state: M::Value,           // [m or rad] current deflection
        relaxation_time: M::Value, // [s] relaxation time
    ) -> M::Value {
        (target - state) / relaxation_time
    }
}

pub use self::Tiber as StructuralModel;
