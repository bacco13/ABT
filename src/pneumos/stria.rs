//! Stria — multirib rolling brush composition and outputs.
//!
//! Configures the longitudinal passage and calls the material, belt and quadrature kernels.
//! Integrates traction [Pa] into forces [N] and moments [N m], computes elastic and sliding
//! heat [W], adhesion stiffness [N] and sticking fraction [-].
//!
//! The appendix follows one element from x=+a to x=-a; reverse rolling
//! traverses the same patch from the opposite edge. This is a fixed spatial
//! passage, not a time integrator or an iterative carcass solver.
//! The default passage uses a C1 regularized radial return at the local
//! friction limit. The original TreadSim switches remain available with a
//! zero transition width for comparisons against the appendix.

use super::compound::Compound;
use super::contact_patch::{ContactModel, ContactPassage, ContactPatch, ContactRib, LongitudinalPressure};
use super::structure::{BeltProfile, StructuralModel, StructureModel};
use super::thermal::{ContactFlash, ContactHeat, RUBBER_LAYERS, WIDTH};
use super::{parameters::PASSAGE_SPEED_EPSILON, CornerSetup};
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;

mod energy;
mod grip;
mod integration;
mod kinematics;
mod mesh;
mod passage;
mod sliding;
use mesh::AdaptiveMesh;
pub(super) use mesh::PANELS as INLINE_PANELS;

/// [-] Specialised compact grid; fixed for the SIMD fast path.
const COMPACT_NODE_COUNT: usize = 10; // [-] Specialised compact grid; fixed for the SIMD fast path
/// [-] Maximum number of longitudinal intervals accepted by the legacy parser.
const MAX_LONGITUDINAL_INTERVALS: usize = 10_000; // [-] Maximum number of longitudinal intervals accepted by the legacy parser
/// [m] Positive minimum for the legacy projection seed.
const MIN_SLIDING_SEED: f64 = 1.0e-18; // [m] Positive minimum for the legacy projection seed
/// [-] Largest supported half-width of the C1 friction return.
const MAX_TRANSITION_FRACTION: f64 = 0.5; // [-] Largest supported half-width of the C1 friction return
/// [m] Protect the inverse rib transit time as the contact disappears.
const MIN_PASSAGE_LENGTH: f64 = 1.0e-6; // [m] Protect the inverse rib transit time as the contact disappears
/// [N] Positive floor for exported full-adhesion stiffness diagnostics.
const ADHESION_STIFFNESS_FLOOR: f64 = 1.0e-9; // [N] Positive floor for exported full-adhesion stiffness diagnostics
/// [(m/s)²] Squared-speed smoothing used only to place the adaptive grid.
const ADAPTIVE_SPEED_SQUARED_EPSILON: f64 = 1.0e-16; // [(m/s)²] Squared-speed smoothing used only to place the adaptive grid
/// [-] Empirical grid placement factor; does not alter the friction law.
const ADAPTIVE_CAPACITY_FACTOR: f64 = 6.0; // [-] Empirical grid placement factor; does not alter the friction law

/// TreadSim input at one wheel and one instant. The belt profile is supplied
/// by the structural submodel; no vehicle yaw/turn-slip input is used.
#[derive(Debug, Clone, Copy)]
pub struct TreadSimInput<V> {
    pub normal_force: V,               // [N] normal contact force
    pub contact_patch_length: V,       // [m] full length 2a
    pub contact_patch_width: V,        // [m] full width 2b
    pub longitudinal_belt_velocity: V, // [m/s] undeformed belt velocity u - omega*R0
    pub lateral_road_velocity: V,      // [m/s] lateral wheel velocity in the tyre frame
    pub wheel_angular_speed: V,        // [rad/s] independent wheel angular speed
    pub rolling_speed: V,              // [m/s] Vr = omega*R0, positive for forward rolling
    pub zero_speed_friction: V,        // [-] mu0
    pub belt: BeltProfile<V>,          // [m, rad, 1/m] belt center, slope and curvature
}

/// Submodels and moment-arm corrections used during one tread passage.
pub struct BrushEnvironment<'a> {
    pub patch: &'a ContactPatch,
    pub compound: &'a Compound,
    pub yaw_arm_reduction: f64, // [-] TreadSim epsyprime
    pub lateral_offset: f64,    // [m] TreadSim y0
}

/// The shared passage depends on contact data, compound and force arms.
#[derive(Clone, Copy)]
pub(crate) struct BrushSettings<'a> {
    pub compound: &'a Compound,
    pub pressure: &'a LongitudinalPressure,
    pub adaptive_mesh: bool,    // [-] use adaptive longitudinal brush mesh
    pub yaw_arm_reduction: f64, // [-] longitudinal-traction yaw-arm correction factor
    pub lateral_offset: f64,    // [m] lateral moment-arm offset
}

impl BrushEnvironment<'_> {
    /// Collect the compound, pressure, mesh and force-arm settings for this passage.
    fn settings(&self) -> BrushSettings<'_> {
        BrushSettings {
            compound: self.compound,
            pressure: self.patch.longitudinal_pressure(),
            adaptive_mesh: false,
            yaw_arm_reduction: self.yaw_arm_reduction,
            lateral_offset: self.lateral_offset,
        }
    }
}

/// Integrated TreadSim forces for one contact patch.
#[derive(Debug, Clone, Copy)]
pub struct BrushOutput<V> {
    pub f_x: V,                   // [N] longitudinal tyre force
    pub f_y: V,                   // [N] lateral tyre force
    pub m_z: V,                   // [N m] tyre aligning moment after the fixed offset correction
    pub yaw_moment: V,            // [N m] Mzprime used by the structural yaw compliance
    pub effective_friction: V,    // [-] pressure-weighted mean local friction coefficient
    pub mu_sliding: V,            // [-] pressure-weighted mean over sliding panels
    pub sliding_load_fraction: V, // [-] normal-load share of sliding panels
}

#[derive(Clone, Copy)]
struct ContactTemperatures<V> {
    belt_width: f64,        // [m] width of the fixed thermal network
    surface: [V; WIDTH],    // [K] surface layer, right to left
    bulk: [V; WIDTH],       // [K] deepest rubber layer, right to left
    mean_contact_stress: V, // [Pa] membrane pressure before lift-off rounding
    contact_flash: Option<ContactFlash>,
}

/// Panel-averaged actual road-on-tread contact stresses, from the same
/// integration used for the tyre resultants.
#[derive(Debug, Clone, Copy)]
pub struct BrushPanel<V> {
    pub x: V,            // [m] panel midpoint
    pub y: V,            // [m] rib centre in material tread coordinates
    pub length: V,       // [m] longitudinal panel length
    pub width: V,        // [m] lateral panel width
    pub pressure: V,     // [Pa] panel road-normal pressure
    pub shear_x: V,      // [Pa] longitudinal road-on-tread shear stress
    pub shear_y: V,      // [Pa] lateral road-on-tread shear stress
    pub flattening_x: V, // [m] material transport correction at downstream edge
    pub flattening_y: V, // [m] material transport correction at downstream edge
}

struct Passage<V> {
    loads: BrushOutput<V>,   // [N, N m] contact forces and moments
    heat: ContactHeat<V>,    // [W, m²] mapped contact heat and area
    flattening_torque: V,    // [N m] normal-load transport contribution to slip power
    spin_moments: [V; 2],    // [N m] integrals of y*tau_x and x_mid*tau_y
    adhesion_stiffness: V,   // [N] low-slip tread force per unit slip
    sticking_stiffness: V,   // [N] adhesion stiffness scaled by rib sticking fractions
    tangential_stiffness: V, // [N/m] patch force per unit uniform tread displacement
    area: V,                 // [m²] integrated strip area
    friction_capacity: V,    // [N] integral of local friction coefficient times pressure
    flash_rise_area: V,      // [K m²] area integral of the local rise
    flash_peak_rise: V,      // [K] maximum local rise at a panel boundary
}

/// Tread-following model, evaluating each contact rib independently.
#[derive(Debug, Clone, Copy)]
pub struct Stria {
    pub tread_segments: usize,         // [-] number of intervals along the contact patch
    pub sliding_seed_deformation: f64, // [m] numerical seed when sliding starts at the first element
    pub transition_fraction: f64, // [-] half-width of the regularized friction transition; zero selects TreadSim
}

impl Default for Stria {
    /// Initialize the brush parameters with their default mesh and return-law settings.
    fn default() -> Self {
        Self {
            tread_segments: 30,
            sliding_seed_deformation: 1.0e-5,
            transition_fraction: 0.05,
        }
    }
}

impl Stria {
    /// Resolve the longitudinal panel count with the historical setup-key precedence.
    pub(super) fn configured_segments(setup: &CornerSetup<'_>) -> usize {
        // TreadSim's n counts intervals, with n+1 geometric node positions.
        // The older setup key remains a fallback for existing configurations.
        let legacy = setup.get(
            "tread_segments",
            Self::default().tread_segments as f64,
        );
        setup
            .get("nnodes_x", legacy)
            .clamp(1.0, MAX_LONGITUDINAL_INTERVALS as f64) as usize
    }

    /// Resolve the legacy setup into typed brush parameters once.
    fn from_setup(setup: &CornerSetup<'_>) -> Self {
        let defaults = Self::default();
        Self {
            tread_segments: Self::configured_segments(setup),
            sliding_seed_deformation: setup
                .get(
                    "sliding_seed_deformation",
                    defaults.sliding_seed_deformation,
                )
                .max(MIN_SLIDING_SEED),
            transition_fraction: setup
                .get(
                    "brush_transition_fraction",
                    defaults.transition_fraction,
                )
                .clamp(0.0, MAX_TRANSITION_FRACTION),
        }
    }

    /// Read and validate rolling brush mesh and local sliding settings.
    pub(crate) fn parametrise(&mut self, setup: &CornerSetup<'_>) {
        *self = Self::from_setup(setup);
    }

    /// Evaluate the tread passage once and publish the integrated loads.
    ///
    /// Camber spin torque [N m] is R*curvature*integral(x*tau_y)dA
    /// minus the longitudinal camber factor times integral(y*tau_x)dA.
    /// Diagnostics: K_t = integral(G/t)dA [N/m], equivalent G = K_t*t/A
    /// [Pa], and mean flash rise = integral(delta_T)dA/A [K].
    /// The published slip stiffness is the full-adhesion estimate, not a
    /// derivative of the sliding force at the current operating point.
    /// The stiffness-weighted sticking-length fraction is a separate [-]
    /// diagnostic for Tiber's approximate relaxation law.
    pub(crate) fn forces<M: ModelType, S: StructureModel, C: ContactModel>(
        &self,
        d: &mut TyreData<M>,
        belt: BeltProfile<M::Value>,
        environment: BrushSettings<'_>,
        passage: &ContactPassage<M::Value>,
        belt_width: f64, // [m] thermal mesh width
        contact_flash: Option<ContactFlash>,
        samples: Option<&mut Vec<BrushPanel<M::Value>>>,
    ) -> ContactHeat<M::Value> {
        let result = self.passage::<M, S, C>(
            d,
            belt,
            environment,
            passage,
            belt_width,
            contact_flash,
            samples,
        );
        let [longitudinal, lateral] = result.spin_moments;
        d.m_camber_spin = d.r * belt.curvature * lateral - belt.camber_longitudinal_factor * longitudinal
            + result.flattening_torque;
        d.f_x_brush = result.loads.f_x;
        d.f_y_brush = result.loads.f_y;
        d.friction_capacity = result.friction_capacity;
        d.m_z_brush = result.loads.m_z;
        d.m_z_yaw_brush = result.loads.yaw_moment;
        d.mux = result.loads.effective_friction;
        d.muy = result.loads.effective_friction;
        d.mu_sliding = result.loads.mu_sliding;
        d.sliding_load_fraction = result.loads.sliding_load_fraction;
        d.thermal.contact_peak_temperature_rise = result.flash_peak_rise;
        d.thermal.contact_mean_temperature_rise = M::c(0.0);
        if result.area > M::c(0.0) {
            d.thermal.contact_mean_temperature_rise = result.flash_rise_area / result.area;
            d.compound_shear_modulus =
                result.tangential_stiffness * M::c(environment.compound.thickness) / result.area;
        }
        d.tangential_stiffness = result.tangential_stiffness;
        // APPROXIMATION: the vehicle's stiffness-ratio diagnostics use this
        // continuum full-adhesion estimate for both directions. It is not an
        // operating-point force derivative and does not fall during sliding.
        let stiffness = result.adhesion_stiffness + M::c(ADHESION_STIFFNESS_FLOOR); // [N] force per unit slip
        d.sticking_length_fraction = if result.adhesion_stiffness > M::c(0.0) {
            (result.sticking_stiffness / result.adhesion_stiffness).clamp(M::c(0.0), M::c(1.0))
        } else {
            M::c(0.0)
        };
        d.local_cornering_stiffness = stiffness;
        d.cornering_stiffness = d.local_cornering_stiffness;
        d.local_slip_stiffness = stiffness;
        d.slip_stiffness = d.local_slip_stiffness;
        d.cornering_stiffness_ratio = M::c(1.0);
        d.slip_stiffness_ratio = M::c(1.0);
        result.heat
    }

    /// Evaluate the rolling brush over the supplied contact passage and current belt/material
    /// state.
    fn passage<M: ModelType, S: StructureModel, C: ContactModel>(
        &self,
        d: &TyreData<M>,
        belt: BeltProfile<M::Value>,
        environment: BrushSettings<'_>,
        passage: &ContactPassage<M::Value>,
        belt_width: f64, // [m] full belt width
        contact_flash: Option<ContactFlash>,
        samples: Option<&mut Vec<BrushPanel<M::Value>>>,
    ) -> Passage<M::Value> {
        let bulk = (RUBBER_LAYERS - 1) * WIDTH;
        let temperatures = ContactTemperatures {
            belt_width,
            surface: std::array::from_fn(|column| d.thermal.t[column]),
            bulk: std::array::from_fn(|column| d.thermal.t[bulk + column]),
            mean_contact_stress: ContactPatch::membrane_pressure::<M>(d.inflation_pressure),
            contact_flash,
        };
        let input = TreadSimInput {
            normal_force: d.f_z,
            contact_patch_length: d.contact_patch_length,
            contact_patch_width: d.contact_patch_width,
            longitudinal_belt_velocity: -d.sigma_x,
            lateral_road_velocity: d.v,
            rolling_speed: d.omega * d.r,
            wheel_angular_speed: d.omega,
            zero_speed_friction: environment
                .compound
                .pressure_friction::<M>(d.mu_static, d.inflation_pressure),
            belt,
        };
        let ribs = passage.ribs.iter().copied();
        // Specialise the standard compact passage once for the complete
        // brush, so the node loop can omit the general-model branches.
        let compact_surface = M::DIRECTIONS == 0
            && S::HARMONIC_BELT
            && self.tread_segments == COMPACT_NODE_COUNT
            && self.transition_fraction > 0.0
            && environment.adaptive_mesh
            && !environment.compound.persson_thermal_coupling
            && environment.compound.friction_speed_coefficient == 0.0
            && environment.compound.friction_hot_ratio < 1.0
            && passage.pressure_curvature.is_none()
            && passage.profiles.is_none()
            && contact_flash
                .is_some_and(|response| response.supports_variable_panels() && response.grip_feedback);
        if compact_surface {
            self.evaluate_ribs::<M, S, C, true>(
                input,
                environment,
                ribs,
                Some(temperatures),
                Some(passage),
                samples,
            )
        } else {
            self.evaluate_ribs::<M, S, C, false>(
                input,
                environment,
                ribs,
                Some(temperatures),
                Some(passage),
                samples,
            )
        }
    }

    /// Evaluate the appendix's tread passage with a prescribed rectangular
    /// footprint. The composed tyre supplies its own crown-derived ribs.
    pub fn evaluate<M: ModelType>(
        &self,
        input: TreadSimInput<M::Value>,
        environment: &BrushEnvironment<'_>,
    ) -> BrushOutput<M::Value> {
        let count = environment.patch.nrows.max(1);
        let width = input.contact_patch_width / M::c(count as f64); // [m] strip width
        let ribs = (0..count).map(|index| ContactRib {
            center: M::c(index as f64 + 0.5 - 0.5 * count as f64) * width,
            width,
            length: input.contact_patch_length,
            normal_force: input.normal_force / M::c(count as f64),
        });
        self.evaluate_ribs::<M, StructuralModel, ContactPatch, false>(
            input,
            environment.settings(),
            ribs,
            None,
            None,
            None,
        )
        .loads
    }
}

// Public compatibility path for existing clients.
pub use self::Stria as BrushModel;

#[cfg(test)]
mod regularized_return_tests {
    use super::*;
    use crate::pneumos::{BeltInput, StructuralModel};
    use fabrica::{Passive, Tangent};
    type F = Passive<f64>;
    type D = Tangent<f64, 8>;

    /// Verify brush default values and the priority of legacy mesh keys.
    #[test]
    fn setup_preserves_defaults_and_legacy_interval_precedence() {
        let mut parser = fabrica::ConfigurationParser::from_json("{}").unwrap();
        let corner = crate::bus::Corner::FrontLeft;
        let setup = CornerSetup {
            parser: &parser,
            corner,
        };
        let brush = Stria::from_setup(&setup);
        assert_eq!(
            brush.tread_segments,
            Stria::default().tread_segments
        );
        assert_eq!(
            brush.sliding_seed_deformation,
            Stria::default().sliding_seed_deformation
        );
        assert_eq!(
            brush.transition_fraction,
            Stria::default().transition_fraction
        );

        parser.set("tyres.fl.tread_segments", 16.0);
        let setup = CornerSetup {
            parser: &parser,
            corner,
        };
        assert_eq!(Stria::from_setup(&setup).tread_segments, 16);
        parser.set("tyres.fl.nnodes_x", 10.0);
        let setup = CornerSetup {
            parser: &parser,
            corner,
        };
        assert_eq!(Stria::from_setup(&setup).tread_segments, 10);
    }

    /// Build the two-panel contact passage used by the local brush tests.
    fn two_panel_passage<M: ModelType<Scalar = f64>>(
        lateral_speed: M::Value,
        transition_fraction: f64,
        hot_ratio: f64,
        normal_force: M::Value,
        contact_pressure_slope: f64,
    ) -> Passage<M::Value> {
        let c = M::c;
        let compound = Compound {
            shear_modulus: 300_000.0,
            thickness: 0.003,
            friction_speed_coefficient: 0.0,
            friction_hot_ratio: hot_ratio,
            friction_flash_distance: 0.002,
            friction_contact_pressure_slope: contact_pressure_slope,
            ..Default::default()
        };
        let belt = StructuralModel::default().treadsim_belt::<M>(BeltInput {
            lateral_deflection: c(0.0),
            lateral_stiffness: c(50_000.0),
            belt_tension: c(0.0),
            torsional_deflection: c(0.0),
            lateral_force: c(0.0),
            longitudinal_force: c(0.0),
            camber: c(0.0),
            radius: c(0.35),
            half_length: c(0.05),
            half_width: c(0.1),
        });
        Stria {
            tread_segments: 2,
            transition_fraction,
            ..Default::default()
        }
        .evaluate_ribs::<M, StructuralModel, ContactPatch, false>(
            TreadSimInput {
                normal_force,
                contact_patch_length: c(0.1),
                contact_patch_width: c(0.2),
                longitudinal_belt_velocity: c(0.0),
                lateral_road_velocity: lateral_speed,
                wheel_angular_speed: c(10.0 / 0.35),
                rolling_speed: c(10.0),
                zero_speed_friction: c(1.0),
                belt,
            },
            BrushSettings {
                compound: &compound,
                pressure: LongitudinalPressure::parabolic(),
                adaptive_mesh: false,
                yaw_arm_reduction: 0.0,
                lateral_offset: 0.0,
            },
            [ContactRib {
                center: c(0.0),
                width: c(0.2),
                length: c(0.1),
                normal_force,
            }]
            .into_iter(),
            None,
            Some(&ContactPassage::from_ribs(
                Vec::new(),
                Some(c(0.0)),
            )),
            None,
        )
    }

    /// Evaluate the test grip law over the two-panel passage.
    fn two_panel_grip<M: ModelType<Scalar = f64>>(
        lateral_speed: M::Value,
        transition_fraction: f64,
        hot_ratio: f64,
        normal_force: M::Value,
        contact_pressure_slope: f64,
    ) -> BrushOutput<M::Value> {
        two_panel_passage::<M>(
            lateral_speed,
            transition_fraction,
            hot_ratio,
            normal_force,
            contact_pressure_slope,
        )
        .loads
    }

    /// Verify that the adhesion stiffness estimate uses sticking length rather than normal load.
    #[test]
    fn stiffness_is_scaled_by_sticking_length_not_normal_load() {
        // Two equal panels of a uniform-pressure rib: one, half or zero
        // of its length adheres. The nominal slope remains unchanged.
        for transition in [0.0, 0.05] {
            for (speed, fraction) in [(0.05, 1.0), (0.15, 0.5), (1.0, 0.0)] {
                let passage = two_panel_passage::<F>(speed, transition, 1.0, 2000.0, 0.0);
                assert!((passage.adhesion_stiffness - 100_000.0).abs() < 1e-9);
                let ratio = passage.sticking_stiffness / passage.adhesion_stiffness;
                assert!((ratio - fraction).abs() < 1e-12);
            }
        }
    }

    /// Verify that flash-related grip decays only with actual tread-tip sliding distance.
    #[test]
    fn flash_grip_advances_only_by_tread_tip_sliding_distance() {
        let hot = 0.85;
        // Each panel lasts 5 ms. The first trial deflection of 5 mm is
        // returned to the cold limit of 1 mm. The second panel therefore
        // enters with 4 mm of accumulated sliding, or two e-fold lengths.
        let expected = -1000.0 * (1.0 + hot + (1.0 - hot) * (-2.0_f64).exp());
        for transition in [0.0, 0.05] {
            let sliding = two_panel_grip::<F>(1.0, transition, hot, 2000.0, 0.0);
            assert!((sliding.f_y - expected).abs() < 1e-10);
            assert!((sliding.effective_friction + expected / 2000.0).abs() < 1e-12);
            assert_eq!(sliding.mu_sliding, sliding.effective_friction);
            assert_eq!(sliding.sliding_load_fraction, 1.0);
            let sticking = two_panel_grip::<F>(0.05, transition, hot, 2000.0, 0.0);
            let no_flash = two_panel_grip::<F>(0.05, transition, 1.0, 2000.0, 0.0);
            assert_eq!(sticking.f_y, no_flash.f_y);
            assert_eq!(sticking.effective_friction, 1.0);
            assert_eq!(
                (
                    sticking.mu_sliding,
                    sticking.sliding_load_fraction
                ),
                (0.0, 0.0)
            );
            let mixed = two_panel_grip::<F>(0.15, transition, hot, 2000.0, 0.0);
            assert_eq!(
                (mixed.mu_sliding, mixed.sliding_load_fraction),
                (1.0, 0.5)
            );
            assert!((two_panel_grip::<F>(1.0, transition, 1.0, 2000.0, 0.0).f_y + 2000.0).abs() < 1e-10);
        }
        let mut speed = D::c(1.0);
        D::seed(&mut speed, 0);
        let active = two_panel_grip::<D>(speed, 0.05, hot, D::c(2000.0), 0.0);
        let finite = (two_panel_grip::<F>(1.0 + 1e-6, 0.05, hot, 2000.0, 0.0).f_y
            - two_panel_grip::<F>(1.0 - 1e-6, 0.05, hot, 2000.0, 0.0).f_y)
            / 2e-6;
        assert!((D::derivative(active.f_y, 0) - finite).abs() < 1e-6);
        assert!((D::derivative(active.mu_sliding, 0) + finite / 2000.0).abs() < 1e-8);
    }

    /// Verify that the local pressure correction acts before the distance-dependent friction decay.
    #[test]
    fn local_pressure_reduces_cold_grip_before_sliding_distance_decay() {
        let slope = -5e-7;
        let hot = 0.5;
        // A uniform pressure of 100 kPa sets cold mu to 0.95. The 5 mm
        // adhering trial is returned to 0.95 mm on the first panel.
        let expected = -1000.0 * 0.95 * (1.0 + hot + (1.0 - hot) * (-2.025_f64).exp());
        let result = two_panel_grip::<F>(1.0, 0.05, hot, 2000.0, slope);
        assert!((result.f_y - expected).abs() < 1e-10);
        assert!((result.effective_friction + expected / 2000.0).abs() < 1e-12);
        let frictionless = two_panel_grip::<F>(1.0, 0.05, hot, 50_000.0, slope);
        assert_eq!(frictionless.f_y, 0.0);
        assert_eq!(
            (
                frictionless.mu_sliding,
                frictionless.sliding_load_fraction
            ),
            (0.0, 1.0)
        );

        let mut load = D::c(2000.0);
        D::seed(&mut load, 0);
        let active = two_panel_grip::<D>(D::c(1.0), 0.05, hot, load, slope).f_y;
        let step = 1e-2;
        let finite = (two_panel_grip::<F>(1.0, 0.05, hot, 2000.0 + step, slope).f_y
            - two_panel_grip::<F>(1.0, 0.05, hot, 2000.0 - step, slope).f_y)
            / (2.0 * step);
        assert!((D::derivative(active, 0) - finite).abs() < 1e-8);
    }

    /// Verify the friction return is bounded and has matching first derivatives at both transition
    /// edges.
    #[test]
    fn return_is_bounded_and_has_matching_slopes_at_transition_edges() {
        let width = 0.05;
        let force = |q: f64| q * super::sliding::smooth_return_scale::<F>(q, width);
        for i in 0..=400 {
            let q = i as f64 / 100.0;
            let value = force(q);
            assert!(value >= 0.0 && value <= 1.0 + 1e-12 && value <= q + 1e-12);
        }
        for edge in [1.0 - width, 1.0 + width] {
            let h = 1e-6;
            let left = (force(edge) - force(edge - h)) / h;
            let right = (force(edge + h) - force(edge)) / h;
            assert!(
                (left - right).abs() < 1e-4,
                "edge={edge}: {left}, {right}"
            );
        }
        let mut q = D::c(1.0);
        D::seed(&mut q, 0);
        let y = q * super::sliding::smooth_return_scale::<D>(q, width);
        let finite = (force(1.0 + 1e-6) - force(1.0 - 1e-6)) / 2e-6;
        assert!((D::derivative(y, 0) - finite).abs() < 1e-8);
    }
}
