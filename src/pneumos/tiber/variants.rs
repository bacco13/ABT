//! Tiber interface and structural variants.
//!
//! Selects construction-derived shell, prescribed-crown flexural ring or lumped spring
//! mechanics behind the same carcass/brush interface. The shared relaxation and thermal
//! properties are independent of the selected shell order.

use super::{BeltInput, BeltProfile, FourierBending, RingCompliance, StructuralModel};
use crate::{
    bus::{Corner, TyreData},
    pneumos::{natural, CornerSetup},
};
use fabrica::ModelType;
use prodeodiff::Scalar;
use std::fmt::Debug;

/// Belt properties needed by the common thermal model.
#[derive(Debug, Clone, Copy)]
pub struct BeltProperties {
    pub width: f64,           // [m] full belt width
    pub thickness: f64,       // [m] total belt thickness
    pub density: f64,         // [kg/m³] effective belt material density
    pub radial_rigidity: f64, // [N m²] belt radial bending rigidity
}

/// Longitudinal traction's yaw arm corrections.
#[derive(Debug, Clone, Copy)]
pub struct ForceArms {
    pub yaw_reduction: f64,  // [-] longitudinal-force yaw reduction factor
    pub lateral_offset: f64, // [m] fixed lateral moment-arm offset
}

impl ForceArms {
    /// Compute the signed longitudinal-force yaw lever arm [m] from the effective belt centre and
    /// configured offsets.
    pub(crate) fn moment_arm<V: Scalar>(self, belt: &BeltProfile<V>) -> V {
        belt.effective_center * V::from_f64(self.yaw_reduction) + V::from_f64(self.lateral_offset)
    }
}

/// Resolve the three carcass states and provide the spatial belt motion to
/// the brush. The prepared response is reused after contact roll is applied.
pub trait TiberModel: Debug + Default {
    /// Whether the lateral passage samples Fourier harmonics.
    const HARMONIC_BELT: bool = true;

    type Prepared<V: Scalar>;

    /// Return belt width [m], thickness [m], density [kg/m³] and radial bending rigidity [N m²] for
    /// shared submodels.
    fn belt_properties(&self) -> BeltProperties;
    /// Return the configured yaw-arm reduction and lateral offset [m].
    fn force_arms(&self) -> ForceArms;
    /// Return the minimum rolling speed scale [m/s] used by structural dynamics.
    fn standstill_speed(&self) -> f64;
    /// Publish carcass translational stiffnesses [N/m] and yaw stiffness [N m/rad] to the corner
    /// bus.
    fn stiffness<M: ModelType>(&self, data: &mut TyreData<M>);
    /// Update the load-dependent carcass response and cache the modal response needed for the
    /// contact profile.
    fn prepare<M: ModelType>(&self, data: &mut TyreData<M>) -> Self::Prepared<M::Value>;
    /// Construct the belt displacement and rotation field from the prepared response and the
    /// current bus state.
    fn profile<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        corner: Corner,
        prepared: Self::Prepared<M::Value>,
    ) -> BeltProfile<M::Value>;
    /// Refresh rate lengths from the completed brush evaluation, before
    /// Limen forms its low-speed force targets. Weight [-] is one at rest.
    fn update_relaxation_lengths<M: ModelType>(&self, _data: &mut TyreData<M>, _low_speed_weight: M::Value) {}
    /// Publish the carcass state derivatives [m/s, rad/s] using the shared relaxation law.
    fn dynamics<M: ModelType>(&self, data: &mut TyreData<M>);
}

/// A structure that can be parametrised using an already inflated crown.
/// The outer tyre uses the structure's resulting belt width for Orma and Thermos.
pub trait CrownTiber: TiberModel {
    /// Read the structural parameters for a prescribed unloaded crown.
    fn parametrise_crown<M: ModelType>(&mut self, data: &mut TyreData<M>, setup: &CornerSetup<'_>);
}

impl TiberModel for StructuralModel {
    type Prepared<V: Scalar> = RingCompliance<V>;

    /// Return belt width [m], thickness [m], density [kg/m³] and radial bending rigidity [N m²] for
    /// shared submodels.
    fn belt_properties(&self) -> BeltProperties {
        BeltProperties {
            width: self.belt_width,
            thickness: self.belt_thickness,
            density: self.belt_density,
            radial_rigidity: self.belt_e * self.belt_width * self.belt_thickness.powi(3) / 12.0,
        }
    }

    /// Return the configured yaw-arm reduction and lateral offset [m].
    fn force_arms(&self) -> ForceArms {
        ForceArms {
            yaw_reduction: self.longitudinal_force_yaw_arm_reduction,
            lateral_offset: self.lateral_offset,
        }
    }

    /// Return the minimum rolling speed scale [m/s] used by structural dynamics.
    fn standstill_speed(&self) -> f64 {
        self.standstill_speed
    }

    /// Publish carcass translational stiffnesses [N/m] and yaw stiffness [N m/rad] to the corner
    /// bus.
    fn stiffness<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.stiffness::<M>(data);
    }

    /// Update the load-dependent carcass response and cache the modal response needed for the
    /// contact profile.
    fn prepare<M: ModelType>(&self, data: &mut TyreData<M>) -> Self::Prepared<M::Value> {
        self.update_carcass::<M>(data)
    }

    /// Construct the belt displacement and rotation field from the prepared response and the
    /// current bus state.
    fn profile<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        corner: Corner,
        mut prepared: Self::Prepared<M::Value>,
    ) -> BeltProfile<M::Value> {
        prepared.distribute_moment(data.contact_patch_length * M::c(0.5));
        data.k_torsional = self.ring_yaw_stiffness(&prepared);
        self.update_contact_profile::<M>(data, corner, &prepared)
    }

    /// Update rolling relaxation lengths [m] from adhesion and structural stiffness, if the
    /// selected rate law requires it.
    fn update_relaxation_lengths<M: ModelType>(&self, data: &mut TyreData<M>, low_speed_weight: M::Value) {
        super::dynamics::update_lengths::<M>(self, data, low_speed_weight);
    }

    /// Publish the carcass state derivatives [m/s, rad/s] using the shared relaxation law.
    fn dynamics<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.dynamics::<M>(data);
    }
}

/// One-dimensional flexural ring on an explicitly supplied lateral foundation.
#[derive(Debug, Clone, Default)]
pub struct TiberRing {
    shared: StructuralModel,
    lateral_foundation: f64, // [N/m²] prescribed lateral support per circumference length
    bending_rigidity: f64,   // [N m²] in the road plane
    radial_rigidity: f64,    // [N m²] used by Thermos
}

/// Read and validate a strictly positive structural setting.
fn positive_setting(setup: &CornerSetup<'_>, key: &str, default: f64) -> f64 {
    let value = setup.get(key, default);
    assert!(
        value.is_finite() && value > 0.0,
        "tyres.{}.{key} must be positive and finite",
        setup.corner().name()
    );
    value
}

/// The two Arcus input formats select the same ring equations.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ArcusInput {
    Laminate,
    Coefficients,
}

impl ArcusInput {
    /// Resolve the supported Arcus parameter formats to the same flexural-ring inputs.
    fn from_setup(setup: &CornerSetup<'_>) -> Self {
        match setup
            .get_string("arcus.input", "laminate")
            .as_str()
        {
            "laminate" => Self::Laminate,
            "coefficients" => Self::Coefficients,
            mode => panic!(
                "unknown tyres.{}.arcus.input: {mode}. Expected laminate or coefficients",
                setup.corner().name()
            ),
        }
    }
}

impl CrownTiber for TiberRing {
    /// Read the structural parameters for a prescribed unloaded crown.
    fn parametrise_crown<M: ModelType>(&mut self, data: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        self.shared.parametrise::<M>(data, setup);
        self.lateral_foundation = positive_setting(setup, "crown_lateral_foundation", f64::NAN);
        self.shared.k_longitudinal = positive_setting(setup, "k_longitudinal", f64::NAN);
        self.shared.k_lateral_pressure_slope = 0.0;
        self.shared.belt_axial_stiffness_factor = 1.0;
        self.shared.belt_strain_factor = 1.0;

        match ArcusInput::from_setup(setup) {
            ArcusInput::Laminate => {
                let belt = natural::read_ply(setup, "belt");
                let hoop = belt
                    .relaxed_hoop_rigidity()
                    .expect("invalid Arcus belt laminate");
                self.shared.belt_thickness = 2.0 * belt.thickness;
                self.shared.belt_e = hoop / self.shared.belt_thickness;
                self.shared.belt_density = belt.density;
                let factor = positive_setting(
                    setup,
                    "construction.belt.bending_rigidity_factor",
                    1.0,
                );
                assert!(
                    factor <= 1.0,
                    "construction.belt.bending_rigidity_factor must be in (0, 1]"
                );
                self.shared.belt_bending_rigidity_factor = factor;
                self.bending_rigidity = self.shared.belt_bending_rigidity();
                self.radial_rigidity = self.shared.belt_properties().radial_rigidity;
            }
            ArcusInput::Coefficients => {
                let width = positive_setting(setup, "belt_width", f64::NAN);
                let thickness = positive_setting(setup, "belt_thickness", f64::NAN);
                let density = positive_setting(setup, "belt_density", f64::NAN);
                let ei = positive_setting(setup, "arcus.ei", f64::NAN);
                let ea = positive_setting(setup, "arcus.ea", 12.0 * ei / width.powi(2));
                self.shared.belt_width = width;
                self.shared.belt_thickness = thickness;
                self.shared.belt_density = density;
                self.shared.belt_e = ea / (width * thickness);
                self.bending_rigidity = ei;
                self.radial_rigidity = positive_setting(
                    setup,
                    "arcus.radial_ei",
                    ea * thickness.powi(2) / 12.0,
                );
            }
        }
    }
}

impl TiberModel for TiberRing {
    type Prepared<V: Scalar> = RingCompliance<V>;

    /// Return belt width [m], thickness [m], density [kg/m³] and radial bending rigidity [N m²] for
    /// shared submodels.
    fn belt_properties(&self) -> BeltProperties {
        BeltProperties {
            radial_rigidity: self.radial_rigidity,
            ..self.shared.belt_properties()
        }
    }

    /// Return the configured yaw-arm reduction and lateral offset [m].
    fn force_arms(&self) -> ForceArms {
        self.shared.force_arms()
    }

    /// Return the minimum rolling speed scale [m/s] used by structural dynamics.
    fn standstill_speed(&self) -> f64 {
        self.shared.standstill_speed()
    }

    /// Publish carcass translational stiffnesses [N/m] and yaw stiffness [N m/rad] to the corner
    /// bus.
    fn stiffness<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.response::<M>(data);
    }

    /// Update the load-dependent carcass response and cache the modal response needed for the
    /// contact profile.
    fn prepare<M: ModelType>(&self, data: &mut TyreData<M>) -> RingCompliance<M::Value> {
        let ring = self.response::<M>(data);
        data.f_x = data.k_longitudinal * data.dx;
        data.f_y = data.k_lateral_effective * data.dy;
        ring
    }

    /// Construct the belt displacement and rotation field from the prepared response and the
    /// current bus state.
    fn profile<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        corner: Corner,
        ring: RingCompliance<M::Value>,
    ) -> BeltProfile<M::Value> {
        self.shared
            .update_contact_profile::<M>(data, corner, &ring)
    }

    /// Update rolling relaxation lengths [m] from adhesion and structural stiffness, if the
    /// selected rate law requires it.
    fn update_relaxation_lengths<M: ModelType>(&self, data: &mut TyreData<M>, low_speed_weight: M::Value) {
        super::dynamics::update_lengths::<M>(&self.shared, data, low_speed_weight);
    }

    /// Publish the carcass state derivatives [m/s, rad/s] using the shared relaxation law.
    fn dynamics<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.shared.dynamics::<M>(data);
    }
}

impl TiberRing {
    /// Construct the flexural-ring modal response for the current pressure, tension and carcass
    /// state.
    fn response<M: ModelType>(&self, data: &mut TyreData<M>) -> RingCompliance<M::Value> {
        self.shared.publish_spring_stiffnesses::<M>(data);
        let ring = RingCompliance::flexural_ring(
            data.r,
            self.lateral_foundation,
            self.shared
                .belt_tension::<M>(data.inflation_pressure, data.r, data.omega),
            self.bending_rigidity,
        );
        data.k_lateral = M::c(self.shared.lateral_stiffness_scale) / ring.centre;
        data.k_lateral_effective = data.k_lateral;
        data.k_torsional = self.shared.ring_yaw_stiffness(&ring);
        ring
    }
}

/// Prescribed translational and torsional springs with a simple local belt law.
#[derive(Debug, Clone, Default)]
pub struct TiberLumped {
    shared: StructuralModel,
    torsional_stiffness: f64, // [N m/rad] prescribed yaw spring stiffness
    curvature_per_force: f64, // [1/(N m)] positive magnitude of the lateral belt curvature
}

impl CrownTiber for TiberLumped {
    /// Read the structural parameters for a prescribed unloaded crown.
    fn parametrise_crown<M: ModelType>(&mut self, data: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        for key in ["k_lateral", "k_longitudinal", "k_torsional"] {
            let value = setup.get(key, f64::NAN);
            assert!(
                value.is_finite() && value > 0.0,
                "CrownLumped requires a positive {key}"
            );
        }
        self.shared.parametrise::<M>(data, setup);
        self.torsional_stiffness = setup.get("k_torsional", f64::NAN) * self.shared.torsional_stiffness_scale;
        let curvature_per_force = setup.get("belt_curvature_per_force", 0.0);
        assert!(
            curvature_per_force.is_finite() && curvature_per_force >= 0.0,
            "belt_curvature_per_force must be finite and nonnegative"
        );
        self.curvature_per_force = curvature_per_force * self.shared.bending_compliance_scale;
    }
}

impl TiberModel for TiberLumped {
    const HARMONIC_BELT: bool = false;
    type Prepared<V: Scalar> = ();

    /// Return belt width [m], thickness [m], density [kg/m³] and radial bending rigidity [N m²] for
    /// shared submodels.
    fn belt_properties(&self) -> BeltProperties {
        self.shared.belt_properties()
    }

    /// Return the configured yaw-arm reduction and lateral offset [m].
    fn force_arms(&self) -> ForceArms {
        self.shared.force_arms()
    }

    /// Return the minimum rolling speed scale [m/s] used by structural dynamics.
    fn standstill_speed(&self) -> f64 {
        self.shared.standstill_speed
    }

    /// Publish carcass translational stiffnesses [N/m] and yaw stiffness [N m/rad] to the corner
    /// bus.
    fn stiffness<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.shared.publish_spring_stiffnesses::<M>(data);
        data.k_longitudinal = data.k_longitudinal.max(M::c(1e-9));
        data.k_lateral = data.k_lateral.max(M::c(1e-9)) * M::c(self.shared.lateral_stiffness_scale);
        data.k_lateral_effective = data.k_lateral;
        data.k_torsional = M::c(self.torsional_stiffness);
    }

    /// Update the load-dependent carcass response and cache the modal response needed for the
    /// contact profile.
    fn prepare<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.stiffness::<M>(data);
        data.f_x = data.k_longitudinal * data.dx;
        data.f_y = data.k_lateral_effective * data.dy;
    }

    /// Construct the belt displacement and rotation field from the prepared response and the
    /// current bus state.
    fn profile<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        corner: Corner,
        _prepared: (),
    ) -> BeltProfile<M::Value> {
        let half_length = data.contact_patch_length * M::c(0.5); // [m] contact half-chord
        let bending = FourierBending::parabolic(-M::c(self.curvature_per_force) * data.f_y);
        let mut belt = self.shared.belt_profile::<M>(
            BeltInput {
                lateral_deflection: data.dy,
                lateral_stiffness: data.k_lateral,
                belt_tension: M::c(0.0),
                torsional_deflection: data.dtheta,
                lateral_force: data.f_y,
                longitudinal_force: data.f_x,
                camber: if corner.is_left() {
                    data.camber
                } else {
                    -data.camber
                },
                radius: data.r,
                half_length,
                half_width: data.contact_patch_width * M::c(0.5),
            },
            bending,
            data.k_longitudinal,
        );
        belt.slope = belt.slope + data.dtheta;
        let elastic_moment = data.k_torsional * data.dtheta;
        self.shared
            .publish_contact_profile::<M>(data, &belt, half_length, elastic_moment);
        belt
    }

    /// Update rolling relaxation lengths [m] from adhesion and structural stiffness, if the
    /// selected rate law requires it.
    fn update_relaxation_lengths<M: ModelType>(&self, data: &mut TyreData<M>, low_speed_weight: M::Value) {
        super::dynamics::update_lengths::<M>(&self.shared, data, low_speed_weight);
    }

    /// Publish the carcass state derivatives [m/s, rad/s] using the shared relaxation law.
    fn dynamics<M: ModelType>(&self, data: &mut TyreData<M>) {
        self.shared.dynamics::<M>(data);
    }
}

pub use self::TiberLumped as LumpedStructure;
pub use self::TiberModel as StructureModel;
pub use self::TiberRing as FlexuralRingStructure;
