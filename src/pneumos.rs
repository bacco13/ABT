//! Pneumos — the complete bus-based tyre model for one wheel.
//!
//! Owns the component instances and calls Trochus (kinematics), Altus (normal force), Orma
//! (contact patch), Materia (tread properties), Tiber (carcass motion), Stria (traction),
//! Limen (low-speed transition) and Thermos (heat). The vehicle owns state integration; this
//! container evaluates rates and outputs. The variants module only selects component types and
//! their initialisation strategy.
//!
//! In the steered tyre frame +x points forward and +y points left. Positive
//! longitudinal slip means the tread runs faster than the road and produces
//! positive `f_x`; positive slip angle produces negative `f_y`. Forces are in
//! N, moments in N m, lengths in m, and angles in radians.

use crate::bus::{Corner, TyreData, VehicleBus};
use fabrica::{BaseModel, Bus, ConfigurationParser, ModelDescription, ModelType, SubModel};
use orma::ContactPassage;
use prodeodiff::Scalar;
use stria::BrushSettings;

pub mod altus;
mod catalog;
pub mod equilibrium;
mod inline_buffer;
pub mod limen;
pub mod materia;
pub mod natural;
pub mod orma;
mod parameters;
pub mod stria;
pub mod thermos;
pub mod tiber;
pub mod trochus;
mod variants;

// Compatibility paths for existing callers.
pub use self::{
    altus as loaded_radius, limen as low_speed, materia as compound, orma as contact_patch,
    stria as brush, thermos as thermal, tiber as structure, trochus as wheel,
};

pub use crate::{lentus::Lentus, principia::Principia};
pub use altus::{
    Altus, AltusConfigured, AltusModel, AltusShell, AltusSpring, ConfiguredLoadedRadius,
    LoadedRadius, LoadedRadiusModel, ShellRadius, SpringRadius,
};
pub use catalog::PneumosModel;
pub use equilibrium::{EquilibriumError, EquilibriumReport, TyreEquilibriumSolver};
pub use limen::{Limen, LowSpeedContact};
pub use materia::{Compound, Materia};
pub use natural::{NaturalConstruction, NaturalSection};
pub use orma::{
    ConstructionContact, ContactModel, ContactPatch, CrownContact, Orma, OrmaCrown, OrmaModel,
    OrmaShell,
};
pub use stria::{BrushPanel, BrushEnvironment, BrushModel, BrushOutput, Stria, TreadSimInput};
pub use thermos::{ThermalModel, Thermos};
pub use tiber::{
    BeltInput, BeltProfile, CrownTiber, FourierBending, LumpedStructure, RelaxationModel,
    StructuralModel, StructureModel, Tiber, TiberLumped, TiberModel, TiberRing,
};
pub use trochus::{Trochus, WheelModel};
pub use variants::{
    Arcus, Configured, Corona, CrownLumped, Forma, Legacy, NakajimaRing, NaturalShape,
    PneumosVariant, PrescribedCrown, TyreVariant,
};

/// The split primal/tangent kernels apply to first-order arithmetic.
fn primitive_base<M: ModelType>() -> bool {
    matches!(std::any::type_name::<M::Scalar>(), "f64" | "f32")
}

/// Smooth speed scale used at standstill, in m/s.
pub const STANDSTILL_SPEED: f64 = 0.25; // [m/s] smooth minimum speed scale

/// Read a setup-wide, dimensionless tyre multiplier.
pub(crate) fn tyre_modifier(parser: &ConfigurationParser, name: &str) -> f64 {
    let key = format!("tyres.modifiers.{name}");
    let scale = parser.get(&key, 1.0); // [-] validated setup multiplier
    assert!(
        scale.is_finite() && scale > 0.0,
        "{key} must be positive and finite"
    );
    scale
}

/// Explicit corner-scoped access to the repository's configuration parser.
pub struct CornerSetup<'a> {
    parser: &'a ConfigurationParser,
    corner: Corner,
}

impl CornerSetup<'_> {
    /// Return the wheel corner whose data this instance owns on the bus.
    pub fn corner(&self) -> Corner {
        self.corner
    }

    /// Read a per-corner string setting, using the supplied default when absent.
    pub fn get_string(&self, key: &str, default: &str) -> String {
        self.parser.get_string(&self.key(key), default)
    }

    /// Read a corner override, falling back to the common tyre setting and
    /// then the supplied default. Intended for shared strategy selectors.
    pub fn get_shared_string(&self, key: &str, default: &str) -> String {
        let common = self.parser.get_string(&format!("tyres.{key}"), default);
        self.get_string(key, &common)
    }

    /// Read a numeric corner override, falling back to the common tyre
    /// setting and then the supplied default (in the units of the setting).
    pub fn get_shared(&self, key: &str, default: f64) -> f64 {
        let common = self.parser.get(&format!("tyres.{key}"), default);
        self.get(key, common)
    }

    /// Read a positive dimensionless global tyre multiplier.
    pub(crate) fn modifier(&self, name: &str) -> f64 {
        tyre_modifier(self.parser, name)
    }

    /// Read a numeric corner-specific value, in the units of its configuration key.
    pub fn get(&self, key: &str, default: f64) -> f64 {
        self.parser.get(&self.key(key), default)
    }

    /// Build the fully qualified corner setting path.
    fn key(&self, name: &str) -> String {
        format!("tyres.{}.{name}", self.corner.name())
    }
}

/// The composed tyre submodels for one corner.
#[derive(Debug)]
pub struct Pneumos<V: PneumosVariant = Configured> {
    pub wheel: Trochus, // Trochus: wheel spin, slip and unsprung dynamics
    pub loaded_radius: Altus, // Altus: vertical force, damping and loaded radius
    radius_model: V::Radius, // selected vertical elastic law
    vertical_stiffness_scale: f64, // [-] vertical force/stiffness multiplier
    adaptive_brush_mesh: bool, // [-] use adaptive longitudinal panel distribution
    pub contact_patch: V::Contact, // Orma: loaded footprint, pressure and shell flattening
    pub compound: Materia, // Materia: rubber moduli and friction law
    pub brush: Stria, // Stria: one rolling tread passage per rib
    pub low_speed: Limen, // Limen: friction limit and low-speed contact
    pub structural: V::Structure, // Tiber: belt geometry, stiffness and force memory
    pub thermal: Thermos, // Thermos: thermal network and inflation pressure
    natural_section: Option<NaturalSection>, // reference inflated construction, solved at initialization
}

impl Pneumos<Configured> {
    /// Historical constructor using the setup's construction.enabled switch at initialisation.
    pub fn new(corner: Corner) -> Self {
        Self::at_corner(corner)
    }
}

impl<V: PneumosVariant> Pneumos<V> {
    /// Construct the variant selected by the caller's type.
    pub fn at_corner(corner: Corner) -> Self {
        Self {
            wheel: Trochus::new(corner),
            loaded_radius: Altus::default(),
            radius_model: V::Radius::default(),
            vertical_stiffness_scale: 1.0,
            adaptive_brush_mesh: false,
            contact_patch: V::Contact::default(),
            compound: Materia::default(),
            brush: Stria::default(),
            low_speed: Limen::default(),
            structural: V::Structure::default(),
            thermal: Thermos::default(),
            natural_section: None,
        }
    }

    /// Return the wheel corner whose data this instance owns on the bus.
    pub fn corner(&self) -> Corner {
        self.wheel.corner()
    }

    /// The cached inflated section of a construction-parametrised tyre.
    pub fn natural_section(&self) -> Option<&NaturalSection> {
        self.natural_section.as_ref()
    }

    /// Export the pressure-loaded meridional tangent for a reference contact solve.
    /// Use the same configuration as at parametrisation.
    pub fn contact_meridian(
        &self,
        setup: &ConfigurationParser,
    ) -> Result<natural::ContactMeridian, &'static str> {
        let section = self
            .natural_section
            .as_ref()
            .ok_or("construction must be enabled")?;
        let setup = CornerSetup {
            parser: setup,
            corner: self.wheel.corner(),
        };
        NaturalConstruction::from_setup(&setup, self.compound.thickness).contact_meridian(section)
    }

    /// Solve the unloaded rotating shape and export its meridional tangent
    /// for the normal-contact reference. Angular speed is in rad/s.
    pub fn rotating_contact_meridian(
        &self,
        setup: &ConfigurationParser,
        omega: f64, // [rad/s] angular speed
    ) -> Result<(NaturalSection, natural::ContactMeridian), &'static str> {
        let static_section = self
            .natural_section
            .as_ref()
            .ok_or("construction must be enabled")?;
        let setup = CornerSetup {
            parser: setup,
            corner: self.wheel.corner(),
        };
        let construction = NaturalConstruction::from_setup(&setup, self.compound.thickness);
        let section = construction.solve_at_spin(static_section.pressure, omega)?;
        let meridian = construction.contact_meridian_at_spin(&section, omega)?;
        Ok((section, meridian))
    }

    /// Read legacy setup values and the explicit multi-rib brush setup.
    /// Existing vehicle setup keys remain valid; the old longitudinal and
    /// lateral friction values provide defaults when `mu_static` is absent.
    pub fn parametrise<M: ModelType>(
        &mut self,
        bus: &mut Bus<VehicleBus<M>>,
        setup: &ConfigurationParser,
    ) {
        let setup = CornerSetup {
            parser: setup,
            corner: self.wheel.corner(),
        };
        let d = bus.data_mut().tyres.at_mut(self.wheel.corner());

        self.wheel.parametrise::<M>(d, &setup);

        self.compound.parametrise::<M>(d, &setup);
        self.natural_section = V::initialise::<M>(
            &mut self.contact_patch,
            &mut self.structural,
            d,
            &setup,
            self.compound.thickness,
        );
        self.loaded_radius.parametrise::<M>(d, &setup);
        self.vertical_stiffness_scale = setup.modifier("k_vert");
        d.k_z = d.k_z * M::c(self.vertical_stiffness_scale);
        self.radius_model.parametrise(
            &setup,
            self.natural_section.as_ref(),
            self.compound.thickness,
        );
        self.structural.stiffness::<M>(d);
        self.brush.parametrise(&setup);
        self.adaptive_brush_mesh = setup.get("brush_adaptive_mesh", 0.0) >= 0.5;
        self.low_speed.parametrise(&setup);
        self.thermal.parametrise::<M>(
            d,
            &setup,
            self.structural.belt_properties(),
            self.compound.thickness,
            self.natural_section
                .as_ref()
                .map(|section| section.gas_volume),
        );
    }

    /// Slip from local wheel-road velocity and wheel angular speed. A positive
    /// `r_slip` means the tread is faster than the road.
    pub fn kinematics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.wheel
            .kinematics::<M>(bus, self.structural.standstill_speed());
    }

    /// Vertical spring-damper load, including the current corner normal rate.
    pub fn vertical_force<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.wheel.corner());
        let (compression, elastic_force) = self
            .radius_model
            .elastic_response::<M>(d, self.loaded_radius.k_z);
        let elastic_force = elastic_force * M::c(self.vertical_stiffness_scale); // [N] elastic normal reaction before damping
        self.loaded_radius
            .evaluate::<M>(d, (compression, elastic_force));
    }

    /// Membrane area and hexic footprint dimensions, after vertical load.
    pub fn contact_patch<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.contact_patch
            .evaluate::<M>(bus.data_mut().tyres.at_mut(self.wheel.corner()), false);
    }

    /// Prepare the solved footprint after normal force, retaining its pressure passage for the
    /// brush.
    pub(crate) fn prepare_contact<M: ModelType>(
        &self,
        bus: &mut Bus<VehicleBus<M>>,
    ) -> Option<ContactPassage<M::Value>> {
        self.contact_patch
            .evaluate::<M>(bus.data_mut().tyres.at_mut(self.wheel.corner()), true)
    }

    /// Materia stiffness `G/t` corrected by the current patch area.
    pub fn compound<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.compound
            .evaluate::<M>(bus.data_mut().tyres.at_mut(self.wheel.corner()));
    }

    /// TreadSim brush targets and the forces carried by the current
    /// compliant carcass states.
    pub fn forces<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.evaluate_forces(bus, None, None);
    }

    /// Evaluate forces and return the actual integrated rolling-brush panels.
    /// The normal force stage must already have been evaluated on the bus.
    /// No additional traversal is performed by this diagnostic entry point.
    pub fn contact_stresses<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) -> Vec<BrushPanel<M::Value>> {
        let mut samples = Vec::new();
        self.evaluate_forces(bus, None, Some(&mut samples));
        samples
    }

    /// Evaluate the brush, carcass and wheel rates for one tyre state.
    pub fn forces_and_dynamics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.forces_and_dynamics_with_contact(bus, None);
    }

    /// Evaluate the force and rate stages using the already computed contact passage when
    /// available.
    pub(crate) fn forces_and_dynamics_with_contact<M: ModelType>(
        &mut self,
        bus: &mut Bus<VehicleBus<M>>,
        passage: Option<ContactPassage<M::Value>>,
    ) {
        let (loads, moment_arm) = self.evaluate_forces(bus, passage, None); // [N, N m; m] carried Fx, Fy, Mz and yaw arm
        let d = bus.data_mut().tyres.at_mut(self.wheel.corner());
        // The force stage publishes a limited set of contact loads before
        // using the unbounded carcass loads again for the final clamp.
        [d.f_x, d.f_y, d.m_z] = loads;
        self.finish_dynamics(bus, moment_arm);
    }

    /// Run contact deformation, belt sampling, brush traction, relaxation updates, low-speed limits
    /// and heat transfer once, using the corner bus.
    fn evaluate_forces<M: ModelType>(
        &mut self,
        bus: &mut Bus<VehicleBus<M>>,
        passage: Option<ContactPassage<M::Value>>,
        samples: Option<&mut Vec<BrushPanel<M::Value>>>,
    ) -> ([M::Value; 3], M::Value) {
        let data = bus.data_mut();
        let ambient = data.world.ambient_temperature; // [K] ambient air temperature
        let road = data.world.ground_temperature; // [K] road surface temperature
        let vehicle_mass = data.chassis.m_tot; // [kg] total mass for the low-speed contact damping scale
        let d = data.tyres.at_mut(self.wheel.corner());
        // Orma: obtain the actual normal-load footprint and pressure passage.
        let passage = self.contact_patch.force_passage::<M>(d, passage);
        // Tiber: carried carcass loads and the corresponding structural compliance.
        let prepared = self.structural.prepare::<M>(d);
        let belt_properties = self.structural.belt_properties();
        let belt_width = belt_properties.width; // [m] full belt width passed to Orma and Stria
        let passage = self
            .contact_patch
            .deform::<M>(d, passage, &self.compound, belt_width);
        let belt = self
            .structural
            .profile::<M>(d, self.wheel.corner(), prepared);
        self.contact_patch.pressure_centre::<M>(d, &passage);
        let loads = [d.f_x, d.f_y, d.m_z]; // [N, N m] carried Fx, Fy and Mz before the low-speed limit
        // Stria: integrate the rolling tread traction once, including shell flattening.
        let mut heat = self.brush.forces::<M, V::Structure, V::Contact>(
            d,
            belt,
            self.brush_settings(),
            &passage,
            belt_width,
            self.thermal.contact_flash(),
            samples,
        );
        // The stiffness ratio must be available to every Limen operation
        // (target blending, energy guard and heat) as well as Tiber dynamics.
        self.structural
            .update_relaxation_lengths::<M>(d, self.low_speed.weight::<M>(d.omega * d.r));
        if (d.omega * d.r).abs() <= M::c(parameters::PASSAGE_SPEED_EPSILON) {
            d.friction_capacity = self.low_speed.stationary_capacity::<M, V::Contact>(
                d,
                &self.compound,
                &passage,
                belt,
                self.brush.tread_segments,
                self.contact_patch.longitudinal_pressure(),
                belt_width,
            );
            if d.f_z > M::c(0.0) {
                // The passage has no samples at rest; expose the effective
                // capacity per normal load instead of a misleading zero mu.
                d.mux = d.friction_capacity / d.f_z;
                d.muy = d.mux;
            }
        }
        let moment_arm = self.structural.force_arms().moment_arm(&belt); // [m] longitudinal-force arm in Mz
        let limit = d.friction_capacity; // [N] integrated local contact capacity
        let force_scale = self // [-] low-speed combined-force limit multiplier
            .low_speed
            .limit_output::<M>(d, limit, moment_arm, vehicle_mass); // [-] applied low-speed force scale
                                                                    // The stationary law has no resolved spin couple. Use the same
                                                                    // rolling-passage share in the wheel equation and energy balance.
        d.m_camber_spin = d.m_camber_spin * (M::c(1.0) - self.low_speed.weight::<M>(d.omega * d.r));
        self.low_speed.blend_target::<M>(d, limit, force_scale);
        self.low_speed.guard_energy::<M>(d);
        self.low_speed.blend_heat::<M>(d, &mut heat);
        self.wheel.forces::<M>(d);
        // Consume contact heat in the same evaluation, without carrying a
        // separate array of fluxes on the vehicle bus.
        self.thermal
            .dynamics::<M>(d, heat, ambient, road, belt_properties);
        (loads, moment_arm)
    }

    /// Collect compound and pressure law references plus the selected mesh and moment-arm settings
    /// for Stria.
    fn brush_settings(&self) -> BrushSettings<'_> {
        let arms = self.structural.force_arms();
        BrushSettings {
            compound: &self.compound,
            pressure: self.contact_patch.longitudinal_pressure(),
            adaptive_mesh: self.adaptive_brush_mesh,
            yaw_arm_reduction: arms.yaw_reduction,
            lateral_offset: arms.lateral_offset,
        }
    }

    /// Refresh the structural stiffnesses. The brush derives tread
    /// stiffness from each rib's current storage modulus during passage.
    pub fn stiffness<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.structural
            .stiffness::<M>(bus.data_mut().tyres.at_mut(self.wheel.corner()));
    }

    /// Structural force/moment states, their relaxation derivatives, and
    /// wheel angular acceleration. No state is integrated inside the tyre.
    pub fn dynamics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.wheel.corner());
        let prepared = self.structural.prepare::<M>(d);
        let belt = self
            .structural
            .profile::<M>(d, self.wheel.corner(), prepared);
        let moment_arm = self.structural.force_arms().moment_arm(&belt); // [m] longitudinal-force arm in Mz
        self.finish_dynamics(bus, moment_arm);
    }

    /// Publish carcass and wheel state derivatives, with the final friction-limit correction.
    fn finish_dynamics<M: ModelType>(
        &mut self,
        bus: &mut Bus<VehicleBus<M>>,
        moment_arm: M::Value, // [m] longitudinal-force yaw lever arm
    ) {
        let vehicle_mass = bus.data().chassis.m_tot; // [kg] total vehicle mass
        let d = bus.data_mut().tyres.at_mut(self.wheel.corner());
        self.structural.dynamics::<M>(d);
        let limit = d.friction_capacity; // [N] integrated friction capacity
        self.low_speed
            .limit_output::<M>(d, limit, moment_arm, vehicle_mass);
        self.wheel.forces::<M>(d);

        self.wheel.dynamics::<M>(d);
    }

    /// Unsprung vertical motion relative to its suspension corner.
    pub fn vertical_dynamics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.wheel.vertical_dynamics::<M>(bus);
    }
}

impl<V: PneumosVariant> BaseModel for Pneumos<V> {
    /// Return the historical model name used by the vehicle framework.
    fn name(&self) -> &str {
        "tyre"
    }

    /// Declare the corner state and derivative bus paths, including the thermal nodes.
    fn description(&self) -> ModelDescription {
        let name = self.wheel.corner().name();
        let mut description = ModelDescription {
            states: [
                format!("tyres.{name}.omega"),
                format!("tyres.{name}.z"),
                format!("tyres.{name}.w"),
                format!("tyres.{name}.dy"),
                format!("tyres.{name}.dx"),
                format!("tyres.{name}.dtheta"),
            ]
            .into_iter()
            .collect(),
            derivatives: [
                format!("tyres.{name}.omega_dot"),
                format!("tyres.{name}.w"),
                format!("tyres.{name}.w_dot"),
                format!("tyres.{name}.dy_dot"),
                format!("tyres.{name}.dx_dot"),
                format!("tyres.{name}.dtheta_dot"),
            ]
            .into_iter()
            .collect(),
            ..Default::default()
        };
        Thermos::describe(name, &mut description);
        description
    }
}

impl<M: ModelType, V: PneumosVariant> SubModel<M, VehicleBus<M>> for Pneumos<V> {
    /// Initialise the framework submodel using default configuration values.
    fn parametrize(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.parametrise(bus, &ConfigurationParser::new());
    }

    /// Evaluate kinematics, normal load, contact, material, force/heat, and wheel rates in
    /// dependency order.
    fn evaluate(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.kinematics(bus); // Trochus: wheel speed, slip and camber
        self.vertical_force(bus); // Altus: loaded radius, compression and Fz
        let passage = self.prepare_contact(bus); // Orma: footprint and pressure
        self.compound(bus); // Materia: tread stiffness on the contact area
        self.forces_and_dynamics_with_contact(bus, passage); // Tiber, Stria, Limen, Thermos
        self.vertical_dynamics(bus); // Trochus: unsprung acceleration
    }
}

/// A corner's bus data for callers that need a read-only view.
pub fn data<M: ModelType>(bus: &Bus<VehicleBus<M>>, corner: Corner) -> &TyreData<M> {
    bus.data().tyres.at(corner)
}

pub use self::Pneumos as Tyre;
