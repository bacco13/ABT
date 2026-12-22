//! Data bus for stand-alone Pneumos tyre models.
//!
//! Keep the existing tyre paths and minimal hub/environment inputs.
//! No chassis, engine, suspension or driveline dynamics are implemented here.

use crate::pneumos::thermal::{CELSIUS_ZERO_K, TREAD_NODES};
use fabrica::{DeriveBusData, ModelType};

/// Which corner. The order is the Python enum's: FL, FR, RL, RR.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Corner {
    FrontLeft,
    FrontRight,
    RearLeft,
    RearRight,
}

impl Corner {
    pub const EACH: [Corner; 4] = [
        Corner::FrontLeft,
        Corner::FrontRight,
        Corner::RearLeft,
        Corner::RearRight,
    ];

    /// The name a bus path and a setup file use.
    pub fn name(self) -> &'static str {
        match self {
            Corner::FrontLeft => "fl",
            Corner::FrontRight => "fr",
            Corner::RearLeft => "rl",
            Corner::RearRight => "rr",
        }
    }

    /// Return whether the wheel belongs to the front axle.
    pub fn is_front(self) -> bool {
        matches!(self, Corner::FrontLeft | Corner::FrontRight)
    }

    /// Return whether the wheel is on the left side.
    pub fn is_left(self) -> bool {
        matches!(self, Corner::FrontLeft | Corner::RearLeft)
    }
}

#[derive(Debug, DeriveBusData)]
pub struct WorldData<M: ModelType> {
    /// Gravity.
    pub g: M::Value,
    /// Air density.
    pub rho: M::Value,
    pub ambient_temperature: M::Value, // [K] surrounding air temperature
    pub ground_temperature: M::Value,  // [K] road temperature
}

impl<M: ModelType> Default for WorldData<M> {
    /// Initialize the default world parameters and environmental temperatures.
    fn default() -> Self {
        Self {
            g: M::Value::default(),
            rho: M::Value::default(),
            ambient_temperature: M::c(CELSIUS_ZERO_K + 20.0),
            ground_temperature: M::c(CELSIUS_ZERO_K + 20.0),
        }
    }
}

#[derive(Debug, Default, DeriveBusData)]
pub struct TyreThermalData<M: ModelType> {
    pub t: [M::Value; TREAD_NODES],     // [K] depth-major rubber and belt states
    pub t_dot: [M::Value; TREAD_NODES], // [K/s] depth-major temperature rates
    pub gas_temperature: M::Value,      // [K] cavity gas state
    pub gas_temperature_dot: M::Value,  // [K/s] cavity gas rate
    pub rim_temperature: M::Value,      // [K] rim state
    pub rim_temperature_dot: M::Value,  // [K/s] rim rate
    /// Area-mean local surface rise at the entries of rolling contact panels [K].
    pub contact_mean_temperature_rise: M::Value, // [K] Area-mean local surface rise at the entries of rolling contact panels
    /// Maximum local surface rise over all rib passages [K].
    pub contact_peak_temperature_rise: M::Value, // [K] Maximum local surface rise over all rib passages
}

/// Hub/body boundary inputs needed by the tyre laws (not a vehicle model).
#[derive(Debug, Default, DeriveBusData)]
pub struct ChassisData<M: ModelType> {
    pub u: M::Value,           // [m/s] longitudinal chassis speed
    pub v: M::Value,           // [m/s] lateral chassis speed
    pub w: M::Value,           // [m/s] vertical chassis speed
    pub m_tot: M::Value,       // [kg] mass used for low-speed damping scale
    pub w_roll: M::Value,      // [rad/s] roll rate
    pub w_pitch: M::Value,     // [rad/s] pitch rate
    pub r: M::Value,           // [rad/s] yaw rate
    pub w_dot: M::Value,       // [m/s²] vertical acceleration
    pub w_roll_dot: M::Value,  // [rad/s²] roll acceleration
    pub w_pitch_dot: M::Value, // [rad/s²] pitch acceleration
}

pub(crate) const CACHED_CONTACT_RIBS: usize = 16;

#[derive(Debug, Default, DeriveBusData)]
pub struct TyreData<M: ModelType> {
    // Parameters.
    pub m: M::Value,             // [kg] unsprung mass
    pub j: M::Value,             // [kg m^2] wheel rotational inertia
    pub r: M::Value,             // [m] unloaded radius R0
    pub toe_static: M::Value,    // [rad] static toe angle
    pub camber_static: M::Value, // [rad] static camber angle

    // Pacejka.
    pub b_x: M::Value,                  // [-] legacy longitudinal shape factor
    pub c_x: M::Value,                  // [-] legacy longitudinal shape factor
    pub e_x: M::Value,                  // [-] legacy longitudinal curvature factor
    pub mu0_x: M::Value,                // [-] legacy longitudinal friction coefficient
    pub dmu_dz_x: M::Value,             // [1/N] legacy longitudinal friction load gradient
    pub b_y: M::Value,                  // [1/rad] legacy lateral shape factor
    pub c_y: M::Value,                  // [-] legacy lateral shape factor
    pub e_y: M::Value,                  // [-] legacy lateral curvature factor
    pub mu0_y: M::Value,                // [-] legacy lateral friction coefficient
    pub dmu_dz_y: M::Value,             // [1/N] legacy lateral friction load gradient
    pub d_rolling_resistance: M::Value, // [m] rolling resistance moment arm
    pub k_z: M::Value,                  // [N/m] vertical stiffness
    pub c_z: M::Value,                  // [N s/m] vertical damping
    pub z_static: M::Value,             // [m] static suspension reference
    pub contact: M::Value,              // [-] contact indicator

    // Ground plane under this wheel in world coordinates.
    pub ground_x: M::Value,   // [m] ground-plane reference world X
    pub ground_y: M::Value,   // [m] ground-plane reference world Y
    pub ground_z: M::Value,   // [m] effective road height
    pub ground_n_x: M::Value, // [-] world X component of the unit road normal
    pub ground_n_y: M::Value, // [-] world Y component of the unit road normal
    pub ground_n_z: M::Value, // [-] world Z component of the unit road normal
    /// [-] Optional internally evaluated road profile is active.
    pub ground_profile: M::Value,
    /// [m/m] Derivative of effective elevation, distinct from tandem slope.
    pub ground_height_gradient_x: M::Value,
    /// [m/m] Effective elevation derivative in world Y.
    pub ground_height_gradient_y: M::Value,
    /// [m/rad] Derivative of effective elevation with wheel heading.
    pub ground_heading_gradient: M::Value,

    /// [-] Longitudinal and lateral unit tangents of the effective road,
    /// in the chassis yaw frame. Used only for internally generated planes.
    pub road_tangent_x: [M::Value; 3],
    pub road_tangent_y: [M::Value; 3],
    /// [N] Contact reaction in body yaw axes (X forward, Y left, Z upward).
    pub f_contact_body: [M::Value; 3],
    /// [N m] Aligning torque projected onto the global vertical axis.
    pub m_aligning_body_z: M::Value,

    // Rim kinematics.
    pub steer: M::Value,     // [rad] tyre steer angle
    pub u: M::Value,         // [m/s] longitudinal wheel-centre velocity
    pub v: M::Value,         // [m/s] lateral wheel-centre velocity
    pub omega: M::Value,     // [rad/s] integrated wheel angular velocity
    pub omega_dot: M::Value, // [rad/s^2] wheel angular acceleration
    /// Derived wheel-speed ratio `R0 * omega / sqrt(chassis.u^2 + u_min^2)`.
    pub r_omega: M::Value, // [-] diagnostic wheel-speed ratio
    /// Derivative of the regularized diagnostic ratio (1/s).
    pub r_omega_dot: M::Value, // [1/s] diagnostic wheel-speed ratio derivative
    pub sigma_x: M::Value,   // [m/s] undeformed tread speed minus wheel-centre speed
    pub sigma_y: M::Value,   // [m/s] lateral wheel velocity
    pub sigma_norm: M::Value, // [m/s] slip velocity magnitude
    pub normalized_total_slip: M::Value, // [-] magnitude of the normalized slips
    pub r_sigma_x: M::Value, // [-] longitudinal share of squared normalized slip
    pub r_sigma_y: M::Value, // [-] lateral share of squared normalized slip
    pub alpha_peak: M::Value, // [rad] legacy peak slip angle
    pub r_slip_peak: M::Value, // [-] legacy peak slip ratio
    pub r_slip: M::Value,    // [-] longitudinal slip ratio
    pub alpha: M::Value,     // [rad] lateral slip angle
    pub normalized_r_slip: M::Value, // [-] normalized longitudinal slip
    pub normalized_alpha: M::Value, // [rad] normalized lateral slip angle
    pub camber: M::Value,    // [rad] tyre camber
    pub x: M::Value,         // [m] corner longitudinal position
    pub y: M::Value,         // [m] corner lateral position
    pub z: M::Value,         // [m] unsprung vertical displacement
    pub w: M::Value,         // [m/s] unsprung vertical velocity
    pub w_corner: M::Value,  // [m/s] suspension corner vertical velocity
    pub w_dot: M::Value,     // [m/s^2] unsprung vertical acceleration

    // Deflection.
    /// Tyre compression, `R0 - r_loaded` (m; positive in compression).
    pub dz: M::Value, // [m] tyre compression
    /// Compression rate including corner vertical velocity (m/s).
    pub dz_dot: M::Value, // [m/s] tyre compression rate
    pub r_loaded: M::Value, // [m] loaded tyre radius

    // Forces and moments.
    // APPROXIMATION: These are model-dependent effective slip-stiffness
    // diagnostics, not the local tread constitutive stiffness or exact
    // operating-point force derivatives. The complex tyre uses the same
    // full-adhesion estimate for both directions and their references.
    pub local_cornering_stiffness: M::Value, // [N/rad] estimated lateral slip stiffness
    pub local_slip_stiffness: M::Value,      // [N] estimated longitudinal slip stiffness
    pub cornering_stiffness: M::Value,       // [N/rad] model-specific lateral reference
    pub slip_stiffness: M::Value,            // [N] model-specific longitudinal reference
    pub cornering_stiffness_ratio: M::Value, // [-] diagnostic lateral estimate/reference
    pub slip_stiffness_ratio: M::Value,      // [-] diagnostic longitudinal estimate/reference
    pub m_drive: M::Value,                   // [N m] drive moment
    pub m_brake: M::Value,                   // [N m] brake moment
    pub f_x: M::Value,                       // [N] longitudinal tyre force
    pub f_y: M::Value,                       // [N] lateral tyre force
    pub f_z: M::Value,                       // [N] normal tyre force
    pub m_z: M::Value,                       // [N m] aligning moment
    pub m_x: M::Value,                       // [N m] overturning moment about the hub
    /// Resisting wheel-axis torque from the two camber-spin slip gradients [N m].
    pub m_camber_spin: M::Value, // [N m] Resisting wheel-axis torque from the two camber-spin slip gradients
    pub m_rolling: M::Value,                 // [N m] rolling resistance moment
    pub mux: M::Value,                       // [-] effective longitudinal friction coefficient
    pub muy: M::Value,                       // [-] effective lateral friction coefficient
    /// Pressure-weighted friction coefficient on sliding tread panels.
    pub mu_sliding: M::Value, // [-] load-weighted friction on sliding panels
    /// Fraction of the tread passage's normal load carried by sliding panels.
    pub sliding_load_fraction: M::Value, // [-] normal-load fraction on sliding panels
    /// Full-adhesion-stiffness-weighted sticking-length fraction [-].
    /// Zero in a fully sliding or inactive passage; one in full adhesion.
    pub sticking_length_fraction: M::Value,
    pub f_z_suspension: M::Value, // [N] suspension force at the wheel

    // Inflation and contact patch.
    pub inflation_pressure: M::Value,     // [Pa] tyre inflation gauge pressure
    pub inflation_pressure_dot: M::Value, // [Pa/s] pressure rate at fixed gas mass and volume
    pub thermal: TyreThermalData<M>,
    /// Evaluated contact-patch width divided by its centreline length.
    pub aspect_ratio: M::Value, // [-] contact patch width / length
    pub contact_patch_ring_depth: M::Value, // [m] normal approach used by the optional contact models
    pub contact_patch_area: M::Value,       // [m^2] contact patch area
    /// Full contact-patch length along the tread centreline (m).
    pub contact_patch_length: M::Value, // [m] full patch length
    /// Centreline chord before the carcass-force-dependent shell roll [m].
    pub contact_patch_length_unrolled: M::Value, // [m] Centreline chord before the carcass-force-dependent shell roll
    /// Contact-patch width across the tyre (m).
    pub contact_patch_width: M::Value, // [m] patch width
    /// Road-normal gap slope caused by transmitted lateral shear [rad].
    pub contact_patch_shear_roll: M::Value, // [rad] Road-normal gap slope caused by transmitted lateral shear
    /// Widthwise slope of shell displacement under normal and shear loading [rad].
    pub contact_patch_shell_roll: M::Value, // [rad] Widthwise slope of shell displacement under normal and shear loading
    /// Lateral position of the normal force relative to the hub [m].
    pub contact_patch_pressure_centre: M::Value, // [m] Lateral position of the normal force relative to the hub
    /// Projected normal forces [N], cached for up to 16 active ribs.
    pub projected_rib_loads: [M::Value; CACHED_CONTACT_RIBS],
    /// Compound shear modulus `G` (Pa).
    pub compound_shear_modulus: M::Value, // [Pa] compound shear modulus
    /// Compound thickness (m).
    pub compound_thickness: M::Value, // [m] tread compound thickness
    /// Contact-patch tangential stiffness, `(G / t) * area` (N/m).
    pub tangential_stiffness: M::Value, // [N/m] area-integrated compound shear stiffness

    // Compound.
    pub mu_static: M::Value, // [-] static friction coefficient

    // Compliant carcass and transient response.
    /// Lateral point-load stiffness without belt tension (N/m).
    pub k_lateral: M::Value, // [N/m] zero-tension lateral stiffness
    pub k_lateral_effective: M::Value, // [N/m] lateral stiffness including belt tension
    /// Longitudinal carcass stiffness (N/m).
    pub k_longitudinal: M::Value, // [N/m] effective longitudinal force/state stiffness
    /// Torsional carcass stiffness (N m/rad).
    pub k_torsional: M::Value, // [N m/rad] torsional carcass stiffness
    /// Internal relaxation-rate lengths [m]. For the stiffness-ratio law
    /// these are C_brush/K, not measured coupled force-response lengths.
    pub relaxation_length_lateral: M::Value, // [m] lateral relaxation length
    pub relaxation_length_longitudinal: M::Value, // [m] longitudinal relaxation length
    pub relaxation_length_torsional: M::Value, // [m] torsional relaxation length
    /// Smoothed local forward speed used for relaxation (m/s).
    pub u_safe: M::Value, // [m/s] smooth speed scale
    /// Lateral and longitudinal carcass deflection (m); torsion (rad).
    pub dy: M::Value, // [m] lateral carcass deflection
    pub dx: M::Value,                  // [m] longitudinal carcass deflection
    pub dtheta: M::Value,              // [rad] carcass torsion
    /// State derivatives: m/s for `dy_dot`/`dx_dot`, rad/s for `dtheta_dot`.
    pub dy_dot: M::Value, // [m/s] lateral carcass deflection derivative
    pub dx_dot: M::Value,              // [m/s] longitudinal carcass deflection derivative
    pub dtheta_dot: M::Value,          // [rad/s] torsion derivative
    /// Instantaneous tread-passage force targets (N) and moment target (N m).
    pub f_x_brush: M::Value, // [N] longitudinal brush force target
    pub f_y_brush: M::Value,           // [N] lateral brush force target
    pub friction_capacity: M::Value,   // [N] integrated local mu*p capacity shared by brush and force limiter
    pub m_z_brush: M::Value,           // [N m] brush aligning moment target
    pub m_z_yaw_brush: M::Value,       // [N m] TreadSim Mzprime driving carcass yaw

    // Belt / structural deflections.
    pub belt_deflection_lateral: M::Value, // [m] lateral belt deflection at patch center
    /// Fy-driven centre displacement relative to either patch edge (m).
    pub belt_bending_deflection_lateral: M::Value, // [m] centre-to-edge beam bend under Fy
    pub belt_deflection_longitudinal: M::Value, // [m] longitudinal belt deflection
    pub belt_deflection_torsional: M::Value, // [rad] belt torsion
    pub ground_rise: M::Value,             // [m/s] local ground rise under the moving wheel
    pub extending: M::Value,               // [m/s] wheel vertical speed relative to ground
    pub hub_x: M::Value,
    pub hub_y: M::Value,
    pub hub_z: M::Value,
    pub m_kingpin: M::Value, // [N m] steering moment
}

/// The four corners, named as the Python list is indexed.
///
/// Field names would be `fl`, `fr` and so on in Rust; the bus names are
/// given explicitly so the paths — and therefore any setup file — match the
/// Python model exactly.
#[derive(Debug, Default, DeriveBusData)]
pub struct Corners<M: ModelType> {
    #[bus(name = "fl")]
    pub fl: TyreData<M>,
    #[bus(name = "fr")]
    pub fr: TyreData<M>,
    #[bus(name = "rl")]
    pub rl: TyreData<M>,
    #[bus(name = "rr")]
    pub rr: TyreData<M>,
}

impl<M: ModelType> Corners<M> {
    /// One corner, by name.
    pub fn at(&self, corner: Corner) -> &TyreData<M> {
        match corner {
            Corner::FrontLeft => &self.fl,
            Corner::FrontRight => &self.fr,
            Corner::RearLeft => &self.rl,
            Corner::RearRight => &self.rr,
        }
    }

    /// Borrow the tyre data for the requested corner mutably.
    pub fn at_mut(&mut self, corner: Corner) -> &mut TyreData<M> {
        match corner {
            Corner::FrontLeft => &mut self.fl,
            Corner::FrontRight => &mut self.fr,
            Corner::RearLeft => &mut self.rl,
            Corner::RearRight => &mut self.rr,
        }
    }
}

/// Everything, under one root.
#[derive(Debug, Default, DeriveBusData)]
pub struct VehicleBus<M: ModelType> {
    pub world: WorldData<M>,
    pub chassis: ChassisData<M>,
    pub tyres: Corners<M>,
}
