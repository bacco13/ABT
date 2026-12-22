//! LowSpeed Pacejka reference tyre for the DiL vehicle.
//!
//! A Pacejka curve in each direction, combined by normalising the slips
//! against their peaks, plus the vertical spring and damper and the wheel's
//! own rotation. The brush variants handle low speed through their own
//! transient contact model.

use crate::bus::{Corner, TyreData, VehicleBus};
use crate::{LOW_SPEED, TURNING};
use fabrica::math::minimise;
use fabrica::ConfigurationParser;
use fabrica::{BaseModel, Bus, ModelDescription, ModelType, SubModel};
use prodeodiff::Scalar;

/// Return the speed magnitude [m/s] bounded by the empirical slip-normalization floor.
pub(crate) fn slip_speed_floor<M: ModelType>(speed: M::Value) -> M::Value {
    speed.abs().max(M::c(LOW_SPEED))
}

#[derive(Debug)]
pub struct Lentus {
    corner: Corner,
    aligning_moment_scale: f64, // [-] coefficient of the empirical aligning-moment law
}

impl Lentus {
    /// Create the low-speed empirical tyre for the given wheel corner.
    pub fn new(corner: Corner) -> Self {
        Self {
            corner,
            aligning_moment_scale: 0.0,
        }
    }

    /// Return this tyre’s wheel corner.
    pub fn corner(&self) -> Corner {
        self.corner
    }

    /// Read this corner's parameters, and find where each Pacejka curve peaks.
    pub fn parametrise<M: ModelType>(
        &mut self,
        bus: &mut Bus<VehicleBus<M>>,
        setup: &ConfigurationParser,
    ) {
        let name = self.corner.name();
        let at = |key: &str, default: f64| setup.get(&format!("tyres.{name}.{key}"), default);

        let grip = crate::pneumos::tyre_modifier(setup, "grip");
        let vertical = crate::pneumos::tyre_modifier(setup, "k_vert");
        let (bx, cx, ex, mu0_x) = (
            at("b_x", 10.0),
            at("c_x", 1.9),
            at("e_x", 0.97),
            at("mu0_x", 1.5),
        );
        let (by, cy, ey, mu0_y) = (
            at("b_y", 12.0),
            at("c_y", 1.8),
            at("e_y", 1.0),
            at("mu0_y", 1.6),
        );

        let d = bus.data_mut().tyres.at_mut(self.corner);
        d.m = M::c(at("m", 25.0));
        d.j = M::c(at("j", 0.8));
        d.r = M::c(at("r", 0.355));
        d.toe_static = M::c(at("toe_static", 0.0));
        d.camber_static = M::c(at("camber_static", 0.0));
        d.b_x = M::c(bx);
        d.c_x = M::c(cx);
        d.e_x = M::c(ex);
        d.mu0_x = M::c(mu0_x * grip);
        d.dmu_dz_x = M::c(at("dmu_dz_x", -1e-5) * grip);
        d.b_y = M::c(by);
        d.c_y = M::c(cy);
        d.e_y = M::c(ey);
        d.mu0_y = M::c(mu0_y * grip);
        d.dmu_dz_y = M::c(at("dmu_dz_y", -1e-5) * grip);
        d.d_rolling_resistance = M::c(at("d_rolling_resistance", 2e-2));
        d.z_static = M::c(at("z_static", -0.02));
        d.k_z = M::c(at("k_z", 300_000.0) * vertical);
        d.c_z = M::c(at("c_z", 3_000.0));
        self.aligning_moment_scale = at("trail", 0.0); // [-] historical setup coefficient
        d.r_loaded = M::c(at("r", 0.355));

        // Where each curve peaks. The Python minimises the force itself from
        // zero, which walks to the negative peak and then takes its
        // magnitude; the same magnitude is found here by searching the
        // negative side.
        let peak = |b: f64, c: f64, e: f64, mu: f64| {
            let force = |x: f64| mu * (c * (b * x - e * (b * x - (b * x).atan())).atan()).sin();
            minimise(force, -1.0, 0.0).abs()
        };
        let d = bus.data_mut().tyres.at_mut(self.corner);
        d.r_slip_peak = M::c(peak(bx, cx, ex, mu0_x));
        d.alpha_peak = M::c(peak(by, cy, ey, mu0_y));
    }

    /// Slips, from the rim's velocity and the wheel's speed, each divided by
    /// the forward speed, at least `LOW_SPEED` (defined standing).
    pub fn kinematics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.corner);
        let rolling = d.omega * d.r;
        let ahead = slip_speed_floor::<M>(d.u);
        d.alpha = (d.v / ahead).atan();
        d.r_slip = (rolling - d.u) / ahead;

        // The theoretical slips, which share the stiffness between the two
        // directions (`correct_combined_stiffness`).
        let turning = slip_speed_floor::<M>(rolling);
        d.sigma_x = (d.u - rolling) / turning;
        d.sigma_y = d.v / turning;
        d.sigma_norm = (d.sigma_x * d.sigma_x + d.sigma_y * d.sigma_y)
            .sqrt()
            .max(M::c(1e-12));
        d.r_sigma_x = d.sigma_x.abs() / d.sigma_norm;
        d.r_sigma_y = d.sigma_y.abs() / d.sigma_norm;
    }

    /// The vertical force: the carcass spring, and the damper against the
    /// rate of compression, while the tyre touches the ground; never
    /// pulling.
    pub fn vertical_force<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.corner);
        let zero = M::c(0.0);
        let squash = d.r - d.r_loaded;
        d.contact = if squash > zero { M::c(1.0) } else { zero };
        d.f_z = if squash > zero {
            (squash * d.k_z - d.extending * d.c_z).max(zero)
        } else {
            zero
        };
    }

    /// The Pacejka forces, combined through the normalised slips.
    pub fn forces<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.corner);

        d.mux = d.mu0_x + d.dmu_dz_x * d.f_z;
        d.muy = d.mu0_y + d.dmu_dz_y * d.f_z;

        let slip_ratio = d.r_slip / d.r_slip_peak;
        let slip_angle = d.alpha / d.alpha_peak;
        d.normalized_total_slip = (slip_ratio * slip_ratio + slip_angle * slip_angle)
            .sqrt()
            .max(M::c(1e-12));
        d.normalized_alpha = d.normalized_total_slip * (d.alpha_peak * d.alpha_peak).sqrt();
        d.normalized_r_slip = d.normalized_total_slip * (d.r_slip_peak * d.r_slip_peak).sqrt();

        let magic = |b: M::Value, c: M::Value, e: M::Value, slip: M::Value| {
            let inner = b * slip - e * (b * slip - (b * slip).atan());
            (c * inner.atan()).sin()
        };

        // The share of the combined force each direction takes.
        let share_x = d.r_slip / (d.r_slip_peak * d.r_slip_peak).sqrt() / d.normalized_total_slip;
        let share_y = d.alpha / (d.alpha_peak * d.alpha_peak).sqrt() / d.normalized_total_slip;

        d.f_x = d.mux * d.f_z * magic(d.b_x, d.c_x, d.e_x, d.normalized_r_slip) * share_x;
        d.f_y = -(d.muy * d.f_z * magic(d.b_y, d.c_y, d.e_y, d.normalized_alpha)) * share_y;

        // Empirical aligning moment, evaluated directly from force and slip.
        let deflection = (d.r - d.r_loaded).max(M::c(0.0)); // [m] radial compression
        let arm = (M::c(2.0) * d.r * deflection).sqrt() / M::c(3.0); // [m] geometric moment scale
        let slip = d.normalized_total_slip; // [-] combined slip relative to peak
        d.m_z =
            -d.f_y * M::c(self.aligning_moment_scale) * arm * (M::c(1.0) - slip) * (-slip).exp(); // [N m] direct empirical aligning moment
                                                                                                  // Rolling resistance, fading out as the wheel stops.
        d.m_camber_spin = M::c(0.0);
        d.m_rolling = d.f_z * d.d_rolling_resistance * (d.omega / M::c(TURNING)).tanh();
    }

    /// The local slope of each curve, and the slope at the origin.
    pub fn stiffness<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.corner);

        let term_x = d.b_x * d.normalized_r_slip
            - d.e_x * (d.b_x * d.normalized_r_slip - (d.b_x * d.normalized_r_slip).atan());
        let cos_x = (d.c_x * term_x.atan()).cos();
        let slip_stiffness = d.mux * d.f_z * d.c_x * d.b_x * cos_x / (M::c(1.0) + term_x * term_x);

        let term_y = -(d.b_y * d.normalized_alpha
            - d.e_y * (d.b_y * d.normalized_alpha - (d.b_y * d.normalized_alpha).atan()));
        let cos_y = (d.c_y * term_y.atan()).cos();
        let cornering_stiffness =
            d.muy * d.f_z * d.c_y * d.b_y * cos_y / (M::c(1.0) + term_y * term_y);

        d.local_cornering_stiffness = cornering_stiffness;
        d.local_slip_stiffness = slip_stiffness;
        d.cornering_stiffness = d.b_y * d.c_y * d.muy * d.f_z;
        d.slip_stiffness = d.b_x * d.c_x * d.mux * d.f_z;
        d.cornering_stiffness_ratio = d.local_cornering_stiffness / d.cornering_stiffness;
        d.slip_stiffness_ratio = d.local_slip_stiffness / d.slip_stiffness;
    }

    /// Share the stiffness between the two directions, as the slips are.
    pub fn correct_combined_stiffness<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let d = bus.data_mut().tyres.at_mut(self.corner);
        d.local_cornering_stiffness = d.local_cornering_stiffness * d.r_sigma_y;
        d.cornering_stiffness = d.cornering_stiffness * d.r_sigma_y;
        d.local_slip_stiffness = d.local_slip_stiffness * d.r_sigma_x;
        d.slip_stiffness = d.slip_stiffness * d.r_sigma_x;
    }

    /// What turns the wheel besides its brake: the tyre's force at the
    /// loaded radius, the drive, and rolling resistance (N m).
    pub fn wheel_torque<M: ModelType>(d: &TyreData<M>) -> M::Value {
        -(d.f_x * d.r_loaded) + d.m_drive - d.m_rolling
    }

    /// The unsprung mass's vertical motion, relative to the corner it hangs
    /// from.
    pub fn vertical_dynamics<M: ModelType>(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        let (chassis, g) = {
            let d = bus.data();
            (
                [
                    d.chassis.w_pitch,
                    d.chassis.w_roll,
                    d.chassis.r,
                    d.chassis.w_pitch_dot,
                    d.chassis.w_roll_dot,
                    d.chassis.w_dot,
                ],
                d.world.g,
            )
        };
        let [w_pitch, w_roll, r, w_pitch_dot, w_roll_dot, w_dot] = chassis;

        let d = bus.data_mut().tyres.at_mut(self.corner);
        let corner_acceleration = -(w_pitch * (d.z * w_pitch - d.y * r))
            + w_roll * (d.x * r - d.z * w_roll)
            - d.x * w_pitch_dot
            + d.y * w_roll_dot
            + w_dot;
        d.w_dot = (crate::world::contact::vertical_reaction(d) - d.f_z_suspension - d.m * g) / d.m
            - corner_acceleration;
    }
}

impl BaseModel for Lentus {
    /// Return the legacy model name exposed to the vehicle framework.
    fn name(&self) -> &str {
        "tyre"
    }

    /// Declare the corner state and derivative paths used by the vehicle framework.
    fn description(&self) -> ModelDescription {
        let name = self.corner.name();
        ModelDescription {
            states: vec![
                format!("tyres.{name}.omega"),
                format!("tyres.{name}.z"),
                format!("tyres.{name}.w"),
            ],
            derivatives: vec![
                format!("tyres.{name}.omega_dot"),
                format!("tyres.{name}.w"),
                format!("tyres.{name}.w_dot"),
            ],
            ..Default::default()
        }
    }
}

impl<M: ModelType> SubModel<M, VehicleBus<M>> for Lentus {
    /// Initialise the framework submodel from default setup values.
    fn parametrize(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.parametrise(bus, &ConfigurationParser::new());
    }

    /// The pieces run at different points of the vehicle's step, so the whole
    /// is only used when something asks for it as one.
    fn evaluate(&mut self, bus: &mut Bus<VehicleBus<M>>) {
        self.kinematics(bus);
        self.vertical_force(bus);
        self.forces(bus);
        self.stiffness(bus);
    }
}

/// This corner's data, for a caller that wants to read it directly.
pub fn data<M: ModelType>(bus: &Bus<VehicleBus<M>>, corner: Corner) -> &TyreData<M> {
    bus.data().tyres.at(corner)
}

pub use self::Lentus as Tyre;
