//! Trochus — wheel kinematics and wheel/unsprung dynamics.
//!
//! Computes rolling slip from corner velocity [m/s] and spin [rad/s], translates forces and
//! moments to wheel torque, and publishes angular and vertical acceleration on the bus. The
//! vehicle integrates the wheel states.

use super::{parameters::DEFAULT_RADIUS, CornerSetup};
use crate::bus::{Corner, TyreData, VehicleBus};
use fabrica::{Bus, ModelType};
use prodeodiff::Scalar;

/// Wheel and unsprung-mass behaviour for a single corner.
#[derive(Debug)]
pub struct Trochus {
    corner: Corner,
}

impl Trochus {
    /// Construct wheel kinematics/dynamics for the selected corner.
    pub fn new(corner: Corner) -> Self {
        Self { corner }
    }

    /// Return the corner whose wheel data this instance owns.
    pub fn corner(&self) -> Corner {
        self.corner
    }

    /// Read wheel geometry, inertia and unsprung-mass parameters into the corner bus.
    pub(crate) fn parametrise<M: ModelType>(&self, d: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        d.m = M::c(setup.get("m", 25.0).max(1.0e-9));
        d.j = M::c(setup.get("j", 0.8).max(1.0e-9));
        d.r = M::c(setup.get("r", DEFAULT_RADIUS).max(1.0e-6));
        d.toe_static = M::c(setup.get("toe_static", 0.0));
        d.camber_static = M::c(setup.get("camber_static", 0.0));
        d.d_rolling_resistance = M::c(setup.get("d_rolling_resistance", 0.02));
        d.z_static = M::c(setup.get("z_static", -0.02));
    }

    /// Tyre-frame slip from wheel and road velocities.
    /// V_r=omega*R [m/s], sigma_x=V_r-u and sigma_y=v [m/s].
    /// u_safe=sqrt(u²+u_min²), slip=sigma_x/u_safe [-],
    /// alpha=atan(v/u_safe) [rad]. Positive slip produces positive driving
    /// force and positive alpha produces negative lateral force.
    pub(crate) fn kinematics<M: ModelType>(
        &self,
        bus: &mut Bus<VehicleBus<M>>,
        standstill_speed: f64, // [m/s] Lower speed scale for slip and relaxation
    ) {
        let chassis_speed = bus.data().chassis.u; // [m/s] chassis speed for legacy ratio
        let d = bus.data_mut().tyres.at_mut(self.corner);
        let safe_speed = (d.u * d.u + M::c(standstill_speed * standstill_speed)).sqrt(); // [m/s] Regularised longitudinal speed at wheel centre

        let tread_speed = d.omega * d.r; // [m/s] circumferential tread speed
        let chassis_speed_safe = // [m/s] regularized chassis speed
            (chassis_speed * chassis_speed + M::c(standstill_speed * standstill_speed)).sqrt(); // [m/s] diagnostic denominator
        d.r_omega = tread_speed / chassis_speed_safe;
        d.sigma_x = tread_speed - d.u; // [m/s] Positive driving slip velocity
        d.sigma_y = d.v; // [m/s] Lateral motion, positive towards tyre left
        d.u_safe = safe_speed;
        d.sigma_norm =
            (d.sigma_x * d.sigma_x + d.sigma_y * d.sigma_y + M::c(1.0e-18)).sqrt() - M::c(1.0e-9);
        d.r_slip = (tread_speed - d.u) / safe_speed; // [-] Driving slip divided by regularised wheel-centre speed
        d.alpha = (d.v / safe_speed).atan(); // [rad] Positive slip angle gives a restoring lateral force
        let slip_square = d.r_slip * d.r_slip + d.alpha * d.alpha; // [-] sum of squared normalized slips
        d.normalized_total_slip = (slip_square + M::c(1.0e-18)).sqrt() - M::c(1.0e-9);
        let safe_slip_square = slip_square + M::c(1.0e-18); // [-] regularized squared slip magnitude
        d.r_sigma_x = d.r_slip * d.r_slip / safe_slip_square;
        d.r_sigma_y = d.alpha * d.alpha / safe_slip_square;
        d.normalized_r_slip = d.r_slip;
        d.normalized_alpha = d.alpha;
    }

    /// Rolling resistance and overturning moments [N m] about the hub.
    /// M_roll = Fz*d_rr*tanh(omega/omega_scale).
    /// Mx = max(h,0)*Fy + y_cp*Fz. The tyre frame is z up;
    /// h is the loaded radius and y_cp the lateral pressure centre [m].
    pub(crate) fn forces<M: ModelType>(&self, d: &mut TyreData<M>) {
        d.m_rolling = d.f_z * d.d_rolling_resistance * (d.omega / M::c(crate::TURNING)).tanh();
        // With z up, Fy at z = -h and the off-centre Fz both contribute.
        d.m_x = d.r_loaded.max(M::c(0.0)) * d.f_y + d.contact_patch_pressure_centre * d.f_z;
    }

    /// Wheel angular acceleration [rad/s²] from the angular momentum balance:
    /// J*omega_dot = Mdrive+Mbrake-Fx*R_loaded-Mrolling-Mcamber_spin [N m].
    /// Inertia J [kg m²] is regularized near zero.
    pub(crate) fn dynamics<M: ModelType>(&self, d: &mut TyreData<M>) {
        let safe_inertia = (d.j * d.j + M::c(1.0e-18)).sqrt(); // [kg m^2] regularized wheel inertia
        let wheel_moment = // [N m] net torque about wheel axis
            -(d.f_x * d.r_loaded) + d.m_brake + d.m_drive - d.m_rolling - d.m_camber_spin; // [N m] net wheel moment
        d.omega_dot = wheel_moment / safe_inertia;
    }

    /// Unsprung vertical acceleration [m/s²], relative to the chassis.
    /// w_dot = (Fz-Fs-m*g)/m_safe - a_corner. The corner acceleration
    /// includes centripetal and angular-acceleration terms, projected on z.
    /// The external vehicle integrator owns the vertical states.
    pub(crate) fn vertical_dynamics<M: ModelType>(&self, bus: &mut Bus<VehicleBus<M>>) {
        let data = bus.data_mut();
        let chassis = &data.chassis;
        let gravity = data.world.g; // [m/s²] gravitational acceleration
        let w_pitch = chassis.w_pitch; // [rad/s] chassis pitch angular velocity
        let w_roll = chassis.w_roll; // [rad/s] chassis roll angular velocity
        let yaw_rate = chassis.r; // [rad/s] chassis yaw angular velocity
        let w_pitch_dot = chassis.w_pitch_dot; // [rad/s²] chassis pitch angular acceleration
        let w_roll_dot = chassis.w_roll_dot; // [rad/s²] chassis roll angular acceleration
        let w_dot = chassis.w_dot; // [m/s²] unsprung vertical acceleration
        let d = data.tyres.at_mut(self.corner);
        let corner_acceleration = -(w_pitch * (d.z * w_pitch - d.y * yaw_rate)) // [m/s^2] chassis acceleration at suspension corner
            + w_roll * (d.x * yaw_rate - d.z * w_roll)
            - d.x * w_pitch_dot
            + d.y * w_roll_dot
            + w_dot;
        let safe_mass = (d.m * d.m + M::c(1.0e-18)).sqrt(); // [kg] regularized unsprung mass
                                                            // [m/s²] Net unsprung acceleration relative to its moving chassis corner.
        d.w_dot = (crate::world::contact::vertical_reaction(d) - d.f_z_suspension - d.m * gravity)
            / safe_mass
            - corner_acceleration;
    }
}

pub use self::Trochus as WheelModel;

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::Passive;
    type Fast = Passive<f64>;

    /// Regression check: signed slip and moments publish directly to the bus.
    #[test]
    fn signed_slip_and_moments_publish_directly_to_the_bus() {
        let wheel = Trochus::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        bus.data_mut().chassis.u = 10.;
        let d = bus.data_mut().tyres.at_mut(wheel.corner());
        d.u = 10.;
        d.v = 1.;
        d.omega = 40.;
        d.r = 0.3;
        d.f_z = 5000.;
        d.f_y = -1000.;
        d.r_loaded = 0.3;
        d.contact_patch_pressure_centre = 0.01;
        d.d_rolling_resistance = 0.02;

        wheel.kinematics::<Fast>(&mut bus, 0.);
        let d = bus.data_mut().tyres.at_mut(wheel.corner());
        assert!((d.r_slip - 0.2).abs() < 1e-14);
        assert!((d.alpha - 0.1_f64.atan()).abs() < 1e-14);
        wheel.forces::<Fast>(d);
        assert!(d.m_rolling > 0.);
        assert!((d.m_x + 250.).abs() < 1e-10);
    }
}
