//! Distribution of mechanically generated power into the thermal mesh.

use prodeodiff::Scalar;

use super::{BELT_LAYERS, RUBBER_LAYERS, WIDTH};

/// Contact powers and footprint area mapped to the thermal columns.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ContactHeat<V> {
    pub(crate) q_friction: [V; WIDTH], // [W] friction dissipation at the road interface
    pub(crate) q_rubber_hyst: [V; WIDTH], // [W] internal rubber hysteresis
    pub(crate) area: [V; WIDTH],       // [m²] road contact area per fixed column
}

impl<V: Scalar> ContactHeat<V> {
    pub(crate) fn zero() -> Self {
        Self {
            q_friction: [V::ZERO; WIDTH],
            q_rubber_hyst: [V::ZERO; WIDTH],
            area: [V::ZERO; WIDTH],
        }
    }
}

/// Mechanical inputs to the belt hysteresis law, independent of the bus.
pub(super) struct BeltMotion<V> {
    pub longitudinal_force: V,      // [N]
    pub lateral_force: V,           // [N]
    pub longitudinal_deflection: V, // [m]
    pub lateral_deflection: V,      // [m]
    pub yaw_stiffness: V,           // [N m/rad]
    pub yaw_deflection: V,          // [rad]
    pub radius: V,                  // [m]
    pub chord_length: V,            // [m]
    pub angular_speed: V,           // [rad/s]
}

#[derive(Debug)]
pub(super) struct HeatSources {
    pub friction_to_tyre: f64, // [-] fraction of interface friction entering rubber
    pub belt_loss_tangent: f64, // [-] belt/carcass loss tangent
}

impl HeatSources {
    /// Q_tyre=eta*Q_interface [W], partition of frictional dissipation.
    pub(super) fn surface_friction<V: Scalar>(&self, interface_power: V) -> V {
        V::from_f64(self.friction_to_tyre) * interface_power
    }

    /// Distribute each column's rubber dissipation uniformly in depth [W].
    pub(super) fn rubber_hysteresis_per_cell<V: Scalar>(&self, column_power: V) -> V {
        column_power / V::from_f64(RUBBER_LAYERS as f64)
    }

    /// Belt hysteresis power per thermal cell [W].
    /// U=0.5*(Fx*dx+Fy*dy+Ktheta*theta²)+0.5*radial_EI*L/R² [J].
    /// Q=loss_tangent*|omega|*max(U,0), distributed equally over belt cells.
    /// This is a lumped loss estimate, not a resolved cyclic strain history.
    pub(super) fn belt_hysteresis_per_cell<V: Scalar>(
        &self,
        motion: &BeltMotion<V>,
        radial_rigidity: f64, // [N m²]
    ) -> V {
        let structural_energy = V::from_f64(0.5)
            * (motion.longitudinal_force * motion.longitudinal_deflection
                + motion.lateral_force * motion.lateral_deflection
                + motion.yaw_stiffness * motion.yaw_deflection * motion.yaw_deflection); // [J]
        let radius = motion.radius.max(V::from_f64(1e-6));
        let flattening_energy =
            V::from_f64(0.5 * radial_rigidity) * motion.chord_length / (radius * radius); // [J]
        let power = V::from_f64(self.belt_loss_tangent)
            * motion.angular_speed.abs()
            * (structural_energy + flattening_energy).max(V::ZERO);
        power / V::from_f64((WIDTH * BELT_LAYERS) as f64)
    }
}
