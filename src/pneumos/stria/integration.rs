//! Spatial traction-to-force/moment quadrature.
//!
//! Integrates panel traction [Pa] across area [m²] with the signed lateral and longitudinal
//! lever arms [m] to produce forces [N] and moments [N m].

use fabrica::ModelType;
use prodeodiff::Scalar;

/// Geometry of one longitudinal integration panel in the steered tyre frame.
pub(super) struct PanelGeometry<V, S> {
    pub area: V,       // [m²] rib width times panel length
    pub step: V,       // [m] positive panel length
    pub direction: S,  // [-] +1 forward; -1 reverse
    pub downstream: V, // [m] x at the downstream edge
    pub midpoint: V,   // [m] x at the panel centre
    pub rib_center: V, // [m] lateral coordinate in the tyre frame
    pub start_y: V,    // [m] upstream belt lateral offset
    pub end_y: V,      // [m] downstream belt lateral offset
}

/// Panel-integrated loads; moments are kept separate for camber spin.
pub(super) struct PanelLoads<V> {
    pub longitudinal_force: V,  // [N] panel longitudinal force contribution
    pub lateral_force: V,       // [N] panel lateral force contribution
    pub lateral_moment: V,      // [N m] integral of x * tau_y
    pub longitudinal_moment: V, // [N m] integral of y * tau_x
    pub spin_lateral: V,        // [N m] lateral spin contribution
}

/// Integrate traction over a panel.
///
/// F = tau * A [N]; Mz = integral(x*tau_y - y*tau_x) dA [N m].
/// Compact panels blend the downstream stress with the exact linear
/// adhesion average, and include the covariance of linearly varying
/// stress and lever arm (1/12 of the product of their changes).
/// The original downstream quadrature is preserved on the legacy path.
#[inline(always)]
pub(super) fn panel_loads<M: ModelType>(
    geometry: PanelGeometry<M::Value, M::Scalar>,
    stress: [M::Value; 2],     // [Pa] downstream traction
    previous: [M::Value; 2],   // [m] upstream elastic deflection
    shear_stiffness: M::Value, // [N/m³] tread shear stiffness per unit contact area
    stick_weight: M::Value,    // [-] compact adhesion quadrature blend
    compact: bool,
    uniform_mesh: bool,
) -> PanelLoads<M::Value> {
    let PanelGeometry {
        area: sample_area,
        step: step_x,
        direction,
        downstream: x,
        midpoint,
        rib_center,
        start_y,
        end_y,
    } = geometry;
    let [tau_x, tau_y] = stress;
    let [previous_x, previous_y] = previous;
    let c = M::Scalar::from_f64;
    let half = c(0.5);
    let zero = M::c(0.0);
    // Accumulate loads and moments of the actual tread tractions.
    let mut lateral_force = tau_y * sample_area; // [N] lateral resultant force
    let mut longitudinal_force = tau_x * sample_area; // [N] longitudinal resultant force
                                                      // Compact sliding panels use an averaged pressure cap. Use
                                                      // their centre as the lever arm for the panel-average stress.
    let lateral_arm = if compact { midpoint } else { x }; // [m] longitudinal lever arm of lateral traction
    let axial_arm = if compact {
        // [m] lateral lever arm of longitudinal traction
        (start_y + end_y) * half
    } else {
        end_y
    };
    let mut lateral_covariance = zero;
    let mut longitudinal_covariance = zero;
    if compact && stick_weight > zero {
        // The same blended traction drives the force and moment.
        // The covariance accounts for the linear lever arm.
        let weighted_area = stick_weight * sample_area;
        let change_y = (tau_y - shear_stiffness * previous_y) * weighted_area;
        let change_x = (tau_x - shear_stiffness * previous_x) * weighted_area;
        lateral_force = lateral_force - change_y * half;
        longitudinal_force = longitudinal_force - change_x * half;
        lateral_covariance = step_x * direction * change_y * c(1.0 / 12.0);
        longitudinal_covariance = (end_y - start_y) * change_x * c(1.0 / 12.0);
    }
    let lateral_moment = lateral_arm * lateral_force - lateral_covariance; // [N m] aligning moment from lateral traction
    let longitudinal_moment = // [N m] aligning moment from longitudinal traction
        (axial_arm + rib_center) * longitudinal_force + longitudinal_covariance;
    let spin_lateral = if compact || uniform_mesh {
        lateral_moment
    } else {
        midpoint * lateral_force
    };
    PanelLoads {
        longitudinal_force,
        lateral_force,
        lateral_moment,
        longitudinal_moment,
        spin_lateral,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    type Fast = fabrica::Passive<f64>;

    /// Regression check: compact adhesion integrates linear traction and moment.
    #[test]
    fn compact_adhesion_integrates_linear_traction_and_moment() {
        // A 2 m chord of unit width, traversed +1 to -1. Lateral
        // stress ramps from zero to 12 Pa. Integral Fy=12 N, Mz=-4 Nm.
        let loads = panel_loads::<Fast>(
            PanelGeometry {
                area: 2.0,
                step: 2.0,
                direction: 1.0,
                downstream: -1.0,
                midpoint: 0.0,
                rib_center: 0.0,
                start_y: 0.0,
                end_y: 0.0,
            },
            [0.0, 12.0],
            [0.0, 0.0],
            1.0,
            1.0,
            true,
            false,
        );
        assert_eq!(loads.lateral_force, 12.0);
        assert_eq!(loads.lateral_moment, -4.0);
        assert_eq!(loads.longitudinal_force, 0.0);
    }
}
