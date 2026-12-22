//! Local frictional dissipation and recoverable tread energy.
//!
//! Computes slip power and tread elastic energy from bristle displacements [m], traction [Pa],
//! panel area [m²] and motion [m/s].

use super::sliding::magnitude;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// Slip distance [m] and dissipated work per unit area [J/m²].
///
/// For a radial return, stress and sliding correction are collinear:
/// W = |tau| * ds. Otherwise W = -tau dot (e_actual - e_trial).
/// The caller converts work to heat flux by dividing by positive transit
/// time and clips negative numerical work before integrating over area.
#[inline(always)]
pub(super) fn sliding_work<M: ModelType>(
    regularized: bool,
    radial_distance: M::Value, // [m] radial projection distance in the return law
    radial_stress: M::Value,   // [Pa] radial return shear traction magnitude
    actual: [M::Value; 2],     // [m] returned tangential bristle displacement
    trial: [M::Value; 2],      // [m] trial sticking displacement before return
    stress: [M::Value; 2],     // [Pa] tangential shear traction
) -> (M::Value, M::Value) {
    let [actual_x, actual_y] = actual;
    let [trial_x, trial_y] = trial;
    let [tau_x, tau_y] = stress;
    if regularized {
        // The stress and sliding correction are collinear.
        (radial_distance, radial_stress * radial_distance)
    } else {
        let slip_x = actual_x - trial_x; // [m] longitudinal sliding increment
        let slip_y = actual_y - trial_y; // [m] lateral sliding increment
        (
            magnitude::<M>(slip_x, slip_y),
            -(tau_x * slip_x + tau_y * slip_y),
        )
    }
}

/// Tangential elastic strain energy per unit area [J/m²].
///
/// U = 0.5 * tau dot e. In compact adhesion, the exact mean for
/// linearly evolving deflection is (G/t)/6 * (|e0|² + e0 dot e1 + |e1|²).
/// Blend with the downstream value using the existing return-map weight.
#[inline(always)]
pub(super) fn tangential_energy<M: ModelType>(
    stress: [M::Value; 2],     // [Pa] tangential shear traction
    actual: [M::Value; 2],     // [m] returned elastic displacement
    previous: [M::Value; 2],   // [m] previous elastic displacement
    shear_stiffness: M::Value, // [N/m³] tread shear stiffness per unit contact area
    compact: bool,
    stick_weight: M::Value, // [-] local adhesion weight
) -> M::Value {
    let [tau_x, tau_y] = stress;
    let [actual_x, actual_y] = actual;
    let [previous_x, previous_y] = previous;
    let c = M::Scalar::from_f64;
    let zero = M::c(0.0);
    // Stored tangential elastic energy, before applying the loss tangent.
    let mut elastic_energy_per_area = M::c(0.5) * (tau_x * actual_x + tau_y * actual_y); // [J/m²] elastic bristle energy density per road area
    if compact && stick_weight > zero {
        // Integrate the quadratic energy of a linearly
        // deflecting element over the sticking interval.
        let entry_squared = previous_x * previous_x + previous_y * previous_y; // [m²] squared entry displacement
        let exit_squared = actual_x * actual_x + actual_y * actual_y; // [m²] squared exit displacement
        let cross = previous_x * actual_x + previous_y * actual_y; // [m²] dot product of entry and exit displacement
        let mean_energy = shear_stiffness * c(1.0 / 6.0) * (entry_squared + cross + exit_squared); // [J/m²] mean sticking energy
        elastic_energy_per_area =
            elastic_energy_per_area + stick_weight * (mean_energy - elastic_energy_per_area);
    }
    elastic_energy_per_area
}

/// Recoverable pressure work per unit area [J/m²].
///
/// U = 0.5 * p * dz, where dz = p_compression / k_compression [m].
/// The membrane stress may be used for compression at lift-off to retain
/// the existing finite compression estimate.
#[inline(always)]
pub(super) fn compression_energy<M: ModelType>(
    normal_pressure: M::Value,      // [Pa] road-normal panel pressure
    compression_pressure: M::Value, // [Pa] pressure used for vertical tread compression
    inverse_stiffness: M::Value,    // [m³/N] inverse tread compression stiffness per unit area
) -> M::Value {
    let vertical_deflection = compression_pressure * inverse_stiffness; // [m] compressive tread displacement
    M::c(0.5) * normal_pressure * vertical_deflection
}

#[cfg(test)]
mod tests {
    use super::*;
    type Fast = fabrica::Passive<f64>;

    /// Regression check: linear sticking energy matches exact quadratic average.
    #[test]
    fn linear_sticking_energy_matches_exact_quadratic_average() {
        // e evolves linearly from 0 to 2 mm; exact mean of e² is endpoint²/3.
        let k = 1.0e8;
        let e = 0.002;
        let value = tangential_energy::<Fast>([k * e, 0.0], [e, 0.0], [0.0, 0.0], k, true, 1.0);
        assert!((value - k * e * e / 6.0).abs() < 1e-12);
        let (distance, work) =
            sliding_work::<Fast>(true, 0.001, 2.0e5, [0.0; 2], [0.0; 2], [0.0; 2]);
        assert_eq!(distance, 0.001);
        assert_eq!(work, 200.0);
    }
}
