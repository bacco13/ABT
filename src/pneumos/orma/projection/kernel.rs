//! Analytic pressure-chord spectrum and angle derivative.
//!
//! Computes normalised Fourier integrals for the pressure profile, including a short-chord
//! expansion to avoid cancellation. Chord half-angle is in rad, harmonic indices and transform
//! weights are dimensionless.

use super::{small_chord_transform, MODES};
use prodeodiff::Scalar;

pub(super) type Spectrum = [[f64; 3]; MODES + 1];

/// Fixed factors for the inverse powers of z = mode * angle.
pub(super) const MODE_FACTORS: [[f64; 2]; MODES + 2] = {
    let mut factors = [[0.0; 2]; MODES + 2];
    let mut mode = 1;
    while mode < factors.len() {
        let n = mode as f64;
        factors[mode] = [1.0 / n, 3.0 / (n * n * n)];
        mode += 1;
    }
    factors
};

/// Return the reciprocal chord angle only when any retained harmonic needs the analytic (non-
/// Taylor) transform.
pub(super) fn inverse_chord_angle<V: Scalar>(angle: V, count: usize) -> V {
    if angle.abs() * V::from_f64(count.saturating_sub(1) as f64) >= V::from_f64(0.5) {
        V::ONE / angle
    } else {
        V::ZERO
    }
}

/// Return the pressure projection basis for the specified half-chord angle.
pub(super) fn basis(angle: f64, modes: usize) -> (Spectrum, Spectrum) {
    let (chord, slope) = chord_spectrum(angle, modes + 1); // chord [-] dimensionless pressure-chord spectrum; slope [1/rad] chord-spectrum derivative with respect to angle
    let channels = |values: &[f64; MODES + 2]| {
        std::array::from_fn(|n: usize| {
            let before = values[n.abs_diff(1)];
            let after = values[n + 1];
            [before + after, values[n], before - after]
        })
    };
    (channels(&chord), channels(&slope))
}

/// Evaluate the pressure harmonics and their angle derivatives.
pub(super) fn chord_spectrum(angle: f64, count: usize) -> ([f64; MODES + 2], [f64; MODES + 2]) {
    let (sin, cos) = angle.sin_cos();
    let inverse_angle = inverse_chord_angle(angle, count); // [1/rad] reciprocal half-chord angle for analytic branch
    let inverse_cube = inverse_angle * inverse_angle * inverse_angle; // [1/rad³] cubed reciprocal chord angle
    let (mut harmonic_cos, mut harmonic_sin) = (1.0, 0.0);
    let mut chord = [0.0; MODES + 2]; // [-] dimensionless pressure-chord spectrum
    let mut slope = [0.0; MODES + 2]; // [1/rad] chord-spectrum derivative with respect to angle
    for n in 0..count {
        let z = n as f64 * angle; // [-] harmonic phase n*angle
        let z2 = z * z; // [-] squared harmonic phase
        let (value, derivative) = if z.abs() < 0.5 {
            (
                small_chord_transform(z2),
                z * (-0.2 + z2 * (4.0 / 280.0 + z2 * (-6.0 / 15120.0 + 8.0 * z2 / 1330560.0))),
            )
        } else {
            let [inverse_mode, mode_gain] = MODE_FACTORS[n];
            let inverse_phase = inverse_angle * inverse_mode;
            let value = (harmonic_sin - z * harmonic_cos) * (inverse_cube * mode_gain);
            (
                value,
                3.0 * inverse_phase * (harmonic_sin * inverse_phase - value),
            )
        };
        chord[n] = value;
        slope[n] = derivative * n as f64;
        (harmonic_cos, harmonic_sin) = (
            harmonic_cos * cos - harmonic_sin * sin,
            harmonic_sin * cos + harmonic_cos * sin,
        );
    }
    (chord, slope)
}
