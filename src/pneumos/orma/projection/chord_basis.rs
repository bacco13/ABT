//! Chebyshev approximation of the analytic pressure-chord transforms.
//!
//! Builds a compact initialisation-time basis in normalised chord angle, contracts modal
//! compliance and evaluates the same pressure projection at runtime. Chord angles are in rad
//! and compliance blocks in m/N.

use super::{Block, PressureShape, RibMatrix, MODES};
use crate::pneumos::inline_buffer::InlineBuffer;
use prodeodiff::Scalar;

const ORDER: usize = 4; // [-] short-chord basis size
const LIMIT: f64 = 0.36; // [rad] upper chord angle for compression
const FADE_START: f64 = 0.32; // [rad] angle where direct-kernel blending begins
const SERIES_TERMS: usize = 20; // [-] number of retained expansion terms
pub(super) const MAX_PRESSURE_MODES: usize = 12; // [-] maximum modes for the compressed pressure basis

type Matrix = [[f64; ORDER]; ORDER];

pub(super) struct ChordBasis {
    pairs: Vec<[Matrix; 3]>,
    width: usize,
}

#[derive(Clone, Copy)]
struct Chord<V> {
    index: usize,
    spectral: [V; ORDER],
}

impl ChordBasis {
    /// Precompute the Chebyshev chord spectra and the contracted modal coefficients.
    pub(super) fn new(blocks: &[[Block; MODES + 1]], width: usize, modes: usize) -> Self {
        let spectra = chord_coefficients(modes);
        let pairs = blocks
            .iter()
            .map(|blocks| {
                let mut result = [[[0.0; ORDER]; ORDER]; 3];
                for (mode, compliance) in blocks[..=modes].iter().enumerate() {
                    let before = spectra[mode.abs_diff(1)];
                    let at = spectra[mode];
                    let after = spectra[mode + 1];
                    let radial =
                        std::array::from_fn::<_, ORDER, _>(|i| -0.5 * (before[i] + after[i]));
                    let circumferential =
                        std::array::from_fn::<_, ORDER, _>(|i| -0.5 * (before[i] - after[i]));
                    for i in 0..ORDER {
                        let radial_response = // [m/N] radial contribution to unit-load response
                            radial[i] * compliance[0][0] + circumferential[i] * compliance[2][0];
                        let circumferential_response = // [m/N] hoop contribution to unit-load response
                            radial[i] * compliance[0][2] + circumferential[i] * compliance[2][2];
                        let axial_response = // [m/N] lateral contribution to unit-load response
                            radial[i] * compliance[0][1] + circumferential[i] * compliance[2][1];
                        for j in 0..ORDER {
                            result[0][i][j] += radial_response * radial[j]
                                + circumferential_response * circumferential[j];
                            result[1][i][j] += axial_response * at[j]
                                + at[i]
                                    * (compliance[1][0] * radial[j]
                                        + compliance[1][2] * circumferential[j]);
                            result[2][i][j] += at[i] * compliance[1][1] * at[j];
                        }
                    }
                }
                result
            })
            .collect();
        Self { pairs, width }
    }

    /// Return the smooth fade weight between the short-chord approximation and direct Fourier
    /// projection.
    pub(super) fn blend<V: Scalar>(support: &[PressureShape<V>]) -> V {
        let start = V::from_f64(FADE_START); // [rad] angle at which approximation fade begins
        let limit = V::from_f64(LIMIT); // [rad] upper supported chord angle
        let mut weight = V::ONE;
        for part in support.iter().flat_map(|rib| rib.strips.iter()) {
            let angle = part.angle.abs(); // [rad] current chord half-angle
            if !angle.is_finite() || angle >= limit {
                return V::ZERO;
            }
            if angle > start {
                let x = (angle - start) / (limit - start);
                weight = weight * (V::ONE - x * x * (V::from_f64(3.0) - V::from_f64(2.0) * x));
            }
        }
        weight
    }

    /// Evaluate the projected rib compliance [m/N] using the chord basis.
    pub(super) fn compliance<V: Scalar>(
        &self,
        support: &[PressureShape<V>],
        sin: V,
        cos: V,
    ) -> RibMatrix<V> {
        let passive = std::any::type_name::<V>() == "f64";
        let mut chords = InlineBuffer::<_, 48>::new(Chord {
            index: 0,
            spectral: [V::ZERO; ORDER],
        });
        let mut offsets = InlineBuffer::<_, 9>::new(0);
        offsets.push(0);
        for rib in support {
            for part in rib.strips.iter() {
                let t = part.angle * part.angle * V::from_f64(2.0 / (LIMIT * LIMIT)) - V::ONE;
                let mut sequence = [V::ONE; ORDER];
                sequence[1] = t;
                for j in 2..ORDER {
                    sequence[j] = (t + t) * sequence[j - 1] - sequence[j - 2];
                }
                chords.push(Chord {
                    index: part.index,
                    spectral: sequence.map(|value| part.weight * value),
                });
            }
            offsets.push(chords.len());
        }
        if passive && sin == V::ZERO {
            self.contract::<V, false>(&chords, &offsets, sin, cos)
        } else {
            self.contract::<V, true>(&chords, &offsets, sin, cos)
        }
    }

    /// Contract a modal kernel with the precomputed chord basis.
    fn contract<V: Scalar, const SIDE: bool>(
        &self,
        chords: &[Chord<V>],
        offsets: &[usize],
        sin: V,
        cos: V,
    ) -> RibMatrix<V> {
        let c = V::from_f64;
        let mut matrix = RibMatrix::zero(offsets.len() - 1);
        let camber = [cos * cos, sin * cos, sin * sin]; // [rad] wheel camber in the tyre frame
        for i in 0..matrix.len() {
            let left = &chords[offsets[i]..offsets[i + 1]];
            for j in 0..=i {
                let right = &chords[offsets[j]..offsets[j + 1]];
                let mut value = [V::ZERO; 3];
                for x in left {
                    for y in right {
                        let pair = &self.pairs[x.index * self.width + y.index];
                        for (total, block) in
                            value.iter_mut().zip(pair).take(if SIDE { 3 } else { 1 })
                        {
                            for (coefficient, row) in x.spectral.iter().zip(block) {
                                let mut sum = V::ZERO;
                                for (&b, &factor) in y.spectral.iter().zip(row) {
                                    sum = sum + b * c(factor);
                                }
                                *total = *total + *coefficient * sum;
                            }
                        }
                    }
                }
                let result = value[0] * camber[0] + value[1] * camber[1] + value[2] * camber[2];
                matrix[i][j] = result;
                matrix[j][i] = result;
            }
        }
        matrix
    }
}

/// Compute the coefficients of the short-chord Chebyshev approximation.
fn chord_coefficients(modes: usize) -> Vec<[f64; ORDER]> {
    (0..=modes + 1)
        .map(|mode| {
            let phase2 = (mode as f64 * LIMIT).powi(2);
            let mut coefficient = 1.0;
            let mut power = [0.0; SERIES_TERMS + 1];
            power[0] = 1.0;
            let mut result = [0.0; ORDER];
            // The exact transform has series coefficients
            // 3*(-1)^k / ((2k+1)! * (2k+3)). Convert powers of
            // (1+t)/2 to Chebyshev coefficients, then retain low orders.
            for k in 0..SERIES_TERMS {
                for (sum, value) in result.iter_mut().zip(power) {
                    *sum += coefficient * value;
                }
                let mut next = [0.0; SERIES_TERMS + 1];
                next[0] = 0.5 * power[0];
                next[1] = 0.5 * power[0];
                for j in 1..=k {
                    next[j - 1] += 0.25 * power[j];
                    next[j] += 0.5 * power[j];
                    next[j + 1] += 0.25 * power[j];
                }
                power = next;
                coefficient *= -phase2 / ((2 * k + 2) * (2 * k + 5)) as f64;
            }
            result
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression check: short chord basis tracks the analytic transform.
    #[test]
    fn short_chord_basis_tracks_the_analytic_transform() {
        let coefficients = chord_coefficients(MAX_PRESSURE_MODES);
        for i in 0..101 {
            let a = LIMIT * i as f64 / 100.0;
            let t = 2.0 * (a / LIMIT).powi(2) - 1.0;
            let [mut previous, mut current] = [1.0, t];
            let values: [f64; ORDER] = std::array::from_fn(|j| match j {
                0 => previous,
                1 => current,
                _ => {
                    let next = 2.0 * t * current - previous;
                    previous = current;
                    current = next;
                    next
                }
            });
            let (exact, _) = super::super::kernel::chord_spectrum(a, MAX_PRESSURE_MODES + 2);
            for (&exact, coefficients) in exact.iter().zip(&coefficients) {
                let approximate = values
                    .iter()
                    .zip(coefficients)
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
                assert!(
                    (approximate - exact).abs() < 0.002,
                    "angle={a} exact={exact} approximate={approximate}"
                );
            }
        }
    }
}
