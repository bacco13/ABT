//! Projection of shell roll onto cross-tread road clearance.
//!
//! Builds a shell compliance for normal-load-induced roll and cross-tread projection;
//! transforms displacement [m] into clearance [m] using the current camber [rad].

use super::{chord_harmonics, kernel::chord_spectrum, Block, ContactRib, ShellProjection, Strip, MODES};
use crate::pneumos::contact_patch::SectionPatch;
use fabrica::ModelType;
use prodeodiff::Scalar;

const HARMONICS: usize = MODES + 2; // [-] number of retained pressure transform entries
                                    // The three channels multiply cos²(gamma), sin(gamma)cos(gamma) and sin²(gamma).
type Spectrum = [[f64; 3]; HARMONICS];

pub(super) struct RollInfluence {
    mode_count: usize,
    normal: Vec<Spectrum>,
    lateral: Vec<Spectrum>,
}

impl RollInfluence {
    /// Build the roll compliance operator from the crown strip kernels.
    pub(super) fn new(strips: &[Strip], kernels: &[[Block; MODES + 1]], mode_count: usize) -> Self {
        let width = strips.len();
        let measure: Vec<_> = strips
            .iter()
            .map(|s| (s.right - s.left) * (s.left + s.right) * 0.5)
            .collect();
        let second_moment: f64 = strips
            .iter()
            .zip(&measure)
            .map(|(s, weight)| weight * (s.left + s.right) * 0.5)
            .sum();
        let mut normal = Vec::with_capacity(width);
        let mut lateral = Vec::with_capacity(width);
        for source in 0..width {
            let (mut n_coeff, mut t_coeff) = ([[0.0; 3]; HARMONICS], [[0.0; 3]; HARMONICS]);
            for n in 0..=mode_count {
                let mut projected = [[0.0; 3]; 2];
                for (receiver, &weight) in measure.iter().enumerate() {
                    let k = &kernels[receiver * width + source][n];
                    for (r, row) in projected.iter_mut().zip(k) {
                        for (v, &value) in r.iter_mut().zip(row) {
                            *v += weight / second_moment * value;
                        }
                    }
                }
                let [radial, axial] = projected;
                // Scatter the cos(phi) and sin(phi) components of the
                // road-frame forces into the adjacent Fourier harmonics.
                for (index, r, y) in [
                    (
                        n.abs_diff(1),
                        radial[0] + radial[2],
                        axial[0] + axial[2],
                    ),
                    (n + 1, radial[0] - radial[2], axial[0] - axial[2]),
                ] {
                    n_coeff[index][0] += 0.5 * r;
                    n_coeff[index][1] -= 0.5 * y;
                    t_coeff[index][1] -= 0.5 * r;
                    t_coeff[index][2] += 0.5 * y;
                }
                n_coeff[n][1] -= radial[1];
                n_coeff[n][2] += axial[1];
                t_coeff[n][0] -= radial[1];
                t_coeff[n][1] += axial[1];
            }
            normal.push(n_coeff);
            lateral.push(t_coeff);
        }
        Self {
            mode_count,
            normal,
            lateral,
        }
    }
}

impl ShellProjection {
    /// Project a unit load into crown roll. The first axis of the condensed
    /// response is radial and the second axis is directed along the wheel axle.
    pub(in crate::pneumos::orma) fn pressure_weighted_roll<M: ModelType>(
        &self,
        patch: &SectionPatch<M::Value>,
        ribs: &[ContactRib<M::Value>],
        lateral: bool,
        differentiate: bool,
    ) -> M::Value {
        let c = M::Scalar::from_f64;
        let width_scale = patch.half_width / c(self.reference_half_width);
        let inv_radius = M::c(1.0) / patch.radius; // [1/m] reciprocal unloaded radius
        let [sin, cos] = [patch.camber_sin, patch.camber_cos];
        let camber = [cos * cos, sin * cos, sin * sin]; // [rad] wheel camber in the tyre frame
        let spectrum = if lateral {
            &self.roll.lateral
        } else {
            &self.roll.normal
        };
        let count = self.roll.mode_count + 2;
        let bounds: Vec<_> = self
            .strips
            .iter()
            .map(|strip| {
                (
                    width_scale * c(strip.left),
                    width_scale * c(strip.right),
                )
            })
            .collect();
        ribs.iter()
            .map(|rib| {
                let left = rib.center - rib.width * c(0.5);
                let right = rib.center + rib.width * c(0.5);
                let scale = rib.width * width_scale;
                // Integrate a continuous strip-centre basis over the finite
                // material rib. Crossing a strip boundary no longer changes
                // the slope of the roll influence.
                let centre = |i: usize| M::c(0.5) * (bounds[i].0 + bounds[i].1);
                let overlap = spectrum
                    .iter()
                    .enumerate()
                    .filter_map(|(i, response)| {
                        // [m] lateral overlap between rib and strip
                        let mid = centre(i);
                        let a = if i == 0 { bounds[i].0 } else { centre(i - 1) };
                        let b = if i + 1 == bounds.len() {
                            bounds[i].1
                        } else {
                            centre(i + 1)
                        };
                        if b <= left || a >= right {
                            return None;
                        }
                        let [w, _] = super::width_basis::strip_hat_moments(
                            [left, right],
                            [a, mid, b],
                            [i == 0, i + 1 == bounds.len()],
                        );
                        (w > M::c(0.0)).then(|| (w / scale, response))
                    });
                let angle = rib.length * c(0.5) * inv_radius; // [rad] contact half-chord angle
                let mean = if differentiate {
                    // Project each fixed strip's spectrum in plain scalars.
                    // Only the overlap, camber and chord angle carry tangents.
                    let origin = angle.to_f64();
                    let (shape, slopes) = chord_spectrum(origin, count);
                    let mut values = [M::c(0.0); 3];
                    let mut derivative = [0.0; 3];
                    for (fraction, spectrum) in overlap {
                        let mut value = [0.0; 3];
                        let mut slope = [0.0; 3];
                        for ((row, &a), &da) in spectrum[..count].iter().zip(&shape).zip(&slopes) {
                            for i in 0..3 {
                                value[i] += row[i] * a;
                                slope[i] += row[i] * da;
                            }
                        }
                        let fraction0 = fraction.to_f64();
                        for i in 0..3 {
                            values[i] = values[i] + fraction * c(value[i]);
                            derivative[i] += fraction0 * slope[i];
                        }
                    }
                    let change = angle - c(origin);
                    camber
                        .iter()
                        .zip(values)
                        .zip(derivative)
                        .fold(M::c(0.0), |sum, ((&g, value), slope)| {
                            sum + g * (value + change * c(slope))
                        })
                } else {
                    let mut coefficients = [M::c(0.0); HARMONICS];
                    for (fraction, response) in overlap {
                        let [a, b, d] = camber.map(|term| fraction * term);
                        for (v, &[r, s, t]) in coefficients[..count].iter_mut().zip(response) {
                            *v = *v + a * c(r) + b * c(s) + d * c(t);
                        }
                    }
                    let shape = chord_harmonics(angle, count);
                    coefficients[..count]
                        .iter()
                        .zip(shape)
                        .fold(M::c(0.0), |sum, (&a, b)| sum + a * b)
                };
                mean * rib.normal_force
            })
            .fold(M::c(0.0), |sum, roll| sum + roll)
    }
}
