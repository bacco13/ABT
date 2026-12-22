//! Optional initialisation-only table of analytic chord kernels.
//!
//! Caches exact compliance and derivatives at chord-angle samples for smooth interpolation.
//! Evaluations outside the supported range fall back to the analytic kernel rather than
//! extrapolating.

use super::RibMatrix;
use super::{kernel::basis, modal::Block, PressureShape, MODES};
use prodeodiff::Scalar;

const STEP: f64 = 0.02; // [rad] chord-angle interpolation spacing
const CELLS: usize = 20; // [-] number of interpolation cells
const NODES: usize = CELLS + 1; // [-] number of chord-angle table samples

// Per node: value, scaled a and b derivatives, scaled mixed derivative.
// Each triple represents the cos², cos·sin and sin² camber factors.
type Jet = [[f64; 3]; 4];

pub(super) struct KernelTable {
    pairs: Vec<Jet>,
}

struct Stencil<V> {
    index: usize,
    weight: V,
    angle_increment: V,
    cell: usize,
    basis: [f64; 4],
    slope: [f64; 4],
}

impl KernelTable {
    /// Sample the analytic pressure kernels and derivatives to initialise the interpolation table.
    pub(super) fn new(kernels: &[[Block; MODES + 1]], strips: usize, count: usize) -> Self {
        let sampled: Vec<_> = (0..NODES)
            .map(|i| basis(i as f64 * STEP, count))
            .collect();
        let mut pairs = Vec::with_capacity(strips * (strips + 1) / 2 * NODES * NODES);
        for i in 0..strips {
            for j in 0..=i {
                let blocks = &kernels[i * strips + j][..count];
                for (shape, slope) in &sampled {
                    for (other, other_slope) in &sampled {
                        let mut jet = [[0.0; 3]; 4];
                        for (n, matrix) in blocks.iter().enumerate() {
                            add(&mut jet[0], matrix, shape[n], other[n]);
                            add(
                                &mut jet[1],
                                matrix,
                                slope[n].map(|x| x * STEP),
                                other[n],
                            );
                            add(
                                &mut jet[2],
                                matrix,
                                shape[n],
                                other_slope[n].map(|x| x * STEP),
                            );
                            add(
                                &mut jet[3],
                                matrix,
                                slope[n].map(|x| x * STEP),
                                other_slope[n].map(|x| x * STEP),
                            );
                        }
                        pairs.push(jet);
                    }
                }
            }
        }
        Self { pairs }
    }

    /// Interpolate projected compliance [m/N] within the supported angle range.
    pub(super) fn compliance<V: Scalar>(
        &self,
        support: &[PressureShape<V>],
        sin: V,
        cos: V,
        differentiate: bool,
    ) -> Option<RibMatrix<V>> {
        let c = V::from_f64;
        let shapes = support
            .iter()
            .map(|rib| {
                rib.strips
                    .iter()
                    .map(|part| {
                        let angle = part.angle.to_f64();
                        if !(0.0..=(STEP * CELLS as f64)).contains(&angle) {
                            return None;
                        }
                        let phase = angle / STEP;
                        let cell = (phase as usize).min(CELLS - 1);
                        let t = phase - cell as f64;
                        let t2 = t * t;
                        let o = 1.0 - t;
                        let o2 = o * o;
                        let basis = [(1.0 + 2.0 * t) * o2, t * o2, (3.0 - 2.0 * t) * t2, -t2 * o];
                        let slope = if differentiate {
                            let p = 6.0 * t * o / STEP;
                            [
                                -p,
                                (1.0 - 4.0 * t + 3.0 * t2) / STEP,
                                p,
                                (3.0 * t2 - 2.0 * t) / STEP,
                            ]
                        } else {
                            [0.0; 4]
                        };
                        Some(Stencil {
                            index: part.index,
                            weight: part.weight,
                            angle_increment: part.angle - c(angle),
                            cell,
                            basis,
                            slope,
                        })
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        let s = sin.to_f64();
        let q = cos.to_f64();
        let camber = [q * q, q * s, s * s]; // [rad] wheel camber in the tyre frame
        let delta_sin = sin - c(s);
        let delta_cos = cos - c(q);
        let mut matrix = RibMatrix::zero(shapes.len());
        for (i, a_parts) in shapes.iter().enumerate() {
            for (j, b_parts) in shapes[..=i].iter().enumerate() {
                let mut value = 0.0;
                let mut tangent = V::ZERO;
                let (mut ds, mut dq) = (0.0, 0.0);
                for a in a_parts {
                    for b in b_parts {
                        let (a, b) = if a.index >= b.index { (a, b) } else { (b, a) };
                        let pair = a.index * (a.index + 1) / 2 + b.index;
                        let offset = (pair * NODES + a.cell) * NODES + b.cell;
                        let jets = [
                            self.pairs[offset],
                            self.pairs[offset + 1],
                            self.pairs[offset + NODES],
                            self.pairs[offset + NODES + 1],
                        ];
                        let mut parts = [0.0; 3];
                        let mut da = 0.0;
                        let mut db = 0.0;
                        for (slot, [f, fa, fb, fab]) in jets.into_iter().enumerate() {
                            let i = 2 * (slot / 2);
                            let j = 2 * (slot % 2);
                            let combinations =
                                [(i, j, f), (i + 1, j, fa), (i, j + 1, fb), (i + 1, j + 1, fab)];
                            for (i, j, coeff) in combinations {
                                let weight = a.basis[i] * b.basis[j];
                                for k in 0..3 {
                                    parts[k] += weight * coeff[k];
                                }
                                if differentiate {
                                    let v = sum3(camber, coeff);
                                    da += a.slope[i] * b.basis[j] * v;
                                    db += a.basis[i] * b.slope[j] * v;
                                }
                            }
                        }
                        let k = sum3(camber, parts);
                        let wa = a.weight.to_f64();
                        let wb = b.weight.to_f64();
                        let product = wa * wb;
                        value += product * k;
                        if differentiate {
                            ds += product * (q * parts[1] + 2.0 * s * parts[2]);
                            dq += product * (2.0 * q * parts[0] + s * parts[1]);
                            tangent = tangent
                                + (a.weight - c(wa)) * c(wb * k)
                                + (b.weight - c(wb)) * c(wa * k)
                                + a.angle_increment * c(product * da)
                                + b.angle_increment * c(product * db);
                        }
                    }
                }
                let entry = c(value) + tangent + delta_sin * c(ds) + delta_cos * c(dq);
                matrix[i][j] = entry;
                matrix[j][i] = entry;
            }
        }
        Some(matrix)
    }
}

/// Fade to the direct kernel at the outer angular limit with zero end slopes.
pub(super) fn interpolation_weight<V: Scalar>(angle: V) -> V {
    let start = V::from_f64(STEP * (CELLS - 1) as f64);
    let x = ((angle - start) / V::from_f64(STEP)).clamp(V::ZERO, V::ONE);
    V::ONE - x * x * (V::from_f64(3.0) - V::from_f64(2.0) * x)
}

/// Sum three terms of the chord kernel contraction.
fn sum3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Accumulate another kernel contribution.
fn add(out: &mut [f64; 3], c: &Block, [a, b, d]: [f64; 3], [x, y, z]: [f64; 3]) {
    // The raw normal and circumferential channels carry -cos(camber)/2.
    out[0] += 0.25 * (a * (c[0][0] * x + c[0][2] * z) + d * (c[2][0] * x + c[2][2] * z));
    out[1] -= 0.5 * (y * (a * c[0][1] + d * c[2][1]) + b * (c[1][0] * x + c[1][2] * z));
    out[2] += b * c[1][1] * y;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pneumos::contact_patch::projection::{InlineBuffer, PressureShape, StripWeight};
    use fabrica::{ModelType, Tangent};

    /// Regression check: tabulated differentiation is continuous and out of range requests fall
    /// back.
    #[test]
    fn tabulated_differentiation_is_continuous_and_out_of_range_requests_fall_back() {
        type Ad = Tangent<f64, 1>;
        let mut modes = [[[0.0; 3]; 3]; MODES + 1];
        modes[12] = [[1.0, 0.03, 0.1], [0.03, 0.1, 0.02], [0.1, 0.02, 0.3]];
        let table = KernelTable::new(&[modes], 1, 13);
        let sample = |angle| {
            let mut angle = Ad::c(angle);
            Ad::seed(&mut angle, 0);
            let shape = PressureShape {
                gap: Ad::c(0.0),
                strips: InlineBuffer::filled(
                    1,
                    StripWeight {
                        index: 0,
                        angle,
                        weight: Ad::c(1.0),
                    },
                ),
            };
            table
                .compliance(&[shape], Ad::c(0.02), Ad::c(0.02_f64.cos()), true)
                .map(|a| a[0][0])
        };
        let left = sample(0.12 - 1e-10).unwrap();
        let right = sample(0.12 + 1e-10).unwrap();
        assert!((Ad::value(left) - Ad::value(right)).abs() < 2e-9);
        assert!((Ad::derivative(left, 0) - Ad::derivative(right, 0)).abs() < 1e-7);
        assert!(sample(STEP * CELLS as f64 + 1e-6).is_none());
    }
}
