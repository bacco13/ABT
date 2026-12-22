//! Contracted pressure projection for the three-channel Fourier shell.
//!
//! Folds the neighbouring pressure harmonics and width projection into fixed compliance
//! blocks. Runtime chord/roll evaluation reuses these blocks instead of assembling the full
//! modal operator; projected compliance is in m/N.
//!
//! Fold the pressure basis change into the fixed shell blocks. Each shell
//! harmonic couples only three adjacent pressure harmonics.

use super::RibMatrix;
use super::{chord_harmonics, kernel::chord_spectrum, Block, PressureShape, ShellProjection, MODES};
use crate::pneumos::inline_buffer::InlineBuffer;
use prodeodiff::Scalar;

const PAD: usize = 2; // [-] padded harmonic array entries
const HARMONICS: usize = MODES + 2; // [-] retained pressure harmonics including adjacent modes
type Spectrum = [f64; HARMONICS];
type Padded = [f64; HARMONICS + 2 * PAD];

struct WeightedChord<V> {
    index: usize,
    radial: [V; HARMONICS + 2 * PAD],
    axial: [V; HARMONICS + 2 * PAD],
}

pub(super) struct ChordKernel([Spectrum; 6]);

impl ChordKernel {
    /// Precontract the shell compliance blocks with the pressure harmonic coupling.
    pub(super) fn new(blocks: &[Block]) -> Self {
        let mut bands = [[0.0; HARMONICS]; 6];
        for (n, matrix) in blocks.iter().enumerate() {
            let channels = [
                (n.abs_diff(1), [-0.5, 0.0, -0.5]),
                (n, [0.0, 1.0, 0.0]),
                (n + 1, [-0.5, 0.0, 0.5]),
            ];
            for (receiver, (a, left)) in channels.iter().enumerate() {
                for (source, (b, right)) in channels.iter().enumerate() {
                    let diagonal = if receiver == 1 && source == 1 {
                        5
                    } else {
                        b + PAD - a
                    };
                    let mut sum = 0.0;
                    for (&x, row) in left.iter().zip(matrix) {
                        for (&y, &value) in right.iter().zip(row) {
                            sum += x * value * y;
                        }
                    }
                    bands[diagonal][*a] += sum;
                }
            }
        }
        Self(bands)
    }

    /// Evaluate the contracted pressure compliance for the current chord and camber.
    #[inline]
    fn apply(&self, x: &Padded, result: &mut [Spectrum; 3], upright: bool, n: usize) {
        let [l2, l1, centre, r1, r2, axial] = &self.0;
        let [normal, mixed, side] = result;
        for k in 0..n {
            normal[k] += l2[k] * x[k] + centre[k] * x[k + 2] + r2[k] * x[k + 4];
        }
        // The mixed term contributes to the camber tangent at zero camber.
        for k in 0..n {
            mixed[k] += l1[k] * x[k + 1] + r1[k] * x[k + 3];
        }
        if !upright {
            for k in 0..n {
                side[k] += axial[k] * x[k + 2];
            }
        }
    }

    /// The chord vectors already include the road-to-shell rotation. The
    /// radial and mixed bands share the same receiver vector.
    #[inline]
    fn contract<V: Scalar, const SIDE: bool, const FULL: bool>(
        &self,
        x: &WeightedChord<V>,
        y: &WeightedChord<V>,
        count: usize,
        sums: &mut [V; 4],
    ) {
        let [l2, l1, centre, r1, r2, side] = &self.0;
        let count = if FULL { HARMONICS } else { count.min(HARMONICS) };
        let term = |k: usize| {
            let radial = V::from_f64(l2[k]) * y.radial[k]
                + V::from_f64(centre[k]) * y.radial[k + PAD]
                + V::from_f64(r2[k]) * y.radial[k + 2 * PAD];
            if SIDE {
                let mixed = V::from_f64(l1[k]) * y.axial[k + 1] + V::from_f64(r1[k]) * y.axial[k + 3];
                x.radial[k + PAD] * (radial + mixed)
                    + x.axial[k + PAD] * V::from_f64(side[k]) * y.axial[k + PAD]
            } else {
                x.radial[k + PAD] * radial
            }
        };
        let full = count / 4 * 4;
        for k in (0..full).step_by(4) {
            for (lane, sum) in sums.iter_mut().enumerate() {
                *sum = *sum + term(k + lane);
            }
        }
        for (lane, sum) in sums[..count % 4].iter_mut().enumerate() {
            *sum = *sum + term(full + lane);
        }
    }
}

struct Part<V> {
    index: usize,
    weight: V,
    angle: V, // [rad] contact half-chord angle
    chord: Spectrum,
    slope: Spectrum,
    weighted: Padded,
}

impl ShellProjection {
    /// Assemble the reference pressure-projected compliance directly from the harmonic blocks.
    pub(super) fn chord_compliance_direct<V: Scalar, const PASSIVE: bool>(
        &self,
        support: &[PressureShape<V>],
        sin: V,
        cos: V,
    ) -> RibMatrix<V> {
        let width = self.strips.len();
        let count = self.mode_count + 2;
        let has_side_load = !PASSIVE || sin != V::ZERO;
        let mut weighted = Vec::with_capacity(support.iter().map(|rib| rib.strips.len()).sum());
        let mut offsets = InlineBuffer::<_, 9>::new(0);
        offsets.push(0);
        for rib in support {
            for part in rib.strips.iter() {
                let shape = chord_harmonics(part.angle, count);
                let mut chord = WeightedChord {
                    index: part.index,
                    radial: [V::ZERO; HARMONICS + 2 * PAD],
                    axial: [V::ZERO; HARMONICS + 2 * PAD],
                };
                let radial_weight = cos * part.weight;
                let axial_weight = sin * part.weight;
                for (k, &value) in shape[..count].iter().enumerate() {
                    chord.radial[k + PAD] = radial_weight * value;
                    if has_side_load {
                        chord.axial[k + PAD] = axial_weight * value;
                    }
                }
                weighted.push(chord);
            }
            offsets.push(weighted.len());
        }
        match (has_side_load, PASSIVE && count == HARMONICS) {
            (false, true) => self.contract_chords::<_, false, true>(width, count, &weighted, &offsets),
            (true, true) => self.contract_chords::<_, true, true>(width, count, &weighted, &offsets),
            (false, false) => self.contract_chords::<_, false, false>(width, count, &weighted, &offsets),
            (true, false) => self.contract_chords::<_, true, false>(width, count, &weighted, &offsets),
        }
    }

    /// Combine the left/right chord spectra and shell component responses.
    fn contract_chords<V: Scalar, const SIDE: bool, const FULL: bool>(
        &self,
        width: usize,
        count: usize,
        weighted: &[WeightedChord<V>],
        offsets: &[usize],
    ) -> RibMatrix<V> {
        let n = offsets.len() - 1;
        let chords = |r| &weighted[offsets[r]..offsets[r + 1]];
        let mut q = RibMatrix::zero(n);
        for i in 0..n {
            let left = chords(i);
            for j in 0..=i {
                let right = chords(j);
                let mut scratch = [V::ZERO; 4];
                for x in left {
                    for y in right {
                        let kernel = &self.chord_kernels[x.index * width + y.index];
                        kernel.contract::<_, SIDE, FULL>(x, y, count, &mut scratch);
                    }
                }
                let entry = scratch
                    .into_iter()
                    .fold(V::ZERO, |sum, v| sum + v);
                q[i][j] = entry;
                q[j][i] = entry;
            }
        }
        q
    }

    /// Evaluate the projected compliance with first-order derivatives without repeating shell
    /// precomputation.
    pub(super) fn chord_compliance_first_order<V: Scalar>(
        &self,
        support: &[PressureShape<V>],
        sin: V,
        cos: V,
    ) -> RibMatrix<V> {
        let c = V::from_f64;
        let width = self.strips.len();
        let count = self.mode_count + 2;
        let (s, t) = (sin.to_f64(), cos.to_f64());
        let camber = [cos * cos, sin * cos, sin * sin]; // [rad] wheel camber in the tyre frame
        let weights = [t * t, s * t, s * s];
        let upright = s == 0.0;
        let mut covered = vec![false; width];
        let shapes: Vec<Vec<_>> = support
            .iter()
            .map(|rib| {
                rib.strips
                    .iter()
                    .map(|p| {
                        covered[p.index] = true;
                        let angle = p.angle.to_f64(); // [rad] contact half-chord angle
                        let (chord, slope) = chord_spectrum(angle, count);
                        let weight = p.weight.to_f64();
                        let mut weighted = [0.0; HARMONICS + 2 * PAD];
                        for (coefficient, &value) in weighted[PAD..PAD + count].iter_mut().zip(&chord) {
                            *coefficient = weight * value;
                        }
                        Part {
                            index: p.index,
                            weight: p.weight,
                            angle: p.angle,
                            chord,
                            slope,
                            weighted,
                        }
                    })
                    .collect()
            })
            .collect();
        let covered: Vec<_> = covered
            .iter()
            .enumerate()
            .filter_map(|(i, &yes)| yes.then_some(i))
            .collect();
        let responses: Vec<_> = shapes
            .iter()
            .map(|parts| {
                let mut response = vec![[[0.0; HARMONICS]; 3]; width];
                for part in parts {
                    for &i in &covered {
                        self.chord_kernels[i * width + part.index].apply(
                            &part.weighted,
                            &mut response[i],
                            upright,
                            count,
                        );
                    }
                }
                response
            })
            .collect();

        let dot = |shape: &[Part<V>], response: &[[Spectrum; 3]]| {
            let mut tangent = V::ZERO;
            let mut primal = [0.0; 3];
            let combine =
                |values: [f64; 3]| weights[0] * values[0] + weights[1] * values[1] + weights[2] * values[2];
            for part in shape {
                let values = &response[part.index];
                let mut channels = [0.0; 3];
                let mut slopes = [0.0; 3];
                for i in 0..if upright { 2 } else { 3 } {
                    for k in 0..count {
                        channels[i] += part.chord[k] * values[i][k];
                        if !upright || i == 0 {
                            slopes[i] += part.slope[k] * values[i][k];
                        }
                    }
                }
                let w = part.weight.to_f64();
                for (total, v) in primal.iter_mut().zip(channels) {
                    *total += w * v;
                }
                tangent = tangent
                    + (part.weight - c(w)) * c(combine(channels))
                    + (part.angle - c(part.angle.to_f64())) * c(w * combine(slopes));
            }
            (primal, tangent)
        };
        let mut compliance = RibMatrix::zero(support.len()); // [m/N] normal-pressure-projected compliance
        for i in 0..support.len() {
            for j in 0..=i {
                let (values, left) = dot(&shapes[i], &responses[j]);
                let right = if i == j {
                    left
                } else {
                    dot(&shapes[j], &responses[i]).1
                };
                let entry = camber
                    .iter()
                    .zip(values)
                    .fold(left + right, |sum, (&a, b)| sum + a * c(b));
                compliance[i][j] = entry;
                compliance[j][i] = entry;
            }
        }
        compliance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression check: chord diagonals reproduce modal blocks.
    #[test]
    fn chord_diagonals_reproduce_modal_blocks() {
        // Include mode zero: its two adjacent indices coincide by reflection.
        let blocks: [Block; MODES + 1] = std::array::from_fn(|n| {
            std::array::from_fn(|i| std::array::from_fn(|j| ((3 * n + i * 5 + j * 7) as f64).cos()))
        });
        let kernel = ChordKernel::new(&blocks);
        let left = chord_harmonics(0.29_f64, HARMONICS);
        let right = chord_harmonics(0.16_f64, HARMONICS);
        let pad = |spectrum: Spectrum| {
            let mut padded = [0.0; HARMONICS + 2 * PAD];
            padded[PAD..PAD + HARMONICS].copy_from_slice(&spectrum);
            padded
        };
        let (padded_left, padded_right) = (pad(left), pad(right));
        for sine in [-0.2_f64, 0.0, 0.3] {
            let cosine = (1.0 - sine * sine).sqrt();
            let mut responses = [[0.0; HARMONICS]; 3];
            kernel.apply(
                &padded_right,
                &mut responses,
                sine == 0.0,
                HARMONICS,
            );
            let [rr, ry, yy] = responses.map(|response| {
                response
                    .iter()
                    .zip(left)
                    .map(|(r, a)| r * a)
                    .sum::<f64>()
            });
            let result = rr * cosine * cosine + ry * sine * cosine + yy * sine * sine;
            let weighted = |a: Padded| WeightedChord {
                index: 0,
                radial: a.map(|value| cosine * value),
                axial: a.map(|value| sine * value),
            };
            let (x, y) = (weighted(padded_left), weighted(padded_right));
            let mut channels = [0.0; 4];
            if sine == 0.0 {
                kernel.contract::<_, false, true>(&x, &y, HARMONICS, &mut channels);
            } else {
                kernel.contract::<_, true, true>(&x, &y, HARMONICS, &mut channels);
            }
            let direct = channels.into_iter().sum::<f64>();
            let mut reference = 0.0;
            for (n, block) in blocks.iter().enumerate() {
                let pressure = |shape: &Spectrum| {
                    let (a, b) = (shape[n.abs_diff(1)], shape[n + 1]);
                    [-0.5 * cosine * (a + b), sine * shape[n], -0.5 * cosine * (a - b)]
                };
                for (&a, row) in pressure(&left).iter().zip(block) {
                    for (&b, &c) in pressure(&right).iter().zip(row) {
                        reference += a * c * b;
                    }
                }
            }
            assert!((result - reference).abs() < 1e-12);
            assert!((direct - reference).abs() < 1e-12);
        }
    }
}
