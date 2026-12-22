//! Reduced normal-contact shell solve.
//!
//! Uses paired longitudinal nodes and their mirror forces [N] to solve unilateral, load-
//! controlled contact on a small shell basis. The solved pressure loads are conservatively
//! transferred to the brush ribs.
//!
//! Load-controlled, unilateral contact on a reduced shell. Each unknown is
//! the sum of the normal forces on a longitudinal node and its mirror.

use super::super::{remap::moving_rows, LateralMesh};
use super::{contact_equilibrium, implicit_contact, strip_compliance, RibMatrix};
use crate::pneumos::{
    contact_patch::{ContactPassage, SectionPatch},
    NaturalConstruction, NaturalSection,
};
use prodeodiff::Scalar;

const SHELL_ROWS: usize = 8; // [-] reduced lateral shell rows
const LONGITUDINAL_NODES: usize = 17; // [-] paired longitudinal contact nodes
const STEP: f64 = 0.64 / (LONGITUDINAL_NODES - 1) as f64; // [rad] azimuthal grid spacing
const SHELL_HARMONICS: usize = 96; // [-] retained shell harmonics
const PRESSURE_STEP: f64 = 0.25; // [-] relative pressure sampling offset

pub(in crate::pneumos::orma) struct ReducedResult<V> {
    pub(crate) passage: ContactPassage<V>,
    pub(crate) depth: V,
    pub(crate) width: V,
    pub(crate) length: V,
}

struct Sample {
    radii: Vec<f64>,
    // Each entry contracts with cos²(IA), cos(IA)sin(IA), sin²(IA).
    flexibility: Vec<[f64; 3]>,
    half_width: f64, // [m] lateral half-width
}

pub(in crate::pneumos::orma) struct ReducedShell {
    samples: [Sample; 2],
    pressure: f64,
    reference_radius: f64,     // [m] reference inflated centre radius
    reference_crown: [f64; 3], // [m] reference crown-drop coefficients
    reference_half_width: f64, // [m] reference inflated half-width
    brush_rows: usize,
    lateral_mesh: Option<LateralMesh>,
}

impl ReducedShell {
    /// Precompute the reduced shell flexibility on the paired contact-node basis.
    pub(in crate::pneumos::orma) fn new(
        construction: &NaturalConstruction,
        reference: &NaturalSection,
        brush_rows: usize,
        lateral_mesh: Option<LateralMesh>,
    ) -> Result<Self, &'static str> {
        let sample = |fraction| {
            let section = construction.solve(reference.pressure * fraction)?;
            Self::sample(construction, &section, SHELL_ROWS)
        };
        Ok(Self {
            samples: [sample(1.0 - PRESSURE_STEP)?, sample(1.0 + PRESSURE_STEP)?],
            pressure: reference.pressure,
            reference_radius: reference.radius,
            reference_crown: reference.crown,
            reference_half_width: 0.5 * reference.belt_width,
            brush_rows,
            lateral_mesh,
        })
    }

    /// Sample the reduced shell operator for the requested meridian and contact discretisation.
    fn sample(
        construction: &NaturalConstruction,
        section: &NaturalSection,
        count: usize,
    ) -> Result<Sample, &'static str> {
        let meridian = construction.contact_meridian(section)?;
        let first = meridian.inflated.len() / 2 - section.shoulder_index;
        let strip_count = 2 * section.shoulder_index;
        let strips: Vec<_> = meridian.inflated[first..=first + strip_count]
            .windows(2)
            .map(|point| {
                (
                    point[0][1],
                    point[1][1],
                    0.5 * (point[0][0] + point[1][0]) + section.radius - section.inflated[0][0],
                )
            })
            .collect();
        let ds = section.belt_width / count as f64;
        let weights: Vec<Vec<f64>> = (0..count)
            .map(|i| {
                let left = i as f64 * ds - 0.5 * section.belt_width;
                strips
                    .iter()
                    .map(|&(a, b, _)| ((left + ds).min(b) - left.max(a)).max(0.0) / ds)
                    .collect()
            })
            .collect();
        let radii = weights
            .iter()
            .map(|weights| {
                weights
                    .iter()
                    .zip(&strips)
                    .map(|(w, &(_, _, r))| w * r)
                    .sum()
            })
            .collect();
        let n = count * LONGITUDINAL_NODES;
        let mut flexibility = vec![[0.0; 3]; n * n]; // [m/N] projected shell normal flexibility
        for mode in 0..=SHELL_HARMONICS {
            let kernels = strip_compliance(
                &meridian,
                section.pressure,
                0.0,
                first,
                strip_count,
                mode,
            )?;
            let angular: [[f64; 3]; LONGITUDINAL_NODES] = std::array::from_fn(|j| angular_basis(mode, j));
            for i in 0..count {
                for j in 0..=i {
                    let mut block = [[0.0; 3]; 3];
                    for (a, &wi) in weights[i]
                        .iter()
                        .enumerate()
                        .filter(|(_, w)| **w > 0.0)
                    {
                        for (b, &wj) in weights[j]
                            .iter()
                            .enumerate()
                            .filter(|(_, w)| **w > 0.0)
                        {
                            for (row, source) in block.iter_mut().zip(kernels[a * strip_count + b]) {
                                for (item, value) in row.iter_mut().zip(source) {
                                    *item += wi * wj * value;
                                }
                            }
                        }
                    }
                    for (k, &[rk, yk, vk]) in angular.iter().enumerate() {
                        for (l, &[rl, yl, vl]) in angular.iter().enumerate() {
                            let a = i * LONGITUDINAL_NODES + k;
                            let b = j * LONGITUDINAL_NODES + l;
                            if a < b {
                                continue;
                            }
                            let cell = &mut flexibility[a * n + b];
                            cell[0] += rk * (block[0][0] * rl + block[0][2] * vl)
                                + vk * (block[2][0] * rl + block[2][2] * vl);
                            cell[1] += (rk * block[0][1] + vk * block[2][1]) * yl
                                + yk * (block[1][0] * rl + block[1][2] * vl);
                            cell[2] += yk * block[1][1] * yl;
                        }
                    }
                }
            }
        }
        for i in 0..n {
            for j in 0..i {
                flexibility[j * n + i] = flexibility[i * n + j];
            }
        }
        Ok(Sample {
            radii,
            flexibility,
            half_width: 0.5 * section.belt_width,
        })
    }

    /// Find the nonnegative structural loads [N] at the paired nodes and convert them to the
    /// contact passage.
    pub(in crate::pneumos::orma) fn solve<V: Scalar>(
        &self,
        patch: &SectionPatch<V>,
        fz: V, // [N] imposed normal force
        pressure: V,
        differentiate: bool,
    ) -> ReducedResult<V> {
        if fz <= V::ZERO {
            return ReducedResult {
                passage: ContactPassage::from_ribs(Vec::new(), None),
                depth: V::ZERO,
                width: V::ZERO,
                length: V::ZERO,
            };
        }
        let c = V::from_f64;
        let (s, cos) = (patch.camber_sin, patch.camber_cos);
        let fraction = ((pressure / c(self.pressure) - c(1.0 - PRESSURE_STEP)) / c(2.0 * PRESSURE_STEP))
            .max(V::ZERO)
            .min(V::ONE);
        let blend = |a: f64, b: f64| c(a) + fraction * c(b - a);
        let [low, high] = &self.samples;
        let count = low.radii.len();
        let lateral = |i: usize| c(2.0 * ((i as f64 + 0.5) / count as f64) - 1.0);
        let half_width = blend(low.half_width, high.half_width) + patch.half_width // [m] lateral half-width
            - c(self.reference_half_width);
        let radii: Vec<_> = low
            .radii
            .iter()
            .zip(&high.radii)
            .enumerate()
            .map(|(i, (&lo, &hi))| {
                let u2 = lateral(i) * lateral(i);
                let [a, b, d] = std::array::from_fn(|i| patch.crown[i] - c(self.reference_crown[i]));
                blend(lo, hi) + patch.radius - c(self.reference_radius) - u2 * (a + u2 * (b + u2 * d))
            })
            .collect();
        let gap: Vec<_> = radii // [m] road clearance at the shell nodes
            .iter()
            .enumerate()
            .flat_map(|(i, &r)| {
                let offset = (s + patch.shear_roll) * half_width * lateral(i);
                (0..LONGITUDINAL_NODES).map(move |j| patch.radius + offset - r * cos * c(average_cos(j)))
            })
            .collect();
        let n = gap.len();
        let normal = [cos * cos, s * cos, s * s];
        let weights = [V::ONE - fraction, fraction].map(|f| normal.map(|value| f * value));
        let mut matrix = RibMatrix::zero(n); // [m/N] normal compliance in reduced contact basis
        for (out, (lo, hi)) in matrix.rows_mut().zip(
            low.flexibility
                .chunks_exact(n)
                .zip(high.flexibility.chunks_exact(n)),
        ) {
            for (value, (a, b)) in out.iter_mut().zip(lo.iter().zip(hi)) {
                *value = (0..3).fold(V::ZERO, |sum, i| {
                    sum + weights[0][i] * c(a[i]) + weights[1][i] * c(b[i])
                });
            }
        }
        let (loads, depth, active) = if differentiate {
            implicit_contact(&matrix, &gap, fz, false)
        } else {
            contact_equilibrium(&matrix, &gap, fz, false)
                .map(|result| (result.forces, result.depth, result.active))
        }
        .expect("reduced shell did not equilibrate the prescribed normal load");
        // The signed normal closure, with the node's own displacement removed,
        // is positive in contact and negative in the free region.
        let closure: Vec<[V; LONGITUDINAL_NODES]> = gap
            .chunks_exact(LONGITUDINAL_NODES)
            .enumerate()
            .map(|(i, row)| {
                std::array::from_fn(|k| {
                    let j = i * LONGITUDINAL_NODES + k;
                    active
                        .iter()
                        .filter(|&&a| a != j)
                        .fold(depth - row[k], |d, &a| {
                            d - matrix[j][a] * loads[a]
                        })
                })
            })
            .collect();
        let angle: [f64; LONGITUDINAL_NODES] = std::array::from_fn(|i| (i as f64 * STEP).sin()); // [rad] longitudinal cell azimuth
        let angle_edge = ((LONGITUDINAL_NODES as f64 - 0.5) * STEP).sin(); // [rad] azimuthal cell boundary
        let dy = c(2.0 / count as f64) * half_width;
        // Use the curvature scale of one longitudinal node spacing for the
        // unresolved normal gap. Fade it down towards lift-off.
        let band = patch.radius * c(STEP * STEP);
        let load_scale = pressure * dy * patch.radius * c(STEP); // [N] normal force scale for reduced solve
        let band = band * fz / (fz + load_scale);
        let (passage, width, length) = moving_rows(
            &closure,
            &loads,
            &radii,
            &angle,
            angle_edge,
            dy,
            cos,
            band,
            fz * c(1.0 - 1e-12) / pressure,
            self.brush_rows,
            self.lateral_mesh.as_ref(),
        );
        ReducedResult {
            passage,
            depth,
            width,
            length,
        }
    }
}

/// Evaluate sin(x)/x with its continuous zero-argument limit.
fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        x.sin() / x
    }
}

/// Integrate the cosine harmonic over an angular cell and divide by its width.
fn average_cos(node: usize) -> f64 {
    (node as f64 * STEP).cos() * sinc(0.5 * STEP)
}

/// Return the Fourier basis integrated over the reduced contact angular cells.
fn angular_basis(mode: usize, node: usize) -> [f64; 3] {
    let n = mode as f64;
    let phi = node as f64 * STEP; // [rad] azimuthal angle
    let plus = ((n + 1.0) * phi).cos() * sinc((n + 1.0) * 0.5 * STEP);
    let minus = ((n - 1.0) * phi).cos() * sinc((n - 1.0) * 0.5 * STEP);
    [
        -0.5 * (plus + minus),
        (n * phi).cos() * sinc(n * 0.5 * STEP),
        0.5 * (plus - minus),
    ]
}
