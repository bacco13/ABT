//! Height-controlled contact of the upright prestressed shell with a rigid road.
//!
//! Builds the normal compliance projected onto contact strips, solves the active unilateral
//! contact constraints, and obtains the resultant normal force [N] and tangent [N/m] for a
//! given indentation [m].

use crate::pneumos::{
    contact_patch::projection::strip_compliance,
    natural::{
        solver::{factor_positive, solve_factored},
        ContactMeridian, NaturalSection,
    },
};

const MODES: usize = 96; // [-] maximum shell harmonic order
const STATIONS: usize = 41; // Half the longitudinal grid, including the bottom station.
const STEP: f64 = 0.55 / (STATIONS - 1) as f64; // [rad] normal-contact station spacing
const GAP_TOLERANCE: f64 = 1.0e-10; // [m] normal clearance tolerance
const FORCE_TOLERANCE: f64 = 1.0e-8; // [N] tolerance for negative normal reactions

#[derive(Debug)]
pub(super) struct NormalContact {
    gap: Vec<f64>,        // [m] unloaded clearance at each road station
    compliance: Vec<f64>, // Row-major displacement per unit road-normal reaction.
}

#[derive(Default)]
pub(super) struct ContactState {
    active: Vec<usize>,
    reaction: Vec<f64>,
}

impl NormalContact {
    /// Assemble the symmetric road-normal compliance C [m/N] by modal
    /// projection b_i^T*C_n*b_j. Panel averages and reflection parity
    /// reduce the grid to one quarter; unknowns are total mirrored reactions.
    pub(super) fn new(
        meridian: &ContactMeridian,
        section: &NaturalSection,
        omega: f64, // [rad/s] angular speed
    ) -> Result<Self, &'static str> {
        let strips = 2 * section.shoulder_index;
        let first = meridian.inflated.len() / 2 - section.shoulder_index;
        let tread = section.radius - section.inflated[0][0];
        let radii: Vec<_> = meridian.inflated[first + section.shoulder_index..=first + strips]
            .windows(2)
            .map(|w| 0.5 * (w[0][0] + w[1][0]) + tread)
            .collect();
        let angles: [f64; STATIONS] = std::array::from_fn(|i| i as f64 * STEP);
        let highest_panel = radii[0] * sinc(0.5 * STEP);
        let gap = radii // [m] unloaded clearance at each road station
            .iter()
            .flat_map(|r| {
                angles
                    .iter()
                    .map(move |angle| highest_panel - r * angle.cos() * sinc(0.5 * STEP))
            })
            .collect::<Vec<_>>();
        let n = gap.len();
        let mut compliance = vec![0.0; n * n]; // [m/N] road-normal shell flexibility
        for mode in 0..=MODES {
            let blocks = strip_compliance(
                meridian,
                section.pressure,
                omega,
                first,
                strips,
                mode,
            )?;
            let plus = sinc((mode as f64 + 1.0) * 0.5 * STEP);
            let minus = sinc((mode as f64 - 1.0) * 0.5 * STEP);
            let a = 0.5 * (plus + minus);
            let b = 0.5 * (plus - minus);
            // Averaging the road-normal load over each angular panel and its mirror
            // removes the odd phase. Normal load couples radial and hoop motion.
            let basis = angles.map(|phi| {
                let (sin_phi, cos_phi) = phi.sin_cos();
                let (sin_n, cos_n) = (mode as f64 * phi).sin_cos();
                [
                    -a * cos_phi * cos_n + b * sin_phi * sin_n,
                    b * cos_phi * cos_n - a * sin_phi * sin_n,
                ]
            });
            for i in 0..radii.len() {
                let row = section.shoulder_index + i;
                for j in 0..=i {
                    let col = section.shoulder_index + j;
                    let same = &blocks[row * strips + col];
                    let mirror = &blocks[row * strips + strips - 1 - col];
                    // The unknown is the sum of the reactions of all mirrored cells.
                    let block: [[f64; 2]; 2] =
                        [0, 2].map(|u| [0, 2].map(|v| 0.5 * (same[u][v] + mirror[u][v])));
                    for (s, &left) in basis.iter().enumerate() {
                        // Work conjugacy requires the left vector to multiply the rows.
                        let response = [
                            block[0][0] * left[0] + block[1][0] * left[1],
                            block[0][1] * left[0] + block[1][1] * left[1],
                        ];
                        for (t, &right) in basis.iter().enumerate() {
                            if i == j && t > s {
                                break;
                            }
                            let a = (i * STATIONS + s) * n + j * STATIONS + t;
                            let b = (j * STATIONS + t) * n + i * STATIONS + s;
                            let value = response[0] * right[0] + response[1] * right[1];
                            compliance[a] += value;
                            if a != b {
                                compliance[b] += value;
                            }
                        }
                    }
                }
            }
        }
        Ok(Self { gap, compliance })
    }

    /// Height-controlled unilateral contact: g=g_free+C*f-d >= 0,
    /// f >= 0 and f_i*g_i=0. d and g [m], f [N], C [m/N].
    /// Solve the active submatrix once per support change; return
    /// (sum(f) [N], 1^T*C_active^-1*1 [N/m]).
    pub(super) fn response(
        &self,
        compression: f64, // [m] imposed normal indentation
        state: &mut ContactState,
    ) -> Result<[f64; 2], &'static str> {
        if compression <= 0.0 {
            return Ok([0.0, 1.0 / self.compliance[0]]);
        }
        let n = self.gap.len();
        let ContactState { active, reaction } = state;
        for _ in 0..4 * n {
            if active.is_empty() {
                active.push(0);
                reaction.push(0.0);
            }
            let matrix: Vec<Vec<_>> = active
                .iter()
                .map(|&i| {
                    active
                        .iter()
                        .map(|&j| self.compliance[i * n + j])
                        .collect()
                })
                .collect();
            let factor = factor_positive(&matrix, 0.0).ok_or("singular normal contact support")?;
            let rhs: Vec<_> = active
                .iter()
                .map(|&i| compression - self.gap[i])
                .collect();
            let trial = solve_factored(&factor, &rhs);
            let to_remove = trial
                .iter()
                .zip(reaction.iter())
                .enumerate()
                .filter(|(_, (&candidate, _))| candidate < -FORCE_TOLERANCE)
                .map(|(i, (&candidate, &old))| (i, old / (old - candidate)))
                .min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((i, step)) = to_remove {
                for (r, &target) in reaction.iter_mut().zip(&trial) {
                    *r = (*r + step * (target - *r)).max(0.0);
                }
                active.swap_remove(i);
                reaction.swap_remove(i);
                continue;
            }
            reaction.copy_from_slice(&trial);
            let mut worst = None;
            let mut minimum = -GAP_TOLERANCE;
            for (i, (gap, row)) in self
                .gap
                .iter()
                .zip(self.compliance.chunks_exact(n))
                .enumerate()
            {
                let displacement: f64 = active // [m] elastic normal displacement
                    .iter()
                    .zip(reaction.iter())
                    .map(|(&j, r)| row[j] * r)
                    .sum();
                let residual = gap + displacement - compression;
                if residual < minimum {
                    minimum = residual;
                    worst = Some(i);
                }
            }
            if let Some(i) = worst {
                if active.contains(&i) {
                    return Err("normal contact residual on the active support");
                }
                if i % STATIONS == STATIONS - 1 {
                    return Err("normal contact reaches the end of the angular grid");
                }
                active.push(i);
                reaction.push(0.0);
            } else {
                let tangent = solve_factored(&factor, &vec![1.0; active.len()]) // [N/m] normal force tangent with respect to compression
                    .iter()
                    .sum();
                return Ok([reaction.iter().sum(), tangent]);
            }
        }
        Err("normal shell contact active set did not converge")
    }
}

/// Evaluate sin(x)/x with the continuous limit at zero; x is dimensionless.
fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        x.sin() / x
    }
}
