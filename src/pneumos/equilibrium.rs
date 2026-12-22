//! Optional steady-state equilibrium around the explicit tyre evaluation.
//!
//! Updates the three carcass states (longitudinal and lateral translations [m], yaw [rad]) to
//! balance brush targets with the carried forces [N] and moment [N m]. Newton corrections use
//! scaled residuals and the shared bus.
//!
//! Optional equilibrium solver around the tyre's explicit evaluation.
//! The TreadSim tread passage is evaluated once per trial; the carcass
//! iteration stays here, outside the normal tyre evaluation path.

use super::{Pneumos, PneumosVariant};
use crate::bus::VehicleBus;
use fabrica::{Bus, Passive};
use std::fmt;

type Fast = Passive<f64>;

/// Converged carcass states and independently evaluated residuals.
#[derive(Debug, Clone, Copy)]
pub struct EquilibriumReport {
    pub iterations: usize,             // [-] Broyden iterations
    pub carcass_residual: [f64; 3],    // [m, m, rad] dx, dy, dtheta balance
    pub carcass_derivatives: [f64; 3], // [m/s, m/s, rad/s] state rates
    pub force_error: [f64; 3],         // [N, N, N m] output minus brush force/moment
}

#[derive(Debug, Clone)]
pub struct EquilibriumError(pub String);
impl fmt::Display for EquilibriumError {
    /// Format the equilibrium failure for diagnostics.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for EquilibriumError {}

/// Three-state Broyden equilibrium wrapper. Kinematics, vertical load, patch
/// geometry and compound must already be evaluated on the bus.
#[derive(Debug, Clone)]
pub struct TyreEquilibriumSolver {
    pub carcass_tolerance: f64, // [m or rad] maximum state residual
    pub max_iterations: usize,  // [-] maximum Broyden steps
}
impl Default for TyreEquilibriumSolver {
    /// Use the default steady-state solver tolerances and iteration limits.
    fn default() -> Self {
        Self {
            carcass_tolerance: 1.0e-9,
            max_iterations: 80,
        }
    }
}
impl TyreEquilibriumSolver {
    /// Solve dx, dy and dtheta such that their explicit derivatives are zero.
    pub fn solve<V: PneumosVariant>(
        &self,
        tyre: &mut Pneumos<V>,
        bus: &mut Bus<VehicleBus<Fast>>,
    ) -> Result<EquilibriumReport, EquilibriumError> {
        if !self.carcass_tolerance.is_finite() || self.carcass_tolerance <= 0.0 {
            return Err(EquilibriumError(
                "invalid carcass tolerance".into(),
            ));
        }
        tyre.stiffness(bus);
        let d = bus.data().tyres.at(tyre.corner());
        if ![d.k_longitudinal, d.k_lateral_effective, d.k_torsional]
            .iter()
            .all(|x| x.is_finite() && *x > 0.0)
        {
            return Err(EquilibriumError(
                "invalid carcass stiffness".into(),
            ));
        }
        let initial = [d.dx, d.dy, d.dtheta]; // [m, m, rad] initial guess
        let lat_scale = (d.mu_static * d.f_z / d.k_lateral_effective).abs(); // [m] Lateral deflection at the friction load scale
        let yaw_scale = (d.mu_static * d.f_z * d.contact_patch_length * 0.5 / d.k_torsional).abs(); // [rad] Twist at the friction moment scale
        let seeds = [
            initial,
            [0.0; 3],
            [0.0, lat_scale * 0.3, yaw_scale * 0.2],
            [0.0, -lat_scale * 0.3, -yaw_scale * 0.2],
            [0.0, lat_scale * 0.6, -yaw_scale * 0.2],
            [0.0, -lat_scale * 0.6, yaw_scale * 0.2],
        ];
        let mut last = EquilibriumError("no equilibrium seed attempted".into());
        for seed in seeds {
            match self.solve_from(tyre, bus, seed) {
                Ok(report) => return Ok(report),
                Err(error) => last = error,
            }
        }
        Err(last)
    }

    /// Solve the steady carcass state from the supplied initial guess using scaled Newton
    /// corrections.
    fn solve_from<V: PneumosVariant>(
        &self,
        tyre: &mut Pneumos<V>,
        bus: &mut Bus<VehicleBus<Fast>>,
        mut state: [f64; 3], // [m, m, rad] Trial longitudinal, lateral and yaw deflections
    ) -> Result<EquilibriumReport, EquilibriumError> {
        let mut residual = self.residual(tyre, bus, state)?;
        if max_abs(residual) <= self.carcass_tolerance {
            return Ok(self.report(tyre, bus, 0, residual));
        }
        let mut jacobian = self.jacobian(tyre, bus, state, residual)?;
        for iteration in 1..=self.max_iterations {
            // Use the largest numerical component in fixed metre/radian coordinates.
            let norm = max_abs(residual);
            let mut accepted = None;
            for attempt in 0..2 {
                if attempt == 1 {
                    jacobian = self.jacobian(tyre, bus, state, residual)?;
                }
                let direction = solve_3x3(jacobian, residual.map(|v| -v))
                    .ok_or_else(|| EquilibriumError("singular Broyden Jacobian".into()))?;
                let mut factor = 1.0; // [-] Line-search fraction of the proposed state step
                for _ in 0..24 {
                    let trial = std::array::from_fn(|i| state[i] + factor * direction[i]);
                    if let Ok(next) = self.residual(tyre, bus, trial) {
                        if max_abs(next) < norm {
                            accepted = Some((trial, next));
                            break;
                        }
                    }
                    factor *= 0.5;
                }
                if accepted.is_some() {
                    break;
                }
            }
            let (next_state, next_residual) = accepted.ok_or_else(|| {
                EquilibriumError(format!(
                    "Broyden line search failed at residual {norm:.3e}"
                ))
            })?;
            let step = std::array::from_fn::<_, 3, _>(|i| next_state[i] - state[i]);
            let change = std::array::from_fn::<_, 3, _>(|i| next_residual[i] - residual[i]);
            // Broyden uses a Euclidean metric in numerical coordinates reported in metres and radians.
            let denominator = dot(step, step);
            if denominator > 1.0e-30 {
                for row in 0..3 {
                    let correction = (change[row] - dot(jacobian[row], step)) / denominator;
                    for column in 0..3 {
                        jacobian[row][column] += correction * step[column];
                    }
                }
            }
            state = next_state;
            residual = next_residual;
            if max_abs(residual) <= self.carcass_tolerance {
                return Ok(self.report(tyre, bus, iteration, residual));
            }
        }
        Err(EquilibriumError(format!(
            "carcass did not converge in {} iterations; residual {:.3e}",
            self.max_iterations,
            max_abs(residual)
        )))
    }

    /// Evaluate the scaled imbalance of the brush target and carcass equilibrium.
    fn residual<V: PneumosVariant>(
        &self,
        tyre: &mut Pneumos<V>,
        bus: &mut Bus<VehicleBus<Fast>>,
        state: [f64; 3],
    ) -> Result<[f64; 3], EquilibriumError> {
        if !state.iter().all(|x| x.is_finite()) {
            return Err(EquilibriumError(
                "non-finite carcass state".into(),
            ));
        }
        let d = bus.data_mut().tyres.at_mut(tyre.corner());
        (d.dx, d.dy, d.dtheta) = (state[0], state[1], state[2]);
        tyre.forces_and_dynamics(bus);
        let d = bus.data().tyres.at(tyre.corner());
        // [m, m, rad] Carcass states minus the deflections implied by the brush loads.
        let result = [
            d.dx - d.f_x_brush / d.k_longitudinal,
            d.dy - d.f_y_brush / d.k_lateral_effective,
            d.dtheta - d.m_z_yaw_brush / d.k_torsional,
        ];
        if !result.iter().all(|x| x.is_finite()) {
            return Err(EquilibriumError(
                "non-finite force balance".into(),
            ));
        }
        Ok(result)
    }

    /// Differentiate the scaled residual with respect to the scaled carcass state.
    fn jacobian<V: PneumosVariant>(
        &self,
        tyre: &mut Pneumos<V>,
        bus: &mut Bus<VehicleBus<Fast>>,
        state: [f64; 3],
        residual: [f64; 3], // [m, m, rad] Baseline displacement balance
    ) -> Result<[[f64; 3]; 3], EquilibriumError> {
        // Jacobian units depend on the residual row and perturbed state column.
        let mut result = [[0.0; 3]; 3];
        for column in 0..3 {
            let delta = 1.0e-6 * state[column].abs().max(1.0); // [m or rad] perturbation
            let mut trial = state;
            trial[column] += delta;
            let next = self.residual(tyre, bus, trial)?;
            for row in 0..3 {
                result[row][column] = (next[row] - residual[row]) / delta;
            }
        }
        Ok(result)
    }

    /// Package the converged state, residual and iteration count for diagnostics.
    fn report<V: PneumosVariant>(
        &self,
        tyre: &Pneumos<V>,
        bus: &Bus<VehicleBus<Fast>>,
        iterations: usize, // [-] number of steady-state Newton iterations
        carcass_residual: [f64; 3],
    ) -> EquilibriumReport {
        let d = bus.data().tyres.at(tyre.corner());
        EquilibriumReport {
            iterations,
            carcass_residual,
            carcass_derivatives: [d.dx_dot, d.dy_dot, d.dtheta_dot],
            force_error: [d.f_x - d.f_x_brush, d.f_y - d.f_y_brush, d.m_z - d.m_z_brush],
        }
    }
}
/// Return the infinity norm of the scaled three-component residual.
fn max_abs<const N: usize>(v: [f64; N]) -> f64 {
    v.into_iter().fold(0.0, |a, x| a.max(x.abs()))
}
/// Return the inner product of the two three-component vectors.
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
/// Solve the three-state Newton linear system using pivoted elimination.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let pivot = (c..3).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if !a[pivot][c].is_finite() || a[pivot][c].abs() < 1e-14 {
            return None;
        }
        a.swap(c, pivot);
        b.swap(c, pivot);
        for row in c + 1..3 {
            let factor = a[row][c] / a[c][c];
            for k in c..3 {
                a[row][k] -= factor * a[c][k];
            }
            b[row] -= factor * b[c];
        }
    }
    let mut x = [0.0; 3];
    for row in (0..3).rev() {
        x[row] = (b[row]
            - ((row + 1)..3)
                .map(|j| a[row][j] * x[j])
                .sum::<f64>())
            / a[row][row];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}
