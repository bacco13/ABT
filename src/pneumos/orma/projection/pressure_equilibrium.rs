//! Smooth nonnegative structural pressure equilibrium.
//!
//! Solves the load-conserving interior-point problem for structural rib loads [N] with
//! clearance [m] and compliance [m/N]. Uses the implicit tangent for active scalar evaluation
//! and leaves the inflation-supported normal load unchanged.
//!
//! Interior-point regularisation of the structural normal-pressure solve.
//! The inflation-supported part of Fz is not modified.

use super::{equilibrium, RibBuffer, RibMatrix};
use prodeodiff::Scalar;

/// The normalized compliance ridge is dimensionless. It is constant in the
/// normalized problem, so it cannot introduce a derivative at a pivot change.
const RIDGE: f64 = 1.0e-10;
const KKT_TOLERANCE: f64 = 1.0e-8; // [-] normalized equilibrium convergence tolerance

/// Strictly convex residual-pressure equilibrium.
///
/// w_i=F_i/F_res [-], Cbar=C/mean(diag C) [-],
/// gbar=(g-g_0)/(F_res*mean(diag C)) [-].
/// Minimize 0.5*w^T*Cbar*w + gbar^T*w - beta*sum(log(w_i)),
/// subject to sum(w)=1 and w_i>0. The compact dimensionless parameter
/// beta=(smoothing/n)^2 rounds support activation without changing Fz.
/// For beta>0 the KKT Hessian is positive definite and the solution
/// varies smoothly with the geometry and compliance.
pub(super) fn smooth_residual_loads<V: Scalar>(
    compliance: &RibMatrix<V>,
    gap: &[V],
    force: V, // [N] structural normal force to distribute
    smoothing: f64,
    nested: bool,
) -> Option<RibBuffer<V>> {
    let n = gap.len();
    let c = V::from_f64;
    if n == 0 || force <= V::ZERO || smoothing <= 0.0 {
        return None;
    }
    let scale = (0..n).fold(V::ZERO, |a, i| a + compliance[i][i]) / c(n as f64); // [m/N] mean compliance diagonal used to normalize the KKT problem
    if scale <= V::ZERO {
        return None;
    }
    let mut normalized = compliance.map(|x| x / scale); // [-] dimensionless compliance matrix
    for i in 0..n {
        normalized[i][i] = normalized[i][i] + c(RIDGE);
    }
    let relative: Vec<_> = gap // [-] dimensionless clearance relative to the first rib
        .iter()
        .map(|&x| (x - gap[0]) / (force * scale))
        .collect();
    let a = normalized.map(|x| x.to_f64());
    let b: Vec<_> = relative.iter().map(|x| x.to_f64()).collect();
    let beta = (smoothing / n as f64).powi(2); // [-] log-barrier strength
    let active: Vec<_> = (0..n).collect();
    let w = primal(&a, &b, beta, &active)?; // [-] normalized positive structural load fractions
    let mut result = RibBuffer::new(V::ZERO);
    if std::any::type_name::<V>() == "f64" {
        result.extend(w.iter().map(|&x| force * c(x)));
        return Some(result);
    }
    if nested {
        // Generic Newton lifting preserves mixed second derivatives rather
        // than replacing the Hessian by a primal-only matrix.
        let mut weights: Vec<V> = w.iter().map(|&x| c(x)).collect(); // [-] normalized rib force fractions
        for _ in 0..3 {
            let (step, _) = newton(&normalized, &relative, c(beta), &weights, &active)?;
            for i in 0..n {
                weights[i] = weights[i] + step[i];
            }
        }
        result.extend(weights.iter().map(|&x| force * x));
        return Some(result);
    }
    // First-order scalar path: differentiate the converged KKT equation.
    // H dw + dCbar*w + dgbar = dlambda, sum(dw)=0.
    let (_, h) = gradient_and_hessian(&a, &b, beta, &w);
    let mut factor = RibMatrix::zero(n);
    factor.factor_active(&h, &active, 0.0)?;
    let mut unit = vec![1.0; n];
    factor.solve_in_place(&mut unit);
    let mut dw: Vec<V> = (0..n)
        .map(|i| {
            let mut r = relative[i] - c(b[i]);
            for j in 0..n {
                r = r + (normalized[i][j] - c(a[i][j])) * c(w[j]);
            }
            -r
        })
        .collect();
    factor.map(c).solve_in_place(&mut dw);
    let lambda = -dw.iter().copied().fold(V::ZERO, |a, b| a + b) / c(unit.iter().sum::<f64>()); // [-] normalized force-constraint multiplier
    result.extend((0..n).map(|i| force * (c(w[i]) + dw[i] + lambda * c(unit[i]))));
    Some(result)
}

/// KKT gradient [-] and Hessian [-] of the normalized objective.
fn gradient_and_hessian<V: Scalar>(
    a: &RibMatrix<V>,
    b: &[V],
    beta: V, // [-] log-barrier strength
    w: &[V],
) -> (Vec<V>, RibMatrix<V>) {
    let mut h = a.map(|x| x);
    let grad = (0..w.len()) // [-] normalized KKT gradient
        .map(|i| {
            h[i][i] = h[i][i] + beta / (w[i] * w[i]);
            a[i].iter()
                .zip(w)
                .fold(b[i] - beta / w[i], |s, (&x, &y)| s + x * y)
        })
        .collect();
    (grad, h)
}

/// Equality-constrained Newton step, using one factorization and two
/// back-solves. The normalized force constraint is enforced at every step.
fn newton<V: Scalar>(
    a: &RibMatrix<V>,
    b: &[V],
    beta: V, // [-] log-barrier strength
    w: &[V],
    active: &[usize],
) -> Option<(Vec<V>, Vec<V>)> {
    let (grad, h) = gradient_and_hessian(a, b, beta, w);
    let n = w.len();
    let mut factor = RibMatrix::zero(n);
    factor.factor_active(&h, active, V::ZERO)?;
    // Center the gradient before the two solves. The multiplier is
    // arbitrary in the constrained subspace, and a large common offset
    // need not be cancelled between two large Newton terms.
    let center = grad[0];
    let mut step: Vec<V> = grad.iter().map(|&g| center - g).collect(); // [-] Newton correction to the normalized load fractions
    let mut unit = vec![V::ONE; n];
    factor.solve_in_place(&mut step);
    factor.solve_in_place(&mut unit);
    let sum = |v: &[V]| v.iter().copied().fold(V::ZERO, |s, x| s + x);
    let lambda = (V::ONE - sum(w) - sum(&step)) / sum(&unit); // [-] normalized force-constraint multiplier
    for i in 0..n {
        step[i] = step[i] + lambda * unit[i];
    }
    Some((step, grad))
}

/// Reuse the dense Newton buffers across iterations. Only the diagonal
/// barrier Hessian changes; the off-diagonal shell compliance is constant.
struct PrimalWorkspace {
    hessian: RibMatrix<f64>,
    factor: RibMatrix<f64>,
    gradient: Vec<f64>,
    step: Vec<f64>, // [-] Newton correction to the normalized load fractions
    unit: Vec<f64>,
}
impl PrimalWorkspace {
    /// Allocate reusable normalized KKT gradient, Hessian and factor buffers.
    fn new(a: &RibMatrix<f64>) -> Self {
        let n = a.len();
        Self {
            hessian: a.map(|x| x),
            factor: RibMatrix::zero(n),
            gradient: vec![0.0; n],
            step: vec![0.0; n],
            unit: vec![1.0; n],
        }
    }

    /// Update the normalized barrier gradient and diagonal Hessian for the current positive load
    /// fractions.
    fn evaluate(&mut self, a: &RibMatrix<f64>, b: &[f64], beta: f64, w: &[f64]) {
        for i in 0..w.len() {
            self.gradient[i] = a[i]
                .iter()
                .zip(w)
                .fold(b[i] - beta / w[i], |s, (&x, &y)| s + x * y);
            self.hessian[i][i] = a[i][i] + beta / (w[i] * w[i]);
        }
    }

    /// Solve the normalized equality-constrained Newton direction.
    fn direction(&mut self, w: &[f64], active: &[usize]) -> Option<()> {
        self.factor
            .factor_active(&self.hessian, active, 0.0)?;
        let centre = self.gradient[0];
        for i in 0..w.len() {
            self.step[i] = centre - self.gradient[i];
        }
        self.unit.fill(1.0);
        self.factor.solve_in_place(&mut self.step);
        self.factor.solve_in_place(&mut self.unit);
        let lambda = (1.0 - w.iter().sum::<f64>() - self.step.iter().sum::<f64>()) // [-] normalized force-constraint multiplier
            / self.unit.iter().sum::<f64>();
        for i in 0..w.len() {
            self.step[i] += lambda * self.unit[i];
        }
        Some(())
    }
}

/// Initial positive pressure estimate from the hard equilibrium.
/// Freeze off-diagonal compliance and solve each diagonal KKT equation
/// a_ii*w_i² + q_i*w_i - beta = 0 [-], including inactive pressure hats.
/// This is only a predictor; the subsequent coupled solve still enforces
/// the same full nonlinear KKT system and exact normalized force.
fn barrier_predictor(
    a: &RibMatrix<f64>,
    b: &[f64],
    beta: f64, // [-] log-barrier strength
    hard: &super::Equilibrium<f64>,
) -> Option<Vec<f64>> {
    let mut w: Vec<_> = (0..b.len()) // [-] normalized positive structural load fractions
        .map(|i| {
            let diagonal = a[i][i];
            let q = b[i] - hard.depth
                + a[i]
                    .iter()
                    .zip(hard.forces.iter())
                    .map(|(&x, &y)| x * y)
                    .sum::<f64>()
                - diagonal * hard.forces[i];
            let root = q.hypot(2.0 * (diagonal * beta).sqrt());
            if q >= 0.0 {
                2.0 * beta / (root + q)
            } else {
                (root - q) / (2.0 * diagonal)
            }
        })
        .collect();
    if w.iter().any(|&x| x <= 0.0 || !x.is_finite()) {
        return None;
    }
    let sum = w.iter().sum::<f64>();
    for x in &mut w {
        *x /= sum;
    }
    Some(w)
}

/// Solve the primal KKT system. The diagonal predictor accelerates both
/// nearly unloaded and fully active rows. If its starting point is poorly
/// conditioned, retry from the conservative interior blend.
fn primal(a: &RibMatrix<f64>, b: &[f64], beta: f64, active: &[usize]) -> Option<Vec<f64>> {
    let n = b.len();
    let hard = equilibrium(a, b, 1.0);
    if let Some(start) = hard
        .as_ref()
        .and_then(|e| barrier_predictor(a, b, beta, e))
    {
        if let Some(weights) = primal_from(a, b, beta, active, start) {
            return Some(weights);
        }
    }
    let start = (0..n)
        .map(|i| {
            hard.as_ref().map_or(1.0 / n as f64, |e| {
                0.98 * e.forces[i] + 0.02 / n as f64
            })
        })
        .collect();
    let result = primal_from(a, b, beta, active, start);
    if result.is_none() {
        eprintln!("pressure KKT solve failed for both initialisations");
    }
    result
}

/// Fraction-to-boundary line search with a stationarity convergence check.
/// A nearly unloaded rib can have a tiny Newton step despite a large KKT
/// residual, so a small step by itself is not accepted as convergence.
fn primal_from(
    a: &RibMatrix<f64>,
    b: &[f64],
    beta: f64, // [-] log-barrier strength
    active: &[usize],
    mut w: Vec<f64>,
) -> Option<Vec<f64>> {
    let n = b.len();
    let mut workspace = PrimalWorkspace::new(a);
    for _ in 0..160 {
        workspace.evaluate(a, b, beta, &w);
        let lo = workspace
            .gradient
            .iter()
            .fold(f64::INFINITY, |m, &x| m.min(x));
        let hi = workspace
            .gradient
            .iter()
            .fold(f64::NEG_INFINITY, |m, &x| m.max(x));
        if hi - lo <= KKT_TOLERANCE * (1.0 + hi.abs().max(lo.abs())) {
            let sum = w.iter().sum::<f64>();
            w.iter_mut().for_each(|x| *x /= sum);
            return Some(w);
        }
        workspace.direction(&w, active)?;
        let step = &workspace.step; // [-] Newton correction to the normalized load fractions
                                    // Evaluate the objective change analytically, avoiding subtraction
                                    // of nearly equal objective values at a converged pressure.
        let mean = 0.5 * (hi + lo);
        let slope = step
            .iter()
            .zip(&workspace.gradient)
            .map(|(&d, &g)| d * (g - mean))
            .sum::<f64>();
        let quad = (0..n)
            .map(|i| {
                step[i]
                    * a[i]
                        .iter()
                        .zip(step)
                        .map(|(&x, &y)| x * y)
                        .sum::<f64>()
            })
            .sum::<f64>();
        let mut boundary = 1.0_f64;
        for (&x, &d) in w.iter().zip(step) {
            if d < 0.0 {
                boundary = boundary.min(-0.95 * x / d);
            }
        }
        let mut damping = boundary;
        let mut accepted = false;
        for _ in 0..32 {
            let barrier = (0..n)
                .map(|i| {
                    let t = damping * step[i] / w[i];
                    // t-log(1+t) is quadratic near zero; use its Taylor
                    // expansion to retain accuracy for very small steps.
                    if t.abs() < 1e-4 {
                        t * t * (0.5 + t * (-1.0 / 3.0 + t * 0.25))
                    } else {
                        t - t.ln_1p()
                    }
                })
                .sum::<f64>();
            let change = damping * slope + 0.5 * damping * damping * quad + beta * barrier;
            if change.is_finite() && change <= 1e-4 * damping * slope {
                for i in 0..n {
                    w[i] += damping * step[i];
                }
                accepted = true;
                break;
            }
            damping *= 0.5;
        }
        if !accepted {
            // Residual reduction is also valid at floating-point objective
            // resolution. Allocate a trial vector only on this rare path.
            let mut d = boundary;
            let mut trial = vec![0.0; n];
            for _ in 0..32 {
                for i in 0..n {
                    trial[i] = w[i] + d * step[i];
                }
                let mut mn = f64::INFINITY;
                let mut mx = f64::NEG_INFINITY;
                for i in 0..n {
                    let g = a[i]
                        .iter()
                        .zip(&trial)
                        .fold(b[i] - beta / trial[i], |s, (&x, &y)| s + x * y);
                    mn = mn.min(g);
                    mx = mx.max(g);
                }
                if mx - mn < hi - lo {
                    w = trial;
                    accepted = true;
                    break;
                }
                d *= 0.5;
            }
        }
        if !accepted {
            return None;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::{ModelType, Tangent};

    /// Build the small test compliance matrix used in the pressure equilibrium checks.
    fn compliance<V: Scalar>() -> RibMatrix<V> {
        let mut matrix = RibMatrix::zero(3);
        for i in 0..3 {
            for j in 0..3 {
                matrix[i][j] = V::from_f64(if i == j { 1e-5 } else { 2e-6 });
            }
        }
        matrix
    }

    /// Regression check: positive loads and force conservation even during support changes.
    #[test]
    fn positive_loads_and_force_conservation_even_during_support_changes() {
        for gap in [0.0, 0.001, 0.01, 0.1, 10.0] {
            let f = smooth_residual_loads(
                &compliance::<f64>(),
                &[0.0, gap, -0.002],
                500.0,
                0.5,
                false,
            )
            .unwrap();
            assert!(f.iter().all(|&x| x > 0.0));
            assert!((f.iter().sum::<f64>() - 500.0).abs() < 1e-9);
        }
    }

    /// Regression check: tangent matches load and gap finite differences.
    #[test]
    fn tangent_matches_load_and_gap_finite_differences() {
        type Ad = Tangent<f64, 2>;
        let mut gap = [Ad::c(0.0), Ad::c(0.001), Ad::c(-0.002)];
        let mut force = Ad::c(500.0);
        Ad::seed(&mut gap[1], 0);
        Ad::seed(&mut force, 1);
        let loads = smooth_residual_loads(&compliance(), &gap, force, 0.5, false).unwrap();
        let evaluate = |g, f| {
            smooth_residual_loads(
                &compliance::<f64>(),
                &[0.0, g, -0.002],
                f,
                0.5,
                false,
            )
            .unwrap()
        };
        let (gp, gm) = (
            evaluate(0.001 + 1e-8, 500.0),
            evaluate(0.001 - 1e-8, 500.0),
        );
        let (fp, fm) = (evaluate(0.001, 500.001), evaluate(0.001, 499.999));
        for (i, &load) in loads.iter().enumerate() {
            let gd = (gp[i] - gm[i]) / 2e-8;
            let fd = (fp[i] - fm[i]) / 0.002;
            assert!((Ad::derivative(load, 0) - gd).abs() < 1e-5 * gd.abs().max(1.0));
            assert!((Ad::derivative(load, 1) - fd).abs() < 1e-6);
        }
        assert!(
            loads
                .iter()
                .map(|&x| Ad::derivative(x, 0))
                .sum::<f64>()
                .abs()
                < 1e-7
        );
        assert!(
            (loads
                .iter()
                .map(|&x| Ad::derivative(x, 1))
                .sum::<f64>()
                - 1.0)
                .abs()
                < 1e-12
        );
    }
}
