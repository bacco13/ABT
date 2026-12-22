//! Dense numerical kernels for natural-section equilibrium.
//!
//! Factors positive matrices, solves the associated systems and forms numerical Hessians for
//! the initialisation-only equilibrium. The caller defines the coordinate, energy and residual
//! units.

use prodeodiff::Scalar;

/// Cholesky-factor a positive-definite matrix with the supplied diagonal shift.
pub(in crate::pneumos) fn factor_positive<V: Scalar>(matrix: &[Vec<V>], shift: V) -> Option<Vec<Vec<V>>> {
    let n = matrix.len();
    let mut lower = vec![vec![V::ZERO; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let sum = (0..j).fold(V::ZERO, |sum, k| sum + lower[i][k] * lower[j][k]);
            if i == j {
                let pivot = matrix[i][i] + shift - sum;
                if !pivot.is_finite() || pivot <= V::ZERO {
                    return None;
                }
                lower[i][j] = pivot.sqrt();
            } else {
                lower[i][j] = (matrix[i][j] - sum) / lower[j][j];
            }
        }
    }
    Some(lower)
}

/// Solve the system using the lower Cholesky factor and its transpose.
pub(in crate::pneumos) fn solve_factored<V: Scalar>(lower: &[Vec<V>], rhs: &[V]) -> Vec<V> {
    let n = rhs.len();
    let mut x = rhs.to_vec();
    for i in 0..n {
        let sum = (0..i).fold(V::ZERO, |sum, j| sum + lower[i][j] * x[j]);
        x[i] = (x[i] - sum) / lower[i][i];
    }
    for i in (0..n).rev() {
        let sum = (i + 1..n).fold(V::ZERO, |sum, j| sum + lower[j][i] * x[j]);
        x[i] = (x[i] - sum) / lower[i][i];
    }
    x
}

/// Factor and solve a positive-definite system, returning None on factorisation failure.
pub(super) fn positive_solve(matrix: &[Vec<f64>], rhs: &[f64], shift: f64) -> Option<Vec<f64>> {
    factor_positive(matrix, shift).map(|lower| solve_factored(&lower, rhs))
}

/// Differentiate the supplied gradient by central differences and symmetrise the tangent.
pub(super) fn hessian(x: &[f64], gradient: impl Fn(&[f64]) -> Vec<f64>) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.0; x.len()]; x.len()];
    let mut sample = x.to_vec();
    let eps = 2e-7;
    for i in 0..x.len() {
        sample[i] = x[i] + eps;
        let plus = gradient(&sample);
        sample[i] = x[i] - eps;
        let minus = gradient(&sample);
        sample[i] = x[i];
        for j in 0..x.len() {
            h[i][j] = (plus[j] - minus[j]) / (2.0 * eps);
        }
    }
    for i in 0..x.len() {
        for j in 0..i {
            let average = 0.5 * (h[i][j] + h[j][i]);
            h[i][j] = average;
            h[j][i] = average;
        }
    }
    h
}

/// Find the stationary point by regularised Newton steps and backtracking.
pub(super) fn equilibrate(
    x: &mut [f64],
    energy: impl Fn(&[f64]) -> f64,
    gradient: impl Fn(&[f64]) -> Vec<f64>,
    admissible: impl Fn(&[f64]) -> bool,
) -> Result<f64, &'static str> {
    for _ in 0..45 {
        let g = gradient(x);
        let residual = g.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()));
        if residual < 0.02 {
            // Check local stability on the free coordinates.
            let h = hessian(x, &gradient);
            positive_solve(&h, &g, 0.0).ok_or("unstable inflated section")?;
            return Ok(residual);
        }
        let value = energy(x);
        let h = hessian(x, &gradient);
        let rhs: Vec<_> = g.iter().map(|r| -r).collect();
        let mut shift = 0.0;
        let mut accepted = false;
        for _ in 0..14 {
            if let Some(step) = positive_solve(&h, &rhs, shift) {
                let slope = g
                    .iter()
                    .zip(&step)
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
                let mut scale = 1.0;
                for _ in 0..20 {
                    let candidate: Vec<_> = x
                        .iter()
                        .zip(&step)
                        .map(|(x, d)| x + scale * d)
                        .collect();
                    if admissible(&candidate) && energy(&candidate) <= value + 1e-4 * scale * slope {
                        x.copy_from_slice(&candidate);
                        accepted = true;
                        break;
                    }
                    scale *= 0.5;
                }
                if accepted {
                    break;
                }
            }
            shift = if shift == 0.0 { 1.0e3 } else { 5.0 * shift };
        }
        if !accepted {
            return Err("natural shape energy line search failed");
        }
    }
    Err("natural shape did not reach force balance")
}
