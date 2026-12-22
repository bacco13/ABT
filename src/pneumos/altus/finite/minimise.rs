//! Limited-memory BFGS for finite shell equilibrium.
//!
//! Minimises the supplied scalar objective in its whitened coordinates using stored gradient
//! and step pairs. All vectors are optimisation coordinates; their scaling is supplied by the
//! caller.

use std::collections::VecDeque;

const HISTORY: usize = 20; // [-] retained BFGS step and gradient pairs
const ITERATIONS: usize = 400; // [-] maximum optimizer iterations

/// Minimise the objective using limited-memory BFGS; return the infinity norm of the final
/// gradient.
pub(super) fn minimise(state: &mut [f64], mut evaluate: impl FnMut(&[f64], &mut [f64]) -> f64) -> f64 {
    let count = state.len();
    let mut history: VecDeque<(Vec<f64>, Vec<f64>, f64)> = VecDeque::with_capacity(HISTORY);
    let mut g = vec![0.0; count];
    let mut trial_g = vec![0.0; count];
    let mut trial = vec![0.0; count];
    let mut direction = vec![0.0; count];
    let mut alpha = [0.0; HISTORY];
    let mut value = evaluate(state, &mut g);
    if !value.is_finite() || g.iter().any(|v| !v.is_finite()) {
        return f64::INFINITY;
    }
    for _ in 0..ITERATIONS {
        if norm_inf(&g) < 2.0e-6 {
            break;
        }
        direction.copy_from_slice(&g);
        for (i, (s, y, inverse)) in history.iter().enumerate().rev() {
            alpha[i] = inverse * dot(&direction, s);
            axpy(&mut direction, y, -alpha[i]);
        }
        let scale = history
            .back()
            .map_or(1.0, |(s, y, _)| dot(s, y) / dot(y, y));
        for v in &mut direction {
            *v *= scale;
        }
        for (i, (s, y, inverse)) in history.iter().enumerate() {
            let beta = inverse * dot(&direction, y);
            axpy(&mut direction, s, alpha[i] - beta);
        }
        let descent = dot(&g, &direction);
        if !descent.is_finite() || descent <= 0.0 {
            break;
        }
        let mut step = 1.0;
        let mut accepted = None;
        for _ in 0..26 {
            for ((target, &x), &d) in trial.iter_mut().zip(state.iter()).zip(&direction) {
                *target = x - step * d;
            }
            let next = evaluate(&trial, &mut trial_g);
            if next.is_finite()
                && next <= value - 1.0e-4 * step * descent
                && trial_g.iter().all(|v| v.is_finite())
            {
                accepted = Some(next);
                break;
            }
            step *= 0.5;
        }
        let Some(next) = accepted else {
            break;
        };
        let s: Vec<_> = trial
            .iter()
            .zip(state.iter())
            .map(|(a, b)| a - b)
            .collect();
        let y: Vec<_> = trial_g
            .iter()
            .zip(&g)
            .map(|(a, b)| a - b)
            .collect();
        let sy = dot(&s, &y);
        if sy > 1.0e-12 {
            if history.len() == HISTORY {
                history.pop_front();
            }
            history.push_back((s, y, 1.0 / sy));
        }
        state.copy_from_slice(&trial);
        std::mem::swap(&mut g, &mut trial_g);
        if (value - next).abs() < 3.0e-13 * next.abs().max(1.0) {
            break;
        }
        value = next;
    }
    norm_inf(&g)
}

/// Inner product of two vectors (units are the product of the input units).
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Accumulate y += a*x in the optimizer's scaled coordinates.
fn axpy(x: &mut [f64], y: &[f64], a: f64) {
    for (x, y) in x.iter_mut().zip(y) {
        *x += a * y;
    }
}

/// Return the largest absolute component, in the units of the input vector.
fn norm_inf(values: &[f64]) -> f64 {
    values
        .iter()
        .fold(0.0_f64, |maximum, x| maximum.max(x.abs()))
}
