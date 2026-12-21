//! Legendre nodes, and interpolation at them.
//!
//! A port of `LegendreBarycentric` and the node computation it rests on.
//!
//! Interpolating at evenly spaced points goes wrong as the degree rises — the
//! fit oscillates wildly near the ends. Legendre nodes cluster towards the
//! ends and cure it, which is what makes them the right choice for a
//! pseudospectral method: a collocation scheme places its unknowns at these
//! points and differentiates the interpolant through them.
//!
//! Evaluation is by the barycentric formula, which is both quicker and better
//! behaved numerically than forming the Lagrange polynomials.

use prodeodiff::Scalar;

/// Which family of nodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NodeType {
    /// Lobatto: both endpoints included.
    Lobatto,
    /// Radau: the left endpoint only.
    Radau,
}

/// Legendre–Gauss–Lobatto nodes and quadrature weights on `[-1, 1]`.
///
/// The nodes are `±1` together with the roots of `P'_{n-1}`, found by Newton
/// from the Chebyshev points, which are close enough to converge in a few
/// steps.
pub fn legendre_gauss_lobatto(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 2, "Lobatto quadrature needs at least two nodes");
    let degree = n - 1;
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];

    for i in 0..n {
        // Chebyshev–Gauss–Lobatto as the starting guess.
        let mut x = (core::f64::consts::PI * i as f64 / degree as f64).cos();
        for _ in 0..100 {
            let (p, dp, ddp) = legendre(degree, x);
            // Newton on P'(x) = 0, with the endpoints held fixed.
            if i == 0 || i == n - 1 {
                break;
            }
            let step = dp / ddp;
            x -= step;
            if step.abs() < 1e-15 {
                let _ = p;
                break;
            }
        }
        if i == 0 {
            x = 1.0;
        }
        if i == n - 1 {
            x = -1.0;
        }
        let (p, _, _) = legendre(degree, x);
        nodes[i] = x;
        weights[i] = 2.0 / ((degree * n) as f64 * p * p);
    }

    // Ascending, as a table is expected to be.
    let mut pairs: Vec<(f64, f64)> = nodes.into_iter().zip(weights).collect();
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("a node is not a number"));
    (pairs.iter().map(|p| p.0).collect(), pairs.iter().map(|p| p.1).collect())
}

/// Legendre–Gauss–Radau nodes and weights on `[-1, 1]`: the left endpoint,
/// and the roots of `P_{n-1} + P_n`.
pub fn legendre_gauss_radau(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 2, "Radau quadrature needs at least two nodes");
    let mut nodes = vec![-1.0; n];
    let mut weights = vec![0.0; n];

    for (i, node) in nodes.iter_mut().enumerate().skip(1) {
        // The usual starting spread for these roots. A cruder guess makes
        // Newton converge on a root it has already found, which shows up as
        // repeated nodes rather than as a failure.
        let mut x = -(2.0 * core::f64::consts::PI * i as f64 / (2.0 * n as f64 - 1.0)).cos();
        for _ in 0..100 {
            let (p_previous, _, _) = legendre(n - 1, x);
            let (p, dp, _) = legendre(n, x);
            let f = p_previous + p;
            let (_, dp_previous, _) = legendre(n - 1, x);
            let df = dp_previous + dp;
            let step = f / df;
            x -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        *node = x;
    }

    let degree = n - 1;
    for (i, node) in nodes.iter().enumerate() {
        let (p, _, _) = legendre(degree, *node);
        weights[i] = if i == 0 {
            2.0 / (n * n) as f64
        } else {
            (1.0 - node) / ((n * n) as f64 * p * p)
        };
    }

    let mut pairs: Vec<(f64, f64)> = nodes.into_iter().zip(weights).collect();
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("a node is not a number"));
    (pairs.iter().map(|p| p.0).collect(), pairs.iter().map(|p| p.1).collect())
}

/// `P_n(x)`, and its first two derivatives, by the standard recurrence.
fn legendre(n: usize, x: f64) -> (f64, f64, f64) {
    if n == 0 {
        return (1.0, 0.0, 0.0);
    }
    let (mut previous, mut current) = (1.0, x);
    for k in 2..=n {
        let k = k as f64;
        let next = ((2.0 * k - 1.0) * x * current - (k - 1.0) * previous) / k;
        previous = current;
        current = next;
    }
    let n = n as f64;
    // From the recurrences for the derivatives, which need the previous
    // polynomial as well as this one.
    let denominator = 1.0 - x * x;
    let (first, second) = if denominator.abs() < 1e-14 {
        // At the endpoints the general form is indeterminate; the limits are
        // known in closed form.
        let sign = if x > 0.0 { 1.0 } else { -1.0 };
        let first = 0.5 * n * (n + 1.0) * sign.powi((n as i32) + 1);
        let second = 0.125 * (n - 1.0) * n * (n + 1.0) * (n + 2.0) * sign.powi(n as i32);
        (first, second)
    } else {
        let first = n * (previous - x * current) / denominator;
        let second = (2.0 * x * first - n * (n + 1.0) * current) / denominator;
        (first, second)
    };
    (current, first, second)
}

/// Interpolation at Legendre nodes, evaluated barycentrically.
#[derive(Clone, Debug)]
pub struct LegendreBarycentric<S: Scalar> {
    /// The nodes, on the interval the caller gave.
    nodes: Vec<S>,
    /// The value at each node.
    values: Vec<S>,
    /// The barycentric weight of each node.
    weights: Vec<S>,
}

impl<S: Scalar> LegendreBarycentric<S> {
    /// The nodes of a fit with `n` points on `[-1, 1]`.
    pub fn nodes_on_canonical_interval(n: usize, node_type: NodeType) -> Vec<f64> {
        match node_type {
            NodeType::Lobatto => legendre_gauss_lobatto(n).0,
            NodeType::Radau => legendre_gauss_radau(n).0,
        }
    }

    /// The nodes of a fit with `n` points, mapped onto `[low, high]`.
    pub fn nodes_on(n: usize, node_type: NodeType, low: f64, high: f64) -> Vec<f64> {
        let middle = 0.5 * (low + high);
        let half_width = 0.5 * (high - low);
        Self::nodes_on_canonical_interval(n, node_type)
            .into_iter()
            .map(|node| middle + half_width * node)
            .collect()
    }

    /// From nodes and the values sampled at them.
    ///
    /// The nodes need not be Legendre ones — the barycentric formula works
    /// for any distinct points — but the conditioning is only good if they
    /// are.
    ///
    /// # Panics
    ///
    /// If there are fewer than two nodes, or the counts disagree.
    pub fn new(nodes: Vec<S>, values: Vec<S>) -> Self {
        assert!(nodes.len() >= 2, "interpolation needs at least two nodes");
        assert_eq!(nodes.len(), values.len(), "one value per node");

        // w_i = 1 / prod_{j != i} (x_i - x_j)
        let weights = (0..nodes.len())
            .map(|i| {
                let mut product = S::ONE;
                for (j, node) in nodes.iter().enumerate() {
                    if i != j {
                        product = product * (nodes[i] - *node);
                    }
                }
                S::ONE / product
            })
            .collect();

        Self { nodes, values, weights }
    }

    /// The nodes it was built on.
    pub fn nodes(&self) -> &[S] {
        &self.nodes
    }

    /// The value at `x`.
    ///
    /// Landing exactly on a node is answered with that node's value: the
    /// barycentric formula divides by the distance to each node, so the
    /// general case is undefined there.
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy + Scalar + core::ops::Sub<S, Output = U> + core::ops::Mul<S, Output = U>,
    {
        let mut numerator = U::ZERO;
        let mut denominator = U::ZERO;
        for i in 0..self.nodes.len() {
            let distance = x - self.nodes[i];
            if distance == U::ZERO {
                return U::from_f64(self.values[i].to_f64());
            }
            let share = (U::ONE / distance) * self.weights[i];
            numerator = numerator + share * self.values[i];
            denominator = denominator + share;
        }
        numerator / denominator
    }
}
