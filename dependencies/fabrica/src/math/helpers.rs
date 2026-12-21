//! The small numerical helpers a model reaches for.
//!
//! A port of the parts of `helpers.hpp` that models actually call:
//! interpolation into a table, differences, integration, and finding where a
//! signal crosses zero. Each is generic in its values, so a differentiated
//! run gets derivatives through them.

use prodeodiff::Scalar;

/// Whether points are evenly spaced, within a tolerance.
///
/// This is what lets an interpolant skip the search and find its interval by
/// arithmetic instead.
pub fn is_regularly_spaced<S: Scalar>(x: &[S], tolerance: f64) -> bool {
    if x.len() < 3 {
        return true;
    }
    let delta = x[1] - x[0];
    let tolerance = S::from_f64(tolerance);
    (1..x.len())
        .all(|i| ((x[i] - x[i - 1]) - delta).abs() <= tolerance * delta.abs().max(S::ONE))
}

/// One-dimensional interpolation into a table, as `Interp` does.
///
/// Points below the first knot take the first value and points above the last
/// take the last — the flat extrapolation `numpy.interp` performs, which is
/// what the C++ mirrors.
pub fn interp<S, U>(at: U, x: &[S], y: &[S]) -> U
where
    S: Scalar,
    U: Copy
        + Scalar
        + core::ops::Sub<S, Output = U>
        + core::ops::Mul<S, Output = U>
        + core::ops::Add<S, Output = U>,
{
    assert_eq!(x.len(), y.len(), "a table needs one value per knot");
    assert!(!x.is_empty(), "a table cannot be empty");
    if x.len() == 1 {
        return U::from_f64(y[0].to_f64());
    }

    let value = at.to_f64();
    if value <= x[0].to_f64() {
        return U::from_f64(y[0].to_f64());
    }
    let last = x.len() - 1;
    if value >= x[last].to_f64() {
        return U::from_f64(y[last].to_f64());
    }

    let i = x.partition_point(|k| k.to_f64() < value).saturating_sub(1).min(last - 1);
    let slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
    (at - x[i]) * slope + y[i]
}

/// The same for many points at once.
pub fn interp_many<S, U>(at: &[U], x: &[S], y: &[S]) -> Vec<U>
where
    S: Scalar,
    U: Copy
        + Scalar
        + core::ops::Sub<S, Output = U>
        + core::ops::Mul<S, Output = U>
        + core::ops::Add<S, Output = U>,
{
    at.iter().map(|p| interp(*p, x, y)).collect()
}

/// Differences between neighbouring values, as `Diff` does.
///
/// The result is one shorter than the input; an empty or single-element input
/// gives nothing.
pub fn diff<S: Scalar>(y: &[S]) -> Vec<S> {
    if y.len() < 2 {
        return Vec::new();
    }
    (1..y.len()).map(|i| y[i] - y[i - 1]).collect()
}

/// Differences taken `order` times.
pub fn diff_order<S: Scalar>(y: &[S], order: usize) -> Vec<S> {
    let mut result = y.to_vec();
    for _ in 0..order {
        result = diff(&result);
        if result.is_empty() {
            break;
        }
    }
    result
}

/// The trapezoidal integral of `y` over `x`.
pub fn trapezoid<S: Scalar>(y: &[S], x: &[S]) -> S {
    assert_eq!(x.len(), y.len(), "integration needs one value per point");
    if y.len() < 2 {
        return S::ZERO;
    }
    let half = S::from_f64(0.5);
    (1..y.len()).fold(S::ZERO, |sum, i| sum + half * (y[i] + y[i - 1]) * (x[i] - x[i - 1]))
}

/// The trapezoidal integral at every point, starting from zero.
pub fn cumulative_trapezoid<S: Scalar>(y: &[S], x: &[S]) -> Vec<S> {
    assert_eq!(x.len(), y.len(), "integration needs one value per point");
    let mut out = Vec::with_capacity(y.len());
    out.push(S::ZERO);
    let half = S::from_f64(0.5);
    let mut running = S::ZERO;
    for i in 1..y.len() {
        running = running + half * (y[i] + y[i - 1]) * (x[i] - x[i - 1]);
        out.push(running);
    }
    out
}

/// Where a sampled signal crosses zero, by linear interpolation between the
/// samples that straddle it.
///
/// A sample exactly at zero is a crossing in its own right, and is not
/// reported twice.
pub fn zero_crossings<S: Scalar>(x: &[S], y: &[S]) -> Vec<S> {
    assert_eq!(x.len(), y.len(), "a signal needs one value per sample");
    let mut crossings = Vec::new();
    for i in 0..y.len().saturating_sub(1) {
        let (left, right) = (y[i], y[i + 1]);
        if left == S::ZERO {
            crossings.push(x[i]);
        } else if right != S::ZERO && (left < S::ZERO) != (right < S::ZERO) {
            // A sample sitting exactly at zero is reported by the interval
            // that starts on it, or by the check below for the last one —
            // never twice.
            let t = left / (left - right);
            crossings.push(x[i] + (x[i + 1] - x[i]) * t);
        }
    }
    if let Some(last) = y.len().checked_sub(1) {
        if !y.is_empty() && y[last] == S::ZERO {
            crossings.push(x[last]);
        }
    }
    crossings
}

/// The sign of a value: -1, 0 or 1.
pub fn sign<S: Scalar>(value: S) -> i32 {
    match value.partial_cmp(&S::ZERO) {
        Some(core::cmp::Ordering::Greater) => 1,
        Some(core::cmp::Ordering::Less) => -1,
        _ => 0,
    }
}

// ---- gradients -----------------------------------------------------------

/// The gradient of sampled values on an evenly spaced grid.
///
/// Second-order accurate everywhere: central differences inside, and a
/// three-point one-sided formula at each end rather than a one-sided
/// difference, which would be first order and spoil the ends.
pub fn gradient<S: Scalar>(y: &[S], h: S) -> Vec<S> {
    let n = y.len();
    match n {
        0 => return Vec::new(),
        1 => return vec![S::ZERO],
        2 => {
            let slope = (y[1] - y[0]) / h;
            return vec![slope, slope];
        }
        _ => {}
    }
    let two = S::from_f64(2.0);
    let three = S::from_f64(3.0);
    let four = S::from_f64(4.0);

    let mut out = vec![S::ZERO; n];
    out[0] = (-three * y[0] + four * y[1] - y[2]) / (two * h);
    for i in 1..n - 1 {
        out[i] = (y[i + 1] - y[i - 1]) / (two * h);
    }
    out[n - 1] = (three * y[n - 1] - four * y[n - 2] + y[n - 3]) / (two * h);
    out
}

/// The gradient against unevenly spaced points.
///
/// The spacing enters each formula rather than being assumed, so a table
/// with a fine region and a coarse one is differentiated correctly in both.
pub fn gradient_at<S: Scalar>(y: &[S], x: &[S]) -> Vec<S> {
    let n = y.len();
    if n == 0 || x.len() != n {
        return Vec::new();
    }
    if n == 1 {
        return vec![S::ZERO];
    }
    if n == 2 {
        let slope = (y[1] - y[0]) / (x[1] - x[0]);
        return vec![slope, slope];
    }

    // The two end formulas differ from the C++, which has an error there: its
    // coefficients do not sum to zero, so a constant function comes out with
    // a non-zero slope at each end — for knots 0.1 and 0.2 apart, a gradient
    // of 6.67 where it should be 0. The interior formula is correct and is
    // copied as it stands. See AUDIT.md.
    let two = S::from_f64(2.0);
    let mut out = vec![S::ZERO; n];
    let (h1, h2) = (x[1] - x[0], x[2] - x[1]);
    out[0] = -((two * h1 + h2) * y[0]) / (h1 * (h1 + h2)) + ((h1 + h2) * y[1]) / (h1 * h2)
        - (h1 * y[2]) / (h2 * (h1 + h2));

    for i in 1..n - 1 {
        let (h1, h2) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        out[i] = -(h2 * y[i - 1]) / (h1 * (h1 + h2)) + ((h2 - h1) * y[i]) / (h1 * h2)
            + (h1 * y[i + 1]) / (h2 * (h1 + h2));
    }

    let (h1, h2) = (x[n - 1] - x[n - 2], x[n - 2] - x[n - 3]);
    out[n - 1] = (h1 * y[n - 3]) / (h2 * (h1 + h2)) - ((h1 + h2) * y[n - 2]) / (h1 * h2)
        + ((two * h1 + h2) * y[n - 1]) / (h1 * (h1 + h2));
    out
}

/// The second derivative on an evenly spaced grid, second-order accurate.
pub fn second_gradient<S: Scalar>(y: &[S], h: S) -> Vec<S> {
    let n = y.len();
    if n < 3 {
        return vec![S::ZERO; n];
    }
    let two = S::from_f64(2.0);
    let square = h * h;
    let mut out = vec![S::ZERO; n];
    out[0] = (y[0] - two * y[1] + y[2]) / square;
    for i in 1..n - 1 {
        out[i] = (y[i - 1] - two * y[i] + y[i + 1]) / square;
    }
    out[n - 1] = (y[n - 1] - two * y[n - 2] + y[n - 3]) / square;
    out
}

/// Differences taken `order` times, divided by `h^order`.
///
/// Unlike [`gradient`], the result is shorter by `order`: this is the plain
/// repeated difference, not a derivative estimate at every point.
pub fn gradient_n<S: Scalar>(y: &[S], order: usize, h: S) -> Vec<S> {
    let mut result = y.to_vec();
    for _ in 0..order {
        if result.len() < 2 {
            return Vec::new();
        }
        result = (1..result.len()).map(|k| result[k] - result[k - 1]).collect();
    }
    let mut scale = S::ONE;
    for _ in 0..order {
        scale = scale * h;
    }
    result.iter().map(|v| *v / scale).collect()
}

/// The partial derivative of a grid along its rows — the `x` direction.
pub fn partial_x<S: Scalar>(f: &[Vec<S>], h: S) -> Vec<Vec<S>> {
    if f.is_empty() {
        return Vec::new();
    }
    let columns = f[0].len();
    let rows = f.len();
    let mut out = vec![vec![S::ZERO; columns]; rows];
    for column in 0..columns {
        let line: Vec<S> = (0..rows).map(|row| f[row][column]).collect();
        for (row, value) in gradient(&line, h).into_iter().enumerate() {
            out[row][column] = value;
        }
    }
    out
}

/// The partial derivative of a grid along its columns — the `y` direction.
pub fn partial_y<S: Scalar>(f: &[Vec<S>], h: S) -> Vec<Vec<S>> {
    f.iter().map(|row| gradient(row, h)).collect()
}

// ---- quadrature ----------------------------------------------------------

/// The rectangle rule, taking each interval's left value.
pub fn rectangle<S: Scalar>(y: &[S], x: &[S]) -> S {
    if y.len() <= 1 {
        return S::ZERO;
    }
    (0..y.len() - 1).fold(S::ZERO, |sum, i| sum + y[i] * (x[i + 1] - x[i]))
}

/// The rectangle rule at every point, starting from `initial`.
pub fn cumulative_rectangle<S: Scalar>(y: &[S], x: &[S], initial: S) -> Vec<S> {
    let mut out = Vec::with_capacity(y.len());
    out.push(initial);
    let mut running = initial;
    for i in 1..y.len() {
        running = running + y[i - 1] * (x[i] - x[i - 1]);
        out.push(running);
    }
    out
}

/// Simpson's rule, which is exact for a cubic.
///
/// Evenly spaced points take the standard formula; otherwise each pair of
/// intervals is integrated with its own widths. An even number of points
/// leaves one interval over, which takes the trapezoidal rule — as in the
/// C++, so the two agree to the last bit.
pub fn simpson<S: Scalar>(y: &[S], x: &[S]) -> S {
    let n = y.len();
    if n < 3 {
        return trapezoid(y, x);
    }

    let dx = x[1] - x[0];
    let tolerance = S::from_f64(1e-10);
    let uniform =
        (1..n - 1).all(|i| ((x[i + 1] - x[i]) - dx).abs() <= tolerance * dx.abs().max(S::ONE));

    let two = S::from_f64(2.0);
    let three = S::from_f64(3.0);
    let four = S::from_f64(4.0);

    if uniform {
        return simpson_uniform(y, dx);
    }

    // Pair by pair, with each pair's own widths.
    let pairs = (n - 1) / 2;
    let mut total = S::ZERO;
    for i in 0..pairs {
        let at = 2 * i;
        let (h1, h2) = (x[at + 1] - x[at], x[at + 2] - x[at + 1]);
        let (y0, y1, y2) = (y[at], y[at + 1], y[at + 2]);
        let span = h1 + h2;
        total = total
            + span / S::from_f64(6.0)
                * ((two - h2 / h1) * y0
                    + (span * span / (h1 * h2)) * y1
                    + (two - h1 / h2) * y2);
    }
    // An even number of points leaves a final interval.
    if n % 2 == 0 {
        total = total + (y[n - 2] + y[n - 1]) * (x[n - 1] - x[n - 2]) / two;
    }
    let _ = (three, four);
    total
}

/// Simpson's rule on evenly spaced points.
pub fn simpson_uniform<S: Scalar>(y: &[S], dx: S) -> S {
    let n = y.len();
    if n < 3 {
        return trapezoid_uniform(y, dx);
    }
    let two = S::from_f64(2.0);
    let three = S::from_f64(3.0);
    let four = S::from_f64(4.0);

    if n % 2 == 1 {
        let mut total = y[0] + y[n - 1];
        let mut i = 1;
        while i < n - 1 {
            total = total + four * y[i];
            i += 2;
        }
        let mut i = 2;
        while i < n - 1 {
            total = total + two * y[i];
            i += 2;
        }
        total * dx / three
    } else {
        // Simpson over the first odd number of points, then one trapezium.
        let mut total = y[0] + y[n - 2];
        let mut i = 1;
        while i < n - 2 {
            total = total + four * y[i];
            i += 2;
        }
        let mut i = 2;
        while i + 1 < n - 2 {
            total = total + two * y[i];
            i += 2;
        }
        total * dx / three + (y[n - 2] + y[n - 1]) * dx / two
    }
}

/// The trapezoidal rule on evenly spaced points.
pub fn trapezoid_uniform<S: Scalar>(y: &[S], dx: S) -> S {
    if y.len() < 2 {
        return S::ZERO;
    }
    let half = S::from_f64(0.5);
    (1..y.len()).fold(S::ZERO, |sum, i| sum + half * (y[i] + y[i - 1]) * dx)
}

/// Simpson's rule at every point, starting from `initial`.
pub fn cumulative_simpson<S: Scalar>(y: &[S], x: &[S], initial: S) -> Vec<S> {
    let n = y.len();
    let mut out = vec![initial; n];
    if n < 2 {
        return out;
    }
    let two = S::from_f64(2.0);
    let half = S::from_f64(0.5);
    for i in 1..n {
        out[i] = if i == 1 {
            // Nothing to fit a parabola to yet.
            out[0] + half * (y[0] + y[1]) * (x[1] - x[0])
        } else {
            // A parabola through the last three points.
            let (h1, h2) = (x[i - 1] - x[i - 2], x[i] - x[i - 1]);
            let span = h1 + h2;
            let pair = span / S::from_f64(6.0)
                * ((two - h2 / h1) * y[i - 2]
                    + (span * span / (h1 * h2)) * y[i - 1]
                    + (two - h1 / h2) * y[i]);
            out[i - 2] + pair
        };
    }
    out
}

// ---- quadrature weights --------------------------------------------------

/// The weight each point carries under the rectangle rule.
///
/// The last point carries none, since the rule takes left endpoints.
pub fn rectangle_weights<S: Scalar>(x: &[S]) -> Vec<S> {
    let n = x.len();
    let mut weights = vec![S::ZERO; n];
    for i in 0..n.saturating_sub(1) {
        weights[i] = x[i + 1] - x[i];
    }
    weights
}

/// The weight each point carries under the trapezoidal rule.
pub fn trapezoid_weights<S: Scalar>(x: &[S]) -> Vec<S> {
    let n = x.len();
    let mut weights = vec![S::ZERO; n];
    if n <= 1 {
        return weights;
    }
    let two = S::from_f64(2.0);
    weights[0] = (x[1] - x[0]) / two;
    weights[n - 1] = (x[n - 1] - x[n - 2]) / two;
    for i in 1..n - 1 {
        weights[i] = (x[i + 1] - x[i - 1]) / two;
    }
    weights
}

/// The weight each of `n` evenly spaced points carries under Simpson's rule.
pub fn simpson_weights<S: Scalar>(n: usize, dx: S) -> Vec<S> {
    if n < 3 {
        return uniform_trapezoid_weights(n, dx);
    }
    let third = dx / S::from_f64(3.0);
    let two = S::from_f64(2.0);
    let four = S::from_f64(4.0);
    let mut weights = vec![S::ZERO; n];

    if n % 2 == 1 {
        weights[0] = third;
        weights[n - 1] = third;
        let mut i = 1;
        while i < n - 1 {
            weights[i] = four * third;
            i += 2;
        }
        let mut i = 2;
        while i < n - 1 {
            weights[i] = two * third;
            i += 2;
        }
    } else {
        // Simpson over the first odd stretch, a trapezium for the last
        // interval, exactly as the rule above integrates it.
        weights[0] = third;
        weights[n - 2] = third;
        let mut i = 1;
        while i < n - 2 {
            weights[i] = four * third;
            i += 2;
        }
        let mut i = 2;
        while i + 1 < n - 2 {
            weights[i] = two * third;
            i += 2;
        }
        let half = dx / two;
        weights[n - 2] = weights[n - 2] + half;
        weights[n - 1] = half;
    }
    weights
}

/// The weight each of `n` evenly spaced points carries under the trapezoidal
/// rule.
pub fn uniform_trapezoid_weights<S: Scalar>(n: usize, dx: S) -> Vec<S> {
    let mut weights = vec![dx; n];
    if n <= 1 {
        return vec![S::ZERO; n];
    }
    let half = dx / S::from_f64(2.0);
    weights[0] = half;
    weights[n - 1] = half;
    weights
}

/// Move quadrature nodes and weights from `[-1, 1]` onto `[a, b]`.
pub fn transform_quadrature_interval<S: Scalar>(
    nodes: &[S],
    weights: &[S],
    a: S,
    b: S,
) -> (Vec<S>, Vec<S>) {
    let two = S::from_f64(2.0);
    let half_length = (b - a) / two;
    let middle = (a + b) / two;
    (
        nodes.iter().map(|n| half_length * *n + middle).collect(),
        weights.iter().map(|w| half_length * *w).collect(),
    )
}

/// Integrate values sampled at Legendre–Gauss–Lobatto nodes over `[a, b]`.
///
/// Exact for a polynomial of degree `2n - 3`, where a trapezoidal rule with
/// the same number of points is exact only for a line.
pub fn legendre_quadrature(y: &[f64], a: f64, b: f64) -> f64 {
    let (nodes, weights) = crate::math::legendre::legendre_gauss_lobatto(y.len());
    let (_, weights) = transform_quadrature_interval(&nodes, &weights, a, b);
    y.iter().zip(&weights).map(|(value, weight)| value * weight).sum()
}

/// Interpolation into a table of fixed size, as `InterpFixedSize` is.
///
/// The same answer as [`interp`]; separate because the C++ needs a different
/// overload for a fixed-size Eigen vector, and a caller porting from it will
/// look for this name.
pub fn interp_fixed_size<S, U, const N: usize>(at: U, x: &[S; N], y: &[S; N]) -> U
where
    S: Scalar,
    U: Copy
        + Scalar
        + core::ops::Sub<S, Output = U>
        + core::ops::Mul<S, Output = U>
        + core::ops::Add<S, Output = U>,
{
    interp(at, x, y)
}
