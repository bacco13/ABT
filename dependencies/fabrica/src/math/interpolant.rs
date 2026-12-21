//! Interpolation over a table in one variable.
//!
//! A port of `LinearInterpolator`, `CubicSplineInterpolator` and
//! `PchipInterpolator`. A table is built once from its knots and evaluated
//! many times, generically in the argument: the same table serves a plain
//! run and a differentiated one, and in the second the derivative comes out
//! with the value.
//!
//! Outside the table the interval is clamped to the nearest one and its
//! polynomial is still used, so evaluation extrapolates rather than failing —
//! which is what the C++ does by clamping the index.

use prodeodiff::Scalar;

/// Knots, sorted, with the spacing worked out once.
#[derive(Clone, Debug, PartialEq)]
struct Knots<S: Scalar> {
    x: Vec<S>,
    y: Vec<S>,
    /// The widths between neighbouring knots.
    h: Vec<S>,
    /// Set when the knots are evenly spaced, which lets the interval be found
    /// by arithmetic rather than by searching.
    regular: Option<(S, S)>,
}

impl<S: Scalar> Knots<S> {
    fn new(x: Vec<S>, y: Vec<S>) -> Self {
        assert_eq!(x.len(), y.len(), "a table needs one value per knot");
        assert!(x.len() >= 2, "a table needs at least two knots");

        // Sorted by x, carrying y along, as the C++ sorts on construction.
        let mut pairs: Vec<(S, S)> = x.into_iter().zip(y).collect();
        pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("a knot is not a number"));
        let x: Vec<S> = pairs.iter().map(|p| p.0).collect();
        let y: Vec<S> = pairs.iter().map(|p| p.1).collect();

        let h: Vec<S> = (0..x.len() - 1).map(|i| x[i + 1] - x[i]).collect();
        let delta = h[0];
        let tolerance = S::from_f64(1e-10);
        let regular = h
            .iter()
            .all(|w| (*w - delta).abs() <= tolerance * delta.abs().max(S::ONE))
            .then_some((x[0], delta));

        Self { x, y, h, regular }
    }

    /// The interval containing `x`, clamped to the table.
    ///
    /// Decided on the value alone: which polynomial piece applies is a
    /// choice, not a quantity, so it carries no derivative.
    #[inline]
    fn interval(&self, x: f64) -> usize {
        let last = self.x.len() - 2;
        match self.regular {
            Some((start, delta)) => {
                let normalised = (x - start.to_f64()) / delta.to_f64();
                if normalised.is_finite() {
                    (normalised.floor().max(0.0) as usize).min(last)
                } else {
                    0
                }
            }
            None => {
                // The first knot at or above x, then back one — the interval
                // `lower_bound` gives.
                let at = self.x.partition_point(|k| k.to_f64() < x);
                at.saturating_sub(1).min(last)
            }
        }
    }
}

/// Straight lines between the knots.
#[derive(Clone, Debug, PartialEq)]
pub struct Linear<S: Scalar> {
    knots: Knots<S>,
    slopes: Vec<S>,
}

impl<S: Scalar> Linear<S> {
    pub fn new(x: Vec<S>, y: Vec<S>) -> Self {
        let knots = Knots::new(x, y);
        let slopes =
            (0..knots.h.len()).map(|i| (knots.y[i + 1] - knots.y[i]) / knots.h[i]).collect();
        Self { knots, slopes }
    }

    /// The value at `x`.
    #[inline]
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let i = self.knots.interval(x.to_f64());
        let t = x - self.knots.x[i];
        t * self.slopes[i] + self.knots.y[i]
    }

    /// The slope at `x`: constant within an interval.
    #[inline]
    pub fn derivative_at<U: Scalar + From<S>>(&self, x: U) -> U {
        U::from(self.slopes[self.knots.interval(x.to_f64())])
    }

    /// Where the table crosses zero.
    pub fn roots(&self) -> Vec<S> {
        let mut roots = Vec::new();
        for i in 0..self.knots.h.len() {
            let (left, right) = (self.knots.y[i], self.knots.y[i + 1]);
            if left == S::ZERO {
                roots.push(self.knots.x[i]);
            } else if right != S::ZERO && (left < S::ZERO) != (right < S::ZERO) {
                // A knot exactly at zero is reported once: by the interval
                // starting on it, or by the check after the loop.
                let t = left / (left - right);
                roots.push(self.knots.x[i] + self.knots.h[i] * t);
            }
        }
        let last = self.knots.y.len() - 1;
        if self.knots.y[last] == S::ZERO {
            roots.push(self.knots.x[last]);
        }
        roots
    }
}

/// A cubic through the knots, piece by piece.
///
/// Shared by the spline and by PCHIP, which differ only in how the
/// coefficients are found — as they do in the C++, where both derive from
/// `CubicInterpolatorBase`.
#[derive(Clone, Debug, PartialEq)]
struct Cubic<S: Scalar> {
    knots: Knots<S>,
    a: Vec<S>,
    b: Vec<S>,
    c: Vec<S>,
    d: Vec<S>,
}

impl<S: Scalar> Cubic<S> {
    #[inline]
    fn at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let i = self.knots.interval(x.to_f64());
        let t = x - self.knots.x[i];
        // Horner: a + t(b + t(c + t d))
        ((t * self.d[i] + self.c[i]) * t + self.b[i]) * t + self.a[i]
    }

    #[inline]
    fn derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let i = self.knots.interval(x.to_f64());
        let t = x - self.knots.x[i];
        (t * (self.d[i] * S::from_f64(3.0)) + self.c[i] * S::from_f64(2.0)) * t + self.b[i]
    }

    #[inline]
    fn second_derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let i = self.knots.interval(x.to_f64());
        let t = x - self.knots.x[i];
        t * (self.d[i] * S::from_f64(6.0)) + self.c[i] * S::from_f64(2.0)
    }

    /// The slope at each knot: the linear coefficient of each piece, and the
    /// end of the last one for the final knot.
    fn knot_slopes(&self) -> Vec<S> {
        let mut slopes: Vec<S> = self.b.clone();
        let last = self.knots.x.len() - 1;
        let h = self.knots.h[last - 1];
        let two = S::from_f64(2.0);
        let three = S::from_f64(3.0);
        slopes.push(self.b[last - 1] + two * self.c[last - 1] * h + three * self.d[last - 1] * h * h);
        slopes
    }

    /// From the slope at each knot: the Hermite form of each piece.
    fn from_slopes(knots: Knots<S>, slopes: &[S]) -> Self {
        let n = knots.x.len();
        let (mut a, mut b, mut c, mut d) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let two = S::from_f64(2.0);
        let three = S::from_f64(3.0);
        for i in 0..n - 1 {
            let h = knots.h[i];
            let secant = (knots.y[i + 1] - knots.y[i]) / h;
            a.push(knots.y[i]);
            b.push(slopes[i]);
            c.push((secant * three - slopes[i] * two - slopes[i + 1]) / h);
            d.push((slopes[i] + slopes[i + 1] - secant * two) / (h * h));
        }
        Self { knots, a, b, c, d }
    }
}

/// A natural cubic spline: continuous in value, slope and curvature, with the
/// curvature vanishing at both ends.
#[derive(Clone, Debug, PartialEq)]
pub struct CubicSpline<S: Scalar> {
    cubic: Cubic<S>,
}

impl<S: Scalar> CubicSpline<S> {
    pub fn new(x: Vec<S>, y: Vec<S>) -> Self {
        let knots = Knots::new(x, y);
        let n = knots.x.len();
        let h = knots.h.clone();
        let dy: Vec<S> = (0..n - 1).map(|i| knots.y[i + 1] - knots.y[i]).collect();

        // Second derivatives at the knots, zero at the ends. The interior
        // ones solve a tridiagonal system, which the C++ builds as a dense
        // matrix and factorises; the Thomas algorithm gives the same answer
        // without the matrix.
        let mut ddy = vec![S::ZERO; n];
        let m = n.saturating_sub(2);
        if m > 0 {
            let two = S::from_f64(2.0);
            let six = S::from_f64(6.0);
            let mut diagonal: Vec<S> = (0..m).map(|i| two * (h[i] + h[i + 1])).collect();
            let mut rhs: Vec<S> =
                (0..m).map(|i| six * (dy[i + 1] / h[i + 1] - dy[i] / h[i])).collect();

            for i in 1..m {
                let factor = h[i] / diagonal[i - 1];
                diagonal[i] = diagonal[i] - factor * h[i];
                rhs[i] = rhs[i] - factor * rhs[i - 1];
            }
            let mut solution = vec![S::ZERO; m];
            solution[m - 1] = rhs[m - 1] / diagonal[m - 1];
            for i in (0..m - 1).rev() {
                solution[i] = (rhs[i] - h[i + 1] * solution[i + 1]) / diagonal[i];
            }
            ddy[1..=m].copy_from_slice(&solution);
        }

        let two = S::from_f64(2.0);
        let six = S::from_f64(6.0);
        let (mut a, mut b, mut c, mut d) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for i in 0..n - 1 {
            a.push(knots.y[i]);
            b.push(dy[i] / h[i] - h[i] * (two * ddy[i] + ddy[i + 1]) / six);
            c.push(ddy[i] / two);
            d.push((ddy[i + 1] - ddy[i]) / (six * h[i]));
        }
        Self { cubic: Cubic { knots, a, b, c, d } }
    }

    #[inline]
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.at(x)
    }

    #[inline]
    pub fn derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.derivative_at(x)
    }

    #[inline]
    pub fn second_derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.second_derivative_at(x)
    }

    /// The slope at each knot.
    ///
    /// This is what a surface asks of it: a bicubic patch needs the slope at
    /// every grid point, and gets it by fitting along each row and column.
    pub fn knot_slopes(&self) -> Vec<S> {
        self.cubic.knot_slopes()
    }

    /// The knots it was built from.
    pub fn knots(&self) -> (&[S], &[S]) {
        (&self.cubic.knots.x, &self.cubic.knots.y)
    }
}

/// Piecewise cubic Hermite interpolation that preserves shape.
///
/// Where the data turn, the slope is set to zero rather than overshooting, so
/// a monotone table stays monotone — which is why this is the one to use for
/// a physical curve.
#[derive(Clone, Debug, PartialEq)]
pub struct Pchip<S: Scalar> {
    cubic: Cubic<S>,
    slopes: Vec<S>,
}

impl<S: Scalar> Pchip<S> {
    pub fn new(x: Vec<S>, y: Vec<S>) -> Self {
        let knots = Knots::new(x, y);
        let n = knots.x.len();
        let secant: Vec<S> =
            (0..n - 1).map(|i| (knots.y[i + 1] - knots.y[i]) / knots.h[i]).collect();

        let mut slopes = vec![S::ZERO; n];
        if n == 2 {
            slopes[0] = secant[0];
            slopes[1] = secant[0];
        } else {
            slopes[0] = secant[0];
            slopes[n - 1] = secant[n - 2];
            for k in 0..n - 2 {
                let (previous, next) = (secant[k], secant[k + 1]);
                // Only where neighbouring secants agree in sign: a turn keeps
                // a flat slope, which is what prevents the overshoot.
                if previous * next > S::ZERO {
                    let (h_previous, h_next) = (knots.h[k], knots.h[k + 1]);
                    slopes[k + 1] = (h_previous + h_next) * previous * next
                        / (h_previous * next + h_next * previous);
                }
            }
        }
        Self { cubic: Cubic::from_slopes(knots, &slopes), slopes }
    }

    /// The slope at each knot.
    pub fn knot_slopes(&self) -> &[S] {
        &self.slopes
    }

    #[inline]
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.at(x)
    }

    #[inline]
    pub fn derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.derivative_at(x)
    }

    #[inline]
    pub fn second_derivative_at<U>(&self, x: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        self.cubic.second_derivative_at(x)
    }
}
