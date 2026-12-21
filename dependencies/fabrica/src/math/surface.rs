//! Interpolation over a grid in two variables.
//!
//! A port of `TwoDimensionalInterpolatorBase`, `BicubicSplineInterpolator`
//! and `BipchipInterpolator`. Both work the same way and differ only in how
//! the grid derivatives are found: a spline along each row and column, or
//! PCHIP along each, which keeps the surface from overshooting where the data
//! turn.
//!
//! Each cell gets a four-by-four coefficient matrix, `C = B P Bᵀ`, where `P`
//! holds the values, both first derivatives and the cross derivative at the
//! cell's four corners, scaled by the cell's width. Evaluation is then
//! `u C vᵀ` with `u = [1, t, t², t³]` in the normalised coordinate — a
//! handful of multiplies, and no searching beyond finding the cell.

use super::interpolant::{CubicSpline, Pchip};
use prodeodiff::Scalar;

/// The Hermite basis matrix, as the C++ writes it out.
const B: [[f64; 4]; 4] =
    [[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [-3.0, 3.0, -2.0, -1.0], [2.0, -2.0, 1.0, 1.0]];

/// Which one-dimensional fit gives the derivatives along the grid lines.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GridFit {
    /// A natural cubic spline: smoother, and free to overshoot.
    Spline,
    /// PCHIP: shape-preserving, so a monotone row stays monotone.
    ShapePreserving,
}

/// A surface over a rectangular grid.
#[derive(Clone, Debug)]
pub struct Surface<S: Scalar> {
    x: Vec<S>,
    y: Vec<S>,
    /// Cell widths.
    hx: Vec<S>,
    hy: Vec<S>,
    /// Regular spacing, when the grid has it.
    regular_x: Option<(S, S)>,
    regular_y: Option<(S, S)>,
    /// One 4x4 coefficient matrix per cell, row-major over cells.
    cells: Vec<[[S; 4]; 4]>,
    columns: usize,
}

impl<S: Scalar> Surface<S> {
    /// Build a surface from a grid: `z[i][j]` is the value at `(x[i], y[j])`.
    ///
    /// # Panics
    ///
    /// If the grid is ragged, or has fewer than two points in either
    /// direction.
    pub fn new(x: Vec<S>, y: Vec<S>, z: Vec<Vec<S>>, fit: GridFit) -> Self {
        assert!(x.len() >= 2 && y.len() >= 2, "a surface needs at least two points each way");
        assert_eq!(z.len(), x.len(), "the grid needs one row per x");
        assert!(z.iter().all(|row| row.len() == y.len()), "the grid needs one column per y");

        let (nx, ny) = (x.len(), y.len());
        let hx: Vec<S> = (0..nx - 1).map(|i| x[i + 1] - x[i]).collect();
        let hy: Vec<S> = (0..ny - 1).map(|j| y[j + 1] - y[j]).collect();

        // Derivatives at every grid point, from one-dimensional fits along
        // the rows and the columns — which is exactly how the C++ builds
        // them, and why the two variants share everything but this call.
        let mut dzdx = vec![vec![S::ZERO; ny]; nx];
        let mut dzdy = vec![vec![S::ZERO; ny]; nx];
        let mut d2zdxdy = vec![vec![S::ZERO; ny]; nx];

        for j in 0..ny {
            let column: Vec<S> = (0..nx).map(|i| z[i][j]).collect();
            let slopes = slopes_along(&x, &column, fit);
            for (i, slope) in slopes.iter().enumerate() {
                dzdx[i][j] = *slope;
            }
        }
        for (i, row) in z.iter().enumerate() {
            let slopes = slopes_along(&y, row, fit);
            dzdy[i][..ny].copy_from_slice(&slopes[..ny]);
        }
        // The cross derivative: differentiate dz/dx along y.
        for i in 0..nx {
            let slopes = slopes_along(&y, &dzdx[i], fit);
            d2zdxdy[i][..ny].copy_from_slice(&slopes[..ny]);
        }

        // One coefficient matrix per cell.
        let mut cells = Vec::with_capacity((nx - 1) * (ny - 1));
        for i in 0..nx - 1 {
            for j in 0..ny - 1 {
                let (h, k) = (hx[i], hy[j]);
                let p: [[S; 4]; 4] = [
                    [z[i][j], z[i][j + 1], dzdy[i][j] * k, dzdy[i][j + 1] * k],
                    [z[i + 1][j], z[i + 1][j + 1], dzdy[i + 1][j] * k, dzdy[i + 1][j + 1] * k],
                    [
                        dzdx[i][j] * h,
                        dzdx[i][j + 1] * h,
                        d2zdxdy[i][j] * h * k,
                        d2zdxdy[i][j + 1] * h * k,
                    ],
                    [
                        dzdx[i + 1][j] * h,
                        dzdx[i + 1][j + 1] * h,
                        d2zdxdy[i + 1][j] * h * k,
                        d2zdxdy[i + 1][j + 1] * h * k,
                    ],
                ];
                cells.push(coefficients(&p));
            }
        }

        let regular_x = regular(&x, &hx);
        let regular_y = regular(&y, &hy);
        Self { x, y, hx, hy, regular_x, regular_y, cells, columns: ny - 1 }
    }

    /// A bicubic spline surface.
    pub fn spline(x: Vec<S>, y: Vec<S>, z: Vec<Vec<S>>) -> Self {
        Self::new(x, y, z, GridFit::Spline)
    }

    /// A shape-preserving surface.
    pub fn shape_preserving(x: Vec<S>, y: Vec<S>, z: Vec<Vec<S>>) -> Self {
        Self::new(x, y, z, GridFit::ShapePreserving)
    }

    /// The cell containing a point, and the point's position within it.
    #[inline]
    fn cell(&self, x: f64, y: f64) -> (usize, usize) {
        (
            locate(&self.x, self.regular_x, x),
            locate(&self.y, self.regular_y, y),
        )
    }

    /// The value at `(x, y)`.
    #[inline]
    pub fn at<U>(&self, x: U, y: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Div<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let (i, j) = self.cell(x.to_f64(), y.to_f64());
        let s = (x - self.x[i]) / self.hx[i];
        let t = (y - self.y[j]) / self.hy[j];
        self.evaluate(i, j, powers(s), powers(t))
    }

    /// `dz/dx` at `(x, y)`.
    #[inline]
    pub fn derivative_x_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Div<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let (i, j) = self.cell(x.to_f64(), y.to_f64());
        let s = (x - self.x[i]) / self.hx[i];
        let t = (y - self.y[j]) / self.hy[j];
        // The chain rule for the normalised coordinate: divide by the width.
        self.evaluate(i, j, derivative_powers(s), powers(t)) / self.hx[i]
    }

    /// `dz/dy` at `(x, y)`.
    #[inline]
    pub fn derivative_y_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Div<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let (i, j) = self.cell(x.to_f64(), y.to_f64());
        let s = (x - self.x[i]) / self.hx[i];
        let t = (y - self.y[j]) / self.hy[j];
        self.evaluate(i, j, powers(s), derivative_powers(t)) / self.hy[j]
    }

    /// `u C vᵀ` for the cell, with whatever power vectors are given.
    #[inline]
    fn evaluate<U>(&self, i: usize, j: usize, u: [U; 4], v: [U; 4]) -> U
    where
        U: Copy + Scalar + core::ops::Mul<S, Output = U> + core::ops::Add<S, Output = U>,
    {
        let c = &self.cells[i * self.columns + j];
        let mut total = U::ZERO;
        for (row, u_row) in u.iter().enumerate() {
            let mut inner = U::ZERO;
            for (col, v_col) in v.iter().enumerate() {
                inner = inner + *v_col * c[row][col];
            }
            total = total + inner * *u_row;
        }
        total
    }
}

/// `[1, t, t², t³]`.
#[inline]
fn powers<U: Copy + Scalar>(t: U) -> [U; 4] {
    let t2 = t * t;
    [U::ONE, t, t2, t2 * t]
}

/// The derivative of the above: `[0, 1, 2t, 3t²]`.
#[inline]
fn derivative_powers<U: Copy + Scalar>(t: U) -> [U; 4] {
    [U::ZERO, U::ONE, t * U::from_f64(2.0), t * t * U::from_f64(3.0)]
}

/// `C = B P Bᵀ`.
fn coefficients<S: Scalar>(p: &[[S; 4]; 4]) -> [[S; 4]; 4] {
    let b = B.map(|row| row.map(S::from_f64));
    // B P
    let mut bp = [[S::ZERO; 4]; 4];
    for (i, bp_row) in bp.iter_mut().enumerate() {
        for (j, entry) in bp_row.iter_mut().enumerate() {
            let mut sum = S::ZERO;
            for k in 0..4 {
                sum = sum + b[i][k] * p[k][j];
            }
            *entry = sum;
        }
    }
    // (B P) Bᵀ
    let mut c = [[S::ZERO; 4]; 4];
    for (i, c_row) in c.iter_mut().enumerate() {
        for (j, entry) in c_row.iter_mut().enumerate() {
            let mut sum = S::ZERO;
            for k in 0..4 {
                sum = sum + bp[i][k] * b[j][k];
            }
            *entry = sum;
        }
    }
    c
}

/// The slopes at the knots of a line through the grid.
fn slopes_along<S: Scalar>(at: &[S], values: &[S], fit: GridFit) -> Vec<S> {
    match fit {
        GridFit::Spline => CubicSpline::new(at.to_vec(), values.to_vec()).knot_slopes(),
        GridFit::ShapePreserving => {
            Pchip::new(at.to_vec(), values.to_vec()).knot_slopes().to_vec()
        }
    }
}

/// Whether a set of knots is evenly spaced, and by how much.
fn regular<S: Scalar>(knots: &[S], widths: &[S]) -> Option<(S, S)> {
    let delta = widths[0];
    let tolerance = S::from_f64(1e-10);
    widths
        .iter()
        .all(|w| (*w - delta).abs() <= tolerance * delta.abs().max(S::ONE))
        .then_some((knots[0], delta))
}

/// The interval containing a point, clamped to the grid.
fn locate<S: Scalar>(knots: &[S], regular: Option<(S, S)>, at: f64) -> usize {
    let last = knots.len() - 2;
    match regular {
        Some((start, delta)) => {
            let normalised = (at - start.to_f64()) / delta.to_f64();
            if normalised.is_finite() {
                (normalised.floor().max(0.0) as usize).min(last)
            } else {
                0
            }
        }
        None => knots.partition_point(|k| k.to_f64() < at).saturating_sub(1).min(last),
    }
}
