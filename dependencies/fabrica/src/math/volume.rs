//! Interpolation over grids in three dimensions and more.
//!
//! A port of `TripchipInterpolator` and `MultilinearInterpolator`.
//!
//! The volume is a tricubic Hermite fit: PCHIP along each axis gives the
//! three first derivatives, the three mixed second derivatives and the triple
//! mixed derivative at every grid point, and a cell is then the product of
//! Hermite bases in the three normalised coordinates.
//!
//! The multilinear one takes any number of axes and blends the `2^N` corners
//! of the containing cell, which is what a map with more than three inputs
//! needs.

use super::interpolant::Pchip;
use prodeodiff::Scalar;

/// A value on a grid of any dimension, blended linearly.
#[derive(Clone, Debug)]
pub struct Multilinear<S: Scalar> {
    axes: Vec<Vec<S>>,
    /// Values, with the last axis varying fastest.
    values: Vec<S>,
    /// Regular spacing per axis, where it applies.
    regular: Vec<Option<(S, S)>>,
    /// The stride of each axis into `values`.
    strides: Vec<usize>,
}

impl<S: Scalar> Multilinear<S> {
    /// From the axes and the values laid out with the last axis fastest.
    ///
    /// # Panics
    ///
    /// If there are no axes, if an axis has fewer than two points or is not
    /// strictly increasing, or if the number of values does not match.
    pub fn new(axes: Vec<Vec<S>>, values: Vec<S>) -> Self {
        assert!(!axes.is_empty(), "a map needs at least one axis");
        for (k, axis) in axes.iter().enumerate() {
            assert!(axis.len() >= 2, "axis {k} needs at least two points");
            assert!(
                axis.windows(2).all(|w| w[0] < w[1]),
                "axis {k} must be strictly increasing"
            );
        }
        let expected: usize = axes.iter().map(Vec::len).product();
        assert_eq!(values.len(), expected, "the grid needs one value per point");

        let mut strides = vec![1usize; axes.len()];
        for k in (0..axes.len() - 1).rev() {
            strides[k] = strides[k + 1] * axes[k + 1].len();
        }
        let regular = axes
            .iter()
            .map(|axis| {
                let delta = axis[1] - axis[0];
                let tolerance = S::from_f64(1e-10);
                axis.windows(2)
                    .all(|w| ((w[1] - w[0]) - delta).abs() <= tolerance * delta.abs().max(S::ONE))
                    .then_some((axis[0], delta))
            })
            .collect();

        Self { axes, values, regular, strides }
    }

    /// The value at a point, one coordinate per axis.
    ///
    /// # Panics
    ///
    /// If given the wrong number of coordinates.
    pub fn at<U>(&self, point: &[U]) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Div<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        assert_eq!(point.len(), self.axes.len(), "one coordinate per axis");

        // The containing cell, and how far into it the point lies.
        let mut lower = vec![0usize; self.axes.len()];
        let mut fraction = vec![U::ZERO; self.axes.len()];
        for (k, coordinate) in point.iter().enumerate() {
            let axis = &self.axes[k];
            let i = locate(axis, self.regular[k], coordinate.to_f64());
            lower[k] = i;
            fraction[k] = (*coordinate - axis[i]) / (axis[i + 1] - axis[i]);
        }

        // Blend the 2^N corners: each bit of the corner number says whether
        // that axis takes its upper point.
        let corners = 1usize << self.axes.len();
        let mut total = U::ZERO;
        for corner in 0..corners {
            let mut weight = U::ONE;
            let mut offset = 0usize;
            for k in 0..self.axes.len() {
                if corner >> k & 1 == 1 {
                    weight = weight * fraction[k];
                    offset += (lower[k] + 1) * self.strides[k];
                } else {
                    weight = weight * (U::ONE - fraction[k]);
                    offset += lower[k] * self.strides[k];
                }
            }
            total = total + weight * self.values[offset];
        }
        total
    }
}

/// A shape-preserving fit over a three-dimensional grid.
///
/// PCHIP along each axis gives every derivative a tricubic cell needs, so the
/// result is smooth and does not overshoot where the data turn.
#[derive(Clone, Debug)]
pub struct Volume<S: Scalar> {
    x: Vec<S>,
    y: Vec<S>,
    z: Vec<S>,
    values: Grid3<S>,
    /// The seven derivative grids a tricubic cell needs.
    dx: Grid3<S>,
    dy: Grid3<S>,
    dz: Grid3<S>,
    dxy: Grid3<S>,
    dxz: Grid3<S>,
    dyz: Grid3<S>,
    dxyz: Grid3<S>,
    regular_x: Option<(S, S)>,
    regular_y: Option<(S, S)>,
    regular_z: Option<(S, S)>,
}

type Grid3<S> = Vec<Vec<Vec<S>>>;

impl<S: Scalar> Volume<S> {
    /// From the three axes and `values[i][j][k]` at `(x[i], y[j], z[k])`.
    pub fn new(x: Vec<S>, y: Vec<S>, z: Vec<S>, values: Grid3<S>) -> Self {
        assert!(
            x.len() >= 2 && y.len() >= 2 && z.len() >= 2,
            "a volume needs at least two points on each axis"
        );
        assert_eq!(values.len(), x.len(), "the grid needs one slab per x");
        assert!(
            values.iter().all(|slab| slab.len() == y.len()
                && slab.iter().all(|row| row.len() == z.len())),
            "the grid must be rectangular"
        );

        // Slopes along one axis at a time, then mixed by repeating along the
        // next — the same order the C++ computes them in.
        let dx = along_x(&x, &values);
        let dy = along_y(&y, &values);
        let dz = along_z(&z, &values);
        let dxy = along_y(&y, &dx);
        let dxz = along_z(&z, &dx);
        let dyz = along_z(&z, &dy);
        let dxyz = along_z(&z, &dxy);

        let regular_x = regular(&x);
        let regular_y = regular(&y);
        let regular_z = regular(&z);
        Self {
            x,
            y,
            z,
            values,
            dx,
            dy,
            dz,
            dxy,
            dxz,
            dyz,
            dxyz,
            regular_x,
            regular_y,
            regular_z,
        }
    }

    /// The value at a point.
    pub fn at<U>(&self, x: U, y: U, z: U) -> U
    where
        U: Copy
            + Scalar
            + core::ops::Sub<S, Output = U>
            + core::ops::Mul<S, Output = U>
            + core::ops::Div<S, Output = U>
            + core::ops::Add<S, Output = U>,
    {
        let i = locate(&self.x, self.regular_x, x.to_f64());
        let j = locate(&self.y, self.regular_y, y.to_f64());
        let k = locate(&self.z, self.regular_z, z.to_f64());
        let (hx, hy, hz) =
            (self.x[i + 1] - self.x[i], self.y[j + 1] - self.y[j], self.z[k + 1] - self.z[k]);
        let u = (x - self.x[i]) / hx;
        let v = (y - self.y[j]) / hy;
        let w = (z - self.z[k]) / hz;

        // The Hermite weights for value and slope at each end of a cell.
        let (hu, du) = hermite(u);
        let (hv, dv) = hermite(v);
        let (hw, dw) = hermite(w);

        let mut total = U::ZERO;
        for (a, corner_x) in [i, i + 1].into_iter().enumerate() {
            for (b, corner_y) in [j, j + 1].into_iter().enumerate() {
                for (c, corner_z) in [k, k + 1].into_iter().enumerate() {
                    // Each of the eight corners contributes its value and
                    // every derivative that a tricubic cell carries.
                    let weight_value = hu[a] * hv[b] * hw[c];
                    let weight_dx = du[a] * hv[b] * hw[c];
                    let weight_dy = hu[a] * dv[b] * hw[c];
                    let weight_dz = hu[a] * hv[b] * dw[c];
                    let weight_dxy = du[a] * dv[b] * hw[c];
                    let weight_dxz = du[a] * hv[b] * dw[c];
                    let weight_dyz = hu[a] * dv[b] * dw[c];
                    let weight_dxyz = du[a] * dv[b] * dw[c];

                    total = total
                        + weight_value * self.values[corner_x][corner_y][corner_z]
                        + weight_dx * (self.dx[corner_x][corner_y][corner_z] * hx)
                        + weight_dy * (self.dy[corner_x][corner_y][corner_z] * hy)
                        + weight_dz * (self.dz[corner_x][corner_y][corner_z] * hz)
                        + weight_dxy * (self.dxy[corner_x][corner_y][corner_z] * hx * hy)
                        + weight_dxz * (self.dxz[corner_x][corner_y][corner_z] * hx * hz)
                        + weight_dyz * (self.dyz[corner_x][corner_y][corner_z] * hy * hz)
                        + weight_dxyz * (self.dxyz[corner_x][corner_y][corner_z] * hx * hy * hz);
                }
            }
        }
        total
    }
}

/// The Hermite basis at `t`: the weights on the two values, and on the two
/// slopes.
#[inline]
fn hermite<U: Copy + Scalar>(t: U) -> ([U; 2], [U; 2]) {
    let t2 = t * t;
    let t3 = t2 * t;
    let two = U::from_f64(2.0);
    let three = U::from_f64(3.0);
    (
        [t3 * two - t2 * three + U::ONE, t3 * (-two) + t2 * three],
        [t3 - t2 * two + t, t3 - t2],
    )
}

fn along_x<S: Scalar>(x: &[S], values: &Grid3<S>) -> Grid3<S> {
    let (nx, ny, nz) = dimensions(values);
    let mut out = vec![vec![vec![S::ZERO; nz]; ny]; nx];
    for j in 0..ny {
        for k in 0..nz {
            let line: Vec<S> = (0..nx).map(|i| values[i][j][k]).collect();
            let slopes = Pchip::new(x.to_vec(), line).knot_slopes().to_vec();
            for (i, slope) in slopes.iter().enumerate() {
                out[i][j][k] = *slope;
            }
        }
    }
    out
}

fn along_y<S: Scalar>(y: &[S], values: &Grid3<S>) -> Grid3<S> {
    let (nx, ny, nz) = dimensions(values);
    let mut out = vec![vec![vec![S::ZERO; nz]; ny]; nx];
    for (i, slab) in values.iter().enumerate() {
        for k in 0..nz {
            let line: Vec<S> = (0..ny).map(|j| slab[j][k]).collect();
            let slopes = Pchip::new(y.to_vec(), line).knot_slopes().to_vec();
            for (j, slope) in slopes.iter().enumerate() {
                out[i][j][k] = *slope;
            }
        }
    }
    out
}

fn along_z<S: Scalar>(z: &[S], values: &Grid3<S>) -> Grid3<S> {
    values
        .iter()
        .map(|slab| {
            slab.iter()
                .map(|line| Pchip::new(z.to_vec(), line.clone()).knot_slopes().to_vec())
                .collect()
        })
        .collect()
}

fn dimensions<S: Scalar>(values: &Grid3<S>) -> (usize, usize, usize) {
    (values.len(), values[0].len(), values[0][0].len())
}

/// Whether an axis is evenly spaced, and by how much.
fn regular<S: Scalar>(axis: &[S]) -> Option<(S, S)> {
    let delta = axis[1] - axis[0];
    let tolerance = S::from_f64(1e-10);
    axis.windows(2)
        .all(|w| ((w[1] - w[0]) - delta).abs() <= tolerance * delta.abs().max(S::ONE))
        .then_some((axis[0], delta))
}

/// The interval containing a point, clamped to the axis.
fn locate<S: Scalar>(axis: &[S], regular: Option<(S, S)>, at: f64) -> usize {
    let last = axis.len() - 2;
    match regular {
        Some((start, delta)) => {
            let normalised = (at - start.to_f64()) / delta.to_f64();
            if normalised.is_finite() {
                (normalised.floor().max(0.0) as usize).min(last)
            } else {
                0
            }
        }
        None => axis.partition_point(|k| k.to_f64() < at).saturating_sub(1).min(last),
    }
}
