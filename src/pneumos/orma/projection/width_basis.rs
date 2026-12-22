//! Conservative continuous material-strip basis.
//!
//! Integrates linear hat functions across moving ribs to preserve force and lateral moment
//! while avoiding discontinuities as rib edges cross fixed shell strips. Coordinates and
//! integration measures are in m.

use prodeodiff::Scalar;

/// Integrate a piecewise-linear hat across a finite material rib.
/// Rib and support coordinates [m]; endpoint weights are dimensionless.
/// Return the zeroth [m] and first [m²] lateral moments.
/// Adjacent hats partition unity; the outermost hats stay constant from
/// the last strip centre to the material edge. The rib-integrated weights
/// and their first derivatives are continuous as a moving rib crosses
/// an interior strip boundary.
#[inline]
pub(super) fn strip_hat_moments<V: Scalar>(
    [rib_left, rib_right]: [V; 2],
    [left, centre, right]: [V; 3],
    [first, last]: [bool; 2],
) -> [V; 2] {
    let c = V::from_f64;
    let piece = |a: V, b: V, fa: V, fb: V| {
        let l = rib_left.max(a);
        let r = rib_right.min(b);
        if r <= l || b <= a {
            return [V::ZERO; 2];
        }
        let slope = (fb - fa) / (b - a);
        let f0 = fa + slope * (l - a);
        let f1 = fa + slope * (r - a);
        let d = r - l;
        let area = c(0.5) * d * (f0 + f1); // [m] integral of the basis across the lateral interval
        let moment = l * area + d * d * (f0 + c(2.0) * f1) / c(6.0); // [m²] first lateral moment of the basis integral
        [area, moment]
    };
    let [a, ma] = piece(
        left,
        centre,
        if first { V::ONE } else { V::ZERO },
        V::ONE,
    );
    let [b, mb] = piece(
        centre,
        right,
        V::ONE,
        if last { V::ONE } else { V::ZERO },
    );
    [a + b, ma + mb]
}

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::{ModelType, Tangent};

    /// Regression check: strip hats partition rib width and moment.
    #[test]
    fn strip_hats_partition_rib_width_and_moment() {
        for l in [-1.0_f64, -0.6, -0.5, -0.1, 0.0, 0.4] {
            for r in [0.5_f64, 0.7, 1.0] {
                let a = strip_hat_moments([l, r], [-1.0, -0.5, 0.5], [true, false]);
                let b = strip_hat_moments([l, r], [-0.5, 0.5, 1.0], [false, true]);
                assert!((a[0] + b[0] - (r - l)).abs() < 1e-12);
                assert!((a[1] + b[1] - 0.5 * (r * r - l * l)).abs() < 1e-12);
            }
        }
    }

    /// Regression check: moving rib weight derivative is continuous at hat boundary.
    #[test]
    fn moving_rib_weight_derivative_is_continuous_at_hat_boundary() {
        type Ad = Tangent<f64, 1>;
        let evaluate = |x| {
            let mut y = Ad::c(x);
            Ad::seed(&mut y, 0);
            let [weight, _] = strip_hat_moments(
                [y, y + Ad::c(0.2)],
                [-1.0, -0.5, 0.5].map(Ad::c),
                [true, false],
            );
            Ad::derivative(weight, 0)
        };
        assert!((evaluate(0.3 - 1e-8) - evaluate(0.3 + 1e-8)).abs() < 1e-6);
        assert!((evaluate(-0.5 - 1e-8) - evaluate(-0.5 + 1e-8)).abs() < 1e-6);
    }
}
