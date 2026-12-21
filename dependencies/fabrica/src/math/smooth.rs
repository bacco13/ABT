//! Smooth replacements for the functions that have corners.
//!
//! A port of `smooth.hpp`. A model that switches, saturates or takes an
//! absolute value has a derivative that jumps, or does not exist, exactly
//! where the switch happens — which is where a solver tends to sit. These
//! replace each with something differentiable everywhere, at the cost of a
//! small error near the corner, controlled by `eps`.
//!
//! Every function keeps the C++ formula rather than an equivalent one, so the
//! two models agree term for term.

use prodeodiff::Scalar;

/// The default rounding of a corner, as in the C++.
pub const DEFAULT_EPS: f64 = 1e-6;

/// `sqrt(a² + eps)`: an absolute value with no corner at zero.
#[inline(always)]
pub fn abs<T: Scalar>(a: T, eps: T) -> T {
    (a * a + eps).sqrt()
}

/// `a / |a|`, smoothed: a sign that passes through zero rather than jumping.
#[inline(always)]
pub fn sign<T: Scalar>(a: T, eps: T) -> T {
    a / abs(a, eps)
}

/// The smaller of two values, blended by the smoothed sign of their
/// difference.
#[inline(always)]
pub fn min<T: Scalar>(a: T, b: T, eps: T) -> T {
    let signum = sign(a - b, eps);
    let half = T::from_f64(0.5);
    b * (T::ONE + signum) * half + a * (T::ONE - signum) * half
}

/// The larger of two values: the smaller of their negatives, negated.
#[inline(always)]
pub fn max<T: Scalar>(a: T, b: T, eps: T) -> T {
    -min(-a, -b, eps)
}

/// `(a + b - sqrt((a-b)² + eps)) / 2`.
///
/// Stricter than [`min`] in the sense that matters: it never exceeds the
/// smaller of the two, where the blended form can overshoot slightly near the
/// crossing.
#[inline(always)]
pub fn strict_min<T: Scalar>(a: T, b: T, eps: T) -> T {
    (a + b - ((a - b) * (a - b) + eps).sqrt()) * T::from_f64(0.5)
}

/// The same for the larger of the two.
#[inline(always)]
pub fn strict_max<T: Scalar>(a: T, b: T, eps: T) -> T {
    (a + b + ((a - b) * (a - b) + eps).sqrt()) * T::from_f64(0.5)
}

/// `x` held between `a` and `b`, with the bounds taken either way round.
#[inline(always)]
pub fn saturation<T: Scalar>(x: T, a: T, b: T, eps: T) -> T {
    let lower = min(a, b, eps);
    let upper = max(a, b, eps);
    let sign_lower = sign(x - lower, eps);
    let sign_upper = sign(upper - x, eps);
    let half = T::from_f64(0.5);
    let quarter = T::from_f64(0.25);
    lower * (T::ONE - sign_lower) * half
        + x * (T::ONE + sign_lower) * (T::ONE + sign_upper) * quarter
        + upper * (T::ONE - sign_upper) * half
}

/// The same, built from the strict forms.
#[inline(always)]
pub fn strict_saturation<T: Scalar>(x: T, a: T, b: T, eps: T) -> T {
    strict_min(strict_max(x, a, eps), b, eps)
}

/// A switch from -1 to 1 through `limit`, sharpened by `a`.
///
/// `(2/pi) atan(a (pi/2) (x - limit))`: an arctangent rather than a step, so
/// it is differentiable everywhere and its slope at the crossing is `a`.
#[inline(always)]
pub fn smooth_switch<T: Scalar>(x: T, a: f64, limit: T) -> T {
    let pi = core::f64::consts::PI;
    (T::from_f64(a * pi * 0.5) * (x - limit)).atan() * T::from_f64(2.0 / pi)
}

/// A step from 0 to 1 through `limit`.
#[inline(always)]
pub fn step<T: Scalar>(x: T, a: f64, limit: T) -> T {
    (T::ONE + smooth_switch(x, a, limit)) * T::from_f64(0.5)
}

/// Half a step added to a half: from 0.5 to 1, as the C++ defines it.
///
/// Not the usual Heaviside, and kept as written so the two models agree.
#[inline(always)]
pub fn heaviside<T: Scalar>(x: T, a: f64, limit: T) -> T {
    (step(x, a, limit) + T::ONE) * T::from_f64(0.5)
}

/// A Gaussian bump of width `sigma` centred on `c`.
#[inline(always)]
pub fn gaussmf<T: Scalar>(x: T, c: T, sigma: T) -> T {
    let two = T::from_f64(2.0);
    (-((x - c) * (x - c)) / (two * sigma * sigma)).exp()
}

/// The functions with corners, for where a model wants one deliberately.
pub mod non_smooth {
    use prodeodiff::Scalar;

    /// `-1`, `0` or `1`, with the jump left in.
    #[inline(always)]
    pub fn sign<T: Scalar>(value: T) -> T {
        if value > T::ZERO {
            T::ONE
        } else if value < T::ZERO {
            -T::ONE
        } else {
            T::ZERO
        }
    }

    /// `atan2` to about a part in a thousand, by a cubic in each octant.
    ///
    /// Cheaper than the real thing where a model needs an angle rather than
    /// an accurate angle. It is a port of `FastAtan2`, including the
    /// coefficients.
    #[inline(always)]
    pub fn fast_atan2<T: Scalar>(y: T, x: T) -> T {
        let half_pi = T::from_f64(core::f64::consts::FRAC_PI_2);
        let pi = T::from_f64(core::f64::consts::PI);
        let (c1, c2) = (T::from_f64(0.972_394_11), T::from_f64(0.191_947_95));

        if x == T::ZERO {
            return if y > T::ZERO {
                half_pi
            } else if y < T::ZERO {
                -half_pi
            } else {
                T::ZERO
            };
        }

        let abs_y = if y < T::ZERO { -y } else { y };
        let angle = if x >= T::ZERO {
            if x >= abs_y {
                let r = abs_y / x;
                r * (c1 - c2 * r * r)
            } else {
                let r = x / abs_y;
                half_pi - r * (c1 - c2 * r * r)
            }
        } else {
            let positive = -x;
            if positive >= abs_y {
                let r = abs_y / positive;
                pi - r * (c1 - c2 * r * r)
            } else {
                let r = positive / abs_y;
                half_pi + r * (c1 - c2 * r * r)
            }
        };

        if y < T::ZERO {
            -angle
        } else {
            angle
        }
    }
}

/// The same functions with the default rounding, for the common case.
pub mod default {
    use super::DEFAULT_EPS;
    use prodeodiff::Scalar;

    macro_rules! with_default_eps {
        ($(#[$doc:meta])* $name:ident, $inner:path, ($($arg:ident),*)) => {
            $(#[$doc])*
            #[inline(always)]
            pub fn $name<T: Scalar>($($arg: T),*) -> T {
                $inner($($arg,)* T::from_f64(DEFAULT_EPS))
            }
        };
    }

    with_default_eps!(/// [`super::abs`] with the default rounding.
        abs, super::abs, (a));
    with_default_eps!(/// [`super::sign`] with the default rounding.
        sign, super::sign, (a));
    with_default_eps!(/// [`super::min`] with the default rounding.
        min, super::min, (a, b));
    with_default_eps!(/// [`super::max`] with the default rounding.
        max, super::max, (a, b));
    with_default_eps!(/// [`super::strict_min`] with the default rounding.
        strict_min, super::strict_min, (a, b));
    with_default_eps!(/// [`super::strict_max`] with the default rounding.
        strict_max, super::strict_max, (a, b));
    with_default_eps!(/// [`super::saturation`] with the default rounding.
        saturation, super::saturation, (x, a, b));
    with_default_eps!(/// [`super::strict_saturation`] with the default rounding.
        strict_saturation, super::strict_saturation, (x, a, b));
}
