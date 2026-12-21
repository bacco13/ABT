//! The elementary functions.
//!
//! Each is the value from the scalar and the chain rule applied to the
//! gradient, matching the corresponding `Op` in `operations.hpp`. The
//! non-differentiable ones — the rounding family — carry a zero gradient, as
//! they do there.
//!
//! Functions are free functions rather than methods, so that generic code can
//! call `sin(x)` for a scalar or an active value alike, as the C++ does
//! through overload resolution.

use crate::active::Active;
use crate::scalar::Scalar;

/// `psi(x)`, by the same series the C++ uses: recurrence up to 6, then the
/// asymptotic expansion.
#[inline]
pub fn digamma(mut x: f64) -> f64 {
    let mut r = 0.0;
    while x < 6.0 {
        r -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    r + x.ln() - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0)))
}

macro_rules! unary {
    ($(#[$doc:meta])* $name:ident, |$x:ident| $value:expr, $derivative:expr) => {
        $(#[$doc])*
        #[inline(always)]
        pub fn $name<T: Scalar, const N: usize>(a: Active<T, N>) -> Active<T, N> {
            let $x = a.value();
            a.chain($value, $derivative)
        }
    };
}

unary!(/// `|x|`, with derivative `sign(x)`.
    abs, |x| x.abs(), x.signum());
unary!(/// The same, under its C name.
    fabs, |x| x.abs(), x.signum());
unary!(/// `sqrt(x)`, derivative `1/(2 sqrt(x))`.
    sqrt, |x| x.sqrt(), T::from_f64(0.5) / x.sqrt());
unary!(/// `cbrt(x)`, derivative `1/(3 x^(2/3))`.
    cbrt, |x| x.cbrt(), T::ONE / (T::from_f64(3.0) * x.cbrt() * x.cbrt()));
unary!(exp, |x| x.exp(), x.exp());
unary!(exp2, |x| x.exp2(), x.exp2() * T::from_f64(core::f64::consts::LN_2));
unary!(expm1, |x| x.exp_m1(), x.exp());
unary!(log, |x| x.ln(), T::ONE / x);
unary!(log2, |x| x.log2(), T::ONE / (x * T::from_f64(core::f64::consts::LN_2)));
unary!(log10, |x| x.log10(), T::ONE / (x * T::from_f64(core::f64::consts::LN_10)));
unary!(log1p, |x| x.ln_1p(), T::ONE / (T::ONE + x));
unary!(sin, |x| x.sin(), x.cos());
unary!(cos, |x| x.cos(), -x.sin());
unary!(tan, |x| x.tan(), {
    let c = x.cos();
    T::ONE / (c * c)
});
unary!(asin, |x| x.asin(), T::ONE / (T::ONE - x * x).sqrt());
unary!(acos, |x| x.acos(), -T::ONE / (T::ONE - x * x).sqrt());
unary!(atan, |x| x.atan(), T::ONE / (T::ONE + x * x));
unary!(sinh, |x| x.sinh(), x.cosh());
unary!(cosh, |x| x.cosh(), x.sinh());
unary!(tanh, |x| x.tanh(), {
    let t = x.tanh();
    T::ONE - t * t
});
unary!(asinh, |x| x.asinh(), T::ONE / (x * x + T::ONE).sqrt());
unary!(acosh, |x| x.acosh(), T::ONE / (x * x - T::ONE).sqrt());
unary!(atanh, |x| x.atanh(), T::ONE / (T::ONE - x * x));
unary!(/// `erf(x)`, derivative `2/sqrt(pi) exp(-x^2)`.
    erf, |x| x.erf(),
    T::from_f64(core::f64::consts::FRAC_2_SQRT_PI) * (-(x * x)).exp());
unary!(/// `erfc(x) = 1 - erf(x)`.
    erfc, |x| T::ONE - x.erf(),
    -T::from_f64(core::f64::consts::FRAC_2_SQRT_PI) * (-(x * x)).exp());

/// `tgamma(x)`, derivative `Gamma(x) psi(x)`.
#[inline(always)]
pub fn tgamma<T: Scalar, const N: usize>(a: Active<T, N>) -> Active<T, N> {
    let x = a.value();
    let g = T::from_f64(gamma_f64(x.to_f64()));
    a.chain(g, g * T::from_f64(digamma(x.to_f64())))
}

/// `lgamma(x)`, derivative `psi(x)`.
#[inline(always)]
pub fn lgamma<T: Scalar, const N: usize>(a: Active<T, N>) -> Active<T, N> {
    let x = a.value();
    let v = T::from_f64(gamma_f64(x.to_f64()).abs().ln());
    a.chain(v, T::from_f64(digamma(x.to_f64())))
}

/// The Lanczos approximation, for the value of the gamma function.
fn gamma_f64(x: f64) -> f64 {
    const G: [f64; 8] = [
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Reflection, so the series is only ever used where it converges.
        core::f64::consts::PI / ((core::f64::consts::PI * x).sin() * gamma_f64(1.0 - x))
    } else {
        let x = x - 1.0;
        let mut a = 0.999_999_999_999_809_9;
        let t = x + 7.5;
        for (i, g) in G.iter().enumerate() {
            a += g / (x + (i as f64) + 1.0);
        }
        (2.0 * core::f64::consts::PI).sqrt() * t.powf(x + 0.5) * (-t).exp() * a
    }
}

// ---- two arguments -------------------------------------------------------

/// `atan2(y, x)`, with both partials.
#[inline(always)]
pub fn atan2<T: Scalar, const N: usize>(y: Active<T, N>, x: Active<T, N>) -> Active<T, N> {
    let (yv, xv) = (y.value(), x.value());
    let denom = xv * xv + yv * yv;
    y.chain2(&x, yv.atan2(xv), xv / denom, -yv / denom)
}

/// `pow(a, b)`, with both partials. The exponent's derivative term is dropped
/// when its gradient is zero, which is the common case and avoids a
/// logarithm of a non-positive base.
#[inline(always)]
pub fn pow<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    let (av, bv) = (a.value(), b.value());
    let value = av.powf(bv);
    let d_a = bv * av.powf(bv - T::ONE);
    let exponent_varies = b.grad().iter().any(|g| *g != T::ZERO);
    let d_b = if exponent_varies && av > T::ZERO { value * av.ln() } else { T::ZERO };
    a.chain2(&b, value, d_a, d_b)
}

/// `pow(a, n)` for a plain exponent.
#[inline(always)]
pub fn powi<T: Scalar, const N: usize>(a: Active<T, N>, n: i32) -> Active<T, N> {
    let av = a.value();
    a.chain(av.powi(n), T::from_f64(f64::from(n)) * av.powi(n - 1))
}

/// `hypot(a, b)`, derivative `(a a' + b b') / hypot`.
#[inline(always)]
pub fn hypot<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    let (av, bv) = (a.value(), b.value());
    let h = av.hypot(bv);
    a.chain2(&b, h, av / h, bv / h)
}

/// `fma(a, b, c) = a*b + c`, fused.
#[inline(always)]
pub fn fma<T: Scalar, const N: usize>(
    a: Active<T, N>,
    b: Active<T, N>,
    c: Active<T, N>,
) -> Active<T, N> {
    a * b + c
}

/// `fdim(a, b)`: the positive difference, and its derivative where positive.
#[inline(always)]
pub fn fdim<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    if a.value() > b.value() {
        a - b
    } else {
        Active::new(T::ZERO)
    }
}

/// `min` and `max` follow the argument they select, gradient included.
#[inline(always)]
pub fn fmin<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    if b.value() < a.value() {
        b
    } else {
        a
    }
}

#[inline(always)]
pub fn fmax<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    if b.value() > a.value() {
        b
    } else {
        a
    }
}

/// `clamp(x, lo, hi)`, following whichever argument is selected.
#[inline(always)]
pub fn clamp<T: Scalar, const N: usize>(
    x: Active<T, N>,
    lo: Active<T, N>,
    hi: Active<T, N>,
) -> Active<T, N> {
    fmin(fmax(x, lo), hi)
}

/// `fmod(a, b) = a - trunc(a/b) * b`; the quotient is locally constant, so
/// the derivative is `a' - trunc(a/b) b'`.
#[inline(always)]
pub fn fmod<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    let q = T::from_f64((a.value().to_f64() / b.value().to_f64()).trunc());
    a - b * q
}

/// `remainder(a, b) = a - round(a/b) * b`, with the same reasoning.
#[inline(always)]
pub fn remainder<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    let q = T::from_f64(round_half_even(a.value().to_f64() / b.value().to_f64()));
    a - b * q
}

fn round_half_even(x: f64) -> f64 {
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 && r % 2.0 != 0.0 {
        r - x.signum()
    } else {
        r
    }
}

/// `copysign(a, b)`: the magnitude of `a` with the sign of `b`, so the
/// gradient flips with it.
#[inline(always)]
pub fn copysign<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    if (a.value() < T::ZERO) != (b.value() < T::ZERO) {
        -a
    } else {
        a
    }
}

/// `nextafter(a, b)`: a value change too small to have a derivative, so the
/// gradient is carried unchanged, as the C++ does.
#[inline(always)]
pub fn nextafter<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    let next = next_after_f64(a.value().to_f64(), b.value().to_f64());
    Active::with_grad(T::from_f64(next), *a.grad())
}

/// `nexttoward` differs from `nextafter` only in the type of the target.
#[inline(always)]
pub fn nexttoward<T: Scalar, const N: usize>(a: Active<T, N>, b: Active<T, N>) -> Active<T, N> {
    nextafter(a, b)
}

fn next_after_f64(from: f64, to: f64) -> f64 {
    if from == to || from.is_nan() || to.is_nan() {
        return to;
    }
    if from == 0.0 {
        return f64::from_bits(1) * to.signum();
    }
    let bits = from.to_bits();
    let next = if (to > from) == (from > 0.0) { bits + 1 } else { bits - 1 };
    f64::from_bits(next)
}

// ---- rounding: value only, zero gradient ---------------------------------

macro_rules! rounding {
    ($(#[$doc:meta])* $name:ident, $f:expr) => {
        $(#[$doc])*
        ///
        /// Not differentiable: the gradient is zero, as it is almost
        /// everywhere and as the C++ defines it.
        #[inline(always)]
        pub fn $name<T: Scalar, const N: usize>(a: Active<T, N>) -> Active<T, N> {
            let f: fn(f64) -> f64 = $f;
            Active::new(T::from_f64(f(a.value().to_f64())))
        }
    };
}

rounding!(floor, |x| x.floor());
rounding!(ceil, |x| x.ceil());
rounding!(trunc, |x| x.trunc());
rounding!(round, |x| x.round());
rounding!(rint, round_half_even);
rounding!(nearbyint, round_half_even);
