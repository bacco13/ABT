//! Making an active value usable as somebody else's scalar.
//!
//! The C++ specialises `Eigen::NumTraits<ActiveFloatingPoint<T, N>>`, and
//! Eigen then works with it as it would with a double. Rust's equivalent is
//! `num-traits`: a linear-algebra library states what it needs of a scalar in
//! those traits, so implementing them here is what lets `Vector3<Active<f64,
//! 8>>` and its arithmetic work.
//!
//! Behind the `num-traits` feature, so a build that does not need it carries
//! no dependency.

use crate::active::Active;
use crate::scalar::Scalar;
use num_traits::{Num, NumCast, One, Signed, ToPrimitive, Zero};

impl<T: Scalar, const N: usize> Zero for Active<T, N> {
    #[inline(always)]
    fn zero() -> Self {
        <Self as Scalar>::ZERO
    }

    /// True only if the value and every derivative are zero: a value of zero
    /// that still varies is not the additive identity.
    #[inline(always)]
    fn is_zero(&self) -> bool {
        self.value() == T::ZERO && self.grad().iter().all(|g| *g == T::ZERO)
    }
}

impl<T: Scalar, const N: usize> One for Active<T, N> {
    #[inline(always)]
    fn one() -> Self {
        <Self as Scalar>::ONE
    }
}

impl<T: Scalar, const N: usize> ToPrimitive for Active<T, N> {
    /// The value alone: a derivative has no meaning outside this type.
    fn to_i64(&self) -> Option<i64> {
        Some(self.value().to_f64() as i64)
    }
    fn to_u64(&self) -> Option<u64> {
        Some(self.value().to_f64() as u64)
    }
    fn to_f64(&self) -> Option<f64> {
        Some(self.value().to_f64())
    }
}

impl<T: Scalar, const N: usize> NumCast for Active<T, N> {
    /// A cast produces a constant: a plain number has no derivative.
    fn from<U: ToPrimitive>(value: U) -> Option<Self> {
        value.to_f64().map(|v| Self::new(T::from_f64(v)))
    }
}

impl<T: Scalar, const N: usize> Num for Active<T, N> {
    type FromStrRadixErr = <f64 as Num>::FromStrRadixErr;

    /// Parsed as a constant, since a literal carries no derivative.
    fn from_str_radix(text: &str, radix: u32) -> Result<Self, Self::FromStrRadixErr> {
        f64::from_str_radix(text, radix).map(|v| Self::new(T::from_f64(v)))
    }
}

impl<T: Scalar, const N: usize> Signed for Active<T, N> {
    #[inline(always)]
    fn abs(&self) -> Self {
        crate::functions::abs(*self)
    }

    #[inline(always)]
    fn abs_sub(&self, other: &Self) -> Self {
        if self <= other {
            <Self as Scalar>::ZERO
        } else {
            *self - *other
        }
    }

    /// The sign of the value, as a constant: the sign is a step, and its
    /// derivative is zero wherever it is defined.
    #[inline(always)]
    fn signum(&self) -> Self {
        Self::new(self.value().signum())
    }

    #[inline(always)]
    fn is_positive(&self) -> bool {
        self.value() > T::ZERO
    }

    #[inline(always)]
    fn is_negative(&self) -> bool {
        self.value() < T::ZERO
    }
}

impl<T: Scalar, const N: usize> num_traits::FromPrimitive for Active<T, N> {
    /// A whole number is a constant.
    fn from_i64(value: i64) -> Option<Self> {
        Some(Self::new(T::from_f64(value as f64)))
    }
    fn from_u64(value: u64) -> Option<Self> {
        Some(Self::new(T::from_f64(value as f64)))
    }
    fn from_f64(value: f64) -> Option<Self> {
        Some(Self::new(T::from_f64(value)))
    }
}

/// The trait a numerical library asks for when it wants a floating-point
/// scalar — and the one a sparse solver's `T: Float` bound needs.
///
/// Three kinds of method here, and they behave differently:
///
/// * arithmetic and the elementary functions carry derivatives, as everywhere
///   else in this library;
/// * the classification questions — `is_nan`, `classify`, `integer_decode` —
///   are asked of the value, since a derivative cannot be infinite in a way
///   the value is not;
/// * the rounding family carries no derivative, which is what
///   `rounding.hpp` does in the C++.
impl<T: Scalar, const N: usize> num_traits::Float for Active<T, N> {
    // ---- the constants, which are values without derivatives -------------
    fn nan() -> Self {
        Self::new(T::from_f64(f64::NAN))
    }
    fn infinity() -> Self {
        Self::new(T::from_f64(f64::INFINITY))
    }
    fn neg_infinity() -> Self {
        Self::new(T::from_f64(f64::NEG_INFINITY))
    }
    fn neg_zero() -> Self {
        Self::new(T::from_f64(-0.0))
    }
    fn min_value() -> Self {
        Self::new(T::from_f64(f64::MIN))
    }
    fn min_positive_value() -> Self {
        Self::new(T::from_f64(f64::MIN_POSITIVE))
    }
    fn max_value() -> Self {
        Self::new(T::from_f64(f64::MAX))
    }
    fn epsilon() -> Self {
        Self::new(T::from_f64(f64::EPSILON))
    }

    // ---- questions about the value ---------------------------------------
    fn is_nan(self) -> bool {
        self.value().to_f64().is_nan()
    }
    fn is_infinite(self) -> bool {
        self.value().to_f64().is_infinite()
    }
    fn is_finite(self) -> bool {
        self.value().to_f64().is_finite()
    }
    fn is_normal(self) -> bool {
        self.value().to_f64().is_normal()
    }
    fn classify(self) -> core::num::FpCategory {
        self.value().to_f64().classify()
    }
    fn is_sign_positive(self) -> bool {
        self.value().to_f64().is_sign_positive()
    }
    fn is_sign_negative(self) -> bool {
        self.value().to_f64().is_sign_negative()
    }
    fn integer_decode(self) -> (u64, i16, i8) {
        num_traits::Float::integer_decode(self.value().to_f64())
    }

    // ---- rounding: no derivative -----------------------------------------
    fn floor(self) -> Self {
        crate::functions::floor(self)
    }
    fn ceil(self) -> Self {
        crate::functions::ceil(self)
    }
    fn round(self) -> Self {
        crate::functions::round(self)
    }
    fn trunc(self) -> Self {
        crate::functions::trunc(self)
    }
    /// Unlike the others, the fractional part does vary: `x - trunc(x)` has
    /// the derivative of `x`, since the truncation is locally constant.
    fn fract(self) -> Self {
        self - crate::functions::trunc(self)
    }

    // ---- everything that carries a derivative ----------------------------
    fn abs(self) -> Self {
        crate::functions::abs(self)
    }
    /// The sign is a step, so it carries none.
    fn signum(self) -> Self {
        Self::new(self.value().signum())
    }
    fn mul_add(self, a: Self, b: Self) -> Self {
        self * a + b
    }
    fn recip(self) -> Self {
        <Self as Scalar>::ONE / self
    }
    fn powi(self, n: i32) -> Self {
        crate::functions::powi(self, n)
    }
    fn powf(self, n: Self) -> Self {
        crate::functions::pow(self, n)
    }
    fn sqrt(self) -> Self {
        crate::functions::sqrt(self)
    }
    fn exp(self) -> Self {
        crate::functions::exp(self)
    }
    fn exp2(self) -> Self {
        crate::functions::exp2(self)
    }
    fn ln(self) -> Self {
        crate::functions::log(self)
    }
    fn log(self, base: Self) -> Self {
        crate::functions::log(self) / crate::functions::log(base)
    }
    fn log2(self) -> Self {
        crate::functions::log2(self)
    }
    fn log10(self) -> Self {
        crate::functions::log10(self)
    }
    /// `max` and `min` follow whichever operand they select, derivatives
    /// included.
    fn max(self, other: Self) -> Self {
        crate::functions::fmax(self, other)
    }
    fn min(self, other: Self) -> Self {
        crate::functions::fmin(self, other)
    }
    fn abs_sub(self, other: Self) -> Self {
        crate::functions::fdim(self, other)
    }
    fn cbrt(self) -> Self {
        crate::functions::cbrt(self)
    }
    fn hypot(self, other: Self) -> Self {
        crate::functions::hypot(self, other)
    }
    fn sin(self) -> Self {
        crate::functions::sin(self)
    }
    fn cos(self) -> Self {
        crate::functions::cos(self)
    }
    fn tan(self) -> Self {
        crate::functions::tan(self)
    }
    fn asin(self) -> Self {
        crate::functions::asin(self)
    }
    fn acos(self) -> Self {
        crate::functions::acos(self)
    }
    fn atan(self) -> Self {
        crate::functions::atan(self)
    }
    fn atan2(self, other: Self) -> Self {
        crate::functions::atan2(self, other)
    }
    fn sin_cos(self) -> (Self, Self) {
        (crate::functions::sin(self), crate::functions::cos(self))
    }
    fn exp_m1(self) -> Self {
        crate::functions::expm1(self)
    }
    fn ln_1p(self) -> Self {
        crate::functions::log1p(self)
    }
    fn sinh(self) -> Self {
        crate::functions::sinh(self)
    }
    fn cosh(self) -> Self {
        crate::functions::cosh(self)
    }
    fn tanh(self) -> Self {
        crate::functions::tanh(self)
    }
    fn asinh(self) -> Self {
        crate::functions::asinh(self)
    }
    fn acosh(self) -> Self {
        crate::functions::acosh(self)
    }
    fn atanh(self) -> Self {
        crate::functions::atanh(self)
    }
    fn to_degrees(self) -> Self {
        self * T::from_f64(180.0 / core::f64::consts::PI)
    }
    fn to_radians(self) -> Self {
        self * T::from_f64(core::f64::consts::PI / 180.0)
    }
}
