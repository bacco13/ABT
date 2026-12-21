//! Everything nalgebra asks of a scalar.
//!
//! `num-traits` is enough for arithmetic; anything that divides by a norm or
//! factorises a matrix goes through simba's `ComplexField` and `RealField`,
//! and through the `approx` comparisons. Those are what this module supplies,
//! so a matrix of active values can be normalised, decomposed and solved.
//!
//! An active value is a real number, so the complex half is the easy half:
//! the imaginary part is zero, the modulus is the absolute value, and the
//! conjugate is itself. What matters is that every method carrying a
//! derivative delegates to this library's own functions rather than to the
//! value alone.

use crate::active::Active;
use crate::functions;
use crate::scalar::Scalar;
use approx::{AbsDiffEq, RelativeEq, UlpsEq};
use simba::scalar::{ComplexField, Field, RealField, SubsetOf};
use simba::simd::SimdValue;

/// A scalar is a SIMD value of one lane.
impl<T: Scalar, const N: usize> SimdValue for Active<T, N> {
    type Element = Self;
    type SimdBool = bool;

    #[inline(always)]
    fn lanes() -> usize {
        1
    }
    #[inline(always)]
    fn splat(value: Self) -> Self {
        value
    }
    #[inline(always)]
    fn extract(&self, _lane: usize) -> Self {
        *self
    }
    #[inline(always)]
    unsafe fn extract_unchecked(&self, _lane: usize) -> Self {
        *self
    }
    #[inline(always)]
    fn replace(&mut self, _lane: usize, value: Self) {
        *self = value;
    }
    #[inline(always)]
    unsafe fn replace_unchecked(&mut self, _lane: usize, value: Self) {
        *self = value;
    }
    #[inline(always)]
    fn select(self, condition: bool, other: Self) -> Self {
        if condition {
            self
        } else {
            other
        }
    }
}

/// Every active value is trivially a subset of itself.
impl<T: Scalar, const N: usize> SubsetOf<Self> for Active<T, N> {
    #[inline(always)]
    fn to_superset(&self) -> Self {
        *self
    }
    #[inline(always)]
    fn from_superset_unchecked(element: &Self) -> Self {
        *element
    }
    #[inline(always)]
    fn is_in_subset(_element: &Self) -> bool {
        true
    }
}

/// A plain number is an active value with no derivative.
///
/// This is what gives `SupersetOf<f64>`, which `ComplexField` requires: a
/// library can lift its own constants into the scalar.
impl<T: Scalar, const N: usize> SubsetOf<Active<T, N>> for f64 {
    #[inline(always)]
    fn to_superset(&self) -> Active<T, N> {
        Active::new(T::from_f64(*self))
    }
    #[inline(always)]
    fn from_superset_unchecked(element: &Active<T, N>) -> Self {
        element.value().to_f64()
    }
    /// Only a value that does not vary is a plain number.
    #[inline(always)]
    fn is_in_subset(element: &Active<T, N>) -> bool {
        element.grad().iter().all(|g| *g == T::ZERO)
    }
}

impl<T: Scalar, const N: usize> Field for Active<T, N> {}

impl<T: Scalar, const N: usize> AbsDiffEq for Active<T, N> {
    type Epsilon = Self;

    fn default_epsilon() -> Self {
        Self::new(T::from_f64(f64::EPSILON))
    }

    /// Compared on the value: two quantities are near each other, or not,
    /// whatever their derivatives happen to be.
    fn abs_diff_eq(&self, other: &Self, epsilon: Self) -> bool {
        (self.value().to_f64() - other.value().to_f64()).abs() <= epsilon.value().to_f64()
    }
}

impl<T: Scalar, const N: usize> RelativeEq for Active<T, N> {
    fn default_max_relative() -> Self {
        Self::new(T::from_f64(f64::EPSILON))
    }

    fn relative_eq(&self, other: &Self, epsilon: Self, max_relative: Self) -> bool {
        self.value().to_f64().relative_eq(
            &other.value().to_f64(),
            epsilon.value().to_f64(),
            max_relative.value().to_f64(),
        )
    }
}

impl<T: Scalar, const N: usize> UlpsEq for Active<T, N> {
    fn default_max_ulps() -> u32 {
        f64::default_max_ulps()
    }

    fn ulps_eq(&self, other: &Self, epsilon: Self, max_ulps: u32) -> bool {
        self.value().to_f64().ulps_eq(&other.value().to_f64(), epsilon.value().to_f64(), max_ulps)
    }
}

/// `ComplexField` asks its scalar to be `Send + Sync + 'static`, so that a
/// library may hand matrices between threads. An active value is a plain
/// value type, so this holds whenever the underlying scalar does.
impl<T: Scalar + Send + Sync + 'static, const N: usize> ComplexField for Active<T, N> {
    type RealField = Self;

    #[inline(always)]
    fn from_real(re: Self) -> Self {
        re
    }
    #[inline(always)]
    fn real(self) -> Self {
        self
    }
    /// Real, so there is nothing imaginary and nothing to conjugate.
    #[inline(always)]
    fn imaginary(self) -> Self {
        <Self as Scalar>::ZERO
    }
    #[inline(always)]
    fn conjugate(self) -> Self {
        self
    }
    #[inline(always)]
    fn modulus(self) -> Self {
        functions::abs(self)
    }
    #[inline(always)]
    fn modulus_squared(self) -> Self {
        self * self
    }
    #[inline(always)]
    fn norm1(self) -> Self {
        functions::abs(self)
    }
    /// Zero or pi, depending on the sign: a step, so no derivative.
    #[inline(always)]
    fn argument(self) -> Self {
        if self.value() >= T::ZERO {
            <Self as Scalar>::ZERO
        } else {
            Self::new(T::from_f64(core::f64::consts::PI))
        }
    }
    #[inline(always)]
    fn scale(self, factor: Self) -> Self {
        self * factor
    }
    #[inline(always)]
    fn unscale(self, factor: Self) -> Self {
        self / factor
    }
    #[inline(always)]
    fn to_exp(self) -> (Self, Self) {
        if self.value() >= T::ZERO {
            (self, <Self as Scalar>::ONE)
        } else {
            (-self, -<Self as Scalar>::ONE)
        }
    }

    // ---- rounding: no derivative, as everywhere else ----------------------
    #[inline(always)]
    fn floor(self) -> Self {
        functions::floor(self)
    }
    #[inline(always)]
    fn ceil(self) -> Self {
        functions::ceil(self)
    }
    #[inline(always)]
    fn round(self) -> Self {
        functions::round(self)
    }
    #[inline(always)]
    fn trunc(self) -> Self {
        functions::trunc(self)
    }
    #[inline(always)]
    fn fract(self) -> Self {
        self - functions::trunc(self)
    }
    #[inline(always)]
    fn signum(self) -> Self {
        Self::new(self.value().signum())
    }

    // ---- the rest carries derivatives -------------------------------------
    #[inline(always)]
    fn abs(self) -> Self {
        functions::abs(self)
    }
    #[inline(always)]
    fn mul_add(self, a: Self, b: Self) -> Self {
        self * a + b
    }
    #[inline(always)]
    fn recip(self) -> Self {
        <Self as Scalar>::ONE / self
    }
    #[inline(always)]
    fn hypot(self, other: Self) -> Self {
        functions::hypot(self, other)
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        functions::sqrt(self)
    }
    #[inline(always)]
    fn try_sqrt(self) -> Option<Self> {
        (self.value() >= T::ZERO).then(|| functions::sqrt(self))
    }
    #[inline(always)]
    fn exp(self) -> Self {
        functions::exp(self)
    }
    #[inline(always)]
    fn exp2(self) -> Self {
        functions::exp2(self)
    }
    #[inline(always)]
    fn exp_m1(self) -> Self {
        functions::expm1(self)
    }
    #[inline(always)]
    fn ln_1p(self) -> Self {
        functions::log1p(self)
    }
    #[inline(always)]
    fn ln(self) -> Self {
        functions::log(self)
    }
    #[inline(always)]
    fn log(self, base: Self) -> Self {
        functions::log(self) / functions::log(base)
    }
    #[inline(always)]
    fn log2(self) -> Self {
        functions::log2(self)
    }
    #[inline(always)]
    fn log10(self) -> Self {
        functions::log10(self)
    }
    #[inline(always)]
    fn cbrt(self) -> Self {
        functions::cbrt(self)
    }
    #[inline(always)]
    fn powi(self, n: i32) -> Self {
        functions::powi(self, n)
    }
    #[inline(always)]
    fn powf(self, n: Self) -> Self {
        functions::pow(self, n)
    }
    #[inline(always)]
    fn powc(self, n: Self) -> Self {
        functions::pow(self, n)
    }
    #[inline(always)]
    fn is_finite(&self) -> bool {
        self.value().is_finite()
    }
    #[inline(always)]
    fn sin(self) -> Self {
        functions::sin(self)
    }
    #[inline(always)]
    fn cos(self) -> Self {
        functions::cos(self)
    }
    #[inline(always)]
    fn sin_cos(self) -> (Self, Self) {
        (functions::sin(self), functions::cos(self))
    }
    #[inline(always)]
    fn tan(self) -> Self {
        functions::tan(self)
    }
    #[inline(always)]
    fn asin(self) -> Self {
        functions::asin(self)
    }
    #[inline(always)]
    fn acos(self) -> Self {
        functions::acos(self)
    }
    #[inline(always)]
    fn atan(self) -> Self {
        functions::atan(self)
    }
    #[inline(always)]
    fn sinh(self) -> Self {
        functions::sinh(self)
    }
    #[inline(always)]
    fn cosh(self) -> Self {
        functions::cosh(self)
    }
    #[inline(always)]
    fn tanh(self) -> Self {
        functions::tanh(self)
    }
    #[inline(always)]
    fn asinh(self) -> Self {
        functions::asinh(self)
    }
    #[inline(always)]
    fn acosh(self) -> Self {
        functions::acosh(self)
    }
    #[inline(always)]
    fn atanh(self) -> Self {
        functions::atanh(self)
    }
}

impl<T: Scalar + Send + Sync + 'static, const N: usize> RealField for Active<T, N> {
    #[inline(always)]
    fn is_sign_positive(&self) -> bool {
        self.value() > T::ZERO
    }
    #[inline(always)]
    fn is_sign_negative(&self) -> bool {
        self.value() < T::ZERO
    }
    #[inline(always)]
    fn copysign(self, sign: Self) -> Self {
        functions::copysign(self, sign)
    }
    #[inline(always)]
    fn max(self, other: Self) -> Self {
        functions::fmax(self, other)
    }
    #[inline(always)]
    fn min(self, other: Self) -> Self {
        functions::fmin(self, other)
    }
    #[inline(always)]
    fn clamp(self, low: Self, high: Self) -> Self {
        functions::clamp(self, low, high)
    }
    #[inline(always)]
    fn atan2(self, other: Self) -> Self {
        functions::atan2(self, other)
    }
    #[inline(always)]
    fn min_value() -> Option<Self> {
        Some(Self::new(T::from_f64(f64::MIN)))
    }
    #[inline(always)]
    fn max_value() -> Option<Self> {
        Some(Self::new(T::from_f64(f64::MAX)))
    }

    // The constants, which have no derivative.
    #[inline(always)]
    fn pi() -> Self {
        Self::new(T::from_f64(core::f64::consts::PI))
    }
    #[inline(always)]
    fn two_pi() -> Self {
        Self::new(T::from_f64(core::f64::consts::TAU))
    }
    #[inline(always)]
    fn frac_pi_2() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_PI_2))
    }
    #[inline(always)]
    fn frac_pi_3() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_PI_3))
    }
    #[inline(always)]
    fn frac_pi_4() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_PI_4))
    }
    #[inline(always)]
    fn frac_pi_6() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_PI_6))
    }
    #[inline(always)]
    fn frac_pi_8() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_PI_8))
    }
    #[inline(always)]
    fn frac_1_pi() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_1_PI))
    }
    #[inline(always)]
    fn frac_2_pi() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_2_PI))
    }
    #[inline(always)]
    fn frac_2_sqrt_pi() -> Self {
        Self::new(T::from_f64(core::f64::consts::FRAC_2_SQRT_PI))
    }
    #[inline(always)]
    fn e() -> Self {
        Self::new(T::from_f64(core::f64::consts::E))
    }
    #[inline(always)]
    fn log2_e() -> Self {
        Self::new(T::from_f64(core::f64::consts::LOG2_E))
    }
    #[inline(always)]
    fn log10_e() -> Self {
        Self::new(T::from_f64(core::f64::consts::LOG10_E))
    }
    #[inline(always)]
    fn ln_2() -> Self {
        Self::new(T::from_f64(core::f64::consts::LN_2))
    }
    #[inline(always)]
    fn ln_10() -> Self {
        Self::new(T::from_f64(core::f64::consts::LN_10))
    }
}
