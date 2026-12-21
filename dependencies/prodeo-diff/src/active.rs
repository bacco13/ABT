//! A value carrying its gradient.
//!
//! Forward (tangent) mode with a compile-time number of directions, matching
//! `ActiveFloatingPoint<T, N>`: a value and `N` directional derivatives, held
//! inline. The C++ reaches this shape through expression templates, which
//! exist to stop temporaries being materialised; here each operation is
//! written out and marked `#[inline(always)]`, and the arrays are fixed-size,
//! so the same fusion is left to the optimiser. Whether that is enough is a
//! question for the benchmarks, not for an argument.

use crate::scalar::Scalar;
use core::fmt;

/// A value and its derivatives with respect to `N` directions.
///
/// The gradient comes first, and that matters: with the value in front, the
/// gradient starts at byte offset 8 and every vector load of it straddles the
/// lanes, so the compiler emits permutes to put the lanes back in order — 7
/// of them in an 8-term sum of squares. Gradient first puts it at offset 0,
/// where the loads are clean.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Active<T: Scalar, const N: usize> {
    grad: [T; N],
    value: T,
}

impl<T: Scalar, const N: usize> Active<T, N> {
    /// A constant: no dependence on any direction.
    #[inline(always)]
    pub fn new(value: T) -> Self {
        Self { grad: [T::ZERO; N], value }
    }

    /// A value with the gradient given outright.
    #[inline(always)]
    pub fn with_grad(value: T, grad: [T; N]) -> Self {
        Self { grad, value }
    }

    /// Seed direction `i`: the gradient is the `i`th unit vector.
    ///
    /// An index outside the range leaves the gradient zero, as the C++ does,
    /// so that seeding a variable the model does not carry is inert rather
    /// than a fault.
    #[inline(always)]
    pub fn variable(i: usize, value: T) -> Self {
        let mut grad = [T::ZERO; N];
        if i < N {
            grad[i] = T::ONE;
        }
        Self { grad, value }
    }

    #[inline(always)]
    pub fn value(&self) -> T {
        self.value
    }

    #[inline(always)]
    pub fn value_mut(&mut self) -> &mut T {
        &mut self.value
    }

    #[inline(always)]
    pub fn grad(&self) -> &[T; N] {
        &self.grad
    }

    #[inline(always)]
    pub fn grad_mut(&mut self) -> &mut [T; N] {
        &mut self.grad
    }

    /// The number of directions, as `Ndim` is in the C++.
    pub const NDIM: usize = N;

    /// Apply a function of one variable, given its value and its derivative.
    ///
    /// Every elementary function goes through here, so the chain rule is
    /// written once: `g = f'(x) * x'`.
    #[inline(always)]
    pub(crate) fn chain(&self, value: T, derivative: T) -> Self {
        let g = &self.grad;
        Self { grad: core::array::from_fn(|i| derivative * g[i]), value }
    }

    /// Apply a function of two variables, given the two partial derivatives.
    #[inline(always)]
    pub(crate) fn chain2(&self, other: &Self, value: T, d_self: T, d_other: T) -> Self {
        let (a, b) = (&self.grad, &other.grad);
        Self { grad: core::array::from_fn(|i| d_self * a[i] + d_other * b[i]), value }
    }
}

impl<T: Scalar, const N: usize> Default for Active<T, N> {
    #[inline(always)]
    fn default() -> Self {
        Self::new(T::ZERO)
    }
}

/// A plain number is a constant of any active type.
impl<T: Scalar, const N: usize> From<T> for Active<T, N> {
    #[inline(always)]
    fn from(value: T) -> Self {
        Self::new(value)
    }
}

/// Comparison is on the value alone, as in the C++: the gradient plays no
/// part in ordering, and two values that differ only in gradient compare
/// equal.
impl<T: Scalar, const N: usize> PartialEq for Active<T, N> {
    #[inline(always)]
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl<T: Scalar, const N: usize> PartialOrd for Active<T, N> {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        self.value.partial_cmp(&other.value)
    }
}

impl<T: Scalar, const N: usize> PartialEq<T> for Active<T, N> {
    #[inline(always)]
    fn eq(&self, other: &T) -> bool {
        self.value == *other
    }
}

impl<T: Scalar, const N: usize> PartialOrd<T> for Active<T, N> {
    #[inline(always)]
    fn partial_cmp(&self, other: &T) -> Option<core::cmp::Ordering> {
        self.value.partial_cmp(other)
    }
}

impl<T: Scalar, const N: usize> fmt::Display for Active<T, N> {
    /// `value [g0, g1, ...]`, as the C++ IO writes it.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} [", self.value)?;
        for (i, g) in self.grad.iter().enumerate() {
            if i > 0 {
                write!(f, ", ")?;
            }
            write!(f, "{}", g)?;
        }
        write!(f, "]")
    }
}

/// An active value is a scalar in its own right.
///
/// Everything the library asks of a number — the arithmetic, the elementary
/// functions, the comparisons — an active value provides, so model code
/// written against [`Scalar`] compiles unchanged whether it is running on
/// plain doubles or carrying derivatives. That is what lets a model be
/// written as equations rather than as generic Rust.
impl<T: Scalar, const N: usize> Scalar for Active<T, N> {
    const ZERO: Self = Self { grad: [T::ZERO; N], value: T::ZERO };
    const ONE: Self = Self { grad: [T::ZERO; N], value: T::ONE };

    #[inline(always)]
    fn from_f64(value: f64) -> Self {
        Self::new(T::from_f64(value))
    }
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self.value.to_f64()
    }

    #[inline(always)]
    fn abs(self) -> Self {
        crate::functions::abs(self)
    }
    #[inline(always)]
    fn sqrt(self) -> Self {
        crate::functions::sqrt(self)
    }
    #[inline(always)]
    fn cbrt(self) -> Self {
        crate::functions::cbrt(self)
    }
    #[inline(always)]
    fn exp(self) -> Self {
        crate::functions::exp(self)
    }
    #[inline(always)]
    fn exp2(self) -> Self {
        crate::functions::exp2(self)
    }
    #[inline(always)]
    fn exp_m1(self) -> Self {
        crate::functions::expm1(self)
    }
    #[inline(always)]
    fn ln(self) -> Self {
        crate::functions::log(self)
    }
    #[inline(always)]
    fn log2(self) -> Self {
        crate::functions::log2(self)
    }
    #[inline(always)]
    fn log10(self) -> Self {
        crate::functions::log10(self)
    }
    #[inline(always)]
    fn ln_1p(self) -> Self {
        crate::functions::log1p(self)
    }
    #[inline(always)]
    fn sin(self) -> Self {
        crate::functions::sin(self)
    }
    #[inline(always)]
    fn cos(self) -> Self {
        crate::functions::cos(self)
    }
    #[inline(always)]
    fn tan(self) -> Self {
        crate::functions::tan(self)
    }
    #[inline(always)]
    fn asin(self) -> Self {
        crate::functions::asin(self)
    }
    #[inline(always)]
    fn acos(self) -> Self {
        crate::functions::acos(self)
    }
    #[inline(always)]
    fn atan(self) -> Self {
        crate::functions::atan(self)
    }
    #[inline(always)]
    fn atan2(self, other: Self) -> Self {
        crate::functions::atan2(self, other)
    }
    #[inline(always)]
    fn sinh(self) -> Self {
        crate::functions::sinh(self)
    }
    #[inline(always)]
    fn cosh(self) -> Self {
        crate::functions::cosh(self)
    }
    #[inline(always)]
    fn tanh(self) -> Self {
        crate::functions::tanh(self)
    }
    #[inline(always)]
    fn asinh(self) -> Self {
        crate::functions::asinh(self)
    }
    #[inline(always)]
    fn acosh(self) -> Self {
        crate::functions::acosh(self)
    }
    #[inline(always)]
    fn atanh(self) -> Self {
        crate::functions::atanh(self)
    }
    #[inline(always)]
    fn powf(self, n: Self) -> Self {
        crate::functions::pow(self, n)
    }
    #[inline(always)]
    fn powi(self, n: i32) -> Self {
        crate::functions::powi(self, n)
    }
    #[inline(always)]
    fn hypot(self, other: Self) -> Self {
        crate::functions::hypot(self, other)
    }
    #[inline(always)]
    fn erf(self) -> Self {
        crate::functions::erf(self)
    }
    #[inline(always)]
    fn is_finite(self) -> bool {
        self.value.is_finite()
    }
    #[inline(always)]
    fn signum(self) -> Self {
        Self::new(self.value.signum())
    }
    #[inline(always)]
    fn floor(self) -> Self {
        crate::functions::floor(self)
    }
    #[inline(always)]
    fn ceil(self) -> Self {
        crate::functions::ceil(self)
    }
    #[inline(always)]
    fn round(self) -> Self {
        crate::functions::round(self)
    }
    #[inline(always)]
    fn trunc(self) -> Self {
        crate::functions::trunc(self)
    }
}
