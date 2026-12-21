//! Arithmetic on active values.
//!
//! Every operation writes the value and the gradient out explicitly: no
//! temporaries beyond the result, and the loops are over a fixed `N` so they
//! unroll. Scalars appear on either side, as they do in the C++ through the
//! `CommonType` overloads.

use crate::active::Active;
use crate::scalar::Scalar;
use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

impl<T: Scalar, const N: usize> Add for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        let (a, b) = (self.grad(), rhs.grad());
        Self::with_grad(self.value() + rhs.value(), core::array::from_fn(|i| a[i] + b[i]))
    }
}

impl<T: Scalar, const N: usize> Sub for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        let (a, b) = (self.grad(), rhs.grad());
        Self::with_grad(self.value() - rhs.value(), core::array::from_fn(|i| a[i] - b[i]))
    }
}

impl<T: Scalar, const N: usize> Mul for Active<T, N> {
    type Output = Self;
    /// `(ab)' = a'b + ab'`
    ///
    /// Clippy reads a `+` inside a `Mul` as a likely typo for `*`, which is a
    /// good guess for an ordinary numeric type and the wrong one here: the
    /// product rule is a sum, and the value and the gradient are multiplied
    /// and added respectively in the same expression.
    #[allow(clippy::suspicious_arithmetic_impl)]
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        let (a, b) = (self.value(), rhs.value());
        let (ga, gb) = (self.grad(), rhs.grad());
        Self::with_grad(a * b, core::array::from_fn(|i| ga[i] * b + gb[i] * a))
    }
}

impl<T: Scalar, const N: usize> Div for Active<T, N> {
    type Output = Self;
    /// `(a/b)' = (a' - (a/b) b') / b`, one division rather than two.
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        let (a, b) = (self.value(), rhs.value());
        let q = a / b;
        let inv = T::ONE / b;
        let (ga, gb) = (self.grad(), rhs.grad());
        Self::with_grad(q, core::array::from_fn(|i| (ga[i] - q * gb[i]) * inv))
    }
}

impl<T: Scalar, const N: usize> Neg for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        let g = self.grad();
        Self::with_grad(-self.value(), core::array::from_fn(|i| -g[i]))
    }
}

/// Arithmetic with a plain scalar on the right: the scalar has no gradient,
/// so the derivative rules shorten.
impl<T: Scalar, const N: usize> Add<T> for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: T) -> Self {
        Self::with_grad(self.value() + rhs, *self.grad())
    }
}

impl<T: Scalar, const N: usize> Sub<T> for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: T) -> Self {
        Self::with_grad(self.value() - rhs, *self.grad())
    }
}

impl<T: Scalar, const N: usize> Mul<T> for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: T) -> Self {
        let g = self.grad();
        Self::with_grad(self.value() * rhs, core::array::from_fn(|i| g[i] * rhs))
    }
}

impl<T: Scalar, const N: usize> Div<T> for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: T) -> Self {
        let inv = T::ONE / rhs;
        let g = self.grad();
        Self::with_grad(self.value() * inv, core::array::from_fn(|i| g[i] * inv))
    }
}

/// And with the scalar on the left. Rust cannot write this generically over
/// `T`, because the trait would be implemented for a type outside this crate,
/// so the two floating-point scalars are named here. That is the one place
/// the library mentions a concrete scalar, and it is a coherence rule rather
/// than a design choice.
macro_rules! scalar_lhs {
    ($t:ty) => {
        impl<const N: usize> Add<Active<$t, N>> for $t {
            type Output = Active<$t, N>;
            #[inline(always)]
            fn add(self, rhs: Active<$t, N>) -> Active<$t, N> {
                rhs + self
            }
        }
        impl<const N: usize> Sub<Active<$t, N>> for $t {
            type Output = Active<$t, N>;
            #[inline(always)]
            fn sub(self, rhs: Active<$t, N>) -> Active<$t, N> {
                -rhs + self
            }
        }
        impl<const N: usize> Mul<Active<$t, N>> for $t {
            type Output = Active<$t, N>;
            #[inline(always)]
            fn mul(self, rhs: Active<$t, N>) -> Active<$t, N> {
                rhs * self
            }
        }
        impl<const N: usize> Div<Active<$t, N>> for $t {
            type Output = Active<$t, N>;
            #[inline(always)]
            fn div(self, rhs: Active<$t, N>) -> Active<$t, N> {
                Active::<$t, N>::new(self) / rhs
            }
        }
    };
}

scalar_lhs!(f32);
scalar_lhs!(f64);

macro_rules! compound {
    ($trait:ident, $method:ident, $op:tt) => {
        impl<T: Scalar, const N: usize> $trait for Active<T, N> {
            #[inline(always)]
            fn $method(&mut self, rhs: Self) {
                *self = *self $op rhs;
            }
        }
        impl<T: Scalar, const N: usize> $trait<T> for Active<T, N> {
            #[inline(always)]
            fn $method(&mut self, rhs: T) {
                *self = *self $op rhs;
            }
        }
    };
}

compound!(AddAssign, add_assign, +);
compound!(SubAssign, sub_assign, -);
compound!(MulAssign, mul_assign, *);
compound!(DivAssign, div_assign, /);

/// The remainder, which `num_traits::Num` requires of a scalar.
///
/// `a % b = a - trunc(a/b) b`, with the quotient locally constant, so the
/// derivative is the one `fmod` gives.
impl<T: Scalar, const N: usize> core::ops::Rem for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn rem(self, rhs: Self) -> Self {
        crate::functions::fmod(self, rhs)
    }
}

impl<T: Scalar, const N: usize> core::ops::Rem<T> for Active<T, N> {
    type Output = Self;
    #[inline(always)]
    fn rem(self, rhs: T) -> Self {
        crate::functions::fmod(self, Self::new(rhs))
    }
}

impl<T: Scalar, const N: usize> core::ops::RemAssign for Active<T, N> {
    #[inline(always)]
    fn rem_assign(&mut self, rhs: Self) {
        *self = *self % rhs;
    }
}
