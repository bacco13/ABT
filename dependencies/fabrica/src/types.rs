//! The type a model computes with.
//!
//! In the C++ everything is templated on one type — `double` for a real-time
//! run, `ActiveFloatingPoint<double, 8>` when derivatives are wanted — and
//! `DifferentiableValueType<T>` says what that type can do: its scalar, its
//! number of directions, and whether it is differentiable at all. The same
//! model source then compiles either way.
//!
//! This is that bundle. A model's data structures take one parameter, `M:
//! ModelType`, and use `M::Value` for every number:
//!
//! ```ignore
//! #[derive(Default, BusData)]
//! struct Corner<M: ModelType> {
//!     dx: M::Value,
//!     n_road: RoadNormal<M>,
//! }
//!
//! type FastCorner = Corner<Passive<f64>>;         // plain doubles
//! type DiffCorner = Corner<Tangent<f64, 8>>;      // eight directions
//! ```

use core::fmt::Debug;
use prodeodiff::{Active, Scalar};

/// What a model computes with.
///
/// The operations here are the ones the framework needs of a number in order
/// to differentiate through a bus. A passive type implements them as no-ops
/// and reports zero derivatives, which is what makes the same model source
/// run at full speed with no gradient carried.
pub trait ModelType: Copy + Debug + Default + 'static {
    /// The number stored in a model's data structures.
    ///
    /// It is a [`Scalar`], so a model has the arithmetic, the comparisons and
    /// every elementary function without asking for them: model code is
    /// equations, not trait bounds. It also mixes with plain numbers of its
    /// own scalar type, so `x * 2.0` means what it looks like.
    type Value: Copy
        + Debug
        + Default
        + Scalar
        + crate::bus::BusScalar
        + core::ops::Add<Self::Scalar, Output = Self::Value>
        + core::ops::Sub<Self::Scalar, Output = Self::Value>
        + core::ops::Mul<Self::Scalar, Output = Self::Value>
        + core::ops::Div<Self::Scalar, Output = Self::Value>;

    /// The underlying floating-point type.
    type Scalar: Scalar;

    /// How many directions a single evaluation carries.
    const DIRECTIONS: usize;

    /// Whether a derivative can be had by seeding rather than by differences.
    const DIFFERENTIABLE: bool;

    /// A value with no derivative.
    fn constant(value: Self::Scalar) -> Self::Value;

    /// A literal, as a value of this model's type.
    ///
    /// Rust types `0.5` as `f64`, which is not necessarily a model's scalar,
    /// so generic model code says `M::c(0.5)` where the C++ writes `0.5` and
    /// lets the implicit conversion happen. A model written for one concrete
    /// type needs neither.
    #[inline(always)]
    fn c(value: f64) -> Self::Value {
        Self::constant(<Self::Scalar as Scalar>::from_f64(value))
    }

    /// The value itself.
    fn value(v: Self::Value) -> Self::Scalar;

    /// Set the value, leaving any derivative alone.
    fn set_value(v: &mut Self::Value, value: Self::Scalar);

    /// Seed one direction, so that a derivative with respect to this value
    /// comes back in that slot.
    fn seed(v: &mut Self::Value, direction: usize);

    /// Clear every direction.
    fn clear(v: &mut Self::Value);

    /// The derivative carried in one direction; zero for a passive type.
    fn derivative(v: Self::Value, direction: usize) -> Self::Scalar;
}

/// A plain floating-point run: no derivatives, no gradient carried.
///
/// This is what a real-time model uses, and it is the reason the framework is
/// written against `ModelType` rather than against an active type.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Passive<T>(core::marker::PhantomData<T>);

impl<T: Scalar + Default + Debug + crate::bus::BusScalar + 'static> ModelType for Passive<T> {
    type Value = T;
    type Scalar = T;
    const DIRECTIONS: usize = 0;
    const DIFFERENTIABLE: bool = false;

    #[inline(always)]
    fn constant(value: T) -> T {
        value
    }
    #[inline(always)]
    fn value(v: T) -> T {
        v
    }
    #[inline(always)]
    fn set_value(v: &mut T, value: T) {
        *v = value;
    }
    /// Nothing to seed: a passive run has no directions.
    #[inline(always)]
    fn seed(_v: &mut T, _direction: usize) {}
    #[inline(always)]
    fn clear(_v: &mut T) {}
    #[inline(always)]
    fn derivative(_v: T, _direction: usize) -> T {
        T::ZERO
    }
}

/// Forward mode with `N` directions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tangent<T, const N: usize>(core::marker::PhantomData<T>);

impl<T: Scalar + Default + Debug + crate::bus::BusScalar + 'static, const N: usize> ModelType
    for Tangent<T, N>
{
    type Value = Active<T, N>;
    type Scalar = T;
    const DIRECTIONS: usize = N;
    const DIFFERENTIABLE: bool = true;

    #[inline(always)]
    fn constant(value: T) -> Active<T, N> {
        Active::new(value)
    }
    #[inline(always)]
    fn value(v: Active<T, N>) -> T {
        v.value()
    }
    #[inline(always)]
    fn set_value(v: &mut Active<T, N>, value: T) {
        *v.value_mut() = value;
    }
    #[inline(always)]
    fn seed(v: &mut Active<T, N>, direction: usize) {
        if direction < N {
            v.grad_mut()[direction] = T::ONE;
        }
    }
    #[inline(always)]
    fn clear(v: &mut Active<T, N>) {
        for g in v.grad_mut().iter_mut() {
            *g = T::ZERO;
        }
    }
    #[inline(always)]
    fn derivative(v: Active<T, N>, direction: usize) -> T {
        if direction < N {
            v.grad()[direction]
        } else {
            T::ZERO
        }
    }
}
