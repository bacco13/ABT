//! Expressions, evaluated once.
//!
//! The eager form makes one pass over the gradient for every operation, with
//! a temporary array each time: `sin(a*b)` writes `N` derivatives for the
//! product, reads them back, and writes `N` more. This is what expression
//! templates exist to remove, and the saving is the same in Rust.
//!
//! An expression is a tree of nodes, each holding its operands by value. A
//! node's value and its local partial derivatives are computed as the tree is
//! built — once, bottom up, so a `sin` costs one sine and one cosine however
//! many directions there are. The gradient is then taken one component at a
//! time, each walking the whole tree in registers:
//!
//! ```text
//!     d(i):  the i-th component of this node's derivative
//! ```
//!
//! so materialising is a single pass of `N` components with no array
//! traffic in between. This is what Eigen's lazy vector expressions do for
//! the C++: `x.grad() * dg` never becomes a temporary.

use crate::active::Active;
use crate::scalar::Scalar;

/// A node of an expression tree.
pub trait Expr<T: Scalar, const N: usize>: Copy {
    /// The value, computed when the node was built.
    fn value(&self) -> T;

    /// The `i`-th component of this node's gradient.
    fn d(&self, i: usize) -> T;

    /// Evaluate into a concrete value and gradient: one pass, `N` components.
    #[inline(always)]
    fn eval(&self) -> Active<T, N> {
        Active::with_grad(self.value(), core::array::from_fn(|i| self.d(i)))
    }
}

/// A leaf: a value that already carries its gradient.
impl<T: Scalar, const N: usize> Expr<T, N> for Active<T, N> {
    #[inline(always)]
    fn value(&self) -> T {
        Active::value(self)
    }

    #[inline(always)]
    fn d(&self, i: usize) -> T {
        Active::grad(self)[i]
    }
}

/// A value entering an expression.
///
/// `Active`'s own operators are eager, so a leaf is wrapped to say that what
/// follows should be built as a tree and evaluated once. In C++ the same
/// distinction is made by `auto` against a declared type: `auto c = a * b`
/// keeps the expression, `ActiveFloatingPoint c = a * b` materialises it.
#[derive(Clone, Copy, Debug)]
pub struct Leaf<T: Scalar, const N: usize>(pub Active<T, N>);

impl<T: Scalar, const N: usize> Expr<T, N> for Leaf<T, N> {
    #[inline(always)]
    fn value(&self) -> T {
        self.0.value()
    }
    #[inline(always)]
    fn d(&self, i: usize) -> T {
        self.0.grad()[i]
    }
}

/// A constant: no gradient, so nothing to accumulate.
#[derive(Clone, Copy, Debug)]
pub struct Const<T: Scalar>(pub T);

impl<T: Scalar, const N: usize> Expr<T, N> for Const<T> {
    #[inline(always)]
    fn value(&self) -> T {
        self.0
    }
    #[inline(always)]
    fn d(&self, _i: usize) -> T {
        T::ZERO
    }
}

// ---- binary nodes --------------------------------------------------------

/// Every node stores its value at construction, so building the tree costs
/// one evaluation of the function and the gradient pass costs one traversal.
macro_rules! binary {
    ($name:ident, $value:expr, $da:expr, $db:expr) => {
        /// The direction count is part of the node's type, as `N` is part of
        /// `ActiveFloatingPoint<T, N>` in the C++: without it the impls below
        /// could not constrain it.
        /// The value and both partial derivatives are computed once, when the
        /// node is built; taking a gradient component then costs two
        /// multiplies and an add, whatever the operation was.
        #[derive(Clone, Copy, Debug)]
        pub struct $name<T: Scalar, const N: usize, A, B> {
            a: A,
            b: B,
            value: T,
            da: T,
            db: T,
        }

        impl<T: Scalar, const N: usize, A: Expr<T, N>, B: Expr<T, N>> $name<T, N, A, B> {
            #[inline(always)]
            pub fn new(a: A, b: B) -> Self {
                let f: fn(T, T) -> T = $value;
                let (av, bv) = (a.value(), b.value());
                let value = f(av, bv);
                let da: fn(T, T, T) -> T = $da;
                let db: fn(T, T, T) -> T = $db;
                Self { a, b, value, da: da(av, bv, value), db: db(av, bv, value) }
            }
        }

        impl<T: Scalar, const N: usize, A: Expr<T, N>, B: Expr<T, N>> Expr<T, N>
            for $name<T, N, A, B>
        {
            #[inline(always)]
            fn value(&self) -> T {
                self.value
            }

            #[inline(always)]
            fn d(&self, i: usize) -> T {
                self.da * self.a.d(i) + self.db * self.b.d(i)
            }
        }
    };
}

binary!(Sum, |a, b| a + b, |_a, _b, _v| T::ONE, |_a, _b, _v| T::ONE);
binary!(Difference, |a, b| a - b, |_a, _b, _v| T::ONE, |_a, _b, _v| -T::ONE);
binary!(Product, |a, b| a * b, |_a, b, _v| b, |a, _b, _v| a);
binary!(Quotient, |a, b| a / b, |_a, b, _v| T::ONE / b, |_a, b, v| -v / b);

// ---- unary nodes ---------------------------------------------------------

macro_rules! unary {
    ($name:ident, $value:expr, $derivative:expr) => {
        /// As above: the transcendental and its derivative are evaluated once
        /// when the node is built, not once per direction.
        #[derive(Clone, Copy, Debug)]
        pub struct $name<T: Scalar, const N: usize, A> {
            a: A,
            value: T,
            da: T,
        }

        impl<T: Scalar, const N: usize, A: Expr<T, N>> $name<T, N, A> {
            #[inline(always)]
            pub fn new(a: A) -> Self {
                let f: fn(T) -> T = $value;
                let av = a.value();
                let value = f(av);
                let d: fn(T, T) -> T = $derivative;
                Self { a, value, da: d(av, value) }
            }
        }

        impl<T: Scalar, const N: usize, A: Expr<T, N>> Expr<T, N> for $name<T, N, A> {
            #[inline(always)]
            fn value(&self) -> T {
                self.value
            }

            #[inline(always)]
            fn d(&self, i: usize) -> T {
                self.da * self.a.d(i)
            }
        }
    };
}

unary!(Negate, |a| -a, |_a, _v| -T::ONE);
unary!(Sin, |a| a.sin(), |a, _v| a.cos());
unary!(Cos, |a| a.cos(), |a, _v| -a.sin());
unary!(Tan, |a| a.tan(), |a, _v| {
    let c = a.cos();
    T::ONE / (c * c)
});
unary!(Exp, |a| a.exp(), |_a, v| v);
unary!(Log, |a| a.ln(), |a, _v| T::ONE / a);
unary!(Sqrt, |a| a.sqrt(), |_a, v| T::from_f64(0.5) / v);
unary!(Abs, |a| a.abs(), |a, _v| a.signum());
unary!(Tanh, |a| a.tanh(), |_a, v| T::ONE - v * v);

// ---- operators -----------------------------------------------------------

/// Rust cannot implement an operator for every type that satisfies a trait —
/// the impl would be for a type parameter, which coherence forbids — so each
/// node type gets its own, from one macro.
macro_rules! operators {
    ($($node:ident<$($param:ident),*>),* $(,)?) => {
        $(
            impl<T: Scalar, const N: usize, $($param,)* Rhs> core::ops::Add<Rhs>
                for $node<T, N, $($param),*>
            where
                $($param: Expr<T, N>,)*
                Rhs: Expr<T, N>,
                Self: Expr<T, N>,
            {
                type Output = Sum<T, N, Self, Rhs>;
                #[inline(always)]
                fn add(self, rhs: Rhs) -> Self::Output {
                    Sum::new(self, rhs)
                }
            }

            impl<T: Scalar, const N: usize, $($param,)* Rhs> core::ops::Sub<Rhs>
                for $node<T, N, $($param),*>
            where
                $($param: Expr<T, N>,)*
                Rhs: Expr<T, N>,
                Self: Expr<T, N>,
            {
                type Output = Difference<T, N, Self, Rhs>;
                #[inline(always)]
                fn sub(self, rhs: Rhs) -> Self::Output {
                    Difference::new(self, rhs)
                }
            }

            impl<T: Scalar, const N: usize, $($param,)* Rhs> core::ops::Mul<Rhs>
                for $node<T, N, $($param),*>
            where
                $($param: Expr<T, N>,)*
                Rhs: Expr<T, N>,
                Self: Expr<T, N>,
            {
                type Output = Product<T, N, Self, Rhs>;
                #[inline(always)]
                fn mul(self, rhs: Rhs) -> Self::Output {
                    Product::new(self, rhs)
                }
            }

            impl<T: Scalar, const N: usize, $($param,)* Rhs> core::ops::Div<Rhs>
                for $node<T, N, $($param),*>
            where
                $($param: Expr<T, N>,)*
                Rhs: Expr<T, N>,
                Self: Expr<T, N>,
            {
                type Output = Quotient<T, N, Self, Rhs>;
                #[inline(always)]
                fn div(self, rhs: Rhs) -> Self::Output {
                    Quotient::new(self, rhs)
                }
            }

            impl<T: Scalar, const N: usize, $($param,)*> core::ops::Neg
                for $node<T, N, $($param),*>
            where
                $($param: Expr<T, N>,)*
                Self: Expr<T, N>,
            {
                type Output = Negate<T, N, Self>;
                #[inline(always)]
                fn neg(self) -> Self::Output {
                    Negate::new(self)
                }
            }
        )*
    };
}

operators!(
    Leaf<>,
    Sum<A, B>,
    Difference<A, B>,
    Product<A, B>,
    Quotient<A, B>,
    Negate<A>,
    Sin<A>,
    Cos<A>,
    Tan<A>,
    Exp<A>,
    Log<A>,
    Sqrt<A>,
    Abs<A>,
    Tanh<A>,
);

// ---- the functions, over expressions ------------------------------------

macro_rules! function {
    ($name:ident, $node:ident) => {
        #[inline(always)]
        pub fn $name<T: Scalar, const N: usize, A: Expr<T, N>>(a: A) -> $node<T, N, A> {
            $node::new(a)
        }
    };
}

function!(sin, Sin);
function!(cos, Cos);
function!(tan, Tan);
function!(exp, Exp);
function!(log, Log);
function!(sqrt, Sqrt);
function!(abs, Abs);
function!(tanh, Tanh);

/// The leaf needs the operators too, so an expression can start from a
/// value. `Active`'s own eager operators stay where they are; these apply
/// when the other side is an expression node.
///
/// Start an expression from a value that carries a gradient.
#[inline(always)]
pub fn var<T: Scalar, const N: usize>(a: Active<T, N>) -> Leaf<T, N> {
    Leaf(a)
}
