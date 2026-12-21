//! Forward-mode automatic differentiation with a fixed number of directions.
//!
//! A port of ProdeoDiff. The type is [`Active<T, N>`]: a value and its
//! derivatives along `N` directions, held inline, generic over the scalar so
//! that `f32`, `f64` and higher-order values all work without the library
//! naming a concrete type.
//!
//! ```
//! use prodeodiff::Active;
//!
//! type AD = Active<f64, 2>;
//! let x = AD::variable(0, 3.0);
//! let y = AD::variable(1, 4.0);
//! let z = x * y;
//! assert_eq!(z.value(), 12.0);
//! assert_eq!(z.grad()[0], 4.0); // dz/dx = y
//! assert_eq!(z.grad()[1], 3.0); // dz/dy = x
//! ```

// `std`, for the floating-point maths: `sin`, `exp` and the rest live there
// rather than in `core`. A `no_std` build would need `libm`, which is a
// dependency this does not currently pay for.
#![deny(missing_debug_implementations)]

pub mod active;
pub mod expr;
pub mod functions;
#[cfg(feature = "num-traits")]
pub mod interop;
#[cfg(feature = "nalgebra")]
pub mod linear_algebra;
pub mod ops;
pub mod scalar;

pub use active::Active;
pub use scalar::Scalar;
