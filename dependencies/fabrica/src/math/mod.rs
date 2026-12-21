//! The mathematics a model reaches for: interpolation, polynomials, and the
//! helpers around them.
//!
//! A port of `interpolants.hpp` and `helpers.hpp`. Everything here evaluates
//! generically in its argument, so the same table or polynomial serves a
//! plain-double run and a differentiated one, with derivatives coming out of
//! the second without the table knowing.

pub mod helpers;
pub mod optimise;
pub mod smooth;
pub mod interpolant;
pub mod legendre;
pub mod polynomial;
pub mod surface;
pub mod volume;

pub use optimise::minimise;
pub use helpers::{
    cumulative_rectangle, cumulative_simpson, cumulative_trapezoid, diff, gradient, gradient_at,
    gradient_n, interp, is_regularly_spaced, legendre_quadrature, partial_x, partial_y, rectangle,
    rectangle_weights, second_gradient, simpson, simpson_weights, transform_quadrature_interval,
    trapezoid, trapezoid_weights, zero_crossings,
};
pub use interpolant::{CubicSpline, Linear, Pchip};
pub use legendre::{legendre_gauss_lobatto, legendre_gauss_radau, LegendreBarycentric, NodeType};
pub use polynomial::{
    EvenPolynomial, OneDimensionalPolynomial, SparsePolynomial, Term, TwoDimensionalPolynomial,
};
pub use surface::{GridFit, Surface};
pub use volume::{Multilinear, Volume};
