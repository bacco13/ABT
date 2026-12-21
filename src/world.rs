//! Contact-frame utilities; no vehicle or road model.

pub mod contact;
use prodeodiff::Scalar;

/// Rotate a planar vector, as `geometry.rotate` does.
#[inline(always)]
pub fn rotate<V>(x: V, y: V, theta: V) -> (V, V)
where
    V: Copy + Scalar,
{
    let (s, c) = (theta.sin(), theta.cos());
    (x * c - y * s, x * s + y * c)
}
