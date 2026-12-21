use crate::tyre::inline_buffer::InlineBuffer;
use prodeodiff::Scalar;
use std::ops::{Index, IndexMut};

const INLINE_RIBS: usize = 8;
pub(super) type RibBuffer<T> = InlineBuffer<T, INLINE_RIBS>;

pub(super) struct RibMatrix<V> {
    values: InlineBuffer<V, { INLINE_RIBS * INLINE_RIBS }>,
    size: usize,
}

impl<V: Scalar> RibMatrix<V> {
    pub(super) fn zero(size: usize) -> Self {
        Self {
            values: InlineBuffer::filled(size * size, V::ZERO),
            size,
        }
    }

    pub(super) fn len(&self) -> usize {
        self.size
    }

    pub(super) fn rows(&self) -> impl Iterator<Item = &[V]> {
        self.values.chunks_exact(self.size.max(1))
    }

    pub(super) fn rows_mut(&mut self) -> impl Iterator<Item = &mut [V]> {
        self.values.chunks_exact_mut(self.size.max(1))
    }

    pub(super) fn map<W: Scalar>(&self, f: impl Fn(V) -> W) -> RibMatrix<W> {
        let mut result = RibMatrix::zero(self.size);
        for (dst, &src) in result.values.iter_mut().zip(self.values.iter()) {
            *dst = f(src);
        }
        result
    }

    // The active order defines the leading block; rows beyond it are scratch.
    pub(super) fn factor_active(
        &mut self,
        matrix: &Self,
        active: &[usize],
        ridge: V,
    ) -> Option<()> {
        for (i, &source_i) in active.iter().enumerate() {
            for (j, &source_j) in active[..=i].iter().enumerate() {
                let sum = self[i][..j]
                    .iter()
                    .zip(&self[j][..j])
                    .fold(V::ZERO, |sum, (&a, &b)| sum + a * b);
                if i == j {
                    let pivot = matrix[source_i][source_i] + ridge - sum;
                    if !pivot.is_finite() || pivot <= V::ZERO {
                        return None;
                    }
                    self[i][j] = pivot.sqrt();
                } else {
                    self[i][j] = (matrix[source_i][source_j] - sum) / self[j][j];
                }
            }
        }
        Some(())
    }

    pub(super) fn solve_in_place(&self, x: &mut [V]) {
        for i in 0..x.len() {
            let sum = self[i][..i]
                .iter()
                .zip(&x[..i])
                .fold(V::ZERO, |sum, (&a, &b)| sum + a * b);
            x[i] = (x[i] - sum) / self[i][i];
        }
        for i in (0..x.len()).rev() {
            let sum = (i + 1..x.len()).fold(V::ZERO, |sum, j| sum + self[j][i] * x[j]);
            x[i] = (x[i] - sum) / self[i][i];
        }
    }
}

impl<V> Index<usize> for RibMatrix<V> {
    type Output = [V];

    fn index(&self, index: usize) -> &[V] {
        let start = index * self.size;
        &self.values[start..start + self.size]
    }
}

impl<V> IndexMut<usize> for RibMatrix<V> {
    fn index_mut(&mut self, index: usize) -> &mut [V] {
        let start = index * self.size;
        &mut self.values[start..start + self.size]
    }
}
