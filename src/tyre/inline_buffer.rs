//! Inline scratch space for the common rib and panel counts.
use std::ops::{Deref, DerefMut};

pub(super) enum InlineBuffer<T, const N: usize> {
    Inline { values: [T; N], len: usize },
    Heap(Vec<T>),
}

impl<T: Copy, const N: usize> InlineBuffer<T, N> {
    pub(super) fn new(fill: T) -> Self {
        Self::Inline {
            values: [fill; N],
            len: 0,
        }
    }

    pub(super) fn filled(len: usize, fill: T) -> Self {
        if len <= N {
            Self::Inline {
                values: [fill; N],
                len,
            }
        } else {
            Self::Heap(vec![fill; len])
        }
    }

    pub(super) fn push(&mut self, value: T) {
        match self {
            Self::Inline { values, len } if *len < N => {
                values[*len] = value;
                *len += 1;
            }
            Self::Inline { values, len } => {
                let mut heap = Vec::with_capacity(2 * N);
                heap.extend_from_slice(&values[..*len]);
                heap.push(value);
                *self = Self::Heap(heap);
            }
            Self::Heap(values) => values.push(value),
        }
    }

    pub(super) fn clear(&mut self) {
        match self {
            Self::Inline { len, .. } => *len = 0,
            Self::Heap(values) => values.clear(),
        }
    }

    pub(super) fn remove(&mut self, index: usize) -> T {
        match self {
            Self::Inline { values, len } => {
                let result = values[..*len][index];
                values.copy_within(index + 1..*len, index);
                *len -= 1;
                result
            }
            Self::Heap(values) => values.remove(index),
        }
    }

    pub(super) fn extend(&mut self, values: impl IntoIterator<Item = T>) {
        for value in values {
            self.push(value);
        }
    }
}

impl<T, const N: usize> Deref for InlineBuffer<T, N> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        match self {
            Self::Inline { values, len } => &values[..*len],
            Self::Heap(values) => values,
        }
    }
}

impl<T, const N: usize> DerefMut for InlineBuffer<T, N> {
    fn deref_mut(&mut self) -> &mut [T] {
        match self {
            Self::Inline { values, len } => &mut values[..*len],
            Self::Heap(values) => values,
        }
    }
}
