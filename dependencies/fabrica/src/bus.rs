//! The data bus.
//!
//! A model's data is a plain nested struct. The bus flattens it into names —
//! `chassis.corners.fl.n_road.x` — and maps each to where it sits in that
//! struct, so anything can be read, written and differentiated from outside
//! without the model knowing who is asking.
//!
//! The C++ stores a raw pointer per name. This stores a byte offset and
//! reaches it through a borrow of the struct, which costs the same single
//! addition, keeps the aliasing rules the compiler can check, and does not
//! care whether the struct moves.
//!
//! Names are built as the C++ builds them:
//!
//! * nested fields join with a dot;
//! * a fixed-size array is unrolled, one-based: `velocity_1`, `velocity_2`;
//! * a matrix takes row then column: `inertia_1_2`;
//! * a name containing `_X` has the placeholder replaced instead of the index
//!   being appended — `n_X_road` with index 2 is `n_2_road` — and a
//!   two-dimensional name may carry two placeholders, the first taking the
//!   row.

use crate::types::ModelType;
use std::collections::HashMap;

/// Where a scalar sits, as an offset in bytes from the start of the struct.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ScalarHandle(pub(crate) usize);

impl ScalarHandle {
    /// The offset, for a caller comparing or listing what a bus holds.
    pub fn offset(self) -> usize {
        self.0
    }
}

/// Where a vector sits, and how it is laid out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VectorInfo {
    pub offset: usize,
    pub rows: usize,
    /// In elements, as `Eigen::InnerStride` is.
    pub stride: usize,
}

/// Where a matrix sits, and how it is laid out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MatrixInfo {
    pub offset: usize,
    pub rows: usize,
    pub cols: usize,
    pub inner_stride: usize,
    pub outer_stride: usize,
}

/// Everything a struct exposes, by name.
#[derive(Clone, Debug, Default)]
pub struct Layout {
    pub scalars: HashMap<String, ScalarHandle>,
    pub vectors: HashMap<String, VectorInfo>,
    pub matrices: HashMap<String, MatrixInfo>,
    pub integers: HashMap<String, usize>,
    pub booleans: HashMap<String, usize>,
    pub strings: HashMap<String, usize>,
}

/// `prefix.name`, or just `name` at the top.
pub fn join(prefix: &str, name: &str) -> String {
    if prefix.is_empty() {
        name.to_string()
    } else {
        format!("{prefix}.{name}")
    }
}

/// Put a one-based index on the last token of a dotted name.
///
/// `_X` in that token is replaced; otherwise the index is appended.
pub fn index_suffix(full: &str, one_based: usize) -> String {
    let (prefix, last) = split_last(full);
    match last.find("_X") {
        Some(at) => format!("{prefix}{}_{}{}", &last[..at], one_based, &last[at + 2..]),
        None => format!("{prefix}{last}_{one_based}"),
    }
}

/// The same for two indices: the first placeholder takes the row, the second
/// the column. With one placeholder the column is appended; with none, both.
pub fn index_suffix_2d(full: &str, row: usize, col: usize) -> String {
    let (prefix, last) = split_last(full);
    match last.find("_X") {
        Some(at) => {
            let replaced = format!("{}_{}{}", &last[..at], row, &last[at + 2..]);
            match replaced.find("_X") {
                Some(at2) => format!(
                    "{prefix}{}_{}{}",
                    &replaced[..at2],
                    col,
                    &replaced[at2 + 2..]
                ),
                None => format!("{prefix}{replaced}_{col}"),
            }
        }
        None => format!("{prefix}{last}_{row}_{col}"),
    }
}

fn split_last(full: &str) -> (String, &str) {
    match full.rfind('.') {
        Some(dot) => (full[..=dot].to_string(), &full[dot + 1..]),
        None => (String::new(), full),
    }
}

/// A field that can put itself on the bus.
///
/// Implemented for the scalar, for fixed arrays of it, for the plain types,
/// and for any struct that derives [`BusData`] — so a field's kind decides
/// how it is registered, with no runtime dispatch and no attributes to keep
/// in step.
pub trait Register<M: ModelType> {
    /// Add this field, at `offset` bytes from the start of the root struct.
    fn register(name: &str, offset: usize, layout: &mut Layout);
}

/// A number that sits on the bus as a single value.
///
/// The marker exists so the three impls below can be written once each,
/// over any such number: a blanket impl for `M::Value` alone would collide
/// with the array ones, since an associated type could itself be an array.
pub trait BusScalar: Copy {}

impl BusScalar for f32 {}
impl BusScalar for f64 {}
impl<T: prodeodiff::Scalar, const N: usize> BusScalar for prodeodiff::Active<T, N> {}

impl<M: ModelType, V: BusScalar> Register<M> for V {
    fn register(name: &str, offset: usize, layout: &mut Layout) {
        layout.scalars.insert(name.to_string(), ScalarHandle(offset));
    }
}

/// A fixed array is both a vector and its own unrolled scalars, exactly as
/// the C++ registers it: `velocity` as a vector, and `velocity_1`.. as
/// scalars into the same storage.
impl<M: ModelType, V: BusScalar, const K: usize> Register<M> for [V; K] {
    fn register(name: &str, offset: usize, layout: &mut Layout) {
        layout
            .vectors
            .insert(name.to_string(), VectorInfo { offset, rows: K, stride: 1 });
        let size = core::mem::size_of::<V>();
        for i in 0..K {
            layout
                .scalars
                .insert(index_suffix(name, i + 1), ScalarHandle(offset + i * size));
        }
    }
}

/// A fixed matrix, row-major as Rust lays out nested arrays.
impl<M: ModelType, V: BusScalar, const R: usize, const C: usize> Register<M> for [[V; C]; R] {
    fn register(name: &str, offset: usize, layout: &mut Layout) {
        layout.matrices.insert(
            name.to_string(),
            MatrixInfo { offset, rows: R, cols: C, inner_stride: 1, outer_stride: C },
        );
        let size = core::mem::size_of::<V>();
        for r in 0..R {
            for c in 0..C {
                layout.scalars.insert(
                    index_suffix_2d(name, r + 1, c + 1),
                    ScalarHandle(offset + (r * C + c) * size),
                );
            }
        }
    }
}

macro_rules! plain {
    ($t:ty, $field:ident) => {
        impl<M: ModelType> Register<M> for $t {
            fn register(name: &str, offset: usize, layout: &mut Layout) {
                layout.$field.insert(name.to_string(), offset);
            }
        }
    };
}

plain!(i32, integers);
plain!(bool, booleans);
plain!(String, strings);

/// A struct whose fields are on the bus.
///
/// Derived, never written by hand.
pub trait BusData<M: ModelType>: Sized {
    /// Register every field, under `prefix`, at `base` bytes from the root.
    fn register_fields(prefix: &str, base: usize, layout: &mut Layout);

    /// The whole flattened layout of this struct.
    fn layout() -> Layout {
        let mut layout = Layout::default();
        Self::register_fields("", 0, &mut layout);
        layout
    }
}

// A nested struct registers its own fields under the joined name. That impl
// is emitted by the derive rather than written here as a blanket one: a
// blanket `impl<B: BusData> Register for B` would collide with the impls
// above, since the compiler cannot know that `Active` will never implement
// `BusData`.

/// A model's data, with its names resolved.
///
/// One bus per model instance: nothing here is shared between instances, so
/// there is no interior mutability and no synchronisation.
#[derive(Debug)]
pub struct Bus<B> {
    data: B,
    layout: Layout,
}

impl<B> Bus<B> {
    /// The flattened names and where they live.
    pub fn layout(&self) -> &Layout {
        &self.layout
    }

    /// The data itself, for a model that wants its own fields directly.
    pub fn data(&self) -> &B {
        &self.data
    }

    pub fn data_mut(&mut self) -> &mut B {
        &mut self.data
    }

    pub fn into_data(self) -> B {
        self.data
    }
}

impl<B> Bus<B> {
    /// Resolve a name once and keep the handle: name lookup is a hash, a
    /// handle is an addition.
    pub fn scalar_handle(&self, name: &str) -> Option<ScalarHandle> {
        self.layout.scalars.get(name).copied()
    }

    /// Read through a handle.
    ///
    /// # Safety of the offset
    ///
    /// The handle came from this struct's own layout, computed from its field
    /// offsets, so the address is inside `self.data` and correctly typed and
    /// aligned. The borrow is what keeps the access sound; the offset only
    /// says where to look.
    pub fn get<M: ModelType>(&self, handle: ScalarHandle) -> M::Value
    where
        B: BusData<M>,
    {
        unsafe {
            let base = (&self.data as *const B).cast::<u8>();
            *base.add(handle.0).cast::<M::Value>()
        }
    }

    /// Write through a handle.
    pub fn set<M: ModelType>(&mut self, handle: ScalarHandle, value: M::Value)
    where
        B: BusData<M>,
    {
        unsafe {
            let base = (&mut self.data as *mut B).cast::<u8>();
            *base.add(handle.0).cast::<M::Value>() = value;
        }
    }

    /// A borrow of the value a handle points at, for a model that wants to
    /// accumulate into it.
    pub fn at<M: ModelType>(&mut self, handle: ScalarHandle) -> &mut M::Value
    where
        B: BusData<M>,
    {
        unsafe {
            let base = (&mut self.data as *mut B).cast::<u8>();
            &mut *base.add(handle.0).cast::<M::Value>()
        }
    }

    /// Read by name. Missing names give zero, as `GetScalar` does.
    pub fn get_scalar<M: ModelType>(&self, name: &str) -> M::Value
    where
        B: BusData<M>,
    {
        match self.layout.scalars.get(name) {
            Some(h) => self.get::<M>(*h),
            None => M::constant(<M::Scalar as prodeodiff::Scalar>::ZERO),
        }
    }

    /// Write by name. Missing names are ignored, as `SetScalar` does.
    pub fn set_scalar<M: ModelType>(&mut self, name: &str, value: M::Value)
    where
        B: BusData<M>,
    {
        if let Some(h) = self.layout.scalars.get(name).copied() {
            self.set::<M>(h, value);
        }
    }

    /// Read a vector by name.
    pub fn get_vector<M: ModelType>(&self, name: &str) -> Vec<M::Value>
    where
        B: BusData<M>,
    {
        let Some(info) = self.layout.vectors.get(name) else {
            return Vec::new();
        };
        let size = core::mem::size_of::<M::Value>();
        (0..info.rows)
            .map(|i| self.get::<M>(ScalarHandle(info.offset + i * info.stride * size)))
            .collect()
    }

    /// Write a vector by name; a shorter value writes what it has.
    pub fn set_vector<M: ModelType>(&mut self, name: &str, value: &[M::Value])
    where
        B: BusData<M>,
    {
        let Some(info) = self.layout.vectors.get(name).copied() else {
            return;
        };
        let size = core::mem::size_of::<M::Value>();
        for (i, v) in value.iter().take(info.rows).enumerate() {
            self.set::<M>(ScalarHandle(info.offset + i * info.stride * size), *v);
        }
    }

    /// Read a matrix by name, row by row.
    pub fn get_matrix<M: ModelType>(&self, name: &str) -> Vec<Vec<M::Value>>
    where
        B: BusData<M>,
    {
        let Some(info) = self.layout.matrices.get(name).copied() else {
            return Vec::new();
        };
        let size = core::mem::size_of::<M::Value>();
        (0..info.rows)
            .map(|r| {
                (0..info.cols)
                    .map(|c| {
                        let at = info.offset
                            + (r * info.outer_stride + c * info.inner_stride) * size;
                        self.get::<M>(ScalarHandle(at))
                    })
                    .collect()
            })
            .collect()
    }

    /// Whether a name is on the bus at all.
    pub fn has(&self, name: &str) -> bool {
        self.layout.scalars.contains_key(name)
            || self.layout.vectors.contains_key(name)
            || self.layout.matrices.contains_key(name)
            || self.layout.integers.contains_key(name)
            || self.layout.booleans.contains_key(name)
            || self.layout.strings.contains_key(name)
    }

    /// Every scalar name, sorted — for a caller listing what a model exposes.
    pub fn scalar_names(&self) -> Vec<&str> {
        let mut names: Vec<&str> = self.layout.scalars.keys().map(String::as_str).collect();
        names.sort_unstable();
        names
    }
}

impl<B> Bus<B> {
    /// Build a bus over a model's data.
    pub fn new<M: ModelType>(data: B) -> Self
    where
        B: BusData<M>,
    {
        Self { layout: B::layout(), data }
    }
}
