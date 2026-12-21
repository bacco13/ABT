# The bus

A model's data is a nested struct. The bus flattens it into names and maps
each to where it sits, so anything can be read, written and differentiated
from outside without the model knowing who is asking.

```rust
#[derive(Default, BusData)]
struct Corner<M: ModelType> {
    dx: M::Value,
    n_road: RoadNormal<M>,             // nested → corners.fl.n_road.x
    velocity: [M::Value; 3],           // a vector, and velocity_1..velocity_3
    #[bus(name = "shim_x_thickness")]  // a placeholder takes the index
    shim_thickness: [M::Value; 2],
}
```

## Names

Nesting joins with a dot. A fixed array is unrolled one-based; a matrix takes
row then column. A name containing `_x` has the placeholder replaced rather
than the index appended:

| field | registers as |
|---|---|
| `velocity: [T; 3]` | `velocity` (vector), `velocity_1..velocity_3` |
| `inertia: [[T; 3]; 3]` | `inertia` (matrix), `inertia_1_1..inertia_3_3` |
| `n_x_road: [T; 4]` | `n_1_road..n_4_road` |

A vector and its unrolled scalars share storage: writing `velocity_2` is
writing `velocity[1]`.

## Handles

A name resolves to a byte offset from the start of the struct, reached
through a borrow:

```rust
let h = bus.scalar_handle("corners.fl.dy").unwrap();
*bus.at::<M>(h) += Active::new(0.5);
```

| | |
|---|---|
| through a resolved handle | 3.28 ns |
| the field written directly | 3.28 ns |
| by name, hashing each time | 22.99 ns |

The offset folds into the addressing mode, so a handle costs what the field
costs. Resolve once, keep the handle.

The C++ stores a raw pointer per name. An offset reached through a borrow is
the same arithmetic, keeps the aliasing rules checkable, and does not care
whether the struct moves.

## Missing names

Reading one gives zero; writing one is ignored. That is right for a model
reading an optional input and wrong for a person at a prompt, so the Python
bindings raise instead.
