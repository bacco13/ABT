# prodeodiff

Forward-mode automatic differentiation with a fixed number of directions.

```rust
use prodeodiff::{Active, functions::sin};

type Ad = Active<f64, 8>;

let x = Ad::variable(0, 1.3);     // seeded in direction 0
let y = Ad::variable(1, 0.7);
let z = sin(x * y) + x / y;

z.value();                        // the value
z.grad()[0];                      // dz/dx, exact
```

A value carries `N` directional derivatives alongside it, propagated by the
chain rule through every operation. `docs/THEORY.md` has the rules, the cost
model and the layout decision that matters.

Generic in the scalar and in the direction count, so `f32`, `f64` and nested
values all work and nothing names a concrete type.

## What is here

* arithmetic, comparisons on the value, and the elementary functions — 44
  operations and 48 functions, with the derivative rules written out;
* `min`, `max`, `clamp`, the rounding family (no derivative, as it should
  be), `fract` (which has one);
* `Scalar`, implemented for `f32`, `f64` and for `Active` itself, so model
  code says what it means and compiles either way.

## Features

| | |
|---|---|
| *default* | no dependencies |
| `num-traits` | `Zero`, `One`, `Num`, `Signed`, `Float`, `FromPrimitive` — the bound a sparse solver puts on its scalar |
| `nalgebra` | simba's `ComplexField` and `RealField`, and the `approx` comparisons: norms, determinants, inverses, LU, QR, Cholesky, eigenvalues |

With `nalgebra` on, a matrix of active values can be normalised, decomposed
and solved, and the derivatives come out with the answers. This is what
specialising `Eigen::NumTraits` does for the C++.

## Measuring

```
cargo bench --bench ad       # against finite differences, matched direction counts
cargo bench --bench lazy     # eager against the expression-template form
cargo bench --bench cliff    # cost per direction
```

## Where this sits

This is the differentiation; `model-framework` builds models on it, and `sparse` solves with it.

```
somewhere/
  prodeodiff/          forward-mode AD
  model-framework/   models, bus, factories, maths
  sparse/            sparse matrices and solvers
  toy-vehicle/       a worked model
```
