# fabrica

Models, their data bus, and the machinery around them.

```rust
#[derive(Default, BusData)]
struct Data<M: ModelType> {
    state: State<M>,
    output: Outputs<M>,
}

impl<M: ModelType> TopLevelModel<M, Data<M>> for Vehicle<M> {
    fn evaluate(&mut self) { /* equations over M::Value */ }
}

let mut model = Vehicle::<Tangent<f64, 8>>::new();
let j = model.jacobian(&outputs, &states);     // ⌈n/8⌉ evaluations
```

One model source runs on plain doubles for a real-time step and on active
values when derivatives are wanted. A port of a C++ framework; the Rust
differs where the language does, and those places are named.

## Documentation

| | |
|---|---|
| [`docs/BUS.md`](docs/BUS.md) | names, handles, what an access costs |
| [`docs/MODELS.md`](docs/MODELS.md) | model types, derivatives, colouring, the Hessian, factories |
| [`docs/CONFIGURATION.md`](docs/CONFIGURATION.md) | setups, bounds, what a run used |
| [`docs/MATH.md`](docs/MATH.md) | interpolation, polynomials, quadrature, smoothing |

## The pieces

| | |
|---|---|
| `bus` | a struct flattened to names; `#[derive(BusData)]` |
| `types` | `ModelType`, `Passive`, `Tangent` |
| `model` | `BaseModel`, `SubModel`, `TopLevelModel` and the derivative family |
| `factory` | a closed component list with metadata and aliases |
| `parser` | setups, bounds, and a record of what was used |
| `wrapper` | handles resolved once, a Runge-Kutta step, sparse Jacobians |
| `math` | interpolation, polynomials, quadrature, smoothing, Legendre |
| `logging`, `error` | a settable callback; three kinds of failure |

## Companions

The supporting crates are fetched from tagged Git releases:

```
fabrica/              this repository
prodeodiff            forward-mode AD
sparsus               sparse matrices and solvers
toy-vehicle/          a worked model on this framework
```

The dependency sources are pinned in `Cargo.toml`; no sibling checkout is
needed.

| | |
|---|---|
| `prodeodiff` | the AD type the `Tangent` model type uses |
| `sparse` | sparse matrices and solvers, over the same scalars |
| `toy-vehicle` | a worked model: 24 states, a Pacejka tyre at each corner |

## Inside this repository

| | |
|---|---|
| `src` | the framework |
| `bus-derive` | the `#[derive(BusData)]` macro |
| `bindings` | Python, through PyO3 |
| `demo` | a mass-spring-damper, small enough to check by hand |
