# Models and derivatives

## One type parameter

Everything takes the type the model computes with:

```rust
type Fast = Passive<f64>;        // plain doubles, no gradient carried
type Diff = Tangent<f64, 8>;     // forward mode, eight directions
```

`ModelType` names the value, the scalar, the direction count, and whether it
is differentiable, plus the seed/clear/read operations the framework needs. A
model's source is written once over `M::Value` and used either way.

`M::Value` is a `Scalar`, so the whole numeric surface is available without
being asked for:

```rust
fn evaluate(&mut self) {
    let d = self.bus.data_mut();
    d.output.p = d.input.a * d.input.b + d.input.c.sin();
}
```

The one thing Rust will not allow is a plain number on the left of an
operator with a generic value: write `x * 2.0`, not `2.0 * x`. In generic
code a literal needs `M::c(0.5)`, since `0.5` is an `f64` and the model's
scalar may not be.

## Derivatives

Given outputs $\mathbf{y}$ and inputs $\mathbf{x}$, seeding direction $i$ on
$x_i$ and evaluating gives one column of

$$J_{kj} = \frac{\partial y_k}{\partial x_j}$$

per direction. Inputs are seeded $N$ at a time and every output is read after
each evaluation, so a Jacobian costs

$$\left\lceil \frac{n}{N} \right\rceil \text{ evaluations}$$

whatever the number of outputs.

| call | cost |
|---|---|
| `derivative(y, x)` | 1 evaluation |
| `gradient(y, xs)` | $\lceil |xs| / N \rceil$ |
| `jacobian(ys, xs)` | $\lceil |xs| / N \rceil$ |
| `compressed_jacobian(ys, groups)` | $\lceil |\text{groups}| / N \rceil$ |
| `derivative_by_differences(ys, xs, h)` | $2|xs|$, and six figures instead of sixteen |

A passive model answers the same calls by central differences, so the call
means the same thing whichever type the model was built with.

### Colouring

Inputs that no single output depends on together can share a direction. With
a pattern declared, the wrapper colours the columns — greedy, largest degree
first — and the Jacobian costs one pass per colour rather than per input.

### The Hessian

No second-order mode is needed. A central difference of the Jacobian, which
is itself exact, gives

$$\frac{\partial^2 y_k}{\partial x_i \partial x_j} =
  \frac{J_{ki}(x + h\mathbf{e}_j) - J_{ki}(x - h\mathbf{e}_j)}{2h}$$

to $O(h^2)$, at $2n$ Jacobians. Only the upper triangle is computed; the
matrix is symmetric by construction.

## Submodels and components

A model owns its bus and evaluates itself; a submodel is handed the bus for
the duration of a call. A `factory!` declares a closed list of components with
their metadata and aliases, and generates them as one enum — dispatch by
match, as `std::variant` plus `std::visit` does, so a component's body still
inlines.
