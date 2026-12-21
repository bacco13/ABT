# Forward mode

A value and its sensitivities are carried together. Where a program computes
$y = f(x)$, this computes the pair

$$(y, \dot{y}) \quad\text{with}\quad \dot{y} = \frac{\partial f}{\partial x}\,\dot{x}$$

and every operation is overloaded to propagate the second component by the
chain rule. With $N$ directions seeded at once, $\dot{x} \in \mathbb{R}^N$ and
each value carries a row of the Jacobian-vector products

$$\dot{\mathbf{y}} = \mathbf{J}\dot{\mathbf{X}}, \qquad
\dot{\mathbf{X}} \in \mathbb{R}^{n \times N}.$$

Seeding $\dot{\mathbf{X}} = \mathbf{I}$ in blocks of $N$ gives the whole
Jacobian in $\lceil n/N \rceil$ passes.

## The rules

For $u, v$ active and $c$ constant:

| | value | derivative |
|---|---|---|
| $u + v$ | $u + v$ | $\dot{u} + \dot{v}$ |
| $uv$ | $uv$ | $\dot{u}v + u\dot{v}$ |
| $u/v$ | $u/v$ | $(\dot{u} - (u/v)\dot{v})/v$ |
| $g(u)$ | $g(u)$ | $g'(u)\,\dot{u}$ |

The quotient is written with one division rather than two, which is both
quicker and better conditioned.

## Accuracy

The derivative is exact to machine precision: no step size, no truncation.
Against a central difference with step $h$, whose error is
$O(h^2) + O(\varepsilon/h)$ and is best at $h \sim \varepsilon^{1/3}$ — about
six significant figures where this gives sixteen.

## Cost

One pass with $N$ directions costs roughly

$$T_{\text{AD}} \approx T_{\text{scalar}}\,(1 + \alpha N)$$

where $\alpha$ is the fraction of the work that is arithmetic on the
gradient; the scalar part — the transcendentals, the loads, the branches — is
done once. A finite difference instead repeats everything:

$$T_{\text{FD}} \approx (N + 1)\,T_{\text{scalar}}.$$

Measured on a model-shaped kernel, the ratio $T_{\text{FD}}/T_{\text{AD}}$ is
1.1 at $N = 1$, 2.8 at $N = 8$ and 4.8 at $N = 16$.

## Layout

```rust
#[repr(C)]
pub struct Active<T, const N: usize> {
    grad: [T; N],
    value: T,
}
```

The gradient comes first, and it matters more than anything else measured
here. With the value first the gradient starts at byte offset 8, every vector
load of it straddles the lanes, and the compiler emits permutes to reorder
them — seven in an eight-term sum of squares. Moving it to offset 0 took that
kernel from 30.3 ns to 4.19 ns at $N = 8$.

## Eager, not lazy

The C++ original uses expression templates: $\sin(ab)$ builds a tree and
evaluates it once, so no temporary gradient is materialised. The same
structure exists here (`expr`) and is **slower** — 0.67 to 0.96 times the
eager form across $N$. LLVM already fuses the eager operations over
fixed-size arrays; the tree only adds the cost of carrying partials through a
deeper type. This is the one place the port differs in kind from the C++,
where the templates are load-bearing because the compiler will not do it.
