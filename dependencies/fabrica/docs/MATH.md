# The maths

Everything here evaluates generically in its argument: one table serves a
plain run and a differentiated one, and in the second the derivative falls out
of the evaluation.

## Interpolation

| | |
|---|---|
| `Linear` | straight lines; `roots()` finds the crossings |
| `CubicSpline` | natural: $C^2$, with $f''$ vanishing at both ends |
| `Pchip` | $C^1$ and shape-preserving: the slope is flat where the data turn |
| `Surface` | bicubic or shape-preserving over a grid |
| `Volume` | tricubic Hermite over three axes |
| `Multilinear` | any number of axes, blending $2^N$ corners |

The spline solves the tridiagonal system

$$h_{i-1}m_{i-1} + 2(h_{i-1}+h_i)m_i + h_i m_{i+1}
  = 6\left(\frac{\Delta_i}{h_i} - \frac{\Delta_{i-1}}{h_{i-1}}\right)$$

by the Thomas algorithm, $O(n)$. PCHIP sets

$$m_i = \frac{(h_{i-1}+h_i)\,\delta_{i-1}\delta_i}
             {h_{i-1}\delta_i + h_i\delta_{i-1}}
  \quad\text{where } \delta_{i-1}\delta_i > 0, \qquad m_i = 0 \text{ otherwise,}$$

which is what stops the overshoot: a monotone table stays monotone.

A surface cell carries $\mathbf{C} = \mathbf{B}\mathbf{P}\mathbf{B}^{\mathsf{T}}$
with $\mathbf{P}$ the values and derivatives at its four corners, so
evaluation is $\mathbf{u}\mathbf{C}\mathbf{v}^{\mathsf{T}}$ with
$\mathbf{u} = [1, t, t^2, t^3]$.

Outside a table the interval is clamped and its polynomial still used, so
evaluation extrapolates rather than failing.

## Polynomials

Ascending coefficients, Horner from the top, derivative coefficients formed
once at construction so $p'$ costs what $p$ costs.

| | |
|---|---|
| `OneDimensionalPolynomial` | $p$, $p'$, $p''$ |
| `TwoDimensionalPolynomial` | $p$, $p_x$, $p_y$, $p_{xx}$, $p_{xy}$, $p_{yy}$ |
| `EvenPolynomial` | only even powers, so evenness is exact |
| `SparsePolynomial` | only the terms a fit produced |

A dense fit in six variables to degree five is $6^6 = 46{,}656$ coefficients,
nearly all zero. The sparse form sorts its terms at construction into
constant, linear, single-power and general, because the first three are most
of a real fit and far cheaper to evaluate.

## Quadrature and differentiation

| | exact for | notes |
|---|---|---|
| `rectangle` | constants | left endpoints |
| `trapezoid` | lines | |
| `simpson` | cubics | even point counts leave one trapezium |
| `legendre_quadrature` | degree $2n-3$ | sampled at Lobatto nodes |

Gradients are second-order accurate everywhere, ends included: a three-point
one-sided formula rather than a one-sided difference.

> The C++ `Gradient(y, x)` has an error in its two boundary formulas — the
> coefficients do not sum to zero, so a constant function gets a non-zero
> slope at each end. The correct coefficient on $y_0$ is
> $-(2h_1+h_2)/(h_1(h_1+h_2))$, not $-h_2/(h_1(h_1+h_2))$. The Rust uses the
> correct one.

## Smoothing

A model that switches, saturates or takes an absolute value has a derivative
that jumps exactly where a solver tends to sit. Each has a smooth
replacement, controlled by $\varepsilon$:

$$|a|_\varepsilon = \sqrt{a^2 + \varepsilon}, \qquad
  \operatorname{sign}_\varepsilon(a) = \frac{a}{\sqrt{a^2+\varepsilon}}, \qquad
  \min_\varepsilon(a,b) = \frac{a+b-\sqrt{(a-b)^2+\varepsilon}}{2}$$

with `saturation`, `step`, `heaviside`, `gaussmf` and the strict forms built
from them. The sharp versions are in `smooth::non_smooth` for where a model
wants a corner deliberately.

## Legendre

`legendre_gauss_lobatto(n)` and `legendre_gauss_radau(n)` give nodes and
weights on $[-1,1]$; `LegendreBarycentric` interpolates at them. Clustering
the nodes towards the ends is what cures the oscillation an evenly spaced fit
suffers — on Runge's function $1/(1+25x^2)$ at $n=15$, by more than tenfold.
