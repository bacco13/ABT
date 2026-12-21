# Distributed traction and laminate shear extensions

> The distributed-traction predictor in this study has been retired. See the [single-pass width warp and its separate bending calibration](tyre_single_pass_warp.md) for the current implementation.

> This report records the earlier bending calibration. See the [current 8 kN cornering calibration and option comparison](tyre_belt_calibration.md) for the 0.29 construction setup.

The reference is the three-state laminate model from
`f89119d`. The comparison sets `eps_gamma_x=0` and `eps_gamma_y=0`
throughout. The construction example still ships with both reductions at
0.5 and with the three experimental flags below off.

## Full spin on the existing laminate

At 100 km/h, 25 psi and 8 kN, removing the reductions changes
$H_{Fy}$ from 0.423 to 0.846 kN/deg. $C_{Fy}$ is 2.003 kN/deg in both
cases. The peak $H_{Fy}$ over 20, 25 and 30 psi and 1–12 kN rises from
0.526 to 1.046 kN/deg. All 3,214 force points converge at full spin.

## 1. Distributed traction

Enable `use_distributed_belt_tractions`. A predictor brush pass on the
state-based point-load belt provides panel tractions. The model projects
two distinct work-conjugate load fields into 24 circumferential Fourier
harmonics, retaining both phases.

$$
q_y(x)=\int\tau_y(x,y)\,\mathrm dy,\qquad
m_\phi(x)=-\int y\tau_x(x,y)\,\mathrm dy .
$$

The lateral spectrum drives translation. The shoulder spectrum drives
cross-section rotation through the same reciprocal shell compliance.
The lateral distribution already carries trail moment
$\int xq_y\,\mathrm dx$. The model therefore closes the remaining
point-load moment to the current state using
$K_\theta d_\theta-\int(xq_y+m_\phi)\,\mathrm dx$, and the remaining
point force using $K_y d_y-\int q_y\,\mathrm dx$. At low speed the
predictor contribution fades with the rolling brush weight. Only the
final pass publishes forces, spin torque and heat. The explicit states
retain their equivalent point-load meaning under this option, so
$d_\theta$ represents the stored yaw moment rather than the actual
centre rotation of the distributed field.

This adds a second brush pass and a Fourier projection. The directly
projected traction shapes terminate at harmonic 24, with the point-load
residual carried by the existing ring modes. The normal contact geometry
and the shell tangent are shared between passes. The step separates two
physical mechanisms with the same total yaw moment. The cost is larger
than its effect on camber stiffness near 8 kN, though it changes upright
cornering stiffness and the high-load curves.

## 2. Live shell tangent

Also enable `use_live_belt_shear`. Initialization solves three extra
inflated shells at $p_0(1\pm0.2)$ with zero spin and at $p_0$ with spin
corresponding to 200 km/h. The conditional shear ratios and the logarithms
of the positive conditional compliances get a pressure secant and an
$\omega^2$ secant. At runtime the model evaluates these corrections
with a smooth bounded continuation beyond the sample increments.

This adds three meridian equilibria and three sets of modal projections
at initialization. Runtime work is a small arithmetic update per
harmonic with no added brush pass or factorization. It accounts for
reference-shape and prestress changes with pressure and spin. The
approximation holds the chosen width projection basis and uses additive
pressure and spin increments. It leaves higher-order interactions
between pressure, spin and deformation to a future model.

A fresh-shell check at 160 km/h and 22.5/27.5 psi compared the sum of
conditional rotational compliances, including the uniform mode.
Relative errors for the frozen and updated model were respectively
**0.92% → 0.32%** and **6.32% → 0.20%**. This is a shell-to-shell
comparison of a compliance quantity. At the tested speeds the tyre-force
derivatives are much less sensitive to that change.

## 3. Widthwise warp

Also enable `use_belt_width_warp`. With $\eta=y/b$ and $b$ the crown
half-width, the displacement projections become

$$
v(x,y)=v_0(x)+P_2(\eta)w(x),\qquad
u_x(x,y)=u_0(x)-y\phi(x)-bP_3(\eta)\psi(x).
$$

The additional generalized loads are
$\int P_2(\eta)\tau_y\,\mathrm dy$ and
$-\int bP_3(\eta)\tau_x\,\mathrm dy$. The added fields let the centre and
shoulders have different lateral trajectory slopes and give circumferential
warp a higher odd shape. The projected shell block grows from two to
four coordinates for modes 0–24. It uses two extra unit-load back-solves
on each of those 25 already factored modes. Two Schur complements
preserve the primary lateral and rotation block and attach the conditional
width response. The primary block receives the live correction. The
additional width coefficients use the reference shell.

There are two additional spatial fields and no additional integrated
states. The predictor captures two additional traction spectra. The
corrected brush receives width-dependent lateral slopes, moment arms and
longitudinal strains. This changes both stiffness curves, especially at
higher pressures. The high-load full-spin $H_{Fy}$ ceiling remains above
1 kN/deg on part of the tested grid.

For the reference shell's sixth harmonic, adding the width modes reduces
the relative RMS error across the crown from **73.5% to 37.0%** under a
unit lateral load and from **22.4% to 1.7%** under a unit shoulder
couple. The comparison reconstructs the uncondensed shell displacement
in the loaded direction. It measures spatial approximation error on
that shell and shows that appreciable lateral deformation remains outside
the four retained shapes.

## Force and runtime comparison

All cases below use full rim spin. Cornering stiffness is measured at
zero camber and zero nominal longitudinal slip. Camber stiffness uses
zero slip angle and zero applied wheel torque. Rolling and spin resistance
can give a nonzero longitudinal force. Both use centred differences
over ±0.5°.

| Cumulative stage | $C_{Fy}$ at 8 kN, 25 psi, 100 km/h [kN/deg] | $H_{Fy}$ at that point [kN/deg] | Peak $H_{Fy}$, 100 km/h [kN/deg] | $C_{Fy}$ / $H_{Fy}$ at 8 kN, 25 psi, 200 km/h [kN/deg] | Peak $H_{Fy}$, 200 km/h [kN/deg] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Point-load laminate | 2.003 | 0.846 | 1.046 | 2.057 / 0.879 | 1.084 |
| Distributed traction | 2.175 | 0.843 | 1.111 | 2.239 / 0.877 | 1.157 |
| + Live shell tangent | 2.174 | 0.844 | 1.112 | 2.234 / 0.880 | 1.162 |
| + Widthwise warp | 2.068 | 0.775 | 1.093 | 2.109 / 0.803 | 1.142 |

Peak values span 20, 25 and 30 psi and 1–12 kN. All 25,712 steady
force points across the four full-spin stages and two speeds converged.
With both reductions returned to 0.5 and all extensions enabled,
$H_{Fy}$ at 25 psi and 8 kN is 0.390 kN/deg at 100 km/h and 0.404
kN/deg at 200 km/h. The corresponding peaks over the grid are 0.551
and 0.575 kN/deg.

| Cumulative stage | Example initialization [ms] | Full tyre scalar [µs] | Full tyre AD8 [µs] | Runtime change vs prior row, scalar / AD8 |
| --- | ---: | ---: | ---: | ---: |
| Point-load laminate | 221 | 86.3 | 288.8 | — |
| Distributed traction | 219 | 137.4 | 551.2 | +59% / +91% |
| + Live shell tangent | 514 | 142.8 | 605.5 | +4% / +10% |
| + Widthwise warp | 536 | 151.3 | 692.9 | +6% / +14% |

Timings use the same release binary, one pinned CPU, eight ribs and
30 panels. The full-tyre medians pool 18 repeats per stage, alternating
the order of stages on the same operating grid. Initialization medians
come from five batches of three independent initializations. The 2 ms
change in the first initialization comparison is timing scatter. A
separate pinned comparison with all extensions off gave 81.7 → 80.8 µs
in scalar arithmetic and 271.5 → 274.4 µs with AD8 relative to the
previous release binary. These smaller differences are within about 1.1%.

The distributed predictor accounts for most of the additional evaluation
cost. The live tangent clearly improves the conditional compliance check
while making a small difference to this force grid. Widthwise warp lowers
$H_{Fy}$ by 0.069 kN/deg at the 100 km/h reference point relative to the
previous stage. The bundled construction example keeps the validated
one-pass model as the default. These flags let the three effects be
tested independently where their required inputs exist.

## Reproduce

Copy `examples/natural_tyre_setup.json` to a separate setup file.
Set both reduction parameters to zero on the front left, then enable the
three switches above cumulatively. Run the existing exports and benchmark
for each setup, for example

```sh
cargo run --release --example tyre_summary -- run setup.json 100
cargo run --release --example tyre_summary -- run200 setup.json 200
python examples/plot_tyre_summary.py run200 --speed 200
cargo run --release --example tyre_runtime_bench -- setup.json 8 full 7 160
cargo run --release --example tyre_runtime_bench -- setup.json 8 init 5 150
```
