# Tyre contact and structure final report

> This report records the earlier bending calibration. See the [current 8 kN cornering calibration and option comparison](tyre_belt_calibration.md) for the 0.29 construction setup.

## Running model

The front construction example uses `examples/natural_tyre_setup.json`. The
mould and bead geometry, balanced Kevlar belt plies and balanced casing plies
set the inflatable section and the reference shell tangent. The natural
meridian, modal shell blocks and roll influence are computed at
initialisation. Runtime uses the crown coefficients, the spin correction and
the precontracted modal pressure diagonals. See [construction inputs](natural_tyre_parametrisation.md)
and [runtime equations](tyre_runtime.md).

- The carcass states are $d_x$, $d_y$ and $d_\theta$. The lateral and yaw
  response uses the periodic belt under force and point moment. The
  longitudinal belt extension uses a distributed elastic foundation. The
  brush evaluates the resulting belt velocity and yaw arm along the tread.
- Contact geometry solves a membrane–casing load balance with the current
  camber and shear-induced cross-tread clearance. The shear-roll load is the
  friction-limited carcass force from $k_{y,\mathrm{eff}}d_y$, distributed in
  proportion to the unrolled normal pressure. One brush passage runs on the
  corrected footprint. The fixed-rim shell supplies the pressure redistribution
  and the normal-pressure contribution to total shell roll.
- The shell projection gives the brush rib loads $f_i\geq 0$ with
  $\sum_i f_i=F_z$. With rib area $A_i$ and equivalent half-length $a_i$, the
  brush uses $p_i(x)=1.5(f_i/A_i)[1-(x/a_i)^2]_+$. Those pressures are
  piecewise constant across the width at any fixed longitudinal station
  within the ribs. The forces and their Jacobians are piecewise smooth as
  the loaded ribs and shoulder constraints change. The runtime footprint
  has the same continuous chord geometry described in the contact solver.

## Final numerical pass

- The plain double geometry path reuses the load and slope already evaluated
  at the final Newton iterate. A warm-start depth that already satisfies the
  load tolerance returns before any bracket expansion.
- The first-order geometry path integrates each rib once after the primal
  solve. The quadrature gives the fixed-depth derivatives of load and area
  alongside their depth slopes. The implicit load correction carries the
  converged depth derivative into the rib loads and areas, including motion
  of the free boundaries. The free-arc, tapered and nested-scalar paths
  retain their respective quadrature treatment.
- The first-order shell-roll path contracts the fixed strip spectrum and its
  angle derivative in scalar arithmetic. It applies autodiff to the strip
  overlap, camber factors, current chord angle and rib force. The passive
  pressure contraction accumulates consecutive harmonics in four lanes.
  Both changes retain the existing shell modes and pressure basis.

## Runtime and validation

The benchmark used the release build pinned to one logical CPU. It interleaved
seven batches of two measurements per variant. The 162 rolling cases cover
2, 5 and 8 kN, 20, 25 and 30 psi, 50, 100 and 200 km/h, 0° and 3° camber,
and three combined-slip states. Every variant used eight ribs and 30 brush
panels, with its respective tyre setup. The full evaluation includes tyre
and wheel rates. Contact-only measures the public contact stage. Times are
medians per call.

| Evaluation | Arithmetic | Previous `e3cad9e` [µs] | Final [µs] | Time saved |
| --- | --- | ---: | ---: | ---: |
| Contact only | `f64` | 47.9 | 33.4 | 30% |
| Contact only | Eight autodiff directions | 88.8 | 80.2 | 10% |
| Full tyre | `f64` | 94.3 | 77.9 | 17% |
| Full tyre | Eight autodiff directions | 276.3 | 256.8 | 7% |

The matched day-start model (`06f41eb`) took 16.8 µs in `f64` and
66.8 µs with eight directions. The final full call is 4.6× and 3.8× those
respective times. The current evaluation resolves the cambered footprint,
shear-induced roll, shell pressure and the spatial belt response. The
single brush passage remains a significant share of total time, especially
in autodiff.

All **143 Rust tests** passed. The final pass reproduced the baseline
footprints, forces, overturning moments and rib loads to numerical
precision over the 162 timing cases and 2,826 additional rolling cases.
The latter swept 0.25–12 kN in 25 N steps at 25 psi and 100 km/h, in two
combined-slip states at −3°, 0° and +3° camber. The maximum autodiff
difference after dividing by $\max(1,|d_\mathrm{ref}|)$ was
$1.9\times 10^{-10}$. Rib lift-off selections agreed, the load closed
and mean contact pressure stayed at or above inflation. The tests also
compare implicit derivatives against finite differences and check both
membrane and load-closed rib tangents near light load and on wider patches.

The 57 cornering-stiffness points and 808 lateral and longitudinal
force-curve points agreed to export precision. In the 25 psi, 8 kN case
at 100 km/h, cornering stiffness magnitude from the ±0.5° interval was
3.265 kN/deg. At 5 kN, 25 psi, 100 km/h, 2° camber and 3° slip, the
model gave $F_y=-6.147$ kN, $M_x=-2.275$ kN·m and a tread-frame
pressure centre of −5.34 mm.

## Scope and remaining model limitations

The pressure projection operates on the membrane–casing footprint. A full
shell contact solve would determine footprint and pressure together. The
current shear-roll approximation carries the correct carcass resultant up
to the estimated friction limit and uses a pressure-shaped distribution
across the patch. Local utilisation gradients are resolved in the final
brush pass. A continuous lateral pressure basis would require changing the
projection and brush sampling together. Plotting a smoother curve would
still leave the current rib pressure law in the force model.

This revision supplies the contact baseline for the separate thermal
review. The steady-state contact validation uses the construction example
and its reference friction and thermal inputs.

## Final stiffness and force figures

Regenerate the summaries from the construction example with

```sh
cargo run --release --example tyre_summary -- tyre_summary
python examples/plot_tyre_summary.py tyre_summary
```

All points use 100 km/h and steady carcass states at the initialized thermal
condition. The stiffness curves span 1–12 kN and use centred differences at
±0.5°. The conventions are $C_{Fy}=-\Delta F_y/\Delta\alpha$ at upright,
zero nominal longitudinal slip and $H_{Fy}=\Delta F_y/\Delta\gamma$ at
zero slip angle and zero applied wheel torque. The pure-slip curves use
25 psi and 2, 4, 6 and 8 kN. The cambered lateral curves use 25 psi and
5 kN, with 0–5° camber in 1° steps and zero applied wheel torque.
The longitudinal slip coordinate is $(\omega R_0-u)/u$. Pass a previous
export directory to the plotting script with `--baseline` for overlays.

| Inflation | Peak $C_{Fy}$ [N/deg] | Load at peak [kN] | $C_{Fy}$ at 8 kN [N/deg] | $H_{Fy}$ at 8 kN [N/deg] |
| --- | ---: | ---: | ---: | ---: |
| 20 psi | 3,169 | 5.25 | 2,638 | 2,036 |
| 25 psi | 3,372 | 6.75 | 3,282 | 1,681 |
| 30 psi | 3,563 | 8.25 | 3,559 | 1,277 |

### Widthwise pressure basis

Moving from eight to twelve independent constant-pressure ribs shifted the
20 psi camber-thrust feature. A diagnostic with the longitudinal camber
velocity term set to zero largely removed that feature. An outer rib in
the old basis lost all its friction capacity as its shell load fell to
zero. Its large lateral lever arm makes it influential in the spin-induced
yaw moment. That moment changes the Fourier belt slope and feeds back
into $F_y$.

The membrane–casing projection now solves over overlapping piecewise-linear
pressure shapes and averages them onto the eight brush ribs. For a
uniform-width grid this gives the symmetric tridiagonal map $W$ with
off-diagonal entries $1/8$, interior diagonals $3/4$, and end diagonals
$7/8$. The end functions extend to the footprint edges. For nodal load
coefficients $q$ and the original rib compliance $C$ and gap $g$, the solve
is

$$
\min_{q\geq0,\ \mathbf{1}^{\mathsf T}q=F_z}
\left(\tfrac12q^{\mathsf T}W^{\mathsf T}CWq+q^{\mathsf T}W^{\mathsf T}g\right),
\qquad f=Wq .
$$

The condensed shell sets the energy and the active-set solver sets the
nonnegative loads. The map preserves the normal resultant and its weights
come from cell integration. The brush uses equivalent rib-average
pressures. A rib can keep partial load when the nearest nodal
coefficient goes inactive. Active-set switches can still change the
local Jacobian. At 20 psi the largest absolute second difference of
$H_{Fy}$ over 4–10 kN, sampled every 250 N, fell from 87 to 9 N/deg.
The same measure of $C_{Fy}$ fell from 47 to 19 N/deg. At 25 psi the
camber-stiffness measure fell from 63 to 6 N/deg.

### Free rolling and spin work

The local camber components of the belt velocities are
$\Delta v_x=\omega y\,s_\gamma$ and $\Delta v_y=-\omega R_0c_\gamma x$,
where $s_\gamma$ is the existing longitudinal camber factor and $c_\gamma$
is the belt trajectory curvature. Their traction-weighted moment is

$$
M_{\mathrm{spin}}=\int_A(R_0c_\gamma x\,\tau_y-y\,s_\gamma\tau_x)\,dA .
$$

The lateral term uses the panel midpoint, where the passage evaluates
velocity. The wheel equation subtracts $M_{\mathrm{spin}}$. The energy
guard includes $\omega M_{\mathrm{spin}}$ as input power in the unloaded
radius slip convention. The wheel equation uses the loaded radius lever
arm for the resultant longitudinal force. The low-speed blend fades the
resolved spin couple with the tread passage. The guard remains an
approximation for the transient three-state carcass.

The validation rig solves $R_{\rm loaded} F_x + M_{\rm rolling} +
M_{\rm spin}=0$ for steady wheel speed. The vehicle integrates its existing
wheel state. At 5° camber and zero slip angle, the former fixed-speed
evaluation gave $F_x=+3.94$ kN. Free rolling gives $\omega=77.87$ rad/s,
$F_x=-318$ N, $F_y=2.40$ kN and $M_{\rm spin}=6.20$ N m. The prescribed
rolling resistance contributes 100 N m to the free-wheel torque balance.
All 1,446 cambered points converged, with residual torque below 0.002 N m.

The eight-rib, 30-panel benchmark gave median full evaluation times of
77.3 µs on doubles and 247.7 µs with eight AD lanes. The paired baseline
medians were 77.6 and 240.7 µs.

## Camber spin reductions and laminate shear

The setup keys `eps_gamma_x` and `eps_gamma_y` independently scale the
prescribed camber velocities by $1-\epsilon_{\gamma x}$ and
$1-\epsilon_{\gamma y}$. Both default to 0.5. The respective older names
`camber_radius_reduction` and `camber_curvature_reduction` are aliases when
the new keys are absent. The factors affect the tangential camber sources.
The shell contact geometry continues to use rim camber. The spin-work
calculation uses the same scaled velocities as the tread passage.

For a tyre defined by its construction, the belt now has independent mean
lateral translation $v_0(x)$ and crown cross-section rotation $\phi(x)$.
The contribution of rotation to cross-tread circumferential displacement is
$u_x(x,y)=-y\phi(x)$. The tread passage uses

$$
\begin{aligned}
v_{b,x}&=u-\omega R_0+V_r\left(\varepsilon_{\rm axial}+y\phi'(x)\right)
      +\omega y (1-\epsilon_{\gamma x})\sin\gamma,\\
v_{b,y}&=v-V_r\left(v_0'(x)+\frac{x}{R_0}(1-\epsilon_{\gamma y})\sin\gamma\right),
\qquad V_r=\omega R_0 .
\end{aligned}
$$

The expression omits ply steer for clarity. In the construction model
the balanced plies use the transformed in-plane shear stiffness $A_{66}$.
At initialisation the bead-constrained shell is linearized about the
inflated meridian. For each harmonic, two width-distributed unit load
projections measure mean axial translation and the linear-in-width
circumferential displacement. They are the work-conjugate projections of
the lateral resultant and yaw couple. Let the symmetric shell compliance
in these coordinates be $S_n$, with
$r_n=S_{v\phi}/S_{vv}$ and
$c_n=S_{\phi\phi}-S_{v\phi}^2/S_{vv}$. The running model uses the calibrated
Fourier lateral compliance $h_n$ and the shell's conditional rotation
response

$$
H_n =
\begin{bmatrix} h_n & r_n h_n\\ r_n h_n & c_n+r_n^2 h_n \end{bmatrix}.
$$

The sine and cosine phases use the corresponding cross-term sign. This
form retains the prestressed laminate's shear response and the lateral
ring's live pressure and centrifugal tension. The shell contribution is
frozen at the reference inflation and meridian used at initialisation.
The existing centre force and moment loading idealisation applies to the
condensed fields. The three states are $d_x$, $d_y$ and $d_\theta$.
With laminate shear, $d_\theta=\phi(0)$ and $K_\theta$ is the inverse
centre rotational compliance under a unit moment. The ring and brush
share the same longitudinal kinematics. The per-rib axial stretch and
rotation derivative are combined before panel evaluation. Set
`use_laminate_shear` to 0 for the original ring kinematics.

At 25 psi, 100 km/h and 8 kN the default reductions alone gave
$H_{Fy}=0.863$ kN/deg with the original ring. The new ring brings this to
0.423 kN/deg. Across 20, 25 and 30 psi and 1–12 kN, the maximum is
0.526 kN/deg. Upright $C_{Fy}$ at 25 psi and 8 kN moves from 3.282 to
2.003 kN/deg. The example retains its existing laminate properties and
bending factor of 0.138. In a separate sensitivity run, increasing the
existing in-plane bending rigidity factor to 0.26 gave $C_{Fy}=3.293$
kN/deg at that point and kept the maximum $H_{Fy}$ at 0.757 kN/deg over
the same grid.

The paired eight-rib, 30-panel benchmark gave medians of 74.8 → 79.7 µs
for one complete scalar evaluation and 251.9 → 269.3 µs with eight AD
lanes. Every steady force point in the summary converged (3,214 points).

See [distributed traction and laminate shear extensions](tyre_traction_extensions.md)
for the full-spin sweep and the three opt-in developments.
