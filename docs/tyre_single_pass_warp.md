# Single-pass widthwise belt warp

## Load model and calibration

The belt and brush use one tread passage whether width warp is on or
off. The old distributed-traction switch and its predictor/corrector
path were retired. The historical distributed-traction results remain
in the previous reports. An old setup containing
`use_distributed_belt_tractions` now uses the state-driven belt response.
`use_belt_width_warp` works independently of `use_live_belt_shear` and
requires the constructed laminate shell.

The one-pass model applies the existing lateral force and yaw states
as centre loads. In the periodic ring's harmonic basis, those loads
excite the mean lateral displacement \(v_0\), the cross-section rotation
\(\phi\), and two widthwise fields \(w,\psi\). The latter are elastic
responses to the primary force and yaw loads. The earlier predictor
also supplied independently measured width-load spectra from the
brush. The single-pass model omits those independent generalized
tractions and keeps their algebraically coupled response to the two
primary loads. This is the main physics trade-off.

The construction example retains the baseline bending factor of 0.290.
When warp is enabled it selects
`construction.belt.warp_bending_rigidity_factor=0.312`. If the
warp-specific key is omitted, the setup uses its normal bending
factor. The new calibration increases effective in-plane \(EI\) at
25 psi from 3.93 to 4.22 kN m², about 7.6%. The ply properties and ring
axial rigidity are the same in both variants. Only the in-plane ring
bending factor is calibrated here.

## Width shapes and brush velocities

Let \(b\) be the crown half-width, \(\eta=y/b\), and \(x\) the fore–aft
coordinate within the contact region. The displacement field is

$$
\begin{aligned}
u_y(x,y)&=v_0(x)+P_2(\eta)w(x),&
P_2(\eta)&=\frac{3\eta^2-1}{2},\\
u_x(x,y)&=u_0(x)-y\phi(x)-bP_3(\eta)\psi(x),&
P_3(\eta)&=\frac{5\eta^3-3\eta}{2}.
\end{aligned}
$$

The additional lateral displacement is \(P_2w\). At the centre it is
\(-w/2\), and at either crown edge it is \(w\). Thus the two shoulders
can move together relative to the centre without translating the
whole width by the same amount. The additional axial displacement is
\(-bP_3\psi\). It is odd in \(y\), and the inner and outer portions of
each half of the tread can move in opposite fore–aft directions.
Over a uniform full width it is orthogonal to the linear axial
displacement \(-y\phi\) of cross-section yaw.

For forward rolling \(x\) decreases along a material trajectory. The
additional local velocities entering the single brush pass are

$$
\Delta V_y=-V_r P_2(\eta)\,\frac{\mathrm dw}{\mathrm dx},\qquad
\Delta V_x=+V_r bP_3(\eta)\,\frac{\mathrm d\psi}{\mathrm dx}.
$$

The \(P_2w\) displacement also enters the lateral moment arm of the
rib tractions. The runtime mixes the mean and widthwise Fourier
polynomials once per rib, then evaluates their combined slopes and
displacements together. The signed rolling speed \(V_r\) gives the
transport signs in reverse rolling as well.

## How the shell supplies the amplitudes

The lateral load path runs from the crown through the two sidewalls to
the rim. Under \(F_y\), the bead-constrained shoulders and the interior
of the crown can move by different amounts. The even \(P_2\) mode
measures that difference after removing mean lateral translation. The
shell reference represents \(M_z\) by a fore–aft traction couple that
varies linearly across the crown. The opposite fore–aft motion of the
two sides can deviate from the linear displacement of a rigid yawed
section. The odd \(P_3\) mode measures that residual.

With 1 along the hoop and 2 along the meridian, the implementation
retains the balanced membrane block \(A_{11},A_{22},A_{12},A_{66}\).
The strain multiplied by \(A_{66}\) contains both the meridional
gradient of circumferential displacement and the circumferential
gradient of meridional displacement. Its energy couples both motions.
\(A_{22}\) resists meridional extension at the shoulders and in the
sidewalls. \(A_{11}\) and \(A_{12}\) govern hoop extension and its
coupling to meridional extension. Crown curvature mixes radial and
in-plane displacements. Inflation prestress and pressure work enter
the assembled shell tangent. The construction uses the ±20° belt
across the crown and ±50° casing in the sidewalls.

The bending and twist terms are approximated by \(A_{ii}t^2/12\).
The implementation omits the through-thickness membrane–bending block
\(B\). In classical laminate theory, a discrete balanced and
unsymmetric \([+20/-20]\) pair can have nonzero \(B_{16},B_{26}\).
Their contribution to the actual crown response remains unquantified.
[Classical laminate constitutive relations](https://ntrs.nasa.gov/citations/19950009349)

For each retained mode we compute the shell responses to a lateral
resultant and a cross-section torque with both beads fixed. These are
the same two back-solves used by the primary laminate. The width
projections measure \(w,\psi\) from those responses. They require no
additional right-hand-side solves.

These two external load vectors are the only direct warp excitation.
Each can excite both width modes through the coupled shell. The
runtime coefficients give an even fore–aft lateral displacement and
an odd fore–aft axial displacement from \(F_y\). The yaw couple gives
the opposite parities. \(M_x\) and normal-pressure roll act through
the contact model. Nonzero camber can drive warp through its effect
on \(F_y\) and \(M_z\).

Write \(S\) for the projected reference compliance, and split out
the primary mean lateral displacement \(v_0\), rotation \(\phi\),
and higher width displacements \(z=[w,\psi]^\mathsf{T}\). The cached
width transfer coefficients are

$$
\begin{aligned}
A_n&=\frac{S_{zv}}{S_{vv}},\\
B_n&=\frac{S_{z\phi}-A_n S_{v\phi}}{
    S_{\phi\phi}-S_{v\phi}^2/S_{vv}}.
\end{aligned}
$$

The two Fourier phases then use the corresponding signed relation
\(z_n=A_n v_{0,n}+B_n\phi_{\mathrm{cond},n}\), where
\(\phi_{\mathrm{cond},n}\) is the rotational response at fixed mean
lateral displacement. This keeps the load paths from the reference
laminate while allowing the calibrated ring \(EI\) to set the mean
bending response. The optional live tangent updates the primary
compliance; the width-transfer coefficients use the reference shell.

## Validation

At 25 psi with both geometric spin reductions at 0.5, the centre-slope
test uses ±0.5° of slip angle. The peak is taken on the 1–12 kN grid
at 250 N spacing. The 8 kN column is the separate stiffness floor
check, using a minimum of 3.3 kN/deg.

| Speed [km/h] | Baseline peak \(C_{Fy}\) [kN/deg] | Tuned warp peak [kN/deg] | Baseline / warp \(C_{Fy}\) at 8 kN [kN/deg] |
| --- | ---: | ---: | ---: |
| 50 | 3.591 | 3.615 | 3.522 / 3.593 |
| 100 | 3.709 | 3.717 | 3.571 / 3.651 |
| 200 | 3.832 | 3.828 | 3.666 / 3.740 |

At 100 and 200 km/h, the tuned peak heights differ by **+0.21%**
and **−0.11%**, while their normal loads move from 6.50 to 7.00 kN
and from 6.50 to 6.75 kN. At 50 km/h the peak-height change is +0.68%.
Keeping the same 0.290 \(EI\) factor with warp instead gives peaks
of 3.563 and 3.672 kN/deg at 100 and 200 km/h.

For the tuned warp, at 8 kN and 25 psi, \(H_{Fy}\) is 0.572 and
0.600 kN/deg at 100 and 200 km/h. The maxima over the full load and
pressure grids are 0.841 and 0.870 kN/deg. These use a free-rolling
wheel with zero applied torque and the 0.5 reductions. Full
geometric spin is a separate sensitivity case.

Under the upright 8 kN, 25 psi, 100 km/h condition at 0.5° slip, the
fore–aft parity split gives peak lateral warp of 0.536 mm from \(F_y\)
and 0.263 mm from \(M_z\). The fore–aft warp peaks are 0.022 mm and
0.065 mm respectively. These are separate maxima of the load
contributions over the crown grid.

The reconstruction test compares the reduced width shapes with the
nodal shell solve. At harmonic 2, adding \(P_2\) reduces the relative
lateral displacement error under the lateral load from 13.3% to 1.0%.
Adding \(P_3\) reduces the corresponding fore–aft error under the yaw
load from 4.9% to 0.4%. At harmonic 12 the residual errors are 23%
and 12%. This is a reduced-order check against the reference shell.

### Full tyre evaluation time

Median of 12 timing windows per scalar and configuration, pinned to
one CPU, using the release benchmark with eight ribs and 30 brush
steps. AD8 carries eight derivative directions.

| Configuration | `f64` [µs] | AD8 [µs] |
| --- | ---: | ---: |
| Point-load baseline | 86.6 | 320.2 |
| Tuned single-pass warp | 85.5 | 307.6 |
| Previous two-pass distributed warp with live shear | 152.6 | 662.5 |

The tuned warp is within the run-to-run spread of the point-load
baseline. The comparison with the previous two-pass setup measures the
whole configuration change, including its live shell tangent. All 148
release tests passed in the runtime study. The follow-up suite contains
149 tests. The added full-vehicle case activates warp on both front
tyres and compares forward autodiff with finite differences for chassis
and tyre state rates. It passed alongside the standalone tyre checks.

The visual export uses the actual solved single-pass displacement
field over the crown width and the footprint centre chord. It shows
the width additions separately from the mean belt motion. In the
upright 8 kN case at 0.5° slip angle, the maximum lateral and
fore–aft additions over that visual grid are 0.794 mm and 0.075 mm.
The grid overlay enlarges both by 20; the displacement maps use
actual millimetres. The transit animation advects a section through
the frozen steady shape and displays the physical time along the
patch in slow motion.

## Reproduce

Enable `tyres.fl.use_belt_width_warp=1` in a copy of
`examples/natural_tyre_setup.json`.
`cargo run --release --example tyre_summary -- run setup.json 100`
exports stiffness, force, moment and local width-warp data.
`python examples/plot_tyre_summary.py run --speed 100` renders the
curves and warp figures. The displacement maps are upright at 5 kN and
25 psi, with zero applied wheel torque, at 0°, 1° and 2° of slip.
They use the reference-tangent construction, sample over the crown
width and centre contact chord, and show only the two warp additions.
Colour scales are shared across slip angle for each component.

The example
`cargo run --release --example tyre_warp_motion` exports the
equilibrium width motion for upright slip and camber.

## Four-corner vehicle setup

The primary `setup_01.json` enables the construction, projected shell
pressure and roll, single-pass width warp, and the longitudinal belt
foundation on all four corners. Both axles use the same ±20° Kevlar belt,
±50° casing, compound and thermal properties, and effective bending
factor of 0.312. The axle-specific construction inputs are geometry and
non-tyre unsprung mass and inertia. Those allowances preserve the
previous total wheel mass and spin inertia at 25 psi. The vehicle sums
the final corner masses after each tyre has been parametrised.

| Geometry | Front | Rear |
| --- | ---: | ---: |
| Mould belt width [mm] | 273.500 | 366.929 |
| Inflated belt width at 25 psi [mm] | 279.976 | 375.000 |
| Mould crown radius [m] | 0.950 | 3.000 |
| Mould shoulder start from centreline [mm] | 90 | 140 |
| Mould shoulder radius [mm] | 180 | 160 |
| Bead width [mm] | 300 | 400 |
| Inflated crown drop at shoulder [mm] | 16.55 | 13.99 |

The rear belt width is specified at the 25 psi reference condition.
The mould width is chosen so that the inflated construction reaches
that target. The rear dimensions besides the target tread width are
initial geometry assumptions. The separate vertical stiffness remains
300 N/mm at both axles. The main setup omits the previous directly
specified stiffnesses, crown polynomial, lumped wheel mass and
inertia, gas volume, and Pacejka coefficients.

```sh
cargo run --release --example tyre_summary -- curves/front setup_01.json 100 fl
cargo run --release --example tyre_summary -- curves/rear setup_01.json 100 rl
python examples/plot_tyre_summary.py curves/front --rear curves/rear --speed 100
```

At 25 psi, 100 km/h and 8 kN, the front and rear \(C_{Fy}\) are
3.651 and 5.627 kN/deg respectively. The corresponding free-rolling
\(H_{Fy}\) are 0.572 and 0.647 kN/deg. On the 250 N load grid the rear
exceeds 1 kN/deg from 8.5 kN at 20 psi and 10.5 kN at 25 psi. Both
axles retain the same 0.5 camber spin factors.
