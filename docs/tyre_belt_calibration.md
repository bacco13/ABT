# Calibrated belt stiffness and deformation options

> The distributed-traction predictor in this study has been retired. See the [single-pass width warp and its separate bending calibration](tyre_single_pass_warp.md) for the current implementation.

## Acceptance and calibration

The construction example uses
`construction.belt.bending_rigidity_factor=0.29`. The previous 0.138
setup and the 0.26 sensitivity run are historical. The acceptance floor
is **3.3 kN/deg at 8 kN and 25 psi**. The test fixes zero camber and
zero nominal longitudinal slip and computes the centred slope from
\(-0.5^\circ\) and \(+0.5^\circ\). It runs at 50, 100 and 200 km/h
for the point-load model and each cumulative extension. All twelve
combinations pass.

The ring bends with \(EI_{\mathrm{eff}}=g_b E_{\mathrm{belt}}I\).
Changing \(g_b\) from 0.138 to 0.29 increases effective in-plane bending
rigidity at 25 psi from **1.868 to 3.926 kN m²**. The laminate material
properties, the belt axial rigidity \(EA\) of 2.072 MN, the shell
geometry, and the physical lateral foundation from the construction
are held at their existing values. This calibrates the in-plane ring
response through its existing stiffness factor. For circumferential
wavenumber \(k_n\), the modal lateral compliance is proportional to

$$
\left(k_f+T k_n^2+EI_{\mathrm{eff}}k_n^4\right)^{-1}.
$$

Increasing \(EI_{\mathrm{eff}}\) reduces belt bending under the brush
loads. Less of the imposed lateral slip is accommodated by belt motion,
which raises the force slope. The effect on the equilibrium also
includes the existing yaw and brush feedback. A common stiffness factor
was used across all stages so the option comparison has a single
calibration basis. In the factor sweep, 0.28 just cleared the floor at
100 km/h with all extensions active (3.322 kN/deg). The chosen 0.29
also gives margin at the 50 km/h point.

| Cumulative option | \(C_{Fy}\) at 50 km/h [kN/deg] | \(C_{Fy}\) at 100 km/h [kN/deg] | \(C_{Fy}\) at 200 km/h [kN/deg] |
| --- | ---: | ---: | ---: |
| Point-load laminate | 3.522 | 3.571 | 3.666 |
| + Distributed traction | 3.637 | 3.701 | 3.805 |
| + Live shell tangent | 3.637 | 3.700 | 3.800 |
| + Widthwise warp | 3.366 | 3.399 | 3.455 |

The construction example ships with the calibrated one-pass point-load
laminate and both geometric spin reductions set to 0.5. The extensions
remain opt-in. Both spin settings were swept for each cumulative option
at 100 and 200 km/h. All 51,424 steady force points converged. Camber
stiffness uses zero slip angle and zero applied wheel torque, so rolling
and spin resistance are included in the steady wheel balance.

| Cumulative option | \(H_{Fy}\) at 8 kN, 25 psi, 100 / 200 km/h, 0.5 reductions [kN/deg] | Peak \(H_{Fy}\), 100 / 200 km/h, 0.5 reductions [kN/deg] | \(H_{Fy}\) at 8 kN, 25 psi, 100 / 200 km/h, full spin [kN/deg] | Peak \(H_{Fy}\), 100 / 200 km/h, full spin [kN/deg] |
| --- | ---: | ---: | ---: | ---: |
| Point-load laminate | 0.551 / 0.577 | 0.809 / 0.838 | 1.102 / 1.152 | 1.611 / 1.668 |
| + Distributed traction | 0.545 / 0.571 | 0.843 / 0.875 | 1.086 / 1.137 | 1.673 / 1.739 |
| + Live shell tangent | 0.546 / 0.572 | 0.844 / 0.879 | 1.087 / 1.140 | 1.675 / 1.747 |
| + Widthwise warp | 0.501 / 0.521 | 0.822 / 0.853 | 0.997 / 1.037 | 1.631 / 1.694 |

Peak values span 20, 25 and 30 psi and 1–12 kN. Both reductions at 0.5
keep every measured point below the 1 kN/deg camber-stiffness ceiling.
The calibrated full-spin runs exceed that ceiling in parts of the grid.

## Point-load laminate and the spin reductions

The base laminate separates lateral belt deflection \(v_0(x)\) from
cross-section yaw \(\phi(x)\). Its longitudinal displacement across the
width is \(u_0(x)-y\phi(x)\), and its in-plane shear strain contains
\(v_0'(x)-\phi(x)\). In a shear-rigid beam those two rotations coincide.
With finite shear stiffness, the shoulders can move fore–aft relative
to one another while the trajectory takes a different angle.

The existing three carcass states drive the ring through centre force
and moment inputs. In the brush, the rolling transport of the centreline
slope gives \(-V_r v_0'\) in lateral velocity. Transport of the
cross-section rotation gives \(+V_r y\phi'\) in longitudinal velocity.
The second term changes sign across the tread. It can therefore affect
shoulder scrub and yaw even if net longitudinal force is zero.

`eps_gamma_x` and `eps_gamma_y` multiply the prescribed geometric
camber terms in the two directions by \(1-\epsilon\). The camber terms
scale the longitudinal spin velocity and the lateral camber-curvature
velocity respectively. The shell contact geometry uses rim camber.
Upright cornering stiffness is unchanged between the two reduction
settings in this sweep.

## Distributed traction

`use_distributed_belt_tractions` asks the brush to predict where the
load acts in the footprint. It Fourier-projects the panel tractions
into two separate 24-harmonic load fields

$$
q_y(x)=\int \tau_y(x,y)\,\mathrm dy,\qquad
m_\phi(x)=-\int y\tau_x(x,y)\,\mathrm dy .
$$

The first is lateral force per unit rolling length. Its position along
\(x\) already gives the lateral trail moment \(\int xq_y\,\mathrm dx\).
The second is direct cross-section torque per unit rolling length from
longitudinal shoulder shear. Two traction distributions with the same
total hub yaw can therefore excite different belt shapes.

The difference between the predicted resultant and the current
carcass-state load is applied at the centre, so the predictor provides
a spatial load shape while preserving the state force and moment at
the level of load bookkeeping. The model then evaluates a corrected,
second brush pass. That pass publishes the forces and heat. The first
pass adds evaluation cost and the single correction leaves a
predictor–corrector approximation when the traction changes
substantially between passes.

At 100 km/h and the acceptance load, the distributed option raises
\(C_{Fy}\) by 0.130 kN/deg and lowers \(H_{Fy}\) by 0.006 kN/deg with
the 0.5 reductions. It is the largest additional runtime cost.

## Live shell tangent

`use_live_belt_shear` updates the shell-derived translation-to-rotation
coupling and conditional rotation compliance with inflation pressure
and squared wheel speed. The initializer uses three additional
pressurized shells, at \(\pm20\%\) pressure and at the reference
pressure with spin corresponding to 200 km/h. Runtime applies
the pressure and spin increments to the cached coefficients. The
rotation compliance is updated in log space, which keeps it positive,
and the reference-increment departure is bounded smoothly.

This represents how the shell's prestress and inflated shape affect
lateral–torsional coupling. It is separate from the live tension
already carried by the ring. It adds initialization solves and a
per-harmonic arithmetic update. At the acceptance load, it changes
\(C_{Fy}\) by about 1–5 N/deg and \(H_{Fy}\) by about 0.4–1.8 N/deg
relative to the distributed option at 100–200 km/h with 0.5 reductions.
The conditional shell compliance is more sensitive than this
particular steady-force measurement. The previously checked
fresh-shell rotational compliance error at 27.5 psi and 160 km/h
was 6.32% with the frozen tangent and 0.20% with the live update.
The laminate inputs and pressure-loaded shell used for that check
are the same after the effective ring \(EI\) calibration.

## Widthwise warp

`use_belt_width_warp` adds two deformation shapes across the tread at
each rolling coordinate \(x\). Let \(b\) be the crown half-width and
\(\eta=y/b\). Then

$$
\begin{aligned}
v(x,y) &= v_0(x) + P_2(\eta)w(x),
& P_2(\eta)&=\frac{3\eta^2-1}{2},\\
u_x(x,y) &= u_0(x)-y\phi(x)-bP_3(\eta)\psi(x),
& P_3(\eta)&=\frac{5\eta^3-3\eta}{2}.
\end{aligned}
$$

The \(P_2w\) mode moves both shoulders laterally in the same direction
relative to the centre. Its additional displacement is \(-w/2\) on
the centreline and \(+w\) at both crown edges, a shoulder-to-centre
difference of \(1.5w\). As that shape changes along the patch,
different ribs acquire different lateral transport velocities,
\(-V_rP_2(\eta)w'(x)\).

The \(P_3\psi\) mode gives the longitudinal displacement a curved odd
shape across the tread. The edge and inboard regions can move
differently from the linear fore–aft motion already represented by
\(-y\phi\). The additional longitudinal velocity is
\(+V_r bP_3(\eta)\psi'(x)\). Over the full reference width the cubic
shape is orthogonal to both a uniform translation and the linear
yaw shape. It therefore describes an independent part of the
shoulder-strain distribution.

The panel tractions drive these modes through \(\int P_2\tau_y\,\mathrm dy\)
and \(-\int bP_3\tau_x\,\mathrm dy\). The modal response comes from a
\(4\times4\) shell projection over harmonics 0–24. The additional
coordinates are spatial responses from the same predictor and
corrector, with the same three integrated states. They change rib
velocities and lateral moment arms in the corrected brush. Their
extra width coefficients are based on the reference shell.

At 25 psi and 8 kN this option lowers \(H_{Fy}\) by **0.045 kN/deg** at
100 km/h and **0.051 kN/deg** at 200 km/h with 0.5 reductions. It also
reduces \(C_{Fy}\) by **0.301** and **0.345 kN/deg**, respectively.
Those changes are the combined effect of the two warp fields, changes
in lateral and longitudinal traction, and their feedback through yaw.
They do not identify a contribution from either width mode in isolation.
In the earlier shell reconstruction check the sixth-harmonic
shoulder-couple displacement error fell from 22.4% to 1.7% with the
additional shapes. The corresponding lateral-load displacement error
was still 37.0%, so the two width shapes remain a reduced representation.

## Runtime on the calibrated setup

| Option | Full tyre scalar [µs] | Full tyre AD8 [µs] |
| --- | ---: | ---: |
| Point-load laminate | 82.7 | 294.4 |
| + Distributed traction | 132.0 | 578.0 |
| + Live shell tangent | 131.3 | 550.6 |
| + Widthwise warp | 143.7 | 637.3 |

These are medians of 12 windows per option with the same release
binary on one pinned CPU, using the calibrated 0.5-reduction setups,
eight ribs and 30 panels. The second brush pass is the dominant cost.
The paired windows for distributed traction and the live tangent
varied with execution order. This run does not resolve a reliable
small runtime increment for the live tangent. The structural update
still evaluates pressure and spin corrections per harmonic and
requires three additional shell solutions at initialization. Width
warp adds two spatial projections to the predictor and more
width-dependent velocity work to the corrected brush.

## Reproduce

Run `tyre_summary` with the calibrated construction setup, or copy
`examples/natural_tyre_setup.json` and set the desired flags on the
front left. For example, `cargo run --release --example tyre_summary
-- run setup.json 200` exports the 200 km/h curves. The cornering
floor regression is
`calibrated_construction_meets_the_cornering_stiffness_floor`.
