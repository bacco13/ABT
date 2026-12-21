# Tyre evaluation and numerical performance

## Whole-vehicle ODE benchmark

`vehicle_ode_bench` measures all four tyres, the chassis and the driveline
in passive `f64`. It starts at 30 m/s and settles for 2,000 steps at 100 µs
before timing. Each repeat starts at the same settled state. Initialisation,
warm-up, validation and printing are outside the timed loop.

```sh
cargo run --release --example vehicle_ode_bench -- setup_01.json forma
cargo run --release --example vehicle_ode_bench -- examples/crown_tyre_setup.json arcus
cargo run --release --example vehicle_ode_bench -- examples/crown_tyre_setup.json corona
cargo run --release --example vehicle_ode_bench -- setup_dil.json lentus
```

The **RHS** row is one complete evaluation at a fixed state. The **RK4** row
advances the state on every step. Fabrica's `ModelWrapper` caches the state
addresses and reuses the derivative at the previously accepted state.
Each measured step performs three intermediate RHS evaluations and one
at the new state. These rates refer to one vehicle. At this 100 µs step,
5 kHz advances 0.5 simulated seconds per wall-clock second and 10 kHz
advances one simulated second.

The comparison uses `c5447d6` and the integrated branch, including the
thermal and model-selection refactors. It used a portable release build on
one logical CPU of an AMD EPYC 9V74. Each binary was timed with 1,000
operations per repeat, three repeats, and two runs interleaved with the
other build. The table summarises the two run medians.

| Forma, `setup_01.json`, 8 rows × 30 panels | Before | After |
| --- | ---: | ---: |
| Full RHS | 343 µs / 2.92 kHz | 354 µs / 2.82 kHz |
| Complete RK4 step | 1,474 µs / 0.68 kHz | 1,520 µs / 0.66 kHz |

The paired runs give about 3% lower mean step throughput on the integrated
branch, with overlapping run ranges. They show no clear speed gain for the
full Forma vehicle at this operating point.

The `lap` example now uses the framework step with cached handles instead
of resolving state names and rebuilding the RK4 working vectors each step.
It refreshes the saved derivative when the steering command changes.
Two interleaved 4,000-step runs per binary with `lap spring 4000` took
10.61 s before and 8.33 s after on average, including startup and the
end-of-run Jacobian. The reported trajectory matched at the printed precision.

The brush now advances the paired belt series recurrences together. It
skips the panel belt-speed magnitude when the speed law is disabled and
the regularised return does not need the legacy sliding seed. The shell
contraction walks the pressure channels together at the same mode count.
These changes leave the force laws, thermal feedback and default
discretisation in place.

The retained path reproduced the passive and eight-direction autodiff
exports at their printed precision across 2,826 prescribed Forma states.
The sweep covered 0.25–12 kN at 100 km/h and 25 psi, with two combined-slip
inputs at each load and camber angles of −3°, 0° and +3°. The near-lift-off
rib tangent is also checked against the separate quadrature in the test suite.

The one-tyre regression grid compared 2,826 prescribed states covering
0.25–12 kN, −3°, 0° and +3° camber, and two combined-slip states at 25 psi
and 100 km/h. Over 62,172 reported values, the maximum passive difference
was `9.2e-14` and the maximum eight-direction AD derivative difference
was `1.6e-11`, with each error divided by `max(1, |reference|)`.
The `TYRE_COMPARISON_GRID=1` environment setting enables this grid
in `tyre_runtime_bench` with `signatures-f64` or `signatures`.

The same release binary also ran the following tiers. Each rate is the
median of five repeats with 3,000 operations per repeat.

| Model and setup | Full RHS | Complete RK4 step |
| --- | ---: | ---: |
| Arcus, crown setup, 8 × 30 | 4.91 kHz | 1.22 kHz |
| Corona, crown setup, 8 × 30 | 9.81 kHz | 2.84 kHz |
| Corona, crown setup, 4 × 12 | 25.32 kHz | 6.44 kHz |
| Lentus, DiL setup | 1,114 kHz | 247 kHz |

To reproduce the 4 × 12 benchmark, set `nrows = 4` and `nnodes_x = 12`
in each tyre corner of a copy of `examples/crown_tyre_setup.json`, then
pass that file with the `corona` selector. The coarser quadrature changes
the resolved curves and is opt-in. At the standard resolution, Corona's
RHS approaches 10 kHz while complete RK4 steps run at 2.84 kHz. On this
machine, the empirical model is the measured choice for
exceeding 10 kHz per complete step.

A separate instrumented baseline timed the main stages for each Forma corner.
Treat the values as approximate because the timers themselves enter the
instrumented workload. The largest costs were:

| Per-corner stage | Approximate time |
| --- | ---: |
| Kinematics, vertical force and unrolled footprint | 13 µs |
| Roll-corrected footprint and normal pressure | 43 µs |
| Included in the preceding stage, modal pressure contraction | 25 µs |
| Brush and local heat generation | 51 µs |
| Included in the brush stage, belt motion at tread nodes | 31 µs |
| Thermal network after the brush | 0.23 µs |

The brush timing includes local flash-temperature feedback. The separate bulk
thermal network is a small part of the total RHS.

## What is precomputed

- The prestressed shell compliance and strip-pair blocks come from the inflated
  meridian at initialisation.
- A shared transform evaluates the lateral, yaw and longitudinal Fourier
  harmonics on the tread arc. Its coefficients come from Chebyshev–Gauss
  projection of the elementary sine and cosine functions. Live harmonic
  amplitudes are combined per tyre evaluation. The original Fourier evaluation
  covers points outside that angular range.
- An optional table precontracts the parabolic pressure-chord transforms with
  the shell compliance over two chord half-angles. It is enabled by
  `tabulate_shell_contact_kernel = 1` in the tyre corner configuration.
  The table keeps all selected shell modes. Its entries are the analytic
  modal products and their angular derivatives at initialisation.

## Contact calculation

The footprint centre, edges and depth are bracketed in scalar arithmetic.
For a converged equation $R(z,s)=0$, the first-order correction uses
$dz/ds=-R_s/R_z$. The limits use analytic crown derivatives. For the
geometric membrane and load-closed ring, the depth slope differentiates the
normal-load quadrature, including the moving limits and Gauss nodes. A free
edge at $y_e$ moves at $dy_e/dh=1/g'(y_e)$, where $g$ is the cambered crown
drop. An edge at the tread shoulder is fixed. The free-arc ring keeps the
centred primal load slope, and a nested scalar uses additional active
corrections.

During a full tyre or vehicle evaluation, the contact stage hands the solved
ribs directly to the rolling brush and stationary friction calculation.
The bundle is local to one evaluation and retains each rib's derivatives.
The separately callable stages reconstruct their inputs from the bus.
The shell projection advects each meridian strip once per evaluation and
uses the ordered strip boundaries to visit only overlaps with each rib.

For the modal pressure projection $Q=B^\mathsf{T} C B$, the first-order path
computes $CB$ in scalar arithmetic. Each geometry term in the pressure basis
has just a chord angle, a lateral overlap weight and the camber factors.
The modal sums accumulate derivatives with respect to those coordinates
before passing the result into autodiff. The nonnegative active-set solve
selects the loaded ribs in scalar arithmetic. Its final KKT system gives
the first-order rib-load changes while conserving the normal resultant.
The generic direct contraction remains available for nested scalars.

The optional analytic table uses a 0.02 rad grid. Tensor cubic Hermite
interpolation of the bilinear kernel is algebraically equivalent to
interpolating each pressure basis before applying the fixed compliance.
At a corner with 24 meridian strips, the table occupies 12.1 MiB. The result
has continuous first angular derivatives at the grid knots. A smooth blend
to direct modal evaluation covers the outer grid cell, ending at 0.4 rad.
Direct evaluation also handles angles outside the table. The option changes
the kernel by the interpolation error. The unilateral solve still imposes
nonnegative rib loads and the specified total load.

The default uses 32 nonzero modes and the zero mode. The
`shell_projection_modes` key can trade accuracy for throughput.

### Direct shell contact optimisation

The basis change from chord pressure harmonics to shell displacement
channels is folded into the shell compliance at initialisation. Shell
mode $n$ couples only pressure harmonics $n-1$, $n$ and $n+1$. After the
basis change, the normal block has offsets $0$ and $\pm2$, the mixed
normal–axial block has offsets $\pm1$, and the axial block has offset
$0$. These six diagonals are stored for each strip pair. The runtime
integrates the parabolic chord analytically at the current angle, then
contracts the pressure spectra with the six diagonals. The three blocks
are weighted by $\cos^2\gamma$, $\sin\gamma\cos\gamma$ and
$\sin^2\gamma$. The mixed block retains its camber derivative at
$\gamma=0$. The first-order path reuses the modal responses to form the
two derivative terms of the symmetric contraction. This is a change of
basis of the full modal system at the same mode count.

For the membrane and load-closed geometry, one quadrature pass evaluates
both normal load and its slope with respect to indentation. Safeguarded
Newton solves the primal balance, starting the roll-corrected footprint at
the unrolled depth. The converged edges carry their implicit tangents into
the rib integration. A free edge has $dy_e/dh=1/g'(y_e)$ and a shoulder
edge is fixed. If Newton cannot converge, the existing bracketed solve
remains available. Free-arc and nested-scalar geometry use the existing
solve directly.

Release medians against `354ba85`, measured with the direct shell kernel
on the same 162 rolling cases, eight ribs, 30 longitudinal panels and one
logical CPU. Contact-only measures the public contact stage. At that revision
the full call included both footprints and both brush passes.

| Path | Arithmetic | Before [µs] | After [µs] | Reduction |
| --- | --- | ---: | ---: | ---: |
| Contact only | `f64` | 57.7 | 45.7 | 21% |
| Contact only | 8-direction AD | 106.2 | 84.9 | 20% |
| Full tyre | `f64` | 136.6 | 120.3 | 12% |
| Full tyre | 8-direction AD | 416.5 | 386.1 | 7% |

An additional 2,826 rolling cases swept 0.25–12 kN in 25 N steps at
25 psi and 100 km/h, using two combined-slip states and camber angles of
−3°, 0° and +3°. The rib lift-off selections matched the reference, the
rib loads closed to the prescribed normal force and the mean pressure
stayed above inflation. Across this sweep the largest derivative change
scaled by $\max(1, |d_\mathrm{ref}|)$ was $3.6\times10^{-8}$.
The cornering, lateral and longitudinal force curves agreed to export
precision.

## Contact roll with the beads held by the rim

The projected natural-shape contact patch supports
`use_shell_contact_roll = 1`. The natural front tyre example enables it.
The modal shell eliminates the two bead nodes from its free coordinates,
so they follow the prescribed rim. Radial and axial displacement remain
free in the adjacent sidewall and at both shoulders. Applying a roll
couple therefore causes differential shoulder displacement through the
prestressed casing and belt. There is no fitted roll stiffness or state.

At initialisation the shell compliance is contracted with the discrete
width projection $w_i \propto y_i\,\Delta y_i$. The proportionality
constant makes the projection return the slope of the linear clearance
$u_z=\beta y$. The resulting Fourier coefficients give the physical roll
influence of both road-normal and road-lateral forces at each source strip.
They use the same reference inflation tangent as the existing pressure
solver. The rolling geometry retains its existing speed correction.

The lateral carcass deflection $d_y$ carries the force history. Its current
elastic force is $F_{y,\mathrm{carcass}}=k_{y,\mathrm{eff}}d_y$, using the
live pressure- and speed-dependent structural stiffness. To load the shell,
limit the combined elastic force with one friction estimate per rib using
its temperature, normal load and the undeformed contact slip speed. The
resulting lateral force $\widehat F_y$ is distributed in proportion to the
unrolled normal pressure. Each rib uses the analytic chord average $G_{yi}$
of its lateral-force roll influence, so the added cross-tread clearance is

$$
u_z(y) = \beta_y y, \qquad
\beta_y = \frac{\widehat F_y}{F_z}\sum_i G_{yi} F_{z,i}^{\mathrm{unrolled}}.
$$

This pressure-shaped traction is an approximation. Load transfer from
nonuniform local utilisation and sliding enters only indirectly through
the state evolution. The local friction used for the final force limit is
resolved in the single brush passage on the rolled footprint. The shell
projects the normal pressures once, on that final geometry.

The normal pressure solve uses the fixed-rim normal compliance on the
corrected footprint. Its cross-width response contributes to the total
shell roll alongside the lateral shear response. The normal membrane
geometry uses the usual load closure with the shear-induced gap added.
The bus reports both `contact_patch_shear_roll` and
`contact_patch_shell_roll`.

The hub overturning moment is $M_x=h F_y+y_p F_z$, where $h$ is the loaded
hub height and $y_p$ is the pressure centre measured laterally from the hub
in the road plane. The tyre reports `m_x` and
`contact_patch_pressure_centre`. The pressure and shear forces already act
through the shell, so this hub moment is a resultant rather than a second
shell loading. Rim camber is prescribed by the vehicle kinematics.

### Roll-enabled runtime

On the 162-case direct-shell benchmark, the single-passage version took
95.2 µs in `f64` and 273.4 µs with eight autodiff directions. The
two-passage reference (`d801b52`) took 123.3 and 390.8 µs respectively.
Both used eight ribs and 30 panels in the final brush passage.

At 5 kN, 25 psi and 100 km/h with 2° camber and 3° slip, the steady
lateral force changed by 0.8 N and the pressure centre in the tread frame
moved by 0.28 mm. Across the 57-point cornering-stiffness sweep, the
largest difference was 1.4 N/deg. Across the additional 2,826 prescribed
state cases, from 0.25 to 12 kN, the largest road-plane pressure-centre
shift was 2.1 mm. The largest brush $F_x$ change was 222 N at 12 kN in
combined slip. Rib pressures remained nonnegative and their loads summed to
$F_z$, with mean contact pressure at or above inflation.

The brush reuses the even and odd Fourier terms at mirrored longitudinal
coordinates. Its single passage follows the tread through the configured
number of panels and evaluates the friction return. On the membrane branch,
the normalised pressure weights depend only on the panel index. The fully
adhering and fully sliding branches use the limiting forms of the same
regularised return law.

The unrolled depth gives a starting point for the corrected footprint
within the same tyre call. The solver checks the bracket against the
cambered and rolled load balance and falls back to the original bracket
when needed. The unilateral pressure projection reuses its final Cholesky
factor and load direction for the implicit tangent. The roll diagnostic
uses the analytic chord-transform slope to propagate chord length into
autodiff.

Historical median time for the two-passage evaluation with shell roll enabled, compared
with `e7ab79b` on the 162-case workload below. Both versions used 32 nonzero
shell modes, the zero mode, eight ribs and 30 longitudinal panels. The runs
were interleaved on one logical CPU.

| Kernel | Arithmetic | Before [µs] | After [µs] | Reduction |
| --- | --- | ---: | ---: | ---: |
| Direct | `f64` | 185.7 | 134.9 | 27% |
| Direct | 8-direction AD | 482.3 | 411.1 | 15% |
| Optional table | `f64` | 175.6 | 136.2 | 22% |
| Optional table | 8-direction AD | 449.7 | 396.0 | 12% |

With either kernel, footprint dimensions, individual rib loads, brush
forces, heat, shell roll and overturning moment reproduced the reference to
roundoff. Normal load closed and mean contact pressure stayed at or above
inflation in all 162 cases. The largest change between corresponding
autodiff derivatives, scaled by $\max(1, |d_\mathrm{ref}|)$, was
$5.8\times 10^{-10}$. The 57 cornering-stiffness points and 808 steady
lateral and longitudinal force points agreed to the precision of their
force-curve exports.

## Closed-form lateral belt reference

The lateral belt uses the constant-coefficient periodic beam operator
$EI\,v''''-T\,v''+k v$ on length $L=2\pi R$. The roots of its homogeneous
equation give a periodic Green function. Define

$$
r_\pm^2=\frac{T\pm\sqrt{T^2-4EI k}}{2 EI},\quad
g_r(s)=\frac{e^{-r d}+e^{-r(L-d)}}{2r(1-e^{-rL})},\quad
d=\min_{j\in\mathbb{Z}} |s-jL|.
$$

Then the unit lateral force response is

$$
G(s)=\frac{g_{r_-}(s)-g_{r_+}(s)}{EI(r_+^2-r_-^2)}.
$$

The unit point-couple response is $-G'(s)$ with the model's sign convention.
Complex-conjugate roots yield a real response. At equal squared roots the
divided difference is replaced with its derivative limit. This solution
sums the infinite Fourier series. The running model retains its 24 lateral
force harmonics and 64 point-couple harmonics. In the example construction
at 25 psi, the closed-form centre stiffness differs from the finite series
by about 0.002% laterally and 1.6–1.7% in yaw between standstill and 200 km/h.

If the ring radius and foundation are fixed, the Fourier denominator parts
$EI(k_n)^4+k$ and $(k_n)^2$, with $k_n=n/R$, can also be precomputed per tyre.
Live tension contributes $T(k_n)^2$. The full response amplitudes still
depend on the current tension and loads.

## Widthwise lateral belt deflection

The lateral belt currently has one displacement field $v_0(x)$, shared by
all passage ribs. Rib pressure, passage length, temperature, and camber
kinematics can differ across the tread. Different lateral belt displacements
at a common longitudinal coordinate would require an additional structural
degree of freedom across the width.

A first extension of the ring is
$v(x,y)=v_0(x)+q_1(x)\eta+q_2(x)(\eta^2-1/3)$ with $\eta=2y/W$ and $W$
the full tread width. The first mode gives opposing shoulder shifts.
The second gives a centre-to-shoulder difference on both sides. Both are
zero-mean under a uniform width measure. The centreline and warp loads
come from projecting the rib tractions onto the same basis. The rotating
orthotropic shell can supply modal stiffness through the laminate
transverse extension and in-plane shear terms and casing restraint.
Coupling to the radial displacement is needed if normal load and camber
drive the warp. The basis retains the periodic Fourier representation in
$x$ and adds a small coupled stiffness matrix for each harmonic.

Gruber, Sharp and Crocombe report widthwise belt deflection and unequal
rib shear for a cambered racing tyre. Their results establish a mechanism.
Its magnitude depends on the construction. The current model keeps the
shared belt pending a width-resolved displacement or shear comparison for
this construction. [Gruber et al. (2012)](https://doi.org/10.1080/00423114.2011.586428)


## Evaluation benchmark

Release build, one logical CPU, eight ribs, 30 longitudinal intervals and
162 loaded rolling cases. Speeds were 50, 100 and 200 km/h, loads were 2, 5
and 8 kN, pressures were 20, 25 and 30 psi, and cambers were 0° and 3°.
Times are medians in microseconds per call from interleaved runs against
commit `1a9d899`. The contact stage times the public contact-only API.

| Kernel | Arithmetic | Contact before | Contact after | Full tyre before | Full tyre after |
| --- | --- | ---: | ---: | ---: | ---: |
| Direct | `f64` | 57.6 | 57.0 | 125.4 | 118.6 |
| Direct | 8-direction AD | 109.0 | 105.7 | 296.8 | 290.1 |
| Optional table | `f64` | 37.2 | 38.9 | 95.8 | 96.9 |
| Optional table | 8-direction AD | 69.5 | 72.4 | 264.2 | 246.2 |

Footprints, midspan pressures and brush forces reproduced the baseline to
the exported precision. The largest change in any measured AD direction
was below $1.5\times 10^{-9}$ when divided by the greater of the absolute
reference derivative and one. Tests cover the public stages and the
combined path at eight and twenty ribs, in rolling and stationary contact.

## Moving brush mesh for coupled shell contact

The reduced shell solves the unilateral contact equations on eight fixed
lateral rows with 17 longitudinal nodes from midspan to the forward limit.
It mirrors the solution fore–aft. The setup's `nrows` and `nnodes_x` select
the brush resolution independently.

The shell supplies a signed closure at its nodes. A cubic transition
integrated between neighbouring nodes gives each interval's contact
fraction. The regularisation band is of order $R\,\Delta\phi^2$, where
$\Delta\phi$ is the angular spacing of the shell nodes. It shrinks towards
lift-off. This is a reconstruction of the contour at finite shell resolution.
Local contact fractions give a footprint width, centroid and area. Over a
connected footprint, width and centroid recover the left and right edges.
An isolated island contributes its own area to this equivalent contour.
A smooth cap scales the chord lengths near the minimum mean pressure
constraint $A\le F_z/p_{\rm inflation}$. It preserves the transferred load.

The pressure field uses nonnegative quadratic basis functions to spread
each shell reaction across neighbouring positions. The lateral weights
are normalised over the reconstructed width. In the rolling direction
the pressure coordinates are fractions of the local chord, so a moving
brush row can use one area-equivalent chord and one pressure profile.
If $A_i$ is the area and $F_i$ is the normal load obtained by integrating
the field over brush row $i$, then

$$
\Delta y=\frac{y_R-y_L}{N_{\rm rows}},\qquad
L_i=\frac{A_i}{\Delta y},\qquad
\Delta x_i=\frac{L_i}{N_{\rm nodes}}.
$$

The brush uses the integral of the continuous longitudinal pressure over
each longitudinal node's interval divided by $\Delta x_i$. The pressure
is zero at the chord endpoints. The integrals recover $F_i$ by row and
$\sum_i F_i=F_z$ over the footprint. The transfer uses closed-form pressure integrals within the existing
brush pass. The shell active-set solve and
the local friction return still have switching surfaces, so the composed
model can retain slope changes.

## CLT belt bending footprint

Set `use_clt_bending_patch` to 1 on a NaturalShape tyre to use the
pressurised footprint with a belt bending correction. The inflated crown and
its centrifugal geometry correction follow the natural construction. The
normal load closure uses inflation and the circumferential curvature work
of the cord laminate.

For circumferential curvature C_x and local indentation delta, the
geometric half-chord is

$$
\delta=[h-g_\gamma(y)]_+,\qquad a=\sqrt{2\delta/C_x}.
$$

The trial displacement is the smoothed geometric overlap
$w_b=G_\ell * [\delta-C_x x^2/2]_+$, where
$G_\ell(x)=\exp(-|x|/\ell)/(2\ell)$ and
$\ell=\sqrt{D_{11}/N_x}$. $N_x$ is the inflated hoop resultant per
unit belt width, scaled with gauge pressure and augmented by centrifugal
tension from the belt and tread. The filter uses the bending–tension length
to spread the curvature change at the longitudinal contact edge. It is a
trial field for the energy estimate. The geometric chord prescribes the
contact boundary independently of that field.

The circumferential CLT stiffness at the laminate mid-plane is

$$
D_{11}=\frac13\sum_k\overline Q_{11}^{(k)}
              (z_k^3-z_{k-1}^3).
$$

This strip estimate holds the incremental in-plane strain, lateral
curvature and twist fixed when evaluating bending work. For the present
two equal plies at opposite angles, $D_{11}=A_{11}H^2/12$ with total
belt laminate thickness $H$. The front and rear configurations give
the same $D_{11}=17.55$ N m directly from the ply properties.

Differentiating $(D_{11}/2)\int (w_b'')^2\,dx$ with respect to
$\delta$ gives the added bending line load, in N/m,

$$
f_b(y)=
\frac{D_{11} C_x}{2\ell}
\left[1-\left(1+t+\tfrac12t^2\right)e^{-t}\right],
\qquad t=\frac{2a}{\ell}.
$$

The scalar normal load solution enforces
$F_z=\int [2a(y)p_{\rm tyre}+f_b(y)]\,dy$ in projected road area.
The extra load is positive and vanishes at first contact. Differentiation
uses the derivative of this same load balance. The existing projected
shell pressure stage redistributes the CLT load increment. The pressure
profile along each row follows its configured longitudinal shape.

### Coupled footprint and pressure

The next step is to solve the loaded crown and normal pressure in one
reduced system. Factor the CLT shell Fourier blocks once at initialisation,
and retain the inflated prestress, pressure work and fixed-bead boundary
conditions. The bending energy is
$\tfrac12\Delta\boldsymbol\kappa^\mathsf T D\Delta\boldsymbol\kappa$.
With engineering twist curvature, $D_{22}$ controls cross-tread bending,
$D_{12}$ couples it to circumferential bending, and $D_{66}$ resists twist.
Use the full $A,B,D$ coupling if the two-ply stack remains unsymmetric.

Represent the lateral pressure field with a mean, an odd mode and a
symmetric quadratic mode on the moving footprint. The odd mode can move
pressure towards the cambered side. The quadratic mode can load both
shoulders or the tread centre according to the solved compatibility.
Start with a normalised longitudinal quartic within each chord.

In a trial contour, recover normal shell displacement from the pressure
using the precomputed Fourier blocks. Update the contour from the
displaced gap, and solve its boundary residual together with the
mean, odd and quadratic projections of the interior gap. A convenient
positive unknown is a logarithmic pressure amplitude. Normalising its
integral imposes the given $F_z$ at every solve step. Use a small
safeguarded Newton solve and differentiate the converged residual
implicitly. Check residual penetration and separation, exact load,
$A\le F_z/p_{\rm tyre}$, symmetry under mirrored camber and grid
refinement before enabling shear roll in this solve.

## Corona resolution check

The supplied-crown Corona example uses eight lateral rows and 30
longitudinal panels. To try a coarser grid, change `tyres.<corner>.nrows`
and `tyres.<corner>.nnodes_x` for all four corners in a copy of the setup.
Keep the compound, flash heating, and other settings fixed when comparing.
The figures below are relative to that example's 8 × 30 grid.

| Grid | Upright Cfy at 8 kN, front / rear | Upright peak lateral force, front / rear | Cambered peak lateral force, front / rear | Largest sampled lateral force difference |
| --- | ---: | ---: | ---: | ---: |
| 4 × 8 | −8.1% / −6.7% | +9.4% / +9.1% | +10.7% / +10.7% | 1.78 kN |
| 4 × 10 | −5.9% / −5.0% | +7.1% / +6.8% | +7.7% / +7.9% | 1.41 kN |
| 4 × 12 | −4.4% / −3.9% | +5.5% / +5.2% | +5.9% / +6.0% | 1.11 kN |

The upright equilibrium runs used 25 psi, 100 km/h and 8 kN. The
cambered runs used 30 psi, 200 km/h, 6 kN and 3° camber. Lateral sweeps
used zero longitudinal force. The resolution change matters away from
the peak as well. The coarse grids are throughput options for studies
that tolerate these errors. The example ships with the 8 × 30 grid.
