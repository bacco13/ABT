# Belt integration and brush resolution

The `speed` branch starts at `b72bf0d` on `tidyUp`. `setup_01.json` and
`examples/crown_tyre_setup.json` select compact 10 on all four corners.
Each lateral row uses two intervals across the estimated adhesion zone and
eight downstream. Forma defaults to 32 pressure modes. The supplied
`setup_01.json` sets the front and rear orders explicitly as described below.
The original comparison uses a 30-step uniform baseline.

## Orma contact optimisation

This comparison starts at `683c6d2`, with eight lateral rows and compact 10
on each corner. The Forma profile times two geometry solves, the lateral and
normal roll projections, and the pressure projection separately. The same
single-tyre workload spans 2, 5 and 8 kN, 20 to 30 psi, 50 to 200 km/h, 0°
and 3° camber, and combined slip. In the initial instrumented pass, the
32-mode build spent approximately 17.2 µs per tyre on geometry, 4.4 µs on
roll and 27.5 µs on pressure. The modal contraction accounted for 23.5 µs
of the pressure time. With eight modes, geometry was the largest stage.

The direct pressure projection still assembles the same $B^\mathsf{T}CB$
matrix. Each strip's chord vector now carries its radial and axial camber
weights before entering the strip-pair loops. The normal and mixed bands
share the radial receiver vector. This reduces repeated work and keeps all
chord vectors in one contiguous allocation. The pressure solve still uses
the same nonnegative active set, total normal force and implicit tangent.

For the modal spectrum, $z=na$ for harmonic $n$ and chord half-angle $a$.
Factoring $3/z^3=(3/n^3)/a^3$ gives one reciprocal chord angle and constant
mode factors. The same factorisation provides $1/z$ for the analytic
spectral derivative. The small-angle series and its crossover stay in place.

The footprint solve now tries the preceding load trial's edges as seeds for
the next intersection with the crown. The first trial starts at the
shoulders. Newton steps must stay between the crown minimum and shoulder.
Difficult intersections go through the existing bracketed solver. This
speeds up finding the same edges in the same load-balance equation.

For each of the 32- and eight-mode setups, the comparison includes 2,640
force, moment and cornering-stiffness samples across front and rear tyres
and four operating points. The largest force and moment differences were
at the CSV rounding level. The 2,826-state Forma grid gave a maximum
normalized passive-output difference of $1.5\times10^{-13}$ and a maximum
eight-direction derivative difference of $6.5\times10^{-11}$ across both
resolutions. The normalization is the absolute difference divided by
$\max(1,|\text{reference}|)$.

The portable release benchmark used one logical CPU on an AMD EPYC 9V74.
Each result is the reciprocal of the median step time from four interleaved
runs, each with three repeats of 1,200 full-vehicle RK4 steps.

| Forma pressure modes | Before (kHz) | After (kHz) | Change |
| --- | ---: | ---: | ---: |
| 32 | 0.827 | 0.955 | +15.5% |
| 8 | 1.133 | 1.163 | +2.6% |

The 32-mode timing ranges were 0.804–0.854 kHz before and 0.921–1.016 kHz
after. With eight modes, the run ranges overlap.

Temporary thread-CPU timers also measured the 32-mode stages during the
whole-vehicle workload. The values are per corner evaluation, averaged over
81,920 calls per run and two interleaved runs per build. The contraction row
is part of the pressure total. Instrumentation enters these
times, while the RK4 rates above come from ordinary release binaries.

| Orma stage | Before (µs) | After (µs) |
| --- | ---: | ---: |
| Geometry, unrolled and rolled | 18.3 | 16.3 |
| Lateral and normal roll | 4.7 | 4.1 |
| Pressure | 31.1 | 24.3 |
| Included in pressure, modal contraction | 26.4 | 20.1 |

### Reusing the crown and converged quadrature

The baseline for this pass is `ad07490`. The unrolled contact passage carries
the prepared section through the current RHS evaluation. The rolled solve
and both roll projections use its speed-dependent crown, radius, width,
camber and normal-law inputs. The rolled solve updates the clearance slope
and solves its own footprint at the prescribed load.

For passive road-projected geometric contact with up to 16 lateral rows
and zero pressure taper, the depth solver retains the area and normal-load
Gauss sums from the accepted trial. It uses the existing relative load
tolerance of $10^{-14}$ and normalizes the final row loads to the prescribed
$F_z$. The legacy membrane uses the same footprint arithmetic at every
taper setting, including zero taper. The ordinary quadrature also covers
larger grids and the free-arc law. Active scalars lift the converged root
through the existing implicit row integrals.

The instrumented full-vehicle workload gave the following CPU times per
tyre evaluation. Each entry represents two interleaved runs per build,
using 81,920 tyre evaluations per run.

| Forma pressure modes | Stage | Before (µs) | After (µs) |
| ---: | --- | ---: | ---: |
| 32 | Geometry, unrolled and rolled | 17.7 | 15.4 |
| 32 | Lateral and normal roll | 4.5 | 4.4 |
| 32 | Pressure | 26.6 | 26.0 |
| 8 | Geometry, unrolled and rolled | 16.6 | 15.0 |
| 8 | Lateral and normal roll | 2.6 | 2.8 |
| 8 | Pressure | 13.3 | 14.1 |

The ordinary single-core release benchmark timed six interleaved Forma
runs per build, each with three repeats of 1,400 or 2,100 RK4 steps. The
rates are reciprocals of the median step times. The crown variants are
two-run spot checks with three repeats of 1,600 steps per run.

| Setup | Before (kHz) | After (kHz) |
| --- | ---: | ---: |
| Forma, 32 pressure modes | 0.980 | 0.985 |
| Forma, 8 pressure modes | 1.235 | 1.347 |
| Arcus | 2.594 | 2.704 |
| Corona | 3.586 | 4.298 |

Both Forma timing ranges overlap. The 32-mode runs covered 0.903–1.074 kHz
before and 0.914–1.121 kHz after. The eight-mode median was 9.1% higher.
The corresponding ranges were 1.157–1.424 kHz and 1.088–1.452 kHz.

The Forma force, moment and cornering-stiffness sweeps matched within
$2.0\times10^{-10}$ in their reported units. The additional Arcus and Corona
curve checks matched within $1.1\times10^{-7}$ in their reported units. At each
Forma pressure resolution the 2,826-state grid yielded 62,172 outputs. The
largest normalized passive difference was $9.9\times10^{-13}$, and the
active outputs and all eight tangent directions matched at the printed
precision. The independent row test covers 0.2 N through 16 kN, both camber
signs, membrane and CLT normal laws, and the transition to the wide-grid
quadrature.

## Runtime options

| Option | Role |
| --- | --- |
| Lateral belt edge integration | The regularized harmonic brush takes the difference of the belt positions already evaluated at the interval edges. With $\dot{x}=-V_r$, their difference integrates the lateral convective velocity over the interval. The longitudinal strain still uses the midpoint. |
| `tyres.<corner>.shell_projection_modes = 8` | Retains eight nonzero modes and the zero mode in the Forma shell pressure solve. This affects the pressure projection, keeping Tiber's belt response unchanged. The contact solver still closes the integrated normal load. |
| `nnodes_x = 16`, `brush_adaptive_mesh = 1` | A symmetric moving grid changes continuously with local adhesion demand. Opposite chord coordinates share belt evaluations. |
| `nnodes_x = 8`, `10` or `12`, `brush_adaptive_mesh = 1` | A compact grid assigns a quarter of its longitudinal steps, rounded down, to the estimated entry adhesion zone. The partition moves continuously with slip, load and grip. |
| `brush_adaptive_mesh = 0` | Uniform grid at the selected interval count. |

The compact path integrates the force, moment and elastic energy of a
linearly deflecting element in sticking intervals. It fades the quadrature
through the regularized return band. Classification and frictional heat
still come from one causal brush passage. The estimate used to place the
mesh makes no extra brush call. The node-count convention gives one more
edge than brush steps, as with the existing `nnodes_x` key.

For interval area $A$, entry and exit tractions $\tau_0,\tau_1$, and moment
arms $r_0,r_1$, the sticking integrals per traction component are

$$
F=A\bar\tau,\qquad
M=A\left(\bar r\bar\tau+\frac{(r_1-r_0)(\tau_1-\tau_0)}{12}\right),\qquad
\bar\tau=\frac{\tau_0+\tau_1}{2},\quad \bar r=\frac{r_0+r_1}{2}.
$$

The formula is exact for linear traction and lever arm within the interval.
The trial still approximates the location and extent of the sticking zone
and resolves transitions only at the available brush intervals.

The moving grid integrates the normalized pressure over each actual interval.
Surface flash heating uses the exact finite-interval Green weights for the
resulting transit times, skipping zero passive flux contributions. Active
zero fluxes carry their tangent terms. Setups with other step counts, the
legacy unregularized return, finite-depth flash probes or a quadratic ring
pressure use the uniform grid at the configured interval count.

## Belt calculation on compact 10

At initialisation, Tiber stores the existing analytic projection weights
contiguously by Fourier mode. At runtime, each live mode contributes to a
whole coefficient vector, so the compiler can evaluate adjacent coefficients
in parallel. Each coefficient accumulates the modes in the original order.
The edge-integrated regularized path prepares the lateral displacement
series. The legacy midpoint path also prepares the lateral slope series.

For compact passive harmonic brushes, each group of four longitudinal
locations advances the existing Clenshaw recurrences together. The final
group repeats its last coordinate to fill the vector, then stores only the
requested samples. Active evaluations use the single-location tangent
stencil. A group containing an out-of-arc location also uses the single-location
path. Outside the arc, Tiber evaluates the original Fourier series directly.

For axial stretching, the fundamental chord angle $a$ is evaluated once.
Sines and cosines for all 48 harmonic loads follow the same recurrence,

$$
q_{n+1}=2\cos(a)q_n-q_{n-1}.
$$

The analytic transform of the prescribed axial traction uses its small-angle
series near zero. The Fourier orders, laminate warp, constitutive response
and slip kinematics carry through to the faster calculation.

### Belt profile and curve agreement

The timing baseline is `85a2817`. Both builds used the same compact-10 grid.
In an instrumented single-tyre Forma run with eight pressure modes, the
measured belt work in the brush dropped from about 18.3 µs to 9.8 µs per
tyre evaluation. Projection fell from 5.6 to 2.3 µs, and lateral and axial
sampling fell from 12.6 to 7.5 µs. These are means of two interleaved runs,
using the first 8,192 evaluations of each. The timers enter the measured
code path.

At fixed compact-10 resolution, front and rear steady-state force and
moment curves agree to the CSV precision. A separate Forma sweep covered
2,826 prescribed states and 62,172 outputs for each pressure resolution.
The largest passive change was $1.2\times10^{-13}$ and the largest
eight-direction tangent change was $1.8\times10^{-11}$, using the absolute
difference divided by $\max(1,|\text{baseline}|)$.

The following differences include the change from uniform 30 to compact
10 on both axles. Forma retains 32 pressure modes in this comparison.

| Model | Max $F_y$ change (N) | Max $F_x$ change (N) | Max lateral-sweep $M_z$ change (N·m) | Max longitudinal-sweep $M_z$ change (N·m) |
| --- | ---: | ---: | ---: | ---: |
| Forma | 206 | 233 | 28.9 | 11.8 |
| Arcus | 352 | 362 | 33.6 | 14.6 |
| Corona | 315 | 362 | 46.1 | 28.5 |

### Full-vehicle RK4 throughput on compact 10

Portable release build on an AMD EPYC 9V74, pinned to one logical CPU per
run. Each value is the median of five interleaved runs. A run timed three
repeats of 1,300 or 1,500 RK4 steps. Ranges show the lowest and highest run
rates. Each pair uses the same setup and compact-10 brush.

| Tyre | Before belt changes (kHz) | After belt changes (kHz) |
| --- | ---: | ---: |
| Forma, 32 pressure modes | 0.697 (0.654–0.760) | 0.805 (0.765–0.866) |
| Forma, 8 pressure modes | 0.895 (0.864–0.997) | 1.102 (1.094–1.148) |
| Arcus | 1.868 (1.736–2.001) | 2.265 (2.103–2.766) |
| Corona | 3.725 (3.279–4.099) | 3.610 (3.108–3.999) |

Corona uses the analytical polynomial belt on the supplied crown setup and
its measured ranges overlap. The Forma and Arcus gains come from the harmonic
passage work. All these portable configurations remain below 5 kHz.

## Reproduce the comparisons

Use `setup_01.json` for Forma or `examples/crown_tyre_setup.json` for the
supplied-crown models. Copy a setup and adjust all four corners to compare
resolutions. The 30-step uniform baseline uses `nnodes_x = 30` and
`brush_adaptive_mesh = 0`. Build the release benchmark and run it with the
selected setup and family.

```sh
cargo run --release --example vehicle_ode_bench -- setup_01.json forma 1000 3
cargo run --release --example vehicle_ode_bench -- my-speed-setup.json forma 1200 3
```

The first printed rate times one fixed-state RHS evaluation. The second
times complete vehicle RK4 steps at 100 µs, with the four tyre states
evolving together with the chassis. The running test starts at 30 m/s,
settles for 2,000 steps, and times three repeats at the same initial state.
`tyre_tools` or [PneumoVis](../tools/pneumovis.md) run the steady-state
force and moment curves for the same setup.

## Original mesh comparison

Single logical CPU on an AMD EPYC 9V74, portable release build, passive
`f64` evaluation. Reported rates are medians of three repeats.
The 30-step and compact comparisons were timed in separate batches.
All coarse Forma configurations use eight pressure modes and all grids
retain eight lateral rows.

| Model | Baseline 30 | Edge 30 | Edge 30 / 8 modes | Uniform 16 | Adaptive 16 | Compact 12 | Compact 8 | Uniform 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Forma | 0.747 | 0.798 | 0.957 | 0.970 | 1.135 | 0.987 | 1.115 | 1.229 |
| Arcus | 1.315 | 1.542 | — | 2.103 | 1.949 | 1.849 | 2.256 | 2.833 |
| Corona | 3.233 | 3.236 | — | 3.685 | 3.495 | 3.815 | 4.232 | 4.485 |

Units are kHz of full-vehicle steps. The adaptive-16 column is from the
separate equal-budget mesh trial. The compact columns share a timing batch
with uniform 16 and uniform 8. Small timing differences vary between runs.
The standard Corona displacement is linear/quadratic, so its midpoint
path already integrates lateral motion and was retained.

## Force and moment errors

These are maximum absolute differences from the 30-step baseline, over
both axles and all sampled slip angles and ratios. The three steady-state
operating points were upright at 8 kN, 25 psi and 100 km/h, cambered at
6 kN, 30 psi, 200 km/h and 3°, and upright at 0.5 kN, 25 psi and 100 km/h.
The lateral sweeps were solved at zero longitudinal force. The raw sweeps
also record cornering stiffness across the sampled loads.

| Model / case | Max lateral force difference (N) | Max longitudinal force difference (N) | Max lateral-sweep $M_z$ difference (N·m) | Max longitudinal-sweep $M_z$ difference (N·m) |
| --- | ---: | ---: | ---: | ---: |
| Forma edge 30 | 0.37 | 0.003 | 0.014 | <0.001 |
| Forma edge 30 / 8 modes | 3.37 | 5.48 | 0.97 | 0.21 |
| Forma uniform 16 | 239 | 260 | 31.7 | 8.3 |
| Forma adaptive 16 | 271 | 291 | 29.1 | 9.2 |
| Forma compact 12 | 139 | 195 | 27.4 | 6.2 |
| Forma compact 8 | 284 | 299 | 29.4 | 14.4 |
| Forma uniform 8 | 704 | 780 | 104.5 | 24.4 |
| Arcus uniform 16 | 281 | 284 | 19.8 | 8.0 |
| Arcus compact 12 | 181 | 191 | 24.1 | 6.7 |
| Arcus compact 8 | 451 | 452 | 30.9 | 17.6 |
| Arcus uniform 8 | 851 | 862 | 64.8 | 24.8 |
| Corona uniform 16 | 797 | 284 | 61.6 | 5.8 |
| Corona compact 12 | 340 | 191 | 37.0 | 12.2 |
| Corona compact 8 | 492 | 452 | 45.1 | 31.8 |
| Corona uniform 8 | 1,931 | 862 | 185.6 | 14.1 |

The compact-8 grid improves the force and lateral aligning-moment errors
relative to uniform 8 while trading some throughput for integrated
sticking and centred sliding moments. Compact 12 improves the tested
Forma and Corona force and lateral moment curves relative to uniform 16,
with similar measured throughput. Corona's longitudinal-sweep moment
error increases on the compact grid. For lower cost at the existing
calibration, the 30-step, eight-pressure-mode Forma trial has the
smallest curve changes of the reduced settings. The pressure-order reduction
remains an explicit setting for each setup.

## Numerical checks

The focused construction-tyre tests compare autodiff against centred
finite differences through brush forces, aligning moment, projected
footprint and flash temperature. They cover forward and reverse combined
slip, reduced pressure modes, all four adaptive interval counts, and a
positive load below 1 N. Separate checks verify reverse drive and braking
signs and force roll-off through lift-off. Unit tests cover pressure-load
closure over nonuniform intervals and the exact thermal convolution for
variable intervals with and without a sparse heat history.

## Pressure projection and contact reuse

The pressure solve still assembles the modal compliance on the rolled
footprint and solves for nonnegative row loads at the prescribed normal
resultant. The usual eight rows use contiguous inline storage for the
compliance, Cholesky factor and active-set vectors. The complete pressure
spectrum uses a fixed-length contraction. Configured mode and row counts
remain supported. The autodiff path still differentiates the final active
contact system.

The passive path can reuse one unrolled footprint and its lateral roll
influence per tyre. Reuse requires exact agreement in load, inflation
pressure, camber, angular speed, crown radius and row count. Parametrisation
clears the stored result. The current lateral force still sets the shear
roll, and the corrected geometry solve still starts at the unrolled depth.
Pressure projection and the normal contribution to roll use the corrected
footprint on every evaluation. Autodiff evaluates the unrolled calculation
with the live derivatives.

Compact Stria uses one batch loop for midpoint strains and edge
displacements, with inline buffers reused across lateral rows. It evaluates
the side of the belt used by each compact node. Thermos stores compact
passage edges and heat pulses inline and applies the same variable-interval
semi-infinite surface convolution. The compact grid still uses ten
intervals. The dynamic benchmark still advances the 29 tyre states with
RK4 at 0.5 ms.

The single front Forma sweep holds 5 kN, 25 psi and 100 km/h with zero
camber and longitudinal slip. It holds zero slip angle for 0.25 s, followed
by 20 s of a ±4° sine wave with a 4 s period. Each timed repetition contains
40,500 RK4 steps. The table reports median thread CPU time per complete
step on an AMD EPYC 9V74, against commit `589bb5b`.

| Pinned logical core | Baseline [µs] | Optimised [µs] | Baseline [kHz] | Optimised [kHz] |
| --- | ---: | ---: | ---: | ---: |
| 0, three repeats per build | 217.42 | 210.08 | 4.60 | 4.76 |
| 1, baseline–optimised–optimised–baseline | 290.83 | 209.92 | 3.44 | 4.76 |

All 405 sampled dynamic outputs and the 2,988 passive and autodiff operating
points match the baseline at the recorded precision. A varying load,
pressure, camber or speed can reduce nominal footprint reuse in a vehicle
simulation.

### Historical AVX experiment

The current branch uses the portable pressure contraction on all CPUs.
The figures below describe the earlier AVX experiment.

Re-profiling the same Forma sweep at `401f1de` put 53.0% of RHS time in
Orma and 43.2% in Stria. The largest individual kernel was the
strip-pair contraction of the pressure harmonics, at 12.31 µs per RHS
and 23.4% of total RHS time. The rest of the pressure projection took
7.00 µs, and the rolled footprint geometry took 5.81 µs.

The experiment used an x86-64 AVX dispatch for the full passive pressure
spectrum and evaluated the same contraction with four double-precision lanes. It keeps the
four-lane summation order, the tail modes and the scalar rounding of
the individual multiplies and adds. Other targets and pressure orders
use the portable contraction. The autodiff equations use the same
existing path.

In the instrumented comparison the contraction went from 12.31 to
9.65 µs per RHS. In separate timings with the instrumentation removed
and one logical core pinned, the median went from 203.07 to 187.15 µs
per 0.5 ms RK4 step, or 4.92 to 5.34 kHz. Baseline and optimised builds
matched the recorded force, moment, temperature and state histories.

### Work inside the Stria node loop

The finer profile samples one passage in 31 and measures a no-work
timestamp control. The estimates put kinematics and pressure, sliding
work and elastic energy, and the temperature-dependent friction cap
among the largest parts of the node loop. These small scope timings are
sensitive to instrumentation and should be compared alongside the full
sweep.

The parabolic and fourth-power pressure averages now use the algebraic
difference of powers. For example, with fourth-power pressure and
normalized edges l and h, the average of x⁴ is
(h⁴ + h³l + h²l² + hl³ + l⁴) / 5. This removes the division by interval
width and gives the finite limiting value at coincident edges. Other
pressure exponents use the general integral. A passive node at the exact
row-entry temperature reuses the entry friction coefficient. Active
evaluations still propagate the local temperature derivative.

On the same single-tyre sweep at 0.5 ms, the portable baseline and the
selected change took median CPU times of 222.06 and 217.08 µs per RK4
step on one pinned core. The run ranges overlap. The dynamic force
traces match at the output precision, and the operating grid matches
to floating-point roundoff for values and autodiff.

## Orma resolution and footprint stopping tolerances

The projected-shell path can use different cutoffs for the pressure
projection and for the shell-roll influence. The cutoffs are the
highest retained nonzero harmonics, with the constant mode included
in each projection.

| Per-corner setting | Default | Role |
| --- | ---: | --- |
| `shell_projection_modes` | 32 | Pressure compliance projected onto the contact rows |
| `shell_roll_modes` | Pressure cutoff | Crown roll from lateral loading and normal pressure |
| `footprint_load_relative_tolerance` | 1e-14 | Stop the geometric Newton solve when the relative quadrature load residual meets this bound |
| `footprint_edge_tolerance_m` | 1e-13 | Stop a seeded contact-edge Newton solve when its lateral step meets this bound |

The tolerances apply to the fast geometric solve. The bracketing
fallback retains its original tolerances. The lateral row count, Gauss
rule, contact load normalisation and Tiber Fourier resolution are
independent of these settings. Contact rows are normalised to the
prescribed normal load after the footprint solve.

On the front Forma dynamic sweep at 5 kN, 25 psi and 100 km/h, a moderate
setting of 1e-6 relative load residual and 1e-7 m edge step reduced
average load quadratures from 3.86 to 2.81 per RHS. Keeping 32 roll
harmonics with eight pressure harmonics gave a paired CPU median of
186 µs per 0.5 ms RK4 step, against 248 µs for 32 pressure and roll
harmonics with the strict tolerances. A quiet rerun on one pinned core
measured 215 to 168 µs per step, or 4.65 to 5.94 kHz. The largest sweep differences
were approximately 0.00009 N in Fx, 0.0021 N in Fy, 0.145 N m in Mx
and 0.00014 N m in Mz. Sixteen pressure modes with full roll preserves
the broader brush Jacobians more closely. The 32/32 moderate setting
is the closer match for derivative-sensitive work.

At the loose 1e-4 and 1e-6 m setting, the small changes in force traces
understate the larger finite-difference errors at solver stopping
boundaries. The implicit autodiff differentiates the contact equations
at the accepted root, so the finite-difference test matters when that
root stops early.

### Forma setup within a 10 N force budget

`setup_01.json` uses 12 pressure harmonics at the front, eight at the rear,
and 12 roll harmonics at all four corners. Both axles use a relative
footprint load tolerance of $10^{-8}$ and an edge tolerance of $10^{-8}$ m.
The compact-10 brush remains in use. The strict reference uses 32 pressure
and 32 roll harmonics, a relative load tolerance of $10^{-14}$, and an edge
tolerance of $10^{-13}$ m. The same Tiber belt modes are used in both cases.

The force budget is the peak of $\sqrt{(\Delta F_x)^2+(\Delta F_y)^2}$
against the strict reference. The prescribed-state check evaluates 4,608
conditions per axle, covering 0.25–12 kN, 20–30 psi, 50–200 km/h, up to
5° camber in both directions and combined longitudinal and lateral slip.
It checks the brush target and the force applied through the carcass states.
The dynamic check uses the same 0.5 ms single-tyre RK4 sweep at 100 km/h,
25 psi and zero camber, with 0.25 s at zero slip angle and a 20 s lateral
sine sweep at ±4° with a four-second period.

Eight roll harmonics gave force errors above 10 N in the dynamic check
at 8 kN, with most of the error in longitudinal force. The roll
projection changes the lateral slope of the section, so the brush
receives different row lengths, centres and normal forces even at zero
commanded longitudinal slip.

| Axle | Pressure / roll harmonics | Peak grid force difference | Peak dynamic force difference | RK4 reference → selected |
| --- | ---: | ---: | ---: | ---: |
| Front | 12 / 12 | 6.88 N | 8.27 N at 8 kN | 4.21 → 5.24 kHz |
| Rear | 8 / 12 | 6.78 N | 7.73 N at 10 kN | 4.34 → 5.73 kHz |

Dynamic force and moment peaks are taken from samples 50 ms apart at
loads of 2, 5, 8, 9, 10 and 12 kN. The peak dynamic $M_x$ differences
were 2.14 N·m front and 2.61 N·m rear. The corresponding $M_z$ peaks
were 0.66 and 0.83 N·m. CPU rates are the reciprocals of median paired
step times at 5 kN, with two repeats per axle on one pinned core each.

Tightening the footprint tolerances to $10^{-8}$ removed the additional
finite-difference discrepancies observed at 8 kN front and 10 kN rear
with the moderate setting. At 5 kN, the 99th-percentile normalised
AD–FD difference was below $6\times10^{-8}$ on both axles.
One front sample at 0.30 s was sensitive to the finite-difference camber
step. Reducing that step from $2\times10^{-7}$ to $2\times10^{-8}$ rad
reduced the largest normalised discrepancy at that sample from 3.9%
to $1.7\times10^{-7}$.
Zero-slip $M_x$ tangent outliers also occur in the strict reference.
The projected footprint now uses the accepted Newton root for both passive
and active values. The depth and edge corrections contribute their
derivatives on this path. This keeps the passive and autodiff vehicle
trajectories aligned when the solver stops with a finite load residual.

On the instrumented front 5 kN sweep, Orma accounted for about 42% of
RHS time, Tiber for 22%, Stria for 22%, and Thermos for 7%. Tiber includes
belt sampling inside the brush, and Thermos includes flash heating.
Pressure projection accounted for about 29% of the full RHS, geometry
8%, and the roll projection 3%. These are rounded profiling estimates.

### Precomputing the pressure chord contraction

The chord transform for harmonic $n$ and half-angle $a$ is

$$
h_n(a) = 3\frac{\sin(na)-na\cos(na)}{(na)^3}
= \sum_{k=0}^{\infty}\frac{3(-1)^k(na)^{2k}}{(2k+1)!(2k+3)}.
$$

At initialisation, Orma expands this analytic series in four Chebyshev
terms in $t=2(a/0.36)^2-1$. If $h(a)\approx P v(a)$, with
$v=(T_0(t),\ldots,T_3(t))^\mathsf{T}$, the fixed strip-pair kernel $K$
can be stored as $P^\mathsf{T}KP$. The three contractions carry the
normal, mixed and axial camber factors. Runtime then evaluates
$v(a)^\mathsf{T}(P^\mathsf{T}KP)v(b)$ with the live overlap weights
and chord angles. The coefficients come from the analytic transform.

The short basis is used for pressure orders from four to 12. The direct chord
contraction is blended in from 0.32 to 0.36 rad with zero slope at both
ends. The live footprint, load conservation, pressure hats, nonnegative
load solve and implicit tangent use the same equations. Explicitly
tabulated setups retain their existing path. Set
`tyres.<corner>.compress_shell_pressure = 0` to use the direct contraction
at the same pressure order.

On the 5 kN, 25 psi, 100 km/h single-tyre sweep with 0.5 ms RK4,
the front median went from 180 to 142 µs per step and the rear from 163
to 139 µs. This is 5.56 to 7.05 kHz front and 6.13 to 7.18 kHz rear on
the same setup. Each comparison interleaved 128-step blocks on one
pinned core for three repeats per axle. In the instrumented front sweep,
pressure projection
fell from 19.3 to 7.8 µs per RHS. It accounted for about 17% of the new
RHS time. The rounded split was Orma 34%, Tiber 27%, Stria 24%, Thermos
10% and other work 5%.

Across the 4,608 prescribed conditions per axle, the largest additional
in-plane brush force difference from the short basis was 0.019 N front
and 0.004 N rear. Relative to the strict 32/32 reference, the largest
dynamic in-plane force differences were 8.27 N front and 7.73 N rear.
The largest normalised 99th-percentile difference between autodiff and
finite differences across the four derivative sweeps was $3.2\times10^{-7}$.

### Tiber sampling over the normal load range

The operating range for this comparison is **250–12,000 N** of normal
load, inclusive. Tiber chooses the basis from the longest contact row
chord $L_{\max}$ and the belt radius $R$, using the half-angle

$$
a = \frac{L_{\max}}{2R}.
$$

| Footprint | Half-angle | Longest row at $R=353$ mm | Force / yaw / axial basis terms |
| --- | --- | --- | --- |
| Short | $a \leq 0.25$ rad | Up to 177 mm | 13 / 21 / 19 |
| Medium | $0.25 < a \leq 0.40$ rad | 177–282 mm | 16 / 28 / 24 |
| Long | $0.40 < a \leq 0.55$ rad | 282–388 mm | 19 / 34 / 29 |

The previous evaluator switched to direct Fourier sums at individual
coordinates outside 0.40 rad. In the new evaluator the three
Chebyshev projections are prepared at initialisation. Each represents
the same 24 lateral-force, 64 yaw-moment and 48 axial harmonics. One
projection serves the complete passage. Beyond 0.55 rad the affected
samples use direct Fourier evaluation. The basis cutoffs limit the
discarded terms of both the modal functions and their slopes.

The front geometric chord at 12 kN is about 264 mm at 25 psi, 100 km/h
and zero camber. In the 12 kN dynamic sweep at 20 psi, 200 km/h and
5° camber it reaches 368 mm with a belt radius of 351 mm. A load
cutoff alone would give both cases the same sampling policy.

The largest in-plane force change was below $3\times10^{-11}$ N across
9,216 prescribed operating points covering 20–30 psi, 50–200 km/h,
camber up to ±5°, and combined slip. The maximum normalised change in
the checked autodiff derivatives was below $4\times10^{-10}$.

On the 0.5 ms single-tyre RK4 sweep, the baseline and new evaluator
alternated 512-step blocks on the same pinned core. The rates below
are the inverse median CPU step times from two repeats.

| Load and conditions | Front before → after | Rear before → after |
| --- | ---: | ---: |
| 250 N, 25 psi, 100 km/h, zero camber | 9.47 → 10.21 kHz | 9.21 → 10.12 kHz |
| 5 kN, 25 psi, 100 km/h, zero camber | 6.93 → 7.50 kHz | 7.08 → 7.55 kHz |
| 8 kN, 25 psi, 100 km/h, zero camber | 6.56 → 6.77 kHz | 7.10 → 7.45 kHz |
| 12 kN, 20 psi, 200 km/h, 5° camber | 2.31 → 4.40 kHz | 3.83 → 4.87 kHz |

### Compact Stria passage

Stria selects the standard passive, regularised 10-node surface-heating
passage once per force evaluation. The compiler then knows the node count
and the applicable pressure, friction and heating paths throughout the
longitudinal march. Other configurations and active scalars use the general
implementation of the same node equations.

Each of the two compact-grid sections has a constant transit interval
$\Delta t$. The heat-kernel contribution from a past node in the same
section uses

$$
w_j = \sqrt{\Delta t}\left(\sqrt{j+1} - \sqrt{j}\right),
$$

where $j$ is the age in node intervals. The dimensionless weights are
constant. The time scale and actual ages of pulses from the preceding
section are still evaluated from the live mesh. The smooth radial friction
return gives the sliding distance as $s=(1-\lambda)\lVert u_\mathrm{trial}\rVert$
for return scale $\lambda$. Its slip work per unit area is $s\lVert\tau\rVert$.
These identities reuse the trial norm and projected stress. The compact
sticking-force average also supplies the moment integral, with the same
linear lever-arm covariance as the full quadrature.

The paired single-tyre sweep has a 0.25 s hold followed by 20 s of lateral
sine input, with a 4° amplitude and 4 s period. Rates below use the inverse
median CPU time for a 0.5 ms RK4 step. The two versions alternate 512-step
blocks on the same pinned core.

| Load and conditions | Front before → after | Rear before → after |
| --- | ---: | ---: |
| 250 N, 25 psi, 100 km/h, zero camber | 7.83 → 8.43 kHz | 7.88 → 8.28 kHz |
| 5 kN, 25 psi, 100 km/h, zero camber | 7.26 → 7.72 kHz | 7.31 → 7.71 kHz |
| 8 kN, 25 psi, 100 km/h, zero camber | 6.58 → 6.86 kHz | 6.95 → 7.53 kHz |
| 12 kN, 20 psi, 200 km/h, 5° camber | 3.47 → 3.70 kHz | 4.21 → 4.49 kHz |

Across 9,216 prescribed operating points, the largest in-plane force change
from the Stria pass was below $1.2\times 10^{-11}$ N. The maximum
normalised change in the checked autodiff derivatives was below
$4\times 10^{-11}$. The dynamic force difference versus the strict 32/32
reference reached 8.27 N on the available 5 and 8 kN traces. The worst
99th-percentile normalised finite-difference error across the new dynamic
sweeps at those loads was $5.1\times 10^{-6}$. The initial upright
$\partial M_x/\partial\gamma$ finite-difference probe retains its existing
sensitivity to the central-difference step.
