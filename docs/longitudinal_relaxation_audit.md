# Forma longitudinal relaxation audit

This is a diagnostic of the existing model on the `relaxLength` branch,
not a measured tyre calibration. The shell-compliance estimates below do
not change the production stiffness law.

## Effect of the former time floor

The single-tyre rig uses `setup_01.json` (front/rear, 25 psi, upright,
80 °C tread), prescribed hub and wheel speeds, and fixed normal load.
It begins at the equilibrium for zero longitudinal slip at the specified
slip angle, then steps longitudinal slip while externally integrating
the existing three carcass states. The force-response distance is the
distance to the first attainment of 1-exp(-1) of the equilibrium force
increment. Halving the adaptive RK4 distance step changed the measured
63% distances by at most 0.24%.

Representative front tyre, 4000 N, 200 km/h:

| Slip ratio [%] | Slip angle [deg] | No floor [mm] | Original 1 ms [mm] | 0.10 m floor [mm] |
| ---: | ---: | ---: | ---: | ---: |
| 0.1 | 0 | 48.2 | 64.6 | 102.8 |
| 1 | 0 | 43.9 | 62.8 | 101.9 |
| 2 | 2 | 19.6 | 57.4 | 101.0 |
| 3 | 0 | 23.4 | 57.5 | 100.4 |
| 6 | 0 | 2.93 | 55.5 | 99.9 |
| 10 | 0 | 0.257 | 55.6 | 100.1 |

The distance floor applies to the **internal rate coefficient**, so the
coupled force-response distance can be slightly below it. An exactly
zero sticking fraction produces zero raw length; the residual numerical
1 nm length guard cannot give a meaningful physical time constant.
In the previous 1 ms-floor lap, inverting the smooth floor using the
logged lengths and times gives a median raw longitudinal length of
17.2 mm and median raw time of 0.476 ms. The old floor slowed the
internal rate by a median factor of 2.22. Reducing only the longitudinal
floor to 1 ns (effectively absent while there is adhesion) made the
vehicle state nonfinite after 6 ms of the straight approach at a 0.25 ms
RK4 step. A 0.1 ms time floor completed the lap, but still produces tiny
lengths during extensive sliding.

## Which carcass stiffness is used?

`NaturalConstruction::solve` condenses the axisymmetric torsion of
the two inflated sidewall annuli. In circumferential shear,

```text
gamma = r * d(phi)/ds                    [-]
K_My = 4*pi / integral(ds / (A66*r^3))   [N m/rad]
K_x = K_My / R_shoulder^2                [N/m]
```

Here s is distance along a sidewall [m], phi is the angular
rim-to-belt deformation [rad], r is the local meridian radius [m],
and A66 is the balanced casing laminate shear rigidity [N/m].
The front and rear have A66 approximately 266 kN/m. The result is
560.4 and 558.3 kN m/rad respectively, corresponding to 5.078 and
5.067 MN/m at their inflated shoulder radii. The torsion about the
wheel axis is already included in K_x; it is distinct from the
aligning-moment/yaw stiffness about the vertical axis.

## Non-axisymmetric longitudinal compliance

The ground load is local rather than axisymmetric. A diagnostic uses
the existing prestressed three-channel Fourier shell tangent
(`orma/projection/modal.rs::modal_stiffness`), both beads fixed, the
inflated reference geometry at 25 psi and zero spin, and harmonics
n=0..64. It applies unit-total horizontal traction distributed uniformly
across the projected belt width and over a circular arc of half-angle
a = contact_patch_length/(2R) [-]. Use the same distribution as the
displacement receiver (work-conjugate mean displacement).

For each n, the azimuthal cosine and radial sine components of the
force are the following dimensionless coefficients:

```text
sinc(z) = sin(z)/z, sinc(0) = 1
q_v = (sinc((n-1)*a) + sinc((n+1)*a))/2
q_r = (sinc((n-1)*a) - sinc((n+1)*a))/2
c_x = sum(q_n^T H_n^-1 q_n * w_n)       [m/N]
w_0 = 1/(2*pi), w_n = 1/pi (n>0)       [-]
K_x = 1/c_x                            [N/m]
```

The meridional nodal force vectors are width-integrated and normalized
to unit resultant, with q_r and q_v applied to the corresponding
channels. H_n is the existing shell stiffness per radian. The n=0 term
is the uniform twist; the higher harmonics permit belt translation
and local radial/circumferential deformation.

| Axle | Fz [N] | Axisymmetric Kx [MN/m] | Estimated local Kx [MN/m] | No-floor L63 today [m] | Estimated L63 with local Kx [m] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Front | 4000 | 5.078 | 1.164 | 0.046 | 0.203 |
| Front | 5000 | 5.078 | 1.160 | 0.064 | 0.282 |
| Front | 8000 | 5.078 | 1.151 | 0.128 | 0.565 |
| Rear | 4000 | 5.067 | 1.107 | 0.039 | 0.180 |
| Rear | 5000 | 5.067 | 1.105 | 0.055 | 0.253 |
| Rear | 8000 | 5.067 | 1.098 | 0.111 | 0.514 |

The final columns refer to 100 km/h and a 0.1% slip step. The rightmost
column is an estimate obtained by rescaling the old raw rate by the
stiffness ratio, holding the brush feedback and local motion law fixed,
not a simulation of a revised shell. The uniform traction, unloaded
meridian and circular arc are diagnostic approximations. At the front,
4000 N, the compliance contributions of n=0, n=1 and n>=2 are
0.207, 0.331 and 0.321 micrometres/N respectively.
There is no reason to add an independent uniform twisting spring in
series with the current one: that would double count n=0.

## Implications

A local shell compliance consistent with Fx is a promising replacement
for the current ground-level longitudinal stiffness. It should remain
separate from the annular shear foundation used in the longitudinal
belt strain equation, or be condensed consistently from the same full
shell response. The harmonics can be precomputed at parametrisation
and contracted with the current footprint at runtime, with no added
state or second brush pass. The implementation and its separate validation are described below.

The rolling Stria passage also solves an instantaneous spatial problem,
not the temporal evolution of the tread already in contact. A rigid,
uniform, fully sticking brush takes 0.393 times its chord to reach
63% of a slip step in the exact convective solution. A finite passage
therefore supplies a physical transient scale even without carcass
compliance. Pacejka, *Tyre and Vehicle Dynamics*, second edition,
Appendix 3 eq. (A3.11), also includes half the contact length in the
SWIFT small-slip relaxation approximation; this is not an instruction
to add half a chord directly to our measured 63% distance.

The new configurable 0.10 m minimum is a modelling safeguard, not
an experimental identification of transit time or carcass stiffness.


## Fourier-shell implementation

The construction model now optionally uses the condensed shell response
for the single lumped longitudinal state mapping. The standard setup
selects it explicitly. The 24 retained nonzero harmonics reuse the
existing lateral/yaw shell factorizations (plus the uniform twist mode).
For both reference constructions, truncating the earlier 64-mode
diagnostic to 24 changes Kx by less than 0.03% even in the point-load
limit; at the tested contact angles 0.15–0.4 rad the change is less than
0.003%. A sine recurrence with a small-angle series evaluates the
footprint projection with one sine and cosine and no allocation.

The annular casing stiffness remains the foundation coefficient in
the existing 1D periodic belt strain model. The new Kx is its own
work-conjugate shell condensation, including belt elasticity and uniform
twist, not a series spring. It replaces Kx in Fx = Kx*dx and in the
relaxation ratios. It is not passed into the spatial strain model, and
no separate shell extension is added to the existing brush velocity.
The local strain remains a reduced-order approximation, rather than
a spatially resolved reconstruction from the new shell compliance.

### Longitudinal step response

100 km/h, 25 psi, 0.1% step in slip ratio, zero slip angle. The table
reports actual RK4 63.2% force response distances (not internal rate
lengths), with and without the numerical floor.

| Axle | Fz [N] | Kx [MN/m] | Raw rate length [m] | L63, floor 0.10 m [m] | L63, floor disabled [m] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Front | 4000 | 1.164 | 0.209 | 0.202 | 0.202 |
| Front | 5000 | 1.160 | 0.294 | 0.282 | 0.282 |
| Front | 8000 | 1.151 | 0.615 | 0.565 | 0.565 |
| Rear | 4000 | 1.107 | 0.183 | 0.180 | 0.180 |
| Rear | 5000 | 1.105 | 0.260 | 0.253 | 0.253 |
| Rear | 8000 | 1.098 | 0.544 | 0.514 | 0.514 |

The zero-floor case is diagnostic only; the production floor is still
0.10 m, including contact loss. At small slip the floor scarcely affects
the new longitudinal response. Partial sliding still reduces the raw rate
through the existing sticking-length fraction.


### Coupled vehicle validation

The 840 m dynamic-lap example (same driver policy as the preceding
annular-stiffness audit: lateral 14.5 m/s², braking 17 m/s², lookahead
0.26 s) uses the new shell law at all four corners and retains the
0.10 m smooth distance floor.

| Longitudinal model | RK4 step [ms] | Lap time [s] | Peak speed [km/h] | Minimum road clearance [m] | Minimum wheel load [N] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Annular | 0.50 | 23.435451 | 221.79 | 4.800 | 420.0 |
| Fourier shell | 0.50 | 23.435728 | 221.81 | 4.799 | 419.7 |
| Fourier shell | 0.25 | 23.435728 | 221.81 | 4.799 | 419.7 |

All-corner rolling rate lengths from the 0.50 ms lap [m]:

| Model / axis | Minimum | Median | 95th percentile | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Annular x | 0.100 | 0.101 | 0.105 | 0.114 |
| Shell x, raw | 0.001 | 0.078 | 0.200 | 0.337 |
| Shell x, regularised | 0.100 | 0.115 | 0.200 | 0.337 |
| Annular y | 0.100 | 0.505 | 1.298 | 2.172 |
| Shell y | 0.100 | 0.505 | 1.299 | 2.153 |

The longitudinal stiffness ranges from 1.159–1.177 MN/m (front) and
1.102–1.113 MN/m (rear). The raw longitudinal length is below 0.10 m
in 69.7% of the wheel/time samples and below 0.20 m in 95.0%; the
C1 floor therefore still influences most of the lap. This is primarily
a consequence of lower loads and partial adhesion, not an axisymmetric
torsion stiffness. Timestep agreement is numerical validation, not
validation against physical vehicle transient measurements.

The permanent regression tests compare the annular and shell selections
at 4 and 8 kN, including pure longitudinal and combined slip, and check
that the equilibrium loads and full-adhesion brush stiffness are
unchanged. The vehicle regression additionally compares the shared
unrolled chord and longitudinal stiffness against separately evaluated
corner models. The relaxation tests compare the differentiated rates
with finite differences, including the low-load limit.

```sh
cargo test --release --test tyre_relaxation --test vehicle_relaxation --test vehicle
```

The existing benchmark can compare the two selectors on identical
workloads (make a copy of the setup and change only
`tyres.longitudinal_stiffness_model` to `"annular"`):

```sh
cargo run --release --example tyre_runtime_bench -- setup_01.json 8 full 5 250
```

Validation on the implementation: 174 integration tests and 11 Tiber
unit tests passed, including the standalone/coupled-schedule equality
test; release all-targets checking also passed. The final 0.50 and
0.25 ms lap reruns reproduced the corresponding pre-schedule-fix
traces and tyre diagnostics exactly at the saved precision.

A paired, single-CPU timing probe alternated the two configurations
on the same 162-case, eight-rib workload (12 repeats per scalar).
The median full-tyre evaluation times were:

| Scalar | Annular [µs] | Fourier shell [µs] | Change |
| --- | ---: | ---: | ---: |
| f64 | 35.23 | 35.41 | +0.5% |
| ad8 | 214.33 | 215.91 | +0.7% |

Shared-host timings vary; the paired comparison indicates a small
incremental cost, not an exact hardware-independent bound. No matrix
factorization, allocation or extra brush pass occurs at runtime.
