# Experimental tensioned-ring contact patch

This branch starts at FourierBelt commit f50be7f. The experimental normal
geometry is enabled per corner with `use_tensioned_ring_patch = 1`.
`ring_patch_foundation` sets distributed casing support per unit tread
width in N/m³. Its starting value is 20 MN/m³. This is an illustrative
support coefficient. The default hexic model remains active unless
the option is enabled.

## Baseline

The hexic footprint prescribes area from Fz divided by gauge pressure,
with a small regularisation. The crown and rolling drop x²/(2R) select
the dimensions from a precomputed area map. The footprint is symmetric
across the width even when the camber passed to the brush is nonzero.
Each rib receives load in proportion to its area. Within a rib the
brush uses a parabolic longitudinal pressure profile. The vertical load
comes from the separate spring-damper submodel.

## Ring contact

Koutný §5.2 motivates a periodic belt supported by the casing, with
pressure and centrifugal tension, and a free boundary at the road.
This prototype uses its tension-dominated limit. Each tread strip
has an independent periodic radial displacement, a scalar foundation,
and a parabolic rolling drop. The belt radial bending operator and
circumferential inextensibility constraint of the full Koutný equations
are omitted. Transverse belt coupling is also omitted.

For a tread coordinate y, free gap c(y) includes the tilted crown.
Use x as a small-angle longitudinal coordinate, R as unloaded radius,
C = cos(camber)/R, h as hub approach of the contact subproblem, and
d = h - c(y). The indentation inside contact is w = d - C x²/2.
Outside contact the displacement solves -T w'' + K w = 0.
The ring half-perimeter is b = πR. Symmetry sets w'(b) = 0. Matching
w and w' to the road at the half-length a gives

```text
T = p_gauge * R + belt_mass_per_area * (omega*R)²    [N/m]
λ = sqrt(K/T)                                     [1/m]
d = C * (a²/2 + a/(λ tanh(λ(b-a))))
p(x,y) = T*C + K * (d - C*x²/2)                    [Pa], |x| < a
q(y) = 2*a * (T*C + K*(d - C*a²/6))               [N/m]
Fz = integral(q(y) dy)
```

The contact solve matches the supplied Fz with a scalar depth solve.
A bracket plus a final Newton correction gives the implicit derivative
of the discretised load closure. The y limits shift under camber and
the rib integral produces both load and geometric area. The solved
contact depth is cached on the bus as a diagnostic. It is separate
from the vehicle's spring-damper compression, so the optional patch
does not set the vehicle's tangent vertical stiffness.

The brush receives area-equivalent rib lengths and the integrated rib
loads. It uses the quadratic ring pressure curvature on each equivalent
rib, with the rib mean pressure preserved. Pressure is averaged over
each longitudinal panel. The ring solution has finite pressure just
inside the contact boundary in this tension-only approximation. Belt
bending and transverse coupling are relevant to resolving the edge
pressure and footprint proportions. The first trial described here used the original yaw spring.

## Midspan pressure in the construction example

On the construction path, the inflated crown and condensed radial
foundation come from the equilibrated belt and casing. The default
membrane closure takes area as Fz/p and places equal mean pressure
on the ribs. Its fore–aft parabola gives 1.5p at midspan wherever
a rib has contact. Camber changes which ribs carry load.

With the optional ring, each circumferential strip is free to deflect
outside the patch, and its normal pressure at midspan depends on
its indentation against the local casing support. In the eight-rib
example at 25 psi and zero spin, membrane midspan pressure is 259 kPa.
Peak ring pressures are 189–191 kPa at 4 kN and 223–226 kPa at 8 kN
for 0° and 3° camber. The ring loads almost the entire 280 mm tread
in all four cases. The profile tends towards the loaded shoulder
at 3°. The reported curves use the pressure law of each equivalent
rib, so they show the lateral steps from the eight-rib discretisation.
This option remains experimental because the assumed radial support
and omitted transverse coupling can materially change the footprint.

## Verification and comparison

```sh
cargo test --release --all-targets --no-fail-fast
cargo test --release --doc
cargo run --release --example tyre_contact_ring > ring.csv
cargo run --release --example tyre_contact_ring -- 2000000 > ring_soft.csv
```

The example sweeps 4, 5 and 8 kN at 20, 25 and 30 psi, 0° and 3°,
on the front-left setup at 30 m/s with eight strips. The exported traces
give the contour and normal load per metre across the tread.
The baseline front belt is 380 mm wide in setup_01.json.
At 25 psi and 8 kN the upright baseline footprint is 323 × 164 mm.
The 20 MN/m³ trial is 324 × 87 mm upright and 303 × 106 mm at 3°.
At 3° the pressure centre shifts about 59 mm in the trial; the old
normal footprint predicts zero lateral shift. The soft 2 MN/m³ case
touches the full width at the same upright condition and still gives
only about 100 mm length. These differences are model predictions.
Measured contours are needed to judge the shift under camber.

The existing cornering example can be run with the same setup and
`tyres.fl.use_tensioned_ring_patch` enabled. For its original four
strips, at 25 psi and 8 kN the ±0.5° stiffness is approximately 2.21 kN/deg
versus 2.69 kN/deg on the Fourier branch. The experimental foundation
has not been calibrated. The pressure trend reverses at that load in
this trial, another reason to keep the model opt-in. Tests check
load closure before rib normalisation, mirrored camber, and autodiff
against finite differences through the moving footprint and composed
brush.

## Follow-up

The [yaw and casing update](fourier_yaw_and_casing.md) adds the centre
moment response, a geometry-based casing option for this patch, and
independent normal reference solvers using the full radial operator.
The trial values above describe the earlier constant-foundation run.
