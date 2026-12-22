# Low-speed and reverse tyre approximation

The composed tyre uses a lumped low-speed contact approximation alongside
the TreadSim passage. It is intended for vehicle integration, not as a
resolved transient tread model. The old failure and the more complete
distributed model that motivated this approximation are described in
[low_speed_brush_investigation.md](low_speed_brush_investigation.md).

## Kinematics and transition

`u` [m/s] is longitudinal wheel-centre velocity, `v` [m/s] is lateral
wheel-centre velocity, `Vr=R0*omega` [m/s] is signed circumferential speed,
and `sigma_x=Vr-u` [m/s] is positive driving slip velocity. The vehicle
frame uses positive forward `Fx` and leftward `Fy`.

The corner setup key `tyres.<corner>.low_speed_transition` [m/s] defaults
to `2.0`; it is the magnitude of circumferential speed at which the
low-speed *target and dashpot* have faded out. It is not a velocity clamp.
Set it explicitly per corner if required; old setups work without it.
For `s=min(|Vr|/transition_speed,1)`, the low-speed weight is the C¹
function `w=1-3*s²+2*s³`. It is one at rest and zero above the transition.
The passage remains the original forward calculation at positive rolling
speed. For reverse rolling the same integration proceeds from the other
edge, with a positive transit time `dx/|Vr|` and signed belt velocities.

## Force memory and limiting

The existing longitudinal and lateral carcass deflections `dx` and `dy`
are the low-speed force memory. With structural stiffnesses `Kx`, `Ky`,
the existing relaxation times `tau_x`, `tau_y` [s], a common output-force
scale `a` in [0,1] and a bounded excess-state decay `d` in [0,1], it forms

```text
Fx_trial = Kx * ((1-d) * dx + tau_x * a * sigma_x)
Fy_trial = Ky * ((1-d) * dy - tau_y * a * v)
```

These are numerical state-derivative targets, not additional road forces;
they are blended with the passage target. With `w=1`, below the output
limiter and below 90% of capacity, `a=1`, `d=0` and the existing structural
derivatives become `dx_dot=sigma_x` and `dy_dot=-v`. Hence a sub-limit
deformation persists at exact rest and changes in response to contact
motion. In the rounded upper 10% the approximation slowly relaxes force
even at rest. The torsional target retains the current torsional state while
contact is present. This is an approximation: there is no per-node tread
deformation history, and force memory is stored in the carcass states.
The decay increases as the force limiter engages, representing loss of
tread memory during sliding, and also increases smoothly when stored spring
force exceeds 90% of capacity. It remains bounded by one relaxation rate.

To damp the vehicle/wheel contact oscillator, the transmitted force adds a
parallel viscous term, `w*Cx*sigma_x` and `-w*Cy*v`, before the combined
limit. The scales `Cx=2*sqrt(Kx*m_eff)` and `Cy=2*sqrt(Ky*m_eff)` [N s/m]
use `m_eff=J/R0²+w*m_vehicle/4` [kg]. The quarter-car share provides
damping when a wheel is locked; using the same approximate effective mass
laterally is a numerical approximation. Standalone tyres with zero vehicle
mass use the wheel-inertia contribution. At `w=0` the dashpot vanishes. At `w=1`,
applying the same `a` to deformation velocity and total output force avoids
the energy creation caused by independently limiting the target and output.

The brush shares `friction_capacity` [N] on the tyre bus: the quadrature
sum of local `mu*p*area`, using each rib's pressure, temperature and belt
velocity. At zero rolling speed the low-speed submodel evaluates the same
capacity without dividing by passage speed. A radial smooth projection
limits the **one combined** longitudinal/lateral output to that capacity.
At rest the reported `mux` and `muy` are capacity divided by normal load,
rather than the zero value from a skipped passage.
An assumed allocation proportional to each sample's `mu*p` would respect
the local bound; the approximation does not itself reconstruct that local
stress field. The rounded part spans 10% of capacity at rest and one part
per billion above the transition. The latter also guards unusual transient
states at normal speed and is why normal forward output is not claimed to
be mathematically identical in every saturated state. At zero load the
transmitted force and moment are zero.

The original passage retains its hard adhesion/sliding branches. The blend
and radial saturation are C¹ away from contact and capacity boundaries;
the complete tyre is not globally smooth or globally differentiable. The
low-speed limiter also limits only the combined translational resultant,
not an independent torsional friction capacity.

The thermal model replaces the fading passage heat with a lumped low-speed
loss estimate: positive contact work less the change in translational
carcass elastic energy, distributed across fixed thermal columns by their
contact area. It does not resolve local sliding, torsional work, footprint
remapping work, or the difference between `R0` in slip kinematics and
`r_loaded` in wheel torque. The `max(0, ...)` dissipation guard and the
existing structural relaxation make it an engineering approximation, not
a complete energy-conservation proof.

For the fully weighted low-speed model at fixed stiffness and with no yaw
or vertical work, let `P=Fx*sigma_x-Fy*v` be contact power entering the
tyre and `E=(Kx*dx²+Ky*dy²)/2` its stored translational energy. The common
force scale gives the analytical result

```text
P - E_dot = a*(Cx*sigma_x² + Cy*v²)
          + d*(Kx*dx²/tau_x + Ky*dy²/tau_y) >= 0.
```

This includes saturated unloading and standstill. It does not establish
passivity of the interpolated forward-passage model or the complete vehicle
when contact geometry, stiffness, yaw or the loaded-radius work changes.

The interpolation can otherwise release more spring energy than the
transmitted force accounts for. A separate energy guard compares the
candidate spring-energy rate with `P` and removes any excess from the two
state rates in the spring-force direction. It acts on energy release at all
speeds and on excess energy storage up to the low-speed transition. It does
not alter the underlying TreadSim passage equations. Its positive-part and
release switches use a 1 µW C¹ numerical band. To preserve normal-speed
loading, the storage guard fades smoothly over a further half-transition of
rolling speed: with the default 2 m/s transition it is full through 2 m/s
and fades out by 3 m/s. In that 2–3 m/s buffer the storage guard is partial;
at normal speed with positive contact power the original relaxation remains.
These regions do not have a general passivity guarantee. A fully physical
treatment would require a stored tread-energy state and consistent
loaded-radius and structural work.

For example, with the standalone front `setup_dil.json` tyre at 4 kN,
`Vr=-2.5 m/s`, `u=-2.5038684 m/s`, `v=-0.16420 m/s`,
`dx=-0.003936 m` and `dy=0.040952 m`, the reduced translational balance
gives `P=461.26 W` and `E_dot-P=162.29 W`. The instantaneous passage's
tread-energy change and the loaded-radius work are not represented in that
balance, so this is not a complete vehicle-energy calculation; it is a
concrete unaccounted residual and the buffer must not be described as
globally passive.

## Validation and plots

The self-contained comparison plot (`results/low_speed_hybrid/comparison.html`)
and numerical metrics (`results/low_speed_hybrid/metrics.json`) compare
the pre-change complex model, the hybrid, and Lorenzo, using identical
`setup_dil.json` and controls. The vehicle traces use 100 µs RK4, with a
200 µs sensitivity run; the plot includes recorded speed, position, a
finite-difference acceleration, wheel speed, forces, loads, wheel torque,
and steering response. The initial 0.5 s settling interval is not shown.
Braking begins at ±2 m/s; `brake_reverse` releases the brake at 0.5 s and
selects reverse. `normal_drive` and `normal_steer` start at 20 m/s. These
are specific test manoeuvres, not a general stability or convergence proof.

After the one-second recorded interval at 100 µs, the braked 5% slope case
had speed −5.77×10⁻¹⁰ m/s and displacement −0.000580 m relative to the
start of that interval. Braking from +2 m/s reached −1.63×10⁻⁷ m/s,
with a transient minimum of −0.236 m/s; braking from −2 m/s reached
+1.62×10⁻⁷ m/s, with a transient maximum of +0.230 m/s. Starting in
reverse reached −3.373 m/s; after braking and selecting reverse at 0.5 s
the speed was −1.787 m/s. These braking sign changes are elastic settling,
not an exact stopping constraint. In the straight and steered 20 m/s runs,
sampled vehicle speed, wheel speed and force, lateral force, normal force
and yaw matched the pre-change traces to within 4×10⁻¹¹ in their respective
units. Across the 100/200 µs runs, the largest sampled vehicle-speed
difference was 1.58×10⁻⁵ m/s and the largest rear-wheel force difference
was 0.127 N. Two steps are not sufficient to establish numerical convergence.
In a separate 3 s, 200 µs run, the braked slope settled to zero at printed
precision with −0.000580 m displacement after the initial settling interval;
the brake-then-reverse case reached −7.252 m/s. Both use the same 0.5 s
brake-release time as the one-second comparison.

The forward-force sweep uses 90 converged equilibrium cases at 10, 20 and
35 m/s, 2 and 5 kN, five longitudinal slips and three slip angles. The
largest transmitted differences were 0.000024 N longitudinally,
0.000025 N laterally and 0.000023 N m in aligning moment. The original
forward passage equations are unchanged; the energy guard can adjust the
state targets even above the transition when contact is releasing energy.
The vertical damping and contact-transition equations were not tuned.

`tests/low_speed_complex.rs` covers rest memory, force signs, combined
capacity, zero load, reverse passage, transition continuity, thermal
dissipation and externally integrated sub-limit and above-limit loading.
The standstill checks also verify that zero deformation produces no force,
that a preloaded stationary contact does no mechanical work, and that an
over-limit stationary state loses stored energy. Tests check 27 unsaturated cases, 75 saturated locked-wheel unloading
cases, and a deterministic combined-slip grid through the transition using
the undeformed-radius power convention. A separate 6,000-case numerical
probe over |Vr| < 2 m/s found no excess above 10⁻⁶ W (worst 3.64×10⁻¹² W).
These checks do not prove passivity for torsion, moving geometry, the
transition buffer or loaded-radius torque.
`tests/low_speed_vehicle.rs` checks standing starts in both directions
for every tyre family. It also checks a braked 5% slope and braking through
zero before selecting reverse for all brush variants. The legacy brush
fixture separately checks braking out of reverse.
`tests/low_speed_autodiff.rs`
also compares a local hybrid Jacobian against finite differences. These do
not imply smoothness at
the TreadSim switches. The previous 8 kN, 1° lateral calibration assertion
is independent of the low-speed approximation and has not been weakened.
The clean offline release suite completed with 113 passed, one failed and
none ignored. The sole failure is the known 8 kN, 1° assertion at
`Fy=-5016.434 N` using the current setup. The expected value and
calibration are unchanged.
The clean run used an isolated source snapshot and a fresh Cargo target;
the tested source, examples, tests and setups were checked against the
working tree. The user-owned `setup_01.json` was not committed; its SHA-256
for that run was `f9ba557c9974aa7aec1c434f581bb2de82ad72ee344dcf9b831ea404c4bfcb1a`.
The separately maintained dashboard rendered 1,674 available samples
from the same implementation and setup, reproducing the existing HTML
byte-for-byte. This verifies its rendered output at its display precision;
the dashboard does not embed the original numerical CSV or a source hash.

To repeat the new vehicle runs and inspect a longer 3 s scenario:

```sh
cargo run --offline --release --example low_speed_audit -- 0.0001 > /tmp/tyre_hybrid_100us.csv
cargo run --offline --release --example low_speed_audit -- 0.0002 > /tmp/tyre_hybrid_200us.csv
cargo run --offline --release --example low_speed_audit -- 0.0002 3 > /tmp/tyre_hybrid_3s.csv
cargo run --offline --release --example normal_brush_sweep > /tmp/tyre_hybrid_normal.csv
```

The old comparison was built from commit `bd71c493d32b17366118f6d29e4c3c2b252b95ac`,
with the current two example drivers copied into an isolated checkout and
the same `setup_dil.json` (SHA-256
`f54ae75c6ed3679238f4edd3bd4300e31db8d644f60a9a05b2c04f690e95b651`).
From the crate root, the following creates the old outputs and regenerates
the standalone HTML and JSON using the new outputs from the commands above:

```sh
mkdir -p /tmp/tyre_before_hybrid
git archive bd71c493d32b17366118f6d29e4c3c2b252b95ac | tar -x -C /tmp/tyre_before_hybrid
cp examples/low_speed_audit.rs examples/normal_brush_sweep.rs /tmp/tyre_before_hybrid/examples/
(cd /tmp/tyre_before_hybrid && cargo run --offline --release --example low_speed_audit -- 0.0001 > /tmp/tyre_before.csv)
(cd /tmp/tyre_before_hybrid && cargo run --offline --release --example normal_brush_sweep > /tmp/tyre_before_normal.csv)
python3 examples/plot_low_speed_hybrid.py /tmp/tyre_before.csv /tmp/tyre_hybrid_100us.csv /tmp/tyre_hybrid_200us.csv /tmp/tyre_before_normal.csv /tmp/tyre_hybrid_normal.csv /tmp/tyre_hybrid.html /tmp/tyre_hybrid_metrics.json
```

Plot generation uses the repository's existing Python Plotly tooling; the
saved HTML itself has no external asset dependency.
