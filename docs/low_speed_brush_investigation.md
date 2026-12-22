# Low-speed and reverse brush investigation

**Historical investigation.** This document describes the pre-hybrid
implementation and its failures. The subsequent lumped approximation and
its remaining limitations are described in [low_speed_hybrid.md](low_speed_hybrid.md).
The proposed fully distributed transient contact equations below remain
unimplemented.

## Kinematics and forces

In the tyre frame, let `u` [m/s] be wheel-centre longitudinal velocity,
`R0` [m] the undeformed radius, `omega` [rad/s] the signed wheel angular
speed and `Vr = R0*omega` [m/s] the circumferential speed. Positive `Fx`
acts forward on the tyre. The complex [wheel kinematics](../src/pneumos/trochus.rs)
computes the physical driving slip velocity `Vr-u`, and a diagnostic slip
ratio `(Vr-u)/sqrt(u²+u_min²)`. The brush uses the former. In the
[passage calculation](../src/pneumos/stria.rs), the belt velocity is initially
`u-Vr` and the passage time for each step is `dx/Vr`.

For forward rolling `u>0, Vr>0`, the appendix defines
`kappa=(Vr-u)/u`, `Vsx=-u*kappa` and `Vr=u-Vsx`. Therefore the same
normalisation is implicit in `Vsx/Vr = -kappa/(1+kappa)`: using angular
speed as the independent input did **not** discard it. Reintroducing a
ratio cannot provide contact memory or fix the zero-speed passage.

The passage assumes a fresh, undeformed element enters at the leading edge
and moves to the trailing edge. Its current `Vr<=1e-9` guard skips every
loaded rib. It consequently returns zero brush force target for a locked or
reverse wheel. The [structural model](../src/pneumos/tiber.rs) outputs
`Fx=Kx*dx` but relaxes `dx` toward `Fx_brush/Kx` at a finite standstill
rate. Any existing force therefore also decays at rest. The result is not
just a sign error: an instantaneous steady passage has no memory of which
tread elements were deformed before stopping.

[The LowSpeed reference tyre](../src/lentus.rs) instead evaluates the memoryless
Pacejka law with `kappa=(Vr-u)/max(|u|, LOW_SPEED)`, where `LOW_SPEED` is
6 m/s. Its lateral slip is similarly regularised, and its combined-slip
law shares the forces between axes. Thus a moving vehicle with locked
wheels has nonzero slip and force, in either direction. At exactly
`u=omega=0`, this law also produces zero longitudinal force: its slope test
balances gravity using *finite creep*, not true static hold. Both models
transmit `-Fx*r_loaded` as the contact contribution to wheel torque; drive,
brake and rolling torques are added in [brakes.rs](../src/brakes.rs).
Rear-wheel acceleration also includes the carrier's shared inertia.

There is a separate power-accounting issue: complex slip kinematics uses
`R0*omega` while wheel contact torque uses `r_loaded`. Their power differs
by `Fx*omega*(R0-r_loaded)`. A complete energy balance needs to derive where
this difference goes, including vertical and structural work, instead of
assuming the two radii are interchangeable.

## Proposed distributed dynamics, independently reviewed

Let `x` [m] increase toward the forward leading edge, and let the
road-on-tread elastic shear vector `e(x,y,t)` [m] generate shear stress
`tau=k_t*e` [Pa], with `k_t=G/t` [N/m³]. For `Vr=R0*omega`, material
velocity relative to this patch is `-Vr`. A candidate material equation is

```text
∂e/∂t - Vr ∂e/∂x = -v_b + v_tip
|tau| <= mu*p,       tau · v_tip <= 0 during sliding
```

Here `v_b` [m/s] includes `(u-Vr)`, belt translation velocity, and the
appropriate deformation and camber convection terms; `v_tip` [m/s] is
the road-relative sliding velocity. In adhesion `v_tip=0`; at the Coulomb
limit its direction and magnitude must satisfy the friction constraint and
dissipation. At `Vr=0`, there is no tread inflow and elastic contact states
must persist. For `Vr>0`, undeformed tread enters at `x=+a`; for `Vr<0`, it
enters at `x=-a`. This is a candidate governing model, not implemented code.

The existing carcass filter cannot simply be retained alongside these
states: the brush resultant and `Kx*dx` would differ, and the belt velocity
used by the tread currently omits `dx_dot`. For example, a massless
Kelvin–Voigt connection would require `Fbrush=Kx*dx+C*dx_dot`, with that
same transmitted resultant used in the vehicle and wheel power balance.
Alternatively a belt with physical inertia can make force imbalance an
explicit momentum derivative. Either requires a derived, consistent
longitudinal and lateral coupling, not just a new relaxation constant.

An ideal Coulomb stick/slip law is a complementarity problem; the sliding
rate depends on the belt velocity and force balance. The active sliding
solution, time integration, differentiable approximation and the existing
constraint against iterative solvers must be reconciled explicitly. A
smoothed velocity-based force that vanishes at zero velocity cannot itself
hold an arbitrary static load. Smoothing upwind transport with nonzero
diffusion at rest would erase the very contact memory the model needs.

The contact footprint and thermal mapping also change with load. A fixed
patch-coordinate mesh must account for its changing length and lateral
boundaries, conservative remapping, entry and exit, local pressure and
friction limits, and the associated stored/released energy. Both directions
must respect combined longitudinal/lateral friction. Explicit integration
has a transport CFL constraint and potentially stiff friction/structural
modes. The framework's state description, variable `nnodes_x`/`nrows`,
autodiff and integration costs must be addressed together.

## Reproducible comparison of current models

The commands below reproduce the historical result only from a checkout of
commit `bd71c493d32b17366118f6d29e4c3c2b252b95ac`; the same driver on the
current branch uses the hybrid tyre. Run from the crate root (Plotly is
needed to render the HTML, but not to run the Rust example):

```sh
cargo run --offline --release --example low_speed_audit -- 0.0001 > /tmp/tyre_low_speed.csv
cargo run --offline --release --example low_speed_audit -- 0.0002 > /tmp/tyre_low_speed_200us.csv
python3 examples/plot_low_speed_audit.py /tmp/tyre_low_speed.csv /tmp/tyre_low_speed.html /tmp/tyre_low_speed_200us.csv /tmp/tyre_low_speed_metrics.json
```

The example uses `setup_dil.json`, identical controls for both tyres and a
fixed 100 µs integration step. It starts from the same calculated vertical
position, runs 0.5 s with 20% brake, then records 1 s. The slope is 5%;
braking starts at 2 m/s; in `brake_reverse` the brake is released and 10%
reverse throttle is applied at 0.5 s. Forward and reverse use 10% throttle;
`steer` adds 0.1 of the configured steering travel. This is a finite-time comparison, not
a tuned equilibrium or a proof of braking from highway speed. At the start
of each recorded interval its position is reset only for *reporting*.
The output records speed, relative position, rear-left wheel speed, force,
normal load and applied wheel torques. It stops a trace on nonfinite data.
The offline plots (`results/low_speed_audit/comparison.html`) include
all recorded variables and the exact sampled series.
The numerical summary (`results/low_speed_audit/metrics.json`) records the
final values and maximum sampled differences between the two step sizes.

In the 200 µs initial run, after 1 s the complex slope case reached 0.734
m/s and moved 0.489 m after the reporting start, while Lorenzo reached
0.00636 m/s and moved 0.00681 m. The complex reverse case had wheel speed
−53.27 rad/s, `Fx=0` and vehicle speed zero; Lorenzo reached −3.37 m/s
with rear-left `Fx≈−1326 N`. Complex braking from 2 m/s was still at
1.62 m/s after 1 s, versus approximately zero for Lorenzo. The 100 µs
and 200 µs runs differ by at most 0.00072 m/s in the sampled vehicle
speeds of all six scenarios; this does not establish convergence of all
wheel states or the fixed-1-ms brake model.

At 1 s in the brake-then-reverse scenario, the complex vehicle was still
moving forward at 1.49 m/s while its rear-left wheel spun at −39.3 rad/s;
Lorenzo had reached −1.78 m/s. In the 10%-steering launch, the complex
front-left wheel remained at zero speed, its lateral force was zero and
the vehicle yaw angle was zero; Lorenzo's front-left wheel reached 9.44
rad/s and the yaw angle reached 0.0132 rad. The force-free stationary
complex front wheel has no contact torque to spin it up from rest, so this
case is also a limitation of the present forward launch simulation. These
are scenario observations, not evidence that all steering inputs behave
identically.

## Acceptance requirements before claiming a fix

Test maintained, preloaded contact at exact rest and energy return during
unloading, not just finiteness. Exercise locked-wheel sliding, both rolling
directions, opposite wheel/vehicle speeds, combined slip, lift-off and
recontact, pressure and footprint changes, and static/kinetic friction
limits. Check friction dissipation together with stored elastic and belt
energy, including contact entry and exit and the two radii. Compare full
vehicle stop, reverse, slope and steering responses at successively smaller
steps, and verify derivatives and the existing forward TreadSim fixtures.
The unrelated 8 kN, 1° lateral calibration failure is documented in
[tyre_model_validation.md](tyre_model_validation.md) and remains unresolved.
During this investigation the setup file was modified concurrently. A
fresh targeted test produced `Fy=-5335.311 N`, whereas the earlier recorded
run reported `-5423.530 N`. Because the setup changed during this build,
the new result cannot be attributed to a known immutable setup snapshot;
both remain outside the target. No calibration parameter or assertion was
changed for this investigation.

For a repeatable check, a separate read-only snapshot of the then-current
setup was copied to `/tmp/low_speed_calibration_snapshot/setup_01.json`
(SHA-256 `f9ba557c9974aa7aec1c434f581bb2de82ad72ee344dcf9b831ea404c4bfcb1a`).
Running the existing `tyre_calibration_audit` against that snapshot gave
`Fy=-5016.434 N` at 500 kPa and about zero reported force residual. The
unchanged modulus sweep from 250 to 600 kPa gave −3114, −3976, −4350,
−4697, −5016 and −5588 N. This snapshot's setup differs from the historical
one; the result is not evidence of a code change. No claim is made that it
matches a later user-edited setup.

The subsequent full offline release regression finished with 91 passing
tests and this one failure; its failing result was `−5016.434394 N`,
consistent with the snapshot. The working setup had the snapshot hash
after the run. The 18 complex-vehicle, 8 Lorenzo-physics, 13 thermal and
6 autodiff tests passed; these do not prove the missing static/reverse
behaviour. The new Lorenzo reference test also passed. Formatting and
strict Clippy checks passed.
