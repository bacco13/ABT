# Full-vehicle comparison of Pneumos and Pneumos Principia

The simulation compares the composed brush tyre with the archived Pacejka tyre in the same vehicle. Both use the same setup, chassis and suspension, aero, driveline, brakes, steering command and speed controller. The archived tyre retains its original combined-slip force law, zero aligning moment and signed spring-damper normal load. It also lacks camber thrust, carcass relaxation and thermal feedback, so replacing the whole tyre is a system comparison rather than a test of any one feature.

## Model selection and compatibility

`Vehicle::new` and the default `Vehicle::with_setup` select Pneumos. Use
`Vehicle::with_tyre_model(setup, PneumosModel::Principia)` to run all four corners
with the archived equations in [principia.rs](../src/principia.rs). The
vehicle uses the same staged evaluation for both selections, with each tyre
contributing its actual states to `ModelDescription`. The complex vehicle
integrates 144 states. The simple vehicle integrates the 24 body and physical
wheel states.

The historical simple tyre integrated `r_omega = omega * R0 / chassis.u`.
Its derivative follows from the quotient rule using the wheel torque law
`omega_dot = wheel_moment / wheel_inertia`. Integrating `omega` directly
uses that same law in physical coordinates and avoids using chassis speed
as a state-coordinate denominator. The Pacejka force law uses the original
local slip ratio `(omega*R0 - u)/u` and slip angle `atan(v/u)`. The
`sigma_*` diagnostics now use m/s as the common bus requires. Multiplying the
original normalized velocity magnitudes by the rolling speed leaves their
direction weights unchanged at forward rolling speed. At exactly zero local
longitudinal speed, the historical slip expressions are singular, so the
adapter selects zero slip. At zero combined slip the force uses the analytical
small-slip limit with slopes `mu_x*Fz*B_x*C_x` and `-mu_y*Fz*B_y*C_y`.
The comparison stays at forward speed.

## Configuration and repeatability

The frozen complex baseline uses the working tree at the start of this task
based on commit `c97f503`, including its existing local edits. It was copied
before changing the complex tyre. The full existing vehicle suite passed
18 of 18 tests in that copy. The same RK4 example was compiled in the frozen
snapshot with only its constructor adapted to the existing
`Vehicle::with_setup` API.

| Item | Setting |
| --- | --- |
| Setup | `setup_01.json`, SHA-256 `79b7a85c102751a1c04f82714abe4b28e4451fd12971b4a3395ec24d4503dd20` |
| Time range | 0–17 s |
| Steering | 0–1 s straight, five 3 s cycles (0.333 Hz), 16–17 s straight |
| Amplitude | 6° nominal road-wheel command before Ackermann |
| Speed | 20 m/s initial and controller target, with throttle `clamp(0.25 + 0.12*(20-u), 0, 1)` and brake `clamp(-0.03*(20-u+0.5), 0, 1)` |
| Initial body state | 0.3686 m sprung height, all other kinematic states zero except forward speed |
| Initial wheel state | Each `z = -0.02 m`, `omega = 1.002*20/R0`, zero vertical rates |
| Initial complex tyre state | Default carcass deflection, temperatures and pressure from setup |
| Solver | Classical RK4, fixed 100 µs step, 2 ms output interval |
| Step check | One cycle with the same initial conditions and a full straight exit, run separately at 100 µs and 50 µs |
| Driveline and environment | Setup engine map, fixed fifth gear, flat road, setup ambient and ground temperatures |

The steering and feedback laws are identical. Throttle and brake need not
have identical values for different trajectories. The shared initial
condition is intentionally the existing sine-steer example's untrimmed one.
It does not enforce each model's force and moment balance under aero and
drive torque.

From the crate directory:

```sh
mkdir -p results/tyre_comparison
cargo run --offline --release --example tyre_comparison -- pneumos results/tyre_comparison/complex.csv 5 0.0001 setup_01.json
cargo run --offline --release --example tyre_comparison -- principia results/tyre_comparison/simple.csv 5 0.0001 setup_01.json
python3 examples/plot_tyre_comparison.py results/tyre_comparison/complex.csv results/tyre_comparison/simple.csv results/tyre_comparison
```

The first command replays the current complex model. The captured pre-refactor
trace is `complex_baseline.csv`. Pass one cycle and the desired step to
reproduce the refinement runs. The plotting script accepts `--complex-step
COARSE FINE`, `--simple-step COARSE FINE` and `--refactor TRACE` to attach
maximum differences to its metrics report. Python needs Plotly for the
standalone interactive figures. The `--metrics-only` option works with
Python's standard library.

The steering response (`results/tyre_comparison/sine_response.html`),
initial settling (`results/tyre_comparison/initial_settling.html`) and
exit response (`results/tyre_comparison/post_steer.html`) include chassis
and selected wheel measurements. The metrics JSON (`results/tyre_comparison/metrics.json`)
reports the ranges of load and force for all four corners and the oscillation
metrics by phase.

## Results

The short-period metric below is the RMS residual after subtracting a
centered 0.10 s moving mean within the stated phase. It retains fast ringing
and high-frequency content. It also includes the curvature of the steering
response and should not be treated as a modal amplitude.

| Measured response | Complex brush | Simple Pacejka |
| --- | ---: | ---: |
| Initial RR normal load range [N] | 0 to 7,501 | −227 to 7,503 |
| Initial RR short-period load RMS [N] | 325.3 | 331.1 |
| Initial RR short-period wheel-speed RMS [rad/s] | 1.862 | 1.769 |
| Initial absolute yaw-rate peak [rad/s] | 0.0145 | < 0.000001 |
| Steered absolute yaw-rate peak [rad/s] | 0.505 | 0.436 |
| Steered absolute lateral-acceleration peak [m/s²] | 10.27 | 9.03 |
| Steered absolute roll peak [deg] | 0.798 | 0.651 |
| Steered FL minimum normal load [N] | 557 | 802 |
| Steered RR absolute lateral-force peak [N] | 3,847 | 2,476 |
| Steered RR absolute longitudinal-force peak [N] | 1,124 | 1,033 |
| Exit RR short-period load RMS [N] | 6.82 | 5.60 |
| Exit RR short-period lateral-force RMS [N] | 8.13 | 2.09 |
| Absolute yaw rate at 17 s [rad/s] | 0.000381 | 0.000017 |

The complex model ran between 19.999 and 20.653 m/s. The simple model ran
between 20.000 and 20.654 m/s. All 8,501 sampled records per run were finite.
The largest rises and falls during steering are the forced response to the
0.333 Hz input. The final second has no steer input, so its decaying yaw and
roll give a clearer picture of free response.

| Maximum change when halving the RK4 step over one cycle and its exit | Complex brush | Simple Pacejka |
| --- | ---: | ---: |
| Yaw rate [rad/s] | 3.5 × 10⁻⁸ | 0 at output precision |
| Roll [deg] | 6.2 × 10⁻⁸ | 1.0 × 10⁻⁹ |
| RR normal load [N] | 0.00113 | 0.00000108 |
| RR lateral force [N] | 0.00269 | 0.000000004 |
| RR longitudinal force [N] | 0.00544 | 0.000217 |

The step test makes RK4 truncation at 100 µs an unlikely explanation for
the measured oscillations in this manoeuvre. It tests forward operation at
this speed and step size.

### Dimensional refactor replay

The full complex trajectory was rerun after the dimensional conversion,
using the same setup hash and 100 µs step. At all 8,501 times the recorded
body positions, body rates, lateral acceleration and each wheel speed
match at nine-decimal CSV precision. The maximum absolute difference in
any corner force is 1.001 × 10⁻⁹ N. This checks this vehicle trajectory.
The dimensional audit separately checks local tyre operating points and
thermal outputs.

### Energy diagnostics

The slip-power proxy integrates
`sum(Fx*(u − omega*R0) + Fy*v)` in each local tyre frame. It is negative
when the tyres remove work from the relative in-plane motion. It omits
vertical work, carcass energy storage, aligning moment, belt kinematics and
the distinction between the free radius for slip and the loaded radius for
wheel torque. A second diagnostic sums planar, body rotational and wheel
spin kinetic energy. Aero, engine, braking, gravity and suspension work are
outside these diagnostics, so neither serves as a conservation check.

| Energy diagnostic [kJ] | Complex brush | Simple Pacejka |
| --- | ---: | ---: |
| Integrated slip work, 0–1 s | −1.053 | −1.001 |
| Integrated slip work, 1–16 s | −40.109 | −29.822 |
| Selected kinetic energy change, 1–16 s | −0.047 | +0.258 |

In the forced phase the proxy was negative at every sample. It became
positive briefly at startup. The simple tyre's +1.51 kW peak coincided
with two rear loads around −205 N from its historical signed normal-force
law. The complex tyre's +3.69 kW peak occurred with positive load at all
corners. A transient carcass can carry stored elastic force through changes
in slip, so this simplified diagnostic cannot assign the peak to a
particular mechanism. Use the full mechanical and thermal energy balance
to distinguish energy returned from storage from an inconsistent force.

### Interpretation and controlled follow-ups

The large startup wheel-load ringing appears with both tyre models at zero
steer, beginning well before the sine command. The two rear peak loads agree
within 3 N, and the short-period rear load RMS values agree within 2%. The
shared untrimmed heave, pitch and driveline initialization is therefore a
strong candidate for this part of the response. The total initial normal
load is 7,680 N for each vehicle. At 0.12 s it falls to 1,629 N for the
complex model and 1,169 N for the simple model. At 0.25 s it reaches
14,337 N and 14,532 N respectively. Both sprung heights rise from
0.3686 m to about 0.4129 m by 0.12 s. The simple tyre continues
through zero load with negative force while the brush model limits load
to zero, which explains part of the difference around unloading. The
complex model also has a startup lateral response unavailable to the
simple tyre. Its configured static camber enters the brush and the force
builds as the initially undeflected carcass evolves.

The complex tyre changes both the forced steering response and the free
exit transient. Higher peak yaw, lateral acceleration, roll and rear
lateral force show that tyre choice matters. The comparison changes the
full tyre law, including camber, relaxation, aligning moment, stiffness,
normal-force treatment and thermal feedback, so it cannot isolate their
individual contributions. Both traces settle at the tested speed.

Suggested experiments for isolation:

1. Trim straight-line heave, pitch, wheel speeds, drive torque and carcass
   deflections at the test speed before enabling steering. Compare the
   startup normal-load residual with the untrimmed run.
2. Reproduce the steering on a rigid chassis with fixed per-wheel loads.
   Restore load transfer, suspension travel and camber one at a time to
   identify how their coupling changes the response.
3. Hold (F_z), speed, pressure and camber constant and apply small
   (alpha) and longitudinal-slip steps to an isolated corner. Compare
   static gains, rise times and relaxation after the steps.
4. Run a small-amplitude steering frequency sweep around a trimmed state
   before larger sine commands. Compare yaw and lateral-acceleration gain,
   phase and decay with equivalent small-slip calibration.
5. Check the sign of the normal damper using an imposed vertical-motion
   cycle, then verify work dissipated by the damper. The shared bus uses
   vertical rates from wheel and chassis coordinates and each tyre adds
   its normal damping term. The test can distinguish setup stiffness
   effects from a sign-convention problem.
6. Compare frozen-temperature, zero-camber and zero-aligning-moment
   diagnostics individually in a controlled harness. For steady cornering,
   compare both tyres at a matched lateral acceleration as well as matched
   steer input.

## Validation

- The frozen working-tree release build passed all 18 existing vehicle
  integration tests. See the baseline test log (`results/tyre_comparison/baseline_vehicle_tests.log`).
- The simple model passed all 14 shared checks from the vehicle suite in a
  temporary test adaptation. The adaptation selected the simple tyre,
  expected 24 physical states and excluded four tests specific to the
  complex tyre's settings, integration and camber and rib behaviour.
- `cargo test --offline --test vehicle_tyres_simple` passed both focused
  tests. They check the finite wheel-state derivatives, steering and braking
  response signs, and pure Pacejka forces in both directions against direct
  evaluation of the historical curves, including the zero-slip limit.
- The five-cycle runs and four single-cycle step runs completed. The
  plotting script checked finite data and identical sampling grids before
  computing comparisons.
- The offline HTML payloads contain 24 traces of 8,501 points in the full
  response and 12 traces of 501 points in each zoom, with finite axes and
  units. On this host the headless browser crashed while starting its
  graphics environment, so this validation covers the generated Plotly
  payloads.
