# Tyre model validation

> Historical development record. For current usage, see the [documentation guide](README.md).

This report separates historical baseline evidence, a temporary sign-only experiment and current implementation checks. The full project report records the final integrated test run and Git integration status. Figures referenced below are available in the working-tree results directory and can be regenerated using the commands in [the vehicle comparison](tyre_model_comparison.md).

## Damping sign

With upward-positive wheel and body velocities and a stationary road, the complex tyre compression is `dz = R0 − r_loaded` and the small-angle compression rate is `−(w + w_corner)`. `LoadedRadius::vertical_force` uses `kz*dz + cz*dz_dot` before unilateral force regularisation. The pre-fix vehicle coupling supplied the opposite rate.

An isolated pre-fix evaluator probe used `dz = 0.01 m`, `kz = 300000 N/m` and `cz = 500 N s/m`. It returned 2900 N when the wheel centre moved downward at 0.2 m/s and 3100 N when it moved upward. For an active spring-damper contact, the expected values are 3100 N and 2900 N respectively. At zero rate both give 3000 N.

The corrected working tree includes `vehicle_vertical_velocity_drives_dissipative_tyre_damping` in `tests/tyre.rs`. It exercises those three cases and split wheel/corner velocities through `Vehicle::evaluate`, checking `dz_dot`, `Fz` and non-positive damping work at positive load. The focused test passed as part of the development tyre test run. This verifies the actual coupling as well as the constitutive helper.

## Rear-load oscillations

A temporary counterfactual before the live correction changed only the complex tyre compression-rate sign in a separate snapshot. It used the same `setup_01.json`, untrimmed initial vehicle state, 17 s sine-steer input, fixed 100 µs RK4 step and 2 ms output samples as the pre-fix complex baseline. The result is evidence for this particular scenario, not a claim of stability for arbitrary vehicle states or operating conditions.

| Rear-right measurement | Earlier sign | Counterfactual corrected sign |
| --- | ---: | ---: |
| Initial straight normal-load range | 0 to 7501 N | 93 to 6695 N |
| Initial straight 0.1 s moving-mean residual RMS | 325.29 N | 248.74 N |
| Forced-steering residual RMS | 11.33 N | 7.01 N |
| Final straight residual RMS | 6.82 N | 6.44 N |
| Peak steering yaw-rate magnitude | 0.504764 rad/s | 0.504761 rad/s |
| Peak steering lateral-acceleration magnitude | 10.273355 m/s² | 10.273219 m/s² |

The corrected sign reduced the initial rear-right residual by approximately 23.5%, while residual motion remained. The untrimmed starting condition, suspension dynamics and contact transitions can contribute. The historical 100 versus 50 µs one-cycle control changed the rear-right force by at most 0.00114 N in the complex case, supporting numerical convergence for that run. A trimmed-state comparison and an independently checked suspension model remain useful to isolate the residual response. The full sign-only run contained 8501 finite samples; its temporary CSV is `/tmp/tyre_damping_counterfactual.csv` on the machine where it was run.

The sign-only startup comparison (`results/tyre_damping_comparison/initial_settling.html`),
full response (`results/tyre_damping_comparison/sine_response.html`) and
exit comparison (`results/tyre_damping_comparison/post_steer.html`) use
the frozen original trace and the temporary counterfactual. These figures
isolate the tyre sign change before Lorenzo's vehicle changes.

The final merged complex vehicle was also run for the same 17-second
manoeuvre, using the user's rear-left belt loss tangent and the merged setup.
Rear-right short-period load RMS in the initial, forced and final phases was
264.53, 8.63 and 6.53 N respectively, compared with 325.29, 11.33 and
6.82 N in the original trace. The merged run also incorporates Lorenzo's
brake, suspension, roll and engine changes, so this comparison does not
isolate damping alone. All 8,501 output samples were finite. See the
merged startup comparison (`results/tyre_merged_comparison/initial_settling.html`)
and full response (`results/tyre_merged_comparison/sine_response.html`).

The prior full vehicle comparison contains interactive plots for steering response (`results/tyre_comparison/sine_response.html`), initial settling (`results/tyre_comparison/initial_settling.html`) and post-steer response (`results/tyre_comparison/post_steer.html`), along with metrics (`results/tyre_comparison/metrics.json`). Those artifacts compare the historical complex baseline to the historical simple model and **predate** the live damping correction. See [tyre_model_comparison.md](tyre_model_comparison.md) for exact inputs, metrics, energy limitations and reproduction commands.

## Contact, shear, thermal and aligning checks

The previous dimensional refactor used Pa for contact pressure and shear stress and N/m³ for tread stiffness. Its independent replay covered 1620 instantaneous operating points over four corners, load, speed, slip and temperature combinations. Across 36 outputs, the maximum difference divided by `max(1, |reference|)` was approximately 1.22 × 10⁻¹⁴. The independent TreadSim force/moment fixtures and analytical compression-hysteresis test passed in that refactor. These checks are described in [the dimensional audit](tyre_model_dimensional_audit.md) and predate the damping correction.

The current development tyre suite adds a check that a nonzero longitudinal force at zero lateral force gives finite aligning moment `−offset*Fx`. This protects the physically meaningful moment after the unused trail quotient was removed. The tyre mechanics development run passed 40 of 41 tests. The remaining failure is the pre-existing 8 kN, 1° equilibrium lateral calibration assertion, with `Fy = −5423.529528396232 N`; the earlier baseline gave the same value. The thermal suite passed 13 tests and the tyre autodiff suite passed 6 tests in that run. The combined development vehicle suite was still running when these lines were written, so its final result is not asserted here.

The shared vehicle stiffness fields are documented in [vehicle_tyre_coupling.md](vehicle_tyre_coupling.md). Its characterization test and the two explicit simple-tyre tests passed in the current development tree. These tests do not claim that the complex model's full-adhesion stiffness estimate is an operating-point tyre-force derivative.

The merged contact law returns zero force when geometric compression is
nonpositive, and returns no tensile force during rapid rebound. Its
positive-force regularisation is monotone through zero. A separate
ground-rise test confirms that rising road height increases compression
rate and damping force. The contact indicator still changes at the
geometric boundary, and the empirical transition width is a numerical
regularisation rather than a measured contact property.

### 8 kN lateral-force calibration

The 3–5 kN force-magnitude target is an explicit earlier requirement, so the
test has not been relaxed. It failed before the dimensional refactor at
`−5423.529528396232 N` and returns the same value after the refactor and
damping correction. The 1,620-point pre/post replay and the independent
TreadSim force/moment tests do not support attributing this difference to the
units conversion. At this operating point the Broyden solution converges to
about 1.5 × 10⁻⁵ N force residual.

An isolated sensitivity sweep at 20 m/s, 8 kN, 1° and the supplied front
setup varied only `compound_shear_modulus`. Moduli 250, 350, 400, 450,
500 and 600 kPa produced respectively −3.493, −4.384, −4.767, −5.108,
−5.424 and −5.970 kN. The present 500 kPa setup therefore needs calibration
against the requested target or real tyre data. Choosing 400 kPa solely to
make this assertion pass would change the model's full force curves and has
not been justified by independent measurements.
Run `cargo run --release --example tyre_calibration_audit` from the crate
directory to repeat the sweep with the current setup.

## Integrated verification

The merged release suite passed 8 Lorenzo vehicle-physics tests, all 18
complex vehicle tests, 13 thermal tests, 6 tyre autodiff tests, 2 historical
simple-tyre tests and the stiffness diagnostic test. The tyre suite passed
42 tests and retained the single 8 kN calibration failure above. The Lorenzo
physics suite selects `TyreModel::LowSpeed` explicitly.

Before the low-speed hybrid, an exploratory run of seven of those tests on the default complex tyre
passed the rest and ground-height checks and failed five. That brush passage
returned zero target when wheel rolling speed was nonpositive, so the model
could not provide locked-wheel, standstill or reverse traction.
The energy-balance and steering-lightening assumptions also differ between
the target tyre and the complex model. These limitations have not been
masked in that historical evaluation.

## Low-speed follow-up

The historical low-speed comparison is in
[low_speed_brush_investigation.md](low_speed_brush_investigation.md). The
current approximation and its validation are in
[low_speed_hybrid.md](low_speed_hybrid.md).
