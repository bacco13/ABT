# Current tyre model

> Historical development record. For current usage, see the [documentation guide](README.md).

This document describes the model architecture and its present limits. The
source and setup used by an individual run are authoritative for numerical
results; earlier reports linked below are historical records of their stated
revisions and setups.

## Architecture and vehicle coupling

`Vehicle::new` and `Vehicle::with_setup` select the complex tyre by default.
`Vehicle::with_tyre_model` can instead select the retained `Simple` or
`LowSpeed` empirical models. Each corner of the complex tyre composes wheel,
loaded-radius, contact-patch, compound, structural, brush, low-speed and
thermal submodels. They exchange corner data on `Bus<VehicleBus<M>>`; the
vehicle supplies wheel-centre motion and road conditions and consumes tyre
forces and moments. The wheel and carcass state derivatives are exposed for
the vehicle integrator. No tyre state is secretly integrated in a normal
force evaluation. The optional 3-by-3 Broyden equilibrium solver is for
external equilibrium studies, not the normal dynamic evaluation path.
See [vehicle coupling](vehicle_tyre_coupling.md) and
[component descriptions](../README_Tyre.md#components).

The tyre frame uses +x forward and +y left; compressive Fz is positive.
For longitudinal wheel-centre speed `u` [m/s], lateral speed `v` [m/s],
unloaded radius `R0` [m] and wheel angular speed `omega` [rad/s], positive
`R0*omega-u` drives a positive Fx [N]. Positive lateral slip generally
produces negative Fy [N]. Moments are in N m, angles in radians, pressures
in Pa and temperatures on the bus in K. The model reads wheel angular speed,
not an externally imposed slip ratio, as its mechanical state.

## Mechanical equations and setup

The vertical spring/damper produces normal load from radial compression and
its rate. The membrane footprint uses projected area `A = Fz/p` [m²] at
gauge pressure `p` [Pa], with an even sixth-order lateral crown and a
longitudinal parabolic profile. It is divided into `nrows` lateral strips;
`nnodes_x` controls the spatial intervals in the rolling direction. Local
normal pressure, friction and tread-element shear are integrated over the
patch. The brush follows the TreadSim element passage, including combined
slip and camber kinematics; reverse rolling uses the opposite inflow edge.
Its default local return regularizes the adhesion/sliding transition; the
original TreadSim switches remain selectable, and other branches mean the
complete tyre is not globally smooth. Tread
passage is quasi-steady at each evaluation; individual tread nodes are not
persistent dynamic states. The [TreadSim mapping](../TREADSIM_MAPPING.md)
provides the equations, coefficients and deviations from the appendix.

Carcass `dx`, `dy` [m] and `dtheta` [rad] are dynamic states with explicit
first-order relaxation derivatives. Translational stiffnesses [N/m] and
torsional stiffness [N m/rad] have the form `K(p) = K0 + p*K1`. The lateral
belt is a tensioned beam on an elastic foundation, with the tensionless
point stiffness linked to lateral carcass stiffness. Pressure and centrifugal
terms contribute belt tension. The instantaneous belt slope and longitudinal
strain modify tread-passage velocity; their full time-dependent deformation
work is not resolved. The beam assumptions and formulas are detailed in
[README_Tyre](../README_Tyre.md#belt-bending).

Configuration is corner scoped: `tyres.fl`, `tyres.fr`, `tyres.rl`, and
`tyres.rr`. The repository's `setup_01.json` and `setup_dil.json` are concrete
setups, not interchangeable calibrations. Important mechanical keys include
`r`, `k_z`, `c_z`, `inflation_pressure`, `nnodes_x`, `nrows`,
`compound_shear_modulus`, `compound_thickness`, `mu_static`,
`mu_dynamic`, the three `k_*` intercepts and their `*_pressure_slope`
coefficients, `belt_width`, `belt_thickness`, `belt_E`, `belt_density`, and
`low_speed_transition`. The [setup and equations reference](../README_Tyre.md)
and [coefficient mapping](../TREADSIM_MAPPING.md) specify units, defaults and
additional parameters. Defaults and fallback behaviour are defined in each
submodel's parametrisation; use the actual JSON file when reproducing a run.

## Low speed and energy

The low-speed submodel retains force memory in the existing carcass states
and transitions to rolling passage with a configurable circumferential-speed
scale. A combined force limit uses the integrated local friction capacity;
the approximation does not reconstruct local low-speed shear fields. It is
not a general static-friction solver. A stationary preloaded carcass can
therefore retain force; a virgin undeformed contact should not create force.
The model includes approximate damping and heat generation and does not yet
resolve all torsional, footprint-remapping and loaded-radius work.
A known energy defect remains: slip uses `R0` while wheel torque uses
`r_loaded`; changes in stiffness, torsional storage and transition work are
also omitted from the reduced energy accounting. Consequently retained
deformation may deliver more mechanical work than its accounted stored
energy, and the full coupled model has no established passivity guarantee. The assumptions, energy checks,
transition limitations and reproductions are recorded in
[low-speed hybrid](low_speed_hybrid.md) and the earlier
[low-speed investigation](low_speed_brush_investigation.md).

## Thermal and pressure states

A fixed circumferentially averaged mesh has four width columns and six depth
layers (four rubber and two belt), plus lumped gas and rim temperatures: 26
temperature states per tyre. Their derivatives have the assembled network
form `T_dot = A*T + B`; the integrator advances the states. Conductance
between adjacent cells uses material properties and interface geometry.
Ambient air, road, gas and rim exchange heat through configured boundary
coefficients. Contact-to-thermal and thermal-to-contact mappings connect the
moving contact strips to fixed columns. Friction, rubber hysteresis and belt
hysteresis supply approximate heat sources. Rubber and belt thermal properties
are separate; setup keys and units are listed in the
[thermal reference](../README_Tyre.md#thermal-and-pressure-setup).

For sealed gas at fixed cavity volume, pressure evolves from the gas
temperature derivative using the ideal-gas relation, with absolute pressure
used in the relation and gauge pressure exposed to the tyre. The thermal
surface temperature affects friction through a Gaussian factor; a frequency-
and temperature-dependent standard-linear-solid approximation changes
rubber storage modulus and loss. These are initial calibration models, not a
resolved history-dependent viscoelastic tread simulation.

## Validation and known issues

Focused tests cover the contact patch, forces and signs, low-speed contact,
thermal network, vehicle coupling and local automatic-differentiation
Jacobians. Differentiation checks at selected points do not prove smoothness
at TreadSim branch transitions. The preceding clean release baseline reported
113 passed and one failed: the 8 kN, 1° calibration assertion produced
`Fy = -5016.434394 N`, just outside the asserted range. An audit found approximately −4697.387 N
at 450 kPa versus −5016.434 N at 500 kPa under the tested setup. This sensitivity does not establish a correct
calibration; neither the setup nor the assertion should be changed without
independent tyre data. The separately edited cornering-stiffness example
exports stiffness in N/degree but labels its SVG axis N/radian; its plot
label therefore needs correction before interpreting it.
See [validation report](tyre_model_validation.md),
[dimensional audit](tyre_model_dimensional_audit.md),
[physics review](tyre_physics_review.md), and
low-speed plots and metrics (`results/low_speed_hybrid/comparison.html`).
For current test outcomes, use the results of a fresh run against a single
source snapshot and record the exact setup and any uncommitted inputs.
