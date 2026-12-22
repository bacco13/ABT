# Vehicle and tyre stiffness coupling

The vehicle equations use the tyre's nonlinear forces and moments directly. The fields named `local_cornering_stiffness` and `local_slip_stiffness` feed axle-level **reporting diagnostics**. They are not needed to evaluate forces, integrate the state equations, or build the state Jacobian. The complex tyre's values are full-adhesion estimates, and are not actual local force derivatives at the current operating point.

## Dependency chain

During `Vehicle::evaluate`, chassis kinematics supplies wheel-centre velocities and the vertical state. The chosen tyre computes normal load, then its forces and wheel dynamics. For the complex tyre, the brush supplies force targets and the structural model supplies the transmitted forces

```text
Fx = Klong * dx
Fy = Klat_effective * dy
Mz = Ktors * dtheta - longitudinal_force_arm_corrections
```

The tyre carcass derivatives relax `dx`, `dy` and `dtheta` towards the brush targets divided by the corresponding structural stiffnesses. The chassis rotates `Fx` and `Fy` into its frame, adds aerodynamic forces, and calculates accelerations. It sums the resulting tyre force moments and the tyre `Mz` values for yaw acceleration. The brake model computes wheel angular accelerations from transmitted `Fx`, loaded radius, drive torque, brake torque and coupled rear driveline inertia. Vertical and suspension dynamics use normal and suspension forces. None of those calculations reads either local slip-stiffness diagnostic.

`Chassis::body_dynamics` publishes an axle ratio for each direction. For example, the front lateral ratio is

```text
(CFy_local_FL + CFy_local_FR) / (CFy_reference_FL + CFy_reference_FR)
```

The same aggregation is used at the rear and for longitudinal stiffness. No in-repository force, suspension, wheel, or state-derivative calculation reads these four ratios. They are public bus data and may have external consumers. Their denominators are not regularized in `Chassis::body_dynamics`; in a simple-tyre zero-load case they can become zero. The complex model adds a tiny offset to the corresponding tyre stiffness estimates.

`ModelDescription` lists actual states and their derivatives separately from these diagnostic bus fields. The `TopLevelModel` Jacobian and finite-difference APIs differentiate the model's actual requested outputs with respect to requested inputs. They do not automatically substitute these stiffness fields into the physical equations. A caller can explicitly request a diagnostic as a Jacobian output, in which case it gets the derivative of the diagnostic itself. See `tests/vehicle.rs` and `tests/tyre_autodiff.rs` for the tested Jacobian and integration paths.

## Complex tyre approximation

The material-level relation is based on the tread shear storage modulus `G'` [Pa] and thickness `t` [m]

```text
ks = G' / t                         [N/m³]
tau_x = ks * tread_def_x            [Pa]
tau_y = ks * tread_def_y            [Pa]
dFx = tau_x * dA                    [N]
dFy = tau_y * dA                    [N]
```

Stresses and contact pressure remain local. The brush integrates over each rib's local sample area, with a Coulomb limit and stick/slip transitions. The whole-carcass stiffnesses `Klat`, `Klong` [N/m] and `Ktors` [N m/rad] are distinct structural properties. The summed patch stiffness `Σ ks_i Ai` [N/m] describes force per uniform displacement; it is also distinct from the slip-stiffness diagnostics.

For each rib with effective area `Ai` and length `Li`, the code computes the continuum full-adhesion approximation

```text
C_adhesion = Σ (ks_i * Ai * Li / 2)    [N per unit slip, or N/rad]
C_reported = C_adhesion + 1e-9         [N per unit slip]
```

`BrushModel::forces` publishes `C_reported` into both `local_cornering_stiffness` [N/rad] and `local_slip_stiffness` [N], and into both corresponding references. The model sets the tyre ratios to one. The resulting axle diagnostics are also one for the complex tyre, including during sliding. The 10⁻⁹ offset is a numerical denominator guard, rather than a material property. This estimate is recomputed with the footprint and local material state. Load and pressure affect geometry, and the mapped bulk temperature and rolling frequency affect `G'`. Front and rear use the same algorithm with their own parameters.

**APPROXIMATION:** The estimate assumes a fully adhering, small-slip tread and a rigid belt, with a continuum linear deflection profile along each rib. It is formed independently of the actual sliding distribution. Consequently it does not generally equal either `−dFy/dalpha` [N/rad] or `dFx/drSlip` [N] at a particular operating point. Its identical value for both directions does not imply equal actual lateral and longitudinal responses. It ignores the current stick/slip state, belt and carcass response, force saturation and camber-induced bias. With 30 intervals, the idealized downstream discrete sum alone is 29/30 of the continuum estimate when its trailing zero-pressure sample is omitted. Speed normalization introduces additional factors. At nonzero combined slip or near lift-off, these diagnostics can be especially misleading. At zero load the offset dominates while the calculated tyre ratios remain one.

At fixed carcass states, load and stiffness, instantaneous transmitted `Fx` and `Fy` do not change directly with a slip-input perturbation. The derivative of the **brush target** at fixed states is a different quantity from the slope of the **equilibrium transmitted force**, where the carcass states are allowed to adjust. The distinction also applies to transient frequency response. The dashboard's CFy is an equilibrium finite difference using ±0.1° and its Broyden equilibrium solver. It does not read the `local_cornering_stiffness` bus field.

A physically interpretable differential output would need to state which force is differentiated, which states and temperature or pressure are held fixed, the coordinate and sign convention, and the treatment of contact and stick/slip transitions. The current hard transitions can make derivatives discontinuous. Automatic differentiation or controlled finite differences of the nonlinear force calculation can provide local sensitivities away from those boundaries. Equilibrium slopes additionally require a converged equilibrium and implicit or repeated equilibrium solves. No such approximation is required by the present vehicle state equations; retaining, renaming or removing the reporting fields is an API and external-consumer decision.

## Legacy simple tyre

`Vehicle::new` and `Vehicle::default` select the complex tyre.
`Vehicle::with_setup` reads `tyres.model`, with `complex` as the default.
`TyreModel::Simple` selects the historical Pacejka model and
`TyreModel::LowSpeed` selects the Pacejka reference with a direct aligning
moment. Both empirical choices regularise slip near zero speed and read
their `b_x`, `c_x`, `e_x`, `mu0_x`, `dmu_dz_x` and lateral counterparts
from the corner setup.

The simple model reports reference estimates `B*C*mu*Fz` for each direction and computes operating estimates using a cosine and denominator based on its normalized slip. These are model-dependent approximations: their formulas omit the `1 − E + E/(1 + (B*s)²)` factor from differentiating the inner Pacejka expression and do not represent the complete combined-slip chain rule. Its per-tyre `correct_combined_stiffness` scales the reported fields by its slip-direction shares **after** the chassis axle ratios have been computed in `Vehicle::evaluate`. These legacy values therefore have a different interpretation and timing from those in the complex model. See `src/principia.rs` and `src/vehicle.rs` before modifying their public bus contract.

## Setup and validation

The complex full-adhesion estimate has no separate tuning key. Its inputs come from `compound_shear_modulus`, `compound_thickness`, tread thermal parameters, `nrows`, tyre pressure and normal-load-dependent contact geometry. The carcass pressure stiffness slopes and relaxation lengths affect the force trajectory rather than being direct inputs to this estimate. `nnodes_x` selects the tread passage samples, while the estimate itself uses a continuum integral.

`tests/vehicle_stiffness_diagnostics.rs` records the present diagnostic limitation by changing the lateral slip at fixed carcass state and checking that the brush target changes while the reported full-adhesion estimate and ratio do not. This is a characterization of the existing interface, not a physical validation of its accuracy. `tests/vehicle_tyres_simple.rs` checks that the explicitly selected simple tyre retains its nonlinear force law and expected vehicle inputs.

## Low-speed follow-up

The earlier complex tyre could not hold a stationary vehicle on a slope or
provide reverse traction. The present lumped approximation uses the existing
carcass states as low-speed force memory and shares the brush's integrated
local friction capacity with the output limiter. See
[low_speed_hybrid.md](low_speed_hybrid.md) for the vehicle comparisons and
limitations, and [low_speed_brush_investigation.md](low_speed_brush_investigation.md)
for the earlier diagnosis.
