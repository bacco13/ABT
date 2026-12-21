# Tyre physics review

The investigation identified a reversed compression-rate sign in the complex tyre coupling and an unused trail diagnostic. The implementation now uses the corrected rate and computes aligning moment directly. Historical baseline and counterfactual figures below are identified explicitly. See [validation](tyre_model_validation.md) for the status of current checks.

## Local shear, strip stiffness and adhesion stiffness

The compound's local constitutive stiffness is `k_s = G'/t` [N/m³], using tread shear storage modulus `G'` [Pa] and tread thickness `t` [m]. For an adhering tread element, `tau_x = k_s e_x` and `tau_y = k_s e_y` [Pa], with tread deflections `e_x,e_y` [m]. The brush sums `tau*dA` [N] and its moment about the wheel centre. The contact patch supplies local normal pressure `p_z` [Pa]. The Coulomb condition compares `|tau|` against `mu*p_z` [Pa], and the appendix's sliding/re-adhesion projection determines the subsequent tread deflection. This constitutive law and integration are sufficient for the existing elastic tread-passage force model, when combined with its separate contact geometry, belt kinematics, friction law and carcass states.

In `BrushModel::evaluate_ribs`, each rib has effective width `w_i`, length `L_i`, area `A_i = w_i L_i`, and local modulus from its mapped bulk temperature and passage frequency. `strip_stiffness = k_s A_i` [N/m] is the derived resultant force per **uniform** tread deflection over that rib. The summed `tangential_stiffness = Σ k_s A_i` [N/m] is a patch diagnostic and is used to publish an area-weighted shear modulus. It is not an independent material parameter. A nonuniform tread deflection or sliding contact requires the node stresses, not a single multiplication by this value.

The variable `adhesion_stiffness = Σ (k_s A_i L_i/2)` [N per unit slip, also N/rad for the small-angle lateral convention] is a continuum, rigid-belt, full-adhesion small-slip estimate. It arises from integrating a triangular tread-deflection profile along a rib, `∫₀ᴸ k_s w s ds = k_s w L²/2`. It is a geometry-dependent force/slip estimate, not another constitutive stiffness. The discrete downstream sampling and zero-pressure trailing endpoint introduce a `(n−1)/n` factor in the idealised discrete small-slip response. Speed normalization, belt deformation, temperature, actual contact, camber and stick/slip can change the measured derivatives further. The estimated stiffness is assembled before the stick/slip traversal, so it does not report actual adhesion at the current operating point.

`k_lateral`, `k_longitudinal` [N/m] and `k_torsional` [N m/rad] represent whole-carcass responses. They are separate structural properties, not substitutes for the tread constitutive modulus. Belt bending, axial strain, yaw and relaxation alter the tread displacement or transmitted loads. Thermal and pressure fields affect the geometry and local material state. Summed stiffnesses and resultant forces remain meaningful integrated quantities even with a node-local constitutive law.

**Current approach.** The implementation retains `k_s`, stress integration and independent carcass properties. The temporary `strip_stiffness` is a derived integration subtotal, not another independently parameterised physical property. The full-adhesion estimate remains a documented bus diagnostic for the compatibility reasons below.

## Published longitudinal and lateral stiffnesses

`TyreData` defines `local_slip_stiffness` [N] and `local_cornering_stiffness` [N/rad]. In the complex tyre, `BrushModel::forces` assigns **both** `Σ(k_s A_i L_i/2) + 10⁻⁹` and makes the reference stiffnesses equal to the same value. Their tyre ratios are set to 1. The same algorithm is applied to front and rear with each corner's setup. Fz and inflation pressure affect patch geometry, tread modulus and thickness come from the corner setup, and temperature and wheel frequency affect `G'`. Rib discretisation affects each effective chord. At fixed geometry and thermal state this estimate does not depend on slip, camber, friction coefficient or whether elements are sliding. It is not an actual operating-point Jacobian or the steady-state response including carcass equilibrium. The longitudinal and lateral values have different meanings despite sharing the same number. At fixed carcass states, the transmitted `Fx` and `Fy` have zero instantaneous slip derivative at fixed load and stiffness; the brush target derivative and the equilibrated transmitted-force derivative are separate quantities.

`Chassis::body_dynamics` aggregates these public fields into front/rear stiffness ratios. No state derivative or force calculation in `src` consumes those ratios, but external consumers may do so. The legacy simple tyre also uses the shared fields, and supplies a different Pacejka-based estimate. Its reported local terms omit parts of the full derivative and combined-slip chain rule, so these should also be understood as estimates.

**Current approach.** The public fields remain available for both tyre models and are explicitly documented as estimates. Their removal or replacement would require agreement on external bus consumers and chassis diagnostic semantics. See [vehicle coupling](vehicle_tyre_coupling.md). If actual local slopes are needed, define `C_alpha = -∂Fy/∂alpha` [N/rad] and `C_kappa = ∂Fx/∂kappa` [N], specifying whether carcass and thermal states are fixed or equilibrated. The existing dashboard computes the latter kind of lateral slope by equilibrating at ±0.1°, independently of these bus fields. An exact operating-point derivative can be discontinuous at the existing hard stick/slip boundaries and has a computational cost.

## Pneumatic trail and aligning moment

The earlier `BrushOutput::pneumatic_trail` field was set to `-Mz/Fy`, with a special zero case. It was a public API field, but was not used on the vehicle bus or in chassis dynamics, force, thermal, equilibrium, logging, or dashboard paths. A small nonzero `Fy` could make the quotient large, particularly where `Mz` also contains the longitudinal-force offset. The field and division have now been removed.

The physically used aligning behaviour is computed independently. The brush integrates `Mz_raw = Σ (x*tau_y − y_eff*tau_x) dA` [N m], then forms the offset-corrected brush moment and a separate yaw target. The yaw target drives torsional relaxation. The vehicle-transmitted `m_z` comes from the torsional carcass state and the longitudinal-force arm corrections and is added to the chassis yaw moment. Neither moment calculation uses a trail quotient.

**Implemented.** The public trail field, zero initializer, division and test reference have been removed. Both moment equations, torsional dynamics and vehicle yaw coupling are retained. This is a public `BrushOutput` interface change. A focused test checks finite nonzero aligning moment at zero lateral force.

## Vertical deformation and damping

The body/wheel convention is upward-positive. `Chassis::corner_positions` computes `r_loaded = z_body − x*tan(pitch) + y*tan(roll) + z_wheel`. The unsprung state's derivative is `z_wheel_dot = w`. For small angles, `r_loaded_dot ≈ w + w_corner`, where `w_corner = w_body − x*w_pitch + y*w_roll`. The tyre defines positive compression `dz = r − r_loaded`. With constant unloaded radius and flat road, the corresponding rate is therefore `dz_dot ≈ −(w + w_corner)`. More exactly, differentiating the current tangent-position formula introduces `sec²(pitch)` and `sec²(roll)` factors, whereas `w_corner` uses the existing small-angle rate convention.

The force helper correctly defines a spring/damper sum `Fz_raw = k_z*dz + c_z*dz_dot` if its second argument is the **positive compression rate**. Before correction, `LoadedRadius::evaluate` passed `dz_dot = w + w_corner`. The current implementation passes `dz_dot = −(w + w_corner)`. `WheelModel::vertical_dynamics` applies positive `Fz` upward. In the unsaturated region, for upward wheel/road relative velocity `v = w + w_corner`, the earlier damping increment was `+c_z v`, so its mechanical power was `+c_z v²`; with the corrected sign it is `−c_z v²`.

For `dz=0.01 m`, `k_z=300000 N/m`, `c_z=500 N s/m`, and `w_corner=0`, the linear force is:

| Condition | Wheel velocity | Actual compression rate | Historical raw force | Corrected raw force |
| --- | ---: | ---: | ---: | ---: |
| Compression | −0.2 m/s | +0.2 m/s | 2900 N | 3100 N |
| Maximum compression | 0 | 0 | 3000 N | 3000 N |
| Rebound towards unloaded radius | +0.2 m/s | −0.2 m/s | 3100 N | 2900 N |

An isolated probe of the actual `Tyre` and vehicle bus confirmed these values for the rear-left tyre with the supplied setup. It also split the same absolute velocity between wheel and corner motion and obtained the same result. The existing smooth positive-force function modifies these values only negligibly far from zero. Near lift-off its nonlinear unilateral force limit also matters, so energy tests must distinguish the raw damper term from the clipped total contact force.

**Implemented.** The complex vehicle coupling computes `dz_dot = −(w + w_corner − ground_rise)` and keeps the helper's `k_z dz + c_z dz_dot` form. A vehicle-coupled test exercises wheel and corner velocity combinations, zero rate and non-positive damping work at positive contact load. The tangent-versus-small-angle rate convention remains a separate approximation. The historical simple tyre retains its historical force-sign behaviour as the comparison baseline.

## Rear ringing and other contributing effects

The prior identical-input vehicle comparison found initial rear-right short-period load RMS of 325 N for the complex tyre and 331 N for the simple tyre, with 100 µs RK4. Halving the step changed peak one-cycle rear-right force by only about 0.0011 N for the complex case and 0.0000011 N for the simple case. At that historical baseline both models used the same problematic vertical damping sign. This shows the ringing is not specific to the brush friction law and makes integration-step error at those step sizes unlikely. The historical sign error can inject energy. The original model-to-model comparison cannot isolate its contribution, which is investigated by the sign-only counterfactual below.

A temporary, isolated counterfactual changed only the complex tyre's compression-rate sign and reused the same vehicle, setup, initial conditions, 100 µs RK4 step and 2 ms samples. Over the initial straight, rear-right load ranged from 0–7501 N before to 93–6695 N with the sign corrected. Its 0.10 s moving-mean residual RMS fell from 325.3 N to 248.7 N, approximately 23.5%. In the full 17-second run, the same metric changed from 11.33 to 7.01 N during steering and from 6.82 to 6.44 N in the final straight. Peak steering yaw rate was 0.504764 versus 0.504761 rad/s, and peak lateral acceleration was 10.273355 versus 10.273219 m/s². All 8,501 counterfactual samples were finite. The corrected case still rings, so the sign error contributes to this transient but does not explain it entirely. These results apply to this setup and manoeuvre, and the experiment did not change the project implementation.

The initial vehicle state was not trimmed: both cars start with total normal load 7680 N, and the total load drops to about 1629/1169 N at 0.12 s before rising to about 14337/14532 N at 0.25 s for complex/simple. Both leave or approach contact at the rear. Their normal-force closures differ: the complex tyre regularises/clips negative load, while the simple tyre permits signed load. Contact clipping, coupled suspension/unsprung modes, stiffness, damping magnitudes and the initial conditions can all affect the observed waveform. The previous limiter acted on spring-plus-damper force even without geometric contact and its microscopic regularisation was non-monotone. The final implementation gates on positive compression and regularises the compressive force monotonically. Lorenzo's integration also changes rear heave suspension to use its configured rear damping coefficient.

Recommended validation after approval: check compression/rebound signs and power with a single wheel at fixed positive compression, compare original and corrected complex models under identical full-vehicle initial conditions and step sizes, then repeat from a trimmed straight-line state and with fixed or simplified suspension to separate tyre damping from startup and coupling effects. Check contact transitions and tyre force delays explicitly. Compare per-wheel load, compression, velocity, rear frequency and decay, wheel speed and body motion. Do not infer overdamping or underdamping from the current force trace alone.

## Dashboard and compatibility

The dashboard from this review predates [PneumoVis](../tools/pneumovis.md). The simple-tyre model remains selectable. The unused `mu_dynamic` field has been removed. Shared Pacejka bus fields remain for the legacy simple model, while stiffness diagnostics remain for vehicle and external bus consumers.

## Remaining engineering questions

1. The shared stiffness bus values are approximate public diagnostics. A replacement needs an explicit derivative definition, held-state conditions and external-consumer migration plan.
2. Test the normal-force limiter around geometric separation and the non-monotone microscopic regularisation separately from the damping-sign correction.
3. Examine the rear suspension damping configuration and finite-angle position/rate consistency as independent changes. Preserve the historical simple tyre when comparing against its previous behaviour.
4. Repeat the full vehicle comparison from a trimmed initial condition and with isolated or simplified suspension to quantify remaining coupled ringing.

## Low-speed follow-up

The historical forward-only passage was not valid for a locked or reverse
wheel. The separately documented [low-speed approximation](low_speed_hybrid.md)
now supplies force memory and a reversed passage; the original diagnosis
and the open distributed-model energy questions remain in
[low_speed_brush_investigation.md](low_speed_brush_investigation.md).
