# Tyre model refactoring

The complex tyre retains its composed wheel, loaded-radius, contact-patch, compound, brush, structure and thermal submodels. This report describes the working-tree implementation and its relationship to the earlier dimensional audit. Integration with other branches and the final test status are reported separately in [the project report](tyre_model_project_report.md).

## Original and current implementation

The earlier TreadSim-derived passage represented some contact quantities as width-integrated line loads and stiffnesses. A prior dimensional refactor changed the contact-patch interface to produce local normal pressure [Pa], the compound interface to give `G'/t` [N/m³], and the brush to apply each node's area exactly once when accumulating force, moment, elastic energy and friction heat. The audit inventory, formula derivations and independent before/after replay are in [tyre_model_dimensional_audit.md](tyre_model_dimensional_audit.md).

The current work changes two additional items.

1. **Compression rate.** `LoadedRadius::evaluate` sets `dz = R0 − r_loaded` [m] and `dz_dot = −(w + w_corner − ground_rise)` [m/s] under the existing small-angle velocity convention. Before this change, the latter expression had the opposite sign. The spring-damper helper remains `Fz_raw = kz*dz + cz*dz_dot`. `tests/tyre.rs` exercises compression, zero rate and rebound through the vehicle-to-tyre bus, including split wheel and corner velocities and a damping-work check.
2. **Pneumatic trail.** The public `BrushOutput` trail member, its `−Mz/Fy` division and the old field check were removed. Brush aligning moment still integrates the local shear stresses with their moment arms. The yaw-moment target, structural relaxation and chassis yaw coupling remain in place. A focused test checks a finite nonzero aligning moment at zero lateral force.

Both changes affect explicit interfaces. Existing callers of `BrushOutput::pneumatic_trail` need to remove that access. The sign correction intentionally changes normal-force transients. The old simple tyre is kept selectable and retains its historical normal-force law for comparison. The shared vehicle and tyre bus descriptions retain their established fields.

The unused `mu_dynamic` field and setup entries were removed. The TreadSim
speed-dependent friction law never consumed them. The complex tyre also no
longer populates the Pacejka coefficients on the bus. The simple tyre still
owns and populates those fields. Existing setups with the old `mu_dynamic` key
remain parseable, but that key has no effect.

## Stiffness and diagnostic choices

The constitutive shear stiffness `G'/t` is the only independent local tread stiffness. `ks*Ai` [N/m] is a derived rib subtotal for force per uniform displacement. `Σ ks*Ai*Li/2` [N per unit slip] is an ideal full-adhesion estimate, not a second material property or a measured operating-point derivative. The complex model currently writes that estimate to the shared local and reference cornering and slip stiffness fields and reports unit ratios, including during sliding. The chassis sums those fields only into axle diagnostic ratios. The old simple tyre gives those same fields different Pacejka-based meanings.

Keeping those public bus fields avoids silently changing the simple-tyre and external-consumer interface. The comments at the vehicle/bus boundary identify the approximation explicitly. [vehicle_tyre_coupling.md](vehicle_tyre_coupling.md) traces the dependency chain and describes what would be needed to publish actual brush, fixed-state or equilibrated slopes. No claim of exact local tyre-force derivatives is made for the current fields.

## Files affected

| Area | Files |
| --- | --- |
| Node-local tyre formulation and units | `src/tyre/{brush,compound,contact_patch}.rs`, `src/tyre/orma/profile.rs`, `src/tyre/{structure,wheel,loaded_radius,equilibrium}.rs`, `src/tyre/thermos/` |
| Vehicle coupling and model selection | `src/{bus,chassis,vehicle,lib,tyre_simple}.rs` |
| Configuration | `setup_01.json`, with corner-specific material, contact and thermal values |
| Focused checks | `tests/tyre.rs`, `tests/tyre_thermal.rs`, `tests/tyre_autodiff.rs`, `tests/vehicle.rs`, `tests/vehicle_tyres_simple.rs`, `tests/vehicle_stiffness_diagnostics.rs` |
| Curve and vehicle tools | [PneumoVis](../tools/pneumovis.md), `examples/tyre_comparison.rs`, `examples/plot_tyre_comparison.py` |
| Model descriptions | `README_Tyre.md`, `TREADSIM_MAPPING.md`, `docs/tyre_physics_review.md`, `docs/vehicle_tyre_coupling.md` and the dimensional and validation reports |

The full list includes earlier working-tree work carried forward into this mission. A file appearing here does not imply that every line was changed by the current damping fix. No user data or reference fixture is classified as obsolete solely by age.

## Limits requiring separate decisions

- The existing small-angle corner velocity does not include the exact `sec²` factors from differentiating the `tan` roll/pitch position geometry.
- The normal-force limiter now gates force on positive geometric compression and uses a monotone positive-force regularisation. A short transition is scaled by the existing force regularisation and vertical stiffness; contact remains a hard indicator at zero compression.
- The Lorenzo integration makes the rear heave suspension use its configured rear damping coefficient.
- Stick/slip and contact decisions remain hard branches. Their differentiability is local and operating-point dependent.
- The complex tyre's 8 kN, 1° equilibrium lateral force is outside its earlier requested calibration band. The damping sign fix is not a reason to retune this value.

The specific tests and numerical comparisons available so far are collected in [tyre_model_validation.md](tyre_model_validation.md). Post-integration checks must be reported only once they have actually run.
