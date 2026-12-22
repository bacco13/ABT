# Pneumos implementation conventions

This document is the maintainability contract for the tyre model. Keep the
physical model, calibration and numerical implementation distinct. A refactor
must not be used to retune the tyre or to remove an existing model path without
an explicit physics decision.

## Source layout and documentation

The canonical Rust module is `pneumos`, with the complete component container
and staged evaluation in [`src/pneumos.rs`](../src/pneumos.rs). The component
modules have descriptive file names, for example `pneumos/tiber.rs` and
`pneumos/tiber/fourier.rs`. A module with child files uses the modern Rust
`name.rs` plus `name/` layout, not a generic `mod.rs` file. Existing client
code using `toy_vehicle::tyre` continues to work through the compatibility
alias. Keep the bus as the submodel boundary.

- Each source file starts with `//!` Rustdoc describing its physical or numerical
  responsibility, input/output quantities and relationship to its parent.
- Each named function (including private methods, trait declarations and
  implementations, and test cases) has `///` documentation.
- Annotate physical parameters, states and dimensional intermediates inline
  at their declarations: `// [N/m] effective lateral carcass stiffness`.
  Use `[-]` for dimensionless ratios. When a variable's unit depends on a
  generic input or scope, document that dependence instead of inventing a unit.
- Document governing equations, assumptions, numerical approximations and
  relevant configuration keys at the implementation itself; explain why a
  regularization is needed, not merely what the code syntax does.
- Historical study documents and workflows may refer to the source paths of
  earlier commits; keep those references when reproducing the old studies.

## Automated style and review contract

The repository owns formatting and editor settings in [`rustfmt.toml`](../rustfmt.toml),
[`clippy.toml`](../clippy.toml), [`.editorconfig`](../.editorconfig) and
[`.vscode/settings.json`](../.vscode/settings.json). [`AGENTS.md`](../AGENTS.md)
applies the same engineering rules to coding agents.

- Rust formatting uses a 110-column target, four spaces, stable Rust 2021
  syntax rules and the version 1.100.1 formatter used in CI. Inline comments
  are retained; the width is a target, not a reason to remove a physical explanation.
- Use a consistent `snake_case` vocabulary. Keep standard symbols such as
  `k_y`, `f_z` and `omega` when the physical meaning is documented; avoid
  ambiguous names for dimensional intermediates. Preserve external bus and
  JSON setup names and the public compatibility aliases.
- Prefer named physical intermediate quantities over deeply nested
  expressions. Do not change floating-point association, scalar arithmetic,
  branch order, regularisation or allocation behaviour to make code prettier.
- Organise implementations by responsibility: setup and initialisation,
  physical laws, numerical solvers, runtime assembly and tests. A method
  should normally have one physical responsibility. Aim for 20–60 lines,
  review functions exceeding 100 lines or cognitive complexity 25, and
  retain justified numerical kernels when splitting would obscure equations
  or harm performance. Complexity warnings are advisory, not blanket errors.
- [`tools/check_pneumos_docs.py`](../tools/check_pneumos_docs.py) checks
  the file/method Rustdoc structure in first-party tyre source and reports
  the number of inline unit annotations. It cannot infer physical dimensions
  or prove that a mathematical explanation is correct; review those manually.
- Leave vendored and path dependencies untouched. Keep formatting-only
  changes distinct from physical or structural changes and run regressions.

Local checks (add `--offline` to build, Clippy and test commands for the
standalone offline export):

```sh
cargo +1.100.1 fmt
cargo +1.100.1 fmt --check
python3 tools/check_pneumos_docs.py
cargo clippy --locked --all-targets --no-deps -- \
  -W clippy::cognitive_complexity -W clippy::too_many_lines
cargo test --locked --release
```

The pinned formatter is for consistent diffs; it does not increase the
declared minimum Rust compiler version.

## Mathematical Rustdoc

Document every nontrivial physical equation at its implementation site,
including private functions. The executable equation and its documentation
must change together. A short function should have one physical responsibility.

Use this structure:

- **Purpose**: what the equation computes and why.
- **Equation**: write the governing relation and define the symbols.
- **Units**: inputs, result, parameters and dimensional intermediate values.
- **Assumptions**: reference state, coordinate frame, boundary conditions,
  constitutive approximation and applicable range.
- **Numerics**: singular guards, quadrature, truncation, regularisation,
  interpolation, precomputation and any derivative-specific path.
- **Reference**: the appropriate repository derivation, publication or appendix.
  Do not invent a literature equation number for an empirical fit.

For example, the belt's circumferential modal compliance is documented at
`RingCompliance::from_foundation` in
[`tiber/fourier.rs`](../src/pneumos/tiber/fourier.rs), and the local tread force
projection at `advance` in [`stria/sliding.rs`](../src/pneumos/stria/sliding.rs).
Use readable mathematical text in Rustdoc without assuming a LaTeX renderer.

### Internal SI units and signs

| Quantity | Internal unit |
| --- | --- |
| Length, deflection, distance, relaxation length | m |
| Angle, angular speed | rad, rad/s |
| Velocity | m/s |
| Force, moment | N, N m |
| Gauge inflation pressure, contact pressure, shear modulus | Pa |
| Carcass stiffness, yaw stiffness | N/m, N m/rad |
| Distributed tread stiffness | N/m³ |
| Ring foundation per circumference length | N/m² |
| Axial rigidity, beam bending rigidity | N, N m² |
| Laminate membrane stiffness, plate bending rigidity | N/m, N m |
| Temperature, temperature rise | K |
| Thermal power, heat flux, energy | W, W/m², J |

The steered tyre frame is x forward, y left, z up. Positive driving slip
means omega*R > u and positive Fx. Positive lateral slip angle produces
negative Fy. Positive vertical compression and Fz are compressive.
Pressure is gauge unless explicitly marked absolute; ideal gas calculations
use absolute pressure. Convert legacy setup angles in degrees and temperatures
in Celsius at the parameter/initialisation boundary. Do not add an implicit
conversion to a hot loop. Unit annotations in comments are not redundant
when generic scalars share the same Rust representation.

## Configuration ownership

Prefer the existing typed submodel records to parallel untyped dictionaries.
Use a typed `from_setup` constructor where the complete configuration can be
resolved at once; publish bus parameters separately. Validate required and
new fields during initialisation. Preserve documented legacy fallbacks,
clamps and aliases; changing validation of existing fields is an intentional
API change, not a tidy-up.

There are four kinds of numbers:

| Category | Location |
| --- | --- |
| Physical material and geometry | Corner setup or construction-derived quantities |
| Empirical calibration | Named typed parameters, defaults and units |
| Numerical controls | Named solver-local constants or settings, with range and reason |
| Exact mathematical constants | Expression or standard-library constant; do not add a setup key |

Shared legacy geometry and material defaults live in
[`parameters.rs`](../src/pneumos/parameters.rs). Distinct coefficients with the
same value must not be conflated. The fallback for a standalone default Tiber
(0.5 m relaxation length) differs intentionally from a missing JSON relaxation
length (0.30/0.25/0.20 m in lateral/longitudinal/yaw order). Similarly Materia
uses the old longitudinal/lateral grip mean for a setup without `mu_static`;
its standalone default remains 1.8. `nnodes_x` takes precedence over the older
`tread_segments` key. Values must be resolved independently of prior
parametrisations.

New optional coupled-Persson settings (per corner, under `thermal.rubber`):

| Key | Default | Unit |
| --- | ---: | --- |
| `persson_hot_temperature_shift_k` | 10 | K |
| `persson_hot_peak_ratio` | 0.70 | - |

Only used with `persson_thermal_coupling`; the hot peak must be below
the cold envelope at the shifted optimum. The existing sliding-distance
scale and decoupled hot ratio are unchanged.

Compile-time Fourier order, polynomial projection order, quadrature
coefficients and the compact brush's SIMD layout remain compile-time
numerical choices. Do not turn those into dynamic allocations merely to
make them configurable.

## Structure and hot-path design

Stria's public facade reads configuration and interfaces with Pneumos.
The spatial traversal lives in `stria/passage.rs`. It samples the belt once
and visits each panel once in transit order:

| Module | Owns |
| --- | --- |
| `stria/mesh.rs` | Spatial discretisation |
| `stria/kinematics.rs` | Belt sampling, panel geometry and relative motion |
| `stria/grip.rs` | Local composition of Materia friction laws |
| `stria/sliding.rs` | Tread history, legacy and regularized return laws |
| `stria/energy.rs` | Sliding work and recoverable elastic energy |
| `stria/integration.rs` | Panel force and moment quadrature |
| `orma/footprint.rs` | Contact geometry, rib load/area conservation, pressure access |

Prefer explicit typed inputs and outputs, narrow visibility, generic
`ModelType::Value` for live physical quantities, and small inlineable
pure helpers. Use a primal scalar only for a documented branch selection,
or where the derivative treatment has been verified. Do not duplicate physics
between fast and AD paths. Maintain the existing const-generic compact
specialisation, precomputation and reusable inline storage. No additional
brush pass or runtime iterative carcass solver is introduced.

## Bus-based submodel interfaces

The vehicle owns integrating states, their derivatives and published diagnostics
in `VehicleBus` and each corner's `TyreData`. Pneumos orchestrates the
submodels, and each submodel reads its physical inputs and publishes its own
results directly to the bus. There is no separate exchange layer or shadow
state.

```
Vehicle / integrator
        |
   VehicleBus
        |
     Pneumos      (evaluation order, typed model selection)
        |
   +----+-----------------------------------------+
   |    |    |     |        |      |      |      |
Trochus Altus Orma Tiber Materia Stria Limen Thermos
   |    |    |     |        |      |      |      |
   +----+----+-----+--------+------+-------+------+
                    TyreData
```

Use `&mut TyreData<M>` for a corner-local submodel that reads or writes
vehicle fields; use `&TyreData<M>` for read-only access. Pass the full
`Bus<VehicleBus<M>>` only when other vehicle data are needed. Configuration-only
functions need no bus argument. Do not duplicate the bus into large input and
output records, or add an adapter module merely to rename fields. A submodel
owns the publication of its physical results.

Isolate useful, independently testable mathematical kernels with small
physical arguments and documented units, such as the scalar relaxation law
in `tiber/dynamics.rs`. Retain meaningful model objects for physical
intermediate results or reusable precomputation (`ContactPassage`,
`BeltProfile`, `ContactHeat`, the cached `ContactGeometry`), rather than
putting temporary numerical storage on the bus. The standalone brush API
also retains its typed `TreadSimInput` for use without a vehicle.

Pass contact heat directly from Stria through Limen to Thermos. Restore
the structural forces before the final limit in the combined force/rate
stage. This ordering is important: carcass forces and brush targets are
not the same quantity. No duplicate evaluation, extra brush pass, dynamic
dispatch or internal time integration is introduced.

### Contact strategies

`orma/strategy.rs` resolves the historical setup flags into mutually
exclusive normal geometry before construction precomputation.

| Geometry choice | Meaning |
| --- | --- |
| Geometric | Prescribed crown, area from membrane pressure |
| Prescribed ring | Periodic free arc with supplied foundation |
| Natural ring | Free-arc or load-closed law with condensed construction support |
| Construction membrane | Plain, casing-corrected or CLT-bending membrane |

Pressure projection is orthogonal where physically compatible, and shell
roll accompanies an available projected pressure operator. Coupled shell
contact requires construction, 4–16 ribs, zero taper and no competing
normal law. Preserve the legacy precedence: free arc wins if both ring
and load-closed flags are set; a natural free arc suppresses projected
pressure. A missing condensed membrane reaction falls back to the plain
membrane. The parser tests cover these choices and invalid combinations.

Arcus' laminate/coefficient inputs are also resolved into a typed selector
at initialisation. Existing variant names, setup keys, scalar types and
public model traits remain compatible. Independent numerical switches
(such as selecting a compact mesh or enabling a foundation) remain
independent; do not introduce new user-facing model flags for the same law.

## Verification for any refactor

1. Compile all targets and run the tyre and vehicle tests, including
   derivatives against central finite differences.
2. Compare passive and AD signatures against the exact parent commit;
   cover load, pressure, speed, camber, and both longitudinal and lateral slip.
3. Check load closure, lift-off, reverse rolling, zero grip, stationary
   contact, and thermal energy/dissipation.
4. Compare runtime in a release build with the same setup, toolchain,
   scalar type and grid. Repeat timings; compare medians, not a single sample.
5. Preserve the dependency manifest, setup files, public configuration keys,
   state count, and vehicle bus schema unless a separate change is approved.

The existing `tyre_runtime_bench` example includes `signatures`,
`signatures-f64` and `full` stages for this purpose.
