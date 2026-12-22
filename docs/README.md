# Documentation guide

## Setup and model selection

- [Pneumos catalog](tyre_modularity.md) explains the tyre variants, their components, setup keys and global modifiers.
- [Construction inputs](natural_tyre_parametrisation.md) and [front and rear setup notes](tyre_single_pass_warp.md#four-corner-vehicle-setup) describe the geometry and laminate inputs.
- [PneumoVis](../tools/pneumovis.md) covers interactive sweeps and offline snapshots.

## Model reference

| Topic | Reference |
| --- | --- |
| Vehicle states and evaluation | [Vehicle equations](MODEL.md) and [vehicle–tyre coupling](vehicle_tyre_coupling.md) |
| Brush, friction and thermal model | [Tyre equations and conventions](../README_Tyre.md) and [Thermos extension points](../README_Tyre.md#thermal-code-and-extension-points) |
| Belt response and carcass | [Fourier belt](fourier_belt.md), [natural-shape shell and belt](natural_shape_shell_belt.md), and [Arcus ring](nakajima_ring.md) |
| Footprint and pressure | [Construction pressure](contact_pressure_from_construction.md) and [contact implementation](tyre_contact_final_report.md) |
| Uneven road / geometric enveloping | [Tandem-cam effective road](tandem_cam.md) |
| Vertical response | [Physical loaded radius](physical_loaded_radius.md) and [finite geometry](finite_geometry_loaded_radius.md) |
| Low speed and reverse | [Limen transition](low_speed_hybrid.md) |
| Physics priorities | [Current coverage and gaps against Koutný](koutny_physics_priorities.md) |

## Validation and examples

Run the vehicle and tyre suite with `cargo test --release`. For an independent
equilibrium sweep with SVG and CSV output, use
`cargo run --release --example tyre_fy_curve -- tyre_fy_curves.svg`.

Use the [runtime guide](tyre_runtime.md) to compare full-vehicle RHS and RK4
step rates and see the effect of reducing the brush grid.
The [speed branch comparison](tyre_speed.md) covers edge integration,
pressure modes and the compact adhesion-biased grids.

To generate the front and rear Forma report, install NumPy and Matplotlib in
your Python environment, then run the following from the repository root.

```sh
python3 examples/tyre_validation_report.py --setup setup_01.json --speed-kph 100
```

Open `results/tyre_validation/tyre_validation_report.html`. It includes
pure-slip forces, stiffness across pressures, peak grip, derivatives, camber
response and geometry. The same directory contains raw data and the Cargo
test log. Use `--output` for a different directory, `--offline` for cached
dependencies, or `--skip-tests` for a plot-only refresh.

## Code map

Use the same setup with either scalar type. The examples and integration
tests show how to initialise the vehicle bus and step the model.

```rust
use fabrica::{ConfigurationParser, Passive, Tangent};
use toy_vehicle::Vehicle;

let json = std::fs::read_to_string("setup_01.json").expect("read the vehicle setup");
let setup = ConfigurationParser::from_json(&json).expect("parse the vehicle setup");
let passive = Vehicle::<Passive<f64>>::with_setup(setup.clone());
let differentiated = Vehicle::<Tangent<f64, 8>>::with_setup(setup);
```

| Change | Start here |
| --- | --- |
| Vehicle evaluation or setup selection | [Vehicle composition](../src/vehicle.rs) |
| Tyre variants or setup selectors | [Tyre composition](../src/pneumos.rs), [variant implementations](../src/pneumos/variants.rs) and [selector catalog](../src/pneumos/catalog.rs) |
| Road geometry and enveloping | [World](../src/world.rs), [road profile and tandem cam](../src/world/road.rs) |
| New bus fields or diagnostics | [Vehicle and tyre bus](../src/bus.rs) and [integration tests](../tests) |
| Dashboard data or visualisation | [Rust sweep](../examples/tyre_tools.rs), [Python runner](../tools/pneumovis.py) and [browser assets](../tools/pneumovis) |

## Historical investigations

The [project report](tyre_model_project_report.md), [refactoring notes](tyre_model_refactoring.md),
[vehicle comparison](tyre_model_comparison.md) and [runtime study](tyre_runtime.md)
record earlier experiments and their operating points. Their findings apply
to the revisions described in each report. Generated results appear under
`results/` when the associated scripts are run.
