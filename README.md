# Pneumos (ABT) — standalone tyre model

This repository is the standalone extract of the current Pneumos implementation
from the `pneumos-readability` source branch, revision
`8fbcb0eb2dedd638d99b2d033b3e1aaf9274f6d8`. The runtime container and all 66 component
files in `src/pneumos/`, plus both empirical tyre implementations, are copied
byte-for-byte from the source. The refactor changes names and documentation,
not tyre physics or parameters. The typed tyre bus is retained.
See [export scope and provenance](EXPORT_NOTES.md) for the small integration
adaptations required to run the tyre without the vehicle.

## Source layout

Start in [`src/pneumos.rs`](src/pneumos.rs), the `Pneumos<V>` runtime container.
The components live in [`src/pneumos/`](src/pneumos/); each named module file
describes its physical responsibility and declares its own submodules.
[`variants.rs`](src/pneumos/variants.rs) selects component combinations at
initialisation, rather than owning the tyre evaluation.

The file and method Rustdoc describe the implementation, and inline comments
explain physical quantities with their units. The canonical Rust path is
`pneumos::pneumos`; existing callers may continue using the compatibility
alias `pneumos::tyre`. Each submodel receives the same typed bus.

## Coding standard

Use the repository [engineering conventions](docs/tyre_code_conventions.md)
and [agent instructions](AGENTS.md). VS Code formats Rust on save, while CI
checks formatting, file/method documentation and selected Clippy rules.
Run `cargo +1.100.1 fmt --check` and `python3 tools/check_pneumos_docs.py`.
Tiber's initialisation lives in [configuration.rs](src/pneumos/tiber/configuration.rs),
corner setup resolution in [corner_setup.rs](src/pneumos/corner_setup.rs),
and Orma's local normal laws and solver in
[orma/tensioned_ring/](src/pneumos/orma/tensioned_ring/).

## Model and implementation

**[Read the complete technical README](README_Tyre.md)**: architecture, natural
shape and laminate mechanics, Altus, Orma, Tiber's Fourier shell and belt
mechanics, normal-load flattening, Materia, Stria, Limen, Thermos, equilibrium,
automatic differentiation, variants, parametrisation and verification.

The technical reference is an unmodified copy of the source documentation, so
its references to the full vehicle integration describe the original project.
ABT intentionally excludes the full vehicle implementation. The tyre-specific
source links, standalone tests and examples are available locally.

See also [TreadSim equation mapping](TREADSIM_MAPPING.md),
[model variants](docs/tyre_modularity.md) and
[implementation conventions](docs/tyre_code_conventions.md).

## Build and test offline

Install a current stable Rust toolchain and a platform linker. From this
directory:

```sh
cargo build --release --locked --offline
cargo test --release --locked --offline
```

Fabrica, its bus derive macro, Prodeo Diff and the required registry crates are
included under `dependencies/` and `vendor/`. No access to the original private
repositories is required for the default tyre build.

## Setups

- `setup_01.json`: the current checked-in tyre and world parameters, retaining
  all per-corner and shared tyre settings unchanged. This is the baseline
  vehicle tyre setup, **not** the full-spin diagnostic.
- `setup_shell_flattening.json`: the same latest nominal grip and construction,
  with both normal-load shell-flattening directions enabled, zero spin-slip
  reductions, 16 shoulder-refined ribs, 16 uniform longitudinal intervals,
  pressure smoothing 1, transition fraction 0.20 and 0.3 mm shoulder rounding.
  This is the standalone equivalent of the `candidate_smooth100_shoulder`
  recipe.
- `examples/shell_flattening_smoothness_setup.json`: the source historical
  smoothness configuration (including its historical nominal mu).
- `examples/crown_tyre_setup.json`: supplied crown inputs for Arcus and Corona.
- `examples/natural_tyre_setup.json`: construction example for Forma.
- `examples/persson_coupled_setup.json`: temperature-coupled grip example.

## Examples

Generate full-spin stiffness curves, pressure panels and pure normal-load
flattening plots using the latest study code:

```sh
cargo run --release --locked --offline --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 100 0.001 100 0 1000 12000 all > stiffness.csv

cargo run --release --locked --offline --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 3000 0.001 100 3 2000 8000 all panels > pressure.csv

python examples/plot_tyre_flattening.py --case candidate_smooth100_shoulder \
  --pressure-psi 25 --speed-kph 100 --loads-kn 2 5 8 --cambers-deg 0 3
```

For the broader tyre validation report and interactive PneumoVis:

```sh
python examples/tyre_validation_report.py --setup setup_01.json --speed-kph 100
python tools/pneumovis.py
```

The Python visualisation tools require their respective Python dependencies
(e.g. Matplotlib, NumPy, Pandas or Plotly). Rust model evaluation and Rust tests
do not require Python.

## Standalone interface

The library is called `pneumos`. Its tyre module, along with its typed bus
and scalar-generic evaluation, is retained. The external application provides
hub kinematics, road contact height/velocity, normal loading inputs,
temperatures, spin, and the integrated state values through the bus. No full
vehicle suspension, chassis, aerodynamics or driveline solver is included.
See [src/lib.rs](src/lib.rs), [src/bus.rs](src/bus.rs) and
[src/pneumos.rs](src/pneumos.rs).
