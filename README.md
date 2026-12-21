# Pneumos — standalone tyre model

A Rust tyre model extracted from the `shellTangDef` branch (source revision
`d9f80d707dd849cc6b687e7cac6abdb257bd1bc8`).

The package contains the tyre variants, physical submodels, scalar-generic
automatic differentiation, typed data bus, equations, setup files, tyre-only
examples and tests. It does not contain a vehicle dynamics model, drivetrain,
suspension, aerodynamics, track generator or Git history.

## Build without network access

Install a current stable Rust toolchain and the platform's Rust linker.
From the directory containing this README:

```sh
cargo build --release --locked --offline
cargo test --release --locked --offline
```

All dependencies needed to build the default tyre model and its Rust tests are
included: Fabrica and its bus derive macro, Prodeo Diff, and the four registry
crates in `vendor/`. Cargo uses `.cargo/config.toml` to resolve the registry
crates from the local package. No access to the original repositories is
required. Optional Prodeo Diff external algebra integrations are not enabled
by Pneumos and are outside the offline build configuration.

## Shell flattening

`setup_01.json` retains the original branch's tyre parameter values.
`setup_shell_flattening.json` contains the selected full-spin configuration:
`shell_flattening_x = 1`, `shell_flattening_y = 1`,
`eps_gamma_x = 0`, `eps_gamma_y = 0` for each corner.
The two flattening terms transport the normal-load shell displacement into
the brush. Unloaded radius and the original force laws remain unchanged.

To run the free-rolling shell-flattening audit with full spin slip:

```sh
cargo run --release --locked --offline --example tyre_shell_flattening -- --full-spin
```

The example prints panel CSV data and force diagnostics to stderr; direct
stdout into a CSV file if desired. Without `--full-spin` it retains the
original reference reduction factors. See `docs/shell_flattening.md` for
the theory, signs and units. The front tyre's high-load camber-stiffness
sensitivity remains an open investigation; this export does not change
the contact projection or numerical regularisation.

## Interfaces

The tyre code and its docstrings are retained under `src/tyre/`.
The bus is retained with the same tyre data fields and corner names, plus
the minimal chassis/environment boundary fields. The former vehicle crate
import `toy_vehicle` is now `pneumos`. The full-vehicle models, tests and
examples have been excluded. The contact-frame utilities remain available
to integrate a tyre into an external system.

See `README_Tyre.md`, `docs/tyre_modularity.md` and
`docs/tyre_code_conventions.md`. Historical documentation may refer to
the original vehicle integration and its examples.

## Dependency provenance

The two original library dependencies use their `v0.1.0` tags:
Fabrica (including bus-derive), source tree b5d98d3bca6d46da80450aa98f6a65178e8a676a;
Prodeo Diff, source tree aac8d8391eae3e3c681934ddc43b4482de447e65.
Only their required library/component targets are included and their manifests
are adjusted to use local paths. Their original license declarations are
preserved. The registry dependencies retain their upstream license notices
and Cargo checksums. Python plotting utilities are optional; if used they
may require a separately installed Python plotting environment.
