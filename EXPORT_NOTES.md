# Export scope and provenance

- Source: `111-simulations/toy-vehicle`, branch `pneumos-readability`,
  commit `8509efe829255a6ea6bd64d8dcf9b048ed0e3c17`. The export is a snapshot,
  not an automatic cross-repository synchronisation.
- The 67 source blobs at `src/pneumos.rs` and under `src/pneumos/` and the two empirical tyre modules
  (`src/principia.rs`, `src/lentus.rs`) match the source commit exactly.
  The technical `README_Tyre.md` and updated tyre documentation are also byte-identical. The new style configuration and documentation checker are shared.
  The historical `tyre` module is a compatibility alias for the new `pneumos`
  container, with no `mod.rs` files in the exported Pneumos tree.
- `TyreData` and its contact cache declarations in the standalone bus are
  identical to the source. The remaining bus contains minimal external
  chassis/environment boundary fields, not the full vehicle bus. The two
  public contact-frame helper functions retain the previous standalone
  visibility adaptation; their equations are unmodified.
- The existing standalone crate is named `pneumos`. Its Cargo manifest,
  local dependency paths, vendored registry checksums, and minimal integration
  code are retained. All 30 original library/manifest blobs under the source
  `validation/dependencies/` match the corresponding export
  `dependencies/` blobs.
- Copied tyre-only Rust examples and tests replace the source crate import
  `toy_vehicle` with `pneumos`. The mixed vehicle/tyre integration tests in
  `tests/tyre.rs`, `tests/tyre_loaded_radius.rs` and `tests/tyre_variants.rs`
  retain only their standalone tyre cases; the loaded-radius benchmark omits
  its full-vehicle timings. The full vehicle model and vehicle-only tests,
  examples, source vehicle workflows and source Git history are excluded.
  A standalone workflow checks formatting, documentation, Clippy and offline tests.
- JSON setup files preserve the source `tyres` and `world` nodes exactly
  in value, omitting full-vehicle configuration sections. The separate
  `setup_shell_flattening.json` is a diagnostic derived from the latest
  baseline with both flattening channels, full spin slip and the current
  smoothing/16-by-16 settings; it is not a change to the checked-in tyre
  parameters. The source historical example setup is retained separately.
- The technical README and tyre documents describe the original full
  implementation and may refer to its vehicle-specific code or studies
  that are deliberately outside this standalone package.
- Dependency provenance: Fabrica and Prodeo Diff are the same local
  library sources as the source revision. Original license declarations,
  vendored registry licenses and Cargo checksums are retained.
