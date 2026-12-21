# Export scope and changes

- Source snapshot: shellTangDef, d9f80d707dd849cc6b687e7cac6abdb257bd1bc8.
- All files under src/tyre are byte-identical to that snapshot.
- The standalone library retains the bus, TyreData and all variants. The only
  chassis fields are externally provided hub/body boundary inputs.
- Cargo resolves Fabrica and Prodeo Diff from the included local source and
  uses the Cargo-generated vendored registry directory. No private repository
  or external Git is needed for the default build.
- The vehicle model, road generator, vehicle-coupled tests and examples, and
  original Git history have not been included.
- The original tyre setup values remain in setup_01.json; unnecessary full
  vehicle configuration sections were dropped. The separate
  setup_shell_flattening.json enables option 3 (both flattening directions,
  no spin-slip reduction).
- The shell-flattening example accepts --full-spin for the unreduced-spin
  study. The equations in the tyre module have not been modified.
