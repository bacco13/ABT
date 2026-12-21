# Configuration

A setup is a flat map of dotted names, read once and asked for by each model
as it parametrises:

```rust
let mass = setup.get("chassis.m", 800.0);
let bias = setup.get_bounded("brakes.r_bias", 0.5, 0.0, 1.0)?;    // refuses
let drag = setup.get_clamped("aero.c_d", 1.0, Some(0.0), None);   // pulls in
```

## Kinds

Values are kept by kind — scalars, integers, booleans, vectors, matrices,
strings, string lists — so a setup that gives a vector where a number is
wanted is a mistake rather than a silent zero. A whole number reads either as
an integer or as a scalar, since a setup writes `4` and a model may want
either.

## Bounds

| | |
|---|---|
| `get_clamped` | holds the value inside the bounds, warns that it did |
| `get_bounded` | refuses, and says which bound and by how much |

The first is for a setup slightly out of range that should still run; the
second for one that must not.

## What was used

Every key asked for is recorded with what it resolved to, marked `(default)`
or `(clamped)`. A model's `parametrise` walks every parameter it has, so
`searched_parameters()` is the configuration the run actually used — which
the setup file is not, since it does not contain the defaults.

## Logging

Warnings go to a `Logger` whose callback a host sets. With none set, printing
costs a branch, so a model may warn freely in a real-time loop.
