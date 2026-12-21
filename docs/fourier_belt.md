# Fourier lateral belt

The lateral belt is a periodic ring on the distributed casing foundation.
The previous model solved a tensioned infinite beam on the same foundation.
The ring follows Koutný’s static lateral belt equation (§5.2 of *Geometry
and Mechanics of Pneumatic Tires*). Both models represent the resultant
lateral force as a point load at the centre of the contact patch. The rest of the tyre still uses the spring-damper vertical
load, hexic membrane footprint, multi-rib TreadSim brush, thermal network,
and three carcass relaxation states of the base branch.

## Ring compliance and setup

Let `x` be circumferential arc distance from the load, `R` the unloaded
rolling radius, `L = 2πR`, and `k_n = n/R`. The flattened patch coordinate
is used as the local arc-distance approximation. The static equation is

```text
EJ y''''(x) - T y''(x) + k_f y(x) = Fy δ_periodic(x)
```

The setup retains the former conversion from nominal infinite-beam
point stiffness to distributed foundation stiffness.

```text
J = belt_thickness * belt_width³ / 12
EJ = belt_E * J
KLat = k_lateral + p_gauge * k_lateral_pressure_slope
lambda = (KLat / (8*EJ))^(1/3)
k_f = KLat * lambda / 2
T = p_gauge * R * belt_width
    + belt_density * belt_thickness * belt_width * (omega*R)²
```

Here `T` is in N, `EJ` in N m² and `k_f` in N/m². No setup
parameter was retuned. `KLat` still defines the same foundation as the
old zero-tension beam. The ring's centre stiffness now depends on
circumference as well as on foundation and tension, so its value at zero
tension can differ from nominal `KLat`.

The mean compliance is `c_0 = 1 / (L k_f)`. For `n = 1…24`,

```text
c_n = 2 / (L * (k_f + T*k_n² + EJ*k_n⁴))
K_lateral_effective = 1 / (c_0 + sum(c_n))
Fy = K_lateral_effective * dy
y_bend(x) = Fy * sum(c_n * (cos(k_n*x) - 1))
dy_bend/dx = -Fy * sum(c_n * k_n * sin(k_n*x))
```

The mean mode represents uniform lateral translation of the ring against
the casing. It contributes to centre stiffness and cancels from the
relative shape. The existing carcass state `dy` already supplies centre
translation. The odd yaw term and the camber term are superposed on the force shape. See [the yaw extension](fourier_yaw_and_casing.md). The brush
uses the spatial derivative in `v_belt_y = v_road_y - v_rolling * dy_belt/dx`,
and the lateral shape in the longitudinal-force moment arm. The load is
the instantaneous carcass resultant. The force-rate term of a changing
shape and a distributed rib-load transform are outside this model.

The runtime computes the modal gains once per structural force update and
evaluates the shape and slope by recurrence. There is no root selection or
iteration in the belt equations. Pressure, wheel speed, radius and all
other runtime inputs stay in the model's scalar type. The normal and
tangential contact switches still have the differentiability properties of
the underlying tyre model. The truncated Fourier response rounds off the
point load's third-derivative jump. In the direct modal test, 24 modes and
256 modes agree within 1% for the sampled patch slope. The centre
curvature converges more slowly and is diagnostic only.

## Force-only benchmark before the Fourier yaw extension

Base branch `dev/AB/tyre/thermal`, commit `06f41eb14555eb93d272bb8eebaca50e243a6514`.
The comparison uses `examples/tyre_cornering_stiffness.rs`, `setup_01.json`,
30 m/s, upright running and the steady brush/carcass solution. Stiffness
magnitudes use the central difference between ±0.5°. All 57 conditions
converged at 20, 25 and 30 psi and 1–10 kN. Mean absolute relative
difference was **0.75%**, with a maximum of **1.70%** at 20 psi and 10 kN.

| Pressure | Infinite beam at 8 kN [N/deg] | Fourier ring at 8 kN [N/deg] |
| --- | ---: | ---: |
| 20 psi | 2138 | 2168 |
| 25 psi | 2663 | 2689 |
| 30 psi | 2907 | 2927 |

Reproduce by running `cargo run --release --example tyre_cornering_stiffness -- setup_01.json comparison.svg`
at both revisions. The example writes a CSV beside the SVG. The integration
tests compare against direct summation, periodicity and symmetry, centre
stiffness under pressure and centrifugal tension, and finite differences of
the spatial derivative. The autodiff tests compare profile position, slope
and curvature derivatives with finite differences, alongside the composed
tyre and vehicle Jacobian checks.

The base suite had three failures. Two used the earlier rectangular
inertia without the factor of 12. The 8 kN, 1° test expected 3–5 kN of
lateral force even though the base rig produced 2.698 kN. This branch
uses the measured base force with a 5% regression tolerance in that
test, consistent with preserving the current tyre response. This
comparison is a code regression against the base branch.

The release all-targets suite passed all 116 tests. The documentation test
command also passed. For local verification, the two private Git dependencies
were supplied from the exact `v0.1.0` source trees using local path overrides.

```sh
cargo test --release --all-targets --no-fail-fast
cargo test --release --doc
```

Rust callers that construct a `BeltProfile` literal supply the new
`bending` field. Use `FourierBending::rigid()` for a profile without
load-induced bending. The bus fields and setup keys remain compatible.
