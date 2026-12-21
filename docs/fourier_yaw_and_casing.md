# Fourier yaw, speed sweep and casing support

## Three structural states

The even Fourier solution for lateral force is combined with the odd
solution for a yaw couple at the centre of the patch. For a unit-force
Green function G and k_n = n/R,

```text
y(x) = Fy*G(x) - Mz_yaw*G'(x)
K_y = 1/G(0)
K_yaw = 1/(-G''(0)) = 1/sum(c_n*k_n²)
Fx = K_x*dx
Fy = K_y*dy
Mz_yaw = K_yaw*dtheta
```

The force shape is offset by its centre displacement. The odd yaw
shape has zero centre displacement and its centre slope is exactly
dtheta. The brush uses both shape gradients. Ply steer adds its own
constant slope. The external aligning moment still includes the
longitudinal-force arm. The three existing relaxation laws continue
to use brush force and moment targets. The bus quantity k_torsional
is now an output of the ring calculation. Its former two setup keys
have been removed. The yaw mode uses 64 harmonics because its centre
slope weights high harmonics by k_n². The force response uses 24.
The point couple approximation can be replaced by the measured or
computed distribution of shear traction in a future belt model.

## What to parametrise

| Group | Inputs and remaining calibration |
| --- | --- |
| Belt | Unloaded radius, belt width and thickness, effective in-plane modulus and density. Crown drop coefficients specify the unloaded shape. Replace effective belt modulus with laminate rigidities if belt lay-up data become available. |
| Lateral support | k_lateral and its optional pressure slope still infer the lateral foundation. Inflation and centrifugal tension are computed from pressure, geometry, density and wheel speed. Yaw uses the same support and belt rigidity. |
| Longitudinal structure | k_longitudinal, its optional pressure slope, and the axial-rigidity and strain factors. These remain calibration inputs. |
| Normal casing option | Bead seat radius and full bead spacing, free sidewall length, thickness per ply, balanced bias angle to the hoop, and effective ply moduli E1, E2, G12 and ν12. These specify a fixed-length circular meridian and a laminate tangent. |
| Brush and transient response | Tread thickness and material properties, the friction law, relaxation lengths and integration settings. The existing loaded-radius model supplies Fz. |

For the normal casing option set use_tensioned_ring_patch and
ring_patch_casing_section to 1 for the corner. Supply
casing_bead_radius, casing_bead_width and casing_free_length in metres.
The material keys are casing_ply_angle_deg, casing_ply_thickness,
casing_ply_e1, casing_ply_e2, casing_ply_g12 and casing_ply_nu12.
The examples use illustrative geometry and material values. Invalid or
unstable sections are rejected at initialisation. With the casing option
disabled, ring_patch_foundation remains the prescribed normal support.

The pressure component of radial support is -p V''/(2π R b), with b
the belt width and V from a meridian integral including the crown.
The derivative perturbs the radial position of the crown at fixed
sidewall length. This follows Koutný's pressure-work construction for
a support tangent. The circular free meridian and fixed endpoints
approximate his movable-tangency equilibrium section.

In local hoop-s coordinates, a ±α cord sees
ε_f = cos²α ε_hoop + sin²α ε_s ± sinα cosα γ_hoop,s.
Transforming the lamina stiffness and integrating through the two
plies gives A66 and D_ss. A fixed-guided wall estimate adds
24 D_ss/(b ℓ³) to radial support for the two sidewalls, where ℓ is
the free sidewall length. The sidewalls' circumferential support
is estimated as 2 A66/(b ℓ). The latter appears as k_v/n² in the
§5.2 radial modal reference, through circumferential inextensibility.
The Rust tension-only contact option uses the radial pressure and
flexural terms. It does not yet include that circumferential mode.
Finite cord extension, movable tangency and transverse rib coupling
remain open. These differences matter for the contact dimensions.

## Verification

At 25 psi and 8 kN on the existing Rust hexic patch, central ±0.5°
cornering stiffness is 1,485 N/deg at 100 km/h and 1,672 N/deg at
200 km/h. With belt density set to zero to disable centrifugal
tension the corresponding values are 1,417 and 1,405 N/deg. This
control retains the brush's speed dependence. The new yaw
compliance lowers the absolute force relative to the old yaw spring.

```sh
cargo run --release --example tyre_cornering_stiffness -- setup_01.json yaw100.svg --speed-kph 100
cargo run --release --example tyre_cornering_stiffness -- setup_01.json yaw200.svg --speed-kph 200
cargo run --release --example tyre_contact_ring -- --illustrative-casing > casing.csv
cargo test --release --all-targets --no-fail-fast
cargo test --release --doc
```

Two independent SciPy checks use the illustrative front-left casing at
25 psi and 30 m/s. The first solves §5.2’s free-arc equation for v
with road tangency and perimeter closure. At 20 mm of equatorial
depression it gives a 79 mm chord, versus 46 mm for the tension-only
strip equations with the same support. The second solves a
load-controlled collocation problem for parallel rings with the full
§5.2 radial operator and no transverse coupling. It checks force
balance and nonpenetration at its stations. Its discrete contours
are illustrative, and its mean radial mode is omitted by first-order
inextensibility. It does not substitute for the exact free-boundary
condition or the production Rust contact geometry.

```sh
python examples/koutny_radial_reference.py --tension 25304.57 --radial 283165.23 --circumferential 3799091.54 > upright.csv
python examples/koutny_multirib_reference.py --tension 66590.97 --radial 745171.67 --shear 9997609.31 > multirib.csv
```

The full release suite and doc-test command passed. The 8 kN, 1°
regression now checks the new force range and both force and yaw
equilibrium against the brush. The former force range used the
superseded yaw spring.
