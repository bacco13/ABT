# Pneumos tyre family

Pneumos is the family name. The named variants describe the inputs and
physical model used at a wheel. The unqualified `pneumos` selector is the
configurable brush entry point used by existing vehicle setups.

| Tyre | `tyres.model` | Previous selector | Main inputs and model |
| --- | --- | --- | --- |
| **Pneumos Forma** | `forma` | `natural_shape` | Mould geometry, beads, laminates and inflation. Solves the inflated section at parametrisation and derives casing support. Uses Orma Shell and Tiber Fourier. |
| **Pneumos Arcus** | `arcus` | `nakajima_ring` | Supplied inflated crown, belt laminate or direct beam rigidities, and lateral support. Uses Orma Crown and the [Tiber Ring](nakajima_ring.md), including the row-dependent longitudinal motion due to belt rotation. |
| **Pneumos Corona** | `corona` | `crown_lumped` | Supplied inflated crown and lumped longitudinal, lateral and torsional stiffnesses. Uses Orma Crown and Tiber Lumped. |
| **Pneumos Principia** | `principia` | `simple` | Simple empirical combined-slip reference. |
| **Pneumos Lentus** | `lentus` | `low_speed` | Standalone empirical Pacejka reference with an aligning-moment law. |
| **Pneumos** | `pneumos` | `complex` | Configurable brush entry point. Reads the historical `construction.enabled` switch at parametrisation. |

## Choosing the level of detail

| Available inputs or required outputs | Start with |
| --- | --- |
| Measured force curves and a calibrated aligning moment | **Lentus** for the empirical Pacejka law. Use **Principia** when the simpler empirical combined-slip reference is suitable. |
| Local slip, camber, pressure or tread temperature matters, and only lumped carcass rigidities are available | **Corona** for the three-state compliant brush and a prescribed crown. Its footprint uses a membrane law with an optional normal foundation. |
| Circumferential belt deformation matters, and ring rigidities or belt ply data are available | **Arcus** for the same crown, brush and state layout, with a periodic flexural ring and an effective lateral foundation. |
| The study varies geometry, casing or laminate construction | **Forma** for an inflated section and construction-derived belt and casing response. Select the contact and vertical laws appropriate to the study. |

Corona and Arcus cover two intermediate levels between empirical forces and
the construction solve. They share the brush and thermal physics with Forma,
so a switch to Corona or Arcus can isolate the structure and footprint without
recalibrating a different friction law. They still require suitable inputs for
the new structure, and changing the footprint can change the forces at the
same operating point. The compatibility selector `pneumos` resolves its
geometry at initialisation and does not represent an additional level.

The [prescribed-crown example](../examples/crown_tyre_setup.json) gives
working Arcus and Corona inputs for both axles, with a common crown and
compound. The coefficients illustrate the input convention and are not a
fit to the Forma calibration or measured tyre data. Try both structures
in [PneumoVis](../tools/pneumovis.md) with:

```sh
python3 tools/pneumovis.py --model arcus
python3 tools/pneumovis.py --model corona
```

The example selects Arcus for the vehicle. Run a vehicle smoke test with
`cargo run --release --example lap -- --setup examples/crown_tyre_setup.json`,
or change its `tyres.model` to `corona`. For the supplied empirical
coefficients, use `setup_dil.json` and set `tyres.model` to `lentus` or
`principia`. PneumoVis operates on the brush variants. Vehicle integration
and steering examples also support the empirical variants.

Forma also has intermediate configurations within its construction workflow.
Its default vertical law is a spring. Set `loaded_radius_model` to `shell`
to use the construction-derived radius. For the footprint, a plain membrane
can be extended with `use_membrane_casing_patch` for casing support and
`use_projected_shell_pressure` for the projected pressure field. The
[construction pressure reference](contact_pressure_from_construction.md)
describes the other footprint-law combinations. These choices alter the
normal or structural response while keeping the same tyre state layout.

## Components and composition

| Component | Rust interface and implementations | Responsibility |
| --- | --- | --- |
| **Orma** | `OrmaModel`, `OrmaShell`, `OrmaCrown`, `Orma` | Footprint geometry, load and pressure by lateral row, and the contact passage. Crown uses the prescribed profile. Shell uses the construction profile and can apply membrane, shell pressure projection and other normal-law options from the setup. The plain Orma type supports the configurable entry point. |
| **Tiber** | `TiberModel`, `Tiber` (Fourier), `TiberRing`, `TiberLumped` | Converts `dx`, `dy` and `dtheta` to loads and provides the local belt motion to Stria. Ring uses a periodic flexural beam. Lumped uses prescribed stiffnesses and a local parabolic belt shape. |
| **Stria** | `Stria` | Single tread passage with combined adhesion and sliding. Integrates local shear stresses, frictional power and moment. |
| **Thermos** | `Thermos` | Fixed thermal network, conservative contact heat mapping, gas pressure and thermal derivatives. The local flash-temperature calculation runs along the Stria passage. |
| **Altus** | `AltusModel`, `AltusSpring`, `AltusShell`, `AltusConfigured` | Loaded-radius and vertical-load strategy. The shell fit uses the upright pressure-loaded construction. |
| **Materia** | `Materia` | Tread material properties and the friction law supplied to Stria. |
| **Trochus** | `Trochus` | Wheel kinematics, rolling resistance and rotational and unsprung dynamics. |
| **Limen** | `Limen` | Shared low-speed and reverse transition for the brush tyres. |

The brush variants are `Pneumos<V>` specialisations. `V: PneumosVariant`
selects the concrete `Contact`, `Structure` and `Radius` types and defines how
they are initialised. Stria, Thermos, Materia, Trochus and Limen are shared
components. `M: ModelType` independently selects passive or differentiated
arithmetic for the entire vehicle, including the tyre. The two
supplied-crown presets share `PrescribedCrown<S, R = AltusSpring>`.
Their `CrownTiber` implementations initialise `S` from the corner setup,
then Orma Crown and Thermos use the resulting belt width. The common
initialisation is the same for the named presets and custom crown
structures. The existing Forma template still selects the loaded-radius
strategy for construction-derived tyres.

At parametrisation, Forma solves the inflated section and prepares the
coefficients needed by its chosen Orma, Tiber and Altus strategies.
Arcus and Corona read the supplied crown. At evaluation, Trochus and Altus
update wheel kinematics and normal load. Orma prepares the footprint and
pressure passage for the current load, with the applicable structural roll.
Tiber resolves the carcass states and supplies the belt motion over that
passage. Stria integrates the tyre forces and heating, and the common
state equations advance the carcass, wheel and Thermos states. The
vehicle retains the prepared contact between its scheduled tyre stages.

## Selecting a tyre

Use `tyres.model` as the common model and optionally override either axle.
The four corner parameter sections still supply the properties required by
the model running at each corner.

```json
{
  "tyres": {
    "model": "arcus",
    "rear_model": "corona"
  }
}
```

Merge the selectors into a complete setup and call
`Vehicle::<M>::with_setup`. The `front_model` and `rear_model` keys each
fall back to `model`, which defaults to `pneumos`. In Rust,
`Vehicle::<M>::with_tyre_model` selects one model explicitly and
`Vehicle::<M>::with_axle_models` selects two. Both override the JSON
selectors. `PneumosModel::ALL`, `.selector()` and `.display_name()` provide
the catalog for user interfaces and scripts.

The configured adapter dispatches once per operation when both axles use
the same model. A mixed JSON setup uses the same vehicle schedule and
dispatches at each corner stage. Reparametrisation updates coefficients.
Build a new vehicle to change the model or state layout.

Typed axle sets use direct calls and can select different types on each axle.

```rust
use fabrica::Passive;
use toy_vehicle::{AxleTyres, ConfigurationParser, Vehicle};
use toy_vehicle::pneumos::{AltusSpring, Corona, Forma, Pneumos};

type Fast = Passive<f64>;
type MixedVehicle = Vehicle<Fast, AxleTyres<Pneumos<Forma<AltusSpring>>, Pneumos<Corona>>>;

fn build(setup: ConfigurationParser) -> MixedVehicle {
    MixedVehicle::typed(setup)
}
```

For a standalone tyre use `Pneumos::<Forma>::at_corner(Corner::FrontLeft)`
and then `parametrise`. The same stages and `TyreEquilibriumSolver::solve`
work for the three typed brush variants.

`Pneumos<Forma>` reads `tyres.<corner>.loaded_radius_model` at parametrisation.
Use `Pneumos<Forma<AltusShell>>` or `Pneumos<Forma<AltusSpring>>` to choose a
fixed strategy in the type. The two named supplied-crown presets use Altus Spring. A typed
`PrescribedCrown<S, R>` can choose an independent `AltusModel` that
accepts supplied geometry.
See the [loaded-radius strategy](finite_geometry_loaded_radius.md#rust-vehicle-option).

[Limen](low_speed_hybrid.md) blends the brush passage with a friction-limited
transient response using the existing carcass states. In reverse, Stria
starts at the opposite contact edge. Lentus is a separate empirical tyre.
Both empirical choices compute slip with a denominator of at least
6 m/s and use signed slip velocity for force direction.

## Selecting longitudinal stiffness

For construction tyres with the laminate shell, set
`tyres.longitudinal_stiffness_model` (or the per-corner override).

| Selector | Longitudinal force/state mapping |
| --- | --- |
| `annular` (default) | Axisymmetric casing torsion converted to translational stiffness. |
| `fourier_shell` | Ground-parallel, work-conjugate footprint projection of the bead-fixed shell compliance, n=0..24. |

`setup_01.json` selects `fourier_shell`; the selector is independent of
the relaxation strategy. The annular foundation still supplies the
relative belt-strain equation, while the shell stiffness replaces the
single lumped coefficient on the existing bus. The reference-pressure
modal blocks are condensed alongside lateral/yaw blocks; only a
fixed-order contraction with the unrolled chord occurs during evaluation.
Orma publishes `contact_patch_length_unrolled` on the existing bus so
even separate force and dynamics calls share that nominal chord.
No extra state, brush pass or submodel interface is introduced.
[Details](../README_Tyre.md#longitudinal-shell-stiffness-tiber).

## Selecting relaxation

The composed brush variants (Pneumos, Forma, Arcus and Corona) share
Tiber's translational relaxation strategy. The selector is resolved at
parametrisation, independently of the choice of contact patch or structure.

| Selector | Translational rate lengths |
| --- | --- |
| `prescribed` (default) | Fixed per-corner lateral and longitudinal lengths [m]. |
| `stiffness_ratio` | Live full-adhesion brush slope times sticking length fraction, divided by the corresponding structural stiffness [m]. |

For example, enable stiffness-derived relaxation for all four tyres:

```json
{
  "tyres": {
    "relaxation_model": "stiffness_ratio"
  }
}
```

A corner can independently override it with
`tyres.fl.relaxation_model = "prescribed"` (or the equivalent key for
another corner). Setups with no selector retain the prescribed law.
`setup_01.json` opts into stiffness-ratio relaxation. The Rust selector
catalog is `tyre::RelaxationModel::ALL`, with `.selector()` and
`.from_selector()`. Principia and Lentus retain their empirical dynamics.

The prescribed translational lengths are still the standstill fallbacks,
and the torsional length remains prescribed in both modes. The rolling
minimum relaxation length is a speed-independent numerical safeguard [m],
set with `tyres.relaxation_minimum_length` (default 0.10) and optionally
overridden at each corner. It replaces the original minimum-time parameter.
See
[the rate equations](../README_Tyre.md#stiffness-derived-relaxation-tiber)
for details.

### Coupled vehicle validation

Using the existing 840 m dynamic-lap example (branch `dev/AB/DynamicLap`),
the prescribed and stiffness-ratio laws completed the same driver policy
(lateral acceleration budget 14.5 m/s², braking budget 17 m/s², steering
preview 0.26 s), with Forma at all four corners and the supplied
construction setup.

| Law | RK4 step [ms] | Lap time [s] | Peak speed [km/h] | Minimum road clearance [m] | Minimum wheel load [N] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prescribed | 0.50 | 23.440728 | 222.0 | 4.757 | 412 |
| Stiffness ratio, former 1 ms floor | 0.50 | 23.432373 | 221.8 | 4.802 | 421 |
| Stiffness ratio, former 1 ms floor | 0.25 | 23.432373 | 221.8 | 4.802 | 421 |
| Stiffness ratio, 0.10 m floor | 0.50 | 23.435451 | 221.8 | 4.800 | 420 |
| Stiffness ratio, 0.10 m floor | 0.25 | 23.435451 | 221.8 | 4.800 | 420 |

The time-step comparison checks numerical integration, not agreement with
measured tyre transients. In the original 1 ms-floor lap the internal
longitudinal lengths ranged from 0.026 to 0.084 m and lateral lengths
from 0.029 to 2.172 m. With the new distance floor these ranges are
0.100 to 0.114 m and 0.100 to 2.172 m respectively. The annular
longitudinal stiffness made the distance floor dominate the internal
longitudinal rate during those laps. No tuning or change to the yaw law was
made. A shorter combined-slip test in `tests/vehicle_relaxation.rs`
exercises the vehicle schedule and selector without the lap driver.
See the [longitudinal audit](longitudinal_relaxation_audit.md) for the
force step response, construction compliance decomposition and full-lap
results with the new Fourier-shell longitudinal stiffness.

## Global tyre modifiers

Set these dimensionless multipliers once under `tyres.modifiers`. All
corners use the same scales, including vehicles with mixed typed axles.
Each value must be positive and finite. Omitted values default to 1.0.
The neutral entries appear in both supplied vehicle setups.

```json
{
  "tyres": {
    "modifiers": {
      "grip": 1.0,
      "k_tors": 1.0,
      "k_lat": 1.0,
      "k_vert": 1.0,
      "k_bend": 1.0
    }
  }
}
```

| Key | What it multiplies | Where it applies |
| --- | --- | --- |
| `grip` | Available friction at fixed pressure, temperature and slip history. For the brush this scales both nominal friction and the absolute local pressure slope. The empirical models scale both the friction intercept and its load slope. | All variants, including Limen contact for the brush tyres |
| `k_tors` | Effective structural yaw stiffness in N m/rad, including the mapping from `dtheta` to elastic yaw moment and the inverse mapping used by relaxation. | Brush variants |
| `k_lat` | Effective lateral state stiffness in N/m, including the mapping from `dy` to lateral force and the inverse mapping used by relaxation. Read `k_lateral_effective` for this value. | Brush variants |
| `k_vert` | Elastic normal force at a given deflection, so its local elastic tangent scales by the same factor. The normal damper retains its corner coefficient. | All variants, including the shell loaded-radius law |
| `k_bend` | Effective stiffness of the lateral-force-driven belt shape. A value of 2 halves the incremental profile at a fixed lateral force. | Brush variants |

Tiber applies these two modifiers to separate load responses. At a given
footprint, write the spatial belt deflection as

$$
\mathbf{u}_{\mathrm{belt}}(x,y)
=\mathcal{H}_{F}(x,y)\,\frac{F_y}{s_{\mathrm{bend}}}
 +\mathcal{H}_{M}(x,y)\,\frac{M_z^{\mathrm{elastic}}}{s_{\mathrm{tors}}},
\qquad
M_z^{\mathrm{elastic}}=s_{\mathrm{tors}}K_{\theta,0}\,d_\theta .
$$

Here $\mathcal{H}_F$ and $\mathcal{H}_M$ are the baseline spatial
responses, including rotation and width warp where resolved. The
mean casing translation uses its separate lateral state. At fixed
$F_y$, doubling `k_bend` halves its bending field. At fixed applied
$M_z$, doubling `k_tors` halves the yaw field and $d_\theta$. At fixed
$d_\theta$, the yaw orientation is prescribed and the required torque
doubles. The centre-to-edge bending diagnostic
`belt_bending_deflection_lateral` reports the $F_y$ term.

These effective response scales apply to the prepared ring or shell
modes. Corona applies the corresponding gains to its parabolic
curvature law and its yaw spring. The full tyre still solves contact
and brush forces from the resulting deflected shape, so the equilibrium
values of $F_y$ and $M_z$ can influence each other.

For the shell radius, `k_vert` scales the fitted elastic response after
the camber projection. The bus `k_z` is the scaled nominal spring
coefficient. The current shell tangent is the derivative of the shell
force law with respect to compression. Principia and Lentus use empirical
slip laws with no lateral or yaw carcass states or elastic belt profile,
so their applicable modifiers are `grip` and `k_vert`.

The modifiers are read at parametrisation. Calling parametrisation again
starts from the supplied corner parameters and the current global scales.

## Migrating existing setups and Rust callers

Existing selectors for the remaining models, including historical
`lorenzo` and `nakajima_ring`, still resolve to the same presets.
`lamina` and `crown_laminate` have been retired. To migrate those setups,
explicitly select `arcus` and revalidate lateral force and aligning
moment. Arcus includes a row-dependent longitudinal velocity term.
The [historical comparison](arcus_lamina.md) quantifies the change. Per-corner configuration keys, state names and bus paths retain
their established spellings. The `tyre` module, qualified spellings such as
`TyreModel::NaturalShape`, and types such as `Tyre<NaturalShape>` remain
available as aliases. Canonical enum variants can be imported directly
through `PneumosModel`. Code importing an old variant with a use statement
can use its new variant name or the qualified compatibility spelling.

## Parameters specific to supplied crowns

Each corner supplies inflated radius `r`, tread width `belt_width`, and
`tread_profile_c2`, `tread_profile_c4`, `tread_profile_c6` in metres.
The radial drop at lateral position `y` is
`c2*u² + c4*u⁴ + c6*u⁶`, where `u = 2*y/belt_width`.
An optional nonnegative `crown_normal_foundation` in Pa/m adds normal
pressure proportional to local indentation. The model solves contact depth
from the prescribed normal load, then uses row-average pressure in the
brush. Camber and lift-off follow the section geometry.

Arcus takes positive `crown_lateral_foundation` in N/m² and
`k_longitudinal` in N/m. At parametrisation the default `arcus.input =
"laminate"` condenses a balanced belt lay-up. The `"coefficients"` input
reads direct beam rigidities. The two routes resolve to the same
structure and row kinematics before the first evaluation. The
[Arcus specification](nakajima_ring.md) lists the setup inputs and units.

Corona requires positive `k_longitudinal`, `k_lateral` (N/m) and
`k_torsional` (N m/rad). Translational pressure slopes use the existing
setup convention. Local lateral deflection has curvature
`-belt_curvature_per_force * Fy` and slope `dtheta` at the centre, before
adding ply steer and camber. The curvature coefficient defaults to zero
and has units 1/(N m). The compiled passage uses direct polynomial
evaluation for this type. Belt `EA` still controls axial extension through
the existing belt inputs and optional longitudinal foundation.

The shared brush, Persson law and thermal network use the existing setup
keys in all brush variants. The type selection preserves the scalar type
in geometry, pressure, belt motion and all common state derivatives.

## Current boundaries

- `PneumosVariant` chooses compatible contact, belt and vertical models
  together. A new preset needs an initialisation routine that defines the
  geometry and shared inputs to those components. Use `PrescribedCrown<S, R>`
  for a custom crown structure and `Forma<R>` to substitute an Altus strategy
  for an inflated construction.
- The brush variants share the carcass and thermal state layout. The
  empirical variants use fewer states, which the vehicle discovers from
  each selected corner. Current integrations can choose fidelity by axle
  before constructing the model and share the same bus fields and derivative
  convention thereafter.
- Geometry, sources and tools still use the vehicle bus. A standalone
  Rust crate would need a tyre-owned input, state and output boundary plus
  a vehicle adapter. That migration is separate from model selection.
