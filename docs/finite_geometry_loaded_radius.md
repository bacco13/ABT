# Loaded radius with finite shell geometry

## Why the two earlier stiffness values disagree

The air-work audit used the same inflated construction as its starting point, then prescribed the shape of the loaded equator and translated a fixed crown in each sector. Its only load work was the gas volume change. At 25 psi, for the front at 4, 6 and 8 kN, the tangent was 201, 182 and 175 kN/m.

The subsequent Rust shell had bonded shoulders, circumferential shell continuity and unilateral road contact. It used the constant tangent \(H\) of the inflated construction for both casing and belt. The front at 25 psi gave roughly 410, 480 and 530 kN/m at the same loads. The change was made in the physical reference. Fitting that reference at initialisation changed the force by about 15 N in the validation sweep.

A stiffness is the curvature of the equilibrated total potential. The two earlier references varied different shapes using different energy terms. Their stiffness difference cannot be read as the standalone stiffness of the carcass.

## Finite geometry correction

The new reference uses the existing inflated meridian, laminate matrices, fixed beads, and Fourier shell tangent. An upright static result has two mirror planes. Each mode is scaled by a Cholesky factor of its inflated tangent for numerical conditioning. All coordinates remain coupled in the equilibrium solve.

The loaded shell surface is written in local radial, lateral and azimuthal components \((r,y,v)\). Its hoop tangent has components \((\partial_\phi r-v,\partial_\phi y,r+\partial_\phi v)\). At each quadrature point, divide that vector by the mould radius and divide the meridional segment vector by its mould length to obtain \(\mathbf a\) and \(\mathbf b\). The engineering membrane measures used here are

$$
\epsilon_\phi=\lVert\mathbf a\rVert-1,\quad
\epsilon_s=\lVert\mathbf b\rVert-1,\quad
\gamma_{\phi s}=\frac{\mathbf a\cdot\mathbf b}{\lVert\mathbf a\rVert\lVert\mathbf b\rVert}.
$$

The finite geometry reference adds the higher-order part of the exact membrane energy to the original inflated tangent. With \(\mathcal T_2\) denoting the Taylor polynomial through second order about the inflated state,

$$
\Pi(q)=\frac12q^\mathsf{T}Hq
       +U_m(q)-\mathcal T_2U_m(q)
       -p_g\left[V(q)-\mathcal T_2V(q)\right].
$$

This replacement keeps the original small-displacement equilibrium and tangent, including pressure and material prestress. It avoids counting the quadratic contributions twice. The pressure correction is cubic in the displacement for this parametrised surface. The membrane energy uses the same transformed laminate extensional and shear coefficients as the previous model. Bending remains quadratic about inflation. The air is held at the selected gauge pressure. The reference has no tread spring.

Contact is unilateral at crown and sidewall nodes. Crown nodes carry the existing radial tread offset of 3 mm. The meridian is piecewise linear between those nodes. The sidewall surface outside the belt uses the structural meridian. The solver minimises \(\Pi-F_z\delta\) with the contact inequalities and \(\delta=R_0-h\). Reactions are recovered from the augmented Lagrangian and checked against the prescribed load. The loaded radius \(h\) is the actual ground-to-hub distance. The section plots show the deformed structural surface relative to the hub.

This solver is a finite-geometry extension of the existing shell reference. In particular, it retains the quadratic bending law and does not model wrinkling or tread compression. It changes the shell geometry used for the vertical audit. The Rust loaded-radius strategy below uses this finite reference to generate its normal load law at initialisation.

## Reproduction

Use the existing meridian exporter with the four-corner setup. For example, at 25 psi for the front:

~~~sh
cargo run --release --example tyre_contact_meridian -- 25 setup_01.json --corner fl > meridian_front_25.csv
OPENBLAS_NUM_THREADS=1 python examples/tyre_finite_geometry_radius.py meridian_front_25.csv --profiles front_25_profiles.csv > front_25.csv
python examples/plot_tyre_finite_geometry_radius.py --sweeps front_20.csv front_25.csv front_30.csv \
    --profiles front_25_profiles.csv --air-work air_work_sweep.csv --output figures
~~~

The shell script needs NumPy, SciPy and JAX with 64-bit arithmetic enabled by the script. The plots need Pandas and Matplotlib. The default grid retains 32 Fourier modes and 41 angular stations over the half-contact interval. The independent front 25 psi check uses 48 modes, 51 stations and a mesh with 16 elements per half belt and per sidewall.

## Results

At 25 psi, the front tyre returns the following approximate local stiffnesses from centred 2 kN load intervals. The air-only column is its earlier energy derivative.

| Load [kN] | Air only [kN/m] | Bonded linear shell [kN/m] | Finite geometry [kN/m] | Finite-geometry radius [mm] |
|---:|---:|---:|---:|---:|
| 4 | 201 | 408 | 283 | 334.36 |
| 6 | 182 | 477 | 326 | 327.60 |
| 8 | 175 | 534 | 332 | 321.71 |

The fine grid changed these three radii by 0.09, 0.15 and 0.07 mm. At 6 kN and 25 psi, the finite equilibrium reduces cavity volume by about 0.222 L. The linear shell displacement evaluated as an actual surface increases it by about 0.022 L. The old prescribed arc loses about 0.498 L at that load. These are distinct loaded geometries. The finite membrane correction allows the casing and crown to move through finite rotations while holding the same construction. The direct cubic pressure correction at 8 kN and 25 psi has a magnitude of only 0.075 J. Pressure still matters through the inflated tangent and through the different equilibrium volume loss.

The contact audit first used the previous strip-averaged constraints. That let individual shoulder nodes extend into the road at low pressure and high load. Contact now includes the belt and casing nodes. A dense angular check on the front 20 psi case at 9 kN gives less than 4 micrometres of overlap and about 114 N of sidewall reaction. Keeping only the belt in contact at that condition overestimated the hub drop by about 1.5 mm.

The same corrected reference also ran on the rear at 25 psi and on the front at 200 km/h and 25 psi. At 6 kN the rear stationary radius is 329.45 mm and the front rotating radius is 328.28 mm. The stationary front at the same load is 327.60 mm.


## Rust vehicle option

For a setup-configured vehicle, select `tyres.model = "natural_shape"` and set `tyres.<corner>.loaded_radius_model` for each wheel. The default is `spring`. Use `shell` for the finite-shell fit, `shell_linear` for the linear comparison fit or `shell_direct` for the linear contact diagnostic. Shell modes require a solved construction. The legacy complex tyre also accepts them with `construction.enabled`. The supplied-crown tyre families use `spring`.

The loaded-radius law is a type on the tyre variant, alongside the contact and structure types. Plain `Tyre<NaturalShape>` uses the setup selector. To fix the law in Rust, use `Tyre<NaturalShape<ShellRadius>>` or `Tyre<NaturalShape<SpringRadius>>`. For example, use this with the existing typed vehicle constructor:

```rust,ignore
use toy_vehicle::{AxleTyres, Vehicle};
use toy_vehicle::tyre::{NaturalShape, ShellRadius, SpringRadius, Tyre};

type MixedRadius = AxleTyres<Tyre<NaturalShape<ShellRadius>>, Tyre<NaturalShape<SpringRadius>>>;
let vehicle = Vehicle::<M, MixedRadius>::typed(setup);
```

Here `M` is the chosen scalar or autodiff model type. A fixed Rust type supplies the default for its corners and rejects a conflicting `loaded_radius_model` key. The damping and the bus definition of road-to-hub height are shared.

The Rust solver follows the same load-controlled augmented-Lagrangian formulation. Its local membrane and pressure gradients are analytic. It uses 24 Fourier modes, 65 angular energy quadrature points over the half ring, and 33 angular stations in the half patch. Crown and sidewall contact constraints remain unilateral. At each pressure/speed point the nonlinear solver returns the compression that equilibrates each of eleven known loads between 0.5 and 9 kN. The fit uses those pairs to produce the forward force law. Force is zero at lift-off and the fit uses a linear tangent continuation above its last computed compression.

Initialisation uses three gauge pressures from 75% to 125% of nominal and spin points at 0 and 260 rad/s. Each point solves its own inflated and rotating equilibrium, upright and with zero lateral force. Radius and force interpolate quadratically in gauge pressure and linearly in squared angular speed. The two spin samples determine this quadratic-in-speed response. Identical constructions and reference pressures reuse a bounded cache of coefficient sets in the process.

At runtime the shell branch evaluates the upright fit at the equivalent height \(h_\uparrow=h/\cos(IA)\), where \(h\) is the actual road-to-hub height and \(IA\) is wheel camber in radians. Equivalently, at fixed normal load, \(h=h_\uparrow\cos(IA)\). The stored road-to-hub height and the road-normal damper keep their existing definitions. Autodiff carries through height, gauge pressure, spin and the geometric camber projection. Lateral force does not enter the vertical law.

The independent reference can vary camber and road-plane traction using `--camber` and `--fy`. The latter distributes a given lateral resultant in proportion to the updated normal reactions, converging the traction profile through successive static dead-load solves. The optional fixed-shear probe retains the normal-only profile throughout. It measures static hub-height sensitivity at fixed normal load.

### Validation at 25 psi

The native equilibrium at 4, 6 and 8 kN agreed with the independent finite-geometry reference within 0.16 mm in hub height. The Rust fit gives approximately 292, 325 and 328 kN/m at those loads. Its loaded radii are 334.17, 327.72 and 321.63 mm. The fit tests also check derivatives in compression, gauge pressure and angular speed against finite differences.

At 150 and 300 km/h, with wheel speed obtained using the unloaded upright radius, fresh rotating-shell solves at 4, 6 and 8 kN agreed with the two-spin fit within 0.074 mm front and 0.035 mm rear. The runtime inclination angle is applied after this upright fit, and the projected force law's camber derivative is checked against central finite differences.

At 6 kN on the front tyre, the independent finite shell gave these static sensitivities, with pressure-following traction:

| Camber | \(F_y\) [kN] | Hub height [mm] | Change from zero shear at the same camber [mm] |
| ---: | ---: | ---: | ---: |
| 0° | −5 | 327.384 | −0.215 |
| 0° | 0 | 327.599 | 0 |
| 0° | +5 | 327.384 | −0.215 |
| +3° | −5 | 328.564 | +0.753 |
| +3° | 0 | 327.810 | 0 |
| +3° | +5 | 326.645 | −1.166 |

Camber alone raised the hub by 0.211 mm. At zero camber, holding the original shear distribution fixed instead gave a change of about +0.02 mm at either 5 kN lateral load. The small upright effect depends on the assumed traction distribution. The combined case reaches about 1.2 mm under these conditions. These are static shell sensitivities, without a brush model or measured deformation data.
