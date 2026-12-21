# Contact pressure from the inflated construction

## Runtime membrane with casing strain energy

The construction example enables `use_membrane_casing_patch = 1`.
It uses the inflated crown and the usual geometric contact boundary.
Let $h$ be the approach, $g_\gamma(y)$ the cambered crown drop,
and $C=\cos\gamma/R$ the rolling curvature. The trial normal
displacement is

$$
w(x,y) = [h-g_\gamma(y)-Cx^2/2]_+,
\qquad a(y)=\sqrt{2[h-g_\gamma(y)]_+/C}.
$$

The reduced potential uses the air work over that clipped crown and
the incremental **material** strain energy in the sidewall:

$$
\Delta\Pi(h)=\int\left(p_{\mathrm{gauge}}w
                         +\tfrac12 K_{\mathrm{mat}}w^2\right)\,dA,
\qquad
F_z=\frac{d\Delta\Pi}{dh}
  =\int_{A(h)}\left(p_{\mathrm{gauge}}+K_{\mathrm{mat}}w\right)\,dA.
$$

The integral uses the road-normal projection of the cambered crown.
Each chord has the mean closure pressure
$p_{\mathrm{gauge}}+2K_{\mathrm{mat}}[h-g_\gamma(y)]_+/3$.
The existing scalar depth solve enforces the load, so the geometric
area is bounded by $F_z/p_{\mathrm{gauge}}$ when gauge pressure is
positive. The rib pressure projection then distributes the solved
load over the footprint. Its nonnegative rib loads integrate to
$F_z$, and the brush retains its longitudinal pressure parabola.

To compute $K_{\mathrm{mat}}$, the inflated meridian is given a unit
radial displacement over the crown and the sidewall interior is
allowed to relax with the beads fixed. The full tangent, including
gas and prestress, determines the relaxed direction $v$. The
correction is

$$
K_{\mathrm{mat}}=
\frac{v^\mathsf T H_{\mathrm{mat,wall}}v}{2\pi R W}.
$$

$H_{\mathrm{mat,wall}}$ here is the quadratic energy for incremental
hoop strain, meridional strain and meridional bending in the two
sidewalls and their shoulder hinge. The laminate coupling enters in
the hoop–meridional cross term. Crown belt extension, pressure-work
curvature and geometric prestress have no separate contribution to
this matrix. They influence the inflated shape and the relaxation
used to evaluate it. The construction gives $K_{\mathrm{mat}}=0.227$
MPa/m at 25 psi. The full radial attachment tangent of $2.04$ MPa/m is
used by the earlier ring diagnostics. This is a reduced local
displacement assumption based on separating air work and wall strain
energy in Koutný's formulation.
[Geometry and Mechanics of Pneumatic Tires, Chapter 5](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=56)

At initialisation a small centrifugal perturbation of the same
meridian supplies the sensitivities of $R$, $W$, the three crown
coefficients and $K_{\mathrm{mat}}$ to $\Omega^2$. Runtime uses
their first-order update. This captures centrifugal growth and
changes in the casing support. The Fourier compliance for the rib
pressure redistribution remains frozen at the stationary reference.
The normal load still comes from the separate loaded-radius model.

At 25 psi, zero camber and 8 kN, the area is 459.4 cm² at standstill
and 458.9 cm² at 200 km/h. The projected membrane gives 464.1 cm².
The 8 kN cornering stiffness from a ±0.5° secant is 3.267 and 3.346
kN/deg at 100 and 200 km/h. The equivalent projected membrane values
are 3.256 and 3.356 kN/deg. At 5 kN and 25 psi the stationary
width-to-length ratio is 1.51 upright, and the loaded shoulder has
3.4 mm of lateral clearance at 3° camber.

Setting `use_membrane_casing_patch = 0` restores the projected
membrane. The explicitly selected ring and load-closed geometries
take precedence over the membrane correction. The standalone
membrane pressure taper is available with the correction disabled.

## Earlier runtime load-closed footprint

Set `use_load_closed_footprint = 1` to enable the earlier strip reaction closure. For a tread station $y$ in the strip model, let
$d(y)=[h-g_\gamma(y)]_+$ be the penetration of the undeformed inflated
crown into the road at approach $h$. The cambered rolling curvature
is $C=\cos\gamma/R$. The geometric chord and local mean pressure used
in the load closure are

$$
a(y)=\sqrt{2d(y)/C},\qquad
\bar q_\mathrm{close}(y)=T C+\tfrac{2}{3}K_{\mathrm{rad}}d(y).
$$

The mean is the longitudinal average of
$TC+K_{\mathrm{rad}}(d-Cx^2/2)$ over the chord. A scalar depth solve
enforces $F_z=\int 2a(y)\bar q_\mathrm{close}(y)\,dy$ with the shoulder
limits applied. The inflated section supplies $K_{\mathrm{rad}}$ and
the reference hoop tension per unit width. At runtime the tension uses
live gauge pressure and the centrifugal contribution from the belt's
composite mass per area. These are reference-state casing properties.
The resulting area and mean pressure can vary independently of the
inflation pressure. The solve uses the geometric boundary where $d=0$,
which is the reduced alternative to matching an elastic free arc.

The projected shell then allocates the prescribed $F_z$ across the
geometric ribs. The brush retains its longitudinal pressure parabola.
The pressure used to close the footprint and the pressure used by the
brush therefore serve different parts of the calculation. The
separate loaded-radius model still supplies $F_z$.

Set `use_load_closed_footprint = 0` for the previous membrane geometry
with $A=F_z/p_{\mathrm{gauge}}$. Setting `use_tensioned_ring_patch = 1`
selects the optional free-arc ring. On construction-based setups, this
diagnostic now uses the same composite belt mass per area for rotation.

At 25 psi and zero spin, the updated footprint is 224 × 147 mm at
4 kN upright, 279 × 214 mm at 8 kN upright and 262 × 224 mm at
8 kN and 3° camber. At 8 kN and 25 psi, the new finite-slip cornering
stiffness is 3.088 and 3.402 kN/deg at 100 and 200 km/h. The previous
projected membrane gives 3.256 and 3.356 kN/deg. Centre differences use
±0.5° slip angle.

## Runtime projected pressure

When the tyre is parametrised, Rust factors the 32 circumferential
harmonics and the mean mode of the shell tangent. It stores the
condensed compliance between tread strips. At runtime the current
contact chords and camber determine the load shapes in the strips.
Analytical small-angle transforms of the parabolic chords give $B$.
Rust builds $B^\top C B$ directly in harmonic space and solves the
small constrained rib problem. It first tries the all-loaded system.
If that would produce negative force, an active-set solve releases or
reintroduces ribs to enforce the compressive constraint. The brush
receives the existing rib geometry and the resulting loads. The
routine contact stage caches the loads for up to 16 ribs so later
force evaluations can reuse them. Finer rib counts use the same
projection directly. At degenerate lift-off the model can use the
loads from the geometric closure.

The shell compliance is linearised at the construction's reference
inflation pressure. Changing pressure at runtime changes the hoop tension,
footprint and projected load support. Reparametrising at a different
inflation pressure changes the shell tangent and inflated section as
well. Derivatives through the rib solve use the existing active
scalar type within each contact set. The pressure law can have a kink
when a rib unloads or re-engages.

With the projected membrane geometry, the runtime results agree with
the Python reference within 3.1% of
$F_z$ in summed absolute rib-force difference at 25 psi over 4 and 8 kN
and 0° and 3° camber. The runtime uses analytical small-angle transforms
and the reference uses cell averaging. At 8 kN and 3° both unload
the outermost rib on the light side.
At 8 kN and 25 psi the projected construction gives 3.256 and
3.356 kN/deg at 100 and 200 km/h. All 114 points in the 20–30 psi
cornering sweeps converged. The largest change from the taper
across those sweeps is 154 N/deg.

## Runtime taper comparator

Set `use_membrane_casing_patch = 0`, `use_load_closed_footprint = 0`
and `use_projected_shell_pressure = 0` to evaluate the membrane taper. The construction example
sets `membrane_pressure_taper` to 0.5 for this comparison.
Omitting the taper setting or using zero restores uniform mean pressure.
The setting accepts values from 0 to 1. It applies to the construction
membrane footprint. Geometry and the longitudinal pressure parabola
use the existing equations. For membrane half-chord $a(y)$, the
load in rib $i$ is

$$
F_i = F_z \frac{\int_i a(y)^{\,1+2\beta}\,dy}
                 {\int_{\mathrm{tread\,contact}}a(y)^{\,1+2\beta}\,dy}.
$$

The weighted quadrature changes only the shares of the prescribed
load. The footprint solve continues to use the unweighted area.
At 25 psi the taper gives 290–298 kPa peak midspan rib pressure
over 4 and 8 kN at 0° and 3° camber. The uniform law gives 259 kPa.
The tested contours are identical. All 114 cornering runs at 20,
25 and 30 psi and 100 and 200 km/h converged with this change. The
largest difference from uniform pressure was 12 N/deg across the sweep.
At 8 kN and 25 psi the construction gives 3.289 and 3.387 kN/deg at
100 and 200 km/h.

## Inflation and casing ply coupling

Koutný §5.2 obtains radial, circumferential and lateral support
from the second variation of air work and wall strain energy.
His radial formulation couples radial displacement to
circumferential displacement through the nearly inextensible
belt. These are the starting points for the shell reference.
[Geometry and Mechanics of Pneumatic Tires, Chapter 5](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=56)

The Rust exporter supplies the full inflated meridian, the transformed
laminate stiffnesses and the meridional Hessian per radian,

$$
H_0 =
\frac{\partial^2}{\partial \mathbf q^2}
\left(U_{\mathrm{plies}}-p_{\mathrm{gauge}}V\right)
\Bigg|_{\mathbf q_\mathrm{inflated}} .
$$

The reference uses fixed beads. The balanced lay-up sets $A_{11}$,
$A_{22}$, $A_{12}$ and $A_{66}$ for each segment. So the plies affect
the inflated geometry, membrane prestress and tangent. Gauge pressure
changes the equilibrium and the pressure-work term in the tangent.
Inflation is set for each run. The reference holds gauge pressure
constant during road loading.

The nonzero circumferential Fourier modes extend the meridional
tangent with hoop/meridional strain coupling, circumferential
displacement, in-plane shear, prestress, hoop bending, mixed bending
and the circumferential contribution of pressure work. Finite hoop
extension lets the stiffness of the Kevlar laminate set the amount
of radial–circumferential coupling. This is a linearised shell
extension of the Koutný ring. It retains the construction model's
assumed laminate and sidewall properties. The reference omits the
full finite-deformation shell tangent, gas compression during load
application and tread compression. Compound thickness is a
geometric offset from the structural surface.

## Load-controlled pressure

For the full contact calculation, modal equilibrium gives the
projected normal compliance $C$. The road reaction $f_i$ is the
compressive force in each contact cell. With approach $d$, the
discrete equations are

$$
\mathbf g = \mathbf g_0+C\mathbf f-d\mathbf 1,\qquad
\mathbf f\ge 0,\qquad \mathbf g\ge 0,\qquad f_i g_i=0,\qquad
\mathbf 1^\top\mathbf f=F_z .
$$

Pressure is the reaction divided by the cell's projected tread area.
The code averages Fourier displacement and gap over the
circumferential cell. It checks load balance, nonnegative reaction,
gap and complementarity. The active-set solve is for reference use.

The projected reference uses eight nonnegative rib pressure shapes
$B$, with the membrane's fore–aft contour and parabolic
fore–aft profile, and projects the same mechanics onto
$C_r=B^\top C B$ and $\mathbf g_r=B^\top\mathbf g_0$. The eight
amplitudes are solved from equilibrium and total load. No lateral
taper exponent enters this calculation. Contact is enforced in the
pressure-shape averages. A rib can receive zero load inside the
prescribed geometric support. The Rust runtime uses the corresponding reduced solve with analytical chord transforms.

## Results and limits

At 8 kN upright with the baseline plies, raising inflation from 20
to 30 psi reduced the free contact solution's approach from 24.18
to 21.23 mm. At 25 psi, increasing casing $E_1$ from 1.2 to 1.8
GPa at 8 kN and 3° camber moved the projected solution's
pressure centroid from 40.7 to 43.7 mm towards the loaded shoulder.
These are sensitivities of the provisional construction.

At 25 psi, the full shell solve predicts a patch approximately
221 × 117 mm at 8 kN upright using the span of active cell centres.
The membrane gives 271 × 203 mm. Some shell contact cells are
strongly concentrated and the shape contains gaps. Increasing
meridian resolution from 12 to 16 segments per half-region,
circumferential contact stations from 73 to 97, and harmonics
from 120 to 180 changes the 8 kN, 3° midspan peak from 2.03 to
1.10 MPa. The pointwise pressure and predicted footprint therefore
need more validation before vehicle use.

The projected peak under the same refinement moves from 449 to
445 kPa at 8 kN and 3°. The 25 psi projected peak ranges from
280 to 450 kPa over the four load/camber cases on the base mesh.
Projection improves numerical conditioning and retains the tested
membrane support envelope, with scope for a rib to unload. A
pressure measurement would help validate both the transverse load
redistribution and the treatment of the shoulders. The runtime example uses the corrected membrane described above. The full free-contact solve remains a reference.

## Rotating shell benchmark

The unloaded rolling section minimises the prescribed-speed potential

$$
\Pi_\Omega
=U_{\mathrm{plies}}-p_{\mathrm{gauge}}V
-\frac{\Omega^2}{2}\int\left|\partial_\phi\mathbf X\right|^2\,dm.
$$

Here $\mathbf X$ is the position of the shell in the tyre-centred frame
and $\phi$ is the circumferential material phase. For the axisymmetric
unloaded section $|\partial_\phi\mathbf X|=r$. The added term yields the
centrifugal body load on the sidewall, belt and tread using their
reference areal mass densities. It changes the unloaded shape and the
laminate prestress at the specified gauge pressure. Each nonzero
Fourier mode also includes the second variation of this term because
the material travels through the stationary, flattened contact shape.
The meridional Hessian already contains the zero-mode contribution.
The benchmark prescribes $\Omega$ from speed divided by the stationary
unloaded radius. Road contact is steady and purely normal.

The shell can solve on the original contact cells or with an eight-rib
smooth pressure basis. In the latter case $\mathbf f=B\boldsymbol\lambda$
with compact cosine weights in the tread and rolling directions.
The active set solves for the nonnegative pressure amplitudes and the
centre approach using $B^\top C B$ and $B^\top\mathbf g_0$. The
footprint follows the union of the active pressure supports. It uses
neither a prescribed contour nor a fixed pressure distribution. Gap
complementarity holds in the projected equations. The CSV also
reports the pointwise cell gap, which can be negative in the
reduced solve, and the projected area of each cell.

The acceptance condition for the smooth basis is
$F_z/A_\mathrm{loaded}\ge p_\mathrm{gauge}$, where
$A_\mathrm{loaded}$ sums the projected areas of cells carrying positive
reaction. The command rejects a failing case. The area and pressure
are computed before that check. At very light load the area can be
sensitive to basis spacing. At 30 psi, 2 kN and 3 degrees of camber,
the 12 mm basis fails the pressure check on the coarse mesh at
standstill and at 100 km/h. The 10 mm basis resolves both cases.
The benchmark uses this finer basis by default. No pointwise tread
spring enters either calculation.

The normal contact result still has spatial discretisation error.
The smooth basis reduces the contact-cell pressure concentrations
of the original solve. Its area and peak pressure vary with the
pressure basis and meridian mesh. The construction example uses the membrane with the casing strain
energy correction while this benchmark is evaluated.
There is no corresponding change to the runtime force and vertical
load solvers.

See [tyre runtime](tyre_runtime.md) for the numerical methods and the pressure-resolution setting.

## Reproduction

```sh
cargo run --release --example tyre_natural_contact > casing_membrane_outline.csv
cargo run --release --example tyre_natural_contact -- --speed-kph 200 > casing_membrane_200kph.csv
cargo run --release --example tyre_natural_contact -- --load-closed > load_closed_outline.csv
cargo run --release --example tyre_natural_contact -- --membrane > contact_outline.csv
cargo run --release --example tyre_natural_contact -- --midspan-pressure > projected_pressure.csv
cargo run --release --example tyre_natural_contact -- --midspan-pressure --taper 0.5 > taper_pressure.csv
cargo run --release --example tyre_natural_contact -- --midspan-pressure --taper 0 > uniform_pressure.csv
cargo run --release --example tyre_fy_curve -- force_y.svg examples/natural_tyre_setup.json
cargo run --release --example tyre_fx_curve -- force_x.svg examples/natural_tyre_setup.json
cargo run --release --example tyre_fy_derivatives -- examples/natural_tyre_setup.json 25 > derivatives_y.csv
cargo run --release --example tyre_fy_derivatives -- examples/natural_tyre_setup.json 25 --longitudinal > derivatives_x.csv
cargo test --release --test tyre_natural natural_geometry_runtime_derivatives_and_cache -- --nocapture
cargo run --release --example tyre_contact_meridian -- 25 > meridian25.csv
python examples/koutny_shell_contact.py meridian25.csv > free_shell_contact.csv
python examples/koutny_shell_contact.py meridian25.csv --membrane contact_outline.csv > projected_shell_contact.csv
python examples/koutny_shell_contact.py meridian25.csv --membrane contact_outline.csv --rib-loads > reference_rib_loads.csv
cargo run --release --example tyre_contact_meridian -- 25 --speed-kph 200 > meridian25_200kph.csv
python examples/koutny_shell_contact.py meridian25_200kph.csv --free-ribs 8 --loads 2000 4000 6000 8000 10000 > rotating_shell_contact.csv
```

The exporter takes an optional second argument with the construction
configuration JSON and an optional `--speed-kph` value. The Python
reference requires NumPy and SciPy.
Use a configuration with 16 construction segments and run with
`--modes 180 --stations 97` to reproduce the refinement.
