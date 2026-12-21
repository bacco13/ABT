# Initialise the tyre from its construction

Enable the separate construction path with `construction.enabled = 1`
under a tyre corner. The example is
[`examples/natural_tyre_setup.json`](../examples/natural_tyre_setup.json).
It contains illustrative construction and material inputs for one F1-like
front tyre. Nothing in the natural section is inferred by fitting vehicle
forces or cornering stiffness. The ordinary vehicle setup still selects
the calibrated 55 MPa path.

## Inputs

| Group | Required inputs and units |
| --- | --- |
| Mould and rim | Mould crown centreline radius, full mould belt width, mould crown radius of curvature, bead radius, full bead width and stress-free sidewall length, all in m. The mould crown is circular by default. Optional `mould_shoulder_start` and `mould_shoulder_radius` in m specify a tangent circular shoulder arc with a smaller radius. The reference sidewall arc is generated from its endpoints and length. |
| Belt and casing | Two equal-thickness balanced plies in each region. Supply the absolute ply angle to the hoop in degrees, thickness per ply in m, effective lamina E1, E2 and G12 in Pa, ν12 and density in kg/m³. E1 is the effective unidirectional composite modulus. Supply `e1` and `density` directly, or supply `fibre_volume_fraction`, `fibre_e`, `matrix_e`, `fibre_density` and `matrix_density` to compute both by the parallel rule of mixtures. E2 and G12 are independent inputs. |
| Reference condition | Gauge inflation pressure in Pa and tread thickness in m. The tread density enters mass and inertia. |
| Material and external inputs | Tread shear modulus and viscoelastic response, friction against the road, thermal properties and exchange coefficients. The separately supplied vertical load law and existing relaxation inputs remain necessary. Optional non-tyre mass and spin inertia let the assembly include the predicted tyre contribution. |

The new setup doesn't read `belt_E`, manual hexic coefficients,
lateral or longitudinal spring fits, axial strain calibration factors,
or the fixed gas volume for the construction-derived quantities.
These keys still serve the standard setup.

## Natural shape and the runtime hexic

The init solver discretises a half meridian from the tread centre to the
bead. The bead is fixed and the crown centre has mirror symmetry. It
loads the mounted stress-free section incrementally to the specified
gauge pressure. At each increment it makes the structural potential
stationary. Here L is arclength along the stress-free meridian.

```text
Π = 2 ∫ 2πr₀ [½ εᵀ A ε + ½ D_ss (κ_s - κ_s0)²] dL - p_gauge V
V = 2π ∫ (r² - r_bead²) dy
```

The cavity volume is the meridian swept about the wheel axis and cut off
at the bead radius. The membrane strains are hoop radius stretch and
meridional segment stretch. Balance of the ± plies cancels extensional
normal-shear coupling. The transformation still contributes hoop,
meridional, coupling and shear terms to A. The solver uses stress-free
angle differences and a discrete meridional bending energy. The inflated
state must satisfy force balance, non-intersection and a positive local
tangent. Numerical gradients of the AD residual provide the initialiser's
Newton matrix; none of that solve runs in the tyre evaluation loop.

The inflated belt is fitted with an even least-squares hexic, using
u = 2y/W and drop c2*u² + c4*u⁴ + c6*u⁶. The fit uses inflated belt
nodes only. The solver accepts signed coefficients if the drop has
positive slope with respect to u² throughout the crown and shoulder
rounding interval. Otherwise it uses a nonnegative fit. The positive
curvature at the tread centre retains a regular elliptic lift-off limit. The code reports the maximum
node error and rejects a fit with more than 2 mm error. Uniform tread
thickness is added radially to obtain the rolling radius. Width, radius,
cavity volume and crown coefficients are held at the initialised state
as thermal pressure changes. Runtime pressure and speed remain active
in the contact and ring equations.

The example closes the normal reaction on the geometric membrane
footprint with an additional term from relaxed casing material strain
energy. The projected shell determines the rib loads. Set
`use_membrane_casing_patch = 0` for the area law $A=F_z/p_{\mathrm{gauge}}$,
`use_load_closed_footprint = 1` for the earlier strip reaction closure,
or `use_tensioned_ring_patch = 1` for the free-arc ring.
The separate loaded-radius model supplies $F_z$.
The free-boundary rotating shell is available in the contact benchmark.
The [contact-pressure reference](contact_pressure_from_construction.md)
describes the footprint choices and projected pressure.

## What the construction supplies to the running tyre

- The inflated crown, rolling radius, belt width and cavity volume go to contact geometry, wheel kinematics and the thermal gas mass calculation.
- The laminate's relaxed hoop extension stiffness gives belt EA. Integrating the longitudinal strain across the width gives EI = EA*W²/12 for in-plane bending. The existing force and yaw Fourier equations use these values.
- The tangent obtained by translating the entire crown axially and relaxing the casing interior gives the lateral foundation. The same condensation for radial translation gives the normal foundation, with direct belt hoop extension omitted from the perturbation to isolate casing support.
- Circumferential sidewall shear springs the longitudinal state. With v the circumferential displacement, γ = r*d(v/r)/ds. Integrating the inverse shear rigidity weighted by r³ and condensing the sidewall interior gives Kx. This is separate from the local belt extension, computed as Fx/EA.
- The initial hoop force comes from the belt membrane stress in the inflated solution. Its pressure contribution is scaled from the reference state and added to the live centrifugal force. Structural stiffnesses extracted from the section are reference tangents.
- Reference material volumes give predicted tyre mass and polar inertia for the two laminates and tread. They can be added to the optional `non_tyre_unsprung_mass` and `non_tyre_spin_inertia` inputs. They exclude explicit bead wires, innerliner and separate sidewall rubber.

These reductions assume balanced, orthotropic linear plies with fixed
bonded belt–casing material stations. The discrete meridian includes
meridional bending and membrane extension. It does not solve general
laminate bending/twist, non-axisymmetric shell contact, the rolling
transient from the full carcass PDE, or friction and hysteresis from
geometry. Those material laws and operating measurements are required
to make this a predictive vehicle tyre. It is an opt-in construction
prototype.

## Construction example and footprint checks

The inflated tread width is 280 mm at 25 psi. The assumed full bead
spacing is 300 mm and the predicted maximum section width is 348.5 mm.
The example uses a 273.5 mm mould tread, a 950 mm centre crown radius
and a tangent 180 mm shoulder radius starting 90 mm from the centreline.
The stress-free sidewall length is 120 mm. These are example dimensions
chosen for the tread-width and footprint-geometry targets. The mould
dimensions and bead spacing still need measurement.

The belt has two 1 mm plies at ±20° to the hoop. The example assumes
30% Kevlar 49 fibre by volume and a rubber matrix. Using 112.4 GPa for
conditioned yarn and 15 MPa for the matrix gives an along-cord composite
modulus of 33.73 GPa and a composite density of 1237 kg/m³. Transverse
and shear moduli, matrix properties and the ±50° casing laminate
properties are provisional. The fibre data are from
[DuPont's Kevlar Technical Guide, Table II-1](https://www.dupont.com/content/dam/dupont/amer/us/en/safety/public/documents/en/Kevlar_Technical_Guide_0319.pdf).

| Initial pressure | Rolling radius | Inflated tread width | Maximum section width | Cavity volume | Maximum nodal fit error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 psi | 350.46 mm | 278.75 mm | 346.8 mm | 66.56 L | 0.052 mm |
| 25 psi | 350.35 mm | 279.98 mm | 348.5 mm | 66.78 L | 0.051 mm |
| 30 psi | 350.26 mm | 281.14 mm | 350.1 mm | 66.99 L | 0.050 mm |

At 5 kN and 25 psi the membrane comparator footprint is 231 × 153 mm
upright (W/L = 1.51) and 221 × 162 mm at 3° camber. The nearest
contact boundary is 3.1 mm inboard of the loaded tread edge and the
pressure centroid moves 32.4 mm towards it. At 20 psi and 3° the
loaded edge touches at 5 kN. The experimental tensioned-strip option
also reaches the loaded edge at 5 kN and 25 psi. The footprint
criterion is met by the membrane comparator at the reference pressure.

## Why full-width bending gives high cornering stiffness

At 25 psi the laminate yields EA = 2.07 MN after relaxing meridional
extension. The scalar beam reduction integrates a linear axial strain
across the full tread width W. In terms of laminate extensional
stiffnesses A11, A12 and A22 (1 = hoop, 2 = meridian), the reduction is

$$
A_{\mathrm{hoop,rel}} = A_{11} - \frac{A_{12}^2}{A_{22}},
\qquad EA = W A_{\mathrm{hoop,rel}},
\qquad EI = \frac{EA W^2}{12}.
$$

This gives EI = 13.54 kN·m², 10.8 times the calibrated beam's
1.26 kN·m². The same EI enters the Fourier responses to lateral force
and yaw moment. For spatial wavenumber k, EI contributes EI·k⁴
to the modal stiffness. The resulting changes to the slopes along
the footprint weaken the belt response that relieves the lateral
bristle deflection. At 100 km/h the midspan yaw stiffness rises from
14.95 to 84.85 kN·m/rad and the lateral point stiffness from 57.94
to 167.97 kN/m across the two complete setups.

The table uses the centre difference over ±0.5° slip at 8 kN,
25 psi and zero camber. Each diagnostic swap uses the unscaled construction
tyre and changes the listed input alone. The EI swap leaves EA,
hoop tension, casing support and contact unchanged. The foundation
swap replaces the lateral line foundation, 89.94 kN/m², with the
calibrated value of 32.59 kN/m². The tensioned-strip row swaps the
normal closure, changing the footprint and normal-pressure field.

| Case | 100 km/h [kN/deg] | 200 km/h [kN/deg] |
| --- | ---: | ---: |
| Calibrated complete setup | 3.25 | 3.50 |
| Kevlar construction | 7.84 | 8.20 |
| Calibrated EI only | 2.61 | 2.68 |
| Calibrated lateral foundation only | 7.76 | 8.12 |
| Calibrated EI and lateral foundation | 2.31 | 2.39 |
| Tensioned-strip contact only | 6.87 | 7.15 |

The two membrane configurations have the same area at fixed load
and pressure. The construction gives a 203 mm maximum chord versus
164 mm in the calibrated setup, which changes the distance over which
bristle deflection accumulates. Changing the complete contact closure
affects the result, but the isolated swaps show that the dominant
sensitivity here is in-plane belt bending. The full-width section
assumption omits transverse shear, differential movement across the
width and warping. A belt model that allows those deformations would
let the structural force and yaw compliances be predicted from the
laminate while retaining the along-cord Kevlar properties. The
calibrated EI is a reference for this sensitivity and has no direct
material interpretation.

## Calibrated in-plane bending

This section describes the earlier calibration study. The [current construction setup](tyre_belt_calibration.md) uses a bending rigidity factor of 0.29.

For the example only, `construction.belt.bending_rigidity_factor` scales
the full-width beam rigidity used by the Fourier ring. This is an
effective reduction for a finite-width belt represented by a single
beam section. The factor is fitted to the calibrated tyre's
cornering-stiffness curves. A strip or shell calculation with shear,
warping and representative belt–casing boundary conditions would be
needed to derive it from construction data.

$$
EI_{\mathrm{Fourier}} = \eta_b \frac{EA\,W^2}{12},\qquad
\eta_b = 0.138.
$$

At 25 psi this gives $EI_{\mathrm{Fourier}} = 1.87\,\mathrm{kN\,m^2}$
from the full-width $13.54\,\mathrm{kN\,m^2}$. The reduction is
equivalent to using 0.51 GPa only in the bending term of a rectangular
beam. The laminate properties still determine the inflated shape,
$EA=2.07\,\mathrm{MN}$, the casing foundations and hoop force.
The conversion from the condensed lateral foundation to nominal
`k_lateral` uses the same effective $EI$ as the ring so the actual
foundation is independent of the fitted factor. Configurations that
omit the factor use 1.0. At 100 km/h the corrected construction has
a midspan yaw stiffness of 17.98 kN·m/rad and a lateral point
stiffness of 120.61 kN/m. The calibrated values are 14.95 kN·m/rad
and 57.94 kN/m. Matching the cornering curve still allows different
force-to-state stiffnesses.

The factor was selected using the central difference over ±0.5° at
25 psi and 4–10 kN, with equal weight for the 100 and 200 km/h curves.
All 57 points per speed converged in each of three setups (calibrated,
unscaled construction and corrected construction) across 20, 25 and
30 psi. At 25 psi the RMS difference over 4–10 kN is 0.15 kN/deg at
100 km/h and 0.17 kN/deg at 200 km/h. The corrected curve peaks near
6.5 kN at both speeds. The calibrated curves peak near 7 and 7.5 kN.
The corrected curve is also 0.30 kN/deg above the calibrated
curve at 30 psi, 200 km/h and 5 kN. The normal closure,
pressure distribution, tread width and crown are held fixed in
the bending comparison.

| At 8 kN, 25 psi and 0° camber | 100 km/h [kN/deg] | 200 km/h [kN/deg] |
| --- | ---: | ---: |
| Calibrated setup | 3.25 | 3.50 |
| Construction, full-width bending | 7.84 | 8.20 |
| Construction, corrected bending | 3.30 | 3.40 |

## Longitudinal belt on a casing foundation

The example enables the spatial model with
`use_longitudinal_belt_foundation = 1`. The legacy uniform strain remains
available when the key is omitted or set to 0. The new model uses
the existing casing stiffness $K_x$, condensed from shear in the
two sidewalls, and the laminate's relaxed hoop rigidity $EA$.
It introduces no new material calibration.

Let $L=2\pi R$ be the belt circumference, $a$ the maximum contact
half-length and $q_x$ the longitudinal road load per unit arc length.
With periodic boundary conditions, circumferential equilibrium is

$$
-EA\,u''(x) + k_s u(x)=q_x(x),\qquad
k_s = K_x/L,\qquad
\bar u = F_x/K_x = d_x.
$$

The last relation follows by integrating equilibrium around the
circumference. It preserves the longitudinal state and resultant force,
while the nonzero harmonics give the spatial displacement about that
mean. The applied load has one representative fore–aft shape across
the tread. With $\xi=\operatorname{sgn}(V_r)x/a$, and $F_x=K_xd_x$,

$$
q_x(x)=\frac{F_x}{a}\frac{3}{4}(1-\xi^2)(1-\xi)
\quad (|\xi|\le 1),\qquad
\hat u_n=\frac{\hat q_n}{k_s+EA(n/R)^2}.
$$

The load is zero off the footprint. It is normalised to $F_x$,
biased towards the trailing half and tapered at both edges. This
is a prescribed approximation for the width-integrated traction.
The model uses the resultant from the carcass state and does not
solve a coupled equation for the individual bristle loads and belt
deformation.

The brush uses $v_{b,x}=u_\text{hub}-V_r-V_r u'(x)$ in straight
running, with the existing camber term added when applicable.
The gradient changes sign along the patch, and the correction
reverses consistently in reverse rolling. The old uniform mode
adds $V_r\beta_xF_x/EA$ at every station. The implementation
computes 48 modal coefficients per structural evaluation using
analytical traction transforms. Recurrences then evaluate the
strain at the brush quadrature points. The belt adds no new
states or iterative solve.

| Load [kN] | No belt stretch [kN/unit slip] | Old uniform strain [kN/unit slip] | Casing foundation [kN/unit slip] |
| ---: | ---: | ---: | ---: |
| 4 | 245 | 219 | 237 |
| 8 | 717 | 533 | 655 |

The table uses the construction geometry, 25 psi, 100 km/h and
a central difference over ±0.1% slip. The casing-foundation
model reduces slip stiffness by 3% and 9% relative to zero
stretch. The uniform approximation reduced it by 11% and 26%.
The separate calibrated vehicle setup with its own uniform strain
gives 166 and 384 kN per unit slip at the same two loads.

All 1,608 longitudinal equilibrium points converged over ±10%
slip. All 114 cornering-stiffness results in the 20–30 psi
sweep at 100 and 200 km/h match the previous construction
to the CSV's reported precision. The runtime autodiff test
compares the longitudinal brush force with finite differences
in both normal-contact modes.

## Changes from the calibrated vehicle setup

| Submodel | Construction path |
| --- | --- |
| Section and profile | Axisymmetric pressure equilibrium at initialisation with meridional extension and bending, fixed beads and balanced belt/casing laminates. Fits the inflated crown once for use in the running contact solver. The example distinguishes the 280 mm inflated tread, 300 mm bead spacing and 348.5 mm inflated section. |
| Normal contact | Uses the construction crown and closes the integrated normal reaction on prescribed $F_z$. The shell projects the pressure onto the ribs. The membrane and free-arc ring remain available as comparators. |
| Lateral and yaw structure | The original infinite beam evolved into a periodic ring with point-force and point-couple responses. The calibrated setup on this branch already uses the ring. The construction supplies the casing support, hoop tension, belt mass per length and effective $EI$. The $d_y,d_\theta$ states map to $F_y=K_y d_y$ and $M_{z,\mathrm{yaw}}=K_\theta d_\theta$. |
| Longitudinal structure | Casing shear sets $K_x$ and the belt laminate sets $EA$. The optional periodic axial response combines both to supply the spatial belt gradient to the brush. |
| Brush, wheel and thermal | The existing multirib stick/slip solver sees the new footprint and belt kinematics. Radius, cavity volume and optional tyre mass and spin inertia come from construction. The existing tread/friction laws, loaded-radius law and relaxation lengths remain explicit inputs. |

```sh
cargo run --release --example tyre_natural_section > natural_profiles.csv
cargo run --release --example tyre_natural_contact > natural_contact.csv
cargo run --release --example tyre_natural_contact -- --ring > natural_ring_contact.csv
cargo run --release --example tyre_natural_contact -- --midspan-pressure > casing_membrane_pressure.csv
cargo run --release --example tyre_natural_contact -- --midspan-pressure --ring > ring_pressure.csv
cargo run --release --example tyre_construction_compliance > construction_compliance.csv
cargo run --release --example tyre_construction_compliance -- --longitudinal > construction_longitudinal.csv
cargo run --release --example tyre_cornering_stiffness -- examples/natural_tyre_setup.json natural100.svg --speed-kph 100
cargo run --release --example tyre_cornering_stiffness -- examples/natural_tyre_setup.json natural200.svg --speed-kph 200
cargo test --release --all-targets --no-fail-fast
cargo test --release --doc
```

The dedicated tests check the force-balanced inflated shape, mesh
refinement, installed radius and stiffness, the actual runtime crown
and the cache. They compare autodiff with finite differences through
the load-closed, membrane and free-arc contact modes and through the brush.
