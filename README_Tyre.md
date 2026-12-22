# Pneumos — physical tyre model and Rust implementation

**Technical reference and code walkthrough**

The physics in this document is based on `shellTangDef-grip-camber` at source revision `406dd972ace2995006ffdd18854ff18768e5eaf7`. The readability refactor changes source paths and documents the implementation without changing the equations or setup values. It is a description of the model **as implemented**, not an assertion that every approximation is an exact tyre continuum solution. All quantities are SI unless explicitly indicated. Angles in the equations are radians; setup keys ending in `_deg` or `_c` are exceptions. Equations are written on separate lines so the GitHub Markdown render is easy to read. See also the [implementation conventions](docs/tyre_code_conventions.md) for Rustdoc, SI units, parameter ownership and regression checks.

## Contents

1. [Architecture and evaluation order](#1-architecture-and-evaluation-order)
2. [Coordinates, bus, wheel and road contact](#2-coordinates-bus-wheel-and-road-contact)
3. [Natural inflated shape and laminate mechanics](#3-natural-inflated-shape-and-laminate-mechanics)
4. [Altus — vertical force and loaded radius](#4-altus--vertical-force-and-loaded-radius)
5. [Orma — footprint and normal pressure](#5-orma--footprint-and-normal-pressure)
6. [Tiber — structural model, in depth](#6-tiber--structural-model-in-depth)
7. [Shell flattening — normal-load material transport](#7-shell-flattening--normal-load-material-transport)
8. [Materia — compound mechanics and friction](#8-materia--compound-mechanics-and-friction)
9. [Stria — multirib rolling brush](#9-stria--multirib-rolling-brush)
10. [Limen — low-speed contact and energy guard](#10-limen--low-speed-contact-and-energy-guard)
11. [Thermos — thermal dynamics](#11-thermos--thermal-dynamics)
12. [Equilibrium, derivatives and vehicle coupling](#12-equilibrium-derivatives-and-vehicle-coupling)
13. [Parametrisation, variants and switches](#13-parametrisation-variants-and-switches)
14. [Examples, verification and debugging](#14-examples-verification-and-debugging)
15. [Source map and modelling limitations](#15-source-map-and-modelling-limitations)

## 1. Architecture and evaluation order

Pneumos is a family of **stateful force-generating tyre models**, not a map that directly evaluates a fitted steady-state force curve. The physical brush variants share the same constitutive tread model and integrate a material passage through the contact patch. The carcass is represented by internal deflection states. Their instantaneous loads and geometry affect the brush, whose forces become the targets for the state derivatives. At equilibrium the two agree, subject to the unilateral and low-speed constraints.

**Reading the Rust implementation.** Start at [`src/pneumos.rs`](src/pneumos.rs), the runtime `Pneumos<V>` container, rather than the variant catalog. The named files in `src/pneumos/` declare their own submodules (for example, `tiber.rs` declares the modules in `tiber/`); no `mod.rs` is needed in this tyre source tree. File-level Rustdoc (`//!`) describes the component, method-level Rustdoc (`///`) describes its purpose and equations, and inline comments explain local physical quantities and their units beside the calculation. The variant definitions select the component types at initialisation; all component evaluations continue to use the shared typed vehicle bus. The former `tyre` Rust module name remains a compatibility alias for `pneumos`. Configuration-key ownership is separated into [`corner_setup.rs`](src/pneumos/corner_setup.rs), Tiber's reference construction and parameter assembly into [`tiber/configuration.rs`](src/pneumos/tiber/configuration.rs), and Orma's local normal constitutive laws, load-root solver and regression tests into named files under [`orma/tensioned_ring/`](src/pneumos/orma/tensioned_ring/). The [coding standard](docs/tyre_code_conventions.md#automated-style-and-review-contract) defines formatting, linting and documentation checks.

### 1.1 Responsibilities and ownership

| Component | Physical responsibility | Implementation |
|---|---|---|
| **Trochus** | Wheel speed/slip, hub moments, unsprung dynamics | [trochus.rs](src/pneumos/trochus.rs) |
| **Natural construction** | Inflated reference shape, laminate, prestress, mass, casing support | [natural/](src/pneumos/natural/) |
| **Altus** | Compression to normal force; elastic law and damper | [altus.rs](src/pneumos/altus.rs) |
| **Orma** | Footprint, pressure, shell roll, normal-load flattening field | [orma.rs](src/pneumos/orma.rs), [orma/](src/pneumos/orma/) |
| **Tiber** | Carcass stiffness, state loads, force-induced spatial belt displacement/strain and state rates | [tiber.rs](src/pneumos/tiber.rs), [tiber/](src/pneumos/tiber/) |
| **Materia** | Rubber storage/loss modulus and grip constitutive law | [materia.rs](src/pneumos/materia.rs) |
| **Stria** | Rolling tread passage, local adhesion/sliding, resultant forces, torque and heat | [stria.rs](src/pneumos/stria.rs), [stria/](src/pneumos/stria/) |
| **Limen** | Standstill and low speed, force bound, target blend and energy consistency | [limen.rs](src/pneumos/limen.rs) |
| **Thermos** | Bulk, gas, rim and belt temperature states; flash contact response | [thermos/](src/pneumos/thermos/) |
| **Pneumos** | The composition, sequencing, and state registration | [pneumos.rs](src/pneumos.rs) |
| **TyreEquilibriumSolver** | External steady-state solution of the internal tyre states | [equilibrium.rs](src/pneumos/equilibrium.rs) |

### 1.2 Model family

The Rust alias `Tyre<V>` resolves to `Pneumos<V>`. A `PneumosVariant` selects three associated types, `Contact`, `Structure` and `Radius`. The latter is the elastic normal-force strategy, not the kinematic road height itself. The other submodels are shared. The setup catalog maps selectors to variants; see [catalog.rs](src/pneumos/catalog.rs), [variants.rs](src/pneumos/variants.rs) and [vehicle/tyres.rs](src/vehicle/tyres.rs).

| Selector | Main structure | Contact geometry | Normal-law strategy |
|---|---|---|---|
| `pneumos` (legacy/complex) | Tiber; construction switch selects shell or legacy ring | Orma; chosen from flags | AltusConfigured |
| `forma` (natural_shape) | Tiber; construction-derived | OrmaShell | AltusConfigured by default |
| `arcus` (nakajima_ring) | TiberRing, periodic flexural ring | OrmaCrown, prescribed inflated crown | AltusSpring by default |
| `corona` (crown_lumped) | TiberLumped | OrmaCrown | AltusSpring by default |
| `principia` (simple) | Empirical reference | Empirical; no multirib passage | Separate empirical implementation |
| `lentus` (low_speed / lorenzo) | Empirical Pacejka reference | Empirical; no multirib passage | Separate empirical implementation |

Forma, Arcus and Corona share Stria. A prescribed crown is **not** sufficient by itself to recover the full normal-load material displacement field. At this revision the optional shell flattening is implemented in projected Orma, not OrmaCrown. Arcus and Corona do not yet use it. Their simpler belt laws are intentional.

### 1.3 The bus

The central data structure is `Bus<VehicleBus<M>>`; each tyre is addressed by `Corner`, and its fields live in `TyreData<M>` ([bus.rs](src/bus.rs)). There is no independently integrated state inside the tyre submodel. `M: ModelType` is the Fabrica scalar policy: `M::Value` can be ordinary floating point, a tangent scalar, or a nested scalar. Constants are converted with `M::c(...)`. Almost all online physics is generic over this scalar, including the contact geometry and force passage.

The tyre API takes the bus rather than a long list of independent inputs/outputs. At submodel level a borrow of the owning corner (`&mut TyreData<M>`) is the normal bus view. The few typed local objects are *not* another exchange bus: `ContactPassage` owns the current rib integrals and optional pressure/flattening profiles; `RingCompliance` retains the prepared structural response for this call; `BeltProfile` describes local material kinematics; `ContactHeat` transfers integrated contact heat directly to Thermos. This keeps temporary spatial data off the persistent vehicle bus and avoids recomputing a brush pass.

### 1.4 Initialisation: once per parametrisation

Start in [Pneumos::parametrise](src/pneumos.rs). In order:

1. Trochus reads corner mass, inertia, unloaded radius and alignment parameters.
2. Materia reads the tread and friction/material properties; tread thickness is needed by the construction.
3. `V::initialise` in [variants.rs](src/pneumos/variants.rs) chooses the structural and contact parametrisation. Forma constructs the natural section, updates the bus radius, optionally replaces wheel mass/inertia, and builds the bead-fixed contact meridian. Tiber and Orma condense their mechanical influence matrices here. The prescribed-crown variants skip the natural shape solve.
4. Altus reads the common spring/damper and the radius strategy prepares any shell normal-law fit.
5. Tiber publishes reference stiffnesses; Stria and Limen read mesh and low-speed options.
6. Thermos assembles its thermal network, gas mass/volume and starting temperature fields, using the resulting belt properties and optional natural gas volume.

The expensive shape minimisation, harmonic stiffness assembly/factorisation, geometry lookup construction, shell compression and fixed harmonic-to-Chebyshev projections are **initialisation-time** operations. Some optional models also perform reference solves at different pressures/spin speeds here to construct local sensitivity coefficients.

### 1.5 One runtime evaluation

The exact central force routine is `Pneumos::evaluate_forces` in [pneumos.rs](src/pneumos.rs). Start here when reading the code.

```mermaid
flowchart TD
    A[Hub and road kinematics] --> B[Trochus: slip velocities]
    B --> C[Altus: compression and Fz]
    C --> D[Orma: nominal footprint and unrolled chord]
    D --> E[Tiber prepare: stiffness and current Fx, Fy]
    E --> F[Orma deform: optional normal flattening and shear roll]
    F --> G[Tiber profile: Mz, bending, warp and axial strain]
    G --> H[Stria: one tread passage]
    H --> I[Brush target forces, sticking fraction, local grip and heat]
    I --> J[Tiber: update internal relaxation lengths]
    J --> K[Limen: limit current load and blend/guard targets]
    K --> L[Thermos and Trochus: heat, moments and wheel torque]
    K --> M[Tiber: dx_dot, dy_dot, dtheta_dot]
    M --> N[Vehicle integrator advances all states]
    L --> N
```

**The order matters.** `contact_patch_length_unrolled` is written before shear roll. It is used by the shell-derived longitudinal stiffness, avoiding a force -> rolled chord -> stiffness -> force algebraic loop. The actual force stage then uses the prepared carcass loads to modify contact, and creates the final belt profile on that contact. The brush is evaluated once. It does not predict Fy and then run a second time to calculate bending.

A stand-alone `SubModel::evaluate` calls kinematics, vertical force, prepare contact, compound, forces/dynamics with the prepared passage, and vertical dynamics. In the full vehicle, [VehicleCore::evaluate](src/vehicle.rs) first updates steering, hub and road kinematics; `AxleTyres::prepare` returns the four passages. Suspension, brakes and driveline are updated between the corner stages. `AxleTyres::forces` uses those passages. Body and steering dynamics run, then `AxleTyres::finish` publishes the relative vertical corner rates. The vehicle integrator owns all state updates.

## 2. Coordinates, bus, wheel and road contact

### 2.1 Signs and units

| Symbol | Bus / meaning | Unit |
|---|---|---|
| R | `r`, inflated unloaded radius used for tread speed | m |
| h | `r_loaded`, hub-to-effective-road height | m |
| x | Contact coordinate, positive towards leading edge in forward rolling | m |
| y | Transverse material coordinate, common tyre frame | m |
| u, v | `u`, `v`, road-relative wheel-centre velocities | m/s |
| omega | `omega`, signed spin | rad/s |
| gamma | `camber`, adjusted to common left/right convention in structural/contact laws | rad |
| kappa | `r_slip`, longitudinal slip | dimensionless |
| alpha | `alpha`, slip angle | rad |
| p | `inflation_pressure`, gauge pressure | Pa |
| Fx, Fy, Fz | `f_x`, `f_y`, `f_z`, force carried by the tyre | N |
| Mx, Mz | `m_x`, `m_z` | N m |
| dx, dy, dtheta | Carcass fore-aft/lateral/yaw states | m, m, rad |
| Fx_b, Fy_b, Mz_b | Brush or blended targets (`f_x_brush` etc.) | N, N, N m |

Positive longitudinal slip gives positive driving force; positive slip angle gives negative restoring lateral force. A forward-rolling material element enters at positive x and leaves at negative x; reversing rotation mirrors the traversal. Tyre-frame z is upward. The common camber sign is flipped for the right corners where explicitly applied. Never mix stiffness per degree and per radian; a radian stiffness is a degree stiffness multiplied by 180/pi.

### 2.2 Wheel kinematics

[Trochus::kinematics](src/pneumos/trochus.rs) computes signed velocities and regularised slip. The radius in the circumferential speed is the **unloaded** radius, not h and not R minus one third of compression.

$$
V_r=\omega R,\qquad U=\sqrt{u^2+u_{\min}^2}
$$

$$
\sigma_x=V_r-u,\qquad \sigma_y=v
$$

$$
\kappa=\frac{\sigma_x}{U},\qquad
\alpha=\arctan\left(\frac{v}{U}\right)
$$

The speed scale prevents singular slip and state rates at rest, not a modification of loaded radius. `sigma_norm` and `normalized_total_slip` are regularised norms (the code adds a tiny squared epsilon and subtracts its square root); `r_sigma_x/y` store the respective squared-slip fractions. `r_omega` is a legacy chassis-speed diagnostic.

### 2.3 Road and hub geometry

The road supplies an effective contact height and slope before Altus evaluates load. See [world.rs](src/world.rs), [world/contact.rs](src/world/contact.rs) and [chassis.rs](src/chassis.rs) for the wheel-frame projections and road-relative kinematics. Enveloping is a ground/wheel interaction model, not a modification of the brush's pressure law. The road height and rise rate affect h and the compression rate; the normal reaction can then be projected into vehicle coordinates. Altus receives h, not an imposed Fz computed by a brush.

### 2.4 Wheel moments and dynamics

[Trochus::forces](src/pneumos/trochus.rs) uses the rolling resistance lever arm d_rr [m], the pressure centre y_cp [m] and loaded radius h [m]:

$$
M_{\mathrm{rr}}=F_z d_{\mathrm{rr}}\tanh(\omega/\omega_{\mathrm{scale}})
$$

$$
M_x=\max(h,0)F_y+y_{\mathrm{cp}} F_z
$$

The yaw moment Mz is a separate carcass/brush output. The camber-spin torque `m_camber_spin` acts about the wheel spin axis, not the yaw axis.

$$
J_{\mathrm{safe}}\,\dot\omega=M_{\mathrm{drive}}+M_{\mathrm{brake}}
 -h F_x-M_{\mathrm{rr}}-M_{\mathrm{camber,spin}}
$$

The unsprung vertical state has position z and velocity w. Its relative acceleration contains the normal vertical road reaction, suspension force, gravity and the chassis corner acceleration:

$$
\dot w=\frac{F_{z,\mathrm{vertical}}-F_{\mathrm{susp}}-mg}{m_{\mathrm{safe}}}
       -a_{\mathrm{corner}}
$$

Chassis corner acceleration includes roll/pitch angular accelerations and centripetal terms. The exact signed expression is in `Trochus::vertical_dynamics`. The integrator advances z with w, spin with `omega_dot` and the three structural states with their own rates.

## 3. Natural inflated shape and laminate mechanics

This is **not** a runtime contact solver. Its role is to construct the stressed, inflated free tyre around which the other shell calculations are linearised. The mould is the stress-free reference. Forma calculates the inflated meridian from construction; Arcus and Corona read an already inflated crown, and do not solve these equations.

### 3.1 Material: balanced plies

[natural/laminate.rs](src/pneumos/natural/laminate.rs), `PlyPair::laminate`.

For each of the belt and casing, specify a pair of equal thickness t [m] at opposite angles theta to the hoop. The code accepts effective E1, E2, G12 [Pa], major Poisson ratio nu12, density [kg/m³]. Alternatively E1 and density are calculated by the volume fraction rule for the fibre and matrix. E2 and G12 are still independent inputs.

$$
E_1=f E_\mathrm{fibre}+(1-f)E_\mathrm{matrix}
$$

$$
d=1-\nu_{12}^2 E_2/E_1,\qquad
Q_{11}=E_1/d,\quad Q_{22}=E_2/d,\quad Q_{12}=\nu_{12}Q_{22},\quad Q_{66}=G_{12}
$$

For c = cos²(theta), s = sin²(theta),

$$
\begin{aligned}
\overline Q_{11}&=Q_{11}c^2+Q_{22}s^2+2(Q_{12}+2G_{12})sc\\
\overline Q_{22}&=Q_{11}s^2+Q_{22}c^2+2(Q_{12}+2G_{12})sc\\
\overline Q_{12}&=(Q_{11}+Q_{22}-4G_{12})sc+Q_{12}(s^2+c^2)\\
\overline Q_{66}&=(Q_{11}+Q_{22}-2Q_{12}-2G_{12})sc+G_{12}(s^2+c^2)
\end{aligned}
$$

$$
A_{ij}=2t\overline Q_{ij},\qquad
D_{22}=\frac{(2t)^3}{12}\overline Q_{22}
$$

A [N/m] is extensional rigidity per unit width; D [N m] bending rigidity per width. The balanced pair cancels membrane shear couplings in this representation. This is a **reduced balanced-ply laminate**, not an arbitrary unsymmetric laminate with every ABD entry. The code uses the stored `hoop`, `meridian`, `coupling`, `shear` and `bending`. CLT D11 is separately available via `hoop_bending_rigidity`. The relaxed hoop rigidity when transverse stress is free is

$$
A_{\theta,\mathrm{rel}}=A_{11}-\frac{A_{12}^2}{A_{22}} .
$$

### 3.2 Mould and inflated section

[natural.rs](src/pneumos/natural.rs), `Section::new` creates a symmetric half-meridian of nodes in (r,y) [m]. A circular crown of mould curvature radius Rc gives a centre-to-side drop, optionally joined to a tighter tangent-continuous shoulder arc. The sidewall reference arc is selected from free length and bead/shoulder endpoints. The bead is fixed to the rim; the centreline is symmetric.

$$
r_{\mathrm{mould}}(y)=r_0-R_c+\sqrt{R_c^2-y^2}
$$

A segment has free arc length l0 and mean radius r0; current length l and mean radius r. Engineering hoop and meridian strains in the model are

$$
\epsilon_\theta=\frac{r}{r_0}-1,\qquad
\epsilon_s=\frac{l}{l_0}-1 .
$$

Membrane stress resultants [N/m] are

$$
\begin{bmatrix}N_\theta\\N_s\end{bmatrix}
=
\begin{bmatrix}A_{11}&A_{12}\\A_{12}&A_{22}\end{bmatrix}
\begin{bmatrix}\epsilon_\theta\\\epsilon_s\end{bmatrix}.
$$

### 3.3 Potential energy and equilibrium

`Section::energy` explicitly evaluates the **half-section with symmetry**. Its conventional elastic half factor is cancelled by reflecting the meridian. With hinge stiffness k_i, change of inclination delta_i, gauge pressure p, cavity volume V_g and spin axis inertia I:

$$
\begin{aligned}
\Pi={}&\sum_i 2\pi r_{0i}l_{0i}
  \left(A_{11}\epsilon_{\theta i}^2+
  2A_{12}\epsilon_{\theta i}\epsilon_{s i}+
  A_{22}\epsilon_{s i}^2\right)\\
&+\sum_i 2\pi r_{0,\mathrm{node},i}\,k_i
  (\delta_i-\delta_{i-1})^2
  -p V_g-\frac{1}{2}I\omega^2 .
\end{aligned}
$$

The bending hinge uses neighbouring D22 values in series, with the symmetric centre hinge treated separately. Cavity volume is the volume of revolution of the meridian closed against the rim (see `Section::volume` for the piecewise-linear quadrature). The centrifugal energy uses reference mass, the inflated geometry and two-point quadrature. Both pressure work and prestress affect the tangent, not just the deformation under load.

`NaturalConstruction::solve` calls `solve_at_spin` with zero spin. It follows the stable inflated branch in eight pressure/spin continuation steps. [natural/solver.rs](src/pneumos/natural/solver.rs) uses an AD energy gradient, numerical Hessian of that gradient, positive factorisation/damping and a line-search that rejects inadmissible geometry. The desired solution solves

$$
\nabla_{\mathbf q}\Pi=0,\qquad
\mathbf K_{\mathrm{ref}}=\nabla_{\mathbf q}^2\Pi .
$$

The system guards positive cavity volume, monotone crown nodes, minimum segment lengths, no crossing segments and positive support. Construction failure is an initialisation error, not an arbitrary fallback tyre.

### 3.4 Outputs and static condensation

The returned `NaturalSection` contains the inflated radius including tread, belt width, mass, inertia, gas volume, reference pressure, both full half-section node lists and shoulder index, convergence and fit diagnostics. `fit_hexic` performs a fit **at initialisation**, checking its slope for contact geometry and falling back to a constrained fit when necessary.

$$
h_c(y)=c_2(y/b)^2+c_4(y/b)^4+c_6(y/b)^6,\quad b=B/2 .
$$

The condensed attachment tangent is a Schur complement. Prescribe a crown displacement q_a, let all interior sidewall variables q_i relax, fix the bead:

$$
K_{\mathrm{attachment}}=K_{aa}-\mathbf K_{ai}\mathbf K_{ii}^{-1}\mathbf K_{ia}.
$$

`attachment_tangent` calculates lateral and radial responses; `radial_sidewall_material` evaluates only incremental sidewall **material** energy along the relaxed radial direction. Omitting direct crown extension in the radial casing condensation prevents treating the ring's own stiffness as an additional sidewall spring. Dividing by 2 pi R gives lateral foundation [N/m²]; dividing by 2 pi R B gives radial support [N/m³ = Pa/m].

The annular longitudinal support follows equilibrium of circumferential displacement v along the sidewall (two sidewalls in parallel). With shear resultant rigidity A66 [N/m], meridian arclength ds and radius r_s, the code sums the sidewall integral on the inflated section:

$$
J_s=\int_{\mathrm{shoulder}}^{\mathrm{bead}}\frac{ds}{A_{66}r_s^3},
\qquad K_{\mathrm{annular}}=\frac{4\pi}{r_{\mathrm{shoulder}}^2 J_s}.
$$

The belt's effective EA [N] and in-plane EI [N m²] are computed from the relaxed hoop rigidity:

$$
EA=A_{\theta,\mathrm{rel}} B,\qquad
EI=A_{\theta,\mathrm{rel}} B^3/12.
$$

The hoop tension T [N] is the width integral of the reference hoop resultant across the belt (the code uses reference segment lengths and two halves). Mass and inertia use reference laminate/tread volumes at inflated radii; construction may supply non-tyre unsprung mass/inertia in addition.

### 3.5 Contact meridian and why it is needed

[natural/contact.rs](src/pneumos/natural/contact.rs), `contact_meridian_at_spin` reflects the half-section to a bead-to-bead mesh. It builds a fully bead-constrained radial/axial tangent from the prestressed potential and material segment data. The reference and inflated radii/positions, A entries, thickness and areal mass are passed to the Fourier shell assembly in [orma/projection/modal.rs](src/pneumos/orma/projection/modal.rs). A crown polynomial by itself provides a geometric gap but not these stiffness or prestress data.

The same construction tangent is reused by Tiber (shear/yaw and optional longitudinal compliance), Orma (normal strip influence, roll and flattening) and the optional Altus shell reference. These are **different load/readout projections** of a common local elastic model, not identical runtime stiffnesses.


## 4. Altus — vertical force and loaded radius

Altus deliberately does not solve longitudinal slip or choose contact patch width. It accepts the road/geometry compression and publishes the force transmitted along the road normal.

### 4.1 Loaded radius and road enveloping

In [Chassis::road_kinematics](src/chassis.rs), evaluate the effective road plane at the current hub coordinates:

$$
h=z_{\mathrm{hub}}-z_{\mathrm{ground,eff}} .
$$

The ground rise includes the effective plane's position and motion gradients and, for the internally enveloped surface, the wheel-heading derivative times yaw rate. The relative hub velocity is projected onto the road tangents in [world/contact.rs](src/world/contact.rs). If a road normal is available, construct the lateral tangent by projecting the actual wheel axle onto the road, normalise it and take its cross product with the normal to obtain the rolling tangent. Tangential velocities and the 3D force reaction use the **same** basis:

$$
u=\mathbf v_{\mathrm{hub}}\cdot\mathbf e_x,\qquad
v=\mathbf v_{\mathrm{hub}}\cdot\mathbf e_y,\qquad
\mathbf F=F_x\mathbf e_x+F_y\mathbf e_y+F_z\mathbf n.
$$

The contact camber is the angle from the axle to the plane. Legacy externally supplied planes keep their legacy force convention.

[World](src/world.rs) allows external planes, point and tandem-cam 1D roads, and point/tandem-cam 3D surfaces. Cam geometry uses longitudinal semi-axis a_e, height b_e, superellipse order and spacing s. Default ellipse tip curvature is R, since b_e = a_e²/R. The cam array supplies effective road height, gradients and orientation; it does not add another vertical spring or directly change friction. See [road/](src/world/road/) for the enveloping algorithms. Bump response follows from the altered height and road-relative velocities, then the normal force, then the patch and brush.

### 4.2 Spring and damper

[altus.rs](src/pneumos/altus.rs), `AltusSpring::elastic_response`, `Altus::evaluate`, `Altus::damped_force`.

For the default law, with spring constant k_z [N/m], damping c_z [N s/m], and upward relative velocities:

$$
d_z=R-h,\qquad
\dot d_z=-(w+w_{\mathrm{corner}}-\dot z_{\mathrm{ground,eff}})
$$

$$
F_{\mathrm{el}}=m_{k_z} k_z d_z,\qquad
F_{\mathrm{raw}}=F_{\mathrm{el}}+c_z\dot d_z
$$

The global vertical modifier m_kz multiplies the elastic force only. The bus `k_z` is the scaled nominal spring setting, not necessarily the tangent of the nonlinear shell law.

No force acts for nonpositive compression or raw compressive load. Otherwise the actual code applies these regularisations:

$$
F_z=\frac{F_{\mathrm{raw}}^2}{\sqrt{F_{\mathrm{raw}}^2+\epsilon_F^2}}
    \frac{d_z^2}{d_z^2+\epsilon_d^2},
\qquad \epsilon_F=10^{-6}\ \mathrm{N},\quad
\epsilon_d=\frac{\epsilon_F}{\max(k_z,1\ \mathrm{N/m})}.
$$

These are numerical lift-off ramps, not contact mechanics. `d_z`, `d_z_dot`, `contact` and `f_z` are written to the bus. The `contact` flag is based on positive compression. Note that the **footprint depth** subsequently solved by Orma is not d_z.

### 4.3 Construction-derived normal laws

The default typed Forma strategy is `AltusConfigured`, with corner key `loaded_radius_model`. It accepts:

| Selector | Physics / calculation |
|---|---|
| `spring` | Linear rate above |
| `shell` | Finite-geometry, pressure-loaded bead-fixed shell normal contact, sampled offline during parametrisation |
| `shell_linear` | Prestressed linear shell unilateral contact, fitted at parametrisation |
| `shell_direct` | Reference linear contact active-set solve at runtime (diagnostic cost) |

Typed `AltusShell` forces the finite-shell implementation; typed `AltusSpring` requires spring. Shell fits require a natural construction. For the cambered tyre the shell normal law is fitted upright and evaluates upright-equivalent height h/cos(gamma). It does not change the bus R used for slip.

[altus/normal_contact.rs](src/pneumos/altus/normal_contact.rs), `NormalContact::new` / `response`, builds a normal compliance matrix C [m/N] from 96 circumferential modes on reflected normal contact stations. For positive approach d, let g_free be the initial clearance of each station. Unilateral contact of a flat rigid road on the linear tangent solves

$$
\mathbf g=\mathbf g_{\mathrm{free}}+\mathbf C\mathbf f-d\mathbf 1,\qquad
\mathbf g\ge 0,\quad \mathbf f\ge 0,\quad f_i g_i=0 .
$$

An active-set solve selects the compressed stations. On a fixed active set A,

$$
F_z=\mathbf 1^T\mathbf f_A,\qquad
\frac{dF_z}{dd}=\mathbf 1^T\mathbf C_{AA}^{-1}\mathbf 1 .
$$

[altus/finite.rs](src/pneumos/altus/finite.rs) is the finite reference, with 24 Fourier modes, 65 angular quadrature points and 33 road stations. It solves load-controlled normal contact by minimising nonlinear elastic/pressure/rotational energy with unilateral road constraints, using a tangent-whitened modal variable representation. It is used to make reference force/compression samples; it is not the normal runtime brush footprint solver.

### 4.4 Fitted force law and interpolating pressure/spin

[altus/shell.rs](src/pneumos/altus/shell.rs), `ShellLoadedRadius::build` / `evaluate` and `ShellLaw::force`. Six independent initialisation cases span three reference pressure levels and two spin speeds (0 and 260 rad/s). Pressure step is 25% for the finite model and 35% for the linear models. The finite samples span 500–9000 N; the linear fit samples 49 approaches through 40 mm.

Construct a six-coefficient Chebyshev representation in normalised compression x = d/d_max:

$$
F_{\mathrm{el}}(d)=x\sum_{n=0}^{5}c_n T_n(2x-1),\qquad
T_0=1,\quad T_1=z,\quad T_n=2zT_{n-1}-T_{n-2}.
$$

The coefficients c_n [N] multiply exact known basis functions; the explicit factor x ensures zero load at zero compression. The fit is performed only once. Beyond its last compression extend with the endpoint tangent

$$
K_{\mathrm{end}}=\frac{1}{d_{\max}}\sum_n(1+2n^2)c_n .
$$

Pressure interpolation uses the quadratic Lagrange weights on q = (p/p0 - 1)/step:

$$
w_-=\tfrac12 q(q-1),\qquad w_0=1-q^2,\qquad w_+=\tfrac12 q(q+1).
$$

Combine with weights (1-s,s) in s = omega²/omega_max². The coordinates are smoothly saturated around the sampled interval; see `saturate_unit`. Interpolate the radius and force values, then use the common damper and unilateral law. This is a surrogate of the finite shell, not a new nonlinear FE solve at each vehicle step. The optional shell_direct path is the exception that solves the linear contact response online.

## 5. Orma — footprint and normal pressure

The geometric patch is chosen **after** Fz is known. The normal stress distribution and dimensions need not be inferred from the Altus compression alone. The main concepts are `ContactPatch` (historical alias Orma), `OrmaShell`, `OrmaCrown` and `ContactPassage`; see [orma.rs](src/pneumos/orma.rs), [orma/variants.rs](src/pneumos/orma/variants.rs) and [orma/footprint.rs](src/pneumos/orma/footprint.rs).

### 5.1 Geometry: crown gap, support and chords

Write B for tread width, b=B/2, alpha_c for the signed road-relative camber gamma, and h_c for crown drop from the unloaded centre (not loaded radius). With the hexic from section 3, camber and shear-induced shell roll slope rho_s, [SectionPatch::crown_terms](src/pneumos/orma/tensioned_ring.rs) evaluates

$$
g(y)=\cos\gamma\,h_c(y)+y(\sin\gamma+\rho_s),\qquad
d_i=d_{\mathrm{patch}}-g(y).
$$

The derivative and second derivative are analytic hexic derivatives. First locate the minimum of g by solving g'=0 or selecting the shoulder; then the left/right active edges satisfy g(y)=d_patch, clipped to the material tread [-b,b]. The geometric small-chord approximation uses longitudinal normal curvature kappa_r = cos(gamma)/R:

$$
L(y)=2\sqrt{\frac{2d_i}{\kappa_r}},\qquad d_i>0 .
$$

For d_i <= 0, L=0. When road area projection is selected, the material-to-road width Jacobian is

$$
J_y=\max(\cos\gamma-\sin\gamma\,h_c'(y),0).
$$

The geometric road-plane area integrates L(y)J_y across the active interval. The projected rib width and average chord are generated using the normal quadrature; do not interpret each rectangle as an exact polygon of the continuous support. The rib stores a centre y, width b_i, full length L_i and normal force F_i.

### 5.2 Normal reaction laws (choose one)

[orma/strategy.rs](src/pneumos/orma/strategy.rs), `FootprintChoice::from_setup`, resolves geometry and pressure-projection choices at initialisation, with explicit rejection rules. [orma/tensioned_ring/normal_law.rs](src/pneumos/orma/tensioned_ring/normal_law.rs) contains the physical line loads, separated from the footprint assembly and root solver. These alternatives are not simultaneous springs.

**Membrane.** Pressure softness p_eps = 1 Pa keeps the load area finite:

$$
p_m=\sqrt{p^2+p_\epsilon^2},\qquad A_{\mathrm{membrane}}=F_z/p_m .
$$

For the basic geometric legacy tyre this area maps to width and length using `AreaMap` in [orma/profile.rs](src/pneumos/orma/profile.rs), an initialised dimensionless geometry interpolation. The construction membrane instead integrates the cambered chord and, optionally, casing or CLT support. For the geometric membrane with additional radial material support k_c [Pa/m], load per material/road width [N/m] is

$$
f_z(y)=L(y)\left(p_m+\frac{2}{3}k_c d_i\right),\qquad
\frac{\partial f_z}{\partial d_i}=L(y)\left(\frac{p_m}{2d_i}+k_c\right).
$$

The 2/3 comes from integrating the parabolic indentation through the chord. The reaction includes casing **material** support derived from the relaxed natural tangent, optionally `membrane_extra_normal_foundation`. The code also permits a pure pressure membrane (k_c=0). This normal law selects the footprint. Later projection determines how the integrated load is distributed.

**Free-arc tensioned ring.** Circumferential tension per unit width T' [N/m] combines gauge pressure support and belt centrifugal loading. Natural coefficients come from the inflated section; prescribed geometry uses pR. Let m_A be areal belt mass and k_c the radial foundation per area.

$$
T'=p\,t_p+m_A(\omega R)^2,\quad
\lambda=\sqrt{k_c/T'},\quad
d_i=\kappa_r a\left(\frac a2+
       \frac{1}{\lambda\tanh(\lambda(\pi R-a))}\right).
$$

Here a=L/2, t_p [m] is tension per pressure per width. The equation matches the flat road chord to the tension-dominated periodic free arc, with slope and displacement continuity. `section` makes a stable positive starting estimate and performs eight guarded Newton corrections. The mean stress and line load are

$$
\bar p_i=T'\kappa_r+k_c(d_i-\kappa_r a^2/6),\qquad
f_z(y)=2a\bar p_i .
$$

**Load-closed ring.** It uses the *geometric* chord, but replaces p_m with T' kappa_r in the membrane line-load equation. It is not the free-arc boundary condition. Both are experimental options; if both flags are set, free-arc wins.

**CLT bending correction.** Uses geometric chord, p_m and a regularised finite edge reaction. Let D be hoop bending rigidity per width [N m], and ell = sqrt(D/T') the edge length [m].

$$
t=L/\ell,\qquad
f_z(y)=p_m L + \frac{D\kappa_r}{2\ell}
       \left[1-e^{-t}\left(1+t+t^2/2\right)\right].
$$

The small-t series avoids cancellation at lift-off. This is a reduced edge correction, not a new full elastic shell contact solution.

**Spin and geometry.** In `ConstructionFootprintSupport::new` a second unloaded equilibrium at 40 rad/s provides spin² secants for radius, half width, crown and (where selected) casing material support. `build_section` applies them locally to the Orma geometry. The bus unloaded slip radius is still the reference R. Natural ring tension has an explicit centrifugal term; laminate shell matrices generally remain reference-pressure/zero-spin matrices unless the relevant live option is selected.

### 5.3 Force closure and rib quadrature

Let d be trial patch depth; integrate the selected line reaction over the active lateral span, including the area projection where applicable:

$$
\mathcal F(d)=\int_{y_l(d)}^{y_r(d)} f_z(d-g(y)) J_y\,dy,\qquad
\mathcal F(d)=F_z .
$$

The patch solver brackets the scalar root and calculates the support edges. `solve_footprint` and `implicit_ribs` in [tensioned_ring.rs](src/pneumos/orma/tensioned_ring.rs) and `geometric_depth` and `geometric_load` in [tensioned_ring/solver.rs](src/pneumos/orma/tensioned_ring/solver.rs) share the accepted primal quadrature, form corrected load/geometry derivatives, then normalise the rib resultant. AD is not the derivative of an arbitrary number of root iterations. The contact depth and active edge sensitivities follow the residual equations where smooth. For nonpositive load the footprint is empty. Published length, width, area and depth describe this solution.

The final representation is

$$
A_i=b_i L_i,\qquad A=\sum_i A_i,\qquad
\sum_i F_i=F_z,\qquad \overline p_i=F_i/A_i .
$$

A legacy width taper, when supported, multiplies the line load by (L/L_peak)^(2*taper). Its value is normally zero. Arcus/Corona's `OrmaCrown` directly uses the cambered prescribed crown and membrane plus a scalar `crown_normal_foundation`, with projected road area; they do not enable the full shell correction.

**Shoulder-refined mesh.** [lateral_mesh.rs](src/pneumos/orma/lateral_mesh.rs), `LateralMesh::new` maps uniform fractions t_j=j/N to moving footprint boundaries:

$$
f(t)=(1-s)t+s(1-\cos(\pi t))/2,\qquad 0\le s\le1 .
$$

This allocates more ribs near each active edge. The code constructs exactly mirrored pairs and conservative linear pressure hats. The integral of each hat is distributed among left/self/right cells; the columns sum to one. `rib_shoulder_refinement` currently requires projected shell contact. `nrows` controls lateral discretisation; `nnodes_x` is the separate longitudinal brush discretisation.

**Shoulder regularisation.** `edge_depth` in the solver replaces the hard clipping of footprint edge onset near depth equal to shoulder clearance by a narrow, configurable polynomial transition of half-width e [m]. Within delta in [-e,e] with t=(delta+e)/(2e), the clipped effective depth is

$$
d_{\mathrm{edge}}=d-2e\,t^3(1-t/2).
$$

Its derivative smoothly passes from one to zero. The local reaction uses actual depth; only a narrow support sliver is modified. Default e=0; the full-spin diagnostic case uses 0.0003 m.

### 5.4 Normal pressure projection from the shell

The baseline scalar footprint is fast but cannot independently predict the structural pressure distribution. [orma/projection/modal.rs](src/pneumos/orma/projection/modal.rs) builds the **same bead-fixed 3-channel tangent** that Tiber uses (section 6.5). Under a unit radial, axial or hoop load averaged over a material strip:

$$
\mathbf C_{ij,n}=w_n \mathbf B_i^T\mathbf K_n^{-1}\mathbf B_j,\qquad
w_0=\frac{1}{2\pi},\quad w_{n>0}=\frac{1}{\pi}.
$$

The 3×3 blocks have displacement per force [m/N]. The zero mode for strip contact has only radial and axial channels; each nonzero mode uses all three. At parametrisation `strip_compliance` factors each tangent once with fixed beads, solves each source strip/channel and averages the receiver strip endpoints. `ShellProjection::new` condenses the strip blocks, and optionally constructs the chord basis and roll spectra. No dense shell solve is required in normal projected runtime.

`ShellProjection::distribute` projects the 3D response onto road normal, integrates along both longitudinal chords and across finite width. This forms the rib compliance C and relative clearance g. For road-area membrane geometry, inflation supports a baseline

$$
F_i^{(0)}=p_m A_i,\qquad
F_{\mathrm{res}}=F_z-\sum_i F_i^{(0)}.
$$

If mean pressure is at/below the pressure baseline or the residual is negligible, distribute via mean pressure and return. Otherwise only the **structural residual** is redistributed by nonnegative coefficients. In other footprint configurations the same constrained problem distributes the whole applicable force.

With F the vector of nonnegative residual load coefficients in N (in a conservative hat basis when refined), minimise complementary energy [J]:

$$
\min_{\mathbf F\ge 0,\;\mathbf 1^T\mathbf F=F_{\mathrm{res}}}
 \left(\tfrac12\mathbf F^T\mathbf C\mathbf F+\mathbf g^T\mathbf F\right).
$$

The active set solves the equality-constrained compliance equations, changes support if a coefficient becomes inadmissible, and restores exact resultant. For an unchanged active set:

$$
\mathbf C_{AA}\mathbf F_A+\mathbf g_A=\lambda\mathbf1,\qquad
\mathbf1^T\mathbf F_A=F_{\mathrm{res}} .
$$

The two independent right-hand sides of the positive factorisation eliminate the multiplier. `equilibrium`, `contact_equilibrium`, `implicit_loads` and `implicit_contact` are the hard-contact routines in [projection.rs](src/pneumos/orma/projection.rs). Active-set changes can make derivatives discontinuous, even when AD is correct within each regime.

**Smooth residual-pressure option.** [projection/pressure_equilibrium.rs](src/pneumos/orma/projection/pressure_equilibrium.rs), `smooth_residual_loads`. With mean diagonal compliance c_ref, normalized residual weights w_i, relative gap and pressure-smoothing strength s:

$$
\bar{\mathbf C}=\mathbf C/c_{\mathrm{ref}}+\epsilon I,\quad
\bar{\mathbf g}=(\mathbf g-g_0\mathbf 1)/(F_{\mathrm{res}}c_{\mathrm{ref}}),
\quad\beta=(s/N)^2 .
$$

$$
\min_{\sum w_i=1,\;w_i>0}
\left(\tfrac12\mathbf w^T\bar{\mathbf C}\mathbf w+
      \bar{\mathbf g}^T\mathbf w-\beta\sum_i\log w_i\right).
$$

$$
\bar{\mathbf C}\mathbf w+\bar{\mathbf g}-\beta/\mathbf w
   =\lambda\mathbf 1,\qquad
\mathbf H=\bar{\mathbf C}+\mathrm{diag}(\beta/w_i^2).
$$

Division is componentwise. The dimensionless ridge is 1e-10. A hard-problem-informed positive predictor and line-searched constrained Newton solve establish the primal response. For primitive first-order AD, linearise the KKT residual with sum(dw)=0; for nested scalars, lift the primal weights and use three generic Newton corrections. Inflate the weights by F_res and add the original membrane baseline. This changes the distribution but **not** the prescribed resultant. With smoothing=0 request the exact active-set model. Smoothing is a modelling/numerical approximation, not measured pressure.

### 5.5 Performance and alternative coupled contact

| Module | Purpose |
|---|---|
| [projection/kernel.rs](src/pneumos/orma/projection/kernel.rs) | Longitudinal harmonic transform and derivative |
| [projection/contracted.rs](src/pneumos/orma/projection/contracted.rs) | Reduce strip blocks to chord-to-chord normal compliance |
| [projection/chord_basis.rs](src/pneumos/orma/projection/chord_basis.rs) | Initialisation-time compressed chord basis, small online contractions |
| [projection/table.rs](src/pneumos/orma/projection/table.rs) | Optional tabulated shell contact kernel |
| [projection/width_basis.rs](src/pneumos/orma/projection/width_basis.rs) | Integrate continuous width hats/moments on a finite rib |
| [projection/matrix.rs](src/pneumos/orma/projection/matrix.rs) | Small dense active-set factorisation |
| [orma/remap.rs](src/pneumos/orma/remap.rs) | Transfer/reconstruct continuous pressure profiles conservatively |
| [projection/reduced.rs](src/pneumos/orma/projection/reduced.rs) | Experimental coupled shell reduced contact support |

The primary compressed pressure representation uses fixed basis coefficients, not a fresh runtime fitting procedure. Exact/direct kernel calculation is available for comparison and the code blends to it where the compressed representation is not appropriate. A table option is separate. Inspect `chord_compliance_direct` / `chord_compliance_first_order` and the selection in `distribute` when auditing AD. The optional `use_coupled_shell_contact` uses a reduced shell contact calculation rather than the ordinary fixed-footprint redistribution. It demands natural construction, 4–16 ribs and no competing ring/taper law. It is **not** the default path in setup_01.

### 5.6 Longitudinal pressure and membrane-only diagnostic

[orma/pressure.rs](src/pneumos/orma/pressure.rs), `LongitudinalPressure`. For a rib x/a_i = xi in [-1,1], n_p = longitudinal pressure exponent (clamped to at least 2):

$$
\phi(\xi)=(1+1/n_p)(1-|\xi|^{n_p}),\qquad
p_i(x)=\overline p_i\phi(x/a_i).
$$

$$
\frac12\int_{-1}^{1}\phi(\xi)\,d\xi=1,\qquad
\phi(0)=1+1/n_p .
$$

Brush panels use the exact cell-average, not centre-point pressure. The antiderivative of |xi|^n is xi |xi|^n/(n+1). Special polynomial formulas for n=2 and n=4 avoid dividing nearly equal powers. Uniform panels precompute these factors. Some ring/coupled laws have resolved pressure profiles; the brush calls `resolved_node_pressure` first and only falls back to `panel_pressure` with the exponent shape. Those alternatives still preserve load.

**Uniform membrane pressure** (`use_uniform_membrane_pressure`) sets after geometry integration:

$$
\overline p_i=F_z/\sum A_i,\qquad F_i=\overline p_i A_i .
$$

All ribs have the same *mean* pressure; the longitudinal profile remains. It preserves the existing footprint, casing/roll, normal-load flattening and unloaded radius; it is not the same as disabling the entire construction shell. It requires a construction membrane footprint and uncoupled projected shell strategy. This switch is valuable for isolating redistribution from the underlying geometry/transport.

### 5.7 Shear-induced belt roll and pressure centre

[orma/variants.rs](src/pneumos/orma/variants.rs), `deform_roll`; [projection/roll.rs](src/pneumos/orma/projection/roll.rs), `RollInfluence` / `pressure_weighted_roll`.

Linear shell displacement responses are projected onto the cross-tread road-normal slope by a first-moment readout, schematically

$$
\rho=\frac{\int y\,w_\mathrm{normal}(y)\,dy}{\int y^2\,dy}.
$$

The discrete strip quadrature and trigonometric kernel account for radial/axial channels and camber. Project the influence of the nominal rib loads onto this slope for unit lateral-versus-normal loading. With the limited current carcass lateral resultant F_roll from Limen, the added gap slope is

$$
\rho_s=\rho_{\mathrm{lateral,nominal}}\frac{F_{\mathrm{roll}}}{F_z}.
$$

This is a pressure-shaped approximation to the shear load, not a predicted brush-force distribution. Re-solve contact with the changed slope and actual Fz; calculate the total roll diagnostic by adding the normal-pressure-induced readout on the final footprint. The normal/roll response uses continuous finite-rib width weights. Tangent lift uses derivatives of the spectral/chord weights; the nominal cache is used only for exact-key ordinary f64 calls, not AD.

The nominal contact passage is reused and the unrolled length is frozen for the longitudinal stiffness. Normal-load flattening is computed from that **nominal passage before roll** and subsequently sampled on the final ribs (section 7); do not feed shear roll back into the normal-load tangent. In the ordinary roll-enabled preparation the nominal pressure is the membrane closure; shell pressure is projected once on the final geometry in the force stage. Without that deferred projection the passed nominal field uses the selected nominal pressure solution.

The final pressure centre is load-weighted in material coordinates, then converted to the road frame ([pressure_centre](src/pneumos/orma.rs)):

$$
y_m=\frac{\sum_i y_i F_i}{F_z},\qquad
y_{\mathrm{cp}}=d_y+\frac{y_m+\max(h,0)\sin\gamma}{\cos\gamma}.
$$

This centre contributes to Mx. A lateral offset or camber can produce Mx without a nonzero Fy. The final output normal resultant remains that provided by Altus.


## 6. Tiber — structural model, in depth

Tiber has two distinct responsibilities:

- Convert the three internal carcass states to instantaneous forces/moment and compute their rates towards brush targets.
- Compute the spatial belt displacement caused by those loads, so the brush samples the correct material velocity and force arms.

Tiber's state force is **not** obtained by integrating the tread shear stress; Stria does that. Tiber does not predict the equilibrium brush force or perform a second brush pass.

### 6.1 Source map and reading order

| File / type | Responsibility |
|---|---|
| [tiber.rs](src/pneumos/tiber.rs) — `Tiber` | Cached model, state stiffness, force and profile assembly |
| [tiber/configuration.rs](src/pneumos/tiber/configuration.rs) | Setup, natural construction, initialisation and modal-compliance condensation |
| [tiber/variants.rs](src/pneumos/tiber/variants.rs) — `TiberModel` | Bus-facing interface; Forma/legacy, Arcus, Corona |
| [tiber/fourier.rs](src/pneumos/tiber/fourier.rs) — `RingCompliance` | Lateral-force and yaw compliance of beam or condensed shell |
| [tiber/fourier.rs](src/pneumos/tiber/fourier.rs) — `LaminateShear` | Reference compliance, optional live pressure/spin sensitivities, width modes |
| [tiber/fourier.rs](src/pneumos/tiber/fourier.rs) — `FourierBending` | Load-dependent displacement, rotation and warp |
| [orma/projection/modal.rs](src/pneumos/orma/projection/modal.rs) | Common prestressed shell tangent and load/readout bases |
| [tiber/longitudinal.rs](src/pneumos/tiber/longitudinal.rs) — `LongitudinalCompliance` | Effective horizontal ground-level Fx spring |
| [tiber/longitudinal.rs](src/pneumos/tiber/longitudinal.rs) — `LongitudinalBelt` | Spatial circumferential strain due to Fx |
| [tiber/passage.rs](src/pneumos/tiber/passage.rs) — `BeltPassage` | Fast evaluation of the harmonics on the chord for Stria |
| [tiber/dynamics.rs](src/pneumos/tiber/dynamics.rs) — `RelaxationModel` | Prescribed/stiffness-derived lengths and first-order state rates |

Start at `TiberModel::prepare` then `profile` in variants.rs; follow these into tiber.rs, which invokes the Fourier and longitudinal modules. Next follow `BeltProfile` into `Stria::passage` and `evaluate_ribs`. The passage optimisation is only a fast numerical representation of the physical harmonics.

### 6.2 State, parameters and prepared objects

The internal states and derivatives live in `TyreData`, not in `Tiber`. Each evaluation receives current q = (dx,dy,dtheta). Tiber contains constant setup parameters, reference shell coefficients and calibration multipliers. A generic `RingCompliance<V>` is produced from the current R, pressure, spin, etc., and reused within the evaluation. Its centre [m/N] and rotation [rad/(N m)] are scalar readouts; arrays describe spatial compliance. `FourierBending<V>` then stores amplitudes already multiplied by current Fy and Mpsi. `BeltProfile<V>` adds geometric camber/ply steer, effective moment centre and axial-strain data.

| Symbol | Bus / implementation | Unit |
|---|---|---|
| K_x | `k_longitudinal` | N/m |
| K_y | `k_lateral_effective` | N/m |
| K_psi | `k_torsional` | N m/rad |
| K_y0 | Tiber `k_lateral`, legacy nominal zero-pressure intercept | N/m |
| T | `belt_tension` result, whole belt hoop tension | N |
| EA | `belt_axial_rigidity` | N |
| EI | `belt_bending_rigidity`, lateral in-plane bending | N m² |
| H | Ring centre compliance | m/N |
| J_c | Translation-yaw cross compliance | rad/N = m/(N m) |
| L_psi | Rotation compliance | rad/(N m) |
| a | Contact half-length (nominal or final, as specified) | m |
| b | Half-width (tread or footprint, as specified) | m |

The three stiffness modifiers are distinct. `tyres.modifiers.k_lat` scales effective translation stiffness inverse of H; `k_tors` scales inverse yaw compliance; `k_bend` inversely scales the spatial Fy response independently of state stiffness. The bus field k_lateral is legacy: on some paths it is nominal, on shell/Arcus/Corona effective. Always use k_lateral_effective for the state; this is not Cfy [N/rad].

`Tiber::parametrise` in [tiber/configuration.rs](src/pneumos/tiber/configuration.rs) clears previous reference caches, calls `passage::initialise`, reads corner/shared strategy keys and records prescribed lengths. `CornerSetup` in [corner_setup.rs](src/pneumos/corner_setup.rs) owns key resolution. Setup-less default values can differ from omitted JSON defaults (notably relaxation lengths).

### 6.3 Equivalent rigidity, pressure and tension

The prescribed nominal spring law is affine in nonnegative gauge pressure:

$$
K_{\mathrm{nom}}(p)=K_0+p K_1 .
$$

K0 [N/m], K1 [N/(m Pa)]. `longitudinal_foundation` specifically denotes the annular casing stiffness, not the ground-level Fourier shell stiffness.

For total belt thickness t_b, width B, effective hoop modulus E and correction factors f_EA and f_EI:

$$
EA=f_{EA}E t_b B,\qquad I_y=t_b B^3/12,\qquad EI=f_{EI} E I_y .
$$

This is in-plane bending (width cubed). Radial rigidity exported through `BeltProperties` to Thermos is E B t_b³/12 [N m²]. Do not interchange them. Construction specifies thickness *per ply*.

$$
m_\ell=\rho_b B t_b,\qquad T=p t_p+m_\ell(\omega R)^2 .
$$

For legacy/prescribed geometry, t_p=RB [m²]. For natural construction t_p=T_ref/p_ref; `belt_tension` uses that ratio and a live centrifugal term. Scalar tension enters the beam; the condensed shell already embeds prestress and does not add this tension again.

`use_natural_section` overwrites the equivalent belt properties: B from NaturalSection, t_b=2 times ply thickness, E=section EA/(B t_b), EA and strain scales become one, density from construction. The annular spring is the two-sidewall condensed value and its pressure slope becomes zero. The legacy nominal lateral spring is constructed from the condensed foundation using

$$
K_{\mathrm{lat,nom}}=8EI(k_f/(4EI))^{3/4}.
$$

This is only a conversion to pass the same foundation into the old periodic beam. If laminate shear is active it is not the physical shell state stiffness. The corner factor `construction.belt.bending_rigidity_factor` (or optional warp-specific factor) in (0,1] modifies equivalent beam EI; the full modal tangent is built from the laminate, not that scalar factor. Forma requires a contact meridian; historical configured construction can opt out of laminate shear. The shared `longitudinal_stiffness_model` selects annular or Fourier shell; width warp and live shear are independent switches.

### 6.4 The periodic beam (legacy and Arcus)

The small-deflection Euler–Bernoulli beam wraps around circumference P=2 pi R on a distributed casing foundation k_f [N/m²], with hoop tension T [N] and in-plane EI [N m²]. The coordinate x is arc length [m]. Its equation and elastic potential are

$$
EIY''''-TY''+k_fY=q_y(x)
$$

$$
\Pi_b=\frac12\int_0^P[EI(Y'')^2+T(Y')^2+k_fY^2]dx
-\int_0^P q_yY\,dx .
$$

q_y is force per arc length [N/m]. Apply periodic boundary conditions. A centred point Fy has uniform coefficient 1/P and cosine harmonics 2/P. A centred couple Mpsi has an odd forcing distribution, with virtual work Mpsi Y'(0). For k_n=n/R:

$$
D_n=k_f+Tk_n^2+EI k_n^4,\qquad C_0=\frac1{Pk_f},\quad C_n=\frac2{PD_n}.
$$

C_n [m/N] is modal compliance. The centre and angular readouts in the implemented truncation are

$$
H=C_0+\sum_{n=1}^{24}C_n,\qquad
L_\psi=\sum_{n=1}^{64} C_n k_n^2 .
$$

The force and moment harmonics have distinct fixed orders (`HARMONICS=24`, `MOMENT_HARMONICS=64`) because rotation needs higher spatial frequencies. Uniform translation contributes to state stiffness but not relative bending. The displacement **relative to the state at x=0**:

$$
Y_b(x)=F_y\sum_{n=1}^{24}C_n(\cos k_nx-1)
     +M_\psi\sum_{n=1}^{64}C_n k_n\sin k_nx .
$$

Fy is even about x=0; yaw is odd. Under positive Fy the relative displacement at a nonzero x is negative; for a point moment Y_b'(0)=Mpsi L_psi. `RingCompliance::from_foundation` in [fourier.rs](src/pneumos/tiber/fourier.rs) is the direct implementation:

```rust
// Meaningful operations, guards and generic types abbreviated:
let k = (n as f64) / radius;
let cn = 2.0 / (length * (foundation + tension*k*k + rigidity*k.powi(4)));
// modes: cn; moment_modes: cn*k
// centre += cn (first 24); rotation += cn*k*k (all 64)
```

The code uses regularised inverse radius, nonnegative tension and one array construction. `RingCompliance::new` converts nominal infinite-beam stiffness K to a foundation for the legacy path:

$$
\lambda_b=(K/(8EI))^{1/3},\qquad k_f=K\lambda_b/2 .
$$

Arcus supplies k_f directly via `flexural_ring`, with `rotation_follows_slope` true: crown rotation is the beam slope, its gradient is curvature. The legacy beam path does not automatically add that rotation-gradient channel. `distribute_moment` is a no-op for beam variants; their moment is a point couple, not the shell's finite-chord distribution.

$$
K_y=m_{\mathrm{lat}}/H,\qquad K_\psi=m_{\mathrm{tors}}/L_\psi,\qquad
F_y=K_y d_y,\qquad M_\psi=K_\psi d_\psi .
$$

The spatial bending calculation uses calibrated F_y*=Fy/modifier_k_bend and Mpsi*=Mpsi/modifier_k_tors. Changing the state stiffness and changing spatial compliance are therefore distinct.

### 6.5 From natural construction to bead-fixed Fourier shell

Forma's elastic belt is **not** just the beam with higher EI. Shear, axial stretch and independent cross-section rotation arise from the full meridional structure with fixed beads. These equations underpin Tiber, Orma and flattening.

#### 6.5.1 Phase and discretisation

For a meridian node with radius r_j, axial position y_j, radial w, axial v and hoop u displacements [m], the selected real phase for phi=x/R is

$$
w_j(\phi)=w_{j,n}\cos(n\phi),\quad
v_j(\phi)=v_{j,n}\cos(n\phi),\quad
u_j(\phi)=-u_{j,n}\sin(n\phi).
$$

The orthogonal phase follows by rotating the real basis. The signs of the cross terms depend on this choice. In lateral shear, even axial force generates even lateral translation; yaw gives odd lateral translation and hoop displacement proportional to -y for positive rotation. Longitudinal horizontal excitation has radial sine and azimuthal cosine components.

One harmonic's DOF vector is ordered per node [radial, axial, azimuthal]. Beads are fixed (eliminated from free rows/columns). Meridian interpolation is linear on segments; the circumferential variation is Fourier. The uniform strip normal mode uses only the radial/axial axisymmetric tangent. The shear condensation includes a uniform three-channel solve, because uniform azimuthal twist is physical in the rotated phase.

This is energy-based modal reduction, equivalent to Galerkin projection of the chosen linearised equilibrium. The meridian is a discretised shell, the circumference Fourier. It is not a force-curve fit.

#### 6.5.2 Modal stiffness assembly — detailed code translation

Read `modal_stiffness` in [orma/projection/modal.rs](src/pneumos/orma/projection/modal.rs). It first embeds the radial/axial prestressed meridional Hessian (`section.tangent`) in a larger 3-channel matrix. Then it adds *only* the incremental circumferential terms; the meridional terms must not be counted twice.

For each segment use q_e=(w0,v0,u0,w1,v1,u1); delta-w means w1-w0 and similarly delta-v, delta-u. The reference length and mean radius are l0,r0; current length/mean radius l,r; t_r=delta-r/l and t_y=delta-y/l are components of the current geometry tangent. W=r0 l0 [m²]. Prestress resultants:

$$
N_\theta=A_{11}(r/r_0-1)+A_{12}(l/l_0-1),\qquad
N_s=A_{12}(r/r_0-1)+A_{22}(l/l_0-1).
$$

For a linear functional a(q_e), write a for its coefficient vector. `add_outer(K,a,b,c)` adds c a b^T and `add_cross` adds c(a b^T+b a^T). These are matrix updates in N/m for metre-valued DOFs, not additional applied loads.

The four local strain/difference functionals `dh0`, `dhv`, `dm`, `hoop_difference` are

$$
h_0=\frac{w_0+w_1}{2r_0},\quad
h_u=-\frac{n(u_0+u_1)}{2r_0},\quad
e_s=\frac{t_r\Delta w+t_y\Delta v}{l_0},\quad
h_\Delta=\Delta w-n\Delta u.
$$

The first block of local updates:

$$
\begin{aligned}
\Delta K_e={}&WA_{11}(h_0h_u^T+h_u h_0^T+h_u h_u^T)\\
 &+WA_{12}(e_s h_u^T+h_u e_s^T)\\
 &+\frac{WA_{11}}{12r_0^2}(h_\Delta h_\Delta^T-\Delta w\,\Delta w^T)
   +\frac{r_0N_s}{l}\Delta u\,\Delta u^T .
\end{aligned}
$$

All products are coefficient-vector outer products. The negative term already resides in the meridian tangent. The last term is meridional prestress acting on azimuthal motion.

At each two-point Gauss node xi=(1±1/sqrt(3))/2, linearly interpolate w,v,u and local radius r. The source names `angular_r`, `angular_y`, `shear_strain`, `curvature` and `twist` correspond to

$$
\begin{aligned}
a_r&=n w-u,\qquad a_y=n v,\qquad a_u=w-nu\\
\gamma_{s\theta}&=\Delta u/l+
        [n(t_rw+t_yv)-t_ru]/r\\
\kappa_\theta&=n(t_y a_r-t_r a_y)/r^2\\
\kappa_{s\theta}&=2(t_y h_\Delta-t_r n\Delta v)/(lr).
\end{aligned}
$$

Shear strain is dimensionless; curvature/twist [1/m]. For local total laminate thickness t_b, the update **at each Gauss point** is

$$
\begin{aligned}
\Delta K_{\mathrm{mat}}={}&
 \tfrac W2 A_{66}\gamma_{s\theta}\gamma_{s\theta}^T
 +\frac{W t_b^2}{24}
 \left(A_{11}\kappa_\theta\kappa_\theta^T+
       A_{66}\kappa_{s\theta}\kappa_{s\theta}^T\right)\\
&+\frac{l_0N_\theta}{2r}(a_ra_r^T+a_ya_y^T).
\end{aligned}
$$

This includes shear, hoop bending/twist and geometric stiffness from hoop prestress. Pressure work from the second variation of -pV adds

$$
\begin{aligned}
\Delta K_p={}&-\tfrac12 p\,\Delta y\,uu^T
 +\tfrac12 p n\,\Delta y(wu^T+uw^T)\\
 &+\tfrac14 pn r (u\Delta v^T+\Delta v\,u^T)\\
 &+\tfrac14 pn [(r\Delta u-u\Delta r)v^T+
                v(r\Delta u-u\Delta r)^T] .
\end{aligned}
$$

Delta-r and delta-y here are *geometry* increments. The centrifugal term at nonzero spin uses local reference radius r0,xi, areal mass rho_A, and coefficient

$$
c_\omega=-\tfrac12\omega^2\rho_A r_{0,\xi} l_0,\qquad
\Delta K_\omega=c_\omega(a_ra_r^T+a_ya_y^T+a_ua_u^T-ww^T).
$$

The subtraction avoids double counting the uniform radial rotational term in the meridian Hessian. The two Gauss updates have their integration weights in the coefficients. Finally scatter each 6×6 local matrix into the free global entries, skipping the bead DOFs.

These are the actual terms of the **reduced prestressed tangent**; this is not an arbitrary nonlinear laminate shell with every possible coupling. Pressure changes both geometry and geometric stiffness. Spin is included when the reference calculation asks for it.

#### 6.5.3 Work-conjugate condensation

For each retained n, factor the positive tangent at initialisation. A generalised unit load b excites q_n:

$$
K_n q_n=b,\qquad
C_n=w_n B^T K_n^{-1}B,\qquad
w_n=\begin{cases}1/(2\pi),&n=0\\1/\pi,&n>0.\end{cases}
$$

The readout b^T q is work-conjugate to b. The Fourier normalization is in the cached compliance once. `belt_shear_compliance` returns `BeltShellResponse`: primary translation/rotation, optional width projections, optional radial/azimuthal longitudinal compliance. `strip_compliance` uses local strip averages for pressure and normal flattening instead.

`crown_load_basis` integrates uniform lateral and linear hoop couple duals over the inflated belt, no force at the beads/sidewalls:

$$
b_y:\frac1B\int v(y)\,dy,\qquad
b_\psi:\frac1{I_B}\int y\,u(y)\,dy,\qquad I_B=B^3/12 .
$$

The phase/sign is applied in `from_shell`. This is the width second moment, not the belt material second moment. Nodal integration of the primary basis is exact on linear strips. The 2×2 primary compliance for each harmonic is

$$
C_n=\begin{bmatrix}H_n&J_n\\J_n&L_n\end{bmatrix}.
$$

H_n [m/N], J_n [rad/N], L_n [rad/(N m)]. H_n is translation per force, J_n reciprocal cross-response, L_n rotation per moment. J_n is generally not k_n H_n: the shell is able to shear and rotate independently of mean lateral displacement.

#### 6.5.4 Cached coefficients and positivity

`ShearCoefficients::from_shell` in [fourier.rs](src/pneumos/tiber/fourier.rs) stores uniform H0,L0, and for nonzero modes H_n plus two conditioned quantities:

$$
r_n=J_n/H_n,\qquad \ell_n=L_n-J_n^2/H_n.
$$

The positive Schur complement ell_n represents rotational compliance with translation held fixed. Reconstruct

$$
J_n=r_n H_n,\qquad L_n=\ell_n+r_n^2H_n.
$$

The code asserts positive H_n and ell_n. The representation preserves elastic energy when interpolating live coefficients, unlike varying H,J,L independently. Primary arrays have 64 nonzero entries; width and longitudinal optional projections ask for 24 nonzero entries. `LaminateShear` shares immutable reference data via Arc. Dense stiffness systems are not runtime Tiber states.


### 6.6 Online response of the laminate shell

`RingCompliance::from_shell` in [fourier.rs](src/pneumos/tiber/fourier.rs) uses the cached coefficients and live R. The centre readout H and unwindowed rotational readout L_psi are

$$
H=H_0+\sum_{n=1}^{24}H_n,\qquad
L_{\psi,\mathrm{point}}=L_0+\sum_{n=1}^{64}L_n.
$$

No beam foundation or extra EI enters this path. The force-induced amplitudes are H_n Fy (first 24). The yaw-induced odd translation gain is **negative** cross-compliance -J_n, not C_n k_n as in a beam. `ring_deflection` applies the correction factors before invoking `deflect`.

#### Chord-distributed yaw moment

For a couple uniformly applied over the actual contact interval [-a,a], the transform is

$$
s_n=\operatorname{sinc}(na/R)=\frac{\sin(na/R)}{na/R}.
$$

For the work-conjugate readout (mean rotation over the same chord), apply the window again:

$$
L_\psi(a)=L_0+\sum_{n=1}^{64} L_n s_n^2,\qquad
K_\psi(a)=m_{\mathrm{tors}}/L_\psi(a).
$$

`distribute_moment` modifies the prepared response in place: multiply moment modes, angular-gradient sine and moment-driven width terms by s_n; accumulate readout with s_n². The small-argument sinc Taylor series avoids a 0/0. Call once per prepared profile with the **final** contact half-chord. Fy remains a point-force basis, not windowed with yaw. This is an explicit modelling choice.

Mean centre-relative bending (without width warp):

$$
Y_b(x)=F_y^*\sum_{n=1}^{24}H_n(\cos k_nx-1)
      -M_\psi^*\sum_{n=1}^{64}J_n s_n\sin k_nx.
$$

Stars denote calibrated loads. Independent rotation gradient:

$$
\psi'(x)=F_y^*\sum_{n=1}^{24}k_nJ_n\cos(k_nx)
       -M_\psi^*\sum_{n=1}^{64}k_nL_n s_n\sin(k_nx).
$$

`rotation_at` integrates the modes and adds uniform L0 Mpsi*. Integration of a sine gives -cos/k, so the constant is the mean rotation, not the point-centre value. The chord-average is the work-conjugate readout, not necessarily the slope at x=0.

#### Optional live inflation and centrifugal sensitivity

Without the live option the cached compliance is a reference-pressure and zero-spin tangent. Pressure changes do not re-solve the shell. `use_live_belt_shear` performs three extra shape/tangent solves at initialisation: p0±20% and speed 200 km/h on the reference tyre. `LiveShear::new` stores logarithmic secants of positive H, ell and uniform terms; r_n uses ordinary secants:

$$
z_p=(p-p_0)/(0.2p_0),\qquad z_\omega=\omega^2/\omega_{\mathrm{probe}}^2 .
$$

`coordinates` saturates beyond the probes: for a=|z|>1, e=min(a-1,1), replace magnitude by 1+e(1-e/2) with original sign. This is C1 at the joins. For positive compliance c and conditioned ratio r:

$$
c(p,\omega)=c_0\exp(s_p z_p+s_\omega z_\omega),\qquad
r(p,\omega)=r_0+d_p z_p+d_\omega z_\omega.
$$

s_p = 0.5 log(c_hi/c_lo), s_omega = log(c_spin/c0); d_p,d_omega are ordinary normalized differences. This preserves positivity of the reconstructed blocks. It is a local reference approximation, not live shell reassembly. The option varies the primary response; the longitudinal/normal-load-only matrices are not freshly linearised. Width gains remain reference quantities.

### 6.7 Width warp: more than mean bending

The shell supports nonuniform displacement across its width at the same x. The mean translation and linear rotation miss those shapes. `crown_load_basis` in [modal.rs](src/pneumos/orma/projection/modal.rs) adds two higher-mode duals based on eta=y/b, b=inflated tread half-width:

$$
P_2(\eta)=\tfrac12(3\eta^2-1),\qquad
bP_3(\eta)=\tfrac b2(5\eta^3-3\eta).
$$

P2 has zero width mean; P3 is orthogonal to the linear coordinate. Gauss integration on linear strips uses 5 P2/B for the lateral dual and 14 P3/B² for the hoop dual. The reference response under the two primary load bases provides higher readout w_F,w_M. `WidthShear::new` conditions their response:

$$
g_Y=w_F/H,\qquad g_\psi=\frac{w_M-Jw_F/H}{L-J^2/H}.
$$

This represents higher motion per translation and independent rotation. `from_shell` reconstructs phase-dependent coefficients using primary H,J,ell and these gains. The uniform modes and 24 nonzero harmonics are multiplied by the calibrated loads in `deflect`; moment coefficients receive s_n in `distribute_moment`. Lateral warp W [m] and axial warp Psi [-] yield

$$
D_y^{\mathrm{warp}}(x,y)=P_2(\eta)W(x),\qquad
D_x^{\mathrm{warp}}(x,y)=-bP_3(\eta)\Psi(x).
$$

`WidthWarp::at` evaluates W,W',Psi,Psi'; `width_at` returns extra lateral displacement, lateral slope and positive axial strain addition bP3 Psi'. `warp_displacement` returns the two displacements. The same lateral warp affects motion and force arms. This feature is driven by **Fy and yaw**; it is not normal-load flattening (`7).

### 6.8 Longitudinal effective spring: annular versus Fourier shell

`tyres.longitudinal_stiffness_model` selects `annular` or `fourier_shell` in natural construction. The former uses `longitudinal_foundation` (sidewall annular support, section 3.4).

For the Fourier shell, a horizontal unit traction on the nominal arc [-a,a], averaged uniformly over crown width, excites radial sine and azimuthal cosine modes. `belt_shear_compliance` constructs matching radial and azimuthal duals from the primary width-uniform lateral basis. Factorised modal solves condense [C_rr,C_ru,C_uu] [m/N], including Fourier normalization. At n=0 radial sine is zero while uniform azimuthal shear remains.

For A=a/R [rad] and s_j=sinc(jA), the transforms in [LongitudinalCompliance::stiffness](src/pneumos/tiber/longitudinal.rs) are

$$
b_{r,n}=\tfrac12(s_{n-1}-s_{n+1}),\qquad
b_{u,n}=\tfrac12(s_{n-1}+s_{n+1}).
$$

The transforms follow from projecting the horizontal unit load into radial and hoop directions and multiplying harmonic trigonometric factors. At n=0 b_r=0, b_u=s_1. Use identical force and readout distributions:

$$
C_x=C_{uu,0}s_1^2+
\sum_{n=1}^{24}(C_{rr,n}b_{r,n}^2+
                2C_{ru,n}b_{r,n}b_{u,n}+
                C_{uu,n}b_{u,n}^2),\qquad K_x=1/C_x .
$$

The stiffness is inverse ground-level compliance [N/m]. The code evaluates sinc by series near zero and recurrence elsewhere, and contracts the fixed-size coefficients. No shell solve online.

**No extra series spring.** `publish_spring_stiffnesses` chooses either the ground-level shell or annular stiffness, never the sum. The shell already includes belt extension & casing shear. It reads the **unrolled** chord to prevent the Fx-dependent contact roll from introducing an implicit force/stiffness cycle. It does not overwrite the separate annular parameter of the spatial longitudinal strain law. This distinction is particularly important for longitudinal rate length derived from Kx.

### 6.9 Circumferential strain from longitudinal shear loading

This is different from calculating Kx. The state supplies mean force/displacement; Stria needs how local belt speed changes along the chord. [tiber/longitudinal.rs](src/pneumos/tiber/longitudinal.rs), `LongitudinalBelt` approximates the circumferential displacement of a belt bonded to a distributed casing.

Legacy uniform strand strain:

$$
\epsilon_x^\mathrm{legacy}=f_{\mathrm{strain}}F_x/EA .
$$

The fixed tyre x convention gives local displacement dx-x epsilon_x. For the optional spatial foundation (`use_longitudinal_belt_foundation`), solve the periodic equation

$$
-EA U_x''+k_s U_x=q_x(x),\qquad k_s=K_\mathrm{annular}/P,\quad P=2\pi R .
$$

EA [N], k_s [N/m²]. Use a prescribed normalized traction shape weighted toward trailing edge rather than a second brush pass:

$$
f(t)=\tfrac34(1-t^2)(1-t),\quad t=x/a,\quad q_x(x)=F_x f(x/a)/a,\quad
\int_{-1}^{1}f(t)\,dt=1 .
$$

For forward rolling, the exact cosine and sine transforms are

$$
Q_c(z)=3(\sin z-z\cos z)/z^3,\quad
Q_s(z)=3[(z^2-3)\sin z+3z\cos z]/z^4,\quad z=k_n a.
$$

`traction_harmonics` uses Taylor series when |z|<0.5. A negative rolling direction mirrors the odd load. Differentiating the modal displacement gives strain coefficients

$$
g_n=\frac{2F_x k_n}{K_{\mathrm{annular}}+EA\,P k_n^2},\qquad
e_n=g_n Q_c,\quad o_n=g_n Q_s .
$$

There is no zero strain mode by periodicity. The 48 nonzero harmonics (`MODES`) store [even traction coefficient, odd traction coefficient]. With rolling direction d=±1 the implemented negative displacement gradient and centre-relative displacement are

$$
\epsilon_x(x,d)=\sum_{n=1}^{48}[e_n\sin(k_nx)-d\,o_n\cos(k_nx)]
$$

$$
U_{\mathrm{rel}}(x,d)=\sum_{n=1}^{48}
\frac{e_n(\cos k_nx-1)+d\,o_n\sin k_nx}{k_n}.
$$

Thus -dU_rel/dx=epsilon_x. `LongitudinalBelt::new` receives the annular foundation and EA even when the force-to-state stiffness is Fourier shell. The strain model describes local material speed, not an added compliance in series with Kx; it does not recompute Fx from the displacement profile. The separate normal-load flattening equations describe a response to Fz rather than Fx.

### 6.10 Complete runtime force and profile assembly

Follow the exact sequence in [tiber.rs](src/pneumos/tiber.rs) and [tiber/variants.rs](src/pneumos/tiber/variants.rs):

1. `publish_spring_stiffnesses` publishes nominal Ky and selected Kx.
2. `update_stiffness` prepares `RingCompliance`, inverts centre and provisional yaw readouts, writes effective Ky.
3. `update_carcass` writes Fx=Kx dx and Fy=Ky dy from the **current** states. Returns prepared ring. Orma may modify the footprint using the loads.
4. `TiberModel::profile` calls `distribute_moment` with final chord, publishes Kpsi(a) and invokes `update_contact_profile`.
5. `update_contact_profile` computes elastic moment Mpsi=Kpsi dtheta, calibrated force/moment harmonics and `BeltInput` with final geometry.
6. `belt_profile` assembles the camber/ply steer, optional longitudinal law and effective moment centre; `publish_contact_profile` writes bus diagnostics and Mz. Return `BeltProfile` directly to Stria.

Effective camber is signed common-frame camber plus equivalent conicity. Ply steer psi0 is unloaded constant slope. eps_gamma_x and eps_gamma_y are reductions:

$$
\gamma_e=\gamma+\gamma_{\mathrm{conicity}},\qquad
c_\gamma=(1-\epsilon_{\gamma y})\sin\gamma_e/R_\mathrm{safe}
$$

$$
y_0=-\tfrac12 c_\gamma a^2,\quad y_c=d_y+y_0,\qquad
s_\gamma=(1-\epsilon_{\gamma x})\sin\gamma_e.
$$

a [m] is final half-chord. The centre shift makes quadratic camber geometry at the symmetric edges zero if dy=0. c_gamma [1/m] is geometric curvature, distinct from load curvature. Full spin slip means both epsilons ZERO. The longitudinal camber-induced belt velocity term in Stria is y omega s_gamma; the lateral path includes c_gamma. Do not confuse these reduction parameters with the normal-load-only flattening flags.

`BeltProfile::in_plane_displacement` exposes the decomposition of a crown material point before normal flattening:

$$
Y(x,y)=y_c+\psi_0 x+\tfrac12c_\gamma x^2+Y_b(x)+D_y^\mathrm{warp}(x,y),
$$

$$
X(x,y)=d_x+U_\mathrm{rel}(x,d)-y\psi(x)+D_x^\mathrm{warp}(x,y)
$$

with U_rel=-x epsilon_x for uniform legacy strain. `position` is mean lateral displacement, `effective_position` uses the separate force-arm centre, `slope_at` the analytic derivative. The Stria strain channel combines mean longitudinal strain with y psi'(x) and bP3 Psi'(x) when rotation is available. These are separate from longitudinal/lateral flattening under normal load.

Moment arm: a Tiber empirical rolling offset differs from Orma's shear-induced shell roll. For final patch half-width b_cp:

$$
y_\gamma=\mathrm{clip}(f_{\mathrm{roll}}\sin\gamma_e b_{\mathrm{cp}},
-b_{\mathrm{cp}},b_{\mathrm{cp}}),\qquad
y_{\mathrm{eff}}=y_c+y_\gamma-\epsilon_{yFy}d_y.
$$

f_roll is `camber_lateral_roll_factor`. The arm [m] used for the resultant longitudinal force and yaw moment is

$$
l_x=\epsilon_{y'}y_{\mathrm{eff}}+y_{\mathrm{offset}},\qquad
M_z=M_\psi-F_x l_x .
$$

`ForceArms::moment_arm` passes it to Limen. Stria also reports `m_z_yaw_brush`, conjugate to dtheta, distinct from total hub yaw moment. `publish_contact_profile` stores the centre, state dx/dtheta and negative centre-to-edge Fy offset in belt_deflection fields. `load_curvature` sums n² times the force amplitude divided by R² (minus any parabolic curvature), a diagnostic positive-Fy curvature magnitude, not another term to add to the path.

### 6.11 Fast harmonic evaluation in Rust

The original functions in [fourier.rs](src/pneumos/tiber/fourier.rs) evaluate Fourier fields directly: `offset` uses a cosine-minus-one recurrence starting at -2 sin²(phi/2) for centre-relative motion, sine recurrence for yaw; `slope` analytically differentiates, `rotation_at` integrates gradient, `width_at` evaluates width shapes. `LongitudinalBelt::strain` similarly uses trig recurrences.

A direct evaluation at each panel still has considerable cost for AD. [tiber/passage.rs](src/pneumos/tiber/passage.rs) precomputes transforms of the **same harmonics** to Chebyshev basis functions on short contact arcs. Let u=phi/phi_max and t=2u²-1:

$$
T_{2k}(u)=T_k(2u^2-1),\quad
\frac{d}{du}P(t)=4uP'(t),\quad
\frac{d}{du}[uQ(t)]=Q(t)+2(t+1)Q'(t).
$$

Even harmonics use P(t); odd use uQ(t). At parametrisation, three fixed transforms via OnceLock, each using 96 Gauss-Chebyshev quadrature samples of elementary sin/cos harmonics. Each column describes one known harmonic, independent of vehicle state. Online `combine` multiplies fixed transform by active amplitudes once per passage, not a runtime fit.

| Maximum half-chord angle | Force basis count | Yaw basis count | Axial basis count |
|---:|---:|---:|---:|
| 0.25 rad | 13 | 21 | 19 |
| 0.40 rad | 16 | 28 | 24 |
| 0.55 rad | 19 | 34 | 29 |

Counts are coefficients, not Fourier orders. `BeltPassage::new` selects from the longest contact chord; outside supported angle it falls back to direct harmonics. `series`, paired `series_pair` and `stencil_points` use the Clenshaw recurrence:

$$
b_k=c_k+2t b_{k+1}-b_{k+2},\qquad P(t)=c_0+t b_1-b_2 .
$$

`lateral_for_rib` mixes P2 width response into the lateral series once per rib and samples the requested position/slope and mirrored -x if selected. `strain_for_rib` similarly combines mean strain, independent rotation gradient and P3 derivative into a single series per rib. Corona's `HARMONIC_BELT=false` path uses its parabolic local geometry instead. First-order primitive AD can propagate the abscissa using separated primal/derivative value while retaining active amplitudes; generic/nested AD evaluates generic scalars. Tests in passage.rs compare the numerical representation to direct harmonics and first derivatives. The basis selection is a numerical approximation, not a physical regime switch; check representation error if studying tiny derivative discontinuities.

### 6.12 Relaxation: from brush stiffness to carcass states

[tiber/dynamics.rs](src/pneumos/tiber/dynamics.rs), `RelaxationModel`. Distinguish internal rate length, whole equilibrium stiffness, and measured response length after feedback.

For an uncoupled linear brush with full-adhesion slope C_b [N per dimensionless slip], elastic feedback g [N/m], carcass stiffness K [N/m], state q [m], slip s [-]:

$$
F_b=C_b s-gq,\qquad F=Kq .
$$

At equilibrium

$$
q_\mathrm{eq}=\frac{C_b}{K+g}s,\qquad
C_\mathrm{eq}=\frac{K C_b}{K+g}.
$$

Using internal length C_b/K in the rate gives

$$
\dot q=\frac{U}{C_b/K}(F_b/K-q)
      =U\left(s-\frac{K+g}{C_b}q\right).
$$

The actual response length is C_b/(K+g)=C_eq/K. Using the equilibrium slope as the internal rate double-counts the elastic feedback. The coupled lateral/yaw/combined-slip problem does not generally have a single scalar exact length; this is a practical approximation.

Stria publishes the full-adhesion stiffness from the shear stiffness per area k_t=G'/t_tread [N/m³]:

$$
C_b=\sum_i k_{t,i} b_i L_i^2/2 .
$$

A bristle in pure adhesion grows displacement linearly with distance through the chord. The L²/2 integral yields N per dimensionless slip (or N/rad for infinitesimal angle), not N/deg. Stria also integrates a stiffness-weighted sticking length fraction f_stick (not the pressure-weighted sliding load fraction). Therefore `update_lengths` computes

$$
L_{x,\mathrm{raw}}=f_{\mathrm{stick}} C_{b,x}/K_x,\qquad
L_{y,\mathrm{raw}}=f_{\mathrm{stick}} C_{b,y}/K_y .
$$

Currently C_bx and C_by are the same full-adhesion estimate, not exact operating-point tangents. The local_slip_stiffness and local_cornering_stiffness carry these estimates. It is computed once, not another brush or equilibrium solve. Smooth length floor:

$$
L_\mathrm{roll}=\begin{cases}
L_{\min}+L_{\mathrm{raw}}^2/(4L_{\min}),&L_{\mathrm{raw}}<2L_{\min}\\
L_{\mathrm{raw}},&L_{\mathrm{raw}}\ge2L_{\min}.
\end{cases}
$$

Default floor is 0.1 m; unchanged above 0.2 m. It is a regularisation, not measured material behaviour or a fixed time floor. With the same Limen low-speed weight w_low:

$$
L_i=w_\mathrm{low}L_{i,\mathrm{prescribed}}+
 (1-w_\mathrm{low})L_{i,\mathrm{roll}}.
$$

The ratio only updates translation axes; the yaw length stays prescribed. The prescribed strategy returns without updating the lengths. `axis_rate` uses

$$
U=\sqrt{u^2+u_\min^2},\quad
\tau_i=\sqrt{L_i^2+10^{-18}\ \mathrm{m^2}}/U,\quad
K_{i,\mathrm{safe}}=\sqrt{K_i^2+\epsilon_K^2}.
$$

$$
\dot d_x=(F_{x,b}/K_{x,\mathrm{safe}}-d_x)/\tau_x,\qquad
\dot d_y=(F_{y,b}/K_{y,\mathrm{safe}}-d_y)/\tau_y,
$$

$$
\dot d_\theta=(M_{z,\mathrm{yaw},b}/K_{\psi,\mathrm{safe}}-d_\theta)/\tau_\psi .
$$

The tiny stiffness guard has matching stiffness units. Derivatives are [m/s, m/s, rad/s]. This is relaxation of the **internal deflections** towards a brush-force equilibrium, not relaxation of alpha/kappa and not a filtered final force map. At fixed K it resembles a force filter with spatial feedback; in general the state-dependent K and coupled geometry matter.

### 6.13 Structural variant code

The `TiberModel` trait exposes belt properties, force arms, standstill speed, stiffness, prepare, profile, update_relaxation_lengths and dynamics. The associated `Prepared<V>` avoids a union of large runtime objects.

| Structure | Prepared type | Lateral/yaw | Longitudinal state spring | Spatial law |
|---|---|---|---|---|
| Tiber (Forma) | RingCompliance | Coupled laminate | Annular/Fourier shell | Force and yaw, optional rotation/warp/axial |
| Tiber (legacy no laminate) | RingCompliance | Converted-foundation beam | Affine spring | Force/yaw, optional axial |
| TiberRing (Arcus) | RingCompliance | Explicit-foundation beam | Affine spring | Point force/couple; rotation follows slope |
| TiberLumped (Corona) | () | Translational & torsional springs | Affine spring | Parabolic local force shape, slope psi0+dtheta |

**Arcus.** `CrownTiber::parametrise_crown` requires positive crown_lateral_foundation [N/m²] and k_longitudinal [N/m]. `arcus.input=laminate` computes relaxed EA and EI from the belt plies, without natural solve. `arcus.input=coefficients` directly reads belt_width, belt_thickness, belt_density and arcus.ei [N m²]. arcus.ea [N] defaults to 12 EI/B²; arcus.radial_ei [N m²] defaults to EA t_b²/12. `TiberRing::response` inverts the modal compliance, `prepare` sets state forces and `profile` invokes the shared geometric/axial assembly. It uses point-couple rotation compliance.

**Corona.** Positive k_lateral, k_longitudinal, k_torsional required; the code guards spring stiffness and applies modifiers. Optional `belt_curvature_per_force` [1/(N m)] gives magnitude c_F:

$$
Y_b(x)=-\tfrac12 c_F F_y x^2,\qquad
\psi_0^\mathrm{eff}=\psi_0+d_\theta .
$$

No lateral structural harmonics. Same brush/thermal/relaxation where supported. The prescribed lumped stiffnesses do not encode a full normal-load shell compliance.

### 6.14 Tiber debugging checklist

| Stage | Inspect |
|---|---|
| Init | Natural radius, width, EA, EI, hoop tension, annular K; laminate_shear and optional longitudinal/width/live |
| Nominal Orma | Fz, length_unrolled, width, depth, sum rib force |
| structural.prepare | Ky, Kx, current Kx dx and Ky dy, H and unwindowed rotational compliance |
| contact_patch.deform | Shear roll, final length, pressure balance, optional normal field |
| structural.profile | Kpsi, elastic yaw, moment arm, local strain, Y_b at centre/edges, warp and camber |
| brush.forces | f_x_brush, f_y_brush, m_z_yaw_brush, m_camber_spin, C_b, sticking fraction, actual pressure/shear panels |
| update_relaxation_lengths | Translational lengths, yaw unchanged, speed/length guards |
| finish_dynamics | State rates, limited loads, wheel torque |

At steady state, unlimited elastic state loads should match the blended targets within convergence tolerance. Merely matching slip inputs at two transient states does not measure a steady derivative. Check Cfy and Ky separately: Cfy is complete tyre slope, Ky is force-to-displacement. If a change alters stiffness, verify the branch (annular/Fourier, beam/shell), modal load basis, yaw window and nominal vs final chord before retuning.



## 7. Shell flattening — normal-load material transport

### 7.1 What is modelled

This is an additional **normal-load-induced tangential displacement field**. It is neither a new force law nor a change of the unloaded rolling radius. Tiber's ordinary passage response is driven primarily by the in-plane force and moment; flattening uses the coupled radial/axial/circumferential shell compliance under the contact pressure. Even with zero resultant longitudinal force, the normal loading of a curved laminate can produce appreciable circumferential and lateral deformation. At camber, both the pressure field and its projection onto the shell change.

The implementation is in [`orma/projection/flattening.rs`](src/pneumos/orma/projection/flattening.rs), using the natural-shell condensed Fourier solution. The two independently selectable components are `shell_flattening_x` and `shell_flattening_y`. Both default to disabled. They are consumed in Stria as **displacement changes**, before the friction model decides adhesion or sliding.

### 7.2 Initialisation: transfer the shell compliance to material bands

The structural solution has a finite set of meridional strips. The flattening operator condenses those strips to eight material bands across the crown. Let W be the normalised overlap matrix from natural-shape strips to material bands and let C be the natural-shell compliance for one Fourier order, including the axisymmetric order zero (with no sine-hoop channel). Each of the nine component blocks is transferred by the same work-conjugate mapping:

$$
C_{n,\mathrm{band}}^{ab}=W C_{n,\mathrm{strip}}^{ab} W^\mathsf{T},
\qquad a,b\in\{r,y,\theta\}
$$

All compliance blocks are in metres per newton; pressure quadrature forces are in newtons. Reusing the natural solver's circumferential coefficients is important: an independently tuned longitudinal or lateral flattening multiplier is not a substitute for radial/tangential coupling. The retained nonzero modes are capped at 32, plus the axisymmetric mode n=0; `shell_flattening_modes` selects the truncation. This is not the same setting as the pressure-projection or shear-roll mode count.

Runtime contact ribs generally do not coincide with the fixed material bands. Their finite widths are transferred using piecewise-linear basis weights, integrated over the rib interval, including at the shoulders. For example the primitive of a unit rising ramp has the continuous form

$$
I(t)=
\begin{cases}
0&t\leq0,\\
t^2/2&0<t<1,\\
t-1/2&t\geq1.
\end{cases}
$$

Differences of these primitives give interval averages rather than a nearest-band lookup. The weights form a partition of unity. The same mapping is used for load application and displacement evaluation; fixed bands are not another independent set of brush ribs.

### 7.3 Runtime: pressure to a normal-load shell field

In the nominal, unrolled passage, each rib has a chord length, width and total normal force. Twelve longitudinal pressure cells per rib approximate its distributed normal load; use resolved pressure if present, otherwise the reference longitudinal pressure law integrated over the cell. Rescale the discrete forces to the prescribed rib load. For a cell centred at longitudinal coordinate x, define its circumferential angle about the tyre crown radius R by

$$
\phi=x/R.
$$

The code builds the modal load starting at order zero with the radial and lateral cosine phases and circumferential negative-sine displacement phase. For an individual cell of normal force F, the three coefficients before the material-band weighting have the form

$$
\begin{aligned}
q_{r,n} &= -F\cos\gamma\cos\phi\cos(n\phi),\\
q_{y,n} &= F\sin\gamma\cos(n\phi),\\
q_{\theta,n} &= -F\cos\gamma\sin\phi\sin(n\phi).
\end{aligned}
$$

The sign of the circumferential coefficient refers to the stored Fourier basis, not a separate tangential road force. Summing the pressure cells and multiplying by the precomputed compliance blocks gives the modal displacement amplitudes. In compact operator notation,

$$
\begin{bmatrix}w_n\\v_n\\u_n\end{bmatrix}
=
C_n
\begin{bmatrix}q_{r,n}\\q_{y,n}\\q_{\theta,n}\end{bmatrix}.
$$

Reconstruct the circumferential field at the requested rib using w (radial), v (axial) and u (circumferential); the field is sampled with the actual rib's material-band weights. There is no nonlinear contact iteration in this tangential evaluation. If shear-induced contact roll is enabled, the normal-load flattening field is formed from the unrolled nominal passage before the roll moves the final pressure distribution. The final rib profiles still use the final rib locations. This avoids projecting and solving the contact pressure twice.

### 7.4 Convert displacement to a tread-passage correction

Let h be the crown drop at the rib centre and R_i the local unloaded circumferential radius. The shell radius reference is R, the same unloaded rolling radius used in the passage.

$$
R_i=R-h(y_i)
$$

For the x channel, the implemented coordinate is

$$
D_x(\phi,y_i)=(R_i-R)\phi+
\int_0^\phi w(\xi,y_i)\,\mathrm d\xi+
u(\phi,y_i).
$$

All three terms have units of metres. The first is an unloaded crown circumference mismatch, the second is the integrated change in local arc length from the radial field and the third is the actual circumferential shell displacement. For a nonzero cosine mode the integral is evaluated analytically using the sine divided by mode number; the zero mode contributes its constant radial displacement times phi. Do not replace it by a runtime polynomial fit. The corresponding world/road-plane lateral displacement is

$$
D_y(\phi,y_i)=
\cos\gamma\,v(\phi,y_i)+
\sin\gamma\,[w(\phi,y_i)\cos\phi-u(\phi,y_i)\sin\phi].
$$

The exact signs in these expressions rely on the phase convention of the condensed shell. The components include the coupled normal-load response, not the ordinary force-induced belt lateral motion. The geometric camber spin correction belongs to Tiber and is not inserted a second time into the lateral flattening channel.

For the pure *normal-load* diagnostic, `normal_load_position` subtracts the unloaded circumferential reference term from D_x. Distinguish that plot from the total production x-channel correction. At the centre of the patch the odd longitudinal displacement vanishes, but its derivative need not vanish. The centre lateral displacement can be nonzero and change sign across the crown. Quantities labelled longitudinal and lateral flattening strain in the example are derivatives along the passage:

$$
\epsilon_x^\mathrm{passage}=\partial_x D_x,\qquad
\epsilon_y^\mathrm{passage}=\partial_x D_y.
$$

The latter is a lateral slope (dimensionless), **not** the meridional laminate normal strain. The plots are a convenient diagnostic of the relative tread motion; they are not all the entries of the shell's ply strain tensor. A plot versus y at x=0 is a distribution across ribs, not a new constitutive equation.

### 7.5 Where flattening enters the brush

In `evaluate_ribs` ([`stria/passage.rs`](src/pneumos/stria/passage.rs)), start at the leading edge and retain the previous evaluated position. For every panel from upstream a to downstream b:

$$
\begin{aligned}
\Delta D_x &= D_x(x_b)-D_x(x_a),\\
\Delta D_y &= D_y(x_b)-D_y(x_a),\\
V_{bx}^\mathrm{new} &= V_{bx}+\Delta D_x/\Delta t,\\
\Delta s_y^\mathrm{new} &= \Delta s_y+\Delta D_y.
\end{aligned}
$$

That edge difference is used irrespective of the number of brush panels. The normal-load deformation must not be added once as a strain and again as an absolute displacement. This is also why the model can give slide/heat even near nominal zero slip; local x and y demands compete for the same pressure-dependent Coulomb capacity. The two additional kinematic terms change wheel power. The matching torque is accumulated in the same pass:

$$
M_{\mathrm{flat}}=-\sum_j
\frac{F_{x,j}\Delta D_{x,j}+F_{y,j}\Delta D_{y,j}}{\omega\Delta t_j}.
$$

Units are N m; the passage is entered only for nonzero circumferential speed. This is included in `m_camber_spin`, not in the external aligning moment.

Whether the lateral deformation reinforces or opposes the spin-slip camber thrust is an **output** of the coupled model, not determined merely by the sign of gamma. In adhesion the change in elastic lateral deflection is the negative change in D_y following passage; local friction saturation couples it to D_x. At finite camber and near free rolling, differential longitudinal motion can dominate the local utilisation before the net lateral force is large. For fixed-load comparisons solve the free-rolling condition and keep both spin reduction factors equal to zero. Do not interpret a comparison at different rolling slip as an isolated camber effect.

## 8. Materia — compound mechanics and friction

[`materia.rs`](src/pneumos/materia.rs) owns the compound and its thermal calibration. `Materia::from_setup` resolves setup values once; `parametrise` publishes nominal modulus, thickness and grip. `evaluate` supplies a lumped tangential stiffness, while Stria later replaces it by the sum of the actual rib stiffnesses. No second force calculation is performed here.

### 8.1 Elastic stiffness and the viscoelastic modulus

The tread-tip law treats rubber shear as a distributed elastic spring. If G is the shear storage modulus [Pa] and t the compound thickness [m], the distributed stiffness and the uniform-displacement patch stiffness are

$$
k_s=G/t\quad[\mathrm{N/m^3}],\qquad
K_{\mathrm{tread}}=\int_{\mathcal A}k_s\,\mathrm dA\quad[\mathrm{N/m}].
$$

For thermal-enabled passage, `rubber_moduli` returns a single Maxwell branch in parallel with a relaxed spring. Let T_b be the bulk rubber temperature [K], T_ref the calibration temperature [K], f the inverse rib transit time [Hz], f_ref the reference frequency, T_s the temperature shift scale [K] and r the relaxed/reference modulus ratio. Define

$$
z=\frac{|f|}{f_{\mathrm{ref}}}
\exp\left[\operatorname{clamp}
\left(\frac{T_{\mathrm{ref}}-T_b}{T_s},-40,40\right)\right].
$$

The storage modulus and the loss modulus are

$$
\begin{aligned}
G'&=G_{\mathrm{ref}}\left(r+2(1-r)\frac{z^2}{1+z^2}\right),\\
G''&=G_{\mathrm{ref}}\,2(1-r)\frac{z}{1+z^2},\\
E_{\mathrm{comp}}&=c_{\mathrm{comp}}G',\\
\tan\delta&=G''/G'+\tan\delta_{\mathrm{res}}.
\end{aligned}
$$

At z=1 the storage modulus is exactly G_ref. For large z the reciprocal form in Rust avoids overflow. This is a compact effective viscoelastic calibration, not a large-spectrum rubber material test. The temperature-dependent G' is used in the tread return map; the loss tangent determines hysteretic power.

### 8.2 Cold grip, speed and pressure

The cold temperature envelope is a Gaussian with optimum T_opt and loss l_15 at 15 K from the optimum:

$$
a=-\ln(1-l_{15})/(15\,\mathrm K)^2,\qquad
g_c(T)=\exp[-a(T-T_{\mathrm{opt}})^2].
$$

The legacy inflation correction and local road-stress correction are mutually exclusive. If the local slope a_road is zero,

$$
\mu_{\mathrm{ref}}(p)=
\mu_{\mathrm{static}}\max(0,1-a_p(p-p_{\mathrm{ref}})).
$$

Otherwise no inflation-based friction reduction is applied and the panel uses the local road pressure. The optional TreadSim belt-speed law and the local road pressure law are

$$
\begin{aligned}
\mu_{\mathrm{speed}}&=\mu_{\mathrm{ref}}g_c(T)/(1+a_v|V_b|),\\
\mu_c&=\max(0,\mu_{\mathrm{speed}}+a_{\mathrm{road}}p_{\mathrm{road}}).
\end{aligned}
$$

a_p and a_road have units 1/Pa; a_v has units s/m. The setup grip modifier scales nominal mu and the absolute local pressure slope. The local pressure is in Pa, not psi. These corrections are evaluated in [`stria/grip.rs`](src/pneumos/stria/grip.rs) using [`materia.rs`](src/pneumos/materia.rs); the pressure slope must not be applied to inflation pressure by mistake.

### 8.3 Sliding-distance reduction

There are two modes. The simple (decoupled) Persson-inspired grip reduction remembers **actual** accumulated sliding distance s [m], not distance travelled through the footprint and not commanded slip. Let r_0 be `friction_flash_distance` [m] and h be `friction_hot_ratio`. Then

$$
c_{j+1}=c_j\exp(-\Delta s_j/r_0),\quad c_0=1,\qquad
\mu_j=\mu_{c,j}[h+(1-h)c_j].
$$

The updated factor applies at the next panel. In full adhesion, the sliding distance is zero and the factor does not decay. This provides a load-dependent peak coefficient even at constant nominal compound properties, because the contact length and local sliding exposure vary with Fz.

With `persson_thermal_coupling` enabled on the general thermal path, use a separately fitted cold and hot temperature response. In the following equations a is the bounded friction decay; d is the temperature relative to the shifted hot peak, D is its temperature shift, H is the fitted peak ratio.

$$
\begin{aligned}
d &= T-(T_{\mathrm{opt}}+D),\\
q_*&=H\exp(aD^2),\\
z_0&=\ln(q_*/(1-q_*)),\\
b&=2aD/(1-q_*),\\
z(T)&=z_0+d[b+c_\pm a|d|],\\
g_h(T)&=\frac{\exp[-a(T-T_{\mathrm{opt}})^2]}{1+\exp(-z(T))}.
\end{aligned}
$$

Here c_± is the code's calibrated curvature on each temperature side; the exponential and fit parameters are bounded during calculation/initialisation. This fit keeps the hot curve below the cold envelope and targets the user-specified shifted maximum. Its temperature shift is in kelvin. The history grip g evolves toward g_h according to the exact distance-domain step with the panel midpoint temperature:

$$
g_{j+1}=g_j+
(1-\exp[-\Delta s_j/r_0])\,[g_h(T_{j+1/2})-g_j].
$$

The local coefficient is the pressure/speed-corrected cold coefficient multiplied by the ratio of the capped history grip to the cold envelope (with a tiny denominator floor).

The memory is one material traversal. It resets at the leading edge of every rib, not at every numerical panel. This is an empirical Persson-inspired calibration, not a full rough-road flash-temperature contact mechanics solver. The separate Thermos flash solver actually evolves local surface temperature; its feedback is a different mechanism from explicitly reducing grip as a function of distance.

## 9. Stria — multirib rolling brush

### 9.1 Read the code in passage order

| Rust source | Responsibility |
| --- | --- |
| [`stria.rs`](src/pneumos/stria.rs) | Setup, construct `TreadSimInput` from the bus, select passage implementation, publish force, moment, heat and stiffness results. |
| [`stria/passage.rs`](src/pneumos/stria/passage.rs) | One sequential traversal of each material rib, from entry to exit. |
| [`stria/kinematics.rs`](src/pneumos/stria/kinematics.rs) | Sample the frozen Tiber passage at edges/midpoints and calculate relative panel motion. |
| [`stria/mesh.rs`](src/pneumos/stria/mesh.rs) | Fixed-end adaptive grid; optional. |
| [`stria/grip.rs`](src/pneumos/stria/grip.rs) | Compose pressure, temperature, speed and sliding history into a local grip coefficient. |
| [`stria/sliding.rs`](src/pneumos/stria/sliding.rs) | Elastic trial, regularised radial return or historical TreadSim sliding/re-adhesion. |
| [`stria/integration.rs`](src/pneumos/stria/integration.rs) | Consistent force and moment quadrature. |
| [`stria/energy.rs`](src/pneumos/stria/energy.rs) | Sliding work, elastic/compression energy and heating. |

`TreadSimInput` and the local panel structs are internal numerical work packets. The tyre submodel interface continues to use `TyreData<M>` on the bus.

### 9.2 Panel mesh and transit

A rib of length L, width b and normal force F uses the selected pressure law. The uniform longitudinal grid has N intervals and N+1 edges. The leading and trailing edges are at plus/minus L/2 and forward rolling visits them in descending x. Reverse rolling reflects the passage. For a positive panel length,

$$
\Delta t_j=\frac{\Delta x_j}{|V_r|},\qquad
\Delta A_j=b\Delta x_j,\qquad
V_r=\omega R.
$$

`nnodes_x` counts intervals despite its legacy name; `tread_segments` is its fallback. Adaptivity is optional and supported for 8, 10, 12 and 16 intervals on compatible pressure/flash paths. The grid is generated without a trial brush traversal. The local estimate used in `AdaptiveMesh::new` is

$$
\begin{aligned}
D&=k_s L\sqrt{(V_{bx}^0)^2+v^2+10^{-16}},\\
C&=6\max(0,\mu_0)\bar p\,|V_r|,\\
q&=\frac{C}{C+2D+10^{-12}}.
\end{aligned}
$$

D and C have units Pa m/s, q is dimensionless. For 16 panels the symmetric grading uses the half-grid coordinate u and the signed transition parameter

$$
t=\frac{C-2D}{C+2D+10^{-12}},\qquad
x_\mathrm{norm}(u)=u+0.22(2t^2-1)u(1-u).
$$

For the other supported counts, place the first quarter of panels in the predicted entry interval of fraction 0.10+0.80q² and distribute the remainder over the remaining length. The grid is only a guide; adhesion is decided by the true local constitutive return. In the flattening and derivative study use uniform longitudinal intervals to avoid introducing another moving sample grid.

### 9.3 Relative motion and sign conventions

`BeltPassage` provides the force-induced belt longitudinal strain and lateral position/slope at the rib. For a uniform forward panel, the essential kinematics are

$$
\begin{aligned}
V_{bx}&=-\sigma_x+V_r\epsilon_{x,\mathrm{belt}}
+y_i\omega\,g_{\gamma x},\\
\Delta s_x&=V_{bx}\Delta t,\\
\Delta s_y&=v\Delta t+
[y_\mathrm{belt}(x_b)-y_\mathrm{belt}(x_a)].
\end{aligned}
$$

The x strain includes the applicable in-plane axial stretching, yaw-rotation gradient and width-warp terms, with traversal direction accounted for in Tiber. The y expression is exact edge-advection on the regularised harmonic path. On the other path approximate it at the midpoint:

$$
\Delta s_y=\Delta t(v-V_r\partial_x y_\mathrm{belt}).
$$

The camber curvature and longitudinal camber factor in section 6 determine the spin-slip components. For the flattening-enabled case add the two displacement differences from section 7. The sign of road-on-tyre traction is opposite to the local relative motion. Positive driving sigma_x gives positive Fx.

The pressure is the resolved panel pressure if available, else the selected normalised pressure profile averaged over the interval (or the compatible ring profile). The local constitutive calculation uses **pressure in Pa**, not a force assigned to a node. The element's state and temperature evolve in rolling order, so summing independent samples as though they were unrelated bristles is not equivalent.

### 9.4 Elastic trial and coupled Coulomb return

At the upstream edge set the elastic element deflection e=0. Each panel builds a two-dimensional trial deflection:

$$
\boldsymbol e_j^*=\boldsymbol e_{j-1}-\Delta\boldsymbol s_j,\qquad
\boldsymbol\tau_j^*=k_s\boldsymbol e_j^*,\qquad
\tau_{\max,j}=\mu_jp_j.
$$

The trial shear stress and limit are in Pa; the two components share **one circle**, not independent longitudinal and lateral caps. Define utilisation r as the ratio of the trial stress norm to the local limit. On the regularised path, with smoothing half-width e (the setup `brush_transition_fraction`, dimensionless), define

$$
r=\frac{\|\boldsymbol\tau^*\|}{\tau_{\max}},\qquad
t=\frac{r-1+e}{2e}.
$$

The normalized stress magnitude after return is

$$
c(r)=
\begin{cases}
r&r\leq 1-e,\\
1-e+2e(t-t^3+\tfrac12t^4)&1-e<r<1+e,\\
1&r\geq1+e .
\end{cases}
$$

The scale is c(r)/r in the rounded/sliding region, and one in exact adhesion. Both the first and second derivatives match the adjoining branches; this quartic is the current implementation in `smooth_return_scale`. The return is radial:

$$
\boldsymbol e_j=\frac{c(r)}{r}\boldsymbol e_j^*,\quad
\boldsymbol\tau_j=k_s\boldsymbol e_j,\quad
\Delta s_{\mathrm{slide},j}=\left(1-\frac{c(r)}{r}\right)
\|\boldsymbol e_j^*\|.
$$

Use the exact adhesive result at zero norm. The code skips the square root in fully adhering panels by comparing the squared primal stress. With zero local pressure/grip/stiffness the caller handles the unloaded/free-sliding case before entering the return. A sliding panel may re-adhere independently at the next interval because the return is based on the new elastic trial, not a permanently locked regime.

The derivative of c(r) in the transition is the continuous adhesion weight:

$$
w_{\mathrm{stick}}=1-3t^2+2t^3,
$$

with endpoints 1 for adhesion and 0 for full sliding. It is used in the sticking-length diagnostic and compact force integration. Note that the Boolean sliding flag for reporting/heat does not mean the whole force jumps at the transition.

### 9.5 Historical TreadSim sliding branch

When `brush_transition_fraction=0`, `sliding::advance` selects the legacy reference projection. Use the previous elastic vector e_0, its stored magnitude a_0, the trial vector a and maximum elongation L_s=mu*p/k_s. The estimated increment and norm correction are

$$
g=\frac{a_0(\|\boldsymbol a\|^2-L_s^2)}{2\boldsymbol e_0\cdot\boldsymbol a},\qquad
\boldsymbol e^*=(1-g/a_0)\boldsymbol e_0-\Delta\boldsymbol s,\qquad
\boldsymbol e=L_s\frac{\boldsymbol e^*}{\|\boldsymbol e^*\|}.
$$

A negative g indicates re-adhesion; the sticking trial is tested again. If sliding starts at the first element, introduce the small configured upstream seed opposite to the belt velocity. Near a singular denominator or norm the code uses a safe radial fallback. The legacy re-adhesion branch can report a traction different from its stored elongation; the heat calculation therefore reconstructs the actual elastic elongation as tau/k_s. This legacy option is helpful for reproducing reference results, but it is not the best numerical choice for smooth differentiable force curves.

### 9.6 Integrate forces, moments and spin work

The resultant traction and vertical-axis moment follow

$$
F_x=\int_{\mathcal A}\tau_x\,\mathrm dA,\qquad
F_y=\int_{\mathcal A}\tau_y\,\mathrm dA,\qquad
M_z^0=\int_{\mathcal A}
[x\tau_y-(y_i+y_\mathrm{belt})\tau_x]\,\mathrm dA.
$$

The legacy path samples the downstream traction and lever arms. In the compact path, blend downstream stress with the upstream/downstream linear average in proportion to w_stick. For a panel, let tau_0=k_s e_0 and tau_1 be the returned downstream stress.

$$
\bar{\boldsymbol\tau}=
\boldsymbol\tau_1-\frac{w_{\mathrm{stick}}}{2}
(\boldsymbol\tau_1-\boldsymbol\tau_0),\qquad
\boldsymbol F_j=\bar{\boldsymbol\tau}_j\Delta A_j.
$$

In compact panels the lever arm is centred; integrate the covariance of linearly varying traction and arm as well. For any linearly varying arm and stress, the correction to the product of averages is

$$
\frac{\Delta a\,\Delta\tau}{12}\Delta A.
$$

The code weights the stress change by w_stick; the longitudinal x arm decreases in forward rolling and the lateral arm includes the difference in Tiber positions. Thus the same averaged stress drives Fx, Fy and Mz. `panel_loads` returns separate integrals for longitudinal and lateral moments and the lateral spin moment. The final yaw target and brush aligning moment are separate:

$$
M_{z,\mathrm{yaw}}^b=M_z^0+F_x\,y_c\,r_{\mathrm{yaw}},\qquad
M_z^b=M_z^0-y_\mathrm{offset}F_x.
$$

Here y_c is the effective contact centre, r_yaw the yaw arm reduction and y_offset the fixed lever offset. The external moment is later assembled by Tiber using the relaxed yaw state and the relevant force arm.

For wheel spin work, `Stria::forces` accumulates the geometric longitudinal and lateral spin moments from the panel force integrals:

$$
M_{\mathrm{camber,spin}}
=R\,\kappa\sum_j x_jF_{y,j}
-g_{\gamma x}\sum_i y_iF_{x,i}+M_{\mathrm{flat}}.
$$

The lateral sum uses the dedicated lateral spin quadrature (including the legacy uniform midpoint correction where applicable). This term has units N m; it is not the self-aligning torque. It accounts for work done by camber-induced motion and the additional flattening kinematics. Trochus applies the wheel torque with the wheel equation's sign convention.

### 9.7 Stiffness and friction diagnostics

For fully sticking tread moving under uniform small slip, force follows the integral of the linear elongation from the leading edge. The continuum full-adhesion slip stiffness per rib (N per unit slip, or N/rad if interpreted as a small slip angle) is

$$
C_i^0=k_{s,i}\,b_iL_i^2/2.
$$

The actual local G' and rib geometry are used. `passage.rs` sums these values and the width-integrated stiffness:

$$
\begin{aligned}
C^0&=\sum_i C_i^0,\\
K_t&=\sum_i k_{s,i}b_i L_i,\\
L_{\mathrm{stick},i}&=\sum_j w_{\mathrm{stick},j}\Delta x_j,\\
f_{\mathrm{stick}}&=
\frac{\sum_i C_i^0L_{\mathrm{stick},i}/L_i}{\sum_i C_i^0}.
\end{aligned}
$$

The tiny floor on the published C^0 is a numerical safeguard. This is exactly the sticking-length ratio wanted for approximate relaxation; it is not the fraction of normal load in sliding, nor the true local differential stiffness of the saturated nonlinear tyre. Tiber applies its structural correction later. The area-weighted equivalent shear modulus is K_t*t/A.

The friction and sliding diagnostics use panel normal loads. For panel normal force p_j A_j, define

$$
\mu_{\mathrm{eff}}=
\frac{\sum_j\mu_jp_j A_j}{\sum_j p_j A_j},\qquad
f_{\mathrm{slide,load}}=
\frac{\sum_{j\in\mathrm{sliding}}p_j A_j}{\sum_j p_j A_j}.
$$

The sliding-only coefficient uses the friction-capacity sum divided by the normal-load sum of those sliding panels. The reported effective coefficient is the weighted capacity, not the actual resultant force divided by Fz; the latter is usually smaller before peak. Compare the same definition when plotting peak grip.

### 9.8 Work and heat from one traversal

In the radial return the sliding correction is collinear with shear. For the legacy return use the vector work instead:

$$
\begin{aligned}
W_{\mathrm{slip}}/A&=
\|\boldsymbol\tau\|\Delta s_{\mathrm{slide}}
&&\text{(radial)},\\
W_{\mathrm{slip}}/A&=-\boldsymbol\tau\cdot
(\boldsymbol e-\boldsymbol e^*)
&&\text{(legacy)},\\
q''_\mathrm{slip}&=\max(0,W_{\mathrm{slip}}/(A\Delta t)).
\end{aligned}
$$

Work per area is J/m², flux W/m². Integrate the flux against the panel area to obtain heating power W. The recoverable tangential energy per area is one-half tau dot e; in compact adhesion the exact linearly varying mean is

$$
\bar U_t/A=\frac{k_s}{6}
(\|\boldsymbol e_0\|^2+\boldsymbol e_0\cdot\boldsymbol e_1+
\|\boldsymbol e_1\|^2).
$$

Blend this with the downstream value using w_stick. The vertical compression energy is

$$
U_z/A=\tfrac12 p_{\mathrm{road}}p_{\mathrm{comp}}/k_{\mathrm{comp}},
$$

where k_comp is the effective distributed compression stiffness. The membrane reference may supply p_comp when the footprint geometry rounds at lift-off; the tensioned-ring branch uses the local pressure. Sum both energies per rib and convert to loss power using passage frequency and loss tangent:

$$
Q_{\mathrm{rubber,hyst}}=2\pi f\,\tan\delta\,U_{\mathrm{rubber}},\qquad
f=\frac{|V_r|}{\max(L,L_{\min})}.
$$

The result and sliding power are mapped to the fixed thermal columns. The panel flash calculation consumes the slip heat flux, updates the surface-temperature history and may feed that temperature into the next panel's friction. This is still a single brush traversal, not a thermal/brush iteration.

## 10. Limen — low-speed contact and energy guard

[`limen.rs`](src/pneumos/limen.rs) makes the ordinary travelling brush usable near rest, where its time-of-passage law is ill-defined. It preserves the existing carcass spring states rather than introducing another large contact state vector. It is a lumped approximation, **not** a static-contact field or a transient resolved bristle model.

### 10.1 Transition and common force bound

With configured transition speed V_t [m/s], default 2 m/s,

$$
s=\min(|V_r|/V_t,1),\qquad w=1-s^2(3-2s).
$$

At rest w=1, above the transition w=0. `stationary_capacity` integrates the cold local mu*p directly over the available patch, without a rolling material traversal. The general force cap is a common circular bound on Fx and Fy. The helper `bound` uses a rounded radial saturation: below threshold a=(1-e)F_lim it is exactly linear; above it,

$$
F_\mathrm{lim,rounded}=a+eF_\mathrm{lim}
\tanh[(\|\boldsymbol F\|-a)/(eF_\mathrm{lim})].
$$

The radial scale is this magnitude divided by the original magnitude, with a zero-load branch. `roll_force` computes a separate conservative lateral force bound for the contact-roll calculation from cold capacity and pre-existing carcass forces, not the result of a preliminary brush.

### 10.2 Damping and static memory

`limit_output` computes an approximate effective mass (J is wheel inertia, m vehicle mass),

$$
m_\mathrm{eff}=J/R^2+w\,m/4,\qquad
c_i=2\sqrt{k_i m_\mathrm{eff}}.
$$

Damping is in N s/m. With stored spring forces F_x^s and F_y^s, the total force supplied to the bound is

$$
\boldsymbol F_\mathrm{candidate}=
\begin{bmatrix}F_x^s+w c_x\sigma_x\\F_y^s-w c_y v\end{bmatrix}.
$$

The softness of the bound blends from 0.1 at rest to 10⁻⁹ above the transition. The moment is corrected using the same longitudinal force arm. With no contact the transmitted force and moment are zero even if the states have not yet decayed.

`blend_target` then creates a low-speed equilibrium target for the *existing* deformation dynamics. Let P_x=k_x dx and P_y=k_y dy, let b be the radial scale of the transmitted force, and

$$
a=\max(0,\|\boldsymbol P\|/F_\mathrm{lim}-0.9),\qquad
d_\mathrm{over}=a^2/(1+a^2),\qquad
d=1-b(1-d_\mathrm{over}).
$$

The overload term is one for a zero limit. With tau given by the relaxation times from Tiber, the low-speed force targets are

$$
\begin{aligned}
F_x^{\mathrm{low}}&=k_x[(1-d)dx+\tau_x b\sigma_x],\\
F_y^{\mathrm{low}}&=k_y[(1-d)dy-\tau_y bv].
\end{aligned}
$$

Blend each target with the brush target using weight w. When stationary below the friction bound, the stored spring force does not decay. Overload or sliding releases memory. Held yaw uses k_torsional*dtheta in contact and zero out of contact. At finite velocity the method tends back to rolling force relaxation.

### 10.3 Energy guard and heat

Relative contact power entering the tyre is

$$
P_c=F_x\sigma_x-F_yv+\omega M_{\mathrm{camber,spin}}.
$$

For the stored translational springs the candidate energy rate is

$$
\dot E_s=P_x\dot{dx}+P_y\dot{dy}.
$$

`guard_energy` computes excess rate max(0, E_dot-P_c) with a 10⁻⁶ W smooth rounding. The guard subtracts a correction from the two translational targets along the stored spring force, scaled by k_i*tau_i. More explicitly if e_P is the smoothed excess, the correction to target i is

$$
\Delta F_i^b=-k_i\tau_i
\frac{g\,e_P}{P_x^2+P_y^2}P_i .
$$

The gate g is the smooth union of energy-release protection (active for negative contact power) and low-speed storage protection (fades from V_t to 1.5 V_t). Skip the singular zero-force case. This guards approximate energy exchange; it is not a complete shell/tread stored-energy model.

`blend_heat` replaces the brush slip heat by the low-speed nonnegative dissipated rate in proportion to w, distributed by thermal-column contact area. It similarly fades the passage rubber-hysteresis source:

$$
Q_\mathrm{low}=\max(0,P_c-\dot E_s).
$$

No extra F_x/F_y is added on top of the already bounded output. These protections are relevant in stop/restart and zero-speed simulations; they can otherwise obscure a comparison of theoretical steady-state relaxation laws.



## 11. Thermos — thermal dynamics

Thermos is a circumferentially averaged finite-volume heat balance plus a causal local surface flash model. The two time scales are deliberately separate. The temperature state of a thermal column is not the instantaneous maximum temperature of a material element sliding through the footprint.

<a name="thermal-code-and-extension-points"></a>

### 11.1 Mesh, capacity and state vector

[`thermos.rs`](src/pneumos/thermos.rs) defines four fixed columns across the belt, four rubber layers and two belt layers. There are 24 solid temperature states, a cavity gas temperature and a rim temperature, plus the inflation gauge-pressure state: 27 in total per physical tyre. Temperatures are in kelvin internally. State names are registered by `Thermos::describe`; the position of a solid cell is `depth * WIDTH + column`, starting at the outer road surface. The column coordinate increases from tyre right to tyre left. Geometry is fixed at parametrisation using the unloaded crown radius and belt width.

For belt width B and radius R, a column width, full column area and cell heat capacity are

$$
b_c=B/4,\qquad A_c=2\pi Rb_c,\qquad
C_i=\rho_i c_{p,i}A_c t_i.
$$

C_i [J/K] is the cell capacity, rho in kg/m³, c_p in J/(kg K), t_i in m. The rubber thickness is divided equally into four cells; equivalent belt thickness into two. See [`conduction.rs`](src/pneumos/thermos/conduction.rs). Gas and rim lump capacities are calculated separately at initialization. No circumferential temperature states are created for each brush panel.

### 11.2 Conservative finite-volume conductances

Between two adjacent lateral cells within a layer, conductivity k [W/(m K)] and the common face area determine

$$
H_\mathrm{lat}=\frac{k(2\pi R)t_i}{b_c}.
$$

The radial conductance uses two half-cell thermal resistances in series:

$$
H_\mathrm{rad}=
\frac{A_c}{t_i/(2k_i)+t_{i+1}/(2k_{i+1})}.
$$

A zero conductivity disconnects the radial face. Missing side faces are insulated. The last belt-layer cell of each column is connected to the common gas node by h_liner*A_c. The gas-rim connection is h_gas,rim*A_gas,rim [W/K]. Rim convection uses h_rim,air*A_rim,air.

For each link, [`network.rs`](src/pneumos/thermos/network.rs) adds the same heat transfer to one node and subtracts it from the other. This conserves energy across internal links:

$$
H_{ij}(T_j-T_i)=-H_{ji}(T_i-T_j)
$$

when the signs are interpreted as power into i and into j respectively. Link conductances are symmetric. Given the external and generated powers Q_i, the ODE returned by `ThermalNetwork::rates` is

$$
C_i\frac{\mathrm dT_i}{\mathrm dt}
=Q_i+\sum_j H_{ij}(T_j-T_i).
$$

Power is W, temperature rates K/s; the caller integrates temperatures. The tyre evaluation itself does not advance time.

### 11.3 Heat exchange with air and road

The boundary law in [`boundaries.rs`](src/pneumos/thermos/boundaries.rs) uses complementary surface areas. The contact area assigned to column c is clamped between zero and its full area A_c:

$$
\begin{aligned}
Q_{\mathrm{air},c}&=h_\mathrm{air}(A_c-A_{\mathrm{cp},c})
(T_\mathrm{air}-T_{\mathrm{surf},c}),\\
Q_{\mathrm{road},c}&=h_\mathrm{road}A_{\mathrm{cp},c}
(T_\mathrm{road}-T_{\mathrm{surf},c}).
\end{aligned}
$$

The h coefficients are W/(m² K). Road temperature is the prescribed reservoir temperature on the world bus. There is no independent road heat PDE. The rim also exchanges heat with ambient using its own area and convection coefficient.

### 11.4 Heat source mapping

The moving contact mesh and stationary thermal mesh have different dimensions and different purposes. In [`mapping.rs`](src/pneumos/thermos/mapping.rs), compute a weight row for each rib based on its width and centre. At a thermal interface y_b the transition step is

$$
S(y)=t^2(3-2t),\qquad
t=\operatorname{clamp}\left[\frac{1+(y-y_b)/h}{2},0,1\right],\qquad
h=0.05b_c.
$$

Integrate the cubic over the portion of the rib that intersects the transition band with two-point Gauss quadrature, taking the exterior constant segments analytically. Differences of successive cumulative steps give the four nonnegative column shares w_ic. Their sum is one. The thermal-to-rib mapping and its transpose are

$$
T_i^\mathrm{rib}=\sum_c w_{ic}T_c,\quad
Q_c=\sum_i w_{ic}Q_i^\mathrm{rib},\quad
A_{\mathrm{cp},c}=\sum_i w_{ic}A_i.
$$

This prevents step changes when a rib crosses a thermal-column boundary and conserves total watts and area. `ContactHeat` in [`heat_sources.rs`](src/pneumos/thermos/heat_sources.rs) holds the integrated friction power, rubber-hysteresis power and contact area for each column. The fixed heat partition fraction eta is applied to interface friction power at the surface. Rubber hysteresis power is distributed equally across the four rubber depths of the corresponding column. The heat calculation does not add contact loss again when using the local flash model.

The additional belt-hysteresis estimate uses the lumped stored energy and a bending contribution from flattening the circumference:

$$
\begin{aligned}
U_\mathrm{belt}&=
\tfrac12(F_xdx+F_ydy+K_\theta d\theta^2)
+\tfrac12 EI_\mathrm{rad}L/R^2,\\
Q_\mathrm{belt}&=\tan\delta_\mathrm{belt}\,|\omega|\,
\max(U_\mathrm{belt},0).
\end{aligned}
$$

U in J, Q in W. The belt power is distributed equally across the eight belt thermal cells. This is an effective cyclic loss estimate, not a sum of the full local strain-energy history of every laminate ply.

### 11.5 Flash contact temperature

[`flash.rs`](src/pneumos/thermos/flash.rs) computes the transient thermal rise of a material element during a single passage. For rubber thermal conductivity k, density rho and specific heat c_p, define diffusivity and effusivity:

$$
a_T=k/(\rho c_p)\quad[\mathrm{m^2/s}],\qquad
e_T=\sqrt{k\rho c_p}\quad[\mathrm{J/(m^2 K\sqrt{s})}].
$$

For a semi-infinite solid subject to prescribed friction heat flux q''(t) at its surface, and the fraction eta entering the tyre, the Green-function response at depth z is

$$
\Delta T(z,t)=\frac{\eta}{\sqrt{\pi}e_T}
\int_0^t
\frac{q''(s)}{\sqrt{t-s}}
\exp\left[-\frac{z^2}{4a_T(t-s)}\right]\,\mathrm ds.
$$

The local history starts at zero rise at the leading edge; the base temperature is the mapped bulk-model surface state. At z=0, the exact uniform-flux step response is

$$
\Delta T(0,t)=\frac{2\eta q''\sqrt{t}}{\sqrt{\pi}e_T}.
$$

For piecewise constant flux at variable panel times, integrate the surface kernel exactly:

$$
\Delta T(0,t_n)=\frac{2\eta}{\sqrt{\pi}e_T}
\sum_{j<n}q''_j\left[
\sqrt{t_n-t_j}-\sqrt{t_n-t_{j+1}}
\right].
$$

The nonuniform surface path uses this exact panel convolution; compact grids reuse exact uniform weights within each equal-spacing zone. A uniform surface grid handles the newest panel exactly and represents older square-root differences with eight positive exponential memories. The fit is documented in the source (older-weight relative error less than 0.36% over the supported 10,000 panels). This is a fixed numerical approximation to the kernel, not a fit of the tyre force surface. With positive probe depth, transform the time-lag variable using its square root and integrate the exponential depth factor with Gaussian quadrature. That path only supports uniform panels. Active scalar paths retain zero-valued fluxes when necessary for the derivatives.

`ContactFlash::start` or `start_variable` selects the history implementation; `FlashPassage::advance` receives the panel heat flux and updates the next edge's temperature rise. `thermal.contact_flash_grip_feedback` selects whether this rise feeds Materia in the next panel. The integrated flash diagnostics are the mean rise over the sampled contact area and the peak edge rise; they are not new ODE states.

### 11.6 Sealed inflation pressure

The pressure state is gauge pressure. The gas law uses absolute pressure, obtained by adding the configured atmospheric pressure p_atm. With initial pressure p_0 and gas temperature T_g0, cavity volume V, specific gas constant R_g, and constant mass,

$$
m_g=\frac{(p_0+p_\mathrm{atm})V}{R_gT_{g0}},\qquad
C_g=m_gc_v.
$$

The natural construction supplies the initial cavity volume if available, otherwise use `thermal.gas_volume`. The implemented volume is fixed; it does not breathe with loaded radius, pressure or speed. Hence

$$
\dot p_\mathrm{gauge}=
\frac{p_0+p_\mathrm{atm}}{T_{g0}}\dot T_g.
$$

The derivative is Pa/s. At each later evaluation, the current pressure affects shell tension, stiffness, normal-contact strategy and the applicable compound law. This is a physical feedback loop through the gas state, not an inversion of the pressure curve at every brush panel. The current inflated reference construction is cached at parametrisation, so pressure feedback does not re-solve the mould-to-natural shape every integration stage.

## 12. Equilibrium, derivatives and vehicle coupling

### 12.1 Steady tyre evaluation versus transient vehicle

Ordinary vehicle evaluation advances the three structural state derivatives from the current wheel and carcass states in one pass. It does **not** solve a static tyre equilibrium at each time step. If instead the aim is a pure-slip or stiffness sweep, use [`equilibrium.rs`](src/pneumos/equilibrium.rs) around the explicit tyre evaluator.

`TyreEquilibriumSolver::solve` first evaluates structural stiffness and checks positivity, then seeks the state

$$
\boldsymbol z=(dx,dy,d\theta)^\mathsf T
$$

that zeros the three displacement residuals

$$
\boldsymbol R(\boldsymbol z)=
\begin{bmatrix}
dx-F_x^b/k_x\\
dy-F_y^b/k_{y,\mathrm{eff}}\\
d\theta-M_{z,\mathrm{yaw}}^b/k_\theta
\end{bmatrix}.
$$

Residual units are m, m, rad, respectively. These correspond to zero structural state rates. The state loads may still differ from the raw brush loads if Limen's output limit acts; use the solver's returned independent derivative and force-error diagnostics. The moment residual uses the *yaw target*, not the raw brush aligning moment.

The initial Jacobian is the forward finite difference of each residual column, with the implementation's numerical perturbation of 10⁻⁶ times max(1, abs(state)). The solver proposes a Newton step using the current approximate Jacobian, backtracks until the maximum absolute residual decreases, and updates with the rank-one Broyden formula

$$
J_{k+1}=J_k+
\frac{(\Delta R-J_k\Delta z)\Delta z^\mathsf T}
{\Delta z^\mathsf T\Delta z}.
$$

The implementation solves a pivoted 3-by-3 linear system, refreshes a failing Jacobian and tries several alternate seeds of reasonable force/moment scales. Default tolerance 10⁻⁹ in displacement coordinates, maximum 80 steps per seed; the smoothness study tightens the tolerance to 10⁻¹². Failure is explicit, not replaced by an arbitrary force. Keep the iterations external to the actual vehicle RHS.

### 12.2 What Cfy and Hfy mean

Use signed local derivatives, in N/rad unless differentiating inputs expressed directly in degrees:

$$
C_{Fy,\mathrm{signed}}=\frac{\partial F_y}{\partial\alpha},\qquad
H_{Fy,\mathrm{signed}}=\frac{\partial F_y}{\partial\gamma}.
$$

The convention usually makes Cfy negative for positive alpha; a plot of positive cornering stiffness uses its negative. Conversion from N/rad to N/deg multiplies by pi/180. The bus fields `cornering_stiffness` and `local_cornering_stiffness` are approximations used by the dynamic model, not necessarily these numerically measured slopes. Likewise do not confuse the true slip derivative with the full-adhesion stiffness ratio used for relaxation.

In a camber study a common requirement is **force-neutral rolling**, defined in these examples as Fx=0, not sigma_x=0 and not zero net wheel torque. At a specified Fz, camber and alpha, solve also for kappa (longitudinal slip) giving Fx=0. The example uses a safeguarded secant step with tolerance 0.0001 N and re-equilibrates the carcass at each trial. The peak lateral grip procedure scans positive slip angle, re-equilibrating both carcass and free-rolling slip; it refines the angle around the actual maximum of -Fy/Fz. Never compare grip at one arbitrarily fixed slip angle if each camber is supposed to reach its own peak. The example refuses to call an unbracketed maximum an identified peak.

### 12.3 Automatic differentiation of the *equilibrium*

The same Rust equations are generic over `ModelType`. `Passive<f64>` is the ordinary fast path, `Tangent<f64, 8>` propagates multiple forward derivatives. The model does not have to differentiate through the iterations of a nonlinear equilibrium solver. For an equilibrium constraint R(z,q)=0 with input q,

$$
J_z=\frac{\partial R}{\partial z},\qquad
J_z\frac{\mathrm dz}{\mathrm dq}=-\frac{\partial R}{\partial q}.
$$

Then for any predicted load F,

$$
\frac{\mathrm dF}{\mathrm dq}
=\frac{\partial F}{\partial q}+
\frac{\partial F}{\partial z}\frac{\mathrm dz}{\mathrm dq}.
$$

[`examples/tyre_smoothness_study.rs`](examples/tyre_smoothness_study.rs) implements this precisely. `automatic_cfy` seeds the slip angle (in degrees) and the three carcass states on a tangent bus and solves the 3-by-3 implicit system. `automatic_hfy` additionally seeds longitudinal slip in percent, appends Fx to the residual and solves the 4-by-4 system, so the derivative is at force-neutral rolling. The same prepared model and operating point are used in both paths. The derivative via AD at fixed carcass states would not equal the equilibrium derivative.

For finite differences, re-solve the same equilibrium on both sides:

$$
F'(q)\simeq\frac{F(z_+,q+h)-F(z_-,q-h)}{2h}.
$$

Convergence error in force is amplified by 1/h. Verify multiple step sizes and reduce the equilibrium tolerance before interpreting noise. A mismatch between AD and finite differences can indicate an inappropriate step or solver accuracy, a dropped derivative from a primal-only path, a branch change, or incomplete equilibrium constraints. **If the same discontinuity exists in AD and a converged FD sequence, suspect the mathematical/numerical model**, not merely the differentiation method. AD gives derivatives within the active region; it cannot make a contact topology or active-set switch smooth.

### 12.4 Vehicle integration

[`vehicle/tyres.rs`](src/vehicle/tyres.rs) defines a `VehicleTyre` staging interface with configuration, prepare, force evaluation and finish; the contact prepared in the first stage is carried through to the force calculation. Front and rear can select different fidelity. Read [`vehicle.rs`](src/vehicle.rs) for the complete RHS order and [`bus.rs`](src/bus.rs) for state/output fields.

At each integration stage, the geometry/road/suspension kinematics establish the hub and loaded-radius inputs first, before normal force and footprint. Pneumos prepares its normal/geometric contact and computes tyre loads and their state targets. The chassis and drivetrain use the transmitted loads, then the corner and wheel derivatives are completed. The prepared objects and bus data are specific to the current stage. Local modal fits/weights and thermal links are immutable initialisation data; do not reuse a runtime footprint across stages unless its inputs are truly identical.

The wheel speed and all three structural states are integrated by the external integrator alongside the vehicle states, unsprung vertical motion and thermal states. For a full vehicle test compare RHS evaluations *and* the integrated response; a plausible steady curve alone cannot validate relaxation/stopping behaviour. The SWIFT-style enveloped road height is an independent road-geometry strategy, described in [`docs/tandem_cam.md`](docs/tandem_cam.md). It replaces the effective point of contact, not the brush's pressure law or structural relaxation.

## 13. Parametrisation, variants and switches

### 13.1 Configuration workflow

Start with [`setup_01.json`](setup_01.json). `CornerSetup` in [`src/pneumos/corner_setup.rs`](src/pneumos/corner_setup.rs) reads numeric per-corner keys at `tyres.fl`, `tyres.fr`, `tyres.rl`, `tyres.rr`. Dotted names refer to nested setup nodes. Ordinary `get` and `get_string` fall back to the Rust default if a corner key is absent. Only settings read with `get_shared`/`get_shared_string` use the top-level `tyres.<key>` as a second fallback, then their defaults. Do not assume that an arbitrary corner setting can be hoisted to the common node. The top-level `tyres.modifiers` applies global grip and rigidity modifiers. Setup flags read as numbers conventionally use one for on and zero for off. Selectors are strings. Most parameters are resolved once; changing the JSON string after parametrisation will not rebuild cached compliance.

The natural construction data are nested under `construction`, including mould geometry, bead position, sidewall length, segment count, belt and casing. The compound parameters belong to Materia, the contact mesh and pressure controls to Orma/Stria, and material/thermal-response properties under `thermal`. Use consistent SI values; temperatures with suffix `_c` are entered in degrees Celsius, ply angles with `_deg` in degrees. Pressure is Pa in JSON. At 25 psi the gauge pressure is approximately 172,369 Pa.

Read [`variants.rs`](src/pneumos/variants.rs) for the actual type-level compositions. `Pneumos<Configured>` keeps the historical construction switch; `Pneumos<Forma>` selects the natural construction explicitly. `Arcus` and `Corona` are aliases of `PrescribedCrown` with the ring and lumped Tiber strategies, respectively. `catalog.rs` accepts their canonical selectors and old aliases. With a supplied-crown model there is no full natural meridional tangent and associated condensed normal-load shell, even though the brush and a pressure law are still present. A crown profile alone supplies geometry and geometric transport; it does not identify the missing elastic coupling operator. In particular the actual normal-load shell flattening of section 7 cannot simply be enabled by passing the flags to a lower-order model.

### 13.2 The checked-in vehicle setup

The following is a snapshot of the checked-in branch, **not a claim that every recently studied option has become the vehicle default**.

| Key(s) | Current setup / purpose |
| --- | --- |
| `tyres.relaxation_model` | `stiffness_ratio`, rather than solely the scalar fallback lengths |
| `tyres.longitudinal_stiffness_model` | `fourier_shell` |
| `tyres.relaxation_minimum_length` | 0.1 m |
| `construction.enabled` | 1, front and rear; construction-based natural shape |
| `inflation_pressure` | 172368.9323292 Pa (25 psi) |
| `construction.belt.angle_deg` / `ply_thickness` | 20° / 0.001 m, balanced pair |
| `construction.casing.angle_deg` / `ply_thickness` | 50° / 0.00045 m, balanced pair |
| `compound_shear_modulus` / `compound_thickness` | 500000 Pa / 0.003 m |
| `k_z` / `c_z` | 300000 N/m / 500 N s/m |
| `eps_gamma_x` / `eps_gamma_y` | 0.5 / 0.5 (half spin-slip terms) |
| `use_membrane_casing_patch` | 1 |
| `use_projected_shell_pressure` / `use_shell_contact_roll` | 1 / 1 |
| `shell_projection_modes` / `shell_roll_modes` | front 12, rear 8 projection; roll 12 |
| `use_belt_width_warp` / `use_longitudinal_belt_foundation` | 1 / 1 |
| `shell_flattening_x` / `shell_flattening_y` | absent; default 0 / 0 |
| `nrows` / `nnodes_x` / `brush_adaptive_mesh` | 8 ribs / 10 intervals / enabled |
| `longitudinal_pressure_exponent` | 4 |
| `mu_static` | 1.956, before temperature, local pressure and distance reductions |
| `friction_contact_pressure_slope` | -5e-7 1/Pa |
| `friction_speed_coefficient` | 0 s/m |
| `friction_hot_ratio` / `friction_flash_distance` | 0.62 / 0.005 m |
| `thermal.contact_flash_enabled` / `thermal.contact_flash_grip_feedback` | 1 / 1 |
| `thermal.initial_temperature_c` | 80°C |

The front and rear mould geometry and resulting inflated crown differ; do not use the front construction in a rear sweep. The temperature and pressure are dynamic, so the table denotes initial conditions. The configured lengths (0.25 m longitudinal, 0.3 m lateral, 0.2 m torsional in the checked-in corners) remain fallback scalars, not the main dynamic lengths in the stiffness-ratio path.

### 13.3 Full-spin flattening and smoothing diagnostic

The user-facing flattening and derivative studies intentionally use a different recipe. The `configure` function in [`examples/tyre_smoothness_study.rs`](examples/tyre_smoothness_study.rs) starts from the checked-in file and applies overrides. The `candidate_smooth100_shoulder` case selects

| Per-corner setting | Value |
| --- | --- |
| `eps_gamma_x`, `eps_gamma_y` | 0, 0 — full spin slip |
| `shell_flattening_x`, `shell_flattening_y` | 1, 1 |
| `use_shell_contact_roll` | 1 |
| `nrows`, `nnodes_x` | 16, 16 |
| `rib_shoulder_refinement` | 0.65 |
| `brush_adaptive_mesh` | 0 — uniform longitudinal panels |
| `shell_pressure_smoothing` | 1.0 |
| `brush_transition_fraction` | 0.20 |
| `footprint_shoulder_transition_m` | 0.0003 m |
| `use_uniform_membrane_pressure` | 0 unless explicitly testing membrane pressure |

Pressure, speed, load and camber are CLI study conditions rather than permanently changing initial vehicle states. Use the same case when reproducing the recent full-spin plots. Merely running the production setup does not reproduce them. Switching the epsilon factors to one disables the corresponding spin-slip contribution; setting them to zero means *no reduction*. In the code, use `1 - eps_gamma_x` and `1 - eps_gamma_y`, not epsilon directly.

The smoothness case names are interpreted as configuration strings, often by substring. Examples include `candidate_smooth100_shoulder_no_roll`, `candidate_smooth100_shoulder_no_flat`, `candidate_smooth100_shoulder_no_xflat`, `candidate_smooth100_shoulder_no_yflat`, `candidate_smooth100_shoulder_membrane_pressure` and `candidate_smooth100_shoulder_pure_adhesion`. The last replaces nominal grip with a very high value and removes the local pressure slope as a diagnostic; it is not a physical parameter set. `candidate_smooth100_shoulder_old_mu` divides the current setup nominal mu by 1.2, isolating the grip uplift. Inspect the exact `configure` logic before composing new cases or comparing results. These are example-only switches/overrides; they are not additional production type variants.

### 13.4 Empirical reference variants

[`principia.rs`](src/principia.rs) and [`lentus.rs`](src/lentus.rs) are useful reference implementations, not reduced Fourier-shell solutions. Both use the peak-normalised combined-slip Pacejka-shaped force law. Define normalised slips and magnitude with pure-slip peak values obtained by initialisation minimisation,

$$
s_x=\kappa/\kappa_p,\qquad s_y=\alpha/\alpha_p,\qquad
s=\sqrt{s_x^2+s_y^2}.
$$

For B,C,E calibration coefficients,

$$
m(B,C,E,s')=
\sin\left[C\arctan(Bs'-E(Bs'-\arctan(Bs')))\right].
$$

The combined forces are

$$
\begin{aligned}
\mu_i&=\mu_{0i}+(\mathrm d\mu/\mathrm dF_z)_iF_z,\\
F_x&=\mu_x F_z m(B_x,C_x,E_x,s|\kappa_p|)s_x/s,\\
F_y&=-\mu_y F_z m(B_y,C_y,E_y,s|\alpha_p|)s_y/s .
\end{aligned}
$$

The Principia zero-slip branch retains the finite linear derivatives. The Lentus path floors normalised magnitudes. Local stiffness diagnostics in both approximate the curve slope by differentiating the outer atan/sin with the B factor and are not the complete analytic E-dependent derivative; they also apportion direction using the normalised slip components. Principia has zero aligning moment; Lentus uses a historical trail scaling a_t with geometric compression arm and combined slip,

$$
\ell_t=\frac{\sqrt{2R\max(R-r_\mathrm{loaded},0)}}{3},\qquad
M_z=-F_y a_t\ell_t(1-s)\exp(-s).
$$

Lentus computes Fz from a unilateral vertical spring/damper whereas Principia preserves its legacy vertical-force expression. The empirical slip conventions and wheel torque path also differ (see their `kinematics`, `vertical_force`, `wheel_torque`/`dynamics` functions). Neither supplies a resolved footprint, laminate mechanics, tread sliding history, structural deformation states or normal-load shell flattening. Use their outputs as a reference, not as a source of shell displacements.

## 14. Examples, verification and debugging

### 14.1 Running the model

From the repository root with stable Rust/Cargo and Git access to the versions of Fabrica and Prodeo Diff pinned in `Cargo.toml`, build/test using the commands in [`README.md`](README.md). For the normal complete regression suite and the physical tyre plots:

```bash
cargo test --release
python3 examples/tyre_validation_report.py --setup setup_01.json --speed-kph 100
python3 tools/pneumovis.py
```

See [`docs/README.md`](docs/README.md) for the broader validation and setup catalogue. The report and plotting tools need their documented Python dependencies. Examples either export CSV or create plots from CSV; none of these commands need a proprietary tyre data file beyond the chosen setup/dependencies.

### 14.2 Reproduce derivative, pressure and flattening studies

The following commands use the same full-spin configuration described above. They are examples of *how to run* the scripts; they are not fresh results recorded by this documentation commit.

The positional arguments of `tyre_smoothness_study` are case, pressure psi, load step N, FD perturbation degrees, speed km/h, central camber degrees, minimum and maximum target load N, corner selector (all/fl/rl), and optional output mode (panels/flattening/peak). Default output compares AD and finite difference stiffnesses.

```bash
cargo run --release --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 100 0.001 100 0 1000 12000 all \
  > stiffness.csv

cargo run --release --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 3000 0.001 100 3 2000 8000 all panels \
  > pressure_panels.csv

cargo run --release --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder_membrane_pressure 25 3000 0.001 100 3 2000 8000 all panels \
  > membrane_panels.csv

cargo run --release --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 3000 0.001 100 3 2000 8000 all flattening \
  > flattening.csv

cargo run --release --example tyre_smoothness_study -- \
  candidate_smooth100_shoulder 25 3000 0.001 100 3 2000 8000 all peak \
  > peak_mu.csv
```

In the pressure and flattening example, loads are 2/5/8 kN. For a peak-mu-versus-camber curve run the peak mode at successive camber values rather than holding angle of slip fixed. The code's target load is set via a nominal compression and the actual resulting Fz is reported; use the actual load column when a non-default normal law changes the load. The pressure diagnostic reports the pressure/shear at sampled panels, whereas flattening mode samples the material deformation along the ribs. The latter reports pure normal-load displacement (rather than the complete production longitudinal crown mismatch) and passage gradients. See source headers for exact field names and units.

The dedicated reusable plot script runs the Rust example itself or consumes existing CSV:

```bash
python3 examples/plot_tyre_flattening.py \
  --case candidate_smooth100_shoulder \
  --pressure-psi 25 --speed-kph 100 \
  --loads-kn 2 5 8 --cambers-deg 0 3

python3 examples/plot_tyre_flattening.py \
  --csv flattening.csv --midspan-only
```

This produces rainbow rib-wise deformation and gradient plots plus centre-of-patch cross-width plots; files go under `results/tyre_flattening/` by default. Use `--output-dir` to isolate studies. The older standalone flattening diagnostic is [`examples/tyre_shell_flattening.rs`](examples/tyre_shell_flattening.rs). It provides an independent way to inspect production coordinates and mesh studies. For ordinary force derivatives on a supplied setup, [`examples/plot_tyre_fy_derivatives.py`](examples/plot_tyre_fy_derivatives.py) produces a derivative SVG:

```bash
python3 examples/plot_tyre_fy_derivatives.py --setup setup_01.json --pressure-psi 25
```

Its setup-based results are not necessarily the full-spin candidate; explicitly configure the compared physical switches.

### 14.3 Where to begin when a plot is discontinuous

Use a physical isolation sequence before trying output smoothing or a different AD library:

1. Fix pressure, thermal initial state, speed, exact load definition, slip units and spin factors. Compare AD and re-equilibrated central FD at several perturbations; report failures, do not interpolate across them.
2. Ensure the equilibrium residual is small at each point and that camber derivatives use a force-neutral longitudinal condition if that is the intended experiment.
3. Inspect rib limits, widths, chord length and integrated pressures versus Fz. A shoulder entering/leaving the patch, hard lift-off or an active pressure-set change can create a real change of slope. Compare projected pressure with the uniform-width membrane-pressure diagnostic on the same footprint.
4. Remove shear-induced contact roll alone; distinguish its pressure/geometry effect from its kinematic camber factor. Next isolate normal-load flattening x and y individually on an identical pressure field. Plot D_x, D_y, their passage gradients and their x=0 cross-width distributions.
5. Inspect force-induced Tiber bending, yaw rotation, warp and axial strain using the individual switches and pinned construction. Check the modal convergence and load bases; distinguish actual strain changes from rib remapping.
6. Disable local friction slope and then distance reduction/flash feedback. Compare normal grip against the high-grip diagnostic. If the stiffness becomes smooth only with artificially high grip, local sliding is mediating the discontinuity: the two-dimensional shear cap couples longitudinal and lateral demand.
7. Compare coarse and denser lateral/longitudinal discretisations on the same law. Keep the longitudinal mesh uniform for this specific diagnostic; do not mistake the adaptive grid itself for physical discontinuities.
8. Check pressure field smoothness and load conservation, finite-difference convergence and actual tyre force residual before accepting a new configuration. A smooth line obtained by filtering calculated forces is not a correction of the underlying model.

At tiny nominal slip but finite camber, local longitudinal creep from spin and flattening can already consume sliding capacity. Even at precisely zero resultant Fx, opposing local longitudinal forces need not vanish. Thus pressure changes the Coulomb availability for lateral camber thrust; a zero global longitudinal force does not guarantee full adhesion. Also the pressure and footprint change the **elastic deformation itself** because the normal-load shell operator is forced by the distributed pressure. This is why it is useful to separate footprint, resolved-pressure and normal-load displacement comparisons.

### 14.4 Regression priorities

The existing source-level tests are grouped alongside their implementation. In particular:

- `natural`: shape convergence, laminate coefficients and condensed structural properties.
- `orma`: pressure integral/load closure, symmetric footprint, lift-off and pressure/modal strategy checks.
- `tiber`: Fourier mode convergence, longitudinal compliance, stiffness/ratio consistency and passive/active profile agreement.
- `stria`: stick/slip bounds and smooth transition derivative matching, distance-dependent grip, stiffness weighted by sticking length, compact force and moment quadrature.
- `thermos`: conservative thermal links, analytic semi-infinite constant-flux response, variable-spacing kernel and active time derivatives.
- Full-vehicle tests: staged tyre evaluation, state derivatives and passive/active agreement, transient stability and the road-enveloping examples.

For code changes run the full release tests as well as specific module filters, and regenerate the standard pure lateral, pure longitudinal, camber, Fz/pressure stiffness and loaded-radius curves. Relaxation changes should additionally be assessed on step inputs and in the full vehicle. Ground/contact changes warrant nonperiodic bumps and reverse/standstill checks. Performance-sensitive changes should benchmark both passive vehicle RHS and differentiation, since an optimisation in one can make the other slower.

## 15. Source map and modelling limitations

### 15.1 Recommended reading order for a new engineer

The following is the shortest path through the implementation without skipping its physics:

| Step | Open these files | Look for |
| --- | --- | --- |
| 1 | [`bus.rs`](src/bus.rs), [`pneumos.rs`](src/pneumos.rs), [`pneumos/variants.rs`](src/pneumos/variants.rs) | TyreData, Pneumos, state registration, parametrise, staged evaluation |
| 2 | [`natural.rs`](src/pneumos/natural.rs), [`natural/laminate.rs`](src/pneumos/natural/laminate.rs), [`natural/solver.rs`](src/pneumos/natural/solver.rs), [`natural/contact.rs`](src/pneumos/natural/contact.rs) | Construction inputs, shell reference and condensation |
| 3 | [`trochus.rs`](src/pneumos/trochus.rs), [`altus.rs`](src/pneumos/altus.rs), [`altus/normal_contact.rs`](src/pneumos/altus/normal_contact.rs) | Slip, loaded radius, Fz, wheel moments |
| 4 | [`orma.rs`](src/pneumos/orma.rs), [`orma/footprint.rs`](src/pneumos/orma/footprint.rs), [`orma/projection.rs`](src/pneumos/orma/projection.rs) | Rib geometry, pressure, forces passed to shell |
| 5 | [`tiber.rs`](src/pneumos/tiber.rs), [`tiber/fourier.rs`](src/pneumos/tiber/fourier.rs) | Unit shell responses, modal stiffness matrices, force/moment coupling |
| 6 | [`tiber/longitudinal.rs`](src/pneumos/tiber/longitudinal.rs), [`tiber/passage.rs`](src/pneumos/tiber/passage.rs), [`tiber/dynamics.rs`](src/pneumos/tiber/dynamics.rs) | Axial stiffness and strain (separate), fast evaluation over passage, force relaxation |
| 7 | [`orma/projection/roll.rs`](src/pneumos/orma/projection/roll.rs), [`orma/projection/flattening.rs`](src/pneumos/orma/projection/flattening.rs) | Roll from shear-induced load, normal-load material displacement |
| 8 | [`materia.rs`](src/pneumos/materia.rs), [`stria.rs`](src/pneumos/stria.rs), [`stria/passage.rs`](src/pneumos/stria/passage.rs), [`stria/sliding.rs`](src/pneumos/stria/sliding.rs) | Rubber modulus/grip, passage loop, local combined-slip law |
| 9 | [`limen.rs`](src/pneumos/limen.rs), [`thermos.rs`](src/pneumos/thermos.rs) | Stopping, energy protection, bulk thermal states and pressure |
| 10 | [`equilibrium.rs`](src/pneumos/equilibrium.rs), [`examples/tyre_smoothness_study.rs`](examples/tyre_smoothness_study.rs), [`vehicle/tyres.rs`](src/vehicle/tyres.rs) | Equilibrium, exact active derivatives, full-vehicle orchestration |

Additional repository documents: [model catalogue and modularity](docs/tyre_modularity.md), [vehicle equations and state vector](docs/MODEL.md), [road enveloping](docs/tandem_cam.md), [TreadSim mapping](TREADSIM_MAPPING.md), and [documentation guide](docs/README.md).

### 15.2 The dividing line between physics and engineering approximation

- Natural shape uses a discretised inflated laminate energy model. Its calibrated effective ply and bending properties are not necessarily the ply properties of a real racing tyre; validate the resulting inflated section and stiffnesses.
- The coupled Fourier shell is a linearised static tangent about the unloaded inflated section with fixed beads. Online pressure/speed secants and width-warp factors are fast approximations to re-solving the prestressed system. Static compliance is not a dynamic belt-wave or modal mass/damping solver.
- Orma uses reduced footprint/support/projection strategies built from this construction, or prescribed-crown alternatives. Finite modal order, quadrature, unilateral constraints and shoulder rounding affect derivatives. Smooth pressure regularisation trades exact active-set enforcement for a smoother admissible pressure solution.
- The shell-flattening field is a one-pass static normal-load evaluation on a nominal passage; it does not solve a two-way nonlinear normal/shear shell/contact equilibrium every time step. Material-band and Fourier truncation determine its spatial resolution.
- The brush is spatially resolved but quasi-steady in passage: the input belt, carcass, pressure and base temperatures are frozen for a traversal. Fast force transients use three lumped states and low-speed memory rather than transporting a dynamic tread field between RHS evaluations.
- The stiffness-ratio relaxation length is approximate and derived from continuum full-adhesion stiffness, the actual sticking-length fraction and structural spring stiffness, with a minimum length. The instantaneous tangent of nonlinear Fy/Fx is not used; there is no second brush pass and no separate empirical Cgamma relaxation state.
- Thermos averages the solid around the circumference; its flash history is local to a passage. Gas volume is held fixed. Belt/rubber hysteresis and temperature/grip response are effective loss models.
- Principia and Lentus are empirical references. Arcus and Corona do not have the same natural-shell compliance as Forma. Enabling a similarly named setup key is not proof of equivalent physical fidelity.

### 15.3 Versioning

This README documents the physics of the source revision named at the top, with links to the reorganised source files. Older studies, comparison results and more historical context are preserved in the [previous tyre README at that source revision](https://github.com/111-simulations/toy-vehicle/blob/406dd972ace2995006ffdd18854ff18768e5eaf7/README_Tyre.md). This version reorganises the technical derivation around the actual evaluation sequence, separates implemented equations from explanatory theory, and provides source references for future changes. When modifying a submodel, update its equation, units, configuration/default description, runtime input/output description and verification instructions together.
