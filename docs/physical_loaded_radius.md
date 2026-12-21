# Physical loaded-radius validation

Koutný §5.1 obtains the static load by differentiating energy with respect to hub approach. Section 5.2 adds the reinforced belt, using a prescribed planar contact segment with tangent continuity and a length constraint. This branch tests the same energy and contact principle on the existing multirib shell tangent. The shell permits circumferential stretch and uses unilateral contact cells. [Koutný, Geometry and Mechanics of Pneumatic Tires, pp. 52–59](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=55)

## Equations

The fixed-pressure tangent is linearised about the inflated equilibrium with fixed beads. It is the second variation of $U_{\rm carcass}+U_{\rm belt}-p_g V$. The reference already balances pressure and casing prestress. A sealed cavity adds a positive Hessian term. If $p_{\rm abs} V^\eta = \mathrm{const}$,

$$
H_{\rm sealed}=H_{\rm fixed\,p}+
\frac{\eta p_{\rm abs}}{V_0}\nabla V\,\nabla V^T.
$$

Only the axisymmetric mode changes to first order in cavity volume. The exporter gives the Hessian per radian, so the code divides the rank-one term by $2\pi$. The sealed sensitivity uses $\eta=1.4$ and atmospheric pressure of 101325 Pa. The stationary sweep otherwise uses fixed gauge pressure. Both calculations use the same unloaded shape at each reference pressure.

For approach $\delta=R_0-R_{\rm loaded}$, let $q$ be the shell displacement, $Gq$ its inward displacement in the normal cell basis, and $g$ the unloaded road gap. The quadratic constrained equilibrium is

$$
\min_q \frac12 q^T H q\quad\text{s.t.}\quad g+Gq-\delta\mathbf1\ge 0.
$$

For normal reactions $\lambda\ge 0$, define $C=GH^{-1}G^T$. Contact gives

$$
s=g+C\lambda-\delta\mathbf1\ge0,\quad
\lambda_i s_i=0,\qquad F_z=\mathbf1^T\lambda.
$$

This is the load derivative of the equilibrated energy. The audit solves with $F_z$ prescribed and returns $\delta$. Within an active set $A$, the corresponding tangent for a prescribed hub height is

$$
K_z=\frac{\partial F_z}{\partial\delta}
   =\mathbf1^TC_{AA}^{-1}\mathbf1.
$$

The shell potential includes the reduced laminate bending term $U_D=\tfrac12\int\Delta\boldsymbol\kappa^T D\,\Delta\boldsymbol\kappa\,dA_0$. The full reference already retains $D_{11}$ in hoop curvature, $D_{66}$ in twist and $D_{22}$ in meridional bending. The sensitivity run zeros the first two terms in the belt only. It leaves the inflated shape, casing bending, meridional belt bending, prestress and in-plane $A$ unchanged. This is an isolated tangent sensitivity. Rebuilding the shape with different plies is a different calculation.

## What the check establishes

The production setup's 25 psi front shell gives 411, 480 and 531 kN/m at 4, 6 and 8 kN. The corresponding rear values are 428, 471 and 540 kN/m. The front's compression over the same points is 13.43, 17.94 and 21.92 mm. Increasing the front mesh from 12 to 16 segments per half region while refining the harmonic basis and circumferential stations gives 415, 478 and 529 kN/m. The excess over the 250–350 kN/m target survives discretisation refinement.

With belt hoop and twist flexure removed, the front compresses about 0.4 mm more. At 6 kN its tangent is 476 kN/m. Flexure changes the local pressure support, which is more sensitive to the contact grid than the hub load–deflection curve. Sealed air moves the front 6 kN tangent up to 598 kN/m on this reference. It cannot supply the missing compliance.

The tangent is based on a linearisation at the inflated, unloaded shape. The moving contact boundary changes which cells carry load, while the casing tangent and prestress remain fixed. The audit does not establish whether those large-deformation effects would close the gap. It also does not include vertical rubber compression, camber, spin or road-plane shear. The production normal projection operates on a given load and a prescribed footprint. Its depth variable is specific to that construction and cannot replace the hub approach directly.

The dense reference is intended for validation and for generating coefficients at initialisation. The fitted shell option described below evaluates the force before contact preparation, so the footprint receives the resulting normal load without a nested iteration. The spring–damper remains available for every tyre family.

## Reproduction

```sh
cargo build --release --example tyre_contact_meridian
OPENBLAS_NUM_THREADS=1 python examples/tyre_loaded_radius_audit.py \
    target/release/examples/tyre_contact_meridian setup_01.json meridians > loaded_radius_audit.csv
python examples/plot_tyre_loaded_radius.py loaded_radius_audit.csv loaded_radius_validation.png
```

The Python reference requires NumPy and SciPy. The plotting script requires Matplotlib. The default comparison uses 128 harmonics and 81 angular contact stations.

## Chord discrepancy and runtime design

The independent fixed-approach equator reconstruction gives 75.62 mm for the 11×17 at 21.4 mm, versus 99 mm in Table 6.4.2. Differentiating the integrated §5.2 belt and foundation energy, then matching 5.884 kN, gives 20.64 mm approach and a 73.19 mm chord. Including the tangential displacement in the Cartesian road tangency and perimeter equations gives 72.08 mm at the book's approach. Both checks leave the discrepancy open. The radial coefficients printed on p. 56 also disagree with the preceding energy. For example, the static circumferential term derived from the energy is \(+k_v R_A^4 v/T\) in the fourth-order equation. The reconstruction uses the energy-derived coefficients. The tests give no basis for changing them to fit the contact chord. [Koutný, pp. 55–58 and Table 6.4.2](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=58)

### Casing and belt energy

Use the inflated, spinning configuration of the same bonded construction as the equilibrium reference at each operating point. For a prescribed wheel centre height and camber, solve for one loaded tread and casing shape with fixed rim beads and unilateral road contact. The casing cords contribute through the strain along their directions and the pressure-generated prestress. For the belt and casing laminates, a shell energy can be written

$$
U_{\rm laminate}=
 \frac12\int
 \left[
 \boldsymbol\epsilon^T A\boldsymbol\epsilon
 +2\boldsymbol\epsilon^T B\Delta\boldsymbol\kappa
 +\Delta\boldsymbol\kappa^T D\Delta\boldsymbol\kappa
 \right]\,dA_0 .
$$

These strains and curvature changes refer to the stress-free construction. If solving incrementally from the inflated shape, retain the existing prestress in the first and second variations. Hoop and transverse belt bending enter as curvature changes. The existing zero-bending sensitivity removes only belt hoop and twist flexure, so it cannot determine the contribution from transverse bending. Use the same loaded surface to compute cavity volume. Minimise the combined material, gas and centrifugal potential with contact constraints. At prescribed angular speed the centrifugal term is \(-\tfrac12\omega^2\int r_\perp^2\,dm\). The normal reaction sum is the load. This formulation counts pressure work once. Adding the stiffness difference between the earlier linear shell and air-only curves would also add differences in their assumed loaded shapes.

### Ground-to-hub distance and coupling

For a flat road \(h=z_{\rm hub}-z_{\rm road}\). For a local road plane with unit normal \(\mathbf n\), use the signed distance \((\mathbf x_{\rm hub}-\mathbf x_{\rm road})\cdot\mathbf n\) if the rest of the vehicle uses the same normal convention. The current chassis uses the vertical difference. Define compression by \(\delta=h_{\rm touch}-h\), with \(h_{\rm touch}\) the first-contact hub height of the unloaded tyre at the specified inflation, speed and camber. For an axisymmetric inflated crown on a flat road and the sign convention of the reference solver,

$$
h_{\rm touch}=\max_y\big[r_{\rm crown}(y;p,\omega)\cos\gamma-y\sin\gamma\big].
$$

The cambered contact solve projects the initial gap and compliance into the road-normal direction. An illustrative normal-only front shell solve with 96 modes and 81 stations at 6 kN and 25 psi gives \(h=332.47\) mm upright and \(332.87\) mm at 3°. The pressure centre moves by 27.9 mm. This linear-shell sensitivity does not validate physical F1 camber deflection.

To include lateral force, apply the lateral tread traction to the same shell and let its displacements alter the normal gaps. In-plane traction and the eccentric normal reaction together give \(M_x=hF_y+y_{\rm cp}F_z\) about the hub. This moment describes the loading from the resolved tractions and should not be applied a second time. In a reduced model the existing carcass force state can supply the lateral load, with a prescribed lateral traction shape to avoid a second brush pass. Mirror symmetry gives \(h(\gamma,F_y)=h(-\gamma,-F_y)\) for symmetric construction on flat ground, with allowable leading corrections in \(\gamma^2,\gamma F_y,F_y^2\) where the response is differentiable.

### Cost and initialisation

The current Rust path uses the chassis hub height and its rate to compute the existing spring and damper load. The contact patch then consumes that load. Its shell-roll calculation can change footprint and pressure centre while the spring law stays independent of contact deformation.

A one-thread Python timing of the front 25 psi shell audit with 96 modes, 81 stations and 24 strips took about 1.0 s to build the modal kernel, 100 ms to project the dense road-normal matrix at one camber, and 27–161 ms per active-set load case over a 4–8 kN, 0–5° sweep. These are reference timings. A geometrically nonlinear reference would require additional equilibrium updates.

Run the reference at initialisation and fit the **forward** static law \(F_z(\delta,p_g,\omega^2)\), sampling densely in height or using load-controlled points converted to compression for fitting. A compact option is a polynomial factored by \(\delta\) with a constrained positive stiffness on the operating domain. A separate analytic first-contact height accounts for unloaded growth with pressure and speed. Validate held-out radius, force and tangent errors and retain the existing normal damping. Camber and lateral force can be added as small, symmetry-consistent terms if their sensitivities justify them. Runtime then consists of evaluating the first-contact height, compression, a few coefficients and the normal force. The vehicle already knows the hub height, so its force evaluation needs no inversion or contact iteration for this law.

## Rust loaded-radius strategies

Select the vertical law with the corner key `tyres.<corner>.loaded_radius_model`.

| Value | Elastic force calculation |
| --- | --- |
| `spring` | Configured linear spring. This remains the default for existing setups. |
| `shell` | Finite-geometry construction shell sampled and fitted at initialisation. |
| `shell_linear` | Original inflated-tangent shell fit for comparison. |
| `shell_direct` | The same upright shell using live unilateral contact solves for comparison. |

Both shell choices require a natural construction on the configured corner. The vehicle continues to supply the ground-to-hub height \(h\). The radius strategy computes \(F_z\) and shares the existing vertical damping and lift-off handling. Camber and lateral force affect the existing footprint and in-plane calculations. They are omitted from this vertical law.

At each sampled pressure and angular speed the reference solves the free inflated/rotating equilibrium and constructs modal strip compliance, including the centrifugal contribution to the steady rotating tangent. With reflection symmetry across the tyre and across the patch centre, the contact point unknowns can be grouped in mirrored cells. The height-controlled contact solves \(s=g+C\lambda-\delta\mathbf1\), with \(s,\lambda\ge0\) and \(s_i\lambda_i=0\). The load is \(\sum_i\lambda_i\). The direct solver linearises force with respect to height on the active support for autodiff.

The original linear fit samples 49 compressions through 40 mm, at 65%, 100% and 135% of the nominal gauge pressure and at 0 and 260 rad/s. It fits \(F_z=x\sum_{j=0}^5 a_j T_j(2x-1)\), where \(x=\delta/(40~\mathrm{mm})\). This sets force to zero at first touch. The fit is checked for monotonicity and continued beyond the sampled compression by its terminal slope. The first-touch radius and elastic force are interpolated quadratically in gauge pressure and linearly in \(\omega^2\). Pressure and spin transition smoothly to the sampled limits outside the range. The fitted law has no live equilibrium, matrix solve or load inversion. Inflation is the instantaneous gauge-pressure state. The normal shell tangent uses that pressure as its reference for the static contact calculation.

The shell returns hub load only. The contact patch still solves its own footprint and pressure distribution at that resultant. The original linear fit inherits the stiffness of the prestressed linear shell, including its discrepancy with the 250–350 kN/m target. The updated finite-geometry fit and its initialisation are described in [Finite geometry loaded radius](finite_geometry_loaded_radius.md).

~~~sh
cargo test --release --all-targets
TEST_LOADED_RADIUS_MODEL=shell cargo test --release --test vehicle --test low_speed_vehicle
cargo run --release --example lap -- shell
cargo run --release --example tyre_loaded_radius_bench -- timing
cargo run --release --example tyre_loaded_radius_bench -- forces
~~~

### Release measurements

Single-core median timings on the development machine. Vehicle comparisons use the same 3.5 kN front and 4.5 kN rear normal loads. An evaluation is one vehicle RHS call.

| Vertical law | Passive vertical update | AD8 vertical update | Passive vehicle | AD8 vehicle |
| --- | ---: | ---: | ---: | ---: |
| Spring | 8 ns | 40 ns | 0.353 ms | 1.212 ms |
| Live shell | 9.60 ms | 9.17 ms | 13.07 ms | 14.76 ms |
| Fitted shell | 51 ns | 437 ns | 0.321 ms | 1.217 ms |

Original linear-fit vehicle initialisation took 8.2–8.6 s, compared with 0.8–0.9 s for the spring. The vertical update timings include assigning its input scalars. Complete vehicle timing also reflects the different equilibrium ride heights. The original linear fit and spring both completed the 3 s acceleration and steering run. The live shell completed a 20 ms integration smoke with the four-corner vehicle and supplied its start Jacobian.

Across 36 front cases at 20, 25 and 30 psi, 0, 85 and 170 rad/s and hub heights from 328 to 342 mm, the fit differed from live contact by at most 15.3 N in force and 11.7 kN/m in tangent. Compared with the independently assembled Python shell solved at the sampled operating points, the maximum front discrepancies were 41 N in force and 31 kN/m in tangent. This latter comparison includes interpolation between the Rust operating points and the discrete contact datum. At 25 psi and zero speed, front tangent stiffness in the fit is about 408–547 kN/m around the 4–8 kN load range.
