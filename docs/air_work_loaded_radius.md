# Air-volume-only loaded radius

This static audit starts from the front and rear inflated production geometry at each reference pressure. The unloaded solve supplies the bead, crown, sidewall length and outer radius. The loaded calculation gives the casing and belt zero elastic energy. It keeps the equator and meridians inextensible and uses the crown as a rigid-width cross-section inside each sector. It introduces no stiffness calibration.

## Equator and sector volumes

As in Koutný §5.1, the equator consists of a flat road segment, a concentric free arc and two tangent transition arcs. The radius of a transition arc is (r_f). It is a geometric assumption and is tested at (0.30R_0), (0.45R_0) and (0.60R_0). For the structural equator (R) and hub clearance (h=R-\delta), the free-arc radius (B), join angle (eta) and contact half-chord (a) satisfy

$$
\cos\beta=\frac{h-r_f}{B-r_f},\qquad
a=(B-r_f)\sin\beta,\qquad
a+r_f\beta+B(\pi-\beta)=\pi R.
$$

The structural crown is shifted radially by the equator displacement at each angle. Crown profile and belt width are held fixed. Bead position and meridian arc length remain fixed. Away from the belt and bead attachment, the sidewall extremises enclosed volume. Its first integral is

$$
\sin\theta=A+B_s r^2,\qquad \frac{d\theta}{ds}=2B_s r.
$$

Here (	heta) is the meridian tangent angle measured from the positive radial direction. The calculation solves for the two endpoint angles with the geometry and length constraints. Integration in (	heta) allows the sidewall to turn back radially near the shoulder. A separate circular sidewall with the same endpoints and arc length tests the sensitivity to that meridian choice.

With (V_A(r)) the volume of the axisymmetric section swept around the axle at equator radius (r), the cavity approximation is

$$
V(\delta)=\frac{1}{\pi}\int_0^\pi V_A(r(\phi;\delta))\,d\phi.
$$

For each symmetric pair of meridians the axisymmetric volume uses (\pi\int (r^2-r_b^2)\,dy), including bead-to-shoulder and shoulder-to-centre contributions on both sides. The volume uses the structural inside reference already used in the shell audit. The outer loaded radius adds the tread offset to that structural clearance. This construction follows the §5.1 sector approximation. Angular sidewall compatibility and contact over the whole crown width are absent from this kinematic ansatz. [Koutný, Geometry and Mechanics of Pneumatic Tires, pp. 52–53](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=55)

## Gas work and outputs

Using isothermal sealed air with initial absolute pressure (p_{a0}=p_{g0}+p_{atm}), the air work against gauge pressure is

$$
W_{air}(\delta)= -p_{a0}V_0\ln\frac{V(\delta)}{V_0}
                 +p_{atm}[V(\delta)-V_0],
$$

$$
F_z=\frac{d W_{air}}{d\delta}=-p_g(V)V'(\delta),\qquad
K_z=\frac{p_{a0}V_0}{V^2}(V')^2-p_g(V)V''.
$$

The reference differentiates the calculated work using five-point differences and inverts the resulting force by a bracketed scalar solve. It uses no polynomial or spline fit. Refinement from 12 to 20 angular quadrature points per transition region, with the difference step reduced from 0.12 to 0.06 mm, moved the tangent by less than (10^{-6}) relatively across 48 checks.

| Axle, 25 psi | Load [kN] | Loaded radius [mm] | Tangent [kN/m] |
|---|---:|---:|---:|
| Front | 4 | 336.68 | 200.7 |
| Front | 6 | 326.15 | 182.1 |
| Front | 8 | 314.90 | 174.8 |
| Rear | 4 | 341.52 | 275.0 |
| Rear | 6 | 333.52 | 231.7 |
| Rear | 8 | 324.41 | 209.8 |

The front at 25 psi loses 0.498 L of its 67.19 L reference volume at 6 kN. With that geometry held fixed, evaluating at constant gauge pressure gives 5.93 kN instead of 6.00 kN. The radius response depends more on the geometrical deformation than on that gas-law correction.

The air-only model falls short of the 250–350 kN/m target for most working loads and softens with load. At 8 kN it predicts front loaded radii of 311.5 to 318.2 mm across the three transition arcs, all at 25 psi. Replacing the front volume-stationary sidewall with the fixed-length circular sidewall moves the 8 kN result by less than 0.02 mm. The 20 psi front reaches the nominal rim radius near 8 kN. The plot marks the continuation past this geometry limit. At low load the prescribed flat segment and fillets localise the deformation and give a steep initial tangent.

The air-only reference and the previous prestressed shell tangent solve different deformation fields. Their load difference includes the differences in geometry, constraints and prestress. A combined model would minimise gas and material energy at the same loaded shape with unilateral contact and updated prestress. The separate loaded-radius spring remains the production path.

## Reproduction

Use the meridian CSVs from the shell loaded-radius audit. Then run

```sh
OPENBLAS_NUM_THREADS=1 python examples/tyre_air_work.py meridians > air_work_sweep.csv
python examples/plot_tyre_air_work.py air_work_sweep.csv loaded_radius_audit.csv air_work_loaded_radius.png
```
