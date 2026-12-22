# Tyre model dimensional audit

The complex tyre now computes local normal pressure and shear stress in Pa. The
compound supplies a distributed stiffness in N/m³ for each stress/deflection law.
The brush integrates stresses, moments, elastic energy per area and frictional
power density with one area weight per sample. The setup, bus fields, force
laws, and spatial stepping order retain their previous meaning.

## Original conventions and changes

TreadSim uses line loads because its element advances along a strip of fixed
width. For a strip of width `w` [m], a pressure `p` [Pa] becomes a line load
`w*p` [N/m]. The old Rust path still used a normal line load and a strip
stiffness `w*G/t`, even though the existing shear components `tau_x`, `tau_y`
were already in Pa. As a result, forces and friction heat used area weights,
while normal-force weighting and compression energy used longitudinal weights.
The conversion removes this split without changing the passage model.

| Quantity | Before | Now | Code |
| --- | --- | --- | --- |
| Normal contact load profile | `normal_line_pressure` [N/m] | `normal_pressure` [Pa], based on `mean_contact_pressure = Fz_rib/A_rib` | `ContactPatch`, `ContactRib` in `src/pneumos/orma.rs` |
| Local shear response | `G/t` [Pa/m], with a second `line_stiffness = w*G/t` [N/m²] for adhesion and the positive-stiffness gate | `tread_stiffness_per_area(G)` [N/m³] for shear stress and the gate | `Compound` and `BrushModel::evaluate_ribs` |
| Coulomb limit | `mu * normal_line_load / w` [Pa] | `mu * normal_pressure` [Pa] | `BrushModel::evaluate_ribs` |
| Tangential stiffness diagnostic | Sum of `G*A` [Pa·m²], divided by thickness at publication | Sum of `k_s*A` [N/m], with `G_avg = K*t/A_total` [Pa] | `Passage`, `BrushModel::forces`, `Compound::tangential_stiffness`, existing `TyreData` fields |
| Adhesion stiffness estimate | `sum((w*G/t)*L²/2)` [N] | `sum((G/t)*A_rib*L/2)` [N per unit slip, or N/rad for the small-angle lateral diagnostic] | `BrushModel::evaluate_ribs` |
| Compression law | `t*p_membrane(x)/E_comp` [m] | `p_membrane(x)/k_n` [m], with `k_n = E_comp/t` [N/m³] | `BrushModel::evaluate_ribs`, `Compound::tread_stiffness_per_area` |
| Compressive elastic energy | `0.5 * Fz_line * compression * dx` [J] | `0.5 * p_z * compression` [J/m²], integrated over sample area | `BrushModel::evaluate_ribs` |
| Tangential elastic energy | Shear stress times recovered deflection, times width and step | Same energy per area [J/m²] with the shared sample area weight | `BrushModel::evaluate_ribs` |
| Friction heating, forces and moment | Local shear stress [Pa] and sliding power density [W/m²] multiplied by samples of the strip area | Same local stresses and flux, using one named area weight per sample | `BrushModel::evaluate_ribs` |
| Mean friction | `sum(mu * Fz_line * dx) / sum(Fz_line * dx)` | `sum(mu * p_z * dA) / sum(p_z * dA)` on the same active samples | `BrushModel::evaluate_ribs` |

The public line-load methods `ContactPatch::normal_line_pressure` and
`Compound::tread_line_stiffness` have been replaced by `normal_pressure` and
`tread_stiffness_per_area`. Callers now supply a mean contact pressure or a
modulus respectively. `ContactRib::area` and `mean_contact_pressure` provide
the geometry-based conversion. The original appendix symbols and their Rust
equivalents are listed in [TREADSIM_MAPPING.md](../TREADSIM_MAPPING.md).

## Mathematical equivalence and integration

For an effective rectangular rib let `L = 2*a` [m], `A = w*L` [m²], and
`p̄ = Fz_rib/A` [Pa]. The parabolic pressure is zero at both edges and outside
the rib. Inside it is `p_z = (3/2)*p̄*(1−(x/a)²)`. Multiplying by `w` recovers
the former `3*Fz_rib*(1−(x/a)²)/(4*a)` [N/m]. The exact area integral returns
`Fz_rib`. The crown calculation still assigns each rib the same fraction of
normal load as its fraction of area. Each effective rib uses its own
area-averaged chord, so there is no assumption that all ribs have the same
length.

The downstream TreadSim sample positions, including the zero-pressure
trailing edge, were retained. For `n` intervals, `dx = L/n` [m], and each
sample represents `dA = w*dx` [m²]. The discrete parabolic integral is
`Fz_rib*(1−1/n²)`. This known quadrature error is part of the existing spatial
discretisation. It is not an additional rescaling of tangential loads or the
global normal force. The normalised friction diagnostic uses the same local
pressure and area in its numerator and denominator.

The elastic and sliding equations use `k_s = G/t` [N/m³], tread deflection
`e` [m], and `tau = k_s*e` [Pa] in adhesion. The limiting deflection in sliding
is `mu*p_z/k_s` [m]. The previous formulation compared `w*k_s*|e|` with
`w*mu*p_z`, giving the same branch and limit for positive width. The old seed,
stick/slip and re-adhesion logic, and zero-force treatment at the edges have
been kept. The per-node increments are `tau_x*dA` and `tau_y*dA` [N], and
`(x*tau_y−y_eff*tau_x)*dA` [N·m]. The travel time per sample is still
`dx/(omega*R0)` for positive rolling speed [s].

Friction loss is `max(0,−tau·v_sliding)` [W/m²], integrated once over `dA`.
The tread compression and shear store elastic energy per area of
`0.5*p_z*compression` and `0.5*tau·e_actual` [J/m²]. Their area-integrated sum
is `rubber_elastic_energy` [J]. The conversion to hysteresis heat uses the
existing `2π * passage_frequency * tan(delta)` factor [1/s]. The thermal map
then distributes already-integrated watts to cells, so it does not multiply by
the strip area again.

## Other submodels and quantities

These modules were checked for conversions that could incorrectly introduce
or remove width, thickness or other integration weights.

| Files and functions | Dimensional result |
| --- | --- |
| `contact_patch.rs`, `contact_patch/profile.rs`, footprint construction and crown quadrature | The membrane area is `Fz/p` [m²]. The pressure softening has units Pa and the small-area cutoff has units m². `x²/(2R)` and the even crown coefficients give surface drops in m. The crown quadrature integrates chord length over lateral distance to obtain area. The interpolation coordinates and shape factors are dimensionless. |
| `compound.rs`, `pressure_friction`, `temperature_friction_factor`, `rubber_moduli`, `treadsim_friction` | Pressure sensitivity [1/Pa] and speed sensitivity [s/m] form dimensionless multipliers. Gaussian decay [1/K²] multiplies squared temperature difference. Reduced frequency is dimensionless. Rubber shear storage and effective compression moduli are in Pa and their loss tangent is dimensionless. |
| `loaded_radius.rs`, `LoadedRadius::vertical_force` | The radius difference and normal compression rate are in m and m/s. Whole-wheel coefficients [N/m, N·s/m] produce the resultant load [N]. The force smoothing scale is in N, with a dimensionless final scale factor. |
| `wheel.rs`, `WheelModel::kinematics`, `forces`, `dynamics`, `vertical_dynamics` | `omega*R0` and road velocities are m/s. Slip ratio is dimensionless and the slip angle is in rad. The rolling-resistance coefficient is a moment arm in m, so the resultant moment is N·m. Net torque over wheel inertia gives rad/s², and net vertical force over unsprung mass gives m/s². |
| `structure.rs`, `belt_tension`, `stiffness`, `treadsim_belt`, `dynamics` | The belt is a beam or ring at this scale. Its `J` [m⁴], bending rigidity [N·m²], axial rigidity [N], and linear mass [kg/m] are cross-section reductions needed by the existing equations. Inflation force `p*R*w` and centrifugal force `mass_per_length*(omega*R)²` both give hoop tension in N. Beam decay has units 1/m and curvature has units 1/m. Carcass point-load rates are N/m and torsional rate is N·m/rad. Relaxation times are length over smoothed speed [s]. |
| `thermal/mapping.rs`, `ContactThermalWeights` | Column weights are dimensionless. They interpolate temperatures in K and distribute already-integrated powers [W] and contact areas [m²] conservatively. |
| `thermal/network.rs`, `ThermalNetwork::assemble`, `rates` | Cell capacity is density times volume times specific heat [J/K]. Conductance is conductivity times face area over thickness [W/K]. Through-thickness resistances are combined per area before converting to a conductance. A heat-transfer edge appears with opposite signs in its two nodes, and net power divided by cell capacity gives K/s. |
| `thermal/mod.rs`, `ThermalModel::parametrise`, `dynamics`, `q_belt_hyst` | Gas mass uses absolute pressure and kelvin, while the bus carries gauge pressure. The pressure/temperature derivative is in Pa/K. Heat transfer coefficients use W/(m²·K) and multiply exchange area before driving a nodal rate. Belt hysteresis uses integrated structural and flattening energies [J] times rotation rate and loss tangent. |
| `pneumos.rs`, `bus.rs`, `tyre_simple.rs` | The bus aggregates force, moment, state and patch diagnostics. `tangential_stiffness` is a patch force/deflection diagnostic [N/m]. The legacy Pacejka evaluator uses resultant forces proportional to load and a dimensionless friction coefficient. It has no local tread stress field to convert. |
| `equilibrium.rs`, `TyreEquilibriumSolver` | The solver balances longitudinal and lateral deflections in m and torsion in rad. Its Broyden norm acts on numerical SI coordinates, which makes its conditioning dependent on the relative metre/radian scales. Solver equations and tolerances were preserved. |

## Verification

The command `cargo test --offline --no-fail-fast --test tyre --test tyre_thermal
--test tyre_autodiff` exercised the updated implementation. The pressure test
checks a rib's 125 kPa mean, 187.5 kPa centre, zero edge/exterior pressure and
the area-integrated 4 kN normal load. The compound test checks local stiffness
in N/m³ and integrated stiffness in N/m. The independent TreadSim fixture and
multi-rib force/moment fixture pass with their original reference values.

The new thermal test isolates normal compression with a single rib, zero
friction, uniform temperature, zero belt loss, and prescribed constant rubber
loss tangent. For `n` downstream samples the mean of the squared parabola
`(1−(x/a)²)²` is `(8/15)*(1−n⁻⁴)`. Above the lift-off rounding band this gives
the independent compressive energy result
`E = (3/5)*Fz*p_membrane*t/E_comp*(1−n⁻⁴)`. The test checks the predicted
hysteresis power against the rate of energy stored in the rubber thermal cells.
This exercises width, thickness and quadrature factors independently of the
brush's stress integration. The existing friction heating, thermal
conservation, lift-off and autodiff tests also pass.

| Suite | Result |
| --- | --- |
| Tyre mechanics | 38 passed, one existing 8 kN/1° lateral calibration failure. The baseline and refactor both gave `Fy = −5423.529528396232 N`. |
| Tyre thermal | 13 passed, including the analytical compression test. |
| Tyre autodiff | 6 passed. |

An independent pre/post replay used 1,620 instantaneous tyre operating points.
It varied all four corners, speeds 0/13/30 m/s, loads 0/10⁻⁷/1/2000/8000 N,
slip angles −5/0/+2°, imposed longitudinal slip ratios −0.12/0/+0.06, and uniform
tread temperatures 50/80/100 °C. Gauge pressure was 175 kPa, camber 0.03 rad,
and carcass states `dx = 0.003 m`, `dy = 0.005 m`, `dtheta = 0.007 rad`.
Across 36 outputs the maximum absolute difference divided by
`max(1, abs(reference))` in the reported SI units was `1.22e-14`. Maximum
absolute differences were `7.28e-12 N` in brush `Fx`, `3.64e-12 N` in brush
`Fy`, `2.85e-13 N·m` in brush `Mz`, and `2.14e-14 K/s` in tread-temperature
rates. Normal load, membrane area and pressure rate matched exactly.

## Remaining model limitations

The lift-off regularisation below 10⁻¹² m² rounds the footprint geometry
towards zero more rapidly than the membrane area. Thus `Fz_rib/A_rib` there
grows as the geometric area collapses. The existing normal load still
integrates against this geometry, while rubber compression retains a bounded
pressure profile derived from the membrane pressure. Everywhere outside the
rounding band the two pressures coincide for the rounded-rectangle rib
integration model. A more physical low-load regularisation would require
changing the force/area or compression closure and checking both force and
heat limits as a separate model change.

The known lateral calibration miss, the hard sliding branch, the small-angle
adhesion stiffness estimate and the equilibrium solver's mixed coordinate
scaling remain part of the current model. The comparison project treats their
calibration and vehicle consequences separately from the unit conversion.
