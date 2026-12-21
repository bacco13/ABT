# Pneumos tyre model

See [typed tyre and vehicle variants](docs/tyre_modularity.md) for model selection
and the inputs required by each tyre family. See also the
[implementation conventions](docs/tyre_code_conventions.md) for equation
Rustdoc, SI units, parameter ownership and regression checks.

The tyre in [`src/tyre`](src/tyre) follows the multi-rib tread-element
passage in the supplied TreadSim appendix, without turn-slip input. See
[`TREADSIM_MAPPING.md`](TREADSIM_MAPPING.md) for the coefficient-by-coefficient
mapping, equations, units, coordinate conversion and differences from the
appendix. A C1 radial-return approximation regularizes adhesion and sliding
by default. Set `brush_transition_fraction` to zero to use the appendix's
hard switches. Other contact and low-speed guards remain piecewise.

## Components

| Component | Source | Responsibility |
| --- | --- | --- |
| Trochus | [`trochus.rs`](src/tyre/trochus.rs) | Wheel kinematics, rolling resistance and rotational and unsprung dynamics |
| Altus | [`altus.rs`](src/tyre/altus.rs) | Loaded-radius strategy and vertical loads |
| Orma | [`orma.rs`](src/tyre/orma.rs) | Footprint, lateral rows and local normal contact pressure |
| Materia | [`materia.rs`](src/tyre/materia.rs) | Tread stiffness per unit area and local friction |
| Tiber | [`tiber.rs`](src/tyre/tiber.rs) | Carcass stiffness and belt motion |
| Stria | [`stria.rs`](src/tyre/stria.rs) | Tread passage, adhesion, sliding and force and moment sums |
| Limen | [`limen.rs`](src/tyre/limen.rs) | Low-speed force memory, combined friction limiting and thermal loss |
| Thermos | [`thermos/`](src/tyre/thermos) | Fixed thermal network, conservative contact mapping, and temperature and pressure derivatives |
| Pneumos | [`mod.rs`](src/tyre/mod.rs) | Corner setup, composition and staged bus evaluation |
| Equilibrium solver | [`equilibrium.rs`](src/tyre/equilibrium.rs) | Optional external 3-by-3 Broyden equilibrium solver |

`Pneumos` coordinates the stages. Each submodel reads its own corner-scoped setup
and updates the relevant fields of the borrowed `TyreData` on the vehicle bus.
The belt profile and local tread-element state are short-lived data structures,
so local brush calculations do not add fields to the shared bus.

Each corner exposes six mechanical states: wheel angular speed `omega` [rad/s],
vertical position `z` and velocity `w`, and carcass deflections `dx`, `dy`
and `dtheta`. `dx_dot`, `dy_dot` and `dtheta_dot` are explicit first-order
relaxation derivatives. The brush traverses the patch afresh at the current
input and carcass state; it does not integrate tread-element history. Thus the
carcass is transient, but individual tread elements are not yet dynamic. A
separate network exposes 26 thermal states and an inflation pressure state.

The tyre frame has +x forward and +y left. Positive longitudinal slip gives
positive `Fx`; positive lateral wheel velocity/slip angle gives negative
`Fy`. Compressive `Fz` is positive. Lengths are in m, forces in N, moments in
N m, angles in rad and velocities in m/s. The contact patch provides normal
pressure in Pa. In the brush, `tau_x` and `tau_y` are road-on-tread shear
stresses in Pa. `tread_def_x` and `tread_def_y` are tread-tip deflections in
m. Local tread stiffness is `G/t` [N/m³], and the brush integrates stress
against each sample's area to obtain force. The
[dimensional audit](docs/tyre_model_dimensional_audit.md) derives the
conversion from TreadSim's line loads and records the baseline checks.

The setup key `tyres.<corner>.nnodes_x` sets the appendix's `n`, the number
of rolling-direction element-passage intervals. The default is 30 intervals:
there are 31 geometric node positions including both patch edges. The model
samples the pressure and tread force at the 30 downstream positions; the
zero-pressure trailing edge contributes no force. `tread_segments` remains a
legacy fallback if `nnodes_x` is absent; `nnodes_x` takes precedence when
both are supplied. Values are truncated to whole numbers and limited to
1–10,000. Each corner can use a different count. The numerical initial
sliding seed is `sliding_seed_deformation` [m], default `1e-5`, matching the
appendix; it is used only if sliding begins at the first tread sample.
`brush_transition_fraction` [-] defaults to 0.05 and sets the half-width of
the smooth friction transition; zero selects the original TreadSim passage.
The [TreadSim mapping](TREADSIM_MAPPING.md) describe both the smooth
return and its relationship to the tyre's other submodels.

The optional solver finds a balance of the three carcass forces/moments and
brush targets. It is not called during normal vehicle evaluation and does not
establish dynamic stability or uniqueness. Normal evaluation uses no QSS
iteration. Reverse rolling traverses the patch from the opposite edge. A
separate low-speed approximation uses the existing carcass states as force
memory and blends into the passage. Its assumptions, setup key, friction
limit and validation are documented in [low_speed_hybrid.md](docs/low_speed_hybrid.md).
Wheel angular speed can be imposed independently of chassis speed, including
at standstill. `r_omega` remains a derived, regularized diagnostic rather
than an integrated state; initialize `omega` directly when starting a moving
vehicle. `omega` is in rad/s: multiply a wheel frequency in revolutions per
second by `2π` before supplying it.

`mu_static` maps to the appendix's zero-speed `mu0` and
`friction_speed_coefficient` to `amu` in `mu0/(1+amu*|Vb|)`. The
sample setup uses the appendix example's `amu=0.03 s/m`; the former 1.0 value
was calibrated for a different friction law. Other existing keys remain
readable. Optional new keys and their meanings are listed in the mapping.

## Contact patch

The [construction initialiser](docs/natural_tyre_parametrisation.md) can compute the inflated crown and fit its runtime hexic from mould geometry and material inputs.

The [tensioned-ring contact trial](docs/contact_patch_tensioned_ring.md) can be enabled per corner for comparison.

The membrane assumption sets projected area to `A = Fz / p`, where `p` is
inflation gauge pressure. The free tread surface drops away from the centre
by the sum of a longitudinal parabola and an even sixth-degree lateral crown:

```text
u = 2*y/belt_width
h(y) = c2*u² + c4*u⁴ + c6*u⁶
surface_drop(x, y) = x²/(2*R0) + h(y)
chord(y) = 2*sqrt(2*R0*(depth - h(y)))
```

`R0` is the unloaded rolling radius, `depth` is the centre indentation
inferred from area, and the chord is zero where the road lies outside the
tread. `belt_width` defines the full tread span, 0.280 m at the front and
0.380 m at the rear in the supplied setup. The patch outline is symmetric
about the tread centreline. Camber still affects the brush velocities,
with a symmetric contact geometry at this stage.

| Corner setup key | Front [m] | Rear [m] |
| --- | ---: | ---: |
| `tread_profile_c2` | 0.003 | 0.001 |
| `tread_profile_c4` | 0.004 | 0.002 |
| `tread_profile_c6` | 0.014 | 0.014 |

The sixth-order term concentrates curvature near the shoulders. The smaller
rear quadratic and quartic terms give a flatter rear crown. Coefficients
describe drop at the normalised coordinate `u`. Their sum is the drop at
the shoulder. The quadratic term has a 1 µm minimum to give a well-defined
light-load limit. The quartic and sixth-order terms are nonnegative.

Setup builds a monotone cubic interpolation table from the crown's
integrated chord lengths. At runtime a table lookup inverts the membrane
area with continuous first derivatives. The table rounds the width cap
across a band of ±2% of the tread half-width around the free shoulder
intersection. The rolling-direction profile uses the local parabolic
approximation to the tyre radius. A 1 Pa pressure regularisation handles zero
pressure, and geometric area is rounded below 10⁻¹² m² for finite lift-off
derivatives. The bus reports membrane area, centreline length, full contact
width and the resulting `aspect_ratio`. Existing `aspect_ratio` setup
entries can remain in setup files. The crown determines the dimensions.

`tyres.<corner>.nrows` selects the number of equal-width strips, default 4
and limited to 1–128. Fixed quadrature gives each strip's mean longitudinal
chord. The strip areas are normalised to sum to the footprint area and each
strip starts with the same fraction of `Fz` as its fraction of area.
The brush uses the final load \(F_i\), half chord \(a_i\), and area \(A_i\) of
each strip. Its longitudinal pressure follows the TaMeTirE power profile
as described by [Fina, Eq. 2.4.43](https://openresearch.surrey.ac.uk/esploro/outputs/doctoral/The-friction-of-racing-tyres/99512080202346).

\[
p_i(x)=\frac{F_i}{A_i}\frac{n+1}{n}\left(1-\left|\frac{x}{a_i}\right|^n\right),
\qquad |x|\le a_i.
\]

`tyres.<corner>.longitudinal_pressure_exponent` defaults to 2, with 2 as
the minimum. `setup_01.json` uses 4 at each corner. Each panel's exact
average of the unit-mean shape is computed once at parametrisation.
Rolling and stationary contact use these averages, so their discrete
pressure loads sum to the prescribed rib load even with one panel.
The exponent shapes the local contact pressure for membrane and load-closed
footprints. The lateral shell load projection uses its existing parabolic
chord basis. The optional free tensioned ring uses its casing-derived
quadratic pressure instead.

The optional `membrane_extra_normal_foundation` adds effective normal
stiffness in Pa/m to the membrane casing support. Its default is zero.

For the membrane with casing support, shell projection retains an
area-weighted inflation-supported load
\(F_i^{(0)}=A_i\min(p_{\rm membrane},F_z/\sum_i A_i)\).
The shell solves for nonnegative additional loads \(f_i\) with
\(\sum_i f_i=F_z-\sum_i F_i^{(0)}\), using the displacement from
\(F^{(0)}+f\) in the fixed footprint. This allows the structural contribution
to redistribute pressure as indentation increases. The equivalent ribs,
assumed chord profile and fixed membrane footprint limit accuracy near
the outer contact edge.

## Pressure-dependent friction and camber

At the reference inflation pressure `p_ref = reference_inflation_pressure`
(default 200,000 Pa), `mu_static` is the zero-speed friction coefficient.
When the local road-pressure slope is zero, the legacy inflation law uses

```text
mu0(p) = mu_static * max(0, 1 - friction_pressure_sensitivity * (p - p_ref))
mu(p, Vb) = mu0(p) / (1 + friction_speed_coefficient * |Vb|)
```

The default `friction_pressure_sensitivity` is `2.175566065953252e-6 /Pa`:
a rise of 2 psi (13,789.5 Pa) reduces `mu0` by 3% of its reference value.
The coefficient is linear until the factor reaches zero. `mu_static` on the
bus remains the reference value. `mux` and `muy` are the pressure-weighted
local coefficients after the compound corrections. Changing pressure also
changes patch dimensions and carcass stiffness.

`friction_contact_pressure_slope` is the signed, absolute change in the
coefficient per pascal of local tread–road pressure. It defaults to zero.
A nonzero local slope selects this law and bypasses the legacy inflation
friction multiplier. The brush applies the slope once to the cold coefficient
after the surface-temperature and speed corrections:

```text
mu_nom = max(0, mu_cold_base + friction_contact_pressure_slope * p_contact)
```

The reference for this additive term is zero contact pressure. A slope of
`-5e-7` reduces the cold coefficient by 0.05 per 100 kPa. At standstill the
stationary force limiter integrates the same local cold law.

### Persson sliding-distance friction

The rolling brush supports the reduced cold–hot friction law in
[Persson, *Rubber friction and tire dynamics*, equation (1)](https://arxiv.org/abs/1007.2713).
The pressure, belt-speed and surface-temperature law supplies
\(\mu_\mathrm{nom}\). `friction_hot_ratio` is the asymptotic multiplier
\(\mu_\mathrm{min}\) on nominal grip. `friction_flash_distance` sets the
e-fold sliding distance \(r_0\) in metres.

$$
\mu(s) = \mu_\mathrm{nom}\big[\mu_\mathrm{min}+(1-\mu_\mathrm{min})e^{-s/r_0}\big],
\qquad
\Delta s_i=\lVert\mathbf e_{i,\mathrm{returned}}-\mathbf e_{i,\mathrm{stick\ trial}}\rVert.
$$

Each rib begins with \(s=0\). The increment uses tread-tip travel against
the road, the same displacement used for frictional heating. A fully
adhering panel contributes zero, and re-adhesion holds the accumulated
distance until sliding resumes. A newly entering tread element starts
cold in forward and reverse rolling.

`tyres.<corner>.mu_sliding` records the pressure-weighted mean of the local
coefficient used by the rolling brush on sliding panels, including the
stick–slip transition where the brush starts accumulating slip. For panel
normal load \(w_i=p_i\,\Delta A_i\), the mean is
\(\sum_{i\in S}w_i\mu(s_i)/\sum_{i\in S}w_i\), where \(S\) is the sliding
region. `sliding_load_fraction` records \(\sum_{i\in S}w_i/\sum_i w_i\).
Both report zero when the passage has no sliding samples, including at
standstill. These are instantaneous diagnostics.

The panel uses the incoming history to set its Coulomb limit and
propagates \(e^{-s/r_0}\) by multiplying it by \(e^{-\Delta s_i/r_0}\)
after the return. This is a first-order spatial update in one brush pass,
with one exponential per sliding panel and no extra time-integrated
state. The stored thermal-network temperatures still supply the bulk
thermal response. This reduced law uses a constant hot/cold ratio,
and the standalone zero-rolling-speed fallback has no spatial passage
history. The configured speed correction is independent, so data that
already include flash heating should be used to fit the two corrections
together.

`friction_hot_ratio=1` disables the distance correction and is the
default for older setups. The heated pressure trial in `setup_01.json`
uses \(r_0=5.0\) mm, \(\mu_\mathrm{min}=0.62\), and nominal friction
1.63 on all four tyres. The direct sliding-speed decay coefficient is
zero. The distance factor tends to 0.62. The local temperature and contact
pressure still affect friction. The preceding fixed-temperature setup
used 2.2 mm, 0.56, and 1.80.

The equilibrium calibration sweeps use 25 psi gauge, 100 km/h, zero camber
and zero imposed longitudinal slip. Tread, gas and rim are held at 80 °C,
with air and road at 20 °C. All four corners compute contact flash
heating and use the local panel temperature in the fixed-ratio law.
The Gaussian temperature response uses a loss of 0.2% at 15 K above
the optimum for this trial. The pressure exponent comparison keeps those
compound settings identical between 2.5 and 4.

In an earlier comparison at 25 psi, 100 km/h, zero camber and zero net longitudinal force, a
comparison with 240 panels per rib gives the following peak lateral
forces. The pure membrane comparison uses the same constructed crown
and tangential model. Disable membrane casing support, projected shell
pressure and shell roll to obtain that comparison.

| Load [kN] | Projected pressure, front / rear [kN] | Pure membrane, front / rear [kN] |
| --- | ---: | ---: |
| 2 | 3.00 / 2.57 | 3.01 / 3.00 |
| 4 | 6.00 / 5.34 | 5.97 / 6.06 |
| 6 | 8.57 / 8.27 | 8.70 / 9.03 |
| 8 | 10.88 / 11.06 | 11.07 / 11.82 |

#### 3 mm pressure audit

An earlier audit used \(r_0=3\) mm and nominal \(\mu=1.50\), with
25 psi, 100 km/h, zero net longitudinal force and 240 panels per rib.
The table gives results at each tyre's lateral peak.
Exit distance is weighted by the normal force of each rib. Sliding
speed is weighted by local normal force over sliding panels only.

| Quantity | 4 kN front / rear | 8 kN front / rear |
| --- | ---: | ---: |
| Slip angle [deg] | 2.925 / 3.325 | 3.000 / 2.775 |
| Tread-tip sliding distance at exit [mm] | 6.05 / 4.74 | 9.63 / 6.41 |
| Sliding speed on sliding panels [m/s] | 1.94 / 2.16 | 1.84 / 1.80 |
| Mean footprint pressure [kPa] | 173.2 / 172.8 | 174.3 / 173.4 |
| Peak local pressure [kPa] | 329 / 544 | 423 / 466 |
| Effective friction coefficient | 1.269 / 1.311 | 1.177 / 1.260 |
| Peak lateral force [kN] | 4.71 / 4.19 | 8.45 / 8.56 |

The front loses more friction from the longer slide. At 4 kN the
front uses 92.7% of the integrated shear capacity in the lateral
direction, and the rear uses 79.9%. The projected rear pressure
concentrates at the shoulders, where tread has less distance to build
shear. With shell roll disabled in both cases, bypassing the projected
pressure at 4 kN changes the peak ordering from 4.72/4.18 kN to
4.67/4.75 kN front/rear. With the projection active, increasing the
number of ribs from 8 to 16 raises the calculated rear shoulder peak
at 4 kN from roughly 0.54 to 1.13 MPa. The pressure concentration
therefore needs a lateral-resolution check before it is used to
calibrate grip.
The `tyre_summary` example exports `footprint_outline.csv` at 25 psi,
4 and 8 kN, zero camber and zero imposed slip for the selected corner.
The brush regression checks an analytical two-panel passage in both
return modes and compares autodiff against a finite difference.

### Belt kinematics

For a rib at lateral position `y`, effective camber `gamma`, and zero turn
slip, the appendix gives the belt velocities

```text
Vbx = u - omega*R0 + (omega*R0)*belt_strain_factor*Fx/EA
      + y*omega*(1-camber_radius_reduction)*sin(gamma)
Vby = v - (omega*R0)*dy_belt/dx(x_mid)
```

`camber_radius_reduction` is the appendix's `epsdrgam` and reduces the
longitudinal velocity across the patch. `camber_curvature_reduction` is its
`epsgamma` and scales the camber-induced lateral belt curvature. Both default
to zero. Camber in the equation is expressed in the common tyre frame; the
vehicle's right-wheel setup camber is mirrored into that frame. External
turn-slip/yaw-velocity input remains excluded.

## Thermal model

The fixed mesh averages around the circumference. Four columns span
`belt_width`, from tyre right to left. Six depth cells per column represent
four rubber slices across `compound_thickness` and two belt/carcass slices
across `belt_thickness`. The cavity gas and rim each have one temperature
state. On the bus, `tyres.<corner>.thermal.t_1` to `t_24` are in K and
`t_dot_1` to `t_dot_24` are in K/s. Index `1 + 4*depth + column` uses
zero-based depth and column. Depth 0 is the surface and depth 3 supplies
`TBulk`. The other paths in the same group are `gas_temperature`,
`rim_temperature` and their respective `_dot` derivatives.

The heat balance is `C_i*Tdot_i = sum_j(H_ij*(T_j - T_i)) + Q_i`. The
network assembles `A*T+B` as a sparse list of pairwise conductances and
diagonal heat capacities. A material layer supplies thickness, conductivity,
density, and specific heat. Lateral and radial faces conduct heat, with two
half-cell resistances in series across a material interface. The lateral edges
have zero heat flux. The tread
exchanges heat with ambient air over its exposed area and with the road over
its current footprint. The innermost belt exchanges heat with the gas, the
gas with the rim, and the rim with ambient air. Boundary conductances can
vary with the current footprint. The specified temperatures and mechanical
heat enter the forcing term, so the coupled system is state dependent.

### Thermal code and extension points

| Responsibility | Module |
| --- | --- |
| Construct solid cells and evaluate radial and lateral face conductances | [`conduction.rs`](src/tyre/thermos/conduction.rs) |
| Exchange heat at the liner, gas, rim, tread, road and air boundaries | [`boundaries.rs`](src/tyre/thermos/boundaries.rs) |
| Distribute friction and rubber and belt hysteresis power | [`heat_sources.rs`](src/tyre/thermos/heat_sources.rs) |
| Map between the moving contact strips and fixed thermal columns | [`mapping.rs`](src/tyre/thermos/mapping.rs) |
| Evaluate temperature rates from capacities, links and applied watts | [`network.rs`](src/tyre/thermos/network.rs) |

[`Thermos`](src/tyre/thermos/mod.rs) configures and connects these pieces,
reads temperatures and contact powers, and publishes temperature and
gauge-pressure rates. Use a two-node link for heat exchanged between
modelled bodies so the same power leaves one body and enters the other.
Use an applied power at the receiving node for a prescribed-temperature
reservoir or a mechanical source. The balance evaluator accepts any
compile-time node count, while the tyre's current bus layout fixes the
number and order of its state slots. The caller integrates those slots and
chooses the time step. Local flash heating evolves along the tread passage
in [`flash.rs`](src/tyre/thermos/flash.rs).

### Thermal contact and mechanical power

The thermal-to-contact matrix averages each fixed layer over the current
strip widths. A small cubic transition around column boundaries keeps the
overlap weights differentiable as the footprint moves. The contact-to-thermal
matrix is its transpose. Each strip distributes all of its power and
contact area across the fixed grid, and a uniform temperature maps back
unchanged. The model evaluates the matrix one strip at a time.

The brush integrates `q_friction` [W] from each sliding element's shear stress
and relative tread-tip slip velocity. The tyre receives the configured
fraction of that interface power in its surface layer. `q_rubber_hyst` [W] is
estimated from local shear and normal strain energy with
`dz_rubber = thickness * normal_stress / compression_modulus`. Strip power
is the contact integral of those energies multiplied by `2*pi*tan_delta`
and the strip renewal rate `abs(omega*R0)/strip_length`. It is distributed
through the rubber layers. `q_belt_hyst` [W] uses `tan_delta * abs(omega)`
times a lumped strain energy from carcass deflection and radial belt
flattening. That heat is distributed through the belt layers. These loss
terms are initial calibration models. The tyre evaluates rates and the
caller advances the states.

### Local temperature during the tread passage

Set `thermal.contact_flash_enabled` to `1` to resolve the temperature rise
along each rolling contact rib. The inlet temperature comes from the
circumferential thermal mesh. The tread is a one-dimensional semi-infinite
solid over the short passage. With rubber effusivity
\(e=\sqrt{k\rho c_p}\), diffusivity \(\alpha=k/(\rho c_p)\), and absorbed
surface flux \(q''_{\rm abs}\), the temperature at depth \(d\) is

$$
\Delta T(d,t)=\frac{1}{e\sqrt{\pi}}
\int_0^t \frac{q''_{\rm abs}(\tau)}{\sqrt{t-\tau}}
\exp\!\left[-\frac{d^2}{4\alpha(t-\tau)}\right]d\tau,
\qquad
q''_{\rm abs}=\chi\max(0,-\boldsymbol{\tau}\cdot\mathbf v_{\rm slip}).
$$

Here \(\chi\) is `friction_to_tyre`, and the slip velocity is the resolved
tread-tip velocity relative to the road. Set
`thermal.contact_flash_depth_m` to sample this solution below the surface.
For example, `0.0001` samples at 0.1 mm and `0.0003` samples at 0.3 mm.
This is an observation depth in the semi-infinite rubber, with the
interface flux still applied at the surface. The default is zero.

At the surface the constant-flux result is
\(2q''_{\rm abs}\sqrt{t}/(e\sqrt{\pi})\). The brush holds each panel's flux
over its transit time \(\Delta t\). The exact weights at panel boundaries
are proportional to \(\sqrt{j+1}-\sqrt{j}\) for panel lag \(j\). The newest
panel is exact and eight positive decaying recurrences approximate the older
weights within 0.36% through 10,000 panels.

At positive depth, the brush integrates each panel weight by Gauss quadrature
in the square root of heat age at the start of the rib. Direct causal
convolution then evaluates the temperature from the previous panel
fluxes. The work per rib grows quadratically with the panel count at
positive depth and linearly at the surface. The heat history resets at
the contact inlet without adding integrated vehicle states.
Enable `thermal.contact_flash_grip_feedback` to evaluate the fixed-ratio
law's nominal friction at the panel inlet temperature, including the
temperature rise accumulated through the preceding panels. This uses
the same temperature factor as at tread entry. The separate
`persson_thermal_coupling` law already uses this local temperature and
uses its own cold and hot envelopes. The thermal mesh receives the same
partition of the calculated frictional power and handles bulk cooling and
conduction. On the bus,
`thermal.contact_mean_temperature_rise` and
`thermal.contact_peak_temperature_rise` report the area-mean and maximum
increment in K at the configured depth. This short-time solution includes tread conduction from slip
heating. Road and ambient exchange use the circumferential thermal mesh.

### Temperature-coupled Persson relaxation

Set `tyres.<corner>.persson_thermal_coupling` to `1` to track a normalised
grip state during the passage. It starts at the cold envelope at the rib
inlet. With local flash enabled, the temperature used in the next panel is
the thermal mesh entry temperature plus the rise accumulated through the
preceding panel. With local flash disabled, the ODE uses the bulk mesh
surface temperature at entry throughout the passage.

The cold envelope is \(C(T)=\exp[-a(T-T_c)^2]\). The hot steady state
is \(H(T)=C(T)/(1+\exp[-L(T)])\). With \(d=T-T_c-10\,\mathrm K\) and
\(r_*=0.7\exp[a(10\,\mathrm K)^2]\),

$$
L(T)=\log\frac{r_*}{1-r_*} +
     \frac{2a(10\,\mathrm K)}{1-r_*}d + b\,d|d|,
\qquad b=\begin{cases}8a&d<0,\\2a&d\geq0.\end{cases}
$$

The cold curvature is capped at \(0.002\,\mathrm K^{-2}\). The hot curve
peaks at \(T_c+10\,\mathrm K\) with a coefficient of 0.7 relative to the
cold peak. Its ratio to the cold envelope rises with temperature.

For normalised grip \(g\), resolved tread-tip slip speed
\(\lvert\mathbf v_{\rm slip}\rvert\) and `friction_flash_distance` \(s_0\),

$$
\dot g=\frac{\lvert\mathbf v_{\rm slip}\rvert}{s_0}[H(T)-g].
$$

The brush integrates this driven equation once over each panel using the
resolved sliding distance \(\Delta s\) and the mean of its entry and exit
temperatures,

$$
g_{\rm out}=g_{\rm in}
+ (1-e^{-\Delta s/s_0})[H(T_{\rm mid})-g_{\rm in}].
$$

The traction limit uses the speed- and pressure-adjusted cold friction
times \(\min(g,C)/C\). An adhering panel holds \(g\). The fixed
`friction_hot_ratio` belongs to the uncoupled distance law.

The [coupled validation setup](examples/persson_coupled_setup.json) uses
shared nominal friction of 2.6, a pressure slope of
\(-3\times10^{-6}\,\mathrm{Pa}^{-1}\), a 3 mm sliding distance and 120
longitudinal panels per rib. It enables local heating and Persson
relaxation on all four tyres. Its added membrane foundation stiffness is
the effective calibration used in the approved lateral sweep.

### Thermal and pressure setup

The following keys are under `tyres.<corner>.thermal` unless an absolute path
is shown. The physical defaults are illustrative. The supplied setup explicitly
sets each active tyre and thermal physical parameter for every corner. Numerical
limits, mathematical constants, and the fixed 4-by-6 thermal state layout remain
in code rather than being tyre material parameters.

| Setup key | Default | Units or meaning |
| --- | ---: | --- |
| `initial_temperature_c` | 80 | °C, initial rubber and belt temperature |
| `initial_gas_temperature_c`, `initial_rim_temperature_c` | initial temperature | °C, independent initial conditions |
| `gas_volume` | 0.025 | m³, fixed cavity volume |
| `gas.specific_gas_constant` | 287.05 | J/(kg K), used to calculate sealed gas mass |
| `gas.specific_heat_cv` | 718 | J/(kg K), gas specific heat at constant volume |
| `atmospheric_pressure` | 101325 | Pa, offset from gauge to absolute pressure |
| `rubber.conductivity`, `belt.conductivity` | 0.21, 0.70 | W/(m K) |
| `rubber.density`, `tyres.<corner>.belt_density` | 1150, 1200 | kg/m³. The belt density also sets centrifugal tension. |
| `rubber.specific_heat`, `belt.specific_heat` | 1700, 1100 | J/(kg K) |
| `rim.density`, `rim.volume`, `rim.specific_heat` | 2700, 7/2700, 900 | kg/m³, m³ of solid rim material, J/(kg K) |
| `rim.gas_contact_area`, `rim.ambient_area` | 0.4, 0.4 | m², rim surface areas for gas and ambient exchange |
| `h_gas_belt` | 30 | W/(m² K), inner belt to gas |
| `h_gas_rim` | 20 | W/(m² K), gas to rim |
| `h_rim_amb` | 30 | W/(m² K), rim to ambient air |
| `k_ground` | 1200 | W/(m² K), tread to ground over the contact area |
| `k_conv` | 45 | W/(m² K), tread to air over the non-contact area |
| `friction_to_tyre` | 0.5 | fraction of interface friction power absorbed by the tyre |
| `contact_flash_enabled` | 0 | set to 1 for local semi-infinite tread heating |
| `contact_flash_grip_feedback` | 0 | set to 1 to use flash temperature in fixed-ratio friction |
| `rubber.compression_modulus_ratio` | 6 | compression modulus / shear storage modulus |
| `rubber.residual_loss_tangent`, `belt.loss_tangent` | 0.03, 0.02 | dimensionless, rubber background and belt loss |
| `world.ambient_temperature_c`, `world.ground_temperature_c` | 20, 20 | °C, published as K on the world bus |

`tyres.<corner>.inflation_pressure` is gauge pressure in Pa. The initial fill
pressure, gas temperature and cavity volume set the sealed gas mass. With
fixed volume the pressure derivative is
`p_dot = ((p_fill_gauge + p_atm)/T_fill) * T_gas_dot`. Initialise and integrate
both states together to preserve `(p_gauge + p_atm)/T_gas`. Gas heat capacity
is `mass * specific_heat_cv`; rim heat capacity is
`rim.density * rim.volume * rim.specific_heat`. For each exchange, heat flow
is coefficient times exchange area times temperature difference. Belt/gas
uses the tread's full circumferential area; the rim uses its two configured
areas. Tread/ground uses the instantaneous contact area, while tread/air uses
the remaining tread area. The current gauge pressure feeds the footprint,
friction pressure correction and carcass stiffness.

The former thermal keys `surface_air_coefficient`, `surface_road_coefficient`,
`inner_gas_coefficient`, `gas_rim_conductance`, `rim_air_conductance` and
`rim.mass` are no longer read. Update external setups to use the keys above;
for the two former rim conductances, divide the old W/K value by the chosen
exchange area to obtain the new W/(m² K) coefficient.

### Temperature-dependent rubber

The zero-speed friction coefficient is multiplied by a Gaussian centred on
the mapped surface temperature optimum. By default it peaks at 80°C and
is 0.97 of the peak at 95°C. Set `rubber.friction_optimum_c` and
`rubber.friction_loss_at_15k` under the corner's `thermal` group.

The shear modulus uses one Maxwell branch in parallel with the relaxed
spring (standard linear solid). The branch uses the mapped deepest rubber
temperature and the excitation frequency `f = abs(omega*R0)/strip_length`.
With `x = f/f_ref * exp((T_ref-TBulk)/shift_k)` and relaxed fraction `r`,
`G'/G_ref = r + 2*(1-r)*x²/(1+x²)`. The branch loss modulus similarly uses
`x/(1+x²)`, and `G''/G'` is added to rubber's background loss. This is the
frequency-domain response of one Maxwell branch and adds no tread strain
states. [Standard linear solid equations](https://doc.comsol.com/6.3/doc/com.comsol.help.sme/sme_ug_theory.06.029.html)

The defaults are `rubber.maxwell_reference_c = 80`,
`rubber.maxwell_reference_hz = 100`, `rubber.maxwell_relaxed_ratio = 0.8`
and `rubber.maxwell_shift_k = 3.5`. At 80°C and 100 Hz the storage modulus
equals the existing `compound_shear_modulus`. At 100°C and 100 Hz it is
approximately 80% of nominal, close to the relaxed plateau. At fixed
temperature the modulus increases with excitation frequency.

Run `cargo test --offline --test tyre_thermal` for conservation, source
partition, pressure feedback, material calibration and autodiff checks.

## Belt bending

Lateral belt bending uses a periodic ring on a distributed foundation.
The net lateral force acts at the patch centre. The centre compliance sets
the effective stiffness carried by the existing lateral carcass state.
The displacement relative to that centre and its slope enter the brush.
See the [Fourier belt model](docs/fourier_belt.md) for the equations,
setup conventions, and comparison with the preceding infinite beam.

## Pressure and longitudinal belt stretch

Each corner's longitudinal spring and nominal lateral foundation setting
use `K(p) = k_0 + p*k_1`. Their setup keys are `k_lateral`,
`k_longitudinal`, `k_lateral_pressure_slope` and
`k_longitudinal_pressure_slope`. Choose parameters that stay positive
over the operating pressure range. The yaw stiffness is computed from
the ring's response to a midspan couple. See the [parametrisation and speed
sweep](docs/fourier_yaw_and_casing.md). The bus `k_lateral` is the nominal foundation setting;
`k_lateral_effective` includes pressure and centrifugal belt tension and
drives lateral force and relaxation. The bus stiffnesses are refreshed
when tyre forces or dynamics are evaluated. `reference_inflation_pressure`
continues to set the compound friction reference pressure and no longer
scales carcass stiffness.

The longitudinal belt has effective axial rigidity `EA = belt_axial_stiffness_factor *
belt_E * belt_thickness * belt_width` [N]. Its uniform strain is
`du/dx = belt_strain_factor * Fx / EA`, using the current carcass force. The
quasi-steady tread passage applies the convective material-velocity term:

```text
Vbx_without_camber = u - omega*R0 + (omega*R0) * belt_strain_factor * Fx/EA
```

Positive drive force offsets negative drive-slip velocity, and negative brake
force offsets positive braking-slip velocity. The correction affects both
shear and the speed-dependent friction calculation. The model assumes uniform
instantaneous strain during each spatial passage; it does not include the
local temporal deformation-rate term or a distributed belt-stretch state.
The two dimensionless setup factors expose existing calibration multipliers:
`belt_axial_stiffness_factor = 5` and `belt_strain_factor = 0.5` by default.
Set both to 1 for the unscaled `EA = E * thickness * width`, `du/dx = Fx/EA`
formulation. Their values and this approximation need tyre-specific calibration.
`standstill_speed` [m/s] sets the smooth minimum-speed scale for slip and
relaxation; it is 0.25 m/s in the supplied setup.

## Longitudinal shell stiffness (Tiber)

Forma (and the construction-based Pneumos variant) can use
`tyres.longitudinal_stiffness_model = "fourier_shell"`. A per-corner
selector overrides the common one. Older setups default to `"annular"`;
the supplied setup explicitly selects the shell option. Prescribed-crown
Arcus and Corona retain their existing stiffnesses.

The bead-constrained shell tangent is factored at parametrisation, at the
reference gauge inflation pressure and zero spin. Condense radial and
azimuthal unit crown loads into symmetric modal compliance blocks
C_n [m/N], including Fourier normalization. A ground-parallel unit load
is distributed uniformly over the projected crown width and the unrolled
contact arc, with half-angle a = contact_patch_length/(2R) [rad]. Using
the same distribution to receive displacement gives the work-conjugate
ground-level stiffness:

```text
sinc(z) = sin(z)/z, sinc(0) = 1
q_r = (sinc((n-1)*a) - sinc((n+1)*a))/2
q_v = (sinc((n-1)*a) + sinc((n+1)*a))/2
K_long = 1 / sum(q_n^T C_n q_n) [N/m]
Fx = K_long * dx [N]
```

Uniform twist is already included as n=0, and modes 1..24 capture local
shell deformation. No annular spring is added in series and the shell
tangent already contains belt elasticity. The live unrolled chord changes
the load projection without a runtime solve or a force/contact-roll loop.
Pressure and spin dependence of the shell coefficients themselves is
not yet modelled online.

The existing periodic longitudinal belt motion remains an independent
approximation for the **relative spatial displacement gradient** used by
Stria. Its annular foundation and belt EA are unchanged; the effective
shell stiffness on the bus must never be substituted for that foundation.
The uniform legacy strain and periodic strain are alternatives, not
additive. The shell stiffness supplies the single lumped force/state
mapping, not an extra stretch term in the brush. Yaw is unchanged.
See the [longitudinal audit](docs/longitudinal_relaxation_audit.md).

## Stiffness-derived relaxation (Tiber)

The `relaxation_model` selector is independent of the footprint and structural
variants. Set `tyres.relaxation_model` to `"stiffness_ratio"` to enable it
on all composed brush tyres; `tyres.<corner>.relaxation_model` overrides
the common choice for one corner. The supplied `setup_01.json` explicitly
selects it. Existing setups with neither key retain `"prescribed"`.
See [the model catalog](docs/tyre_modularity.md#selecting-relaxation) for
the setup syntax.

Stiffness-ratio relaxation reuses Stria's existing full-adhesion slip
stiffness at each evaluation. No second tread passage, lookup table or
online equilibrium solve is required.

For a rib of width b [m], chord l [m], tread thickness t [m] and storage
shear modulus G [Pa], its full-adhesion slip stiffness is G/t * b*l²/2
[N per unit slip]. The sum over all ribs is C_b [N]. The internal rate
lengths in full adhesion are C_b/Klong and C_b/Klat [m], using the live
structural stiffnesses [N/m]. They are based on the **local brush** slope, not the
steady-state slope of the whole tyre. For one uncoupled axis with elastic
feedback g [N/m], the scalar linearisation is:

```text
Q_b = C_b * slip - g*q
C_eq = K*C_b/(K+g)
q_dot = U/(C_b/K) * (Q_b/K - q)
L_response = C_b/(K+g) = C_eq/K
```

The structural feedback already reduces the resulting response length;
using C_eq in the internal rate would count that reduction twice.
The existing bus `relaxation_length_lateral` and
`relaxation_length_longitudinal` are internal rate coefficients, not
measured coupled force-response lengths. The lateral/yaw coupling means
the scalar identity is approximate for Forma. Under combined slip,
each rib's contribution is scaled by its sticking length L_stick [m]
divided by its full chord L [m]. The length is accumulated using Stria's
existing smooth adhesion weight on each longitudinal panel (one in
adhesion and zero in full sliding). The bus `sticking_length_fraction`
is the full-adhesion-stiffness-weighted average of those ratios [-].
Both translational rate lengths use that fraction. A linear ratio is
an approximation, not the exact sliding-force tangent (for a uniform
pure-slip Coulomb brush, that tangent scales with the squared fraction).
Finite tread-passage memory is not modelled by this law.
Yaw keeps its existing `relaxation_length_torsional` [m].

The optional positive `relaxation_minimum_length` [m] defaults to 0.10,
replacing the earlier speed-dependent minimum-time parameter.
The common `tyres.relaxation_minimum_length` can be overridden per corner.
The C1 rolling lower bound is independent of speed: for raw length L
below 2*L_min, L_reg = L_min + L²/(4*L_min); otherwise L_reg = L.
It prevents the rate length collapsing as the footprint disappears.
The corresponding minimum time is L_min/U_safe [s], not a fixed time.
Limen's existing speed blend restores the configured translational lengths
at standstill. Those same bus
lengths are used consistently by the low-speed targets, energy guard,
heat and structural dynamics.

Set `relaxation_model = "prescribed"` to restore the historical
fixed-length dynamics. Keep the prescribed lengths in the per-corner
setup: in stiffness-ratio mode the translational values are used only
in the low-speed blend, and the yaw length is used at all speeds.

## Curves and tests

[PneumoVis](tools/pneumovis.md) compares front and rear equilibrium curves,
footprints and tyre profiles from the supplied setup.

From this crate directory:

```sh
cargo run --release --example tyre_fy_curve -- tyre_fy_curves.svg
cargo run --release --example tyre_fx_curve -- tyre_fx_curves.svg
cargo run --release --example tyre_camber_stiffness -- tyre_camber_stiffness.svg
python3 examples/plot_tyre_fy_derivatives.py --pressure-psi 25
cargo test --release
```

The lateral and longitudinal examples write standalone SVG and CSV files for
four normal loads at 30 m/s, with temperature and pressure held at setup values.
The longitudinal example imposes `omega` directly
and labels the horizontal axis with the resulting conventional slip ratio.
The first panel holds `dx=dy=dtheta=0` and plots the brush target; the force
transmitted by the zero-deflection carcass is zero, so changing belt EA cannot
affect that panel. The second panel solves carcass equilibrium and does respond
to `tyres.fl.belt_E`, `belt_thickness` and `belt_width`; its derived EA is printed on the SVG
and recorded in each CSV row. The lateral example's third panel shows the
load-weighted local friction. The camber example computes equilibrium
`HFy = dFy/dgamma`
in N/deg from `Fy(+0.5°)` and `Fy(-0.5°)`, at zero slip, at 20, 25 and
30 psi for loads from 1 to 10 kN. It writes SVG and CSV with convergence
status. The CSV records derivatives, balance errors, and convergence status. Gaps indicate
an unconverged point, rather than a claimed equilibrium. The tests compare
force and moment results with independent appendix fixtures using exact panel
pressure averages. The original downstream-sample fixtures are in
[`tests/reference`](tests/reference), which include the Octave case scripts. The tests also cover signs,
pressure, stiffness, equilibrium and finite limits.

With the supplied illustrative setup, the converged 8 kN, 1° point is about
`Fy = -5.62 kN` at 30 m/s, with about 94 mm lateral carcass deflection.
This setup is illustrative and needs further calibration.

## Differentiation and vehicle integration checks

Run the focused tests from the crate directory:

```sh
cargo test --test tyre_autodiff
cargo test --test vehicle vehicle_tyres_match_independently_evaluated_corner_models
cargo test --test vehicle changing_nnodes_x_changes_the_vehicle_brush_response
```

The AD test compares the local Jacobian of brush forces, moment, carcass
rates, normal load, patch length and carcass forces with central finite
differences, including sensitivity to wheel speed and inflation pressure,
at six forward-rolling operating points, including pure and
mixed slip, and additionally compares camber derivatives at four nonzero
camber angles. It also checks the analytic linear carcass stiffnesses. Separate
footprint tests compare derivatives of area, width, centreline length, strip
length and load shares with finite differences through the shoulder transition
and into full-width contact. The zero-speed and zero-load checks require
finite active values and derivatives. These checks
do not establish differentiability at the hard stick/slip,
contact or zero-speed boundaries, or through the optional equilibrium solver.

The vehicle integration test compares all four vehicle corners with separately
constructed and evaluated tyre models at identical input states. The node
count test also changes `nnodes_x` in the vehicle setup and verifies that the
brush target and carcass rate respond.

## Full-vehicle steering and temperature example

From the crate directory, run:

```sh
cargo run --release --example steering_sine -- steering_sine.csv 5 0.0001
python3 examples/plot_steering_sine.py steering_sine.csv steering_sine
```

The arguments are the CSV path, the number of steering cycles and the RK4
step in seconds; their defaults are shown above. The example reads the current
`setup_01.json` and integrates all states in the vehicle model, including its
four tyre carcasses, thermal grids, gas and rim. It drives straight for one
second, applies five 3-second sinusoidal steering cycles, then goes straight for
one second. The commanded amplitude is 6 degrees at the nominal road wheel,
before Ackermann and toe; actual left and right wheel angles are in the CSV and
steering plot. A simple throttle/brake controller targets 20 m/s. Initial
conditions are approximate and the first second includes the vehicle settling.
The fixed integration step is not an adaptive error guarantee; reduce it to
check convergence when changing the setup or manoeuvre.

The Python script requires only the standard library. It produces SVG plots of
`Fy` against time, `Fy` against slip angle, mean tread surface temperature
against time, steering and speed. Each tyre's plotted surface temperature is
the average of its four fixed surface-grid cells. The setup initializes all
thermal cells to 80 °C and ambient and ground to 20 °C. The CSV also contains
normal loads, pressures and wheel speeds so the response can be inspected.
