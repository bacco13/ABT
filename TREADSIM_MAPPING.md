# TreadSim appendix mapping

This mapping follows the parameter definitions and tread-element loop in the
TreadSim appendix. The reference cases in [tests/reference](tests/reference)
cover the equal-width, multi-rib compliant carcass with zero turn slip.
Each setup key below is under `tyres.<corner>` (`fl`, `fr`, `rl` or `rr`).
Radians are used in setup even where the appendix specifies degrees.

## Parameters and inputs

| Appendix | Meaning and units | Rust name or setup key | Effect |
| --- | --- | --- | --- |
| `Fz` | Normal load [N] | `f_z` on the bus | Sets the contact area through the membrane model and the mean pressure of each rib through its normal load share. |
| `a`, `b` | Patch half-length and half-width [m] | Per-strip half-length, half of `contact_patch_width` | The hexic crown and membrane area `Fz/inflation_pressure` determine the footprint. Each strip uses its area-averaged chord. |
| `nrow`, `brow` | Number of rows and effective row half-width | `nrows` (default 4); rib centre derived from patch width | Equal-width strips have normal loads proportional to their areas. |
| `n` | Number of element-passage intervals [-] | `nnodes_x` (default 30; `tread_segments` is the legacy fallback) | Counts `n` element-passage intervals and `n+1` edge/node positions. Controls spatial discretisation, not integration time steps. |
| `re` | Effective rolling radius [m] | `r` (R0) | Sets circumferential speed and camber curvature. |
| `Vc`, `Vcx` | Contact-centre speed and its x component [m/s] | `u` | Reference forward wheel-centre motion. |
| `kappa`, `Vsx` | Longitudinal slip ratio [-] and belt slip velocity [m/s] | `r_slip`; `longitudinal_belt_velocity = u - omega*r` | `omega` is the independent wheel state. A separate belt-stretch correction is added to `Vsx`; the bus slip ratio is regularised at zero speed. |
| `alpha`, `Vsy` | Slip angle [rad] and lateral slip velocity [m/s] | `alpha`, `v` | Positive bus `alpha` gives negative `Fy`. The appendix uses `Vsy = -Vc*tan(alpha)`; our lateral velocity and lateral forces use the opposite sign convention. |
| `gamma` | Camber plus conicity [rad] | `camber` converted to the common tyre frame plus `conicity_camber_angle` | The setup uses negative camber for inward-leaning wheels on both sides, so the right-side camber is negated before use. Changes belt curvature and longitudinal-force moment arm. |
| `mu0` | Zero-belt-speed friction coefficient [-] | `mu_static` | Reference value at `reference_inflation_pressure`; corrected linearly with pressure before the speed law. Legacy `mu0_x` and `mu0_y` supply its fallback average. |
| `amu` | Friction speed sensitivity [s/m] | `friction_speed_coefficient` | `mu = mu0/(1 + amu*Vb)`. The appendix's example is 0.03 s/m; zero disables speed reduction. There is no separate sliding-friction floor in the appendix. |
| `CFkappa` | Small-slip longitudinal stiffness [N] | Derived from the local stiffness and rib geometry | The adhesion estimate is the sum of `(G/t) * rib_area * (rib_length/2)`. |
| `cp` | Tread shear stiffness per unit length [N/m²] | `Compound::tread_stiffness_per_area` returns `G/t` [N/m³] | The appendix multiplies `G/t` by the rib width. Here `G/t` multiplies deflection [m] to give shear stress [Pa]. Width enters when integrating stress over area. |
| `pzi`, `pxi`, `pyi` | Normal and shear line loads [N/m] | `normal_pressure`, `tau_x`, `tau_y` [Pa] | The appendix line load equals the stress multiplied by width. Area integration recovers the same force. |
| `clat` | Lateral carcass stiffness [N/m] | `k_lateral_effective` | Inverse centre compliance of the periodic ring with the nominal setting `k_lateral + p*k_lateral_pressure_slope` and runtime belt tension; `Fy/clat` is the equilibrium centre translation. |
| `cyaw` | Centre yaw stiffness [N m/rad] | Inverse centre rotation compliance | The yaw state sets the cross-section rotation in the laminate model and the centre slope in the original Fourier ring. |
| `cbend` | Centre curvature stiffness [N m] | Inverse of the modal centre-curvature compliance | `-y_load''(0)/Fy = sum_n(k_n^2 * c_n)`, with `c_n` defined in the [Fourier belt model](docs/fourier_belt.md). Curvature varies around the ring. |
| `cs0`, `alphadegply` | Initial ply-steer belt slope [rad] | `ply_steer_angle` | Adds a constant slope to the belt profile. |
| `gammadegcon` | Equivalent conicity camber [rad] | `conicity_camber_angle` | Adds to camber before calculating curvature and side-roll arm. |
| `epsgamma` | Camber curvature reduction [-] | `eps_gamma_y` | Defaults to 0.5. Multiplies the camber curvature by `1-eps_gamma_y`. The older key `camber_curvature_reduction` is an alias. |
| `epsyrgamma` | Camber lateral-roll arm factor [-] | `camber_lateral_roll_factor` | Multiplies `sin(gamma)*b`; the result is limited to `[-b,b]`. |
| `epsyFy` | Lateral force moment-arm reduction [-] | `lateral_force_arm_reduction` | Subtracts `epsyFy * lateral_deflection` from the effective lateral arm. |
| `epsyprime` | Longitudinal-force yaw-arm reduction [-] | `longitudinal_force_yaw_arm_reduction` | Changes `Mzprime`, the moment used for carcass yaw deformation. |
| `y0` | Fixed lateral offset [m] | `lateral_offset` | The output aligning moment includes `-y0*Fx`. |
| `epsdrgam` | Camber-dependent radius reduction across rows [-] | `eps_gamma_x` | Defaults to 0.5. Scales the longitudinal row velocity `y*omega*(1-eps_gamma_x)*sin(gamma)`. The older key `camber_radius_reduction` is an alias. |
| `theta` | Unused derived coefficient in appendix | Not used | The appendix explicitly marks it unused. |
| `rigid`, `c` | Rigid-carcass mode and its moment correction | Not implemented | This model uses the compliant carcass. |
| `aphit`, `R`, `psidot` | Turn-slip input, path radius and yaw speed | Excluded | Their contributions are exactly zero; there is no turn-slip input. |
| `k_longitudinal` | Longitudinal carcass stiffness [N/m] | `k_longitudinal + p*k_longitudinal_pressure_slope` | Affine pressure law; `k_longitudinal` is `k0` [N/m] and the slope is `k1` [(N/m)/Pa]. The appendix has no longitudinal carcass-compliance iteration. |
| pressure friction slope | Relative mu0 decrease with pressure [1/Pa] | `friction_pressure_sensitivity` | Legacy inflation correction for setups with no local road-pressure slope. The default gives 3% lower reference mu0 for +2 psi. |
| `EA` | Longitudinal belt axial rigidity [N] | `belt_axial_stiffness_factor*belt_E*belt_thickness*belt_width` | Extension to the appendix: calibrated strain `belt_strain_factor*Fx/EA` contributes `Vr*strain` to belt slip velocity. |
| `relaxation_length_*` | Carcass relaxation lengths [m] | Matching setup keys | Dynamic vehicle-model addition; not appendix parameters. |

## Equations and code

1. [`ContactPatch::normal_pressure`](src/pneumos/orma.rs) defines
   `p_z = (3/2)*(Fz_rib/A_rib)*(1-(x/a)²)` [Pa] using each strip's
   half-length, area and normal load. The brush integrates this curve over each
   panel for conservative panel loads. See [contact patch geometry](README_Tyre.md#contact-patch).
2. [`StructuralModel::treadsim_belt`](src/pneumos/tiber.rs) calculates
   `cc0=(1-epsgamma)*sin(gamma)/re`, `ym0=-cc0*a²/2`,
   `cs=cs0+dtheta`, `ym=ym0+dy`. The original parabolic load bend is
   replaced by the periodic point-load ring shape, described in
   [`README_Tyre.md`](README_Tyre.md#belt-bending).
   The appendix uses `dy=Fy/clat` and `dtheta=Mzprime/cyaw` in its
   equilibrium iterations; here they are supplied as states.
3. [`BrushModel::evaluate`](src/pneumos/stria.rs) follows the appendix's element
   from `x=+a` toward `x=-a` with `deltax=2a/n`,
   `deltat=deltax/Vr`,
   `Vbx=Vsx + Vr*belt_strain_factor*Fx/EA + y*omega*(1-epsdrgam)*sin(gamma)` and
   `Vby=Vsy - Vr*dy_belt/dx(x_mid)`. `Vr=omega*r` is the circumferential
   rolling speed. `Compound` supplies `k_s = G/t` and the local speed-dependent `mu`.
4. The element's trial shear is the previous shear minus belt velocity times
   `deltat`. By default a C2 radial-return approximation limits this trial
   against `mu*p_z`; the appendix's `gi` projection and hard re-adhesion
   switches can be selected with `brush_transition_fraction=0`. The loop sums
   `tau_x*dA`, `tau_y*dA` and
   `(x*tau_y-(y_effective+y_row)*tau_x)*dA` with
   `dA=rib_width*deltax` [m²] across all ribs. It then forms `Mzprime`,
   and the fixed-offset-corrected `Mz` directly.
5. [`Tyre::dynamics`](src/pneumos.rs) is a separate transient approximation:
   each carcass state relaxes towards the corresponding brush force divided by
   its stiffness, with `u_safe=sqrt(u²+standstill_speed²)` [m/s]. The optional
   [`TyreEquilibriumSolver`](src/pneumos/equilibrium.rs) solves the three carcass
   balances externally. The appendix's iterative QSS loop is not run during
   tyre evaluation.

The axial-strain velocity, pressure-dependent friction and carcass stiffnesses,
and arbitrary equal-width rib positions are extensions to the appendix. The strain is assumed uniform and instantaneous;
its local temporal derivative is not included in the quasi-steady passage.

The passage is a deterministic spatial calculation at the current inputs;
it is not a time-history model of individual tread elements. The three
carcass states and their derivatives are dynamic, but tread-element memory is
not integrated. `dx` supplies longitudinal carcass force and relaxes to the
brush force; it alters belt slip velocity through the calibrated `belt_strain_factor*Fx/EA` strain.

The default regularized radial return is not the exact TreadSim projection;
it reduces stick/slip kinks without a discrete re-adhesion flag. The original
hard decisions remain available as a reference mode. Other piecewise guards
mean the complete tyre is not globally smooth. The shared vector friction
limit naturally couples longitudinal and lateral shear, as in the appendix.
An additional combined output limit uses the integrated local friction
capacity, including a narrowly rounded limit at normal speed. At the
zero-pressure trailing edge and singular projections the implementation
avoids division by zero. Reverse rolling uses the opposite inflow edge; at
low speed a separate [lumped approximation](docs/low_speed_hybrid.md) uses
the carcass states as force memory. Wheel angular speed is an independent state and
can remain nonzero at zero chassis speed; the wheel-speed-ratio bus fields are derived diagnostics.
