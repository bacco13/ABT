# The model

With the default Pneumos brush tyres, the vehicle has twelve body states and
33 per corner, for 144 total. Each corner has wheel angular speed, vertical position and velocity, three carcass
deflections, 24 rubber and belt temperatures, gas and rim temperatures, and
inflation gauge pressure. The vehicle publishes their derivatives on the bus
for integration by the caller.

The tyre consists of wheel, loaded-radius, contact-patch, compound, structural
and brush submodels in [`src/pneumos`](../src/pneumos). Orma computes the footprint and local contact pressure [Pa] for each lateral
row. The selected tyre and setup determine the cross-section, normal law
and longitudinal pressure profile. Materia supplies the local stress per unit
deflection [N/m³] and the friction law. The [Pneumos catalog](tyre_modularity.md)
describes the available combinations. The brush
follows one tread element per equal-width strip from leading to trailing edge
using TreadSim's adhesion and sliding equations and integrates stresses over
each sample's area. Strip lengths and loads follow the local footprint area.
The structural model supplies the belt translation, yaw and periodic ring-on-foundation
bending profile. Turn slip is excluded. The appendix mapping and model limitations are
documented in [`TREADSIM_MAPPING.md`](../TREADSIM_MAPPING.md).

Tyre +x points forward and +y left. Positive lateral wheel velocity gives a
negative lateral tyre force. The elastic carcass components are
`Fx = Klong*dx` and `Fy = Klat_effective*dy`; the transmitted resultant
also includes the low-speed dashpot and combined friction limiter described
in [low_speed_hybrid.md](low_speed_hybrid.md).
Torsional carcass moment is `Ktors*dtheta`. The setup stiffnesses use
`K=k0+p*k1`; `Klat` is the zero-tension value and the effective lateral
stiffness also includes pressure and centrifugal belt tension.
Belt extension uses the calibrated axial strain
`belt_strain_factor * Fx/EA` to correct longitudinal belt velocity during
tread passage. The
output aligning moment additionally
includes the appendix's longitudinal-force arm corrections. Each carcass
state relaxes toward the corresponding brush load divided by stiffness. The
relaxation speed is regularised around standstill. Tread-element passage is
steady for the current input; tread history is not integrated.

Vehicle evaluation resolves hub positions, supplies the optional [effective
road planes](tandem_cam.md), then resolves loaded radius and its rate.
It updates vertical load, contact geometry and
compound properties, wheel torques, brush and carcass forces, and state
derivatives. Each tyre assembles the thermal forcing as it evaluates the
brush and applies the thermal state's conductance network. The optional tyre
equilibrium solver balances mechanical forces at fixed temperatures and
pressure. See [thermal setup and feedback](../README_Tyre.md#thermal-model).
Run `cargo run --release --example tyre_fy_curve -- tyre_fy_curves.svg` for
fixed-carcass and equilibrated force curves, with CSV convergence details.

The legacy Pacejka tyre can be selected explicitly for full-vehicle comparisons.
The two options and their state, force and contact differences are described
in [the comparison report](tyre_model_comparison.md).

The vehicle also offers `TyreModel::LowSpeed`, the Pacejka reference with
regularised slip and a direct aligning moment.
It uses the same staged vehicle and physical wheel-speed state. Ground
planes supply height, slope and local rise velocity to each wheel. The
complex tyre's compression rate includes that rise velocity. Brakes compute
the coupled wheel accelerations, and the rear suspension uses its own heave
damper coefficient. The brake hold calculation uses a fixed 1 ms stopping
horizon, so its response is dependent on that model parameter even when an
external integrator uses a different step.
