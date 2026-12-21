# Pneumos physics priorities against Koutný

This comparison uses F. Koutný, *Geometry and Mechanics of Pneumatic Tires*,
especially the equilibrium meridian (§4.4), static radial deflection (§5.1),
belt model (§5.2), and tangential loading and validation (§§5.3–5.4).
Pneumos combines a construction shell and a transient brush model. Koutný's
upright radial-tire examples provide component benchmarks for that system.
[Koutný, Chapters 4–7](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=46)

## Current coverage

| Area | Construction path in `setup_01.json` | Existing alternatives and remaining gap |
| --- | --- | --- |
| Inflated section (§4.4) | Forma solves a fixed-bead, bonded-casing and crown equilibrium using finite laminate stiffness and gauge-pressure work. Contact geometry uses a reduced crown with a speed-dependent correction. | The book's radial meridian permits an unknown smooth attachment point where the free carcass meets the belt and bead-area surfaces. The fixed-bead loaded example in §5.1 simplifies that boundary. A free-attachment solution is a geometry reference for studying the bonded model's boundary sensitivity. |
| Vertical force and footprint (§§5.1–5.2) | Altus supplies normal load from a separate spring-damper. Orma closes a membrane–casing footprint at that load, then distributes the reaction across the ribs using condensed shell compliance. The brush samples those loads using the configured longitudinal pressure profile. | The finite-shell loaded-radius fit (`loaded_radius_model = "shell"`) and coupled normal contact (`use_coupled_shell_contact = 1`) can be selected independently on construction tyres. The coupled patch still receives the load from Altus and computes its own approach. There is no common live equilibrium tying hub height, footprint, pressure and loaded cavity volume together. |
| Belt and traction (§§5.2–5.3) | Tiber provides pressure-prestressed Fourier compliance, centrifugal tension, casing and laminate effects, and widthwise warp. The state-driven shape feeds a single multirib adhesive/sliding pass that integrates forces and moments. | The reduced shape is driven by carcass resultants and prescribed spatial modes. It approximates the effect of the actual longitudinal and widthwise distribution of traction. Core belt dynamics use quasi-static spatial compliance and relaxation states. The separate belt oscillations in Chapter 6 would require modal inertia. |
| Gas work and losses (§5.1 and Chapter 7) | Thermos estimates inflation changes from gas temperature at fixed cavity volume. Brush friction accounts for local pressure, temperature and sliding history, with optional speed dependence. Trochus supplies a separate rolling-resistance moment. | The finite-shell normal reference uses selected gauge pressure during each solve. A live loaded-volume law would couple normal work and gas state. Rolling resistance uses a configured loss arm with a speed-sign transition, without the load, speed and inflation dependence studied in Chapter 7. |

The optional tensioned-ring footprint (`use_tensioned_ring_patch`) resolves a
free arc for each strip, with scalar radial support and pressure and spin
tension. It omits the hoop-inextensibility relation of §5.2 and transverse
coupling. The CLT-bending and load-closed paths are additional normal-law
comparators. These options retain a separate Altus normal-force law.
[Tensioned-ring model](contact_patch_tensioned_ring.md) ·
[Construction pressure laws](contact_pressure_from_construction.md)

## Recommended order

1. **Validate a common normal equilibrium.** Compare the current footprint,
   finite-shell Altus fit and coupled Orma against the same loaded shapes and
   pressure measurements. Track hub height, tangent stiffness, width, chord
   length, mean pressure, pressure centre and integrated load over pressures,
   speed and camber. Keep the coupled path opt-in while those checks run.
   The documented 25 psi, zero-speed, upright 5 kN coupled cases give
   approximately 210 × 104 mm front and 375 × 81 mm rear. These footprints are
   shorter than the membrane–casing result, and local peaks still depend on
   discretisation. The existing upright Koutný reconstruction also leaves a
   chord discrepancy open. [Coupled shell results](coupled_shell_contact.md) ·
   [Loaded-radius benchmark](physical_loaded_radius.md)
2. **Use a common reduced normal response in Altus and Orma.** Once the
   reference converges in geometry and pressure, condense its support once
   at initialisation. Carry one approach and one pressure field into the
   brush, with pressure, spin and normal load dependence checked against
   the reference. Include loaded volume $V$ in that response before
   introducing $p_{\mathrm{abs}}V=mRT$ and gas boundary work
   $-p_{\mathrm{abs}}\dot V$ in the thermal energy balance. Check mechanical
   work, positive normal tangent, load conservation and autodiff through
   footprint changes. Koutný's 92–95% air-energy share applies to his
   185SR14 example and is insufficient to infer this tyre's tangent
   stiffness. [Koutný, pp. 52–54](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=55) ·
   [Finite-shell reference](finite_geometry_loaded_radius.md)
3. **Improve traction-to-belt coupling within one pass.** Compare the
   current resultant-driven belt against a distributed-traction reference
   under combined slip and camber. If it explains measured errors in
   $C_{Fy}$, $H_{Fy}$, $M_z$ or front/rear load sensitivity, retain a small
   number of work-conjugate traction moments. Derive their effects from
   the shell at initialisation and carry any needed moment through the
   existing state architecture. Profile the added RHS cost and keep the
   brush as a single pass. Koutný's rubber-on-steel pressure-friction curve
   is an example of pressure sensitivity. Calibrate the actual road/compound
   pair with measured pressure and traction before changing the grip law.
   [Single-pass warp](tyre_single_pass_warp.md) ·
   [Koutný, §§5.3–5.4](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=63)
4. **Add specialised modes when measurement requires them.** Drum and
   cleat tests can justify curved-road contact or optional radial/lateral
   belt inertia and damping. Coast-down or drum-loss measurements can
   justify an operating-point rolling-loss law. Keep these outside the
   normal smooth-road RHS path until their value and timestep cost are
   established. High-speed uniformity, hydroplaning and wear are separate
   use cases. [Koutný, Chapters 6–9](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=74)
