# Coupled shell footprint and pressure

Set `tyres.<corner>.use_coupled_shell_contact = 1` on a construction tyre. This option uses the configured 4–16 tread ribs and their 17 longitudinal stations over the half patch. The standard setup uses eight ribs. Keep the corner's existing loaded-radius setting. The new contact calculation reads the normal load supplied by that law and its approach coordinate is internal to the footprint solve.

At initialisation, hold the beads fixed and solve the unloaded construction at 75% and 125% of the reference gauge pressure. Project the prestressed axial, radial and circumferential shell response for harmonics 0–96 onto the contact grid. The two pressure samples are linearly blended inside that range and held at the endpoints outside it. Flexibility is projected into the road-normal direction at the live camber. The existing centrifugal correction advects the unloaded crown. The flexibility remains a nonspinning, small-displacement shell tangent.

Let \(g\) be the free gap on the cambered crown, \(C\) the projected flexibility, and \(d\) the approach. Each \(\lambda_i\) is a total force on a cell and its longitudinal mirror. Solve the unilateral contact conditions

\[
q = g+C\lambda-d\mathbf 1,\qquad
q\ge0,\quad \lambda\ge0,\quad q_i\lambda_i=0,\qquad
\mathbf 1^{\mathsf T}\lambda=F_z .
\]

A small diagonal regularisation conditions coincident pressure modes. The active-set solve adds the most penetrating free cell and drops cells that would carry tensile force. The first-order autodiff path differentiates the final active-set equations. The equations are piecewise differentiable at changes in contact support.

The signed edge indicator removes the local diagonal displacement from the contact residual. Interpolating its zero brackets estimates the longitudinal edges and clips edge ribs laterally. For each rib, reconstruct pressure with piecewise linear longitudinal knots inside the estimated boundary. Integrate this curve to give the brush panel averages and normalise it to the exact solved rib force. The lateral basis remains piecewise constant across each rib. The brush and stationary friction capacity use this pressure field. The legacy quartic pressure law remains on the legacy footprint.

With the existing shear-roll option active, its lateral load estimate uses the preliminary membrane ribs. The coupled solve then uses that shear-induced gap slope and supplies the final geometry and pressure in a single solve. No additional brush pass is needed. The shell output reports the normal contribution to crown roll through the existing roll projection.

## Validation and plots

The static comparison uses 25 psi, zero spin and zero road-plane force. At 5 kN the upright coupled patch is about 210 × 104 mm front and 375 × 81 mm rear (width × length). This is shorter than the membrane–casing footprint and the front aspect ratio is still above the 1.5 target. Positive 3° camber puts the lower-side shoulder into contact in this setup. The eight plotted cases have mean pressures of 210–296 kPa at 172 kPa inflation. Separate sweeps at 20 psi and 100 km/h and at 30 psi and 200 km/h also retained mean pressure above inflation at 4, 5 and 8 kN and both camber angles. The rib-wise shape and local pressure peaks depend on discretisation.

An independent nonlinear finite-shell check at 5 kN upright places its last positive longitudinal reaction at chords of approximately 77 mm front and 58 mm rear on its nodal grid. These are nodal extents before edge reconstruction. They support the tendency toward shorter patches, with different absolute lengths.

```sh
cargo test --release --test tyre_pressure_distribution
cargo run --release --example tyre_pressure_distribution -- 25 0 5000 8000 > contact.csv
python examples/plot_tyre_pressure_distribution.py contact.csv plots
cargo run --release --example tyre_pressure_distribution -- --timing
```
