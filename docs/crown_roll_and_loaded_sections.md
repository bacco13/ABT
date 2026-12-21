# Loaded cross sections and crown roll

The finite-shell reference solves the front and rear NaturalShape constructions at 25 psi, zero spin and zero road-plane traction. The rim and beads hold the prescribed camber angle. The hub height equilibrates the road-normal load. The plotted section runs from bead to bead across the bottom of the tyre at longitudinal midspan. The outer crown adds the radial tread offset. Each dashed reference is the inflated section at the free solution's hub position and imposed camber.

## Roll measurement

In each meridional section, take \(y_i,z_i\) on the inflated belt relative to its weighted widthwise centroid. With \(w_i\) the trapezoidal width weights and \(u_y,u_z\) the section displacement, the projection onto a small rigid rotation is

\[
\beta(\phi)=
\frac{\sum_i w_i(y_i u_{z,i}(\phi)-z_i u_{y,i}(\phi))}
     {\sum_i w_i(y_i^2+z_i^2)}.
\]

This angle is relative to the imposed rim angle. It removes uniform translation and leaves crown bending and warp in the residual. The reported roll averages \(\beta(\phi)\) with the marginal longitudinal reaction from the free solution. The measure is linear in the shell amplitudes. For the constrained solve those weights are held fixed and the solver removes that one direction from its search space. The shell can still translate, squash and warp. The pressure redistributes and hub height changes while load, materials, inflation and rim angle are held fixed.

The load audit makes a distinction between the road resultant and the modal constraint reaction. With zero road-plane traction the pressure moment about the hub is \(M_x=\sum_j y_{\mathrm{road},j}\lambda_j\). The effective reaction that holds the chosen roll projection at zero is conjugate to that projection. Its distribution and moment arm differ from those of the road load. The difference between the free and constrained height is an estimate specific to this roll definition and boundary condition.

| Axle | \(F_z\) [kN] | Free \(M_x\) [N·m] | Free crown roll [deg] | \(h_\mathrm{free}-h_\mathrm{locked}\) at 3° [mm] | \(h_\mathrm{free}(3°)-h_\mathrm{free}(0°)\) [mm] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Front | 6 | −82.4 | −2.43 | −3.49 | +0.19 |
| Front | 8 | −74.6 | −2.63 | −3.50 | −0.37 |
| Rear | 6 | −253.2 | −2.40 | −4.55 | +0.47 |
| Rear | 8 | −261.0 | −2.59 | −4.44 | +0.01 |

The standard mesh changed the free roll angle by at most 0.03° and preserved the direction of the isolated height change. The isolated height change differed by 0.25–0.86 mm between meshes. The maximum load error was 0.87 N and the maximum overlap at solver contact nodes was below 4 μm. The upright solutions are symmetric. The artificial roll constraint changes the pressure pattern substantially, so the isolated height change describes the response to releasing this constraint and depends on how roll is defined.

## Runtime contact

The NaturalShape setup uses membrane–casing footprint geometry and the shell pressure projection. The shape at the reference inflation pressure is condensed into an even hexic for the crown. The running crown gets a first-order correction in squared wheel speed. At each call, a scalar load balance finds the depth of that crown into the road in the footprint model. The tilted cross-tread crown determines where indentation \(d(y)\) is positive. With longitudinal curvature \(\kappa=\cos\gamma/R\), those sections contribute a chord \(2\sqrt{2d(y)/\kappa}\) and an initial mean stress \(p_\mathrm{gauge}+2K_\mathrm{case}d(y)/3\). The casing coefficient condenses the sidewall material response of the inflated shell. Across the width the integrals use the projected road area. The footprint depth is distinct from the hub-height state.

The pressure projection retains the footprint, puts \(p_\mathrm{gauge} A_i\) on each rib and distributes the excess \(F_z-p_\mathrm{gauge}\sum_i A_i\) with the precomputed prestressed shell compliance. Nonnegative pressure coefficients are solved on overlapping lateral basis functions and integrated into the eight rib loads. The brush uses each rib's mean pressure times the configured longitudinal function \(1.25(1-|x/a_i|^4)\) inside the half chord \(a_i\). The factor preserves the rib load. The effective pressure used by the brush is piecewise constant across the rib widths.

The roll used to update the runtime footprint is driven by the estimated carcass shear distributed with the preliminary normal pressure. Normal pressure contributes to the reported shell roll and overturning moment. The separate vertical law does not feed this roll back into hub height. With the optional finite-shell fit selected, the model applies a cosine projection to the hub height and evaluates the upright law at the current pressure and spin. The bundled setup otherwise uses the spring and damper.

## Reproduce

Export the front and rear meridians at 25 psi using the four-corner setup and the existing tyre contact meridian exporter. The fine meridians use 16 construction segments per half belt and half sidewall and the standard meridians use 12. For each axle, run the audit on the fine mesh at 0° and 3°. Run the 3° comparison with the standard mesh to measure sensitivity to resolution. The corresponding finite contact solves use 48 and 32 Fourier modes, 51 and 41 longitudinal contact stations, and 224 and 160 angular energy quadrature points. The CSV files contain the exact road-frame coordinates and scalar results used in the figures.

```sh
OPENBLAS_NUM_THREADS=1 python examples/tyre_crown_roll_audit.py front_fine.csv --axle front --mesh fine --camber 3 --output front_fine_3
python examples/plot_tyre_crown_roll_audit.py front_fine_0 front_fine_3 rear_fine_0 rear_fine_3 front_standard_3 rear_standard_3 --output plots
```
