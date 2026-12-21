# Loaded cord geometry check

This audit checks geometry before using the loaded shape to calculate pneumatic stiffness. The first calculation tests a fixed crown against a free, inextensible meridian. The second reconstructs the loaded shape of the existing prestressed linear shell, which bonds the casing to the belt. The F1 cases are upright, static and at 25 psi.

## Free meridian against a prescribed crown

Let \(r,y\) be radius from the hub and lateral position, \(s\) arc length from the fixed bead, and \(\theta\) the tangent angle from the outward radial direction. The constant-tension, zero-bending meridian of the radial-membrane construction has the first integral

$$
\frac{dr}{ds}=\cos\theta,\qquad
\frac{dy}{ds}=\sin\theta,\qquad
\sin\theta=A+B r^2,\qquad
ds=\frac{d\theta}{2Br}.
$$

The angle parametrisation can pass through a shoulder overhang. For local radial approach \(d\), the trial crown is \(r_c(y;d)=r_c(y;0)-d\). At fixed trial attachment \(y_a\), the numerical solve matches the free cord endpoint to \((r_c(y_a;d),y_a)\) and satisfies

$$
\ell_{\mathrm{free}}+\int_0^{y_a}\sqrt{1+(\partial_y r_c)^2}\,dy
=\ell_{\mathrm{half}}.
$$

The free-attachment calculation seeks a matching tangent within the finite belt width and checks whether the sidewall crosses the crown. A second calculation fixes the join at the belt edge and records the mismatch between the sidewall and crown tangents. The F1 half length comes from the inflated meridian export. The meridian is an inextensible surrogate in this calculation. The F1 shell has oblique casing cords and permits belt and shoulder deformation. The local approach in this test is prescribed and does not specify a vertical force. [Koutný, §§4.4 and 5.1](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=52)

### Koutný reference

For the 11×17 cross-section of Table 6.4.1, the unloaded result is 30.158 L and a 46.664° bead angle. The published values are 30.2 L and 46.7°. The tangent moves from 117.16 mm off centre unloaded to 138.99 mm at the book's 21.4 mm approach, within the prescribed 149.2 mm half width. The open markers beyond about 22.4 mm show where the calculated sidewall dips below the bead radius in the simplified rim-clearance check.

The meridian and the equatorial free belt are separate geometry checks. At each published approach, the latter uses the tabulated \(T,k_u,k_v\) in the reconstruction of §5.2, with a road-tangent equator and constant perimeter. The calculated chords are short in all three cases. [Koutný, Tables 6.4.1–6.4.2](https://wanderlodgegurus.com/database/Theory/TireGeometry.pdf#page=83)

| Rim | Approach [mm] | Published chord [mm] | Reconstructed chord [mm] |
|---|---:|---:|---:|
| 8×14 | 24.86 | 124 | 105.87 |
| 10×16 | 22.16 | 105 | 82.35 |
| 11×17 | 21.40 | 99 | 75.62 |

The equator perimeter residual is below \(7\times10^{-15}\) m. The chord discrepancy still requires checking the free-arc displacement-to-road mapping and the chord convention against the published solution.

### F1 fixed crown

The translated F1 crown yields no feasible smooth join in the sampled compressive range from 0 to 40 mm. With the cord forced onto the belt edge, absolute tangent mismatch at 20 mm is 30.8° front and 31.3° rear. At 30 mm it is 43.9° and 44.4°. Length and lateral closure residuals are below \(4\times10^{-15}\) m. A higher-order quadrature, denser front meridian and alternate crown interpolant still find no join and change the 20 mm mismatch by 0.02° front and 0.79° rear. The fixed profile therefore removes shoulder motion that matters at these approaches.

## Bonded F1 shell

The normal contact reactions at each specified \(F_z\) drive the modal shell. The script projects those reactions back onto the shell nodes and reconstructs \(r,y\) and circumferential displacement at each material azimuth. The resulting road-normal displacements agree with the original contact compliance matrix to \(10^{-10}\) m. The belt edge is a material join, so it moves with the adjoining casing.

To track a casing cord, the script samples the same mould material path through the inflated and loaded states. The angle \(\beta=\pm50^\circ\) is measured from the hoop direction in the mould. For the exposed sidewall segment from belt edge to bead,

$$
\phi(s)-\phi_\mathrm{edge}
=\int_0^s\frac{\cot\beta}{r_\mathrm{mould}(\xi)}\,d\xi,
\qquad
\ell=\int\left\|\frac{\partial\boldsymbol x}{\partial s}\right\|\,ds.
$$

The length diagnostic applies to this segment. It omits the cord beneath the belt. Reported ranges span both families and belt-edge azimuths from the patch centre to the top in 5° increments.

| Axle at 6 kN | Hub approach [mm] | Edge motion inboard [mm] | Edge motion radially inward [mm] | Local belt angle change magnitude | Length change from inflated |
|---|---:|---:|---:|---:|---:|
| Front | 17.94 | 3.37 | 5.70 | 12.80° | −1.04% to +1.10% |
| Rear | 17.49 | 3.91 | 4.74 | 11.32° | −0.86% to +0.92% |

At 8 kN, local belt angles change by 17.61° front and 16.35° rear. The sampled length range is −1.38% to +1.47% front and −1.15% to +1.23% rear. The lengths remain above the corresponding mould values in every sampled case. Refining from 96 to 144 harmonics, 81 to 101 stations and from 24 to 32 meridional elements per front half changes the 8 kN front rotation by 0.16° and its length limits by less than 0.01 percentage points. These are kinematic predictions from the existing linear shell about the inflated shape. Actual loaded tyre geometry and cord stresses remain to be verified.

## Consequence for loaded radius

The bonded shell allows the shoulder to move and flatten while retaining the bead and casing connection. Before differentiating air volume to obtain stiffness, use a deforming crown with bonded shoulders in the volume calculation, check the loaded chord and shoulder displacement at fixed approach, and resolve the reference chord discrepancy. This audit consists of standalone diagnostics.

## Reproduction

Pass the existing inflated front and rear 25 psi meridian exports in the same directory. The archive includes these inputs and the mesh-16 front export.

~~~sh
OPENBLAS_NUM_THREADS=1 python examples/tyre_loaded_cord_check.py meridians cord_results
OPENBLAS_NUM_THREADS=1 python examples/tyre_bonded_cord_check.py meridians cord_results
python examples/plot_tyre_loaded_cord_check.py cord_results loaded_cord_geometry.png

OPENBLAS_NUM_THREADS=1 python examples/tyre_loaded_cord_check.py meridians cord_refined --front-meridian meridian_front_25_mesh16.csv --order 80 --interpolant cubic
OPENBLAS_NUM_THREADS=1 python examples/tyre_bonded_cord_check.py meridians cord_refined --front-meridian meridian_front_25_mesh16.csv --modes 144 --stations 101
~~~
