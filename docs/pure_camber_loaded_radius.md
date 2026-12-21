# Pure camber and loaded radius

The Rust `shell` curve returns the hub height above the road. The upright stiffness is the tangent \(K_z=-\partial F_z/\partial h\) at fixed gauge pressure and spin. The runtime strategy uses the upright fit with a cosine projection of hub height. The pure-camber results below come from the separate finite-geometry shell solver.

## Road boundary condition

Let \(y\) be the axial coordinate in the tyre frame and \(z\) its upward coordinate, both relative to the hub. A prescribed camber \(\gamma\) rotates both the inflated shape and the shell displacement. The gap is

\[
g=h+z\cos\gamma+y\sin\gamma,\qquad
g\geq0,\quad \lambda\geq0,\quad g\lambda=0.
\]

The ground is flat. The beads follow the prescribed rim orientation, the hub moves in the road-normal direction and the contact reactions sum to the prescribed \(F_z\). The road applies only normal reactions in this audit. Both sides of the meridian can contact when the wheel is cambered. The centre of pressure is a result of the solve. The reaction can have a nonzero component along the tilted tyre axis and can exert an overturning moment about the hub.

For an undeformed tread node in the bottom cross section, \(z=-r(y)\). The zero-load first-touch hub height is therefore

\[
h_{\mathrm{touch}}=\max_y\bigl[r(y)\cos\gamma-y\sin\gamma\bigr].
\]

The loaded height is \(h=h_{\mathrm{touch}}-d_\gamma\), with \(d_\gamma\) the additional approach under load. At 3° the crown centreline projection costs 0.480 mm on both tyres. On the front, the continuous inflated crown first touches around 65 mm off centre. On the rear it first touches around 112 mm off centre. The road-frame centres of pressure at 6 kN are about −14.1 mm front and −42.3 mm rear. They are measured from the projection of the hub.

At 6 kN, 25 psi and zero spin, the changes from 0° to +3° are as follows.

| Contribution to loaded hub height [mm] | Front | Rear |
| --- | ---: | ---: |
| Crown centreline projection | −0.480 | −0.480 |
| Off-centre first contact relative to projected centreline | +1.790 | +3.063 |
| Additional compression at the same load | −1.103 | −1.967 |
| **Net** | **+0.206** | **+0.615** |

Computing the road-normal gap directly from the deformed Cartesian points reproduced the assembled constraint to within \(2\times 10^{-16}\,\mathrm m\). The largest force residual was 0.34 N. At 6 kN, changing front camber from +3° to −3° changed the hub height by 0.00043 mm and reversed the centre-of-pressure shift to within 0.05 mm. Increasing the front shell from 12 to 16 meridional segments per half belt and sidewall, 32 to 48 harmonics and 41 to 51 contact stations yielded a +0.185 mm change from upright at 6 kN and −0.369 mm at 8 kN. The base mesh gave +0.206 and −0.500 mm respectively. The reference is a static, frictionless shell with a quadratic bending law. The net camber sensitivity depends on the crown shape and the equilibrium compression and has no measured reference here.

## Reproduce the sweeps

Run from the repository root with NumPy, SciPy, Matplotlib, pandas and JAX available.

```sh
cargo run --release --example tyre_loaded_radius_bench -- curves > radius.csv
cargo run --release --example tyre_contact_meridian -- 25 setup_01.json --corner fl > front.csv
cargo run --release --example tyre_contact_meridian -- 25 setup_01.json --corner rl > rear.csv
for angle in 0 3; do
  OPENBLAS_NUM_THREADS=1 python examples/tyre_pure_camber_radius.py front.csv --axle front --camber "$angle" > "front-$angle.csv"
  OPENBLAS_NUM_THREADS=1 python examples/tyre_pure_camber_radius.py rear.csv --axle rear --camber "$angle" > "rear-$angle.csv"
done
python examples/plot_tyre_pure_camber_radius.py radius.csv front-0.csv front-3.csv rear-0.csv rear-3.csv --front-meridian front.csv --output plots
```
