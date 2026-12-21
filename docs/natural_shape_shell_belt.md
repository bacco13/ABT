# NaturalShape in-plane shell response

NaturalShape uses the bead-constrained inflated shell for both lateral translation and yaw. The pressure-loaded meridian and the existing harmonic factorizations are evaluated at parametrisation. At each harmonic the shell supplies the compliance block

$$
C_n=\begin{bmatrix}h_n&b_n\\ b_n&a_n\end{bmatrix},\qquad
r_n=b_n/h_n,\qquad q_n=a_n-r_n b_n.
$$

The runtime restores $b_n=r_n h_n$ and $a_n=q_n+r_n b_n$ from those same shell coefficients. The previous hybrid replaced $h_n$ with a value from the lateral beam and retained $r_n,q_n$. Crown-only tyres still have their own ring or lumped structure.

The current circumferential representation uses 24 nonuniform modes for the lateral force and width warp and 64 for the yaw couple. The mean lateral component is included in $K_y^{-1}=h_0+\sum_{n=1}^{24}h_n$, and $F_y=K_yd_y$. A point lateral force excites the cosine translation phase and a reciprocal sine rotation phase. A yaw couple excites the reciprocal odd lateral motion and even yaw.

A uniform distributed yaw couple uses the solved contact half-length $a$ after shear roll. The harmonic load window is $W_n=\sin(na/R)/(na/R)$, with $W_0=1$. The runtime retains the existing yaw state with the work-conjugate readout

$$
K_\theta^{-1}=a_0+\sum_{n=1}^{64}W_n^2a_n,\qquad M_z^{\mathrm{structure}}=K_\theta d\theta.
$$

The moment-driven spatial modes use one factor of $W_n$. The second factor in the compliance sums the rotation over the same chord. The moment distribution is prescribed and stays uniform as the contact traction changes. The tyre still integrates one brush passage. No additional circumferential factorisation is required. The contact normal law and longitudinal belt foundation remain their own submodels.

Normal reference settings freeze the in-plane tangent at the configured inflation pressure and zero spin. The existing `use_live_belt_shear` option evaluates perturbed shells at parametrisation and carries pressure and squared-spin increments for all entries. The slopes are reduced-order updates about that reference. Width projection coefficients keep their reference values.

## Reproduce the deformation fields

```sh
cargo run --release --example tyre_belt_field -- setup_01.json > belt_field.csv
python examples/plot_tyre_belt_field.py belt_field.csv figures
```

The exporter finds a steady carcass state and adjusts wheel speed until the longitudinal resultant vanishes. Its cases use the front left tyre at 25 psi, 100 km/h and 6 kN. The plotted points use the corrected footprint and the runtime belt modes. Positive X is forward and positive Y is left in the tyre frame. The mapped points are $X_{\rm belt}=X+u_x$ and $Y_{\rm belt}=Y+u_y$. The lateral field includes the state translation, the camber geometry, and modal bending and warp. The longitudinal field includes the state displacement, extension relative to the patch centre, $-Y\phi(X)$ from the yaw and width warp. The deformed grid is a material-point diagnostic. The normal contact solver uses its original footprint solution.

The lateral colour scale is centred separately for each case and labelled in absolute displacement to make the smaller spatial variation visible. The geometry plots share physical axes and use unit deformation scale.
