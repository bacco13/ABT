# Lateral belt bending: equation and units review

The point-load and zero-tension reference is the Nakajima excerpt supplied
for this project (equations 11.39–11.40). The model uses a straight,
infinite beam on a linear elastic foundation. This is an approximation of
an actual closed belt under a distributed contact load. It is not a
finite-ring or distributed-load solution.

With `x` [m] along the tyre, lateral displacement `y` [m], total force
`F` [N], total belt bending rigidity `D = E*J` [N m²], total belt tension
`T` [N] and foundation stiffness per longitudinal length `k` [N/m²],

```text
D*y'''' - T*y'' + k*y = F*delta(x)    [N/m]
```

Both sides have units of force per length. `k*y` is [N/m], and `delta(x)`
is [1/m]. These are **total-belt quantities**, integrated across the belt
width; `k` is per unit longitudinal distance, not per unit tread width.
For zero tension the supplied reference gives, using `|x|`,

```text
lambda = (k/(4*D))^(1/4)                         [1/m]
y(x) = F*lambda/(2*k) * exp(-lambda*|x|)
       * (cos(lambda*|x|) + sin(lambda*|x|))     [m]
KLat = F/y(0) = 2*k/lambda = 8*D*lambda^3       [N/m]
k = KLat*lambda/2                                [N/m²]
```

The implementation treats `KLat` as the **zero-tension point-load**
stiffness, calculated from the pressure-dependent setup. It inverts this
relationship to determine `lambda`; it does not identify a separate measured
foundation stiffness. Therefore changing `E`, width or pressure also changes
the implied `k`. This assumption matters when fitting the model.

For nonnegative `T`, the implementation extends the supplied tensionless
solution analytically. Define `q = sqrt(k/D) = 2*lambda²` [1/m²],
`a = sqrt((2*q + T/D)/4)` [1/m], and
`b² = (2*q - T/D)/4` [1/m²]. For `b² > 0` its normalized shape is
`exp(-a*|x|)*(cos(b*|x|)+(a/b)*sin(b*|x|))`. For zero or negative `b²`
the implementation uses the repeated-root limit or equivalent real
exponentials. The centre stiffness is `4*D*a*q = KLat*a/lambda` [N/m].
At the centre `-y''(0) = q*y(0)` [1/m]; at zero tension this reduces to
`2*lambda²*y(0)`. This extended tensioned solution is a derivation from the
stated beam equation, not a claim that the supplied Nakajima excerpt gives
the same tension formula. Pressure and centrifugal tension are approximate
ring terms; the force acts at the beam centre. The code uses the full shape
and its slope, not only the quadratic Taylor approximation.

A width-normalized formulation is also possible, but every quantity must be
normalized together: `D/W` [N m], `T/W` [N/m], `k/W` [N/m³] and `F/W`
[N/m], where `W` is full belt width [m]. It produces the same equation and
displacement. The code does **not** divide only the force, rigidity or
foundation stiffness by width; doing so would mix conventions.

## Effective section assumption

The belt now uses the rectangular-section centroidal second moment
`J = belt_thickness * belt_width³ / 12` [m⁴], with `E = belt_E` [Pa].
This corrects the former convention, which omitted the factor 1/12. At fixed
`belt_E` the bending rigidity is therefore twelve times smaller than before;
pressure tension and the derived foundation stiffness also change the
resulting response. A real composite belt may require independently measured
or composite-theory bending rigidity and recalibration.
The belt's axial rigidity uses `belt_axial_stiffness_factor * E * thickness
* width` [N], so changing `E` also changes longitudinal behaviour.

## Derivative plot

Run `python3 examples/plot_tyre_fy_derivatives.py --pressure-psi 25` from the
crate root. It reads `setup_01.json` at runtime by default and writes a
standalone SVG plot and CSV. The angle sweep and 2/4/6/8 kN loads
match `tyre_fy_curve`; the optional pressure overrides the front-left setup.
Each point solves the equilibrium states. AutoDiff computes the Jacobian of
the **equilibrium residual**, then uses implicit differentiation to include
state movement with angle. Finite differences independently re-solve on both
sides using a 0.0001° half-step. Both results are signed [N/deg]. Failed
solutions are shown as gaps and reported in the CSV. The regularized passage reduces stick/slip kinks; other branches remain, so
AD is not a proof of global smoothness. The Broyden iteration itself is not
being differentiated.


## Dimensional force balance and tension magnitudes

A free-body balance of an element of length $dx$ has distributed load
$q(x)\,dx$ [N]. With $M=EIy''$ [N m] and $V=M'$ [N], equilibrium gives
$V'-Ty''+ky=q$ [N/m]. A concentrated force is represented by
$q=F\delta(x)$, where $\delta$ has units $1/\mathrm m$. Integrating the
beam equation through the load gives $EI[y''']-T[y']=F$ [N]; for a continuous
slope this is $EI[y''']=F$. Thus both N/m in the local equation and N in the
integrated force balance are correct. Compare the distributed-reaction
formulation in the [University of Florida beam-on-foundation notes](https://web.mae.ufl.edu/nkim/egm5533/solution/Chap10Student.pdf).

The numerical tension examples previously reported here used the old $J$
without the factor of 1/12 and are no longer valid. Recalculate them using
the corrected geometry before using them for calibration.
