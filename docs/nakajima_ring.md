# Pneumos Arcus flexural-ring tyre

Select `tyres.model = "arcus"` for the setup-selected vehicle or
use `Pneumos<Arcus>` with typed axles. The tyre uses a prescribed
inflated crown, geometric multi-row contact, the sprung loaded-radius
law and the existing single-pass brush. The in-plane structure is a
one-dimensional periodic beam with a lateral elastic foundation (Tiber Ring). The earlier selector
`nakajima_ring` is accepted for existing setups.

## Centred force and moment

The ring uses the tensioned lateral bending equation in Nakajima,
*Advanced Tire Mechanics*, Eq. 11.221, with periodic boundary conditions.
For distance $x$ from the contact centre and lateral displacement $v$,

$$
EI_z v'''' - T v'' + k_s v
= F_y\,\delta(x) - M_z\,\delta'(x).
$$

The centred lateral force produces an even displacement. The centred
yaw couple produces an odd displacement and a rotation at midspan.
The section rotation is $\psi=v'$. Each Fourier harmonic uses the
same operator for both excitations:

$$
k_n=\frac{n}{R}, \qquad
G_n=\frac{1}{\pi R (k_s+T k_n^2+EI_z k_n^4)}, \qquad n\geq 1.
$$

At midspan, $K_{\rm lat}^{-1}=1/(2\pi R k_s)+\sum_{n=1}^{24}G_n$ and
$K_{\rm tors}^{-1}=\sum_{n=1}^{64}k_n^2G_n$. The $n=0$ mode contributes
to lateral translation and has zero slope. These are the compliances of
the same periodic beam and modal truncation used in the brush. The
states are `dx`, `dy` and `dtheta`, with `dtheta` the elastic midspan
rotation due to $M_z$. The brush uses the ring's lateral slope in its lateral velocity.
The longitudinal term uses Euler–Bernoulli section kinematics. A point
at lateral offset $y$ rotates about the centreline by $\psi=v'$ and has
fore–aft displacement $\Delta u_x=-y\psi$. Along the forward-rolling
passage $\dot{x}=-U$, so the velocity from the frozen profile is

$$
\Delta V_{bx}=-U\,\frac{\partial(-y\psi)}{\partial x}=U y v''(x).
$$

The beam displacement is standard Euler–Bernoulli kinematics. The
convective derivative and its use in the multirib brush are the
implementation's coupling. Nakajima's chapter is the reference for the
lateral beam equation. The displacement hypothesis appears in
[MIT Structural Mechanics, Lecture 2, Eqs. 2.35–2.37](https://ocw.mit.edu/courses/2-080j-structural-mechanics-fall-2013/71034688fba0ff26d25653a4bd236a4a_MIT2_080JF13_Lecture2.pdf#page=14).
The cross-tread contribution reverses sign with $y$. A constant yaw angle
moves the two shoulders fore–aft without a convective velocity component.
Curvature produces the velocity gradient as a tread element crosses the patch.

## Setup inputs

The common per-corner geometry and support settings are:

| Setting | Purpose |
| --- | --- |
| `r`, `belt_width`, `tread_profile_c2`, `tread_profile_c4`, `tread_profile_c6` | Inflated rolling radius, width and crown coefficients in metres. |
| `crown_lateral_foundation` | Positive lateral support per unit circumferential length $k_s$ in N/m². |
| `k_longitudinal`, `k_z`, `c_z` | Longitudinal casing stiffness and vertical spring and damper. |
| `inflation_pressure` | Gauge pressure in Pa. Circumferential tension uses $T=pRW+\rho W H(\omega R)^2$ for belt thickness $H$. |
| `crown_normal_foundation` | Optional geometric contact support in Pa/m. The default is zero. |

Select the belt inputs once per corner using `arcus.input`.

| Input | Settings |
| --- | --- |
| `"laminate"` (default) | Supply a balanced ply pair under `construction.belt`. With $A_x=A_{11}-A_{12}^2/A_{22}$, the ring uses $EA=WA_x$ and $EI_z=f_{EI}A_xW^3/12$. The optional per-laminate `bending_rigidity_factor` is $f_{EI}$ and defaults to one. Ply inputs supply total thickness and density. |
| `"coefficients"` | Supply positive `arcus.ei` in N m², `belt_width` and `belt_thickness` in metres, and `belt_density` in kg/m³. Optionally supply `arcus.ea` in N and `arcus.radial_ei` in N m². The computation uses the supplied in-plane $EI_z$ directly. |

If `arcus.ea` is omitted, the equivalent uniform section gives
$EA=12EI_z/W^2$. Supply it explicitly to vary $EI_z$ independently of
axial stretch. The radial rigidity used by Thermos defaults to
$EAH^2/12$ and can be supplied independently. `arcus.ei` is the final
effective in-plane rigidity. Enter any calibration in this value when configuring the direct mode.

```json
{
  "arcus": {
    "input": "coefficients",
    "ei": 4500,
    "ea": 700000
  },
  "belt_width": 0.28,
  "belt_thickness": 0.002,
  "belt_density": 1450,
  "crown_lateral_foundation": 90000,
  "k_longitudinal": 150000
}
```

Merge the block into a complete corner setup with the inflated crown,
pressure and shared tyre parameters. Both input modes feed the same
runtime ring and brush. Yaw stiffness is derived from the beam response
in both modes. Corona accepts a prescribed yaw spring as part of its
separate lumped structure.

An 816-point front and rear sweep reproduced the prior Arcus curves
exactly with each input mode at matched coefficients. The regression
covers cornering stiffness, lateral force, aligning moment and footprint
outputs. Both input modes are also checked against finite differences
through the same autodiff runtime.

For the old lateral-only mode, see the
[historical Arcus and Lamina comparison](arcus_lamina.md).

## Reference comparison against Forma

The initial comparison used the front and rear construction at 25 psi,
100 km/h and zero camber, with 80 °C initial tread temperature and local
frictional heating active. The free-rolling equilibrium used $|F_x| < 0.05$ N. Cornering stiffness was
measured across $-0.5^\circ$ to $+0.5^\circ$. Arcus took its prescribed
inflated crown and casing support from the corresponding Forma section.
The supplied-crown fit retained shoulder drop and differed from the
Forma crown by at most 0.014 mm at the front and 0.331 mm at the rear.

The two runs shared tread and friction inputs. Arcus used the full
laminate beam rigidity factor of 1 and geometric contact. Forma used
the calibrated factor of 0.312, the CLT footprint and projected shell
pressure. The results compare the complete tyre variants.

| Axle at 8 kN | Arcus $C_{Fy}$ (kN/deg) | Forma $C_{Fy}$ (kN/deg) | Arcus peak lateral force (kN) and angle | Forma peak lateral force (kN) and angle |
| --- | ---: | ---: | --- | --- |
| Front | 3.772 | 3.784 | 9.766 at 3.7° | 9.839 at 3.8° |
| Rear | 6.177 | 5.000 | 10.238 at 3.2° | 10.115 at 3.6° |

A release benchmark timed complete single-tyre evaluations over 48 states
and used the median of nine repetitions. Passive evaluations took 52.4
and 54.5 µs for front and rear Arcus, and 108.7 and 101.7 µs for Forma.
With eight autodiff directions the corresponding timings were 219.5 and
215.2 µs for Arcus, and 390.8 and 329.2 µs for Forma. These timings cover
runtime force and state-rate evaluation after parametrisation.

[Nakajima, Cornering Properties of Tires](https://link.springer.com/chapter/10.1007/978-981-13-5799-2_11)
