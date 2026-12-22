# Comparing Pneumos Arcus and Lamina

This historical comparison documents the original Lamina and Arcus
kinematics before the crown variants were consolidated. At matched inputs
their periodic beam and lumped stiffnesses agree. Their tread kinematics
produce materially different lateral forces and aligning moments.

The current catalog carries the Arcus response and resolves its belt
properties from either laminate data or direct coefficients. The
lateral-only Lamina remains in the research history.

## Shared contact and structure

Both presets use the prescribed inflated crown, Orma Crown geometric
contact, Altus Spring loaded radius and the same Stria–Thermos passage.
A fixed vertical load, camber and inflation produce the same footprint
and pressure. Both get their in-plane ring rigidity from the balanced
two-ply laminate and use an externally supplied casing foundation. The
same extension model is available for net longitudinal force.

For belt width $W$, total belt thickness $H$, radius $R$, density $\rho$ and
gauge pressure $p$, the effective hoop rigidity per unit width, the
in-plane bending rigidity and the running hoop tension are

$$
A_x=A_{11}-\frac{A_{12}^2}{A_{22}},\qquad
EA=WA_x,\qquad
EI_z=f_{EI}\frac{A_x W^3}{12},\qquad
T=pRW+\rho HW(\omega R)^2.
$$

Here $f_{EI}$ is the optional common `bending_rigidity_factor`. The
bending rigidity above comes from hoop extension across the tread
width. The laminate through-thickness bending matrix serves other
deformation directions.

The two implementations feed the same periodic Green function for the
centred lateral force and yaw couple,

$$
EI_z v''''-T v''+k_s v=F_y\delta(x)-M_z\delta'(x),\qquad
k_n=\frac{n}{R},\qquad
G_n=\frac{1}{\pi R\left(k_s+T k_n^2+EI_z k_n^4\right)}.
$$

With $x=0$ at midspan and $F_y$ and $M_z$ in the tyre's signed convention,

$$
\begin{aligned}
v(x) &= d_y + F_y\sum_{n=1}^{24}G_n(\cos k_nx-1)
             + M_z\sum_{n=1}^{64} k_nG_n\sin k_nx, \\
K_y^{-1} &= \frac{1}{2\pi R k_s}+\sum_{n=1}^{24}G_n, \qquad
K_{\theta}^{-1}=\sum_{n=1}^{64}k_n^2G_n, \\
F_y &= K_y d_y, \qquad M_z = K_{\theta} d_{\theta}.
\end{aligned}
$$

These equations are the elastic response before adding camber and ply
steer to the belt path, or force-arm corrections to the reported moment.
Lamina passes through a legacy nominal stiffness conversion to recover
the supplied $k_s$. Arcus passes $k_s$ straight to the beam. Read
`k_lateral_effective` for the same $K_y$ on both variants.
`k_torsional` reports the same midspan stiffness for either one.
Both apply the centred yaw couple. The chord-averaged shell response
belongs to Forma.

## Where the brush inputs diverge

Both pass the same lateral slope $v'(x)$ into the belt velocity
$V_{by}=V_{road,y}-U v'(x)$ at a given structural state. Arcus also
treats the belt cross section as rigid in its plane and follows the
Euler–Bernoulli section rotation $\psi(x)=v'(x)$. At cross-tread
coordinate $y$ the incremental fore–aft displacement is

$$
\Delta u_x(x,y)=-y\psi(x)=-y v'(x).
$$

Forward rolling carries a tread element from positive $x$ to negative $x$.
The incremental velocity passed to Stria is therefore

$$
\Delta V_{bx}=-U\frac{\partial \Delta u_x}{\partial x}
             = U y v''(x).
$$

The term grows with distance from the centre row and reverses sign across
the crown. It is excited by both the even lateral force response and the
odd yaw-couple response. Lamina omits this term. Its longitudinal velocity
still includes the shared axial extension from $F_x$ and the crown and
camber kinematics.

Opposite local longitudinal shears can cancel in $F_x$ and still have
a net yaw arm. In a combined-slip brush they can also draw from the
same local friction limit as the lateral shear. This is why $F_x=0$
and equal $K_y,K_{\theta}$ can coexist with different $C_{Fy}$, $F_y$ and
$M_z$. The different brush moment then changes the converged $d_{\theta}$
and lateral slope. The shared three-state relaxation and single brush
traversal handle that feedback.

Arcus enforces a rigid section and assumes its rotation equals the
centreline slope. The real casing and laminate may shear and warp.
Forma's shell response can allow that motion. Arcus supplies a useful
limiting case, and the shear and aligning-moment results need validation
before replacing a calibrated tyre with it.

## Matched-input measurements

The comparison used 25 psi, 100 km/h, 0° camber, 80 °C initial tread
temperature and local flash-heating feedback. Each sample solved free
rolling to $|F_x|<0.05$ N and balanced the three carcass states. The $C_{Fy}$ secant spans ±0.5°. The
same supplied crown, normal law, $k_s$, longitudinal casing stiffness,
materials and brush parameters were used in each pair.

| Common $f_{EI}$ | Axle at 8 kN | Lamina $C_{Fy}$ (kN/deg) | Arcus $C_{Fy}$ (kN/deg) | Lamina peak (kN, deg) | Arcus peak (kN, deg) |
| ---: | --- | ---: | ---: | --- | --- |
| 1 | Front | 5.47 | 3.77 | 10.21 at 3.3° | 9.77 at 3.7° |
| 1 | Rear | 7.48 | 6.18 | 10.44 at 3.0° | 10.24 at 3.2° |
| 0.312 | Front | 2.90 | 1.63 | 9.92 at 4.5° | 9.03 at 5.4° |
| 0.312 | Rear | 5.22 | 3.04 | 10.29 at 3.7° | 9.65 at 4.4° |

At full laminate rigidity the common $K_\theta$ is 35.65 kN m/rad
for the front and 74.59 kN m/rad for the rear. At each model's peak
force the front aligning moment is about −2 N m in Lamina and
+198 N m in Arcus. The rear readings are +9 N m and +188 N m. Match
aligning moment as well as cornering stiffness when choosing a reduced
model. The historical Arcus versus Forma comparison also changed the
contact law and effective bending factor.

The ring eigenvalues and longitudinal extension come from modal sums.
Both variants use 24 lateral-force and 64 yaw harmonics and share the
same precomputed basis matrices. Arcus builds an extra rotation-gradient
series per evaluation and combines it with longitudinal strain per
lateral row. Equilibrium iterations belong to the steady sweep and
are outside the runtime tyre.

| Axle | Lamina passive (µs) | Arcus passive (µs) | Lamina AD8 (µs) | Arcus AD8 (µs) |
| --- | ---: | ---: | ---: | ---: |
| Front | 58.2 | 58.7 | 221.1 | 218.8 |
| Rear | 63.4 | 66.5 | 199.7 | 229.8 |

These are medians per complete single-tyre evaluation in the release build
at the common rigidity factor of 0.312. The benchmark evaluated 48 supplied states per group, 12 passes per sample
and 21 timed pairs, alternating the order of the models. AD8 evaluates
eight derivative directions together. Measured per-pair median overhead
is about 5% in passive arithmetic and near 0% front and 9% rear in AD8,
with run-to-run variation. Select the two presets on their physics.

## Current typed model

The supplied-crown tyres use `PrescribedCrown<S, R>`. Arcus resolves its
laminate and coefficient inputs through one `TiberRing` strategy.
See the [current Arcus setup](nakajima_ring.md#setup-inputs).

The relevant implementations are [the beam Green function](../src/pneumos/tiber/fourier.rs),
[the crown structure strategies](../src/pneumos/tiber/variants.rs),
[the row kinematics](../src/pneumos/tiber/passage.rs) and
[the brush velocity and force equations](../src/pneumos/stria.rs).
