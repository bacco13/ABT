# Tandem-cam effective road (SWIFT-style enveloping)

## Responsibility

A rigid tandem-cam follower turns a longitudinal profile or a 3D road
height field into an effective local plane for each wheel. This is a **geometric** tyre-enveloping
model, based on Schmeitz's tandem-cam approach for SWIFT. It is not another
vertical spring, damper, contact-pressure model or belt dynamics model.

The vehicle evaluates hub positions, then World evaluates the road and
publishes the effective plane onto the existing corner bus. Chassis computes
loaded radius and its velocity. Altus computes compression and vertical
force; Orma and Stria continue to model the footprint and tangential contact.
There are no extra ODE states or additional tyre passes.

## Equations

Let the longitudinal road elevation be **z(X)** [m], piecewise linear in
world X [m], independent of world Y. The road is extended horizontally beyond
the first and last supplied points.

The cam's lower boundary is a superellipse, specified by horizontal
semi-axis **a** [m], vertical semi-axis **b** [m] and exponent **p** [-] > 1.
The positive ordinate **e(s)** [m] below its centre is

$$
e(s)=b\left(1-\left|\frac{s}{a}\right|^p\right)^{1/p},
\qquad |s|\le a.
$$

The cam is raised until it cannot penetrate the road; subtract b to
reference its height to an undeformed flat road:

$$
H(X)=\max_{|s|\le a}\left[z(X+s)+e(s)\right]-b.
$$

For a segment of gradient **m** [m/m], the maximum is at the following
stationary point, clipped to the segment's overlap with the cam domain:

$$
t=\left(\frac{|m|a}{b}\right)^{p/(p-1)},
\qquad
s^*=\operatorname{sgn}(m)\,a\left(\frac{t}{1+t}\right)^{1/p}.
$$

Since the objective is concave on each linear segment, evaluating its
clipped maximum and taking the greatest of those candidates gives the exact
envelope for this road representation. Stationary offsets and ordinates
are cached at initialisation. Runtime uses a binary search and only checks
segments within the two cams. Flat or uniformly inclined segments use an
affine expression, without runtime powers.

The tandem spacing **l** [m] is a fraction of the reference full contact
chord **L_ref** [m]. With front/rear cam heights:

$$
H_f=H(X+l/2),\qquad H_r=H(X-l/2),\qquad l=p_{ls}L_{ref}
$$

the effective height **w** [m] and forward slope **m_eff** [m/m] are

$$
w=\frac{H_f+H_r}{2},
\qquad
m_{eff}=\tan\beta=\frac{H_f-H_r}{l}.
$$

The local normal is proportional to (-m_eff, 0, 1), and the effective
plane is anchored at the hub's world X/Y position. The height gradient is
**not** the secant slope. For an interior cam/segment maximiser, H' is the
segment gradient; for an active fixed road knot, H' = -e'(s). Therefore

$$
\frac{dw}{dX}=\frac{H'_f+H'_r}{2},
\qquad
\dot w=\frac{dw}{dX}\dot X.
$$

Here X-dot is the wheel's global longitudinal velocity [m/s]. Altus
receives the exact geometric road rate w-dot [m/s] for the damping law;
the existing ground normal remains available to chassis.

## Per-wheel reaction coupling

The road normal is expressed in the body yaw frame. For internally generated
road planes, the actual wheel axle unit vector a is formed from mechanical
steer and camber. The contact frame is

- forward tangent: unit vector parallel to a × n;
- lateral tangent: n × forward;
- normal: n.

The tyre sees the hub velocity projected onto these tangents, and the
signed angle between axle and road plane gives effective camber.
After the local tyre law evaluates, the reaction is

$$
\mathbf F=F_x\mathbf e_x+F_y\mathbf e_y+F_z\mathbf n.
$$

Fx, Fy and Fz [N] remain in the contact frame for the brush, pressure,
relaxation and wheel torque. The projected horizontal force drives
longitudinal/lateral acceleration and yaw/pitch/roll transfer; the vertical
component drives unsprung acceleration. The vertical projection of the
aligning moment adds to yaw. The old mean-normal gravity approximation is
disabled for internally generated roads to avoid counting slope twice.
External track-server planes retain their historical behaviour.

The tangent velocity and force projections use the same orthonormal basis.
The vertical law still receives vertical effective height and its actual
gradient (as in v1), not the distance to the secant plane. The separate
height and slope filters therefore do not guarantee exact energy
conservation across a short obstacle. A full dynamic ring, exact contact-arm
moments and experimental spindle-force calibration remain out of scope.

## Parametrisation

In the vehicle's setup JSON, add for example:

```json
{
  "world": {
    "road": {
      "model": "tandem_cam",
      "x": [-1.0, -0.021, -0.020, 0.020, 0.021, 1.0],
      "z": [0.0, 0.0, 0.020, 0.020, 0.0, 0.0],
      "tandem_cam": {
        "length_ratio": 0.35,
        "height_ratio": 0.1225,
        "order": 2.0,
        "shift_fraction": 0.8,
        "reference_contact_length": 0.146487
      }
    }
  },
  "tyres": {
    "rl": { "tandem_cam": { "reference_contact_length": 0.122487 } },
    "rr": { "tandem_cam": { "reference_contact_length": 0.122487 } }
  }
}
```

Merge these fields into the usual vehicle setup; do not replace the tyre
construction parameters. The X and Z arrays are in metres, with equal lengths
and strictly increasing finite X. The example is a full-width 20 mm high,
40 mm flat-topped cleat with 1 mm ramps.

| Parameter | Unit | Meaning |
| --- | --- | --- |
| `world.road.model` | — | `external_plane` (default), `point`, `tandem_cam`, `point_3d`, or `tandem_cam_3d` |
| `length_ratio` | — | a/R, default 0.35 |
| `height_ratio` | — | b/R, default length_ratio squared |
| `order` | — | p, default 2 (ellipse) |
| `shift_fraction` | — | p_ls, default 0.8 |
| `reference_contact_length` | m | Required positive nominal full footprint chord |

The four cam parameters and reference chord can each be overridden under
`tyres.fl.tandem_cam`, etc. R is the tyre's parametrised unloaded radius.
The ellipse default has tip radius a²/b = R; this and the reference lengths
above are deliberately initial guesses, not a calibrated SWIFT tyre. Fit
these parameters against quasi-static cleat/bump measurements for the tyre.
The reference chord is fixed at initialisation to avoid a load-footprint-road
implicit loop.

## 3D multi-track enveloping

The separate `tandem_cam_3d` selector uses the same longitudinal cam shape
and fixed spacing, with several parallel tandems spanning the reference
contact width. This follows the multi-track extension of the SWIFT concept.
The track array rotates with the wheel's global heading (body yaw plus
steer). Let the unit horizontal heading and lateral axes be **e** and **l**.

For track i at lateral offset y_i [m] and each front/rear cam j:

$$
\mathbf C_{ij}=\mathbf X+y_i\mathbf l\pm\frac{l_s}{2}\mathbf e,
$$

$$
H_{ij}=\max_{|s|\le a}
\left[z(\mathbf C_{ij}+s\mathbf e)+e(s)\right]-b.
$$

The 3D surface uses a rectilinear grid of X and Y coordinates [m], with a
piecewise planar triangulation along each cell's lower-left to upper-right
diagonal. Outward extensions hold the nearest boundary height constant.
Planar coefficients are precomputed; each cam clips its domain to the
intersecting facets and evaluates the analytic segment maximum. Y-strip
clipping avoids scanning the entire bounding rectangle at oblique headings.
Adjacent coplanar X cells are merged into cached runs at initialisation to
avoid repeatedly evaluating flat or graded regions. There are no per-step
allocations or iterative solves.

For N tracks evenly distributed over the reference width W [m], the
effective plane has mean height, longitudinal secant slope and a
least-squares lateral slope (using all cam heights, not just the two
outermost tracks):

$$
w=\frac{1}{2N}\sum_i(H_{if}+H_{ir}),
$$

$$
m_x=\frac{\sum_i(H_{if}-H_{ir})}{Nl_s},
\qquad
m_y=\frac{\sum_i y_i(H_{if}+H_{ir})}{2\sum_i y_i^2}.
$$

The global XY slope is m_x e + m_y l; the normal is the normalised vector
(-slope_X, -slope_Y, 1). On an affine plane the fitted slopes reproduce
the original gradient at any heading. A transversely invariant road at
zero heading reproduces the 2D model. On partial-width kerbs the lateral
slope produces effective camber and lateral normal reaction.

The height gradient is calculated independently of the fitted slopes.
For a facet with global gradient g, if the active maximum is interior,
the cam-centre gradient is g. If it is on a fixed edge of normal N,
differentiate the edge constraint to obtain

$$
\mathbf g_{eff}=\mathbf g-
\frac{\mathbf g\cdot\mathbf e+e'(s)}{\mathbf N\cdot\mathbf e}\mathbf N.
$$

Each cam also contributes a derivative with respect to heading psi:

$$
\frac{\partial H_{ij}}{\partial\psi}
=\mathbf g_{eff}\cdot\left[
(\pm l_s/2+s)\mathbf l-y_i\mathbf e
\right].
$$

The mean of these derivatives gives the actual road rise rate

$$
\dot w=w_X\dot X+w_Y\dot Y+w_\psi\dot\psi.
$$

The vehicle uses yaw rate for heading rate, with steer held constant during
the step. A time derivative of the external steering input is not supplied.

### 3D setup

Use `world.road.model = "tandem_cam_3d"` (or `"point_3d"` for a
no-enveloping comparison). The height vector is row-major, with X varying
fastest: Z[j * nx + i] = z(X[i],Y[j]). Merge the following example into
the setup; this is a 20 mm cleat beginning at Y=0.925 m, affecting the
left-hand tyres only.

```json
{
  "world": {
    "road": {
      "model": "tandem_cam_3d",
      "x": [-1, -0.021, -0.020, 0.020, 0.021, 1],
      "y": [-2, 0.924, 0.926, 2],
      "z": [
        0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0,
        0, 0, 0.020, 0.020, 0, 0,
        0, 0, 0.020, 0.020, 0, 0
      ],
      "tandem_cam": {
        "reference_contact_length": 0.146487,
        "reference_contact_width": 0.24,
        "tracks": 2
      }
    }
  },
  "tyres": {
    "rl": {
      "tandem_cam": {
        "reference_contact_length": 0.122487,
        "reference_contact_width": 0.32
      }
    },
    "rr": {
      "tandem_cam": {
        "reference_contact_length": 0.122487,
        "reference_contact_width": 0.32
      }
    }
  }
}
```

The shared shape parameters have the same defaults and corner overrides as
2D. `reference_contact_width` [m] is required and fixed; `tracks` [-]
defaults to 2 (four cams per tyre: one front/rear pair on each lateral
edge), configurable from 2 to 128. Additional tracks are optional lateral
resolution, not additional longitudinal cams. The reference lengths and widths
above are illustrative. There is no load-dependent spacing or width.

## Scope and validation

- The default external plane path is unchanged and still supports the
  existing track-server ground fields.
- The 2D model is transverse-invariant; the 3D model handles partial-width
  and oblique obstacles with a fitted effective road plane. It does not solve
  simultaneous multi-point footprint pressures or represent overhangs.
- The envelope is continuous but not necessarily differentiable at a change
  of controlling road feature. AD agrees locally away from these switches.
  The road itself uses ramps instead of discontinuous vertical steps.
- Per-wheel reaction projection replaces the mean-plane gravity approximation
  for internal roads. The effective vertical height and secant slope are
  independently filtered, so absolute obstacle force/energy predictions
  still require validation.
- No dynamic ring modes, load-dependent cam spacing/width, spindle force
  calibration, or effective curvature corrections have been added. Partial
  kerb response depends on grid and track resolution; the reference width
  and cam shape require measured calibration.

Run `cargo test --release --test tandem_cam -- --nocapture` for flat/grade,
obstacle symmetry, notch bridging, independent dense-reference, AD and
full-vehicle tests. Run
`cargo run --release --example tandem_cam > tandem_cam.csv` for the point,
front/rear cam and effective height curves, effective slope angle [rad],
and the height gradient. Run
`cargo test --release --test tandem_cam_3d -- --nocapture` for affine
planes, 2D equivalence, oblique dense-reference and AD comparisons, and a
dynamic partial-width kerb.

## Selecting the number of tracks

The production default is two tracks (four cam evaluations per wheel).
Set `world.road.tandem_cam.tracks` at initialisation to an integer from
2 to 128 (two longitudinal cams times N lateral tracks). Individual
wheels can override it with `tyres.fl.tandem_cam.tracks`, etc. Omitting
these settings uses the common two-track default. Track geometry is
allocated once; the count is not a dynamic state or runtime input.
On a laterally invariant road at zero heading, all tracks sample the same
longitudinal profile, so extra tracks cannot change the effective plane.
On a narrow feature wholly inside the reference width, two edge tracks may
miss the obstacle. Adding a centre track helps for a centred feature but
can still miss an off-centre feature. Each extra track adds two analytic
envelope evaluations.

The equal-weight track mean and least-squares lateral plane are a
discrete approximation, not a measured pressure distribution. More
tracks converge toward the densely sampled *geometric* model; this
does not establish better agreement with tyre measurements. For narrow
features, the sampled height may vary non-monotonically as tracks are
added. Four cams remain the default for speed; denser arrays are an
explicit setup option for road-resolution sensitivity studies.

Two reproducible examples are provided:

```sh
cargo run --release --example tandem_cam_track_sweep > tracks.csv
cargo run --release --example tandem_cam_kerb -- run_2 100 0.000125 2
cargo run --release --example tandem_cam_kerb -- run_5 100 0.000125 5 tandem_cam_3d
python examples/plot_tandem_cam_kerb.py plots \
    --case "Point contact" run_2/point_3d.csv \
    --case "4 cams" run_2/tandem_cam_3d.csv \
    --case "10 cams" run_5/tandem_cam_3d.csv
```

The track sweep uses a 20 mm half-sine bump, a 240 mm reference width,
full/half-width, centred and off-centre narrow strips, and an oblique
kerb. It compares effective elevation and slope against 128 tracks
(256 cams) across five wheel lateral offsets. The dynamic example uses
the full Forma model, default vehicle construction, identical driver
and road settings, four separated obstacles over 225 m at approximately
100 km/h, and a fixed RK4 integration step. Units are in CSV column names.
The plotter overlays all four wheels' body-yaw-frame Fx/Fy, world-vertical
Fz and global hub travel; its event metrics also report local normal Fz.

In a 5 mm road grid sweep, the effective-height RMS errors [mm] relative
to the 128-track geometry were:

| Cams | Full-width | Half-width | Centred strip | Off-centre strip | Oblique |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.00 | 1.70 | 1.60 | 2.23 | 2.41 |
| 6 | 0.00 | 0.57 | 1.61 | 1.74 | 1.24 |
| 10 | 0.00 | 0.33 | 1.05 | 1.11 | 0.67 |
| 18 | 0.00 | 0.18 | 0.52 | 0.46 | 0.31 |
| 34 | 0.00 | 0.09 | 0.12 | 0.17 | 0.13 |

For the 25 mm-high, 0.45 m-long partial-width kerb in the full-vehicle
example (100 km/h, RK4 step 125 us), the maximum of the four wheel normal
loads and the largest per-wheel peak-to-peak hub travel were:

| Cams per tyre | Peak normal Fz [kN] | Hub travel [mm] | Peak lateral force excursion [kN] |
| --- | ---: | ---: | ---: |
| Point contact | 9.68 | 21.44 | 0.104 |
| 4 | 6.07 | 10.99 | 0.452 |
| 6 | 7.06 | 14.85 | 0.518 |
| 10 | 6.67 | 13.26 | 0.663 |
| 18 | 6.38 | 12.35 | 0.872 |
| 34 | 6.39 | 12.36 | 1.029 |

The force excursion is relative to the preceding flat-road mean, in
the body yaw frame. All five tandem configurations completed the 225 m
course with finite states. Normal-load peaks on the full-width bumps
changed by less than 0.04 kN across tandem configurations. Tangential
force peaks after unload/recontact are sensitive to small numerical
perturbations (especially the short ripple train), and need a separate
tyre-state convergence investigation.

This numerical comparison covers a small family of deliberately chosen
obstacles, not observed road frequency or experimental tyre accuracy.

## Reference

A. J. C. Schmeitz, *A Semi-Empirical Three-Dimensional Model of the
Pneumatic Tyre Rolling over Arbitrarily Uneven Road Surfaces*,
Eindhoven University of Technology, 2004. See the tandem-cam effective
road method in the [TU Eindhoven thesis](https://repository.tudelft.nl/record/uuid:d369bfac-4d8a-465c-a194-864bbe87d8e8).

For the multi-track extension, see Schmeitz, [MF-Tyre/MF-Swift, 2013, slides 25–26](https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf).
