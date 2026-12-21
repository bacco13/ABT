# Normal-load shell flattening (experimental)

The Forma contact model can reconstruct longitudinal and lateral transport
corrections from the existing projected normal-load shell compliance. Both
components are independent switches, disabled by default:

```json
{
  "shell_flattening_x": 1,
  "shell_flattening_y": 1,
  "shell_flattening_modes": 32
}
```

Set these keys per corner under `tyres.fl`, etc. The option requires projected
shell pressure. Mode count is clipped to 1–32; the zeroth mode is included.
The rolling radius stays the unloaded centreline radius. Spin-slip factors
`eps_gamma_x`, `eps_gamma_y` remain separately configurable.

## Equations

At parametrisation, the three-channel modal compliance (radial, axial,
circumferential) already calculated for projected pressure is condensed
into eight equal-width material bands, using area-overlap weights W:

```math
C_n^{band} = W C_n^{strip} W^T \quad [m/N]
```

The pre-shear-roll nominal rib forces are projected onto cosine radial and
axial modes and negative-sine circumferential modes. Twelve pressure cells per
rib reproduce the load distribution with an exact normal-force normalization.
The linear reference-inflation tangent produces modal displacements [m].
The field is evaluated at the final brush rib centres; Tiber's shear-induced
roll still changes the footprint and brush pressure, but it does not drive
this separate normal-load reconstruction.

With \(\phi=x/R_0\), unloaded local crown radius \(R_y\), radial displacement
\(w\), axial displacement \(v\), and circumferential displacement \(u\):

```math
D_x=(R_y+w)\sin\phi+u\cos\phi-R_0\phi \quad [m]
```

```math
D_y=\cos\gamma\,v+\sin\gamma(w\cos\phi-u\sin\phi) \quad [m]
```

The longitudinal correction includes transport differences caused by the crown,
not just the change in circumferential displacement. The unloaded lateral
camber geometry is excluded insofar as Tiber already accounts for spin slip.
The brush adds the signed difference between downstream and upstream correction
to the existing relative material motion in each panel:

```math
\Delta\mathbf{D}=\mathbf{D}_{out}-\mathbf{D}_{in}\quad [m],
\quad
\Delta\mathbf{v}=\Delta\mathbf{D}/\Delta t\quad [m/s]
```

The corresponding additional wheel torque is included by power equivalence:

```math
M_{flat}=-\sum_i\mathbf{F}_i\cdot\Delta\mathbf{D}_i/
(\omega\Delta t_i)\quad [N\,m].
```

The equivalent torque is accumulated in the existing spin-torque channel.
There is no additional brush traversal. Optional diagnostic sampling exports
the panel-integrated pressure and longitudinal/lateral tractions from exactly
the same passage. When the feature is disabled, normal geometry and brush
transport remain unchanged.

## Reproduce the study

```bash
cargo test --release --test tyre_shell_flattening
cargo run --release --example tyre_shell_flattening > panels.csv
cargo run --release --example tyre_shell_flattening -- --no-roll > panels_no_roll.csv
python examples/plot_tyre_shell_flattening.py panels.csv plots
```

Front and rear Forma, 2/5/8 kN, 0/3 degrees, 100 km/h, 25 psi, zero slip
angle. Solve wheel speed and carcass equilibrium to make brush Fx close to
zero; this is a force-neutral driven-wheel operating point, not a zero-torque
coast test. The original setup's spin-slip factors are retained in spin-only
and combined comparisons. The study also isolates each flattening component
and disables spin by setting both epsilon factors to 1.

The combined and spin-only models converge at all 12 conditions. Three
lateral-only cambered cases do not converge in the steady-state solver
(front 5 kN, rear 5/8 kN); they are explicitly omitted, not replaced with
fabricated values. The same three cases are problematic even with shear roll
disabled. The code is experimental and remains opt-in pending further
equilibrium, convergence, performance and vehicle-level validation.

Important limitations: the reconstruction is linear about the reference
inflated shell with condensed bands and approximate azimuth mapping
\(\phi=x/R_0\). It is not the full nonlinear deformed-contact solution from
the standalone audit. Current normal-pressure projection and footprint
geometry are unchanged. The sign of the observed camber-thrust reduction
is promising, but its magnitude and interaction with empirical spin-slip
factors still require physical calibration.

Diagnostic note: sampled stresses are raw panel-integrated tractions, whereas
the bus brush target can subsequently be corrected by Limen's energy guard.
At 2 kN/3 degrees in the isolated lateral-only case, the panel-integrated Fy
and final bus target differ by less than 0.3 N on both axles. For the spin-only,
two-component flattening-only and combined comparisons, the panel integrals
agree with the reported bus targets to floating-point precision. The study
archive includes both quantities.
