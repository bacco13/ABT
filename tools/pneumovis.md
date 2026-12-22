# PneumoVis

PneumoVis is an interactive test bench for the Rust Pneumos brush tyres. A
local Python server runs the release tyre executable when you change
conditions. Plotly handles pan, zoom, hover and chart export in the
browser.

## Run the test bench

From the repository root, with the normal Rust dependencies available:

```sh
python3 -m pip install plotly
python3 tools/pneumovis.py --setup setup_01.json
```

Open `http://127.0.0.1:8765`. On installations with a local
Plotly.js bundle, pass `--plotly-js /path/to/plotly.min.js`. On Debian,
PneumoVis can use the bundle provided by `python3-plotly`. The page loads its
scripts from the local server. The Cargo executable is built once at
startup. Use `--offline` for cached Cargo dependencies and `--port` to use
a different local port.

The default model is Forma. Use `--model pneumos`, `--model arcus` or
`--model corona` to test another brush variant. Forma and Pneumos default
to `setup_01.json`. Arcus and Corona default to the same
[prescribed-crown example](../examples/crown_tyre_setup.json). Pass
`--setup` to use your own compatible JSON. The dashboard applies one
selected brush model on both axles for a like-for-like comparison.
The setup may be edited between runs. The server uses the requested
pressure and global modifiers for both axles without writing to the setup.
The first sweep starts automatically. Use **Run tyre sweep** to apply
new conditions and **Export CSV** to save the visible run's data.

## Views and conditions

| View | Data shown |
| --- | --- |
| Force curves | Pure lateral with `Fx = 0` and pure longitudinal with imposed wheel-speed slip. Both use the selected load, pressure, speed and camber. |
| Stiffness | Cfy and Hfy versus load at the selected pressure and speed. Both are centred ±0.5° secants with `Fx = 0`. Cfy uses zero camber and Hfy uses zero steering slip. |
| Tyre shape | Inflated meridians and mould geometry where provided by the construction. The loaded-radius chart evaluates the selected vertical law. |
| Contact patch | Front and rear footprint outlines and mid-chord pressure by lateral row at the selected load, camber and footprint slip angle. Crown-only variants show the resolved row envelope. |

Each pass starts at 80 °C tread temperature with the local heating and
friction laws selected in the setup. The equilibrium rig prescribes
normal load for the force and stiffness plots. The loaded-radius view
sweeps road-to-centre height separately, which makes the vertical
modifier visible even when swept forces are compared at fixed
normal load. The rig inverts the configured vertical law at fixed load
to obtain the road-to-centre height for the force and footprint cases.
The workload is the actual Rust model. Missing equilibrium
samples appear as gaps.

## Read the exported CSV

The `axle` and `series` columns identify each curve. Blank force or stiffness
samples mark an unresolved equilibrium point. The remaining columns use
the units below, independently of the chart's display units.

| Series | x | y | a | b |
| --- | --- | --- | --- | --- |
| `fy` | Slip angle [deg] | Lateral force [N] | Longitudinal force [N] | Aligning moment [N·m] |
| `fx` | Wheel-speed slip [%] | Longitudinal force [N] | Lateral force [N] | Aligning moment [N·m] |
| `cfy`, `hfy` | Normal load [N] | Stiffness [N/deg] | — | — |
| `section`, `mould` | Lateral position [m] | Radius [m] | — | — |
| `vertical` | Road-to-centre height [m] | Normal load [N] | — | — |
| `outline` | Lateral position [m] | Full chord length [m] | — | — |
| `pressure` | Lateral row centre [m] | Mid-chord pressure [Pa] | Row mean pressure [Pa] | Row width [m] |
| `patch` | Area [m²] | Width [m] | Length [m] | Aligning moment [N·m] |

## Export a snapshot

```sh
python3 tools/pneumovis.py --setup setup_01.json --export results/pneumovis.html
```

The snapshot embeds the computed curves and the local Plotly bundle.
Tabs, hover, zoom and CSV export work offline. Use the local server for
new calculations. A saved snapshot renders the conditions at export.
