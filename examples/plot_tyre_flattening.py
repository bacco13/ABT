"""Generate the normal-load-only Fourier belt flattening studies.

Run from the repository with Python 3, numpy, pandas and matplotlib:
    python examples/plot_tyre_flattening.py
    python examples/plot_tyre_flattening.py --loads-kn 2 5 8 --cambers-deg 0 3
    python examples/plot_tyre_flattening.py --csv results/flattening.csv

The Rust example solves the normal contact field; this script only plots its
exported samples. Coordinates/displacements in the CSV are in metres and
displacement gradients are dimensionless. No smoothing or fitting is applied.
"""
import argparse
import io
import math
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

DEFAULT_CASE = "candidate_smooth100_shoulder"
AXLE_NAMES = {"fl": "Front", "rl": "Rear"}
DISPLACEMENT = [
    ("dx_flat_m", r"$\Delta x$ [mm]", 1000),
    ("dy_flat_m", r"$\Delta y$ [mm]", 1000),
]
GRADIENTS = [
    ("dDx_dx", r"$\partial\Delta x/\partial x$ [%]", 100),
    ("dDy_dy", r"$\partial\Delta y/\partial y$ [%]", 100),
    ("dDy_dx", r"$\partial\Delta y/\partial x$ [%]", 100),
]
RIB_KEY = ["corner", "fz_N", "gamma_deg", "rib"]


def positive_loads_newtons(loads_kn):
    """Convert the requested loads [kN] to the Rust CLI's integer loads [N]."""
    loads_n = sorted({round(value * 1000) for value in loads_kn})
    if not loads_n or loads_n[0] <= 0:
        raise ValueError("Loads must be positive.")
    return loads_n


def load_groups(loads_n):
    """Sweep equally spaced loads in one Rust call, otherwise use individual loads."""
    if len(loads_n) == 1:
        return [(loads_n[0], loads_n[0], 1)]
    steps = np.diff(loads_n)
    if np.all(steps == steps[0]):
        return [(loads_n[0], loads_n[-1], int(steps[0]))]
    return [(load, load, 1) for load in loads_n]


def solve(args):
    """Run the existing Rust flattening export (full spin slip, no shear preload)."""
    repo = Path(__file__).resolve().parents[1]
    if args.exe:
        executable = str(args.exe.resolve())
    else:
        # Use cargo run rather than assuming the location of CARGO_TARGET_DIR.
        executable = None
    frames = []
    for gamma in args.cambers_deg:
        for low, high, step in load_groups(positive_loads_newtons(args.loads_kn)):
            command = ([executable] if executable else
                       ["cargo", "run", "--release", "--example", "tyre_smoothness_study", "--"])
            # Existing CLI: case pressure [psi], load step [N], unused FD step
            # [deg], speed [km/h], camber [deg], load bounds [N], corner, mode.
            command += [args.case, str(args.pressure_psi), str(step), "0.001",
                        str(args.speed_kph), str(gamma), str(low), str(high),
                        args.corner, "flattening"]
            frame = pd.read_csv(io.StringIO(subprocess.check_output(
                command, cwd=repo, text=True)))
            frame["speed_kph"] = args.speed_kph
            frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def validate(data):
    """Check that a single study is loaded and every rib has a true midpoint."""
    fields = ["case", "corner", "pressure_psi", "fz_N", "gamma_deg", "rib",
              "x_m", "y_m", "dx_flat_m", "dy_flat_m", "dDx_dx", "dDy_dy", "dDy_dx"]
    missing = set(fields) - set(data.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")
    if data.empty or not np.isfinite(data[fields[2:]].to_numpy()).all():
        raise ValueError("Empty study or non-finite samples.")
    for key in ("case", "pressure_psi", "speed_kph"):
        if key in data and data[key].nunique() != 1:
            raise ValueError(f"Use one {key} per figure.")
    if data.duplicated(RIB_KEY + ["x_m"]).any():
        raise ValueError("Repeated samples: check the supplied CSV files.")
    if not set(data.corner).issubset(AXLE_NAMES):
        raise ValueError("Expected front-left (fl) and/or rear-left (rl).")
    middle = data.loc[np.isclose(data.x_m, 0, rtol=0, atol=1e-12)].copy()
    if (middle.duplicated(RIB_KEY).any()
            or len(middle) != data[RIB_KEY].drop_duplicates().shape[0]):
        raise ValueError("Expected exactly one x=0 sample per active rib.")
    return middle


def study_label(data):
    pressure = data.pressure_psi.iloc[0]
    speed = f" • {data.speed_kph.iloc[0]:g} km/h" if "speed_kph" in data else ""
    return f"{pressure:g} psi{speed} • Normal-load Fourier field only"


def save(fig, path):
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)
    print(path)


def plot_midspan(data, middle, metrics, filename, heading):
    """Plot values at x=0, sorted by the physical lateral rib coordinate y [mm]."""
    corners = [corner for corner in AXLE_NAMES if corner in middle.corner.values]
    cambers = sorted(middle.gamma_deg.unique())
    loads = sorted(middle.fz_N.unique())
    colors = dict(zip(loads, plt.cm.viridis(np.linspace(0.12, 0.84, len(loads)))))
    fig, axes = plt.subplots(
        len(corners) * len(metrics), len(cambers), squeeze=False,
        figsize=(5.0 * len(cambers), 3.0 * len(corners) * len(metrics) + 0.9),
        layout="constrained")
    for i, corner in enumerate(corners):
        axle = middle[middle.corner == corner]
        xmax = max(axle.y_m.abs()) * 1000 * 1.07
        for j, (key, label, scale) in enumerate(metrics):
            limit = max(axle[key].abs().max() * scale * 1.08, 1e-9)
            for k, camber in enumerate(cambers):
                ax = axes[i * len(metrics) + j, k]
                section = axle[axle.gamma_deg == camber]
                for load, ribs in section.groupby("fz_N", sort=True):
                    ribs = ribs.sort_values("y_m")
                    ax.plot(ribs.y_m * 1000, ribs[key] * scale,
                            color=colors[load], marker="o", markersize=3,
                            linewidth=1.8, label=f"{load/1000:g} kN")
                ax.axhline(0, color="0.6", lw=0.8, zorder=0)
                ax.axvline(0, color="0.6", lw=0.8, ls=":", zorder=0)
                ax.set(xlabel="Lateral position y [mm]", ylabel=label,
                       xlim=(-xmax, xmax), ylim=(-limit, limit),
                       title=f"{AXLE_NAMES[corner]}  |  γ = {camber:g}°")
                ax.grid(alpha=0.2)
                if j == 0:
                    ax.legend(title="Fz", frameon=False, loc="best")
    fig.suptitle(f"{heading} — x = 0\n{study_label(data)}",
                 fontsize=16, weight="semibold")
    save(fig, filename)


def plot_ribs(data, corner, metrics, filename, heading):
    """Plot each longitudinal rib with colour representing its lateral position."""
    axle = data[data.corner == corner]
    loads = sorted(axle.fz_N.unique())
    cambers = sorted(axle.gamma_deg.unique())
    n = len(metrics)
    fig, axes = plt.subplots(len(loads), len(cambers) * n, squeeze=False,
                            figsize=(4.1 * len(cambers) * n, 3.0 * len(loads) + 0.9),
                            layout="constrained", sharex=True)
    xmax = axle.x_m.abs().max() * 1000 * 1.04
    ymax = axle.y_m.abs().max() * 1000
    norm = Normalize(-ymax, ymax)
    cmap = plt.cm.turbo
    for i, load in enumerate(loads):
        for j, camber in enumerate(cambers):
            section = axle[(axle.fz_N == load) & (axle.gamma_deg == camber)]
            for k, (key, label, scale) in enumerate(metrics):
                ax = axes[i, j*n+k]
                for _, rib in section.groupby("rib"):
                    rib = rib.sort_values("x_m")
                    ax.plot(rib.x_m * 1000, rib[key] * scale,
                            color=cmap(norm(rib.y_m.iloc[0] * 1000)), lw=1.4)
                limit = max(axle[key].abs().max() * scale * 1.05, 1e-9)
                ax.set(xlim=(-xmax, xmax), ylim=(-limit, limit))
                ax.axhline(0, color="0.6", lw=0.7)
                ax.grid(alpha=0.17)
                if i == 0:
                    ax.set_title(f"γ = {camber:g}° | {label}")
                if i == len(loads)-1:
                    ax.set_xlabel("Longitudinal position x [mm]")
                if j == 0 and k == 0:
                    ax.set_ylabel(f"Fz = {load/1000:g} kN")
    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap),
                            ax=axes, shrink=0.85, pad=0.007)
    colorbar.set_label("Lateral rib position y [mm]")
    fig.suptitle(f"{AXLE_NAMES[corner]} — {heading}\n{study_label(data)}",
                 fontsize=16, weight="semibold")
    save(fig, filename)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, nargs="+", help="Plot existing Rust CSVs without rerunning.")
    parser.add_argument("--exe", type=Path, help="Optional prebuilt tyre_smoothness_study executable.")
    parser.add_argument("--case", default=DEFAULT_CASE, help="Rust study configuration.")
    parser.add_argument("--pressure-psi", type=float, default=25.0)
    parser.add_argument("--speed-kph", type=float, default=100.0)
    parser.add_argument("--loads-kn", type=float, nargs="+", default=[2, 5, 8])
    parser.add_argument("--cambers-deg", type=float, nargs="+", default=[0, 3])
    parser.add_argument("--corner", choices=["all", "fl", "rl"], default="all")
    parser.add_argument("--midspan-only", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path("results/tyre_flattening"))
    args = parser.parse_args()
    if args.csv:
        data = pd.concat([pd.read_csv(path) for path in args.csv], ignore_index=True)
        if args.corner != "all":
            data = data[data.corner == args.corner]
    else:
        if not (math.isfinite(args.pressure_psi) and args.pressure_psi > 0
                and math.isfinite(args.speed_kph) and args.speed_kph > 0):
            parser.error("Pressure and speed must be positive and finite.")
        data = solve(args)
    middle = validate(data)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    # The symmetry check is a diagnostic, not an assumed deformation.
    print(f"Maximum |Δx| at x=0: {middle.dx_flat_m.abs().max()*1000:.6g} mm")
    data.to_csv(out / "Pneumos_Flattening_Data.csv", index=False)
    middle.to_csv(out / "Pneumos_Midspan_Flattening_Data.csv", index=False)
    plot_midspan(data, middle, [DISPLACEMENT[1]],
                 out / "Pneumos_Midspan_Flattening.png", "Lateral flattening displacement")
    plot_midspan(data, middle, GRADIENTS[:2],
                 out / "Pneumos_Midspan_Strains.png", "Normal flattening strains")
    if not args.midspan_only:
        for corner in AXLE_NAMES:
            if corner not in data.corner.values:
                continue
            suffix = AXLE_NAMES[corner]
            plot_ribs(data, corner, DISPLACEMENT,
                      out / f"Pneumos_Pure_Flattening_{suffix}.png", "Pure flattening displacement")
            plot_ribs(data, corner, GRADIENTS,
                      out / f"Pneumos_Pure_Flattening_Strains_{suffix}.png", "Flattening displacement gradients")


if __name__ == "__main__":
    main()
