"""Plot the load-controlled shell footprint and pressure against the legacy contact."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd


def outline(rows):
    ribs = rows.groupby("rib", sort=False).agg(
        y=("y_m", "first"), width=("dy_m", "first"), a=("x_m", "max")
    )
    a = np.repeat(ribs.a.to_numpy(), 2) * 1000
    lo = ribs.y - 0.5 * ribs.width
    hi = ribs.y + 0.5 * ribs.width
    y = np.column_stack((lo, hi)).ravel() * 1000
    return np.r_[a, -a[::-1], a[0]], np.r_[y, y[::-1], y[0]]


def colour_pressure(ax, rows, norm):
    rectangles, pressures = [], []
    for _, rib in rows.groupby("rib", sort=False):
        x = rib.x_m.to_numpy() * 1000
        p = rib.pressure_pa.to_numpy() / 1000
        y = rib.y_m.iloc[0] * 1000
        dy = rib.dy_m.iloc[0] * 500
        rectangles.extend(
            [(lo, y - dy), (hi, y - dy), (hi, y + dy), (lo, y + dy)]
            for lo, hi in zip(x[:-1], x[1:], strict=True)
        )
        pressures.extend(0.5 * (p[:-1] + p[1:]))
    collection = PolyCollection(rectangles, array=np.array(pressures), norm=norm,
                                cmap="viridis", edgecolors="none")
    ax.add_collection(collection)
    return collection


def footprint(rows, load, norm, out):
    fig, panels = plt.subplots(2, 2, figsize=(8.6, 8.1), sharex=True, sharey=True,
                               layout="constrained")
    fig.suptitle(f"Footprint and road pressure at {load / 1000:g} kN "
                 f"· {rows.psi.iloc[0]:g} psi · {rows.speed_kph.iloc[0]:g} km/h")
    x_limit = 1.13 * rows.x_m.abs().max() * 1000
    y_limit = 1.06 * (rows.y_m.abs() + 0.5 * rows.dy_m).max() * 1000
    for axle, line in zip(("front", "rear"), panels, strict=True):
        for camber, ax in zip((0, 3), line, strict=True):
            cases = rows[rows.axle.eq(axle) & rows.camber_deg.eq(camber)]
            shell = cases[cases.model.eq("shell")]
            legacy = cases[cases.model.eq("legacy")]
            collection = colour_pressure(ax, shell, norm)
            ax.plot(*outline(shell), color="#18262f", lw=0.8)
            ax.plot(*outline(legacy), color="#cd5a2c", lw=1.35, ls="--")
            ax.axvline(0, color="0.5", lw=0.5, zorder=0)
            ax.axhline(0, color="0.5", lw=0.5, zorder=0)
            ax.set(title=f"{axle.title()} · {camber}° camber",
                   xlim=(-x_limit, x_limit), ylim=(-y_limit, y_limit), aspect="equal")
            ax.text(0.02, 0.97, f"Mean {load / shell.area_m2.iloc[0] / 1000:.0f} kPa",
                    transform=ax.transAxes, va="top", fontsize=9)
    panels[0, 0].legend(handles=[Line2D([0], [0], color="#cd5a2c", lw=1.35,
                                       ls="--", label="Legacy outline")], loc="lower right",
                        framealpha=0.92, fontsize=8)
    fig.supxlabel("Longitudinal position [mm]")
    fig.supylabel("Lateral position across the tread [mm]")
    fig.colorbar(collection, ax=panels, label="Local normal pressure [kPa]", shrink=0.85)
    fig.savefig(out / f"coupled_shell_footprint_{load / 1000:g}kN.png", dpi=190)
    plt.close(fig)


def sections(data, out):
    fig, panels = plt.subplots(2, 2, figsize=(10, 5.8), sharex=True, sharey=True,
                               layout="constrained")
    fig.suptitle(f"Mid-chord pressure across the tread · {data.psi.iloc[0]:g} psi")
    for axle, line in zip(("front", "rear"), panels, strict=True):
        for camber, ax in zip((0, 3), line, strict=True):
            cases = data[data.axle.eq(axle) & data.camber_deg.eq(camber) & data.x_m.eq(0)]
            groups = cases.groupby("load_n")
            colours = plt.get_cmap("Dark2")(np.linspace(0, 0.7, groups.ngroups))
            for (load, loaded), colour in zip(groups, colours, strict=True):
                for model, linestyle in [("shell", "-"), ("legacy", "--")]:
                    row = loaded[loaded.model.eq(model)].sort_values("y_m")
                    lo = (row.y_m - 0.5 * row.dy_m).to_numpy() * 1000
                    hi = (row.y_m + 0.5 * row.dy_m).to_numpy() * 1000
                    y = np.column_stack((lo, hi)).ravel()
                    p = np.repeat(row.pressure_pa.to_numpy() / 1000, 2)
                    ax.plot(y, p, c=colour, lw=1.6, ls=linestyle,
                            label=f"{load/1000:g} kN · {model}")
            ax.set_title(f"{axle.title()} · {camber}° camber")
            ax.grid(alpha=0.21)
    panels[0, 0].legend(fontsize=8, ncol=2)
    fig.supxlabel("Lateral position across the tread [mm]")
    fig.supylabel("Mid-chord road pressure [kPa]")
    fig.savefig(out / "coupled_shell_pressure_sections.png", dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = pd.read_csv(args.csv)
    args.output.mkdir(parents=True, exist_ok=True)
    limit = np.ceil(data[data.model.eq("shell")].pressure_pa.max() / 50_000) * 50
    norm = Normalize(0, limit)
    for load, rows in data.groupby("load_n"):
        footprint(rows, load, norm, args.output)
    sections(data, args.output)


if __name__ == "__main__":
    main()
