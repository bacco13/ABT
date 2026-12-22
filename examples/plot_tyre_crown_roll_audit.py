"""Plot road-frame tyre sections and the response to constraining crown roll."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


COLOUR = {"front": "#176f9b", "rear": "#ad553b"}
INFLATED = "#84909c"
LOCKED = "#845399"
ROAD = "#25323b"


def select(rows, load, camber, kind):
    take = rows.fz_n.eq(load) & rows.camber_deg.eq(camber) & rows.kind.eq(kind)
    return rows[take]


def draw_section(ax, section, colour, style, opacity=1):
    ax.plot(1000 * section.y_m, 1000 * section.z_m,
            ls=style, c=colour, lw=1.35, alpha=opacity)
    belt = section[section.belt.eq(1)]
    ax.plot(1000 * belt.outer_y_m, 1000 * belt.outer_z_m,
            ls=style, c=colour, lw=2, alpha=opacity)


def draw_axle(axle, results, shapes, output):
    figure, axes = plt.subplots(2, 2, figsize=(11.7, 6.7), sharex=True, sharey=True,
                                layout="constrained")
    figure.suptitle(f"{axle.title()} tyre cross sections through the contact centre",
                    fontsize=16)
    for row, load in enumerate((6000, 8000)):
        for column, camber in enumerate((0, 3)):
            ax = axes[row, column]
            free = select(results, load, camber, "free").iloc[0]
            ax.set_title(f"{load / 1000:g} kN · {camber}° camber · hub {free.h_m * 1000:.2f} mm",
                         fontsize=10.5)
            ax.axhspan(-40, 0, color="#f0f2f4", zorder=0)
            ax.axhline(0, c=ROAD, lw=0.8)
            ax.axvline(0, c=INFLATED, lw=0.7, alpha=0.7)
            draw_section(ax, select(shapes, load, camber, "inflated"), INFLATED, "--")
            draw_section(ax, select(shapes, load, camber, "free"), COLOUR[axle], "-")
            if camber:
                draw_section(ax, select(shapes, load, camber, "locked"), LOCKED, ":", 0.95)
            ax.set(xlim=(-229, 229), ylim=(-36, 133), aspect="equal")
            ax.set_xticks([-200, -100, 0, 100, 200])
            ax.set_yticks([0, 50, 100])
            ax.grid(alpha=0.16)
    figure.supxlabel("Road-frame lateral position relative to hub [mm]")
    figure.supylabel("Height above road [mm]")
    handles = [
        Line2D([0], [0], color=COLOUR[axle], lw=2, label="Loaded shell"),
        Line2D([0], [0], color=LOCKED, ls=":", lw=2, label="Crown roll constrained"),
        Line2D([0], [0], color=INFLATED, ls="--", lw=2, label="Inflated shape at loaded hub"),
    ]
    axes[0, 0].legend(handles=handles, loc="upper center", fontsize=8)
    figure.savefig(output / f"{axle}_loaded_cross_sections.png", dpi=190)
    plt.close(figure)


def draw_roll(results, shapes, output):
    figure, axes = plt.subplots(2, 2, figsize=(11.7, 6.5), sharex=True, sharey=True,
                                layout="constrained")
    figure.suptitle("Crown deformation released by allowing roll at 3° camber", fontsize=15)
    for row, axle in enumerate(("front", "rear")):
        axle_shapes = shapes[shapes.axle.eq(axle)]
        axle_results = results[results.axle.eq(axle)]
        for column, load in enumerate((6000, 8000)):
            ax = axes[row, column]
            free = select(axle_results, load, 3, "free").iloc[0]
            locked = select(axle_results, load, 3, "locked").iloc[0]
            inflated = select(axle_shapes, load, 3, "inflated").query("belt == 1")
            crown_free = select(axle_shapes, load, 3, "free").query("belt == 1")
            crown_locked = select(axle_shapes, load, 3, "locked").query("belt == 1")
            assert np.array_equal(crown_free.node, crown_locked.node)
            delta_hub = 1000 * (free.h_m - locked.h_m)
            z = 1000 * (crown_free.z_m.to_numpy() - crown_locked.z_m.to_numpy()) - delta_hub
            angle = np.deg2rad(3)
            y = 1000 * (np.cos(angle) * inflated.y_m + np.sin(angle) * (inflated.z_m - free.h_m))
            ax.plot(y, z, color=COLOUR[axle], lw=2, marker="o", ms=2.6)
            ax.axhline(0, color=ROAD, lw=0.7)
            ax.axvline(0, color=INFLATED, lw=0.65)
            ax.set_title(f"{axle.title()} · {load / 1000:g} kN · hub change {delta_hub:+.2f} mm")
            ax.grid(alpha=0.2)
    figure.supxlabel("Axial position on the inflated crown [mm]")
    figure.supylabel("Free minus constrained crown height relative to hub [mm]")
    figure.savefig(output / "crown_roll_displacement.png", dpi=190)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    tables = pd.concat([pd.read_csv(path.with_suffix(".csv")) for path in args.inputs])
    profiles = pd.concat([pd.read_csv(path.with_suffix(".profiles.csv")) for path in args.inputs])
    tables.to_csv(args.output / "crown_roll_audit.csv", index=False)
    profiles.to_csv(args.output / "crown_roll_profiles.csv", index=False)
    results = tables[tables.mesh.eq("fine")]
    shapes = profiles[profiles.mesh.eq("fine")]
    for axle in ("front", "rear"):
        draw_axle(axle, results[results.axle.eq(axle)], shapes[shapes.axle.eq(axle)], args.output)
    draw_roll(results, shapes, args.output)


if __name__ == "__main__":
    main()
