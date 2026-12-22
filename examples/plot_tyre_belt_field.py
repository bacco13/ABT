"""Plot the tyre_belt_field CSV in the footprint's X–Y plane."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


def draw_outline(ax, x, y, **style):
    for i, j in ((slice(None), 0), (slice(None), -1)):
        ax.plot(x[i, j], y[i, j], **style)
    for i in (0, -1):
        ax.plot(x[i], y[i], **style)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cases = {}
    with args.csv.open(newline="") as stream:
        for row in csv.DictReader(stream):
            cases.setdefault(row["case"], []).append(row)

    fields = ("x_m", "y_m", "ux_m", "uy_m", "xbelt_m", "ybelt_m")
    x_colour_limit = max(abs(float(row["ux_m"]) * 1000) for rows in cases.values() for row in rows)
    y_colour_limit = max(
        500 * (max(float(row["uy_m"]) for row in rows) - min(float(row["uy_m"]) for row in rows))
        for rows in cases.values()
    )
    for name, rows in cases.items():
        base = rows[0]
        width_samples = len(rows) // 97
        x, y, ux, uy, xb, yb = np.array(
            [[float(row[field]) for row in rows] for field in fields]
        ).reshape(6, width_samples, 97) * 1000
        fig, axs = plt.subplots(1, 3, figsize=(13.8, 6.0), layout="constrained")
        fig.suptitle(
            f"Front tyre    |    6 kN    |    25 psi    |    100 km/h\n"
            f"Camber {float(base['camber_deg']):g}°   •   Slip angle {float(base['aslip_deg']):g}°"
            f"   •   $F_x$ ≈ 0   •   $F_y$ = {float(base['fy_n'])/1000:.2f} kN",
            fontsize=16,
        )
        lateral_colour_centre = 0.5 * (uy.min() + uy.max())
        for ax, shift, lim, centre, title in zip(
            axs, (ux, uy), (x_colour_limit, y_colour_limit), (0, lateral_colour_centre),
            (r"Longitudinal $u_x$", r"Lateral $u_y$"),
        ):
            mesh = ax.pcolormesh(
                x, y, shift, shading="nearest", cmap="RdBu_r",
                norm=colors.Normalize(centre - max(lim, 1e-6), centre + max(lim, 1e-6)),
                rasterized=True,
            )
            draw_outline(ax, x, y, color="#242e3a", lw=0.8)
            fig.colorbar(mesh, ax=ax, shrink=0.74, label="Displacement [mm]")
            ax.set_title(title + f"\nRange {shift.min():+.2f} to {shift.max():+.2f} mm")
        ax = axs[2]
        draw_outline(ax, x, y, color="0.52", lw=1.0, ls="--")
        draw_outline(ax, xb, yb, color="#1c2535", lw=1.35)

        rows_grid = np.linspace(0, width_samples - 1, 13, dtype=int)
        ax.add_collection(
            LineCollection(
                [np.column_stack((xb[i], yb[i])) for i in rows_grid],
                colors="#1677a1", linewidths=0.85,
            )
        )
        # Constant reference X material lines, clipped by the actual chord at
        # each lateral station. Interpolate the solved displacement at fixed X.
        for constant_x in np.arange(-90, 91, 15):
            inside = (x[:, 0] <= constant_x) & (constant_x <= x[:, -1])
            runs = np.split(np.flatnonzero(inside), np.where(np.diff(np.flatnonzero(inside)) > 1)[0] + 1)
            for run in runs:
                if len(run) < 2:
                    continue
                line_x = [np.interp(constant_x, x[i], xb[i]) for i in run]
                line_y = [np.interp(constant_x, x[i], yb[i]) for i in run]
                ax.plot(line_x, line_y, color="#a24937", lw=0.85)

        ax.set_title("Deformed belt\nTrue scale")
        ax.legend(
            handles=[
                Line2D([], [], ls="--", color="0.52", label="Contact outline"),
                Line2D([], [], color="#1c2535", label="Mapped outline"),
                Line2D([], [], color="#1677a1", label="Constant reference Y"),
                Line2D([], [], color="#a24937", label="Constant reference X"),
            ],
            loc="lower center", bbox_to_anchor=(0.5, -0.26), ncol=2, fontsize=8,
            frameon=False,
        )
        for ax in axs:
            ax.set(xlabel="X [mm]", ylabel="Y [mm]", aspect="equal", xlim=(-101, 101), ylim=(-181, 151))
            ax.grid(alpha=0.18)
            ax.axvline(0, color="0.36", lw=0.6, alpha=0.4)
            ax.axhline(0, color="0.36", lw=0.6, alpha=0.4)
        fig.savefig(args.output / f"belt_field_{name}.png", dpi=165)
        plt.close(fig)


if __name__ == "__main__":
    main()
