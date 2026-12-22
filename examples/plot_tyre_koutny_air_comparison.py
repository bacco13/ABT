"""Compare air-only equator closures and Koutný's 11x17 example at 200 kPa."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    data = np.genfromtxt(args.comparison, delimiter=",", names=True, dtype=None, encoding="utf-8")
    fig, (load_plot, tangent_plot, chord_plot) = plt.subplots(1, 3, figsize=(13.4, 4.3), layout="constrained")
    fig.suptitle("Pneumatic vertical response at 200 kPa   |   Upright on a flat road", fontsize=15)
    tangent_plot.axhspan(250, 350, color="0.77", alpha=0.24, label="250–350 kN/m target")
    for axle, colour in (("front", "#28759b"), ("rear", "#b45942")):
        for method, linestyle, label in (("four_arc", "--", "prescribed arc"), ("free_arc", "-", "solved arc")):
            line = data[(data["axle"] == axle) & (data["method"] == method)]
            load = line["fz_n"] / 1000
            style = dict(color=colour, ls=linestyle, lw=1.8, label=f"{axle.title()}, {label}")
            load_plot.plot(line["approach_m"] * 1000, load, **style)
            tangent_plot.plot(load, line["kz_n_m"] / 1000, **style)
            chord_plot.plot(load, line["chord_m"] * 1000, **style)
    # Published polynomial, Table 6.4.2 (displacement in mm and force in N).
    compression = np.linspace(0, 30, 200)
    book_force = np.polyval([-0.00340, 1.45014, 245.441, 0.0], compression)
    book_tangent = np.polyval([-3 * 0.00340, 2 * 1.45014, 245.441], compression)
    style = dict(color="0.22", ls=":", lw=2.1, label="Koutný 11×17")
    load_plot.plot(compression, book_force / 1000, **style)
    tangent_plot.plot(book_force / 1000, book_tangent, **style)
    chord_plot.plot(5.884, 99, color="0.22", marker="o", label="Koutný 11×17 at 5.884 kN")
    for ax in (load_plot, tangent_plot, chord_plot):
        ax.grid(alpha=0.18)
    load_plot.set(xlabel="Hub approach [mm]", ylabel="Vertical load [kN]", ylim=(0, 8.3))
    tangent_plot.set(xlabel="Vertical load [kN]", ylabel="Tangent stiffness [kN/m]", ylim=(150, 1000), xlim=(0, 8.2))
    chord_plot.set(xlabel="Vertical load [kN]", ylabel="Equatorial contact chord [mm]", xlim=(0, 8.2))
    load_plot.legend(fontsize=8)
    tangent_plot.legend(handles=[tangent_plot.patches[0]], fontsize=8)
    chord_plot.legend(handles=[chord_plot.lines[-1]], fontsize=8)
    fig.savefig(args.figure, dpi=185)


if __name__ == "__main__":
    main()
