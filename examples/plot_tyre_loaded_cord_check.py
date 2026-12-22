"""Plot the free-tangency and bonded-cord checks."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    p = args.results
    tangency = read(p / "cord_check.csv")
    chord = read(p / "book_chord_check.csv")
    loaded = read(p / "bonded_cord.csv")
    sections = read(p / "bonded_profiles.csv")
    baseline = read(p / "cord_profiles.csv")

    fig, axes = plt.subplots(2, 3, figsize=(13.8, 8.1), layout="constrained")
    fig.suptitle("Loaded tyre cord geometry   |   F1 front and rear at 25 psi", fontsize=16)
    join, mismatch, chord_plot = axes[0]
    front, rear, strain = axes[1]
    colours = {"11x17": "#1b8176", "front": "#305f9d", "rear": "#b7533b"}
    for tyre, colour in colours.items():
        free = tangency[(tangency["tyre"] == tyre) & (tangency["constraint"] == "tangent")]
        clearance = free["belt_half_width_m"] - free["attachment_y_m"]
        extends_into_rim = free["rim_clearance_m"] < -1e-6
        label = "Koutný 11×17" if tyre == "11x17" else tyre.title()
        join.plot(free["approach_m"] * 1000, clearance * 1000, color=colour, label=label)
        if np.any(extends_into_rim):
            join.scatter(free["approach_m"][extends_into_rim] * 1000,
                         clearance[extends_into_rim] * 1000, s=12, facecolor="white",
                         edgecolor=colour, label="Rim interference")
        edge = tangency[(tangency["tyre"] == tyre) & (tangency["constraint"] == "edge")]
        if len(edge):
            mismatch.plot(edge["approach_m"] * 1000, edge["tangent_mismatch_deg"], color=colour,
                          label=label)

    join.axvline(0, color="0.45", lw=0.8, ls=":")
    join.axhline(0, color="0.45", lw=0.8, ls=":")
    join.set(title="Smooth cord attachment", xlabel="Local crown approach [mm]",
             ylabel="Distance inboard of belt edge [mm]")
    join.legend(fontsize=8)
    mismatch.axhline(0, color="0.45", lw=0.8, ls=":")
    mismatch.axvline(0, color="0.45", lw=0.8, ls=":")
    mismatch.set(title="Cord forced onto the F1 belt edge", xlabel="Local crown approach [mm]",
                 ylabel="Cord angle minus belt angle [deg]")
    mismatch.legend(fontsize=8)
    x = np.arange(len(chord))
    chord_plot.bar(x - 0.17, chord["book_chord_mm"], 0.34, color="#909ba8", label="Published")
    chord_plot.bar(x + 0.17, chord["solved_chord_mm"], 0.34, color="#1b8176", label="Reconstructed")
    chord_plot.set(title="Koutný’s published approach", ylabel="Equatorial chord [mm]",
                   xticks=x, xticklabels=chord["book_rim"])
    chord_plot.legend(fontsize=8)

    for ax, tyre in zip((front, rear), ("front", "rear")):
        initial = baseline[(baseline["tyre"] == tyre) & (baseline["curve"] == "inflated")]
        ax.plot(1000 * initial["y_m"], 1000 * initial["radius_m"], ls="--", color="0.5",
                label="Inflated")
        loaded_colour = {4000: "#6d9ac1", 6000: "#305f9d", 8000: "#1f375c"}
        for force, colour in loaded_colour.items():
            values = sections[(sections["axle"] == tyre) & (sections["fz_n"] == force)]
            ax.plot(values["y_m"] * 1000, values["radius_m"] * 1000, color=colour,
                    label=f"{force // 1000} kN")
            belt = tangency[(tangency["tyre"] == tyre) & (tangency["constraint"] == "edge")]
            edge_idx = np.argmin(np.abs(initial["y_m"] - belt["belt_half_width_m"][0]))
            ax.plot(values["y_m"][edge_idx] * 1000, values["radius_m"][edge_idx] * 1000,
                    "o", color=colour, ms=3)
        ax.set(title=f"{tyre.title()} bonded meridian at patch centre", xlabel="Lateral coordinate [mm]",
               ylabel="Radius from hub [mm]", aspect="equal", xlim=(0, 227), ylim=(218, 361))
        ax.legend(fontsize=8, loc="lower left")
        zl = np.unique(loaded[loaded["axle"] == tyre]["fz_n"])
        changes = [100 * loaded["length_change"][(loaded["axle"] == tyre) & (loaded["fz_n"] == f)] for f in zl]
        lo, hi = [min(x) for x in changes], [max(x) for x in changes]
        strain.fill_between(zl / 1000, lo, hi, color=colours[tyre], alpha=0.14)
        strain.plot(zl / 1000, lo, color=colours[tyre], marker="o", label=tyre.title())
        strain.plot(zl / 1000, hi, color=colours[tyre], marker="o")
    strain.axhline(0, color="0.45", lw=0.8, ls=":")
    strain.set(title="Bonded shell cord length change", xlabel="Normal load [kN]",
               ylabel="Sidewall cord change from inflated [%]", xticks=[4, 6, 8])
    strain.legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=0.16)
    fig.savefig(args.figure, dpi=180)


if __name__ == "__main__":
    main()
