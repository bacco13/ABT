"""Compare the air-work radius and tangent to the prior shell audit."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np


def load_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("air", type=Path)
    parser.add_argument("shell", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    air, shell = load_csv(args.air), load_csv(args.shell)
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.4), sharex=True, layout="constrained")
    fig.suptitle("Loaded radius from air-volume work\nStationary tyre, flat road, zero camber")
    for i, axle in enumerate(("front", "rear")):
        radius, tangent = axes[:, i]
        tangent.axhspan(250, 350, color="0.60", alpha=0.18, label="250–350 kN/m target")
        for pressure, colour in zip((20, 25, 30), ("#3c70ae", "#238475", "#bb603e")):
            mask = (air["axle"] == axle) & (air["psi"] == pressure)
            mask &= (air["sidewall"] == "volume_stationary") & np.isclose(air["fillet_over_radius"], 0.45)
            series = air[mask]
            is_valid = (series["sidewall_rim_clearance_m"] >= -1e-8) & (series["sidewall_road_clearance_m"] >= 0)
            for ax, y, multiplier in ((radius, "r_loaded_m", 1000), (tangent, "kz_n_m", 0.001)):
                ax.plot(series["fz_n"] / 1000, multiplier * series[y], color=colour, label=f"{pressure} psi")
                if not is_valid.all():
                    ax.plot(
                        series["fz_n"][~is_valid] / 1000, multiplier * series[y][~is_valid],
                        "o", mfc="white", mec=colour, mew=1.2, ms=6, zorder=5,
                    )
        old = shell[(shell["axle"] == axle) & (shell["psi"] == 25) & (shell["case"] == "full")]
        old = old[old["fz_n"] <= 8000]
        radius.plot(old["fz_n"] / 1000, old["r_loaded_m"] * 1000, "--", color="0.40", label="Prior shell, 25 psi")
        tangent.plot(old["fz_n"] / 1000, old["kz_n_m"] / 1000, "--", color="0.40", label="Prior shell, 25 psi")
        radius.set(title=axle.capitalize(), ylabel="Loaded radius [mm]", ylim=(300, 352))
        tangent.set(xlabel="Vertical load [kN]", ylabel="Tangent vertical stiffness [kN/m]", ylim=(100, 1080))
        radius.legend(fontsize=8)
        tangent.legend(handles=[tangent.patches[0]], loc="upper right", fontsize=8)
        for ax in (radius, tangent):
            ax.xaxis.set_major_locator(MultipleLocator(1))
            ax.grid(alpha=0.17)
    fig.text(0.52, 0.001, "Open marker   •   prescribed sidewall reaches the nominal rim radius",
             ha="center", va="bottom", fontsize=8, color="0.35")
    fig.get_layout_engine().set(rect=(0.0, 0.02, 1.0, 0.98))
    fig.savefig(args.figure, dpi=180)


if __name__ == "__main__":
    main()
