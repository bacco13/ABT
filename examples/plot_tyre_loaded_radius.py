"""Plot the pressure sweep and the 25 psi front-tyre vertical comparisons."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    data = np.genfromtxt(args.csv, delimiter=",", names=True, dtype=None, encoding="utf-8")
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), layout="constrained")
    fig.suptitle("Loaded-radius audit   |   Stationary tyre on a flat road, zero camber", fontsize=15)
    for axle, ax in zip(("front", "rear"), axes):
        ax.axhspan(250, 350, color="#989ca2", alpha=0.18, label="Target band")
        for psi, colour in zip((20, 25, 30), ("#4577b4", "#238678", "#b75d44")):
            x = data[(data["axle"] == axle) & (data["psi"] == psi) & (data["case"] == "full")]
            ax.plot(x["fz_n"] / 1000, x["kz_n_m"] / 1000, color=colour, label=f"{psi} psi")
        ax.set(title=f"{axle.title()} tangent stiffness", xlabel="Vertical load [kN]",
               ylabel="Vertical stiffness [kN/m]", ylim=(220, 660))
        ax.legend(fontsize=9)
    ax = axes[2]
    for case, label, colour, ls in [
        ("full", "Full shell", "#238678", "-"),
        ("no_belt_hoop_twist_D", "Hoop/twist belt D removed", "#a57336", "--"),
        ("sealed_air", "Sealed air", "#6265a4", "-."),
    ]:
        x = data[(data["axle"] == "front") & (data["psi"] == 25) & (data["case"] == case)]
        ax.plot(x["fz_n"] / 1000, x["compression_m"] * 1000, ls=ls, color=colour, label=label)
    load = np.array([2, 10])
    ax.plot(load, 1000 * load / 300, ":", color="0.45", label="300 kN/m spring")
    ax.set(title="Front, 25 psi", xlabel="Vertical load [kN]", ylabel="Hub compression [mm]")
    ax.legend(fontsize=9)
    for ax in axes:
        ax.grid(alpha=0.15)
    fig.savefig(args.figure, dpi=175)


if __name__ == "__main__":
    main()
