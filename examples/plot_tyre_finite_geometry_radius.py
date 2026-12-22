"""Plot upright loaded radius, stiffness and finite-shell section comparisons."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PRESSURES = {20: "#1c78a6", 25: "#307a50", 30: "#bb563d"}
LOADS = {4000: "#287ba5", 6000: "#268671", 8000: "#bd543d"}


def response(data, air, path):
    fig, (radius, stiffness) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    fig.suptitle("Upright front tyre   |   Static vertical response", fontsize=16)
    stiffness.axhspan(250, 350, color="#e4ece3", label="250–350 kN/m target", zorder=0)
    for pressure, colour in PRESSURES.items():
        for model, linestyle in (("linear", "--"), ("finite", "-")):
            x = data[(data.model == model) & np.isclose(data.psi, pressure)].sort_values("fz_n")
            force = x.fz_n.to_numpy()
            if len(force) < 3:
                raise ValueError(f"missing load sweep for {pressure} psi and {model}")
            # Local secant across the centred load interval. Omit endpoint extrapolation.
            k = (force[2:] - force[:-2]) / (x.d_m.to_numpy()[2:] - x.d_m.to_numpy()[:-2])
            lbl = f"{pressure} psi" if model == "finite" else None
            radius.plot(force / 1000, x.h_m * 1000, color=colour, ls=linestyle,
                        label=lbl, marker="o" if lbl else None, ms=3)
            stiffness.plot(force[1:-1] / 1000, k / 1000, color=colour, ls=linestyle,
                           marker="o" if lbl else None, ms=3)
    if air is not None:
        old = air.query("axle == 'front' and psi == 25 and fillet_over_radius == 0.45")
        old = old[old.sidewall.eq("volume_stationary") & old.fz_n.between(1000, 9000)]
        radius.plot(old.fz_n / 1000, old.r_loaded_m * 1000, ":", color="#6a6570",
                    lw=1.8, label="25 psi air-work reference")
        stiffness.plot(old.fz_n / 1000, old.kz_n_m / 1000, ":", color="#6a6570", lw=1.8)
    radius.plot([], [], "--", color="#465361", label="Linear shell")
    radius.set(title="Loaded radius", ylabel="Road-to-hub height [mm]", xlabel="Normal load [kN]")
    stiffness.set(title="Vertical stiffness", ylabel="Stiffness [kN/m]", xlabel="Normal load [kN]")
    stiffness.legend(loc="lower right", fontsize=9)
    radius.legend(fontsize=9)
    for ax in (radius, stiffness):
        ax.grid(alpha=0.22)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def select(data, load, azimuth, model="finite"):
    q = data[(data.model == model) & (data.fz_n == load) & (data.azimuth_deg == azimuth)]
    if q.empty:
        raise ValueError(f"missing section for {model} at {load:g} N and {azimuth:g}°")
    return q.sort_values("node")


def profiles(data, path):
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.6), layout="constrained")
    fig.suptitle("Deformed front tyre sections   |   25 psi, zero camber", fontsize=16)
    whole, crown = ax[0]
    sidewall, bulge = ax[1]
    first = select(data, 4000, 0)
    crown_ref = first[first.belt]
    for panel in (whole, sidewall):
        panel.plot(first.y0_m * 1000, first.r0_m * 1000, color="#707982", ls="--",
                   lw=1.3, label="Inflated")
    crown.plot(crown_ref.y0_m * 1000, crown_ref.r0_m * 1000, color="#707982",
               ls="--", lw=1.3)
    for load, color in LOADS.items():
        q = select(data, load, 0)
        belt = q[q.belt]
        label = f"{load // 1000} kN"
        for panel in (whole, sidewall):
            panel.plot(q.y_m * 1000, -q.z_m * 1000, color=color, label=label)
            edge = belt.iloc[-1]
            panel.scatter(edge.y_m * 1000, -edge.z_m * 1000, marker="o", s=14, color=color)
        crown.plot(belt.y_m * 1000, -belt.z_m * 1000, color=color, label=label)
        side = q[q.node >= belt.node.max()]
        idx = 1000 * np.r_[0, np.hypot(np.diff(side.r0_m), np.diff(side.y0_m)).cumsum()]
        bulge.plot(idx, 1000 * (side.y_m - side.y0_m), color=color, label=label)
    q = select(data, 6000, 0, "linear")
    for panel, data_to_plot in ((whole, q), (crown, q[q.belt]), (sidewall, q)):
        panel.plot(data_to_plot.y_m * 1000, -data_to_plot.z_m * 1000, ":", color="#46424c",
                   label="6 kN linear shell", lw=1.4)
    whole.set(title="Full meridian at patch centre", xlabel="Lateral position [mm]",
              ylabel="Radius from hub [mm]", aspect="equal")
    crown.set(title="Crown at patch centre", xlabel="Lateral position [mm]",
              ylabel="Radius from hub [mm]")
    sidewall.set(title="Outboard shoulder and sidewall", xlabel="Lateral position [mm]",
                 ylabel="Radius from hub [mm]", aspect="equal", xlim=(122, 187), ylim=(224, 354))
    bulge.axhline(0, color="#707982", lw=0.8)
    bulge.set(title="Sidewall displacement at patch centre", xlabel="Inflated arc length from belt edge [mm]",
                ylabel="Lateral movement [mm]")
    whole.legend(loc="lower center", fontsize=9)
    bulge.legend(fontsize=9)
    for panel in ax.flat:
        panel.grid(alpha=0.22)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweeps", type=Path, nargs="+", required=True)
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--air-work", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data = pd.concat([pd.read_csv(f) for f in args.sweeps])
    air = pd.read_csv(args.air_work) if args.air_work else None
    response(data, air, args.output / "loaded_radius_vs_fz.png")
    profiles(pd.read_csv(args.profiles), args.output / "deformed_sidewall_and_crown.png")


if __name__ == "__main__":
    main()
