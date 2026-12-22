"""Plot Rust vertical curves and the geometric budget for the camber audit."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

from koutny_shell_contact import Meridian

PRESSURE_COLOURS = {20: "#28769b", 25: "#2b805c", 30: "#ae583d"}
AXLE_COLOURS = {"front": "#28769b", "rear": "#ae583d"}


def radius_curves(curves, out):
    fig, panels = plt.subplots(1, 2, figsize=(11.5, 4.9), sharey=True, layout="constrained")
    fig.suptitle("Loaded radius from the Rust finite-shell fit", fontsize=15)
    for ax, (axle, rows) in zip(panels, curves.groupby("axle", sort=False), strict=True):
        for psi, group in rows.groupby("psi"):
            ax.plot(group.fz_n / 1000, group.height_m * 1000,
                    color=PRESSURE_COLOURS[psi], lw=2, label=f"{psi:g} psi")
        ax.set(title=axle.title(), xlabel="Normal load [kN]", xlim=(0, 9.2))
        ax.set_xticks([0, 2, 4, 6, 8])
        ax.grid(alpha=0.22)
    panels[0].set_ylabel("Road-to-hub height [mm]")
    panels[1].legend(title="Gauge pressure", loc="lower left")
    fig.savefig(out / "loaded_radius_front_rear.png", dpi=190)
    plt.close(fig)


def camber_budget(audit, meridian, out):
    fig, (geometry, budget) = plt.subplots(1, 2, figsize=(12.9, 5.1), layout="constrained")
    fig.suptitle("Why the crown offsets the centreline drop at 3° camber", fontsize=15)
    mid = len(meridian.inflated) // 2
    c_r, c_y = meridian.inflated[mid - meridian.shoulder:mid + meridian.shoulder + 1].T
    crown = PchipInterpolator(c_y, c_r + meridian.tread)
    y = np.linspace(c_y[0], c_y[-1], 401)
    radius = float(crown(0.0))
    angle = np.deg2rad(3.0)
    tilted = crown(y) * np.cos(angle) - y * np.sin(angle)
    geometry.plot(y * 1000, (crown(y) - radius) * 1000, color="#737b83", ls="--",
                  lw=1.8, label="Upright crown")
    geometry.plot(y * 1000, (tilted - radius) * 1000, color=AXLE_COLOURS["front"],
                  lw=2, label="Crown at 3°")
    front = audit.query("axle == 'front' and fz_n == 6000 and gamma_deg == 3").iloc[0]
    centre = (front.projection_m - radius) * 1000
    peak_x = front.touch_y_m * 1000
    peak = (front.touch_m - radius) * 1000
    geometry.scatter([0, peak_x], [centre, peak], color=AXLE_COLOURS["front"], zorder=4)
    geometry.annotate(f"Centreline {centre:+.2f} mm", (0, centre), xytext=(24, -4.0),
                      arrowprops={"arrowstyle": "-", "color": "#465361"})
    geometry.annotate(f"First touch {peak:+.2f} mm", (peak_x, peak), xytext=(-132, 3.2),
                      arrowprops={"arrowstyle": "-", "color": "#465361"})
    geometry.axhline(0, color="#bcc4c9", lw=0.8)
    geometry.set(xlabel="Axial position across front tread [mm]",
                 ylabel="Downward reach relative to upright centreline [mm]",
                 title="Unloaded front crown", ylim=(min((tilted - radius) * 1000) - 1.0, 5.2))
    geometry.legend(loc="lower center")
    geometry.grid(alpha=0.18)

    locations = np.arange(4)
    rows = []
    for axle, offset in [("front", -0.18), ("rear", 0.18)]:
        selected = audit[audit.axle.eq(axle) & audit.fz_n.eq(6000)].set_index("gamma_deg")
        base, camber = selected.loc[0], selected.loc[3]
        terms = 1000 * np.array([
            camber.projection_m - base.r0_m,
            camber.mesh_touch_m - camber.projection_m,
            base.compression_m - camber.compression_m,
            camber.h_m - base.h_m
        ])
        assert abs(terms[:-1].sum() - terms[-1]) < 1e-7
        bars = budget.bar(locations + offset, terms, width=0.34,
                          color=AXLE_COLOURS[axle], label=axle.title())
        budget.bar_label(bars, labels=[f"{value:+.2f}" for value in terms], fontsize=8, padding=2)
        rows.append([axle, *terms])
    budget.axhline(0, color="#465361", lw=0.9)
    budget.set_xticks(locations, ["Centreline\nprojection", "Off-centre\nfirst touch",
                                 "Added\ncompression", "Net loaded\nhub height"])
    budget.set_ylabel("Contribution to hub-height change [mm]")
    budget.set_title("Loaded-height budget at 6 kN and 25 psi")
    budget.legend(loc="upper right")
    budget.grid(axis="y", alpha=0.18)
    budget.margins(y=0.24)
    fig.savefig(out / "pure_camber_height_budget.png", dpi=190)
    plt.close(fig)
    pd.DataFrame(rows, columns=["axle", "centreline_projection_mm", "off_centre_support_mm",
                                "added_compression_term_mm", "net_loaded_height_mm"]).to_csv(
        out / "pure_camber_height_budget.csv", index=False
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("curves", type=Path)
    parser.add_argument("camber", type=Path, nargs="+")
    parser.add_argument("--front-meridian", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    radius_curves(pd.read_csv(args.curves), args.output)
    audit = pd.concat([pd.read_csv(file) for file in args.camber], ignore_index=True)
    camber_budget(audit, Meridian.read(args.front_meridian), args.output)


if __name__ == "__main__":
    main()
