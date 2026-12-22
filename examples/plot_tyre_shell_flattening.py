"""Plot the actual panel averages exported by tyre_shell_flattening.

Usage:
    cargo run --release --example tyre_shell_flattening > panels.csv
    python examples/plot_tyre_shell_flattening.py panels.csv output_directory

No interpolation: each rectangle represents a Stria integration panel.
Requires numpy, pandas and matplotlib.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


LOADS = (2000, 5000, 8000)  # N
CAMBERS = (0, 3)  # deg
AXLES = ("front", "rear")
GAMMA_CASES = ("spin", "both")
PLOT_STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.labelcolor": "#243342",
    "axes.titlecolor": "#17283a",
    "xtick.color": "#536475",
    "ytick.color": "#536475",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
}


def select(data, axle, load, camber, case):
    return data[
        (data.axle == axle)
        & (data.fz_N == load)
        & (data.camber_deg == camber)
        & (data.case == case)
    ]


def limits(data):
    # Shared geometry limits make footprint size comparable in every figure.
    x = np.max(np.abs(data.x_m) + data.dx_m / 2) * 1e3
    y = np.max(np.abs(data.y_m) + data.dy_m / 2) * 1e3
    return (-np.ceil(x / 10) * 10, np.ceil(x / 10) * 10), (
        -np.ceil(y / 10) * 10, np.ceil(y / 10) * 10
    )


def symmetric_norm(data, field, factor, resolution):
    maximum = np.max(np.abs(data[field])) * factor
    bound = np.ceil(maximum / resolution) * resolution
    return TwoSlopeNorm(vcenter=0, vmin=-bound, vmax=bound)


def panel_map(ax, dataset, column, scale, norm, cmap, xy_limits):
    """Render panel cells with geometry [mm] and the requested field units."""
    if dataset.empty:
        ax.text(0.5, 0.5, "No converged solution", transform=ax.transAxes,
                ha="center", va="center", fontsize=9)
        return
    patches = [
        Rectangle(((p.x_m - p.dx_m / 2) * 1e3, (p.y_m - p.dy_m / 2) * 1e3),
                  p.dx_m * 1e3, p.dy_m * 1e3)
        for p in dataset.itertuples()
    ]
    collection = PatchCollection(patches, cmap=cmap, norm=norm,
                                 linewidth=0.15, edgecolor="#ffffff35")
    collection.set_array(dataset[column].to_numpy() * scale)
    ax.add_collection(collection)
    ax.set_xlim(*xy_limits[0])
    ax.set_ylim(*xy_limits[1])
    ax.set_aspect("equal")
    ax.axhline(0, color="#182639", lw=0.35, alpha=0.4)
    ax.axvline(0, color="#182639", lw=0.35, alpha=0.4)
    ax.set_xticks([-100, 0, 100])
    ax.set_yticks([-150, 0, 150])
    ax.tick_params(labelsize=8, length=2)
    return collection


def stress_figures(data, out):
    shared = data[data.case.isin(GAMMA_CASES)]
    xy = limits(shared)
    norm_p = Normalize(vmin=0, vmax=np.ceil(shared.p_Pa.max() / 25e3) * 25)
    norm_x = symmetric_norm(shared, "tx_Pa", 1e-3, 25)
    norm_y = symmetric_norm(shared, "ty_Pa", 1e-3, 25)
    specs = (
        ("both", "p_Pa", norm_p, "viridis", "Normal pressure"),
        ("spin", "tx_Pa", norm_x, "RdBu_r", "Spin only: τx"),
        ("both", "tx_Pa", norm_x, "RdBu_r", "Spin + flattening: τx"),
        ("spin", "ty_Pa", norm_y, "RdBu_r", "Spin only: τy"),
        ("both", "ty_Pa", norm_y, "RdBu_r", "Spin + flattening: τy"),
    )
    for axle in AXLES:
        for gamma in CAMBERS:
            fig, axes = plt.subplots(3, 5, figsize=(15.4, 10.0),
                                     sharex=True, sharey=True)
            fig.subplots_adjust(left=0.07, right=0.98, bottom=0.16,
                                top=0.86, wspace=0.22, hspace=0.27)
            for i, load in enumerate(LOADS):
                for j, (case, column, norm, cmap, title) in enumerate(specs):
                    df = select(data, axle, load, gamma, case)
                    ax = axes[i, j]
                    panel_map(ax, df, column, 1e-3, norm, cmap, xy)
                    if i == 0:
                        ax.set_title(title, fontsize=10, weight="bold", pad=7)
                    if j == 0:
                        ax.set_ylabel(f"{load / 1000:g} kN\ny [mm]", weight="bold")
                    result = ""
                    if j in (1, 2) and not df.empty:
                        result = f"Fx = {df.fx_N.iloc[0]:+.3f} N"
                    if j in (3, 4) and not df.empty:
                        result = f"Fy = {df.fy_N.iloc[0]:+.0f} N"
                    if i == len(LOADS) - 1:
                        ax.set_xlabel("x [mm]" + ("\n" + result if result else ""))
                    elif result:
                        ax.text(0.5, -0.09, result, transform=ax.transAxes,
                                ha="center", fontsize=8)
            for index, norm, cmap, label, x0, width in (
                (0, norm_p, "viridis", "p [kPa]", 0.085, 0.13),
                (1, norm_x, "RdBu_r", "τx [kPa]", 0.28, 0.29),
                (2, norm_y, "RdBu_r", "τy [kPa]", 0.66, 0.29),
            ):
                cax = fig.add_axes([x0, 0.045, width, 0.018])
                fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap),
                             cax=cax, orientation="horizontal", label=label)
            fig.suptitle(f"Pneumos Forma · {axle.capitalize()} · {gamma}° camber",
                         fontsize=19, weight="bold", color="#17283a", y=0.965)
            fig.text(0.5, 0.923,
                     "Force-neutral rolling (Fx ≈ 0) · 100 km/h · 25 psi · α = 0° · "
                     "Panel-averaged road-on-tread traction · Entry at +x",
                     ha="center", fontsize=11, color="#526475")
            fig.savefig(out / f"Forma_{axle.capitalize()}_{gamma}deg_Shell_Flattening_Stress.png",
                        dpi=180)
            plt.close(fig)


def displacement_figures(data, out):
    """Footprint maps of absolute material corrections, not brush bristles."""
    shared = data[data.case == "both"]
    xy = limits(shared)
    n_x = symmetric_norm(shared, "flattening_x_m", 1e3, 0.25)
    n_y = symmetric_norm(shared, "flattening_y_m", 1e3, 0.5)
    for axle in AXLES:
        fig, axes = plt.subplots(3, 4, figsize=(13.4, 9.4), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.09, right=0.97, top=0.84,
                            bottom=0.18, wspace=0.28, hspace=0.23)
        for i, load in enumerate(LOADS):
            for k, gamma in enumerate(CAMBERS):
                df = select(shared, axle, load, gamma, "both")
                for j, (field, norm, axis_name) in enumerate((
                    ("flattening_x_m", n_x, "Dₓ"),
                    ("flattening_y_m", n_y, "Dᵧ"),
                )):
                    ax = axes[i, 2 * j + k]
                    panel_map(ax, df, field, 1e3, norm, "RdBu_r", xy)
                    if i == 0:
                        ax.set_title(f"{gamma}° · {axis_name}", weight="bold")
                    if j == 0 and k == 0:
                        ax.set_ylabel(f"{load / 1000:g} kN\ny [mm]", weight="bold")
                    if i == len(LOADS) - 1:
                        ax.set_xlabel("x [mm]")
        for norm, label, x0 in ((n_x, "Dₓ [mm]", 0.15), (n_y, "Dᵧ [mm]", 0.61)):
            cax = fig.add_axes([x0, 0.085, 0.25, 0.02])
            fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="RdBu_r"),
                         cax=cax, orientation="horizontal", label=label)
        fig.suptitle(f"Pneumos Forma · {axle.capitalize()} · Shell flattening",
                     fontsize=19, color="#17283a", weight="bold", y=0.966)
        fig.text(0.5, 0.923, "Material-coordinate correction sampled at panel exit",
                 fontsize=11, ha="center", color="#526475")
        fig.text(0.5, 0.892,
                 "100 km/h · 25 psi · α = 0° · spin slip + shell flattening · Entry at +x",
                 fontsize=10, ha="center", color="#526475")
        fig.text(0.5, 0.018, "Absolute D is shown, not bristle displacement. "
                 "Only the change in D across a panel drives brush transport.",
                 ha="center", fontsize=10, color="#526475")
        fig.savefig(out / f"Forma_{axle.capitalize()}_Shell_Flattening_Displacement.png",
                    dpi=180)
        plt.close(fig)


def camber_thrust(data, out):
    df = data.drop_duplicates(["axle", "case", "fz_N", "camber_deg"])
    df = df[df.camber_deg == 3]
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.7), sharey=True)
    for axle, ax in zip(AXLES, axes):
        for case, label, color, style in (
            ("spin", "Spin slip only", "#2362a1", "-o"),
            ("both", "Spin + shell flattening", "#16845b", "-o"),
            ("flattening", "Shell flattening only", "#bc4b35", "--o"),
        ):
            sample = df[(df.axle == axle) & (df.case == case)].sort_values("fz_N")
            ax.plot(sample.fz_N / 1000, sample.fy_N, style, color=color,
                    lw=2, ms=6, label=label)
        ax.axhline(0, lw=0.8, color="#64748b")
        ax.set_title(axle.capitalize(), weight="bold")
        ax.set_xlabel("Normal load [kN]")
        ax.set_xticks([2, 5, 8])
        ax.grid(alpha=0.18)
    axes[0].set_ylabel("Camber thrust Fy [N]")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="lower center",
               bbox_to_anchor=(0.5, 0.005), frameon=False)
    fig.suptitle("Camber thrust at 3° · free rolling, α = 0°",
                 fontsize=16, weight="bold", color="#17283a")
    fig.tight_layout(rect=(0, 0.12, 1, 0.91))
    fig.savefig(out / "Forma_Shell_Flattening_Camber_Thrust.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(PLOT_STYLE)
    data = pd.read_csv(args.csv)
    stress_figures(data, args.output)
    displacement_figures(data, args.output)
    camber_thrust(data, args.output)


if __name__ == "__main__":
    main()
