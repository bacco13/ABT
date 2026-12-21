"""Run the NaturalShape validation sweeps and write a self-contained HTML report."""

import argparse
import base64
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from html import escape
from io import BytesIO
import math
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_tyre_summary import (
    AXLE_COLORS, AXLES, axle_crown_figure, axle_slip_figure,
    axle_stiffness_figure, camber_figure, moment_figure, read_csv, setup_figure,
)

ROOT = Path(__file__).resolve().parents[1]
CORNERS = ("fl", "rl")
DIRECTIONS = {
    "lateral": ("alpha_deg", "fy_N", "N_per_deg", r"Slip angle $\alpha$ [deg]", r"$dF_y/d\alpha$ [N/deg]"),
    "longitudinal": ("slip_pct", "fx_N", "N_per_pct", r"Longitudinal slip $\kappa$ [%]", r"$dF_x/d\kappa$ [N/%]"),
}


def cargo(args, output=None, log=None):
    command = ["cargo", *map(str, args)]
    print(" ".join(command), flush=True)
    if output is None:
        return subprocess.run(command, cwd=ROOT, check=True).returncode
    with output.open("w", encoding="utf-8") as stream:
        if log is None:
            return subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT).returncode
        with log.open("w", encoding="utf-8") as errors:
            result = subprocess.run(command, cwd=ROOT, stdout=stream, stderr=errors)
    if result.returncode:
        raise RuntimeError(f"{' '.join(command)} failed. See {log}.")
    return result.returncode


def collect(setup, speed, directory, cargo_flags):
    for corner in CORNERS:
        folder = directory / corner
        folder.mkdir(parents=True, exist_ok=True)
        cargo(["run", *cargo_flags, "--release", "--example", "tyre_summary",
               "--", folder, setup, speed, corner, "--report"])
        for direction in DIRECTIONS:
            cargo(["run", *cargo_flags, "--release", "--example", "tyre_fy_derivatives",
                   "--", setup, 25, f"--{direction}", corner, speed],
                  folder / f"ad_{direction}.csv", folder / f"ad_{direction}.log")


def number(row, field):
    value = float(row[field] or "nan")
    return value if math.isfinite(value) else math.nan


def table(headers, rows):
    headings = "".join(f"<th scope='col'>{escape(str(cell))}</th>" for cell in headers)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(cell))}</td>" for cell in row) + "</tr>" for row in rows)
    return f"<table><thead><tr>{headings}</tr></thead><tbody>{body}</tbody></table>"


def figure(fig, caption):
    buffer = BytesIO()
    fig.savefig(buffer, format="svg")
    plt.close(fig)
    data = base64.b64encode(buffer.getvalue()).decode("ascii")
    return (f'<figure><img alt="{escape(caption, quote=True)}" src="data:image/svg+xml;base64,{data}">'
            f"<figcaption>{escape(caption)}</figcaption></figure>")


def peak_grip(directory, speed):
    fig, axes = setup_figure("Peak grip by normal load", f"25 psi gauge · {speed:g} km/h · 0° camber")
    curves = {}
    review = []
    for corner, axle, color in zip(CORNERS, AXLES, AXLE_COLORS):
        groups = defaultdict(list)
        for row in read_csv(directory / corner / "peak_sweeps.csv"):
            groups[row["series"], float(row["fz_N"])].append(row)
        for ax, (direction, (_, force, *_)) in zip(axes, DIRECTIONS.items()):
            values = {}
            coordinate = "alpha_deg" if direction == "lateral" else "kappa"
            span = 12.0 if direction == "lateral" else 0.15
            for (kind, load), rows in sorted(groups.items()):
                if kind != direction:
                    continue
                points = [row for row in rows if row["status"] == "converged" and math.isfinite(number(row, force))]
                if not points:
                    review.append((axle, direction, load / 1000, "No converged peak samples"))
                    values[load] = math.nan
                    continue
                best = max(points, key=lambda row: abs(number(row, force)))
                values[load] = abs(number(best, force)) / load
                if len(points) != len(rows):
                    review.append((axle, direction, load / 1000, f"{len(rows) - len(points)} unresolved slip samples"))
                if abs(number(best, coordinate)) >= span - 1e-8:
                    review.append((axle, direction, load / 1000, "Peak at sweep boundary"))
            if not values:
                raise ValueError(f"Missing peak sweep for {axle} {direction}")
            curves[corner, direction] = values
            ax.plot([load / 1000 for load in values], list(values.values()), ".-", label=axle, color=color)
    for ax, (direction, (_, force, *_)) in zip(axes, DIRECTIONS.items()):
        ax.set_title(f"Pure {direction}", loc="left")
        ax.set(xlabel="Normal load [kN]", ylabel=rf"$\max |F_{force[1]}| / F_z$")
        ax.legend(frameon=False)
    comparisons = []
    for direction in DIRECTIONS:
        for load in (4000, 8000):
            front = curves["fl", direction][load]
            rear = curves["rl", direction][load]
            comparison = f"{100 * (rear / front - 1):+.2f}%" if math.isfinite(front) and front > 0 else "—"
            comparisons.append((direction.title(), f"{load / 1000:g}", f"{front:.3f}", f"{rear:.3f}", comparison))
    return fig, comparisons, review


def derivative_figure(rows, axle, direction, speed):
    coord, _, unit_key, xlabel, ylabel = DIRECTIONS[direction]
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.4), layout="constrained")
    fig.suptitle(f"{axle} {direction} equilibrium derivatives", fontweight="bold", fontsize=15)
    fig.supxlabel(f"25 psi gauge · {speed:g} km/h · 0° camber", fontsize=9)
    ad_key, fd_key = f"autodiff_{unit_key}", f"finite_difference_{unit_key}"
    differences = []
    for ax, load in zip(axes.flat, (2000, 4000, 6000, 8000)):
        group = sorted((row for row in rows if float(row["load_N"]) == load),
                       key=lambda row: number(row, coord))
        if not group:
            raise ValueError(f"Missing {axle} {direction} derivative sweep at {load} N")
        x = [number(row, coord) for row in group]
        ad = [number(row, ad_key) for row in group]
        fd = [number(row, fd_key) for row in group]
        differences.extend(abs(a - b) for a, b in zip(ad, fd) if math.isfinite(a) and math.isfinite(b))
        ax.plot(x, ad, color="#205d9e", label="Autodiff", lw=1.8)
        ax.plot(x, fd, color="#b72e31", label="Central difference", ls="--", lw=1.2)
        ax.set(title=f"{load / 1000:g} kN", xlabel=xlabel, ylabel=ylabel)
        ax.grid(alpha=0.22)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0, 0].legend(frameon=False)
    p95, maximum = (float(np.percentile(differences, 95)), max(differences)) if differences else (math.nan, math.nan)
    unit = "N/deg" if direction == "lateral" else "N/%"
    return fig, (axle, direction.title(), f"{len(differences)}/{len(rows)}", unit, f"{p95:.3g}", f"{maximum:.3g}")


def footprint_figure(outlines):
    fig, axes = setup_figure("Upright contact footprints", "25 psi gauge · 0° camber · geometric chord outlines")
    for ax, load in zip(axes, (4000, 8000)):
        for data, axle, color in zip(outlines, AXLES, AXLE_COLORS):
            rows = sorted((row for row in data if int(row["fz_N"]) == load), key=lambda row: float(row["y_m"]))
            y = [1000 * float(row["y_m"]) for row in rows]
            half_chord = [500 * float(row["chord_m"]) for row in rows]
            ax.plot(y + y[::-1], half_chord + [-x for x in half_chord[::-1]], label=axle, color=color)
        ax.set(title=f"{load / 1000:g} kN", xlabel="Lateral position [mm]", ylabel="Longitudinal position [mm]")
        ax.set_aspect("equal")
        ax.legend(frameon=False)
    return fig


def report(setup, speed, directory, test_log, exit_code):
    forces = [read_csv(directory / corner / "force_curves.csv") for corner in CORNERS]
    stiffness = [read_csv(directory / corner / "stiffness.csv") for corner in CORNERS]
    coverage = []
    stiffness_points = []
    for axle, data, rows in zip(AXLES, forces, stiffness):
        for series in ("lateral", "longitudinal", "cambered_lateral"):
            counts = Counter(r["status"] for r in data if r["series"] == series)
            coverage.append((axle, series.replace("_", " "), counts["converged"], sum(counts.values())))
        for pressure in (20, 25, 30):
            group = [row for row in rows if float(row["pressure_psi"]) == pressure]
            cfy = next(float(row["cfy_N_per_deg"]) for row in group if float(row["fz_N"]) == 8000)
            hfy = max(group, key=lambda row: abs(float(row["hfy_N_per_deg"])))
            stiffness_points.append((axle, pressure, f"{cfy:.0f}", f'{float(hfy["hfy_N_per_deg"]):.0f}',
                                     f'{float(hfy["fz_N"]) / 1000:g}'))
    peak_fig, peaks, peak_review = peak_grip(directory, speed)
    derivative_plots, derivative_rows = [], []
    for corner, axle in zip(CORNERS, AXLES):
        for direction in DIRECTIONS:
            rows = read_csv(directory / corner / f"ad_{direction}.csv")
            fig, summary = derivative_figure(rows, axle, direction, speed)
            derivative_plots.append(figure(fig, f"{axle} {direction} equilibrium force slopes. Gaps mark unavailable derivatives."))
            derivative_rows.append(summary)

    if exit_code is None:
        test_status, test_details = "Cargo tests skipped", ""
    else:
        log = test_log.read_text(encoding="utf-8", errors="replace")
        counts = re.findall(r"(\d+) passed; (\d+) failed; (\d+) ignored", log)
        passed, failed, ignored = (sum(int(c[i]) for c in counts) for i in range(3))
        label = "Passed" if exit_code == 0 else f"Failed (exit {exit_code})"
        test_status = f"{label} · {passed} passed · {failed} failed · {ignored} ignored"
        test_details = f"<details><summary>Full Cargo test log</summary><pre>{escape(log)}</pre></details>"

    strengths = axle_stiffness_figure(*stiffness, speed)
    for ax in strengths.axes:
        ax.relim()
        ax.autoscale(enable=True, axis="y")
    stiffness_plot = figure(strengths, "Centred ±0.5° slopes. Cornering at zero camber and zero imposed longitudinal slip. Camber thrust at zero steering slip and zero applied wheel torque.")
    force_plot = figure(axle_slip_figure(*forces, speed), "Steady carcass equilibrium at 25 psi. Pure lateral imposes zero longitudinal slip. Pure longitudinal imposes zero slip angle.")
    peaks_plot = figure(peak_fig, "Maximum sampled absolute force divided by normal load. Both slip signs, ±12° in 0.1° steps and ±15% in 0.15 percentage point steps.")
    peak_note = (f"<details><summary>{len(peak_review)} peak sweep coverage flags</summary>" +
                 table(("Tyre", "Direction", "Load [kN]", "Flag"), peak_review) + "</details>") if peak_review else "<p>All peak sweeps converged and peaked inside the sampled range.</p>"
    camber_figures = []
    for axle, rows in zip(AXLES, forces):
        for plot, caption in ((camber_figure, "lateral force"), (moment_figure, "aligning moment")):
            fig = plot(rows, speed)
            fig.suptitle(f"{axle} tyre · {caption}", fontsize=15, fontweight="bold")
            camber_figures.append(figure(fig, f"{axle} tyre {caption}. Cambered cases use zero applied wheel torque."))
    crown = figure(axle_crown_figure(*(read_csv(directory / c / "inflated_crown.csv") for c in CORNERS)),
                   "Reference inflated crowns at 25 psi.")
    footprint = figure(footprint_figure([read_csv(directory / c / "footprint_outline.csv") for c in CORNERS]),
                       "Equal scales for front and rear geometric footprint outlines.")
    sections = (
        ("forces", "Pure-slip forces", force_plot +
         table(("Tyre", "Sweep", "Converged", "Sampled"), coverage)),
        ("stiffness", "Cornering and camber stiffness", stiffness_plot +
         table(("Tyre", "Pressure [psi]", "Cfy at 8 kN [N/deg]", "Hfy at max magnitude [N/deg]", "Load [kN]"), stiffness_points)),
        ("grip", "Peak grip", peaks_plot +
         table(("Direction", "Load [kN]", "Front μ", "Rear μ", "Rear vs front"), peaks) + peak_note),
        ("derivatives", "Autodiff versus finite differences",
         "<p>Autodiff uses the implicit equilibrium Jacobian. The central difference re-solves the carcass equilibrium at each perturbation, with a half-step of 0.0001° or 0.0001 percentage points.</p>" +
         table(("Tyre", "Sweep", "Valid pairs", "Units", "95th percentile |error|", "Max |error|"), derivative_rows) +
         "".join(derivative_plots)),
        ("camber", "Cambered force and aligning moment", "".join(camber_figures)),
        ("contact", "Crown and contact geometry", crown + footprint),
        ("tests", "Rust test suite", f"<p>{escape(test_status)}</p>{test_details}"),
    )
    nav = "".join(f'<a href="#{key}">{title}</a>' for key, title, _ in sections)
    body = "".join(f'<section id="{key}"><h2>{title}</h2>{content}</section>' for key, title, content in sections)
    setup_hash = sha256(setup.read_bytes()).hexdigest()
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    return f"""<!doctype html>
<html lang="en">
<head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>NaturalShape tyre validation</title>
<style>
:root {{color-scheme: light; font-family: system-ui, sans-serif; color: #17283a; background: #edf2f7}}
body {{margin: 0 auto; max-width: 1140px; padding: clamp(14px, 4vw, 48px)}}
header, section {{background: white; border: 1px solid #d9e2eb; border-radius: 12px; margin-bottom: 20px; padding: clamp(14px, 3vw, 32px)}}
header {{border-top: 6px solid #205d9e}}
h1 {{margin: 0; font-size: clamp(28px, 5vw, 46px); line-height: 1.1}} h2 {{margin-top: 0}}
p, figcaption {{color: #42556a; line-height: 1.5}} figcaption {{font-size: .9rem}}
nav {{display: flex; flex-wrap: wrap; gap: 8px 20px; margin-top: 18px}} a {{color: #205d9e}}
figure {{margin: 12px 0 20px; break-inside: avoid}} img {{display: block; width: 100%; height: auto}}
table {{border-collapse: collapse; width: 100%; margin: 16px 0; font-variant-numeric: tabular-nums}}
th, td {{padding: 8px; border-bottom: 1px solid #d9e2eb; text-align: left}} th {{background: #eef4fa}}
summary {{cursor: pointer}} pre {{white-space: pre-wrap; overflow-wrap: anywhere; background: #eef4fa; padding: 14px}}
code {{overflow-wrap: anywhere}} @media print {{body {{padding: 0; background: white}} nav {{display: none}}}}
</style></head>
<body><header><h1>NaturalShape tyre validation</h1>
<p>Front left and rear left · {speed:g} km/h · {timestamp}</p>
<p>Setup <code>{escape(setup.name)}</code><br>SHA-256 <code>{setup_hash}</code></p>
<p><strong>{escape(test_status)}</strong></p>
<nav aria-label="Report sections">{nav}</nav></header>
{body}
</body></html>"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--setup", type=Path, default=ROOT / "setup_01.json")
    parser.add_argument("--speed-kph", type=float, default=100.0)
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "tyre_validation")
    parser.add_argument("--offline", action="store_true", help="Use cached Cargo dependencies")
    parser.add_argument("--skip-tests", action="store_true", help="Run all plot sweeps without the Cargo test suite")
    args = parser.parse_args()
    if not math.isfinite(args.speed_kph) or args.speed_kph <= 0:
        parser.error("--speed-kph must be positive and finite")
    setup = args.setup.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    flags = ["--offline"] if args.offline else []
    collect(setup, args.speed_kph, output, flags)
    log = output / "cargo_test.log"
    exit_code = None if args.skip_tests else cargo(["test", *flags, "--release", "--all-targets"], log)
    html = report(setup, args.speed_kph, output, log, exit_code)
    path = output / "tyre_validation_report.html"
    path.write_text(html, encoding="utf-8")
    print(f"Wrote {path}", flush=True)
    return exit_code or 0


if __name__ == "__main__":
    raise SystemExit(main())
