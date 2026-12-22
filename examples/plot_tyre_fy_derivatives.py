"""Plot equilibrium dFy/dalpha from implicit AD and central differences.

Run from the project root:
  python3 examples/plot_tyre_fy_derivatives.py
  python3 examples/plot_tyre_fy_derivatives.py --pressure-psi 25

The plot uses only Python's standard library and is written as a standalone
SVG. Rust/Cargo builds and runs the derivative sweep.
"""
import argparse
import csv
import html
import io
import math
from pathlib import Path
import subprocess
import sys


LOADS = [2000, 4000, 6000, 8000]
COLORS = {"AutoDiff": "#1769e0", "Finite Difference": "#d62728"}
WIDTH, HEIGHT = 1200, 860
PANEL_W, PANEL_H = 530, 345
MARGIN_X, MARGIN_Y = 85, 105
GAP_X, GAP_Y = 45, 55


def nice_ticks(low, high, count=6):
    span = max(high - low, 1.0)
    raw = span / max(count - 1, 1)
    power = 10 ** math.floor(math.log10(raw))
    ratio = raw / power
    step = (1 if ratio <= 1 else 2 if ratio <= 2 else 5 if ratio <= 5 else 10) * power
    first = math.ceil(low / step) * step
    ticks = []
    value = first
    while value <= high + step * 1e-9:
        ticks.append(value)
        value += step
    return ticks


def fmt(value):
    return f"{value:.0f}" if abs(value) >= 100 else f"{value:.1f}"


def make_panel(rows, load, index):
    col, row = index % 2, index // 2
    left = MARGIN_X + col * (PANEL_W + GAP_X)
    top = MARGIN_Y + row * (PANEL_H + GAP_Y)
    plot_left, plot_top = left + 65, top + 32
    plot_w, plot_h = PANEL_W - 85, PANEL_H - 85
    points = sorted(
        (r for r in rows if float(r["load_N"]) == load and r["status"] == "ok"),
        key=lambda r: float(r["alpha_deg"]),
    )
    ys = [float(r[field]) for r in points for field in ("autodiff_N_per_deg", "finite_difference_N_per_deg")]
    if not points or not all(math.isfinite(y) for y in ys):
        raise ValueError(f"No finite derivative data for {load:g} N")
    ylo, yhi = min(ys), max(ys)
    pad = max((yhi - ylo) * 0.08, 50.0)
    ylo, yhi = ylo - pad, yhi + pad
    xlo = min(float(r["alpha_deg"]) for r in points)
    xhi = max(float(r["alpha_deg"]) for r in points)
    sx = lambda x: plot_left + (x - xlo) / (xhi - xlo) * plot_w
    sy = lambda y: plot_top + (yhi - y) / (yhi - ylo) * plot_h
    out = [f'<g font-family="sans-serif" fill="#222"><text x="{left + PANEL_W/2}" y="{top+18}" text-anchor="middle" font-size="17">Fz = {load} N</text>']
    for tick in nice_ticks(xlo, xhi, 7):
        x = sx(tick)
        out.append(f'<line x1="{x:.2f}" y1="{plot_top}" x2="{x:.2f}" y2="{plot_top+plot_h}" stroke="#e5e7eb"/><text x="{x:.2f}" y="{plot_top+plot_h+20}" text-anchor="middle" font-size="12">{fmt(tick)}</text>')
    for tick in nice_ticks(ylo, yhi, 6):
        y = sy(tick)
        out.append(f'<line x1="{plot_left}" y1="{y:.2f}" x2="{plot_left+plot_w}" y2="{y:.2f}" stroke="#e5e7eb"/><text x="{plot_left-8}" y="{y+4:.2f}" text-anchor="end" font-size="12">{fmt(tick)}</text>')
    out.append(f'<rect x="{plot_left}" y="{plot_top}" width="{plot_w}" height="{plot_h}" fill="none" stroke="#333"/>')
    for field, label in (("autodiff_N_per_deg", "AutoDiff"), ("finite_difference_N_per_deg", "Finite Difference")):
        path = " ".join((f'{sx(float(r["alpha_deg"])):.2f},{sy(float(r[field])):.2f}' for r in points))
        dash = ' stroke-dasharray="7 4"' if label == "Finite Difference" else ""
        out.append(f'<polyline points="{path}" fill="none" stroke="{COLORS[label]}" stroke-width="2.2"{dash}/>')
    out.append(f'<text x="{plot_left+plot_w/2}" y="{top+PANEL_H-4}" text-anchor="middle" font-size="13">Slip angle α [deg]</text>')
    out.append(f'<text x="{left+13}" y="{plot_top+plot_h/2}" text-anchor="middle" transform="rotate(-90 {left+13} {plot_top+plot_h/2})" font-size="13">dFy/dα [N/deg]</text></g>')
    return "\n".join(out)


def render_svg(rows, pressure_label):
    header = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}">',
              '<rect width="100%" height="100%" fill="white"/>',
              f'<text x="{WIDTH/2}" y="32" text-anchor="middle" font-family="sans-serif" font-size="21" fill="#222">Equilibrium tyre dFy/dα at 30 m/s — {html.escape(pressure_label)}</text>']
    for i, load in enumerate(LOADS):
        header.append(make_panel(rows, load, i))
    header.extend(['<g font-family="sans-serif" font-size="14"><line x1="455" y1="65" x2="490" y2="65" stroke="#1769e0" stroke-width="3"/><text x="498" y="70">AutoDiff</text><line x1="625" y1="65" x2="660" y2="65" stroke="#d62728" stroke-width="3" stroke-dasharray="7 4"/><text x="668" y="70">Finite Difference</text></g>', '</svg>'])
    return "\n".join(header)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--setup", default="setup_01.json", help="setup JSON path relative to the project root")
    parser.add_argument("--pressure-psi", type=float, help="override front-left inflation pressure")
    parser.add_argument("--output", default="results/tyre_fy_derivatives.svg", help="SVG output path")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent.parent
    command = ["cargo", "run", "--offline", "--release", "--example", "tyre_fy_derivatives", "--", args.setup]
    if args.pressure_psi is not None:
        command.append(str(args.pressure_psi))
    print("Running:", " ".join(command), file=sys.stderr)
    result = subprocess.run(command, cwd=root, text=True, stdout=subprocess.PIPE, check=True)
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    expected = 101 * len(LOADS)
    if len(rows) != expected:
        raise ValueError(f"Expected {expected} points, got {len(rows)}")
    output = Path(args.output)
    if not output.is_absolute():
        output = root / output
    if output.suffix.lower() != ".svg":
        output = output.with_suffix(".svg")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(render_svg(rows, f"{args.pressure_psi:g} psi override" if args.pressure_psi is not None else "setup pressure"), encoding="utf8")
    csv_path = output.with_suffix(".csv")
    csv_path.write_text(result.stdout, encoding="utf8")
    failures = sum(r["status"] != "ok" for r in rows)
    print(f"Wrote {output} and {csv_path}; {failures} failed points of {len(rows)}")
    if failures:
        print("Failed points are omitted; inspect CSV status and Rust stderr.", file=sys.stderr)


if __name__ == "__main__":
    main()
