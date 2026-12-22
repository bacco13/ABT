"""Check actual brush quadrature and free rolling, and print the stiffness sweep."""
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

folder = Path(sys.argv[1])
configurations = {
    "shoulder8x16": (8, 16, 0.65),
    "shoulder16x16": (16, 16, 0.65),
    "uniform16x16": (16, 16, 0.0),
    "reference32x60": (32, 60, 0.0),
}
loads = [1000, 2000, 3000, 4000, 5000, 6000, 7000, 7500, 8000, 8500, 9000, 9500, 10000]
summary = {}
for name, (rows, intervals, s) in configurations.items():
    groups = defaultdict(list)
    with (folder / (name + ".csv")).open() as f:
        for row in csv.DictReader(f):
            if row["case"] == "both":
                groups[(row["axle"], float(row["fz_N"]), float(row["camber_deg"]))].append(row)
    expected = {(axle, float(fz), gamma) for axle in ("front", "rear") for fz in loads for gamma in (-0.25, 0.25)}
    assert groups.keys() == expected, (name, "missing/extra cases", expected-groups.keys(), groups.keys()-expected)
    worst_fx = worst_fz = worst_sym = 0.0
    for (axle, fz, gamma), case in groups.items():
        ribs = defaultdict(list)
        for p in case:
            ribs[float(p["y_m"])].append(p)
        assert len(ribs) == rows, (name, axle, fz, gamma, len(ribs))
        widths = []
        for rib in sorted(ribs):
            panels = ribs[rib]
            assert len(panels) == intervals, (name, axle, fz, gamma, len(panels))
            dx = [float(p["dx_m"]) for p in panels]
            assert max(dx) - min(dx) < 1e-10, (name, "longitudinal not uniform")
            widths.append(float(panels[0]["dy_m"]))
        assert all(w > 0 for w in widths)
        assert max(abs(a-b) for a,b in zip(widths, reversed(widths))) < 1e-9
        expected_edges = [(1-s)*i/rows+s*(1-math.cos(math.pi*i/rows))/2 for i in range(rows+1)]
        assert max(abs(w/sum(widths)-(b-a)) for w,a,b in zip(widths, expected_edges, expected_edges[1:])) < 1e-8, (name, "unexpected rib widths")
        integrated_fz = sum(float(p["p_Pa"])*float(p["dx_m"])*float(p["dy_m"]) for p in case)
        worst_fz = max(worst_fz, abs(integrated_fz-fz))
        fx = abs(float(case[0]["fx_N"]))
        worst_fx = max(worst_fx, fx)
        assert fx < 0.1 and abs(integrated_fz-fz) < 1e-6*fz
    for axle in ("front", "rear"):
        for fz in loads:
            plus = float(groups[(axle,fz, 0.25)][0]["fy_N"])
            minus = float(groups[(axle,fz,-0.25)][0]["fy_N"])
            worst_sym = max(worst_sym, abs(plus+minus))
            summary[(name,axle,fz)] = (plus-minus)/0.5
    assert worst_sym < 0.1, (name, "camber parity", worst_sym)
    print(f"{name}: {len(groups)} converged cases, max Fx={worst_fx:.6g} N, max Fz error={worst_fz:.6g} N, max camber parity error={worst_sym:.6g} N")
with (folder/"stiffness.csv").open("w") as f:
    writer=csv.writer(f)
    writer.writerow(["axle","Fz_N",*configurations])
    print("axle,Fz_N,"+",".join(configurations))
    for axle in ("front","rear"):
        for fz in loads:
            row=[axle,fz,*[round(summary[(name,axle,fz)],3) for name in configurations]]
            writer.writerow(row)
            print(",".join(map(str,row)))
