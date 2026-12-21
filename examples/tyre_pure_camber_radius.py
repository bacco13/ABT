"""Boundaries and hub-height budget of the pure-camber normal shell."""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar

from koutny_shell_contact import Meridian
from tyre_finite_geometry_radius import FiniteContact, HEIGHT_SCALE


def rigid_support(meridian, angle):
    """Continuous tread estimate and exact support of the contact mesh."""
    mid = len(meridian.inflated) // 2
    rows = slice(mid - meridian.shoulder, mid + meridian.shoulder + 1)
    r, y = meridian.inflated[rows].T
    r = r + meridian.tread
    crown = PchipInterpolator(y, r, extrapolate=False)
    cosine, sine = np.cos(angle), np.sin(angle)
    height = r * cosine - y * sine
    node = int(height.argmax())
    optimum = minimize_scalar(
        lambda at: -(crown(at) * cosine - at * sine),
        bounds=(y[max(0, node - 1)], y[min(len(y) - 1, node + 1)]),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return r[mid - rows.start], y[node], height[node], optimum.x, -optimum.fun


def solve(meridian, shell, fz, previous, stations):
    x, reaction, _ = shell.finite(fz, previous)
    h = shell.radius - HEIGHT_SCALE * x[-1]
    matrix_gap = shell.gap + shell.contact @ x[:-1] - HEIGHT_SCALE * x[-1]

    # Independently rotate the actual Cartesian coordinates, including the
    # radial tread offset, to verify the road-normal gap used in the solve.
    mid = len(meridian.inflated) // 2
    start = mid if shell.lateral_symmetry else 1
    nodes = np.arange(start, len(meridian.inflated) - 1)
    tread = meridian.tread * (np.abs(nodes - mid) <= meridian.shoulder)
    phi = np.linspace(0.0, 0.55, stations)
    points = np.stack([shell.section(x, a)[nodes] for a in phi], axis=1)
    z = points[..., 2] - tread[:, None] * np.cos(phi)
    y = points[..., 1]
    c, s = np.cos(shell.camber), np.sin(shell.camber)
    gap = (h + c * z + s * y).ravel()
    rotation_error = float(np.max(np.abs(gap - matrix_gap)))
    assert rotation_error < 1e-10
    load_error = float(abs(np.sum(reaction) - fz))
    assert load_error < 4.0 and gap.min() >= -4.1e-6
    support = reaction > 0.5
    assert np.max(np.abs(gap[support])) < 8.1e-6

    dense_gap, _ = shell.clearance(x)
    y_road = (c * y - s * z).ravel()
    y_tyre = y.ravel()
    # For an upright half-meridian mesh the mirrored loads cancel instead.
    centre_y = 0.0 if shell.lateral_symmetry else float(y_road @ reaction / reaction.sum())
    centre_y_tyre = 0.0 if shell.lateral_symmetry else float(y_tyre @ reaction / reaction.sum())
    return h, centre_y, centre_y_tyre, load_error, rotation_error, -dense_gap, (x, reaction)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridian", type=Path)
    parser.add_argument("--axle", choices=("front", "rear"), default="front")
    parser.add_argument("--camber", type=float, default=0.0)
    parser.add_argument("--modes", type=int, default=32)
    parser.add_argument("--stations", type=int, default=41)
    parser.add_argument("--quadrature", type=int, default=160)
    parser.add_argument("--loads", nargs="+", type=float, default=[4000, 6000, 8000])
    args = parser.parse_args()
    angle = np.deg2rad(args.camber)
    meridian = Meridian.read(args.meridian)
    radius, node_y, mesh_touch, y, touch = rigid_support(meridian, angle)
    shell = FiniteContact(meridian, args.modes, args.stations, args.quadrature, angle)
    writer = csv.writer(sys.stdout)
    writer.writerow(["axle", "psi", "gamma_deg", "fz_n", "r0_m", "projection_m", "node_y_m",
                     "mesh_touch_m", "touch_y_m", "touch_m", "h_m", "compression_m",
                     "cp_y_road_m", "cp_y_tyre_m", "load_error_n", "gap_rotation_error_m",
                     "max_overlap_m"])
    previous = None
    for fz in args.loads:
        height, cp_y, cp_y_tyre, load_error, rotation_error, overlap, previous = solve(
            meridian, shell, fz, previous, args.stations
        )
        writer.writerow([args.axle, meridian.pressure / 6894.757293168, args.camber, fz, radius,
                         radius * np.cos(angle), node_y, mesh_touch, y, touch, height,
                         mesh_touch - height, cp_y, cp_y_tyre, load_error, rotation_error, overlap])
        sys.stdout.flush()


if __name__ == "__main__":
    main()
