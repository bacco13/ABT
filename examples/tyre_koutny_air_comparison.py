"""Evaluate identical cavity sectors with §5.1 and §5.2 equator shapes."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

from koutny_radial_reference import free_arc
from koutny_shell_contact import Meridian
from tyre_air_work import Cavity, Equator, air_work, quadrature


def pneumatic_coefficients(cavity, pressure):
    step = 0.0001
    lo, mid, hi = cavity.section(-step), cavity.volume0, cavity.section(step)
    tension = pressure * (hi - lo) / (4 * np.pi * step)
    support = -pressure * (lo + hi - 2 * mid) / (2 * np.pi * cavity.radius * step**2)
    return tension, support


def free_arc_volume(cavity, approach, tension, support, order):
    """Pneumatically supported §5.2 arc with zero circumferential foundation."""
    radius = cavity.radius
    h = radius - approach
    theta, length, residual, radius_at = free_arc(radius, approach, tension, support, 0.0)
    assert abs(residual) < 1e-9
    check = np.linspace(0, theta, 101)
    np.testing.assert_array_less(-1e-9, h + radius_at(check) * np.cos(check))
    points, weights = quadrature(order)
    free = radius_at(0.5 * theta * (1 + points))
    flat = -h / np.cos(theta + 0.5 * (np.pi - theta) * (1 + points))
    volumes = np.array([cavity.section(r - radius) for r in np.r_[free, flat]])
    angular_weights = np.r_[theta * weights, (np.pi - theta) * weights] / (2 * np.pi)
    return angular_weights @ volumes, length


def response(cavity, geometry, gauge, approach, eps):
    volumes = np.array([geometry(approach + i * eps)[0] for i in range(-2, 3)])
    w = air_work(volumes, cavity.volume0, gauge)
    force = (w[0] - 8 * w[1] + 8 * w[3] - w[4]) / (12 * eps)
    stiffness = (-w[0] + 16 * w[1] - 30 * w[2] + 16 * w[3] - w[4]) / (12 * eps**2)
    return force, stiffness, volumes[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridians", type=Path)
    parser.add_argument("--pressure-kpa", type=float, default=200.0)
    parser.add_argument("--step", type=float, default=0.00012)
    parser.add_argument("--order", type=int, default=16)
    args = parser.parse_args()
    gauge = 1000 * args.pressure_kpa
    writer = csv.writer(sys.stdout)
    writer.writerow(
        ["axle", "method", "psi_geometry", "pressure_pa", "fz_n", "approach_m", "kz_n_m",
         "chord_m", "volume_loss_m3", "tension_n", "radial_support_n_m2"]
    )
    for axle in ("front", "rear"):
        # Both closures use the same near-200 kPa inflated reference geometry.
        meridian = Meridian.read(args.meridians / f"meridian_{axle}_30.csv")
        cavity = Cavity(meridian, 64, "volume_stationary")
        tension, support = pneumatic_coefficients(cavity, gauge)

        def prescribed(approach):
            flat_length = 2 * Equator.compress(cavity.radius, approach, 0.45 * cavity.radius).half_chord
            return cavity.volume(approach, 0.45, args.order), flat_length

        def solved(approach):
            return free_arc_volume(cavity, approach, tension, support, args.order)

        for name, geometry in (("four_arc", prescribed), ("free_arc", solved)):
            lower = 3 * args.step
            for load in sorted({*range(1000, 8001, 500), 5884}):
                def residual(approach):
                    return response(cavity, geometry, gauge, approach, args.step)[0] - load
                approach = brentq(residual, lower, 0.048, xtol=1e-10)
                force, stiffness, volume = response(cavity, geometry, gauge, approach, args.step)
                assert abs(force - load) < 1e-3 and stiffness > 0 and volume < cavity.volume0
                writer.writerow(
                    (axle, name, 30, gauge, load, approach, stiffness, geometry(approach)[1],
                     cavity.volume0 - volume, tension, support)
                )
                lower = approach
            sys.stdout.flush()


if __name__ == "__main__":
    main()
