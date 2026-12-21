"""Audit vertical stiffness of the construction shell on a flat road.

The loaded radius is the hub height at the contact reaction, relative to the
geometric unloaded crown radius. This is a static reference, independent of
the production spring/damper. It uses neither a force fit nor a pressure fit.
"""
import argparse
import csv
from dataclasses import replace
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from koutny_multirib_reference import active_contact
from koutny_shell_contact import Meridian, ShellContact


def sealed_air(meridian, polytropic_index):
    """Add the sealed-air rank-one stiffness per radian to the n=0 tangent."""
    r, y = meridian.inflated.T
    r2_mean = (r[:-1] ** 2 + r[:-1] * r[1:] + r[1:] ** 2) / 3
    volume_term = r2_mean - r[0] ** 2
    dy = np.diff(y)
    volume = np.pi * (dy @ volume_term)
    gradient = np.zeros_like(meridian.inflated)
    gradient[:-1, 0] += np.pi * dy * (2 * r[:-1] + r[1:]) / 3
    gradient[1:, 0] += np.pi * dy * (r[:-1] + 2 * r[1:]) / 3
    gradient[:-1, 1] -= np.pi * volume_term
    gradient[1:, 1] += np.pi * volume_term
    g = gradient[1:-1].ravel()
    pressure_absolute = meridian.pressure + 101325.0
    tangent = meridian.tangent + (
        polytropic_index * pressure_absolute / (2 * np.pi * volume) * np.outer(g, g)
    )
    return replace(meridian, tangent=tangent)


def sweep(meridian, load_values, modes, stations, belt_flexure):
    shell = ShellContact(meridian, modes, stations, 0.55, belt_flexure=belt_flexure)
    _, _, gap, area, compliance = shell.normal_system(0)
    r_unloaded = meridian.inflated[len(meridian.inflated) // 2, 0] + meridian.tread
    datum = r_unloaded - np.max(shell.radius)
    flat_gap = gap.ravel()
    for load in load_values:
        reaction, approach, residual = active_contact(compliance, flat_gap, load)
        inside = reaction > 1e-7
        grid_contact = inside.reshape(gap.shape)
        if (
            abs(reaction.sum() - load) > 1e-6
            or residual.min() < -1e-9
            or np.max(np.abs(residual[inside])) > 1e-8
            or np.any(grid_contact[:, [0, -1]])
        ):
            raise ArithmeticError("contact equilibrium failed")
        active = compliance[np.ix_(inside, inside)]
        tangent = cho_solve(cho_factor(active), np.ones(active.shape[0])).sum()
        support = area[grid_contact].sum()
        compression = approach + datum
        yield load, compression, r_unloaded - compression, tangent, load / support, support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exporter", type=Path)
    parser.add_argument("setup", type=Path)
    parser.add_argument("working_directory", type=Path)
    parser.add_argument("--modes", type=int, default=128)
    parser.add_argument("--stations", type=int, default=81)
    args = parser.parse_args()
    args.working_directory.mkdir(parents=True, exist_ok=True)
    writer = csv.writer(sys.stdout)
    writer.writerow(
        ["axle", "psi", "case", "fz_n", "compression_m", "r_loaded_m", "kz_n_m", "mean_pa", "area_m2"]
    )
    for corner, axle in (("fl", "front"), ("rl", "rear")):
        for psi in (20, 25, 30):
            path = args.working_directory / f"meridian_{axle}_{psi}.csv"
            with path.open("w") as output:
                subprocess.run(
                    [args.exporter.resolve(), str(psi), args.setup, "--corner", corner],
                    stdout=output,
                    check=True,
                )
            reference = Meridian.read(path)
            variants = [("full", reference, 1.0)]
            if psi == 25:
                variants.extend(
                    [
                        ("no_belt_hoop_twist_D", reference, 0.0),
                        ("sealed_air", sealed_air(reference, 1.4), 1.0),
                    ]
                )
            for label, meridian, flexure in variants:
                for row in sweep(meridian, range(2000, 10001, 500), args.modes, args.stations, flexure):
                    writer.writerow((axle, psi, label, *row))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
