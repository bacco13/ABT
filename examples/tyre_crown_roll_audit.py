"""Measure normal-load crown roll and suppress that mode in a paired shell solve."""

import argparse
import csv
from pathlib import Path

import numpy as np

from koutny_shell_contact import Meridian
from tyre_finite_geometry_radius import FiniteContact, HEIGHT_SCALE


def roll_map(shell):
    """Map modal displacements to the small rigid rotation of a meridian."""
    meridian = shell.geometry
    centre = len(meridian.inflated) // 2
    belt = slice(centre - meridian.shoulder, centre + meridian.shoulder + 1)
    radius, y = meridian.inflated[belt].T
    z = -radius
    widths = np.diff(y)
    weights = 0.5 * (np.r_[0.0, widths] + np.r_[widths, 0.0])
    y = y - np.average(y, weights=weights)
    z = z - np.average(z, weights=weights)
    inertia = weights @ (y * y + z * z)
    rotation = -(weights * y)[None, :, None] * shell.maps[:, belt, 0]
    rotation -= (weights * z)[None, :, None] * shell.maps[:, belt, 1]
    return rotation.sum(axis=1) / inertia


def crown_angle_rows(shell, modal_rotation, force, stations):
    """Use the free solution's longitudinal normal reaction as averaging weights."""
    azimuth = np.linspace(0.0, 0.55, stations)
    longitudinal = force.reshape(-1, stations).sum(axis=0)
    harmonics = np.cos(azimuth[:, None] * np.arange(len(modal_rotation)))
    weighted = np.average(harmonics, weights=longitudinal, axis=0)
    footprint = np.r_[(modal_rotation * weighted[:, None]).ravel(), 0.0]
    midspan = np.r_[modal_rotation.ravel(), 0.0]
    return footprint, midspan


def check_contact(shell, state, reaction, fz, stations):
    height = shell.radius - HEIGHT_SCALE * state[-1]
    gap = shell.gap + shell.contact @ state[:-1] - HEIGHT_SCALE * state[-1]
    assert abs(reaction.sum() - fz) < 4.0
    assert gap.min() >= -4.1e-6
    assert np.max(np.abs(gap[reaction > 0.5])) < 8.1e-6
    meridian = shell.geometry
    centre = len(meridian.inflated) // 2
    first = centre if shell.lateral_symmetry else 1
    nodes = np.arange(first, len(meridian.inflated) - 1)
    azimuth = np.linspace(0.0, 0.55, stations)
    section = np.stack([shell.section(state, phi)[nodes] for phi in azimuth], axis=1)
    tread = meridian.tread * (np.abs(nodes - centre) <= meridian.shoulder)
    y = section[..., 1]
    z = section[..., 2] - tread[:, None] * np.cos(azimuth)
    sine, cosine = np.sin(shell.camber), np.cos(shell.camber)
    assert np.max(np.abs((height + cosine * z + sine * y).ravel() - gap)) < 1e-10
    mx = 0.0 if shell.lateral_symmetry else (cosine * y - sine * z).ravel() @ reaction
    return height, mx, float(reaction.sum() - fz), gap.min()


def write_section(writer, shell, tag, fz, kind, height, state=None):
    meridian = shell.geometry
    if state is None:
        radius, y = meridian.inflated.T
        z = -radius
    else:
        _, y, z = shell.section(state, 0.0).T
    nodes = np.arange(len(z))
    belt = np.abs(nodes - len(z) // 2) <= meridian.shoulder
    sine, cosine = np.sin(shell.camber), np.cos(shell.camber)
    z_outer = z - belt * meridian.tread
    for node in nodes:
        writer.writerow([*tag, fz, kind, node, int(belt[node]),
                         cosine * y[node] - sine * z[node],
                         height + sine * y[node] + cosine * z[node],
                         cosine * y[node] - sine * z_outer[node],
                         height + sine * y[node] + cosine * z_outer[node]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridian", type=Path)
    parser.add_argument("--axle", choices=("front", "rear"), required=True)
    parser.add_argument("--mesh", choices=("standard", "fine"), required=True)
    parser.add_argument("--camber", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--loads", nargs="+", type=float, default=[6000, 8000])
    args = parser.parse_args()
    modes, stations, quadrature = (32, 41, 160) if args.mesh == "standard" else (48, 51, 224)
    meridian = Meridian.read(args.meridian)
    shell = FiniteContact(meridian, modes, stations, quadrature, np.deg2rad(args.camber))
    modal_rotation = roll_map(shell)
    tag = (args.axle, args.mesh, args.camber)
    previous = None
    previous_locked = None
    with args.output.with_suffix(".csv").open("w") as out, args.output.with_suffix(".profiles.csv").open("w") as sections:
        writer = csv.writer(out)
        profile = csv.writer(sections)
        writer.writerow(["axle", "mesh", "camber_deg", "fz_n", "kind", "h_m",
                         "road_mx_nm", "roll_deg", "midspan_deg", "load_error_n",
                         "min_gap_m"])
        profile.writerow(["axle", "mesh", "camber_deg", "fz_n", "kind", "node", "belt",
                          "y_m", "z_m", "outer_y_m", "outer_z_m"])
        for fz in args.loads:
            x, reaction, _ = shell.finite(fz, previous)
            previous = (x, reaction)
            averaged, midpoint = crown_angle_rows(shell, modal_rotation, reaction, stations)
            h, mx, error, gap = check_contact(shell, x, reaction, fz, stations)
            writer.writerow([*tag, fz, "free", h, mx, np.rad2deg(averaged @ x),
                             np.rad2deg(midpoint @ x), error, gap])
            write_section(profile, shell, tag, fz, "free", h, x)
            write_section(profile, shell, tag, fz, "inflated", h)
            out.flush()
            sections.flush()
            if args.camber == 0.0:
                assert abs(averaged @ x) < 1e-12
                continue
            direction = averaged / np.linalg.norm(averaged)
            locked, locked_force, _ = shell.finite(
                fz, previous if previous_locked is None else previous_locked,
                locked_direction=direction,
            )
            previous_locked = (locked, locked_force)
            assert abs(averaged @ locked) < 1e-12
            height, mx, error, gap = check_contact(shell, locked, locked_force, fz, stations)
            writer.writerow([*tag, fz, "locked", height, mx, np.rad2deg(averaged @ locked),
                             np.rad2deg(midpoint @ locked), error, gap])
            write_section(profile, shell, tag, fz, "locked", height, locked)
            out.flush()
            sections.flush()


if __name__ == "__main__":
    main()
