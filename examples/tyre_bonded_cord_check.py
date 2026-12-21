"""Trace loaded casing cords in the existing bonded normal shell reference."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from koutny_multirib_reference import active_contact
from koutny_shell_contact import Meridian, ShellContact, average_projection, modal_stiffness


def reconstructed_modes(meridian, shell, modes, load_fields):
    """Recover symmetric modal nodal displacements from normal cell loads."""
    centre = len(meridian.inflated) // 2
    first = centre - meridian.shoulder
    strips, stations, cases = load_fields.shape
    centre_forces = np.zeros((len(meridian.inflated) - 2, 3, cases))
    rhat = np.zeros((modes + 1, len(meridian.inflated), 3, cases))
    # Use the same angular cell average and midpoint strip projection as
    # ShellContact.normal_system, including both radial and azimuthal load.
    normal = np.stack([np.cos(shell.phi), np.sin(shell.phi), np.zeros(stations)], axis=1)
    normal_displacement = np.zeros_like(load_fields)
    for n in range(modes + 1):
        phase = np.exp(1j * n * shell.phi)
        projection = (phase[:, None] * (normal @ average_projection(n, shell.delta))).real
        strip_modes = np.einsum("ipc,pj->ijc", load_fields, projection)
        centre_forces.fill(0)
        start = first - 1
        centre_forces[start:start + strips] += 0.5 * strip_modes
        centre_forces[start + 1:start + strips + 1] += 0.5 * strip_modes
        if n == 0:
            force = centre_forces[:, :2].reshape(-1, cases)
            solved = cho_solve(cho_factor(meridian.tangent), force)
            rhat[n, 1:-1, :2] = solved.reshape(-1, 2, cases) / (2 * np.pi)
        else:
            force = centre_forces.reshape(-1, cases)
            solved = cho_solve(cho_factor(modal_stiffness(meridian, n)), force)
            rhat[n, 1:-1] = solved.reshape(-1, 3, cases) / np.pi
        displacement = 0.5 * (
            rhat[n, first:first + strips] + rhat[n, first + 1:first + strips + 1]
        )
        normal_displacement += np.einsum("ijc,pj->ipc", displacement, projection)
    return rhat, normal_displacement


def move_nodes(rhat, reference, angle):
    """Place samples in Cartesian coordinates at their material azimuth."""
    angles = np.arange(len(rhat))[:, None] * angle
    c, s = np.cos(angles), np.sin(angles)
    radial = reference[:, 0] + (rhat[:, :, 0] * c).sum(axis=0)
    lateral = reference[:, 1] + (rhat[:, :, 1] * c).sum(axis=0)
    azimuthal = -(rhat[:, :, 2] * s).sum(axis=0)
    sin, cos = np.sin(angle), np.cos(angle)
    return np.stack([radial * sin + azimuthal * cos, lateral, -radial * cos + azimuthal * sin], axis=1)


def cord_path(mould, inflated, modes, angle, beta, subdivisions=24):
    """Track the same material cord in the mould, inflated and loaded shapes."""
    fraction = np.arange(subdivisions) / subdivisions
    w = np.r_[np.tile(fraction, len(mould) - 1), 1.0]
    i = np.r_[np.repeat(np.arange(len(mould) - 1), subdivisions), len(mould) - 2]
    reference = mould[i] + w[:, None] * (mould[i + 1] - mould[i])
    points = inflated[i] + w[:, None] * (inflated[i + 1] - inflated[i])
    displacements = modes[:, i] + w[None, :, None] * (modes[:, i + 1] - modes[:, i])
    ds = np.linalg.norm(np.diff(reference, axis=0), axis=1)
    r0, r1 = reference[:-1, 0], reference[1:, 0]
    # Integral of 1/r along a linearly interpolated meridian segment.
    relative = (r1 - r0) / r0
    inverse_r = np.divide(np.log1p(relative), relative, out=np.ones_like(relative),
                          where=relative != 0.0) / r0
    turn = ds * inverse_r / np.tan(beta)
    phi = angle + np.r_[0.0, np.cumsum(turn)]
    loaded = move_nodes(displacements, points, phi)
    zero = np.zeros_like(displacements[:1])
    unloaded = move_nodes(zero, points, phi)
    moulded = move_nodes(zero, reference, phi)
    return [np.linalg.norm(np.diff(x, axis=0), axis=1).sum() for x in (moulded, unloaded, loaded)]


def run(meridian, modes, stations):
    shell = ShellContact(meridian, modes, stations, 0.55)
    _, _, gap, _, compliance = shell.normal_system(0)
    forces = [4000, 6000, 8000]
    reactions, depth = [], []
    for fz in forces:
        reaction, approach, residual = active_contact(compliance, gap.ravel(), fz)
        cells = reaction.reshape(gap.shape)
        cells = 0.5 * (cells + cells[:, ::-1])
        assert abs(cells.sum() - fz) < 1e-6 and cells.min() >= -1e-8
        assert residual.min() >= -1e-9 and np.any(cells > 0)
        reactions.append(cells)
        depth.append(approach + meridian.inflated[:, 0].max() + meridian.tread - shell.radius.max())
    load_fields = np.stack(reactions, axis=-1)
    coeff, normal_u = reconstructed_modes(meridian, shell, modes, load_fields)
    check = compliance @ load_fields.reshape(-1, len(forces))
    np.testing.assert_allclose(normal_u.reshape(check.shape), check, atol=1e-10, rtol=0)
    return forces, depth, coeff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridians", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--front-meridian", default="meridian_front_25.csv")
    parser.add_argument("--modes", type=int, default=96)
    parser.add_argument("--stations", type=int, default=81)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "bonded_cord.csv").open("w") as result, (args.output / "bonded_profiles.csv").open("w") as shapes:
        writer = csv.writer(result)
        writer.writerow(["axle", "fz_n", "approach_m", "edge_phi_deg", "cord_deg", "mould_length_m",
                         "unloaded_length_m", "loaded_length_m", "length_change", "length_change_from_mould",
                         "edge_displacement_y_m", "edge_displacement_r_m",
                         "belt_angle_change_deg"])
        shape = csv.writer(shapes)
        shape.writerow(["axle", "fz_n", "y_m", "radius_m"])
        for axle, file in (("front", args.front_meridian), ("rear", "meridian_rear_25.csv")):
            m = Meridian.read(args.meridians / file)
            n0 = len(m.inflated) // 2
            edge = n0 + m.shoulder
            forces, depth, coeff = run(m, args.modes, args.stations)
            for j, load in enumerate(forces):
                modes = coeff[:, :, :, j]
                loaded_mid = move_nodes(modes, m.inflated, 0.0)
                for p in loaded_mid[n0:]:
                    shape.writerow((axle, load, p[1], -p[2]))
                shift_y = loaded_mid[edge, 1] - m.inflated[edge, 1]
                shift_r = -loaded_mid[edge, 2] - m.inflated[edge, 0]
                belt_dr, belt_dy = m.inflated[edge - 1] - m.inflated[edge]
                loaded_belt = loaded_mid[edge - 1] - loaded_mid[edge]
                angle_change = np.arctan2(loaded_belt[1], -loaded_belt[2]) - np.arctan2(belt_dy, belt_dr)
                for angle_deg in range(0, 181, 5):
                    for beta in (50, -50):
                        mould, initial, loaded = cord_path(
                            m.mould[edge:], m.inflated[edge:], modes[:, edge:],
                            np.deg2rad(angle_deg), np.deg2rad(beta),
                        )
                        writer.writerow((axle, load, depth[j], angle_deg, beta, mould, initial, loaded,
                                         loaded / initial - 1, loaded / mould - 1,
                                         shift_y, shift_r, np.rad2deg(angle_change)))


if __name__ == "__main__":
    main()
