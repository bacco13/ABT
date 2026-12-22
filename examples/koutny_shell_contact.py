"""Quasistatic normal-contact reference for a pressurised, reinforced belt and casing.

Run the tyre_contact_meridian Rust example for each reference pressure first.
Dependency: NumPy and SciPy. The active contact solve is a benchmark, not a
runtime tyre submodel.
"""
import argparse
import csv
import sys
from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from koutny_multirib_reference import active_contact


@dataclass
class Meridian:
    pressure: float
    tread: float
    shoulder: int
    omega: float
    mould: np.ndarray
    inflated: np.ndarray
    laminate: np.ndarray
    tangent: np.ndarray

    @classmethod
    def read(cls, path):
        rows = {}
        with open(path, newline="") as stream:
            for row in csv.reader(stream):
                rows.setdefault(row[0], []).append([float(value) for value in row[1:]])
        pressure, tread, shoulder, *spin = rows["meta"][0]
        omega = spin[0] if spin else 0.0
        laminate = np.asarray(rows["segment"])[:, 1:]
        if laminate.shape[1] == 5:
            if omega:
                raise ValueError("rotating contact requires reference areal density")
            laminate = np.pad(laminate, ((0, 0), (0, 1)))
        nodes = np.asarray(rows["node"])
        size = 2 * (len(nodes) - 2)
        tangent = np.zeros((size, size))
        for i, j, value in rows["tangent"]:
            tangent[int(i), int(j)] = value
        return cls(pressure, tread, int(shoulder), omega, nodes[:, 1:3], nodes[:, 3:5],
                   laminate, tangent)


def outer(v, w):
    return np.outer(v, w)


def cross(v, w):
    return outer(v, w) + outer(w, v)


def average_projection(n, delta):
    """Map [cos(phi), sin(phi), 1] to strip-averaged modal coordinates."""
    plus, zero, minus = np.sinc((n + np.array([1.0, 0.0, -1.0])) * delta / (2.0 * np.pi))
    a, b = (plus + minus) / 2.0, (plus - minus) / 2.0
    return np.array([[-a, 0.0, b], [-1j * b, 0.0, 1j * a], [0.0, zero, 0.0]])


def modal_stiffness(m, n, belt_flexure=1.0):
    """Tangent per radian in [radial, axial, circumferential] nodal coordinates.

    The real meridian modes are proportional to cos(n phi) and the
    circumferential mode to -sin(n phi).
    """
    count = len(m.inflated)
    k = np.zeros((3 * count, 3 * count))
    meridian_dofs = np.arange(3, 3 * (count - 1)).reshape(-1, 3)[:, :2].ravel()
    k[np.ix_(meridian_dofs, meridian_dofs)] = m.tangent

    r0, y0, v0, r1, y1, v1 = np.eye(6)
    dr, dy, dv = r1 - r0, y1 - y0, v1 - v0
    points = (0.5 - 0.5 / np.sqrt(3.0), 0.5 + 0.5 / np.sqrt(3.0))
    crown_start = count // 2 - m.shoulder
    crown_end = count // 2 + m.shoulder
    for i, ((ref_a, ref_b), (a, b), (hoop, meridian, coupling, shear, thick, density)) in enumerate(
        zip(zip(m.mould[:-1], m.mould[1:]), zip(m.inflated[:-1], m.inflated[1:]), m.laminate)
    ):
        flexure = belt_flexure if crown_start <= i < crown_end else 1.0
        delta = b - a
        d_r, d_y = delta
        ds = np.linalg.norm(delta)
        ds_ref = np.linalg.norm(ref_b - ref_a)
        r_ref = 0.5 * (ref_a[0] + ref_b[0])
        r = 0.5 * (a[0] + b[0])
        weight = r_ref * ds_ref
        tangent = delta / ds
        normal = np.array([tangent[1], -tangent[0]])
        s_strain = ds / ds_ref - 1.0
        hoop_strain = r / r_ref - 1.0
        hoop_force = hoop * hoop_strain + coupling * s_strain
        s_force = coupling * hoop_strain + meridian * s_strain

        dh0 = (r0 + r1) / (2.0 * r_ref)
        dhv = -n * (v0 + v1) / (2.0 * r_ref)
        dm = (tangent[0] * dr + tangent[1] * dy) / ds_ref
        # Add the change to the hoop material block already present in the
        # axisymmetric tangent. The phi displacement can relax hoop strain.
        local = weight * (hoop * (cross(dh0, dhv) + outer(dhv, dhv))
                          + coupling * cross(dm, dhv))
        # The sector uses midpoint hoop strain. The additional angular
        # variation of that strain is integrated over the linear strip.
        # The base meridian contribution at n = 0 is retained.
        local += weight * hoop / (12.0 * r_ref**2) * (
            outer(dr - n * dv, dr - n * dv) - outer(dr, dr)
        )
        local += (r_ref * s_force / ds) * outer(dv, dv)

        for xi in points:
            at_r = a[0] + xi * d_r
            rad = (1.0 - xi) * r0 + xi * r1
            axial = (1.0 - xi) * y0 + xi * y1
            azimuth = (1.0 - xi) * v0 + xi * v1
            # Cylindrical frame rotates with phi. This slope is zero for an
            # n=1 rigid lateral translation of a cylindrical section.
            angular_rad = n * rad - azimuth
            angular_axial = n * axial
            shear_strain = (dv / ds
                            + (n * (tangent[0] * rad + tangent[1] * axial)
                               - tangent[0] * azimuth) / at_r)
            curvature = n * (normal[0] * angular_rad + normal[1] * angular_axial) / at_r**2
            twist = 2.0 * (normal[0] * (n * dr - dv) + normal[1] * n * dy) / (ds * at_r)
            local += 0.5 * weight * (
                shear * outer(shear_strain, shear_strain)
                + flexure * thick**2 / 12.0 * (
                    hoop * outer(curvature, curvature) + shear * outer(twist, twist)
                )
            )
            local += 0.5 * ds_ref * hoop_force / at_r * (
                outer(angular_rad, angular_rad) + outer(angular_axial, angular_axial)
            )

            # Change of the second variation of -pV from circumferential
            # motion. The meridional part of -pV is already in m.tangent.
            swept_volume = (
                (outer(azimuth, azimuth) - n * cross(rad, azimuth)) * d_y
                - 0.5 * n * at_r * cross(azimuth, dy)
                - 0.5 * n * cross(at_r * dv - d_r * azimuth, axial)
            )
            local -= 0.5 * m.pressure * swept_volume

            # A stationary road-frame shape is traversed by the material.
            # Add the angular change of -omega²/2 * integral |dX/dphi|² dm.
            # The radial contribution for mode zero is already in m.tangent.
            radial_ref = (1.0 - xi) * ref_a[0] + xi * ref_b[0]
            angular_azimuth = rad - n * azimuth
            local -= 0.5 * m.omega**2 * density * radial_ref * ds_ref * (
                outer(angular_rad, angular_rad) + outer(angular_axial, angular_axial)
                + outer(angular_azimuth, angular_azimuth) - outer(rad, rad)
            )
        k[3 * i:3 * i + 6, 3 * i:3 * i + 6] += local

    return k[3:-3, 3:-3]


class ShellContact:
    def __init__(self, m, modes, stations, span, *, belt_flexure=1.0):
        centre = len(m.inflated) // 2
        first, last = centre - m.shoulder, centre + m.shoulder
        sides = m.inflated[first:last + 1]
        self.pos = (sides[1:] + sides[:-1]) * 0.5
        self.widths = np.diff(sides[:, 1])
        self.slopes = np.diff(sides[:, 0]) / self.widths
        self.radius = self.pos[:, 0] + m.tread
        self.phi = np.linspace(-span, span, stations)
        self.delta = self.phi[1] - self.phi[0]
        count = len(self.pos)
        samples = np.zeros((count * 3, (len(m.inflated) - 2) * 3))
        for i in range(count):
            j = i + first - 1  # first bead node is fixed and excluded
            samples[3 * i:3 * i + 3, 3 * j:3 * j + 6] = 0.5 * np.tile(np.eye(3), (1, 2))
        radial = (np.arange(samples.shape[1]) % 3) != 2
        zero = samples[:, radial] @ cho_solve(cho_factor(m.tangent), samples[:, radial].T)
        def project(compliance, n):
            proj = average_projection(n, self.delta)
            compliance = compliance.reshape(count, 3, count, 3)
            return np.einsum("ka,iajb,lb->ikjl", proj, compliance, proj.conj())

        spectrum = [project(zero, 0)]
        for n in range(1, modes + 1):
            try:
                compliance = samples @ cho_solve(cho_factor(modal_stiffness(m, n, belt_flexure)), samples.T)
            except np.linalg.LinAlgError as err:
                raise ValueError(f"unstable inflated shell tangent at mode {n}") from err
            spectrum.append(2.0 * project(compliance, n))
        delta = self.delta * np.arange(1 - stations, stations)
        angular = np.exp(1j * np.arange(modes + 1)[:, None] * delta[None, :])
        spectrum = np.asarray(spectrum).reshape(modes + 1, -1)
        kernels = (angular.T @ spectrum).real / (2.0 * np.pi)
        j = np.arange(stations)
        self.kernel = kernels.reshape(len(delta), count, 3, count, 3)
        self.delta_ids = j[:, None] - j[None, :] + stations - 1

    def normal_system(self, camber_deg):
        gamma = np.deg2rad(camber_deg)
        c, s = np.cos(gamma), np.sin(gamma)
        cosine, sine = np.cos(self.phi), np.sin(self.phi)
        proj = np.stack([c * cosine, c * sine, s * np.ones_like(cosine)], axis=-1)
        width = len(self.pos)
        length = len(self.phi)
        compliance = np.zeros((width * length, width * length))
        for i in range(width):
            row = slice(i * length, (i + 1) * length)
            for j in range(i + 1):
                col = slice(j * length, (j + 1) * length)
                cross_kernel = self.kernel[:, i, :, j, :][self.delta_ids]
                block = np.einsum("ia,ijab,jb->ij", proj, cross_kernel, proj)
                compliance[row, col] = block
                compliance[col, row] = block.T

        radial = self.radius[:, None] * cosine
        x = self.radius[:, None] * sine
        y = self.pos[:, 1, None] * c + radial * s
        gap = (self.radius.max() - radial * c * np.sinc(self.delta / (2.0 * np.pi))
               + self.pos[:, 1, None] * s)
        # Jacobian of the unloaded tread projected onto the road plane.
        area = (radial * c + self.radius[:, None] * self.slopes[:, None] * s)
        area *= self.widths[:, None] * self.delta
        return x, y, gap, area, compliance

    def solve(self, force, camber_deg, membrane=None, free_ribs=None, spacing=0.010):
        x, y, gap, area, compliance = self.normal_system(camber_deg)
        basis = None
        if membrane is not None:
            basis = self.pressure_basis(x, area, membrane)
        elif free_ribs is not None:
            basis = self.free_pressure_basis(x, area, free_ribs, spacing)
        if basis is None:
            reduced = compliance
            gap_for_solve = gap.ravel()
        else:
            reduced = basis.T @ compliance @ basis
            gap_for_solve = basis.T @ gap.ravel()
        reaction, depth, free_gap = active_contact(reduced, gap_for_solve, force)
        if (abs(reaction.sum() - force) > 1e-5 or reaction.min() < -1e-7
                or free_gap.min() < -1e-9 or np.max(np.abs(free_gap[reaction > 1e-7])) > 1e-8):
            raise ArithmeticError("contact equilibrium or complementarity failed")
        load = (reaction if basis is None else basis @ reaction).reshape(gap.shape)
        if np.any(load[:, [0, -1]] > 1e-7):
            raise ArithmeticError("contact reaches sampling window edge; increase --span")
        cell_gap = (gap.ravel() + compliance @ load.ravel() - depth).reshape(gap.shape)
        return x, y, load, load / area, depth, reaction, area, cell_gap

    def free_pressure_basis(self, x, area, ribs, spacing):
        """Compact smooth pressure basis with an unknown active footprint."""
        lo = self.pos[0, 1] - 0.5 * self.widths[0]
        hi = self.pos[-1, 1] + 0.5 * self.widths[-1]
        width = (hi - lo) / ribs
        centres = lo + (np.arange(ribs) + 0.5) * width
        along = spacing * np.arange(-int(np.abs(x).max() / spacing),
                                     int(np.abs(x).max() / spacing) + 1)
        def cosine(distance):
            return np.where(np.abs(distance) < 1.0, 0.5 * (1.0 + np.cos(np.pi * distance)), 0.0)
        transverse = cosine((self.pos[:, 1, None] - centres) / width)
        longitudinal = cosine((x[..., None] - along) / spacing)
        values = np.einsum("ir,ijs,ij->ijrs", transverse, longitudinal, area)
        basis = values.reshape(area.size, -1)
        resultants = basis.sum(axis=0)
        resolved = resultants > 0.0
        return basis[:, resolved] / resultants[resolved]

    def pressure_basis(self, x, area, membrane):
        """Unit-resultant pressure functions for eight membrane ribs.

        This projects equilibrium onto the chosen pressure functions. The
        fixed contour does not enforce pointwise contact.
        """
        lateral, chord = np.asarray(membrane).T
        edges = np.linspace(lateral[0], lateral[-1], 9)
        lo = self.pos[:, 1] - 0.5 * self.widths
        hi = self.pos[:, 1] + 0.5 * self.widths
        columns = []
        for first, last in zip(edges[:-1], edges[1:]):
            left, right = np.maximum(lo, first), np.minimum(hi, last)
            share = np.maximum(0.0, right - left) / self.widths
            a = 0.5 * np.interp((left + right) * 0.5, lateral, chord)
            scaled = x / np.maximum(1e-12, a[:, None])
            column = np.maximum(0.0, 1.0 - scaled**2) * share[:, None] * area
            if column.sum() <= 0.0:
                raise ValueError("membrane rib is unresolved on the shell grid")
            columns.append(column.ravel() / column.sum())
        return np.column_stack(columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridian")
    parser.add_argument("--modes", type=int, default=120)
    parser.add_argument("--stations", type=int, default=73)
    parser.add_argument("--span", type=float, default=0.55)
    parser.add_argument("--membrane", help="project pressure onto the membrane contour from tyre_natural_contact CSV")
    parser.add_argument("--rib-loads", action="store_true", help="export the eight projected force amplitudes")
    parser.add_argument("--free-ribs", type=int, help="solve for a free footprint in a smooth pressure basis")
    parser.add_argument("--basis-spacing-mm", type=float, default=10.0, help="fore–aft spacing of the smooth basis")
    parser.add_argument("--require-mean-pressure", action="store_true",
                        help="reject a footprint when mean road pressure is below gauge inflation")
    parser.add_argument("--loads", type=float, nargs="+", default=[4000.0, 8000.0], help="normal loads in newtons")
    parser.add_argument("--cambers", type=float, nargs="+", default=[0.0, 3.0], help="camber angles in degrees")
    args = parser.parse_args()
    if args.free_ribs is not None and (args.free_ribs < 1 or args.membrane):
        parser.error("--free-ribs requires a positive rib count and a free boundary")
    if not np.isfinite(args.basis_spacing_mm) or args.basis_spacing_mm <= 0.0:
        parser.error("basis spacing must be positive and finite")
    if args.rib_loads and not args.membrane:
        parser.error("--rib-loads requires --membrane")
    if args.stations < 5 or args.stations % 2 == 0 or args.modes < 1 or not 0 < args.span < np.pi / 2:
        parser.error("stations must be odd and at least 5, modes positive, span between 0 and pi/2")
    if not all(np.isfinite(load) and load > 0.0 for load in args.loads):
        parser.error("loads must be positive and finite")
    if not all(np.isfinite(camber) and abs(camber) < 90.0 for camber in args.cambers):
        parser.error("camber must be finite and between −90 and 90 degrees")
    meridian = Meridian.read(args.meridian)
    shell = ShellContact(meridian, args.modes, args.stations, args.span)
    membranes = {}
    if args.membrane:
        with open(args.membrane, newline="") as stream:
            for row in csv.DictReader(stream):
                if abs(float(row["psi"]) * 6894.757293168 - meridian.pressure) < 0.01:
                    key = float(row["load_n"]), float(row["camber_deg"])
                    membranes.setdefault(key, []).append((float(row["y_m"]), float(row["chord_m"])))
    writer = csv.writer(sys.stdout)
    if args.rib_loads:
        writer.writerow(["gauge_pa", "fz_N", "camber_deg", "rib", "force_N"])
    else:
        writer.writerow(["gauge_pa", "fz_N", "camber_deg", "rib", "station", "x_m", "y_m", "tread_y_m",
                         "force_N", "pressure_pa", "approach_m", "cell_area_m2", "cell_gap_m"])
    for camber in args.cambers:
        for load in args.loads:
            basis = membranes[(load, camber)] if args.membrane else None
            x, y, force, pressure, depth, reaction, area, gap = shell.solve(
                load, camber, basis, args.free_ribs, args.basis_spacing_mm * 0.001
            )
            loaded_area = area[force > 1e-7].sum()
            if (args.free_ribs or args.require_mean_pressure) and load / loaded_area < meridian.pressure:
                raise ValueError(f"mean road pressure below gauge inflation at {load:g} N, {camber:g}° camber")
            if args.rib_loads:
                for i, value in enumerate(reaction):
                    writer.writerow([meridian.pressure, load, camber, i, value])
                continue
            for i, j in np.ndindex(force.shape):
                writer.writerow([meridian.pressure, load, camber, i, j, x[i, j], y[i, j], shell.pos[i, 1],
                                 force[i, j], pressure[i, j], depth, area[i, j], gap[i, j]])


if __name__ == "__main__":
    main()
