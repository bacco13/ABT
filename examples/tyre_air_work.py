"""Koutný §5.1-style air-work reference for an upright, static tyre.

The inflated geometry supplies the fixed lengths, crown and beads. Casing
and belt material energy are excluded from the loaded calculation.
"""
import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq, root

from koutny_shell_contact import Meridian

quadrature = lru_cache(maxsize=None)(leggauss)


@dataclass(frozen=True)
class Equator:
    hub: float
    outer: float
    angle: float
    half_chord: float
    fillet: float

    @classmethod
    def compress(cls, radius, compression, fillet):
        hub = radius - compression

        def join(outer):
            angle = np.arccos((hub - fillet) / (outer - fillet))
            return angle, (outer - fillet) * np.sin(angle)

        def closure(outer):
            angle, half_chord = join(outer)
            return half_chord + fillet * angle + outer * (np.pi - angle) - np.pi * radius

        if compression == 0:
            return cls(radius, radius, 0, 0, fillet)
        outer = brentq(closure, radius, radius + compression, xtol=1e-14)
        angle, half_chord = join(outer)
        if abs(closure(outer)) > 2e-13:
            raise ArithmeticError("equator length did not close")
        return cls(hub, outer, angle, half_chord, fillet)

    def radii(self, nodes, weights):
        """Half-equator angular quadrature, including the constant-radius arc."""
        split = np.arctan2(self.half_chord, self.hub)
        flat_phi = 0.5 * split * (nodes + 1)
        fillet_span = self.angle - split
        fillet_phi = split + 0.5 * fillet_span * (nodes + 1)
        height = self.hub - self.fillet
        projection = self.half_chord * np.sin(fillet_phi) + height * np.cos(fillet_phi)
        discriminant = projection**2 + self.fillet**2 - self.half_chord**2 - height**2
        if np.min(discriminant) < 0:
            raise ArithmeticError("equatorial points fell outside the fillet")
        radii = np.r_[self.hub / np.cos(flat_phi), projection + np.sqrt(discriminant), self.outer]
        arc_weights = np.r_[0.5 * split * weights, 0.5 * fillet_span * weights, np.pi - self.angle]
        return radii, arc_weights / np.pi


class Cavity:
    """Fixed crown cross-section and inextensible sidewalls at fixed beads."""

    def __init__(self, meridian, order, sidewall):
        points = meridian.inflated[len(meridian.inflated) // 2 :]
        crown = points[: meridian.shoulder + 1]
        side = points[meridian.shoulder :]
        self.radius, self.tread = crown[0, 0], meridian.tread
        self.shoulder, self.bead = side[0], side[-1]
        self.length = np.linalg.norm(np.diff(side, axis=0), axis=1).sum()
        self.crown_r = crown[:, 0]
        self.crown_dy = np.diff(crown[:, 1])
        self.sidewall = sidewall
        self.nodes, self.weights = quadrature(order)
        self.fraction = 0.5 * (self.nodes + 1)
        self.volume0 = self.section(0.0)

    def circle_geometry(self, shoulder):
        dr, dz = shoulder - self.bead
        chord = np.hypot(dr, dz)
        if not 0 < chord < self.length:
            raise ValueError("sidewall cannot span bead and shoulder")
        half = brentq(lambda a: np.sinc(a / np.pi) - chord / self.length, 0.0, np.pi)
        return np.arctan2(dz, dr), half

    def meridian_geometry(self, shoulder):
        """Volume-stationary sidewall, allowing an overhang in radius."""
        _, dz = shoulder - self.bead
        rb = self.bead[0]
        tilt, half = self.circle_geometry(shoulder)

        def integrate(angles):
            bead, end = angles
            slope = (np.sin(end) - np.sin(bead)) / (shoulder[0]**2 - rb**2)
            theta = bead + (end - bead) * self.fraction
            sine = np.sin(theta)
            rsq = rb**2 + (sine - np.sin(bead)) / slope
            if slope >= 0 or np.min(rsq) <= 0 or end >= bead:
                return np.array([1.0, 1.0, np.nan])
            ds = (end - bead) / (4 * slope) * self.weights / np.sqrt(rsq)
            return np.array([ds @ sine, ds.sum(), ds @ (rsq * sine)])

        def residual(angles):
            return (integrate(angles)[:2] - [dz, self.length]) / self.length

        solution = root(residual, [tilt + half, tilt - half], tol=1e-11)
        bead, end = solution.x
        if not (-np.pi < end < bead < np.pi and np.max(np.abs(residual(solution.x))) < 1e-8):
            raise ArithmeticError(f"inextensible meridian did not close at radius {shoulder[0]:.6g} m")
        slope = (np.sin(end) - np.sin(bead)) / (shoulder[0]**2 - rb**2)
        lo = np.sqrt(rb**2 + (1 - np.sin(bead)) / slope) if bead > np.pi / 2 else rb
        hi = np.sqrt(rb**2 + (-1 - np.sin(bead)) / slope) if end < -np.pi / 2 else shoulder[0]
        return integrate(solution.x)[2], lo, hi

    def circular_geometry(self, shoulder):
        """Fixed-length circular meridian for an independent geometry sensitivity."""
        tilt, half = self.circle_geometry(shoulder)
        radius = self.length / (2 * half)
        a = half * self.nodes
        # Direction from bead to shoulder, with sidewall bulging outwards in y.
        t_r, t_y = np.cos(tilt), np.sin(tilt)
        centre_r = 0.5 * (self.bead[0] + shoulder[0]) + radius * np.cos(half) * t_y
        r = centre_r + radius * np.sin(a - tilt)
        dy = radius * (np.cos(a) * t_y - np.sin(a) * t_r)
        lo = centre_r - radius if tilt + half > np.pi / 2 else self.bead[0]
        hi = centre_r + radius if tilt - half < -np.pi / 2 else shoulder[0]
        return half * (self.weights @ (r**2 * dy)), lo, hi

    def sidewall_geometry(self, shoulder):
        geometry = self.meridian_geometry if self.sidewall == "volume_stationary" else self.circular_geometry
        return geometry(shoulder)

    def clearance(self, compression):
        _, lowest, highest = self.sidewall_geometry(self.shoulder - [compression, 0])
        return lowest - self.bead[0], self.radius - compression + self.tread - highest

    def section(self, radial_shift):
        r = self.crown_r + radial_shift
        crown = self.crown_dy @ ((r[:-1] ** 2 + r[:-1] * r[1:] + r[1:] ** 2) / 3)
        shoulder = self.shoulder + [radial_shift, 0]
        side, _, _ = self.sidewall_geometry(shoulder)
        # Both sidewalls, then subtract the cylindrical rim.
        return 2 * np.pi * (crown - side - self.bead[0]**2 * self.bead[1])

    def volume(self, compression, fillet_ratio, order):
        eq = Equator.compress(self.radius, compression, fillet_ratio * self.radius)
        if compression == 0:
            return self.volume0
        radii, weights = eq.radii(*quadrature(order))
        volumes = np.array([self.section(r - self.radius) for r in radii])
        return weights @ volumes


def air_work(volume, initial, gauge, atmosphere=101325.0):
    """Isothermal trapped gas plus atmospheric work."""
    change = volume - initial
    return -(gauge + atmosphere) * initial * np.log1p(change / initial) + atmosphere * change


def state(cavity, compression, gauge, fillet, order, step):
    volumes = np.array([cavity.volume(compression + i * step, fillet, order) for i in range(-2, 3)])
    energy = air_work(volumes, cavity.volume0, gauge)
    force = (energy[0] - 8 * energy[1] + 8 * energy[3] - energy[4]) / (12 * step)
    tangent = (-energy[0] + 16 * energy[1] - 30 * energy[2] + 16 * energy[3] - energy[4]) / (12 * step**2)
    fixed_force = -gauge * (volumes[0] - 8 * volumes[1] + 8 * volumes[3] - volumes[4]) / (12 * step)
    return force, tangent, volumes[2], fixed_force


def sweep(path, loads, gauge, fillet, sidewall, order=12, step=0.00012):
    meridian = Meridian.read(path)
    cavity = Cavity(meridian, max(48, 4 * order), sidewall)
    lo = 3 * step
    hi = lo
    for load in loads:
        hi = max(hi, lo + 0.002)
        f = lambda delta: state(cavity, delta, gauge, fillet, order, step)[0] - load
        while f(hi) < 0 and hi < 0.065:
            hi += 0.004
        compression = brentq(f, lo, hi, xtol=2e-10)
        force, stiffness, volume, fixed_force = state(cavity, compression, gauge, fillet, order, step)
        if stiffness <= 0 or volume >= cavity.volume0 or abs(force - load) > 1e-3:
            raise ArithmeticError("nonphysical or unresolved air-work equilibrium")
        eq = Equator.compress(cavity.radius, compression, fillet * cavity.radius)
        yield (
            load, compression, cavity.radius + cavity.tread - compression, stiffness,
            cavity.volume0, volume, air_work(volume, cavity.volume0, gauge), fixed_force,
            2 * eq.half_chord, *cavity.clearance(compression),
        )
        lo = compression


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridians", type=Path)
    parser.add_argument("--loads", type=float, nargs="+", default=list(range(1000, 8001, 500)))
    parser.add_argument("--order", type=int, default=12)
    parser.add_argument("--step", type=float, default=0.00012)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout)
    writer.writerow([
        "axle", "psi", "sidewall", "fillet_over_radius", "fz_n", "compression_m", "r_loaded_m",
        "kz_n_m", "volume0_m3", "volume_m3", "work_j", "fixed_gauge_force_n", "belt_flat_chord_m",
        "sidewall_rim_clearance_m", "sidewall_road_clearance_m",
    ])
    for axle in ("front", "rear"):
        for psi in (20, 25, 30):
            path = args.meridians / f"meridian_{axle}_{psi}.csv"
            cases = [("volume_stationary", 0.45)]
            if psi == 25:
                cases += [("volume_stationary", 0.30), ("volume_stationary", 0.60), ("circular", 0.45)]
            for wall, fillet in cases:
                for result in sweep(path, sorted(args.loads), psi * 6894.757293168,
                                    fillet, wall, args.order, args.step):
                    writer.writerow((axle, psi, wall, fillet, *result))
                sys.stdout.flush()


if __name__ == "__main__":
    main()
