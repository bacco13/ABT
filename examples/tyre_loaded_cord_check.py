"""Check length and tangency of the loaded radial cord on the finite crown."""
import argparse
import csv
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq, root

from koutny_radial_reference import boundary
from koutny_shell_contact import Meridian
from tyre_air_work import quadrature


@dataclass
class Arc:
    bead: np.ndarray
    end_radius: float
    angles: np.ndarray

    @property
    def slope(self):
        a, b = self.angles
        return (np.sin(b) - np.sin(a)) / (self.end_radius**2 - self.bead[0]**2)

    def integrate(self, fraction, order):
        """Integrate ds, dy and r²dy from the bead to a fraction of the angle turn."""
        f = np.atleast_1d(fraction)[:, None]
        points, weights = quadrature(order)
        start, end = self.angles
        turn = (end - start) * f
        angle = start + 0.5 * turn * (points + 1)
        sine = np.sin(angle)
        b = self.slope
        radius_squared = self.bead[0] ** 2 + (sine - np.sin(start)) / b
        ds = turn * weights / (4 * b * np.sqrt(radius_squared))
        dy = sine * ds
        return np.stack((ds.sum(axis=1), dy.sum(axis=1), (dy * radius_squared).sum(axis=1)), axis=1)

    def profile(self, count, order):
        fraction = np.linspace(0, 1, count)
        angle = self.angles[0] + fraction * np.diff(self.angles)[0]
        radius = np.sqrt(
            self.bead[0] ** 2 + (np.sin(angle) - np.sin(self.angles[0])) / self.slope
        )
        y = self.bead[1] + self.integrate(fraction, order)[:, 1]
        return radius, y


@dataclass
class Section:
    radius: float
    bead: np.ndarray
    half_width: float
    half_length: float
    crown: Callable
    crown_slope: Callable
    inflated: np.ndarray | None = None
    crown_knots: np.ndarray | None = None

    def length_on_crown(self, y, order):
        x, weights = quadrature(order)
        edges = np.array([0, y]) if self.crown_knots is None else np.r_[self.crown_knots[self.crown_knots < y], y]
        half = 0.5 * np.diff(edges)
        at = edges[:-1, None] + half[:, None] * (1 + x)
        return half @ (np.hypot(1, self.crown_slope(at)) @ weights)

    def attach(self, shift, y, order):
        """Solve a fixed endpoint with the remaining length on the free cord."""
        radius = self.radius + shift + self.crown(y)
        dr, dy = np.array([radius, y]) - self.bead
        length = self.half_length - self.length_on_crown(y, order)
        chord = np.hypot(dr, dy)
        if dr <= 0 or length <= chord:
            return None
        half = brentq(lambda a: np.sinc(a / np.pi) - chord / length, 0, np.pi)
        tilt = np.arctan2(dy, dr)

        def residual(angles):
            arc = Arc(self.bead, radius, angles)
            if not -np.pi < angles[1] < angles[0] < np.pi or arc.slope >= 0:
                return np.ones(2)
            # The extremum at pi/2 gives the lowest radius when the cord
            # initially returns towards the rim. Reject nonphysical trials.
            if angles[0] > np.pi / 2 and self.bead[0]**2 + (1 - np.sin(angles[0])) / arc.slope <= 0:
                return np.ones(2)
            ds, arc_dy, _ = arc.integrate(1, order)[0]
            return np.array([ds - length, arc_dy - dy]) / length

        guess = [tilt + half, tilt - half]
        result = root(residual, guess, tol=1e-11)
        if not np.max(np.abs(residual(result.x))) < 1e-8:
            return None
        return Arc(self.bead, radius, result.x)

    def mismatch(self, arc, y):
        # The free cord runs from bead to centre, towards decreasing y at
        # the join. The tangent handed to the belt follows the same direction.
        return arc.angles[1] - np.arctan2(-1, -self.crown_slope(y))

    def tangent(self, shift, order):
        """Find a feasible tangent within the actual crown width."""
        previous = None
        for y in np.linspace(0, self.half_width, 81)[1:]:
            arc = self.attach(shift, y, order)
            if arc is None:
                previous = None
                continue
            mismatch = self.mismatch(arc, y)
            if previous is not None and previous[1] * mismatch <= 0:
                def residual(at):
                    profile = self.attach(shift, at, order)
                    if profile is None:
                        raise ArithmeticError("cord feasibility changed inside the tangent bracket")
                    return self.mismatch(profile, at)

                join = brentq(residual, previous[0], y, xtol=1e-13)
                profile = self.attach(shift, join, order)
                if self.clearance(profile, shift, order)[0] >= -1e-8:
                    return join, profile
            previous = (y, mismatch)
        return None

    def clearance(self, arc, shift, order):
        r, y = arc.profile(801, order)
        inside = (y >= 0) & (y <= self.half_width)
        crown_gap = self.radius + shift + self.crown(y[inside]) - r[inside]
        return np.min(crown_gap, initial=0.0), r.min() - self.bead[0], self.radius + shift - r.max()

    def volume(self, shift, y, arc, order):
        x, weights = quadrature(order)
        crown_r = self.radius + shift + self.crown(0.5 * y * (1 + x))
        _, _, side = arc.integrate(1, order)[0]
        return 2 * np.pi * (
            0.5 * y * (weights @ (crown_r**2)) - side - self.bead[0]**2 * self.bead[1]
        )


def book_section():
    # Table 6.4.1, 11 x 17. The tabulated reference width bounds the
    # circular obstacle used by the diagnostic.
    crown_radius = 5.0

    def crown(y):
        return -y**2 / (crown_radius + np.sqrt(crown_radius**2 - y**2))

    def slope(y):
        return -y / np.sqrt(crown_radius**2 - y**2)

    return Section(0.300, np.array([0.237, 0.137]), 0.1492, 0.200, crown, slope)


def f1_section(path, interpolant):
    m = Meridian.read(path)
    points = m.inflated[len(m.inflated) // 2 :]
    crown = points[: m.shoulder + 1]
    radius = crown[0, 0]
    y = crown[:, 1]
    offset = crown[:, 0] - radius
    if interpolant == "pchip":
        curve = PchipInterpolator(y, offset, extrapolate=False)
    else:
        curve = CubicSpline(y, offset, bc_type=((1, 0.0), "not-a-knot"),
                            extrapolate=False)
    length = np.linalg.norm(np.diff(points, axis=0), axis=1).sum()
    return Section(radius, points[-1], y[-1], length, curve, curve.derivative(), points, y)


def row(label, shift, constraint, sec, y, arc, order):
    length, drift, _ = arc.integrate(1, order)[0]
    length_error = length + sec.length_on_crown(y, order) - sec.half_length
    y_error = sec.bead[1] + drift - y
    assert max(abs(length_error), abs(y_error)) < 1e-8
    crown_clearance, rim_clearance, road_clearance = sec.clearance(arc, shift, order)
    return (
        label, -shift, constraint, y, sec.half_width,
        np.rad2deg(sec.mismatch(arc, y)), *np.rad2deg(arc.angles),
        length_error, y_error, crown_clearance, rim_clearance, road_clearance,
        sec.volume(shift, y, arc, order),
    )


def diagnose(label, section, shifts, order, profiles=None):
    for shift in shifts:
        tangent = section.tangent(shift, order)
        if tangent is not None:
            y, arc = tangent
            yield row(label, shift, "tangent", section, y, arc, order)
        elif label == "11x17":
            continue
        if label != "11x17":
            arc = section.attach(shift, section.half_width, order)
            if arc is None:
                raise ArithmeticError(f"edge endpoint infeasible at {shift:g} m for {label}")
            y = section.half_width
            yield row(label, shift, "edge", section, y, arc, order)
        if profiles and (np.isclose(shift, 0) or np.isclose(shift, -0.03) or np.isclose(shift, 0.005)):
            radius, side = arc.profile(300, order)
            belt_y = np.linspace(0, y, 150)
            belt_r = section.radius + shift + section.crown(belt_y)
            for r, yy in zip(np.r_[belt_r, radius[::-1]], np.r_[belt_y, side[::-1]]):
                profiles.writerow((label, -shift, "solved", yy, r))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridians", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--order", type=int, default=48)
    parser.add_argument("--interpolant", choices=["pchip", "cubic"], default="pchip")
    parser.add_argument("--front-meridian", default="meridian_front_25.csv")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    book = book_section()
    book_y, book_arc = book.tangent(0, args.order)
    book_volume = book.volume(0, book_y, book_arc, args.order)
    assert abs(book_volume - 0.0302) < 0.00006
    assert abs(np.rad2deg(book_arc.angles[0]) - 46.7) < 0.1

    sections = {
        "11x17": book,
        "front": f1_section(args.meridians / args.front_meridian, args.interpolant),
        "rear": f1_section(args.meridians / "meridian_rear_25.csv", args.interpolant),
    }
    shifts = -np.unique(np.r_[np.linspace(-0.01, 0.04, 51), 0.0214])
    with (args.output / "cord_check.csv").open("w") as output, (args.output / "cord_profiles.csv").open("w") as shapes:
        writer = csv.writer(output)
        writer.writerow([
            "tyre", "approach_m", "constraint", "attachment_y_m", "belt_half_width_m",
            "tangent_mismatch_deg", "bead_angle_deg", "attachment_angle_deg",
            "length_error_m", "lateral_error_m", "crown_clearance_m", "rim_clearance_m",
            "radial_envelope_clearance_m", "sector_volume_m3",
        ])
        profiles = csv.writer(shapes)
        profiles.writerow(["tyre", "approach_m", "curve", "y_m", "radius_m"])
        for label, section in sections.items():
            if section.inflated is not None:
                for r, y in section.inflated:
                    profiles.writerow((label, 0, "inflated", y, r))
            writer.writerows(diagnose(label, section, shifts, args.order, profiles))

    # Independent equatorial geometry comparison with Table 6.4.2. Hold
    # the book's approach and line coefficients fixed for every row.
    with (args.output / "book_chord_check.csv").open("w") as output:
        writer = csv.writer(output)
        writer.writerow(["book_rim", "approach_mm", "book_chord_mm", "solved_chord_mm", "perimeter_error_m"])
        for rim, d, length, t, ku, kv in (
            ("8x14", 24.86, 124, 10728, 555000, 234000),
            ("10x16", 22.16, 105, 15533, 468000, 294000),
            ("11x17", 21.40, 99, 17435, 436000, 291000),
        ):
            _, chord, error, _ = boundary(0.3, d * 0.001, t, ku, kv)
            writer.writerow((rim, d, length, chord * 1000, error))


if __name__ == "__main__":
    main()
