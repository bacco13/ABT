"""Koutný §5.2 free radial arc, checked independently of the Rust strip approximation.

Inputs are total-belt forces and line stiffness coefficients. This benchmark
uses approach only to locate the contact edge. It predicts no vertical stiffness.
"""
import argparse
import csv
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from scipy.optimize import brentq

def free_arc(radius, approach, tension, radial, circumferential):
    """Solve the free arc and return its radius function and contact edge."""
    h = radius - approach
    # theta runs from the top (0) toward the flat road (pi).
    # v is odd at the top; v'=R-r is the inward radial displacement.
    operator = np.array([
        [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1],
        [-circumferential*radius**4/tension, 0, radial*radius**2/tension, 0],
    ])
    nodes, weights = leggauss(24)

    def match(theta, profile=False):
        end = expm(theta*operator)
        radial_value = radius + h/np.cos(theta)
        radial_slope = h*np.sin(theta)/np.cos(theta)**2
        even_coefficients = np.linalg.solve(end[1:3, 1::2], [radial_value, radial_slope])
        initial = np.array([0, even_coefficients[0], 0, even_coefficients[1]])

        def state(angles):
            return np.array([expm(x*operator) @ initial for x in angles])

        angles = theta*(nodes + 1)/2
        q = state(angles)
        arc = theta/2 * (weights @ np.hypot(radius-q[:,1], q[:,2]))
        flat = -h*np.tan(theta)
        residual = arc + flat - np.pi*radius
        return (state, flat, residual) if profile else residual

    theta = brentq(match, np.pi/2 + .05, np.pi - 1e-9, xtol=1e-13)
    state, flat, residual = match(theta, True)

    def radius_at(angles):
        return radius - state(angles)[:, 1]

    return theta, 2*flat, residual, radius_at


def boundary(radius, approach, tension, radial, circumferential):
    theta, length, residual, radius_at = free_arc(radius, approach, tension, radial, circumferential)
    angles = np.linspace(0, theta, 151)
    gap = radius - approach + radius_at(angles)*np.cos(angles)
    np.testing.assert_allclose(gap[-1], 0, atol=1e-9)
    assert gap.min() >= -1e-9
    return theta, length, residual, float(gap.min())


def membrane_chord(radius, approach, tension, radial):
    # Same upright indentation in the tension-only strip approximation.
    k = np.sqrt(radial/tension)
    b = np.pi*radius
    roots = lambda a: (a*a/2 + a/(k*np.tanh(k*(b-a))))/radius-approach
    return 2*brentq(roots, 0, b*.999999)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=float, default=.355)
    parser.add_argument("--tension", type=float, required=True)
    parser.add_argument("--radial", type=float, required=True)
    parser.add_argument("--circumferential", type=float, required=True)
    p = parser.parse_args()
    wr = csv.writer(sys.stdout)
    wr.writerow(["approach_m","koutny_length_m","strip_length_m","angle_rad","perimeter_error_m","minimum_free_gap_m"])
    for h in np.linspace(.002,.045,44):
        th, length, err, gap = boundary(p.radius,h,p.tension,p.radial,p.circumferential)
        assert abs(err) < 1e-8
        wr.writerow([h,length,membrane_chord(p.radius,h,p.tension,p.radial),th,err,gap])

if __name__ == "__main__":
    main()
