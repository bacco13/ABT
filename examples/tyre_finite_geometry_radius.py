"""Upright stationary shell audit with finite membrane strain and cavity geometry."""
import argparse
import csv
import sys
from contextlib import nullcontext
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize

from koutny_multirib_reference import active_contact
from koutny_shell_contact import Meridian, modal_stiffness
from tyre_bonded_cord_check import move_nodes

jax.config.update("jax_enable_x64", True)
HEIGHT_SCALE = 0.01


def modal_maps(meridian, modes, lateral_symmetry=True):
    nodes = len(meridian.inflated)
    centre = nodes // 2
    beginning = centre if lateral_symmetry else 1
    indices = [(j, c) for j in range(beginning, nodes - 1) for c in range(3)
               if not lateral_symmetry or j != centre or c != 1]
    expansion = np.zeros((nodes, 3, len(indices)))
    for i, (j, c) in enumerate(indices):
        expansion[j, c, i] = 1
        if lateral_symmetry and j != centre:
            expansion[nodes - 1 - j, c, i] = -1 if c == 1 else 1
    flat = expansion[1:-1].reshape(3 * (nodes - 2), -1)
    maps = []
    for n in range(modes + 1):
        support = flat.copy()
        k = modal_stiffness(meridian, n)
        normalization = np.pi
        if n == 0:
            support[2::3] = 0
            normalization *= 2
        h = normalization * (support.T @ k @ support)
        if n == 0:
            h += np.diag([float(c == 2) for _, c in indices])
        lower = np.linalg.cholesky(h)
        inverse_factor = solve_triangular(lower.T, np.eye(len(indices)))
        field = (support @ inverse_factor).reshape(nodes - 2, 3, -1)
        maps.append(np.pad(field, ((1, 1), (0, 0), (0, 0))))
    return np.stack(maps)


def road_map(meridian, maps, stations, span, camber=0.0, lateral_symmetry=True):
    centre = len(meridian.inflated) // 2
    start = centre if lateral_symmetry else 1
    r, y = meridian.inflated[start:-1].T
    tread = meridian.tread * (np.abs(np.arange(start, len(r) + start) - centre) <= meridian.shoulder)
    phi = np.linspace(0, span, stations)
    cos_phi, sin_phi = np.cos(phi), np.sin(phi)
    phase = np.arange(len(maps))[:, None] * phi
    # Pointwise, affine road height evaluated on both sides for cambered or
    # laterally loaded cases. Angles and normal force use the road frame.
    radial = np.einsum("mp,mij->ipmj", -np.cos(phase) * cos_phi, maps[:, start:-1, 0])
    circum = np.einsum("mp,mij->ipmj", -np.sin(phase) * sin_phi, maps[:, start:-1, 2])
    local_z = radial + circum
    local_y = np.einsum("mp,mij->ipmj", np.cos(phase), maps[:, start:-1, 1])
    c, s = np.cos(camber), np.sin(camber)
    gap = meridian.inflated[centre, 0] + meridian.tread - (r + tread)[:, None] * cos_phi * c + y[:, None] * s
    normal = (c * local_z + s * local_y).reshape(gap.size, -1)
    lateral = (-s * local_z + c * local_y).reshape(gap.size, -1)
    return gap.ravel(), normal, lateral


def finite_energy(meridian, maps, quadrature):
    """Return total potential, exact cavity change, and material correction."""
    mould = meridian.mould
    inflated = meridian.inflated
    lengths = np.linalg.norm(np.diff(mould, axis=0), axis=1)
    mid_r = 0.5 * (mould[:-1, 0] + mould[1:, 0])
    xi = np.array([0.5 - 0.5 / np.sqrt(3.0), 0.5 + 0.5 / np.sqrt(3.0)])
    radius_ref = (1 - xi) * mould[:-1, 0, None] + xi * mould[1:, 0, None]
    hoop, lateral, coupling, shear = meridian.laminate[:, :4].T
    p = meridian.pressure
    angles = 2 * np.pi * np.arange(quadrature) / quadrature
    n = np.arange(len(maps))
    c = jnp.asarray(np.cos(angles[:, None] * n))
    s = jnp.asarray(np.sin(angles[:, None] * n))
    angular_weight = np.pi / quadrature
    area_weight = angular_weight * mid_r * lengths
    base_meridian = np.diff(inflated, axis=0)
    base_radius = (1 - xi) * inflated[:-1, 0, None] + xi * inflated[1:, 0, None]
    base_hoop = base_radius / radius_ref
    base_lateral = np.linalg.norm(base_meridian, axis=1) / lengths
    ds_unit = base_meridian / np.linalg.norm(base_meridian, axis=1)[:, None]
    def interp(x):
        return x[:, :-1, None] * (1 - xi) + x[:, 1:, None] * xi

    def energy(u):
        q = jnp.einsum("mncj,mj->mnc", maps, u.reshape(len(maps), -1))
        ur, uy, uv = q.transpose(2, 0, 1)
        r = c @ ur
        y = c @ uy
        v = -s @ uv
        ar = interp(-(s * n) @ ur - v)
        ay = interp(-(s * n) @ uy)
        av = interp(r - (c * n) @ uv)
        br, by, bv = [jnp.diff(f, axis=1)[..., None] for f in (r, y, v)]
        # The reference differential lengths are per radian and per unit strip coordinate.
        da = jnp.stack([ar, ay, av], axis=-1) / radius_ref[..., None]
        db = jnp.concatenate([br, by, bv], axis=-1)[:, :, None, :] / lengths[None, :, None, None]
        a = da.at[..., 2].add(base_hoop)
        b = db.at[..., :2].add(base_meridian[:, None, :] / lengths[:, None, None])
        ha = jnp.linalg.norm(a, axis=-1)
        hb = jnp.linalg.norm(b, axis=-1)
        dot = jnp.sum(a * b, axis=-1)
        e, f, g = ha - 1, hb - 1, dot / (ha * hb)
        e0, f0 = base_hoop - 1, base_lateral[:, None] - 1
        e1 = da[..., 2]
        f1 = jnp.sum(db[..., :2] * ds_unit[:, None, :], axis=-1)
        e2 = jnp.sum(da[..., :2] ** 2, axis=-1) / (2 * base_hoop)
        f2 = (jnp.sum(db**2, axis=-1) - f1**2) / (2 * base_lateral[:, None])
        g1 = db[..., 2] / base_lateral[:, None] + jnp.sum(
            da[..., :2] * ds_unit[:, None, :], axis=-1
        ) / base_hoop
        # Remove the same strain energy through second order. The exported
        # tangent already carries the shell stiffness and the inflated prestress.
        d_ee = (e - e0 - e1 - e2) * (2 * e0) + (e - e0) ** 2 - e1**2
        d_ff = (f - f0 - f1 - f2) * (2 * f0) + (f - f0) ** 2 - f1**2
        d_ef = (e - e0 - e1 - e2) * f0 + (f - f0 - f1 - f2) * e0 + (e - e0) * (f - f0) - e1 * f1
        d_gg = g**2 - g1**2
        material = 0.5 * jnp.sum(area_weight[:, None] * (
            hoop[:, None] * d_ee + lateral[:, None] * d_ff
            + 2 * coupling[:, None] * d_ef + shear[:, None] * d_gg
        ))
        # The pressure potential is a cubic polynomial in the Cartesian
        # displacement. A fixed rim closes the cavity. Its contribution cancels.
        r_q, v_q = interp(r), interp(v)
        cubic = 0.5 * angular_weight * jnp.sum(
            r_q * (by * av - bv * ay) + v_q * (br * ay - by * ar)
        )
        total = 0.5 * jnp.vdot(u, u) + material - p * cubic

        # Exact volume change on the same surface for the energy comparison.
        straight_y = base_meridian[:, 1, None]
        straight_r = base_meridian[:, 0, None]
        loaded_volume = (base_radius + r_q) * ((straight_y + by) * (base_radius + av) - bv * ay)
        loaded_volume += v_q * ((straight_r + br) * ay - (straight_y + by) * ar)
        reference_volume = base_radius * straight_y * base_radius
        dv = 0.5 * angular_weight * jnp.sum(loaded_volume - reference_volume)
        return total, dv, material, cubic

    return energy


class FiniteContact:
    def __init__(self, meridian, modes, stations, quadrature, camber=0.0, lateral=False):
        self.geometry = meridian
        self.lateral_symmetry = not (camber or lateral)
        self.camber = camber
        self.maps = modal_maps(meridian, modes, self.lateral_symmetry)
        self.gap, self.contact, self.traction = road_map(
            meridian, self.maps, stations, 0.55, camber, self.lateral_symmetry
        )
        self.compliance = self.contact @ self.contact.T
        self.radius = meridian.inflated[:, 0].max() + meridian.tread
        self.energy = finite_energy(meridian, self.maps, quadrature)
        g = jnp.asarray(self.gap)
        matrix = jnp.asarray(self.contact)

        def objective(x, multiplier, penalty, fz, tangential):
            displacement = x[:-1]
            approach = HEIGHT_SCALE * x[-1]
            residual = approach - g - matrix @ displacement
            traction = jnp.maximum(0.0, multiplier + penalty * residual)
            potential = self.energy(displacement)[0] - fz * approach - tangential @ displacement
            return potential + (jnp.vdot(traction, traction) - jnp.vdot(multiplier, multiplier)) / (2 * penalty)

        self.objective = jax.jit(jax.value_and_grad(objective))
        self.evaluate_energy = jax.jit(self.energy)

    def linear(self, fz):
        forces, approach, _ = active_contact(self.compliance, self.gap, fz)
        return np.r_[self.contact.T @ forces, approach / HEIGHT_SCALE], forces

    def finite(self, fz, warm=None, tangential=None, locked_direction=None):
        """Solve with an optional unit direction projected out of the state."""
        def project(values):
            if locked_direction is None:
                return values
            return values - np.dot(values, locked_direction) * locked_direction

        x, multiplier = self.linear(fz) if warm is None else warm
        x = project(x)
        tangential = np.zeros_like(x[:-1]) if tangential is None else tangential
        penalty = 2e6
        for k in range(30):
            def value(q):
                e, d = self.objective(project(q), multiplier, penalty, fz, tangential)
                return float(e), project(np.asarray(d))
            res = minimize(value, x, jac=True, method="L-BFGS-B",
                           options={"maxiter": 420, "gtol": 1e-7, "ftol": 8e-15, "maxcor": 20})
            x = project(res.x)
            error = HEIGHT_SCALE * x[-1] - self.gap - self.contact @ x[:-1]
            multiplier = np.maximum(0.0, multiplier + penalty * error)
            force_error = abs(multiplier.sum() - fz)
            # The L-BFGS gradient uses the multiplier before the update, and
            # the traction in that gradient is exactly the new multiplier.
            equilibrium_error = np.linalg.norm(res.jac[:-1], ord=np.inf)
            active_error = np.max(np.abs(error[multiplier > 0.5]), initial=0.0)
            if (
                error.max() < 4e-6
                and active_error < 8e-6
                and force_error < 4.0
                and equilibrium_error < 0.035
            ):
                return x, multiplier, equilibrium_error
            if k in (7, 15):
                penalty *= 2
        raise RuntimeError(
            f"finite shell did not converge at {fz:g} N: gap {error.max():g}, "
            f"active gap {active_error:g}, load error {force_error:g}, "
            f"equilibrium error {equilibrium_error:g}"
        )

    def with_shear(self, fz, fy, warm=None, fixed=False):
        """Distribute lateral load over road reactions, with a fixed-load option."""
        x, reaction, residual = self.finite(fz, warm)
        if fy == 0.0:
            return x, reaction, residual
        distribution = reaction / reaction.sum()
        for _ in range(45):
            tangent = fy * (self.traction.T @ distribution)
            old_height = x[-1] * HEIGHT_SCALE
            x, reaction, residual = self.finite(fz, (x, reaction), tangent)
            updated = reaction / reaction.sum()
            # Relax changes in local shear when individual road nodes enter
            # the active set. The integrated road-plane traction remains Fy.
            if fixed or (
                np.linalg.norm(updated - distribution, ord=1) < 0.012
                and abs(old_height - x[-1] * HEIGHT_SCALE) < 2e-5
            ):
                return x, reaction, residual
            distribution = 0.65 * distribution + 0.35 * updated
        raise RuntimeError("normal and lateral reactions did not reach a fixed point")

    def nodal_coefficients(self, state):
        return np.einsum("mncj,mj->mnc", self.maps, state[:-1].reshape(len(self.maps), -1))

    def section(self, state, angle):
        return move_nodes(self.nodal_coefficients(state), self.geometry.inflated, angle)

    def clearance(self, state):
        """Check the piecewise-linear meridian on a finer angular grid."""
        m = self.geometry
        angle = np.linspace(0.0, np.pi, 2501)
        phase = angle[:, None] * np.arange(len(self.maps))
        q = self.nodal_coefficients(state)
        nodes = np.arange(len(m.inflated))
        width = np.abs(nodes - len(nodes) // 2)
        tread = m.tread * (width <= m.shoulder)
        r = m.inflated[:, 0] + tread + np.cos(phase) @ q[..., 0]
        v = -np.sin(phase) @ q[..., 2]
        gap = self.radius - HEIGHT_SCALE * state[-1] - r * np.cos(angle[:, None])
        gap += v * np.sin(angle[:, None])
        if self.camber:
            y = m.inflated[:, 1] + np.cos(phase) @ q[..., 1]
            height = self.radius - HEIGHT_SCALE * state[-1]
            gap = height + (gap - height) * np.cos(self.camber) + y * np.sin(self.camber)
        return gap.min(), gap[:, width > m.shoulder].min()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meridian", type=Path)
    parser.add_argument("--corner", choices=("fl", "rl"), default="fl")
    parser.add_argument("--modes", type=int, default=32)
    parser.add_argument("--stations", type=int, default=41)
    parser.add_argument("--quadrature", type=int, default=160)
    parser.add_argument("--loads", type=float, nargs="+", default=[4000, 5000, 6000, 7000, 8000])
    parser.add_argument("--profiles", type=Path)
    parser.add_argument("--camber", type=float, default=0.0, help="Degrees")
    parser.add_argument("--fy", type=float, default=0.0, help="Road-plane force in N")
    parser.add_argument("--fixed-shear", action="store_true",
                        help="Use the normal-only traction distribution throughout the solve")
    args = parser.parse_args()
    meridian = Meridian.read(args.meridian)
    shell = FiniteContact(meridian, args.modes, args.stations, args.quadrature,
                          np.deg2rad(args.camber), lateral=args.fy != 0.0)
    writer = csv.writer(sys.stdout)
    writer.writerow(["axle", "psi", "model", "fz_n", "h_m", "d_m", "volume_loss_m3",
                     "elastic_potential_j", "correction_j", "pressure_cubic_j",
                     "reaction_n", "max_overlap_um", "stationarity",
                     "dense_overlap_um", "sidewall_min_gap_um", "sidewall_reaction_n", "camber_deg", "fy_n"])
    previous = None
    context = args.profiles.open("w") if args.profiles else nullcontext()
    with context as shapes:
        profile = csv.writer(shapes) if shapes else None
        if profile:
            profile.writerow(["axle", "psi", "model", "fz_n", "azimuth_deg", "node", "belt",
                              "x_m", "y_m", "z_m", "r0_m", "y0_m", "d_m"])
        for fz in args.loads:
            direct = shell.linear(fz)
            finite_x, finite_f, stationarity = shell.with_shear(fz, args.fy, previous, args.fixed_shear)
            previous = finite_x, finite_f
            results = [("finite", (finite_x, finite_f, stationarity))]
            if args.fy == 0.0:
                results.insert(0, ("linear", (*direct, 0.0)))
            for label, (x, force, residual) in results:
                approach = HEIGHT_SCALE * x[-1]
                potential, change, material, cubic = map(
                    float, shell.evaluate_energy(x[:-1])
                )
                if label == "linear":
                    potential = 0.5 * np.dot(x[:-1], x[:-1])
                gap = shell.gap + shell.contact @ x[:-1] - approach
                dense_gap, sidewall_gap = shell.clearance(x)
                pattern = np.arange(len(meridian.inflated))
                if shell.lateral_symmetry:
                    pattern = pattern[len(pattern) // 2:-1]
                else:
                    pattern = pattern[1:-1]
                sidewall_force = force.reshape(-1, args.stations)[
                    abs(pattern - len(meridian.inflated) // 2) > meridian.shoulder
                ].sum()
                writer.writerow([args.corner, meridian.pressure / 6894.757293168, label, fz,
                                 shell.radius - approach, approach, -change, potential, material,
                                 -meridian.pressure * cubic, force.sum(), -gap.min() * 1e6,
                                 residual, -dense_gap * 1e6, sidewall_gap * 1e6, sidewall_force, args.camber, args.fy])
                sys.stdout.flush()
                if profile:
                    for deg in (0, 20, 45, 90):
                        xyz = shell.section(x, np.deg2rad(deg))
                        for i, (xx, y, z) in enumerate(xyz):
                            r, y0 = meridian.inflated[i]
                            is_belt = abs(i - len(xyz) // 2) <= meridian.shoulder
                            profile.writerow((args.corner, meridian.pressure / 6894.757293168,
                                              label, fz, deg, i, is_belt, xx, y, z, r, y0, approach))
                    shapes.flush()



if __name__ == "__main__":
    main()
