//! Load-controlled normal contact of a tension-dominated periodic belt.
//!
//! Solves the road indentation and footprint of an inflated ring with radial casing support.
//! Quantities are per unit tread width until integrated across a rib; lengths [m] and the
//! resulting total normal load [N] are published to Orma.

use super::{ContactRib, LateralMesh};
use crate::bus::CACHED_CONTACT_RIBS;
use prodeodiff::Scalar;

mod normal_law;
mod solver;
use solver::bracketed_zero;

const GAUSS: [(f64, f64); 8] = [
    (-0.9602898564975363, 0.1012285362903763),
    (-0.7966664774136267, 0.2223810344533745),
    (-0.525532409916329, 0.3137066458778873),
    (-0.1834346424956498, 0.362683783378362),
    (0.1834346424956498, 0.362683783378362),
    (0.525532409916329, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
];

/// Normal contact of independent circumferential rings against a flat road.
#[derive(Clone, Copy)]
pub(super) enum NormalLaw<V> {
    Tensioned {
        tension: V, // [N/m] hoop force per tread width
        casing: V,  // [Pa/m] normal foundation stiffness
    },
    LoadClosed {
        tension: V, // [N/m] hoop tension per unit belt width
        casing: V,  // [Pa/m] distributed normal foundation stiffness
    },
    Membrane {
        pressure: V, // [Pa] gauge inflation pressure
        casing: V,   // [Pa/m] distributed normal foundation stiffness
    },
    CltBending {
        pressure: V,    // [Pa] inflation pressure
        rigidity: V,    // [N m] CLT bending rigidity per width
        edge_length: V, // [m] sqrt(rigidity/tension)
    },
}

#[derive(Debug, Clone, Copy)]
pub(super) struct FootprintTolerance {
    pub load_relative: f64,         // [-] relative normal-load residual
    pub edge_step_m: f64,           // [m] shoulder edge convergence
    pub shoulder_transition_m: f64, // [m] half-width of optional shoulder engagement rounding
}

impl Default for FootprintTolerance {
    /// Initialize the tensioned-ring normal contact settings.
    fn default() -> Self {
        Self {
            load_relative: 1.0e-14,
            edge_step_m: 1.0e-13,
            shoulder_transition_m: 0.0,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct SectionPatch<V> {
    pub radius: V,     // [m] physical radius
    pub half_width: V, // [m] lateral half-width
    pub crown: [V; 3], // [m] unloaded even crown-drop coefficients
    pub camber_sin: V, // [-] sine of wheel camber
    pub camber_cos: V, // [-] cosine of wheel camber
    /// Slope of the additional road-normal gap from the condensed shell.
    pub shear_roll: V, // [-] additional road clearance slope from shell shear
    pub law: NormalLaw<V>,
    pub pressure_taper: f64, // [-] longitudinal pressure taper amount
    pub tolerance: FootprintTolerance,
    pub project_road_area: bool,
    pub nested_scalar: bool,
}

/// Accepted passive load balance and footprint edges at a trial depth.
struct LoadAtDepth {
    load: f64,  // [N] integrated normal load
    slope: f64, // [N/m] derivative of load with respect to depth
    left: f64,  // [m] left edge coordinate
    right: f64, // [m] right edge coordinate
}

struct RibIntegral<V> {
    area: V,        // [m²] integrated contact area
    load: V,        // [N] integrated normal load
    area_rate: f64, // [m²/m] contact area derivative with respect to indentation
    load_rate: f64, // [N/m] normal force derivative with respect to indentation
}

impl<V: Scalar> SectionPatch<V> {
    /// Extract the passive normal-law coefficients for solving the contact root.
    fn primal(&self) -> SectionPatch<f64> {
        let value = V::to_f64;
        let law = match self.law {
            NormalLaw::Tensioned { tension, casing } => NormalLaw::Tensioned {
                tension: value(tension),
                casing: value(casing),
            },
            NormalLaw::LoadClosed { tension, casing } => NormalLaw::LoadClosed {
                tension: value(tension),
                casing: value(casing),
            },
            NormalLaw::Membrane { pressure, casing } => NormalLaw::Membrane {
                pressure: value(pressure),
                casing: value(casing),
            },
            NormalLaw::CltBending {
                pressure,
                rigidity,
                edge_length,
            } => NormalLaw::CltBending {
                pressure: value(pressure),
                rigidity: value(rigidity),
                edge_length: value(edge_length),
            },
        };
        SectionPatch {
            radius: value(self.radius),
            half_width: value(self.half_width),
            crown: self.crown.map(value),
            camber_sin: value(self.camber_sin),
            camber_cos: value(self.camber_cos),
            shear_roll: value(self.shear_roll),
            law,
            pressure_taper: self.pressure_taper,
            tolerance: self.tolerance,
            project_road_area: self.project_road_area,
            nested_scalar: false,
        }
    }

    /// Find the maximum contact half-chord from the crown clearance.
    pub(super) fn longest_chord(&self, depth: V) -> V {
        self.chord_at(depth, self.centre())
    }

    /// Chord at lateral y [m]: use local indentation d-g(y) in the normal law.
    /// Chord is zero outside contact.
    pub(super) fn chord_at(&self, depth: V, y: V) -> V {
        self.section(depth - self.crown_terms(y).0).0
    }

    /// Road-normal clearance and first/second lateral derivatives.
    /// g(y)=cos(gamma)*h(y)+y*(sin(gamma)+shear_roll) [m].
    /// Returns (g [m], dg/dy [-], d²g/dy² [1/m]).
    fn crown_terms(&self, y: V) -> (V, V, V) {
        let c = V::from_f64;
        let [c2, c4, c6] = self.crown; // [m] even crown polynomial coefficients
        let u = y / self.half_width; // [-] normalized lateral position
        let u2 = u * u; // [-] squared normalized lateral position
        let cos = self.camber_cos; // [-] road-normal projection
        let sin = self.camber_sin + self.shear_roll; // [-] combined road-gap slope

        let clearance = cos * u2 * (c2 + u2 * (c4 + u2 * c6)) + y * sin; // [m] g(y)
        let slope = cos * u * (c(2.) * c2 + u2 * (c(4.) * c4 + u2 * c(6.) * c6)) / self.half_width + sin; // [-] dg/dy
        let curvature =
            cos * (c(2.) * c2 + u2 * (c(12.) * c4 + u2 * c(30.) * c6)) / (self.half_width * self.half_width); // [1/m] d²g/dy²

        (clearance, slope, curvature)
    }

    /// Evaluate the contact area and its derivative for the current ring geometry.
    pub(super) fn area_jacobian(&self, y: V) -> V {
        if self.project_road_area {
            self.projected_area_jacobian(self.crown_terms(y).1)
        } else {
            V::ONE
        }
    }

    /// Road-plane projection [-]: J=max(cos(gamma)-sin(gamma)*dh/dy,0).
    /// Undo the added normal-gap slope before computing the crown tangent.
    fn projected_area_jacobian(&self, cambered_slope: V) -> V {
        let crown_slope = (cambered_slope - (self.camber_sin + self.shear_roll)) / self.camber_cos;
        (self.camber_cos - self.camber_sin * crown_slope).max(V::ZERO)
    }

    /// Lateral position [m] of minimum road-normal clearance.
    /// Solve dg/dy=0 inside the tread; otherwise choose the nearer shoulder.
    fn centre(&self) -> V {
        let primal = self.primal();
        let lo = -primal.half_width;
        let hi = primal.half_width;
        let slope = |y| primal.crown_terms(y).1;
        if slope(lo) >= 0.0 {
            return -self.half_width;
        }
        if slope(hi) <= 0.0 {
            return self.half_width;
        }
        let root = bracketed_zero(lo, hi, slope(lo), slope(hi), slope, 1e-12);
        self.centre_from_primal(root)
    }

    /// Recover the differentiable central contact geometry from its converged passive root.
    fn centre_from_primal(&self, root: f64) -> V {
        let width = self.half_width.to_f64(); // [m] lateral interval width
        if root <= -width {
            return -self.half_width;
        }
        if root >= width {
            return self.half_width;
        }
        let mut mid = V::from_f64(root);
        for _ in 0..self.newton_corrections() {
            let (_, slope, curvature) = self.crown_terms(mid);
            mid = mid - slope / curvature;
        }
        mid
    }

    /// Smooth clipping of the material contact edge near an engaged shoulder.
    /// Effective depth [m] = depth - rounded_positive(depth - shoulder_drop).
    /// This only removes a narrow sliver adjacent to the edge; the section
    /// loading still uses the actual depth. Rate is d(effective depth)/d(depth).
    fn edge_depth(&self, depth: V, side: f64) -> (V, V) {
        let eps = V::from_f64(self.tolerance.shoulder_transition_m);
        if !self.project_road_area || eps <= V::ZERO {
            return (depth, V::ONE);
        }
        let drop = self
            .crown_terms(V::from_f64(side) * self.half_width)
            .0;
        let delta = depth - drop;
        if delta <= -eps {
            return (depth, V::ONE);
        }
        if delta >= eps {
            return (drop, V::ZERO);
        }
        let c = V::from_f64;
        let t = (delta + eps) / (c(2.0) * eps);
        let t2 = t * t;
        let q = c(2.0) * eps * t2 * t * (V::ONE - c(0.5) * t);
        let rate = V::ONE - t2 * (c(3.0) - c(2.0) * t);
        (depth - q, rate)
    }

    /// Left/right support edges [m], roots of g(y)=depth clipped to belt width.
    /// A bracketed primal root selects support and Newton corrections carry AD.
    fn edges(&self, depth: V, centre: V) -> (V, V) {
        if depth <= self.crown_terms(centre).0 {
            return (centre, centre);
        }
        let primal = self.primal();
        let edge = |side: f64| {
            let outside = side * primal.half_width;
            let depth = self.edge_depth(depth, side).0; // [m] road indentation from the unloaded crown
            let target = depth.to_f64();
            let gap = |y| primal.crown_terms(y).0 - target;
            if gap(outside) <= 0.0 {
                return V::from_f64(side) * self.half_width;
            }
            let centre = centre.to_f64(); // [m] centreline contact location
            let from = centre * side;
            let to = primal.half_width;
            let residual = |y| gap(y * side);
            let guess = bracketed_zero(
                from,
                to,
                residual(from),
                residual(to),
                residual,
                1e-12,
            );
            let mut mid = V::from_f64(side * guess);
            for _ in 0..self.newton_corrections() {
                let (gap, slope, _) = self.crown_terms(mid);
                mid = mid + (depth - gap) / slope;
            }
            mid
        };
        (edge(-1.0), edge(1.0))
    }

    /// Optional legacy widthwise taper: line_load *= (L/L_peak)^(2*taper).
    /// Both chords are [m], taper dimensionless, result [N/m].
    fn taper_load(&self, load: V, length: V, peak_length: Option<V>) -> V {
        let Some(peak_length) = peak_length else {
            return load;
        };
        if length <= V::ZERO {
            return V::ZERO;
        }
        let length_ratio = length / peak_length;
        if self.pressure_taper == 0.5 {
            load * length_ratio
        } else {
            load * length_ratio.powf(V::from_f64(2.0 * self.pressure_taper))
        }
    }

    /// Return the contact length [m] used to scale pressure taper.
    fn peak_length_for_taper(&self, depth: V, centre: V) -> Option<V> {
        (self.pressure_taper > 0.0).then(|| self.section(depth - self.crown_terms(centre).0).0)
    }

    /// Integrate contact area A=integral(J*L dy) [m²] and load
    /// F=integral(J*f_line dy) [N] over one strip by Gauss quadrature.
    fn integrate(&self, depth: V, left: V, right: V, peak_length: Option<V>) -> (V, V) {
        let h = (right - left) * V::from_f64(0.5);
        if h <= V::ZERO {
            return (V::ZERO, V::ZERO);
        }
        let mid = left + h;
        let mut area = V::ZERO; // [m²] integrated contact area
        let mut load = V::ZERO;
        for (node, weight) in GAUSS {
            let y = mid + h * V::from_f64(node);
            let (drop, slope, _) = self.crown_terms(y);
            let (length, force) = self.section(depth - drop); // length [m] full contact chord; force [N] total imposed normal force
            let mut weight = V::from_f64(weight);
            if self.project_road_area {
                weight = weight * self.projected_area_jacobian(slope);
            }
            area = area + length * weight;
            load = load + self.taper_load(force, length, peak_length) * weight;
        }
        (area * h, load * h)
    }

    /// Integrate the ring strip contributions over the contacted lateral span.
    fn total(&self, depth: V, centre: V, count: usize) -> V {
        let (left, right) = self.edges(depth, centre);
        self.load_in_bounds(depth, left, right, count)
    }

    /// Integrate normal load over the supplied contact bounds.
    fn load_in_bounds(&self, depth: V, left: V, right: V, count: usize) -> V {
        let width = (right - left) / V::from_f64(count as f64); // [m] lateral interval width
        (0..count).fold(V::ZERO, |f, i| {
            let a = left + V::from_f64(i as f64) * width;
            f + self.integrate(depth, a, a + width, None).1
        })
    }

    /// Check whether the converged contact root can reuse its stored quadrature.
    fn uses_accepted_quadrature(&self, count: usize) -> bool {
        self.project_road_area && self.pressure_taper == 0.0 && count <= CACHED_CONTACT_RIBS
    }

    /// Solve the normal load closure sum(F_rib)=F_z [N]. Return depth,
    /// conservative rib loads, longitudinal chord and lateral width [m].
    /// The passive support search and active tangent corrections are separate.
    pub(super) fn solve_footprint(
        &self,
        force: V, // [N] total imposed normal force
        count: usize,
        initial: Option<f64>,
    ) -> (V, Vec<ContactRib<V>>, V, V) {
        if force <= V::ZERO {
            return (V::ZERO, Vec::new(), V::ZERO, V::ZERO);
        }
        if !self.nested_scalar && !matches!(self.law, NormalLaw::Tensioned { .. }) {
            if let Some(footprint) = self.try_geometric_footprint(force, count, initial) {
                return footprint;
            }
        }
        let depth = self.solve_depth(force, count, initial); // [m] road indentation from the unloaded crown
        let (ribs, length, width) = self.ribs_with_dimensions(depth, force, count);
        (depth, ribs, length, width)
    }

    /// Attempt the geometric load closure using the passive root and its active tangent.
    /// Returns None if the accepted quadrature cannot supply a valid footprint; the caller
    /// then uses the original bracketed load-closure path. Depth/chord/width [m], force [N].
    #[inline]
    fn try_geometric_footprint(
        &self,
        force: V, // [N] imposed normal force
        count: usize,
        initial: Option<f64>, // [m] optional warm-start indentation
    ) -> Option<(V, Vec<ContactRib<V>>, V, V)> {
        let c = V::from_f64;
        let primal = self.primal();
        let centre = primal.centre(); // [m] centreline contact location
        let passive = std::any::type_name::<V>() == "f64";
        // The legacy membrane shares its final footprint arithmetic
        // across all taper settings, including a zero taper.
        let keep_accepted_root = self.uses_accepted_quadrature(count);
        let reuse_rows = passive && keep_accepted_root;
        let mut rows = [[0.0; 2]; CACHED_CONTACT_RIBS];
        let converged = if reuse_rows {
            primal.geometric_depth::<true>(
                force.to_f64(),
                centre,
                count,
                initial,
                &mut rows[..count],
            )
        } else {
            primal.geometric_depth::<false>(force.to_f64(), centre, count, initial, &mut [])
        };
        if let Some((depth, balance)) = converged {
            if reuse_rows && balance.right > balance.left {
                // These are the quadrature sums at the accepted root.
                // Normalizing the row forces closes the remaining load
                // residual at the existing convergence tolerance.
                let span = c(balance.right - balance.left);
                let width = span / c(count as f64); // [m] lateral interval width
                let left = c(balance.left);
                let ribs = rows[..count]
                    .iter()
                    .enumerate()
                    .map(|(i, &[area, load])| ContactRib {
                        center: left + c(i as f64) * width + c(0.5) * width,
                        width,
                        length: c(area) / width,
                        normal_force: c(load),
                    })
                    .collect();
                let ribs = normalized_ribs(ribs, force);
                if !ribs.is_empty() {
                    let length = self.chord_at(c(depth), c(centre)); // [m] full contact chord
                    return Some((c(depth), ribs, length, span));
                }
            }
            // Lift the converged primal edges into the implicit tangent.
            // An exposed shoulder is fixed, while a free edge moves by
            // dh / g'(y) when depth changes.
            let active_centre = self.centre_from_primal(centre);
            let centre = if keep_accepted_root {
                // [m] centreline contact location
                c(centre) + (active_centre - c(active_centre.to_f64()))
            } else {
                active_centre
            };
            let h = V::from_f64(depth);
            let edge_at = |edge: f64, side: f64| {
                if side * edge >= self.half_width.to_f64() {
                    (self.half_width * V::from_f64(side), V::ZERO)
                } else {
                    let y = V::from_f64(edge);
                    let (drop, slope, _) = self.crown_terms(y);
                    let rate = V::from_f64(1.0 / slope.to_f64());
                    let (edge_depth, depth_rate) = self.edge_depth(h, side);
                    let residual = if keep_accepted_root {
                        edge_depth - c(edge_depth.to_f64()) + c(drop.to_f64()) - drop
                    } else {
                        edge_depth - drop
                    };
                    (y + residual * rate, rate * depth_rate)
                }
            };
            let (left, left_rate) = edge_at(balance.left, -1.0);
            let (right, right_rate) = edge_at(balance.right, 1.0);
            let (depth, left, right, ribs) = if passive {
                // The load and slope were already evaluated at the root.
                let dh = (force - V::from_f64(balance.load)) / V::from_f64(balance.slope);
                let (depth, left, right) = (
                    h + dh,
                    left + dh * left_rate,
                    right + dh * right_rate,
                );
                let ribs = self.ribs_at_bounds(depth, force, count, centre, left, right);
                (depth, left, right, ribs)
            } else if self.pressure_taper == 0.0 {
                let (dh, ribs) = self.implicit_ribs(
                    h,
                    [left, right],
                    [left_rate, right_rate],
                    force,
                    count,
                    balance.slope,
                );
                (
                    h + dh,
                    left + dh * left_rate,
                    right + dh * right_rate,
                    ribs,
                )
            } else {
                let dh = (force - self.load_in_bounds(h, left, right, count)) / V::from_f64(balance.slope);
                let (depth, left, right) = (
                    h + dh,
                    left + dh * left_rate,
                    right + dh * right_rate,
                );
                let ribs = self.ribs_at_bounds(depth, force, count, centre, left, right);
                (depth, left, right, ribs)
            };
            if !ribs.is_empty() {
                let length = self.chord_at(depth, centre); // [m] full contact chord
                return Some((depth, ribs, length, right - left));
            }
        }
        None
    }

    /// Carry the implicit depth derivative into the rib integrals from the
    /// same samples used for the partial load derivative at fixed depth.
    fn implicit_ribs(
        &self,
        depth: V, // [m] road indentation from the unloaded crown
        [left, right]: [V; 2],
        [left_rate, right_rate]: [V; 2],
        force: V, // [N] total imposed normal force
        count: usize,
        slope: f64,
    ) -> (V, Vec<ContactRib<V>>) {
        let c = V::from_f64;
        let width = (right - left) / c(count as f64); // [m] lateral interval width
        if width <= V::ZERO {
            return (V::ZERO, Vec::new());
        }
        let dwidth = (right_rate - left_rate).to_f64() / count as f64;
        let projection_slope = -(self.camber_sin / self.camber_cos).to_f64();
        let curvature = self.camber_cos / self.radius; // [1/m] ring curvature
        let mut integrals = Vec::with_capacity(count);
        let mut load = V::ZERO;
        for i in 0..count {
            let a = left + c(i as f64) * width;
            let half = (a + width - a) * c(0.5);
            let mut value = RibIntegral {
                area: V::ZERO,
                load: V::ZERO,
                area_rate: 0.0,
                load_rate: 0.0,
            };
            for (node, weight) in GAUSS {
                let y = a + half + half * c(node);
                let (drop, drop_y, drop_yy) = self.crown_terms(y);
                let indent = depth - drop; // [m] local indentation
                if indent <= V::ZERO {
                    continue;
                }
                let chord = c(2.0) * (c(2.0) * indent / curvature).sqrt();
                let (line, line_rate) = self.geometric_line_load(indent, chord);
                let jac = if self.project_road_area {
                    self.projected_area_jacobian(drop_y)
                } else {
                    V::ONE
                };
                let w = jac * c(weight);
                value.area = value.area + chord * w;
                value.load = value.load + line * w;

                let dy = left_rate.to_f64() + (i as f64 + 0.5 * (1.0 + node)) * dwidth;
                let dd = 1.0 - drop_y.to_f64() * dy;
                let djac = if self.project_road_area && jac > V::ZERO {
                    projection_slope * drop_yy.to_f64() * dy
                } else {
                    0.0
                };
                let measure = half.to_f64() * jac.to_f64();
                let dmeasure = half.to_f64() * djac + jac.to_f64() * dwidth * 0.5;
                let dl = chord.to_f64() * dd / (2.0 * indent.to_f64());
                let da = dl * measure + chord.to_f64() * dmeasure;
                value.area_rate += weight * da;
                value.load_rate += weight * (line_rate.to_f64() * dd * measure + line.to_f64() * dmeasure);
            }
            value.area = value.area * half;
            value.load = value.load * half;
            load = load + value.load;
            integrals.push(value);
        }
        let dh = (force - load) / c(slope);
        // The passive fast path uses the accepted quadrature. Carry the
        // implicit tangent at that root without taking another primal step.
        let dh = if self.uses_accepted_quadrature(count) {
            dh - c(dh.to_f64())
        } else {
            dh
        };
        let left = left + dh * left_rate;
        let width = width + dh * c(dwidth); // [m] lateral interval width
        let ribs = integrals
            .into_iter()
            .enumerate()
            .map(|(i, rib)| ContactRib {
                center: left + c(i as f64) * width + c(0.5) * width,
                width,
                length: (rib.area + dh * c(rib.area_rate)) / width,
                normal_force: rib.load + dh * c(rib.load_rate),
            })
            .collect();
        (dh, normalized_ribs(ribs, force))
    }

    /// Solve the indentation [m] carrying the specified normal force [N].
    pub(super) fn solve_depth(&self, force: V, count: usize, initial: Option<f64>) -> V {
        if force <= V::ZERO {
            return V::ZERO;
        }
        let primal = self.primal();
        let centre = primal.centre(); // [m] centreline contact location
        let lo = primal.crown_terms(centre).0;
        let target = force.to_f64();
        let residual = |h| primal.total(h, centre, count) - target;
        // Adding the roll slope changes the unloaded gap by beta*y. The
        // unrolled depth therefore gives a narrow candidate bracket. Check
        // both signs since the quadrature nodes also move with the footprint.
        let corrected = initial.and_then(|unrolled| {
            let reach = (primal.shear_roll * primal.half_width).abs();
            let start = unrolled.max(lo);
            let value = residual(start);
            if value.abs() <= 1e-12 * target {
                return Some(start);
            }
            let (lower, upper, f_lower, f_upper) = if value > 0.0 {
                let lower = (unrolled - reach).max(lo);
                (lower, start, residual(lower), value)
            } else {
                let upper = (unrolled + reach).max(start);
                (start, upper, value, residual(upper))
            };
            (f_lower <= 0.0 && f_upper >= 0.0)
                .then(|| bracketed_zero(lower, upper, f_lower, f_upper, residual, 1e-13))
        });
        let mid = corrected.unwrap_or_else(|| {
            let mut step = 0.02;
            let mut hi = lo + step;
            let mut f_hi = residual(hi);
            for _ in 0..24 {
                if f_hi >= 0.0 {
                    break;
                }
                step *= 2.0;
                hi = lo + step;
                f_hi = residual(hi);
            }
            bracketed_zero(lo, hi, -target, f_hi, residual, 1e-13)
        });
        // Differentiate the converged balance, including the moving edges.
        let eps = 1e-7_f64.min((mid - lo) * 0.1);
        let finite_difference = || (residual(mid + eps) - residual(mid - eps)) / (2.0 * eps);
        let slope = if self.nested_scalar {
            finite_difference()
        } else {
            primal
                .geometric_load::<false>(mid, centre, count, None, &mut [])
                .map(|balance| balance.slope)
                .unwrap_or_else(finite_difference)
        };
        let mid = V::from_f64(mid);
        if !slope.is_finite() || slope <= 0.0 {
            return mid;
        }
        let centre = self.centre(); // [m] centreline contact location
        if self.nested_scalar {
            let delta = V::from_f64(eps);
            let mut depth = mid; // [m] road indentation from the unloaded crown
            for _ in 0..self.newton_corrections() {
                let derivative = (self.total(depth + delta, centre, count)
                    - self.total(depth - delta, centre, count))
                    / (delta + delta);
                depth = depth + (force - self.total(depth, centre, count)) / derivative;
            }
            return depth;
        }
        mid + (force - self.total(mid, centre, count)) / V::from_f64(slope)
    }

    /// Lift the converged indentation to the scalar type using Newton corrections.
    fn newton_corrections(&self) -> usize {
        if self.nested_scalar {
            3
        } else {
            1
        }
    }

    /// Construct the rib discretisation of the solved ring footprint.
    pub fn ribs(&self, depth: V, force: V, count: usize) -> Vec<ContactRib<V>> {
        if force <= V::ZERO {
            return Vec::new();
        }
        let centre = self.centre(); // [m] centreline contact location
        let (left, right) = self.edges(depth, centre);
        self.ribs_at_bounds(depth, force, count, centre, left, right)
    }

    /// Construct contact ribs using the solved footprint dimensions.
    pub(super) fn ribs_with_dimensions(
        &self,
        depth: V, // [m] road indentation from the unloaded crown
        force: V, // [N] total imposed normal force
        count: usize,
    ) -> (Vec<ContactRib<V>>, V, V) {
        if force <= V::ZERO {
            return (Vec::new(), V::ZERO, V::ZERO);
        }
        let centre = self.centre(); // [m] centreline contact location
        let (left, right) = self.edges(depth, centre);
        let ribs = self.ribs_at_bounds(depth, force, count, centre, left, right);
        if ribs.is_empty() {
            return (ribs, V::ZERO, V::ZERO);
        }
        let length = self.section(depth - self.crown_terms(centre).0).0; // [m] full contact chord
        (ribs, length, right - left)
    }

    /// Integrate rib geometry and load over the requested lateral bounds.
    fn ribs_at_bounds(
        &self,
        depth: V, // [m] road indentation from the unloaded crown
        force: V, // [N] total imposed normal force
        count: usize,
        centre: V, // [m] centreline contact location
        left: V,
        right: V,
    ) -> Vec<ContactRib<V>> {
        let width = (right - left) / V::from_f64(count as f64); // [m] lateral interval width
        if width <= V::ZERO {
            return Vec::new();
        }
        let peak_length = self.peak_length_for_taper(depth, centre); // [m] longest contact chord
        let ribs = (0..count)
            .map(|i| {
                let a = left + V::from_f64(i as f64) * width;
                let (area, load) = self.integrate(depth, a, a + width, peak_length);
                ContactRib {
                    center: a + V::from_f64(0.5) * width,
                    width,
                    length: area / width,
                    normal_force: load,
                }
            })
            .collect();
        normalized_ribs(ribs, force)
    }

    /// Reintegrate the already solved footprint over shoulder-refined ribs.
    /// The original normal closure (depth and edges [m]) is unchanged.
    /// Each chord is the cell area divided by its own width; rescaling the
    /// quadrature sums preserves the original total area [m²] and Fz [N].
    pub(super) fn refine_ribs(
        &self,
        depth: V, // [m] road indentation from the unloaded crown
        force: V, // [N] total imposed normal force
        uniform: Vec<ContactRib<V>>,
        mesh: &LateralMesh,
    ) -> Vec<ContactRib<V>> {
        let Some(first) = uniform.first() else {
            return uniform;
        };
        assert_eq!(
            mesh.count(),
            uniform.len(),
            "reparametrise after changing nrows"
        );
        let c = V::from_f64;
        let last = uniform.last().unwrap();
        let left = first.center - c(0.5) * first.width;
        let right = last.center + c(0.5) * last.width;
        let span = right - left;
        let area = uniform
            .iter()
            .fold(V::ZERO, |sum, rib| sum + rib.area()); // [m²] integrated contact area
        let peak = self.peak_length_for_taper(depth, self.centre());
        let ribs = (0..mesh.count())
            .map(|i| {
                let [lo, hi] = mesh.bounds(i);
                let a = left + span * c(lo);
                let b = left + span * c(hi);
                let width = span * c(hi - lo); // [m] lateral interval width
                let (area, load) = self.integrate(depth, a, b, peak);
                ContactRib {
                    center: c(0.5) * (a + b),
                    width,
                    length: area / width,
                    normal_force: load,
                }
            })
            .collect();
        let mut ribs = normalized_ribs(ribs, force);
        let new_area = ribs
            .iter()
            .fold(V::ZERO, |sum, rib| sum + rib.area());
        if new_area > V::ZERO {
            let scale = area / new_area;
            for rib in &mut ribs {
                rib.length = rib.length * scale;
            }
        }
        ribs
    }

    /// Solve the geometric outline of contact for the current load and camber.
    pub fn outline(&self, depth: V, force: V, count: usize, ribs: usize) -> Vec<(V, V, V)> {
        let centre = self.centre(); // [m] centreline contact location
        let (left, right) = self.edges(depth, centre);
        let peak_length = self.peak_length_for_taper(depth, centre); // [m] longest contact chord
        let scale = if peak_length.is_some() {
            let width = (right - left) / V::from_f64(ribs as f64); // [m] lateral interval width
            let sum = (0..ribs).fold(V::ZERO, |f, i| {
                let a = left + V::from_f64(i as f64) * width;
                f + self.integrate(depth, a, a + width, peak_length).1
            });
            if sum > V::ZERO {
                force / sum
            } else {
                V::ZERO
            }
        } else {
            V::ONE
        };
        (0..=count)
            .map(|i| {
                let y = left + (right - left) * V::from_f64(i as f64 / count as f64);
                let drop = self.crown_terms(y).0;
                let (length, load) = self.section(depth - drop);
                (
                    y,
                    length,
                    self.taper_load(load, length, peak_length) * self.area_jacobian(y) * scale,
                )
            })
            .collect()
    }

    /// Return the footprint dimensions from the ring contact solution.
    #[cfg(test)]
    fn dimensions(&self, depth: V) -> (V, V) {
        let centre = self.centre(); // [m] centreline contact location
        let (left, right) = self.edges(depth, centre);
        let (length, _) = self.section(depth - self.crown_terms(centre).0);
        (length, right - left)
    }
}

/// Redistribute integrated rib loads to conserve the imposed normal force.
fn normalized_ribs<V: Scalar>(mut ribs: Vec<ContactRib<V>>, force: V) -> Vec<ContactRib<V>> {
    let sum = ribs
        .iter()
        .fold(V::ZERO, |f, rib| f + rib.normal_force);
    if !sum.is_finite() || sum <= V::ZERO {
        return Vec::new();
    }
    let scale = force / sum;
    for rib in &mut ribs {
        rib.normal_force = rib.normal_force * scale;
    }
    ribs
}

#[cfg(test)]
mod tests;
