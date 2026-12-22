//! Passive normal-load root solver for the tensioned-ring/contact geometry.
//! Uses safeguarded Newton and secant steps with the accepted Gauss quadrature.
//! Depths and edge positions [m], integrated load [N], load derivative [N/m].

use super::{LoadAtDepth, NormalLaw, SectionPatch, GAUSS};

impl SectionPatch<f64> {
    /// Solve the contact indentation from the geometric normal-load law.
    pub(super) fn geometric_depth<const KEEP_ROWS: bool>(
        &self,
        target: f64,
        centre: f64, // [m] centreline contact location
        count: usize,
        unrolled: Option<f64>,
        rows: &mut [[f64; 2]],
    ) -> Option<(f64, LoadAtDepth)> {
        let floor = self.crown_terms(centre).0;
        let residual_tolerance = self.tolerance.load_relative * target;
        let mut lo = floor;
        let mut hi = lo + 0.02;
        let mut depth = unrolled.filter(|&start| start > floor).unwrap_or(hi); // [m] road indentation from the unloaded crown
        let mut balance = self.geometric_load::<KEEP_ROWS>(depth, centre, count, None, rows)?;
        if (balance.load - target).abs() <= residual_tolerance
            && balance.slope.is_finite()
            && balance.slope > 0.0
        {
            return Some((depth, balance));
        }
        if balance.load >= target {
            hi = depth;
        } else {
            lo = depth;
            if !balance.slope.is_finite() || balance.slope <= 0.0 {
                return None;
            }
            hi = hi.max(depth + 2.0 * (target - balance.load) / balance.slope);
            let mut upper =
                self.geometric_load::<false>(hi, centre, count, Some(&balance), &mut [])?;
            for _ in 0..24 {
                if upper.load >= target {
                    break;
                }
                hi = floor + 2.0 * (hi - floor);
                upper = self.geometric_load::<false>(hi, centre, count, Some(&upper), &mut [])?;
            }
            if !(upper.load >= target) || !hi.is_finite() {
                return None;
            }
        }
        for _ in 0..12 {
            let residual = balance.load - target;
            if !balance.slope.is_finite() || balance.slope <= 0.0 {
                return None;
            }
            if residual.abs() <= residual_tolerance {
                return Some((depth, balance));
            }
            if residual > 0.0 {
                hi = depth;
            } else {
                lo = depth;
            }
            let newton = depth - residual / balance.slope;
            depth = if newton > lo && newton < hi {
                newton
            } else {
                0.5 * (lo + hi)
            };
            balance =
                self.geometric_load::<KEEP_ROWS>(depth, centre, count, Some(&balance), rows)?;
        }
        None
    }

    /// Follow the moving intersection from the last load trial. A shoulder can
    /// clip an edge, and the original bracket solver covers difficult roots.
    fn trial_edges(&self, depth: f64, centre: f64, previous: Option<&LoadAtDepth>) -> (f64, f64) {
        if depth <= self.crown_terms(centre).0 {
            return (centre, centre);
        }
        let edge = |side: f64, seed: Option<f64>| {
            let shoulder = side * self.half_width;
            let depth = self.edge_depth(depth, side).0; // [m] road indentation from the unloaded crown
            if self.crown_terms(shoulder).0 <= depth {
                return Some(shoulder);
            }
            let mut y = seed.unwrap_or(shoulder);
            for _ in 0..6 {
                let (clearance, slope, _) = self.crown_terms(y);
                if side * slope <= 0.0 {
                    break;
                }
                let step = (depth - clearance) / slope;
                let next = y + step;
                if !(side * next > side * centre && side * next < self.half_width) {
                    break;
                }
                if step.abs() <= self.tolerance.edge_step_m {
                    return Some(next);
                }
                y = next;
            }
            None
        };
        edge(-1.0, previous.map(|bounds| bounds.left))
            .zip(edge(1.0, previous.map(|bounds| bounds.right)))
            .unwrap_or_else(|| self.edges(depth, centre))
    }

    /// Load and depth derivative of the same Gauss quadrature, including
    /// the contribution from moving rib edges and quadrature nodes.
    pub(super) fn geometric_load<const KEEP_ROWS: bool>(
        &self,
        depth: f64, // [m] road indentation from the unloaded crown
        centre: f64, // [m] centreline contact location
        count: usize,
        previous: Option<&LoadAtDepth>,
        rows: &mut [[f64; 2]],
    ) -> Option<LoadAtDepth> {
        if matches!(self.law, NormalLaw::Tensioned { .. }) {
            return None;
        }
        let curvature = self.camber_cos / self.radius; // [1/m] ring curvature
        let (left, right) = self.trial_edges(depth, centre, previous);
        let edge_rate = |y: f64| {
            if y.abs() < self.half_width {
                self.edge_depth(depth, if y < centre { -1.0 } else { 1.0 })
                    .1
                    / self.crown_terms(y).1
            } else {
                0.0
            }
        };
        let (dl, dr) = (edge_rate(left), edge_rate(right));
        let width = (right - left) / count as f64; // [m] lateral interval width
        let dwidth = (dr - dl) / count as f64;
        let project_slope = -self.camber_sin / self.camber_cos;
        let (mut load, mut slope) = (0.0, 0.0);
        for i in 0..count {
            let a = left + i as f64 * width;
            let half = ((a + width) - a) * 0.5;
            let (mut line_load, mut line_area) = (0.0, 0.0);
            for (node, weight) in GAUSS {
                let y = a + half + half * node;
                let dy = dl + (i as f64 + 0.5 * (1.0 + node)) * dwidth;
                let (drop, drop_y, drop_yy) = self.crown_terms(y);
                let indent = depth - drop; // [m] local indentation
                if indent <= 0.0 {
                    continue;
                }
                let (jac, djac) = if self.project_road_area {
                    let jac = self.projected_area_jacobian(drop_y);
                    (
                        jac,
                        if jac > 0.0 {
                            project_slope * drop_yy * dy
                        } else {
                            0.0
                        },
                    )
                } else {
                    (1.0, 0.0)
                };
                let chord = 2.0 * (2.0 * indent / curvature).sqrt();
                let (line, line_rate) = self.geometric_line_load(indent, chord);
                let road_weight = weight * jac;
                line_load += line * road_weight;
                if KEEP_ROWS {
                    line_area += chord * road_weight;
                }
                let dline = line_rate * (1.0 - drop_y * dy);
                slope += weight * ((dline * jac + line * djac) * half + line * jac * dwidth * 0.5);
            }
            let row_load = line_load * half; // [N] normal force carried by the row
            load += row_load;
            if KEEP_ROWS {
                rows[i] = [line_area * half, row_load];
            }
        }
        Some(LoadAtDepth {
            load,
            slope,
            left,
            right,
        })
    }
}

/// Secant iteration with a bracket and a periodic bisection safeguard.
/// Bisection retains the bracket when interpolation stalls or overshoots.
pub(super) fn bracketed_zero(
    mut lo: f64,
    mut hi: f64,
    mut f_lo: f64,
    mut f_hi: f64,
    residual: impl Fn(f64) -> f64,
    tolerance: f64,
) -> f64 {
    if f_lo >= 0.0 {
        return lo;
    }
    if f_hi <= 0.0 {
        return hi;
    }
    let mut x = hi;
    let mut f = f_hi;
    let mut previous = lo;
    let mut f_previous = f_lo;
    for iteration in 0..=160 {
        let step = f * (x - previous) / (f - f_previous);
        if (step.abs() <= tolerance && iteration != 0) || f == 0.0 {
            return x;
        }
        if hi - lo <= 2.0 * tolerance {
            return if f_lo.abs() < f_hi.abs() { lo } else { hi };
        }
        let next = x - step;
        previous = x;
        f_previous = f;
        x = if iteration % 4 != 3 && next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
        f = residual(x);
        if f < 0.0 {
            lo = x;
            f_lo = f;
        } else {
            hi = x;
            f_hi = f;
        }
    }
    x
}
