//! Conservative transfer from shell contact to moving brush rows.
//!
//! Reconstructs pressure from reduced contact nodes, moves and resizes ribs, and preserves the
//! total normal load [N] while mapping footprint dimensions [m] and pressure [Pa].

use super::{ContactPassage, ContactRib, LateralMesh};
use prodeodiff::Scalar;

const PRESSURE_NODES: usize = 25; // [-] pressure reconstruction nodes on the positive half-chord
const PRESSURE_INTERVALS: usize = PRESSURE_NODES - 1; // [-] reconstruction intervals between pressure nodes

#[derive(Debug)]
pub(crate) struct PressureProfile<V> {
    half_length: V,                // [m] contact half-chord
    pressure: [V; PRESSURE_NODES], // [Pa] pressure at the reconstructed nodes
    integral: [V; PRESSURE_NODES], // [Pa m] longitudinal integral of pressure from patch centre
}

impl<V: Scalar> PressureProfile<V> {
    /// Construct the conservative longitudinal pressure representation from shell-node loads.
    fn new(mass: [V; PRESSURE_NODES], length: V, width: V) -> Self {
        let c = V::from_f64;
        let half_length = length * c(0.5); // [m] contact half-chord
        let step = half_length / c(PRESSURE_INTERVALS as f64); // [m] spacing of positive-side pressure nodes
        let pressure = mass.map(|f| f / (length * width / c(PRESSURE_INTERVALS as f64))); // [Pa] pressure at the reconstructed nodes
                                                                                          // The centre basis has half the integral of an interior basis on
                                                                                          // the positive side of the footprint. The end basis is unused.
        let mut pressure = pressure; // [Pa] pressure at the reconstructed nodes
        pressure[0] = pressure[0] * c(2.0);
        let mut integral = [V::ZERO; PRESSURE_NODES]; // [Pa m] longitudinal integral of pressure from patch centre
        for j in 1..PRESSURE_NODES {
            integral[j] = integral[j - 1] + c(0.5) * step * (pressure[j - 1] + pressure[j]);
        }
        Self {
            half_length,
            pressure,
            integral,
        }
    }

    /// Map a physical longitudinal position [m] to the normalised pressure coordinate.
    fn coordinate(&self, x: V) -> (usize, V) {
        let u = x.abs() / self.half_length * V::from_f64(PRESSURE_INTERVALS as f64);
        let lower = (u.to_f64() as usize).min(PRESSURE_INTERVALS - 1);
        (lower, (u - V::from_f64(lower as f64)).min(V::ONE))
    }

    /// Evaluate the local reconstructed pressure [Pa].
    pub(crate) fn pressure(&self, x: V) -> V {
        let (j, t) = self.coordinate(x);
        let [p, q] = [self.pressure[j], self.pressure[j + 1]];
        let blend = smooth_step(t);
        (V::ONE - blend) * p + blend * q
    }

    /// Evaluate the pressure integral used for conservative panel averaging.
    fn primitive(&self, x: V) -> V {
        let c = V::from_f64;
        let (j, t) = self.coordinate(x);
        let [p, q] = [self.pressure[j], self.pressure[j + 1]];
        let step = self.half_length / c(PRESSURE_INTERVALS as f64); // [m] spacing of positive-side pressure nodes
        let positive = self.integral[j] + step * (p * t + (q - p) * t * t * t * (V::ONE - c(0.5) * t));
        if x < V::ZERO {
            -positive
        } else {
            positive
        }
    }

    /// Average the reconstructed pressure [Pa] over the requested cell.
    pub(crate) fn mean_pressure(&self, midpoint: V, step: V) -> V {
        let half = V::from_f64(0.5) * step;
        ((self.primitive(midpoint + half) - self.primitive(midpoint - half)) / step).max(V::ZERO)
    }
}

struct ShellRow<V> {
    lateral_extent: V, // [m] contacted width of the transferred row
    area: V,
    mass: [V; PRESSURE_NODES], // [N] normal force assigned to pressure basis nodes
}

/// Evaluate the bounded smooth transition weight [-].
fn smooth_step<V: Scalar>(t: V) -> V {
    t * t * (V::from_f64(3.0) - V::from_f64(2.0) * t)
}

/// Saturate at an upper limit while preserving a continuous slope.
fn smooth_upper<V: Scalar>(x: V, upper: V, width: V) -> V {
    if x >= upper {
        return upper;
    }
    if x <= upper - width {
        return x;
    }
    let t = (upper - x) / width;
    upper - width * t * t * (V::from_f64(2.0) - t)
}

/// Length and first moment of the contact fraction over a unit interval.
fn contact_moments<V: Scalar>(a: V, b: V, band: V) -> (V, V) {
    let c = V::from_f64;
    if a.min(b) >= band {
        return (V::ONE, c(0.5));
    }
    if a.max(b) <= -band {
        return (V::ZERO, V::ZERO);
    }
    // Integrate the cubic transition exactly using three Gauss points.
    // Inside this transition the local gap varies linearly with position.
    let (lo, hi, full_length, full_moment) = if a.min(b) >= -band && a.max(b) <= band {
        (V::ZERO, V::ONE, V::ZERO, V::ZERO)
    } else {
        let end = |height: V| ((height - a) / (b - a)).max(V::ZERO).min(V::ONE);
        let (bottom, top) = (end(-band), end(band));
        let half = c(0.5);
        if b > a {
            (
                bottom,
                top,
                V::ONE - top,
                half * (V::ONE - top * top),
            )
        } else {
            (top, bottom, top, half * top * top)
        }
    };
    let width = hi - lo;
    let mut length = full_length;
    let mut moment = full_moment;
    for (x, weight) in [
        (0.1127016653792583, 5.0 / 18.0),
        (0.5, 4.0 / 9.0),
        (0.8872983346207417, 5.0 / 18.0),
    ] {
        let t = lo + c(x) * width;
        let u = c(0.5) * (V::ONE + (a + (b - a) * t) / band);
        let fill = c(weight) * width * smooth_step(u);
        length = length + fill;
        moment = moment + t * fill;
    }
    (length, moment)
}

/// CDF of the quadratic B-spline with unit mass, centred at zero.
fn quadratic_cdf<V: Scalar>(x: V) -> V {
    let c = V::from_f64;
    let d = x.abs();
    let tail = if d <= c(0.5) {
        c(0.5) - d * (c(0.75) - d * d / c(3.0))
    } else {
        let t = (c(1.5) - d).max(V::ZERO);
        t * t * t / c(6.0)
    };
    if x >= V::ZERO {
        V::ONE - tail
    } else {
        tail
    }
}

/// Add the normal force [N] from a longitudinal shell cell to the reconstructed strip pressure.
fn add_longitudinal_load<V: Scalar>(
    mass: &mut [V; PRESSURE_NODES],
    position: V,
    spacing: V,
    load: V, // [N] normal load assigned to the pressure reconstruction
) {
    let c = V::from_f64;
    let width = (c(0.125) * spacing).min(c(0.5));
    let centre = smooth_upper(position, V::ONE, width) / spacing;
    // Reflect the pressure at midspan. At the free edge, normalise over
    // the part of the pressure basis inside the reconstructed footprint.
    let cumulative = |x| quadratic_cdf(x / spacing - centre) + quadratic_cdf(x / spacing + centre) - V::ONE;
    let scale = load / cumulative(V::ONE);
    let mut previous = V::ZERO;
    for (j, node) in mass[..PRESSURE_INTERVALS].iter_mut().enumerate() {
        let next = if j + 1 == PRESSURE_INTERVALS {
            V::ONE
        } else {
            c((j as f64 + 0.5) / PRESSURE_INTERVALS as f64)
        };
        let fraction = cumulative(next);
        *node = *node + scale * (fraction - previous);
        previous = fraction;
    }
}

/// Map the reduced shell contact to moving brush rows while conserving total force.
pub(super) fn moving_rows<V: Scalar, const N: usize>(
    closure: &[[V; N]],
    loads: &[V],
    radii: &[V],
    x: &[f64; N], // x/r at the shell's longitudinal nodes, starting at midspan
    x_edge: f64,
    dy: V, // spacing of the shell rows in tread coordinates
    cos: V,
    band: V,       // normal closure uncertainty from the longitudinal spacing
    area_limit: V, // Fz / inflation pressure
    count: usize,
    mesh: Option<&LateralMesh>,
) -> (ContactPassage<V>, V, V) {
    let c = V::from_f64;
    let reach: Vec<_> = closure
        .iter()
        .map(|row| row.iter().copied().reduce(V::max).unwrap())
        .collect();
    let mut lateral_width = V::ZERO;
    let mut lateral_moment = V::ZERO;
    let shell_rows: Vec<_> = closure
        .iter()
        .zip(loads.chunks_exact(N))
        .zip(radii)
        .enumerate()
        .map(|(i, ((gaps, loads), &radius))| {
            let reach_i = reach[i];
            let other_left = i
                .checked_sub(1)
                .map_or(reach_i + (reach_i - reach[1]), |j| reach[j]);
            let other_right = reach
                .get(i + 1)
                .copied()
                .unwrap_or_else(|| reach_i + (reach_i - reach[i - 1]));
            let left = c(0.5) * (reach_i + other_left);
            let right = c(0.5) * (reach_i + other_right);
            let centre = c(i as f64);
            let lateral_extent = [(left, reach_i, centre - c(0.5)), (reach_i, right, centre)] // [m] contacted width of the transferred row
                .into_iter()
                .fold(V::ZERO, |width, (a, b, origin)| {
                    let (fraction, moment) = contact_moments(a, b, band);
                    let width_increment = c(0.5) * fraction;
                    lateral_moment = lateral_moment + width_increment * origin + c(0.25) * moment;
                    width + width_increment
                });
            lateral_width = lateral_width + lateral_extent;

            // Sum the connected lengths of the closed intervals. A distant
            // node contributes its local width as it loads.
            let mut half_length = V::ZERO; // [m] contact half-chord
            for j in 1..N {
                let (fraction, _) = contact_moments(gaps[j - 1], gaps[j], band);
                half_length = half_length + fraction * c(x[j] - x[j - 1]);
            }
            let next =
                gaps[N - 1] + (gaps[N - 1] - gaps[N - 2]) * c((x_edge - x[N - 1]) / (x[N - 1] - x[N - 2]));
            let (fraction, _) = contact_moments(gaps[N - 1], next, band);
            half_length = half_length + fraction * c(x_edge - x[N - 1]);
            let mut mass = [V::ZERO; PRESSURE_NODES]; // [N] normal force assigned to pressure basis nodes
            if half_length > V::ZERO {
                let spacing = c(x[1]) / half_length;
                for (&coordinate, &load) in x.iter().zip(loads) {
                    if load > V::ZERO {
                        add_longitudinal_load(
                            &mut mass,
                            c(coordinate) / half_length,
                            spacing,
                            load,
                        );
                    }
                }
            }
            ShellRow {
                lateral_extent,
                area: c(2.0) * radius * half_length * lateral_extent * dy / cos,
                mass,
            }
        })
        .collect();

    let mut passage = ContactPassage {
        ribs: Vec::with_capacity(count),
        pressure_curvature: None,
        shell_flattening: None,
        profiles: Some(Vec::with_capacity(count)),
        section: None,
        nominal_roll: None,
    };
    if lateral_width <= V::ZERO {
        return (passage, V::ZERO, V::ZERO);
    }
    let footprint_area = shell_rows
        .iter()
        .fold(V::ZERO, |sum, row| sum + row.area); // [m²] total footprint area
    let ratio = footprint_area / area_limit;
    // A C1 cap enforces the minimum mean pressure through lift-off. It
    // scales the contour chords while preserving every transferred load.
    const CAP_WIDTH: f64 = 0.02; // [-] normalized smooth cap width
    let area_scale = if ratio <= c(1.0 - CAP_WIDTH) {
        V::ONE
    } else if ratio >= c(1.0 + CAP_WIDTH) {
        V::ONE / ratio
    } else {
        let remaining = c(1.0 + CAP_WIDTH) - ratio;
        (V::ONE - remaining * remaining / c(4.0 * CAP_WIDTH)) / ratio
    };
    let left = lateral_moment / lateral_width - c(0.5) * lateral_width;
    let row_step = lateral_width / c(count as f64); // [m] spacing of moving lateral rows
    let mut max_length = V::ZERO; // [m] maximum longitudinal contact length
    let right = left + lateral_width;
    let mut lateral = Vec::with_capacity(shell_rows.len());
    for i in 0..shell_rows.len() {
        // The lateral basis extends past the contour and is integrated only
        // inside it. Limit its offset if the footprint has disconnected contact.
        let width = c(0.25);
        let centre = -smooth_upper(-c(i as f64), c(1.0) - left, width);
        let centre = smooth_upper(centre, right + c(1.0), width);
        let base = quadratic_cdf(left - centre);
        let integral = quadratic_cdf(right - centre) - base; // [Pa m] longitudinal integral of pressure from patch centre
        lateral.push((centre, base, integral, V::ZERO));
    }
    for row in 0..count {
        let (edge, step) = mesh.map_or_else(
            || (left + c((row + 1) as f64) * row_step, row_step),
            |mesh| {
                let [lo, hi] = mesh.bounds(row);
                (
                    left + lateral_width * c(hi),
                    lateral_width * c(hi - lo),
                )
            },
        );
        let width = step * dy / cos;
        let mut mass = [V::ZERO; PRESSURE_NODES]; // [N] normal force assigned to pressure basis nodes
        let mut area = V::ZERO;
        for (source, (centre, base, integral, previous)) in shell_rows.iter().zip(&mut lateral) {
            if source.lateral_extent <= V::ZERO {
                continue;
            }
            let cumulative = if row + 1 == count {
                V::ONE
            } else {
                (quadratic_cdf(edge - *centre) - *base) / *integral
            };
            let weight = cumulative - *previous;
            *previous = cumulative;
            area = area + weight * source.area;
            for (sum, node) in mass.iter_mut().zip(source.mass) {
                *sum = *sum + weight * node;
            }
        }
        let length = area * area_scale / width;
        let normal_force = mass
            .iter()
            .copied()
            .fold(V::ZERO, |sum, f| sum + f); // [N] integrated rib load
        let center = (edge - c(0.5) * (step + c((closure.len() - 1) as f64))) * dy;
        max_length = max_length.max(length);
        passage.ribs.push(ContactRib {
            center,
            width,
            length,
            normal_force,
        });
        passage
            .profiles
            .as_mut()
            .unwrap()
            .push(if length > V::ZERO {
                PressureProfile::new(mass, length, width)
            } else {
                PressureProfile::new(mass, V::ONE, V::ONE)
            });
    }
    (passage, lateral_width * dy / cos, max_length)
}
