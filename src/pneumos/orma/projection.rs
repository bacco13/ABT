//! Structural pressure projection from the prestressed shell onto moving contact ribs.
//!
//! Initialises strip kernels, Fourier modal blocks and optional acceleration tables. Runtime
//! contact equilibrium redistributes normal force [N] to satisfy projected clearance [m],
//! applies roll and publishes a pressure passage without a fresh shell factorisation.

mod chord_basis;
mod contracted;
pub(crate) mod flattening;
mod kernel;
mod matrix;
mod modal;
mod pressure_equilibrium;
pub(super) mod reduced;
pub(super) mod roll;
mod table;
mod width_basis;

pub(in crate::pneumos) use self::modal::belt_shear_compliance;
pub(in crate::pneumos) use self::modal::{modal_stiffness, strip_compliance, Block};
use super::{ContactRib, LateralMesh, NormalLaw, SectionPatch};
use crate::pneumos::inline_buffer::InlineBuffer;
use crate::pneumos::natural::{ContactMeridian, NaturalSection};
use matrix::{RibBuffer, RibMatrix};
use prodeodiff::Scalar;

/// [-] Fixed maximum number of shell harmonics in the condensed blocks.
const MODES: usize = 32; // [-] Fixed maximum number of shell harmonics in the condensed blocks

/// Requested pressure and roll resolution, resolved once before projection.
/// The compile-time maximum remains fixed for the contracted fast path.
pub(super) struct ProjectionResolution {
    pub pressure: usize,
    pub roll: usize,
}

impl ProjectionResolution {
    /// Read the pressure-projection configuration and numerical options.
    pub(super) fn from_setup(setup: &crate::pneumos::CornerSetup<'_>) -> Self {
        let maximum = MODES as f64;
        let pressure = setup // [-] number of retained normal-pressure modes
            .get("shell_projection_modes", maximum)
            .clamp(1.0, maximum);
        let roll = setup
            .get("shell_roll_modes", pressure)
            .clamp(1.0, maximum); // [-] number of retained shell-roll modes
        Self {
            pressure: pressure as usize,
            roll: roll as usize,
        }
    }
}

#[derive(Debug)]
struct Strip {
    left: f64,
    right: f64,
    radius: f64, // [m] physical radius
    slope: f64,
}

struct RoadStrip<V> {
    left: V,
    right: V,
    radius: V, // [m] physical radius
    projection: V,
    centre_gap: V, // [m] road-normal clearance at strip centre
}

pub(super) struct ShellProjection {
    strips: Vec<Strip>,
    chord_kernels: Vec<contracted::ChordKernel>,
    chord_basis: Option<chord_basis::ChordBasis>,
    mode_count: usize,
    pressure_smoothing: f64, // [-] fraction of mean residual hat force
    roll: roll::RollInfluence,
    table: Option<table::KernelTable>,
    pub(super) reduced: Option<reduced::ReducedShell>,
    pub(super) flattening: Option<flattening::ShellFlattening>,
    reference_radius: f64,     // [m] reference inflated centre radius
    minimum_radius: f64,       // [m] minimum unloaded crown radius
    reference_half_width: f64, // [m] reference inflated crown half-width
    reference_crown: [f64; 3], // [m] reference even crown-drop polynomial coefficients
}

impl std::fmt::Debug for ShellProjection {
    /// Display a compact description of the precomputed shell projection.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ShellProjection")
            .field("strips", &self.strips.len())
            .field("modes", &self.mode_count)
            .finish()
    }
}

impl ShellProjection {
    /// Initialise the pressure, roll and optional flattening operators from the prestressed
    /// meridian.
    pub fn new(
        meridian: &ContactMeridian,
        section: &NaturalSection,
        mode_count: usize,
        roll_mode_count: usize,
        tabulate: bool,
        compress: bool,
        reduced: Option<reduced::ReducedShell>,
        flattening_enabled: [bool; 2],
        flattening_modes: usize,
        pressure_smoothing: f64,
    ) -> Result<Self, &'static str> {
        let shoulder = section.shoulder_index;
        let tread = section.radius - section.inflated[0][0]; // [m] tread offset above the structural radius
        let first = meridian.inflated.len() / 2 - shoulder;
        let strips: Vec<_> = meridian.inflated[first..=first + 2 * shoulder]
            .windows(2)
            .map(|e| Strip {
                left: e[0][1],
                right: e[1][1],
                radius: 0.5 * (e[0][0] + e[1][0]) + tread,
                slope: (e[1][0] - e[0][0]) / (e[1][1] - e[0][1]),
            })
            .collect();
        let modes = (0..=mode_count
            .max(roll_mode_count)
            .max(if flattening_enabled.iter().any(|x| *x) {
                flattening_modes
            } else {
                0
            }))
            .map(|mode| {
                strip_compliance(
                    meridian,
                    section.pressure,
                    0.0,
                    first,
                    strips.len(),
                    mode,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        let strip_kernels: Vec<_> = (0..strips.len() * strips.len())
            .map(|pair| {
                std::array::from_fn(|n| {
                    modes
                        .get(n)
                        .map_or([[0.0; 3]; 3], |blocks| blocks[pair])
                })
            })
            .collect();
        let roll = roll::RollInfluence::new(&strips, &strip_kernels, roll_mode_count);
        let table = tabulate.then(|| table::KernelTable::new(&strip_kernels, strips.len(), mode_count + 1));
        let minimum_radius = strips // [m] minimum unloaded crown radius
            .iter()
            .map(|s| s.radius)
            .fold(f64::INFINITY, f64::min);
        let chord_basis =
            (compress && !tabulate && (4..=chord_basis::MAX_PRESSURE_MODES).contains(&mode_count))
                .then(|| chord_basis::ChordBasis::new(&strip_kernels, strips.len(), mode_count));
        let flattening = flattening_enabled.iter().any(|x| *x).then(|| {
            flattening::ShellFlattening::new(
                &strips,
                &strip_kernels,
                flattening_modes,
                0.5 * section.belt_width,
                flattening_enabled,
            )
        });
        Ok(Self {
            strips,
            flattening,
            chord_kernels: strip_kernels
                .iter()
                .map(|blocks| contracted::ChordKernel::new(&blocks[..=mode_count]))
                .collect(),
            chord_basis,
            mode_count,
            pressure_smoothing,
            roll,
            table,
            reduced,
            reference_radius: section.radius,
            minimum_radius,
            reference_half_width: 0.5 * section.belt_width,
            reference_crown: section.crown,
        })
    }

    /// Fit nonnegative rib forces in the fixed footprint, with the exact
    /// prescribed resultant. The ordinary rib load is a lift-off fallback.
    /// Load-conserving projection of the condensed shell onto contact ribs.
    ///
    /// Solve for nonnegative coefficients F_i [N] with sum(F_i)=Fz,
    /// minimizing complementary energy 0.5*F^T*C*F + gap^T*F [J].
    /// C [m/N] is the projected shell compliance; gap [m] the
    /// relative geometric clearance. For a road-area footprint, keep
    /// pressure*area as the membrane-supported baseline and solve only
    /// the structural remainder with nonnegative overlapping pressure hats.
    /// Selected active-set derivatives use the existing implicit solve.
    pub(super) fn distribute<V: Scalar>(
        &self,
        patch: &SectionPatch<V>,
        depth: V, // [m] normal approach
        force: V, // [N] total imposed structural normal load
        ribs: &mut [ContactRib<V>],
        mesh: Option<&LateralMesh>,
        differentiate: bool,
    ) {
        if ribs.len() < 2 || force <= V::ZERO {
            return;
        }
        let sin = patch.camber_sin;
        let cos = patch.camber_cos;
        if patch.half_width <= V::ZERO {
            return;
        }
        // The membrane-with-casing solution has already chosen the footprint.
        // Keep the inflation-supported load spread by area and project the
        // remaining structural load into that fixed contact.
        let baseline = match (patch.law, patch.project_road_area) {
            (NormalLaw::Membrane { pressure, .. } | NormalLaw::CltBending { pressure, .. }, true) => {
                let area = ribs
                    .iter()
                    .fold(V::ZERO, |sum, rib| sum + rib.area());
                if area <= V::ZERO {
                    return;
                }
                let mean = force / area;
                if mean <= pressure || force - pressure * area <= force * V::from_f64(1.0e-10) {
                    for rib in ribs {
                        rib.normal_force = mean * rib.area();
                    }
                    return;
                }
                let mut loads = RibBuffer::new(V::ZERO); // [N] normal load associated with each contact rib
                loads.extend(ribs.iter().map(|rib| pressure * rib.area()));
                Some(loads)
            }
            _ => None,
        };
        let residual_force = baseline.as_ref().map_or(force, |loads| {
            // [N] normal load remaining after inflation support
            force
                - loads
                    .iter()
                    .fold(V::ZERO, |sum, &load| sum + load)
        });
        if residual_force <= V::ZERO {
            return;
        }
        let strips = self.road_strips(patch, sin, cos);
        let Some(support) = ribs
            .iter()
            .map(|rib| Self::pressure_shape(rib, patch, depth, &strips))
            .collect::<Option<Vec<_>>>()
        else {
            return;
        };
        let mut gap = RibBuffer::new(V::ZERO); // [m] relative road clearance
        gap.extend(support.iter().map(|s| s.gap));
        let direct = || {
            if differentiate {
                self.chord_compliance_first_order(&support, sin, cos)
            } else if std::any::type_name::<V>() == "f64" {
                self.chord_compliance_direct::<_, true>(&support, sin, cos)
            } else {
                self.chord_compliance_direct::<_, false>(&support, sin, cos)
            }
        };
        let blend_with_direct = |mut result: RibMatrix<V>, weight: V| {
            if weight < V::ONE {
                let exact = direct();
                for (row, exact) in result.rows_mut().zip(exact.rows()) {
                    for (value, &exact) in row.iter_mut().zip(exact) {
                        *value = exact + weight * (*value - exact);
                    }
                }
            }
            result
        };
        let tabulated = self
            .table
            .as_ref()
            .filter(|_| !patch.nested_scalar)
            .and_then(|table| {
                let mut radius = V::from_f64(self.minimum_radius); // [m] physical radius
                if patch.project_road_area {
                    // A lower bound on every advected strip radius. This keeps
                    // the blend independent of which strips happen to overlap.
                    radius = radius + (patch.radius - V::from_f64(self.reference_radius));
                    for (&value, reference) in patch.crown.iter().zip(self.reference_crown) {
                        radius = radius - (value - V::from_f64(reference)).abs();
                    }
                }
                if radius <= V::ZERO {
                    return None;
                }
                let max_angle = patch.longest_chord(depth) / (V::from_f64(2.0) * radius);
                let weight = table::interpolation_weight(max_angle);
                if weight <= V::ZERO {
                    return None;
                }
                let result = table.compliance(&support, sin, cos, differentiate)?;
                Some(blend_with_direct(result, weight))
            });
        let approximate = tabulated.or_else(|| {
            self.chord_basis.as_ref().and_then(|basis| {
                let weight = chord_basis::ChordBasis::blend(&support);
                if weight <= V::ZERO {
                    return None;
                }
                Some(blend_with_direct(
                    basis.compliance(&support, sin, cos),
                    weight,
                ))
            })
        });
        let mut compliance = approximate.unwrap_or_else(direct); // [m/N] projected structural normal compliance
        if let Some(base) = &baseline {
            for (gap, row) in gap.iter_mut().zip(compliance.rows()) {
                for (&influence, &base_load) in row.iter().zip(base.iter()) {
                    *gap = *gap + influence * base_load;
                }
            }
        }
        if patch.project_road_area {
            // Solve over overlapping linear pressure hats. The cell average
            // matrix W maps their nonnegative coefficients back to rib loads.
            average_rib_basis(&mut gap, mesh, true);
            for row in compliance.rows_mut() {
                average_rib_basis(row, mesh, true);
            }
            average_rib_rows(&mut compliance, mesh);
        }
        let loads = if patch.project_road_area && self.pressure_smoothing > 0.0 {
            // [N] normal load associated with each contact rib
            // Rounded structural support retains the membrane baseline and
            // the exact normal resultant. An invalid numerical solve is
            // reported, with a conservative hard-contact fallback.
            pressure_equilibrium::smooth_residual_loads(
                &compliance,
                &gap,
                residual_force,
                self.pressure_smoothing,
                patch.nested_scalar,
            )
            .or_else(|| {
                eprintln!("smooth pressure equilibrium failed; using hard pressure equilibrium");
                if differentiate {
                    implicit_loads(&compliance, &gap, residual_force)
                } else {
                    equilibrium(&compliance, &gap, residual_force).map(|result| result.forces)
                }
            })
        } else if differentiate {
            implicit_loads(&compliance, &gap, residual_force)
        } else {
            equilibrium(&compliance, &gap, residual_force).map(|result| result.forces)
        };
        if let Some(mut loads) = loads {
            if patch.project_road_area {
                average_rib_basis(&mut loads, mesh, false);
            }
            if let Some(base) = baseline {
                for (load, &base_load) in loads.iter_mut().zip(base.iter()) {
                    *load = *load + base_load;
                }
            }
            for (rib, &load) in ribs.iter_mut().zip(loads.iter()) {
                rib.normal_force = load;
            }
        }
    }

    /// Project current rib geometry onto the underlying material strips using camber.
    fn road_strips<V: Scalar>(&self, patch: &SectionPatch<V>, sin: V, cos: V) -> Vec<RoadStrip<V>> {
        let c = V::from_f64;
        let (width_scale, radius_change, [dc2, dc4, dc6]) = if patch.project_road_area {
            (
                patch.half_width / c(self.reference_half_width),
                patch.radius - c(self.reference_radius),
                std::array::from_fn(|i| patch.crown[i] - c(self.reference_crown[i])),
            )
        } else {
            (V::ONE, V::ZERO, [V::ZERO; 3])
        };
        self.strips
            .iter()
            .map(|strip| {
                // Advect the parametrised meridian strips with the change in
                // the unloaded rotating crown. Modal compliance stays fixed.
                let mid_y_ref = 0.5 * (strip.left + strip.right);
                let mid_y = c(mid_y_ref) * width_scale;
                let u = c(mid_y_ref / self.reference_half_width);
                let u2 = u * u;
                let radius = c(strip.radius) + radius_change - u2 * (dc2 + u2 * (dc4 + u2 * dc6)); // [m] physical radius
                let slope_change = u * (c(2.0) * dc2 + u2 * (c(4.0) * dc4 + u2 * c(6.0) * dc6))
                    / c(self.reference_half_width);
                let slope = (c(strip.slope) - slope_change) / width_scale;
                RoadStrip {
                    left: c(strip.left) * width_scale,
                    right: c(strip.right) * width_scale,
                    radius,
                    projection: cos + sin * slope,
                    centre_gap: mid_y * (sin + patch.shear_roll),
                }
            })
            .collect()
    }

    /// Evaluate the shell normal compliance projected onto the current rib chords and pressure
    /// profile.
    fn pressure_shape<V: Scalar>(
        rib: &ContactRib<V>,
        patch: &SectionPatch<V>,
        depth: V, // [m] normal approach
        strips: &[RoadStrip<V>],
    ) -> Option<PressureShape<V>> {
        let c = V::from_f64;
        let half = c(0.5) * rib.width;
        let rib_left = rib.center - half;
        let rib_right = rib.center + half;
        let mut basis = InlineBuffer::new(StripWeight {
            index: 0,
            angle: V::ZERO,
            weight: V::ZERO,
        });
        let mut sum = V::ZERO;
        let mut gap = V::ZERO; // [m] relative road clearance
                               // Integrate continuous material-strip hats over the moving rib.
                               // A piecewise-constant strip overlap has a slope jump when a rib
                               // edge crosses a shell strip. The hat has zero weight at its
                               // outer support, so the load and its first derivative join smoothly.
                               // Each pair of neighbouring hats sums to one.
        let centre = |strip: &RoadStrip<V>| c(0.5) * (strip.left + strip.right);
        for (index, strip) in strips.iter().enumerate() {
            let mid = centre(strip);
            let left = if index == 0 {
                strip.left
            } else {
                centre(&strips[index - 1])
            };
            let right = if index + 1 == strips.len() {
                strip.right
            } else {
                centre(&strips[index + 1])
            };
            if right <= rib_left || left >= rib_right {
                continue;
            }
            let [overlap, moment] = width_basis::strip_hat_moments(
                [rib_left, rib_right],
                [left, mid, right],
                [index == 0, index + 1 == strips.len()],
            );
            if overlap <= V::ZERO {
                continue;
            }
            let y = moment / overlap;
            let length = patch.chord_at(depth, y);
            let weight = overlap * length * strip.projection;
            if weight <= V::ZERO {
                continue;
            }
            // Closed-form cosine transform of a parabolic pressure chord
            // with the small-angle x = r*phi geometry.
            let angle = length / (c(2.0) * strip.radius); // [rad] contact half-chord angle
            let angle2 = angle * angle; // [rad²] squared chord half-angle
            let first = if angle.abs() < c(0.5) {
                small_chord_transform(angle2)
            } else {
                c(3.0) * (angle.sin() - angle * angle.cos()) / (angle2 * angle)
            };
            gap = gap + weight * (patch.radius - strip.radius * patch.camber_cos * first + strip.centre_gap);
            sum = sum + weight;
            basis.push(StripWeight { index, angle, weight });
        }
        if sum <= V::ZERO {
            return None;
        }
        let inverse = V::ONE / sum;
        for part in basis.iter_mut() {
            part.weight = part.weight * inverse;
        }
        Some(PressureShape {
            gap: gap / sum,
            strips: basis,
        })
    }
}

/// Apply the pressure-hat map W to loads [N] or W^T to gaps [m] or
/// compliance rows [m/N]. The uniform case retains the original arithmetic.
fn average_rib_basis<V: Scalar>(values: &mut [V], mesh: Option<&LateralMesh>, transpose: bool) {
    let mut previous = values[0];
    for i in 0..values.len() {
        let current = values[i];
        let next = values.get(i + 1).copied().unwrap_or(current);
        values[i] = hat_average(previous, current, next, i, mesh, transpose);
        previous = current;
    }
}

/// Apply W^T along the other axis of W^T C W [m/N].
fn average_rib_rows<V: Scalar>(matrix: &mut RibMatrix<V>, mesh: Option<&LateralMesh>) {
    for column in 0..matrix.len() {
        let mut previous = matrix[0][column];
        for i in 0..matrix.len() {
            let current = matrix[i][column];
            let next = if i + 1 == matrix.len() {
                current
            } else {
                matrix[i + 1][column]
            };
            matrix[i][column] = hat_average(previous, current, next, i, mesh, true);
            previous = current;
        }
    }
}

/// Three adjacent cell contributions. On a nonuniform grid W is not
/// symmetric: transpose uses a single source column, forward uses a row.
/// The map preserves total load and its transpose preserves constant gaps.
fn hat_average<V: Scalar>(
    previous: V,
    current: V,
    next: V,
    i: usize,
    mesh: Option<&LateralMesh>,
    transpose: bool,
) -> V {
    let c = V::from_f64;
    if let Some(mesh) = mesh {
        let [mut left, middle, mut right] = mesh.hat(i);
        if !transpose {
            left = i.checked_sub(1).map_or(0.0, |j| mesh.hat(j)[2]);
            right = if i + 1 < mesh.count() {
                mesh.hat(i + 1)[0]
            } else {
                0.0
            };
        }
        c(left) * previous + c(middle) * current + c(right) * next
    } else {
        current + c(0.125) * ((previous - current) + (next - current))
    }
}

#[derive(Clone, Copy)]
struct StripWeight<V> {
    index: usize,
    angle: V, // [rad] contact half-chord angle
    weight: V,
}

struct PressureShape<V> {
    gap: V, // [m] relative road clearance
    strips: InlineBuffer<StripWeight<V>, 4>,
}

/// Evaluate normalized chord pressure Fourier weights up to the selected harmonic order.
fn chord_harmonics<V: Scalar>(angle: V, count: usize) -> [V; MODES + 2] {
    let c = V::from_f64;
    let cosine = angle.cos();
    let sine = angle.sin();
    let inverse = kernel::inverse_chord_angle(angle, count);
    let inverse_cube = inverse * inverse * inverse;
    let mut previous_cos = V::ONE;
    let mut previous_sin = V::ZERO;
    std::array::from_fn(|mode| {
        if mode >= count {
            return V::ZERO;
        }
        let phase = c(mode as f64) * angle;
        let value = if phase.abs() < c(0.5) {
            small_chord_transform(phase * phase)
        } else {
            (previous_sin - phase * previous_cos) * (inverse_cube * c(kernel::MODE_FACTORS[mode][1]))
        };
        (previous_cos, previous_sin) = (
            previous_cos * cosine - previous_sin * sine,
            previous_sin * cosine + previous_cos * sine,
        );
        value
    })
}

/// Evaluate the short-chord expansion of the normalized pressure transform.
fn small_chord_transform<V: Scalar>(phase2: V) -> V {
    let c = V::from_f64;
    // Series for 3(sin(z) - z cos(z))/z³.
    V::ONE
        + phase2
            * (c(-0.1)
                + phase2 * (c(1.0 / 280.0) + phase2 * (c(-1.0 / 15120.0) + phase2 * c(1.0 / 1330560.0))))
}

/// Compute the regularisation and tolerance scales of the contact compliance.
fn regularization<V: Scalar>(compliance: &RibMatrix<V>) -> (V, V) {
    let scale = (0..compliance.len()).fold(V::ZERO, |value, i| value.max(compliance[i][i]));
    (scale, V::from_f64(1e-10) * scale)
}

struct Equilibrium<V> {
    forces: RibBuffer<V>,
    active: RibBuffer<usize>,
    lower: RibMatrix<V>,
    unit: RibBuffer<V>,
    depth: V, // [m] normal approach
}

/// Solve the nonnegative, force-conserving structural pressure redistribution.
fn equilibrium<V: Scalar>(
    compliance: &RibMatrix<V>,
    gap: &[V],
    force: V, // [N] total imposed structural normal load
) -> Option<Equilibrium<V>> {
    contact_equilibrium(compliance, gap, force, true)
}

/// Find the unilateral active support, common normal displacement and rib loads for the imposed
/// force.
fn contact_equilibrium<V: Scalar>(
    compliance: &RibMatrix<V>,
    gap: &[V],
    force: V, // [N] total imposed structural normal load
    try_all: bool,
) -> Option<Equilibrium<V>> {
    // Rib functions can become nearly coincident at lift-off.
    let (scale, ridge) = regularization(compliance);
    let mut lower = RibMatrix::zero(gap.len());
    let solve = |active: &[usize], lower: &RibMatrix<V>| {
        let mut unit = RibBuffer::filled(active.len(), V::ONE);
        lower.solve_in_place(&mut unit);
        let mut loads = RibBuffer::new(V::ZERO); // [N] normal load associated with each contact rib
        loads.extend(active.iter().map(|&i| gap[i]));
        lower.solve_in_place(&mut loads);
        let sum = |values: &[V]| values.iter().fold(V::ZERO, |total, &v| total + v);
        let depth = (force + sum(&loads)) / sum(&unit); // [m] normal approach
        for (load, &u) in loads.iter_mut().zip(unit.iter()) {
            *load = depth * u - *load;
        }
        (loads, depth, unit)
    };

    let mut active = RibBuffer::new(0);
    if try_all {
        active.extend(0..gap.len());
        if lower
            .factor_active(compliance, &active, ridge)
            .is_some()
        {
            let (forces, depth, unit) = solve(&active, &lower);
            if forces.iter().all(|&v| v >= V::ZERO) {
                return Some(Equilibrium {
                    forces,
                    active,
                    lower,
                    unit,
                    depth,
                });
            }
        }
        active.clear();
    }
    let first = (0..gap.len()).min_by(|&i, &j| gap[i].to_f64().total_cmp(&gap[j].to_f64()))?;
    active.push(first);
    let mut selected = RibBuffer::filled(gap.len(), false);
    selected[first] = true;
    lower.factor_active(compliance, &active, ridge)?;
    let mut loads = RibBuffer::filled(1, force); // [N] normal load associated with each contact rib
    let tolerance = V::from_f64(1e-10) * (V::ONE + force * scale);
    for _ in 0..(8 * gap.len() + 16) {
        let (trial, depth, unit) = solve(&active, &lower);
        if let Some((leaving, step)) = trial
            .iter()
            .enumerate()
            .filter(|&(_, &f)| f < V::ZERO)
            .map(|(i, &f)| (i, loads[i] / (loads[i] - f)))
            .min_by(|a, b| a.1.to_f64().total_cmp(&b.1.to_f64()))
        {
            for (f, &candidate) in loads.iter_mut().zip(trial.iter()) {
                *f = (*f + step * (candidate - *f)).max(V::ZERO);
            }
            selected[active.remove(leaving)] = false;
            loads.remove(leaving);
            lower.factor_active(compliance, &active, ridge)?;
            continue;
        }
        loads = trial;
        let entering = (0..gap.len())
            .filter(|&j| !selected[j])
            .map(|j| {
                let residual = active
                    .iter()
                    .zip(loads.iter())
                    .fold(gap[j] - depth, |r, (&i, &f)| {
                        r + compliance[j][i] * f
                    });
                (j, residual)
            })
            .min_by(|a, b| a.1.to_f64().total_cmp(&b.1.to_f64()));
        if let Some((index, residual)) = entering {
            if residual < -tolerance {
                // Border the retained Cholesky factor when one cell enters.
                // A cell leaving is rarer and refactors the smaller support.
                let border = active.len();
                for (j, &old) in active.iter().enumerate() {
                    let sum = lower[border][..j]
                        .iter()
                        .zip(&lower[j][..j])
                        .fold(V::ZERO, |v, (&a, &b)| v + a * b);
                    lower[border][j] = (compliance[index][old] - sum) / lower[j][j];
                }
                let norm = lower[border][..border]
                    .iter()
                    .fold(V::ZERO, |sum, &v| sum + v * v);
                let pivot = compliance[index][index] + ridge - norm;
                if !pivot.is_finite() || pivot <= V::ZERO {
                    return None;
                }
                lower[border][border] = pivot.sqrt();
                active.push(index);
                selected[index] = true;
                loads.push(V::ZERO);
                continue;
            }
        }
        let mut result = RibBuffer::filled(gap.len(), V::ZERO);
        for (&i, &load) in active.iter().zip(loads.iter()) {
            result[i] = load;
        }
        return Some(Equilibrium {
            forces: result,
            active,
            lower,
            unit,
            depth,
        });
    }
    None
}

/// Recover the differentiable structural loads from the selected primal contact equilibrium.
fn implicit_loads<V: Scalar>(
    compliance: &RibMatrix<V>,
    gap: &[V],
    force: V, // [N] total imposed structural normal load
) -> Option<RibBuffer<V>> {
    implicit_contact(compliance, gap, force, true).map(|(loads, _, _)| loads)
}

/// Lift the converged active contact solution to the scalar type using its implicit tangent.
fn implicit_contact<V: Scalar>(
    compliance: &RibMatrix<V>,
    gap: &[V],
    force: V, // [N] total imposed structural normal load
    try_all: bool,
) -> Option<(RibBuffer<V>, V, RibBuffer<usize>)> {
    let c = V::from_f64;
    let matrix = compliance.map(|x| x.to_f64());
    let mut gap0 = RibBuffer::new(0.0); // [m] primal gap at the equilibrium
    gap0.extend(gap.iter().map(|x| x.to_f64()));
    let force0 = force.to_f64(); // [N] primal force at the equilibrium
    let Equilibrium {
        forces: loads,
        active: selected,
        lower,
        unit,
        depth,
    } = contact_equilibrium(&matrix, &gap0, force0, try_all)?;
    let (_, ridge) = regularization(compliance);
    let (_, ridge0) = regularization(&matrix);
    // Differentiate only the final KKT system. Inactive ribs retain zero
    // load. The normal resultant sets the derivative of the multiplier.
    let mut tangent = RibBuffer::new(V::ZERO);
    tangent.extend(selected.iter().map(|&i| {
        let mut residual = (gap[i] - c(gap0[i])) + (ridge - c(ridge0)) * c(loads[i]);
        for &j in selected.iter() {
            residual = residual + (compliance[i][j] - c(matrix[i][j])) * c(loads[j]);
        }
        -residual
    }));
    lower.map(c).solve_in_place(&mut tangent);
    let volume = tangent
        .iter()
        .copied()
        .fold(V::ZERO, |a, b| a + b);
    let lambda = (force - c(force0) - volume) / c(unit.iter().sum());
    let mut result = RibBuffer::filled(gap.len(), V::ZERO);
    for ((&i, &slope), &unit) in selected
        .iter()
        .zip(tangent.iter())
        .zip(unit.iter())
    {
        result[i] = c(loads[i]) + slope + c(unit) * lambda;
    }
    Some((result, c(depth) + lambda, selected))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Create a three-rib test compliance from a fixed array.
    fn matrix<V: Scalar>(rows: [[V; 3]; 3]) -> RibMatrix<V> {
        let mut result = RibMatrix::zero(3);
        for (row, source) in result.rows_mut().zip(rows) {
            row.copy_from_slice(&source);
        }
        result
    }

    /// Regression check: a rib can unload without violating force balance.
    #[test]
    fn a_rib_can_unload_without_violating_force_balance() {
        let c = matrix([[1.0, 0.2, 0.1], [0.2, 1.0, 0.2], [0.1, 0.2, 1.0]]);
        let result = equilibrium(&c, &[0.0, 0.2, 1.0], 1.0)
            .unwrap()
            .forces;
        assert!((result[0] - 0.625_f64).abs() < 1e-9);
        assert!((result[1] - 0.375_f64).abs() < 1e-9);
        assert_eq!(result[2], 0.0);
    }

    /// Regression check: implicit projection keeps the selected support and tangent load.
    #[test]
    fn implicit_projection_keeps_the_selected_support_and_tangent_load() {
        use fabrica::{ModelType, Tangent};

        type Ad = Tangent<f64, 2>;
        let matrix = matrix([
            [Ad::c(1.0), Ad::c(0.2), Ad::c(0.1)],
            [Ad::c(0.2), Ad::c(1.0), Ad::c(0.2)],
            [Ad::c(0.1), Ad::c(0.2), Ad::c(1.0)],
        ]);
        let mut gap = [Ad::c(0.0), Ad::c(0.2), Ad::c(1.0)];
        let mut force = Ad::c(1.0);
        Ad::seed(&mut force, 0);
        Ad::seed(&mut gap[1], 1);
        let exact = equilibrium(&matrix, &gap, force).unwrap().forces;
        let projected = implicit_loads(&matrix, &gap, force).unwrap();
        for (a, b) in exact
            .iter()
            .copied()
            .zip(projected.iter().copied())
        {
            assert!((Ad::value(a) - Ad::value(b)).abs() < 1e-12);
            for i in 0..2 {
                assert!((Ad::derivative(a, i) - Ad::derivative(b, i)).abs() < 1e-12);
            }
        }
        assert_eq!(Ad::value(projected[2]), 0.0);
        assert!(
            (projected
                .iter()
                .map(|&v| Ad::derivative(v, 0))
                .sum::<f64>()
                - 1.0)
                .abs()
                < 1e-12
        );
    }
}
