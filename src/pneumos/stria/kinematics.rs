//! Tread-passage kinematics and belt sampling.
//!
//! Samples belt displacement, rotation and shell flattening at passage edges and midpoints.
//! Combines slip, camber/spin and belt transport into local velocity [m/s] and strain [-]
//! driving bristle displacement [m].

use super::{sliding::magnitude, AdaptiveMesh, TreadSimInput, INLINE_PANELS};
use crate::pneumos::contact_patch::LongitudinalPressure;
use crate::pneumos::{
    inline_buffer::InlineBuffer,
    structure::{BeltPassage, StructureModel},
};
use fabrica::ModelType;
use prodeodiff::Scalar;

/// Belt slopes and longitudinal strains at panel midpoints, and lateral
/// offsets at panel edges. Mirrored storage is used only on the original
/// uniform grid. Compact passive harmonic grids keep the four-lane
/// batched evaluation used by the speed branch.
pub(super) type MidpointMotion<V> = InlineBuffer<([V; 2], [V; 2]), { INLINE_PANELS + 1 }>;
pub(super) type EdgePosition<V> = InlineBuffer<[V; 2], { INLINE_PANELS + 1 }>;

/// Grid geometry shared by belt sampling and the panel integration.
#[derive(Clone, Copy)]
pub(super) struct RibGrid<'a, V, S> {
    pub mesh: Option<&'a AdaptiveMesh<V>>,
    pub half_length: V,      // [m] half chord
    pub uniform_step: V,     // [m] uniform panel length
    pub direction: S,        // [-] rolling direction
    pub strain_direction: V, // [-] rolling direction in the live scalar
    pub count: usize,
    pub compact: bool,
    pub integrate_lateral: bool,
}

/// Sample the frozen belt field. Laminate rotation contributes axial
/// motion -y*phi; its spatial derivative is included in rib strain.
/// No second brush traversal is performed: the shared spatial samples
/// are reused by force, moment and energy quadrature.
#[inline(always)]
pub(super) fn sample_belt<M: ModelType, S: StructureModel>(
    belt: &BeltPassage<'_, M::Value>,
    rib_center: M::Value, // [m] lateral rib centre coordinate
    grid: RibGrid<'_, M::Value, M::Scalar>,
    midpoint_motion: &mut MidpointMotion<M::Value>,
    moment_positions: &mut EdgePosition<M::Value>,
) {
    let RibGrid {
        mesh,
        half_length,
        uniform_step,
        direction,
        strain_direction,
        count,
        compact,
        integrate_lateral,
    } = grid;
    let c = M::Scalar::from_f64;
    let half = c(0.5);
    let zero = M::c(0.0);
    let midpoint_count = if compact { count } else { count.div_ceil(2) };
    let midpoint_x = |i| {
        (match mesh {
            Some(mesh) => half_length * (mesh.edge(i) + mesh.edge(i + 1)) * half,
            None => half_length - uniform_step * c(i as f64 + 0.5),
        }) * direction
    };
    let edge_count = if compact { count + 1 } else { count / 2 + 1 };
    let edge_x = |i| {
        (match mesh {
            Some(mesh) => half_length * mesh.edge(i),
            None => half_length - uniform_step * c(i as f64),
        }) * direction
    };
    if compact && S::HARMONIC_BELT && M::DIRECTIONS == 0 {
        let strain = belt.strain_for_rib::<M, 4, false>(rib_center, strain_direction);
        let lateral = belt.lateral_for_rib::<M, S, 4, false>(rib_center);
        midpoint_motion.clear();
        moment_positions.clear();
        // Sample both belt fields in the same batches. Repeat the
        // last coordinate to fill a partial SIMD group.
        for first in (0..edge_count).step_by(4) {
            let positions = lateral(
                // [m] longitudinal/lateral belt sample positions
                std::array::from_fn(|i| edge_x((first + i).min(edge_count - 1))),
                false,
            );
            moment_positions.extend(
                positions[..(edge_count - first).min(4)]
                    .iter()
                    .copied(),
            );
            if first < midpoint_count {
                let strains = strain(std::array::from_fn(|i| {
                    // [-] longitudinal belt strain samples
                    midpoint_x((first + i).min(midpoint_count - 1))
                }));
                midpoint_motion.extend(
                    strains[..(midpoint_count - first).min(4)]
                        .iter()
                        .map(|&strain| ([zero; 2], strain)),
                );
            }
        }
    } else {
        let strain = belt.strain_for_rib::<M, 1, true>(rib_center, strain_direction);
        let lateral = belt.lateral_for_rib::<M, S, 1, true>(rib_center);
        midpoint_motion.clear();
        midpoint_motion.extend((0..midpoint_count).map(|i| {
            let x = [midpoint_x(i)]; // [m] longitudinal sample position
            let slopes = if integrate_lateral {
                // [-] spatial displacement gradient samples
                [zero; 2]
            } else {
                lateral(x, true)[0]
            };
            (slopes, strain(x)[0])
        }));
        moment_positions.clear();
        moment_positions.extend((0..edge_count).map(|i| lateral([edge_x(i)], false)[0]));
    }
}

/// Relative motion and integration geometry of one longitudinal panel.
pub(super) struct PanelMotion<V> {
    pub x: V,               // [m] downstream position
    pub midpoint: V,        // [m] centre position
    pub step_x: V,          // [m] positive panel length
    pub step_t: V,          // [s] positive transit time
    pub pressure_shape: V,  // [-] normalized panel pressure
    pub sample_area: V,     // [m²] panel area represented by the sample
    pub start_y: V,         // [m] upstream belt position
    pub end_y: V,           // [m] downstream belt position
    pub delta_y: V,         // [m] lateral relative displacement
    pub belt_velocity_x: V, // [m/s] local longitudinal belt velocity
    pub belt_velocity_y: V, // [m/s] only calculated when needed
    pub belt_speed: V,      // [m/s] only calculated when needed
}

/// Advance the spatial kinematics of one panel. Forward rolling travels
/// from +x to -x; reverse rolling reflects the grid.
/// dt = dx/|Vr|, dA = width*dx.
/// Vx = u - omega*R + Vr*axial_strain + camber_velocity.
/// Vy = v - Vr*dy_belt/dx. On the harmonic path the latter contribution
/// is integrated exactly from the change in lateral belt position.
/// See TREADSIM_MAPPING.md (belt velocity and element passage).
#[inline(always)]
pub(super) fn panel_motion<M: ModelType>(
    input: &TreadSimInput<M::Value>,
    grid: RibGrid<'_, M::Value, M::Scalar>,
    midpoint_motion: &[([M::Value; 2], [M::Value; 2])],
    moment_positions: &[[M::Value; 2]],
    pressure: &LongitudinalPressure,
    index: usize,
    shape: f64,
    rib_width: M::Value,       // [m] physical lateral width of the rib
    inverse_speed: M::Value,   // [s/m] reciprocal material-passage speed
    uniform_time: M::Value,    // [s] material traversal time of one uniform panel
    camber_velocity: M::Value, // [m/s] differential rolling velocity from camber
    needs_belt_speed: bool,
) -> PanelMotion<M::Value> {
    let RibGrid {
        mesh,
        half_length,
        uniform_step,
        direction,
        count,
        compact,
        integrate_lateral,
        ..
    } = grid;
    let c = M::Scalar::from_f64;
    let half = c(0.5);
    let zero = M::c(0.0);
    let before = index - 1;
    let after = count - index;
    let (x, step_x, step_t, pressure_shape) = match mesh {
        Some(mesh) => {
            let hi = mesh.edge(before);
            let lo = mesh.edge(index);
            let step = half_length * (hi - lo); // [m] material passage distance
            (
                half_length * lo * direction,
                step,
                step * inverse_speed,
                pressure.average_between(lo, hi),
            )
        }
        None => (
            (half_length - uniform_step * c(index as f64)) * direction,
            uniform_step,
            uniform_time,
            M::c(shape),
        ),
    };
    let sample_area = rib_width * step_x; // [m²] area represented by a contact sample
    let (slopes, strains) = midpoint_motion[if compact { before } else { before.min(after) }]; // slopes [-] spatial displacement gradient samples; strains [-] longitudinal belt strain samples
    let mirror_side = usize::from(!compact && before > after);
    let end_y = if compact {
        moment_positions[index][0]
    } else {
        moment_positions[index.min(after)][usize::from(index > after)]
    };
    let start_remaining = count - before;
    let start_y = if compact {
        moment_positions[before][0]
    } else if integrate_lateral {
        moment_positions[before.min(start_remaining)][usize::from(before > start_remaining)]
    } else {
        zero
    };
    let delta_y = if integrate_lateral {
        // [m] incremental lateral belt displacement
        step_t * input.lateral_road_velocity + (end_y - start_y)
    } else {
        step_t * (input.lateral_road_velocity - input.rolling_speed * slopes[mirror_side])
    };

    // The belt travels from +x to -x in forward rolling. Its
    // spatial displacement contributes -Vr * du/dx to the velocity.
    let axial_strain = strains[mirror_side]; // [-] longitudinal normal strain
                                             // TreadSim adds y * omega * (1-epsdrgam) * sin(gamma).
    let belt_velocity_x = // [m/s] longitudinal belt velocity driving the bristle
        input.longitudinal_belt_velocity + input.rolling_speed * axial_strain + camber_velocity; // [m/s] Vbxi including strain and camber
    let belt_velocity_y = if needs_belt_speed {
        // [m/s] lateral belt velocity driving the bristle
        if integrate_lateral {
            delta_y / step_t
        } else {
            input.lateral_road_velocity - input.rolling_speed * slopes[mirror_side]
        }
    } else {
        zero
    };
    // Only the speed-sensitive friction law and the appendix's
    // unregularised sliding seed use this magnitude.
    let belt_speed = if needs_belt_speed {
        // [m/s] local circumferential material speed
        magnitude::<M>(belt_velocity_x, belt_velocity_y)
    } else {
        zero
    }; // [m/s] Vbi
    let midpoint = x + step_x * (direction * half);
    PanelMotion {
        x,
        midpoint,
        step_x,
        step_t,
        pressure_shape,
        sample_area,
        start_y,
        end_y,
        delta_y,
        belt_velocity_x,
        belt_velocity_y,
        belt_speed,
    }
}
