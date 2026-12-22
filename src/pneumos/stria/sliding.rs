//! Local elastic-to-sliding return law.
//!
//! Limits the trial tangential traction [Pa] to the current friction capacity [Pa] with the
//! selected smooth transition and updates displacement [m] and slip dissipation consistently.

use fabrica::ModelType;
use prodeodiff::Scalar;

/// [m] Minimum norm for the legacy projection near a singular state.
const LEGACY_NORM_FLOOR: f64 = 1.0e-18; // [m] Minimum norm for the legacy projection near a singular state
/// [m²] Minimum dot-product magnitude for the legacy projection.
const LEGACY_DOT_FLOOR: f64 = 1.0e-24; // [m²] Minimum dot-product magnitude for the legacy projection

/// History of one material element, reset at the entry edge of each rib.
#[derive(Clone, Copy)]
pub(super) struct TreadState<V> {
    pub x: V,         // [m] longitudinal elastic tip deflection
    pub y: V,         // [m] lateral elastic tip deflection
    pub magnitude: V, // [m] legacy TreadSim deflection norm
    pub sliding: bool,
}

impl<V: Scalar> TreadState<V> {
    /// Construct a zero local sliding response.
    pub(super) fn zero() -> Self {
        Self {
            x: V::ZERO,
            y: V::ZERO,
            magnitude: V::ZERO,
            sliding: false,
        }
    }
}

/// Inputs to the local return map (all displacements are in metres).
#[derive(Clone, Copy)]
pub(super) struct ReturnInput<V> {
    pub trial: [V; 2],         // [m] adhering trial: e_prev - delta
    pub delta: [V; 2],         // [m] belt displacement over the panel
    pub belt_velocity: [V; 2], // [m/s] for the legacy first-panel seed
    pub belt_speed: V,         // [m/s] norm of the relative belt velocity
    pub shear_stiffness: V,    // [N/m³] G/t
    pub shear_stress_limit: V, // [Pa] mu * p
    pub first_panel: bool,
}

/// Return-map configuration, constant over a rib.
#[derive(Clone, Copy)]
pub(super) struct ReturnSettings<S> {
    pub regularized: bool,
    pub transition_fraction: f64,      // [-] half-width of C1 transition
    pub sliding_seed_deformation: f64, // [m] seed displacement for legacy friction projection
    pub stiffness_primal: S,           // [N/m³] primal G/t
    pub lower: S,                      // [-] 1 - transition_fraction
    pub upper: S,                      // [-] 1 + transition_fraction
}

/// Stress and additional quadrature data returned by the local law.
pub(super) struct ReturnResult<V> {
    pub tau_x: V,                   // [Pa] road-on-tread longitudinal stress
    pub tau_y: V,                   // [Pa] road-on-tread lateral stress
    pub stick_weight: V,            // [-] smooth adhesive share (1 sticking, 0 sliding)
    pub radial_sliding_distance: V, // [m] norm of the radial correction
    pub radial_sliding_stress: V,   // [Pa] stress norm after radial return
}

/// Advance one tread element under a positive pressure, grip and stiffness.
///
/// Elastic trial: e_trial = e_previous - delta [m].
/// Stress: tau = (G/t) * e [Pa]; Coulomb cap: |tau| <= mu * p [Pa].
/// The regularized radial return uses a C1 transition about that cap; the
/// original appendix projection is used when the transition is disabled.
/// The latter may return a traction different from its stored deflection.
/// The primal squared-stress check avoids a square root in full adhesion.
///
/// Reference: TREADSIM_MAPPING.md, adhesion/sliding/re-adhesion.
/// The caller handles unloaded and zero-grip panels before this update.
#[inline(always)]
pub(super) fn advance<M: ModelType>(
    state: &mut TreadState<M::Value>,
    input: ReturnInput<M::Value>,
    settings: ReturnSettings<M::Scalar>,
) -> ReturnResult<M::Value> {
    let zero = M::c(0.0);
    let c = M::Scalar::from_f64;
    let ReturnInput {
        trial: [trial_x, trial_y],
        delta: [delta_x, delta_y],
        belt_velocity: [belt_velocity_x, belt_velocity_y],
        belt_speed,
        shear_stiffness,
        shear_stress_limit,
        first_panel,
    } = input;
    let ReturnSettings {
        regularized,
        stiffness_primal,
        lower,
        upper,
        ..
    } = settings;
    let TreadState {
        x: previous_x,
        y: previous_y,
        magnitude: previous_magnitude,
        mut sliding,
    } = *state;
    let (mut tread_def_x, mut tread_def_y);
    let mut tread_def_magnitude = previous_magnitude;
    // Integrate the local road-on-tread stresses over the sample area.
    let mut tau_x; // [Pa] longitudinal road-on-tread shear stress
    let mut tau_y; // [Pa] lateral road-on-tread shear stress

    let mut stick_weight = zero;
    let mut radial_sliding_distance = zero;
    let mut radial_sliding_stress = zero;
    if regularized {
        // Smooth return mapping: adhesion is exact below 1-e,
        // full Coulomb sliding above 1+e. The quartic joins
        // both limits with matching first and second derivatives and never
        // exceeds the local friction capacity. Re-adhesion is
        // governed by the same trial deformation, without a
        // discrete sliding state controlling subsequent nodes.
        // The fully adhering branch is linear. Use the squared
        // primal stress to select it before computing a square
        // root or differentiating a friction return.
        let stress_limit = M::value(shear_stress_limit);
        let tx = M::value(trial_x) * stiffness_primal;
        let ty = M::value(trial_y) * stiffness_primal;
        let trial_squared = tx * tx + ty * ty;
        let entry = stress_limit * lower;
        let entry_squared = entry * entry;
        if entry_squared > c(0.0)
            && entry_squared.to_f64().is_finite()
            && trial_squared <= entry_squared
        {
            tread_def_x = trial_x;
            tread_def_y = trial_y;
            sliding = false;
            stick_weight = M::c(1.0);
        } else {
            let magnitude = magnitude::<M>(trial_x, trial_y);
            let trial_stress = shear_stiffness * magnitude;
            let exit = stress_limit * upper;
            let scale = if trial_squared >= exit * exit {
                sliding = true;
                shear_stress_limit / trial_stress
            } else {
                let ratio = trial_stress / shear_stress_limit;
                // The same C1 adhesion weight serves the compact quadrature
                // and the sticking-length diagnostic on every passage path.
                let t = ((M::c(1.0 + settings.transition_fraction) - ratio)
                    / M::c(2.0 * settings.transition_fraction))
                .clamp(zero, M::c(1.0));
                stick_weight = t * t * (M::c(3.0) - M::c(2.0) * t);
                sliding = ratio > M::c(1.0 - settings.transition_fraction);
                smooth_return_scale::<M>(ratio, settings.transition_fraction)
            };
            tread_def_x = trial_x * scale;
            tread_def_y = trial_y * scale;
            // The return is radial, so the sliding increment is
            // the decrease in radius, with no second vector norm.
            radial_sliding_distance = (M::c(1.0) - scale).max(zero) * magnitude;
            radial_sliding_stress = scale * trial_stress;
        }
        tau_x = shear_stiffness * tread_def_x;
        tau_y = shear_stiffness * tread_def_y;
    } else if sliding {
        let trial_magnitude = magnitude::<M>(trial_x, trial_y);
        let limit_deformation = shear_stress_limit / shear_stiffness; // [m] maximum tread deflection from the local Coulomb limit
        let projection = sliding_projection::<M>(SlidingInput {
            previous_x,
            previous_y,
            previous_magnitude,
            delta_x,
            delta_y,
            limit_deformation,
        });
        if projection.increment < zero {
            // TreadSim re-adhesion: test the adhering trial again.
            sliding = false;
            tread_def_x = trial_x;
            tread_def_y = trial_y;
            tread_def_magnitude = trial_magnitude;
            tau_x = shear_stiffness * tread_def_x;
            tau_y = shear_stiffness * tread_def_y;
            if shear_stiffness * trial_magnitude > shear_stress_limit && trial_magnitude > zero {
                sliding = true;
                tau_x = shear_stress_limit * trial_x / trial_magnitude;
                tau_y = shear_stress_limit * trial_y / trial_magnitude;
            }
        } else {
            tread_def_x = projection.x;
            tread_def_y = projection.y;
            tread_def_magnitude = limit_deformation;
            tau_x = shear_stiffness * tread_def_x;
            tau_y = shear_stiffness * tread_def_y;
        }
    } else {
        let trial_magnitude = magnitude::<M>(trial_x, trial_y);
        tread_def_x = trial_x;
        tread_def_y = trial_y;
        tread_def_magnitude = trial_magnitude;
        tau_x = shear_stiffness * tread_def_x;
        tau_y = shear_stiffness * tread_def_y;
        if shear_stiffness * trial_magnitude > shear_stress_limit {
            sliding = true;
            let limit_deformation = shear_stress_limit / shear_stiffness; // [m] Maximum deflection at the Coulomb stress limit
                                                                          // Seed an upstream deflection to avoid division by zero
                                                                          // when sliding starts at the first sample.
            let (seed_x, seed_y, seed_magnitude) = if first_panel && belt_speed > zero {
                let seed = M::c(settings.sliding_seed_deformation); // [m] appendix first-element seed
                (
                    -seed * belt_velocity_x / belt_speed,
                    -seed * belt_velocity_y / belt_speed,
                    seed,
                )
            } else {
                (previous_x, previous_y, previous_magnitude)
            };
            let projection = sliding_projection::<M>(SlidingInput {
                previous_x: seed_x,
                previous_y: seed_y,
                previous_magnitude: seed_magnitude,
                delta_x,
                delta_y,
                limit_deformation,
            });
            tread_def_x = projection.x;
            tread_def_y = projection.y;
            tread_def_magnitude = limit_deformation;
            tau_x = shear_stiffness * tread_def_x;
            tau_y = shear_stiffness * tread_def_y;
        }
    }

    if !regularized && !sliding {
        stick_weight = M::c(1.0);
    }

    *state = TreadState {
        x: tread_def_x,
        y: tread_def_y,
        magnitude: tread_def_magnitude,
        sliding,
    };
    ReturnResult {
        tau_x,
        tau_y,
        stick_weight,
        radial_sliding_distance,
        radial_sliding_stress,
    }
}

/// Inputs to the appendix's sliding projection for one tread element.
#[derive(Clone, Copy)]
struct SlidingInput<V> {
    previous_x: V,         // [m] previous longitudinal tread deflection
    previous_y: V,         // [m] previous lateral tread deflection
    previous_magnitude: V, // [m] previous tread deflection magnitude
    delta_x: V,            // [m] longitudinal belt displacement over one interval
    delta_y: V,            // [m] lateral belt displacement over one interval
    limit_deformation: V,  // [m] Magnitude of tread deflection at the local friction limit
}

/// Projected tread shear and sliding increment.
struct SlidingProjection<V> {
    x: V,         // [m] Projected longitudinal tread deflection
    y: V,         // [m] Projected lateral tread deflection
    increment: V, // [m] gi; negative signals re-adhesion
}

/// C2 radial return scale for utilization r = |tau_trial|/(mu*p) [-].
///
/// For r <= 1-e: s = 1; for r >= 1+e: s = 1/r.
/// Inside: t=(r-1+e)/(2e), s=(1-e+2e*(t-t^3+0.5*t^4))/r.
/// Its normalized stress slope is 1-3t²+2t³, matching the adhesion
/// weight used by the brush. Value, slope and curvature match at both ends.
/// Width e is dimensionless; the returned multiplier is dimensionless.
/// With e=0 the caller selects legacy TreadSim instead.
pub(super) fn smooth_return_scale<M: ModelType>(ratio: M::Value, width: f64) -> M::Value {
    let fraction = M::c(width);
    let lower = M::c(1.0) - fraction;
    let upper = M::c(1.0) + fraction;
    if ratio <= lower {
        M::c(1.0)
    } else if ratio >= upper {
        M::c(1.0) / ratio
    } else {
        let t = (ratio - lower) / (M::c(2.0) * fraction);
        let t2 = t * t;
        let capped = lower + M::c(2.0) * fraction * (t - t2 * t + M::c(0.5) * t2 * t2);
        capped / ratio
    }
}

/// Legacy TreadSim sliding increment and projection (see TREADSIM_MAPPING.md).
///
/// Let a = e_prev - delta, L = mu*p/(G/t), all in metres.
/// g = |e_prev| * (|a|² - L²) / (2 * e_prev dot a) [m].
/// Then e* = (1 - g/|e_prev|)*e_prev - delta; e = L*e*/|e*|.
/// Negative g denotes re-adhesion. Near a singular denominator or norm,
/// use the existing radial fallback to avoid division by near-zero values.
fn sliding_projection<M: ModelType>(input: SlidingInput<M::Value>) -> SlidingProjection<M::Value> {
    let SlidingInput {
        previous_x,
        previous_y,
        previous_magnitude,
        delta_x,
        delta_y,
        limit_deformation,
    } = input;
    let zero = M::c(0.0);
    let trial_x = previous_x - delta_x; // [m] trial shear
    let trial_y = previous_y - delta_y; // [m] trial shear
    let denominator = previous_x * trial_x + previous_y * trial_y; // [m^2] projection denominator
    if previous_magnitude <= M::c(LEGACY_NORM_FLOOR) || denominator.abs() <= M::c(LEGACY_DOT_FLOOR)
    {
        let norm = magnitude::<M>(trial_x, trial_y); // [m] trial magnitude
        return if norm > M::c(LEGACY_NORM_FLOOR) {
            SlidingProjection {
                x: limit_deformation * trial_x / norm,
                y: limit_deformation * trial_y / norm,
                increment: zero,
            }
        } else {
            SlidingProjection {
                x: zero,
                y: zero,
                increment: zero,
            }
        };
    }
    let increment = M::c(0.5)
        * previous_magnitude
        * (trial_x * trial_x + trial_y * trial_y - limit_deformation * limit_deformation)
        / denominator; // [m] gi
    let projection_scale = M::c(1.0) - increment / previous_magnitude; // [-] 1-gi/eim1
    let projected_x = projection_scale * previous_x - delta_x; // [m] exi before correction
    let projected_y = projection_scale * previous_y - delta_y; // [m] eyi before correction
    let norm = magnitude::<M>(projected_x, projected_y); // [m] ein
    if norm <= M::c(LEGACY_NORM_FLOOR) {
        return SlidingProjection {
            x: zero,
            y: zero,
            increment,
        };
    }
    SlidingProjection {
        x: limit_deformation * projected_x / norm,
        y: limit_deformation * projected_y / norm,
        increment,
    }
}

/// A hard zero branch avoids an undefined square-root derivative at the
/// origin while retaining the reference's unsmoothed magnitude elsewhere.
pub(super) fn magnitude<M: ModelType>(x: M::Value, y: M::Value) -> M::Value {
    let square = x * x + y * y;
    if square > M::c(0.0) {
        square.sqrt()
    } else {
        M::c(0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::{ModelType, Tangent};

    /// Regression check: rounded return matches adhesion and coulomb to second order.
    #[test]
    fn rounded_return_matches_adhesion_and_coulomb_to_second_order() {
        type Ad = Tangent<f64, 1>;
        let e = 0.2;
        let at = |r: f64| {
            let mut x = Ad::c(r);
            Ad::seed(&mut x, 0);
            let stress = x * smooth_return_scale::<Ad>(x, e);
            (Ad::value(stress), Ad::derivative(stress, 0))
        };
        assert_eq!(at(0.7), (0.7, 1.0));
        assert!((at(1.3).0 - 1.0).abs() < 1e-14);
        assert!(at(1.3).1.abs() < 1e-14);
        for r in [1.0 - e, 1.0 + e] {
            let h = 1e-6;
            let (v0, d0) = at(r);
            let (vm, dm) = at(r - h);
            let (vp, dp) = at(r + h);
            assert!((vp - vm - 2.0 * h * d0).abs() < 1e-10);
            assert!((dp - dm).abs() < 1e-8);
            // Curvature of normalized stress is zero on both outer branches.
            assert!(((dp - d0) / h).abs() < 1e-4);
            assert!(((d0 - dm) / h).abs() < 1e-4);
            assert!(v0 <= 1.0 + 1e-14);
        }
    }
}
