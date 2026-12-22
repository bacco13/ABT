//! Local composition of compound friction during passage.
//!
//! Evaluates dimensionless friction capacity using current pressure [Pa], temperature [K],
//! sliding speed [m/s] and sliding distance [m].

use crate::pneumos::Compound;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// [-] Minimum normalized cold grip used only in the Persson ratio.
const COLD_GRIP_FLOOR: f64 = 1.0e-30; // [-] Minimum normalized cold grip used only in the Persson ratio

/// Fixed friction-law selection for a passage.
#[derive(Clone, Copy)]
pub(super) struct GripLaw<'a, S> {
    pub compound: &'a Compound,
    pub persson_coupled: bool,
    pub local_grip_feedback: bool,
    pub speed_sensitive_friction: bool,
    pub flash_enabled: bool,
    pub cold_excess: S, // [-] 1 - hot_ratio
    pub hot_ratio: S,   // [-] hot/cold friction ratio
}

/// Inputs evaluated at the entrance to one tread panel.
pub(super) struct GripInput<V> {
    pub reference_friction: V, // [-] pressure-corrected mu0, before temperature correction
    pub zero_speed_friction: V, // [-] friction at the rib entry temperature
    pub temperature: V,        // [K] current local surface temperature
    pub entry_temperature: V,  // [K] rib entry temperature
    pub belt_speed: V,         // [m/s] relative motion speed
    pub normal_pressure: V,    // [Pa] local road pressure
    pub persson_grip: V,       // [-] evolved coupled thermal grip
    pub cold_fraction: V,      // [-] exp(-sliding_distance / flash_distance)
}

/// Return local friction coefficient [-]. Apply temperature, speed and
/// local pressure corrections to cold friction, then the configured
/// sliding-distance reduction exactly once. The coupled law limits the
/// history grip by the current cold envelope; the decoupled law blends
/// cold and hot ratios as mu = mu_c * (h + (1-h)*exp(-s/r0)).
#[inline(always)]
pub(super) fn coefficient<M: ModelType>(law: GripLaw<'_, M::Scalar>, input: GripInput<M::Value>) -> M::Value {
    let GripLaw {
        compound,
        persson_coupled,
        local_grip_feedback,
        speed_sensitive_friction,
        flash_enabled,
        cold_excess,
        hot_ratio,
    } = law;
    let GripInput {
        reference_friction,
        zero_speed_friction,
        temperature,
        entry_temperature,
        belt_speed,
        normal_pressure,
        persson_grip,
        cold_fraction,
    } = input;
    let zero = M::c(0.0);
    let cold_factor = if persson_coupled {
        // [-] temperature-dependent cold friction factor
        compound.persson_cold_factor::<M>(temperature)
    } else {
        zero
    };
    let cold_base = if persson_coupled {
        // [-] cold friction coefficient before sliding reductions
        reference_friction * cold_factor
    } else if local_grip_feedback && (M::DIRECTIONS != 0 || temperature != entry_temperature) {
        // Active values still evaluate the live temperature derivative.
        reference_friction * compound.temperature_friction_factor::<M>(temperature)
    } else {
        zero_speed_friction
    };
    let speed_friction = if speed_sensitive_friction {
        // [-] speed-dependent friction contribution
        compound.treadsim_friction::<M>(cold_base, belt_speed)
    } else {
        cold_base
    };
    let cold_friction = compound.contact_pressure_friction::<M>(speed_friction, normal_pressure); // [-] cold local friction coefficient
    if persson_coupled {
        cold_friction * persson_grip.min(cold_factor) / cold_factor.max(M::c(COLD_GRIP_FLOOR))
    } else if flash_enabled {
        cold_friction * (cold_fraction * cold_excess + hot_ratio)
    } else {
        cold_friction
    }
}
