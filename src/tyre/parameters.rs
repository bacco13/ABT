//! Shared fallback values and cross-submodel numerical conventions.
//!
//! These are illustrative legacy inputs, not universal tyre properties.
//! The corner setup overrides them at parametrisation. Forma instead
//! derives geometric/structural properties from its supplied construction.

/// Legacy unloaded radius [m].
pub(super) const DEFAULT_RADIUS: f64 = 0.355;
/// Legacy front belt width [m].
pub(super) const DEFAULT_FRONT_BELT_WIDTH: f64 = 0.280;
/// Legacy rear belt width [m].
pub(super) const DEFAULT_REAR_BELT_WIDTH: f64 = 0.380;
/// Legacy effective belt thickness [m].
pub(super) const DEFAULT_BELT_THICKNESS: f64 = 0.001;
/// Legacy effective belt density [kg/m³].
pub(super) const DEFAULT_BELT_DENSITY: f64 = 1200.0;
/// Shared construction and thermal tread density fallback [kg/m³].
pub(super) const DEFAULT_TREAD_DENSITY: f64 = 1150.0;

/// Conversion from psi to pascals, used only for legacy setup defaults.
pub(super) const PSI_TO_PA: f64 = 6894.757293168;
/// Positive rolling speed below which Stria has no passage [m/s].
/// Limen takes responsibility for stationary friction at this same threshold.
pub(super) const PASSAGE_SPEED_EPSILON: f64 = 1.0e-9;
