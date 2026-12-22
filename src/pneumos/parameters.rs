//! Shared tyre fallback values and numerical conventions.
//!
//! Centralises common dimensional conversion factors and numerical thresholds shared across
//! the submodels. Values retain their existing units and defaults.
//!
//! These are illustrative legacy inputs, not universal tyre properties.
//! The corner setup overrides them at parametrisation. Forma instead
//! derives geometric/structural properties from its supplied construction.

/// Legacy unloaded radius [m].
pub(super) const DEFAULT_RADIUS: f64 = 0.355; // [m] fallback unloaded rolling radius
/// Legacy front belt width [m].
pub(super) const DEFAULT_FRONT_BELT_WIDTH: f64 = 0.280; // [m] fallback full front tread width
/// Legacy rear belt width [m].
pub(super) const DEFAULT_REAR_BELT_WIDTH: f64 = 0.380; // [m] fallback full rear tread width
/// Legacy effective belt thickness [m].
pub(super) const DEFAULT_BELT_THICKNESS: f64 = 0.001; // [m] fallback belt thickness
/// Legacy effective belt density [kg/m³].
pub(super) const DEFAULT_BELT_DENSITY: f64 = 1200.0; // [kg/m³] fallback belt density
/// Shared construction and thermal tread density fallback [kg/m³].
pub(super) const DEFAULT_TREAD_DENSITY: f64 = 1150.0; // [kg/m³] fallback tread rubber density

/// Conversion from psi to pascals, used only for legacy setup defaults.
pub(super) const PSI_TO_PA: f64 = 6894.757293168; // [Pa/psi] gauge pressure conversion
/// Positive rolling speed below which Stria has no passage [m/s].
/// Limen takes responsibility for stationary friction at this same threshold.
pub(super) const PASSAGE_SPEED_EPSILON: f64 = 1.0e-9; // [m/s] minimum magnitude for a rolling passage
