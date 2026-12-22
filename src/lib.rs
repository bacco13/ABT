//! Standalone Pneumos tyre model, including the shell flattening transport corrections.
//! All tyre submodels retain the original typed bus interface and scalar-generic AD support.

/// Minimum speed magnitude for empirical slip normalisation [m/s].
pub const LOW_SPEED: f64 = 6.0;
/// Wheel speed over which rolling resistance transitions [rad/s].
pub const TURNING: f64 = 1.0;

pub mod bus;
pub mod pneumos;
pub mod lentus;
pub mod principia;
pub mod world;

pub use self::{lentus as tyre_low_speed, principia as tyre_simple, pneumos as tyre};
pub use bus::{Corner, VehicleBus};
pub use fabrica::ConfigurationParser;
pub use pneumos::PneumosModel;
