//! Corner-scoped setup access and shared calibration multipliers.
//! Resolves configuration paths and fallback values at initialisation; no runtime tyre physics.

use crate::bus::Corner;
use fabrica::ConfigurationParser;

/// Read a setup-wide, dimensionless tyre multiplier.
pub(crate) fn tyre_modifier(parser: &ConfigurationParser, name: &str) -> f64 {
    let key = format!("tyres.modifiers.{name}");
    let scale = parser.get(&key, 1.0); // [-] validated setup multiplier
    assert!(
        scale.is_finite() && scale > 0.0,
        "{key} must be positive and finite"
    );
    scale
}

/// Explicit corner-scoped access to the repository's configuration parser.
pub struct CornerSetup<'a> {
    pub(super) parser: &'a ConfigurationParser,
    pub(super) corner: Corner,
}

impl CornerSetup<'_> {
    /// Return the wheel corner whose data this instance owns on the bus.
    pub fn corner(&self) -> Corner {
        self.corner
    }

    /// Read a per-corner string setting, using the supplied default when absent.
    pub fn get_string(&self, key: &str, default: &str) -> String {
        self.parser.get_string(&self.key(key), default)
    }

    /// Read a corner override, falling back to the common tyre setting and
    /// then the supplied default. Intended for shared strategy selectors.
    pub fn get_shared_string(&self, key: &str, default: &str) -> String {
        let common = self
            .parser
            .get_string(&format!("tyres.{key}"), default);
        self.get_string(key, &common)
    }

    /// Read a numeric corner override, falling back to the common tyre
    /// setting and then the supplied default (in the units of the setting).
    pub fn get_shared(&self, key: &str, default: f64) -> f64 {
        let common = self.parser.get(&format!("tyres.{key}"), default);
        self.get(key, common)
    }

    /// Read a positive dimensionless global tyre multiplier.
    pub(crate) fn modifier(&self, name: &str) -> f64 {
        tyre_modifier(self.parser, name)
    }

    /// Read a numeric corner-specific value, in the units of its configuration key.
    pub fn get(&self, key: &str, default: f64) -> f64 {
        self.parser.get(&self.key(key), default)
    }

    /// Build the fully qualified corner setting path.
    fn key(&self, name: &str) -> String {
        format!("tyres.{}.{name}", self.corner.name())
    }
}
