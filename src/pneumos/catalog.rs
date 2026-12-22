//! Setup selectors for the Pneumos tyre family.
//!
//! Maps user-facing selector strings to supported model types while preserving legacy setup
//! spellings; no tyre physics is evaluated here.

/// Tyre implementation selected for a setup-configured four-corner vehicle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PneumosModel {
    /// Configurable brush model using the historical construction switch.
    Pneumos,
    /// Natural inflated shape and construction-derived shell.
    Forma,
    /// Prescribed inflated crown and Nakajima flexural ring.
    Arcus,
    /// Prescribed inflated crown and lumped structural stiffnesses.
    Corona,
    /// Simple empirical reference.
    Principia,
    /// Empirical Pacejka reference with an aligning-moment law.
    Lentus,
}

impl PneumosModel {
    pub const ALL: [Self; 6] = [
        Self::Pneumos,
        Self::Forma,
        Self::Arcus,
        Self::Corona,
        Self::Principia,
        Self::Lentus,
    ];

    /// Canonical value of the `tyres.model` setup field.
    pub const fn selector(self) -> &'static str {
        match self {
            Self::Pneumos => "pneumos",
            Self::Forma => "forma",
            Self::Arcus => "arcus",
            Self::Corona => "corona",
            Self::Principia => "principia",
            Self::Lentus => "lentus",
        }
    }

    /// Name for documentation, diagnostics and user interfaces.
    pub const fn display_name(self) -> &'static str {
        match self {
            Self::Pneumos => "Pneumos",
            Self::Forma => "Pneumos Forma",
            Self::Arcus => "Pneumos Arcus",
            Self::Corona => "Pneumos Corona",
            Self::Principia => "Pneumos Principia",
            Self::Lentus => "Pneumos Lentus",
        }
    }

    /// Resolve a canonical key, display name or existing setup selector.
    pub fn from_selector(key: &str) -> Option<Self> {
        let key = key.trim().to_ascii_lowercase();
        let key = key
            .strip_prefix("pneumos ")
            .or_else(|| key.strip_prefix("pneumos_"))
            .unwrap_or(&key);
        if let Some(model) = Self::ALL
            .into_iter()
            .find(|model| model.selector() == key)
        {
            return Some(model);
        }
        match key {
            "complex" => Some(Self::Pneumos),
            "natural_shape" => Some(Self::Forma),
            "nakajima_ring" => Some(Self::Arcus),
            "crown_lumped" => Some(Self::Corona),
            "simple" => Some(Self::Principia),
            "low_speed" | "lorenzo" => Some(Self::Lentus),
            _ => None,
        }
    }
}

// Keep the qualified Rust spellings used by existing integrations.
#[allow(non_upper_case_globals)]
impl PneumosModel {
    pub const Complex: Self = Self::Pneumos;
    pub const NaturalShape: Self = Self::Forma;
    pub const NakajimaRing: Self = Self::Arcus;
    pub const CrownLumped: Self = Self::Corona;
    pub const Simple: Self = Self::Principia;
    pub const LowSpeed: Self = Self::Lentus;
}

#[cfg(test)]
mod tests {
    use super::PneumosModel;

    /// Regression check: model selectors round trip and keep old setup values.
    #[test]
    fn model_selectors_round_trip_and_keep_old_setup_values() {
        let old_keys = [
            "complex",
            "natural_shape",
            "nakajima_ring",
            "crown_lumped",
            "simple",
            "low_speed",
        ];
        for (model, old_key) in PneumosModel::ALL.into_iter().zip(old_keys) {
            assert_eq!(
                PneumosModel::from_selector(model.selector()),
                Some(model)
            );
            assert_eq!(
                PneumosModel::from_selector(model.display_name()),
                Some(model)
            );
            assert_eq!(PneumosModel::from_selector(old_key), Some(model));
        }
        assert_eq!(
            PneumosModel::from_selector("lorenzo"),
            Some(PneumosModel::Lentus)
        );
        assert_eq!(
            PneumosModel::from_selector("pneumos_forma"),
            Some(PneumosModel::Forma)
        );
        assert_eq!(PneumosModel::from_selector("limen"), None);
        assert_eq!(PneumosModel::from_selector("lamina"), None);
        assert_eq!(
            PneumosModel::from_selector("crown_laminate"),
            None
        );
    }
}
