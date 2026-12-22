//! Materia — tread compound friction and viscoelastic properties.
//!
//! Converts compound setup into storage/loss moduli [Pa] and local friction coefficients [-].
//! Temperature [K], frequency [Hz] and sliding distance [m] govern the temperature shift,
//! speed dependence and Persson reductions.

use super::thermal::CELSIUS_ZERO_K;
use super::{parameters::PSI_TO_PA, CornerSetup};
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// [°C] Historical reference temperature for both rubber responses.
const DEFAULT_RUBBER_TEMPERATURE_C: f64 = 80.0; // [°C] Historical reference temperature for both rubber responses
/// [-] Fractional grip loss 15 K away from the optimum.
const DEFAULT_FRICTION_LOSS_AT_15K: f64 = 0.03; // [-] Fractional grip loss 15 K away from the optimum
/// [K] Temperature interval used to specify the Gaussian decay.
const FRICTION_LOSS_INTERVAL_K: f64 = 15.0; // [K] Temperature interval used to specify the Gaussian decay
/// [1/K²] Bound on the cold Gaussian decay in the coupled Persson fit.
const MAX_PERSSON_DECAY: f64 = 0.002; // [1/K²] Bound on the cold Gaussian decay in the coupled Persson fit
/// [-] Empirical logit curvature multipliers below and above the hot peak.
const PERSSON_LOGIT_CURVATURE_COLD: f64 = 8.0; // [-] Empirical logit curvature multipliers below and above the hot peak
const PERSSON_LOGIT_CURVATURE_HOT: f64 = 2.0; // [-] logit curvature multiplier on the hot side
/// [-] Protect exp() against overflow in the logistic ratio.
const MAX_LOGISTIC_EXPONENT: f64 = 700.0; // [-] Protect exp() against overflow in the logistic ratio
/// [-] Legacy JSON fallback when the direct mu_static is absent.
const LEGACY_MU_X: f64 = 1.5; // [-] Legacy JSON fallback when the direct mu_static is absent
/// [-] Legacy fractional friction loss per 2 psi of gauge pressure.
const DEFAULT_PRESSURE_FRICTION_LOSS: f64 = 0.03; // [-] Legacy fractional friction loss per 2 psi of gauge pressure
const LEGACY_MU_Y: f64 = 1.6; // [-] legacy fallback lateral friction coefficient

/// Shear and friction properties of the tread compound.
#[derive(Debug, Clone)]
pub struct Materia {
    /// Shear modulus in Pa.
    pub shear_modulus: f64, // [Pa] tread compound shear modulus
    /// Materia thickness in metres.
    pub thickness: f64, // [m] tread compound thickness
    pub mu_static: f64,                       // [-] static friction coefficient
    pub friction_pressure_sensitivity: f64,   // [1/Pa] fractional mu0 reduction per pressure increase
    pub friction_contact_pressure_slope: f64, // [mu/Pa] absolute slope against local road pressure
    pub reference_inflation_pressure: f64,    // [Pa] reference pressure for mu0
    pub friction_speed_coefficient: f64,      // [s/m] decrease of friction with slip speed
    pub friction_flash_distance: f64,         // [m] e-fold distance of tread-tip sliding
    pub friction_hot_ratio: f64,              // [-] hot friction divided by cold friction
    pub persson_thermal_coupling: bool,
    /// Thermal cold-to-hot grip fit, used only by the coupled Persson law.
    pub persson: PerssonThermalCalibration,
    pub thermal: RubberThermalResponse,
}

/// Calibration of the coupled cold/hot friction envelopes.
///
/// The hot envelope uses a shifted peak under the cold Gaussian. These
/// parameters describe the empirical envelope, not the spatial relaxation
/// distance, which is Materia::friction_flash_distance.
#[derive(Debug, Clone, Copy)]
pub struct PerssonThermalCalibration {
    /// Displacement of the hot optimum from the cold optimum [K].
    pub hot_temperature_shift: f64, // [K] temperature shift of the hot friction peak from the cold optimum
    /// Hot peak friction relative to the cold peak [-].
    pub hot_peak_ratio: f64, // [-] hot peak friction relative to cold peak
}

impl Default for PerssonThermalCalibration {
    /// Initialize the material law with its historical reference parameters.
    fn default() -> Self {
        Self {
            hot_temperature_shift: 10.0,
            hot_peak_ratio: 0.70,
        }
    }
}

impl PerssonThermalCalibration {
    /// Read compound-specific temperature and friction settings from the corner configuration.
    fn from_setup(setup: &CornerSetup<'_>, decay: f64) -> Self {
        let defaults = Self::default();
        let result = Self {
            hot_temperature_shift: setup.get(
                "thermal.rubber.persson_hot_temperature_shift_k",
                defaults.hot_temperature_shift,
            ),
            hot_peak_ratio: setup.get(
                "thermal.rubber.persson_hot_peak_ratio",
                defaults.hot_peak_ratio,
            ),
        };
        // The ratio of hot to cold at the prescribed peak must lie below
        // unity or its log-odds and derivative are undefined.
        let shift = result.hot_temperature_shift; // [K] temperature difference between hot and cold optima
        let peak = result.hot_peak_ratio; // [-] hot peak relative to cold peak
        assert!(
            shift.is_finite()
                && shift > 0.0
                && peak.is_finite()
                && peak > 0.0
                && peak * (decay.min(MAX_PERSSON_DECAY) * shift * shift).exp() < 1.0,
            "Persson hot peak must be positive and below the cold envelope at its shifted optimum"
        );
        result
    }
}

/// One Maxwell branch in parallel with a relaxed rubber spring.
#[derive(Debug, Clone)]
pub struct RubberThermalResponse {
    pub optimum: f64,               // [K] friction optimum
    pub friction_decay: f64,        // [1/K²] exponent coefficient of the temperature Gaussian
    pub reference: f64,             // [K] bulk temperature at nominal storage modulus
    pub reference_frequency: f64,   // [Hz] nominal excitation frequency
    pub relaxed_ratio: f64,         // [-] relaxed modulus relative to nominal modulus
    pub shift_temperature: f64,     // [K] temperature change for an e-fold in relaxation time
    pub compression_ratio: f64,     // [-] effective compression modulus / shear storage modulus
    pub residual_loss_tangent: f64, // [-] background loss in addition to the Maxwell branch
}

impl Default for RubberThermalResponse {
    /// Initialize the material law with its historical reference parameters.
    fn default() -> Self {
        Self {
            optimum: CELSIUS_ZERO_K + DEFAULT_RUBBER_TEMPERATURE_C,
            friction_decay: -(1.0 - DEFAULT_FRICTION_LOSS_AT_15K).ln() / FRICTION_LOSS_INTERVAL_K.powi(2),
            reference: CELSIUS_ZERO_K + DEFAULT_RUBBER_TEMPERATURE_C,
            reference_frequency: 100.0,
            relaxed_ratio: 0.80,
            shift_temperature: 3.5,
            compression_ratio: 6.0,
            residual_loss_tangent: 0.03,
        }
    }
}

impl RubberThermalResponse {
    /// Resolve temperature and frequency settings into SI; Celsius is only
    /// accepted at the legacy JSON boundary.
    fn from_setup(setup: &CornerSetup<'_>) -> Self {
        let defaults = Self::default();
        Self {
            optimum: CELSIUS_ZERO_K
                + setup.get(
                    "thermal.rubber.friction_optimum_c",
                    DEFAULT_RUBBER_TEMPERATURE_C,
                ),
            friction_decay: -(1.0
                - setup
                    .get(
                        "thermal.rubber.friction_loss_at_15k",
                        DEFAULT_FRICTION_LOSS_AT_15K,
                    )
                    .clamp(0.0, 0.999))
            .ln()
                / FRICTION_LOSS_INTERVAL_K.powi(2),
            reference: CELSIUS_ZERO_K
                + setup.get(
                    "thermal.rubber.maxwell_reference_c",
                    DEFAULT_RUBBER_TEMPERATURE_C,
                ),
            reference_frequency: setup
                .get(
                    "thermal.rubber.maxwell_reference_hz",
                    defaults.reference_frequency,
                )
                .max(1e-6),
            relaxed_ratio: setup
                .get(
                    "thermal.rubber.maxwell_relaxed_ratio",
                    defaults.relaxed_ratio,
                )
                .clamp(1e-6, 1.0),
            shift_temperature: setup
                .get(
                    "thermal.rubber.maxwell_shift_k",
                    defaults.shift_temperature,
                )
                .max(1e-6),
            compression_ratio: setup
                .get(
                    "thermal.rubber.compression_modulus_ratio",
                    defaults.compression_ratio,
                )
                .max(1.0),
            residual_loss_tangent: setup
                .get(
                    "thermal.rubber.residual_loss_tangent",
                    defaults.residual_loss_tangent,
                )
                .max(0.0),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct RubberModuli<V> {
    pub shear: V,        // [Pa] storage modulus G'
    pub compression: V,  // [Pa] effective through-thickness modulus
    pub loss_tangent: V, // [-] ratio of loss to storage modulus plus background loss
}

impl Default for Materia {
    /// Initialize the material law with its historical reference parameters.
    fn default() -> Self {
        Self {
            shear_modulus: 1_500_000.0,
            thickness: 0.01,
            mu_static: 1.8,
            friction_speed_coefficient: 0.03,
            friction_flash_distance: 0.002,
            friction_hot_ratio: 1.0,
            persson_thermal_coupling: false,
            persson: PerssonThermalCalibration::default(),
            friction_pressure_sensitivity: DEFAULT_PRESSURE_FRICTION_LOSS / (2.0 * PSI_TO_PA),
            friction_contact_pressure_slope: 0.0,
            reference_inflation_pressure: 200_000.0,
            thermal: RubberThermalResponse::default(),
        }
    }
}

impl Materia {
    /// Parse and validate physical settings at initialisation. The public
    /// Default represents a standalone compound; a missing JSON mu_static
    /// intentionally uses the historical average of the two legacy mu values.
    fn from_setup(setup: &CornerSetup<'_>) -> Self {
        let defaults = Self::default();
        let legacy_friction = // [-] mean of the legacy longitudinal and lateral friction coefficients
            (setup.get("mu0_x", LEGACY_MU_X) + setup.get("mu0_y", LEGACY_MU_Y)) * 0.5;
        let grip = setup.modifier("grip"); // [-] global grip multiplier or normalized grip state
        let thermal = RubberThermalResponse::from_setup(setup);
        let persson_thermal_coupling = setup.get("persson_thermal_coupling", 0.0) >= 0.5;
        let persson = if persson_thermal_coupling {
            PerssonThermalCalibration::from_setup(setup, thermal.friction_decay)
        } else {
            defaults.persson
        };
        Self {
            shear_modulus: setup
                .get("compound_shear_modulus", defaults.shear_modulus)
                .max(0.0),
            thickness: setup
                .get("compound_thickness", defaults.thickness)
                .max(1.0e-9),
            mu_static: setup.get("mu_static", legacy_friction).max(0.0) * grip,
            reference_inflation_pressure: setup
                .get(
                    "reference_inflation_pressure",
                    defaults.reference_inflation_pressure,
                )
                .max(1.0),
            friction_pressure_sensitivity: setup
                .get(
                    "friction_pressure_sensitivity",
                    defaults.friction_pressure_sensitivity,
                )
                .max(0.0),
            friction_contact_pressure_slope: setup.get(
                "friction_contact_pressure_slope",
                defaults.friction_contact_pressure_slope,
            ) * grip,
            friction_speed_coefficient: setup
                .get(
                    "friction_speed_coefficient",
                    defaults.friction_speed_coefficient,
                )
                .max(0.0),
            friction_flash_distance: setup
                .get(
                    "friction_flash_distance",
                    defaults.friction_flash_distance,
                )
                .max(1e-9),
            friction_hot_ratio: setup
                .get("friction_hot_ratio", defaults.friction_hot_ratio)
                .clamp(0.0, 1.0),
            persson_thermal_coupling,
            persson,
            thermal,
        }
    }

    /// Read tread geometry, nominal grip, viscoelastic and friction law parameters.
    pub(crate) fn parametrise<M: ModelType>(&mut self, data: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        *self = Self::from_setup(setup);
        data.compound_shear_modulus = M::c(self.shear_modulus);
        data.compound_thickness = M::c(self.thickness);
        data.mu_static = M::c(self.mu_static);
    }

    /// Publish the effective tread shear stiffness and material properties on the corner bus.
    pub(crate) fn evaluate<M: ModelType>(&self, data: &mut TyreData<M>) {
        data.compound_shear_modulus = M::c(self.shear_modulus);
        data.tangential_stiffness = self.tangential_stiffness::<M>(data.contact_patch_area);
    }

    /// Multiplicative Gaussian grip correction at the local surface.
    ///
    /// g(T) = exp(-a*(T-T_opt)^2) [-], with temperatures in K and
    /// a in 1/K². The setup specifies a through loss L at 15 K:
    /// a = -ln(1-L)/(15 K)^2.
    pub fn temperature_friction_factor<M: ModelType>(
        &self,
        surface: M::Value, // [K] Local tread surface temperature
    ) -> M::Value {
        let difference = surface - M::c(self.thermal.optimum); // [K] surface temperature relative to optimum friction temperature
        (-M::c(self.thermal.friction_decay) * difference * difference).exp()
    }

    /// Empirical hot steady grip normalized by the cold peak [-].
    ///
    /// The cold envelope g_c = exp(-a*(T-T_opt)^2) is multiplied by a
    /// logistic ratio 1/(1+exp(-z)). With d = T - (T_opt + shift),
    /// z = z0 + d*(slope + curvature*|d|). z0 and slope are chosen
    /// to attain the specified hot peak with zero temperature derivative.
    /// a is bounded to maintain a physically ordered cold/hot fit.
    /// This is the model-specific Persson-inspired fit, not a fundamental
    /// rubber friction law. Temperature and shift are in K.
    pub(crate) fn persson_hot_factor<M: ModelType>(&self, temperature: M::Value) -> M::Value {
        let shift = self.persson.hot_temperature_shift; // [K] temperature difference between hot and cold optima
        let hot_peak = self.persson.hot_peak_ratio; // [-] hot peak relative to cold peak
                                                    // Preserve the ordering constraint even for an unusually narrow cold curve.
        let decay = self.thermal.friction_decay.min(MAX_PERSSON_DECAY); // [1/K²] bounded cold Gaussian temperature decay
        let ratio_at_peak = hot_peak * (decay * shift * shift).exp(); // [-] hot/cold ratio at the shifted peak temperature
        let log_odds = (ratio_at_peak / (1.0 - ratio_at_peak)).ln(); // [-] logit of the ratio at the shifted peak
        let slope = 2.0 * decay * shift / (1.0 - ratio_at_peak); // [1/K] logit derivative at the shifted peak
        let delta = temperature - M::c(self.thermal.optimum + shift); // [K] temperature relative to shifted hot optimum
        let curvature = if delta < M::c(0.0) {
            // [1/K²] logit curvature coefficient
            PERSSON_LOGIT_CURVATURE_COLD * decay
        } else {
            PERSSON_LOGIT_CURVATURE_HOT * decay
        };
        let logit = M::c(log_odds) + delta * (M::c(slope) + M::c(curvature) * delta.abs()); // [-] temperature-dependent log odds of the hot/cold ratio
        let ratio = M::c(1.0) / (M::c(1.0) + (-logit).min(M::c(MAX_LOGISTIC_EXPONENT)).exp()); // [-] hot-to-cold envelope ratio
        (-(M::c(decay) * (delta + M::c(shift)) * (delta + M::c(shift)))).exp() * ratio
    }

    /// Cold envelope g_c(T) = exp(-min(a,a_max)*(T-T_opt)^2) [-].
    /// T and T_opt [K], a and a_max [1/K²].
    pub(crate) fn persson_cold_factor<M: ModelType>(&self, temperature: M::Value) -> M::Value {
        let difference = temperature - M::c(self.thermal.optimum); // [K] temperature relative to the cold grip optimum
        (-(M::c(self.thermal.friction_decay.min(MAX_PERSSON_DECAY)) * difference * difference)).exp()
    }

    /// Exact step of the distance-domain relaxation toward the hot grip.
    ///
    /// dg/ds = (g_hot(T)-g)/r0, where s and r0 are in metres.
    /// g_next = g + (1-exp(-ds/r0))*(g_hot-g), all grip factors [-].
    /// Temperature [K] is frozen at the panel midpoint. exp_m1 avoids
    /// cancellation for small ds/r0. No relaxation occurs in full adhesion.
    pub(crate) fn advance_persson<M: ModelType>(
        &self,
        grip: M::Value,                 // [-] global grip multiplier or normalized grip state
        sliding_distance: M::Value,     // [m] accumulated local sliding distance
        midpoint_temperature: M::Value, // [K] surface temperature at midpoint
    ) -> M::Value {
        let weight = -(-sliding_distance * M::c(self.friction_flash_distance.recip())).exp_m1(); // [-] exact distance-domain relaxation fraction
        grip + weight * (self.persson_hot_factor::<M>(midpoint_temperature) - grip)
    }

    /// Single Maxwell branch in parallel with a relaxed rubber spring.
    ///
    /// z = (|f|/f_ref) * exp((T_ref-T)/shift_temperature) [-].
    /// G'/G_ref = r + 2*(1-r)*z²/(1+z²)
    /// G''/G_ref = 2*(1-r)*z/(1+z²)
    /// Output: storage and compression moduli [Pa], loss tangent [-].
    /// Reference z=1 makes G'=G_ref. Bulk temperature is in K and
    /// f is the inverse rib transit time in Hz. The reciprocal form for
    /// z>1 avoids overflow; the logarithmic shift is bounded.
    pub fn rubber_moduli<M: ModelType>(
        &self,
        bulk: M::Value,      // [K] Rubber bulk temperature driving the shift
        frequency: M::Value, // [Hz] Inverse passage time through the rib
    ) -> RubberModuli<M::Value> {
        let reference = &self.thermal;
        let log_shift = ((M::c(reference.reference) - bulk) / M::c(reference.shift_temperature))
            .clamp(M::c(-40.0), M::c(40.0)); // [-] log of temperature shift factor
        let reduced_frequency = frequency.abs() / M::c(reference.reference_frequency) * log_shift.exp(); // [-] omega*tau
                                                                                                         // [-] Real and imaginary parts of the Maxwell branch response.
        let (storage_fraction, loss_fraction) = if reduced_frequency > M::c(1.0) {
            let inverse = M::c(1.0) / reduced_frequency; // [-] avoids squaring large reduced frequencies
            let response = M::c(1.0) + inverse * inverse; // [-] denominator of the dimensionless Maxwell response
            (M::c(1.0) / response, inverse / response)
        } else {
            let squared = reduced_frequency * reduced_frequency; // [-] squared reduced frequency
            let response = M::c(1.0) + squared; // [-] denominator of the dimensionless Maxwell response
            (squared / response, reduced_frequency / response)
        };
        let branch = M::c(2.0 * (1.0 - reference.relaxed_ratio)); // [-] Maxwell spring / Gref
        let storage = M::c(reference.relaxed_ratio) + branch * storage_fraction; // [-] G'/Gref
        let loss = branch * loss_fraction; // [-] G''/Gref
        let shear = M::c(self.shear_modulus) * storage; // [Pa] Recoverable shear stiffness at passage conditions
        RubberModuli {
            shear,
            compression: shear * M::c(reference.compression_ratio),
            loss_tangent: loss / storage + M::c(reference.residual_loss_tangent),
        }
    }

    /// Legacy inflation-based friction, selected only when the local
    /// road-pressure law is disabled.
    /// mu = mu_ref * max(0, 1 - a_p*(p-p_ref)).
    /// p is inflation gauge pressure [Pa], a_p [1/Pa], grip [-].
    pub fn pressure_friction<M: ModelType>(
        &self,
        reference_mu: M::Value, // [-] Zero-speed coefficient at the reference pressure
        pressure: M::Value,     // [Pa] Current inflation gauge pressure
    ) -> M::Value {
        if self.friction_contact_pressure_slope != 0.0 {
            return reference_mu;
        }
        let factor = M::c(1.0)
            - M::c(self.friction_pressure_sensitivity) * (pressure - M::c(self.reference_inflation_pressure)); // [-] friction scale
        reference_mu * factor.max(M::c(0.0))
    }

    /// Distributed tread stiffness in N/m³, or Pa of stress per metre of deflection.
    pub fn tread_stiffness_per_area<M: ModelType>(
        &self,
        modulus: M::Value, // [Pa] shear storage or effective compression modulus
    ) -> M::Value {
        modulus / M::c(self.thickness)
    }

    /// TreadSim friction law, mu = mu0 / (1 + amu * |Vb|).
    pub fn treadsim_friction<M: ModelType>(
        &self,
        zero_speed_friction: M::Value, // [-] zero-speed coefficient mu0
        belt_speed: M::Value,          // [m/s] magnitude of the local belt velocity
    ) -> M::Value {
        zero_speed_friction / (M::c(1.0) + M::c(self.friction_speed_coefficient) * belt_speed)
    }

    /// Local friction law: mu = max(0, mu_cold + a*p_road) [-].
    /// p_road [Pa] is the local normal stress, not inflation pressure.
    /// The slope a [1/Pa] is an absolute grip change per pascal.
    /// Mutually exclusive with the legacy inflation-based correction.
    pub(crate) fn contact_pressure_friction<M: ModelType>(
        &self,
        cold_friction: M::Value, // [-] cold local friction coefficient
        pressure: M::Value,      // [Pa] inflation or road contact pressure as supplied
    ) -> M::Value {
        if self.friction_contact_pressure_slope == 0.0 {
            return cold_friction;
        }
        (cold_friction + M::c(self.friction_contact_pressure_slope) * pressure).max(M::c(0.0))
    }
    /// Contact-patch tangential stiffness `(G / t) * area`, in N/m.
    pub fn tangential_stiffness<M: ModelType>(
        &self,
        area: M::Value, // [m^2] contact patch area
    ) -> M::Value {
        self.tread_stiffness_per_area::<M>(M::c(self.shear_modulus)) * area
    }

    /// TreadSim friction coefficient against belt slip speed at reference pressure.
    pub fn friction_coefficient(
        &self,
        slip_speed: f64, // [m/s] signed belt slip velocity
    ) -> f64 {
        self.mu_static / (1.0 + self.friction_speed_coefficient * slip_speed.abs())
    }
}

#[cfg(test)]
mod persson_tests {
    use super::*;
    use fabrica::Passive;

    type Fast = Passive<f64>;

    /// Verify that omitted keys preserve legacy defaults and a supplied Persson peak is retained.
    #[test]
    fn omitted_setup_values_keep_legacy_defaults_and_custom_persson_peak() {
        let mut parser = fabrica::ConfigurationParser::from_json("{}").unwrap();
        let corner = crate::bus::Corner::FrontLeft;
        let setup = CornerSetup {
            parser: &parser,
            corner,
        };
        let parsed = Materia::from_setup(&setup);
        assert_eq!(parsed.mu_static, (1.5 + 1.6) * 0.5);
        assert_eq!(
            parsed.shear_modulus,
            Materia::default().shear_modulus
        );
        assert_eq!(
            parsed.thermal.friction_decay,
            RubberThermalResponse::default().friction_decay
        );
        assert_eq!(
            parsed.friction_pressure_sensitivity,
            Materia::default().friction_pressure_sensitivity
        );

        parser.set("tyres.fl.persson_thermal_coupling", 1.0);
        parser.set(
            "tyres.fl.thermal.rubber.persson_hot_temperature_shift_k",
            12.0,
        );
        parser.set(
            "tyres.fl.thermal.rubber.persson_hot_peak_ratio",
            0.65,
        );
        let setup = CornerSetup {
            parser: &parser,
            corner,
        };
        let parsed = Materia::from_setup(&setup);
        assert_eq!(parsed.persson.hot_temperature_shift, 12.0);
        let peak = parsed.persson_hot_factor::<Fast>(parsed.thermal.optimum + 12.0);
        assert!((peak - 0.65).abs() < 1e-14);
    }

    /// Verify that the hot friction envelope stays below the cold one as the relative gap narrows.
    #[test]
    fn shifted_hot_peak_stays_below_cold_with_a_narrowing_relative_gap() {
        let compound = Materia::default();
        let optimum = compound.thermal.optimum;
        let peak = compound.persson_hot_factor::<Fast>(optimum + 10.0);
        assert!((peak - 0.70).abs() < 1e-14);
        let mut previous_ratio = 0.0;
        for offset in -60..=100 {
            let t = optimum + f64::from(offset);
            let cold = compound.persson_cold_factor::<Fast>(t);
            let hot = compound.persson_hot_factor::<Fast>(t);
            assert!(hot < cold && hot <= peak + 1e-14);
            assert!(hot / cold >= previous_ratio - 1e-14);
            previous_ratio = hot / cold;
        }
    }

    /// Verify that successive changes in temperature and sliding retain their order in the local
    /// grip state.
    #[test]
    fn relaxation_remembers_the_order_of_temperature_changes() {
        let compound = Materia::default();
        let cold = compound.thermal.optimum - 20.0;
        let warm = compound.thermal.optimum + 10.0;
        let distance = compound.friction_flash_distance;
        let initial = compound.persson_cold_factor::<Fast>(cold);
        let step = |mu, t| compound.advance_persson::<Fast>(mu, distance, t);
        assert_eq!(
            compound.advance_persson::<Fast>(initial, 0.0, warm),
            initial
        );
        assert!(step(step(initial, cold), warm) > step(step(initial, warm), cold));
        let target = compound.persson_hot_factor::<Fast>(warm);
        let expected = target + (initial - target) * (-1.0_f64).exp();
        assert!((step(initial, warm) - expected).abs() < 1e-14);
    }
}

pub use self::Materia as Compound;
