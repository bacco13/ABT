//! First-order carcass relaxation shared by Tiber variants.
//!
//! Updates translational rate lengths [m] from adhesion stiffness [N] divided by structural
//! stiffness [N/m], with partial sticking and low-speed regularisation; yaw retains its
//! prescribed length. Writes state derivatives [m/s, rad/s] to the bus.

use super::{CornerSetup, Tiber};
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// Selection of the translational carcass rate law. Yaw keeps its
/// independent prescribed length in either mode.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RelaxationModel {
    #[default]
    Prescribed,
    StiffnessRatio,
}

impl RelaxationModel {
    /// Supported strategies, for setup writers and user interfaces.
    pub const ALL: [Self; 2] = [Self::Prescribed, Self::StiffnessRatio];

    /// Canonical value of the `relaxation_model` setup field.
    pub const fn selector(self) -> &'static str {
        match self {
            Self::Prescribed => "prescribed",
            Self::StiffnessRatio => "stiffness_ratio",
        }
    }

    /// Resolve a setup selector.
    pub fn from_selector(selector: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|model| model.selector() == selector)
    }

    /// Resolve the strategy once at parametrisation, independently of geometry.
    pub(super) fn from_setup(setup: &CornerSetup<'_>) -> Self {
        let selector = setup.get_shared_string("relaxation_model", Self::default().selector());
        Self::from_selector(&selector).unwrap_or_else(|| {
            panic!(
                "unknown relaxation_model for tyres.{}: {selector}; expected prescribed or stiffness_ratio",
                setup.corner().name()
            )
        })
    }
}

/// Minimum rolling relaxation length [m], including vanishing adhesion.
/// This length regularises the approximate rate law; it is not a
/// measured material property.
pub(super) const DEFAULT_MINIMUM_LENGTH: f64 = 0.10;

/// Smooth lower bound on a positive rate length [m]. Equals length above
/// twice the floor, and has zero derivative as length tends to zero.
/// L_reg = L_min + L²/(4 L_min) for L < 2 L_min, otherwise L.
/// Thus the rolling length cannot fall below the specified minimum [m].
fn regularised_length<V: Scalar>(length: V, floor: V) -> V {
    let two = V::from_f64(2.0);
    if length >= two * floor {
        length
    } else {
        floor + length * length / (V::from_f64(4.0) * floor)
    }
}

/// Update the *internal* translational rate lengths once, after Stria and
/// before Limen uses them. In full adhesion C_b = sum(G/t * b * l²/2) [N].
/// For an uncoupled linear brush with elastic feedback g [N/m],
/// Q_b = C_b * slip - g*q, K*q = Q_b at equilibrium.
/// The complete tyre slope is C_eq = K*C_b/(K+g) [N per unit slip].
/// Using L_internal=C_b/K [m] in q_dot=(Q_b/K-q)*U/L_internal
/// therefore yields L_response=C_b/(K+g)=C_eq/K [m]. Substituting the
/// equilibrium slope in the internal rate would count feedback twice.
///
/// At partial sliding, use C_b times the stiffness-weighted sticking
/// length fraction [-] from Stria (a linear approximation, not the exact
/// operating-point tangent). This is a scalar approximation for the coupled
/// lateral/yaw model; no new brush pass or equilibrium solve is required.
/// Near standstill use the configured lengths and the same Limen blend
/// weight. A positive, speed-independent length floor also covers contact loss.
pub(super) fn update_lengths<M: ModelType>(
    model: &Tiber,
    d: &mut TyreData<M>,
    low_speed_weight: M::Value, // [-] one at rest, zero in rolling passage
) {
    if model.relaxation_model == RelaxationModel::Prescribed {
        return;
    }
    let floor = M::c(model.relaxation_minimum_length); // [m] minimum rolling distance
    let sticking = d.sticking_length_fraction; // [-] shared combined-slip adhesive fraction
    let length = |brush_stiffness: M::Value, carcass_stiffness: M::Value, fallback: f64| {
        let raw = sticking * brush_stiffness.max(M::c(0.0)) / carcass_stiffness.max(M::c(1e-9)); // [m] unregularised adhesion-stiffness/carcass-stiffness rate length
        let rolling = regularised_length(raw, floor);
        low_speed_weight * M::c(fallback) + (M::c(1.0) - low_speed_weight) * rolling
    };
    d.relaxation_length_longitudinal = length(
        d.local_slip_stiffness,
        d.k_longitudinal,
        model.relaxation_length_longitudinal,
    );
    d.relaxation_length_lateral = length(
        d.local_cornering_stiffness,
        d.k_lateral_effective,
        model.relaxation_length_lateral,
    );
}

/// One linear or torsional state approaches its brush target at a rate
/// q_dot = (F_target/K_safe - q)/tau [m/s or rad/s].
///
/// K_safe = sqrt(K²+eps_K²) regularises near-zero stiffness;
/// tau = sqrt(L²+eps_L²)/u_safe [s]. The vehicle integrates q externally.
fn axis_rate<M: ModelType>(
    deflection: M::Value,        // [m or rad] current translational or torsional state
    stiffness: M::Value,         // [N/m or N m/rad] matching spring stiffness
    target_load: M::Value,       // [N or N m] brush force or moment target
    relaxation_length: M::Value, // [m] internal exponential relaxation distance
    safe_speed: M::Value,        // [m/s] regularised forward speed
) -> M::Value {
    let tau = Tiber::relaxation_time::<M>(relaxation_length, safe_speed);
    let safe_k = (stiffness * stiffness + M::c(1.0e-18)).sqrt();
    Tiber::state_derivative::<M>(target_load / safe_k, deflection, tau)
}

/// Refresh the smoothed wheel-centre speed and publish the three structural
/// state derivatives, directly on the owning corner's bus data.
/// u_safe = sqrt(u²+u_min²) [m/s], shared by each relaxation axis.
pub(super) fn evaluate<M: ModelType>(d: &mut TyreData<M>, standstill_speed: f64) {
    let standstill = M::c(standstill_speed); // [m/s] standstill speed scale
    d.u_safe = (d.u * d.u + standstill * standstill).sqrt();
    d.dy_dot = axis_rate::<M>(
        d.dy,
        d.k_lateral_effective,
        d.f_y_brush,
        d.relaxation_length_lateral,
        d.u_safe,
    );
    d.dx_dot = axis_rate::<M>(
        d.dx,
        d.k_longitudinal,
        d.f_x_brush,
        d.relaxation_length_longitudinal,
        d.u_safe,
    );
    d.dtheta_dot = axis_rate::<M>(
        d.dtheta,
        d.k_torsional,
        d.m_z_yaw_brush,
        d.relaxation_length_torsional,
        d.u_safe,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::Passive;
    type Fast = Passive<f64>;

    /// Regression check: rolling minimum is a distance not a time.
    #[test]
    fn rolling_minimum_is_a_distance_not_a_time() {
        let model = Tiber {
            relaxation_model: RelaxationModel::StiffnessRatio,
            relaxation_minimum_length: 0.10,
            ..Default::default()
        };
        let mut d = TyreData::<Fast>::default();
        d.local_slip_stiffness = 10_000.;
        d.k_longitudinal = 200_000.;
        d.local_cornering_stiffness = 40_000.;
        d.k_lateral_effective = 100_000.;
        d.sticking_length_fraction = 1.;
        for speed in [10., 30., 60.] {
            d.u_safe = speed;
            update_lengths::<Fast>(&model, &mut d, 0.);
            assert!((d.relaxation_length_longitudinal - 0.10625).abs() < 1e-14);
            assert_eq!(d.relaxation_length_lateral, 0.4);
        }
        d.sticking_length_fraction = 0.;
        update_lengths::<Fast>(&model, &mut d, 0.);
        assert_eq!(d.relaxation_length_longitudinal, 0.10);
        assert_eq!(d.relaxation_length_lateral, 0.10);
    }

    /// Regression check: independent springs follow exact first order rates.
    #[test]
    fn independent_springs_follow_exact_first_order_rates() {
        let mut d = TyreData::<Fast>::default();
        d.u = 10.;
        d.dy = 0.001;
        d.k_lateral_effective = 100_000.;
        d.f_y_brush = -100.;
        d.relaxation_length_lateral = 0.5;
        d.dx = 0.002;
        d.k_longitudinal = 200_000.;
        d.f_x_brush = 600.;
        d.relaxation_length_longitudinal = 0.25;
        d.dtheta = 0.01;
        d.k_torsional = 1000.;
        d.m_z_yaw_brush = 20.;
        d.relaxation_length_torsional = 0.2;

        evaluate::<Fast>(&mut d, 0.);
        assert_eq!(d.u_safe, 10.);
        assert!((d.dy_dot + 0.04).abs() < 1e-14);
        assert!((d.dx_dot - 0.04).abs() < 1e-14);
        assert!((d.dtheta_dot - 0.5).abs() < 1e-14);
    }
}
