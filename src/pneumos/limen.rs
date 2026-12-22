//! Limen — smooth low-speed and stationary contact.
//!
//! Blends rolling brush targets with stored carcass forces, limits combined friction demand,
//! and guards the energy balance near standstill. Forces [N], moment [N m], speed [m/s],
//! stored spring energy [J] and dissipated power [W] share the existing bus.
//!
//! This is a lumped regularisation, not a resolved transient tread model.
//! It feeds one combined force target into the existing structural filter;
//! no second force is added to the output. Normal forward passage is
//! unchanged above the configured transition speed.

use super::compound::Compound;
use super::contact_patch::{ContactModel, ContactPassage, LongitudinalPressure};
use super::structure::BeltProfile;
use super::thermal::{ContactHeat, ContactThermalWeights, WIDTH};
use super::CornerSetup;
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// Parameters for the low-speed approximation.
#[derive(Debug, Clone, Copy)]
pub struct Limen {
    pub transition_speed: f64, // [m/s] circumferential speed at which the passage has full weight
}

impl Default for Limen {
    /// Use the default rolling-to-stationary contact transition settings.
    fn default() -> Self {
        Self {
            transition_speed: 2.0,
        }
    }
}

impl Limen {
    /// Read standstill-transition and contact regularisation settings.
    pub(crate) fn parametrise(&mut self, setup: &CornerSetup<'_>) {
        self.transition_speed = setup
            .get("low_speed_transition", Self::default().transition_speed)
            .max(1.0e-6); // [m/s] minimum rolling-to-stationary transition speed
    }

    /// C1 low-speed weight: w=1-s²*(3-2*s), s=min(|V_r|/V_transition,1).
    /// Speeds [m/s], s and w [-]. One at rest, zero from transition onwards.
    pub fn weight<M: ModelType>(&self, rolling_speed: M::Value) -> M::Value {
        let s = (rolling_speed.abs() / M::c(self.transition_speed)).min(M::c(1.0)); // [-] normalised absolute passage speed
        M::c(1.0) - s * s * (M::c(3.0) - M::c(2.0) * s)
    }

    /// At zero rolling speed there is no tread passage to integrate the
    /// capacity. Integrate the same local mu*p quadrature directly instead.
    pub(crate) fn stationary_capacity<M: ModelType, C: ContactModel>(
        &self,
        d: &TyreData<M>,
        compound: &Compound,
        passage: &ContactPassage<M::Value>,
        belt: BeltProfile<M::Value>,
        segments: usize, // [-] number of contact-passage intervals
        profile: &LongitudinalPressure,
        belt_width: f64, // [m] width of the fixed thermal mesh
    ) -> M::Value {
        if d.f_z <= M::c(0.0) || compound.shear_modulus <= 0.0 {
            return M::c(0.0);
        }
        let rolling = d.omega * d.r; // [m/s] signed circumferential speed
        let direction = if rolling < M::c(0.0) {
            M::c(-1.0)
        } else {
            M::c(1.0)
        }; // [-] leading-edge side
        let surface = std::array::from_fn(|i| d.thermal.t[i]); // [K] fixed surface columns
        let base_mu = compound.pressure_friction::<M>(d.mu_static, d.inflation_pressure); // [-] inflation-adjusted cold friction coefficient
        let mut capacity = M::c(0.0); // [N] integral mu*p*dA
        let count = segments.max(1);
        for (rib_index, rib) in passage.ribs.iter().enumerate() {
            if rib.length <= M::c(0.0) || rib.width <= M::c(0.0) || rib.normal_force <= M::c(0.0) {
                continue;
            }
            let map = ContactThermalWeights::for_rib(belt_width, rib);
            let mu0 =
                base_mu * compound.temperature_friction_factor::<M>(map.temperature(&surface)); // [-] rib cold friction at its surface temperature
            let half_length = M::c(0.5) * rib.length; // [m] half-chord of the current rib
            let step = rib.length / M::c(count as f64); // [m] longitudinal panel length
            for (panel, shape) in profile.panels(count).enumerate() {
                let x = direction * (half_length - M::c((panel + 1) as f64) * step); // [m] pressure sample
                let midpoint = x + direction * M::c(0.5) * step; // [m] belt-velocity sample
                let [_, slope, strain] = belt.width_at(midpoint, rib.center);
                let vx = -d.sigma_x
                    + rolling
                        * (belt.longitudinal_strain_at(midpoint, direction)
                            + rib.center * belt.rotation_gradient_at(midpoint)
                            + strain)
                    + rib.center * d.omega * belt.camber_longitudinal_factor; // [m/s] longitudinal tread/road relative velocity including belt strain and spin
                let vy = d.v - rolling * (belt.slope_at(midpoint) + slope); // [m/s] lateral tread/road relative velocity including belt slope
                let speed = (vx * vx + vy * vy + M::c(1e-18)).sqrt(); // [m/s] local relative velocity magnitude
                let pressure = passage
                    .resolved_node_pressure(rib_index, midpoint, step)
                    .unwrap_or_else(|| {
                        C::panel_pressure::<M>(
                            rib.mean_contact_pressure(),
                            half_length,
                            midpoint,
                            step,
                            shape,
                            passage.pressure_curvature,
                        )
                    }); // [Pa] panel mean road pressure
                let mu = compound.contact_pressure_friction::<M>(
                    compound.treadsim_friction::<M>(mu0, speed),
                    pressure,
                ); // [-] local friction coefficient
                capacity = capacity + mu * pressure * rib.width * step;
            }
        }
        capacity
    }

    /// Bound the carcass force used by the roll model using cold compound
    /// friction and undeformed contact slip speed. The final
    /// force limiter uses the resolved tread slip and local contact pressure.
    pub(super) fn roll_force<M: ModelType>(
        d: &TyreData<M>,
        compound: &Compound,
        passage: &ContactPassage<M::Value>,
        belt_width: f64, // [m] full belt width
    ) -> M::Value {
        if compound.shear_modulus <= 0.0 {
            return M::c(0.0);
        }
        let surface = std::array::from_fn(|i| d.thermal.t[i]);
        let slip_speed = (d.sigma_x * d.sigma_x + d.v * d.v + M::c(1e-18)).sqrt();
        let mu = compound.pressure_friction::<M>(d.mu_static, d.inflation_pressure);
        let mu = compound.treadsim_friction::<M>(mu, slip_speed);
        let capacity = passage.ribs.iter().fold(M::c(0.0), |sum, rib| {
            let map = ContactThermalWeights::for_rib(belt_width, rib);
            sum + compound.temperature_friction_factor::<M>(map.temperature(&surface))
                * rib.normal_force
        }) * mu;
        Self::bound::<M>(d.f_x, d.f_y, capacity, M::c(1e-9)).1
    }

    /// Smooth radial Coulomb bound, exactly linear below its rounded region.
    /// Distributing this resultant in proportion to local mu*p satisfies
    /// each local limit; this approximation does not resolve that field.
    fn bound<M: ModelType>(
        x: M::Value,
        y: M::Value,
        limit: M::Value, // [N] integrated contact friction limit
        softness: M::Value,
    ) -> (M::Value, M::Value, M::Value) {
        let zero = M::c(0.0);
        if limit <= zero {
            return (zero, zero, zero);
        }
        let threshold = (M::c(1.0) - softness) * limit; // [N] onset of the smooth limiting region
        let magnitude_squared = x * x + y * y; // [N²] avoids differentiating sqrt at zero
        if magnitude_squared <= threshold * threshold {
            return (x, y, M::c(1.0));
        }
        let magnitude = magnitude_squared.sqrt(); // [N] combined trial tangential force magnitude
        let width = softness * limit; // [N] friction-return transition width in force

        // tanh(20) is numerically saturated in f64. Check before dividing
        // so tiny contact loads cannot overflow the saturation argument.
        let limited = if width <= zero || magnitude - threshold >= M::c(20.0) * width {
            limit
        } else {
            threshold + width * ((magnitude - threshold) / width).tanh()
        }; // [N] limited resultant force magnitude
        let scale = limited / magnitude; // [-] common longitudinal/lateral force scale
        (x * scale, y * scale, scale)
    }

    /// Apply an approximate contact dashpot in parallel with stored force,
    /// then restrict their combined resultant. The damping scale is derived
    /// from tyre stiffness, wheel inertia and an approximate corner share
    /// of the vehicle mass, not a separately tuned force curve. It removes the otherwise
    /// undamped contact oscillation after stopping. The force fades to the
    /// unmodified structural output at the transition speed.
    pub(crate) fn limit_output<M: ModelType>(
        &self,
        d: &mut TyreData<M>,
        limit: M::Value,        // [N] conservative local-friction resultant
        moment_arm: M::Value,   // [m] longitudinal-force arm in the structural moment
        vehicle_mass: M::Value, // [kg] total translating vehicle mass
    ) -> M::Value {
        // With no contact there can be no road force, even when a carcass
        // state still contains deformation from the preceding contact.
        if d.f_z <= M::c(0.0) {
            d.f_x = M::c(0.0);
            d.f_y = M::c(0.0);
            d.m_z = M::c(0.0);
            return M::c(0.0);
        }
        let w = self.weight::<M>(d.omega * d.r); // [-] low-speed weight
        let radius = (d.r * d.r + M::c(1.0e-18)).sqrt(); // [m] rolling radius
        let inertia = d.j.max(M::c(1.0e-9)); // [kg m²] wheel rotational inertia
        let effective_mass =
            inertia / (radius * radius) + w * vehicle_mass.max(M::c(0.0)) * M::c(0.25); // [kg] wheel inertia plus approximate quarter-car mass at rest
        let damping = |stiffness: M::Value| {
            if stiffness > M::c(0.0) {
                M::c(2.0) * (stiffness * effective_mass).sqrt()
            } else {
                M::c(0.0)
            }
        };
        let damping_x = damping(d.k_longitudinal); // [N s/m] longitudinal critical wheel damping
        let damping_y = damping(d.k_lateral_effective); // [N s/m] lateral damping scale

        // Project the summed stored and viscous force once. The tiny
        // high-speed rounded region protects the common friction limit;
        // only forces very close to it change in normal driving.
        let original_x = d.f_x; // [N] structural force already used in Mz
        let (x, y, scale) = Self::bound::<M>(
            d.f_x + w * damping_x * d.sigma_x,
            d.f_y - w * damping_y * d.v,
            limit,
            M::c(1e-9) * (M::c(1.0) - w) + M::c(0.1) * w,
        );
        d.f_x = x;
        d.f_y = y;
        d.m_z = d.m_z + (original_x - x) * moment_arm; // [N m] use the limited Fx in the same moment arm
        if limit <= M::c(0.0) {
            d.m_z = M::c(0.0);
        }
        scale // [-] scale applied to the summed elastic and viscous force
    }

    /// Use current elastic force as memory and integrate relative contact
    /// motion through the existing relaxation state equations. At rest and
    /// below the bound the target equals the stored force, so it does not
    /// decay. This is not a resolved contact patch or exact static friction.
    pub(crate) fn blend_target<M: ModelType>(
        &self,
        d: &mut TyreData<M>,
        limit: M::Value,       // [N] integrated local friction capacity
        force_scale: M::Value, // [-] common scale used for the transmitted force
    ) {
        let w = self.weight::<M>(d.omega * d.r); // [-] low-speed weight
        if w <= M::c(0.0) {
            return;
        }
        let speed = d.u_safe.max(M::c(1.0e-9)); // [m/s] same regularisation as structural dynamics
        let tau_x = (d.relaxation_length_longitudinal * d.relaxation_length_longitudinal
            + M::c(1.0e-18))
        .sqrt()
            / speed; // [s] longitudinal relaxation time
        let tau_y = (d.relaxation_length_lateral * d.relaxation_length_lateral + M::c(1.0e-18))
            .sqrt()
            / speed; // [s] lateral relaxation time
        let px = d.k_longitudinal * d.dx; // [N] stored longitudinal spring force
        let py = d.k_lateral_effective * d.dy; // [N] stored lateral spring force
        let magnitude_squared = px * px + py * py; // [N²] squared stored-force resultant
        let magnitude = if magnitude_squared > M::c(0.0) {
            magnitude_squared.sqrt()
        } else {
            M::c(0.0)
        }; // [N] magnitude of stored force
           // Decay excess stored deformation without an unbounded relaxation
           // rate. This is C1 at the 90% threshold and vanishes below it.
        let overload_decay = if limit <= M::c(0.0) {
            M::c(1.0)
        } else {
            let excess = (magnitude / limit - M::c(0.9)).max(M::c(0.0)); // [-] normalized excess above the release threshold
            if excess > M::c(1.0) {
                let inverse = M::c(1.0) / excess;
                M::c(1.0) / (M::c(1.0) + inverse * inverse)
            } else {
                let squared = excess * excess;
                squared / (M::c(1.0) + squared)
            }
        }; // [-] fraction of the relaxation rate used to release excess energy
           // Sliding also releases tread memory: when the common force scale
           // falls below one, decay increases smoothly without changing static
           // adhesion. This prevents sustained sliding from winding up an
           // unrealistically large spring that rebounds after braking.
        let decay = M::c(1.0) - force_scale * (M::c(1.0) - overload_decay); // [-] stored-memory decay fraction
                                                                            // At w=1, scale the deformation velocity by the same factor as
                                                                            // the output force. Then contact work minus spring-energy rate is
                                                                            // scale*(Cx*sigma_x² + Cy*v²) plus nonnegative decay losses.
        let x = d.k_longitudinal * ((M::c(1.0) - decay) * d.dx + tau_x * force_scale * d.sigma_x); // [N] numerical target, not an additional road force
        let y = d.k_lateral_effective * ((M::c(1.0) - decay) * d.dy - tau_y * force_scale * d.v); // [N] numerical target, not an additional road force
        d.f_x_brush = d.f_x_brush + w * (x - d.f_x_brush);
        d.f_y_brush = d.f_y_brush + w * (y - d.f_y_brush);
        let held_yaw = if limit > M::c(0.0) {
            d.k_torsional * d.dtheta
        } else {
            M::c(0.0)
        }; // [N m] preserve torsion only in contact
        d.m_z_yaw_brush = d.m_z_yaw_brush + w * (held_yaw - d.m_z_yaw_brush);
    }

    /// Prevent the translational spring from releasing more power than it
    /// stores, and limit excess storage throughout the low-speed region.
    /// The latter guard fades through a narrow C1 blend band so it is absent
    /// during normal-speed loading. The passage has no resolved tread-energy
    /// state with which to balance a larger release or excess storage.
    pub(crate) fn guard_energy<M: ModelType>(&self, d: &mut TyreData<M>) {
        let px = d.k_longitudinal * d.dx; // [N] stored longitudinal spring force
        let py = d.k_lateral_effective * d.dy; // [N] stored lateral spring force
        let force_squared = px * px + py * py; // [N²] squared translational spring resultant
        if force_squared <= M::c(1e-18) {
            return;
        }
        let speed = d.u_safe.max(M::c(1e-9)); // [m/s] regularised forward speed for the relaxation law
        let tau_x = (d.relaxation_length_longitudinal * d.relaxation_length_longitudinal
            + M::c(1e-18))
        .sqrt()
            / speed; // [s] longitudinal relaxation time
        let tau_y = (d.relaxation_length_lateral * d.relaxation_length_lateral + M::c(1e-18))
            .sqrt()
            / speed; // [s] lateral relaxation time
        let kx = (d.k_longitudinal * d.k_longitudinal + M::c(1e-18)).sqrt(); // [N/m] regularised longitudinal carcass stiffness
        let ky = (d.k_lateral_effective * d.k_lateral_effective + M::c(1e-18)).sqrt(); // [N/m] regularised lateral carcass stiffness
        let dx_dot = (d.f_x_brush / kx - d.dx) / tau_x; // [m/s] candidate state derivative
        let dy_dot = (d.f_y_brush / ky - d.dy) / tau_y; // [m/s] candidate state derivative
        let contact_power = d.f_x * d.sigma_x - d.f_y * d.v + d.omega * d.m_camber_spin; // [W] power entering contact
        let excess = px * dx_dot + py * dy_dot - contact_power; // [W] energy imbalance
        let rounding = M::c(1e-6); // [W] numerical activation width
        if excess <= M::c(0.0) {
            return;
        }
        let smooth_excess = if excess >= rounding {
            excess
        } else {
            excess * excess * (M::c(2.0) * rounding - excess) / (rounding * rounding)
        }; // [W] C1 positive-part approximation
        let release = (-contact_power / rounding).clamp(M::c(0.0), M::c(1.0)); // [-] energy-release activation fraction
        let release_gate = release * release * (M::c(3.0) - M::c(2.0) * release); // [-] C1 release activation

        // Guard all storage up to the low-speed transition, then fade it
        // over a further half-transition of circumferential speed. Above
        // that buffer only the energy-release guard remains active.
        let rolling_ratio = (d.omega * d.r).abs() / M::c(self.transition_speed); // [-] rolling speed divided by the transition speed
        let transition = (M::c(2.0) * (rolling_ratio - M::c(1.0))).clamp(M::c(0.0), M::c(1.0)); // [-] smooth low-speed guard blend coordinate
        let low_gate = M::c(1.0) - transition * transition * (M::c(3.0) - M::c(2.0) * transition); // [-] C1 low-speed activation
        let gate = M::c(1.0) - (M::c(1.0) - release_gate) * (M::c(1.0) - low_gate); // [-] smooth union
        let correction = gate * smooth_excess / force_squared; // [m/(N s)] correction to spring rate per unit stored force
        d.f_x_brush = d.f_x_brush - kx * tau_x * correction * px; // [N] corrected derivative target
        d.f_y_brush = d.f_y_brush - ky * tau_y * correction * py; // [N] corrected derivative target
    }

    /// Approximate low-speed dissipation from contact work less the change
    /// in stored translational carcass energy. Distribute it by fixed thermal
    /// column contact area, replacing (rather than adding to) the passage
    /// heat as its weight approaches zero. Torsional and radius-mismatch work
    /// are not resolved by this lumped approximation.
    pub(crate) fn blend_heat<M: ModelType>(
        &self,
        d: &TyreData<M>,
        heat: &mut ContactHeat<M::Value>,
    ) {
        let w = self.weight::<M>(d.omega * d.r); // [-] low-speed weight
        if w <= M::c(0.0) {
            return;
        }
        let zero = M::c(0.0);
        let area = heat.area.iter().copied().fold(zero, |sum, a| sum + a); // [m²] sum of contacted thermal-column areas
        let safe_speed = d.u_safe.max(M::c(1e-9)); // [m/s] regularised forward speed for relaxation
        let tau_x = (d.relaxation_length_longitudinal * d.relaxation_length_longitudinal
            + M::c(1e-18))
        .sqrt()
            / safe_speed; // [s] longitudinal relaxation time
        let tau_y = (d.relaxation_length_lateral * d.relaxation_length_lateral + M::c(1e-18))
            .sqrt()
            / safe_speed; // [s] lateral relaxation time
        let kx = (d.k_longitudinal * d.k_longitudinal + M::c(1e-18)).sqrt(); // [N/m] regularised longitudinal carcass stiffness
        let ky = (d.k_lateral_effective * d.k_lateral_effective + M::c(1e-18)).sqrt(); // [N/m] regularised lateral carcass stiffness
        let dx_dot = (d.f_x_brush / kx - d.dx) / tau_x; // [m/s] longitudinal spring-state rate
        let dy_dot = (d.f_y_brush / ky - d.dy) / tau_y; // [m/s] lateral spring-state rate
        let contact_power = d.f_x * d.sigma_x - d.f_y * d.v + d.omega * d.m_camber_spin; // [W] work entering contact
        let stored_power = d.k_longitudinal * d.dx * dx_dot + d.k_lateral_effective * d.dy * dy_dot; // [W] change of elastic energy
        let dissipated = (contact_power - stored_power).max(zero); // [W] unresolved nonnegative loss
        for i in 0..WIDTH {
            let fraction = if area > zero {
                heat.area[i] / area
            } else {
                zero
            }; // [-] share of contact area assigned to the thermal column
            heat.q_friction[i] = (M::c(1.0) - w) * heat.q_friction[i] + w * fraction * dissipated;
            heat.q_rubber_hyst[i] = (M::c(1.0) - w) * heat.q_rubber_hyst[i];
        }
    }
}

pub use self::Limen as LowSpeedContact;
