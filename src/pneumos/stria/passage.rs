//! One material traversal per rib in Stria.
//!
//! Advances elastic bristle displacement and sliding distance along the patch, applies local
//! friction and temperature, then integrates loads and heat. There is no second brush pass:
//! all outputs and diagnostics are accumulated from the same traversal.
//! Constitutive laws, belt samples, and moment/energy quadrature live in
//! their respective modules; this file coordinates their order.

use super::{
    energy,
    grip::{self, GripInput, GripLaw},
    integration::{self, PanelGeometry, PanelLoads},
    kinematics::{self, EdgePosition, MidpointMotion, PanelMotion, RibGrid},
    mesh::{self, AdaptiveMesh},
    sliding::{self, magnitude, ReturnInput, ReturnResult, ReturnSettings, TreadState},
    BrushOutput, BrushPanel, BrushSettings, ContactTemperatures, Passage, Stria, TreadSimInput,
    ADAPTIVE_CAPACITY_FACTOR, ADAPTIVE_SPEED_SQUARED_EPSILON, COMPACT_NODE_COUNT, MIN_PASSAGE_LENGTH,
    PASSAGE_SPEED_EPSILON,
};
use crate::pneumos::{
    contact_patch::{ContactModel, ContactPassage, ContactRib},
    structure::{BeltPassage, StructureModel},
    thermal::{ContactFlash, ContactHeat, ContactThermalWeights},
};
use fabrica::ModelType;
use prodeodiff::Scalar;

impl Stria {
    /// Follow each rib through the appendix's adhesion, sliding, re-adhesion
    /// and force/moment accumulation equations.
    ///
    /// TreadSim uses a lateral coordinate opposite to this vehicle's +y-left
    /// slip convention. `lateral_road_velocity` is therefore +v here: the
    /// element's shear and resulting Fy have the vehicle's established sign.
    /// Reverse rolling traverses the same steady passage from the opposite
    /// edge. At zero speed the separate low-speed model supplies the target.
    ///
    /// This intentionally keeps the single traversal and accumulators together: splitting
    /// the hot panel loop would require a large exchange record or extra brush pass.
    /// Local constitutive, kinematic, energy and quadrature kernels are already separate.
    pub(super) fn evaluate_ribs<
        M: ModelType,
        S: StructureModel,
        C: ContactModel,
        const COMPACT_SURFACE: bool,
    >(
        &self,
        input: TreadSimInput<M::Value>,
        environment: BrushSettings<'_>,
        ribs: impl IntoIterator<Item = ContactRib<M::Value>>,
        temperatures: Option<ContactTemperatures<M::Value>>,
        passage: Option<&ContactPassage<M::Value>>,
        mut samples: Option<&mut Vec<BrushPanel<M::Value>>>,
    ) -> Passage<M::Value> {
        // Shared passage configuration and force/thermal accumulators.
        let BrushSettings {
            compound,
            pressure,
            adaptive_mesh,
            yaw_arm_reduction,
            lateral_offset,
        } = environment;
        let zero = M::c(0.0);
        let mut output = BrushOutput {
            f_x: zero,
            f_y: zero,
            m_z: zero,
            yaw_moment: zero,
            effective_friction: zero,
            mu_sliding: zero,
            sliding_load_fraction: zero,
        };
        let mut heat = ContactHeat::zero();
        let mut adhesion_stiffness = zero; // [N] sum(k_s * area * L / 2)
        let mut sticking_stiffness = zero; // [N] sum(k_s * area * L_stick / 2)
        let mut tangential_stiffness = zero; // [N/m] sum(k_s * area)
        let mut area = zero; // [m²] sum of strip areas
        let mut weighted_mu = zero; // [N] sum(mu * local pressure * sample area)
        let mut integrated_normal = zero; // [N] numerical normal-load sum
        let mut sliding_capacity = zero; // [N] Coulomb capacity on sliding panels
        let mut sliding_normal = zero; // [N] normal load on sliding panels
        let mut spin_moments = [zero; 2]; // [N m] integrated moment contributions from camber spin gradients
        let mut flattening_torque = zero; // [N m] wheel-axis torque from normal-load transport
        let mut raw_moment = zero; // [N m] Mzi, before fixed offset
        let mut flash_rise_area = zero; // [K m²] area-weighted flash temperature rise integral
        let mut flash_peak_rise = zero; // [K] maximum local flash temperature increase

        let mut passage_belt = None;
        let mut midpoint_motion = MidpointMotion::new(([zero; 2], [zero; 2]));
        let mut moment_positions = EdgePosition::new([zero; 2]);
        let c = M::Scalar::from_f64;
        let speed = input.rolling_speed.abs(); // [m/s] absolute rolling passage speed
        let half = c(0.5);
        let lower = c(1.0 - self.transition_fraction); // [-] lower edge of smooth return transition
        let upper = c(1.0 + self.transition_fraction); // [-] upper edge of smooth return transition
        let persson_coupled = !COMPACT_SURFACE && compound.persson_thermal_coupling && temperatures.is_some();
        let flash_response = temperatures.and_then(|t| t.contact_flash);
        let local_grip_feedback =
            COMPACT_SURFACE || flash_response.is_some_and(|response| response.grip_feedback);
        let flash_enabled = COMPACT_SURFACE || !persson_coupled && compound.friction_hot_ratio < 1.0;
        let ring_pressure_curvature = passage.and_then(|p| p.pressure_curvature);
        let count = if COMPACT_SURFACE {
            COMPACT_NODE_COUNT
        } else {
            self.tread_segments
        }; // [-] longitudinal panel count
        let adaptive_mesh = COMPACT_SURFACE
            || adaptive_mesh
                && mesh::supported(count)
                && self.transition_fraction > 0.0
                && ring_pressure_curvature.is_none()
                && flash_response.map_or(true, ContactFlash::supports_variable_panels);
        let hot_ratio = c(compound.friction_hot_ratio); // [-] hot-to-cold friction ratio
        let cold_excess = c(1.0 - compound.friction_hot_ratio); // [-] cold fraction of friction capacity
        let inverse_flash_distance = c(compound.friction_flash_distance.recip()); // [1/m] reciprocal friction-decay distance
        let speed_sensitive_friction = !COMPACT_SURFACE && compound.friction_speed_coefficient != 0.0;
        let regularized = COMPACT_SURFACE || self.transition_fraction > 0.0;
        let needs_belt_speed = speed_sensitive_friction || !regularized;
        let grip_law = GripLaw {
            compound,
            persson_coupled,
            local_grip_feedback,
            speed_sensitive_friction,
            flash_enabled,
            cold_excess,
            hot_ratio,
        };
        // The regularized harmonic path integrates lateral belt advection
        // directly between the two positions already needed for the moment.
        let integrate_lateral = S::HARMONIC_BELT && regularized;
        let mut inverse_speed = None; // [s/m] reciprocal passage speed

        // Rib geometry, temperature and stiffness, followed by one material traversal.
        for (rib_index, rib) in ribs.into_iter().enumerate() {
            if rib.length <= zero
                || rib.width <= zero
                || input.normal_force <= zero
                || rib.normal_force <= zero
            {
                continue;
            }
            let strip_area = rib.area(); // [m²] geometric area represented by the rib
            let passage_rate = speed / rib.length.max(M::c(MIN_PASSAGE_LENGTH)); // [Hz] inverse passage time
            let thermal = temperatures.map(|temperatures| {
                let map = ContactThermalWeights::for_rib(temperatures.belt_width, &rib);
                let surface = map.temperature(&temperatures.surface); // [K] local surface temperature
                let bulk = map.temperature(&temperatures.bulk); // [K] local rubber bulk temperature
                let moduli = compound.rubber_moduli::<M>(bulk, passage_rate);
                (
                    map,
                    surface,
                    moduli,
                    temperatures.mean_contact_stress,
                )
            });
            let (zero_speed_friction, shear_modulus) = if let Some((map, surface, moduli, _)) = thermal {
                map.accumulate(strip_area, &mut heat.area);
                (
                    input.zero_speed_friction * compound.temperature_friction_factor::<M>(surface),
                    moduli.shear,
                )
            } else {
                (
                    input.zero_speed_friction,
                    M::c(compound.shear_modulus),
                )
            };
            let shear_stiffness = compound.tread_stiffness_per_area::<M>(shear_modulus); // [N/m³] shear stress per tread-tip deflection
            let strip_stiffness = shear_stiffness * strip_area; // [N/m] force per uniform displacement of the rib
            adhesion_stiffness = adhesion_stiffness + strip_stiffness * (M::c(0.5) * rib.length);
            tangential_stiffness = tangential_stiffness + strip_stiffness;
            area = area + strip_area;
            if speed <= M::c(PASSAGE_SPEED_EPSILON) || count == 0 {
                continue;
            }
            let inverse_speed = *inverse_speed.get_or_insert_with(|| M::c(1.0) / speed); // [s/m] reciprocal passage speed
            let belt = passage_belt.get_or_insert_with(|| {
                let longest_chord = passage.map_or(input.contact_patch_length.to_f64(), |passage| {
                    passage
                        .ribs
                        .iter()
                        .map(|rib| rib.length.to_f64())
                        .fold(0.0, f64::max)
                });
                BeltPassage::new::<M, S>(
                    &input.belt,
                    M::DIRECTIONS != 0 && crate::pneumos::primitive_base::<M>(),
                    !integrate_lateral,
                    0.5 * longest_chord,
                )
            });
            let half_length = rib.length * half; // [m] a
            let uniform_step = rib.length / c(count as f64); // [m] deltax
            let mean_contact_pressure = rib.mean_contact_pressure(); // [Pa] mean rib contact pressure
            let camber_velocity = // [m/s] longitudinal differential rolling velocity
                rib.center * input.wheel_angular_speed * input.belt.camber_longitudinal_factor;
            let mesh = adaptive_mesh.then(|| {
                // A smooth local demand estimate positions the grid. The
                // full pressure, belt and friction laws still run once.
                let vx = input.longitudinal_belt_velocity + camber_velocity; // [m/s] longitudinal local velocity in grid estimate
                let vy = input.lateral_road_velocity; // [m/s] lateral local velocity in grid estimate
                let slip_speed = (vx * vx + vy * vy + M::c(ADAPTIVE_SPEED_SQUARED_EPSILON)).sqrt(); // [m/s] local slip-speed estimate
                let drive = shear_stiffness * rib.length * slip_speed; // [Pa m/s] elastic traction-drive scale for grid placement
                let capacity = M::c(ADAPTIVE_CAPACITY_FACTOR) // [Pa m/s] friction and speed scale used by adaptive grid placement
                    * zero_speed_friction.max(zero)
                    * mean_contact_pressure
                    * speed;
                AdaptiveMesh::new(drive, capacity, count)
            });
            let direction_sign = if input.rolling_speed > zero { 1.0 } else { -1.0 }; // [-] sign of rolling direction
            let direction = c(direction_sign); // [-] signed material passage direction
            let strain_direction = M::c(direction_sign); // [-] signed direction used to mirror belt strain

            // Pair the upstream and downstream locations. Their belt modes
            // have the same absolute coordinate, but the brush still visits
            // every panel in the original transit order.
            let compact = COMPACT_SURFACE || mesh.as_ref().is_some_and(AdaptiveMesh::compact);
            let grid = RibGrid {
                mesh: mesh.as_ref(),
                half_length,
                uniform_step,
                direction,
                strain_direction,
                count,
                compact,
                integrate_lateral,
            };
            kinematics::sample_belt::<M, S>(
                belt,
                rib.center,
                grid,
                &mut midpoint_motion,
                &mut moment_positions,
            );
            let uniform_time = uniform_step * inverse_speed; // [s] material travel time per uniform panel
            let mut local_flash = flash_response.map(|response| match &mesh {
                Some(mesh) => response.start_variable(
                    rib.length * inverse_speed,
                    mesh.fractions(),
                    mesh.uniform_split(),
                    M::DIRECTIONS != 0,
                ),
                None => response.start(uniform_time, count),
            });
            let compression = thermal.and_then(|(_, _, moduli, mean_stress)| {
                let stiffness = compound.tread_stiffness_per_area::<M>(moduli.compression);
                (stiffness > zero).then(|| (M::c(1.0) / stiffness, mean_stress))
            });
            let stiffness_primal = M::value(shear_stiffness); // [N/m³] passive tread shear stiffness per area
            let mut rib_sticking_length = zero; // [m] integral of the local adhesion weight
            let mut rib_fx = zero; // [N] accumulated longitudinal rib force
            let mut rib_fy = zero; // [N] accumulated lateral rib force
            let mut rib_lateral_moment = zero; // [N m] accumulated lateral-traction contribution to Mz
            let mut tread = TreadState::zero();
            let entry_temperature = thermal.map_or(zero, |(_, surface, _, _)| surface); // [K] tread surface temperature at patch entry
            let mut persson_grip = if persson_coupled {
                compound.persson_cold_factor::<M>(entry_temperature)
            } else {
                zero
            };
            let mut cold_fraction = M::c(1.0); // [-] exp(-sliding distance / flash distance)
            let mut q_friction = zero; // [W] integrated slip work rate on this strip
            let mut rubber_elastic_energy = zero; // [J] stored elastic strain energy before tan(delta) loss
            let midpoint_motion = &midpoint_motion[..];
            let moment_positions = &moment_positions[..];
            let flattening = passage
                .and_then(|p| p.shell_flattening.as_ref())
                .and_then(|p| p.get(rib_index));
            let mut previous_flattening =
                flattening.map_or([zero; 2], |p| p.position(half_length * direction)); // [m] material-to-road transport at previous sample
            for (panel, shape) in pressure.panels(count).enumerate() {
                let index = panel + 1;
                let PanelMotion {
                    x,
                    midpoint,
                    step_x,
                    step_t,
                    pressure_shape,
                    sample_area,
                    start_y,
                    end_y,
                    mut delta_y,
                    mut belt_velocity_x,
                    mut belt_velocity_y,
                    mut belt_speed,
                } = kinematics::panel_motion::<M>(
                    &input,
                    grid,
                    midpoint_motion,
                    moment_positions,
                    pressure,
                    index,
                    shape,
                    rib.width,
                    inverse_speed,
                    uniform_time,
                    camber_velocity,
                    needs_belt_speed,
                );
                // The material advects from the upstream to downstream edge.
                // Add the exact change of the normal-loaded shell position [m]
                // to this panel's relative motion before the friction return.
                let mut flattening_delta = [zero; 2]; // [m] incremental x/y shell transport over the panel
                if let Some(profile) = flattening {
                    let position = profile.position(x); // [m] current shell flattening transport
                    flattening_delta = std::array::from_fn(|k| position[k] - previous_flattening[k]);
                    previous_flattening = position;
                    belt_velocity_x = belt_velocity_x + flattening_delta[0] / step_t;
                    delta_y = delta_y + flattening_delta[1];
                    if needs_belt_speed {
                        belt_velocity_y = belt_velocity_y + flattening_delta[1] / step_t;
                        belt_speed = magnitude::<M>(belt_velocity_x, belt_velocity_y);
                    }
                }
                let normal_pressure = if COMPACT_SURFACE {
                    mean_contact_pressure * pressure_shape
                } else {
                    passage
                        .and_then(|p| p.resolved_node_pressure(rib_index, midpoint, step_x))
                        .unwrap_or_else(|| {
                            if mesh.is_some() {
                                mean_contact_pressure * pressure_shape
                            } else {
                                C::panel_pressure::<M>(
                                    mean_contact_pressure,
                                    half_length,
                                    midpoint,
                                    step_x,
                                    shape,
                                    ring_pressure_curvature,
                                )
                            }
                        })
                }; // [Pa] road-normal pressure
                let rise = local_flash.as_ref().map_or(zero, |history| {
                    let rise = history.rise(); // [K] local flash temperature rise
                    flash_rise_area = flash_rise_area + rise * sample_area;
                    rise
                }); // [K] local flash temperature rise
                let temperature = entry_temperature + rise; // [K] surface temperature including flash rise
                let friction = grip::coefficient::<M>(
                    grip_law,
                    GripInput {
                        reference_friction: input.zero_speed_friction,
                        zero_speed_friction,
                        temperature,
                        entry_temperature,
                        belt_speed,
                        normal_pressure,
                        persson_grip,
                        cold_fraction,
                    },
                ); // [-] local friction coefficient after reductions
                let shear_stress_limit = friction * normal_pressure; // [Pa] local Coulomb shear-stress limit
                let delta_x = step_t * belt_velocity_x; // [m] deltasxi
                let previous_x = tread.x; // [m] preceding longitudinal tread deflection, exim1
                let previous_y = tread.y; // [m] preceding lateral tread deflection, eyim1

                if let Some((inverse_stiffness, mean_stress)) = compression {
                    if normal_pressure > zero {
                        // Use the membrane stress to keep compression
                        // finite when the geometry rounds down at lift-off.
                        let compression_pressure = if ring_pressure_curvature.is_some() {
                            normal_pressure
                        } else {
                            mean_stress * pressure_shape
                        };
                        let elastic_energy_per_area = energy::compression_energy::<M>(
                            normal_pressure,
                            compression_pressure,
                            inverse_stiffness,
                        );
                        rubber_elastic_energy = rubber_elastic_energy + elastic_energy_per_area * sample_area;
                    }
                }

                let trial_x = previous_x - delta_x; // [m] longitudinal deflection assuming adhesion, exi
                let trial_y = previous_y - delta_y; // [m] lateral deflection assuming adhesion, eyi

                // A zero normal or shear load bypasses the friction projection.
                if normal_pressure <= zero || friction <= zero || shear_stiffness <= zero {
                    if normal_pressure > zero {
                        let panel_normal = normal_pressure * sample_area; // [N] normal load carried by the panel
                        integrated_normal = integrated_normal + panel_normal;
                        if friction <= zero && shear_stiffness > zero && (trial_x != zero || trial_y != zero)
                        {
                            // A loaded panel with zero grip slides freely.
                            sliding_normal = sliding_normal + panel_normal;
                            if persson_coupled {
                                persson_grip = compound.advance_persson::<M>(
                                    persson_grip,
                                    magnitude::<M>(trial_x, trial_y),
                                    temperature,
                                );
                            } else if flash_enabled {
                                let distance = magnitude::<M>(trial_x, trial_y); // [m] local tread displacement/sliding distance
                                cold_fraction = cold_fraction * (-distance * inverse_flash_distance).exp();
                            }
                        }
                    }
                    tread = TreadState::zero();
                    if let Some(history) = &mut local_flash {
                        history.advance(zero);
                    }
                    continue;
                }

                // Local adhesion/sliding return law.
                let ReturnResult {
                    tau_x,
                    tau_y,
                    stick_weight,
                    radial_sliding_distance,
                    radial_sliding_stress,
                } = sliding::advance::<M>(
                    &mut tread,
                    ReturnInput {
                        trial: [trial_x, trial_y],
                        delta: [delta_x, delta_y],
                        belt_velocity: [belt_velocity_x, belt_velocity_y],
                        belt_speed,
                        shear_stiffness,
                        shear_stress_limit,
                        first_panel: index == 1,
                    },
                    ReturnSettings {
                        regularized,
                        transition_fraction: self.transition_fraction,
                        sliding_seed_deformation: self.sliding_seed_deformation,
                        stiffness_primal,
                        lower,
                        upper,
                    },
                );
                rib_sticking_length = rib_sticking_length + step_x * stick_weight;
                let sliding = tread.sliding;

                // Sliding work, rubber energy and flash-temperature transport.
                let mut panel_heat_flux = zero; // [W/m²] local frictional heat flux
                let mut persson_distance = zero; // [m] increment of sliding distance used by grip law
                if COMPACT_SURFACE || thermal.is_some() || (flash_enabled && sliding) {
                    // Tread tip motion equals the change in shear beyond the
                    // adhering trial. The sample area is rib width times step_x.
                    let (actual_x, actual_y) = if regularized {
                        (tread.x, tread.y)
                    } else {
                        // The appendix can return a stress that differs from
                        // the stored deflection after re-adhesion.
                        (tau_x / shear_stiffness, tau_y / shear_stiffness)
                    };
                    if sliding {
                        let (distance, slip_work) = energy::sliding_work::<M>(
                            regularized,
                            radial_sliding_distance,
                            radial_sliding_stress,
                            [actual_x, actual_y],
                            [trial_x, trial_y],
                            [tau_x, tau_y],
                        );
                        if persson_coupled {
                            persson_distance = distance;
                        } else if flash_enabled {
                            // Apply the updated grip at the next node.
                            cold_fraction = cold_fraction * (-distance * inverse_flash_distance).exp();
                        }
                        if COMPACT_SURFACE || thermal.is_some() {
                            panel_heat_flux = (slip_work / step_t).max(zero);
                            q_friction = q_friction + panel_heat_flux * sample_area;
                        }
                    }
                    if COMPACT_SURFACE || thermal.is_some() {
                        let elastic_energy_per_area = energy::tangential_energy::<M>(
                            [tau_x, tau_y],
                            [actual_x, actual_y],
                            [previous_x, previous_y],
                            shear_stiffness,
                            compact,
                            stick_weight,
                        );
                        rubber_elastic_energy = rubber_elastic_energy + elastic_energy_per_area * sample_area;
                    }
                }
                if let Some(history) = &mut local_flash {
                    history.advance(panel_heat_flux);
                    flash_peak_rise = flash_peak_rise.max(history.rise());
                }
                if persson_coupled && persson_distance > zero {
                    let end_rise = local_flash
                        .as_ref()
                        .map_or(zero, |history| history.rise()); // [K] flash temperature rise at the panel exit
                    let midpoint = entry_temperature + (rise + end_rise) * half;
                    persson_grip = compound.advance_persson::<M>(persson_grip, persson_distance, midpoint);
                }
                // Integrate panel traction and its moments using the same stress sample.
                let PanelLoads {
                    longitudinal_force,
                    lateral_force,
                    lateral_moment,
                    longitudinal_moment,
                    spin_lateral,
                } = integration::panel_loads::<M>(
                    PanelGeometry {
                        area: sample_area,
                        step: step_x,
                        direction,
                        downstream: x,
                        midpoint,
                        rib_center: rib.center,
                        start_y,
                        end_y,
                    },
                    [tau_x, tau_y],
                    [previous_x, previous_y],
                    shear_stiffness,
                    stick_weight,
                    compact,
                    mesh.is_none(),
                );
                if flattening.is_some() {
                    // Additional contact power = -F dot (delta D / dt) [W].
                    // Divide by signed wheel speed to retain wheel work balance.
                    flattening_torque = flattening_torque
                        - (longitudinal_force * flattening_delta[0] + lateral_force * flattening_delta[1])
                            / (step_t * input.wheel_angular_speed);
                }
                if let Some(samples) = samples.as_deref_mut() {
                    samples.push(BrushPanel {
                        x: midpoint,
                        y: rib.center,
                        length: step_x,
                        width: rib.width,
                        pressure: normal_pressure,
                        shear_x: longitudinal_force / sample_area,
                        shear_y: lateral_force / sample_area,
                        flattening_x: previous_flattening[0],
                        flattening_y: previous_flattening[1],
                    });
                }
                rib_fy = rib_fy + lateral_force;
                rib_fx = rib_fx + longitudinal_force;
                rib_lateral_moment = rib_lateral_moment + spin_lateral;
                raw_moment = raw_moment + lateral_moment - longitudinal_moment;
                let panel_capacity = shear_stress_limit * sample_area; // [N] local panel friction capacity
                let panel_normal = normal_pressure * sample_area; // [N] normal load carried by the panel
                weighted_mu = weighted_mu + panel_capacity;
                integrated_normal = integrated_normal + panel_normal;
                if sliding {
                    sliding_capacity = sliding_capacity + panel_capacity;
                    sliding_normal = sliding_normal + panel_normal;
                }
            }
            // Scale the full-adhesion slip stiffness of this rib by its
            // sticking length / full length. No extra traversal is needed.
            // C_bi * L_stick/L = (G/t * b*L) * L_stick/2 [N].
            sticking_stiffness = sticking_stiffness + strip_stiffness * (rib_sticking_length * half);
            output.f_x = output.f_x + rib_fx;
            output.f_y = output.f_y + rib_fy;
            spin_moments[0] = spin_moments[0] + rib.center * rib_fx;
            // Belt slip uses the interval midpoint; forces are sampled downstream.
            let uniform_midpoint_correction = if mesh.is_some() {
                zero
            } else {
                uniform_step * (direction * half) * rib_fy
            };
            spin_moments[1] = spin_moments[1] + rib_lateral_moment + uniform_midpoint_correction;
            if let Some((map, _, moduli, _)) = thermal {
                let q_rubber_hyst = M::c(std::f64::consts::TAU) // [W] rubber hysteresis heat generation
                    * moduli.loss_tangent
                    * passage_rate
                    * rubber_elastic_energy;
                map.accumulate(q_friction, &mut heat.q_friction);
                map.accumulate(q_rubber_hyst, &mut heat.q_rubber_hyst);
            }
        }
        // Publish the integrated force, moment, heat and stiffness result.
        output.yaw_moment = raw_moment + output.f_x * input.belt.effective_center * M::c(yaw_arm_reduction);
        output.m_z = raw_moment - M::c(lateral_offset) * output.f_x;
        if integrated_normal > zero {
            output.effective_friction = weighted_mu / integrated_normal;
            output.sliding_load_fraction = sliding_normal / integrated_normal;
        }
        if sliding_normal > zero {
            output.mu_sliding = sliding_capacity / sliding_normal;
        }
        Passage {
            loads: output,
            spin_moments,
            flattening_torque,
            heat,
            adhesion_stiffness,
            sticking_stiffness,
            tangential_stiffness,
            area,
            friction_capacity: weighted_mu,
            flash_rise_area,
            flash_peak_rise,
        }
    }
}
