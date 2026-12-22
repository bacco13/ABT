//! Low-speed force memory and direction checks for the composed tyre.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{LowSpeedContact, Tyre};

type F = Passive<f64>;

fn evaluate(u: f64, rolling: f64, v: f64, dx: f64, dy: f64, load: f64) -> (Tyre, Bus<VehicleBus<F>>) {
    let setup = ConfigurationParser::from_json(include_str!("../setup_dil.json")).unwrap();
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<F>(VehicleBus::<F>::default());
    tyre.parametrise(&mut bus, &setup);
    let d = &mut bus.data_mut().tyres.fl;
    d.u = u; // [m/s] longitudinal centre speed
    d.v = v; // [m/s] lateral centre speed
    d.omega = rolling / d.r; // [rad/s] signed wheel speed
    d.r_loaded = d.r - load / d.k_z; // [m] prescribed compression
    d.dx = dx; // [m] longitudinal force memory
    d.dy = dy; // [m] lateral force memory
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    tyre.forces(&mut bus);
    tyre.dynamics(&mut bus);
    (tyre, bus)
}

#[test]
fn rest_preserves_sub_limit_force_and_slip_evolves_it() {
    let (_, bus) = evaluate(0.0, 0.0, 0.0, 0.001, -0.001, 4000.0);
    let d = &bus.data().tyres.fl;
    assert!(d.f_x > 0.0 && d.f_y < 0.0);
    assert!(d.mux > 0.0 && d.muy > 0.0);
    assert_eq!(
        (d.mu_sliding, d.sliding_load_fraction),
        (0.0, 0.0)
    );
    assert!(d.dx_dot.abs() < 1e-12 && d.dy_dot.abs() < 1e-12);
    for (u, rolling, expected) in [
        (1.0, 0.0, -1.0),
        (-1.0, 0.0, 1.0),
        (0.0, 0.2, 1.0),
        (0.0, -0.2, -1.0),
    ] {
        let (_, bus) = evaluate(u, rolling, 0.0, 0.0, 0.0, 4000.0);
        assert!(
            bus.data().tyres.fl.dx_dot * expected > 0.0,
            "u={u}, rolling={rolling}"
        );
    }
}

#[test]
fn stationary_force_comes_from_stored_deformation_and_does_no_work() {
    let (_, unloaded_state) = evaluate(0.0, 0.0, 0.0, 0.0, 0.0, 4000.0);
    let virgin = &unloaded_state.data().tyres.fl;
    assert_eq!(
        (
            virgin.f_x,
            virgin.f_y,
            virgin.dx_dot,
            virgin.dy_dot
        ),
        (0.0, 0.0, 0.0, 0.0)
    );

    let (_, preloaded_state) = evaluate(0.0, 0.0, 0.0, 0.001, -0.001, 4000.0);
    let d = &preloaded_state.data().tyres.fl;
    let stored_energy = 0.5 * (d.k_longitudinal * d.dx * d.dx + d.k_lateral_effective * d.dy * d.dy); // [J]
    let stored_power = d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot; // [W]
    let road_power = d.f_x * (d.u - d.omega * d.r) + d.f_y * d.v; // [W] contact work in the unloaded-radius convention
    assert!(stored_energy > 0.0 && d.f_x > 0.0 && d.f_y < 0.0);
    assert!(stored_power.abs() < 1e-9 && road_power.abs() < 1e-9);

    let (_, overloaded_state) = evaluate(0.0, 0.0, 0.0, 1.0, 0.0, 4000.0);
    let d = &overloaded_state.data().tyres.fl;
    let stored_power = d.k_longitudinal * d.dx * d.dx_dot; // [W]
    assert!(stored_power < 0.0 && d.f_x <= d.friction_capacity);
}

#[test]
fn low_speed_combined_force_is_bounded_and_unloaded_force_vanishes() {
    for rolling in [0.0, 0.5, 1.0, 1.99, 2.0, 2.01, 20.0, -0.5, -1.99, -20.0] {
        let (_, bus) = evaluate(0.0, rolling, 0.0, 1.0, 1.0, 4000.0);
        let d = &bus.data().tyres.fl;
        let force = d.f_x.hypot(d.f_y);
        assert!(
            force <= d.friction_capacity * 1.0000001,
            "rolling={rolling}, force={force}, limit={}",
            d.friction_capacity
        );
        let (_, bus) = evaluate(0.0, rolling, 0.0, 0.1, 0.1, 0.0);
        let d = &bus.data().tyres.fl;
        assert_eq!((d.f_x, d.f_y, d.m_z), (0.0, 0.0, 0.0));
        if rolling == 0.0 {
            assert!(d.dx_dot < 0.0 && d.dy_dot < 0.0);
        }
    }
    let (_, bus) = evaluate(0.0, 20.0, 0.0, 0.1, 0.1, 0.0);
    let d = &bus.data().tyres.fl;
    assert_eq!((d.f_x, d.f_y, d.m_z), (0.0, 0.0, 0.0));
}

#[test]
fn blend_is_continuous_and_normal_speed_is_exactly_unmodified() {
    let contact = LowSpeedContact::default();
    for speed in [-10.0, -2.0, 2.0, 10.0] {
        assert_eq!(contact.weight::<F>(speed), 0.0);
    }
    assert_eq!(contact.weight::<F>(0.0), 1.0);
    for point in [0.0, 2.0, -2.0] {
        let delta = 1e-6;
        let left = contact.weight::<F>(point - delta);
        let right = contact.weight::<F>(point + delta);
        assert!((left - right).abs() < 1e-9);
    }
}

#[test]
fn transition_speed_comes_from_the_corner_setup() {
    let mut setup = ConfigurationParser::from_json(include_str!("../setup_dil.json")).unwrap();
    setup.set("tyres.fl.low_speed_transition", 3.5);
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<F>(VehicleBus::<F>::default());
    tyre.parametrise(&mut bus, &setup);
    assert_eq!(tyre.low_speed.transition_speed, 3.5);
    assert_eq!(tyre.low_speed.weight::<F>(3.5), 0.0);
    assert!(tyre.low_speed.weight::<F>(2.0) > 0.0);
}

#[test]
fn reverse_passage_has_opposing_driving_and_braking_signs() {
    for (u, rolling, sign) in [
        (-10.0, -11.0, -1.0),
        (-10.0, -9.0, 1.0),
        (10.0, 11.0, 1.0),
        (10.0, 9.0, -1.0),
    ] {
        let (_, bus) = evaluate(u, rolling, 0.0, 0.0, 0.0, 4000.0);
        let force = bus.data().tyres.fl.f_x_brush;
        assert!(
            force * sign > 0.0,
            "u={u}, rolling={rolling}, force={force}"
        );
    }
}

#[test]
fn reverse_inflow_reverses_the_lateral_moment_arm() {
    let (_, forward) = evaluate(10.0, 10.0, 0.5, 0.0, 0.0, 4000.0);
    let (_, reverse) = evaluate(-10.0, -10.0, 0.5, 0.0, 0.0, 4000.0);
    let a = &forward.data().tyres.fl;
    let b = &reverse.data().tyres.fl;
    assert!(a.f_y_brush < 0.0 && b.f_y_brush < 0.0);
    assert!((a.f_y_brush - b.f_y_brush).abs() < 1e-8);
    assert!((a.m_z_brush + b.m_z_brush).abs() < 1e-8);
}

#[test]
fn opposite_wheel_and_vehicle_speeds_generate_opposing_force() {
    for (u, rolling) in [(1.0, -1.0), (-1.0, 1.0)] {
        let (_, bus) = evaluate(u, rolling, 0.2, 0.0, 0.0, 4000.0);
        let d = &bus.data().tyres.fl;
        assert!(d.f_x * (rolling - u) > 0.0);
        assert!(d.f_y < 0.0);
        assert!(d.f_x.hypot(d.f_y) <= d.friction_capacity * 1.0000001);
    }
}

#[test]
fn low_speed_damper_dissipates_energy_in_unsaturated_contact() {
    let (_, bus) = evaluate(0.05, 0.0, 0.02, 0.001, -0.001, 4000.0);
    let d = &bus.data().tyres.fl;
    // [W] Work at the two contact velocities plus the change of stored
    // carcass energy. This test uses the undeformed rolling radius assumed
    // by the kinematics; it is not a complete loaded-radius energy balance.
    let mechanical_power = d.f_x * (d.u - d.omega * d.r) + d.f_y * d.v;
    let stored_power = d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot;
    assert!(mechanical_power + stored_power < -0.01);
}

#[test]
fn low_speed_unsaturated_power_is_dissipative_in_both_directions() {
    for u in [-0.005, 0.0, 0.005] {
        for v in [-0.005, 0.0, 0.005] {
            for (dx, dy) in [(0.0, 0.0), (0.0002, -0.0003), (-0.0002, 0.0003)] {
                let (_, bus) = evaluate(u, 0.0, v, dx, dy, 4000.0);
                let d = &bus.data().tyres.fl;
                let contact_power = d.f_x * (d.u - d.omega * d.r) + d.f_y * d.v; // [W]
                let stored_power =
                    d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot; // [W]
                assert!(
                    contact_power + stored_power <= 1e-7,
                    "u={u}, v={v}, dx={dx}, dy={dy}, residual={}",
                    contact_power + stored_power
                );
            }
        }
    }
}

#[test]
fn locked_wheel_saturated_unloading_does_not_create_energy() {
    for u in [-1.0, -0.2, 0.0, 0.2, 1.0] {
        for v in [-0.2, 0.0, 0.2] {
            for (dx, dy) in [
                (-0.05, 0.0),
                (-0.02, 0.01),
                (0.0, 0.0),
                (0.02, -0.01),
                (0.05, 0.0),
            ] {
                let (_, bus) = evaluate(u, 0.0, v, dx, dy, 4000.0);
                let d = &bus.data().tyres.fl;
                let contact_power = d.f_x * (d.u - d.omega * d.r) + d.f_y * d.v; // [W]
                let stored_power =
                    d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot; // [W]
                assert!(
                    contact_power + stored_power <= 1e-6,
                    "u={u}, v={v}, dx={dx}, dy={dy}, residual={}",
                    contact_power + stored_power
                );
                assert!(d.f_x.hypot(d.f_y) <= d.friction_capacity * (1.0 + 1e-12));
            }
        }
    }
}

#[test]
fn transition_and_forward_unloading_cannot_release_more_than_stored_power() {
    let mut checked = 0;
    for rolling in [-2.5_f64, -2.0, -1.9, -1.0, 0.0, 1.0, 1.9, 2.0, 2.5] {
        for u in [-1.0, -0.2, 0.2, 1.0] {
            for v in [-0.2, 0.0, 0.2] {
                for (dx, dy) in [(-0.05, 0.0), (-0.02, 0.01), (0.02, -0.01), (0.05, 0.0)] {
                    let (_, bus) = evaluate(u, rolling, v, dx, dy, 4000.0);
                    let d = &bus.data().tyres.fl;
                    let contact_power = d.f_x * d.sigma_x - d.f_y * d.v; // [W] power entering the tyre
                    if rolling.abs() <= 2.0 || contact_power < -1e-4 {
                        checked += 1;
                        let stored_power =
                            d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot; // [W]
                        assert!(
                            stored_power - contact_power <= 1e-5,
                            "rolling={rolling}, u={u}, v={v}, dx={dx}, dy={dy}, excess={}",
                            stored_power - contact_power
                        );
                    }
                }
            }
        }
    }
    assert!(checked > 50, "unloading cases checked: {checked}");
}

#[test]
fn transition_limits_excess_energy_storage_when_contact_absorbs_power() {
    let (_, bus) = evaluate(
        -1.6808427848406167,
        -1.676974377612849,
        -0.16419965113984247,
        -0.003935992629631235,
        0.04095160971163196,
        4000.0,
    );
    let d = &bus.data().tyres.fl;
    let contact_power = d.f_x * d.sigma_x - d.f_y * d.v; // [W]
    let stored_power = d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot; // [W]
    assert!(contact_power > 0.0);
    assert!(
        stored_power - contact_power <= 1e-5,
        "excess={}",
        stored_power - contact_power
    );

    let rolling = -2.0;
    let (_, boundary) = evaluate(
        rolling - 0.0038684072277677,
        rolling,
        -0.16419965113984247,
        -0.003935992629631235,
        0.04095160971163196,
        4000.0,
    );
    let d = &boundary.data().tyres.fl;
    let contact = d.f_x * d.sigma_x - d.f_y * d.v;
    let stored = d.k_longitudinal * d.dx * d.dx_dot + d.k_lateral_effective * d.dy * d.dy_dot;
    assert!(
        contact > 0.0 && stored - contact <= 1e-5,
        "boundary excess={}",
        stored - contact
    );
}

#[test]
fn state_rates_are_continuous_at_energy_guard_boundaries() {
    for magnitude in [2.0, 3.0] {
        let sample = |speed: f64| {
            let (_, bus) = evaluate(
                speed - 0.0038684072277677,
                speed,
                -0.16419965113984247,
                -0.003935992629631235,
                0.04095160971163196,
                4000.0,
            );
            let d = &bus.data().tyres.fl;
            (d.dx_dot, d.dy_dot)
        };
        let a = sample(-magnitude - 1e-6);
        let b = sample(-magnitude + 1e-6);
        assert!(
            (a.0 - b.0).abs() < 1e-3 && (a.1 - b.1).abs() < 1e-3,
            "magnitude={magnitude}, left={a:?}, right={b:?}"
        );
    }
}

#[test]
fn low_speed_dissipation_reaches_thermal_surface() {
    let (_, resting) = evaluate(0.0, 0.0, 0.0, 0.0, 0.0, 4000.0);
    let (_, sliding) = evaluate(0.5, 0.0, 0.0, 0.0, 0.0, 4000.0);
    let cold = resting.data().tyres.fl.thermal.t_dot[..4]
        .iter()
        .sum::<f64>();
    let heated = sliding.data().tyres.fl.thermal.t_dot[..4]
        .iter()
        .sum::<f64>();
    assert!(heated > cold, "rest={cold}, sliding={heated}");
}

#[test]
fn low_speed_target_is_continuous_across_stopped_rotation() {
    let (_, left) = evaluate(0.1, -1e-5, 0.02, 0.001, 0.0, 4000.0);
    let (_, at) = evaluate(0.1, 0.0, 0.02, 0.001, 0.0, 4000.0);
    let (_, right) = evaluate(0.1, 1e-5, 0.02, 0.001, 0.0, 4000.0);
    let centre = at.data().tyres.fl.f_x_brush;
    assert!((left.data().tyres.fl.f_x_brush - centre).abs() < 2.0);
    assert!((right.data().tyres.fl.f_x_brush - centre).abs() < 2.0);
    let cap = at.data().tyres.fl.friction_capacity;
    assert!((left.data().tyres.fl.friction_capacity - cap).abs() < 0.1);
    assert!((right.data().tyres.fl.friction_capacity - cap).abs() < 0.1);
}

#[test]
fn local_contact_pressure_lowers_capacity_through_stopped_rotation() {
    let capacity = |rolling, slope| {
        let (mut tyre, mut bus) = evaluate(0.0, rolling, 0.0, 0.0, 0.0, 4000.0);
        tyre.compound.friction_contact_pressure_slope = slope;
        tyre.forces(&mut bus);
        bus.data().tyres.fl.friction_capacity
    };
    let slope = -5e-7;
    let loaded = capacity(0.0, slope);
    assert!(loaded > 0.0 && loaded < capacity(0.0, 0.0));
    for rolling in [-1e-5, 1e-5] {
        assert!((capacity(rolling, slope) - loaded).abs() < 0.1);
    }
}

#[test]
fn saturated_resultant_is_continuous_across_transition() {
    for sign in [-1.0, 1.0] {
        let (_, below) = evaluate(0.0, sign * (2.0 - 1e-6), 0.0, 0.1, 0.1, 4000.0);
        let (_, above) = evaluate(0.0, sign * (2.0 + 1e-6), 0.0, 0.1, 0.1, 4000.0);
        let a = &below.data().tyres.fl;
        let b = &above.data().tyres.fl;
        assert!(
            (a.f_x - b.f_x).abs() < 0.1,
            "{} vs {}",
            a.f_x,
            b.f_x
        );
        assert!(
            (a.f_y - b.f_y).abs() < 0.1,
            "{} vs {}",
            a.f_y,
            b.f_y
        );
    }
}

/// A locked wheel connected to a 1000 kg translating mass. This externally
/// integrates the exposed tyre state; the tyre itself remains an RHS model.
fn locked_wheel_with_external_force(external: f64) -> (f64, f64, f64) {
    let (mut tyre, mut bus) = evaluate(0.0, 0.0, 0.0, 0.0, 0.0, 4000.0);
    let mut speed = 0.0;
    let mut position = 0.0;
    let step = 0.001; // [s]
    for _ in 0..5000 {
        bus.data_mut().tyres.fl.u = speed;
        tyre.kinematics(&mut bus);
        tyre.forces(&mut bus);
        tyre.dynamics(&mut bus);
        let d = &bus.data().tyres.fl;
        let acceleration = (external + d.f_x) / 1000.0; // [m/s²]
        let dx_dot = d.dx_dot; // [m/s]
        position += speed * step;
        speed += acceleration * step;
        bus.data_mut().tyres.fl.dx += dx_dot * step;
    }
    tyre.kinematics(&mut bus);
    tyre.forces(&mut bus);
    (speed, position, bus.data().tyres.fl.f_x)
}

#[test]
fn locked_wheel_holds_sub_limit_load_and_slides_above_limit() {
    let (held_speed, held_position, held_force) = locked_wheel_with_external_force(1000.0);
    assert!(held_speed.abs() < 0.02, "speed={held_speed}");
    assert!(
        (held_force + 1000.0).abs() < 30.0,
        "force={held_force}"
    );
    assert!(
        held_position.abs() < 0.03,
        "position={held_position}"
    );
    let (sliding_speed, sliding_position, sliding_force) = locked_wheel_with_external_force(9000.0);
    assert!(
        sliding_speed > 2.0 && sliding_position > 1.0,
        "speed={sliding_speed}, position={sliding_position}"
    );
    assert!(sliding_force < 0.0 && sliding_force.abs() < 9000.0);
}
