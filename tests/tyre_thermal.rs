use fabrica::{Bus, ConfigurationParser, ModelType, Passive, SubModel, Tangent};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::contact_patch::ContactRib;
use pneumos::tyre::thermal::{
    ContactThermalWeights, BELT_LAYERS, CELSIUS_ZERO_K, RUBBER_LAYERS, TREAD_NODES, WIDTH,
};
use pneumos::tyre::{Compound, Tyre};

type Fast = Passive<f64>;
type Diff = Tangent<f64, 8>;
const WARM: f64 = CELSIUS_ZERO_K + 80.0;

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected}"
    );
}

fn setup(tyre_keys: &str, thermal_keys: &str) -> ConfigurationParser {
    // The ambient and road conductances are zero so changes in stored
    // energy can be attributed to internal transfer and mechanical heating.
    ConfigurationParser::from_json(&format!(
        r#"{{"tyres":{{"fl":{{{tyre_keys}"thermal":{{
            "k_conv":0,"k_ground":0,
            "h_rim_amb":0,{thermal_keys}"initial_temperature_c":80
        }}}}}}}}"#,
    ))
    .unwrap()
}

fn rig<M: ModelType>(config: &ConfigurationParser) -> (Tyre, Bus<VehicleBus<M>>) {
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<M>(VehicleBus::default());
    tyre.parametrise(&mut bus, config);
    (tyre, bus)
}

fn rolling<M: ModelType>(bus: &mut Bus<VehicleBus<M>>, speed: f64, slip: f64, load: f64) {
    let data = bus.data_mut();
    data.chassis.u = M::c(speed);
    let d = &mut data.tyres.fl;
    d.u = M::c(speed);
    d.omega = M::c(speed * (1.0 + slip)) / d.r;
    d.r_loaded = d.r - M::c(load) / d.k_z;
}

#[test]
fn closed_network_conserves_energy_and_links_pressure_to_kelvin() {
    let (mut tyre, mut bus) = rig::<Fast>(&setup("", ""));
    tyre.evaluate(&mut bus);
    let t = &bus.data().tyres.fl.thermal;
    assert!(t.t_dot.iter().all(|rate| rate.abs() < 1e-12));
    close(t.rim_temperature_dot, 0.0, 1e-12);
    close(t.gas_temperature_dot, 0.0, 1e-12);

    let d = &mut bus.data_mut().tyres.fl;
    d.thermal.t[0] += 30.0;
    d.thermal.gas_temperature += 15.0;
    // Start the transient on the ideal gas constraint.
    let reference_pressure = 200_000.0 + 101_325.0; // [Pa] absolute pressure at fill
    let pressure_slope = reference_pressure / WARM; // [Pa/K]
    d.inflation_pressure += pressure_slope * 15.0;
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let t = &d.thermal;
    assert!(t.t_dot[0] < 0.0 && t.t_dot[1] > 0.0 && t.t_dot[WIDTH] > 0.0);
    assert!(t.gas_temperature_dot < 0.0 && t.rim_temperature_dot > 0.0);
    close(
        d.inflation_pressure_dot,
        pressure_slope * t.gas_temperature_dot,
        1e-9,
    );

    let cell_area = std::f64::consts::TAU * d.r * tyre.structural.belt_width / WIDTH as f64;
    let rubber_capacity = cell_area * tyre.compound.thickness / RUBBER_LAYERS as f64 * 1150.0 * 1700.0;
    let belt_capacity = cell_area * tyre.structural.belt_thickness / BELT_LAYERS as f64
        * tyre.structural.belt_density
        * 1100.0;
    let gas_capacity = reference_pressure * 0.025 * 718.0 / (287.05 * WARM);
    let rim_capacity = 7.0 * 900.0;
    let power: f64 = t.t_dot[..RUBBER_LAYERS * WIDTH]
        .iter()
        .sum::<f64>()
        * rubber_capacity
        + t.t_dot[RUBBER_LAYERS * WIDTH..]
            .iter()
            .sum::<f64>()
            * belt_capacity
        + t.gas_temperature_dot * gas_capacity
        + t.rim_temperature_dot * rim_capacity;
    close(power, 0.0, 1e-9);
}

#[test]
fn external_thermal_integration_heats_gas_and_reduces_membrane_area() {
    let config = setup("", r#""initial_gas_temperature_c":60,"#);
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    rolling(&mut bus, 0.0, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let initial_area = d.contact_patch_area;
    let gas_ratio = (d.inflation_pressure + 101_325.0) / d.thermal.gas_temperature;
    // The caller integrates every thermal state, including gauge pressure.
    for _ in 0..20 {
        let d = &mut bus.data_mut().tyres.fl;
        let step = 0.1; // [s]
        for (temperature, rate) in d.thermal.t.iter_mut().zip(d.thermal.t_dot) {
            *temperature += step * rate;
        }
        d.thermal.gas_temperature += step * d.thermal.gas_temperature_dot;
        d.thermal.rim_temperature += step * d.thermal.rim_temperature_dot;
        d.inflation_pressure += step * d.inflation_pressure_dot;
        tyre.evaluate(&mut bus);
    }
    let d = &bus.data().tyres.fl;
    assert!(d.thermal.gas_temperature > CELSIUS_ZERO_K + 60.0);
    assert!(d.inflation_pressure > 200_000.0 && d.contact_patch_area < initial_area);
    close(
        (d.inflation_pressure + 101_325.0) / d.thermal.gas_temperature,
        gas_ratio,
        1e-10,
    );
}

#[test]
fn road_air_and_rim_exchange_have_the_expected_signs() {
    let config = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{"thermal":{
        "initial_temperature_c":80,"k_conv":25,"k_ground":1200
    }}}}"#,
    )
    .unwrap();
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    bus.data_mut().world.ambient_temperature = WARM - 10.0;
    bus.data_mut().world.ground_temperature = WARM + 20.0;
    tyre.evaluate(&mut bus);
    let t = &bus.data().tyres.fl.thermal;
    assert!(t.t_dot[..WIDTH].iter().all(|rate| *rate < 0.0));
    assert!(t.rim_temperature_dot < 0.0);
    rolling(&mut bus, 0.0, 0.0, 8000.0);
    tyre.evaluate(&mut bus);
    // The road exchanges heat even at standstill and acts only on the surface.
    let t = &bus.data().tyres.fl.thermal;
    assert!(t.t_dot[1] > 0.0 && t.t_dot[2] > 0.0);
    assert!(t.t_dot[WIDTH..]
        .iter()
        .all(|rate| rate.abs() < 1e-12));
}

#[test]
fn contact_mapping_preserves_heat_and_temperature_work() {
    let rib = ContactRib {
        center: -0.067,
        width: 0.12,
        length: 0.16,
        normal_force: 1000.0,
    };
    let map = ContactThermalWeights::for_rib(0.28, &rib);
    assert!(
        map.0
            .iter()
            .filter(|weight| **weight > 0.0)
            .count()
            >= 2
    );
    assert!(map.0.iter().all(|weight| *weight >= -1e-14));
    close(map.0.iter().sum::<f64>(), 1.0, 1e-14);
    let mut flux = [0.0; WIDTH];
    map.accumulate(250.0, &mut flux);
    close(flux.iter().sum::<f64>(), 250.0, 1e-12);
    let temperature = [280.0, 300.0, 320.0, 350.0];
    close(
        map.temperature(&temperature) * 250.0,
        flux.iter()
            .zip(temperature)
            .map(|(q, t)| q * t)
            .sum(),
        1e-9,
    );
}

#[test]
fn moving_contact_mapping_preserves_temperature_gradients_in_autodiff() {
    fn temperature<M: ModelType>(centre: M::Value, width: M::Value) -> M::Value {
        let rib = ContactRib {
            center: centre,
            width,
            length: M::c(0.16),
            normal_force: M::c(1000.0),
        };
        let temperatures = [280.0, 300.0, 320.0, 350.0].map(M::c);
        ContactThermalWeights::for_rib(0.28, &rib).temperature(&temperatures)
    }
    let width = 0.12;
    // Cross a fixed thermal column boundary with the strip's leading side.
    for centre in [-0.132, -0.130, -0.128, -0.03, 0.001] {
        let mut active_centre = Diff::c(centre);
        Diff::seed(&mut active_centre, 0);
        let output = temperature::<Diff>(active_centre, Diff::c(width));
        let step = 1e-6;
        let expected = (temperature::<Fast>(centre + step, width)
            - temperature::<Fast>(centre - step, width))
            / (2.0 * step);
        close(Diff::derivative(output, 0), expected, 1e-5);
    }
}

#[test]
fn gross_sliding_heat_matches_interface_work_and_stays_at_the_surface() {
    let config = setup(
        r#""compound_shear_modulus":1e9,"#,
        r#""friction_to_tyre":0.5,"rubber":{"maxwell_relaxed_ratio":1,"residual_loss_tangent":0},
           "belt":{"loss_tangent":0},"#,
    );
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    rolling(&mut bus, 20.0, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    assert!(bus
        .data()
        .tyres
        .fl
        .thermal
        .t_dot
        .iter()
        .all(|rate| rate.abs() < 1e-12));

    rolling(&mut bus, 20.0, 0.5, 4000.0);
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let capacity = std::f64::consts::TAU * d.r * tyre.structural.belt_width / WIDTH as f64
        * tyre.compound.thickness
        / RUBBER_LAYERS as f64
        * 1150.0
        * 1700.0; // [J/K] one surface cell
    let power = capacity * d.thermal.t_dot[..WIDTH].iter().sum::<f64>();
    let slide_power = 0.5 * d.f_x_brush * 10.0; // [W] tyre share, 10 m/s due to imposed slip
    assert!(power > 0.0);
    close(power, slide_power, 1e-3 * slide_power);
    assert!(d.thermal.t_dot[WIDTH..]
        .iter()
        .all(|rate| rate.abs() < 1e-12));
}

#[test]
fn rolling_hysteresis_separates_rubber_and_belt_sources() {
    let config = setup(
        "",
        r#""friction_to_tyre":0,"belt":{"loss_tangent":0},"#,
    );
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    rolling(&mut bus, 20.0, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    let rates = bus.data().tyres.fl.thermal.t_dot;
    assert!(rates[..RUBBER_LAYERS * WIDTH]
        .iter()
        .all(|rate| *rate > 0.0));
    assert!(rates[RUBBER_LAYERS * WIDTH..]
        .iter()
        .all(|rate| rate.abs() < 1e-12));

    let config = setup(
        "",
        r#""friction_to_tyre":0,"belt":{"loss_tangent":0.02},
        "rubber":{"maxwell_relaxed_ratio":1,"residual_loss_tangent":0},"#,
    );
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    rolling(&mut bus, 20.0, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    let rates = bus.data().tyres.fl.thermal.t_dot;
    assert!(rates[..RUBBER_LAYERS * WIDTH]
        .iter()
        .all(|rate| rate.abs() < 1e-12));
    assert!(rates[RUBBER_LAYERS * WIDTH..]
        .iter()
        .all(|rate| *rate > 0.0));
}

#[test]
fn compression_hysteresis_matches_integrated_parabolic_elastic_energy() {
    let config = setup(
        r#""nrows":1,"nnodes_x":5,"mu_static":0,"#,
        r#""belt":{"loss_tangent":0},"rubber":{"maxwell_relaxed_ratio":1,"residual_loss_tangent":0.04},"#,
    );
    let (mut tyre, mut bus) = rig::<Fast>(&config);
    let speed = 20.0; // [m/s] free rolling with no frictional or shear work
    rolling(&mut bus, speed, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let rib = tyre
        .contact_patch
        .footprint::<Fast>(d.f_z, d.inflation_pressure, d.r)
        .ribs(1, d.f_z)[0];
    let membrane_pressure = d.f_z / d.contact_patch_area; // [Pa] regularised inflation pressure
    let compression_modulus = 6.0 * tyre.compound.shear_modulus; // [Pa] no Maxwell branch in this test

    // The mean square of the panel-averaged pressure differs from the
    // continuous mean square by this factor for a parabolic chord.
    let inv_n2 = 1.0 / 25.0;
    let quadrature_factor = 1.0 - 5.0 / 6.0 * inv_n2 + 2.0 / 3.0 * inv_n2 * inv_n2;
    let elastic_energy =
        0.6 * d.f_z * membrane_pressure * tyre.compound.thickness / compression_modulus * quadrature_factor; // [J] compressive elastic energy stored in the patch
    let expected_power = std::f64::consts::TAU * 0.04 * speed / rib.length * elastic_energy; // [W] hysteresis loss

    let rubber_cell_area = std::f64::consts::TAU * d.r * tyre.structural.belt_width / WIDTH as f64; // [m²]
    let rubber_cell_capacity =
        rubber_cell_area * tyre.compound.thickness / RUBBER_LAYERS as f64 * 1150.0 * 1700.0; // [J/K]
    let actual_power = d.thermal.t_dot[..RUBBER_LAYERS * WIDTH]
        .iter()
        .sum::<f64>()
        * rubber_cell_capacity; // [W] energy rate recovered from the thermal state
    close(actual_power, expected_power, 1e-9);
}

#[test]
fn heating_vanishes_through_the_lift_off_rounding_band() {
    let (mut tyre, mut bus) = rig::<Fast>(&setup("", ""));
    let mut previous = f64::INFINITY;
    for load in [1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 0.0] {
        rolling(&mut bus, 30.0, 0.1, load);
        tyre.evaluate(&mut bus);
        let max_rate = bus
            .data()
            .tyres
            .fl
            .thermal
            .t_dot
            .iter()
            .map(|rate| rate.abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_rate.is_finite() && max_rate <= previous,
            "load {load}, rate {max_rate}"
        );
        previous = max_rate;
    }
    close(previous, 0.0, 1e-12);
}

#[test]
fn gaussian_and_maxwell_calibration_reaches_the_target_moduli() {
    let compound = Compound::default();
    close(
        compound.temperature_friction_factor::<Fast>(WARM),
        1.0,
        1e-12,
    );
    close(
        compound.temperature_friction_factor::<Fast>(WARM + 15.0),
        0.97,
        1e-12,
    );
    let frequency = compound.thermal.reference_frequency;
    let modulus = |temperature, hz| {
        compound
            .rubber_moduli::<Fast>(temperature, hz)
            .shear
    };
    close(
        modulus(WARM, frequency),
        compound.shear_modulus,
        1e-9,
    );
    close(
        modulus(WARM + 20.0, frequency) / compound.shear_modulus,
        0.8,
        1e-5,
    );
    close(
        modulus(WARM + 25.0, frequency) / compound.shear_modulus,
        0.8,
        1e-6,
    );
    assert!(modulus(WARM, frequency / 2.0) < modulus(WARM, 2.0 * frequency));
}

#[test]
fn thermal_states_feed_back_into_the_composed_brush() {
    let (mut tyre, mut bus) = rig::<Fast>(&setup("", ""));
    rolling(&mut bus, 20.0, 0.10, 4000.0);
    tyre.evaluate(&mut bus);
    let d = &mut bus.data_mut().tyres.fl;
    let baseline_mu = d.mux;
    let baseline_g = d.compound_shear_modulus;
    d.thermal.t[..WIDTH].fill(WARM + 15.0);
    tyre.evaluate(&mut bus);
    let d = &mut bus.data_mut().tyres.fl;
    close(d.mux / baseline_mu, 0.97, 1e-12);
    close(d.compound_shear_modulus, baseline_g, 1e-8);
    d.thermal.t[(RUBBER_LAYERS - 1) * WIDTH..RUBBER_LAYERS * WIDTH].fill(WARM + 20.0);
    tyre.evaluate(&mut bus);
    assert!(bus.data().tyres.fl.compound_shear_modulus < baseline_g);
}

#[test]
fn contact_flash_is_causal_and_preserves_traction_and_heat_balance() {
    let (mut baseline, mut unheated) = rig::<Fast>(&setup("", ""));
    let (mut resolved, mut heated) = rig::<Fast>(&setup("", r#""contact_flash_enabled":1,"#));
    rolling(&mut unheated, 20.0, 0.18, 4000.0);
    rolling(&mut heated, 20.0, 0.18, 4000.0);
    baseline.evaluate(&mut unheated);
    resolved.evaluate(&mut heated);
    let cold = &unheated.data().tyres.fl;
    let hot = &heated.data().tyres.fl;
    assert_eq!(cold.thermal.contact_peak_temperature_rise, 0.0);
    assert!(hot.thermal.contact_mean_temperature_rise > 0.0);
    assert!(hot.thermal.contact_peak_temperature_rise >= hot.thermal.contact_mean_temperature_rise);
    assert_eq!(hot.friction_capacity, cold.friction_capacity);
    assert_eq!(hot.f_x_brush, cold.f_x_brush);
    assert_eq!(hot.thermal.t_dot, cold.thermal.t_dot);
    assert_eq!(hot.thermal.t[..WIDTH], [WARM; WIDTH]);
    let rise = hot.thermal.contact_peak_temperature_rise;
    resolved.evaluate(&mut heated);
    assert_eq!(
        heated
            .data()
            .tyres
            .fl
            .thermal
            .contact_peak_temperature_rise,
        rise
    );
    rolling(&mut heated, 0.0, 0.0, 4000.0);
    resolved.evaluate(&mut heated);
    assert_eq!(
        heated
            .data()
            .tyres
            .fl
            .thermal
            .contact_peak_temperature_rise,
        0.0
    );
}

#[test]
fn contact_flash_can_change_grip_with_the_fixed_ratio_law() {
    let (mut monitor, mut one_way) = rig::<Fast>(&setup("", r#""contact_flash_enabled":1,"#));
    let (mut tyre, mut feedback) = rig::<Fast>(&setup(
        "",
        r#""contact_flash_enabled":1,"contact_flash_grip_feedback":1,"#,
    ));
    for slip in [0.0, 0.18] {
        rolling(&mut one_way, 20.0, slip, 4000.0);
        rolling(&mut feedback, 20.0, slip, 4000.0);
        monitor.evaluate(&mut one_way);
        tyre.evaluate(&mut feedback);
        let reference = &one_way.data().tyres.fl;
        let heated = &feedback.data().tyres.fl;
        assert_eq!(heated.thermal.t[..WIDTH], [WARM; WIDTH]);
        if slip == 0.0 {
            assert_eq!(heated.thermal.contact_peak_temperature_rise, 0.0);
            assert_eq!(
                heated.friction_capacity,
                reference.friction_capacity
            );
        } else {
            assert!(heated.thermal.contact_peak_temperature_rise > 0.0);
            assert!(heated.friction_capacity < reference.friction_capacity);
            assert!(heated.f_x_brush.abs() < reference.f_x_brush.abs());
        }
    }
}

#[test]
fn coupled_thermal_jacobian_agrees_with_finite_differences() {
    // The active full-vehicle bus exceeds the default debug test-thread stack.
    std::thread::Builder::new()
        .stack_size(8 * 1024 * 1024)
        .spawn(|| {
            check_coupled_thermal_jacobian(false, false);
            check_coupled_thermal_jacobian(true, false);
            check_coupled_thermal_jacobian(true, true);
        })
        .unwrap()
        .join()
        .unwrap();
}

fn check_coupled_thermal_jacobian(contact_flash: bool, persson: bool) {
    fn rates<M: ModelType>(input: [M::Value; 3], contact_flash: bool, persson: bool) -> [M::Value; 5] {
        let thermal_key = if contact_flash {
            r#""contact_flash_enabled":1,"#
        } else {
            ""
        };
        let grip_key = if persson {
            r#""persson_thermal_coupling":1,"#
        } else {
            ""
        };
        let (mut tyre, mut bus) = rig::<M>(&setup(grip_key, thermal_key));
        rolling(&mut bus, 30.0, 0.12, 5000.0);
        let d = &mut bus.data_mut().tyres.fl;
        d.thermal.t[1] = input[0];
        d.thermal.t[(RUBBER_LAYERS - 1) * WIDTH + 1] = input[1];
        d.thermal.gas_temperature = input[2];
        tyre.evaluate(&mut bus);
        let d = &bus.data().tyres.fl;
        [
            d.thermal.t_dot[1],
            d.thermal.t_dot[TREAD_NODES - 1],
            d.inflation_pressure_dot,
            d.f_x_brush,
            d.thermal.contact_mean_temperature_rise,
        ]
    }

    let input = [WARM + 10.0, WARM + 2.0, WARM + 5.0];
    let mut active = input.map(Diff::c);
    for (i, value) in active.iter_mut().enumerate() {
        Diff::seed(value, i);
    }
    let output = rates::<Diff>(active, contact_flash, persson);
    let step = 1e-4;
    for col in 0..input.len() {
        let mut plus = input;
        let mut minus = input;
        plus[col] += step;
        minus[col] -= step;
        let upper = rates::<Fast>(plus, contact_flash, persson);
        let lower = rates::<Fast>(minus, contact_flash, persson);
        for row in 0..output.len() {
            let expected = (upper[row] - lower[row]) / (2.0 * step);
            close(
                Diff::derivative(output[row], col),
                expected,
                1e-5 * expected.abs().max(1.0),
            );
        }
    }
}

#[test]
fn configured_heat_transfer_coefficients_and_cavity_properties_set_the_rates() {
    fn configured(
        h_belt: f64,
        h_rim: f64,
        h_ambient: f64,
        k_ground: f64,
        k_conv: f64,
    ) -> (Tyre, Bus<VehicleBus<Fast>>) {
        let json = format!(
            r#"{{"tyres":{{"fl":{{"thermal":{{
            "initial_temperature_c":80,
            "h_gas_belt":{h_belt},"h_gas_rim":{h_rim},"h_rim_amb":{h_ambient},
            "k_ground":{k_ground},"k_conv":{k_conv},"gas_volume":0.04,
            "gas":{{"specific_gas_constant":300,"specific_heat_cv":750}},
            "rim":{{"density":2000,"volume":0.004,"specific_heat":500,
                    "gas_contact_area":0.25,"ambient_area":0.5}}
        }}}}}}}}"#
        );
        let config = ConfigurationParser::from_json(&json).unwrap();
        let (tyre, mut bus) = rig::<Fast>(&config);
        bus.data_mut().world.ambient_temperature = WARM;
        bus.data_mut().world.ground_temperature = WARM;
        (tyre, bus)
    }
    let gas_capacity = (200_000.0 + 101_325.0) * 0.04 / (300.0 * WARM) * 750.0;
    let rim_capacity = 2000.0 * 0.004 * 500.0;

    // The inner belt exchanges over the full circumferential tread area.
    let (mut tyre, mut bus) = configured(13.0, 0.0, 0.0, 0.0, 0.0);
    bus.data_mut().tyres.fl.thermal.gas_temperature += 10.0;
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let total_area = std::f64::consts::TAU * d.r * tyre.structural.belt_width;
    let q_gas_belt = 13.0 * total_area * 10.0;
    close(
        d.thermal.gas_temperature_dot,
        -q_gas_belt / gas_capacity,
        1e-10,
    );
    let belt_capacity = total_area / WIDTH as f64 * tyre.structural.belt_thickness / BELT_LAYERS as f64
        * tyre.structural.belt_density
        * 1100.0;
    close(
        d.thermal.t_dot[TREAD_NODES - 1],
        q_gas_belt / WIDTH as f64 / belt_capacity,
        1e-10,
    );

    // Rim exchange areas are independent, and rim capacity uses density * volume * cp.
    let (mut tyre, mut bus) = configured(0.0, 16.0, 0.0, 0.0, 0.0);
    bus.data_mut().tyres.fl.thermal.gas_temperature += 10.0;
    tyre.evaluate(&mut bus);
    let t = &bus.data().tyres.fl.thermal;
    close(
        t.gas_temperature_dot,
        -16.0 * 0.25 * 10.0 / gas_capacity,
        1e-10,
    );
    close(
        t.rim_temperature_dot,
        16.0 * 0.25 * 10.0 / rim_capacity,
        1e-10,
    );

    let (mut tyre, mut bus) = configured(0.0, 0.0, 12.0, 0.0, 0.0);
    bus.data_mut().tyres.fl.thermal.rim_temperature += 10.0;
    tyre.evaluate(&mut bus);
    close(
        bus.data().tyres.fl.thermal.rim_temperature_dot,
        -12.0 * 0.5 * 10.0 / rim_capacity,
        1e-10,
    );

    // Exposed tread uses the full circumferential area without road contact.
    let (mut tyre, mut bus) = configured(0.0, 0.0, 0.0, 0.0, 21.0);
    bus.data_mut().world.ambient_temperature -= 10.0;
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    let area = std::f64::consts::TAU * d.r * tyre.structural.belt_width;
    let surface_capacity =
        area / WIDTH as f64 * tyre.compound.thickness / RUBBER_LAYERS as f64 * 1150.0 * 1700.0;
    close(
        d.thermal.t_dot[..WIDTH].iter().sum::<f64>() * surface_capacity,
        -21.0 * area * 10.0,
        1e-9,
    );

    // Road exchange acts over the actual contact area, even at standstill.
    let (mut tyre, mut bus) = configured(0.0, 0.0, 0.0, 500.0, 0.0);
    bus.data_mut().world.ground_temperature -= 10.0;
    rolling(&mut bus, 0.0, 0.0, 4000.0);
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    close(
        d.thermal.t_dot[..WIDTH].iter().sum::<f64>() * surface_capacity,
        -500.0 * d.contact_patch_area * 10.0,
        1e-7,
    );
}
