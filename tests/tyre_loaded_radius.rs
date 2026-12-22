use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{NaturalShape, ShellRadius, SpringRadius, Tyre},
};

type Fast = Passive<f64>;
type Ad = Tangent<f64, 4>;
const PSI: f64 = 6894.757293168;
const INPUT: &str = include_str!("../setup_01.json");

#[test]
fn fitted_shell_tracks_contact_and_differentiates_in_height_pressure_and_spin() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    let mut direct = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
    let mut direct_bus = Bus::new::<Fast>(VehicleBus::default());
    setup.set_string("tyres.fl.loaded_radius_model", "shell_direct");
    direct.parametrise(&mut direct_bus, &setup);

    let mut fitted = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
    let mut fit_bus = Bus::new::<Ad>(VehicleBus::default());
    setup.set_string("tyres.fl.loaded_radius_model", "shell_linear");
    fitted.parametrise(&mut fit_bus, &setup);
    let evaluate = |tyre: &mut Tyre<NaturalShape>, bus: &mut Bus<VehicleBus<Ad>>, x: [f64; 3]| {
        let d = &mut bus.data_mut().tyres.fl;
        d.r_loaded = Ad::c(x[0]);
        d.inflation_pressure = Ad::c(x[1]);
        d.omega = Ad::c(x[2]);
        Ad::seed(&mut d.r_loaded, 0);
        Ad::seed(&mut d.inflation_pressure, 1);
        Ad::seed(&mut d.omega, 2);
        tyre.vertical_force(bus);
        bus.data().tyres.fl.f_z
    };

    for pressure in [20.0 * PSI, 25.0 * PSI, 30.0 * PSI] {
        for omega in [0.0, 85.0, 170.0] {
            for height in [0.328, 0.332, 0.337, 0.342] {
                let d = &mut direct_bus.data_mut().tyres.fl;
                d.r_loaded = height;
                d.inflation_pressure = pressure;
                d.omega = omega;
                direct.vertical_force(&mut direct_bus);
                let f_direct = direct_bus.data().tyres.fl.f_z;
                let f_fit = evaluate(
                    &mut fitted,
                    &mut fit_bus,
                    [height, pressure, omega],
                );
                assert!(
                    (Ad::value(f_fit) - f_direct).abs() < 100.0,
                    "fit vs contact at {height} m, {pressure} Pa and {omega} rad/s"
                );
                assert!(Ad::derivative(f_fit, 0) < 0.0);
                if omega == 0.0 && pressure == 25.0 * PSI && height == 0.332 {
                    // Independent Python 96-mode, 81-station normal shell at 25 psi.
                    assert!((5900.0..6600.0).contains(&f_direct));
                }
            }
        }
    }

    let x = [0.332, 24.0 * PSI, 115.0];
    let f = evaluate(&mut fitted, &mut fit_bus, x);
    for (i, step) in [1.0e-6, 10.0, 0.2].into_iter().enumerate() {
        let mut plus = x;
        let mut minus = x;
        plus[i] += step;
        minus[i] -= step;
        let fd = (Ad::value(evaluate(&mut fitted, &mut fit_bus, plus))
            - Ad::value(evaluate(&mut fitted, &mut fit_bus, minus)))
            / (2.0 * step);
        assert!((Ad::derivative(f, i) - fd).abs() < 1.0e-5 * fd.abs().max(1.0));
    }
    assert_eq!(
        Ad::value(evaluate(
            &mut fitted,
            &mut fit_bus,
            [0.5, x[1], x[2]]
        )),
        0.0
    );
}

#[test]
fn corrected_shell_fit_tracks_the_finite_reference_and_keeps_autodiff() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set_string("tyres.fl.loaded_radius_model", "shell");
    let mut fitted = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
    let mut bus = Bus::new::<Ad>(VehicleBus::default());
    fitted.parametrise(&mut bus, &setup);
    let unloaded_radius = fitted.natural_section().unwrap().radius;
    let mut evaluate = |x: [f64; 4], fy: f64| {
        let d = &mut bus.data_mut().tyres.fl;
        d.r_loaded = Ad::c(x[0]);
        d.inflation_pressure = Ad::c(x[1]);
        d.omega = Ad::c(x[2]);
        d.camber = Ad::c(x[3]);
        d.f_y = Ad::c(fy);
        Ad::seed(&mut d.r_loaded, 0);
        Ad::seed(&mut d.inflation_pressure, 1);
        Ad::seed(&mut d.omega, 2);
        Ad::seed(&mut d.camber, 3);
        fitted.vertical_force(&mut bus);
        bus.data().tyres.fl.f_z
    };
    let p = 25.0 * PSI;
    for (height, fz) in [(0.33436, 4000.0), (0.32760, 6000.0), (0.32171, 8000.0)] {
        let result = Ad::value(evaluate([height, p, 0.0, 0.0], 0.0));
        assert!(
            (result - fz).abs() < 160.0,
            "at {height} m: {result} N"
        );
    }
    let ia = 3.0_f64.to_radians();
    let upright = [0.328, 23.0 * PSI, 125.0, 0.0];
    let input = [upright[0] * ia.cos(), upright[1], upright[2], ia];
    let f = evaluate(input, 0.0);
    assert!((Ad::value(f) - Ad::value(evaluate(upright, 0.0))).abs() < 1e-8);
    assert_eq!(Ad::value(f), Ad::value(evaluate(input, 4000.0)));
    let mut opposite = input;
    opposite[3] = -ia;
    assert_eq!(Ad::value(f), Ad::value(evaluate(opposite, 0.0)));
    let between_contact_heights = 0.5 * unloaded_radius * (1.0 + ia.cos());
    assert_eq!(
        Ad::value(evaluate(
            [between_contact_heights, p, 0.0, ia],
            0.0
        )),
        0.0
    );
    assert!(
        Ad::value(evaluate(
            [between_contact_heights, p, 0.0, 0.0],
            0.0
        )) > 0.0
    );
    assert!(Ad::derivative(f, 0) < -245_000.0 && Ad::derivative(f, 0) > -360_000.0);
    assert!(Ad::derivative(f, 1) > 0.0 && Ad::derivative(f, 2) > 0.0);
    assert!(Ad::derivative(f, 3) < 0.0);
    for (i, step) in [1.0e-6, 10.0, 0.2, 1.0e-5]
        .into_iter()
        .enumerate()
    {
        let mut plus = input;
        let mut minus = input;
        plus[i] += step;
        minus[i] -= step;
        let fd = (Ad::value(evaluate(plus, 0.0)) - Ad::value(evaluate(minus, 0.0))) / (2.0 * step);
        let ad = Ad::derivative(f, i);
        assert!(
            (ad - fd).abs() < 1.0e-5 * fd.abs().max(1.0),
            "input {i}: AD {ad}, FD {fd}"
        );
    }
}

#[test]
fn global_vertical_modifier_scales_spring_and_shell_elastic_force() {
    let evaluate = |factor, mode| {
        let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
        setup.set_string("tyres.fl.loaded_radius_model", mode);
        setup.set("tyres.modifiers.k_vert", factor);
        let mut tyre = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
        let mut bus = Bus::new::<Ad>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        let d = &mut bus.data_mut().tyres.fl;
        d.r_loaded = Ad::c(0.333);
        Ad::seed(&mut d.r_loaded, 0);
        d.inflation_pressure = Ad::c(25.0 * PSI);
        d.w = Ad::c(-0.2);
        let damping = Ad::value(d.c_z) * 0.2;
        let spring_rate = Ad::value(d.k_z);
        tyre.vertical_force(&mut bus);
        let f_z = bus.data().tyres.fl.f_z;
        [Ad::value(f_z) - damping, Ad::derivative(f_z, 0), spring_rate]
    };
    for mode in ["spring", "shell_linear"] {
        let base = evaluate(1.0, mode);
        let scaled = evaluate(1.25, mode);
        assert!(base[0] > 2000.0 && base[1] < -100_000.0);
        for (unscaled, modified) in base.into_iter().zip(scaled) {
            assert!((modified / unscaled - 1.25).abs() < 1e-12);
        }
    }
}
