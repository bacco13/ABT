use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{Tyre, TyreEquilibriumSolver},
};

const INPUT: &str = include_str!("../examples/natural_tyre_setup.json");
type Fast = Passive<f64>;

fn rig<M: ModelType<Scalar = f64>>(setup: &ConfigurationParser) -> (Tyre, Bus<VehicleBus<M>>) {
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<M>(VehicleBus::<M>::default());
    tyre.parametrise(&mut bus, setup);
    (tyre, bus)
}

#[test]
fn inflation_has_stable_states_and_the_runtime_uses_the_hexic() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    let mut volume = 0.0;
    for psi in [20.0, 25.0, 30.0] {
        setup.set(
            "tyres.fl.inflation_pressure",
            psi * 6894.757293168,
        );
        let (tyre, bus) = rig::<Fast>(&setup);
        let section = tyre.natural_section().unwrap();
        let d = bus.data().tyres.at(Corner::FrontLeft);
        assert!(section.gas_volume > volume);
        if psi == 25.0 {
            let bead_width = 2.0 * section.inflated.last().unwrap()[1];
            let section_width = 2.0
                * section
                    .inflated
                    .iter()
                    .map(|node| node[1])
                    .fold(0.0_f64, f64::max);
            assert!((section.belt_width - 0.280).abs() < 0.002);
            assert!((bead_width - 0.300).abs() < 1e-12);
            assert!(section_width > bead_width && bead_width > section.belt_width);
        }
        volume = section.gas_volume;
        assert!(section.max_fit_error < 0.0008 && section.residual < 0.02);
        assert!(section.radial_foundation > 0.0);
        assert_eq!(d.r, section.radius);
        assert_eq!(d.r, d.r_loaded);
        assert!((d.m - 11.0 - section.tyre_mass).abs() < 1e-10);
        assert!((d.j - 0.36 - section.tyre_spin_inertia).abs() < 1e-10);
        assert_eq!(tyre.structural.belt_width, section.belt_width);
        assert!((tyre.structural.belt_thickness - 0.002).abs() < 1e-12);
        assert!((tyre.structural.belt_density - 1237.0).abs() < 1e-12);
        assert!((tyre.structural.belt_axial_rigidity() / section.belt_ea - 1.0).abs() < 1e-9);
        let bending_rigidity = tyre.structural.belt_bending_rigidity();
        let rigidity_factor = setup.get(
            "tyres.fl.construction.belt.bending_rigidity_factor",
            1.0,
        );
        assert!((bending_rigidity / section.belt_ei - rigidity_factor).abs() < 1e-12);
        let kw =
            0.5 * tyre.structural.k_lateral * (tyre.structural.k_lateral / (8.0 * bending_rigidity)).cbrt();
        assert!((kw / section.lateral_foundation - 1.0).abs() < 1e-9);
        assert_eq!(d.k_longitudinal, section.longitudinal_stiffness);
        for &[r, y] in &section.inflated[..=section.shoulder_index] {
            let predicted = section.inflated[0][0] - tyre.contact_patch.crown_drop::<Fast>(y);
            assert!((predicted - r).abs() < 0.0008);
        }
    }
}

fn steady_cornering_stiffness(
    tyre: &mut Tyre,
    bus: &mut Bus<VehicleBus<Fast>>,
    speed_kph: f64,
    load: f64,
) -> f64 {
    let speed = speed_kph / 3.6;
    let solver = TyreEquilibriumSolver::default();
    let mut forces = [0.0; 2];
    for (angle, force) in [-0.5_f64, 0.5].into_iter().zip(&mut forces) {
        let data = bus.data_mut();
        data.chassis.u = speed;
        let d = data.tyres.at_mut(Corner::FrontLeft);
        d.u = speed;
        d.v = speed.hypot(tyre.structural.standstill_speed) * angle.to_radians().tan();
        d.omega = speed / d.r;
        d.r_loaded = d.r - load / d.k_z;
        [d.dx, d.dy, d.dtheta] = [0.0; 3];
        tyre.kinematics(bus);
        tyre.vertical_force(bus);
        tyre.contact_patch(bus);
        tyre.compound(bus);
        solver.solve(tyre, bus).unwrap();
        *force = bus.data().tyres.at(Corner::FrontLeft).f_y;
    }
    forces[0] - forces[1]
}

#[test]
fn full_shell_meets_the_cornering_stiffness_floor_with_or_without_width_warp() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set(
        "tyres.fl.inflation_pressure",
        25.0 * 6_894.757_293_168,
    );
    for live in [0.0, 1.0] {
        let mut baseline_gains = [[0.0; 2]; 3];
        setup.set("tyres.fl.use_live_belt_shear", live);
        for warp in [0.0, 1.0] {
            setup.set("tyres.fl.use_belt_width_warp", warp);
            let (mut tyre, mut bus) = rig::<Fast>(&setup);
            for (index, speed_kph) in [50.0, 100.0, 200.0].into_iter().enumerate() {
                let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                d.contact_patch_length = 0.16;
                d.omega = speed_kph / (3.6 * d.r);
                tyre.stiffness(&mut bus);
                let d = bus.data().tyres.at(Corner::FrontLeft);
                let gains = [d.k_lateral_effective, d.k_torsional];
                if warp == 0.0 {
                    baseline_gains[index] = gains;
                } else {
                    assert_eq!(
                        gains, baseline_gains[index],
                        "width reconstruction changed the shell tangent"
                    );
                }
                let cfy = steady_cornering_stiffness(&mut tyre, &mut bus, speed_kph, 8000.0);
                assert!(
                    cfy >= 3_300.0,
                    "warp={warp}, live={live}, {speed_kph} km/h: {cfy} N/deg"
                );
                let peak = (1000..=12_000)
                    .step_by(250)
                    .map(|load| steady_cornering_stiffness(&mut tyre, &mut bus, speed_kph, f64::from(load)))
                    .fold(0.0, f64::max);
                println!("warp={warp}, live={live}, {speed_kph} km/h: Cfy={cfy:.3}, peak={peak:.3} N/deg");
            }
        }
    }
}

#[test]
fn refined_section_gives_consistent_crown_and_support() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    let (a, _) = rig::<Fast>(&setup);
    setup.set("tyres.fl.construction.segments", 16.0);
    let (b, _) = rig::<Fast>(&setup);
    let (a, b) = (
        a.natural_section().unwrap(),
        b.natural_section().unwrap(),
    );
    assert!((a.radius - b.radius).abs() < 0.001);
    assert!((a.belt_width - b.belt_width).abs() < 0.001);
    assert!((a.lateral_foundation / b.lateral_foundation - 1.0).abs() < 0.05);
}

#[test]
fn rotating_meridian_matches_static_limit_and_grows_with_spin() {
    let setup = ConfigurationParser::from_json(INPUT).unwrap();
    let (tyre, _) = rig::<Fast>(&setup);
    let reference = tyre.natural_section().unwrap();
    let meridian = tyre.contact_meridian(&setup).unwrap();
    let (stationary, zero) = tyre
        .rotating_contact_meridian(&setup, 0.0)
        .unwrap();
    assert_eq!(stationary.inflated, reference.inflated);
    assert_eq!(zero.tangent, meridian.tangent);

    let omega = (200.0 / 3.6) / reference.radius;
    let (rotating, forward) = tyre
        .rotating_contact_meridian(&setup, omega)
        .unwrap();
    let (reversing, reverse) = tyre
        .rotating_contact_meridian(&setup, -omega)
        .unwrap();
    assert!((rotating.radius - stationary.radius) > 1e-4);
    assert!(rotating.hoop_tension > stationary.hoop_tension);
    assert!(rotating.residual < 0.02);
    assert_eq!(rotating.inflated, reversing.inflated);
    assert_eq!(forward.tangent, reverse.tangent);
    assert!(tyre
        .rotating_contact_meridian(&setup, f64::NAN)
        .is_err());
}

#[test]
fn construction_example_has_a_wide_footprint_and_cambered_shoulder_clearance() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set("tyres.fl.use_membrane_casing_patch", 0.0);
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    bus.data_mut().tyres.at_mut(Corner::FrontLeft).f_z = 5000.0;
    tyre.contact_patch(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    let ratio = d.contact_patch_width / d.contact_patch_length;
    assert!((d.contact_patch_area * d.inflation_pressure - d.f_z).abs() < 1e-6);
    assert!((ratio - 1.5).abs() < 0.05, "width/length {ratio}");

    bus.data_mut()
        .tyres
        .at_mut(Corner::FrontLeft)
        .camber = 3.0_f64.to_radians();
    tyre.contact_patch(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    let outline = tyre
        .contact_patch
        .tensioned_ring_outline::<Fast>(d, 160);
    let edge = tyre.natural_section().unwrap().belt_width / 2.0;
    assert!(!outline.is_empty());
    assert!(outline
        .iter()
        .all(|(y, _, _)| y.abs() < edge - 0.001));
}

#[test]
fn pressure_taper_redistributes_load_without_changing_the_footprint() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set("tyres.fl.use_membrane_casing_patch", 0.0);
    setup.set("tyres.fl.use_load_closed_footprint", 0.0);
    setup.set("tyres.fl.use_projected_shell_pressure", 0.0);
    let (mut tapered, mut tapered_bus) = rig::<Fast>(&setup);
    setup.set("tyres.fl.membrane_pressure_taper", 0.0);
    let (mut constant, mut constant_bus) = rig::<Fast>(&setup);
    for camber in [0.0_f64, 3.0] {
        for (tyre, bus) in [
            (&mut tapered, &mut tapered_bus),
            (&mut constant, &mut constant_bus),
        ] {
            let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
            d.f_z = 8000.0;
            d.camber = camber.to_radians();
            tyre.contact_patch(bus);
        }
        let a = tapered_bus.data().tyres.at(Corner::FrontLeft);
        let b = constant_bus.data().tyres.at(Corner::FrontLeft);
        assert_eq!(a.contact_patch_width, b.contact_patch_width);
        assert_eq!(a.contact_patch_length, b.contact_patch_length);
        assert_eq!(a.contact_patch_area, b.contact_patch_area);

        let ribs = tapered.contact_patch.midspan_pressure::<Fast>(a);
        let old = constant.contact_patch.midspan_pressure::<Fast>(b);
        let force: f64 = ribs.iter().map(|(rib, _)| rib.normal_force).sum();
        assert!((force - a.f_z).abs() < 1e-8);
        assert!(ribs.iter().all(|(_, pressure)| *pressure > 0.0));
        assert!(ribs
            .iter()
            .any(|(_, pressure)| *pressure > old[0].1));
        assert!(ribs.last().unwrap().1 < old.last().unwrap().1);
        if camber == 0.0 {
            for ((rib, p), (other, q)) in ribs.iter().zip(ribs.iter().rev()) {
                assert!((rib.center + other.center).abs() < 1e-12 && (p - q).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn runtime_projection_matches_python_rib_loads_and_clears_at_lift_off() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set("tyres.fl.use_membrane_casing_patch", 0.0);
    setup.set("tyres.fl.use_load_closed_footprint", 0.0);
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    // From the 120-mode Python contact reference on the same meridian.
    for (force, camber, reference) in [
        (
            4000.0,
            0.0_f64,
            [229.5, 514.9, 593.8, 661.8, 661.8, 593.8, 514.9, 229.5],
        ),
        (
            4000.0,
            3.0_f64,
            [73.9, 972.6, 733.3, 720.9, 614.7, 489.7, 351.7, 43.1],
        ),
        (
            8000.0,
            0.0_f64,
            [38.1, 1426.8, 1227.6, 1307.6, 1307.6, 1227.6, 1426.8, 38.1],
        ),
        (
            8000.0,
            3.0_f64,
            [685.4, 1994.4, 1535.8, 1335.1, 1109.4, 859.0, 480.9, 0.0],
        ),
    ] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.f_z = force;
        d.camber = camber.to_radians();
        tyre.contact_patch(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        let pressures = tyre.contact_patch.midspan_pressure::<Fast>(d);
        assert_eq!(pressures.len(), 8);
        let loads: Vec<_> = pressures
            .iter()
            .map(|(rib, _)| rib.normal_force)
            .collect();
        assert!((loads.iter().sum::<f64>() - force).abs() < 1e-7);
        assert!(loads.iter().all(|&f| f >= 0.0));
        let error: f64 = loads
            .iter()
            .zip(reference)
            .map(|(a, b)| (a - b).abs())
            .sum();
        assert!(
            error / force < 0.04,
            "rib-load error {error} at {force} N and {camber}°"
        );
        if reference[7] == 0.0 {
            assert_eq!(loads[7], 0.0);
        }
    }
    bus.data_mut().tyres.at_mut(Corner::FrontLeft).f_z = 0.0;
    tyre.contact_patch(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    assert!(tyre
        .contact_patch
        .midspan_pressure::<Fast>(d)
        .is_empty());
    assert!(d.projected_rib_loads.iter().all(|&f| f == 0.0));
}

#[test]
fn load_closed_footprint_matches_static_trial_and_responds_to_belt_speed() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    setup.set("tyres.fl.use_load_closed_footprint", 1.0);
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    for (force, camber, width, length, area) in [
        (4000.0, 0.0_f64, 0.2244, 0.1468, 0.02694),
        (8000.0, 0.0, 0.2789, 0.2139, 0.05053),
        (8000.0, 3.0, 0.2624, 0.2245, 0.05005),
    ] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.f_z = force;
        d.camber = camber.to_radians();
        tyre.contact_patch(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        assert!((d.contact_patch_width - width).abs() < 4e-4);
        assert!((d.contact_patch_length - length).abs() < 4e-4);
        assert!((d.contact_patch_area - area).abs() < 5e-5);
        assert!((d.projected_rib_loads.iter().sum::<f64>() - force).abs() < 1e-7);
        assert!(d.projected_rib_loads.iter().all(|&f| f >= 0.0));
    }
    let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
    let static_area = d.contact_patch_area;
    d.omega = 200.0 / 3.6 / d.r;
    tyre.contact_patch(&mut bus);
    assert!(
        bus.data()
            .tyres
            .at(Corner::FrontLeft)
            .contact_patch_area
            < static_area
    );
}

#[test]
fn casing_membrane_keeps_the_pressure_bound_and_geometric_footprint() {
    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    for psi in [20.0, 25.0, 30.0] {
        let pressure = psi * 6894.757293168;
        setup.set("tyres.fl.inflation_pressure", pressure);
        let (mut tyre, mut bus) = rig::<Fast>(&setup);
        let section = tyre.natural_section().unwrap();
        let radius = section.radius;
        let shoulder = 0.5 * section.belt_width;
        assert!(section.radial_casing_material > 0.0);
        assert!(section.radial_casing_material < section.radial_foundation);
        for speed in [0.0, 100.0, 200.0, 350.0] {
            for camber in [0.0_f64, 3.0] {
                for force in [1_000.0, 4_000.0, 5_000.0, 8_000.0, 10_000.0] {
                    let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                    d.f_z = force;
                    d.camber = camber.to_radians();
                    d.omega = speed / (3.6 * radius);
                    tyre.contact_patch(&mut bus);
                    let d = bus.data().tyres.at(Corner::FrontLeft);
                    assert!(d.contact_patch_area > 0.0);
                    assert!(d.contact_patch_area * pressure <= force);
                    assert!(d.projected_rib_loads.iter().all(|&f| f >= 0.0));
                    assert!((d.projected_rib_loads.iter().sum::<f64>() - force).abs() < 1e-7);
                    if psi == 25.0 && speed == 0.0 && force == 5_000.0 {
                        if camber == 0.0 {
                            assert!((d.contact_patch_width / d.contact_patch_length - 1.5).abs() < 0.05);
                        } else {
                            let outline = tyre
                                .contact_patch
                                .tensioned_ring_outline::<Fast>(d, 160);
                            assert!(outline
                                .iter()
                                .all(|(y, _, _)| y.abs() < shoulder - 0.001));
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn camber_spin_work_allows_steady_carcass_balance() {
    let setup = ConfigurationParser::from_json(INPUT).unwrap();
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    let speed = 100.0 / 3.6;
    for camber in [-5.0_f64, 5.0] {
        let d = &mut bus.data_mut().tyres.fl;
        d.u = speed;
        // Stay on the camber-thrust side of the zero-Fy crossing after
        // calibration. At 0.5 degrees the restoring slip force dominates.
        d.v = camber.signum() * speed * 0.2_f64.to_radians().tan();
        d.omega = speed / d.r;
        d.camber = camber.to_radians();
        d.r_loaded = d.r - 5000.0 / d.k_z;
        [d.dx, d.dy, d.dtheta] = [0.0; 3];
        tyre.kinematics(&mut bus);
        tyre.vertical_force(&mut bus);
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        let report = TyreEquilibriumSolver::default()
            .solve(&mut tyre, &mut bus)
            .expect("cambered carcass equilibrium");
        let d = &bus.data().tyres.fl;
        assert!(d.f_y * d.v > 0.0);
        assert!(d.omega * d.m_camber_spin > d.f_y * d.v);
        assert!(report
            .carcass_residual
            .iter()
            .all(|r| r.abs() <= 1e-9));
        let torque = -d.f_x * d.r_loaded - d.m_rolling - d.m_camber_spin;
        assert!((d.j * d.omega_dot - torque).abs() < 1e-9);
    }
}

#[test]
fn natural_geometry_runtime_derivatives_and_cache() {
    type Ad = Tangent<f64, 6>;
    fn outputs<M: ModelType<Scalar = f64>>(
        tyre: &mut Tyre,
        bus: &mut Bus<VehicleBus<M>>,
        x: [M::Value; 6],
    ) -> [M::Value; 10] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.u = M::c(30.0);
        d.v = M::c(0.25);
        d.omega = x[4] / d.r;
        d.r_loaded = d.r - x[0];
        d.camber = x[1];
        d.inflation_pressure = x[2];
        d.dx = x[3];
        d.dy = M::c(-0.002);
        d.dtheta = x[5];
        tyre.kinematics(bus);
        tyre.vertical_force(bus);
        tyre.contact_patch(bus);
        tyre.compound(bus);
        tyre.forces(bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        [
            d.contact_patch_area,
            d.contact_patch_length,
            d.contact_patch_width,
            d.f_y_brush,
            d.m_z_yaw_brush,
            d.f_x_brush,
            d.contact_patch_shear_roll,
            d.contact_patch_shell_roll,
            d.m_x,
            d.m_camber_spin,
        ]
    }
    let x = [0.015, 0.04, 170_000.0, 0.0001, 30.0, 0.001];
    for (mode, use_ring, load_closed, membrane_casing, extensions) in [
        ("membrane_casing", false, false, true, 0),
        ("load_closed", false, true, false, 0),
        ("membrane", false, false, false, 0),
        ("free_arc", true, false, false, 0),
        ("live_tangent", false, false, true, 1),
        ("width_warp", false, false, true, 2),
        ("width_warp_live", false, false, true, 3),
    ] {
        let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
        setup.set(
            "tyres.fl.use_tensioned_ring_patch",
            u8::from(use_ring).into(),
        );
        setup.set(
            "tyres.fl.use_load_closed_footprint",
            u8::from(load_closed).into(),
        );
        setup.set(
            "tyres.fl.use_membrane_casing_patch",
            u8::from(membrane_casing).into(),
        );
        setup.set(
            "tyres.fl.use_live_belt_shear",
            u8::from(extensions & 1 != 0).into(),
        );
        setup.set(
            "tyres.fl.use_belt_width_warp",
            u8::from(extensions & 2 != 0).into(),
        );
        let (mut active, mut active_bus) = rig::<Ad>(&setup);
        let (mut tyre, mut bus) = rig::<Fast>(&setup);
        let cached = tyre.natural_section().unwrap().inflated.clone();
        let mut seeded = x.map(Ad::c);
        for (i, v) in seeded.iter_mut().enumerate() {
            Ad::seed(v, i);
        }
        let result = outputs(&mut active, &mut active_bus, seeded);
        for i in 0..x.len() {
            // The tiny longitudinal state weakly changes the contact area
            // through combined-slip shear. Resolve that change above roundoff.
            let step = (x[i] * 2e-6).max(2e-8);
            let (mut lo, mut hi) = (x, x);
            lo[i] -= step;
            hi[i] += step;
            let a = outputs(&mut tyre, &mut bus, lo);
            let b = outputs(&mut tyre, &mut bus, hi);
            for j in 0..result.len() {
                let fd = (b[j] - a[j]) / (2.0 * step);
                let ad = Ad::derivative(result[j], i);
                let input = [
                    "deflection_m",
                    "camber_rad",
                    "inflation_pa",
                    "dx_m",
                    "belt_speed_mps",
                    "dtheta_rad",
                ][i];
                let output = [
                    "area_m2",
                    "length_m",
                    "width_m",
                    "fy_N",
                    "mz_Nm",
                    "fx_N",
                    "shear_roll_rad",
                    "shell_roll_rad",
                    "mx_Nm",
                    "spin_torque_Nm",
                ][j];
                println!("jacobian,{mode},{input},{output},{ad:.12e},{fd:.12e}");
                assert!(
                    (fd - ad).abs() < 2e-4 * fd.abs().max(1e-5),
                    "{mode}, output {j}, input {i}: {ad} vs {fd}"
                );
            }
        }
        assert_eq!(tyre.natural_section().unwrap().inflated, cached);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        if mode == "membrane" {
            assert!((d.contact_patch_area * d.inflation_pressure - d.f_z).abs() < 1e-3);
        }
        let outline = tyre
            .contact_patch
            .tensioned_ring_outline::<Fast>(d, 500);
        let mut force = 0.0;
        let mut moment = 0.0;
        for panel in outline.windows(2) {
            let [(y1, _, q1), (y2, _, q2)] = [panel[0], panel[1]];
            force += (q1 + q2) * (y2 - y1) / 2.0;
            moment += (y1 * q1 + y2 * q2) * (y2 - y1) / 2.0;
        }
        assert!((force / d.f_z - 1.0).abs() < 0.002);
        assert!(moment / force < -0.005);
    }
}

#[test]
fn prepared_contact_matches_the_public_stages() {
    use fabrica::SubModel;

    type Ad = Tangent<f64, 2>;
    const CORNER: Corner = Corner::FrontLeft;
    fn initialise(bus: &mut Bus<VehicleBus<Ad>>, speed: f64) {
        let data = bus.data_mut();
        data.chassis.m_tot = Ad::c(800.0);
        data.world.ambient_temperature = Ad::c(298.15);
        data.world.ground_temperature = Ad::c(308.15);
        let d = data.tyres.at_mut(CORNER);
        d.u = Ad::c(speed);
        d.omega = Ad::c(speed) / d.r;
        d.v = Ad::c(0.3);
        d.r_loaded = d.r - Ad::c(0.02);
        d.camber = Ad::c(3.0_f64.to_radians());
        d.dy = Ad::c(-0.002);
        d.dtheta = Ad::c(0.001);
        Ad::seed(&mut d.inflation_pressure, 0);
        Ad::seed(&mut d.r_loaded, 1);
    }

    for rows in [8.0, 20.0] {
        let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
        setup.set("tyres.fl.nrows", rows);
        let (mut combined, mut combined_bus) = rig::<Ad>(&setup);
        let (mut staged, mut staged_bus) = rig::<Ad>(&setup);
        for speed in [30.0, 0.0] {
            initialise(&mut combined_bus, speed);
            initialise(&mut staged_bus, speed);
            combined.evaluate(&mut combined_bus);
            staged.kinematics(&mut staged_bus);
            staged.vertical_force(&mut staged_bus);
            staged.contact_patch(&mut staged_bus);
            staged.compound(&mut staged_bus);
            staged.forces_and_dynamics(&mut staged_bus);
            staged.vertical_dynamics(&mut staged_bus);
            let a = combined_bus.data().tyres.at(CORNER);
            let b = staged_bus.data().tyres.at(CORNER);
            assert!(Ad::value(a.friction_capacity) > 0.0);
            let outputs = |d: &pneumos::bus::TyreData<Ad>| {
                [
                    d.contact_patch_area,
                    d.friction_capacity,
                    d.f_x_brush,
                    d.f_y_brush,
                    d.m_z_yaw_brush,
                    d.m_x,
                    d.contact_patch_shear_roll,
                    d.contact_patch_shell_roll,
                    d.dy_dot,
                    d.thermal.t_dot[0],
                ]
            };
            for (got, expected) in outputs(a).into_iter().zip(outputs(b)) {
                assert_eq!(
                    Ad::value(got),
                    Ad::value(expected),
                    "rows={rows}, speed={speed}"
                );
                for i in 0..2 {
                    assert_eq!(
                        Ad::derivative(got, i),
                        Ad::derivative(expected, i)
                    );
                }
            }
        }
    }
}

#[test]
fn shear_roll_uses_current_carcass_force_and_is_bounded_in_combined_slip() {
    let setup = ConfigurationParser::from_json(INPUT).unwrap();
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    let mut evaluate = |dx, dy| {
        let data = bus.data_mut();
        data.chassis.u = 30.0;
        let d = data.tyres.at_mut(Corner::FrontLeft);
        d.u = 30.0;
        d.omega = 30.0 / d.r;
        d.v = 1.5;
        d.r_loaded = d.r - 5000.0 / d.k_z;
        d.camber = 0.04;
        d.dx = dx;
        d.dy = dy;
        tyre.kinematics(&mut bus);
        tyre.vertical_force(&mut bus);
        tyre.compound(&mut bus);
        tyre.forces_and_dynamics(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        (d.contact_patch_shear_roll, d.f_y, d.f_y_brush)
    };
    let (at_zero, fy, target) = evaluate(0.0, 0.0);
    assert_eq!(fy, 0.0);
    assert_eq!(at_zero, 0.0);
    assert!(target.abs() > 100.0);

    let (a, fy_a, _) = evaluate(0.0, 0.001);
    let (b, fy_b, _) = evaluate(0.0, 0.002);
    assert!(a > 0.0 && fy_a > 0.0);
    assert!((b - 2.0 * a).abs() < 1e-12);
    assert!((fy_b - 2.0 * fy_a).abs() < 1e-9);

    let saturated = evaluate(0.0, 0.5).0;
    let saturated_again = evaluate(0.0, 1.0).0;
    assert!((saturated - saturated_again).abs() < 1e-12);
    assert!(evaluate(0.2, 0.5).0 < saturated);
}

#[test]
fn shear_roll_recentres_a_cambered_patch_and_generates_hub_mx() {
    use pneumos::tyre::TyreEquilibriumSolver;

    const CORNER: Corner = Corner::FrontLeft;
    fn corner_case(tyre: &mut Tyre, bus: &mut Bus<VehicleBus<Fast>>, camber: f64, slip: f64) -> [f64; 3] {
        let speed: f64 = 100.0 / 3.6;
        let d = bus.data_mut().tyres.at_mut(CORNER);
        d.u = speed;
        d.v = (speed * speed + tyre.structural.standstill_speed.powi(2)).sqrt() * slip.to_radians().tan();
        d.omega = speed / d.r;
        d.r_loaded = d.r - 5000.0 / d.k_z;
        d.camber = camber.to_radians();
        [d.dx, d.dy, d.dtheta] = [0.0; 3];
        tyre.kinematics(bus);
        tyre.vertical_force(bus);
        tyre.contact_patch(bus);
        tyre.compound(bus);
        TyreEquilibriumSolver::default()
            .solve(tyre, bus)
            .unwrap();
        let d = bus.data().tyres.at(CORNER);
        let ribs = tyre.contact_patch.midspan_pressure::<Fast>(d);
        let force: f64 = ribs.iter().map(|(r, _)| r.normal_force).sum();
        let centre: f64 = ribs
            .iter()
            .map(|(r, _)| r.center * r.normal_force)
            .sum::<f64>()
            / force;
        assert!((force - 5000.0).abs() < 1e-7 && d.f_z / d.contact_patch_area >= d.inflation_pressure);
        let moment = d.f_y * d.r_loaded + d.f_z * d.contact_patch_pressure_centre;
        assert!((d.m_x - moment).abs() < 1e-9);
        [d.contact_patch_shear_roll, centre, d.m_x]
    }

    let mut setup = ConfigurationParser::from_json(INPUT).unwrap();
    let (mut tyre, mut bus) = rig::<Fast>(&setup);
    setup.set("tyres.fl.use_shell_contact_roll", 0.0);
    let (mut reference, mut reference_bus) = rig::<Fast>(&setup);
    let base = corner_case(&mut reference, &mut reference_bus, 2.0, 3.0);
    let symmetric = corner_case(&mut tyre, &mut bus, 0.0, 0.0);
    assert!(symmetric.iter().all(|v| v.abs() < 1e-9));
    let roll = corner_case(&mut tyre, &mut bus, 2.0, 3.0);
    assert!(roll[0] < 0.0 && roll[2] < 0.0);
    assert!(
        roll[1].abs() < base[1].abs() * 0.5,
        "{roll:?}, {base:?}"
    );
    let mirrored = corner_case(&mut tyre, &mut bus, -2.0, -3.0);
    assert!(roll
        .iter()
        .zip(mirrored)
        .all(|(a, b)| (a + b).abs() < 1e-7));

    // With a fixed rim and no shear, the offset normal load still rolls
    // the shell through the clamped-bead meridian.
    let d = bus.data_mut().tyres.at_mut(CORNER);
    [d.u, d.v, d.omega, d.dx, d.dy, d.dtheta] = [0.0; 6];
    d.camber = 2.0_f64.to_radians();
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    tyre.forces_and_dynamics(&mut bus);
    let d = bus.data().tyres.at(CORNER);
    assert_eq!(d.f_y, 0.0);
    assert_eq!(d.contact_patch_shear_roll, 0.0);
    assert!(d.contact_patch_shell_roll < 0.0);
    assert!((d.m_x - d.f_z * d.contact_patch_pressure_centre).abs() < 1e-9);
}
