use fabrica::{BaseModel, Bus, ConfigurationParser, ModelType, Passive, SubModel, Tangent};
use pneumos::{
    bus::{Corner, TyreData, VehicleBus},
    tyre::{
        ContactModel, CrownLumped, Legacy, NakajimaRing, NaturalShape, Tyre, TyreEquilibriumSolver,
        TyreVariant,
    },
};

type Fast = Passive<f64>;
type Diff = Tangent<f64, 8>;

fn natural_setup() -> ConfigurationParser {
    ConfigurationParser::from_json(include_str!(
        "../examples/persson_coupled_setup.json"
    ))
    .unwrap()
}

fn crown_setup() -> ConfigurationParser {
    let mut setup = natural_setup();
    for corner in Corner::EACH {
        let set = |config: &mut ConfigurationParser, key: &str, value| {
            config.set(&format!("tyres.{}.{key}", corner.name()), value);
        };
        let width = if corner.is_front() { 0.280 } else { 0.375 };
        set(&mut setup, "belt_width", width);
        set(&mut setup, "r", 0.353);
        set(&mut setup, "nnodes_x", 30.0);
        set(&mut setup, "k_lateral", 300_000.0);
        set(&mut setup, "k_longitudinal", 150_000.0);
        set(&mut setup, "k_torsional", 6000.0);
        set(&mut setup, "crown_normal_foundation", 7.0e6);
        set(&mut setup, "crown_lateral_foundation", 4.0e6);
        set(&mut setup, "belt_curvature_per_force", 4.0e-5);
    }
    setup
}

fn nakajima_setup() -> ConfigurationParser {
    let mut setup = crown_setup();
    setup.set_string("tyres.model", "nakajima_ring");
    for corner in Corner::EACH {
        let key = format!("tyres.{}", corner.name());
        setup.set_string(&format!("{key}.loaded_radius_model"), "spring");
        setup.set(
            &format!("{key}.crown_lateral_foundation"),
            90_000.0,
        );
        setup.set(
            &format!("{key}.construction.belt.bending_rigidity_factor"),
            1.0,
        );
        // This geometry cannot build a shell, even if construction is enabled.
        setup.set(&format!("{key}.construction.enabled"), 1.0);
        setup.set(
            &format!("{key}.construction.sidewall_length"),
            -1.0,
        );
    }
    setup
}

#[track_caller]
fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance * expected.abs().max(1.0),
        "{actual} != {expected} (tolerance {tolerance})"
    );
}

fn tyre_bus<M: ModelType, V: TyreVariant>(setup: &ConfigurationParser) -> (Tyre<V>, Bus<VehicleBus<M>>) {
    let mut bus = Bus::new::<M>(VehicleBus::default());
    let mut tyre = Tyre::<V>::at_corner(Corner::FrontLeft);
    tyre.parametrise(&mut bus, setup);
    (tyre, bus)
}

#[test]
#[should_panic(expected = "only supports the spring loaded-radius model")]
fn a_prescribed_crown_rejects_the_construction_shell_radius() {
    let mut setup = crown_setup();
    setup.set_string("tyres.fl.loaded_radius_model", "shell");
    tyre_bus::<Fast, NakajimaRing>(&setup);
}

fn operating_point<M: ModelType>(
    bus: &mut Bus<VehicleBus<M>>,
    load: f64,
    speed: f64,
    [camber, lateral_displacement, yaw]: [M::Value; 3],
) {
    let data = bus.data_mut();
    data.chassis.u = M::c(speed);
    data.chassis.m_tot = M::c(800.0);
    data.world.ambient_temperature = M::c(298.15);
    data.world.ground_temperature = M::c(313.15);
    let tyre = &mut data.tyres.fl;
    tyre.u = M::c(speed);
    tyre.v = M::c(1.3 * speed.signum());
    tyre.omega = M::c(speed * 1.015) / tyre.r;
    tyre.r_loaded = tyre.r - M::c(load) / tyre.k_z;
    tyre.camber = camber;
    tyre.dx = M::c(0.001);
    tyre.dy = lateral_displacement;
    tyre.dtheta = yaw;
}

fn snapshot<M: ModelType>(d: &TyreData<M>) -> [M::Value; 17] {
    [
        d.f_z,
        d.f_x,
        d.f_y,
        d.m_z,
        d.contact_patch_area,
        d.contact_patch_pressure_centre,
        d.f_x_brush,
        d.f_y_brush,
        d.m_z_yaw_brush,
        d.k_torsional,
        d.dx_dot,
        d.dy_dot,
        d.dtheta_dot,
        d.omega_dot,
        d.thermal.t_dot[1],
        d.inflation_pressure_dot,
        d.thermal.contact_peak_temperature_rise,
    ]
}

#[test]
fn typed_natural_shape_matches_legacy_at_forward_reverse_stopped_and_lift_off() {
    let legacy_setup = natural_setup();
    let mut typed_setup = legacy_setup.clone();
    typed_setup.set("tyres.fl.construction.enabled", 0.0);
    let (mut legacy, mut old) = tyre_bus::<Fast, Legacy>(&legacy_setup);
    let (mut typed, mut new) = tyre_bus::<Fast, NaturalShape>(&typed_setup);
    assert!(typed.natural_section().is_some());
    for (load, speed) in [
        (2000.0, 25.0),
        (8000.0, 40.0),
        (5000.0, -25.0),
        (4000.0, 0.0),
        (-100.0, 25.0),
    ] {
        for bus in [&mut old, &mut new] {
            operating_point::<Fast>(bus, load, speed, [0.03, -0.012, 0.004]);
        }
        legacy.evaluate(&mut old);
        typed.evaluate(&mut new);
        let old_data = &old.data().tyres.fl;
        let new_data = &new.data().tyres.fl;
        for (a, b) in snapshot(new_data)
            .into_iter()
            .zip(snapshot(old_data))
        {
            close(a, b, 1e-12);
        }
        let old_ribs = legacy
            .contact_patch
            .midspan_pressure::<Fast>(old_data);
        let new_ribs = typed
            .contact_patch
            .midspan_pressure::<Fast>(new_data);
        assert_eq!(new_ribs.len(), old_ribs.len());
        for ((a, p), (b, q)) in new_ribs.into_iter().zip(old_ribs) {
            close(a.length, b.length, 1e-12);
            close(a.normal_force, b.normal_force, 1e-12);
            close(p, q, 1e-12);
        }
    }
}

fn check_crown_equilibrium<V: TyreVariant>() {
    let (mut tyre, mut bus) = tyre_bus::<Fast, V>(&crown_setup());
    assert!(tyre.natural_section().is_none());
    operating_point::<Fast>(&mut bus, 4500.0, 28.0, [0.03, -0.01, 0.005]);
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    let solved = TyreEquilibriumSolver::default()
        .solve(&mut tyre, &mut bus)
        .unwrap();
    assert!(solved
        .carcass_derivatives
        .iter()
        .all(|rate| rate.abs() < 1e-5));
    let d = &bus.data().tyres.fl;
    let ribs = tyre.contact_patch.midspan_pressure::<Fast>(d);
    let force = ribs.iter().map(|(rib, _)| rib.normal_force).sum();
    assert!(!ribs.is_empty() && ribs.iter().all(|(_, p)| *p >= 0.0));
    close(force, d.f_z, 1e-10);
}

#[test]
fn typed_natural_shape_preserves_the_other_construction_contact_laws() {
    for (ring, closed, casing, projected) in [
        (0.0, 0.0, 0.0, 0.0), // pure membrane
        (1.0, 0.0, 0.0, 0.0), // free tensioned ring
        (0.0, 1.0, 0.0, 1.0), // load-closed ring with projection
        (0.0, 0.0, 1.0, 0.0), // membrane with casing only
    ] {
        let mut setup = natural_setup();
        for (key, value) in [
            ("use_tensioned_ring_patch", ring),
            ("use_load_closed_footprint", closed),
            ("use_membrane_casing_patch", casing),
            ("use_projected_shell_pressure", projected),
        ] {
            setup.set(&format!("tyres.fl.{key}"), value);
        }
        let (mut legacy, mut old) = tyre_bus::<Fast, Legacy>(&setup);
        let (mut typed, mut new) = tyre_bus::<Fast, NaturalShape>(&setup);
        for bus in [&mut old, &mut new] {
            operating_point::<Fast>(bus, 4700.0, 28.0, [0.04, -0.010, 0.004]);
        }
        legacy.evaluate(&mut old);
        typed.evaluate(&mut new);
        assert_eq!(
            snapshot(&old.data().tyres.fl),
            snapshot(&new.data().tyres.fl)
        );
    }
}

#[test]
fn crown_variants_conserve_load_and_solve_the_same_three_state_equilibrium() {
    check_crown_equilibrium::<NakajimaRing>();
    check_crown_equilibrium::<CrownLumped>();
}

#[test]
fn global_modifiers_reach_each_brush_structure_and_stationary_contact() {
    use pneumos::pneumos::TiberModel;

    fn check<V: TyreVariant>(mut setup: ConfigurationParser) {
        setup.set("tyres.fl.friction_contact_pressure_slope", -5e-7);
        let mut modified = setup.clone();
        for (name, factor) in [("grip", 0.9), ("k_lat", 1.25), ("k_tors", 1.5), ("k_bend", 2.0)] {
            modified.set(&format!("tyres.modifiers.{name}"), factor);
        }
        let (mut tyre, mut bus) = tyre_bus::<Fast, V>(&setup);
        let mut sample = |setup: &ConfigurationParser| {
            tyre.parametrise(&mut bus, setup);
            operating_point::<Fast>(&mut bus, 5500.0, 28.0, [0.0, -0.008, 0.0]);
            bus.data_mut().tyres.fl.dx = 0.0;
            tyre.vertical_force(&mut bus);
            tyre.contact_patch(&mut bus);
            let d = &mut bus.data_mut().tyres.fl;
            let response = tyre.structural.prepare::<Fast>(d);
            tyre.structural
                .profile::<Fast>(d, Corner::FrontLeft, response);
            let structure = [
                d.k_lateral_effective,
                d.k_torsional,
                d.f_y,
                d.belt_bending_deflection_lateral,
            ];
            operating_point::<Fast>(&mut bus, 5500.0, 0.0, [0.0, 0.0, 0.0]);
            bus.data_mut().tyres.fl.dx = 0.0;
            tyre.evaluate(&mut bus);
            let d = &bus.data().tyres.fl;
            (structure, d.friction_capacity)
        };
        let (base, grip) = sample(&setup);
        let (changed, modified_grip) = sample(&modified);
        assert!(base[3].abs() > 1e-6 && grip > 1000.0);
        for ((value, reference), factor) in changed
            .into_iter()
            .zip(base)
            .zip([1.25, 1.5, 1.25, 1.25 / 2.0])
        {
            close(value, reference * factor, 1e-12);
        }
        close(modified_grip, grip * 0.9, 1e-12);
        assert_eq!(sample(&setup), (base, grip));
    }

    check::<Legacy>(natural_setup());
    check::<NaturalShape>(natural_setup());
    check::<NakajimaRing>(nakajima_setup());
    let (_, coefficients) = arcus_coefficient_setups();
    check::<NakajimaRing>(coefficients);
    check::<CrownLumped>(crown_setup());
}

#[test]
fn bending_and_yaw_modifiers_act_on_separate_belt_load_responses() {
    use pneumos::pneumos::TiberModel;

    fn check<V: TyreVariant>(setup: ConfigurationParser) {
        let sample = |setup: &ConfigurationParser, fy: f64, mz: f64| {
            let (mut tyre, mut bus) = tyre_bus::<Fast, V>(setup);
            operating_point::<Fast>(&mut bus, 6500.0, 28.0, [0.0; 3]);
            tyre.vertical_force(&mut bus);
            tyre.contact_patch(&mut bus);
            tyre.stiffness(&mut bus);
            let d = &mut bus.data_mut().tyres.fl;
            d.dx = 0.0;
            d.dy = fy / d.k_lateral_effective;
            d.dtheta = mz / d.k_torsional;
            let response = tyre.structural.prepare::<Fast>(d);
            let belt = tyre
                .structural
                .profile::<Fast>(d, Corner::FrontLeft, response);
            close(d.f_y, fy, 1e-12);
            close(d.m_z, mz, 1e-12);

            let motion: [[f64; 3]; 3] = std::array::from_fn(|i| {
                let x = [-0.37, 0.14, 0.41][i] * d.contact_patch_length;
                let y = [0.36, 0.0, -0.39][i] * d.contact_patch_width;
                let [ux, uy] = belt.in_plane_displacement(x, y, 0.0, 1.0);
                [ux, uy - d.dy, belt.slope_at(x)]
            });
            (
                motion,
                d.k_torsional,
                d.belt_bending_deflection_lateral,
            )
        };

        for (key, multiplier, fy_scale, mz_scale) in
            [("k_bend", 2.0, 0.5, 1.0), ("k_tors", 3.0, 1.0, 1.0 / 3.0)]
        {
            let mut modified = setup.clone();
            modified.set(&format!("tyres.modifiers.{key}"), multiplier);
            for (fy, mz, shape_scale) in [(1100.0, 0.0, fy_scale), (0.0, 75.0, mz_scale)] {
                let (base, base_kt, base_bend) = sample(&setup, fy, mz);
                let (scaled, scaled_kt, scaled_bend) = sample(&modified, fy, mz);
                assert!(base
                    .iter()
                    .flatten()
                    .any(|value| value.abs() > 1e-6));
                for (base, scaled) in base
                    .into_iter()
                    .flatten()
                    .zip(scaled.into_iter().flatten())
                {
                    close(scaled, base * shape_scale, 1e-12);
                }
                close(scaled_kt, base_kt / mz_scale, 1e-12);
                close(scaled_bend, base_bend * fy_scale, 1e-12);
                if fy == 0.0 {
                    assert_eq!(base_bend, 0.0);
                    assert_eq!(scaled_bend, 0.0);
                }
            }
        }
    }

    check::<Legacy>(natural_setup());
    check::<NaturalShape>(natural_setup());
    check::<NakajimaRing>(nakajima_setup());
    let (_, coefficients) = arcus_coefficient_setups();
    check::<NakajimaRing>(coefficients);
    check::<CrownLumped>(crown_setup());
}

fn arcus_coefficient_setups() -> (ConfigurationParser, ConfigurationParser) {
    let mut laminate = nakajima_setup();
    let width: f64 = laminate.get("tyres.fl.belt_width", 0.28);
    let thickness: f64 = 0.002;
    let modulus = 20.0e9;
    let density = 1450.0;
    let factor = 0.312;
    for (key, value) in [
        ("angle_deg", 0.0),
        ("fibre_volume_fraction", f64::NAN),
        ("ply_thickness", thickness / 2.0),
        ("e1", modulus),
        ("density", density),
        ("bending_rigidity_factor", factor),
    ] {
        laminate.set(
            &format!("tyres.fl.construction.belt.{key}"),
            value,
        );
    }

    let mut coefficients = laminate.clone();
    coefficients.set_string("tyres.fl.arcus.input", "coefficients");
    let ea = modulus * thickness * width;
    for (key, value) in [
        ("belt_thickness", thickness),
        ("belt_density", density),
        ("arcus.ei", factor * ea * width.powi(2) / 12.0),
        ("arcus.ea", ea),
        ("construction.belt.ply_thickness", -1.0),
    ] {
        coefficients.set(&format!("tyres.fl.{key}"), value);
    }
    (laminate, coefficients)
}

#[test]
fn arcus_input_modes_share_the_complete_tyre_response() {
    let (laminate, coefficients) = arcus_coefficient_setups();
    for (load, speed, state) in [
        (4500.0, 27.78, [0.0, -0.005, 0.003]),
        (8000.0, 55.56, [0.04, -0.015, 0.006]),
        (4000.0, -15.0, [-0.03, 0.008, 0.002]),
    ] {
        let evaluate = |setup| {
            let (mut tyre, mut bus) = tyre_bus::<Fast, NakajimaRing>(setup);
            operating_point::<Fast>(&mut bus, load, speed, state);
            tyre.evaluate(&mut bus);
            snapshot(&bus.data().tyres.fl)
        };
        for (lhs, rhs) in evaluate(&laminate)
            .into_iter()
            .zip(evaluate(&coefficients))
        {
            close(lhs, rhs, 1e-12);
        }
    }
}

#[test]
#[should_panic(expected = "arcus.ei must be positive and finite")]
fn arcus_direct_coefficients_require_positive_bending_rigidity() {
    let (_, mut setup) = arcus_coefficient_setups();
    setup.set("tyres.fl.arcus.ei", 0.0);
    tyre_bus::<Fast, NakajimaRing>(&setup);
}

#[test]
fn lumped_structure_uses_supplied_springs_and_parabolic_belt_motion() {
    let (mut tyre, mut bus) = tyre_bus::<Fast, CrownLumped>(&crown_setup());
    operating_point::<Fast>(&mut bus, 4500.0, 28.0, [0.0, -0.004, 0.003]);
    bus.data_mut().tyres.fl.dx = 0.0;
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    close(d.k_lateral_effective, 300_000.0, 1e-12);
    close(d.k_longitudinal, 150_000.0, 1e-12);
    close(d.k_torsional, 6000.0, 1e-12);
    close(d.f_y, -1200.0, 1e-12);
    close(d.m_z, 18.0, 1e-12);
    close(
        d.belt_bending_deflection_lateral,
        0.5 * 4.0e-5 * d.f_y * (d.contact_patch_length / 2.0).powi(2),
        1e-12,
    );
}

fn differentiate<M: ModelType, V: TyreVariant>(
    setup: &ConfigurationParser,
    input: [M::Value; 3],
) -> [M::Value; 6] {
    let (mut tyre, mut bus) = tyre_bus::<M, V>(setup);
    operating_point::<M>(&mut bus, 6200.0, 27.0, input);
    tyre.evaluate(&mut bus);
    let d = &bus.data().tyres.fl;
    [
        d.contact_patch_area,
        d.f_x_brush,
        d.f_y_brush,
        d.m_z_yaw_brush,
        d.dtheta_dot,
        d.thermal.contact_mean_temperature_rise,
    ]
}

fn check_derivatives<V: TyreVariant>(setup: &ConfigurationParser) {
    let input = [0.024, -0.010, 0.003];
    let mut seeded = input.map(Diff::c);
    for (i, value) in seeded.iter_mut().enumerate() {
        Diff::seed(value, i);
    }
    let output = differentiate::<Diff, V>(setup, seeded);
    for col in 0..input.len() {
        let h = 1e-7;
        let mut plus = input;
        let mut minus = input;
        plus[col] += h;
        minus[col] -= h;
        let a = differentiate::<Fast, V>(setup, plus);
        let b = differentiate::<Fast, V>(setup, minus);
        for i in 0..output.len() {
            close(
                Diff::derivative(output[i], col),
                (a[i] - b[i]) / (2.0 * h),
                2e-4,
            );
        }
    }
}

#[test]
fn static_tyre_variants_carry_autodiff_through_contact_and_grip() {
    std::thread::Builder::new()
        .stack_size(8 * 1024 * 1024)
        .spawn(|| {
            check_derivatives::<NaturalShape>(&natural_setup());
            let crown = crown_setup();
            check_derivatives::<CrownLumped>(&crown);
            check_derivatives::<NakajimaRing>(&nakajima_setup());
            let (_, mut coefficients) = arcus_coefficient_setups();
            coefficients.set("tyres.modifiers.k_bend", 1.3);
            coefficients.set("tyres.modifiers.k_tors", 1.2);
            check_derivatives::<NakajimaRing>(&coefficients);
        })
        .unwrap()
        .join()
        .unwrap();
}
