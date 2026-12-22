use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::contact_patch::ContactRib;
use pneumos::tyre::FourierBending;
use pneumos::tyre::{
    BeltInput, BeltProfile, BrushEnvironment, BrushModel, Compound, ContactPatch, LoadedRadius,
    StructuralModel, TreadSimInput, Tyre, TyreEquilibriumSolver,
};

type Fast = Passive<f64>;

fn close(got: f64, want: f64, tolerance: f64) {
    assert!(
        (got - want).abs() <= tolerance * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}
fn setup() -> ConfigurationParser {
    ConfigurationParser::from_json(include_str!("reference/legacy_tyre_setup.json")).unwrap()
}
fn rig(
    alpha: f64,
    slip: f64,
    load: f64,
    configuration: &ConfigurationParser,
) -> (Tyre, Bus<VehicleBus<Fast>>) {
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    tyre.parametrise(&mut bus, configuration);
    let data = bus.data_mut();
    data.chassis.u = 20.0;
    let d = data.tyres.at_mut(Corner::FrontLeft);
    d.u = 20.0;
    d.v = 20.0 * alpha.tan();
    d.omega = 20.0 * (1.0 + slip) / d.r;
    d.r_loaded = d.r - load / d.k_z;
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    (tyre, bus)
}

/// Independent appendix transcription with exact panel-average pressure,
/// zero turn slip and the same tyre-frame lateral sign.
#[test]
#[allow(clippy::excessive_precision)] // Preserve the independent panel-average reference values.
fn element_passage_matches_independent_treadsim_reference() {
    let mut patch = ContactPatch::default();
    patch.nrows = 1;
    let compound = Compound {
        shear_modulus: 1_406_250.0,
        thickness: 0.1,
        mu_static: 1.0,
        friction_speed_coefficient: 0.03,
        ..Default::default()
    };
    let brush = BrushModel {
        tread_segments: 30,
        transition_fraction: 0.0, // Compare the original appendix switches.
        ..Default::default()
    };
    // vsx, vsy, slope, curvature, center, effective center, epsyprime, y0,
    // and independent Fx, Fy, Mz, Mzprime.
    let cases = [
        (
            0.0,
            30.0 * (std::f64::consts::PI / 90.0).tan(),
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            -1350.11612402486958,
            32.71017105605206,
            32.71017105605206,
        ),
        (
            -3.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            2546.36085626911381,
            0.0,
            0.0,
            0.0,
        ),
        (
            -2.4,
            30.0 * (std::f64::consts::PI / 60.0).tan(),
            0.012,
            -0.36,
            0.015,
            0.012,
            0.25,
            0.003,
            2128.82919127319065,
            -1444.18558784209108,
            -28.64213591633744,
            -15.86916076869830,
        ),
        (
            0.6,
            -30.0 * (std::f64::consts::PI / 36.0).tan(),
            -0.01,
            0.4,
            -0.01,
            -0.015,
            0.1,
            -0.002,
            -556.50053439723160,
            2572.18796739333357,
            -27.46795537670215,
            -25.52020350631183,
        ),
    ];
    for (vsx, vsy, slope, curvature, center, effective_center, epsyprime, y0, fx, fy, mz, yaw) in cases {
        let result = brush.evaluate::<Fast>(
            TreadSimInput {
                normal_force: 3000.0,
                contact_patch_length: 0.2,
                contact_patch_width: 0.16,
                longitudinal_belt_velocity: vsx,
                lateral_road_velocity: vsy,
                rolling_speed: 30.0,
                wheel_angular_speed: 100.0,
                zero_speed_friction: 1.0,
                belt: BeltProfile {
                    center,
                    slope,
                    curvature,
                    load_curvature: 0.0,
                    bending: FourierBending::rigid(),
                    effective_center,
                    longitudinal_strain: 0.0,
                    longitudinal_belt: None,
                    camber_longitudinal_factor: 0.0,
                },
            },
            &BrushEnvironment {
                patch: &patch,
                compound: &compound,
                yaw_arm_reduction: epsyprime,
                lateral_offset: y0,
            },
        );
        close(result.f_x, fx, 1e-10);
        close(result.f_y, fy, 1e-10);
        close(result.m_z, mz, 1e-10);
        close(result.yaw_moment, yaw, 1e-10);
    }
}

#[test]
fn patch_pressure_matches_parabola_and_integrates_to_normal_load() {
    let patch = ContactPatch::default();
    let a = 0.1; // [m] half-length
    let rib = ContactRib {
        center: 0.0,
        width: 0.16,
        length: 2.0 * a,
        normal_force: 4000.0,
    };
    let mean_pressure = rib.mean_contact_pressure(); // [Pa] 4000 N / 0.032 m²
    close(mean_pressure, 125_000.0, 1e-12);
    close(
        patch.normal_pressure::<Fast>(mean_pressure, a, 0.0),
        187_500.0,
        1e-12,
    );
    assert_eq!(
        patch.normal_pressure::<Fast>(mean_pressure, a, a),
        0.0
    );
    assert_eq!(
        patch.normal_pressure::<Fast>(mean_pressure, a, -a),
        0.0
    );
    assert_eq!(
        patch.normal_pressure::<Fast>(mean_pressure, a, 2.0 * a),
        0.0
    );
    assert_eq!(patch.normal_pressure::<Fast>(0.0, a, 0.0), 0.0);
    let n = 10000;
    let sample_area = rib.area() / n as f64; // [m²] strip quadrature weight
    let total: f64 = (0..n)
        .map(|i| {
            let x = -a + (i as f64 + 0.5) * 2.0 * a / n as f64;
            patch.normal_pressure::<Fast>(mean_pressure, a, x) * sample_area
        })
        .sum();
    close(total, rib.normal_force, 1e-8);
}

#[test]
fn compound_follows_treadsim_rational_speed_law_and_sets_distributed_stiffness() {
    let compound = Compound {
        shear_modulus: 1_406_250.0,
        thickness: 0.1,
        mu_static: 1.0,
        friction_speed_coefficient: 0.03,
        ..Default::default()
    };
    close(
        compound.tread_stiffness_per_area::<Fast>(compound.shear_modulus),
        14_062_500.0, // [N/m³] compound modulus divided by tread thickness
        1e-12,
    );
    close(
        compound.tangential_stiffness::<Fast>(0.04),
        562_500.0,
        1e-12,
    );
    close(
        compound.treadsim_friction::<Fast>(1.0, 0.0),
        1.0,
        1e-12,
    );
    close(
        compound.treadsim_friction::<Fast>(1.0, 10.0),
        1.0 / 1.3,
        1e-12,
    );
    close(
        compound.friction_coefficient(-10.0),
        1.0 / 1.3,
        1e-12,
    );
}

#[test]
fn belt_profile_uses_treadsim_lateral_yaw_and_bending_coefficients() {
    let structure = StructuralModel {
        ply_steer_angle: 0.01,
        conicity_camber_angle: 0.02,
        camber_curvature_reduction: 0.25,
        camber_lateral_roll_factor: 4.0,
        lateral_force_arm_reduction: 0.1,
        belt_strain_factor: 1.0,
        ..Default::default()
    };
    let a = 0.1;
    let width = 0.08;
    let gamma: f64 = 0.05;
    let cc0 = 0.75 * gamma.sin() / 0.3;
    let belt = structure.treadsim_belt::<Fast>(BeltInput {
        lateral_deflection: 0.02,
        lateral_stiffness: 50_000.0,
        belt_tension: 0.0,
        torsional_deflection: 0.03,
        lateral_force: 2000.0,
        longitudinal_force: 2000.0,
        camber: 0.03,
        radius: 0.3,
        half_length: a,
        half_width: width,
    });
    close(
        belt.longitudinal_strain,
        2000.0 / structure.belt_axial_rigidity(),
        1e-12,
    );
    close(belt.slope, 0.01, 1e-12);
    close(belt.slope_at(0.0), 0.04, 1e-12);
    close(belt.curvature, cc0, 1e-12);
    let rigidity = structure.belt_e * structure.belt_second_moment();
    let (_, _, curvature) = ring_green(rigidity, 50_000.0, 0.0, 0.3, 0.0, 24);
    close(belt.load_curvature, -2000.0 * curvature, 1e-12);
    close(belt.center, 0.02 - 0.5 * cc0 * a * a, 1e-12);
    close(
        belt.effective_center,
        belt.center + (4.0 * gamma.sin() * width).min(width) - 0.1 * 0.02,
        1e-12,
    );
    let (at_centre, _, _) = ring_green(rigidity, 50_000.0, 0.0, 0.3, 0.0, 24);
    let (at_edge, _, _) = ring_green(rigidity, 50_000.0, 0.0, 0.3, a, 24);
    let (_, moment_slope, _) = ring_green(rigidity, 50_000.0, 0.0, 0.3, a, 64);
    let (_, _, moment_curvature) = ring_green(rigidity, 50_000.0, 0.0, 0.3, 0.0, 64);
    close(
        belt.position(a),
        belt.center
            + belt.slope * a
            + 0.5 * belt.curvature * a * a
            + 2000.0 * (at_edge - at_centre)
            + 0.03 * moment_slope / moment_curvature,
        1e-12,
    );
}

#[test]
fn ring_profile_and_velocity_slope_are_consistent() {
    let model = StructuralModel::default();
    let input = BeltInput {
        lateral_deflection: 0.0,
        lateral_stiffness: 50_000.0,
        belt_tension: 0.0,
        torsional_deflection: 0.0,
        lateral_force: 2000.0,
        longitudinal_force: 0.0,
        camber: 0.0,
        radius: 0.3,
        half_length: 0.1,
        half_width: 0.08,
    };
    let profile = model.treadsim_belt::<Fast>(input);
    close(profile.position(0.0), 0.0, 1e-12);
    close(profile.slope_at(0.0), 0.0, 1e-12);
    for x in [0.02, 0.08, 0.15] {
        close(profile.position(x), profile.position(-x), 1e-12);
        close(profile.slope_at(x), -profile.slope_at(-x), 1e-12);
        let step = 1e-6;
        let numerical_slope = (profile.position(x + step) - profile.position(x - step)) / (2.0 * step);
        close(profile.slope_at(x), numerical_slope, 1e-8);
    }
    let step = 1e-5;
    let centre_curvature = (profile.slope_at(step) - profile.slope_at(-step)) / (2.0 * step);
    close(centre_curvature, -profile.load_curvature, 1e-4);
    let twice = model.treadsim_belt::<Fast>(BeltInput {
        lateral_force: 4000.0,
        ..input
    });
    close(
        twice.slope_at(0.08),
        2.0 * profile.slope_at(0.08),
        1e-12,
    );
    let stiffer = StructuralModel {
        belt_e: 4.0 * model.belt_e,
        ..model
    };
    let stiffer_profile = stiffer.treadsim_belt::<Fast>(input);
    assert!(stiffer_profile.slope_at(0.08).abs() < profile.slope_at(0.08).abs());
}

// Independent direct trigonometric evaluation, without the runtime recurrence.
fn ring_green(ej: f64, klat: f64, tension: f64, r: f64, x: f64, modes: usize) -> (f64, f64, f64) {
    let length = std::f64::consts::TAU * r;
    let foundation = 0.5 * klat * (klat / (8.0 * ej)).cbrt();
    let (mut position, mut slope, mut curvature) = (1.0 / (length * foundation), 0.0, 0.0);
    for n in 1..=modes {
        let k = n as f64 / r;
        let gain = 2.0 / (length * (foundation + tension * k.powi(2) + ej * k.powi(4)));
        position += gain * (k * x).cos();
        slope -= gain * k * (k * x).sin();
        curvature -= gain * k.powi(2) * (k * x).cos();
    }
    (position, slope, curvature)
}

#[test]
fn ring_point_load_matches_direct_modes_and_is_periodic() {
    let model = StructuralModel::default();
    let radius = 0.3;
    let stiffness = 50_000.0;
    let force = 2000.0;
    let ej = model.belt_e * model.belt_second_moment();
    for tension in [0.0, 20_000.0, 80_000.0] {
        let origin = ring_green(ej, stiffness, tension, radius, 0.0, 24).0;
        let profile = model.treadsim_belt::<Fast>(BeltInput {
            lateral_deflection: force * origin,
            lateral_stiffness: stiffness,
            belt_tension: tension,
            torsional_deflection: 0.0,
            lateral_force: force,
            longitudinal_force: 0.0,
            camber: 0.0,
            radius,
            half_length: 0.1,
            half_width: 0.08,
        });
        for x in [-0.2, 0.0, 0.081, 0.16, std::f64::consts::PI * radius] {
            let (position, slope, _) = ring_green(ej, stiffness, tension, radius, x, 24);
            close(profile.position(x), force * position, 1e-12);
            close(profile.slope_at(x), force * slope, 1e-12);
            close(
                profile.position(x + std::f64::consts::TAU * radius),
                force * position,
                1e-12,
            );
            close(
                profile.slope_at(x + std::f64::consts::TAU * radius),
                force * slope,
                1e-12,
            );
        }
        // The displacement and the contact-patch slope converge more quickly
        // than point-load curvature, which is diagnostic only.
        let fine = ring_green(ej, stiffness, tension, radius, 0.08, 256);
        let coarse = ring_green(ej, stiffness, tension, radius, 0.08, 24);
        assert!((fine.0 - coarse.0).abs() < 0.001 * origin);
        assert!((fine.1 - coarse.1).abs() < 0.01 * fine.1.abs());
    }
}

#[test]
fn belt_pressure_and_centrifugal_tension_change_lateral_stiffness() {
    let configuration =
        ConfigurationParser::from_json(r#"{"tyres":{"fl":{"k_lateral":50000,"belt_density":1500}}}"#)
            .unwrap();
    let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &configuration);
    close(tyre.structural.belt_density, 1500.0, 1e-12);
    let rigidity = tyre.structural.belt_e * tyre.structural.belt_second_moment();
    for (pressure, omega) in [(0.0, 0.0), (200_000.0, 0.0), (0.0, 100.0), (200_000.0, -100.0)] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.inflation_pressure = pressure;
        d.omega = omega;
        d.dy = 0.01;
        tyre.forces(&mut bus);
        tyre.dynamics(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        let tension = pressure * d.r * tyre.structural.belt_width
            + 1500.0 * tyre.structural.belt_width * tyre.structural.belt_thickness * (omega * d.r).powi(2);
        let expected = 1.0 / ring_green(rigidity, 50_000.0, tension, d.r, 0.0, 24).0;
        close(d.k_lateral, 50_000.0, 1e-12);
        close(d.k_lateral_effective, expected, 1e-12);
        close(d.f_y, expected * d.dy, 1e-12);
        assert!(d.dy_dot.is_finite());
    }
}

#[test]
fn belt_properties_are_read_per_corner_from_setup() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{"belt_E":3000000000,
            "belt_thickness":0.002,"belt_width":0.25,"belt_axial_stiffness_factor":1}}}"#,
    )
    .unwrap();
    let (tyre, _) = rig(0.0, 0.0, 4000.0, &configuration);
    close(tyre.structural.belt_e, 3.0e9, 1e-12);
    close(tyre.structural.belt_thickness, 0.002, 1e-12);
    close(tyre.structural.belt_width, 0.25, 1e-12);
    close(
        tyre.structural.belt_second_moment(),
        0.002 * 0.25_f64.powi(3) / 12.0,
        1e-12,
    );
    close(
        tyre.structural.belt_axial_rigidity(),
        3.0e9 * 0.002 * 0.25,
        1e-12,
    );
}

#[test]
fn belt_width_defaults_and_cross_section_control_both_rigidities() {
    let configuration = ConfigurationParser::new();
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    let mut models = Vec::new();
    for corner in Corner::EACH {
        let mut tyre = Tyre::new(corner);
        tyre.parametrise(&mut bus, &configuration);
        let expected_width = if corner.is_front() { 0.280 } else { 0.380 };
        close(tyre.structural.belt_width, expected_width, 1e-12);
        models.push(tyre.structural);
    }
    let front = &models[0];
    let rear = &models[2];
    close(
        rear.belt_axial_rigidity() / front.belt_axial_rigidity(),
        0.380 / 0.280,
        1e-12,
    );
    close(
        rear.belt_second_moment() / front.belt_second_moment(),
        (0.380_f64 / 0.280).powi(3),
        1e-12,
    );
}

#[test]
fn zero_slip_load_and_standstill_are_finite() {
    let patch = ContactPatch::default();
    let compound = Compound::default();
    let brush = BrushModel::default();
    let belt = BeltProfile {
        center: 0.0,
        slope: 0.0,
        curvature: 0.0,
        load_curvature: 0.0,
        bending: FourierBending::rigid(),
        effective_center: 0.0,
        longitudinal_strain: 0.0,
        longitudinal_belt: None,
        camber_longitudinal_factor: 0.0,
    };
    for (fz, vr, vsx, vsy) in [
        (4000.0, 20.0, 0.0, 0.0),
        (0.0, 20.0, -1.0, 1.0),
        (4000.0, 0.0, -1.0, 1.0),
    ] {
        let out = brush.evaluate::<Fast>(
            TreadSimInput {
                normal_force: fz,
                contact_patch_length: 0.2,
                contact_patch_width: 0.16,
                longitudinal_belt_velocity: vsx,
                lateral_road_velocity: vsy,
                rolling_speed: vr,
                wheel_angular_speed: vr / 0.3,
                zero_speed_friction: 1.0,
                belt,
            },
            &BrushEnvironment {
                patch: &patch,
                compound: &compound,
                yaw_arm_reduction: 0.0,
                lateral_offset: 0.0,
            },
        );
        for value in [out.f_x, out.f_y, out.m_z, out.yaw_moment] {
            assert!(value.is_finite());
            assert_eq!(value, 0.0);
        }
    }
}

#[test]
fn longitudinal_and_lateral_pure_slip_have_correct_signs() {
    let setup = ConfigurationParser::new();
    for (angle, slip) in [(0.05, 0.0), (-0.05, 0.0), (0.0, 0.05), (0.0, -0.05)] {
        let (mut tyre, mut bus) = rig(angle, slip, 4000.0, &setup);
        tyre.forces(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        if angle != 0.0 {
            assert!(d.f_y_brush * angle < 0.0);
        }
        if slip != 0.0 {
            assert!(d.f_x_brush * slip > 0.0);
        }
    }
}

#[test]
fn tyre_exposes_three_explicit_carcass_derivatives() {
    let (mut tyre, mut bus) = rig(0.05, 0.0, 4000.0, &setup());
    tyre.forces(&mut bus);
    tyre.dynamics(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    assert_eq!((d.dx, d.dy, d.dtheta), (0.0, 0.0, 0.0));
    assert_eq!((d.f_x, d.f_y, d.m_z), (0.0, 0.0, 0.0));
    assert!(d.f_y_brush < 0.0 && d.dy_dot < 0.0);
    for value in [d.dx_dot, d.dy_dot, d.dtheta_dot] {
        assert!(value.is_finite());
    }
}

#[test]
fn broyden_balances_carcass_forces_and_yaw() {
    for (alpha, slip, load) in [
        (0.0, 0.0, 4000.0),
        (0.03, 0.0, 4000.0),
        (-0.05, 0.0, 2000.0),
        (0.0, 0.05, 6000.0),
        (0.0, -0.05, 4000.0),
    ] {
        let (mut tyre, mut bus) = rig(alpha, slip, load, &setup());
        let report = TyreEquilibriumSolver::default()
            .solve(&mut tyre, &mut bus)
            .unwrap_or_else(|e| panic!("alpha={alpha} slip={slip} load={load}: {e}"));
        assert!(report
            .carcass_residual
            .iter()
            .all(|v| v.abs() < 1e-9));
        assert!(report
            .carcass_derivatives
            .iter()
            .all(|v| v.abs() < 1e-6));
        assert!(report.force_error.iter().all(|v| v.abs() < 1e-3));
    }
}

#[test]
fn patch_area_and_vertical_force_match_limits() {
    let mut patch = ContactPatch::default();
    patch.nrows = 1;
    let fz = 4000.0;
    let p = 200_000.0;
    let area = patch.area::<Fast>(fz, p);
    let footprint = patch.footprint::<Fast>(fz, p, 0.355);
    close(area, 0.02, 1e-12);
    close(footprint.area, area, 1e-12);
    assert!(footprint.width <= 0.280);
    assert!(footprint.width * footprint.length > area);
    let loaded = LoadedRadius {
        k_z: 300_000.0,
        c_z: 500.0,
    };
    close(
        loaded.vertical_force::<Fast>(0.35 - 0.34, 0.2),
        3100.0,
        1e-9,
    );
    assert_eq!(loaded.vertical_force::<Fast>(0.0, 0.0), 0.0);
}

#[test]
fn tyre_contact_never_pulls_or_acts_before_contact() {
    let tyre = LoadedRadius {
        k_z: 300_000.0,
        c_z: 500.0,
    };
    assert_eq!(tyre.vertical_force::<Fast>(-0.001, 1.0), 0.0);
    assert_eq!(tyre.vertical_force::<Fast>(0.0, 1.0), 0.0);
    assert_eq!(tyre.vertical_force::<Fast>(0.001, -1.0), 0.0);
    let stiffness = LoadedRadius { k_z: 1.0, c_z: 0.0 };
    let forces: Vec<_> = [0.0, 0.5e-6, 1e-6, 2e-6, 4e-6]
        .into_iter()
        .map(|compression| stiffness.vertical_force::<Fast>(compression, 0.0))
        .collect();
    assert!(forces.windows(2).all(|pair| pair[0] <= pair[1]));
}

#[test]
fn aligning_moment_remains_finite_at_zero_lateral_force() {
    let mut patch = ContactPatch::default();
    patch.nrows = 1;
    let compound = Compound::default();
    let belt = BeltProfile {
        center: 0.0,
        slope: 0.0,
        curvature: 0.0,
        load_curvature: 0.0,
        bending: FourierBending::rigid(),
        effective_center: 0.0,
        longitudinal_strain: 0.0,
        longitudinal_belt: None,
        camber_longitudinal_factor: 0.0,
    };
    let lateral_offset = 0.02; // [m] longitudinal-force moment arm
    let output = BrushModel::default().evaluate::<Fast>(
        TreadSimInput {
            normal_force: 4000.0,
            contact_patch_length: 0.2,
            contact_patch_width: 0.16,
            longitudinal_belt_velocity: -1.0,
            lateral_road_velocity: 0.0,
            wheel_angular_speed: 100.0,
            rolling_speed: 30.0,
            zero_speed_friction: 1.0,
            belt,
        },
        &BrushEnvironment {
            patch: &patch,
            compound: &compound,
            yaw_arm_reduction: 0.0,
            lateral_offset,
        },
    );
    assert!(output.f_x > 0.0);
    close(output.f_y, 0.0, 1e-12);
    close(output.m_z, -lateral_offset * output.f_x, 1e-12);
    assert!(output.m_z.is_finite());
}

#[test]
fn eight_kn_cornering_target_at_both_reference_speeds() {
    let mut config = setup();
    config.set(
        "tyres.fl.inflation_pressure",
        25.0 * 6894.757293168,
    );
    for (speed_kph, old) in [(100.0, 1485.203125015), (200.0, 1672.249859817)] {
        let speed = speed_kph / 3.6;
        let mut force = [0.0; 2];
        for (i, angle) in [-0.5_f64, 0.5].into_iter().enumerate() {
            let (mut tyre, mut bus) = rig(0.0, 0.0, 8000.0, &config);
            let data = bus.data_mut();
            data.chassis.u = speed;
            let d = data.tyres.at_mut(Corner::FrontLeft);
            d.u = speed;
            d.v = speed.hypot(tyre.structural.standstill_speed) * angle.to_radians().tan();
            d.omega = speed / d.r;
            tyre.kinematics(&mut bus);
            tyre.forces(&mut bus);
            TyreEquilibriumSolver::default()
                .solve(&mut tyre, &mut bus)
                .unwrap();
            let d = bus.data().tyres.at(Corner::FrontLeft);
            force[i] = d.f_y;
            close(d.f_y, d.f_y_brush, 1e-3);
            close(d.k_torsional * d.dtheta, d.m_z_yaw_brush, 1e-3);
        }
        let stiffness = force[0] - force[1];
        assert!(
            stiffness >= 3000.0_f64.max(2.0 * old),
            "{speed_kph} km/h: {stiffness} N/deg"
        );
    }
}

#[test]
fn mirrored_wheel_camber_produces_opposite_lateral_forces() {
    let configuration = setup();
    let force = |corner: Corner| {
        let mut tyre = Tyre::new(corner);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &configuration);
        bus.data_mut().chassis.u = 20.0;
        let data = bus.data_mut().tyres.at_mut(corner);
        data.u = 20.0;
        data.omega = 20.0 / data.r;
        data.r_loaded = data.r - 4000.0 / data.k_z;
        data.camber = -0.05;
        tyre.kinematics(&mut bus);
        tyre.vertical_force(&mut bus);
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        tyre.forces(&mut bus);
        bus.data().tyres.at(corner).f_y_brush
    };
    let left = force(Corner::FrontLeft);
    let right = force(Corner::FrontRight);
    assert!(left.abs() > 1.0);
    close(left, -right, 1e-12);
}

#[test]
fn corner_setup_is_delegated_and_reparametrisation_resets_submodels() {
    let configuration = ConfigurationParser::from_json(
        r#"{
        "tyres": {
            "fl": {"k_z": 210000, "aspect_ratio": 1.2, "inflation_pressure": 180000,
                   "compound_thickness": 0.004, "mu0_x": 1.2, "mu0_y": 1.4,
                   "k_lateral": 70000, "tread_segments": 42},
            "fr": {"k_z": 320000, "aspect_ratio": 0.6, "tread_segments": 18}
        }
    }"#,
    )
    .unwrap();
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    let mut left = Tyre::new(Corner::FrontLeft);
    let mut right = Tyre::new(Corner::FrontRight);
    left.parametrise(&mut bus, &configuration);
    right.parametrise(&mut bus, &configuration);
    let l = bus.data().tyres.at(Corner::FrontLeft);
    close(l.k_z, 210_000.0, 1e-12);
    close(l.aspect_ratio, 0.0, 1e-12);
    close(l.inflation_pressure, 180_000.0, 1e-12);
    close(l.compound_thickness, 0.004, 1e-12);
    close(l.mu_static, 1.3, 1e-12);
    close(l.k_lateral, 70_000.0, 1e-12);
    assert_eq!(left.brush.tread_segments, 42);
    close(
        bus.data().tyres.at(Corner::FrontRight).k_z,
        320_000.0,
        1e-12,
    );
    assert_eq!(right.brush.tread_segments, 18);

    left.parametrise(&mut bus, &ConfigurationParser::new());
    let l = bus.data().tyres.at(Corner::FrontLeft);
    close(l.k_z, 300_000.0, 1e-12);
    close(l.aspect_ratio, 0.0, 1e-12);
    close(l.compound_thickness, 0.01, 1e-12);
    close(l.mu_static, 1.55, 1e-12);
    close(l.k_lateral, 50_000.0, 1e-12);
    assert_eq!(left.brush.tread_segments, 30);
    close(
        bus.data().tyres.at(Corner::FrontRight).k_z,
        320_000.0,
        1e-12,
    );
}

#[test]
fn nnodes_x_is_corner_specific_and_preserves_legacy_setup() {
    let setup = ConfigurationParser::from_json(
        r#"{ "tyres": {
            "fl": {"nnodes_x": 8, "tread_segments": 99},
            "fr": {"tread_segments": 18},
            "rl": {"nnodes_x": 120},
            "rr": {"nnodes_x": 0}
        }}"#,
    )
    .unwrap();
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    for (corner, expected) in [
        (Corner::FrontLeft, 8),
        (Corner::FrontRight, 18),
        (Corner::RearLeft, 120),
        (Corner::RearRight, 1),
    ] {
        let mut tyre = Tyre::new(corner);
        tyre.parametrise(&mut bus, &setup);
        assert_eq!(
            tyre.brush.tread_segments,
            expected,
            "corner {}",
            corner.name()
        );
    }
    let mut default = Tyre::new(Corner::FrontLeft);
    default.parametrise(&mut bus, &ConfigurationParser::new());
    assert_eq!(default.brush.tread_segments, 30);
}

#[test]
fn wheel_angular_speed_is_the_input_even_at_zero_chassis_speed() {
    use fabrica::BaseModel;
    let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &setup());
    bus.data_mut().chassis.u = 0.0;
    let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
    d.u = 0.0;
    d.omega = 10.0; // [rad/s] imposed spinning wheel
    d.r_omega = 123.0; // [-] stale diagnostic must not drive omega
    tyre.kinematics(&mut bus);
    tyre.forces(&mut bus);
    tyre.dynamics(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    close(d.omega, 10.0, 1e-12);
    close(d.sigma_x, d.r * 10.0, 1e-12);
    assert!(d.f_x_brush.is_finite() && d.f_x_brush > 0.0);
    let description = BaseModel::description(&tyre);
    assert!(description
        .states
        .contains(&"tyres.fl.omega".to_string()));
    assert!(description
        .derivatives
        .contains(&"tyres.fl.omega_dot".to_string()));
    assert!(!description
        .states
        .contains(&"tyres.fl.r_omega".to_string()));
}

#[test]
fn longitudinal_stretch_reduces_driving_and_braking_slip() {
    for sign in [-1.0, 1.0] {
        let (mut tyre, mut bus) = rig(0.0, sign * 0.04, 4000.0, &setup());
        bus.data_mut().tyres.at_mut(Corner::FrontLeft).dx = sign * 0.03;
        // The same Fx and wheel speed are used for both comparisons.
        tyre.structural.belt_e = 1.0e15 / (tyre.structural.belt_thickness * tyre.structural.belt_width);
        tyre.forces(&mut bus);
        let rigid = bus.data().tyres.at(Corner::FrontLeft).f_x_brush;
        tyre.structural.belt_e = 1.0e6 / (tyre.structural.belt_thickness * tyre.structural.belt_width);
        tyre.forces(&mut bus);
        let compliant = bus.data().tyres.at(Corner::FrontLeft).f_x_brush;
        assert!(rigid * sign > 0.0 && compliant * sign > 0.0);
        assert!(
            compliant.abs() < rigid.abs(),
            "sign={sign}, rigid={rigid}, compliant={compliant}"
        );
    }
}

#[test]
fn belt_modulus_from_json_changes_equilibrium_longitudinal_forces() {
    let solve = |sign: f64, extensional_stiffness: f64| {
        // Vary the JSON modulus to vary derived EA in the curve example setup.
        let original_setup = setup();
        let thickness = original_setup.get("tyres.fl.belt_thickness", 0.001);
        let width = original_setup.get("tyres.fl.belt_width", 0.280);
        let factor = original_setup.get("tyres.fl.belt_axial_stiffness_factor", 5.0);
        let json = setup_01_json_with_belt_modulus(extensional_stiffness / (factor * thickness * width));
        let configuration = ConfigurationParser::from_json(&json).unwrap();
        let (mut tyre, mut bus) = rig(0.0, sign * 0.04, 4000.0, &configuration);
        close(
            tyre.structural.belt_axial_rigidity(),
            extensional_stiffness,
            1e-12,
        );

        // At zero carcass deflection Fx=Klong*dx is zero, so the fixed-state
        // brush curve intentionally has no belt-stretch correction.
        tyre.forces(&mut bus);
        let fixed_state_force = bus.data().tyres.at(Corner::FrontLeft).f_x_brush;

        let report = TyreEquilibriumSolver::default()
            .solve(&mut tyre, &mut bus)
            .unwrap();
        assert!(report.force_error[0].abs() < 1e-3);
        let equilibrium = bus.data().tyres.at(Corner::FrontLeft).f_x;
        (fixed_state_force, equilibrium)
    };

    for sign in [-1.0, 1.0] {
        let rigid = solve(sign, 1.0e15);
        let compliant = solve(sign, 1.0e5);
        close(rigid.0, compliant.0, 1e-12);
        assert!(
            compliant.1.abs() < rigid.1.abs(),
            "sign={sign}, rigid equilibrium Fx={}, compliant equilibrium Fx={}",
            rigid.1,
            compliant.1
        );
    }
}

fn setup_01_json_with_belt_modulus(modulus: f64) -> String {
    include_str!("reference/legacy_tyre_setup.json")
        .lines()
        .map(|line| {
            if line.trim_start().starts_with("\"belt_E\":") {
                format!("      \"belt_E\": {modulus},")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn carcass_stiffnesses_follow_the_affine_pressure_law() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{
            "k_lateral":50000,"k_lateral_pressure_slope":0.05,
            "k_longitudinal":100000,"k_longitudinal_pressure_slope":0.1
        }}}"#,
    )
    .unwrap();
    let (mut tyre, mut bus) = rig(0.0, 0.02, 4000.0, &configuration);
    for pressure in [100_000.0, 200_000.0, 300_000.0] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.inflation_pressure = pressure;
        d.dx = 0.001;
        d.dy = -0.002;
        d.dtheta = 0.003;
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        tyre.forces(&mut bus);
        tyre.dynamics(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        close(d.k_lateral, 50_000.0 + pressure * 0.05, 1e-12);
        close(
            d.k_longitudinal,
            100_000.0 + pressure * 0.1,
            1e-12,
        );
        let t = pressure * d.r * tyre.structural.belt_width
            + tyre.structural.belt_density
                * tyre.structural.belt_width
                * tyre.structural.belt_thickness
                * (d.omega * d.r).powi(2);
        let (_, _, curvature) = ring_green(
            tyre.structural.belt_e * tyre.structural.belt_second_moment(),
            d.k_lateral,
            t,
            d.r,
            0.0,
            64,
        );
        close(d.k_torsional, -1.0 / curvature, 1e-8);
        close(d.f_x, d.k_longitudinal * d.dx, 1e-12);
        close(d.f_y, d.k_lateral_effective * d.dy, 1e-12);
        assert!(d.dx_dot.is_finite() && d.dy_dot.is_finite() && d.dtheta_dot.is_finite());
    }
}

#[test]
fn runtime_pressure_changes_ring_bending_via_lateral_stiffness() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{"k_lateral":50000,"k_lateral_pressure_slope":0.1}}}"#,
    )
    .unwrap();
    let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &configuration);
    for pressure in [100_000.0, 300_000.0] {
        let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
        d.inflation_pressure = pressure;
        d.dy = 0.01;
        tyre.forces(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        let rigidity = tyre.structural.belt_e * tyre.structural.belt_second_moment();
        let tension = pressure * d.r * tyre.structural.belt_width
            + tyre.structural.belt_density
                * tyre.structural.belt_width
                * tyre.structural.belt_thickness
                * (d.omega * d.r).powi(2);
        let centre = ring_green(rigidity, d.k_lateral, tension, d.r, 0.0, 24).0;
        let edge = ring_green(
            rigidity,
            d.k_lateral,
            tension,
            d.r,
            d.contact_patch_length / 2.0,
            24,
        )
        .0;
        let expected_bend = d.f_y * (centre - edge);
        close(
            d.belt_bending_deflection_lateral,
            expected_bend,
            1e-12,
        );
    }
}

#[test]
fn pure_longitudinal_curve_is_driven_by_imposed_wheel_speed() {
    for load in [2_000.0, 4_000.0, 8_000.0] {
        for slip in [-0.15, -0.06, -0.01, 0.0, 0.01, 0.06, 0.15] {
            let (mut tyre, mut bus) = rig(0.0, 0.0, load, &setup());
            let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
            let imposed_omega = 20.0 * (1.0 + slip) / d.r; // [rad/s] wheel input
            d.omega = imposed_omega;
            tyre.kinematics(&mut bus);
            tyre.forces(&mut bus);
            let fixed = bus.data().tyres.at(Corner::FrontLeft);
            close(fixed.omega, imposed_omega, 1e-12);
            assert!(fixed.f_x_brush.is_finite() && fixed.f_y_brush.abs() < 1e-9);
            if slip == 0.0 {
                assert!(fixed.f_x_brush.abs() < 1e-8);
            } else {
                assert!(fixed.f_x_brush * slip > 0.0);
            }
            let report = TyreEquilibriumSolver::default()
                .solve(&mut tyre, &mut bus)
                .unwrap_or_else(|error| panic!("load={load}, slip={slip}: {error}"));
            let d = bus.data().tyres.at(Corner::FrontLeft);
            close(d.omega, imposed_omega, 1e-12);
            assert!(report
                .carcass_derivatives
                .iter()
                .all(|value| value.abs() < 1e-5));
            assert!(report
                .force_error
                .iter()
                .all(|value| value.abs() < 1e-3));
            assert!(d.f_x.abs() <= d.mu_static * d.f_z * 1.001);
            if slip != 0.0 {
                assert!(d.f_x * slip > 0.0);
            }
        }
    }
}

#[test]
fn legacy_stiffness_keys_remain_zero_pressure_intercepts() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{"inflation_pressure":150000,"reference_inflation_pressure":300000,"k_lateral":60000,"k_longitudinal":120000}}}"#,
    ).unwrap();
    let (tyre, bus) = rig(0.0, 0.0, 4000.0, &configuration);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    close(tyre.structural.k_lateral, 60_000.0, 1e-12);
    close(tyre.structural.k_longitudinal, 120_000.0, 1e-12);
    close(d.k_lateral, 60_000.0, 1e-12);
    close(d.k_longitudinal, 120_000.0, 1e-12);
}

#[test]
fn friction_decreases_three_percent_per_two_psi_at_reference_pressure() {
    let compound = Compound::default();
    let reference = compound.reference_inflation_pressure;
    let two_psi = 2.0 * 6894.757293168; // [Pa] 2 psi
    let mu0 = 1.8;
    close(
        compound.pressure_friction::<Fast>(mu0, reference),
        mu0,
        1e-12,
    );
    close(
        compound.pressure_friction::<Fast>(mu0, reference + two_psi),
        0.97 * mu0,
        1e-12,
    );
    close(
        compound.pressure_friction::<Fast>(mu0, reference - two_psi),
        1.03 * mu0,
        1e-12,
    );
    assert_eq!(
        compound.pressure_friction::<Fast>(mu0, reference + 100.0 * two_psi),
        0.0
    );
}

#[test]
fn hexic_patch_conserves_area_load_and_symmetry_for_equal_width_ribs() {
    let patch = ContactPatch::default();
    let footprint = patch.footprint::<Fast>(6000.0, 200_000.0, 0.355);
    assert_eq!(patch.nrows, 4);
    for nrows in [1, 2, 4, 7, 128] {
        let ribs = footprint.ribs(nrows, 6000.0);
        assert_eq!(ribs.len(), nrows);
        let mut total_area = 0.0;
        let mut total_load = 0.0;
        let mut first_moment = 0.0;
        for (rib, opposite) in ribs.iter().zip(ribs.iter().rev()) {
            close(rib.width, footprint.width / nrows as f64, 1e-12);
            close(rib.center, -opposite.center, 1e-12);
            close(rib.length, opposite.length, 1e-12);
            close(rib.normal_force, opposite.normal_force, 1e-12);
            assert!(rib.length > 0.0 && rib.normal_force > 0.0);
            total_area += rib.width * rib.length;
            total_load += rib.normal_force;
            first_moment += rib.center * rib.normal_force;
        }
        close(total_area, footprint.area, 2e-12);
        close(total_load, 6000.0, 1e-12);
        close(first_moment, 0.0, 1e-10);
        if nrows >= 4 {
            assert!(ribs[0].length < ribs[1].length);
            assert!(ribs[0].normal_force < ribs[1].normal_force);
        }
    }
}

#[test]
fn hexic_patch_width_and_length_follow_the_crown_and_membrane_area() {
    let mut previous_width = 0.0;
    let mut previous_length = 0.0;
    let patch = ContactPatch::default();
    let radius = 0.355; // [m] unloaded radius
    for load in [
        100.0, 500.0, 2000.0, 4000.0, 8000.0, 10_000.0, 12_000.0, 16_000.0, 100_000.0,
    ] {
        let footprint = patch.footprint::<Fast>(load, 200_000.0, radius);
        assert!(footprint.width >= previous_width && footprint.width <= 0.280);
        assert!(footprint.length > previous_length);
        previous_width = footprint.width;
        previous_length = footprint.length;
        // Integrate the continuous outline independently of the rib normalisation.
        let strips = 4096;
        let dy = footprint.width / f64::from(strips);
        let geometric_area: f64 = (0..strips)
            .map(|i| footprint.length_at((f64::from(i) + 0.5) * dy - 0.5 * footprint.width) * dy)
            .sum();
        assert!(
            (geometric_area / footprint.area - 1.0).abs() < 5e-4,
            "load {load}, geometric area {geometric_area}, membrane area {}",
            footprint.area
        );
        let y = 0.25 * footprint.width;
        let half_chord = 0.5 * footprint.length_at(y);
        close(
            half_chord * half_chord / (2.0 * radius) + patch.crown_drop::<Fast>(y),
            footprint.length * footprint.length / (8.0 * radius),
            1e-12,
        );
    }
    assert_eq!(previous_width, 0.280);
    let unloaded = patch.footprint::<Fast>(0.0, 200_000.0, radius);
    assert_eq!(
        (unloaded.area, unloaded.width, unloaded.length),
        (0.0, 0.0, 0.0)
    );
    assert!(unloaded.ribs(4, 0.0).is_empty());
    let low_pressure = patch.footprint::<Fast>(4000.0, 0.0, radius);
    assert!(low_pressure.length.is_finite() && low_pressure.width == 0.280);
}

#[test]
fn tread_crown_setup_is_even_and_rear_is_flatter() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{"belt_width":0.32,"tread_profile_c2":0.002,"tread_profile_c4":0.003,"tread_profile_c6":0.004}}}"#,
    ).unwrap();
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    let mut front = Tyre::new(Corner::FrontLeft);
    let mut rear = Tyre::new(Corner::RearLeft);
    front.parametrise(&mut bus, &configuration);
    rear.parametrise(&mut bus, &ConfigurationParser::new());
    let quarter_width = 0.08; // [m] u = 0.5 on the custom front tyre
    let expected = 0.002 / 4.0 + 0.003 / 16.0 + 0.004 / 64.0;
    close(
        front
            .contact_patch
            .crown_drop::<Fast>(quarter_width),
        expected,
        1e-12,
    );
    close(
        front
            .contact_patch
            .crown_drop::<Fast>(-quarter_width),
        expected,
        1e-12,
    );
    assert_eq!(
        front
            .contact_patch
            .footprint::<Fast>(100_000.0, 200_000.0, 0.355)
            .width,
        0.32
    );
    let front_default = ContactPatch::default();
    assert!(
        rear.contact_patch
            .crown_drop::<Fast>(0.75 * 0.380 / 2.0)
            < front_default.crown_drop::<Fast>(0.75 * 0.280 / 2.0)
    );
}

#[test]
#[allow(clippy::excessive_precision)] // Preserve the independent panel-average reference values.
fn multi_rib_forces_match_independent_treadsim_row_passages() {
    let mut patch = ContactPatch::default();
    patch.nrows = 3; // independent Octave reference fixture
    let compound = Compound {
        shear_modulus: 1_406_250.0,
        thickness: 0.1,
        mu_static: 1.0,
        friction_speed_coefficient: 0.03,
        ..Default::default()
    };
    let brush = BrushModel {
        tread_segments: 30,
        transition_fraction: 0.0, // Compare the original appendix switches.
        ..Default::default()
    };
    let result = brush.evaluate::<Fast>(
        TreadSimInput {
            normal_force: 3000.0,
            contact_patch_length: 0.2,
            contact_patch_width: 0.16,
            longitudinal_belt_velocity: -2.4,
            lateral_road_velocity: 1.5,
            rolling_speed: 30.0,
            wheel_angular_speed: 100.0,
            zero_speed_friction: 1.0,
            belt: BeltProfile {
                center: 0.015,
                slope: 0.012,
                curvature: -0.36,
                load_curvature: 0.0,
                bending: FourierBending::rigid(),
                effective_center: 0.012,
                longitudinal_strain: 0.0,
                longitudinal_belt: None,
                camber_longitudinal_factor: 0.8 * 0.03_f64.sin(),
            },
        },
        &BrushEnvironment {
            patch: &patch,
            compound: &compound,
            yaw_arm_reduction: 0.25,
            lateral_offset: 0.003,
        },
    );
    // Independently summed three appendix row passages with panel-average pressure. Their
    // equally-spaced centres are +/-width/3 and zero.
    close(result.f_x, 2145.82138734118598, 1e-10);
    close(result.f_y, -1393.73360476928246, 1e-10);
    close(result.m_z, -27.21741101032499, 1e-10);
    close(result.yaw_moment, -14.34248268627787, 1e-10);
}

#[test]
fn spin_reductions_default_to_half_and_accept_axis_specific_overrides() {
    let mut cfg = ConfigurationParser::new();
    let (tyre, _) = rig(0.0, 0.0, 4000.0, &cfg);
    close(tyre.structural.camber_radius_reduction, 0.5, 0.0);
    close(
        tyre.structural.camber_curvature_reduction,
        0.5,
        0.0,
    );

    cfg.set("tyres.fl.camber_curvature_reduction", 0.25);
    cfg.set("tyres.fl.camber_radius_reduction", 0.3);
    cfg.set("tyres.fl.eps_gamma_x", 0.8);
    let (tyre, _) = rig(0.0, 0.0, 4000.0, &cfg);
    close(tyre.structural.camber_radius_reduction, 0.8, 0.0);
    close(
        tyre.structural.camber_curvature_reduction,
        0.25,
        0.0,
    );

    cfg.set("tyres.fl.eps_gamma_y", 0.9);
    let (tyre, _) = rig(0.0, 0.0, 4000.0, &cfg);
    close(tyre.structural.camber_radius_reduction, 0.8, 0.0);
    close(
        tyre.structural.camber_curvature_reduction,
        0.9,
        0.0,
    );
}

#[test]
fn camber_drives_lateral_and_row_longitudinal_velocities_independently() {
    let evaluate = |gamma: f64, lateral_reduction: f64, longitudinal_reduction: f64| {
        let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &setup());
        tyre.structural.camber_curvature_reduction = lateral_reduction;
        tyre.structural.camber_radius_reduction = longitudinal_reduction;
        tyre.structural.camber_lateral_roll_factor = 0.0;
        bus.data_mut()
            .tyres
            .at_mut(Corner::FrontLeft)
            .camber = gamma;
        tyre.forces(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        (d.f_x_brush, d.f_y_brush, d.m_z_brush)
    };
    // Longitudinal row speeds cancel in net Fx but create an aligning moment.
    let longitudinal = evaluate(0.05, 1.0, 0.0);
    let mirrored = evaluate(-0.05, 1.0, 0.0);
    let no_camber = evaluate(0.05, 1.0, 1.0);
    assert!(longitudinal.0.abs() < 1e-8 && longitudinal.1.abs() < 1e-8);
    assert!(longitudinal.2.abs() > 1.0);
    close(longitudinal.2, -mirrored.2, 1e-10);
    assert!(no_camber.2.abs() < 1e-8);
    // Camber curvature alone generates lateral force from belt slope.
    let lateral = evaluate(0.05, 0.0, 1.0);
    assert!(lateral.1.abs() > 10.0);
    assert!(no_camber.1.abs() < 1e-8);
}

#[test]
fn nrows_setup_is_corner_specific() {
    let configuration =
        ConfigurationParser::from_json(r#"{"tyres":{"fl":{"nrows":1},"fr":{"nrows":5}}}"#).unwrap();
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    for (corner, expected) in [
        (Corner::FrontLeft, 1),
        (Corner::FrontRight, 5),
        (Corner::RearLeft, 4),
    ] {
        let mut tyre = Tyre::new(corner);
        tyre.parametrise(&mut bus, &configuration);
        assert_eq!(tyre.contact_patch.nrows, expected);
    }
}

#[test]
fn hexic_brush_matches_independent_passage_on_each_strip() {
    let (mut tyre, mut bus) = rig(0.04, 0.03, 6000.0, &setup());
    // Match the prescribed reference brush's constant storage modulus.
    tyre.compound.thermal.relaxed_ratio = 1.0;
    tyre.forces(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    let footprint = tyre
        .contact_patch
        .footprint::<Fast>(d.f_z, d.inflation_pressure, d.r);
    let mut rectangular = ContactPatch::default();
    rectangular.nrows = 1;
    let environment = BrushEnvironment {
        patch: &rectangular,
        compound: &tyre.compound,
        yaw_arm_reduction: 0.0,
        lateral_offset: 0.0,
    };
    let mut total = [0.0; 3];
    for rib in footprint.ribs(tyre.contact_patch.nrows, d.f_z) {
        let response = tyre.brush.evaluate::<Fast>(
            TreadSimInput {
                normal_force: rib.normal_force,
                contact_patch_length: rib.length,
                contact_patch_width: rib.width,
                longitudinal_belt_velocity: -d.sigma_x,
                lateral_road_velocity: d.v,
                wheel_angular_speed: d.omega,
                rolling_speed: d.omega * d.r,
                zero_speed_friction: tyre
                    .compound
                    .pressure_friction::<Fast>(d.mu_static, d.inflation_pressure),
                belt: BeltProfile {
                    center: rib.center,
                    slope: 0.0,
                    curvature: 0.0,
                    load_curvature: 0.0,
                    bending: FourierBending::rigid(),
                    effective_center: rib.center,
                    longitudinal_strain: 0.0,
                    longitudinal_belt: None,
                    camber_longitudinal_factor: 0.0,
                },
            },
            &environment,
        );
        total[0] += response.f_x;
        total[1] += response.f_y;
        total[2] += response.m_z;
    }
    for (actual, expected) in [d.f_x_brush, d.f_y_brush, d.m_z_brush]
        .into_iter()
        .zip(total)
    {
        close(actual, expected, 1e-11);
    }
}

#[test]
fn pressure_friction_is_used_in_the_composed_tyre() {
    // Disable the independent belt-speed friction reduction so this test
    // isolates the pressure law through the full brush composition.
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{
            "friction_speed_coefficient":0,
            "friction_pressure_sensitivity":0.000002175566065953252
        }}}"#,
    )
    .unwrap();
    let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &configuration);
    for (pressure, expected_factor) in [(200_000.0, 1.0), (200_000.0 + 2.0 * 6894.757293168, 0.97)] {
        bus.data_mut()
            .tyres
            .at_mut(Corner::FrontLeft)
            .inflation_pressure = pressure;
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        tyre.forces(&mut bus);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        close(d.mux, d.mu_static * expected_factor, 1e-10);
        close(d.muy, d.mu_static * expected_factor, 1e-10);
    }
}

#[test]
fn composed_pressure_is_conservative_and_uses_one_friction_penalty() {
    for panels in [1, 2, 30] {
        for exponent in [2.0_f64, 2.5, 4.0] {
            // Integrate the normalised point law independently for each panel.
            let panels_f64 = f64::from(panels);
            let primitive = |x: f64| x * (exponent + 1.0 - x.abs().powf(exponent)) / exponent;
            let shape_mean_squared = (0..panels)
                .map(|i| {
                    let lo = 2.0 * f64::from(i) / panels_f64 - 1.0;
                    let hi = 2.0 * f64::from(i + 1) / panels_f64 - 1.0;
                    ((primitive(hi) - primitive(lo)) / (hi - lo)).powi(2)
                })
                .sum::<f64>()
                / panels_f64;
            let mut configuration = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
            configuration.set("tyres.fl.nnodes_x", panels_f64);
            configuration.set(
                "tyres.fl.longitudinal_pressure_exponent",
                exponent,
            );
            configuration.set("tyres.fl.friction_speed_coefficient", 0.0);
            configuration.set("tyres.fl.friction_hot_ratio", 1.0);
            // Measure the pressure penalty at fixed friction temperature.
            configuration.set(
                "tyres.fl.thermal.contact_flash_grip_feedback",
                0.0,
            );
            configuration.set("tyres.fl.friction_pressure_sensitivity", 1e-5);
            configuration.set("tyres.fl.friction_contact_pressure_slope", -5e-7);
            let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &configuration);
            for rolling_speed in [20.0, 0.0, -20.0] {
                let d = &mut bus.data_mut().tyres.fl;
                d.camber = 3.0_f64.to_radians();
                d.u = rolling_speed;
                d.omega = rolling_speed / d.r;
                tyre.kinematics(&mut bus);
                tyre.contact_patch(&mut bus);
                tyre.forces(&mut bus);
                let d = &bus.data().tyres.fl;
                let ribs = tyre.contact_patch.midspan_pressure::<Fast>(d);
                close(
                    ribs.iter().map(|(r, _)| r.normal_force).sum(),
                    d.f_z,
                    1e-12,
                );
                let pressure_squared = ribs
                    .iter()
                    .map(|(r, _)| r.mean_contact_pressure().powi(2) * r.area() * shape_mean_squared)
                    .sum::<f64>();
                close(
                    d.friction_capacity,
                    d.mu_static * d.f_z - 5e-7 * pressure_squared,
                    1e-12,
                );
            }
        }
    }
}

#[test]
fn equilibrium_camber_thrust_stiffness_is_finite_and_symmetric() {
    let force = |gamma_deg: f64| {
        let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &setup());
        bus.data_mut()
            .tyres
            .at_mut(Corner::FrontLeft)
            .camber = gamma_deg.to_radians();
        let report = TyreEquilibriumSolver::default()
            .solve(&mut tyre, &mut bus)
            .unwrap();
        assert!(report
            .force_error
            .iter()
            .all(|error| error.abs() < 1e-3));
        bus.data().tyres.at(Corner::FrontLeft).f_y
    };
    let hfy = |step_deg: f64| (force(step_deg) - force(-step_deg)) / (2.0 * step_deg);
    let coarse = hfy(0.25); // [N/deg] central difference
    let fine = hfy(0.125); // [N/deg] central difference at half step
    assert!(coarse.is_finite() && coarse > 0.0);
    assert!(
        (coarse - fine).abs() < 0.05 * fine.abs(),
        "HFy coarse={coarse}, fine={fine}"
    );
    close(force(0.25), -force(-0.25), 1e-8);
}

#[test]
fn belt_calibration_and_standstill_speed_come_from_setup() {
    let configuration = ConfigurationParser::from_json(
        r#"{"tyres":{"fl":{
        "belt_E":100000000,"belt_thickness":0.005,"belt_width":0.3,
        "belt_axial_stiffness_factor":2,"belt_strain_factor":0.25,"standstill_speed":0.7,
        "sliding_seed_deformation":0.00002
    }}}"#,
    )
    .unwrap();
    let (mut tyre, mut bus) = rig(0.0, 0.0, 4000.0, &configuration);
    close(
        tyre.brush.sliding_seed_deformation,
        0.00002,
        1e-12,
    );
    let ea = 2.0 * 1e8 * 0.005 * 0.3; // [N] calibrated axial rigidity
    close(tyre.structural.belt_axial_rigidity(), ea, 1e-12);
    let profile = tyre.structural.treadsim_belt::<Fast>(BeltInput {
        lateral_deflection: 0.0,
        lateral_stiffness: 50_000.0,
        belt_tension: 0.0,
        torsional_deflection: 0.0,
        lateral_force: 0.0,
        longitudinal_force: 1000.0,
        camber: 0.0,
        radius: 0.35,
        half_length: 0.1,
        half_width: 0.15,
    });
    close(
        profile.longitudinal_strain,
        0.25 * 1000.0 / ea,
        1e-12,
    );
    bus.data_mut().tyres.fl.u = 0.0;
    tyre.kinematics(&mut bus);
    close(bus.data().tyres.fl.u_safe, 0.7, 1e-12);
}

#[test]
fn main_setup_builds_all_four_tyres_from_matching_materials_and_axle_geometry() {
    let config = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
    let mut bus = Bus::new::<Fast>(VehicleBus::default());
    let mut shoulder_drops = [0.0; 2];
    let mut common_station_drops = [0.0; 2];
    for (index, corner) in Corner::EACH.into_iter().enumerate() {
        let read = |field| {
            config.get(
                &format!("tyres.{}.{field}", corner.name()),
                f64::NAN,
            )
        };
        for key in [
            "construction.belt.angle_deg",
            "construction.belt.ply_thickness",
            "construction.belt.fibre_e",
            "construction.belt.fibre_volume_fraction",
            "construction.belt.g12",
            "construction.belt.bending_rigidity_factor",
            "construction.casing.e1",
            "construction.casing.angle_deg",
            "compound_shear_modulus",
            "compound_thickness",
            "mu_static",
            "friction_contact_pressure_slope",
            "thermal.belt.loss_tangent",
        ] {
            close(
                read(key),
                config.get(&format!("tyres.fl.{key}"), f64::NAN),
                1e-12,
            );
        }
        for key in [
            "r",
            "m",
            "j",
            "belt_width",
            "belt_E",
            "k_lateral",
            "k_longitudinal",
            "tread_profile_c2",
            "thermal.gas_volume",
            "b_x",
            "b_y",
        ] {
            assert!(
                read(key).is_nan(),
                "obsolete {key} in {}",
                corner.name()
            );
        }
        assert_eq!(read("use_belt_width_warp"), 1.0);
        let mut tyre = Tyre::new(corner);
        tyre.parametrise(&mut bus, &config);
        let section = tyre.natural_section().unwrap();
        assert_eq!(tyre.contact_patch.nrows, 8);
        close(
            section.belt_width,
            if corner.is_front() { 0.280 } else { 0.375 },
            3e-5,
        );
        close(
            tyre.structural.belt_width,
            section.belt_width,
            1e-12,
        );
        let drop = section.inflated[0][0] - section.inflated[section.shoulder_index][0];
        let common_drop = tyre.contact_patch.crown_drop::<Fast>(0.100);
        if corner.is_left() {
            shoulder_drops[index / 2] = drop;
            common_station_drops[index / 2] = common_drop;
        } else {
            close(drop, shoulder_drops[index / 2], 1e-12);
            close(
                common_drop,
                common_station_drops[index / 2],
                1e-12,
            );
        }
    }
    // Compare crown drop at the same axial station within both treads.
    assert!(common_station_drops[1] < common_station_drops[0]);
}
