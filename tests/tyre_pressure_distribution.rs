use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{ContactModel, NaturalShape, Tyre},
};

type Fast = Passive<f64>;
type Ad = Tangent<f64, 3>;
const PSI: f64 = 6894.757293168;

fn rig<M: ModelType<Scalar = f64>>(corner: Corner, roll: bool) -> (Tyre<NaturalShape>, Bus<VehicleBus<M>>) {
    rig_with_rows(corner, roll, 8)
}

fn rig_with_rows<M: ModelType<Scalar = f64>>(
    corner: Corner,
    roll: bool,
    rows: usize,
) -> (Tyre<NaturalShape>, Bus<VehicleBus<M>>) {
    configured_rig(corner, roll, rows, false)
}

fn configured_rig<M: ModelType<Scalar = f64>>(
    corner: Corner,
    roll: bool,
    rows: usize,
    clt: bool,
) -> (Tyre<NaturalShape>, Bus<VehicleBus<M>>) {
    let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
    let prefix = format!("tyres.{}", corner.name());
    setup.set(
        &format!("{prefix}.use_coupled_shell_contact"),
        f64::from(!clt),
    );
    setup.set(
        &format!("{prefix}.use_clt_bending_patch"),
        f64::from(clt),
    );
    setup.set(&format!("{prefix}.nrows"), rows as f64);
    setup.set(
        &format!("{prefix}.use_shell_contact_roll"),
        if roll { 1.0 } else { 0.0 },
    );
    let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
    let mut bus = Bus::new::<M>(VehicleBus::default());
    tyre.parametrise(&mut bus, &setup);
    (tyre, bus)
}

#[test]
fn coupled_contact_carries_the_load_and_mirrors_camber() {
    for corner in [Corner::FrontLeft, Corner::RearLeft] {
        let (tyre, mut bus) = rig::<Fast>(corner, false);
        let d = bus.data_mut().tyres.at_mut(corner);
        d.f_z = 0.0;
        assert!(tyre
            .contact_patch
            .evaluate::<Fast>(d, true)
            .unwrap()
            .ribs
            .is_empty());
        for fz in [50.0, 500.0, 5000.0, 8000.0] {
            let mut centre = 0.0;
            let mut area = 0.0;
            for camber in [3.0_f64, -3.0, 0.0] {
                d.f_z = fz;
                d.camber = camber.to_radians();
                let height = d.r_loaded;
                let patch = tyre
                    .contact_patch
                    .evaluate::<Fast>(d, true)
                    .unwrap();
                tyre.contact_patch
                    .pressure_centre::<Fast>(d, &patch);
                assert_eq!(d.r_loaded, height);
                assert_eq!(d.f_z, fz);
                assert!(
                    (patch
                        .ribs
                        .iter()
                        .map(|r| r.normal_force)
                        .sum::<f64>()
                        - fz)
                        .abs()
                        < 1e-7
                );
                assert!(
                    (patch.ribs.iter().map(|r| r.area()).sum::<f64>() - d.contact_patch_area).abs() < 1e-12
                );
                assert!(fz / d.contact_patch_area >= d.inflation_pressure);
                match camber {
                    0.0 => assert!(d.contact_patch_pressure_centre.abs() < 1e-10),
                    3.0 => {
                        centre = d.contact_patch_pressure_centre;
                        area = d.contact_patch_area;
                    }
                    _ => {
                        assert!((d.contact_patch_pressure_centre + centre).abs() < 1e-10);
                        assert!((d.contact_patch_area - area).abs() < 1e-10);
                    }
                }
                for (i, rib) in patch.ribs.iter().enumerate() {
                    let ds = rib.length / 1000.0;
                    let mut force = 0.0;
                    for j in 0..1000 {
                        let x = (j as f64 + 0.5) * ds - 0.5 * rib.length;
                        let p = patch.resolved_pressure(i, x).unwrap();
                        assert!(p >= 0.0);
                        force += p * ds * rib.width;
                    }
                    assert!((force - rib.normal_force).abs() < 1e-4 * rib.normal_force + 1e-7);
                }
            }
        }
    }
}

#[test]
fn clt_contact_closes_load_and_mirrors_the_pressure_shift() {
    for corner in [Corner::FrontLeft, Corner::RearLeft] {
        let (tyre, mut bus) = configured_rig::<Fast>(corner, false, 8, true);
        let d = bus.data_mut().tyres.at_mut(corner);
        d.omega = 80.0;
        for force in [50.0, 500.0, 4000.0, 8000.0] {
            d.f_z = force;
            let mut points = Vec::new();
            for degrees in [3.0_f64, -3.0, 0.0] {
                d.camber = degrees.to_radians();
                let patch = tyre
                    .contact_patch
                    .evaluate::<Fast>(d, true)
                    .unwrap();
                let sum = patch
                    .ribs
                    .iter()
                    .map(|row| row.normal_force)
                    .sum::<f64>();
                assert!((sum - force).abs() < 1e-8);
                assert!(force / d.contact_patch_area >= d.inflation_pressure);
                let centroid = patch
                    .ribs
                    .iter()
                    .map(|row| row.normal_force * row.center)
                    .sum::<f64>()
                    / force;
                points.push(centroid);
                assert!(patch
                    .ribs
                    .iter()
                    .all(|row| row.mean_contact_pressure() > 0.0));
            }
            assert!(points[0] < 0.0);
            assert!((points[0] + points[1]).abs() < 1e-10);
            assert!(points[2].abs() < 1e-10);
        }
    }
}

#[test]
fn moving_brush_rows_have_equal_width_and_conserve_load() {
    let corner = Corner::RearLeft;
    let mut geometry: Option<(f64, f64)> = None;
    for count in [5, 13] {
        let (tyre, mut bus) = rig_with_rows::<Fast>(corner, false, count);
        let d = bus.data_mut().tyres.at_mut(corner);
        d.f_z = 7100.0;
        d.camber = 3.0_f64.to_radians();
        let patch = tyre
            .contact_patch
            .evaluate::<Fast>(d, true)
            .unwrap();
        assert_eq!(patch.ribs.len(), count);
        if let Some((width, area)) = geometry {
            assert!((width - d.contact_patch_width).abs() < 1e-12);
            assert!((area - d.contact_patch_area).abs() < 1e-12);
        }
        geometry = Some((d.contact_patch_width, d.contact_patch_area));
        for pair in patch.ribs.windows(2) {
            assert_eq!(pair[0].width, pair[1].width);
            assert!((pair[1].center - pair[0].center - pair[0].width * d.camber.cos()).abs() < 1e-12);
        }

        let normal_force = patch
            .ribs
            .iter()
            .map(|row| row.normal_force)
            .sum::<f64>();
        assert!((normal_force - d.f_z).abs() < 1e-8);
        for (i, row) in patch.ribs.iter().enumerate() {
            let edge = 0.5 * row.length;
            assert_eq!(patch.resolved_pressure(i, edge), Some(0.0));
            assert_eq!(patch.resolved_pressure(i, -edge), Some(0.0));
            // The normal force is the integral of the pressure seen by the brush.
            let count = 1000;
            let step = row.length / count as f64;
            let force = (0..count)
                .map(|j| {
                    patch
                        .resolved_pressure(i, (j as f64 + 0.5) * step - edge)
                        .unwrap()
                })
                .sum::<f64>()
                * step
                * row.width;
            assert!((force - row.normal_force).abs() < 1e-5 * row.normal_force + 1e-8);
        }
    }
}

#[test]
fn load_camber_and_inflation_tangents_match_finite_differences() {
    let corner = Corner::FrontLeft;
    let (tyre, mut bus) = rig::<Ad>(corner, false);
    let mut evaluate = |[force, angle, inflation]: [f64; 3]| {
        let d = bus.data_mut().tyres.at_mut(corner);
        d.omega = Ad::c(107.0);
        d.f_z = Ad::c(force);
        d.camber = Ad::c(angle);
        d.inflation_pressure = Ad::c(inflation);
        Ad::seed(&mut d.f_z, 0);
        Ad::seed(&mut d.camber, 1);
        Ad::seed(&mut d.inflation_pressure, 2);
        let patch = tyre
            .contact_patch
            .evaluate::<Ad>(d, true)
            .unwrap();
        tyre.contact_patch
            .pressure_centre::<Ad>(d, &patch);
        [
            d.contact_patch_area,
            d.contact_patch_length,
            d.contact_patch_pressure_centre,
            patch.ribs[2].normal_force,
            patch.resolved_pressure(2, Ad::c(0.001)).unwrap(),
        ]
    };
    let input = [6410.0, 2.1_f64.to_radians(), 24.4 * PSI];
    let base = evaluate(input);
    for (i, step) in [0.05, 1e-6, 1.0].into_iter().enumerate() {
        let (mut lo, mut hi) = (input, input);
        lo[i] -= step;
        hi[i] += step;
        let a = evaluate(lo);
        let b = evaluate(hi);
        for (j, value) in base.iter().enumerate() {
            let finite = (Ad::value(b[j]) - Ad::value(a[j])) / (2.0 * step);
            let tangent = Ad::derivative(*value, i);
            assert!(
                (finite - tangent).abs() < 2e-5 * finite.abs().max(0.01),
                "output {j}, input {i}: AD={tangent} FD={finite}"
            );
        }
    }
}

#[test]
fn solved_pressure_reaches_the_rolling_brush_with_shear_roll_enabled() {
    let (mut tyre, mut bus) = rig::<Fast>(Corner::FrontLeft, true);
    let d = &mut bus.data_mut().tyres.fl;
    d.f_z = 6100.0;
    d.r_loaded = 0.327;
    d.u = 28.0;
    d.omega = d.u / d.r;
    d.v = 1.0;
    d.camber = 3.0_f64.to_radians();
    d.dy = -0.002;
    tyre.kinematics(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    tyre.forces(&mut bus);
    let d = &bus.data().tyres.fl;
    assert_eq!(d.f_z, 6100.0);
    assert_eq!(d.r_loaded, 0.327);
    assert!(d.f_y_brush < 0.0);
    assert!(d.contact_patch_shear_roll.abs() > 1e-7);
    assert!(d.friction_capacity.is_finite() && d.friction_capacity > 0.0);
}

#[test]
fn moving_brush_force_tangents_match_finite_differences() {
    check_force_tangents(false);
    check_force_tangents(true);
}

fn check_force_tangents(clt: bool) {
    let corner = Corner::FrontLeft;
    let (mut tyre, mut bus) = configured_rig::<Ad>(corner, true, 8, clt);
    let mut evaluate = |input: [f64; 3]| {
        let d = bus.data_mut().tyres.at_mut(corner);
        d.f_z = Ad::c(input[0]);
        d.v = Ad::c(input[1]);
        d.dy = Ad::c(input[2]);
        Ad::seed(&mut d.f_z, 0);
        Ad::seed(&mut d.v, 1);
        Ad::seed(&mut d.dy, 2);
        d.dx = Ad::c(0.0004);
        d.dtheta = Ad::c(0.001);
        d.r_loaded = Ad::c(0.327);
        d.u = Ad::c(28.0);
        d.omega = d.u / d.r;
        d.camber = Ad::c(2.1_f64.to_radians());
        tyre.kinematics(&mut bus);
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        tyre.forces(&mut bus);
        let d = bus.data().tyres.at(corner);
        [d.f_y_brush, d.m_z_brush]
    };
    let input = [6410.0, 0.82, -0.0023];
    let tangent = evaluate(input);
    for (i, step) in [0.02, 1e-6, 1e-8].into_iter().enumerate() {
        let mut lo = input;
        let mut hi = input;
        lo[i] -= step;
        hi[i] += step;
        let a = evaluate(lo);
        let b = evaluate(hi);
        for (j, value) in tangent.iter().enumerate() {
            let finite = (Ad::value(b[j]) - Ad::value(a[j])) / (2.0 * step);
            let derivative = Ad::derivative(*value, i);
            assert!(
                (finite - derivative).abs() < 2e-5 * finite.abs().max(0.01),
                "output {j}, input {i}: AD={derivative} FD={finite}"
            );
        }
    }
}

#[test]
fn uniform_membrane_pressure_preserves_footprint_and_load_with_shell_mechanics() {
    for corner in [Corner::FrontLeft, Corner::RearLeft] {
        let mut setup = ConfigurationParser::from_json(include_str!(
            "../examples/shell_flattening_smoothness_setup.json"
        ))
        .unwrap();
        let mut projected = Tyre::<NaturalShape>::at_corner(corner);
        let mut projected_bus = Bus::new::<Fast>(VehicleBus::default());
        projected.parametrise(&mut projected_bus, &setup);
        setup.set(
            &format!(
                "tyres.{}.use_uniform_membrane_pressure",
                corner.name()
            ),
            1.0,
        );
        let mut membrane = Tyre::<NaturalShape>::at_corner(corner);
        let mut membrane_bus = Bus::new::<Fast>(VehicleBus::default());
        membrane.parametrise(&mut membrane_bus, &setup);
        for fz in [2000.0, 5000.0, 8000.0, 10360.0] {
            for gamma in [0.0_f64, 3.0, -3.0] {
                for bus in [&mut projected_bus, &mut membrane_bus] {
                    let d = bus.data_mut().tyres.at_mut(corner);
                    d.f_z = fz;
                    d.camber = gamma.to_radians();
                    d.u = 28.0;
                    d.omega = d.u / d.r;
                    d.r_loaded = d.r - fz / d.k_z;
                }
                projected.kinematics(&mut projected_bus);
                membrane.kinematics(&mut membrane_bus);
                projected.contact_patch(&mut projected_bus);
                membrane.contact_patch(&mut membrane_bus);
                let a = projected_bus.data().tyres.at(corner);
                let b = membrane_bus.data().tyres.at(corner);
                assert_eq!(a.contact_patch_area, b.contact_patch_area);
                assert_eq!(a.contact_patch_width, b.contact_patch_width);
                assert_eq!(a.contact_patch_length, b.contact_patch_length);
                let passage = membrane.contact_patch.passage::<Fast>(b);
                let mean = fz / b.contact_patch_area;
                assert!(
                    (passage
                        .ribs
                        .iter()
                        .map(|r| r.normal_force)
                        .sum::<f64>()
                        - fz)
                        .abs()
                        < 1e-7
                );
                assert!(passage
                    .ribs
                    .iter()
                    .all(|r| (r.mean_contact_pressure() - mean).abs() < 1e-6));
                membrane.compound(&mut membrane_bus);
                let panels = membrane.contact_stresses(&mut membrane_bus);
                let b = membrane_bus.data().tyres.at(corner);
                assert_eq!(panels.len(), 16 * 16);
                let force = panels
                    .iter()
                    .map(|p| p.pressure * p.length * p.width)
                    .sum::<f64>();
                assert!((force - fz).abs() < 1e-7);
                assert!(panels.iter().any(|p| p.flattening_x.abs() > 1e-8));
                assert!(panels.iter().any(|p| p.flattening_y.abs() > 1e-8));
                // Panel means at equal x/a are identical across the width.
                // The central two panels of a quartic law are nearly 1.25*p.
                let mean = fz / b.contact_patch_area;
                let peak = panels
                    .iter()
                    .map(|p| p.pressure)
                    .fold(0.0_f64, f64::max);
                assert!(peak > 1.24 * mean && peak <= 1.25 * mean);
            }
        }
    }
}
