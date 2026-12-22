//! Local derivatives of the composed tyre, away from stick/slip boundaries.
//!
//! Agreement at these points does not imply smoothness at switching surfaces,
//! standstill or lift-off, nor differentiation through the equilibrium solver.

use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{BeltInput, ContactPatch, StructuralModel, Tyre};

type Fast = Passive<f64>;
type Diff = Tangent<f64, 8>;

#[test]
fn hexic_footprint_and_rib_jacobians_match_finite_differences() {
    let patch = ContactPatch::default();
    fn geometry<M: ModelType>(patch: &ContactPatch, input: [M::Value; 3]) -> [M::Value; 6] {
        let [load, pressure, radius] = input;
        let footprint = patch.footprint::<M>(load, pressure, radius);
        let ribs = footprint.ribs(4, load);
        [
            footprint.area,
            footprint.width,
            footprint.length,
            ribs[0].length,
            ribs[0].normal_force,
            ribs[1].normal_force,
        ]
    }
    for load in [1.0, 2000.0, 8000.0, 10_400.0, 11_000.0, 14_000.0, 50_000.0] {
        let values = [load, 200_000.0, 0.355];
        let mut active = values.map(Diff::c);
        for (direction, value) in active.iter_mut().enumerate() {
            Diff::seed(value, direction);
        }
        let outputs = geometry::<Diff>(&patch, active);
        for direction in 0..3 {
            let step = values[direction].abs() * 1.0e-6;
            let mut plus = values;
            let mut minus = values;
            plus[direction] += step;
            minus[direction] -= step;
            let upper = geometry::<Fast>(&patch, plus);
            let lower = geometry::<Fast>(&patch, minus);
            for (row, value) in outputs.iter().enumerate() {
                let expected = (upper[row] - lower[row]) / (2.0 * step);
                let actual = Diff::derivative(*value, direction);
                let scale = actual.abs().max(expected.abs()).max(1e-5);
                assert!(
                    actual.is_finite() && (actual - expected).abs() < 1e-5 * scale,
                    "load={load}, output={row}, input={direction}: AD={actual}, FD={expected}"
                );
            }
        }
    }
}

// Inputs: forward/lateral velocities [m/s], wheel angular speed [rad/s], vertical
// compression [m], longitudinal/lateral deflection [m], yaw deflection [rad],
// inflation pressure [Pa].
const INPUT_NAMES: [&str; 8] = [
    "u",
    "v",
    "omega",
    "compression",
    "dx",
    "dy",
    "dtheta",
    "inflation_pressure",
];
const OUTPUT_NAMES: [&str; 11] = [
    "f_x_brush",
    "f_y_brush",
    "m_z_brush",
    "dx_dot",
    "dy_dot",
    "dtheta_dot",
    "f_z",
    "contact_patch_length",
    "f_x",
    "f_y",
    "m_z",
];

#[test]
fn ring_position_slope_and_curvature_differentiate_through_runtime_inputs() {
    fn profile<M: ModelType<Scalar = f64>>(x: [M::Value; 5]) -> [M::Value; 3] {
        let [stiffness, tension, radius, force, station] = x;
        let belt = StructuralModel::default().treadsim_belt::<M>(BeltInput {
            lateral_deflection: M::c(0.01),
            lateral_stiffness: stiffness,
            belt_tension: tension,
            torsional_deflection: M::c(0.0),
            lateral_force: force,
            longitudinal_force: M::c(0.0),
            camber: M::c(0.0),
            radius,
            half_length: M::c(0.1),
            half_width: M::c(0.1),
        });
        [
            belt.position(station),
            belt.slope_at(station),
            belt.load_curvature,
        ]
    }

    for tension in [2_000.0, 20_000.0, 80_000.0] {
        let values = [70_000.0, tension, 0.3, 1000.0, 0.081];
        let mut active = values.map(Diff::c);
        for (axis, value) in active.iter_mut().enumerate() {
            Diff::seed(value, axis);
        }
        let out = profile::<Diff>(active);
        for axis in 0..values.len() {
            let step = values[axis] * 1.0e-5;
            let mut plus = values;
            let mut minus = values;
            plus[axis] += step;
            minus[axis] -= step;
            let upper = profile::<Fast>(plus);
            let lower = profile::<Fast>(minus);
            for i in 0..out.len() {
                let expected = (upper[i] - lower[i]) / (2.0 * step);
                let actual = Diff::derivative(out[i], axis);
                let scale = expected.abs().max(1e-8);
                assert!(
                    actual.is_finite() && (actual - expected).abs() < 1e-5 * scale,
                    "tension={tension}, output={i}, input={axis}, AD={actual}, FD={expected}"
                );
            }
        }
    }
}

fn evaluate<M: ModelType<Scalar = f64>>(x: [M::Value; 8]) -> [M::Value; 11] {
    evaluate_camber::<M>(x, M::c(0.0))
}

fn evaluate_camber<M: ModelType<Scalar = f64>>(x: [M::Value; 8], camber: M::Value) -> [M::Value; 11] {
    evaluate_patch::<M>(x, camber, false)
}

fn evaluate_patch<M: ModelType<Scalar = f64>>(
    x: [M::Value; 8],
    camber: M::Value,
    ring: bool,
) -> [M::Value; 11] {
    let mut tyre = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<M>(VehicleBus::<M>::default());
    let mut setup = ConfigurationParser::from_json(include_str!("reference/legacy_tyre_setup.json")).unwrap();
    if ring {
        setup.set("tyres.fl.use_tensioned_ring_patch", 1.0);
        setup.set("tyres.fl.nrows", 8.0);
    }
    tyre.parametrise(&mut bus, &setup);
    let data = bus.data_mut();
    data.chassis.u = x[0];
    let d = data.tyres.at_mut(Corner::FrontLeft);
    d.u = x[0];
    d.v = x[1];
    d.omega = x[2];
    d.r_loaded = d.r - x[3];
    d.dx = x[4];
    d.dy = x[5];
    d.dtheta = x[6];
    d.inflation_pressure = x[7];
    d.camber = camber;
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    tyre.forces(&mut bus);
    tyre.dynamics(&mut bus);
    let d = bus.data().tyres.at(Corner::FrontLeft);
    [
        d.f_x_brush,
        d.f_y_brush,
        d.m_z_brush,
        d.dx_dot,
        d.dy_dot,
        d.dtheta_dot,
        d.f_z,
        d.contact_patch_length,
        d.f_x,
        d.f_y,
        d.m_z,
    ]
}

#[test]
fn tyre_local_jacobian_matches_central_differences() {
    // Forward rolling, positive load and diverse slip/deflection states. These
    // are pointwise checks: the hard TreadSim switches are intentionally not
    // claimed to be differentiable at their boundaries.
    let cases = [
        [20.0, 0.4, 1.03, 0.020, 0.001, -0.006, 0.0005, 200_000.0],
        [30.0, 2.7, 1.00, 0.025, 0.000, -0.020, 0.0010, 200_000.0],
        [25.0, -1.5, 0.96, 0.015, -0.002, 0.004, -0.0007, 200_000.0],
        [40.0, -0.6, 1.08, 0.030, 0.003, 0.012, 0.0012, 200_000.0],
        [20.0, 0.6, 1.00, 0.020, 0.000, 0.000, 0.0000, 200_000.0],
        [20.0, 0.0, 1.05, 0.020, 0.000, 0.000, 0.0000, 200_000.0],
    ];
    for (case, mut x) in cases.into_iter().enumerate() {
        // Convert the convenient rolling-speed multiples into independent omega inputs.
        x[2] = x[2] * x[0] / 0.355;
        let mut seeded = x.map(Diff::c);
        for (direction, value) in seeded.iter_mut().enumerate() {
            Diff::seed(value, direction);
        }
        let active = evaluate::<Diff>(seeded);
        for col in 0..x.len() {
            let h = 1.0e-7 * x[col].abs().max(1.0);
            let mut plus = x;
            let mut minus = x;
            plus[col] += h;
            minus[col] -= h;
            let y_plus = evaluate::<Fast>(plus);
            let y_minus = evaluate::<Fast>(minus);
            for row in 0..active.len() {
                let automatic = Diff::derivative(active[row], col);
                let finite_difference = (y_plus[row] - y_minus[row]) / (2.0 * h);
                let scale = automatic
                    .abs()
                    .max(finite_difference.abs())
                    .max(1.0);
                assert!(automatic.is_finite() && finite_difference.is_finite());
                assert!(
                    (automatic - finite_difference).abs() <= 3.0e-5 * scale,
                    "case {case}, d({})/d({}): AD={automatic}, finite difference={finite_difference}",
                    OUTPUT_NAMES[row],
                    INPUT_NAMES[col]
                );
            }
        }
        // Analytic carcass stiffness and a nonzero brush sensitivity keep this
        // test meaningful even if both comparison paths are changed together.
        let setup = ConfigurationParser::from_json(include_str!("reference/legacy_tyre_setup.json")).unwrap();
        let k_long = setup.get("tyres.fl.k_longitudinal", 100_000.0)
            + x[7] * setup.get("tyres.fl.k_longitudinal_pressure_slope", 0.0);
        let k_lat = setup.get("tyres.fl.k_lateral", 50_000.0)
            + x[7] * setup.get("tyres.fl.k_lateral_pressure_slope", 0.0);
        let width = setup.get("tyres.fl.belt_width", 0.28);
        let thickness = setup.get("tyres.fl.belt_thickness", 0.001);
        let modulus = setup.get("tyres.fl.belt_E", 2.0e8);
        let density = setup.get("tyres.fl.belt_density", 1200.0);
        let radius = setup.get("tyres.fl.r", 0.355);
        let rigidity = modulus * thickness * width.powi(3) / 12.0;
        let lambda = (k_lat / (8.0 * rigidity)).cbrt();
        let tension = x[7] * radius * width + density * width * thickness * (x[2] * radius).powi(2);
        let foundation = 0.5 * k_lat * lambda;
        let circumference = std::f64::consts::TAU * radius;
        let mut compliance = 1.0 / (circumference * foundation);
        for n in 1..=24 {
            let k = n as f64 / radius;
            compliance += 2.0 / (circumference * (foundation + tension * k.powi(2) + rigidity * k.powi(4)));
        }
        let k_effective = 1.0 / compliance;
        assert!((Diff::derivative(active[8], 4) - k_long).abs() < 1e-6);
        assert!((Diff::derivative(active[9], 5) - k_effective).abs() < 1e-6);
        assert!(Diff::derivative(active[1], 1).abs() > 1.0);
    }
}

#[test]
fn tyre_ad_evaluates_finitely_at_zero_load_and_standstill() {
    // This checks numerical finiteness only, not differentiability at the
    // branch boundaries or the validity of a standstill contact model.
    for x in [
        [0.0, 0.0, 0.0, 0.020, 0.0, 0.0, 0.0, 200_000.0],
        [20.0, 0.4, 1.0, 0.000, 0.0, 0.0, 0.0, 200_000.0],
    ] {
        let mut seeded = x.map(Diff::c);
        for (direction, value) in seeded.iter_mut().enumerate() {
            Diff::seed(value, direction);
        }
        for (row, output) in evaluate::<Diff>(seeded).into_iter().enumerate() {
            assert!(
                Diff::value(output).is_finite(),
                "{} value",
                OUTPUT_NAMES[row]
            );
            for (col, input_name) in INPUT_NAMES.iter().enumerate().take(x.len()) {
                assert!(
                    Diff::derivative(output, col).is_finite(),
                    "d({})/d({})",
                    OUTPUT_NAMES[row],
                    input_name
                );
            }
        }
    }
}

#[test]
fn multi_rib_camber_derivatives_match_central_differences() {
    let x = [
        30.0,
        0.7,
        30.0 * 1.02 / 0.355,
        0.020,
        0.001,
        -0.003,
        0.0004,
        200_000.0,
    ];
    for gamma in [-0.06, -0.02, 0.02, 0.06] {
        let mut active_gamma = Diff::c(gamma);
        Diff::seed(&mut active_gamma, 0);
        let active = evaluate_camber::<Diff>(x.map(Diff::c), active_gamma);
        let h = 1.0e-7; // [rad] finite-difference step
        let plus = evaluate_camber::<Fast>(x, gamma + h);
        let minus = evaluate_camber::<Fast>(x, gamma - h);
        for row in 0..active.len() {
            let automatic = Diff::derivative(active[row], 0);
            let finite_difference = (plus[row] - minus[row]) / (2.0 * h);
            let scale = automatic
                .abs()
                .max(finite_difference.abs())
                .max(1.0);
            assert!(automatic.is_finite() && finite_difference.is_finite());
            assert!(
                (automatic - finite_difference).abs() <= 3.0e-5 * scale,
                "gamma={gamma}, d({})/dgamma: AD={automatic}, finite difference={finite_difference}",
                OUTPUT_NAMES[row]
            );
        }
        assert!(Diff::derivative(active[1], 0).abs() > 1.0);
    }
}

#[test]
fn tensioned_ring_composed_brush_derivatives_match_finite_differences() {
    let x = [30.0, 0.30, 30.1 / 0.355, 0.022, 0.001, -0.003, 0.0002, 172_369.0];
    let camber = 3.0_f64.to_radians();
    let mut seeded = x.map(Diff::c);
    for (i, value) in seeded.iter_mut().enumerate() {
        Diff::seed(value, i);
    }
    let outputs = evaluate_patch::<Diff>(seeded, Diff::c(camber), true);
    for var in 0..x.len() {
        let mut lo = x;
        let mut hi = x;
        let dx = x[var].abs().max(0.01) * 1e-6;
        lo[var] -= dx;
        hi[var] += dx;
        let a = evaluate_patch::<Fast>(lo, camber, true);
        let b = evaluate_patch::<Fast>(hi, camber, true);
        for (index, value) in outputs.iter().enumerate() {
            let ad = Diff::derivative(*value, var);
            let fd = (b[index] - a[index]) / (2. * dx);
            assert!(
                ad.is_finite() && (ad - fd).abs() < 2e-4 * fd.abs().max(1.),
                "output={}, input={}, AD={ad}, FD={fd}",
                OUTPUT_NAMES[index],
                INPUT_NAMES[var]
            );
        }
    }
}
