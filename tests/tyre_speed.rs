//! Pressure and brush checks at runtime with the construction-based tyre.

use fabrica::{Bus, ConfigurationParser, ModelType, Passive, SubModel, Tangent};
use pneumos::pneumos::{Forma, Pneumos};
use pneumos::{Corner, VehicleBus};

type Fast = Passive<f64>;
type Ad = Tangent<f64, 4>;

struct Rig<M: ModelType<Scalar = f64>> {
    tyre: Pneumos<Forma>,
    bus: Bus<VehicleBus<M>>,
}

impl<M: ModelType<Scalar = f64>> Rig<M> {
    fn new(modes: f64, adaptive: Option<usize>) -> Self {
        Self::with_contact_resolution(modes, adaptive, None, None)
    }

    fn with_contact_resolution(
        modes: f64,
        adaptive: Option<usize>,
        tolerance: Option<(f64, f64)>,
        roll_modes: Option<f64>,
    ) -> Self {
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
        setup.set("tyres.fl.shell_projection_modes", modes);
        setup.set(
            "tyres.fl.shell_roll_modes",
            roll_modes.unwrap_or(modes),
        );
        let (load, edge) = tolerance.unwrap_or((1e-14, 1e-13));
        setup.set("tyres.fl.footprint_load_relative_tolerance", load);
        setup.set("tyres.fl.footprint_edge_tolerance_m", edge);
        setup.set("tyres.fl.nnodes_x", adaptive.unwrap_or(30) as f64);
        setup.set(
            "tyres.fl.brush_adaptive_mesh",
            if adaptive.is_some() { 1.0 } else { 0.0 },
        );
        let mut tyre = Pneumos::at_corner(Corner::FrontLeft);
        let mut bus = Bus::new::<M>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        Self { tyre, bus }
    }

    fn eval(
        &mut self,
        [compression, lateral, camber, inflation]: [M::Value; 4],
        speed: f64,
        slip: f64,
    ) -> [M::Value; 7] {
        let data = self.bus.data_mut();
        data.chassis.u = M::c(speed);
        data.world.ambient_temperature = M::c(300.0);
        data.world.ground_temperature = M::c(300.0);
        let tyre = &mut data.tyres.fl;
        tyre.u = M::c(speed);
        tyre.v = lateral;
        tyre.omega = M::c(speed * (1.0 + slip)) / tyre.r;
        tyre.r_loaded = tyre.r - compression;
        tyre.camber = camber;
        tyre.inflation_pressure = inflation;
        tyre.dy = M::c(-0.001);
        tyre.dtheta = M::c(0.0002);
        self.tyre.evaluate(&mut self.bus);
        let tyre = &self.bus.data().tyres.fl;
        [
            tyre.f_x_brush,
            tyre.f_y_brush,
            tyre.m_z_brush,
            tyre.f_z,
            tyre.contact_patch_area,
            tyre.thermal.contact_peak_temperature_rise,
            tyre.contact_patch_pressure_centre,
        ]
    }
}

#[test]
fn speed_paths_match_finite_differences_at_positive_load() {
    let cases = [
        (30.0, 0.017, [0.016, 0.81, 0.043, 171_000.0]),
        (-24.0, 0.014, [0.026, 1.11, -0.023, 184_000.0]),
        (20.0, 0.012, [0.000_15, 0.12, 0.027, 165_000.0]),
        (-20.0, -0.02, [0.000_4, 0.16, -0.027, 170_000.0]),
        (20.0, 0.012, [0.000_002, 0.07, 0.027, 165_000.0]),
    ];
    for (modes, adaptive, tolerance, roll_modes) in [
        (32.0, None, None, None),
        (32.0, Some(10), None, None),
        (8.0, None, None, None),
        (8.0, Some(10), None, None),
        (8.0, Some(16), None, None),
        (8.0, Some(12), None, None),
        (8.0, Some(8), None, None),
        (16.0, Some(10), Some((1e-6, 1e-7)), None),
        (8.0, Some(10), Some((1e-6, 1e-7)), None),
        (8.0, Some(10), Some((1e-6, 1e-7)), Some(32.0)),
        (12.0, Some(10), Some((1e-8, 1e-8)), None),
        (8.0, Some(10), Some((1e-8, 1e-8)), Some(12.0)),
    ] {
        let mut active = Rig::<Ad>::with_contact_resolution(modes, adaptive, tolerance, roll_modes);
        let mut passive = Rig::<Fast>::with_contact_resolution(modes, adaptive, tolerance, roll_modes);
        for (speed, slip, values) in cases {
            let mut inputs = values.map(Ad::c);
            for (axis, input) in inputs.iter_mut().enumerate() {
                Ad::seed(input, axis);
            }
            let outputs = active.eval(inputs, speed, slip);
            let normal_load = Ad::value(outputs[3]);
            assert!(normal_load > 0.0);
            if values[0] <= 2e-6 {
                assert!(normal_load < 1.0);
            }
            for (axis, step) in [1e-8, 2e-6, 1e-7, 0.2].into_iter().enumerate() {
                let mut lo = values;
                let mut hi = values;
                lo[axis] -= step;
                hi[axis] += step;
                let a = passive.eval(lo, speed, slip);
                let b = passive.eval(hi, speed, slip);
                for (output, value) in outputs.into_iter().enumerate() {
                    let finite = (b[output] - a[output]) / (2.0 * step);
                    let tangent = Ad::derivative(value, axis);
                    let scale = finite.abs().max(tangent.abs()).max(1.0);
                    assert!(
                        tangent.is_finite()
                            && finite.is_finite()
                            && (finite - tangent).abs() <= 4e-4 * scale,
                        "modes={modes} adaptive={adaptive:?} tolerance={tolerance:?} roll_modes={roll_modes:?} speed={speed} state={values:?}\
                         \noutput={output} axis={axis} AD={tangent} FD={finite}"
                    );
                }
            }
        }
    }
}

#[test]
fn speed_paths_preserve_reverse_slip_and_vanish_at_lift_off() {
    for (modes, adaptive) in [
        (32.0, None),
        (32.0, Some(10)),
        (8.0, None),
        (8.0, Some(10)),
        (8.0, Some(16)),
        (8.0, Some(12)),
        (8.0, Some(8)),
    ] {
        let mut rig = Rig::<Fast>::new(modes, adaptive);
        let state = [0.018, 0.0, 0.0, 172_000.0];
        for speed in [-25.0_f64, 25.0] {
            let drive = rig.eval(state, speed, 0.04);
            let brake = rig.eval(state, speed, -0.04);
            assert!(speed * drive[0] > 0.0 && speed * brake[0] < 0.0);
            for compression in [8e-5, 8e-6, 8e-7, 0.0, -2e-6] {
                let values = rig.eval([compression, 0.15, 0.03, state[3]], speed, 0.03);
                assert!(values.into_iter().all(f64::is_finite));
                let [fx, fy, mz, fz, area, flash, _] = values;
                assert!(fx.hypot(fy) <= 2.0 * fz + 1e-10);
                if compression < 0.0 {
                    assert_eq!([fx, fy, mz, fz, area, flash], [0.0; 6]);
                }
            }
        }
    }
}

#[test]
fn cached_nominal_footprint_tracks_changes_in_contact_inputs() {
    let mut warm = Rig::<Fast>::new(32.0, Some(10));
    let mut cold = Rig::<Fast>::new(32.0, Some(10));
    let base = [0.018, 0.5, 0.0, 172_000.0];
    let mut cases = Vec::new();
    cases.push((base, 30.0));
    for (axis, value) in [0.026, 1.2, 0.04, 200_000.0]
        .into_iter()
        .enumerate()
    {
        let mut changed = base;
        changed[axis] = value;
        cases.push((changed, 30.0));
    }
    cases.push((base, 40.0));

    for (state, speed) in cases {
        warm.eval(state, speed, 0.015);
        let cached = warm.eval(state, speed, 0.015);
        cold.eval([0.003, 0.0, -0.04, 150_000.0], -20.0, -0.02);
        assert_eq!(cached, cold.eval(state, speed, 0.015));
    }
}
