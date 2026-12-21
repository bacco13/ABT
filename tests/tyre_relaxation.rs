//! Test stiffness-derived relaxation on the actual construction model.
//! The force/moment equilibrium is unchanged; only its transient rates change.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{Forma, Pneumos, TyreEquilibriumSolver},
};

type Fast = Passive<f64>;
type Ad = Tangent<f64, 4>;
const CORNER: Corner = Corner::FrontLeft;
const SPEED: f64 = 100.0 / 3.6; // [m/s]
const PRESSURE: f64 = 25.0 * 6894.757293168; // [Pa]

struct Rig<M: ModelType<Scalar = f64>> {
    tyre: Pneumos<Forma>,
    bus: Bus<VehicleBus<M>>,
}

impl<M: ModelType<Scalar = f64>> Rig<M> {
    fn new(mode: Option<&str>) -> Self {
        Self::with_longitudinal_model(mode, None)
    }

    fn with_longitudinal_model(mode: Option<&str>, longitudinal: Option<&str>) -> Self {
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
        if let Some(mode) = mode {
            setup.set_string("tyres.fl.relaxation_model", mode);
        }
        if let Some(model) = longitudinal {
            setup.set_string("tyres.fl.longitudinal_stiffness_model", model);
        }
        let mut tyre = Pneumos::at_corner(CORNER);
        let mut bus = Bus::new::<M>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        bus.data_mut().chassis.m_tot = M::c(800.0);
        bus.data_mut().world.ambient_temperature = M::c(293.15);
        bus.data_mut().world.ground_temperature = M::c(303.15);
        Self { tyre, bus }
    }

    /// Inputs: hub speed [m/s], normal compression [m], pressure [Pa],
    /// uniform tread temperature [K]. Slip and deflections are small but
    /// nonzero so that the relaxation-rate derivatives are exercised.
    fn evaluate(&mut self, inputs: [M::Value; 4]) {
        self.evaluate_slip(inputs, [0.002, 0.002]);
    }

    /// Inputs as above; slip ratio and tan(slip angle) [-] are prescribed.
    fn evaluate_slip(
        &mut self,
        [speed, compression, pressure, temperature]: [M::Value; 4],
        [kappa, tan_alpha]: [f64; 2],
    ) {
        let data = self.bus.data_mut();
        data.chassis.u = speed;
        let d = data.tyres.at_mut(CORNER);
        d.u = speed;
        d.v = M::c(tan_alpha) * speed;
        d.omega = M::c(1.0 + kappa) * speed / d.r;
        d.r_loaded = d.r - compression;
        d.camber = M::c(0.0);
        d.inflation_pressure = pressure;
        d.thermal.t.fill(temperature);
        [d.dx, d.dy, d.dtheta] = [M::c(1e-5), M::c(-1e-4), M::c(1e-5)];
        self.tyre.kinematics(&mut self.bus);
        self.tyre.vertical_force(&mut self.bus);
        self.tyre.contact_patch(&mut self.bus);
        self.tyre.compound(&mut self.bus);
        self.tyre.forces_and_dynamics(&mut self.bus);
    }

    fn outputs(&self) -> [M::Value; 5] {
        let d = self.bus.data().tyres.at(CORNER);
        [
            d.relaxation_length_longitudinal,
            d.relaxation_length_lateral,
            d.dx_dot,
            d.dy_dot,
            d.sticking_length_fraction,
        ]
    }
}

#[test]
fn forma_reuses_current_adhesion_slopes_and_preserves_yaw() {
    let mut rig = Rig::<Fast>::new(None);
    let mut last = [0.0; 2];
    for load in [5000., 8000., 5000.] {
        let k_z = rig.bus.data().tyres.fl.k_z;
        rig.evaluate([SPEED, load / k_z, PRESSURE, 353.15]);
        let d = &rig.bus.data().tyres.fl;
        // The smooth floor is constant in distance, not speed. Above
        // twice the floor the original ratios are exactly recovered.
        let floor = rig.tyre.structural.relaxation_minimum_length;
        let bound = |raw: f64| {
            if raw >= 2.0 * floor {
                raw
            } else {
                floor + raw * raw / (4.0 * floor)
            }
        };
        let expected = [
            bound(d.sticking_length_fraction * d.local_slip_stiffness / d.k_longitudinal),
            bound(d.sticking_length_fraction * d.local_cornering_stiffness / d.k_lateral_effective),
        ];
        let actual = [
            d.relaxation_length_longitudinal,
            d.relaxation_length_lateral,
        ];
        assert_eq!(actual, expected);
        assert_eq!(d.relaxation_length_torsional, 0.2);
        if load == 8000.0 {
            assert!(actual[0] > last[0] && actual[1] > last[1]);
        }
        last = actual;
    }
}

#[test]
fn combined_sliding_reduces_relaxation_lengths() {
    let mut rig = Rig::<Fast>::new(None);
    let compression = 8000.0 / rig.bus.data().tyres.fl.k_z;
    let inputs = [SPEED, compression, PRESSURE, 353.15];
    let mut previous_fraction = 1.0;
    let mut previous_length = f64::INFINITY;
    for slip in [0.0, 0.01, 0.04, 0.15, 0.4] {
        rig.evaluate_slip(inputs, [slip, slip]);
        let d = &rig.bus.data().tyres.fl;
        assert!(d.sticking_length_fraction >= 0.0 && d.sticking_length_fraction <= 1.0);
        assert!(d.sticking_length_fraction <= previous_fraction + 1e-12);
        assert!(d.relaxation_length_lateral <= previous_length + 1e-12);
        assert!(d.relaxation_length_lateral >= rig.tyre.structural.relaxation_minimum_length);
        previous_fraction = d.sticking_length_fraction;
        previous_length = d.relaxation_length_lateral;
    }
    assert!(previous_fraction < 0.2);
}

#[test]
fn prescribed_mode_preserves_rolling_lengths_and_equilibrium() {
    let mut physical = Rig::<Fast>::new(None);
    let mut fixed = Rig::<Fast>::new(Some("prescribed"));
    for rig in [&mut physical, &mut fixed] {
        let k_z = rig.bus.data().tyres.fl.k_z;
        rig.evaluate([SPEED, 8000.0 / k_z, PRESSURE, 353.15]);
        TyreEquilibriumSolver {
            carcass_tolerance: 1e-12,
            ..Default::default()
        }
        .solve(&mut rig.tyre, &mut rig.bus)
        .unwrap();
    }
    let a = &physical.bus.data().tyres.fl;
    let b = &fixed.bus.data().tyres.fl;
    assert_eq!(b.relaxation_length_longitudinal, 0.25);
    assert_eq!(b.relaxation_length_lateral, 0.3);
    for (left, right) in [(a.f_x, b.f_x), (a.f_y, b.f_y), (a.m_z, b.m_z)] {
        assert!((left - right).abs() < 1e-7);
    }
}

#[test]
fn standstill_and_lift_off_have_finite_bounded_rates() {
    let mut rig = Rig::<Fast>::new(None);
    let k_z = rig.bus.data().tyres.fl.k_z;
    rig.evaluate([0.0, 4000.0 / k_z, PRESSURE, 353.15]);
    let d = &rig.bus.data().tyres.fl;
    assert_eq!(d.relaxation_length_longitudinal, 0.25);
    assert_eq!(d.relaxation_length_lateral, 0.3);
    for compression in [1e-4, 1e-6, 0.0, -1e-3] {
        rig.evaluate([SPEED, compression, PRESSURE, 353.15]);
        let d = &rig.bus.data().tyres.fl;
        assert!(rig.outputs().into_iter().all(f64::is_finite));
        for length in [
            d.relaxation_length_longitudinal,
            d.relaxation_length_lateral,
        ] {
            assert!(length >= rig.tyre.structural.relaxation_minimum_length);
        }
        if compression <= 0.0 {
            assert_eq!([d.f_x, d.f_y, d.m_z], [0.0; 3]);
        }
    }
}

#[test]
fn relaxation_lengths_and_rates_match_finite_differences() {
    let mut active = Rig::<Ad>::new(None);
    let mut passive = Rig::<Fast>::new(None);
    for values in [
        [SPEED, 0.026, PRESSURE, 353.15],
        [2.0 * SPEED, 0.012, PRESSURE, 343.15],
        [SPEED, 1e-4, PRESSURE, 353.15],
        [1.0, 0.016, PRESSURE, 353.15],
    ] {
        let mut inputs = values.map(Ad::c);
        for (i, input) in inputs.iter_mut().enumerate() {
            Ad::seed(input, i);
        }
        active.evaluate(inputs);
        let out = active.outputs();
        for (i, step) in [1e-5, 1e-8, 0.1, 1e-4].into_iter().enumerate() {
            let mut lo = values;
            let mut hi = values;
            lo[i] -= step;
            hi[i] += step;
            passive.evaluate(lo);
            let lower = passive.outputs();
            passive.evaluate(hi);
            let upper = passive.outputs();
            for j in 0..out.len() {
                let fd = (upper[j] - lower[j]) / (2.0 * step);
                let ad = Ad::derivative(out[j], i);
                assert!(
                    ad.is_finite() && (ad - fd).abs() <= 5e-4 * fd.abs().max(ad.abs()).max(1.0),
                    "state={values:?} output={j} input={i}: AD={ad}, FD={fd}"
                );
            }
        }
    }
}

#[test]
fn shell_longitudinal_stiffness_changes_deflection_but_not_steady_forces() {
    let mut shell = Rig::<Fast>::new(None);
    let mut annular = Rig::<Fast>::with_longitudinal_model(None, Some("annular"));
    for load in [4000.0, 8000.0] {
        for slip in [[0.001, 0.0], [0.03, 0.0], [0.02, 0.035]] {
            for rig in [&mut shell, &mut annular] {
                let k_z = rig.bus.data().tyres.fl.k_z;
                rig.evaluate_slip([SPEED, load / k_z, PRESSURE, 353.15], slip);
                TyreEquilibriumSolver {
                    carcass_tolerance: 1e-13,
                    ..Default::default()
                }
                .solve(&mut rig.tyre, &mut rig.bus)
                .unwrap();
            }
            let a = &shell.bus.data().tyres.fl;
            let b = &annular.bus.data().tyres.fl;
            // Both variants retain the same periodic strain foundation.
            assert_eq!(
                shell.tyre.structural.k_longitudinal,
                annular.tyre.structural.k_longitudinal
            );
            assert!(a.k_longitudinal > 0.9e6 && a.k_longitudinal < 1.4e6);
            assert!(b.k_longitudinal > 4.0 * a.k_longitudinal);
            assert!(a.dx.abs() > 4.0 * b.dx.abs());
            assert!((a.f_x - a.k_longitudinal * a.dx).abs() < 1e-6);
            for (left, right) in [
                (a.f_x, b.f_x),
                (a.f_y, b.f_y),
                (a.m_z, b.m_z),
                (a.local_slip_stiffness, b.local_slip_stiffness),
            ] {
                assert!(
                    (left - right).abs() < 1e-6 * left.abs().max(1.0),
                    "load={load}, slip={slip:?}, shell={left}, annular={right}"
                );
            }
            assert!(a.relaxation_length_longitudinal >= b.relaxation_length_longitudinal);
        }
    }
}

#[test]
#[should_panic(expected = "unknown longitudinal_stiffness_model")]
fn invalid_longitudinal_selector_is_rejected_at_parametrisation() {
    Rig::<Fast>::with_longitudinal_model(None, Some("unknown"));
}

#[test]
fn missing_selector_preserves_the_prescribed_strategy() {
    // This construction setup intentionally has no relaxation selector.
    let setup =
        ConfigurationParser::from_json(include_str!("../examples/persson_coupled_setup.json"))
            .unwrap();
    let mut tyre = Pneumos::<Forma>::at_corner(CORNER);
    let mut bus = Bus::new::<Fast>(VehicleBus::default());
    tyre.parametrise(&mut bus, &setup);
    assert_eq!(
        tyre.structural.relaxation_model,
        pneumos::tyre::RelaxationModel::Prescribed
    );
    assert_eq!(tyre.structural.relaxation_minimum_length, 0.10);
}

#[test]
#[should_panic(expected = "unknown relaxation_model")]
fn invalid_relaxation_selector_is_rejected_at_parametrisation() {
    Rig::<Fast>::new(Some("unknown"));
}
