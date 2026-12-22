//! Compare the spring, direct shell contact and initialisation fit in release mode.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, TyreData, VehicleBus},
    tyre::{NaturalShape, Tyre},
};
use std::{hint::black_box, time::Instant};

type F64 = Passive<f64>;
type Ad = Tangent<f64, 8>;
const PSI: f64 = 6894.757293168;

#[derive(Clone, Copy)]
struct Case {
    height: f64,
    pressure: f64,
    omega: f64,
}

fn cases() -> Vec<Case> {
    let mut cases = Vec::new();
    for height in [0.328, 0.332, 0.337, 0.342] {
        for pressure in [20.0, 25.0, 30.0] {
            for omega in [0.0, 85.0, 170.0] {
                cases.push(Case {
                    height,
                    pressure: pressure * PSI,
                    omega,
                });
            }
        }
    }
    cases
}

fn setup(mode: &str) -> ConfigurationParser {
    let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
    for corner in Corner::EACH {
        setup.set_string(
            &format!("tyres.{}.loaded_radius_model", corner.name()),
            mode,
        );
    }
    setup
}

fn rig<M: ModelType<Scalar = f64>>(mode: &str) -> (Tyre<NaturalShape>, Bus<VehicleBus<M>>, f64) {
    let setup = setup(mode);
    let mut tyre = Tyre::at_corner(Corner::FrontLeft);
    let mut bus = Bus::new::<M>(VehicleBus::default());
    let start = Instant::now();
    tyre.parametrise(&mut bus, &setup);
    (tyre, bus, start.elapsed().as_secs_f64())
}

fn write_case<M: ModelType<Scalar = f64>>(data: &mut TyreData<M>, case: Case) {
    data.r_loaded = M::c(case.height);
    data.inflation_pressure = M::c(case.pressure);
    data.omega = M::c(case.omega);
    M::seed(&mut data.r_loaded, 0);
    M::seed(&mut data.inflation_pressure, 1);
    M::seed(&mut data.omega, 2);
}

fn timing(count: usize, mut eval: impl FnMut(usize)) -> f64 {
    for i in 0..count.min(72) {
        eval(i);
    }
    let mut trials = [0.0_f64; 3];
    for elapsed in &mut trials {
        let begin = Instant::now();
        for i in 0..count {
            eval(i);
        }
        *elapsed = begin.elapsed().as_secs_f64() * 1e9 / count as f64;
    }
    trials.sort_by(f64::total_cmp);
    trials[1]
}

fn tyre<M: ModelType<Scalar = f64>>(mode: &str, scalar: &str) {
    let (mut tyre, mut bus, init) = rig::<M>(mode);
    let samples = cases();
    let count = if mode == "shell_direct" { 144 } else { 360_000 };
    let ns = timing(count, |i| {
        write_case::<M>(
            bus.data_mut().tyres.at_mut(Corner::FrontLeft),
            samples[i % samples.len()],
        );
        tyre.vertical_force(&mut bus);
        black_box(bus.data().tyres.fl.f_z);
    });
    println!("{mode},{scalar},vertical_update,{count},{init:.5},{ns:.2}");
}

fn forces() {
    let (mut direct, mut direct_bus, _) = rig::<Ad>("shell_direct");
    let (mut fitted, mut fit_bus, _) = rig::<Ad>("shell");
    println!("height_m,psi,omega_rad_s,linear_force_n,finite_force_n,linear_kz_n_m,finite_kz_n_m");
    for case in cases() {
        write_case::<Ad>(&mut direct_bus.data_mut().tyres.fl, case);
        write_case::<Ad>(&mut fit_bus.data_mut().tyres.fl, case);
        direct.vertical_force(&mut direct_bus);
        fitted.vertical_force(&mut fit_bus);
        let a = direct_bus.data().tyres.fl.f_z;
        let b = fit_bus.data().tyres.fl.f_z;
        println!(
            "{:.5},{:.1},{:.1},{:.4},{:.4},{:.4},{:.4}",
            case.height,
            case.pressure / PSI,
            case.omega,
            Ad::value(a),
            Ad::value(b),
            -Ad::derivative(a, 0),
            -Ad::derivative(b, 0)
        );
    }
}

fn curves() {
    let setup = setup("shell");
    println!("axle,psi,fz_n,height_m,compression_m,kz_n_m");
    for (axle, corner) in [("front", Corner::FrontLeft), ("rear", Corner::RearLeft)] {
        let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
        let mut bus = Bus::new::<Ad>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        let radius = Ad::value(bus.data().tyres.at(corner).r);
        for psi in [20.0, 25.0, 30.0] {
            let mut at_height = |height| {
                write_case::<Ad>(
                    bus.data_mut().tyres.at_mut(corner),
                    Case {
                        height,
                        pressure: psi * PSI,
                        omega: 0.0,
                    },
                );
                tyre.vertical_force(&mut bus);
                (
                    bus.data().tyres.at(corner).f_z,
                    bus.data().tyres.at(corner).dz,
                )
            };
            let (_, compression) = at_height(radius);
            let touch = radius + Ad::value(compression);
            println!("{axle},{psi},0,{touch:.9},0,");
            for load in (500..=9000).step_by(250) {
                let mut low = touch - 0.060;
                let mut high = touch;
                assert!(Ad::value(at_height(low).0) > load as f64);
                for _ in 0..34 {
                    let height = 0.5 * (low + high);
                    if Ad::value(at_height(height).0) > load as f64 {
                        low = height;
                    } else {
                        high = height;
                    }
                }
                let height = 0.5 * (low + high);
                let (f, compression) = at_height(height);
                let k = -Ad::derivative(f, 0);
                assert!((Ad::value(f) - load as f64).abs() < 0.001 && k > 0.0);
                println!(
                    "{axle},{psi},{load},{height:.9},{:.9},{k:.4}",
                    Ad::value(compression)
                );
            }
        }
    }
}

fn main() {
    let stage = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "timing".into());
    if stage == "curves" {
        curves();
        return;
    }
    if stage == "forces" {
        forces();
        return;
    }
    println!("mode,scalar,stage,count,init_seconds,ns_per_eval");
    for mode in ["spring", "shell_direct", "shell"] {
        tyre::<F64>(mode, "f64");
        tyre::<Ad>(mode, "ad8");
    }
}
