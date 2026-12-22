//! One front tyre's public evaluation and contact-only benchmark.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, SubModel, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::Tyre,
};
use std::{hint::black_box, time::Instant};

const CORNER: Corner = Corner::FrontLeft;
const PSI_TO_PA: f64 = 6_894.757_293_168;
type F64 = Passive<f64>;
type AD = Tangent<f64, 8>;

#[derive(Clone, Copy)]
struct Point {
    load: f64,
    pressure: f64,
    speed: f64,
    lateral_speed: f64,
    slip: f64,
    camber: f64,
    dx: f64,
    dy: f64,
    dtheta: f64,
}

fn points() -> Vec<Point> {
    let mut cases = Vec::new();
    if std::env::var_os("TYRE_COMPARISON_GRID").is_some() {
        let speed = 100.0 / 3.6;
        for camber in [-3.0_f64, 0.0, 3.0] {
            for load in (250..=12_000).step_by(25) {
                for (slip, angle, dx, dy, dtheta) in [
                    (0.005, 0.25_f64, 0.0004, -0.002, 0.0005),
                    (-0.025, 3.0_f64, -0.002, -0.007, 0.0012),
                ] {
                    cases.push(Point {
                        load: load as f64,
                        pressure: 25.0 * PSI_TO_PA,
                        speed,
                        lateral_speed: speed * angle.to_radians().tan(),
                        slip,
                        camber: camber.to_radians(),
                        dx,
                        dy,
                        dtheta,
                    });
                }
            }
        }
        return cases;
    }
    for kph in [50.0, 100.0, 200.0] {
        let speed = kph / 3.6;
        for load in [2_000.0, 5_000.0, 8_000.0] {
            for pressure in [20.0, 25.0, 30.0] {
                for camber in [0.0_f64, 3.0] {
                    for (slip, angle, dx, dy, dtheta) in [
                        (0.005, 0.3_f64, 0.0004, -0.002, 0.0005),
                        (-0.025, 1.0, -0.002, -0.007, 0.0012),
                        (0.055, -2.5, 0.004, 0.012, -0.0023),
                    ] {
                        cases.push(Point {
                            load,
                            pressure: pressure * PSI_TO_PA,
                            speed,
                            lateral_speed: speed * angle.to_radians().tan(),
                            slip,
                            camber: camber.to_radians(),
                            dx,
                            dy,
                            dtheta,
                        });
                    }
                }
            }
        }
    }
    cases
}

struct Input<V> {
    load: V,
    pressure: V,
    u: V,
    v: V,
    omega: V,
    camber: V,
    loaded_radius: V,
    dx: V,
    dy: V,
    theta: V,
}

fn rig<M: ModelType<Scalar = f64>>(setup: &ConfigurationParser) -> (Tyre, Bus<VehicleBus<M>>) {
    let mut bus = Bus::new::<M>(VehicleBus::default());
    let mut tyre = Tyre::new(CORNER);
    tyre.parametrise(&mut bus, setup);
    let data = bus.data_mut();
    data.chassis.m_tot = M::c(800.0);
    data.world.g = M::c(9.81);
    data.world.ambient_temperature = M::c(298.15);
    data.world.ground_temperature = M::c(308.15);
    let d = data.tyres.at_mut(CORNER);
    d.thermal.t.fill(M::c(343.15));
    d.thermal.gas_temperature = M::c(333.15);
    d.thermal.rim_temperature = M::c(323.15);
    (tyre, bus)
}

fn inputs<M: ModelType<Scalar = f64>>(
    bus: &Bus<VehicleBus<M>>,
    seed: impl Fn(f64, usize) -> M::Value,
) -> Vec<Input<M::Value>> {
    let d = bus.data().tyres.at(CORNER);
    let radius = M::value(d.r);
    let stiffness = M::value(d.k_z);
    let sweep = std::env::var_os("TYRE_COMPARISON_GRID").is_some();
    points()
        .into_iter()
        .map(|p| Input {
            load: M::c(p.load),
            pressure: seed(p.pressure, 7),
            u: seed(p.speed, 0),
            v: seed(p.lateral_speed, 1),
            omega: seed(p.speed * (1.0 + p.slip) / radius, 2),
            camber: if sweep { seed(p.camber, 6) } else { M::c(p.camber) },
            loaded_radius: seed(radius - p.load / stiffness, 3),
            dx: seed(p.dx, 4),
            dy: seed(p.dy, 5),
            theta: if sweep { M::c(p.dtheta) } else { seed(p.dtheta, 6) },
        })
        .collect()
}

fn eval<M: ModelType<Scalar = f64>, const CONTACT: bool>(
    tyre: &mut Tyre,
    bus: &mut Bus<VehicleBus<M>>,
    state: &Input<M::Value>,
) {
    let data = bus.data_mut();
    data.chassis.u = state.u;
    let d = data.tyres.at_mut(CORNER);
    d.u = state.u;
    d.v = state.v;
    d.omega = state.omega;
    d.r_loaded = state.loaded_radius;
    d.camber = state.camber;
    d.inflation_pressure = state.pressure;
    d.dx = state.dx;
    d.dy = state.dy;
    d.dtheta = state.theta;
    if CONTACT {
        d.f_z = state.load;
        tyre.contact_patch(bus);
    } else {
        tyre.evaluate(bus);
    }
    black_box(bus.data().tyres.at(CORNER));
}

fn measure<M: ModelType<Scalar = f64>, const CONTACT: bool>(
    setup: &ConfigurationParser,
    seed: impl Fn(f64, usize) -> M::Value,
    name: &str,
    repeats: usize,
    target_ms: f64,
) {
    let (mut tyre, mut bus) = rig::<M>(setup);
    let inputs = inputs(&bus, seed);
    // Check the exact workload once before measuring and warm up both paths.
    for input in &inputs {
        eval::<M, CONTACT>(&mut tyre, &mut bus, black_box(input));
        let d = bus.data().tyres.at(CORNER);
        assert!((M::value(d.f_z) - M::value(input.load)).abs() < 1e-6);
        assert!(M::value(d.contact_patch_area) > 0.0);
        assert!(M::value(d.contact_patch_length).is_finite());
        if !CONTACT {
            assert!([
                d.f_x,
                d.f_y,
                d.m_z,
                d.dx_dot,
                d.dy_dot,
                d.dtheta_dot,
                d.omega_dot,
                d.w_dot,
                d.thermal.t_dot[0]
            ]
            .into_iter()
            .all(|x| M::value(x).is_finite()));
        }
    }
    let mut run = |rounds: usize| {
        let start = Instant::now();
        for _ in 0..rounds {
            for input in &inputs {
                eval::<M, CONTACT>(&mut tyre, &mut bus, black_box(input));
            }
        }
        start.elapsed().as_secs_f64()
    };
    let pilot = run(2) / 2.0;
    let rounds = ((target_ms / 1000.0 / pilot).ceil() as usize).max(1);
    let count = rounds * inputs.len();
    let stage = if CONTACT { "contact" } else { "full" };
    for repeat in 0..repeats {
        let elapsed = run(rounds);
        println!(
            "{name},{stage},{repeat},{count},{:.3}",
            elapsed * 1e9 / count as f64
        );
    }
}

fn signatures<M: ModelType<Scalar = f64>>(
    setup: &ConfigurationParser,
    seed: impl Fn(f64, usize) -> M::Value,
) {
    let (mut tyre, mut bus) = rig::<M>(setup);
    let samples = inputs(&bus, seed);
    println!("case,quantity,value,d0,d1,d2,d3,d4,d5,d6,d7");
    for (i, state) in samples.iter().enumerate() {
        eval::<M, false>(&mut tyre, &mut bus, state);
        let d = bus.data().tyres.at(CORNER);
        let mut values = vec![
            ("area".to_string(), d.contact_patch_area),
            ("length".to_string(), d.contact_patch_length),
            ("width".to_string(), d.contact_patch_width),
            (
                "pressure_centre".to_string(),
                d.contact_patch_pressure_centre,
            ),
            (
                "shear_roll".to_string(),
                d.contact_patch_shear_roll,
            ),
            (
                "shell_roll".to_string(),
                d.contact_patch_shell_roll,
            ),
            ("mx".to_string(), d.m_x),
            ("fx".to_string(), d.f_x_brush),
            ("fy".to_string(), d.f_y_brush),
            ("mz".to_string(), d.m_z_yaw_brush),
            ("dx_dot".to_string(), d.dx_dot),
            ("dy_dot".to_string(), d.dy_dot),
            ("dtheta_dot".to_string(), d.dtheta_dot),
            ("heat_rate".to_string(), d.thermal.t_dot[0]),
        ];
        values.extend(
            d.projected_rib_loads
                .iter()
                .copied()
                .take(8)
                .enumerate()
                .map(|(j, f)| (format!("rib{j}"), f)),
        );
        for (name, val) in values {
            print!("{i},{name},{:.15e}", M::value(val));
            for j in 0..8 {
                print!(
                    ",{:.15e}",
                    if j < M::DIRECTIONS {
                        M::derivative(val, j)
                    } else {
                        0.0
                    }
                );
            }
            println!();
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let argv: Vec<_> = std::env::args().skip(1).collect();
    if argv.len() != 5 {
        return Err("usage: tyre_runtime_bench setup.json rows stage repeats target_ms".into());
    }
    let mut setup = ConfigurationParser::from_json(&std::fs::read_to_string(&argv[0])?)?;
    setup.set("tyres.fl.nrows", argv[1].parse()?);
    setup.set("tyres.fl.inflation_pressure", 25.0 * PSI_TO_PA);
    let repeats: usize = argv[3].parse()?;
    let target_ms: f64 = argv[4].parse()?;
    let passive = |v, _| v;
    let active = |v, i| {
        let mut x = AD::c(v);
        AD::seed(&mut x, i);
        x
    };
    if argv[2] == "signatures" {
        signatures::<AD>(&setup, active);
        return Ok(());
    }
    if argv[2] == "signatures-f64" {
        signatures::<F64>(&setup, passive);
        return Ok(());
    }
    println!("scalar,stage,repeat,evaluations,ns_per_eval");
    match argv[2].as_str() {
        "full" => {
            measure::<F64, false>(&setup, passive, "f64", repeats, target_ms);
            measure::<AD, false>(&setup, active, "ad8", repeats, target_ms);
        }
        "contact" => {
            measure::<F64, true>(&setup, passive, "f64", repeats, target_ms);
            measure::<AD, true>(&setup, active, "ad8", repeats, target_ms);
        }
        "init" => {
            black_box(rig::<F64>(&setup));
            for i in 0..repeats {
                let begin = Instant::now();
                for _ in 0..3 {
                    black_box(rig::<F64>(black_box(&setup)));
                }
                println!(
                    "f64,init,{i},3,{:.3}",
                    begin.elapsed().as_secs_f64() * 1e9 / 3.0
                );
            }
        }
        _ => return Err("unknown stage".into()),
    }
    Ok(())
}
