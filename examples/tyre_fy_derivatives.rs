//! Equilibrium force slopes by implicit automatic differentiation and finite differences.
//! The Broyden solver itself is not differentiated. At each converged solution,
//! AD supplies the residual Jacobian and the implicit-function theorem supplies
//! the change of the three carcass states with the imposed slip.
//! Supply `setup.json pressure_psi --lateral|--longitudinal corner speed_kph`
//! for the typed NaturalShape sweep used in the validation report.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Legacy, NaturalShape, StructureModel, Tyre, TyreEquilibriumSolver, TyreVariant};
use prodeodiff::Scalar;

type Fast = Passive<f64>;
type Diff = Tangent<f64, 8>;
const SPEED: f64 = 30.0; // [m/s] same conditions as tyre_fy_curve
const STEP: f64 = 1e-4; // [deg or percentage point] central-difference half-width

#[derive(Clone, Copy)]
enum Sweep {
    Lateral,
    Longitudinal,
}

impl Sweep {
    fn response<M: ModelType>(self, d: &pneumos::bus::TyreData<M>) -> M::Value {
        match self {
            Self::Lateral => d.f_y,
            Self::Longitudinal => d.f_x,
        }
    }
}

fn initialise<M: ModelType<Scalar = f64>, V: TyreVariant>(
    tyre: &mut Tyre<V>,
    bus: &mut Bus<VehicleBus<M>>,
    sweep: Sweep,
    speed: f64,
    load: f64,
    slip: M::Value,
    state: [M::Value; 3],
) {
    let data = bus.data_mut();
    data.chassis.u = M::c(speed);
    let d = data.tyres.at_mut(tyre.corner());
    d.u = M::c(speed);
    d.v = M::c(0.0);
    d.omega = M::c(speed) / d.r;
    match sweep {
        Sweep::Lateral => {
            let angle = slip * M::c(1.0_f64.to_radians());
            d.v = M::c(speed.hypot(tyre.structural.standstill_speed())) * angle.tan();
        }
        Sweep::Longitudinal => d.omega = d.omega * (M::c(1.0) + M::c(0.01) * slip),
    }
    d.r_loaded = d.r - M::c(load) / d.k_z;
    (d.dx, d.dy, d.dtheta) = (state[0], state[1], state[2]);
    tyre.kinematics(bus);
    tyre.vertical_force(bus);
    tyre.contact_patch(bus);
    tyre.compound(bus);
}

fn equilibrium<V: TyreVariant>(
    tyre: &mut Tyre<V>,
    bus: &mut Bus<VehicleBus<Fast>>,
    sweep: Sweep,
    speed: f64,
    load: f64,
    slip: f64,
    state: [f64; 3],
) -> Result<(f64, [f64; 3]), String> {
    initialise(tyre, bus, sweep, speed, load, slip, state);
    let solver = TyreEquilibriumSolver {
        carcass_tolerance: 1e-13,
        ..Default::default()
    };
    solver
        .solve(tyre, bus)
        .map_err(|e| e.to_string())?;
    let d = bus.data().tyres.at(tyre.corner());
    Ok((sweep.response(d), [d.dx, d.dy, d.dtheta]))
}

fn solve(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let p = (c..3).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if !a[p][c].is_finite() || a[p][c].abs() < 1e-14 {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for i in c + 1..3 {
            let f = a[i][c] / a[c][c];
            for j in c..3 {
                a[i][j] -= f * a[c][j];
            }
            b[i] -= f * b[c];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        x[i] = (b[i] - ((i + 1)..3).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn automatic<V: TyreVariant>(
    tyre: &mut Tyre<V>,
    bus: &mut Bus<VehicleBus<Diff>>,
    sweep: Sweep,
    speed: f64,
    load: f64,
    slip: f64,
    state: [f64; 3],
) -> Option<f64> {
    let mut active_slip = Diff::c(slip);
    Diff::seed(&mut active_slip, 0);
    let mut z = state.map(Diff::c);
    for (i, value) in z.iter_mut().enumerate() {
        Diff::seed(value, i + 1);
    }
    initialise(tyre, bus, sweep, speed, load, active_slip, z);
    tyre.forces(bus);
    tyre.dynamics(bus);
    let d = bus.data().tyres.at(tyre.corner());
    // Exactly the residual solved by TyreEquilibriumSolver, including its yaw target.
    let r = [
        d.dx - d.f_x_brush / d.k_longitudinal,
        d.dy - d.f_y_brush / d.k_lateral_effective,
        d.dtheta - d.m_z_yaw_brush / d.k_torsional,
    ];
    let j = std::array::from_fn(|i| std::array::from_fn(|k| Diff::derivative(r[i], k + 1)));
    let rhs = std::array::from_fn(|i| -Diff::derivative(r[i], 0));
    let dz = solve(j, rhs)?;
    let force = sweep.response(d);
    let df = Diff::derivative(force, 0)
        + (0..3)
            .map(|i| Diff::derivative(force, i + 1) * dz[i])
            .sum::<f64>();
    df.is_finite().then_some(df)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .unwrap_or_else(|| "setup_01.json".into());
    let mut setup = ConfigurationParser::from_json(&std::fs::read_to_string(path)?)?;
    let psi = args.next();
    let sweep = match args.next().as_deref() {
        None | Some("--lateral") => Sweep::Lateral,
        Some("--longitudinal") => Sweep::Longitudinal,
        _ => return Err("expected --lateral or --longitudinal".into()),
    };
    let report_corner = args.next();
    let corner = match report_corner.as_deref() {
        Some(name) => Corner::EACH
            .into_iter()
            .find(|corner| corner.name() == name)
            .ok_or("corner must be fl, fr, rl or rr")?,
        None => Corner::FrontLeft,
    };
    let speed = args.next().map_or(Ok(SPEED), |value| {
        value.parse::<f64>().map(|kph| kph / 3.6)
    })?;
    if !speed.is_finite() || speed <= 0.0 || args.next().is_some() {
        return Err("expected a positive speed in km/h after corner".into());
    }
    if let Some(psi) = psi {
        let pressure: f64 = psi.parse()?;
        if !pressure.is_finite() || pressure <= 0.0 {
            return Err("pressure must be positive and finite".into());
        }
        setup.set(
            &format!("tyres.{}.inflation_pressure", corner.name()),
            pressure * 6894.757293168,
        );
    }
    if report_corner.is_some() {
        export::<NaturalShape>(&setup, sweep, corner, speed)
    } else {
        export::<Legacy>(&setup, sweep, corner, speed)
    }
}

fn export<V: TyreVariant>(
    setup: &ConfigurationParser,
    sweep: Sweep,
    corner: Corner,
    speed: f64,
) -> Result<(), Box<dyn std::error::Error>> {
    let (max_slip, heading) = match sweep {
        Sweep::Lateral => (
            12.0,
            "load_N,alpha_deg,fy_N,autodiff_N_per_deg,finite_difference_N_per_deg,status",
        ),
        Sweep::Longitudinal => (
            15.0,
            "load_N,slip_pct,fx_N,autodiff_N_per_pct,finite_difference_N_per_pct,status",
        ),
    };
    println!("{heading}");
    let mut tyre = Tyre::<V>::at_corner(corner);
    let mut bus = Bus::new::<Fast>(VehicleBus::default());
    tyre.parametrise(&mut bus, setup);
    // Tyre is scalar-type agnostic. The active bus uses the same shell cache.
    let mut active_bus = Bus::new::<Diff>(VehicleBus::default());
    tyre.parametrise(&mut active_bus, setup);
    for load in [2000.0, 4000.0, 6000.0, 8000.0] {
        let mut positive: Vec<_> = (0..=50)
            .map(|i| max_slip * f64::from(i) / 50.0)
            .collect();
        if matches!(sweep, Sweep::Lateral) {
            // Preserve the earlier 101-point sequence, including 1 degree.
            positive[1] = 1.0;
            positive.sort_by(f64::total_cmp);
        }
        for sign in [1.0, -1.0] {
            let mut previous = [0.0; 3];
            for slip in positive
                .iter()
                .skip(usize::from(sign < 0.0))
                .map(|s| sign * s)
            {
                match equilibrium(
                    &mut tyre, &mut bus, sweep, speed, load, slip, previous,
                ) {
                    Ok((force, state)) => {
                        previous = state;
                        let ad = automatic(
                            &mut tyre,
                            &mut active_bus,
                            sweep,
                            speed,
                            load,
                            slip,
                            state,
                        );
                        let plus = equilibrium(
                            &mut tyre,
                            &mut bus,
                            sweep,
                            speed,
                            load,
                            slip + STEP,
                            state,
                        );
                        let minus = equilibrium(
                            &mut tyre,
                            &mut bus,
                            sweep,
                            speed,
                            load,
                            slip - STEP,
                            state,
                        );
                        match (ad, plus, minus) {
                            (Some(ad), Ok((hi, _)), Ok((lo, _))) => println!(
                                "{load},{slip},{force:.12},{ad:.12},{:.12},ok",
                                (hi - lo) / (2.0 * STEP)
                            ),
                            _ => println!("{load},{slip},{force:.12},,,derivative_failed"),
                        }
                    }
                    Err(error) => {
                        eprintln!("Fz={load}, slip={slip}: {error}");
                        println!("{load},{slip},,,,equilibrium_failed");
                    }
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn implicit_equilibrium_derivative_agrees_with_resolved_force_difference() {
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
        setup.set(
            "tyres.fl.inflation_pressure",
            25.0 * 6894.757293168,
        );
        check(
            &setup,
            Sweep::Lateral,
            &[(2000.0, -2.4), (8000.0, 0.0), (8000.0, 2.4)],
        );
    }

    #[test]
    fn load_closed_longitudinal_slopes_match_resolved_force_differences() {
        let mut setup = ConfigurationParser::from_json(include_str!("natural_tyre_setup.json")).unwrap();
        setup.set("tyres.fl.use_load_closed_footprint", 1.0);
        check(
            &setup,
            Sweep::Longitudinal,
            &[(2000.0, -2.1), (8000.0, 0.0), (8000.0, 2.1)],
        );
    }

    fn check(setup: &ConfigurationParser, sweep: Sweep, points: &[(f64, f64)]) {
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::default());
        let mut active_bus = Bus::new::<Diff>(VehicleBus::default());
        tyre.parametrise(&mut bus, setup);
        tyre.parametrise(&mut active_bus, setup);
        for &(load, slip) in points {
            let (_, state) = equilibrium(
                &mut tyre, &mut bus, sweep, SPEED, load, slip, [0.0; 3],
            )
            .unwrap();
            let ad = automatic(
                &mut tyre,
                &mut active_bus,
                sweep,
                SPEED,
                load,
                slip,
                state,
            )
            .unwrap();
            let (plus, _) = equilibrium(
                &mut tyre,
                &mut bus,
                sweep,
                SPEED,
                load,
                slip + STEP,
                state,
            )
            .unwrap();
            let (minus, _) = equilibrium(
                &mut tyre,
                &mut bus,
                sweep,
                SPEED,
                load,
                slip - STEP,
                state,
            )
            .unwrap();
            let numerical = (plus - minus) / (2.0 * STEP);
            assert!(
                (ad - numerical).abs() < 0.05,
                "load={load} slip={slip}: AD={ad}, FD={numerical}"
            );
        }
    }
}
