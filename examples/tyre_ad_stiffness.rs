//! Compare local autodiff derivatives with re-equilibrated central differences.
//! Cfy = dFy/dalpha [N/deg] at gamma=0, nominal kappa=0.
//! Hfy = dFy/dgamma [N/deg] at alpha=0 with force-neutral rolling (Fx=0).
//! The carcass equilibrium (and free-rolling kappa for Hfy) are differentiated
//! implicitly; the nonlinear solver itself is not differentiated.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{NaturalShape, StructureModel, Tyre, TyreEquilibriumSolver};
use prodeodiff::Scalar;

type Fast = Passive<f64>;
type Diff = Tangent<f64, 8>;

const SPEED: f64 = 100.0 / 3.6; // [m/s]
const DEG: f64 = std::f64::consts::PI / 180.0; // [rad/deg]
const PRESSURES_PSI: [f64; 3] = [20.0, 25.0, 30.0];
const LOADS_N: [f64; 12] = [
    1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0, 7000.0, 8000.0, 9000.0, 10000.0, 11000.0, 12000.0,
];

#[derive(Clone, Copy)]
struct Point {
    fy: f64,
    fx: f64,
    torque: f64,
    state: [f64; 3],
    kappa_pct: f64,
}

fn set_inputs<M: ModelType<Scalar = f64>>(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<M>>,
    load: f64,
    alpha_deg: M::Value,
    gamma_deg: M::Value,
    kappa_pct: M::Value,
    state: [M::Value; 3],
) {
    let data = bus.data_mut();
    data.chassis.u = M::c(SPEED);
    let d = data.tyres.at_mut(tyre.corner());
    d.u = M::c(SPEED);
    let effective_speed = SPEED.hypot(tyre.structural.standstill_speed());
    d.v = M::c(effective_speed) * (alpha_deg * M::c(DEG)).tan();
    d.omega = M::c(SPEED) / d.r * (M::c(1.0) + M::c(0.01) * kappa_pct);
    d.r_loaded = d.r - M::c(load) / d.k_z;
    d.camber = gamma_deg * M::c(DEG);
    (d.dx, d.dy, d.dtheta) = (state[0], state[1], state[2]);
    tyre.kinematics(bus);
    tyre.vertical_force(bus);
    tyre.contact_patch(bus);
    tyre.compound(bus);
}

fn carcass_point(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    alpha_deg: f64,
    gamma_deg: f64,
    kappa_pct: f64,
    state: [f64; 3],
) -> Result<Point, String> {
    set_inputs(
        tyre,
        bus,
        load,
        Fast::c(alpha_deg),
        Fast::c(gamma_deg),
        Fast::c(kappa_pct),
        state.map(Fast::c),
    );
    TyreEquilibriumSolver {
        carcass_tolerance: 1e-12,
        ..Default::default()
    }
    .solve(tyre, bus)
    .map_err(|error| error.to_string())?;
    let d = bus.data().tyres.at(tyre.corner());
    Ok(Point {
        fy: d.f_y,
        fx: d.f_x,
        torque: d.j * d.omega_dot,
        state: [d.dx, d.dy, d.dtheta],
        kappa_pct,
    })
}

fn force_neutral_point(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    gamma_deg: f64,
    initial_kappa_pct: f64,
    initial_state: [f64; 3],
) -> Result<Point, String> {
    const FORCE_TOL: f64 = 0.05; // [N]
    let mut lower = carcass_point(
        tyre,
        bus,
        load,
        0.0,
        gamma_deg,
        initial_kappa_pct,
        initial_state,
    )?;
    if lower.fx.abs() <= FORCE_TOL {
        return Ok(lower);
    }
    let mut upper = carcass_point(
        tyre,
        bus,
        load,
        0.0,
        gamma_deg,
        initial_kappa_pct + 0.02,
        lower.state,
    )?;
    for _ in 0..30 {
        if upper.fx.abs() <= FORCE_TOL {
            return Ok(upper);
        }
        let dk = upper.kappa_pct - lower.kappa_pct;
        let df = upper.fx - lower.fx;
        let step = if dk.abs() > 1e-14 && df.abs() > 1e-10 {
            (-upper.fx * dk / df).clamp(-1.0, 1.0)
        } else {
            -0.02 * upper.fx.signum()
        };
        lower = upper;
        upper = carcass_point(
            tyre,
            bus,
            load,
            0.0,
            gamma_deg,
            upper.kappa_pct + step,
            upper.state,
        )?;
    }
    Err(format!(
        "no force-neutral solution at Fz={load} N, gamma={gamma_deg} deg"
    ))
}

fn linear_solve<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N]) -> Option<[f64; N]> {
    for c in 0..N {
        let p = (c..N).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if !a[p][c].is_finite() || a[p][c].abs() < 1e-14 {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for i in c + 1..N {
            let f = a[i][c] / a[c][c];
            for j in c..N {
                a[i][j] -= f * a[c][j];
            }
            b[i] -= f * b[c];
        }
    }
    let mut x = [0.0; N];
    for i in (0..N).rev() {
        x[i] = (b[i] - ((i + 1)..N).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn carcass_residual<M: ModelType>(d: &pneumos::bus::TyreData<M>) -> [M::Value; 3] {
    [
        d.dx - d.f_x_brush / d.k_longitudinal,
        d.dy - d.f_y_brush / d.k_lateral_effective,
        d.dtheta - d.m_z_yaw_brush / d.k_torsional,
    ]
}

fn automatic_cfy(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Diff>>,
    load: f64,
    state: [f64; 3],
) -> Option<f64> {
    let mut alpha = Diff::c(0.0);
    Diff::seed(&mut alpha, 0);
    let mut z = state.map(Diff::c);
    for (i, value) in z.iter_mut().enumerate() {
        Diff::seed(value, i + 1);
    }
    set_inputs(
        tyre,
        bus,
        load,
        alpha,
        Diff::c(0.0),
        Diff::c(0.0),
        z,
    );
    tyre.forces(bus);
    tyre.dynamics(bus);
    let d = bus.data().tyres.at(tyre.corner());
    let residual = carcass_residual(d);
    let j: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|k| Diff::derivative(residual[i], k + 1)));
    let rhs: [f64; 3] = std::array::from_fn(|i| -Diff::derivative(residual[i], 0));
    let dz = linear_solve(j, rhs)?;
    let dfy = Diff::derivative(d.f_y, 0)
        + (0..3)
            .map(|i| Diff::derivative(d.f_y, i + 1) * dz[i])
            .sum::<f64>();
    dfy.is_finite().then_some(dfy)
}

fn automatic_hfy(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Diff>>,
    load: f64,
    state: [f64; 3],
    kappa_pct: f64,
) -> Option<f64> {
    let mut gamma = Diff::c(0.0);
    Diff::seed(&mut gamma, 0);
    let mut z = state.map(Diff::c);
    for (i, value) in z.iter_mut().enumerate() {
        Diff::seed(value, i + 1);
    }
    let mut kappa = Diff::c(kappa_pct);
    Diff::seed(&mut kappa, 4);
    set_inputs(tyre, bus, load, Diff::c(0.0), gamma, kappa, z);
    tyre.forces(bus);
    tyre.dynamics(bus);
    let d = bus.data().tyres.at(tyre.corner());
    let r3 = carcass_residual(d);
    let residual = [r3[0], r3[1], r3[2], d.f_x];
    let j: [[f64; 4]; 4] =
        std::array::from_fn(|i| std::array::from_fn(|k| Diff::derivative(residual[i], k + 1)));
    let rhs: [f64; 4] = std::array::from_fn(|i| -Diff::derivative(residual[i], 0));
    let dz = linear_solve(j, rhs)?;
    let dfy = Diff::derivative(d.f_y, 0)
        + (0..4)
            .map(|i| Diff::derivative(d.f_y, i + 1) * dz[i])
            .sum::<f64>();
    dfy.is_finite().then_some(dfy)
}

fn configure(setup: &mut ConfigurationParser, corner: Corner, pressure_psi: f64) {
    let root = format!("tyres.{}", corner.name());
    setup.set(
        &format!("{root}.inflation_pressure"),
        pressure_psi * 6894.757293168,
    );
    setup.set(&format!("{root}.eps_gamma_x"), 1.0);
    setup.set(&format!("{root}.eps_gamma_y"), 1.0);
    setup.set(&format!("{root}.shell_flattening_x"), 1.0);
    setup.set(&format!("{root}.shell_flattening_y"), 1.0);
    setup.set(&format!("{root}.nrows"), 16.0);
    setup.set(&format!("{root}.nnodes_x"), 16.0);
    setup.set(&format!("{root}.rib_shoulder_refinement"), 0.65);
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("corner,pressure_psi,fz_N,cfy_ad_N_per_deg,cfy_fd_0p5_N_per_deg,cfy_fd_0p1_N_per_deg,hfy_ad_N_per_deg,hfy_fd_0p5_N_per_deg,hfy_fd_0p1_N_per_deg,force_neutral_kappa_pct,force_neutral_fx_N,net_wheel_torque_Nm,status");
    for corner in [Corner::FrontLeft, Corner::RearLeft] {
        for pressure in PRESSURES_PSI {
            for load in LOADS_N {
                let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json"))?;
                configure(&mut setup, corner, pressure);
                let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
                let mut fast = Bus::new::<Fast>(VehicleBus::default());
                let mut diff = Bus::new::<Diff>(VehicleBus::default());
                tyre.parametrise(&mut fast, &setup);
                tyre.parametrise(&mut diff, &setup);

                let zero = carcass_point(
                    &mut tyre, &mut fast, load, 0.0, 0.0, 0.0, [0.0; 3],
                )?;
                let cfy_ad = -automatic_cfy(&mut tyre, &mut diff, load, zero.state)
                    .ok_or("singular Cfy implicit Jacobian")?;
                let cfy_fd =
                    |half_step: f64, tyre: &mut Tyre<NaturalShape>, fast: &mut Bus<VehicleBus<Fast>>| {
                        let p = carcass_point(tyre, fast, load, half_step, 0.0, 0.0, zero.state)?;
                        let m = carcass_point(tyre, fast, load, -half_step, 0.0, 0.0, zero.state)?;
                        Ok::<f64, String>(-(p.fy - m.fy) / (2.0 * half_step))
                    };
                let cfy_fd_05 = cfy_fd(0.5, &mut tyre, &mut fast)?;
                let cfy_fd_01 = cfy_fd(0.1, &mut tyre, &mut fast)?;

                let roll = force_neutral_point(&mut tyre, &mut fast, load, 0.0, 0.0, zero.state)?;
                let hfy_ad = automatic_hfy(
                    &mut tyre,
                    &mut diff,
                    load,
                    roll.state,
                    roll.kappa_pct,
                )
                .ok_or("singular Hfy implicit Jacobian")?;
                let hfy_fd =
                    |half_step: f64, tyre: &mut Tyre<NaturalShape>, fast: &mut Bus<VehicleBus<Fast>>| {
                        let p = force_neutral_point(
                            tyre,
                            fast,
                            load,
                            half_step,
                            roll.kappa_pct,
                            roll.state,
                        )?;
                        let m = force_neutral_point(
                            tyre,
                            fast,
                            load,
                            -half_step,
                            roll.kappa_pct,
                            roll.state,
                        )?;
                        Ok::<f64, String>((p.fy - m.fy) / (2.0 * half_step))
                    };
                let hfy_fd_05 = hfy_fd(0.5, &mut tyre, &mut fast)?;
                let hfy_fd_01 = hfy_fd(0.1, &mut tyre, &mut fast)?;
                println!(
                    "{},{:.0},{:.0},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},ok",
                    corner.name(),
                    pressure,
                    load,
                    cfy_ad,
                    cfy_fd_05,
                    cfy_fd_01,
                    hfy_ad,
                    hfy_fd_05,
                    hfy_fd_01,
                    roll.kappa_pct,
                    roll.fx,
                    roll.torque
                );
            }
        }
    }
    Ok(())
}
