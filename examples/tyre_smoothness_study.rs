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

static SPEED: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); // [m/s]
fn speed() -> f64 {
    *SPEED.get().unwrap()
}
const DEG: f64 = std::f64::consts::PI / 180.0; // [rad/deg]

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
    data.chassis.u = M::c(speed());
    let d = data.tyres.at_mut(tyre.corner());
    d.u = M::c(speed());
    let effective_speed = speed().hypot(tyre.structural.standstill_speed());
    d.v = M::c(effective_speed) * (alpha_deg * M::c(DEG)).tan();
    d.omega = M::c(speed()) / d.r * (M::c(1.0) + M::c(0.01) * kappa_pct);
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

/// Force-neutral rolling at zero slip angle (the Hfy operating point).
fn force_neutral_point(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    gamma_deg: f64,
    initial_kappa_pct: f64,
    initial_state: [f64; 3],
) -> Result<Point, String> {
    force_neutral_point_at_slip(
        tyre,
        bus,
        load,
        0.0,
        gamma_deg,
        initial_kappa_pct,
        initial_state,
    )
}

/// At any slip angle [deg], solve kappa [%] such that equilibrium Fx = 0 N.
fn force_neutral_point_at_slip(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    alpha_deg: f64,
    gamma_deg: f64,
    initial_kappa_pct: f64,
    initial_state: [f64; 3],
) -> Result<Point, String> {
    const FORCE_TOL: f64 = 0.0001; // [N]
    let mut lower = carcass_point(
        tyre,
        bus,
        load,
        alpha_deg,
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
        alpha_deg,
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
            alpha_deg,
            gamma_deg,
            upper.kappa_pct + step,
            upper.state,
        )?;
    }
    Err(format!(
        "no force-neutral solution at Fz={load} N, gamma={gamma_deg} deg, alpha={alpha_deg} deg"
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
    kappa_pct: f64,
    gamma0: f64,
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
        Diff::c(gamma0),
        Diff::c(kappa_pct),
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
    gamma0: f64,
) -> Option<f64> {
    let mut gamma = Diff::c(gamma0);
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

// Sweep physical switches independently; retain the original definitions of
// Cfy and force-neutral Hfy. No post-processing smoothing.
fn configure(setup: &mut ConfigurationParser, corner: Corner, pressure: f64, case: &str) {
    let root = format!("tyres.{}", corner.name());
    let nominal_mu = setup.get(&format!("{root}.mu_static"), 1.956);
    let mut set = |key: &str, value: f64| {
        setup.set(&format!("{root}.{key}"), value);
    };
    set("inflation_pressure", pressure * 6894.757293168);
    if case.contains("old_mu") {
        set("mu_static", nominal_mu / 1.20);
    }
    // Full spin slip: the model multiplies by (1 - epsilon).
    set("eps_gamma_x", 0.0);
    set("eps_gamma_y", 0.0);
    set(
        "use_uniform_membrane_pressure",
        f64::from(case.contains("membrane_pressure")),
    );
    set(
        "shell_flattening_x",
        if ["no_x", "no_flatten", "no_roll_no_flatten"].contains(&case) {
            0.0
        } else {
            1.0
        },
    );
    set(
        "shell_flattening_y",
        if ["no_y", "no_flatten", "no_roll_no_flatten"].contains(&case) {
            0.0
        } else {
            1.0
        },
    );
    set(
        "use_shell_contact_roll",
        if case.starts_with("no_roll") { 0.0 } else { 1.0 },
    );
    set(
        "nrows",
        if case == "rows32" {
            32.0
        } else if case == "fine_mesh" {
            32.0
        } else {
            16.0
        },
    );
    set(
        "nnodes_x",
        if case == "nodes32" {
            32.0
        } else if case == "nodes64" || case == "fine_mesh" {
            64.0
        } else {
            16.0
        },
    );
    set(
        "rib_shoulder_refinement",
        if case == "uniform_rows" { 0.0 } else { 0.65 },
    );
    // The baseline retains the previous setup; all alternative mesh cases
    // explicitly use uniform longitudinal integration.
    set(
        "brush_adaptive_mesh",
        if case == "adaptive" { 1.0 } else { 0.0 },
    );
    set(
        "shell_pressure_smoothing",
        if case.contains("smooth50") {
            0.50
        } else if case.contains("smooth30") {
            0.30
        } else if case.contains("smooth15") {
            0.15
        } else {
            0.0
        },
    );
    if case.contains("transition20") {
        set("brush_transition_fraction", 0.2);
    }
    if case.contains("transition50") {
        set("brush_transition_fraction", 0.5);
    }
    if case == "full_adhesion" {
        set("mu_static", 100.0);
        set("friction_contact_pressure_slope", 0.0);
    }
    if case == "no_flash" {
        set("friction_hot_ratio", 1.0);
        set("thermal.contact_flash_grip_feedback", 0.0);
    }
    if case.contains("transition10") {
        set("brush_transition_fraction", 0.1);
    }
    if case.contains("transition30") {
        set("brush_transition_fraction", 0.3);
    }
    if case == "pressure2" {
        set("longitudinal_pressure_exponent", 2.0);
    }
    if case == "pressure6" {
        set("longitudinal_pressure_exponent", 6.0);
    }
    if case == "no_roll_kinematic" {
        set("camber_lateral_roll_factor", 0.0);
    }
    if case == "modes12" {
        set("shell_flattening_modes", 12.0);
    }
    // Independent audit switches on the corrected strain + C2 brush model.
    if case.starts_with("candidate") {
        set("shell_pressure_smoothing", 0.50);
        set("brush_transition_fraction", 0.20);
    }
    if case.contains("shoulder") {
        set("footprint_shoulder_transition_m", 0.0003);
    }
    if case.contains("smooth30") {
        set("shell_pressure_smoothing", 0.30);
    }
    if case.contains("smooth70") {
        set("shell_pressure_smoothing", 0.70);
    }
    if case.contains("smooth100") {
        set("shell_pressure_smoothing", 1.00);
    }
    if case.contains("exact_pressure") {
        set("shell_pressure_smoothing", 0.0);
    }
    if case.contains("no_warp") {
        set("use_belt_width_warp", 0.0);
    }
    if case.contains("no_axial_foundation") {
        set("use_longitudinal_belt_foundation", 0.0);
    }
    if case.contains("no_axial_strain") {
        set("use_longitudinal_belt_foundation", 0.0);
    }
    if case.contains("no_roll") {
        set("use_shell_contact_roll", 0.0);
    }
    if case.contains("no_roll_kinematic") {
        set("use_shell_contact_roll", 1.0);
        set("camber_lateral_roll_factor", 0.0);
    }
    if case.contains("direct_pressure") {
        set("compress_shell_pressure", 0.0);
    }
    if case.contains("table_pressure") {
        set("tabulate_shell_contact_kernel", 1.0);
    }
    if case.contains("projection32") {
        set("shell_projection_modes", 32.0);
    }
    if case.contains("roll32") {
        set("shell_roll_modes", 32.0);
    }
    if case.contains("no_casing") {
        set("use_membrane_casing_patch", 0.0);
    }
    if case.contains("clt_casing") {
        set("use_clt_bending_patch", 1.0);
    }
    if case.contains("coupled") {
        set("use_coupled_shell_contact", 1.0);
    }
    if case.contains("no_pressure_slope") {
        set("friction_contact_pressure_slope", 0.0);
    }
    if case.contains("pure_adhesion") {
        set("mu_static", 100.0);
        set("friction_contact_pressure_slope", 0.0);
    }
    if case.contains("uniform_rows") {
        set("rib_shoulder_refinement", 0.0);
    }
    if case.contains("rows32") {
        set("nrows", 32.0);
    }
    if case.contains("nodes32") {
        set("nnodes_x", 32.0);
    }
    if case.contains("nodes64") {
        set("nnodes_x", 64.0);
    }
    if case.contains("flat_modes12") {
        set("shell_flattening_modes", 12.0);
    }
    if case.contains("live_shear") {
        set("use_live_belt_shear", 1.0);
    }
    if case.contains("no_xflat") {
        set("shell_flattening_x", 0.0);
    }
    if case.contains("no_yflat") {
        set("shell_flattening_y", 0.0);
    }
    if case.contains("no_flat") {
        set("shell_flattening_x", 0.0);
        set("shell_flattening_y", 0.0);
    }
    if case.contains("annular") {
        setup.set_string("tyres.longitudinal_stiffness_model", "annular");
    }
}

/// Case-specific peak of positive slip angle: maximise -Fy/Fz, without
/// holding wheel slip fixed. A coarse global search is followed by two
/// refinements, with every point re-equilibrated and Fx-neutral.
fn lateral_peak(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    gamma_deg: f64,
) -> Result<(f64, Point, f64), String> {
    const COARSE_STEP_DEG: f64 = 0.5;
    const COARSE_MAX_DEG: f64 = 16.0;
    let mut last = force_neutral_point_at_slip(tyre, bus, load, 0.0, gamma_deg, 0.0, [0.0; 3])?;
    let mut best = (0.0, last);
    let mut end = last;
    for i in 1..=(COARSE_MAX_DEG / COARSE_STEP_DEG) as usize {
        let alpha = i as f64 * COARSE_STEP_DEG;
        last = force_neutral_point_at_slip(
            tyre,
            bus,
            load,
            alpha,
            gamma_deg,
            last.kappa_pct,
            last.state,
        )?;
        if last.fy < best.1.fy {
            best = (alpha, last);
        }
        end = last;
    }
    // Never describe a boundary point as an identified peak.
    if best.0 == 0.0 || best.0 >= COARSE_MAX_DEG - COARSE_STEP_DEG {
        return Err(format!(
            "peak not bracketed (Fz={load}, gamma={gamma_deg}, alpha={})",
            best.0
        ));
    }
    let coarse_alpha = best.0;
    for (step, radius) in [(0.05_f64, COARSE_STEP_DEG), (0.01_f64, 0.05_f64)] {
        let centre = best.0;
        last = best.1;
        for i in -(radius / step).round() as i32..=(radius / step).round() as i32 {
            let alpha = centre + i as f64 * step;
            last = force_neutral_point_at_slip(
                tyre,
                bus,
                load,
                alpha,
                gamma_deg,
                last.kappa_pct,
                last.state,
            )?;
            if last.fy < best.1.fy {
                best = (alpha, last);
            }
        }
    }
    // Ensure the upper boundary is below the peak (not monotonic saturation).
    if end.fy <= best.1.fy {
        return Err("failed to bracket peak at the upper slip-angle boundary".into());
    }
    Ok((best.0, best.1, coarse_alpha))
}

/// Dense rib-wise normal-loading profiles, separated from unloaded crown
/// transport and spin slip. These derivatives are road-projected displacement
/// gradients [-], not the full shell Laminate meridional strain tensor.
fn write_flattening(
    tyre: &mut Tyre<NaturalShape>,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    gamma_deg: f64,
    case: &str,
    pressure: f64,
) -> Result<(), String> {
    const INTERVALS: usize = 100;
    const H: f64 = 1e-6; // [m] centred difference of the exact Fourier profile
    set_inputs(tyre, bus, load, 0.0, gamma_deg, 0.0, [0.0; 3]);
    let corner = tyre.corner();
    let data = bus.data_mut().tyres.at_mut(corner);
    let passage = tyre
        .contact_patch
        .normal_load_flattening_passage::<Fast>(data)
        .ok_or("normal-load shell flattening unavailable")?;
    let actual_fz = data.f_z;
    let total = passage
        .ribs
        .iter()
        .map(|r| r.normal_force)
        .sum::<f64>();
    assert!((total - actual_fz).abs() < 1e-6 * load);
    // Rib-averaged transverse gradient at the same physical x. This is a
    // diagnostic derivative of road-projected D_y, not meridional shell strain.
    for (rib_index, rib) in passage.ribs.iter().enumerate() {
        if rib.length <= 0.0 || rib.normal_force <= 0.0 {
            continue;
        }
        for j in 0..=INTERVALS {
            let x = rib.length * (j as f64 / INTERVALS as f64 - 0.5);
            let at = |i, x| {
                passage
                    .normal_load_flattening_at(i, x)
                    .expect("flattening profile")
            };
            let [dx, dy] = at(rib_index, x);
            let [dxp, dyp] = at(rib_index, x + H);
            let [dxm, dym] = at(rib_index, x - H);
            let dxdx = (dxp - dxm) / (2.0 * H);
            let dydx = (dyp - dym) / (2.0 * H);
            let lo = rib_index.saturating_sub(1);
            let hi = (rib_index + 1).min(passage.ribs.len() - 1);
            let dy_dy = (at(hi, x)[1] - at(lo, x)[1]) / (passage.ribs[hi].center - passage.ribs[lo].center);
            assert!([dx, dy, dxdx, dydx, dy_dy]
                .iter()
                .all(|v| v.is_finite()));
            println!("{case},{},{pressure},{load},{gamma_deg},{rib_index},{x},{},{},{},{dx},{dy},{dxdx},{dydx},{dy_dy},{actual_fz}", corner.name(), rib.center, rib.length, rib.width);
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let case = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "baseline".into());
    let pressure = std::env::args()
        .nth(2)
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(25.0);
    let step = std::env::args()
        .nth(3)
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(250);
    let speed_kph = std::env::args()
        .nth(5)
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(100.0);
    SPEED.set(speed_kph / 3.6).unwrap();
    let gamma0 = std::env::args()
        .nth(6)
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(0.0);
    let min_load = std::env::args()
        .nth(7)
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(1000);
    let max_load = std::env::args()
        .nth(8)
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(12000);
    let target_corner = std::env::args()
        .nth(9)
        .filter(|name| name != "all");
    let output_mode = std::env::args().nth(10);
    let pressure_panels = output_mode.as_deref() == Some("panels");
    let peak_mode = output_mode.as_deref() == Some("peak");
    let flattening_mode = output_mode.as_deref() == Some("flattening");
    let fd_step = std::env::args()
        .nth(4)
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(0.05);
    if peak_mode {
        println!("case,corner,pressure_psi,fz_N,gamma_deg,peak_alpha_deg,kappa_pct,fx_N,fy_N,peak_mu,reference_mu,coarse_alpha_deg");
    } else if flattening_mode {
        println!("case,corner,pressure_psi,fz_N,gamma_deg,rib,x_m,y_m,rib_length_m,rib_width_m,dx_flat_m,dy_flat_m,dDx_dx,dDy_dx,dDy_dy,actual_fz_N");
    } else if pressure_panels {
        println!("case,corner,pressure_psi,fz_N,gamma_deg,rib_x_m,rib_y_m,panel_length_m,rib_width_m,pressure_Pa,flattening_x_m,flattening_y_m,fx_N,kappa_pct,actual_fz_N,area_m2");
    } else {
        println!("case,corner,pressure_psi,fz_N,cfy_ad,hfy_ad,cfy_fd,hfy_fd,fx_N,kappa_pct,area_m2,length_m,width_m,stick_fraction,sliding_load_fraction,fy_N,fx_at_zero_kappa_N,cfy_neutral_ad,status");
    }
    for corner in [Corner::FrontLeft, Corner::RearLeft] {
        if target_corner
            .as_ref()
            .is_some_and(|name| name != corner.name())
        {
            continue;
        }
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json"))?;
        configure(&mut setup, corner, pressure, &case);
        let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
        let mut fast = Bus::new::<Fast>(VehicleBus::default());
        let mut diff = Bus::new::<Diff>(VehicleBus::default());
        tyre.parametrise(&mut fast, &setup);
        tyre.parametrise(&mut diff, &setup);
        assert_eq!(
            tyre.structural.camber_radius_reduction, 0.0,
            "full spin slip required"
        );
        assert_eq!(
            tyre.structural.camber_curvature_reduction, 0.0,
            "full spin slip required"
        );
        if case.contains("no_bending") {
            tyre.structural.bending_compliance_scale = 0.0;
        }
        if case.contains("rigid_yaw") {
            tyre.structural.torsional_stiffness_scale = 1e6;
        }
        if case.contains("rigid_lateral") {
            tyre.structural.lateral_stiffness_scale *= 1e6;
        }
        if case.contains("no_axial_strain") {
            tyre.structural.belt_strain_factor = 0.0;
        }
        let mut previous = [0.0; 3];
        let mut loads: Vec<_> = (min_load..=max_load).step_by(step).collect();
        if case.contains("descending") {
            loads.reverse();
        }
        for load_n in loads {
            let load = load_n as f64;
            if peak_mode {
                // Positive slip angle only; signed camber covers both
                // reinforcing and opposing directions by tyre symmetry.
                let angles: Vec<f64> = if case.contains("old_mu") {
                    vec![-3.0, 0.0, 3.0]
                } else {
                    (-10..=10).map(|i| i as f64 * 0.5).collect()
                };
                for gamma in angles {
                    let (alpha, peak, coarse_alpha) = lateral_peak(&mut tyre, &mut fast, load, gamma)?;
                    let reference_mu = fast.data().tyres.at(corner).mu_static;
                    assert!(peak.fx.abs() < 0.0001);
                    println!("{case},{},{pressure},{load},{gamma},{alpha},{},{},{},{},{reference_mu},{coarse_alpha}", corner.name(), peak.kappa_pct, peak.fx, peak.fy, -peak.fy / load);
                }
                continue;
            }
            if flattening_mode {
                write_flattening(
                    &mut tyre, &mut fast, load, gamma0, &case, pressure,
                )?;
                continue;
            }
            if pressure_panels {
                // Use the same force-neutral equilibrium as Hfy, then export
                // the actual integrated brush panels (no reconstructed or
                // interpolated pressure distribution).
                let roll = force_neutral_point(&mut tyre, &mut fast, load, gamma0, 0.0, previous)?;
                previous = roll.state;
                set_inputs(
                    &mut tyre,
                    &mut fast,
                    load,
                    0.0,
                    gamma0,
                    roll.kappa_pct,
                    roll.state,
                );
                let panels = tyre.contact_stresses(&mut fast);
                let d = fast.data().tyres.at(corner);
                let normal: f64 = panels
                    .iter()
                    .map(|p| p.pressure * p.length * p.width)
                    .sum();
                assert!(
                    (normal - d.f_z).abs() < (1e-8 * load).max(1e-6),
                    "panel load {normal} does not match Fz {}",
                    d.f_z
                );
                assert!(panels
                    .iter()
                    .all(|p| p.pressure.is_finite() && p.pressure >= 0.0));
                for p in panels {
                    println!(
                        "{case},{},{pressure},{load},{gamma0},{},{},{},{},{},{},{},{},{},{},{}",
                        corner.name(),
                        p.x,
                        p.y,
                        p.length,
                        p.width,
                        p.pressure,
                        p.flattening_x,
                        p.flattening_y,
                        roll.fx,
                        roll.kappa_pct,
                        d.f_z,
                        d.contact_patch_area
                    );
                }
                continue;
            }
            let result = (|| -> Result<[f64; 14], String> {
                let zero = carcass_point(
                    &mut tyre, &mut fast, load, 0.0, gamma0, 0.0, previous,
                )?;
                if case.contains("warm") || case.contains("descending") {
                    previous = zero.state;
                }
                let cfy = -automatic_cfy(
                    &mut tyre, &mut diff, load, zero.state, 0.0, gamma0,
                )
                .ok_or("singular Cfy")?;
                let roll = force_neutral_point(
                    &mut tyre, &mut fast, load, gamma0, 0.0, zero.state,
                )?;
                let cfy_neutral = -automatic_cfy(
                    &mut tyre,
                    &mut diff,
                    load,
                    roll.state,
                    roll.kappa_pct,
                    gamma0,
                )
                .ok_or("singular neutral Cfy")?;
                let hfy = automatic_hfy(
                    &mut tyre,
                    &mut diff,
                    load,
                    roll.state,
                    roll.kappa_pct,
                    gamma0,
                )
                .ok_or("singular Hfy")?;
                let d = fast.data().tyres.at(corner);
                let out = [
                    d.contact_patch_area,
                    d.contact_patch_length,
                    d.contact_patch_width,
                    d.sticking_length_fraction,
                    d.sliding_load_fraction,
                    roll.fy,
                ];
                let h = fd_step;
                let cp = carcass_point(
                    &mut tyre, &mut fast, load, h, gamma0, 0.0, zero.state,
                )?;
                let cm = carcass_point(
                    &mut tyre, &mut fast, load, -h, gamma0, 0.0, zero.state,
                )?;
                let hp = force_neutral_point(
                    &mut tyre,
                    &mut fast,
                    load,
                    gamma0 + h,
                    roll.kappa_pct,
                    roll.state,
                )?;
                let hm = force_neutral_point(
                    &mut tyre,
                    &mut fast,
                    load,
                    gamma0 - h,
                    roll.kappa_pct,
                    roll.state,
                )?;
                Ok([
                    cfy,
                    hfy,
                    -(cp.fy - cm.fy) / (2.0 * h),
                    (hp.fy - hm.fy) / (2.0 * h),
                    roll.fx,
                    roll.kappa_pct,
                    out[0],
                    out[1],
                    out[2],
                    out[3],
                    out[4],
                    out[5],
                    zero.fx,
                    cfy_neutral,
                ])
            })();
            match result {
                Ok(v) => println!(
                    "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},ok",
                    case,
                    corner.name(),
                    pressure,
                    load,
                    v[0],
                    v[1],
                    v[2],
                    v[3],
                    v[4],
                    v[5],
                    v[6],
                    v[7],
                    v[8],
                    v[9],
                    v[10],
                    v[11],
                    v[12],
                    v[13]
                ),
                Err(error) => {
                    eprintln!("{case}, {}, {load}: {error}", corner.name());
                    println!(
                        "{},{},{},{},,,,,,,,,,,,,,,error",
                        case,
                        corner.name(),
                        pressure,
                        load
                    );
                }
            }
        }
    }
    Ok(())
}
