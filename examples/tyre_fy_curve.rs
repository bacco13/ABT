//! Plot fixed-carcass brush forces and fully converged tyre forces.
//!
//! `cargo run --release --example tyre_fy_curve -- tyre_fy_curves.svg`

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Tyre, TyreEquilibriumSolver};

type Fast = Passive<f64>;
const SPEED: f64 = 30.0; // [m/s] wheel-centre longitudinal velocity
const LOADS: [f64; 4] = [2_000.0, 4_000.0, 6_000.0, 8_000.0]; // [N] normal loads
const COLORS: [&str; 4] = ["#2463a6", "#d97706", "#238636", "#8d3db7"];
const ALPHA_MAX_DEG: f64 = 12.0; // [deg] largest absolute slip angle
const ALPHA_MAX: f64 = ALPHA_MAX_DEG * std::f64::consts::PI / 180.0; // [rad] model-input range
const FORCE_MAX: f64 = 16_000.0; // [N] plot scale

#[derive(Clone, Copy)]
struct Point {
    angle: f64,                           // [rad] slip angle
    fixed_brush_force: f64,               // [N] brush target at dx = dy = dtheta = 0
    fixed_tyre_force: f64,                // [N] carcass output at dx = dy = dtheta = 0
    fixed_mu: f64,                        // [-] effective friction with the carcass fixed
    equilibrium_force: Option<f64>,       // [N] converged carcass force
    equilibrium_brush_force: Option<f64>, // [N] converged brush force
    equilibrium_mu: Option<f64>,          // [-] load-weighted effective friction
    max_carcass_derivative: Option<f64>,  // [m/s or rad/s] maximum absolute derivative
    force_error: Option<[f64; 3]>,        // [N, N, N m] force and moment balance
    carcass_rates: Option<[f64; 3]>,      // [m/s, m/s, rad/s] carcass rates
    state: Option<[f64; 3]>,              // [m, m, rad] converged carcass states
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let svg_path = std::env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("tyre_fy_curves.svg"));
    let csv_path = svg_path.with_extension("csv");
    let solver = TyreEquilibriumSolver::default();
    let source = std::env::args().nth(2).map_or_else(
        || Ok(include_str!("../setup_01.json").to_owned()),
        fs::read_to_string,
    )?;
    let setup = ConfigurationParser::from_json(&source)?;
    let mut curves = Vec::new();
    let mut zero_speed_friction = 0.0;
    let mut csv = String::from("fz_N,alpha_rad,fixed_brush_fy_N,fixed_carcass_fy_N,fixed_mu,equilibrium_fy_N,equilibrium_brush_fy_N,equilibrium_mu,max_carcass_rate,dx_m,dy_m,dtheta_rad,dx_dot_mps,dy_dot_mps,dtheta_dot_radps,fx_error_N,fy_error_N,mz_error_Nm,status\n");

    let mut angles = vec![0.0, 1.0_f64.to_radians()];
    angles.extend((2..=50).map(|i| ALPHA_MAX_DEG * i as f64 / 50.0_f64 * (std::f64::consts::PI / 180.0)));
    let positive_count = angles.len();
    angles.extend(
        angles
            .clone()
            .into_iter()
            .skip(1)
            .map(|angle| -angle),
    );

    for load in LOADS {
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &setup);
        let d = bus.data().tyres.at(Corner::FrontLeft);
        zero_speed_friction = d.mu_static;
        let mut points = Vec::new();
        let mut previous_state = [0.0; 3];
        // Continue from zero towards each end of the curve. This follows the
        // nearby equilibrium branch when multiple roots are present.
        for (index, &angle) in angles.iter().enumerate() {
            if index == positive_count {
                previous_state = [0.0; 3];
            }
            {
                let data = bus.data_mut();
                data.chassis.u = SPEED;
                let corner = data.tyres.at_mut(Corner::FrontLeft);
                corner.u = SPEED;
                // The model uses u_safe in its slip-angle definition.
                corner.v = (SPEED * SPEED + tyre.structural.standstill_speed.powi(2)).sqrt() * angle.tan();
                corner.omega = SPEED / corner.r;
                corner.r_loaded = corner.r - load / corner.k_z;
                corner.w = 0.0;
                corner.w_corner = 0.0;
                corner.dx = 0.0;
                corner.dy = 0.0;
                corner.dtheta = 0.0;
            }
            tyre.kinematics(&mut bus);
            tyre.vertical_force(&mut bus);
            tyre.contact_patch(&mut bus);
            tyre.compound(&mut bus);
            tyre.forces(&mut bus);
            tyre.dynamics(&mut bus);
            let data = bus.data().tyres.at(Corner::FrontLeft);
            let fixed_brush_force = data.f_y_brush;
            let fixed_tyre_force = data.f_y;
            let fixed_mu = data.muy;
            {
                let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                (d.dx, d.dy, d.dtheta) = (
                    previous_state[0],
                    previous_state[1],
                    previous_state[2],
                );
            }
            let result = solver.solve(&mut tyre, &mut bus);
            let (point, status) = match result {
                Ok(report) => {
                    let data = bus.data().tyres.at(Corner::FrontLeft);
                    previous_state = [data.dx, data.dy, data.dtheta];
                    (
                        Point {
                            angle,
                            fixed_brush_force,
                            fixed_tyre_force,
                            fixed_mu,
                            equilibrium_force: Some(data.f_y),
                            equilibrium_brush_force: Some(data.f_y_brush),
                            equilibrium_mu: Some(data.muy),
                            max_carcass_derivative: Some(max_abs(report.carcass_derivatives)),
                            force_error: Some(report.force_error),
                            carcass_rates: Some(report.carcass_derivatives),
                            state: Some([data.dx, data.dy, data.dtheta]),
                        },
                        "converged",
                    )
                }
                Err(error) => {
                    eprintln!("No equilibrium at Fz={load:.0} N, alpha={angle:.3}: {error}");
                    (
                        Point {
                            angle,
                            fixed_brush_force,
                            fixed_tyre_force,
                            fixed_mu,
                            equilibrium_force: None,
                            equilibrium_brush_force: None,
                            equilibrium_mu: None,
                            max_carcass_derivative: None,
                            force_error: None,
                            carcass_rates: None,
                            state: None,
                        },
                        "not_converged",
                    )
                }
            };
            let state = point.state.unwrap_or([f64::NAN; 3]);
            let rates = point.carcass_rates.unwrap_or([f64::NAN; 3]);
            let errors = point.force_error.unwrap_or([f64::NAN; 3]);
            writeln!(
                csv,
                "{load:.0},{angle:.8},{:.9},{:.9},{:.9},{},{},{},{},{},{},{},{},{},{},{},{},{},{status}",
                point.fixed_brush_force,
                point.fixed_tyre_force,
                point.fixed_mu,
                csv_number(point.equilibrium_force),
                csv_number(point.equilibrium_brush_force),
                csv_number(point.equilibrium_mu),
                csv_number(point.max_carcass_derivative),
                csv_number(point.state.map(|_| state[0])),
                csv_number(point.state.map(|_| state[1])),
                csv_number(point.state.map(|_| state[2])),
                csv_number(point.carcass_rates.map(|_| rates[0])),
                csv_number(point.carcass_rates.map(|_| rates[1])),
                csv_number(point.carcass_rates.map(|_| rates[2])),
                csv_number(point.force_error.map(|_| errors[0])),
                csv_number(point.force_error.map(|_| errors[1])),
                csv_number(point.force_error.map(|_| errors[2]))
            )?;
            points.push(point);
        }
        points.sort_by(|a, b| a.angle.total_cmp(&b.angle));
        curves.push(points);
    }

    let mut svg = String::new();
    writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1800\" height=\"600\" viewBox=\"0 0 1800 600\">"
    )?;
    svg.push_str(
        "<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g font-family=\"sans-serif\" fill=\"#222\">\n",
    );
    svg.push_str("<text x=\"900\" y=\"32\" text-anchor=\"middle\" font-size=\"22\">Tyre force and friction versus slip angle, 30 m/s</text>\n");
    write_panel(
        &mut svg,
        75.0,
        "Carcass states fixed at zero",
        &curves,
        |p| Some(p.fixed_brush_force),
    )?;
    write_friction_panel(&mut svg, 1245.0, &curves, zero_speed_friction)?;
    write_panel(
        &mut svg,
        660.0,
        "Carcass states at equilibrium",
        &curves,
        |p| p.equilibrium_force,
    )?;
    if let Some(force) = curves.last().and_then(|points| {
        points
            .iter()
            .find(|p| (p.angle - 1.0_f64.to_radians()).abs() < 1e-12)
            .and_then(|p| p.equilibrium_force)
    }) {
        writeln!(svg, "<text x=\"900\" y=\"545\" text-anchor=\"middle\" font-size=\"13\" fill=\"{}\">8 kN, 1°: Fy = {force:.0} N</text>", COLORS[3])?;
    }
    svg.push_str("<text x=\"315\" y=\"560\" text-anchor=\"middle\" font-size=\"13\">Solid: TreadSim brush target; dashed: carcass output = 0</text>\n");
    svg.push_str("<text x=\"900\" y=\"560\" text-anchor=\"middle\" font-size=\"13\">Carcass = brush at converged points; gaps = no convergence</text>\n");
    svg.push_str("<text x=\"1475\" y=\"560\" text-anchor=\"middle\" font-size=\"13\">Dashed: zero-speed friction coefficient μ0</text>\n</g></svg>\n");
    fs::write(&svg_path, svg)?;
    fs::write(&csv_path, csv)?;
    println!(
        "Wrote {} and {}",
        svg_path.display(),
        csv_path.display()
    );
    Ok(())
}

fn csv_number(value: Option<f64>) -> String {
    value
        .map(|number| format!("{number:.9e}"))
        .unwrap_or_default()
}

fn max_abs<const N: usize>(values: [f64; N]) -> f64 {
    values
        .into_iter()
        .fold(0.0, |max, value| max.max(value.abs()))
}

fn write_panel(
    svg: &mut String,
    left: f64,
    title: &str,
    curves: &[Vec<Point>],
    value: fn(&Point) -> Option<f64>,
) -> std::fmt::Result {
    let top = 90.0;
    let width = 460.0;
    let height = 390.0;
    let map_x = |alpha: f64| left + (alpha + ALPHA_MAX) / (2.0 * ALPHA_MAX) * width;
    let map_y = |force: f64| top + (FORCE_MAX - force) / (2.0 * FORCE_MAX) * height;
    writeln!(
        svg,
        "<text x=\"{}\" y=\"65\" text-anchor=\"middle\" font-size=\"16\">{title}</text>",
        left + width / 2.0
    )?;
    for tick in -4..=4 {
        let fy = tick as f64 * 4_000.0;
        let y = map_y(fy);
        writeln!(svg, "<line x1=\"{left}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#ddd\"/><text x=\"{}\" y=\"{}\" text-anchor=\"end\" font-size=\"12\">{fy:.0}</text>", left + width, left - 8.0, y + 4.0)?;
    }
    for tick in -2..=2 {
        let angle_degrees = tick as f64 * (ALPHA_MAX_DEG / 2.0);
        let angle_radians = angle_degrees.to_radians();
        let x = map_x(angle_radians);
        writeln!(svg, "<line x1=\"{x}\" y1=\"{top}\" x2=\"{x}\" y2=\"{}\" stroke=\"#ddd\"/><text x=\"{x}\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\">{angle_degrees:.0}°</text>", top + height, top + height + 20.0)?;
    }
    writeln!(svg, "<rect x=\"{left}\" y=\"{top}\" width=\"{width}\" height=\"{height}\" fill=\"none\" stroke=\"#333\"/>")?;
    for (index, points) in curves.iter().enumerate() {
        let mut segment = Vec::new();
        for point in points {
            if let Some(force) = value(point) {
                segment.push(format!(
                    "{:.2},{:.2}",
                    map_x(point.angle),
                    map_y(force)
                ));
            } else if !segment.is_empty() {
                writeln!(
                    svg,
                    "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.5\" points=\"{}\"/>",
                    COLORS[index],
                    segment.join(" ")
                )?;
                segment.clear();
            }
        }
        if !segment.is_empty() {
            writeln!(
                svg,
                "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.5\" points=\"{}\"/>",
                COLORS[index],
                segment.join(" ")
            )?;
        }
        if left > 100.0 && LOADS[index] == 8_000.0 {
            if let Some(point) = points
                .iter()
                .find(|p| (p.angle - 1.0_f64.to_radians()).abs() < 1e-12)
            {
                if let Some(force) = value(point) {
                    let x = map_x(point.angle);
                    let y = map_y(force);
                    writeln!(svg, "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"4\" fill=\"{}\"><title>8 kN, 1°: Fy = {force:.0} N</title></circle>", COLORS[index])?;
                }
            }
        }
        writeln!(
            svg,
            "<text x=\"{}\" y=\"{}\" font-size=\"13\" fill=\"{}\">Fz = {:.0} N</text>",
            left + 300.0,
            top + 24.0 + 18.0 * index as f64,
            COLORS[index],
            LOADS[index]
        )?;
    }
    if left < 100.0 {
        let zero = map_y(0.0);
        writeln!(svg, "<line x1=\"{left}\" y1=\"{zero}\" x2=\"{}\" y2=\"{zero}\" stroke=\"#222\" stroke-width=\"1.5\" stroke-dasharray=\"5 5\"/>", left + width)?;
    }
    writeln!(
        svg,
        "<text x=\"{}\" y=\"525\" text-anchor=\"middle\" font-size=\"14\">Slip angle α (deg, ±12°)</text>",
        left + width / 2.0
    )?;
    writeln!(svg, "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 {} {})\" font-size=\"14\">Lateral force Fy (N)</text>", left - 55.0, top + height / 2.0, left - 55.0, top + height / 2.0)?;
    Ok(())
}

fn write_friction_panel(
    svg: &mut String,
    left: f64,
    curves: &[Vec<Point>],
    zero_speed_friction: f64,
) -> std::fmt::Result {
    let top = 90.0;
    let width = 460.0;
    let height = 390.0;
    let map_x = |alpha: f64| left + (alpha + ALPHA_MAX) / (2.0 * ALPHA_MAX) * width;
    let map_y = |mu: f64| top + (2.0 - mu) / 2.0 * height;
    writeln!(svg, "<text x=\"{}\" y=\"65\" text-anchor=\"middle\" font-size=\"16\">Effective lateral friction at equilibrium</text>", left + width / 2.0)?;
    for tick in 0..=4 {
        let mu = tick as f64 * 0.5;
        let y = map_y(mu);
        writeln!(svg, "<line x1=\"{left}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#ddd\"/><text x=\"{}\" y=\"{}\" text-anchor=\"end\" font-size=\"12\">{mu:.1}</text>", left + width, left - 8.0, y + 4.0)?;
    }
    for tick in -2..=2 {
        let angle_degrees = tick as f64 * (ALPHA_MAX_DEG / 2.0);
        let angle_radians = angle_degrees.to_radians();
        let x = map_x(angle_radians);
        writeln!(svg, "<line x1=\"{x}\" y1=\"{top}\" x2=\"{x}\" y2=\"{}\" stroke=\"#ddd\"/><text x=\"{x}\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\">{angle_degrees:.0}°</text>", top + height, top + height + 20.0)?;
    }
    {
        let (mu, label) = (zero_speed_friction, "zero speed");
        let y = map_y(mu);
        writeln!(svg, "<line x1=\"{left}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#777\" stroke-dasharray=\"5 5\"/><text x=\"{}\" y=\"{}\" font-size=\"11\" fill=\"#555\">{label} {mu:.2}</text>", left + width, left + 5.0, y - 5.0)?;
    }
    writeln!(svg, "<rect x=\"{left}\" y=\"{top}\" width=\"{width}\" height=\"{height}\" fill=\"none\" stroke=\"#333\"/>")?;
    for (index, points) in curves.iter().enumerate() {
        let mut segment = Vec::new();
        for point in points {
            if let Some(mu) = point.equilibrium_mu {
                segment.push(format!(
                    "{:.2},{:.2}",
                    map_x(point.angle),
                    map_y(mu)
                ));
            } else if !segment.is_empty() {
                writeln!(
                    svg,
                    "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.5\" points=\"{}\"/>",
                    COLORS[index],
                    segment.join(" ")
                )?;
                segment.clear();
            }
        }
        if !segment.is_empty() {
            writeln!(
                svg,
                "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.5\" points=\"{}\"/>",
                COLORS[index],
                segment.join(" ")
            )?;
        }
    }
    writeln!(
        svg,
        "<text x=\"{}\" y=\"525\" text-anchor=\"middle\" font-size=\"14\">Slip angle α (deg, ±12°)</text>",
        left + width / 2.0
    )?;
    writeln!(svg, "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 {} {})\" font-size=\"14\">Friction coefficient μy (-)</text>", left - 45.0, top + height / 2.0, left - 45.0, top + height / 2.0)?;
    Ok(())
}
