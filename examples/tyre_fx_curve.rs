//! Plot pure-longitudinal brush targets and equilibrated tyre forces.
//!
//! `cargo run --release --example tyre_fx_curve -- tyre_fx_curves.svg`
//! The independent input is wheel angular speed; slip ratio is a plot label.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Tyre, TyreEquilibriumSolver};

type Fast = Passive<f64>;
const SPEED: f64 = 30.0; // [m/s] imposed wheel-centre speed
const MAX_SLIP: f64 = 0.15; // [-] maximum absolute imposed slip ratio
const FORCE_LIMIT: f64 = 16_000.0; // [N] force-axis scale
const LOADS: [f64; 4] = [2_000.0, 4_000.0, 6_000.0, 8_000.0]; // [N] imposed normal loads
const COLORS: [&str; 4] = ["#2463a6", "#d97706", "#238636", "#8d3db7"];

#[derive(Clone, Copy)]
struct Point {
    slip: f64,                   // [-] (omega * R0 - u) / u, used for plotting
    fixed_fx: f64,               // [N] brush target at dx = dy = dtheta = 0
    equilibrium_fx: Option<f64>, // [N] equilibrated structural force
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let svg_path = std::env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("tyre_fx_curves.svg"));
    let csv_path = svg_path.with_extension("csv");
    let source = std::env::args().nth(2).map_or_else(
        || Ok(include_str!("../setup_01.json").to_owned()),
        fs::read_to_string,
    )?;
    let setup = ConfigurationParser::from_json(&source)?;
    let mut setup_probe = Tyre::new(Corner::FrontLeft);
    let mut setup_probe_bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    setup_probe.parametrise(&mut setup_probe_bus, &setup);
    let belt_axial_rigidity = setup_probe.structural.belt_axial_rigidity();
    let solver = TyreEquilibriumSolver::default();
    let mut curves = Vec::new();
    let mut csv = String::from("belt_axial_rigidity_N,fz_N,slip_ratio,wheel_omega_radps,fixed_brush_fx_N,fixed_carcass_fx_N,equilibrium_fx_N,equilibrium_brush_fx_N,dx_m,dx_dot_mps,fx_error_N,status\n");

    for load in LOADS {
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &setup);
        let mut points = Vec::new();
        for sign in [1.0, -1.0] {
            let mut previous_state = [0.0; 3];
            for index in 0..=50 {
                if sign < 0.0 && index == 0 {
                    continue;
                }
                let slip = sign * MAX_SLIP * index as f64 / 50.0; // [-] imposed kappa
                let data = bus.data_mut();
                data.chassis.u = SPEED;
                let d = data.tyres.at_mut(Corner::FrontLeft);
                d.u = SPEED;
                d.v = 0.0;
                d.camber = 0.0;
                d.omega = SPEED * (1.0 + slip) / d.r; // [rad/s] independent wheel speed
                d.r_loaded = d.r - load / d.k_z;
                d.w = 0.0;
                d.w_corner = 0.0;
                (d.dx, d.dy, d.dtheta) = (0.0, 0.0, 0.0);
                tyre.kinematics(&mut bus);
                tyre.vertical_force(&mut bus);
                tyre.contact_patch(&mut bus);
                tyre.compound(&mut bus);
                tyre.forces(&mut bus);
                tyre.dynamics(&mut bus);
                let d = bus.data().tyres.at(Corner::FrontLeft);
                let fixed_fx = d.f_x_brush;
                let fixed_carcass_fx = d.f_x;
                let omega = d.omega;
                let d = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                (d.dx, d.dy, d.dtheta) = (
                    previous_state[0],
                    previous_state[1],
                    previous_state[2],
                );
                let equilibrium = match solver.solve(&mut tyre, &mut bus) {
                    Ok(report) => {
                        let d = bus.data().tyres.at(Corner::FrontLeft);
                        previous_state = [d.dx, d.dy, d.dtheta];
                        writeln!(csv, "{belt_axial_rigidity:.9},{load:.0},{slip:.8},{omega:.9},{fixed_fx:.9},{fixed_carcass_fx:.9},{:.9},{:.9},{:.9},{:.9},{:.9},converged", d.f_x, d.f_x_brush, d.dx, d.dx_dot, report.force_error[0])?;
                        Some(d.f_x)
                    }
                    Err(error) => {
                        eprintln!("No equilibrium at Fz={load:.0} N, slip={slip:.4}: {error}");
                        writeln!(csv, "{belt_axial_rigidity:.9},{load:.0},{slip:.8},{omega:.9},{fixed_fx:.9},{fixed_carcass_fx:.9},,,,,,not_converged")?;
                        None
                    }
                };
                points.push(Point {
                    slip,
                    fixed_fx,
                    equilibrium_fx: equilibrium,
                });
            }
        }
        points.sort_by(|a, b| a.slip.total_cmp(&b.slip));
        curves.push(points);
    }

    let mut svg = String::new();
    writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"600\" viewBox=\"0 0 1200 600\">"
    )?;
    svg.push_str(
        "<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g font-family=\"sans-serif\" fill=\"#222\">\n",
    );
    writeln!(svg, "<text x=\"600\" y=\"32\" text-anchor=\"middle\" font-size=\"22\">Pure-longitudinal tyre force, 30 m/s (wheel speed imposed)</text>")?;
    writeln!(svg, "<text x=\"600\" y=\"54\" text-anchor=\"middle\" font-size=\"13\">Front Left belt EA derived from setup: {belt_axial_rigidity:.0} N</text>")?;
    panel(
        &mut svg,
        75.0,
        "Carcass states fixed at zero (no belt stretch)",
        &curves,
        false,
    )?;
    panel(
        &mut svg,
        675.0,
        "Carcass states at equilibrium",
        &curves,
        true,
    )?;
    svg.push_str("<text x=\"300\" y=\"560\" text-anchor=\"middle\" font-size=\"13\">Solid: brush target; dashed: carcass output = 0</text>\n");
    svg.push_str("<text x=\"900\" y=\"560\" text-anchor=\"middle\" font-size=\"13\">Carcass = brush at converged points; gaps = no convergence</text>\n</g></svg>\n");
    fs::write(&svg_path, svg)?;
    fs::write(&csv_path, csv)?;
    println!(
        "Wrote {} and {}",
        svg_path.display(),
        csv_path.display()
    );
    Ok(())
}

fn panel(
    svg: &mut String,
    left: f64,
    title: &str,
    curves: &[Vec<Point>],
    equilibrium: bool,
) -> std::fmt::Result {
    let top = 90.0;
    let width = 460.0;
    let height = 390.0;
    let map_x = |slip: f64| left + (slip + MAX_SLIP) / (2.0 * MAX_SLIP) * width;
    let map_y = |force: f64| top + (FORCE_LIMIT - force) / (2.0 * FORCE_LIMIT) * height;
    writeln!(
        svg,
        "<text x=\"{}\" y=\"65\" text-anchor=\"middle\" font-size=\"16\">{title}</text>",
        left + width / 2.0
    )?;
    for tick in -4..=4 {
        let force = tick as f64 * 4000.0;
        let y = map_y(force);
        writeln!(svg, "<line x1=\"{left}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#ddd\"/><text x=\"{}\" y=\"{}\" text-anchor=\"end\" font-size=\"12\">{force:.0}</text>", left + width, left - 8.0, y + 4.0)?;
    }
    for tick in -2..=2 {
        let slip = tick as f64 * 0.1;
        let x = map_x(slip);
        writeln!(svg, "<line x1=\"{x}\" y1=\"{top}\" x2=\"{x}\" y2=\"{}\" stroke=\"#ddd\"/><text x=\"{x}\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\">{slip:.1}</text>", top + height, top + height + 20.0)?;
    }
    writeln!(svg, "<rect x=\"{left}\" y=\"{top}\" width=\"{width}\" height=\"{height}\" fill=\"none\" stroke=\"#333\"/>")?;
    for (index, points) in curves.iter().enumerate() {
        let mut segment = Vec::new();
        for point in points {
            let force = if equilibrium {
                point.equilibrium_fx
            } else {
                Some(point.fixed_fx)
            };
            if let Some(force) = force {
                segment.push(format!(
                    "{:.2},{:.2}",
                    map_x(point.slip),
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
        writeln!(
            svg,
            "<text x=\"{}\" y=\"{}\" font-size=\"13\" fill=\"{}\">Fz = {:.0} N</text>",
            left + 300.0,
            top + 24.0 + 18.0 * index as f64,
            COLORS[index],
            LOADS[index]
        )?;
    }
    if !equilibrium {
        let y = map_y(0.0);
        writeln!(
            svg,
            "<line x1=\"{left}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#222\" stroke-dasharray=\"5 5\"/>",
            left + width
        )?;
    }
    writeln!(svg, "<text x=\"{}\" y=\"525\" text-anchor=\"middle\" font-size=\"14\">Longitudinal slip κ = (ωR0 − u)/u</text>", left + width / 2.0)?;
    writeln!(svg, "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 {} {})\" font-size=\"14\">Longitudinal force Fx (N)</text>", left - 55.0, top + height / 2.0, left - 55.0, top + height / 2.0)?;
    Ok(())
}
