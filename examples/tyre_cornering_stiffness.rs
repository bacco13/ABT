use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Tyre, TyreEquilibriumSolver};

type Fast = Passive<f64>;

const SPEED: f64 = 30.0; // [m/s]
const ALPHA_DEG: f64 = 0.5;
const PSI_TO_PA: f64 = 6894.757293168;

const LOADS: [f64; 19] = [
    1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 3500.0, 4000.0, 4500.0, 5000.0, 5500.0, 6000.0, 6500.0, 7000.0,
    7500.0, 8000.0, 8500.0, 9000.0, 9500.0, 10000.0,
];

const PRESSURES_PSI: [f64; 3] = [20.0, 25.0, 30.0];

const COLORS: [&str; 3] = ["#2463a6", "#d97706", "#238636"];

fn steady_state_fy(
    tyre: &mut Tyre,
    bus: &mut Bus<VehicleBus<Fast>>,
    load: f64,
    angle_rad: f64,
    speed: f64,
) -> Result<f64, String> {
    {
        let data = bus.data_mut();
        data.chassis.u = speed;

        let corner = data.tyres.at_mut(Corner::FrontLeft);

        corner.u = speed;

        // Match the slip-angle definition used by the tyre model.
        corner.v = (speed * speed + tyre.structural.standstill_speed.powi(2)).sqrt() * angle_rad.tan();

        corner.omega = speed / corner.r;

        // Set the requested normal load.
        corner.r_loaded = corner.r - load / corner.k_z;

        corner.w = 0.0;
        corner.w_corner = 0.0;

        // Start with zero carcass displacement.
        corner.dx = 0.0;
        corner.dy = 0.0;
        corner.dtheta = 0.0;
    }

    // Evaluate the tyre model before solving carcass equilibrium.
    tyre.kinematics(bus);
    tyre.vertical_force(bus);
    tyre.contact_patch(bus);
    tyre.compound(bus);
    tyre.forces(bus);
    tyre.dynamics(bus);

    let solver = TyreEquilibriumSolver::default();

    solver
        .solve(tyre, bus)
        .map_err(|e| e.to_string())?;

    let fy = bus.data().tyres.at(Corner::FrontLeft).f_y;

    Ok(fy)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let mut setup_path = PathBuf::from("setup_01.json");
    let mut svg_path = PathBuf::from("tyre_cornering_stiffness.svg");
    let mut belt_e: Option<f64> = None;
    let mut speed = SPEED;

    let mut positional = Vec::new();
    let mut index = 0;
    while index < args.len() {
        if args[index] == "--speed-kph" {
            let kph = args
                .get(index + 1)
                .ok_or("--speed-kph needs a value")?
                .to_string_lossy()
                .parse::<f64>()?;
            if !kph.is_finite() || kph <= 0.0 {
                return Err("--speed-kph must be finite and positive".into());
            }
            speed = kph / 3.6;
            index += 2;
        } else if args[index] == "--belt-e" {
            let value = args
                .get(index + 1)
                .ok_or("usage: tyre_cornering_stiffness [setup.json] [output.svg] [--belt-e PA] [--speed-kph KPH]")?
                .to_string_lossy()
                .parse::<f64>()
                .map_err(|_| "belt_E must be a finite positive number")?;
            if !value.is_finite() || value <= 0.0 {
                return Err("belt_E must be a finite positive number".into());
            }
            belt_e = Some(value);
            index += 2;
        } else {
            positional.push(PathBuf::from(&args[index]));
            index += 1;
        }
    }

    match positional.len() {
        0 => {}
        1 => {
            if positional[0]
                .extension()
                .and_then(|ext| ext.to_str())
                == Some("json")
            {
                setup_path = positional[0].clone();
            } else {
                svg_path = positional[0].clone();
            }
        }
        2 => {
            setup_path = positional[0].clone();
            svg_path = positional[1].clone();
        }
        _ => {
            return Err(
                "usage: tyre_cornering_stiffness [setup.json] [output.svg] [--belt-e PA] [--speed-kph KPH]"
                    .into(),
            )
        }
    }

    let setup_json = fs::read_to_string(&setup_path)?;
    let csv_path = svg_path.with_extension("csv");

    let alpha_rad = ALPHA_DEG.to_radians();

    let mut results: Vec<Vec<(f64, Option<f64>)>> = Vec::new();

    let mut csv = String::from("pressure_psi,pressure_pa,fz_N,fy_plus_N,fy_minus_N,cfy_N_per_deg,status\n");

    for pressure_psi in PRESSURES_PSI {
        let pressure_pa = pressure_psi * PSI_TO_PA;

        println!(
            "\nPressure: {:.0} psi ({:.0} Pa)",
            pressure_psi, pressure_pa
        );

        let mut pressure_results = Vec::new();

        let mut setup = ConfigurationParser::from_json(&setup_json)?;
        setup.set("tyres.fl.inflation_pressure", pressure_pa);
        if let Some(belt_e) = belt_e {
            setup.set("tyres.fl.belt_E", belt_e);
        }
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &setup);

        for load in LOADS {
            let fy_plus = steady_state_fy(&mut tyre, &mut bus, load, alpha_rad, speed);
            let fy_minus = steady_state_fy(&mut tyre, &mut bus, load, -alpha_rad, speed);

            match (fy_plus, fy_minus) {
                (Ok(plus), Ok(minus)) => {
                    let cfy = (plus - minus) / (2.0 * ALPHA_DEG);

                    println!(
                        "Fz = {:7.0} N | Fy(+0.5°) = {:9.2} N | \
                         Fy(-0.5°) = {:9.2} N | CFy = {:12.2} N/deg",
                        load, plus, minus, cfy,
                    );

                    writeln!(
                        csv,
                        "{:.0},{:.3},{:.0},{:.9},{:.9},{:.9},converged",
                        pressure_psi, pressure_pa, load, plus, minus, cfy,
                    )?;

                    pressure_results.push((load, Some(cfy)));
                }

                (plus, minus) => {
                    eprintln!(
                        "No result at {:.0} psi, Fz = {:.0} N: \
                         Fy(+): {:?}; Fy(-): {:?}",
                        pressure_psi, load, plus, minus,
                    );

                    writeln!(
                        csv,
                        "{:.0},{:.3},{:.0},,, ,not_converged",
                        pressure_psi, pressure_pa, load,
                    )?;

                    pressure_results.push((load, None));
                }
            }
        }

        results.push(pressure_results);
    }

    // Write SVG plot.
    let mut svg = String::new();

    const WIDTH: f64 = 1000.0;
    const HEIGHT: f64 = 650.0;

    const LEFT: f64 = 110.0;
    const RIGHT: f64 = 940.0;
    const TOP: f64 = 80.0;
    const BOTTOM: f64 = 540.0;

    let x_min = 1000.0;
    let x_max = 10000.0;

    let values: Vec<f64> = results
        .iter()
        .flat_map(|curve| curve.iter())
        .filter_map(|(_, value)| *value)
        .collect();

    let raw_min = values.iter().copied().fold(0.0_f64, f64::min);
    let raw_max = values.iter().copied().fold(0.0_f64, f64::max);

    let range = (raw_max - raw_min).max(1000.0);
    let padding = range * 0.10;

    let y_min = raw_min - padding;
    let y_max = raw_max + padding;

    let map_x = |fz: f64| LEFT + (fz - x_min) / (x_max - x_min) * (RIGHT - LEFT);

    let map_y = |cfy: f64| BOTTOM - (cfy - y_min) / (y_max - y_min) * (BOTTOM - TOP);
    writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" \
         width=\"{WIDTH}\" height=\"{HEIGHT}\" \
         viewBox=\"0 0 {WIDTH} {HEIGHT}\">"
    )?;

    svg.push_str(
        "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n\
         <g font-family=\"sans-serif\" fill=\"#222\">\n",
    );

    svg.push_str(
        "<text x=\"500\" y=\"35\" text-anchor=\"middle\" \
         font-size=\"22\">Front tyre cornering stiffness</text>\n",
    );

    // Horizontal grid and labels.
    for tick in 0..=5 {
        let value = y_min + (y_max - y_min) * tick as f64 / 5.0;
        let y = map_y(value);

        writeln!(
            svg,
            "<line x1=\"{LEFT}\" y1=\"{y}\" x2=\"{RIGHT}\" \
            y2=\"{y}\" stroke=\"#ddd\"/>\
            <text x=\"{}\" y=\"{}\" text-anchor=\"end\" \
            font-size=\"12\">{:.0}</text>",
            LEFT - 10.0,
            y + 4.0,
            value,
        )?;
    }

    // Vertical grid and labels.
    for tick in 0..=9 {
        let fz = x_min + tick as f64 * 1000.0;
        let x = map_x(fz);

        writeln!(
            svg,
            "<line x1=\"{x}\" y1=\"{TOP}\" x2=\"{x}\" \
             y2=\"{BOTTOM}\" stroke=\"#ddd\"/>\
             <text x=\"{x}\" y=\"{}\" text-anchor=\"middle\" \
             font-size=\"12\">{:.0}</text>",
            BOTTOM + 22.0,
            fz,
        )?;
    }

    writeln!(
        svg,
        "<rect x=\"{LEFT}\" y=\"{TOP}\" \
         width=\"{}\" height=\"{}\" fill=\"none\" stroke=\"#333\"/>",
        RIGHT - LEFT,
        BOTTOM - TOP,
    )?;

    // One curve per pressure.
    for (index, curve) in results.iter().enumerate() {
        let mut segment = Vec::new();

        for (fz, cfy) in curve {
            if let Some(cfy) = cfy {
                segment.push(format!("{:.2},{:.2}", map_x(*fz), map_y(*cfy),));
            } else if !segment.is_empty() {
                writeln!(
                    svg,
                    "<polyline fill=\"none\" stroke=\"{}\" \
                     stroke-width=\"3\" points=\"{}\"/>",
                    COLORS[index],
                    segment.join(" "),
                )?;

                segment.clear();
            }
        }

        if !segment.is_empty() {
            writeln!(
                svg,
                "<polyline fill=\"none\" stroke=\"{}\" \
                 stroke-width=\"3\" points=\"{}\"/>",
                COLORS[index],
                segment.join(" "),
            )?;
        }

        // Legend.
        let legend_y = 100.0 + index as f64 * 25.0;

        writeln!(
            svg,
            "<line x1=\"720\" y1=\"{legend_y}\" x2=\"755\" \
             y2=\"{legend_y}\" stroke=\"{}\" stroke-width=\"3\"/>\
             <text x=\"765\" y=\"{}\" font-size=\"14\">{:.0} psi</text>",
            COLORS[index],
            legend_y + 5.0,
            PRESSURES_PSI[index],
        )?;
    }

    svg.push_str(
        "<text x=\"525\" y=\"610\" text-anchor=\"middle\" \
         font-size=\"16\">Normal load Fz (N)</text>\n",
    );

    writeln!(
        svg,
        "<text x=\"35\" y=\"310\" text-anchor=\"middle\" \
         transform=\"rotate(-90 35 310)\" font-size=\"16\">\
         Cornering stiffness CFy (N/rad)</text>"
    )?;

    svg.push_str("</g></svg>\n");

    fs::write(&svg_path, svg)?;
    fs::write(&csv_path, csv)?;

    println!("\nWrote:");
    println!("  {}", svg_path.display());
    println!("  {}", csv_path.display());

    Ok(())
}
