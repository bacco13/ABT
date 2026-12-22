//! Export steady stiffnesses, force curves, footprint outlines and belt displacements.
//! `cargo run --release --example tyre_summary -- <output-directory> [setup.json] [speed_kph] [corner] [--report]`

use std::{error::Error, fs, io::Write, path::PathBuf};

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{BeltInput, Legacy, NaturalShape, StructuralModel, Tyre, TyreEquilibriumSolver, TyreVariant},
};

type Fast = Passive<f64>;
type Result<T> = std::result::Result<T, Box<dyn Error>>;

const DEFAULT_SPEED_KPH: f64 = 100.0; // [km/h]
const PRESSURES: [f64; 3] = [20.0, 25.0, 30.0]; // [psi]
const LOADS: [f64; 4] = [2000., 4000., 6000., 8000.]; // [N]
const STEP: f64 = 0.5; // [deg] centre difference half interval
const REST: [f64; 3] = [0.0; 3]; // [m, m, rad] initial carcass state

struct Rig<V: TyreVariant> {
    tyre: Tyre<V>,
    bus: Bus<VehicleBus<Fast>>,
    solver: TyreEquilibriumSolver,
    speed: f64,
}

#[derive(Clone, Copy)]
struct Sample {
    state: [f64; 3],
    loads: [f64; 3],
    kappa: f64,
    omega: f64,
    spin_torque: f64,
    net_torque: f64,
    residual: f64,
    footprint_width: f64,
    loaded_ribs: u8,
}

impl<V: TyreVariant<Structure = StructuralModel>> Rig<V> {
    fn new(pressure_psi: f64, json: &str, speed: f64, corner: Corner) -> Result<Self> {
        let mut cfg = ConfigurationParser::from_json(json)?;
        cfg.set(
            &format!("tyres.{}.inflation_pressure", corner.name()),
            pressure_psi * 6894.757293168,
        );
        let mut tyre = Tyre::<V>::at_corner(corner);
        let mut bus = Bus::new::<Fast>(VehicleBus::default());
        tyre.parametrise(&mut bus, &cfg);
        Ok(Self {
            tyre,
            bus,
            speed,
            solver: TyreEquilibriumSolver {
                carcass_tolerance: 1e-12,
                ..TyreEquilibriumSolver::default()
            },
        })
    }

    fn solve(
        &mut self,
        fz: f64,
        alpha_deg: f64,
        kappa: f64,
        camber_deg: f64,
        seed: [f64; 3],
    ) -> Result<Sample> {
        let v = self
            .speed
            .hypot(self.tyre.structural.standstill_speed)
            * alpha_deg.to_radians().tan();
        let data = self.bus.data_mut();
        data.chassis.u = self.speed;
        let corner = self.tyre.corner();
        let tyre = data.tyres.at_mut(corner);
        tyre.u = self.speed;
        tyre.v = v;
        tyre.omega = self.speed * (1.0 + kappa) / tyre.r;
        tyre.r_loaded = tyre.r - fz / tyre.k_z;
        tyre.camber = camber_deg.to_radians();
        [tyre.dx, tyre.dy, tyre.dtheta] = seed;

        self.tyre.kinematics(&mut self.bus);
        self.tyre.vertical_force(&mut self.bus);
        self.tyre.contact_patch(&mut self.bus);
        self.tyre.compound(&mut self.bus);
        let result = self.solver.solve(&mut self.tyre, &mut self.bus).map_err(|err| {
            format!("no equilibrium at Fz={fz} N, alpha={alpha_deg} deg, kappa={kappa}, camber={camber_deg} deg: {err}")
        })?;
        let tyre = self.bus.data().tyres.at(corner);
        let loads = [tyre.f_x, tyre.f_y, tyre.m_z];
        if !loads.iter().all(|f| f.is_finite()) || (tyre.f_z - fz).abs() > 1e-7 {
            return Err(format!(
                "invalid loads at Fz={fz} N, alpha={alpha_deg} deg, kappa={kappa}, camber={camber_deg} deg"
            )
            .into());
        }
        Ok(Sample {
            state: [tyre.dx, tyre.dy, tyre.dtheta],
            loads,
            kappa,
            omega: tyre.omega,
            spin_torque: tyre.m_camber_spin,
            net_torque: tyre.j * tyre.omega_dot,
            residual: result
                .carcass_residual
                .into_iter()
                .map(f64::abs)
                .fold(0.0, f64::max),
            footprint_width: tyre.contact_patch_width,
            loaded_ribs: tyre
                .projected_rib_loads
                .iter()
                .take(8)
                .enumerate()
                .fold(0, |mask, (i, &force)| {
                    mask | (u8::from(force > 1e-8) << i)
                }),
        })
    }
    /// Steady wheel with zero applied drive and brake torque. The small
    /// scalar solve belongs to the test rig; vehicle omega remains a state.
    fn free_roll(&mut self, fz: f64, alpha: f64, camber: f64, seed: [f64; 3], kappa: f64) -> Result<Sample> {
        let mut point = self.solve(fz, alpha, kappa, camber, seed)?;
        let mut previous = point;
        let mut step = 0.0002;
        for _ in 0..24 {
            if point.net_torque.abs() <= 0.002 {
                return Ok(point);
            }
            let slope = (point.net_torque - previous.net_torque) / (point.kappa - previous.kappa);
            if slope.is_finite() && slope < 0.0 {
                step = (-point.net_torque / slope).clamp(-0.008, 0.008);
            } else if step.signum() != point.net_torque.signum() {
                step = -step;
            }
            previous = point;
            point = self.solve(fz, alpha, point.kappa + step, camber, point.state)?;
        }
        Err(format!("no wheel equilibrium at Fz={fz} N, alpha={alpha} deg, camber={camber} deg").into())
    }
}

/// Continue from zero slip separately into both signs.
fn force_curve<V: TyreVariant<Structure = StructuralModel>>(
    rig: &mut Rig<V>,
    csv: &mut impl Write,
    series: &str,
    load: f64,
    camber: f64,
    step: [f64; 2],
    intervals: usize,
) -> Result<()> {
    let free_roll = series == "cambered_lateral";
    let centre = if free_roll {
        rig.free_roll(load, 0.0, camber, REST, 0.0)?
    } else {
        rig.solve(load, 0.0, 0.0, camber, REST)?
    };
    let mut write_sample = |alpha, kappa, sample: Option<Sample>| {
        if let Some(sample) = sample {
            let [fx, fy, mz] = sample.loads;
            writeln!(csv, "{series},{load:.0},{camber:.0},{alpha:.6},{:.8},{fx:.9},{fy:.9},{mz:.9},{:.9},{:.9},{:.9},{:.12e},converged", sample.kappa, sample.omega, sample.spin_torque, sample.net_torque, sample.residual)
        } else {
            writeln!(
                csv,
                "{series},{load:.0},{camber:.0},{alpha:.6},{kappa:.8},,,,,,,,unresolved"
            )
        }
    };
    write_sample(0.0, 0.0, Some(centre))?;
    for sign in [-1.0, 1.0] {
        let coordinates = |i: usize| {
            (
                sign * i as f64 * step[0],
                sign * i as f64 * step[1],
            )
        };
        let mut seed = centre;
        let solve = |rig: &mut Rig<V>, alpha, kappa, seed: Sample| {
            if free_roll {
                rig.free_roll(load, alpha, camber, seed.state, seed.kappa)
            } else {
                rig.solve(load, alpha, kappa, camber, seed.state)
            }
        };
        let mut samples = vec![None; intervals];
        for (i, sample) in samples.iter_mut().enumerate() {
            let (alpha, kappa) = coordinates(i + 1);
            if let Ok(solution) = solve(rig, alpha, kappa, seed) {
                seed = solution;
                *sample = Some(solution);
            }
        }
        // A converged point farther along the same sweep can provide a
        // better seed when the outward continuation stalls.
        for (i, sample) in samples.iter_mut().enumerate().rev() {
            let (alpha, kappa) = coordinates(i + 1);
            if sample.is_none() {
                *sample = solve(rig, alpha, kappa, seed).ok();
            }
            if let Some(solution) = sample {
                seed = *solution;
            }
        }
        for (i, sample) in samples.into_iter().enumerate() {
            let (alpha, kappa) = coordinates(i + 1);
            write_sample(alpha, kappa, sample)?;
        }
    }
    Ok(())
}

fn warp_sections<V: TyreVariant<Structure = StructuralModel>>(
    rig: &mut Rig<V>,
    csv: &mut impl Write,
) -> Result<()> {
    writeln!(
        csv,
        "alpha_deg,x_m,y_m,axial_warp_m,lateral_warp_m,fx_N,fy_N,mz_structural_Nm,kappa,net_wheel_torque_Nm"
    )?;
    let mut seed = REST;
    let mut kappa = 0.0;
    for alpha in [0.0, 1.0, 2.0] {
        let sample = rig.free_roll(5000.0, alpha, 0.0, seed, kappa)?;
        seed = sample.state;
        kappa = sample.kappa;
        let tyre = rig.bus.data().tyres.at(rig.tyre.corner());
        let structure = &rig.tyre.structural;
        let half_length = 0.5 * tyre.contact_patch_length;
        let half_width = 0.5 * structure.belt_width;
        let belt_speed = tyre.omega * tyre.r;
        let pneumatic = rig.tyre.natural_section().map_or(
            tyre.inflation_pressure * tyre.r * structure.belt_width,
            |reference| tyre.inflation_pressure * (reference.hoop_tension / reference.pressure),
        );
        let mass_per_length = structure.belt_density * structure.belt_width * structure.belt_thickness;
        let fy = tyre.k_lateral_effective * tyre.dy;
        let yaw = tyre.k_torsional * tyre.dtheta;
        let profile = structure.treadsim_belt::<Fast>(BeltInput {
            lateral_deflection: tyre.dy,
            lateral_stiffness: tyre.k_lateral,
            belt_tension: pneumatic + mass_per_length * belt_speed * belt_speed,
            torsional_deflection: tyre.dtheta,
            lateral_force: fy,
            longitudinal_force: tyre.f_x,
            camber: tyre.camber,
            radius: tyre.r,
            half_length,
            half_width: 0.5 * tyre.contact_patch_width,
        });
        for i in -40..=40 {
            let x = f64::from(i) * half_length / 40.0;
            for j in -40..=40 {
                let y = f64::from(j) * half_width / 40.0;
                let [u, v] = profile.warp_displacement(x, y);
                writeln!(
                    csv,
                    "{alpha},{x:.10},{y:.10},{u:.12e},{v:.12e},{:.9},{fy:.9},{yaw:.9},{kappa:.10},{:.9}",
                    sample.loads[0], sample.net_torque
                )?;
            }
        }
    }
    Ok(())
}

type Outline<V> = fn(&Tyre<V>, &pneumos::bus::TyreData<Fast>) -> Vec<(f64, f64, f64)>;

fn footprint_outlines<V: TyreVariant<Structure = StructuralModel>>(
    rig: &mut Rig<V>,
    csv: &mut impl Write,
    outline: Outline<V>,
) -> Result<()> {
    writeln!(
        csv,
        "fz_N,y_m,chord_m,line_load_N_per_m,width_m,length_m,area_m2"
    )?;
    for load in [4000.0, 8000.0] {
        rig.solve(load, 0.0, 0.0, 0.0, REST)?;
        let d = rig.bus.data().tyres.at(rig.tyre.corner());
        for (y, chord, line_load) in outline(&rig.tyre, d) {
            writeln!(
                csv,
                "{load},{y:.10},{chord:.10},{line_load:.6},{:.10},{:.10},{:.10}",
                d.contact_patch_width, d.contact_patch_length, d.contact_patch_area
            )?;
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let out = args
        .next()
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("tyre_summary"));
    let json = match args.next() {
        Some(path) => fs::read_to_string(path)?,
        None => include_str!("natural_tyre_setup.json").to_owned(),
    };
    let speed_kph = match args.next() {
        Some(value) => value.to_string_lossy().parse::<f64>()?,
        None => DEFAULT_SPEED_KPH,
    };
    let corner = match args.next() {
        Some(name) => Corner::EACH
            .into_iter()
            .find(|corner| name == corner.name())
            .ok_or("corner must be fl, fr, rl or rr")?,
        None => Corner::FrontLeft,
    };
    let report = match args.next() {
        None => false,
        Some(arg) if arg == "--report" => true,
        _ => return Err("expected --report after corner".into()),
    };
    if !speed_kph.is_finite() || speed_kph <= 0.0 || args.next().is_some() {
        return Err(
            "usage: tyre_summary output-directory [setup.json] [positive speed_kph] [corner] [--report]"
                .into(),
        );
    }
    let speed = speed_kph / 3.6;
    if report {
        export::<NaturalShape>(&out, &json, speed, corner, true, |tyre, data| {
            tyre.contact_patch
                .tensioned_ring_outline::<Fast>(data, 320)
        })
    } else {
        export::<Legacy>(&out, &json, speed, corner, false, |tyre, data| {
            tyre.contact_patch
                .tensioned_ring_outline::<Fast>(data, 320)
        })
    }
}

const FORCE_HEADER: &str = "series,fz_N,camber_deg,alpha_deg,kappa,fx_N,fy_N,mz_Nm,omega_rad_s,camber_spin_torque_Nm,net_wheel_torque_Nm,carcass_residual,status";

fn export<V: TyreVariant<Structure = StructuralModel>>(
    out: &std::path::Path,
    json: &str,
    speed: f64,
    corner: Corner,
    report: bool,
    outline: Outline<V>,
) -> Result<()> {
    fs::create_dir_all(out)?;
    let mut stiffness = fs::File::create(out.join("stiffness.csv"))?;
    writeln!(stiffness, "pressure_psi,fz_N,cfy_N_per_deg,hfy_N_per_deg,fy_alpha_plus_N,fy_alpha_minus_N,fy_camber_plus_N,fy_camber_minus_N,positive_camber_footprint_width_m,positive_camber_loaded_ribs_mask,omega_rad_s,camber_spin_torque_Nm")?;
    for pressure in PRESSURES {
        let mut rig = Rig::<V>::new(pressure, json, speed, corner)?;
        for load in (1000..=12_000).step_by(250).map(f64::from) {
            let alpha_plus = rig.solve(load, STEP, 0.0, 0.0, REST)?.loads[1];
            let alpha_minus = rig.solve(load, -STEP, 0.0, 0.0, REST)?.loads[1];
            let positive_camber = rig.free_roll(load, 0.0, STEP, REST, 0.0)?;
            let camber_plus = positive_camber.loads[1];
            let camber_minus = rig
                .free_roll(load, 0.0, -STEP, REST, positive_camber.kappa)?
                .loads[1];
            let cfy = (alpha_minus - alpha_plus) / (2.0 * STEP);
            let hfy = (camber_plus - camber_minus) / (2.0 * STEP);
            writeln!(stiffness, "{pressure:.0},{load:.0},{cfy:.9},{hfy:.9},{alpha_plus:.9},{alpha_minus:.9},{camber_plus:.9},{camber_minus:.9},{:.9},{},{:.9},{:.9}", positive_camber.footprint_width, positive_camber.loaded_ribs, positive_camber.omega, positive_camber.spin_torque)?;
        }
    }

    let mut forces = fs::File::create(out.join("force_curves.csv"))?;
    writeln!(forces, "{FORCE_HEADER}")?;
    let mut rig = Rig::<V>::new(25.0, json, speed, corner)?;
    if let Some(section) = rig.tyre.natural_section() {
        let mut crown = fs::File::create(out.join("inflated_crown.csv"))?;
        writeln!(crown, "y_m,radius_m,drop_m")?;
        for &[radius, y] in &section.inflated[..=section.shoulder_index] {
            writeln!(
                crown,
                "{y:.10},{radius:.10},{:.10}",
                section.inflated[0][0] - radius
            )?;
        }
        let mut contours = std::io::BufWriter::new(fs::File::create(
            out.join("footprint_outline.csv"),
        )?);
        footprint_outlines(&mut rig, &mut contours, outline)?;
        contours.flush()?;
    }
    for load in LOADS {
        force_curve(
            &mut rig,
            &mut forces,
            "lateral",
            load,
            0.0,
            [0.1, 0.0],
            120,
        )?;
        force_curve(
            &mut rig,
            &mut forces,
            "longitudinal",
            load,
            0.0,
            [0.0, 0.0015],
            100,
        )?;
    }
    for camber in (0..=5).map(f64::from) {
        force_curve(
            &mut rig,
            &mut forces,
            "cambered_lateral",
            5000.,
            camber,
            [0.1, 0.0],
            120,
        )?;
    }
    if report {
        let mut peak_curves = std::io::BufWriter::new(fs::File::create(out.join("peak_sweeps.csv"))?);
        writeln!(peak_curves, "{FORCE_HEADER}")?;
        for load in (1000..=12_000).step_by(500).map(f64::from) {
            force_curve(
                &mut rig,
                &mut peak_curves,
                "lateral",
                load,
                0.0,
                [0.1, 0.0],
                120,
            )?;
            force_curve(
                &mut rig,
                &mut peak_curves,
                "longitudinal",
                load,
                0.0,
                [0.0, 0.0015],
                100,
            )?;
        }
        peak_curves.flush()?;
        return Ok(());
    }
    let mut warp = std::io::BufWriter::new(fs::File::create(
        out.join("warp_displacements.csv"),
    )?);
    warp_sections(&mut rig, &mut warp)?;
    warp.flush()?;
    Ok(())
}
