//! Generate a live PneumoVis data set with the Rust tyre and equilibrium solver.

use std::{
    error::Error,
    fs,
    io::{self, Write},
    path::PathBuf,
};

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, TyreData, VehicleBus},
    pneumos::{
        Arcus, Configured, Corona, Forma, OrmaModel, Pneumos, PneumosVariant, TiberModel,
        TyreEquilibriumSolver,
    },
    PneumosModel,
};

type Fast = Passive<f64>;
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const PSI: f64 = 6894.757293168;
const REST: [f64; 3] = [0.0; 3];
const ANGLE_STEP: f64 = 0.5;

#[derive(Clone, Copy)]
struct Point {
    state: [f64; 3],
    kappa: f64,
    fx: f64,
    fy: f64,
    mz: f64,
}

struct Conditions {
    pressure: f64,
    speed: f64,
    load: f64,
    camber: f64,
    patch_alpha: f64,
}

struct Rig<V: PneumosVariant> {
    tyre: Pneumos<V>,
    bus: Bus<VehicleBus<Fast>>,
    solver: TyreEquilibriumSolver,
    speed: f64,
}

impl<V: PneumosVariant> Rig<V> {
    fn new(cfg: &ConfigurationParser, corner: Corner, conditions: &Conditions) -> Self {
        let mut cfg = cfg.clone();
        cfg.set(
            &format!("tyres.{}.inflation_pressure", corner.name()),
            conditions.pressure,
        );
        let mut tyre = Pneumos::<V>::at_corner(corner);
        let mut bus = Bus::new::<Fast>(VehicleBus::default());
        tyre.parametrise(&mut bus, &cfg);

        let data = bus.data_mut();
        data.chassis.u = conditions.speed;
        data.chassis.m_tot = 800.0;
        data.world.ambient_temperature = 293.15;
        data.world.ground_temperature = 303.15;
        data.tyres.at_mut(corner).thermal.t.fill(353.15);
        Self {
            tyre,
            bus,
            solver: TyreEquilibriumSolver {
                carcass_tolerance: 1e-12,
                ..TyreEquilibriumSolver::default()
            },
            speed: conditions.speed,
        }
    }

    fn solve(&mut self, load: f64, alpha: f64, camber: f64, kappa: f64, seed: [f64; 3]) -> Result<Point> {
        let corner = self.tyre.corner();
        let speed = self.speed;
        let wheel = self.bus.data_mut().tyres.at_mut(corner);
        wheel.u = speed;
        wheel.v = speed.hypot(self.tyre.structural.standstill_speed()) * alpha.to_radians().tan();
        wheel.omega = speed * (1.0 + kappa) / wheel.r;
        wheel.camber = camber.to_radians();
        [wheel.dx, wheel.dy, wheel.dtheta] = seed;
        self.tyre.kinematics(&mut self.bus);
        self.set_loaded_height(load)?;
        self.bus.data_mut().tyres.at_mut(corner).f_z = load;
        self.tyre.contact_patch(&mut self.bus);
        self.tyre.compound(&mut self.bus);
        self.solver.solve(&mut self.tyre, &mut self.bus)?;
        let wheel = self.bus.data().tyres.at(corner);
        let point = Point {
            state: [wheel.dx, wheel.dy, wheel.dtheta],
            kappa,
            fx: wheel.f_x,
            fy: wheel.f_y,
            mz: wheel.m_z,
        };
        if [point.fx, point.fy, point.mz]
            .into_iter()
            .all(f64::is_finite)
        {
            Ok(point)
        } else {
            Err("non-finite tyre force".into())
        }
    }

    fn set_loaded_height(&mut self, load: f64) -> Result<()> {
        let corner = self.tyre.corner();
        let mut low = 0.0;
        let mut high = 1.1 * self.bus.data().tyres.at(corner).r;
        let mut force_at = |height| {
            self.bus.data_mut().tyres.at_mut(corner).r_loaded = height;
            self.tyre.vertical_force(&mut self.bus);
            self.bus.data().tyres.at(corner).f_z
        };
        if force_at(low) < load || force_at(high) > load {
            return Err(format!("could not bracket the loaded height for {load} N").into());
        }
        // The rig prescribes force. Invert the configured spring or shell law
        // for the hub height used by the road-plane moment calculation.
        for _ in 0..28 {
            let height = 0.5 * (low + high);
            if force_at(height) > load {
                low = height;
            } else {
                high = height;
            }
        }
        self.bus.data_mut().tyres.at_mut(corner).r_loaded = 0.5 * (low + high);
        Ok(())
    }

    fn free_roll(&mut self, load: f64, alpha: f64, camber: f64, seed: Option<Point>) -> Result<Point> {
        let mut point = self.solve(
            load,
            alpha,
            camber,
            seed.map_or(0.0, |p| p.kappa),
            seed.map_or(REST, |p| p.state),
        )?;
        let mut previous: Option<Point> = None;
        // Wheel speed is an outer test-rig unknown. Use Fx = 0 for this sweep.
        for _ in 0..30 {
            if point.fx.abs() <= 0.05 {
                return Ok(point);
            }
            let slope = previous.map_or(0.0, |p| {
                (point.fx - p.fx) / (point.kappa - p.kappa)
            });
            let step = if slope.is_finite() && slope > 100.0 {
                (-point.fx / slope).clamp(-0.006, 0.006)
            } else {
                -0.0001 * point.fx.signum()
            };
            previous = Some(point);
            point = self.solve(
                load,
                alpha,
                camber,
                point.kappa + step,
                point.state,
            )?;
        }
        Err(format!("Fx did not balance at {load} N, {alpha} deg slip and {camber} deg camber").into())
    }
}

fn row(
    out: &mut impl Write,
    axle: &str,
    kind: &str,
    x: f64,
    y: Option<f64>,
    a: f64,
    b: f64,
) -> io::Result<()> {
    if let Some(y) = y {
        writeln!(
            out,
            "{axle},{kind},{x:.10},{y:.10},{a:.10},{b:.10}"
        )
    } else {
        writeln!(out, "{axle},{kind},{x:.10},,,")
    }
}

/// Sweep outward from zero slip in both directions, keeping a separate
/// continuation seed for each direction.
fn export_force_curves<V: PneumosVariant>(
    out: &mut impl Write,
    axle: &str,
    rig: &mut Rig<V>,
    conditions: &Conditions,
) -> Result<()> {
    for kind in ["fy", "fx"] {
        let lateral = kind == "fy";
        let step = if lateral { 0.3 } else { 0.5 };
        let count = if lateral { 40 } else { 30 };
        let solve = |rig: &mut Rig<V>, x, seed: Option<Point>| {
            if lateral {
                rig.free_roll(conditions.load, x, conditions.camber, seed)
            } else {
                rig.solve(
                    conditions.load,
                    0.0,
                    conditions.camber,
                    x / 100.0,
                    seed.map_or(REST, |p| p.state),
                )
            }
        };
        let centre = solve(rig, 0.0, None).ok();
        let write = |out: &mut _, x, p: Option<Point>| {
            row(
                out,
                axle,
                kind,
                x,
                p.map(|p| if lateral { p.fy } else { p.fx }),
                p.map_or(0.0, |p| if lateral { p.fx } else { p.fy }),
                p.map_or(0.0, |p| p.mz),
            )
        };
        write(out, 0.0, centre)?;
        for sign in [-1.0, 1.0] {
            let mut seed = centre;
            for n in 1..=count {
                let x = sign * f64::from(n) * step;
                let point = solve(rig, x, seed)
                    .or_else(|_| solve(rig, x, None))
                    .ok();
                if point.is_some() {
                    seed = point;
                }
                write(out, x, point)?;
            }
        }
    }
    Ok(())
}

fn export<V: PneumosVariant>(
    out: &mut impl Write,
    cfg: &ConfigurationParser,
    c: &Conditions,
    outline: impl Fn(&V::Contact, &TyreData<Fast>) -> Vec<(f64, f64, f64)>,
) -> Result<()> {
    for (axle, corner) in [("front", Corner::FrontLeft), ("rear", Corner::RearLeft)] {
        let mut rig = Rig::<V>::new(cfg, corner, c);
        export_force_curves(out, axle, &mut rig, c)?;
        for load in (1000..=12_000).step_by(500).map(f64::from) {
            let a = rig.free_roll(load, -ANGLE_STEP, 0.0, None);
            let b = rig.free_roll(load, ANGLE_STEP, 0.0, None);
            let cfy = a
                .ok()
                .zip(b.ok())
                .map(|(a, b)| (a.fy - b.fy) / (2.0 * ANGLE_STEP));
            row(out, axle, "cfy", load, cfy, 0.0, 0.0)?;

            let a = rig.free_roll(load, 0.0, -ANGLE_STEP, None);
            let b = rig.free_roll(load, 0.0, ANGLE_STEP, None);
            let hfy = a
                .ok()
                .zip(b.ok())
                .map(|(a, b)| (b.fy - a.fy) / (2.0 * ANGLE_STEP));
            row(out, axle, "hfy", load, hfy, 0.0, 0.0)?;
        }
        if let Some(section) = rig.tyre.natural_section() {
            for (kind, points) in [
                ("mould", section.mould.as_slice()),
                ("section", section.inflated.as_slice()),
            ] {
                for sign in [-1.0, 1.0] {
                    for &[radius, y] in points {
                        row(out, axle, kind, y * sign, Some(radius), 0.0, 0.0)?;
                    }
                }
            }
        }
        let patch = rig
            .free_roll(c.load, c.patch_alpha, c.camber, None)
            .map_err(|err| format!("{axle} contact case failed: {err}"))?;
        let data = rig.bus.data().tyres.at(corner);
        let contact = &rig.tyre.contact_patch;
        let passage = contact.passage::<Fast>(data);
        let points = outline(contact, data);
        if points.is_empty() {
            for rib in &passage.ribs {
                row(
                    out,
                    axle,
                    "outline",
                    rib.center - 0.5 * rib.width,
                    Some(rib.length),
                    0.0,
                    0.0,
                )?;
                row(
                    out,
                    axle,
                    "outline",
                    rib.center + 0.5 * rib.width,
                    Some(rib.length),
                    0.0,
                    0.0,
                )?;
            }
        } else {
            for (y, chord, _) in points {
                row(out, axle, "outline", y, Some(chord), 0.0, 0.0)?;
            }
        }
        for (rib, midspan) in contact.midspan_pressure::<Fast>(data) {
            row(
                out,
                axle,
                "pressure",
                rib.center,
                Some(midspan),
                rib.mean_contact_pressure(),
                rib.width,
            )?;
        }
        row(
            out,
            axle,
            "patch",
            data.contact_patch_area,
            Some(data.contact_patch_width),
            data.contact_patch_length,
            patch.mz,
        )?;
        let radius = data.r;
        for index in 0..=45 {
            let compression = f64::from(index) / 1000.0;
            let data = rig.bus.data_mut().tyres.at_mut(corner);
            data.r_loaded = radius * data.camber.cos() - compression;
            data.w = 0.0;
            data.w_corner = 0.0;
            data.ground_rise = 0.0;
            rig.tyre.vertical_force(&mut rig.bus);
            let data = rig.bus.data().tyres.at(corner);
            row(
                out,
                axle,
                "vertical",
                data.r_loaded,
                Some(data.f_z),
                0.0,
                0.0,
            )?;
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [setup, model, values @ ..] = args.as_slice() else {
        return Err("expected SETUP MODEL PSI SPEED_KPH LOAD_KN CAMBER_DEG PATCH_SLIP_DEG GRIP KBEND KTORS KLAT KVERT".into());
    };
    let model =
        PneumosModel::from_selector(model).ok_or("PneumoVis supports forma, pneumos, arcus and corona")?;
    let numbers = values
        .iter()
        .map(|s| s.parse::<f64>())
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let [psi, speed, load, camber, alpha, grip, bend, yaw, lateral, vertical] = numbers.as_slice() else {
        return Err("expected ten numeric conditions and modifiers".into());
    };
    if numbers.iter().any(|x| !x.is_finite())
        || [psi, speed, load, grip, bend, yaw, lateral, vertical]
            .iter()
            .any(|x| **x <= 0.0)
    {
        return Err(
            "conditions must be finite and pressure, speed, load and modifiers must be positive".into(),
        );
    }
    let conditions = Conditions {
        pressure: psi * PSI,
        speed: speed / 3.6,
        load: load * 1000.0,
        camber: *camber,
        patch_alpha: *alpha,
    };
    let mut cfg = ConfigurationParser::from_json(&fs::read_to_string(PathBuf::from(setup))?)?;
    for (key, value) in [
        ("grip", grip),
        ("k_bend", bend),
        ("k_tors", yaw),
        ("k_lat", lateral),
        ("k_vert", vertical),
    ] {
        cfg.set(&format!("tyres.modifiers.{key}"), *value);
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "axle,series,x,y,a,b")?;
    match model {
        PneumosModel::Forma => export::<Forma>(&mut out, &cfg, &conditions, |contact, data| {
            contact.tensioned_ring_outline::<Fast>(data, 160)
        })?,
        PneumosModel::Pneumos => export::<Configured>(&mut out, &cfg, &conditions, |contact, data| {
            contact.tensioned_ring_outline::<Fast>(data, 160)
        })?,
        PneumosModel::Arcus => export::<Arcus>(&mut out, &cfg, &conditions, |_, _| Vec::new())?,
        PneumosModel::Corona => export::<Corona>(&mut out, &cfg, &conditions, |_, _| Vec::new())?,
        PneumosModel::Principia | PneumosModel::Lentus => {
            return Err("PneumoVis needs a brush variant to report footprints and geometry".into());
        }
    }
    out.flush()?;
    Ok(())
}
