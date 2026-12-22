//! Export the running NaturalShape footprint and in-plane belt geometry.
use std::{error::Error, fs};

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{NaturalShape, StructureModel, Tyre, TyreEquilibriumSolver},
};

type Fast = Passive<f64>;
const CORNER: Corner = Corner::FrontLeft;
const SPEED: f64 = 100.0 / 3.6;
const LOAD: f64 = 6000.0;
const PSI: f64 = 6894.757293168;

struct Rig {
    tyre: Tyre<NaturalShape>,
    bus: Bus<VehicleBus<Fast>>,
    solver: TyreEquilibriumSolver,
}

impl Rig {
    fn trial(&mut self, camber: f64, alpha: f64, kappa: f64) -> Result<f64, Box<dyn Error>> {
        let data = self.bus.data_mut();
        data.chassis.u = SPEED;
        let d = data.tyres.at_mut(CORNER);
        d.u = SPEED;
        d.v = SPEED.hypot(self.tyre.structural.standstill_speed()) * alpha.to_radians().tan();
        d.omega = SPEED * (1.0 + kappa) / d.r;
        d.camber = camber.to_radians();
        d.r_loaded = d.r - LOAD / d.k_z;
        self.tyre.kinematics(&mut self.bus);
        self.tyre.vertical_force(&mut self.bus);
        self.tyre.contact_patch(&mut self.bus);
        self.tyre.compound(&mut self.bus);
        self.solver.solve(&mut self.tyre, &mut self.bus)?;
        Ok(self.bus.data().tyres.at(CORNER).f_x)
    }

    fn free_roll(&mut self, camber: f64, alpha: f64) -> Result<(), Box<dyn Error>> {
        let mut previous = (0.0, self.trial(camber, alpha, 0.0)?);
        if previous.1.abs() < 1e-5 {
            return Ok(());
        }
        let mut slip = 0.001;
        for _ in 0..15 {
            let fx = self.trial(camber, alpha, slip)?;
            if fx.abs() < 1e-5 {
                return Ok(());
            }
            let next = slip - fx * (slip - previous.0) / (fx - previous.1);
            if !next.is_finite() || next.abs() > 0.2 {
                break;
            }
            previous = (slip, fx);
            slip = next;
        }
        Err(format!("free rolling failed at camber={camber} deg, alpha={alpha} deg").into())
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let json = std::env::args().nth(1).map_or_else(
        || Ok(include_str!("../setup_01.json").to_owned()),
        fs::read_to_string,
    )?;
    let mut setup = ConfigurationParser::from_json(&json)?;
    setup.set("tyres.fl.inflation_pressure", 25.0 * PSI);
    let mut rig = Rig {
        tyre: Tyre::<NaturalShape>::at_corner(CORNER),
        bus: Bus::new::<Fast>(VehicleBus::default()),
        solver: TyreEquilibriumSolver {
            carcass_tolerance: 1e-12,
            ..TyreEquilibriumSolver::default()
        },
    };
    rig.tyre.parametrise(&mut rig.bus, &setup);
    println!("case,camber_deg,aslip_deg,kappa,fx_n,fy_n,fz_n,mz_nm,shell_roll_deg,x_m,y_m,ux_m,uy_m,xbelt_m,ybelt_m");
    for (name, camber, alpha) in [
        ("upright", 0.0, 0.0),
        ("camber", 3.0, 0.0),
        ("camber_slip", 3.0, 2.0),
    ] {
        rig.free_roll(camber, alpha)?;
        let d = rig.bus.data_mut().tyres.at_mut(CORNER);
        if (d.f_z - LOAD).abs() > 1e-6 || d.f_x.abs() > 1e-5 {
            return Err("equilibrium failed to meet requested loads".into());
        }
        let outline = rig
            .tyre
            .contact_patch
            .tensioned_ring_outline::<Fast>(d, 96);
        let forces = [d.f_x, d.f_y, d.f_z, d.m_z];
        let prepared = rig.tyre.structural.prepare::<Fast>(d);
        let belt = rig
            .tyre
            .structural
            .profile::<Fast>(d, CORNER, prepared);
        for (y, chord, _) in outline {
            for i in 0..=96 {
                let x = (f64::from(i) / 96.0 - 0.5) * chord;
                let [ux, uy] = belt.in_plane_displacement(x, y, d.dx, 1.0);
                let [fx, fy, fz, mz] = forces;
                println!(
                    "{name},{camber},{alpha},{},{fx},{fy},{fz},{mz},{},{x},{y},{ux},{uy},{},{}",
                    d.r_slip,
                    d.contact_patch_shell_roll.to_degrees(),
                    x + ux,
                    y + uy
                );
            }
        }
    }
    Ok(())
}
