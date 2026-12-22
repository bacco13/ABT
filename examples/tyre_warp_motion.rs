//! Export the width-dependent belt displacement at two steady loads.
use std::error::Error;

use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{BeltInput, NaturalShape, Tyre, TyreEquilibriumSolver},
};

type Fast = Passive<f64>;
const CORNER: Corner = Corner::FrontLeft;

fn main() -> Result<(), Box<dyn Error>> {
    let mut setup = ConfigurationParser::from_json(include_str!("natural_tyre_setup.json"))?;
    setup.set("tyres.fl.use_belt_width_warp", 1.0);
    let mut tyre = Tyre::<NaturalShape>::at_corner(CORNER);
    let mut bus = Bus::new::<Fast>(VehicleBus::default());
    tyre.parametrise(&mut bus, &setup);
    let speed = 100.0 / 3.6;
    println!("case,alpha_deg,camber_deg,fx_N,fy_N,x_m,y_m,axial_warp_m,lateral_warp_m");
    for (name, alpha, camber) in [("upright_slip", 0.5_f64, 0.0_f64), ("camber", 0.0, 3.0)] {
        let data = bus.data_mut();
        data.chassis.u = speed;
        let d = data.tyres.at_mut(CORNER);
        d.u = speed;
        d.omega = speed / d.r;
        d.v = speed.hypot(tyre.structural.standstill_speed) * alpha.to_radians().tan();
        d.camber = camber.to_radians();
        d.r_loaded = d.r - 8000.0 / d.k_z;
        [d.dx, d.dy, d.dtheta] = [0.0; 3];
        tyre.kinematics(&mut bus);
        tyre.vertical_force(&mut bus);
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        TyreEquilibriumSolver::default().solve(&mut tyre, &mut bus)?;
        let d = bus.data().tyres.at(CORNER);
        let structure = &tyre.structural;
        let reference = tyre
            .natural_section()
            .expect("construction example");
        let pneumatic = reference.hoop_tension / reference.pressure * d.inflation_pressure;
        let mass_per_length = structure.belt_density * structure.belt_width * structure.belt_thickness;
        let belt_speed = d.omega * d.r;
        let half_length = d.contact_patch_length * 0.5;
        let half_width = structure.belt_width * 0.5;
        let profile = structure.treadsim_belt::<Fast>(BeltInput {
            lateral_deflection: d.dy,
            lateral_stiffness: d.k_lateral,
            belt_tension: pneumatic + mass_per_length * belt_speed * belt_speed,
            torsional_deflection: d.dtheta,
            lateral_force: d.f_y,
            longitudinal_force: d.f_x,
            camber: d.camber,
            radius: d.r,
            half_length,
            half_width: d.contact_patch_width * 0.5,
        });
        for i in -30..=30 {
            let x = f64::from(i) * half_length / 30.0;
            for j in -20..=20 {
                let y = f64::from(j) * half_width / 20.0;
                let [u, v] = profile.warp_displacement(x, y);
                println!(
                    "{name},{alpha},{camber},{},{},{x},{y},{u},{v}",
                    d.f_x, d.f_y
                );
            }
        }
    }
    Ok(())
}
