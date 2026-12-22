use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{Tyre, TyreEquilibriumSolver},
};

type Fast = Passive<f64>;
const CORNER: Corner = Corner::FrontLeft;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for active in [0., 1.] {
        let mut setup = ConfigurationParser::from_json(include_str!("natural_tyre_setup.json"))?;
        setup.set("tyres.fl.use_shell_contact_roll", active);
        let mut tyre = Tyre::new(CORNER);
        let mut bus = Bus::new::<Fast>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        for (i, (camber, slip)) in [(0_f64, 0_f64), (0., 3.), (2., 0.), (2., 3.), (-2., -3.)]
            .into_iter()
            .enumerate()
        {
            let speed: f64 = 100. / 3.6;
            let b = bus.data_mut();
            b.chassis.u = speed;
            let d = b.tyres.at_mut(CORNER);
            d.u = speed;
            d.v = (speed * speed + tyre.structural.standstill_speed.powi(2)).sqrt() * slip.to_radians().tan();
            d.omega = speed / d.r;
            d.r_loaded = d.r - 5000. / d.k_z;
            d.camber = camber.to_radians();
            d.dx = 0.;
            d.dy = 0.;
            d.dtheta = 0.;
            tyre.kinematics(&mut bus);
            tyre.vertical_force(&mut bus);
            tyre.contact_patch(&mut bus);
            tyre.compound(&mut bus);
            TyreEquilibriumSolver::default().solve(&mut tyre, &mut bus)?;
            let d = bus.data().tyres.at(CORNER);
            let ribs = tyre.contact_patch.midspan_pressure::<Fast>(d);
            let cy = ribs
                .iter()
                .map(|(r, _)| r.center * r.normal_force)
                .sum::<f64>()
                / d.f_z;
            let fz = d.f_z;
            assert!(
                (ribs
                    .iter()
                    .map(|(r, _)| r.normal_force)
                    .sum::<f64>()
                    - fz)
                    .abs()
                    < 1e-7
            );
            println!(
                "case,{active},{i},{camber},{slip},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                d.f_y,
                d.m_x,
                cy,
                d.contact_patch_pressure_centre,
                d.contact_patch_shear_roll,
                d.contact_patch_shell_roll,
                d.contact_patch_area,
                d.contact_patch_width,
                d.contact_patch_length,
                d.inflation_pressure,
                d.r_loaded,
                fz,
                d.dy
            );
            for (r, p) in ribs {
                println!(
                    "pressure,{active},{i},{},{},{},{}",
                    r.center, r.width, p, r.normal_force
                );
            }
            for (y, l, _) in tyre
                .contact_patch
                .tensioned_ring_outline::<Fast>(d, 320)
            {
                println!("outline,{active},{i},{y},{l}");
            }
        }
    }
    Ok(())
}
