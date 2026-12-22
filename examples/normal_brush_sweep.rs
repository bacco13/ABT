//! Sample equilibrium pure and combined-slip forces at normal forward speed.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Tyre, TyreEquilibriumSolver};

type F = Passive<f64>;

fn main() {
    let setup = ConfigurationParser::from_json(include_str!("../setup_dil.json")).unwrap();
    println!("speed_mps,load_N,slip,alpha_rad,converged,fx_N,fy_N,mz_Nm,fx_brush_N,fy_brush_N");
    for speed in [10.0, 20.0, 35.0] {
        for load in [2000.0, 5000.0] {
            for slip in [-0.15, -0.05, 0.0, 0.05, 0.15] {
                for alpha in [-0.08_f64, 0.0, 0.08] {
                    let mut tyre = Tyre::new(Corner::FrontLeft);
                    let mut bus = Bus::new::<F>(VehicleBus::<F>::default());
                    tyre.parametrise(&mut bus, &setup);
                    bus.data_mut().chassis.u = speed;
                    let d = &mut bus.data_mut().tyres.fl;
                    d.u = speed;
                    d.v = speed * alpha.tan();
                    d.omega = speed * (1.0 + slip) / d.r;
                    d.r_loaded = d.r - load / d.k_z;
                    tyre.kinematics(&mut bus);
                    tyre.vertical_force(&mut bus);
                    tyre.contact_patch(&mut bus);
                    tyre.compound(&mut bus);
                    let converged = TyreEquilibriumSolver::default()
                        .solve(&mut tyre, &mut bus)
                        .is_ok();
                    let d = &bus.data().tyres.fl;
                    println!(
                        "{speed},{load},{slip},{alpha},{converged},{:.15},{:.15},{:.15},{:.15},{:.15}",
                        d.f_x, d.f_y, d.m_z, d.f_x_brush, d.f_y_brush
                    );
                }
            }
        }
    }
}
