//! Inspect the 8 kN, one-degree front tyre target against tread modulus.
//! Run from the crate directory with `cargo run --release --example tyre_calibration_audit`.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{Tyre, TyreEquilibriumSolver};

type Fast = Passive<f64>;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let base = ConfigurationParser::from_json(&std::fs::read_to_string("setup_01.json")?)?;
    for modulus in [
        250_000.0, 350_000.0, 400_000.0, 450_000.0, 500_000.0, 600_000.0,
    ] {
        let mut setup = base.clone();
        setup.set("tyres.fl.compound_shear_modulus", modulus); // [Pa] reference shear modulus
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        let data = bus.data_mut();
        data.chassis.u = 20.0; // [m/s] reference vehicle speed
        let t = &mut data.tyres.fl;
        t.u = 20.0; // [m/s] wheel-centre longitudinal velocity
        t.v = 20.0 * 1.0_f64.to_radians().tan(); // [m/s] nominal 1° lateral velocity
        t.omega = 20.0 / t.r; // [rad/s] free rolling speed
        t.r_loaded = t.r - 8000.0 / t.k_z; // [m] static compression for 8 kN
        tyre.kinematics(&mut bus);
        tyre.vertical_force(&mut bus);
        tyre.contact_patch(&mut bus);
        tyre.compound(&mut bus);
        let report = TyreEquilibriumSolver::default().solve(&mut tyre, &mut bus)?;
        println!(
            "G = {modulus:8.0} Pa, Fy = {:9.3} N, force residual = {:.6} N",
            bus.data().tyres.fl.f_y,
            report.force_error[1]
        );
    }
    Ok(())
}
