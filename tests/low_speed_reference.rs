//! The LowSpeed reference law is viscous
//! near zero slip; it is not a static-contact-memory model.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre_low_speed::Tyre;

type F = Passive<f64>;

#[test]
fn low_speed_locked_wheel_force_opposes_creep_but_is_zero_at_exact_rest() {
    let setup = ConfigurationParser::from_json(include_str!("../setup_dil.json")).unwrap();
    let mut bus = Bus::new::<F>(VehicleBus::<F>::default());
    let mut tyre = Tyre::new(Corner::FrontLeft);
    tyre.parametrise(&mut bus, &setup);
    let mut force = |speed: f64| {
        let d = &mut bus.data_mut().tyres.fl;
        d.u = speed; // [m/s] longitudinal wheel-centre velocity
        d.v = 0.0; // [m/s] pure longitudinal case
        d.omega = 0.0; // [rad/s] wheel is locked
        d.f_z = 4000.0; // [N] positive prescribed normal load
        tyre.kinematics(&mut bus);
        tyre.forces(&mut bus);
        bus.data().tyres.fl.f_x // [N] road-on-tyre longitudinal force
    };
    let forward = force(0.01);
    let stationary = force(0.0);
    let reverse = force(-0.01);
    assert!(forward < 0.0 && reverse > 0.0);
    assert_eq!(stationary, 0.0);
    assert!((forward + reverse).abs() < 1.0e-10);
}
