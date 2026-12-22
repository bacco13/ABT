//! Compare local hybrid derivatives with central differences away from switches.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::Tyre;

type F = Passive<f64>;
type D = Tangent<f64, 8>;

fn evaluate<M: ModelType>(input: [M::Value; 5]) -> [M::Value; 4] {
    let setup = ConfigurationParser::from_json(include_str!("../setup_dil.json")).unwrap();
    let mut bus = Bus::new::<M>(VehicleBus::<M>::default());
    let mut tyre = Tyre::new(Corner::FrontLeft);
    tyre.parametrise(&mut bus, &setup);
    let d = &mut bus.data_mut().tyres.fl;
    [d.u, d.v, d.omega, d.dx, d.dy] = input;
    d.r_loaded = d.r - M::c(4000.0) / d.k_z; // [m] nominal 4 kN compression
    tyre.kinematics(&mut bus);
    tyre.vertical_force(&mut bus);
    tyre.contact_patch(&mut bus);
    tyre.compound(&mut bus);
    tyre.forces(&mut bus);
    tyre.dynamics(&mut bus);
    let d = &bus.data().tyres.fl;
    [d.f_x, d.f_y, d.dx_dot, d.dy_dot]
}

#[test]
fn hybrid_local_jacobian_matches_finite_differences() {
    let x = [0.2, 0.03, 0.6, 0.0005, -0.0003];
    let mut active = x.map(D::c);
    for (i, value) in active.iter_mut().enumerate() {
        D::seed(value, i);
    }
    let y = evaluate::<D>(active);
    for column in 0..x.len() {
        let step = if column >= 3 { 1e-8 } else { 1e-6 };
        let mut plus = x;
        let mut minus = x;
        plus[column] += step;
        minus[column] -= step;
        let high = evaluate::<F>(plus);
        let low = evaluate::<F>(minus);
        for row in 0..y.len() {
            let ad = D::derivative(y[row], column);
            let fd = (high[row] - low[row]) / (2.0 * step);
            let scale = ad.abs().max(fd.abs()).max(1.0);
            assert!(
                ad.is_finite() && fd.is_finite() && (ad - fd).abs() < 5e-4 * scale,
                "output {row}, input {column}: AD={ad}, FD={fd}"
            );
        }
    }
}
