//! Normal-load tread transport is optional, scalar-generic and sampled from
//! the production brush quadrature.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{BrushPanel, Forma, Pneumos},
};

const SPEED: f64 = 100.0 / 3.6; // [m/s]
const CORNER: Corner = Corner::FrontLeft;
type Fast = Passive<f64>;
type Ad = Tangent<f64, 1>;

struct Rig<M: ModelType<Scalar = f64>> {
    tyre: Pneumos<Forma>,
    bus: Bus<VehicleBus<M>>,
}
impl<M: ModelType<Scalar = f64>> Rig<M> {
    fn new(x: bool, y: bool) -> Self {
        Self::with_mesh(x, y, 0.0)
    }

    fn with_mesh(x: bool, y: bool, refinement: f64) -> Self {
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json")).unwrap();
        setup.set(
            "tyres.fl.shell_flattening_x",
            if x { 1.0 } else { 0.0 },
        );
        setup.set(
            "tyres.fl.shell_flattening_y",
            if y { 1.0 } else { 0.0 },
        );
        // Isolate normal shell deformation from shear-induced pressure roll.
        setup.set("tyres.fl.use_shell_contact_roll", 0.0);
        setup.set("tyres.fl.eps_gamma_x", 1.0);
        setup.set("tyres.fl.eps_gamma_y", 1.0);
        if refinement > 0.0 {
            setup.set("tyres.fl.nrows", 16.0);
            setup.set("tyres.fl.nnodes_x", 16.0);
            setup.set("tyres.fl.brush_adaptive_mesh", 0.0);
            setup.set("tyres.fl.rib_shoulder_refinement", refinement);
        }
        let mut tyre = Pneumos::at_corner(CORNER);
        let mut bus = Bus::new::<M>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        Self { tyre, bus }
    }

    fn evaluate(&mut self, gamma: M::Value, load: f64) -> Vec<BrushPanel<M::Value>> {
        let d = self.bus.data_mut().tyres.at_mut(CORNER);
        d.u = M::c(SPEED);
        d.v = M::c(0.0);
        d.omega = M::c(SPEED) / d.r;
        d.camber = gamma;
        d.f_z = M::c(load);
        d.r_loaded = d.r - d.f_z / d.k_z;
        self.tyre.kinematics(&mut self.bus);
        self.tyre.contact_patch(&mut self.bus);
        self.tyre.compound(&mut self.bus);
        self.tyre.contact_stresses(&mut self.bus)
    }
}

#[test]
fn switches_and_integrated_panel_stresses() {
    for (x, y) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut rig = Rig::<Fast>::new(x, y);
        let panels = rig.evaluate(3.0_f64.to_radians(), 5000.0);
        assert!(!panels.is_empty());
        assert_eq!(
            panels.iter().any(|p| p.flattening_x.abs() > 1e-9),
            x
        );
        assert_eq!(
            panels.iter().any(|p| p.flattening_y.abs() > 1e-9),
            y
        );
        let fx: f64 = panels
            .iter()
            .map(|p| p.shear_x * p.length * p.width)
            .sum();
        let fy: f64 = panels
            .iter()
            .map(|p| p.shear_y * p.length * p.width)
            .sum();
        let d = rig.bus.data().tyres.at(CORNER);
        assert!((fx - d.f_x_brush).abs() < 1e-8);
        assert!((fy - d.f_y_brush).abs() < 1e-8);
        if !x && !y {
            assert!(fx.abs() < 1e-8 && fy.abs() < 1e-8);
        }
        assert!(rig.evaluate(0.0, 0.0).is_empty());
    }
}

#[test]
fn upright_flattening_preserves_lateral_symmetry() {
    let mut rig = Rig::<Fast>::new(true, true);
    rig.evaluate(0.0, 5000.0);
    assert!(rig.bus.data().tyres.at(CORNER).f_y_brush.abs() < 1e-6);
    rig.evaluate(3.0_f64.to_radians(), 5000.0);
    let positive = rig.bus.data().tyres.at(CORNER).f_y_brush;
    rig.evaluate(-3.0_f64.to_radians(), 5000.0);
    let negative = rig.bus.data().tyres.at(CORNER).f_y_brush;
    assert!(
        (positive + negative).abs() < 1e-5 * positive.abs().max(1.0),
        "Fy(+gamma)={positive}, Fy(-gamma)={negative}"
    );
}

#[test]
fn normal_shell_transport_retains_camber_derivative() {
    let mut active = Rig::<Ad>::new(true, true);
    let mut passive = Rig::<Fast>::new(true, true);
    let angle = 2.3_f64.to_radians();
    let mut gamma = Ad::c(angle);
    Ad::seed(&mut gamma, 0);
    active.evaluate(gamma, 5000.0);
    let derivative = Ad::derivative(active.bus.data().tyres.at(CORNER).f_y_brush, 0);
    let step = 1e-6; // [rad]
    passive.evaluate(angle + step, 5000.0);
    let plus = passive.bus.data().tyres.at(CORNER).f_y_brush;
    passive.evaluate(angle - step, 5000.0);
    let minus = passive.bus.data().tyres.at(CORNER).f_y_brush;
    let fd = (plus - minus) / (2.0 * step);
    assert!(
        (derivative - fd).abs() < 0.02 * fd.abs().max(1.0),
        "AD={derivative} FD={fd}"
    );
}

#[test]
fn shoulder_refined_mesh_conserves_normal_load_and_uniform_longitudinal_steps() {
    let mut rig = Rig::<Fast>::with_mesh(true, true, 0.65);
    let panels = rig.evaluate(0.0, 9000.0);
    let ribs = panels.chunks_exact(16);
    assert!(ribs.remainder().is_empty());
    let widths: Vec<_> = ribs
        .map(|rib| {
            let first = &rib[0];
            assert!(rib
                .iter()
                .all(|p| (p.length - first.length).abs() < 1e-12));
            assert!(rib
                .iter()
                .all(|p| (p.width - first.width).abs() < 1e-12));
            first.width
        })
        .collect();
    assert_eq!(widths.len(), 16);
    assert!(widths[0] < widths[7]);
    for (a, b) in widths.iter().zip(widths.iter().rev()) {
        assert!((a - b).abs() < 1e-12);
    }
    let fz: f64 = panels
        .iter()
        .map(|p| p.pressure * p.length * p.width)
        .sum();
    let d = rig.bus.data().tyres.at(CORNER);
    assert!((fz - d.f_z).abs() < 1e-6 * d.f_z);
    assert!((widths.iter().sum::<f64>() - d.contact_patch_width).abs() < 1e-10);
    assert!(d.f_y_brush.abs() < 1e-6);
}

#[test]
fn shoulder_refinement_retains_camber_derivatives() {
    let mut active = Rig::<Ad>::with_mesh(true, true, 0.65);
    let mut passive = Rig::<Fast>::with_mesh(true, true, 0.65);
    let angle = 2.3_f64.to_radians();
    let mut gamma = Ad::c(angle);
    Ad::seed(&mut gamma, 0);
    active.evaluate(gamma, 5000.0);
    let derivative = Ad::derivative(active.bus.data().tyres.at(CORNER).f_y_brush, 0);
    let step = 1e-6;
    passive.evaluate(angle + step, 5000.0);
    let plus = passive.bus.data().tyres.at(CORNER).f_y_brush;
    passive.evaluate(angle - step, 5000.0);
    let minus = passive.bus.data().tyres.at(CORNER).f_y_brush;
    let fd = (plus - minus) / (2.0 * step);
    assert!(
        (derivative - fd).abs() < 0.02 * fd.abs().max(1.0),
        "AD={derivative} FD={fd}"
    );
}
