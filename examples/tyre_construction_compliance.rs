//! One-factor-at-a-time diagnosis of the construction tyre at 8 kN.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{Tyre, TyreEquilibriumSolver},
};
type Fast = Passive<f64>;
const PRESSURE: f64 = 25.0 * 6_894.757_293_168;
const FZ: f64 = 8000.0;

#[derive(Debug, Clone, Copy)]
struct Case {
    name: &'static str,
    legacy: bool,
    ring: bool,
    unscaled: bool,
    ei: Option<f64>,
    foundation: Option<f64>,
}

fn config(legacy: bool, ring: bool) -> ConfigurationParser {
    let mut setup = ConfigurationParser::from_json(if legacy {
        include_str!("../tests/reference/legacy_tyre_setup.json")
    } else {
        include_str!("natural_tyre_setup.json")
    })
    .expect("valid example setup");
    setup.set("tyres.fl.inflation_pressure", PRESSURE);
    setup.set(
        "tyres.fl.use_tensioned_ring_patch",
        u8::from(ring).into(),
    );
    // Keep the original footprint for this historical bending comparison.
    setup.set("tyres.fl.use_load_closed_footprint", 0.0);
    setup.set("tyres.fl.use_membrane_casing_patch", 0.0);
    setup
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args().nth(1).as_deref() == Some("--longitudinal") {
        return longitudinal_stiffness();
    }

    let mut legacy = Tyre::new(Corner::FrontLeft);
    let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
    legacy.parametrise(&mut bus, &config(true, false));
    let ei = legacy.structural.belt_bending_rigidity();
    let nominal = bus.data().tyres.at(Corner::FrontLeft).k_lateral;
    let kw = nominal * 0.5 * (nominal / (8.0 * ei)).cbrt();

    let physical = Case {
        name: "construction",
        legacy: false,
        ring: false,
        unscaled: true,
        ei: None,
        foundation: None,
    };
    let cases = [
        Case {
            name: "calibrated",
            legacy: true,
            ..physical
        },
        physical,
        Case {
            name: "construction_effective_bending",
            unscaled: false,
            ..physical
        },
        Case {
            name: "legacy_EI_only",
            ei: Some(ei),
            ..physical
        },
        Case {
            name: "legacy_foundation_only",
            foundation: Some(kw),
            ..physical
        },
        Case {
            name: "legacy_EI_and_foundation",
            ei: Some(ei),
            foundation: Some(kw),
            ..physical
        },
        Case {
            name: "construction_ring_contact",
            ring: true,
            ..physical
        },
    ];
    println!("case,speed_kph,C_N_deg,EI_N_m2,EA_N,kw_N_m2,Ky_N_m,Kx_N_m,Ktheta_Nm_rad,tread_stiffness_N_m,area_m2,width_m,length_m");
    for speed in [100.0_f64, 200.0] {
        for case in cases {
            let mut tyre = Tyre::new(Corner::FrontLeft);
            let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
            let mut setup = config(case.legacy, case.ring);
            if case.unscaled {
                setup.set(
                    "tyres.fl.construction.belt.bending_rigidity_factor",
                    1.0,
                );
            }
            tyre.parametrise(&mut bus, &setup);
            let natural_ei = tyre.structural.belt_bending_rigidity();
            let nominal = bus.data().tyres.at(Corner::FrontLeft).k_lateral;
            let actual_ei = case.ei.unwrap_or(natural_ei);
            let actual_kw = case
                .foundation
                .unwrap_or(0.5 * nominal * (nominal / (8.0 * natural_ei)).cbrt());
            if case.ei.is_some() || case.foundation.is_some() {
                // Diagnostic overrides only. Keep the brush axial rigidity,
                // natural shape and reference hoop force fixed while changing EI.
                tyre.structural.belt_bending_rigidity_factor *= actual_ei / natural_ei;
                tyre.structural.k_lateral = 8.0 * actual_ei * (actual_kw / (4.0 * actual_ei)).powf(0.75);
                tyre.structural.k_lateral_pressure_slope = 0.0;
            }
            let mut forces = [0.0; 2];
            for (i, angle) in [-0.5_f64, 0.5].into_iter().enumerate() {
                let data = bus.data_mut();
                let v = speed / 3.6;
                data.chassis.u = v;
                let d = data.tyres.at_mut(Corner::FrontLeft);
                d.u = v;
                d.v = v.hypot(tyre.structural.standstill_speed) * angle.to_radians().tan();
                d.omega = v / d.r;
                d.r_loaded = d.r - FZ / d.k_z;
                d.dx = 0.0;
                d.dy = 0.0;
                d.dtheta = 0.0;
                tyre.kinematics(&mut bus);
                tyre.vertical_force(&mut bus);
                tyre.contact_patch(&mut bus);
                tyre.compound(&mut bus);
                tyre.forces(&mut bus);
                TyreEquilibriumSolver::default().solve(&mut tyre, &mut bus)?;
                forces[i] = bus.data().tyres.at(Corner::FrontLeft).f_y;
            }
            let d = bus.data().tyres.at(Corner::FrontLeft);
            println!(
                "{},{},{},{},{},{},{},{},{},{},{},{},{}",
                case.name,
                speed,
                forces[0] - forces[1],
                actual_ei,
                tyre.structural.belt_axial_rigidity(),
                actual_kw,
                d.k_lateral_effective,
                d.k_longitudinal,
                d.k_torsional,
                d.tangential_stiffness,
                d.contact_patch_area,
                d.contact_patch_width,
                d.contact_patch_length
            );
        }
    }
    Ok(())
}

fn longitudinal_stiffness() -> Result<(), Box<dyn std::error::Error>> {
    const SPEED: f64 = 100.0 / 3.6;
    println!("case,fz_N,slip_ratio,Fx_N,belt_EA_N,Kx_N_m");
    let solver = TyreEquilibriumSolver::default();
    for (name, legacy, use_foundation, stretch) in [
        ("calibrated_uniform", true, false, true),
        ("construction_no_stretch", false, false, false),
        ("construction_uniform", false, false, true),
        ("construction_foundation", false, true, true),
    ] {
        let mut tyre = Tyre::new(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &config(legacy, false));
        tyre.structural.use_longitudinal_belt_foundation = use_foundation;
        if !stretch {
            tyre.structural.belt_strain_factor = 0.0;
        }
        for load in [4000.0, 8000.0] {
            for tick in -100..=100 {
                let slip = f64::from(tick) * 0.001;
                let data = bus.data_mut();
                data.chassis.u = SPEED;
                let d = data.tyres.at_mut(Corner::FrontLeft);
                d.u = SPEED;
                d.omega = SPEED * (1.0 + slip) / d.r;
                d.r_loaded = d.r - load / d.k_z;
                (d.dx, d.dy, d.dtheta) = (0.0, 0.0, 0.0);
                tyre.kinematics(&mut bus);
                tyre.vertical_force(&mut bus);
                tyre.contact_patch(&mut bus);
                tyre.compound(&mut bus);
                tyre.forces(&mut bus);
                solver.solve(&mut tyre, &mut bus)?;
                let d = bus.data().tyres.at(Corner::FrontLeft);
                println!(
                    "{name},{load},{slip},{},{},{}",
                    d.f_x,
                    tyre.structural.belt_axial_rigidity(),
                    d.k_longitudinal
                );
            }
        }
    }
    Ok(())
}
