//! Free-rolling normal-load flattening audit at zero slip angle.
//! cargo run --release --example tyre_shell_flattening > shell_flattening.csv
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{NaturalShape, Tyre, TyreEquilibriumSolver},
};

type Fast = Passive<f64>;
const SPEED: f64 = 100.0 / 3.6; // [m/s]
const PRESSURE: f64 = 25.0 * 6894.757293168; // [Pa]

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let no_roll = std::env::args().any(|arg| arg == "--no-roll");
    let full_spin = std::env::args().any(|arg| arg == "--full-spin");
    println!("axle,case,fz_N,camber_deg,r_slip,fx_N,fy_N,mz_Nm,spin_torque_Nm,x_m,y_m,dx_m,dy_m,p_Pa,tx_Pa,ty_Pa,flattening_x_m,flattening_y_m");
    for (axle, corner) in [("front", Corner::FrontLeft), ("rear", Corner::RearLeft)] {
        for (name, spin, x, y) in [
            ("none", false, false, false),
            ("spin", true, false, false),
            ("flattening_x", false, true, false),
            ("flattening_y", false, false, true),
            ("flattening", false, true, true),
            ("both", true, true, true),
        ] {
            let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json"))?;
            let prefix = format!("tyres.{}", corner.name());
            if no_roll { setup.set(&format!("{prefix}.use_shell_contact_roll"), 0.0); }
            setup.set(&format!("{prefix}.inflation_pressure"), PRESSURE);
            setup.set(&format!("{prefix}.shell_flattening_x"), if x { 1.0 } else { 0.0 });
            setup.set(&format!("{prefix}.shell_flattening_y"), if y { 1.0 } else { 0.0 });
            if full_spin && spin {
                setup.set(&format!("{prefix}.eps_gamma_x"), 0.0);
                setup.set(&format!("{prefix}.eps_gamma_y"), 0.0);
            }
            if !spin {
                setup.set(&format!("{prefix}.eps_gamma_x"), 1.0);
                setup.set(&format!("{prefix}.eps_gamma_y"), 1.0);
            }
            let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
            let mut bus = Bus::new::<Fast>(VehicleBus::default());
            tyre.parametrise(&mut bus, &setup);
            let solver = TyreEquilibriumSolver { carcass_tolerance: 3.0e-6, ..Default::default() };
            for load in [2000.0, 5000.0, 8000.0] {
                'condition: for gamma in [0.0_f64, 3.0] {
                    {
                        let vehicle = bus.data_mut();
                        vehicle.chassis.u = SPEED;
                        let d = vehicle.tyres.at_mut(corner);
                        d.u = SPEED;
                        d.v = 0.0;
                        d.camber = gamma.to_radians();
                        d.omega = SPEED / d.r;
                        d.r_loaded = d.r - load / d.k_z;
                        d.w = 0.0;
                        d.w_corner = 0.0;
                        d.dx = 0.0;
                        d.dy = 0.0;
                        d.dtheta = 0.0;
                    }
                    tyre.kinematics(&mut bus);
                    // Prescribe Fz directly, independently of Altus vertical model.
                    bus.data_mut().tyres.at_mut(corner).f_z = load;
                    tyre.contact_patch(&mut bus);
                    tyre.compound(&mut bus);
                    // Secant solve the wheel speed outside the production model.
                    // Each trial converges all three carcass states first.
                    let mut old: Option<(f64, f64)> = None;
                    let mut slip = 0.0;
                    for _ in 0..30 {
                        let d = bus.data_mut().tyres.at_mut(corner);
                        d.omega = SPEED * (1.0 + slip) / d.r;
                        tyre.kinematics(&mut bus);
                        tyre.contact_patch(&mut bus);
                        tyre.compound(&mut bus);
                        if let Err(error) = solver.solve(&mut tyre, &mut bus) {
                            // Robust damped fixed-point fallback for near-zero shear
                            // branches of the piecewise contact-pressure projection.
                            let mut converged = false;
                            for _ in 0..600 {
                                tyre.forces_and_dynamics(&mut bus);
                                let d = bus.data_mut().tyres.at_mut(corner);
                                let residual = [
                                    d.f_x_brush / d.k_longitudinal - d.dx,
                                    d.f_y_brush / d.k_lateral_effective - d.dy,
                                    d.m_z_yaw_brush / d.k_torsional - d.dtheta,
                                ];
                                if residual.iter().all(|v| v.abs() < 3.0e-6) {
                                    converged = true;
                                    break;
                                }
                                d.dx += 0.05 * residual[0];
                                d.dy += 0.05 * residual[1];
                                d.dtheta += 0.05 * residual[2];
                            }
                            if !converged {
                                eprintln!("fallback failed {axle} {name} {load} {gamma}: {error}");
                                continue 'condition;
                            }
                        }
                        let force = bus.data().tyres.at(corner).f_x_brush;
                        if force.abs() < 0.05 { break; }
                        let next = match old {
                            Some((s, f)) if (force - f).abs() > 1e-8 =>
                                slip - force * (slip - s) / (force - f),
                            _ => slip - force / 200_000.0,
                        };
                        old = Some((slip, force));
                        slip = next.clamp(-0.2, 0.2);
                    }
                    let panels = tyre.contact_stresses(&mut bus);
                    let d = bus.data().tyres.at(corner);
                    let fx = d.f_x_brush;
                    if fx.abs() >= 0.1 { eprintln!("free rolling not converged: {name} {axle} {load} {gamma} {fx}"); continue 'condition; }
                    eprintln!("{axle} {name} Fz={load} gamma={gamma} Fx={fx:.3} Fy={:.1} slip={:.5}", d.f_y_brush, d.r_slip);
                    for p in panels {
                        println!("{axle},{name},{load},{gamma},{},{fx},{},{},{},{},{},{},{},{},{},{},{},{}",
                            d.r_slip, d.f_y_brush, d.m_z_brush, d.m_camber_spin,
                            p.x, p.y, p.length, p.width, p.pressure, p.shear_x, p.shear_y,
                            p.flattening_x, p.flattening_y);
                    }
                }
            }
        }
    }
    Ok(())
}
