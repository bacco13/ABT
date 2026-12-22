//! Export contact patches at prescribed normal load. Pass --clt first to include the CLT footprint.
use fabrica::{Bus, ConfigurationParser, ModelType, Passive, Tangent};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{ContactModel, NaturalShape, Tyre},
};
use std::{hint::black_box, time::Instant};

type Fast = Passive<f64>;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1).peekable();
    let include_clt = args.peek().is_some_and(|arg| arg == "--clt");
    if include_clt {
        args.next();
    }
    let models: &[(&str, f64, f64)] = if include_clt {
        &[("legacy", 0.0, 0.0), ("shell", 1.0, 0.0), ("clt", 0.0, 1.0)]
    } else {
        &[("legacy", 0.0, 0.0), ("shell", 1.0, 0.0)]
    };
    if args.peek().is_some_and(|arg| arg == "--timing") {
        timing::<Fast>("passive", models)?;
        timing::<Tangent<f64, 4>>("AD4", models)?;
        return Ok(());
    }
    let psi = args.next().map_or(Ok(25.0_f64), |p| p.parse())?;
    let speed_kph = args.next().map_or(Ok(0.0_f64), |v| v.parse())?;
    let speed = speed_kph / 3.6;
    let loads = args
        .map(|f| f.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()?;
    let loads = if loads.is_empty() {
        vec![5000.0, 8000.0]
    } else {
        loads
    };
    println!("model,axle,camber_deg,load_n,psi,speed_kph,width_m,length_m,area_m2,rib,y_m,dy_m,x_m,pressure_pa,rib_load_n");
    for (axle, corner) in [("front", Corner::FrontLeft), ("rear", Corner::RearLeft)] {
        for &(name, coupled, clt) in models {
            let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json"))?;
            let prefix = format!("tyres.{}", corner.name());
            setup.set(
                &format!("{prefix}.use_coupled_shell_contact"),
                coupled,
            );
            setup.set(&format!("{prefix}.use_clt_bending_patch"), clt);
            setup.set(
                &format!("{prefix}.inflation_pressure"),
                psi * 6894.757293168,
            );
            let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
            let mut bus = Bus::new::<Fast>(VehicleBus::default());
            tyre.parametrise(&mut bus, &setup);
            for camber in [0.0_f64, 3.0] {
                for &load in &loads {
                    let data = bus.data_mut().tyres.at_mut(corner);
                    data.f_z = load;
                    data.camber = camber.to_radians();
                    data.omega = speed / data.r;
                    let passage = tyre.contact_patch.evaluate::<Fast>(data, false);
                    assert!(passage.is_none());
                    let passage = tyre.contact_patch.passage::<Fast>(data);
                    assert!(
                        (passage
                            .ribs
                            .iter()
                            .map(|r| r.normal_force)
                            .sum::<f64>()
                            - load)
                            .abs()
                            < 1e-7
                    );
                    for (i, rib) in passage.ribs.iter().enumerate() {
                        for j in 0..=120 {
                            let unit = (j as f64 - 60.0) / 60.0;
                            let x = 0.5 * rib.length * unit;
                            let pressure = passage
                                .resolved_pressure(i, x)
                                .unwrap_or_else(|| {
                                    rib.mean_contact_pressure()
                                        * tyre
                                            .contact_patch
                                            .longitudinal_pressure()
                                            .shape_at(unit)
                                });
                            println!("{name},{axle},{camber},{load},{psi},{speed_kph},{},{},{},{i},{},{},{x},{pressure},{}",
                                data.contact_patch_width, data.contact_patch_length, data.contact_patch_area,
                                rib.center, rib.width, rib.normal_force);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn timing<M: ModelType<Scalar = f64>>(
    arithmetic: &str,
    models: &[(&str, f64, f64)],
) -> Result<(), Box<dyn std::error::Error>> {
    const REPEATS: usize = 250;
    for &(name, coupled, clt) in models {
        let mut setup = ConfigurationParser::from_json(include_str!("../setup_01.json"))?;
        setup.set("tyres.fl.use_coupled_shell_contact", coupled);
        setup.set("tyres.fl.use_clt_bending_patch", clt);
        setup.set("tyres.fl.use_shell_contact_roll", 0.0);
        let mut tyre = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
        let mut bus = Bus::new::<M>(VehicleBus::default());
        tyre.parametrise(&mut bus, &setup);
        let d = &mut bus.data_mut().tyres.fl;
        d.omega = M::c(80.0);
        M::seed(&mut d.omega, 3);
        M::seed(&mut d.inflation_pressure, 2);
        let start = Instant::now();
        for i in 0..REPEATS {
            d.f_z = M::c(5000.0 + 3000.0 * (i % 4) as f64 / 3.0);
            d.camber = M::c((3.0 * (i % 2) as f64).to_radians());
            M::seed(&mut d.f_z, 0);
            M::seed(&mut d.camber, 1);
            black_box(tyre.contact_patch.evaluate::<M>(d, true));
        }
        let microseconds = start.elapsed().as_secs_f64() * 1e6 / REPEATS as f64;
        println!("{arithmetic},{name},{microseconds:.1} us per contact evaluation");
    }
    Ok(())
}
