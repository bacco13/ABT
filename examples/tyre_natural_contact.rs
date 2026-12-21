//! Evaluate the loaded footprint from the cached natural section.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{NaturalShape, Tyre},
};
type Fast = Passive<f64>;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let has = |flag: &str| args.iter().any(|arg| arg == flag);
    let number = |flag: &str| -> Result<Option<f64>, Box<dyn std::error::Error>> {
        args.iter()
            .position(|arg| arg == flag)
            .map(|i| {
                Ok(args
                    .get(i + 1)
                    .ok_or_else(|| format!("{flag} requires a value"))?
                    .parse()?)
            })
            .transpose()
    };
    let use_ring = has("--ring");
    let midspan = has("--midspan-pressure");
    let taper = number("--taper")?;
    let speed = number("--speed-kph")?.unwrap_or(0.0) / 3.6;
    if !speed.is_finite() {
        return Err("--speed-kph requires a finite value".into());
    }
    if midspan {
        println!("psi,camber_deg,load_n,tread_width_m,y_m,rib_width_m,pressure_pa,rib_force_n");
    } else {
        println!("psi,camber_deg,load_n,width_m,length_m,area_m2,y_m,chord_m,line_load_n_m");
    }
    for psi in [20, 25, 30] {
        let mut setup = ConfigurationParser::from_json(include_str!("natural_tyre_setup.json"))?;
        let load_closed = has("--load-closed") && !has("--membrane") && taper.is_none();
        setup.set(
            "tyres.fl.use_load_closed_footprint",
            u8::from(load_closed).into(),
        );
        if has("--membrane") || load_closed || taper.is_some() || use_ring {
            setup.set("tyres.fl.use_membrane_casing_patch", 0.0);
        } else if has("--membrane-casing") {
            setup.set("tyres.fl.use_membrane_casing_patch", 1.0);
        }
        if let Some(taper) = taper {
            setup.set("tyres.fl.membrane_pressure_taper", taper);
            setup.set("tyres.fl.use_projected_shell_pressure", 0.0);
        }
        setup.set(
            "tyres.fl.use_tensioned_ring_patch",
            u8::from(use_ring).into(),
        );
        setup.set(
            "tyres.fl.inflation_pressure",
            f64::from(psi) * 6894.757293168,
        );
        let mut tyre = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &setup);
        for camber in [0_f64, 3.] {
            for load in [4000., 5000., 8000.] {
                let data = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                data.f_z = load;
                data.omega = speed / data.r;
                data.camber = camber.to_radians();
                tyre.contact_patch(&mut bus);
                let data = bus.data().tyres.at(Corner::FrontLeft);
                if midspan {
                    let tread_width = tyre.structural.belt_width;
                    for (rib, pressure) in tyre.contact_patch.midspan_pressure::<Fast>(data) {
                        println!(
                            "{psi},{camber},{load},{tread_width},{},{},{pressure},{}",
                            rib.center, rib.width, rib.normal_force
                        );
                    }
                    continue;
                }
                for (y, chord, line_load) in
                    tyre.contact_patch.tensioned_ring_outline::<Fast>(data, 160)
                {
                    println!(
                        "{psi},{camber},{load},{},{},{},{y},{chord},{line_load}",
                        data.contact_patch_width,
                        data.contact_patch_length,
                        data.contact_patch_area
                    );
                }
            }
        }
    }
    Ok(())
}
