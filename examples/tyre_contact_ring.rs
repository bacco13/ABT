//! Export loaded outlines and lateral load density for both contact models.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::Tyre;

type Fast = Passive<f64>;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let source = include_str!("../tests/reference/legacy_tyre_setup.json");
    let option = std::env::args().nth(1);
    let use_casing = option.as_deref() == Some("--illustrative-casing");
    let foundation: f64 = option
        .filter(|_| !use_casing)
        .map(|s| s.parse())
        .transpose()?
        .unwrap_or(20.0e6);
    if !foundation.is_finite() || foundation <= 0.0 {
        return Err("ring foundation must be finite and positive in N/m³".into());
    }
    println!(
        "ring,psi,camber_deg,load_n,area_m2,length_m,width_m,approach_m,y_m,chord_m,line_load_n_m"
    );
    for use_ring in [false, true] {
        for psi in [20, 25, 30] {
            for camber in [0_f64, 3.] {
                let mut config = ConfigurationParser::from_json(source)?;
                config.set(
                    "tyres.fl.use_tensioned_ring_patch",
                    u8::from(use_ring).into(),
                );
                config.set(
                    "tyres.fl.inflation_pressure",
                    f64::from(psi) * 6894.757293168,
                );
                config.set("tyres.fl.nrows", 8.0);
                config.set("tyres.fl.ring_patch_foundation", foundation);
                if use_casing {
                    config.set("tyres.fl.ring_patch_casing_section", 1.0);
                    config.set("tyres.fl.casing_bead_radius", 0.2286);
                    config.set("tyres.fl.casing_bead_width", 0.30);
                    config.set("tyres.fl.casing_free_length", 0.14);
                }
                let mut tyre = Tyre::new(Corner::FrontLeft);
                let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
                tyre.parametrise(&mut bus, &config);
                if use_ring && psi == 25 && camber == 0.0 {
                    if let Some([air, wall, shear]) =
                        tyre.contact_patch.casing_support_coefficients()
                    {
                        eprintln!("casing_support,{air},{wall},{shear}");
                    }
                }
                for force in [4000., 5000., 8000.] {
                    let data = bus.data_mut().tyres.at_mut(Corner::FrontLeft);
                    data.f_z = force;
                    data.camber = camber.to_radians();
                    data.omega = 30. / data.r;
                    tyre.contact_patch(&mut bus);
                    let data = bus.data().tyres.at(Corner::FrontLeft);
                    let outline = if use_ring {
                        tyre.contact_patch.tensioned_ring_outline::<Fast>(data, 400)
                    } else {
                        let patch = tyre.contact_patch.footprint::<Fast>(
                            force,
                            data.inflation_pressure,
                            data.r,
                        );
                        (0..=400)
                            .map(|i| {
                                let y = patch.width * (f64::from(i) / 400. - 0.5);
                                let length = patch.length_at(y);
                                (y, length, length * force / patch.area)
                            })
                            .collect()
                    };
                    for (y, length, line_load) in outline {
                        println!(
                            "{},{psi},{camber},{force},{},{},{},{},{y},{length},{line_load}",
                            u8::from(use_ring),
                            data.contact_patch_area,
                            data.contact_patch_length,
                            data.contact_patch_width,
                            data.contact_patch_ring_depth
                        );
                    }
                }
            }
        }
    }
    Ok(())
}
