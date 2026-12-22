//! Export a prestressed construction tangent for the Koutný shell contact reference.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::{
    bus::{Corner, VehicleBus},
    tyre::{NaturalShape, Tyre},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let mut positional = Vec::new();
    let mut speed_kph = 0.0;
    let mut corner = Corner::FrontLeft;
    while let Some(arg) = args.next() {
        if arg == "--speed-kph" {
            speed_kph = args
                .next()
                .ok_or("--speed-kph requires a value")?
                .parse::<f64>()?;
        } else if arg == "--corner" {
            corner = match args.next().as_deref() {
                Some("fl") => Corner::FrontLeft,
                Some("rl") => Corner::RearLeft,
                _ => return Err("--corner requires fl or rl".into()),
            };
        } else {
            positional.push(arg);
        }
    }
    let mut positional = positional.into_iter();
    let pressure_psi = positional
        .next()
        .map_or(Ok(25.0), |v| v.parse::<f64>())?;
    let source = positional.next().map_or_else(
        || Ok(include_str!("natural_tyre_setup.json").to_owned()),
        std::fs::read_to_string,
    )?;
    let mut setup = ConfigurationParser::from_json(&source)?;
    let pressure = pressure_psi * 6894.757293168;
    setup.set(
        &format!("tyres.{}.inflation_pressure", corner.name()),
        pressure,
    );
    let mut tyre = Tyre::<NaturalShape>::at_corner(corner);
    let mut bus = Bus::new::<Passive<f64>>(VehicleBus::<Passive<f64>>::default());
    tyre.parametrise(&mut bus, &setup);
    let section = tyre
        .natural_section()
        .ok_or("construction must be enabled")?;
    if positional.next().is_some() {
        return Err(
            "usage: tyre_contact_meridian [psi] [setup.json] [--speed-kph speed] [--corner fl|rl]".into(),
        );
    }
    let omega = speed_kph / (3.6 * section.radius);
    let rotating;
    let meridian;
    let section = if omega == 0.0 {
        meridian = tyre.contact_meridian(&setup)?;
        section
    } else {
        (rotating, meridian) = tyre.rotating_contact_meridian(&setup, omega)?;
        &rotating
    };
    println!(
        "meta,{pressure},{},{},{omega}",
        section.radius - section.inflated[0][0],
        section.shoulder_index
    );
    for (i, (r0, r)) in meridian
        .reference
        .iter()
        .zip(&meridian.inflated)
        .enumerate()
    {
        println!("node,{i},{},{},{},{}", r0[0], r0[1], r[0], r[1]);
    }
    for (i, e) in meridian.segments.iter().enumerate() {
        println!(
            "segment,{i},{},{},{},{},{},{}",
            e.hoop, e.meridian, e.coupling, e.shear, e.thickness, e.area_density
        );
    }
    for (i, row) in meridian.tangent.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            println!("tangent,{i},{j},{value}");
        }
    }
    Ok(())
}
