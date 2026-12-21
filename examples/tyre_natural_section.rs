//! Export the cached initialised shape, including its runtime hexic crown.
use fabrica::{Bus, ConfigurationParser, Passive};
use pneumos::bus::{Corner, VehicleBus};
use pneumos::tyre::{NaturalShape, Tyre};

type Fast = Passive<f64>;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let source = match std::env::args_os().nth(1) {
        Some(path) => std::fs::read_to_string(path)?,
        None => include_str!("natural_tyre_setup.json").to_string(),
    };
    println!("psi,shape,part,y_m,r_m");
    for psi in [20, 25, 30] {
        let mut setup = ConfigurationParser::from_json(&source)?;
        setup.set(
            "tyres.fl.inflation_pressure",
            f64::from(psi) * 6894.757293168,
        );
        let mut tyre = Tyre::<NaturalShape>::at_corner(Corner::FrontLeft);
        let mut bus = Bus::new::<Fast>(VehicleBus::<Fast>::default());
        tyre.parametrise(&mut bus, &setup);
        let s = tyre
            .natural_section()
            .ok_or("enable construction on the front-left tyre")?;
        eprintln!("psi={psi}, R={:.6}, W={:.6}, V={:.6}, c={:?}, fit_error_mm={:.4}, residual_N={:.5}, kw={:.1}, Kx={:.1}, EA={:.1}, EI={:.1}, T={:.1}",
            s.radius,s.belt_width,s.gas_volume,s.crown,1000.*s.max_fit_error,s.residual,s.lateral_foundation,s.longitudinal_stiffness,s.belt_ea,s.belt_ei,s.hoop_tension);
        for (label, points) in [("mould", &s.mould), ("inflated", &s.inflated)] {
            for (i, [r, y]) in points.iter().copied().enumerate() {
                let part = if i <= s.shoulder_index {
                    "belt"
                } else {
                    "sidewall"
                };
                println!("{psi},{label},{part},{y},{r}");
            }
        }
        eprintln!(
            "tyre_mass_kg={:.3}, tyre_spin_inertia_kg_m2={:.4}",
            s.tyre_mass, s.tyre_spin_inertia
        );
        eprintln!(
            "radial_foundation_N_m3={:.1}, casing_material_N_m3={:.1}",
            s.radial_foundation, s.radial_casing_material
        );
        let base = s.inflated[0][0];
        for i in 0..=100 {
            let y = s.belt_width * 0.5 * (i as f64 / 100.);
            let r = base - tyre.contact_patch.crown_drop::<Fast>(y);
            println!("{psi},hexic,belt,{y},{r}");
        }
    }
    Ok(())
}
