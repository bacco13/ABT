//! Thermos — thermal states and heat balance.
//!
//! Maps tread, belt/casing, rim and gas nodes to the tyre bus, assembles conductive and
//! external heat transfer, adds brush energy and publishes temperature rates [K/s] and
//! pressure [Pa]. Absolute temperatures are in K.

mod boundaries;
mod conduction;
mod flash;
mod heat_sources;
mod mapping;
mod network;

use boundaries::Boundaries;
use conduction::{Layer, Material, SolidMesh};
pub(crate) use flash::ContactFlash;
pub(crate) use heat_sources::ContactHeat;
use heat_sources::{BeltMotion, HeatSources};
pub use mapping::ContactThermalWeights;
use network::ThermalNetwork;

use super::{parameters::DEFAULT_TREAD_DENSITY, structure::BeltProperties, CornerSetup};
use crate::bus::TyreData;
use fabrica::{ModelDescription, ModelType};
use prodeodiff::Scalar;

pub const WIDTH: usize = 4; // [-] fixed columns from right to left
pub const RUBBER_LAYERS: usize = 4; // [-] tread layers from surface to bulk
pub const BELT_LAYERS: usize = 2; // [-] belt/carcass layers
pub const DEPTH: usize = RUBBER_LAYERS + BELT_LAYERS; // [-] solid thermal layers through thickness
pub const TREAD_NODES: usize = WIDTH * DEPTH; // [-] solid tread and belt temperature node count
pub const TEMPERATURE_NODES: usize = TREAD_NODES + 2; // [-] solid, gas and rim temperature states
pub const PRESSURE_AND_THERMAL_STATES: usize = TEMPERATURE_NODES + 1; // [-] temperature states plus gauge-pressure state
pub const CELSIUS_ZERO_K: f64 = 273.15; // [K] absolute temperature corresponding to 0 °C
const GAS: usize = TREAD_NODES; // [-] Gas temperature index after the solid mesh
const RIM: usize = GAS + 1; // [-] Rim temperature index

/// Map a thermal node selector to its bus storage/index.
const fn node(
    depth: usize,  // [-] Radial index from the road surface inwards
    column: usize, // [-] Lateral index from tyre right to tyre left
) -> usize {
    depth * WIDTH + column
}

#[derive(Debug, Default)]
pub struct Thermos {
    system: Option<ThermalSystem>,
}

#[derive(Debug)]
struct ThermalSystem {
    network: ThermalNetwork<TEMPERATURE_NODES>,
    boundaries: Boundaries,
    sources: HeatSources,
    contact_flash: Option<ContactFlash>,
    inflation_per_kelvin: f64, // [Pa/K] Gauge-pressure derivative for fixed gas mass and volume
}

impl Thermos {
    /// Return the optional contact-passage flash temperature model.
    pub(crate) fn contact_flash(&self) -> Option<ContactFlash> {
        self.system
            .as_ref()
            .and_then(|system| system.contact_flash)
    }

    /// Register the thermal temperature state and derivative bus paths.
    pub(crate) fn describe(name: &str, description: &mut ModelDescription) {
        let prefix = format!("tyres.{name}");
        for i in 1..=TREAD_NODES {
            description
                .states
                .push(format!("{prefix}.thermal.t_{i}"));
            description
                .derivatives
                .push(format!("{prefix}.thermal.t_dot_{i}"));
        }
        for field in ["gas_temperature", "rim_temperature"] {
            description
                .states
                .push(format!("{prefix}.thermal.{field}"));
            description
                .derivatives
                .push(format!("{prefix}.thermal.{field}_dot"));
        }
        description
            .states
            .push(format!("{prefix}.inflation_pressure"));
        description
            .derivatives
            .push(format!("{prefix}.inflation_pressure_dot"));
    }

    /// Read thermal properties and assemble the node capacities, link conductances and boundary
    /// settings.
    pub(crate) fn parametrise<M: ModelType>(
        &mut self,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        structure: BeltProperties,
        rubber_thickness: f64,       // [m] mechanical rubber thickness
        natural_volume: Option<f64>, // [m³] construction-derived enclosed air volume
    ) {
        let get = |key, default| setup.get(key, default);
        let initial = get("thermal.initial_temperature_c", 80.0) + CELSIUS_ZERO_K; // [K] initial temperature fallback for the solid nodes
        let gas_initial = (get(
            "thermal.initial_gas_temperature_c",
            initial - CELSIUS_ZERO_K,
        ) + CELSIUS_ZERO_K)
            .max(1.0); // [K] initial absolute gas temperature
        let rim_initial = get(
            "thermal.initial_rim_temperature_c",
            initial - CELSIUS_ZERO_K,
        ) + CELSIUS_ZERO_K; // [K] initial absolute rim temperature
        data.thermal.t = [M::c(initial); TREAD_NODES];
        data.thermal.gas_temperature = M::c(gas_initial);
        data.thermal.rim_temperature = M::c(rim_initial);
        data.thermal.t_dot = [M::c(0.0); TREAD_NODES];
        data.thermal.gas_temperature_dot = M::c(0.0);
        data.thermal.rim_temperature_dot = M::c(0.0);
        data.thermal.contact_mean_temperature_rise = M::c(0.0);
        data.thermal.contact_peak_temperature_rise = M::c(0.0);
        data.inflation_pressure_dot = M::c(0.0);

        let air_pressure = get("thermal.atmospheric_pressure", 101_325.0).max(0.0); // [Pa] absolute
        let absolute_fill_pressure = data.inflation_pressure.to_f64() + air_pressure; // [Pa] Ideal-gas law uses absolute pressure
        let inflation_per_kelvin = absolute_fill_pressure / gas_initial; // [Pa/K] fixed-mass pressure/temperature coefficient
        let volume = natural_volume
            .unwrap_or_else(|| get("thermal.gas_volume", 0.025))
            .max(1e-6); // [m³] fixed cavity volume
        let gas_constant = get("thermal.gas.specific_gas_constant", 287.05).max(1.0); // [J/(kg K)] specific gas constant of the inflation gas
        let gas_specific_heat = get("thermal.gas.specific_heat_cv", 718.0).max(1.0); // [J/(kg K)] Heat capacity at constant volume
        let gas_mass = inflation_per_kelvin * volume / gas_constant; // [kg] sealed gas mass
        let rim_density = get("thermal.rim.density", 2700.0).max(1.0); // [kg/m³] rim material density
        let rim_volume = get("thermal.rim.volume", 7.0 / 2700.0).max(1e-6); // [m³] solid rim material
        let rim_gas_area = get("thermal.rim.gas_contact_area", 0.4).max(0.0); // [m²] rim surface area exchanging heat with inflation gas
        let rim_ambient_area = get("thermal.rim.ambient_area", 0.4).max(0.0); // [m²] rim surface area exchanging heat with ambient air
        let h_gas_rim = get("thermal.h_gas_rim", 20.0).max(0.0); // [W/(m² K)] gas-to-rim heat-transfer coefficient
        let h_rim_amb = get("thermal.h_rim_amb", 30.0).max(0.0); // [W/(m² K)] rim-to-ambient heat-transfer coefficient
        let rubber_cell = Layer {
            thickness: rubber_thickness / RUBBER_LAYERS as f64, // [m] Radial thickness of one rubber layer
            material: Material {
                conductivity: get("thermal.rubber.conductivity", 0.21).max(0.0),
                density: get("thermal.rubber.density", DEFAULT_TREAD_DENSITY).max(1.0),
                specific_heat: get("thermal.rubber.specific_heat", 1700.0).max(1.0),
            },
        };
        let belt_cell = Layer {
            thickness: structure.thickness / BELT_LAYERS as f64, // [m] Radial thickness of one belt layer
            material: Material {
                conductivity: get("thermal.belt.conductivity", 0.70).max(0.0),
                density: structure.density.max(1.0),
                specific_heat: get("thermal.belt.specific_heat", 1100.0).max(1.0),
            },
        };
        let gas_capacity = (gas_mass * gas_specific_heat).max(1e-6); // [J/K] total inflation gas heat capacity
        let rim_capacity = rim_density * rim_volume * get("thermal.rim.specific_heat", 900.0).max(1.0); // [J/K] total rim heat capacity
        let layers = std::array::from_fn(|depth| {
            if depth < RUBBER_LAYERS {
                rubber_cell
            } else {
                belt_cell
            }
        });
        let mesh = SolidMesh::new(data.r.to_f64(), structure.width, layers);
        let boundaries = Boundaries {
            column_area: mesh.face_area,
            tread_air: get("thermal.k_conv", 45.0).max(0.0),
            tread_road: get("thermal.k_ground", 1200.0).max(0.0),
            liner_gas: get("thermal.h_gas_belt", 30.0).max(0.0),
            gas_rim: h_gas_rim * rim_gas_area,
            rim_ambient: h_rim_amb * rim_ambient_area,
        };
        let friction_to_tyre = get("thermal.friction_to_tyre", 0.5).clamp(0.0, 1.0);
        let contact_flash = (get("thermal.contact_flash_enabled", 0.0) >= 0.5 && friction_to_tyre > 0.0)
            .then(|| {
                let rubber = rubber_cell.material;
                let effusivity = // [J/(m² K s½)] thermal effusivity
                    (rubber.conductivity * rubber.density * rubber.specific_heat).sqrt();
                assert!(
                    effusivity.is_finite() && effusivity > 0.0,
                    "contact flash heating requires positive tread effusivity"
                );
                let depth = get("thermal.contact_flash_depth_m", 0.0);
                assert!(
                    depth.is_finite() && depth >= 0.0,
                    "contact_flash_depth_m must be finite and nonnegative"
                );
                let diffusivity = rubber.conductivity / (rubber.density * rubber.specific_heat); // [m²/s] thermal diffusivity
                ContactFlash::new(
                    effusivity,
                    friction_to_tyre,
                    get("thermal.contact_flash_grip_feedback", 0.0) >= 0.5,
                )
                .at_depth(depth, diffusivity)
            });
        self.system = Some(ThermalSystem {
            network: assemble_network(&mesh, &boundaries, gas_capacity, rim_capacity),
            boundaries,
            sources: HeatSources {
                friction_to_tyre,
                belt_loss_tangent: get("thermal.belt.loss_tangent", 0.02).max(0.0),
            },
            contact_flash,
            inflation_per_kelvin,
        });
    }

    /// Evaluate state rates using the current contact powers. The caller's
    /// ODE integrator advances temperature and pressure together.
    /// Advance the thermal and inflation-pressure derivatives, without
    /// integrating any state. C_i*Tdot_i=sum(H_ij*(T_j-T_i))+Q_i.
    /// C [J/K], H [W/K], external and generated powers Q [W].
    /// For sealed gas at fixed cavity volume, pdot=(p_abs_initial/T_initial)
    /// *Tdot_gas [Pa/s]. Gauge and absolute pressure have equal derivatives
    /// at fixed ambient pressure.
    pub(crate) fn dynamics<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        heat: ContactHeat<M::Value>,
        ambient: M::Value, // [K] ambient air temperature
        road: M::Value,    // [K] road surface temperature
        structure: BeltProperties,
    ) {
        let Some(system) = &self.system else { return };
        let mut temperatures = [M::c(0.0); TEMPERATURE_NODES]; // [K] absolute temperatures of all thermal nodes
        temperatures[..TREAD_NODES].copy_from_slice(&data.thermal.t);
        temperatures[GAS] = data.thermal.gas_temperature;
        temperatures[RIM] = data.thermal.rim_temperature;
        let motion = BeltMotion {
            longitudinal_force: data.f_x,
            lateral_force: data.f_y,
            longitudinal_deflection: data.dx,
            lateral_deflection: data.dy,
            yaw_stiffness: data.k_torsional,
            yaw_deflection: data.dtheta,
            radius: data.r,
            chord_length: data.contact_patch_length,
            angular_speed: data.omega,
        };
        let power = system.applied_power(
            &temperatures,
            &heat,
            &motion,
            ambient,
            road,
            structure.radial_rigidity,
        );
        let rates = system.network.rates(&temperatures, power);
        data.thermal
            .t_dot
            .copy_from_slice(&rates[..TREAD_NODES]);
        data.thermal.gas_temperature_dot = rates[GAS];
        data.thermal.rim_temperature_dot = rates[RIM];
        // [Pa/s] Absolute and gauge pressure have the same rate at fixed ambient pressure.
        data.inflation_pressure_dot = M::c(system.inflation_per_kelvin) * rates[GAS];
    }
}

impl ThermalSystem {
    /// Assemble net applied heat input [W] from the brush sources and external boundaries.
    fn applied_power<V: Scalar>(
        &self,
        temperatures: &[V; TEMPERATURE_NODES],
        heat: &ContactHeat<V>,
        motion: &BeltMotion<V>,
        ambient: V, // [K] ambient air temperature
        road: V,
        radial_rigidity: f64, // [N m²] belt radial bending rigidity
    ) -> [V; TEMPERATURE_NODES] {
        let mut power = [V::ZERO; TEMPERATURE_NODES];
        let belt_hyst = self
            .sources
            .belt_hysteresis_per_cell(motion, radial_rigidity);
        for column in 0..WIDTH {
            let surface = node(0, column);
            let friction = self
                .sources
                .surface_friction(heat.q_friction[column]);
            let (air, ground) = self.boundaries.tread_flows(
                temperatures[surface],
                heat.area[column],
                ambient,
                road,
            );
            power[surface] = friction + air + ground;
            let rubber_hyst = self
                .sources
                .rubber_hysteresis_per_cell(heat.q_rubber_hyst[column]);
            for depth in 0..RUBBER_LAYERS {
                let cell = node(depth, column);
                power[cell] = power[cell] + rubber_hyst;
            }
            for depth in RUBBER_LAYERS..DEPTH {
                power[node(depth, column)] = belt_hyst;
            }
        }
        power[RIM] = self
            .boundaries
            .rim_flow(temperatures[RIM], ambient);
        power
    }
}

/// Build the lumped thermal network and conductive connections from the tyre construction.
fn assemble_network(
    mesh: &SolidMesh,
    boundaries: &Boundaries,
    gas_capacity: f64,
    rim_capacity: f64,
) -> ThermalNetwork<TEMPERATURE_NODES> {
    let capacity = std::array::from_fn(|cell| match cell {
        GAS => gas_capacity,
        RIM => rim_capacity,
        _ => mesh.capacity(cell / WIDTH),
    });
    let mut network = ThermalNetwork::new(capacity);
    for depth in 0..DEPTH {
        for column in 0..WIDTH {
            let cell = node(depth, column);
            // Connect each lateral and radial face once. Missing side faces
            // are insulated. The inner face meets the cavity gas.
            if column + 1 < WIDTH {
                network.connect(
                    cell,
                    node(depth, column + 1),
                    mesh.lateral_conductance(depth),
                );
            }
            if depth + 1 < DEPTH {
                network.connect(
                    cell,
                    node(depth + 1, column),
                    mesh.radial_conductance(depth),
                );
            } else {
                network.connect(cell, GAS, boundaries.liner_gas_conductance());
            }
        }
    }
    network.connect(GAS, RIM, boundaries.gas_rim);
    network
}

pub use self::Thermos as ThermalModel;
