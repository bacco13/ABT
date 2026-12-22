//! External heat transfer at tyre thermal boundaries.
//!
//! Computes the signed heat flow [W] between tyre nodes and air, road or rim from temperature
//! differences [K] and boundary conductances [W/K].

use prodeodiff::Scalar;

#[derive(Debug)]
pub(super) struct Boundaries {
    pub column_area: f64, // [m²] full tread area per fixed column
    pub tread_air: f64,   // [W/(m² K)] exposed tread convection
    pub tread_road: f64,  // [W/(m² K)] conductance per road contact area
    pub liner_gas: f64,   // [W/(m² K)] inner liner to cavity gas
    pub gas_rim: f64,     // [W/K] gas to rim
    pub rim_ambient: f64, // [W/K] rim to ambient
}

impl Boundaries {
    /// Fixed pairwise exchange between two modelled bodies. The network
    /// applies these conductances with opposite signs at the cell and gas.
    pub(super) fn liner_gas_conductance(&self) -> f64 {
        self.column_area * self.liner_gas
    }

    /// Exchange with prescribed reservoirs over complementary surface
    /// areas. Positive powers enter the tyre [W].
    pub(super) fn tread_flows<V: Scalar>(
        &self,
        surface: V,      // [K] surface temperature
        contact_area: V, // [m²] total footprint area
        ambient: V,      // [K] ambient air temperature
        road: V,         // [K] road surface temperature
    ) -> (V, V) {
        let full_area = V::from_f64(self.column_area);
        let contact = contact_area.clamp(V::ZERO, full_area);
        let air_power = V::from_f64(self.tread_air) * (full_area - contact) * (ambient - surface);
        let road_power = V::from_f64(self.tread_road) * contact * (road - surface);
        (air_power, road_power)
    }

    /// Compute signed convective/conductive heat flow [W] at the rim boundary.
    pub(super) fn rim_flow<V: Scalar>(&self, rim: V, ambient: V) -> V {
        V::from_f64(self.rim_ambient) * (ambient - rim)
    }
}
