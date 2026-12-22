//! Thermal conduction between tyre nodes.
//!
//! Defines the conductive links from geometry [m], conductivity [W/(m K)] and the associated
//! conductance [W/K] used in the energy balance.

use super::{DEPTH, WIDTH};

#[derive(Debug, Clone, Copy)]
pub(super) struct Material {
    pub conductivity: f64,  // [W/(m K)] material thermal conductivity
    pub density: f64,       // [kg/m³] material mass density
    pub specific_heat: f64, // [J/(kg K)] mass-specific heat capacity
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Layer {
    pub thickness: f64, // [m] physical layer thickness
    pub material: Material,
}

pub(super) struct SolidMesh {
    layers: [Layer; DEPTH],
    circumference: f64, // [m] full rolling circumference
    column_width: f64,  // [m] width of one thermal column
    /// Full area of a layer face per column, equal to the full tread area
    /// available for boundary exchange in the surface layer [m²].
    pub face_area: f64, // [m²] conducting interface area
}

impl SolidMesh {
    /// Construct the conductive links between the configured thermal nodes.
    pub(super) fn new(radius: f64, belt_width: f64, layers: [Layer; DEPTH]) -> Self {
        let column_width = belt_width / WIDTH as f64; // [m] lateral width of one thermal column
        let circumference = std::f64::consts::TAU * radius; // [m] full unloaded circumference
        Self {
            layers,
            circumference,
            column_width,
            face_area: column_width * circumference,
        }
    }

    /// Lumped heat capacity C=rho*c_p*A*t [J/K] of one finite volume.
    pub(super) fn capacity(&self, depth: usize) -> f64 {
        let layer = self.layers[depth];
        layer.material.density * layer.material.specific_heat * self.face_area * layer.thickness
    }

    /// Fourier conductance H=k*A_face/d [W/K] to an adjacent width cell.
    pub(super) fn lateral_conductance(&self, depth: usize) -> f64 {
        let layer = self.layers[depth];
        let face = self.circumference * layer.thickness; // [m²] lateral conducting face area
        layer.material.conductivity * face / self.column_width
    }

    /// Two half-cell resistances in series across the radial face [W/K].
    /// H=A/(t_outer/(2*k_outer)+t_inner/(2*k_inner)).
    /// An insulating layer blocks conduction across that face.
    pub(super) fn radial_conductance(&self, depth: usize) -> f64 {
        let outer = self.layers[depth];
        let inner = self.layers[depth + 1];
        if outer.material.conductivity <= 0.0 || inner.material.conductivity <= 0.0 {
            return 0.0;
        }
        let resistance = outer.thickness / (2.0 * outer.material.conductivity) // [m² K/W] series resistance of both half-cells per unit area
            + inner.thickness / (2.0 * inner.material.conductivity);
        self.face_area / resistance
    }
}
