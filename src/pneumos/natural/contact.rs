//! Linearisation of the complete inflated meridian.
//!
//! Mirrors the half-section, fixes the bead degrees of freedom and exports the meridional
//! tangent and material data used by the Fourier shell. Nodal displacements [m] and forces [N]
//! define the tangent [N/m].

use super::{hessian, inclination, NaturalConstruction, NaturalSection, Point, Section};
use fabrica::{ModelType, Tangent};
use std::f64::consts::TAU;

/// Geometry, constitutive terms and pressure-loaded tangent of one meridian.
#[derive(Debug)]
pub struct ContactMeridian {
    pub reference: Vec<[f64; 2]>,
    pub inflated: Vec<[f64; 2]>,
    /// Along the meridian, from the negative bead to the positive bead.
    pub segments: Vec<ContactMeridianSegment>,
    /// Hessian of structural, pressure and steady rotational potential per
    /// radian. Coordinates are [radial, axial] at the non-bead nodes.
    pub tangent: Vec<Vec<f64>>,
}

#[derive(Debug)]
pub struct ContactMeridianSegment {
    pub hoop: f64,      // [N/m] laminate hoop extensional rigidity per unit width
    pub meridian: f64,  // [N/m] laminate meridional extensional rigidity per width
    pub coupling: f64,  // [N/m] laminate hoop/meridian extensional coupling
    pub shear: f64,     // [N/m] laminate shear rigidity per unit width
    pub thickness: f64, // [m] total laminate thickness
    /// Laminate and tread mass per unit reference area.
    pub area_density: f64, // [kg/m²] mass per unit shell area
}

impl NaturalConstruction {
    /// Build the full meridian and linear tangent [N/m] at the reference nonrotating inflated
    /// equilibrium.
    pub(crate) fn contact_meridian(&self, section: &NaturalSection) -> Result<ContactMeridian, &'static str> {
        self.contact_meridian_at_spin(section, 0.0)
    }

    /// Linearise the full bead-constrained meridian at the supplied angular speed [rad/s].
    pub(in crate::pneumos) fn contact_meridian_at_spin(
        &self,
        section: &NaturalSection,
        omega: f64, // [rad/s] angular speed
    ) -> Result<ContactMeridian, &'static str> {
        let mut model = Section::new(self)?;
        model.spin_squared = omega * omega;
        let reflect = |p: &[[f64; 2]]| -> Vec<_> {
            p.iter()
                .skip(1)
                .rev()
                .map(|&[r, y]| [r, -y])
                .chain(p.iter().copied())
                .collect()
        };
        let reference = reflect(&section.mould); // [m] stress-free meridian nodal coordinates
        let inflated = reflect(&section.inflated); // [m] current inflated meridian nodal coordinates
        let mid = inflated.len() / 2;
        let coordinates: Vec<_> = inflated[1..inflated.len() - 1]
            .iter()
            .flatten()
            .copied()
            .collect();
        // At most 126 free coordinates with 16 segments per half-region.
        type Ad = Tangent<f64, 128>;
        type Active = <Ad as ModelType>::Value;
        let gradient = |q: &[f64]| {
            let mut coordinates: Vec<_> = q.iter().copied().map(Ad::c).collect();
            for (i, v) in coordinates.iter_mut().enumerate() {
                Ad::seed(v, i);
            }
            let points: Vec<Point<Active>> = std::iter::once(inflated[0].map(Ad::c))
                .chain(
                    coordinates
                        .chunks_exact(2)
                        .map(|xy| [xy[0], xy[1]]),
                )
                .chain(std::iter::once(inflated[2 * mid].map(Ad::c)))
                .collect();
            let left: Vec<_> = points[..=mid]
                .iter()
                .rev()
                .map(|&[r, y]| [r, -y])
                .collect();
            let right = &points[mid..];
            let centre_jump = inclination(right[0], right[1]) - inclination(left[0], left[1]);
            // Replace the implicit mirror constraint at the centre with the
            // single bending hinge between the two actual centre segments.
            let k = std::f64::consts::PI * model.reference[0][0] * model.belt.bending
                / model.reference_lengths[0];
            let energy = Ad::c(0.5)
                * (model.energy(&left, section.pressure, true) + model.energy(right, section.pressure, true))
                - Ad::c(k) * centre_jump * centre_jump;
            (0..q.len())
                .map(|i| Ad::derivative(energy, i))
                .collect()
        };
        let mut tangent = hessian(&coordinates, gradient); // [N/m] bead-constrained meridian tangent
        for entry in tangent.iter_mut().flatten() {
            *entry /= TAU;
        }
        let segments = (0..2 * mid)
            .map(|i| {
                let half_index = if i < mid { mid - 1 - i } else { i - mid };
                let material = model.material(half_index);
                let ply = if half_index < model.shoulder {
                    self.belt
                } else {
                    self.casing
                };
                ContactMeridianSegment {
                    hoop: material.hoop,
                    meridian: material.meridian,
                    coupling: material.coupling,
                    shear: material.shear,
                    thickness: 2.0 * ply.thickness,
                    area_density: 2.0 * ply.thickness * ply.density
                        + if half_index < model.shoulder {
                            self.tread_thickness * self.tread_density
                        } else {
                            0.0
                        },
                }
            })
            .collect();
        Ok(ContactMeridian {
            reference,
            inflated,
            segments,
            tangent,
        })
    }
}
