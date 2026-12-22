//! Mapping between moving brush ribs and thermal zones.
//!
//! Transfers rib properties and heat contributions using their lateral overlap weights [-];
//! preserves the thermal node layout on the shared bus.

use prodeodiff::Scalar;

use super::WIDTH;
use crate::pneumos::contact_patch::ContactRib;

/// One row of the thermal-to-contact temperature matrix. Its transpose
/// distributes the corresponding contact power conservatively to the mesh.
#[derive(Debug, Clone, Copy)]
pub struct ContactThermalWeights<V>(pub [V; WIDTH]); // [-] thermal column shares

impl<V: Scalar> ContactThermalWeights<V> {
    /// Compute overlap weights between a contact rib [m] and the fixed thermal zones.
    pub fn for_rib(
        belt_width: f64,     // [m] Full width of the fixed thermal mesh
        rib: &ContactRib<V>, // [m] Moving strip centre and width define the overlap
    ) -> Self {
        let column_width = belt_width / WIDTH as f64; // [m] fixed thermal column width
        let transition = V::from_f64(0.05 * column_width); // [m] half-band at column interfaces
        let right_share = |index: usize| {
            let boundary = V::from_f64(index as f64 * column_width - 0.5 * belt_width); // [m] lateral location of the thermal-column boundary
            Self::mean_step(rib.center - boundary, rib.width, transition)
        };
        let mut outer_share = V::ONE; // [-] Share to the right of the current lower boundary
        Self(std::array::from_fn(|column| {
            let inner_share = if column + 1 == WIDTH {
                V::ZERO
            } else {
                right_share(column + 1)
            };
            let share = outer_share - inner_share; // [-] Strip fraction assigned to this column
            outer_share = inner_share;
            share
        }))
    }

    /// Mean of a C¹ cubic step over a strip. Split the integration interval
    /// at the step endpoints and integrate the cubic with two Gauss nodes.
    fn mean_step(
        offset: V, // [m] Strip centre relative to the column interface
        width: V,  // [m] Strip width across the tread
        band: V,   // [m] Half-width of the transition band
    ) -> V {
        let half = V::from_f64(0.5);
        let step = |x: V| {
            let t = ((x / band + V::ONE) * half).clamp(V::ZERO, V::ONE);
            t * t * (V::from_f64(3.0) - V::from_f64(2.0) * t)
        };
        if width <= V::ZERO {
            return step(offset);
        }
        if offset + width * half <= -band {
            return V::ZERO;
        }
        if offset - width * half >= band {
            return V::ONE;
        }
        let lo = (half + (-band - offset) / width).clamp(V::ZERO, V::ONE); // [-] Start of the cubic within the strip
        let hi = (half + (band - offset) / width).clamp(V::ZERO, V::ONE); // [-] End of the cubic within the strip
        let midpoint = (hi + lo) * half;
        let gauss = (hi - lo) * V::from_f64(0.2886751345948129);
        let at = |u: V| step(offset + (u - half) * width);
        V::ONE - hi + (hi - lo) * half * (at(midpoint - gauss) + at(midpoint + gauss))
    }

    /// Thermal-to-contact map for a single strip.
    pub fn temperature(self, columns: &[V; WIDTH]) -> V {
        // [K] Column temperatures on a single depth layer
        self.0
            .into_iter()
            .zip(columns)
            .fold(V::ZERO, |sum, (w, t)| sum + w * *t)
    }

    /// Contact-to-thermal map for a single strip, accumulating watts or area.
    pub fn accumulate(
        self,
        value: V,                 // [W or m²] Total strip power or area
        columns: &mut [V; WIDTH], // [W or m²] Accumulated column totals of the same quantity
    ) {
        for (column, share) in columns.iter_mut().zip(self.0) {
            *column = *column + share * value;
        }
    }
}
