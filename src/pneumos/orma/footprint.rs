//! Solved footprint and the brush-facing contact passage.
//!
//! Discretises the contact area into ribs with centres/widths/lengths [m] and normal loads
//! [N]; exposes conservative pressure access and geometry remapping.

use super::{geometry_root_area, profile::edge_integral, remap, SectionPatch};
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;

/// Solved geometry shared by contact laws and the passive cache.
#[derive(Debug, Clone, Copy)]
pub(super) struct ContactGeometry<V> {
    pub depth: V,        // [m] normal approach
    pub length: V,       // [m] full longitudinal chord
    pub width: V,        // [m] full lateral extent
    pub area: V,         // [m²] normal contact area
    pub aspect_ratio: V, // [-] contact width divided by centreline length
}

impl<V: Scalar> ContactGeometry<V> {
    /// Aspect ratio b/a = width/sqrt(length² + eps²) [-].
    /// The microscopic length guard is applied only to this diagnostic.
    pub(super) fn new(depth: V, length: V, width: V, area: V) -> Self {
        Self {
            depth,
            length,
            width,
            area,
            aspect_ratio: width / (length * length + V::from_f64(1.0e-24)).sqrt(),
        }
    }

    /// Capture only the solved geometry required by the passive footprint cache.
    pub(super) fn from_bus<M: ModelType<Value = V>>(data: &TyreData<M>) -> Self {
        Self {
            depth: data.contact_patch_ring_depth,
            length: data.contact_patch_length,
            width: data.contact_patch_width,
            area: data.contact_patch_area,
            aspect_ratio: data.aspect_ratio,
        }
    }

    /// Publish the solved geometry consistently for every Orma strategy.
    pub(super) fn publish<M: ModelType<Value = V>>(self, data: &mut TyreData<M>) {
        data.contact_patch_ring_depth = self.depth;
        data.contact_patch_length = self.length;
        data.contact_patch_width = self.width;
        data.contact_patch_area = self.area;
        data.aspect_ratio = self.aspect_ratio;
    }

    /// Map a cached passive geometry to the caller's scalar type.
    pub(super) fn map<W>(self, f: impl Fn(V) -> W) -> ContactGeometry<W> {
        ContactGeometry {
            depth: f(self.depth),
            length: f(self.length),
            width: f(self.width),
            area: f(self.area),
            aspect_ratio: f(self.aspect_ratio),
        }
    }
}

/// A membrane footprint before the equal-width lateral discretisation.
#[derive(Debug, Clone, Copy)]
pub struct ContactFootprint<V> {
    pub area: V,                   // [m²] membrane area Fz/p
    pub length: V,                 // [m] full longitudinal length at the centreline
    pub width: V,                  // [m] full lateral extent of the contact
    pub(super) belt_half_width: V, // [m] half of the full tread width
    pub(super) radius: V,          // [m] unloaded rolling radius
    pub(super) crown: [V; 3],      // [m] crown drop coefficients
}

/// Geometry and load of one contact rib.
#[derive(Debug, Clone, Copy)]
pub struct ContactRib<V> {
    pub center: V,       // [m] lateral coordinate in the +y-left tyre frame
    pub width: V,        // [m] lateral width of the rib
    pub length: V,       // [m] area-averaged full rolling-direction length
    pub normal_force: V, // [N] total normal load carried by this rib
}

/// The contact inputs shared by the rolling brush and the stationary limit.
pub struct ContactPassage<V> {
    pub ribs: Vec<ContactRib<V>>,
    /// Optional longitudinal quadratic pressure curvature [Pa/m²].
    pub pressure_curvature: Option<V>, // [Pa/m²] longitudinal quadratic pressure coefficient
    pub(crate) shell_flattening: Option<Vec<super::projection::flattening::FlatteningProfile<V>>>,
    pub(crate) profiles: Option<Vec<remap::PressureProfile<V>>>,
    // The unrolled section belongs to this RHS evaluation. The rolled
    // solve changes its clearance slope and reuses the other inputs.
    pub(super) section: Option<SectionPatch<V>>,
    pub(super) nominal_roll: Option<V>,
}

impl<V: Scalar> ContactPassage<V> {
    /// Construct the contact passage from solved ribs and an optional pressure-curvature coefficient.
    pub(crate) fn from_ribs(ribs: Vec<ContactRib<V>>, pressure_curvature: Option<V>) -> Self {
        Self {
            ribs,
            pressure_curvature,
            shell_flattening: None,
            profiles: None,
            section: None,
            nominal_roll: None,
        }
    }

    /// Evaluate the normal-load-only shell transport correction [m] at
    /// longitudinal road coordinate x [m] on a material rib [-].
    /// Diagnostic access to the exact Fourier profile; no brush or roll.
    pub fn normal_load_flattening_at(&self, rib: usize, x: V) -> Option<[V; 2]> {
        self.shell_flattening
            .as_ref()?
            .get(rib)
            .map(|profile| profile.normal_load_position(x))
    }

    /// Row-averaged road pressure at longitudinal position x [m].
    /// The legacy passage supplies its pressure through the contact model.
    pub fn resolved_pressure(&self, rib: usize, x: V) -> Option<V> {
        self.profiles
            .as_ref()?
            .get(rib)
            .map(|profile| profile.pressure(x))
    }

    /// Exact panel-average road-normal pressure [Pa] over a step [m]
    /// centered at x [m], if a resolved remapped profile exists.
    pub(crate) fn resolved_node_pressure(&self, rib: usize, x: V, step: V) -> Option<V> {
        self.profiles
            .as_ref()?
            .get(rib)
            .map(|profile| profile.mean_pressure(x, step))
    }
}

impl<V: Scalar> ContactRib<V> {
    /// Map the footprint scalar representation while preserving its rib discretisation.
    pub(super) fn map<W>(self, f: impl Fn(V) -> W) -> ContactRib<W> {
        ContactRib {
            center: f(self.center),
            width: f(self.width),
            length: f(self.length),
            normal_force: f(self.normal_force),
        }
    }

    /// Geometric area represented by this rib [m²].
    pub fn area(&self) -> V {
        self.width * self.length // [m²] area represented by the rib
    }

    /// Mean normal pressure [Pa] carrying the prescribed load over this area.
    pub fn mean_contact_pressure(&self) -> V {
        let area = self.area(); // [m²] geometric integration area
        if area > V::ZERO && self.normal_force > V::ZERO {
            self.normal_force / area // [Pa] mean stress carrying this rib's load
        } else {
            V::ZERO
        }
    }
}

impl<V: Scalar> ContactFootprint<V> {
    /// Full rolling-direction chord at lateral coordinate y [m].
    ///
    /// The parabolic longitudinal section gives L(y)=sqrt(8*R*(d-h(y))),
    /// where h(y) is the even hexic crown drop [m] and d is centre
    /// indentation [m]. Equivalently L(y)=L(0)*sqrt(1-h(y)/d).
    /// Outside the footprint (or at lift-off), L=0.
    /// The algebra below uses h(y)/L(0)^2 for a finite lift-off limit.
    pub fn length_at(&self, lateral: V) -> V {
        // [m] Lateral position relative to tread centre
        if self.length <= V::ZERO || lateral.abs() > self.width * V::from_f64(0.5) {
            return V::ZERO;
        }
        let u = lateral / self.belt_half_width; // [-] normalised lateral coordinate
        let u2 = u * u;
        let [c2, c4, c6] = self.crown; // [m] crown coefficients
        let lateral_per_length = u / self.length; // [1/m] keeps the ratio finite near lift-off
        let relative_drop = V::from_f64(8.0) // [m] difference in radial crown drop
            * self.radius
            * lateral_per_length
            * lateral_per_length
            * (c2 + u2 * (c4 + u2 * c6)); // [-] crown drop divided by centre depth
        let remaining_depth = V::ONE - relative_drop; // [-] fraction of centre depth
        if remaining_depth > V::ZERO {
            self.length * remaining_depth.sqrt()
        } else {
            V::ZERO
        }
    }

    /// Area-equivalent equal-width rib discretisation.
    ///
    /// A_i = integral_{y_lo}^{y_hi} L(y)dy [m²], L_i=A_i/b_i [m].
    /// Normal load F_i = Fz*A_i/sum(A_j) [N]; length is rescaled to the
    /// rounded footprint area, conserving both area and normal resultant.
    /// Eight-point endpoint-regularized quadrature (see profile::edge_integral).
    pub fn ribs(
        &self,
        count: usize,    // [-] Number of equal-width strips
        normal_force: V, // [N] Total load allocated by strip area
    ) -> Vec<ContactRib<V>> {
        if self.width <= V::ZERO || self.length <= V::ZERO {
            return Vec::new();
        }
        let count = count.max(1);
        let width = self.width / V::from_f64(count as f64); // [m] width of one strip
        let mut ribs: Vec<_> = (0..count)
            .map(|index| {
                // Integrate in |y|, splitting the middle strip when count is
                // odd. Mirrored strips use the same integration coordinates.
                let offset = index as f64 - 0.5 * (count - 1) as f64; // [-] strip centre index
                let distance = offset.abs(); // [-] distance from the centre strip
                let lower = V::from_f64((distance - 0.5).max(0.0)) * width; // [m] inner boundary
                let upper = V::from_f64(distance + 0.5) * width; // [m] outer boundary
                let mut area = edge_integral(lower, upper, |y| self.length_at(y)); // [m²] strip area
                if count % 2 == 1 && index == count / 2 {
                    area = area * V::from_f64(2.0);
                }
                ContactRib {
                    center: V::from_f64(offset) * width, // [m] Signed strip centre from tread centreline
                    width,
                    length: area / width, // [m] Area-equivalent constant chord for the strip
                    normal_force: V::ZERO,
                }
            })
            .collect();
        let length_sum = ribs
            .iter()
            .fold(V::ZERO, |sum, rib| sum + rib.length); // [m] sum of the rib chord lengths
        if length_sum <= V::ZERO {
            return Vec::new();
        }
        // Normalise out the area-table and quadrature errors.
        let root_area = geometry_root_area(self.area); // [m] sqrt of rounded geometry area
        let geometry_area = root_area * root_area; // [m²] Rounded area used for stress quadrature
        for rib in &mut ribs {
            let share = rib.length / length_sum; // [-] normal load and area share
            rib.length = (geometry_area / width) * share;
            rib.normal_force = normal_force * share;
        }
        ribs
    }
}
