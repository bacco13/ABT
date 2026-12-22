//! Crown geometry and contact-depth/width mappings.
//!
//! Represents the prescribed or construction-derived crown using a compact polynomial/profile
//! interpolation. Lateral coordinates, crown drop and indentation are in m; normalised profile
//! coordinates are dimensionless.

use fabrica::{math::Pchip, ModelType};
use prodeodiff::Scalar;

/// Crown drop relative to the tread centre, with u = 2*y/belt_width.
#[derive(Debug, Clone, Copy)]
pub(super) struct Crown {
    pub(super) coefficients: [f64; 3], // [m] coefficients of u², u⁴, u⁶
}

impl Crown {
    /// Even hexic crown h(u)=c2*u²+c4*u⁴+c6*u⁶ [m].
    /// u=y/b [-] with b the belt half-width [m]. No runtime fitting.
    pub(super) fn drop<V: Scalar>(
        coefficients: [V; 3], // [m] Height-drop coefficients of u², u⁴ and u⁶
        u: V,                 // [-] Lateral coordinate divided by belt half-width
    ) -> V {
        let [quadratic, quartic, hexic] = coefficients;
        let u2 = u * u; // [-] squared normalised lateral coordinate
        u2 * (quadratic + u2 * (quartic + u2 * hexic))
    }

    /// Return the radial crown drop [m] at the shoulder.
    pub(super) fn shoulder_drop(self) -> f64 {
        self.coefficients.iter().sum()
    }
}

/// Area-to-shape conversion prepared once from the normalised crown.
/// Keeping the table independent of R and W lets both dimensions stay active.
#[derive(Debug, Clone)]
pub(super) struct AreaMap {
    area_knots: Vec<f64>, // [-] compact area coordinate
    shape_knots: Vec<ShapeKnot>,
}

#[derive(Debug, Clone, Copy)]
struct ShapeKnot {
    width: f64,       // [-] lateral fraction of full belt width
    depth_scale: f64, // [-] sqrt(depth/H) / sqrt(S*(1+S))
    width_slope: f64, // [-] derivative w.r.t. compact area coordinate
    depth_slope: f64, // [-] derivative w.r.t. compact area coordinate
}

impl AreaMap {
    /// Initialise the crown/footprint shape and the associated interpolation data.
    pub(super) fn new(crown: Crown) -> Self {
        let height = crown.shoulder_drop(); // [m] crown drop at the shoulder
        let normalised = crown
            .coefficients
            .map(|coefficient| coefficient / height); // [-] Crown relative to shoulder drop
        let mut area_knots = vec![0.0];
        let mut widths = vec![0.0];
        // For tiny depth the shape is an ellipse. S = pi*z²/(4*sqrt(c2/H)),
        // where z = sqrt(depth/H). This supplies the zero-area limit.
        let mut depth_scales = vec![(4.0 * normalised[0].sqrt() / std::f64::consts::PI).sqrt()];
        // Both arguments are dimensionless: z = sqrt(depth/H), width = contact width / belt width.
        let mut sample = |z: f64, width: f64| {
            let area = width
                * edge_integral(0.0, 1.0, |fraction| {
                    (z * z - Crown::drop(normalised, width * fraction))
                        .max(0.0)
                        .sqrt()
                }); // [-] A / (2*W*sqrt(2*R*H))
            area_knots.push((area / (1.0 + area)).sqrt());
            widths.push(width);
            depth_scales.push(z / (area.sqrt() * (1.0 + area).sqrt()));
        };

        // Use the free-edge coordinate as the sampling parameter up to the
        // full-width transition. Round the hard shoulder cap over ±2% of
        // the tread half-width. Its slope tapers from one to zero.
        let shoulder_start = 0.98; // [-] normalized shoulder start
        let shoulder_end = 1.02; // [-] normalized shoulder end
        for index in 1..=128 {
            let edge = shoulder_end * index as f64 / 128.0;
            let fraction = ((edge - shoulder_start) / (shoulder_end - shoulder_start)).max(0.0);
            let width = edge - (shoulder_end - shoulder_start) * fraction.powi(3) * (1.0 - 0.5 * fraction);
            sample(Crown::drop(normalised, edge).sqrt(), width);
        }

        // At full width, sample inverse sqrt(depth/H). The compact coordinate
        // includes the infinite-area limit and needs no runtime extrapolation.
        let shoulder_depth = Crown::drop(normalised, shoulder_end).sqrt(); // [-] sqrt(depth/H) at full contact width
        for index in 1..64 {
            sample(shoulder_depth / (1.0 - index as f64 / 64.0), 1.0);
        }
        area_knots.push(1.0);
        widths.push(1.0);
        depth_scales.push(1.0);

        let width_curve = Pchip::new(area_knots.clone(), widths.clone());
        let depth_curve = Pchip::new(area_knots.clone(), depth_scales.clone());
        let shape_knots = (0..area_knots.len())
            .map(|i| ShapeKnot {
                width: widths[i],
                depth_scale: depth_scales[i],
                width_slope: width_curve.knot_slopes()[i],
                depth_slope: depth_curve.knot_slopes()[i],
            })
            .collect();
        Self {
            area_knots,
            shape_knots,
        }
    }

    /// Evaluate the initialised area map with a cubic Hermite interpolant.
    /// Input q=sqrt(S/(1+S)) [-], S=A/(2*W*sqrt(2*R*H)).
    /// Return width/full-belt-width and the normalized depth scale, both [-].
    /// Primal interval selection preserves the live scalar within the interval.
    pub(super) fn at<M: ModelType>(
        &self,
        coordinate: M::Value, // [-] Compact area coordinate sqrt(S/(1+S))
    ) -> (M::Value, M::Value) {
        // Only the interval selection uses the primal value. The cubic
        // retains the active coordinate for all supported ModelType scalars.
        let value = coordinate.to_f64();
        let index = self
            .area_knots
            .partition_point(|knot| *knot <= value)
            .saturating_sub(1)
            .min(self.area_knots.len() - 2);
        let start = self.area_knots[index];
        let span = self.area_knots[index + 1] - start; // [-] Compact-area interval width
        let t = (coordinate - M::c(start)) / M::c(span); // [-] Local cubic interpolation coordinate
        let t2 = t * t;
        let t3 = t2 * t;
        let left = self.shape_knots[index];
        let right = self.shape_knots[index + 1];
        let interpolate = |first, last, first_slope, last_slope| {
            M::c(first)
                + M::c(last - first) * (M::c(3.0) * t2 - M::c(2.0) * t3)
                + M::c(span * first_slope) * (t - M::c(2.0) * t2 + t3)
                + M::c(span * last_slope) * (t3 - t2)
        };
        (
            interpolate(
                left.width,
                right.width,
                left.width_slope,
                right.width_slope,
            ),
            interpolate(
                left.depth_scale,
                right.depth_scale,
                left.depth_slope,
                right.depth_slope,
            ),
        )
    }
}

/// Gauss–Legendre quadrature on [0,1] with y = upper - (upper-lower)*v².
/// The substitution removes the square-root endpoint at a free shoulder.
/// The transformed measure is dy = -2*(upper-lower)*v dv. Reversing
/// the bounds gives the positive quadrature weights below. The result
/// is dimensionless in the area table and in m² for physical strip chords.
pub(super) fn edge_integral<V: Scalar>(lower: V, upper: V, mut integrand: impl FnMut(V) -> V) -> V {
    const NODES: [(f64, f64); 8] = [
        (0.0198550717512319, 0.0506142681451881),
        (0.101666761293187, 0.111190517226687),
        (0.237233795041836, 0.156853322938944),
        (0.408282678752175, 0.181341891689181),
        (0.591717321247825, 0.181341891689181),
        (0.762766204958164, 0.156853322938944),
        (0.898333238706813, 0.111190517226687),
        (0.980144928248768, 0.0506142681451881),
    ];
    let span = upper - lower; // [m or -] Physical width or normalised integration span
    let integral = NODES
        .into_iter()
        .fold(V::ZERO, |sum, (v, weight)| {
            sum + V::from_f64(2.0 * v * weight) * integrand(upper - span * V::from_f64(v * v))
        });
    span * integral
}
