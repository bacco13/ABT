//! Reduced fixed-length casing section for the normal patch.
//!
//! Derives casing support and crown deformation from the inflated meridian and ply properties;
//! geometry is in m, inflation in Pa and distributed stiffness in the units stated at the
//! constitutive equations.
//!
//! The circular meridian and pinned endpoints approximate the actual shaped
//! casing. Koutný's pressure-work rule is applied to this section.

#[derive(Debug, Clone, Copy)]
pub(super) struct Casing {
    pub bead_radius: f64, // [m] rim bead radius
    pub bead_width: f64, // [m] distance between left and right beads
    pub free_length: f64,
    pub ply_angle: f64,
    pub ply_thickness: f64, // [m] thickness of each ply
    pub fibre_modulus: f64, // [Pa] longitudinal cord modulus
    pub transverse_modulus: f64, // [Pa] transverse modulus
    pub shear_modulus: f64, // [Pa] rubber shear storage modulus
    pub poisson: f64, // [-] Poisson ratio
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Support {
    pub air: f64,   // [(N/m³)/Pa] normal support per unit gauge pressure
    pub wall: f64,  // [N/m³] normal support from casing bending
    pub shear: f64, // [N/m³] normal support from casing shear
}

impl Casing {
    /// Condensed normal support per unit tread area. The pressure term is
    /// -d²V/dR²/(2*pi*R*width) [1/m] (central secant); stiffness
    /// k_air=p*air [Pa/m]. The fixed-guided two-ply strip has
    /// D_ss=Q_ss*t³/12 [N m], k_wall=24*D_ss/(width*L³) [Pa/m],
    /// k_shear=2*Q_shear*t/(width*L) [Pa/m].
    pub(super) fn support(self, radius: f64, width: f64, crown: [f64; 3]) -> Option<Support> {
        if !(0.0 < self.bead_radius
            && self.bead_radius < radius
            && self.bead_width > 0.0
            && self.free_length > 0.0
            && self.poisson.powi(2) * self.transverse_modulus < self.fibre_modulus)
        {
            return None;
        }
        let e = 1e-4;
        let integral = |r| self.volume(r, width, crown);
        let air = -(integral(radius + e)? + integral(radius - e)? - 2.0 * integral(radius)?)
            / (e * e * std::f64::consts::TAU * radius * width);
        let [qss, qs] = self.transformed_stiffness();
        let thickness = 2.0 * self.ply_thickness;
        // The balanced two-ply strip has equal transformed D_ss on both
        // plies. Use a fixed-guided local tangent for the flexural term.
        let dss = qss * thickness.powi(3) / 12.0;
        let wall = 24.0 * dss / (width * self.free_length.powi(3));
        let shear = 2.0 * qs * thickness / (width * self.free_length);
        let support = Support { air, wall, shear };
        (air.is_finite()
            && wall.is_finite()
            && shear.is_finite()
            && air >= 0.0
            && wall > 0.0
            && shear > 0.0)
            .then_some(support)
    }

    /// Plane-stress lamina transformation [Pa]. nu21=nu12*E2/E1,
    /// Q11=E1/(1-nu12*nu21), Q22=E2/(1-nu12*nu21), Q12=nu12*Q22.
    /// Return the normal and shear tangents in the meridian direction.
    fn transformed_stiffness(self) -> [f64; 2] {
        let nu21 = self.poisson * self.transverse_modulus / self.fibre_modulus;
        let den = 1.0 - self.poisson * nu21;
        let q11 = self.fibre_modulus / den;
        let q22 = self.transverse_modulus / den;
        let q12 = self.poisson * q22;
        let g = self.shear_modulus;
        let s = self.ply_angle.sin().powi(2);
        let c = 1.0 - s;
        [
            q11 * s * s + q22 * c * c + 2.0 * (q12 + 2.0 * g) * s * c,
            (q11 + q22 - 2.0 * q12 - 2.0 * g) * s * c + g * (s * s + c * c),
        ]
    }

    /// Cavity volume [m³] by revolution: V=pi*integral((r²-r_bead²)dy).
    /// The circular inextensible sidewall satisfies sin(a)/a=chord/L
    /// and arc radius L/(2*a) [m].
    fn volume(self, radius: f64, width: f64, crown: [f64; 3]) -> Option<f64> {
        let outer = radius - crown.iter().sum::<f64>();
        let dr = self.bead_radius - outer;
        let dy = (self.bead_width - width) / 2.0;
        let chord = dr.hypot(dy);
        if chord >= self.free_length || chord <= 0.0 {
            return None;
        }
        let (tr, ty) = (dr / chord, dy / chord);
        let (nr, ny) = (ty, -tr);
        let mr = (self.bead_radius + outer) / 2.0;
        let (mut lo, mut hi) = (0.0, std::f64::consts::PI);
        for _ in 0..48 {
            let a: f64 = (lo + hi) / 2.0;
            if a.sin() / a > chord / self.free_length {
                lo = a;
            } else {
                hi = a;
            }
        }
        let a = (lo + hi) / 2.0;
        let rho = self.free_length / (2.0 * a);
        let side = simpson(|u| {
            let (sin, cos) = (a * u).sin_cos();
            let r = mr + rho * (tr * sin + nr * (cos - a.cos()));
            // Integrate in the signed axial coordinate, including sidewall overhang.
            (r * r - self.bead_radius.powi(2)) * rho * a * (ty * cos - ny * sin)
        });
        let belt = width / 2.0
            * simpson(|u| {
                let u2 = u * u;
                let r = radius - u2 * (crown[0] + u2 * (crown[1] + u2 * crown[2]));
                r * r - self.bead_radius.powi(2)
            });
        Some(std::f64::consts::PI * (belt + 2.0 * side))
    }
}

/// Integrate the supplied function with composite Simpson quadrature.
fn simpson(mut f: impl FnMut(f64) -> f64) -> f64 {
    const N: usize = 48; // [-] composite quadrature intervals
    let h = 2.0 / N as f64;
    let sum = (1..N)
        .map(|i| f(-1.0 + h * i as f64) * if i % 2 == 0 { 2.0 } else { 4.0 })
        .sum::<f64>();
    h / 3.0 * (f(-1.0) + sum + f(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Regression check: fixed length meridian has positive pressure support and ply shear.
    #[test]
    fn fixed_length_meridian_has_positive_pressure_support_and_ply_shear() {
        let casing = Casing {
            bead_radius: 0.2286,
            bead_width: 0.30,
            free_length: 0.14,
            ply_angle: 50_f64.to_radians(),
            ply_thickness: 0.00045,
            fibre_modulus: 1.2e9,
            transverse_modulus: 35e6,
            shear_modulus: 12e6,
            poisson: 0.30,
        };
        let support = casing.support(0.355, 0.38, [0.003, 0.004, 0.014]).unwrap();
        assert!((support.air - 4.3196).abs() < 0.003);
        assert!(support.wall > 0.0 && support.shear > support.wall);
        let reversed = Casing {
            ply_angle: -casing.ply_angle,
            ..casing
        }
        .support(0.355, 0.38, [0.003, 0.004, 0.014])
        .unwrap();
        assert_eq!(support.shear, reversed.shear);
    }
}
