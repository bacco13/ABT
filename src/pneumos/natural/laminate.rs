//! Balanced orthotropic laminate constitutive properties.
//!
//! Transforms the cord and matrix constants [Pa] into effective hoop, meridional, coupling and
//! shear stiffnesses with layer thickness [m]. The resultants are per unit width [N/m].

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlyPair {
    pub angle_deg: f64, // [deg] relative to the hoop; converted at assembly
    pub thickness: f64, // Thickness of one ply [m]
    pub e1: f64,        // Effective cord-direction modulus [Pa]
    pub e2: f64,        // Transverse modulus [Pa]
    pub g12: f64,       // In-plane shear modulus [Pa]
    pub nu12: f64,      // [-] major Poisson ratio
    pub density: f64,   // [kg/m³] homogenised ply density
}

#[derive(Clone, Copy)]
pub(super) struct Laminate {
    pub hoop: f64,     // [N/m] A11
    pub meridian: f64, // [N/m] A22
    pub coupling: f64, // [N/m] A12
    pub shear: f64,    // [N/m] A66
    pub bending: f64,  // [N m] D22
}

impl PlyPair {
    /// Hoop extensional rigidity per unit lateral width with transverse stress relaxed [N/m].
    pub(crate) fn relaxed_hoop_rigidity(self) -> Result<f64, &'static str> {
        let laminate = self.laminate()?;
        Ok(laminate.hoop - laminate.coupling.powi(2) / laminate.meridian)
    }

    /// CLT D11 for the two equal-thickness plies, about their mid-plane [N m].
    pub(crate) fn hoop_bending_rigidity(self) -> Result<f64, &'static str> {
        let a11 = self.laminate()?.hoop;
        Ok(a11 * (2.0 * self.thickness).powi(2) / 12.0)
    }

    /// Classical laminate theory for two balanced +/- angle plies.
    /// Plane-stress denominator d=1-nu12²*E2/E1, Q11=E1/d,
    /// Q22=E2/d, Q12=nu12*Q22 [Pa]. Rotate Q to the hoop/meridian
    /// axes with s=sin²(theta), c=cos²(theta); balanced plies cancel
    /// the extensional shear coupling. A=2*t*Qbar [N/m],
    /// and D22=Qbar22*(2*t)^3/12 [N m]. Positive elastic properties
    /// and reciprocal Poisson stability are checked before assembly.
    pub(super) fn laminate(self) -> Result<Laminate, &'static str> {
        if ![
            self.angle_deg,
            self.thickness,
            self.e1,
            self.e2,
            self.g12,
            self.nu12,
            self.density,
        ]
        .iter()
        .all(|x| x.is_finite())
            || self.thickness <= 0.0
            || self.density <= 0.0
            || self.e1 <= 0.0
            || self.e2 <= 0.0
            || self.g12 <= 0.0
            || self.nu12.powi(2) * self.e2 >= self.e1
        {
            return Err("invalid balanced ply properties");
        }
        let den = 1.0 - self.nu12.powi(2) * self.e2 / self.e1;
        let q11 = self.e1 / den; // [Pa] orthotropic reduced longitudinal modulus
        let q22 = self.e2 / den; // [Pa] orthotropic reduced transverse modulus
        let q12 = self.nu12 * q22; // [Pa] orthotropic reduced coupling modulus
        let s = self.angle_deg.to_radians().sin().powi(2);
        let c = 1.0 - s;
        let thickness = 2.0 * self.thickness; // [m] total laminate thickness
        let common = 2.0 * (q12 + 2.0 * self.g12) * s * c;
        let hoop = q11 * c * c + q22 * s * s + common; // [N/m] laminate extensional stiffness in hoop direction
        let meridian = q11 * s * s + q22 * c * c + common; // [N/m] laminate extensional stiffness in meridional direction
        let coupling = (q11 + q22 - 4.0 * self.g12) * s * c + q12 * (c * c + s * s); // [N/m] laminate extensional coupling stiffness
        let shear = (q11 + q22 - 2.0 * q12 - 2.0 * self.g12) * s * c + self.g12 * (c * c + s * s); // [N/m] laminate in-plane shear stiffness
        Ok(Laminate {
            hoop: hoop * thickness,
            meridian: meridian * thickness,
            coupling: coupling * thickness,
            shear: shear * thickness,
            bending: meridian * thickness.powi(3) / 12.0,
        })
    }
}
