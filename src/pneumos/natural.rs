//! Natural construction — reference inflated belt and casing geometry.
//!
//! Solves a prestressed, bead-constrained meridian at inflation pressure [Pa] and optionally
//! spin [rad/s]. Derives crown geometry [m], material ABD-related stiffnesses, cavity volume
//! [m³], mass [kg], inertia [kg m²] and casing support for downstream models.

mod contact;
mod laminate;
pub(super) mod solver;

pub use self::contact::{ContactMeridian, ContactMeridianSegment};
use self::laminate::Laminate;
pub use self::laminate::PlyPair;
use self::solver::{equilibrate, hessian, positive_solve};
use super::{parameters::DEFAULT_TREAD_DENSITY, CornerSetup};
use fabrica::{ModelType, Tangent};
use prodeodiff::Scalar;
use std::f64::consts::TAU;

type Point<V> = [V; 2]; // [radius, axial position], metres
type Ad = Tangent<f64, 64>;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NaturalConstruction {
    pub mould_radius: f64,       // Unloaded meridian centreline radius before inflation [m]
    pub mould_belt_width: f64,   // Full projected belt width before inflation [m]
    pub mould_crown_radius: f64, // [m] stress-free crown curvature radius
    /// Optional tighter shoulder arc: [start from the centreline, arc radius] in metres.
    pub mould_shoulder: Option<[f64; 2]>,
    pub bead_radius: f64,     // [m] rim bead radius
    pub bead_width: f64,      // [m] distance between both bead seats
    pub sidewall_length: f64, // Stress-free bead-to-belt length [m]
    pub tread_thickness: f64, // [m] tread rubber thickness
    pub tread_density: f64,   // [kg/m³] tread rubber density
    pub belt: PlyPair,
    pub casing: PlyPair,
    pub segments: usize, // Per half belt and per sidewall
}

#[derive(Debug, Clone)]
pub struct NaturalSection {
    pub pressure: f64,          // [Pa] reference gauge pressure
    pub radius: f64,            // [m] inflated tread radius
    pub belt_width: f64,        // [m] inflated width
    pub gas_volume: f64,        // [m³] enclosed cavity volume
    pub tyre_mass: f64,         // [kg] total tyre mass
    pub tyre_spin_inertia: f64, // [kg m²] rotational inertia about the wheel axle
    pub crown: [f64; 3],        // [m] even hexic drop coefficients
    pub max_fit_error: f64,     // [m] crown fit error
    pub residual: f64,          // [N] equilibrium gradient at free nodal coordinates
    pub radial_foundation: f64, // [N/m³] radial casing support per tread width
    /// Material part of the relaxed radial tangent, per unit tread area.
    pub radial_casing_material: f64, // [N/m³] material component of radial casing support per area
    pub lateral_foundation: f64, // [N/m²] per circumference length, whole section
    pub longitudinal_stiffness: f64, // [N/m] condensed longitudinal carcass stiffness
    pub belt_ea: f64,           // [N] belt circumferential extensional rigidity
    pub belt_ei: f64,           // [N m²] belt flexural rigidity
    pub hoop_tension: f64,      // [N] circumferential tensile resultant
    pub mould: Vec<[f64; 2]>,
    pub inflated: Vec<[f64; 2]>,
    pub shoulder_index: usize, // [-] node index at crown/sidewall boundary
}

/// Read the ply geometry, constituent moduli and orientation from setup.
pub(super) fn read_ply(setup: &CornerSetup<'_>, group: &str) -> PlyPair {
    let get = |name: &str, default: f64| setup.get(&format!("construction.{name}"), default);
    let read = |key: &str| get(&format!("{group}.{key}"), f64::NAN);
    let fraction = read("fibre_volume_fraction"); // [-] cord volume fraction
    let along_cord = if fraction.is_nan() {
        // [Pa] effective modulus along the ply cords
        read("e1")
    } else {
        mix_constituents(fraction, read("fibre_e"), read("matrix_e"))
    };
    let density = if fraction.is_nan() {
        // [kg/m³] effective mass density
        read("density")
    } else {
        mix_constituents(
            fraction,
            read("fibre_density"),
            read("matrix_density"),
        )
    };
    PlyPair {
        angle_deg: read("angle_deg"),
        thickness: read("ply_thickness"),
        e1: along_cord,
        e2: read("e2"),
        g12: read("g12"),
        nu12: read("nu12"),
        density,
    }
}

impl NaturalConstruction {
    /// Read the natural construction geometry, material and mesh parameters.
    pub(crate) fn from_setup(setup: &CornerSetup<'_>, tread_thickness: f64) -> Self {
        let get = |name: &str, default: f64| setup.get(&format!("construction.{name}"), default);
        let shoulder_start = get("mould_shoulder_start", f64::NAN); // [m] lateral position where the unloaded shoulder arc begins
        let shoulder_radius = get("mould_shoulder_radius", f64::NAN); // [m] radius of the unloaded shoulder
        Self {
            mould_shoulder: if shoulder_start.is_nan() && shoulder_radius.is_nan() {
                None
            } else {
                Some([shoulder_start, shoulder_radius])
            },
            mould_radius: get("mould_radius", f64::NAN),
            mould_belt_width: get("mould_belt_width", f64::NAN),
            mould_crown_radius: get("mould_crown_radius", f64::NAN),
            bead_radius: get("bead_radius", f64::NAN),
            bead_width: get("bead_width", f64::NAN),
            sidewall_length: get("sidewall_length", f64::NAN),
            tread_thickness,
            tread_density: setup.get("thermal.rubber.density", DEFAULT_TREAD_DENSITY),
            belt: read_ply(setup, "belt"),
            casing: read_ply(setup, "casing"),
            segments: get("segments", 10.0).clamp(6.0, 16.0) as usize,
        }
    }

    /// Solve the inflated meridian at the specified pressure [Pa] with zero spin.
    pub fn solve(&self, pressure: f64) -> Result<NaturalSection, &'static str> {
        self.solve_at_spin(pressure, 0.0)
    }

    /// Find the inflated, rotating equilibrium and derive the section properties at pressure [Pa]
    /// and speed [rad/s].
    pub(super) fn solve_at_spin(
        &self,
        pressure: f64, // [Pa] inflation pressure
        omega: f64,    // [rad/s] angular speed
    ) -> Result<NaturalSection, &'static str> {
        if !omega.is_finite() || !omega.powi(2).is_finite() {
            return Err("natural section needs finite angular speed");
        }
        if !pressure.is_finite() || pressure <= 0.0 || !(6..=16).contains(&self.segments) {
            return Err("natural section needs positive reference pressure and 6–16 segments");
        }
        let mut model = Section::new(self)?;
        model.spin_squared = omega * omega;
        let mut dofs: Vec<_> = model.reference[..model.reference.len() - 1]
            .iter()
            .enumerate()
            .flat_map(|(i, p)| {
                [p[0], p[1]]
                    .into_iter()
                    .take(if i == 0 { 1 } else { 2 })
            })
            .collect();
        let mut residual = 0.0; // [N] equilibrium gradient at free nodal coordinates
                                // Follow the stable inflated branch from the mould section.
        let spin_squared = model.spin_squared; // [rad²/s²] squared spin used in rotating equilibrium
        for step in 1..=8 {
            let fraction = step as f64 / 8.0; // [-] fraction of final pressure in the continuation solve
            let p = pressure * fraction;
            model.spin_squared = spin_squared * fraction;
            residual = equilibrate(
                &mut dofs,
                |x| model.energy(&model.nodes(x), p, true),
                |x| model.gradient(x, p, true, |active| model.nodes(active)),
                |x| model.admissible(&model.nodes(x)),
            )?;
        }
        let inflated = model.nodes(&dofs);
        let n = self.segments;
        let radius = inflated[0][0] + self.tread_thickness; // [m] physical radius
        let belt_width = 2.0 * inflated[n][1]; // [m] full belt width
        let (crown, max_fit_error) = fit_hexic(&inflated[..=n])?;
        let lateral = model.attachment_tangent(&inflated, pressure, false)?;
        let radial = model.attachment_tangent(&inflated, pressure, true)?;
        let attachment_area = TAU * radius * belt_width; // [m²] reference cylindrical belt attachment area
        let lateral_foundation = lateral.total / (TAU * radius); // [N/m²] lateral casing support per circumference length
        let radial_foundation = radial.total / attachment_area; // [N/m³] radial casing support per unit area
        let radial_casing_material = radial.sidewall_material / attachment_area; // [N/m³] material component of radial casing support per area
        let mut inverse_shear = 0.0;
        let mut tension = 0.0; // [N] inflation-induced hoop tension integrated across the belt
        let mut tyre_mass = 0.0; // [kg] total tyre mass
        let mut tyre_spin_inertia = 0.0; // [kg m²] tyre inertia about wheel axis
        for (i, pair) in inflated.windows(2).enumerate() {
            let (length, mid) = segment(pair[0], pair[1]);
            let material = model.material(i);
            let q = model.reference_lengths[i];
            let ply = if i < n { self.belt } else { self.casing };
            let area = 2.0 * TAU * model.reference_radii[i] * q; // [m²] integrated shell area
            let mass = area * 2.0 * ply.thickness * ply.density; // [kg] integrated section mass
            tyre_mass += mass;
            tyre_spin_inertia += mass * mid * mid;
            if i < n {
                let tread_mass = area * self.tread_thickness * self.tread_density; // [kg] mass of tread rubber
                tyre_mass += tread_mass;
                tyre_spin_inertia += tread_mass * (mid + 0.5 * self.tread_thickness).powi(2);
            }
            if i >= n {
                // Circumferential motion of an axisymmetric annulus has
                // shear gamma = r*d(v/r)/ds; condensation gives the integral below.
                inverse_shear += length / (material.shear * mid.powi(3));
            } else {
                let hoop = mid / model.reference_radii[i] - 1.0;
                let meridian = length / q - 1.0;
                tension += 2.0 * q * (material.hoop * hoop + material.coupling * meridian);
            }
        }
        if tension <= 0.0 || lateral_foundation <= 0.0 {
            return Err("inflated section has non-positive structural tension or support");
        }
        let longitudinal_stiffness = 2.0 * TAU / (inflated[n][0].powi(2) * inverse_shear); // [N/m] longitudinal force/deflection stiffness
        let hoop_relaxed = model.belt.hoop - model.belt.coupling.powi(2) / model.belt.meridian;
        Ok(NaturalSection {
            pressure,
            radius,
            belt_width,
            gas_volume: model.volume(&inflated),
            tyre_mass,
            tyre_spin_inertia,
            crown,
            max_fit_error,
            residual,
            radial_foundation,
            radial_casing_material,
            lateral_foundation,
            longitudinal_stiffness,
            belt_ea: hoop_relaxed * belt_width,
            belt_ei: hoop_relaxed * belt_width.powi(3) / 12.0,
            hoop_tension: tension,
            mould: model.reference,
            inflated,
            shoulder_index: n,
        })
    }
}

struct AttachmentTangent {
    total: f64,
    sidewall_material: f64,
}

struct Section {
    reference: Vec<Point<f64>>,
    reference_lengths: Vec<f64>,
    reference_radii: Vec<f64>,
    reference_angles: Vec<f64>,
    belt: Laminate,
    casing: Laminate,
    shoulder: usize,
    spin_squared: f64, // [rad²/s²] squared spin used in rotating equilibrium
    ply_area_density: [f64; 2],
    tread_area_density: f64,
    tread_offset: f64,
}

impl Section {
    /// Build the reference meridian discretisation and rest geometry from construction.
    fn new(construction: &NaturalConstruction) -> Result<Self, &'static str> {
        let c = construction;
        let half = c.mould_belt_width / 2.0;
        if ![
            c.mould_radius,
            half,
            c.mould_crown_radius,
            c.bead_radius,
            c.bead_width,
            c.sidewall_length,
            c.tread_thickness,
            c.tread_density,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
            || c.mould_crown_radius <= half
            || c.mould_radius <= c.bead_radius
        {
            return Err("invalid mould or bead dimensions");
        }
        let crown_at = |y: f64| {
            c.mould_radius - y * y / (c.mould_crown_radius + (c.mould_crown_radius.powi(2) - y * y).sqrt())
        };
        let shoulder = if let Some([start, r]) = c.mould_shoulder {
            if !(0.0 < start && start < half && r > 0.0 && r.is_finite() && r <= c.mould_crown_radius) {
                return Err("invalid mould shoulder arc");
            }
            // Tangent-continuous circular arcs share the normal at the join.
            let sine = start / c.mould_crown_radius;
            let centre_y = start - r * sine;
            let centre_r = crown_at(start) - r * (1.0 - sine * sine).sqrt();
            if half - centre_y >= r {
                return Err("mould shoulder arc turns before the tread edge");
            }
            Some((start, r, centre_y, centre_r))
        } else {
            None
        };
        let n = c.segments;
        let mut reference: Vec<_> = (0..=n)
            .map(|i| {
                let y = half * (i as f64 / n as f64);
                let r = match shoulder {
                    Some((start, r, centre_y, centre_r)) if y > start => {
                        centre_r + (r * r - (y - centre_y).powi(2)).sqrt()
                    }
                    _ => crown_at(y),
                };
                [r, y]
            })
            .collect();
        let tip = reference[n];
        let bead = [c.bead_radius, c.bead_width / 2.0]; // [m] bead geometry
        let (dx, dy) = (bead[0] - tip[0], bead[1] - tip[1]);
        let chord = dx.hypot(dy); // [m] straight distance between segment endpoints
        if tip[0] <= bead[0] || chord >= c.sidewall_length || chord < 0.5 * c.sidewall_length {
            return Err("sidewall free length incompatible with mould and bead");
        }
        let (mut lo, mut hi) = (0.0, std::f64::consts::PI);
        for _ in 0..50 {
            let a: f64 = (lo + hi) / 2.0;
            if a.sin() / a > chord / c.sidewall_length {
                lo = a;
            } else {
                hi = a;
            }
        }
        let angle = (lo + hi) / 2.0;
        let arc_radius = c.sidewall_length / (2.0 * angle); // [m] radius of the reference arc
        for i in 1..=n {
            let theta = angle * (2.0 * i as f64 / n as f64 - 1.0);
            let along = arc_radius * theta.sin() / chord;
            let bulge = arc_radius * (theta.cos() - angle.cos()) / chord;
            reference.push([
                (tip[0] + bead[0]) / 2.0 + along * dx + bulge * dy,
                (tip[1] + bead[1]) / 2.0 + along * dy - bulge * dx,
            ]);
        }
        reference[2 * n] = bead;
        let pairs = reference.windows(2);
        let (reference_lengths, reference_radii) = pairs
            .clone()
            .map(|xy| segment(xy[0], xy[1]))
            .unzip();
        let reference_angles = pairs
            .map(|xy| inclination(xy[0], xy[1]))
            .collect();
        let section = Self {
            // discretised meridian
            reference,
            reference_lengths,
            reference_radii,
            reference_angles,
            belt: c.belt.laminate()?,
            casing: c.casing.laminate()?,
            shoulder: n,
            spin_squared: 0.0,
            ply_area_density: [
                2.0 * c.belt.thickness * c.belt.density,
                2.0 * c.casing.thickness * c.casing.density,
            ],
            tread_area_density: c.tread_thickness * c.tread_density,
            tread_offset: 0.5 * c.tread_thickness,
        };
        if !section.admissible(&section.reference) {
            return Err("inadmissible mould section");
        }
        Ok(section)
    }

    /// Return the material law for the specified meridian region.
    fn material(&self, index: usize) -> Laminate {
        if index < self.shoulder {
            self.belt
        } else {
            self.casing
        }
    }

    /// Map the free degrees of freedom to the full meridian node positions [m].
    fn nodes<V: Scalar>(&self, dofs: &[V]) -> Vec<Point<V>> {
        let mut nodes = vec![[dofs[0], V::ZERO]];
        nodes.extend(dofs[1..].chunks_exact(2).map(|u| [u[0], u[1]]));
        nodes.push(self.reference[self.reference.len() - 1].map(V::from_f64));
        nodes
    }

    /// Integrate the axisymmetric enclosed cavity volume [m³].
    fn volume<V: Scalar>(&self, points: &[Point<V>]) -> V {
        let rb = points[points.len() - 1][0]; // [m] bead radius
        let integral = points.windows(2).fold(V::ZERO, |sum, p| {
            let (r1, r2) = (p[0][0], p[1][0]);
            sum + (p[1][1] - p[0][1]) * ((r1 * r1 + r1 * r2 + r2 * r2) / V::from_f64(3.) - rb * rb)
        });
        V::from_f64(TAU) * integral
    }

    /// Compute the local bending/hinge stiffness of the discretised meridional shell.
    fn hinge_stiffness(&self, i: usize) -> f64 {
        let mat = self.material(i);
        let length = self.reference_lengths[i]; // [m] meridian segment length
        if i == 0 {
            2.0 * mat.bending / length
        } else {
            let prior = self.material(i - 1);
            2.0 / (self.reference_lengths[i - 1] / prior.bending + length / mat.bending)
        }
    }

    /// Potential of the symmetric inflated meridian [J].
    /// Strains are e_h=r/r0-1 and e_m=l/l0-1 [-]. For each reference
    /// segment, the membrane energy is 2*pi*r0*l0 times
    /// (A11*e_h² + A22*e_m² + 2*A12*e_h*e_m); half-section symmetry
    /// cancels the conventional 1/2. Hinge bending penalises changes
    /// of segment inclination. Subtract p*V and the centrifugal potential.
    /// Coordinates [m], pressure [Pa], laminate A [N/m].
    /// This minimisation is performed during initialisation only.
    fn energy<V: Scalar>(&self, points: &[Point<V>], pressure: f64, belt_stretch: bool) -> V {
        let c = V::from_f64;
        let mut energy = V::ZERO; // [J] potential energy of the meridian
        let mut last_delta = V::ZERO;
        for (i, pair) in points.windows(2).enumerate() {
            let mat = self.material(i);
            let q = self.reference_lengths[i];
            let r0 = self.reference_radii[i];
            let (length, radius) = segment(pair[0], pair[1]); // length [m] meridian segment length; radius [m] physical radius
            let hoop = radius / c(r0) - V::ONE;
            let meridian = length / c(q) - V::ONE;
            if belt_stretch || i >= self.shoulder {
                // Reference surface volume and laminate stiffness per unit width.
                energy = energy
                    + c(TAU * r0 * q)
                        * (c(mat.hoop) * hoop * hoop
                            + c(mat.meridian) * meridian * meridian
                            + c(2.0 * mat.coupling) * hoop * meridian);
            }
            let delta = inclination(pair[0], pair[1]) - c(self.reference_angles[i]);
            let k = self.hinge_stiffness(i);
            let jump = delta - last_delta;
            energy = energy + c(TAU * self.reference[i][0] * k) * jump * jump;
            last_delta = delta;
        }
        energy - c(pressure) * self.volume(points) - self.rotation_energy(points)
    }

    /// Centrifugal potential 0.5*I*omega² [J] evaluated on the current
    /// geometry using reference mass; two-point quadrature per segment.
    fn rotation_energy<V: Scalar>(&self, points: &[Point<V>]) -> V {
        if self.spin_squared == 0.0 {
            return V::ZERO;
        }
        let c = V::from_f64;
        let points_gauss = [0.5 - 0.5 / 3.0_f64.sqrt(), 0.5 + 0.5 / 3.0_f64.sqrt()];
        let mut inertia = V::ZERO; // [kg m²] spin inertia contribution
        for (i, pair) in points.windows(2).enumerate() {
            let sidewall = i >= self.shoulder;
            let ply = self.ply_area_density[usize::from(sidewall)];
            let tread = if sidewall { 0.0 } else { self.tread_area_density };
            for xi in points_gauss {
                let r = c(1.0 - xi) * pair[0][0] + c(xi) * pair[1][0];
                let r_ref = (1.0 - xi) * self.reference[i][0] + xi * self.reference[i + 1][0];
                let tread_radius = r + c(self.tread_offset); // [m] radius including the tread offset
                inertia = inertia
                    + c(r_ref * self.reference_lengths[i] * 0.5)
                        * (c(ply) * r * r + c(tread) * tread_radius * tread_radius);
            }
        }
        // Half meridian, reflected around the centreline. The factor of two
        // from reflection cancels the 1/2 in the steady rotational potential.
        c(TAU * self.spin_squared) * inertia
    }

    /// Evaluate the total potential energy gradient with respect to the free nodal coordinates.
    fn gradient(
        &self,
        x: &[f64],
        p: f64,
        belt_stretch: bool,
        make: impl Fn(&[<Ad as ModelType>::Value]) -> Vec<Point<<Ad as ModelType>::Value>>,
    ) -> Vec<f64> {
        let mut active: Vec<_> = x.iter().map(|x| Ad::c(*x)).collect();
        for (i, v) in active.iter_mut().enumerate() {
            Ad::seed(v, i);
        }
        let e = self.energy(&make(&active), p, belt_stretch);
        (0..x.len())
            .map(|i| Ad::derivative(e, i))
            .collect()
    }

    /// Check the candidate section geometry before accepting an equilibrium step.
    fn admissible(&self, p: &[Point<f64>]) -> bool {
        if p.iter()
            .any(|q| !q[0].is_finite() || !q[1].is_finite() || q[0] <= 0.0 || q[1] < 0.0)
            || p[..=self.shoulder]
                .windows(2)
                .any(|q| q[1][1] <= q[0][1])
            || self.volume(p) <= 0.0
        {
            return false;
        }
        if p.windows(2)
            .zip(&self.reference_lengths)
            .any(|(q, l)| segment(q[0], q[1]).0 < 0.25 * l)
        {
            return false;
        }
        let orientation = |a: Point<f64>, b: Point<f64>, c: Point<f64>| {
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        };
        for i in 0..p.len() - 1 {
            for j in i + 2..p.len() - 1 {
                if orientation(p[i], p[i + 1], p[j]) * orientation(p[i], p[i + 1], p[j + 1]) < 0.0
                    && orientation(p[j], p[j + 1], p[i]) * orientation(p[j], p[j + 1], p[i + 1]) < 0.0
                {
                    return false;
                }
            }
        }
        true
    }

    /// Condense the casing response to the crown attachment degrees of freedom.
    fn attachment_tangent(
        &self,
        inflated: &[Point<f64>],
        pressure: f64, // [Pa] inflation pressure
        radial: bool,
    ) -> Result<AttachmentTangent, &'static str> {
        // For radial motion, omit direct hoop extension of the displaced
        // crown. This isolates casing support from the ring's own stiffness.
        // In both cases condense the interior sidewall motion.
        let mut at = vec![0.0];
        at.extend(
            inflated[self.shoulder + 1..inflated.len() - 1]
                .iter()
                .flat_map(|r| *r),
        );
        let gradient = |x: &[f64]| {
            self.gradient(x, pressure, !radial, |u| {
                let mut points: Vec<_> = inflated[..=self.shoulder]
                    .iter()
                    .map(|p| {
                        if radial {
                            [Ad::c(p[0]) + u[0], Ad::c(p[1])]
                        } else {
                            [Ad::c(p[0]), Ad::c(p[1]) + u[0]]
                        }
                    })
                    .collect();
                points.extend(u[1..].chunks_exact(2).map(|x| [x[0], x[1]]));
                points.push(inflated[inflated.len() - 1].map(Ad::c));
                points
            })
        };
        let h = hessian(&at, gradient);
        let matrix: Vec<_> = h[1..]
            .iter()
            .map(|row| row[1..].to_vec())
            .collect();
        let cross = &h[0][1..];
        let response = positive_solve(&matrix, cross, 0.0).ok_or("casing condensation lost stability")?;
        let total = h[0][0]
            - cross
                .iter()
                .zip(&response)
                .map(|(a, b)| a * b)
                .sum::<f64>();
        let sidewall_material = if radial {
            self.radial_sidewall_material(inflated, &response)
        } else {
            0.0
        };
        Ok(AttachmentTangent {
            total,
            sidewall_material,
        })
    }

    /// Return the effective material properties for the sidewall strip.
    fn radial_sidewall_material(&self, inflated: &[Point<f64>], response: &[f64]) -> f64 {
        let mut displacement = vec![[1.0, 0.0]; self.shoulder + 1];
        displacement.extend(response.chunks_exact(2).map(|u| [-u[0], -u[1]]));
        displacement.push([0.0, 0.0]);

        // Evaluate the material strain increments along the relaxed radial
        // displacement. Pressure and prestress determine this direction
        // through the preceding condensation, but only the wall's
        // incremental strain energy goes into the membrane correction.
        let mut stiffness = 0.0;
        let mut angle_rate = 0.0;
        for i in self.shoulder..inflated.len() - 1 {
            let a = inflated[i];
            let b = inflated[i + 1];
            let dr = b[0] - a[0]; // [m] radial coordinate increment
            let dy = b[1] - a[1]; // [m] axial coordinate increment
            let ds = dr.hypot(dy); // [m] meridian segment length
            let u = displacement[i];
            let v = displacement[i + 1];
            let du = v[0] - u[0];
            let dv = v[1] - u[1];
            let length_ref = self.reference_lengths[i]; // [m] stress-free segment length
            let radius_ref = self.reference_radii[i]; // [m] reference meridian radius
            let hoop = 0.5 * (u[0] + v[0]) / radius_ref;
            let meridian = (dr * du + dy * dv) / (ds * length_ref);
            let mat = self.casing;
            stiffness += radius_ref
                * length_ref
                * (mat.hoop * hoop * hoop
                    + 2.0 * mat.coupling * hoop * meridian
                    + mat.meridian * meridian * meridian);

            let next_rate = (dy * du - dr * dv) / (ds * ds);
            stiffness += self.reference[i][0] * self.hinge_stiffness(i) * (next_rate - angle_rate).powi(2);
            angle_rate = next_rate;
        }
        // Two symmetric sidewalls integrated around the circumference.
        2.0 * TAU * stiffness
    }
}

// Longitudinal iso-strain rule for a straight cord constituent and its matrix.
// Transverse and shear properties require independent effective lamina data.
/// Homogenise cord and rubber matrix using the specified cord volume fraction and constituent
/// moduli.
fn mix_constituents(fraction: f64, fibre: f64, matrix: f64) -> f64 {
    if (0.0..=1.0).contains(&fraction)
        && fibre.is_finite()
        && fibre > 0.0
        && matrix.is_finite()
        && matrix > 0.0
    {
        fraction * fibre + (1.0 - fraction) * matrix
    } else {
        f64::NAN
    }
}

/// Return the geometric/material data of a meridian segment.
fn segment<V: Scalar>(a: Point<V>, b: Point<V>) -> (V, V) {
    let (dr, dy) = (b[0] - a[0], b[1] - a[1]); // dr [m] radial coordinate increment; dy [m] axial coordinate increment
    (
        (dr * dr + dy * dy).sqrt(),
        (a[0] + b[0]) * V::from_f64(0.5),
    )
}
/// Return the meridional segment inclination [rad].
fn inclination<V: Scalar>(a: Point<V>, b: Point<V>) -> V {
    (b[0] - a[0]).atan2(b[1] - a[1])
}

/// Fit the even sixth-order unloaded crown drop with the sampled section geometry.
fn fit_hexic(belt: &[Point<f64>]) -> Result<([f64; 3], f64), &'static str> {
    let centre = belt[0][0];
    let half = belt[belt.len() - 1][1];
    let mut rows = Vec::new();
    for p in &belt[1..] {
        let u2 = (p[1] / half).powi(2);
        rows.push(([u2, u2 * u2, u2 * u2 * u2], centre - p[0]));
    }
    let mut best = ([0.; 3], f64::INFINITY);
    // Accept a signed least-squares fit when its slope is positive over
    // the full interval used by the contact geometry, including the
    // shoulder rounding. Otherwise solve the nonnegative problem.
    let floor = 1e-6;
    let gram = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| rows.iter().map(|(r, _)| r[i] * r[j]).sum())
                .collect()
        })
        .collect::<Vec<Vec<f64>>>();
    let target: Vec<f64> = (0..3)
        .map(|i| rows.iter().map(|(r, y)| r[i] * y).sum())
        .collect();
    if let Some(fit) = positive_solve(&gram, &target, 0.0) {
        let [c2, c4, c6] = [fit[0], fit[1], fit[2]];
        let upper = 1.02_f64.powi(2);
        let derivative = |u2: f64| c2 + u2 * (2.0 * c4 + u2 * 3.0 * c6);
        let min_interior = if c6 > 0.0 {
            derivative((-c4 / (3.0 * c6)).clamp(0.0, upper))
        } else {
            c2.min(derivative(upper))
        };
        if min_interior > floor {
            let error = rows
                .iter()
                .map(|(r, y)| (r[0] * c2 + r[1] * c4 + r[2] * c6 - y).abs())
                .fold(0.0_f64, f64::max);
            if error <= 0.002 {
                return Ok(([c2, c4, c6], error));
            }
        }
    }
    for mask in 0..8 {
        let ids: Vec<_> = (0..3).filter(|i| mask & (1 << i) != 0).collect();
        let matrix: Vec<Vec<_>> = ids
            .iter()
            .map(|&i| {
                ids.iter()
                    .map(|&j| rows.iter().map(|(r, _)| r[i] * r[j]).sum())
                    .collect()
            })
            .collect();
        let rhs: Vec<_> = ids
            .iter()
            .map(|&i| {
                rows.iter()
                    .map(|(r, y)| r[i] * (y - floor * r[0]))
                    .sum()
            })
            .collect();
        if let Some(sol) = positive_solve(&matrix, &rhs, 0.0) {
            if sol.iter().any(|x| *x < 0.0) {
                continue;
            }
            let mut coeff = [floor, 0., 0.];
            for (i, x) in ids.iter().zip(sol) {
                coeff[*i] += x;
            }
            let err = rows
                .iter()
                .map(|(r, y)| {
                    (r.iter()
                        .zip(coeff)
                        .map(|(x, c)| x * c)
                        .sum::<f64>()
                        - y)
                        .powi(2)
                })
                .sum();
            if err < best.1 {
                best = (coeff, err);
            }
        }
    }
    let err = rows
        .iter()
        .map(|(r, y)| {
            (r.iter()
                .zip(best.0)
                .map(|(x, c)| x * c)
                .sum::<f64>()
                - y)
                .abs()
        })
        .fold(0.0_f64, f64::max);
    if err > 0.002 {
        return Err("inflated crown cannot be approximated by a monotone hexic to 2 mm");
    }
    Ok((best.0, err))
}

#[cfg(test)]
mod tests {
    use super::mix_constituents;

    /// Regression check: cord and matrix rule uses volume fraction.
    #[test]
    fn cord_and_matrix_rule_uses_volume_fraction() {
        assert!((mix_constituents(0.30, 112.4e9, 15.0e6) - 33.7305e9).abs() < 1.0);
        assert_eq!(mix_constituents(0.30, 1440.0, 1150.0), 1237.0);
        assert!(mix_constituents(1.1, 112.4e9, 15.0e6).is_nan());
    }
}
