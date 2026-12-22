//! Prestressed Fourier shell tangent and work-conjugate compliance.
//!
//! Assembles the radial, lateral and circumferential displacement channels of each harmonic
//! from the inflated meridian, laminate energy, geometric prestress and spin. Factors the
//! bead-constrained tangent [N/m] and projects unit loads to compliance [m/N] or generalized
//! force/moment compliance.
//!
//! The prestressed shell tangent used in the Python reference. All dense
//! meridian matrices are constructed and factored at parametrisation.

use crate::pneumos::natural::{
    solver::{factor_positive, solve_factored},
    ContactMeridian,
};
use std::f64::consts::TAU;

pub(in crate::pneumos) type Block = [[f64; 3]; 3];

/// Factor one modal shell tangent and project unit strip loads to radial, lateral and hoop
/// compliance blocks [m/N].
pub(in crate::pneumos) fn strip_compliance(
    section: &ContactMeridian,
    pressure: f64, // [Pa] inflation gauge pressure
    omega: f64,    // [rad/s] angular speed
    first: usize,
    count: usize,
    mode: usize,
) -> Result<Vec<Block>, &'static str> {
    let channels = if mode == 0 { 2 } else { 3 }; // [-] number of displacements per free meridian node
    let tangent = if mode == 0 {
        // [N/m] modal stiffness matrix
        section.tangent.clone()
    } else {
        modal_stiffness(section, pressure, mode as f64, omega)
    };
    let lower = factor_positive(&tangent, 0.0).ok_or("unstable shell contact modal tangent")?;
    let coeff = if mode == 0 { 1.0 / TAU } else { 2.0 / TAU }; // [-] Fourier normalization factor
    let mut blocks = vec![[[0.0; 3]; 3]; count * count]; // [m/N] unit-load strip displacement compliance blocks
    let mut rhs = vec![0.0; tangent.len()]; // [-] normalized nodal unit-force distribution
    for j in 0..count {
        for b in 0..channels {
            let j0 = channels * (first + j - 1) + b;
            let j1 = j0 + channels;
            rhs[j0] = 0.5;
            rhs[j1] = 0.5;
            let response = solve_factored(&lower, &rhs); // [m/N] modal response to unit strip load
            rhs[j0] = 0.0;
            rhs[j1] = 0.0;
            for i in 0..count {
                for a in 0..channels {
                    let i0 = channels * (first + i - 1) + a;
                    blocks[i * count + j][a][b] = coeff * 0.5 * (response[i0] + response[i0 + channels]);
                }
            }
        }
    }
    Ok(blocks)
}

pub(in crate::pneumos) struct BeltShellResponse {
    pub primary: Vec<[f64; 3]>,
    /// Higher-mode displacements under the two primary unit loads.
    pub width: Vec<[[f64; 2]; 2]>,
    /// Width-averaged [radial, cross, azimuthal] compliance [m/N].
    pub longitudinal: Vec<[f64; 3]>,
}

/// Generalised shell compliance for the belt's mean lateral translation
/// and its cross-section rotation, with both beads fixed. For the cosine
/// lateral phase the azimuthal displacement is stored in the negative
/// sine phase, so positive rotation in the sine phase has u_x = -y*phi.
pub(in crate::pneumos) fn belt_shear_compliance(
    section: &ContactMeridian,
    pressure: f64, // [Pa] inflation gauge pressure
    shoulder: usize,
    modes: usize,
    width_modes: usize,
    longitudinal_modes: usize,
) -> Result<BeltShellResponse, &'static str> {
    let CrownLoadBasis {
        primary: [lateral, rotation],
        higher,
    } = crown_load_basis(section, shoulder, width_modes > 0);
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut primary = Vec::with_capacity(modes + 1); // [mixed] mean lateral and yaw compliance triplets [m/N, rad/N, rad/(N m)]
    let mut width = Vec::new(); // [mixed] higher-width modal response to unit translation force and yaw moment
    let mut longitudinal = Vec::new(); // [m/N] radial/hoop compliance triplets for horizontal traction
                                       // Reuse the normalized crown translation load in the radial and
                                       // azimuthal channels. Rotate the modal phase from (cos, -sin) to
                                       // (sin, cos) for horizontal traction; the same tangent applies.
    let longitudinal_basis = (longitudinal_modes > 0).then(|| {
        let radial: Vec<_> = lateral
            .chunks_exact(3)
            .flat_map(|q| [q[1], 0.0, 0.0])
            .collect();
        let azimuth: Vec<_> = lateral
            .chunks_exact(3)
            .flat_map(|q| [0.0, 0.0, q[1]])
            .collect();
        [radial, azimuth]
    });
    for n in 0..=modes {
        let tangent = modal_stiffness(section, pressure, n as f64, 0.0); // [N/m] modal stiffness matrix
        let lower = factor_positive(&tangent, 0.0).ok_or("unstable belt shear modal tangent")?;
        let unit_lateral = solve_factored(&lower, &lateral); // [m/N] nodal displacement per unit lateral force
        let unit_rotation = solve_factored(&lower, &rotation); // [m/(N m)] nodal displacement per unit yaw moment
        let weight = if n == 0 { 1.0 / TAU } else { 2.0 / TAU };
        primary.push([
            weight * dot(&lateral, &unit_lateral),
            weight * dot(&rotation, &unit_lateral),
            weight * dot(&rotation, &unit_rotation),
        ]);
        if let Some([radial, azimuth]) = longitudinal_basis
            .as_ref()
            .filter(|_| n <= longitudinal_modes)
        {
            let unit_azimuth = solve_factored(&lower, azimuth); // [m/N] nodal displacement per unit hoop force
            let (rr, rv) = if n == 0 {
                // The radial sine load vanishes in the uniform twist.
                (0.0, 0.0)
            } else {
                let unit_radial = solve_factored(&lower, radial); // [m/N] nodal displacement per unit radial force
                (
                    dot(radial, &unit_radial),
                    dot(radial, &unit_azimuth),
                )
            };
            longitudinal.push([weight * rr, weight * rv, weight * dot(azimuth, &unit_azimuth)]);
        }
        if let Some(higher) = higher.as_ref().filter(|_| n <= width_modes) {
            width.push(std::array::from_fn(|i| {
                [
                    weight * dot(&higher[i], &unit_lateral),
                    weight * dot(&higher[i], &unit_rotation),
                ]
            }));
        }
    }
    Ok(BeltShellResponse {
        primary,
        width,
        longitudinal,
    })
}

struct CrownLoadBasis {
    primary: [Vec<f64>; 2],
    higher: Option<[Vec<f64>; 2]>,
}

/// Construct work-conjugate unit crown translation, yaw and optional higher-width load bases.
fn crown_load_basis(section: &ContactMeridian, shoulder: usize, include_warp: bool) -> CrownLoadBasis {
    let centre = section.inflated.len() / 2;
    let first = centre - shoulder;
    let last = centre + shoulder;
    let size = (section.inflated.len() - 2) * 3;
    let mut primary = [vec![0.0; size], vec![0.0; size]];
    let [lateral, rotation] = &mut primary;
    let mut higher = include_warp.then(|| [vec![0.0; size], vec![0.0; size]]);
    let width = section.inflated[last][1] - section.inflated[first][1]; // [m] crown width between shoulders
    let second_moment = width.powi(3) / 12.0; // [m³] integral of squared lateral coordinate across crown
    for i in first..last {
        let a = section.inflated[i][1];
        let b = section.inflated[i + 1][1];
        let measure = (b - a) / 6.0; // [m] linear shape-function integration measure
        let j = (i - 1) * 3;
        lateral[j + 1] += 0.5 * (b - a) / width;
        lateral[j + 4] += 0.5 * (b - a) / width;
        rotation[j + 2] += measure * (2.0 * a + b) / second_moment;
        rotation[j + 5] += measure * (a + 2.0 * b) / second_moment;
        if let Some([lateral_warp, axial_warp]) = &mut higher {
            // Duals of the second and third Legendre displacement modes.
            // Three-point Gauss integrates the linear nodal shape times
            // the cubic width shape exactly on each strip.
            let root = (3.0_f64 / 5.0).sqrt();
            for (point, weight) in [(-root, 5.0 / 9.0), (0.0, 8.0 / 9.0), (root, 5.0 / 9.0)] {
                let blend = 0.5 * (1.0 + point);
                let y = a + blend * (b - a); // [m] lateral quadrature location
                let eta = 2.0 * y / width; // [-] normalized lateral coordinate
                let p2 = 0.5 * (3.0 * eta * eta - 1.0);
                let p3 = 0.5 * eta * (5.0 * eta * eta - 3.0);
                let q = weight * 0.5 * (b - a);
                let lateral_shape = q * 5.0 * p2 / width;
                let axial_shape = q * 14.0 * p3 / (width * width);
                lateral_warp[j + 1] += (1.0 - blend) * lateral_shape;
                lateral_warp[j + 4] += blend * lateral_shape;
                axial_warp[j + 2] += (1.0 - blend) * axial_shape;
                axial_warp[j + 5] += blend * axial_shape;
            }
        }
    }
    CrownLoadBasis { primary, higher }
}

type Local = [f64; 6];

/// Form a weighted sum of two local shell basis vectors.
fn linear(a: Local, a_scale: f64, b: Local, b_scale: f64) -> Local {
    std::array::from_fn(|i| a_scale * a[i] + b_scale * b[i])
}

/// Accumulate a weighted local outer product into the element tangent.
fn add_outer(matrix: &mut [[f64; 6]; 6], a: Local, b: Local, coefficient: f64) {
    for (i, row) in matrix.iter_mut().enumerate() {
        for (j, entry) in row.iter_mut().enumerate() {
            *entry += coefficient * a[i] * b[j];
        }
    }
}

/// Accumulate the symmetric pair of cross terms into the element tangent.
fn add_cross(matrix: &mut [[f64; 6]; 6], a: Local, b: Local, coefficient: f64) {
    add_outer(matrix, a, b, coefficient);
    add_outer(matrix, b, a, coefficient);
}

/// Assemble the bead-fixed modal tangent [N/m] for azimuthal order n, pressure [Pa] and spin
/// [rad/s].
pub(in crate::pneumos) fn modal_stiffness(
    section: &ContactMeridian,
    pressure: f64, // [Pa] inflation gauge pressure
    n: f64,        // [-] circumferential harmonic order
    omega: f64,    // [rad/s] angular speed
) -> Vec<Vec<f64>> {
    // Both bead nodes follow the prescribed rim. Crown and sidewall nodes
    // remain free in all three directions, including opposite shoulder
    // deflection under a roll couple.
    let size = (section.inflated.len() - 2) * 3;
    let mut matrix = vec![vec![0.0; size]; size]; // [N/m] assembled bead-constrained modal tangent
    for (i, row) in section.tangent.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            matrix[(i / 2) * 3 + i % 2][(j / 2) * 3 + j % 2] = *value;
        }
    }
    let basis: [Local; 6] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
    let [r0, y0, v0, r1, y1, v1] = basis;
    let dr = linear(r1, 1.0, r0, -1.0); // [-] radial difference shape operator
    let dy = linear(y1, 1.0, y0, -1.0); // [-] axial difference shape operator
    let dv = linear(v1, 1.0, v0, -1.0); // [-] circumferential difference shape operator
    let points = [0.5 - 0.5 / 3.0_f64.sqrt(), 0.5 + 0.5 / 3.0_f64.sqrt()];

    for (i, mat) in section.segments.iter().enumerate() {
        let [a, b] = [section.inflated[i], section.inflated[i + 1]];
        let [a_ref, b_ref] = [section.reference[i], section.reference[i + 1]];
        let (d_r, d_y) = (b[0] - a[0], b[1] - a[1]); // d_r [m] radial difference between inflated segment endpoints; d_y [m] axial difference between inflated segment endpoints
        let ds = d_r.hypot(d_y); // [m] inflated segment length
        let ds_ref = (b_ref[0] - a_ref[0]).hypot(b_ref[1] - a_ref[1]); // [m] stress-free segment length
        let radius_ref = (a_ref[0] + b_ref[0]) * 0.5; // [m] reference meridian radius
        let radius = (a[0] + b[0]) * 0.5; // [m] physical radius
        let weight = radius_ref * ds_ref; // [m²] reference shell area measure per unit azimuth
        let (t_r, t_y) = (d_r / ds, d_y / ds); // t_r [-] radial component of meridian unit tangent; t_y [-] axial component of meridian unit tangent
        let meridian_strain = ds / ds_ref - 1.0; // [-] meridional membrane strain
        let hoop_strain = radius / radius_ref - 1.0; // [-] circumferential membrane strain
        let hoop_force = mat.hoop * hoop_strain + mat.coupling * meridian_strain; // [N/m] prestressed circumferential membrane resultant
        let meridian_force = mat.coupling * hoop_strain + mat.meridian * meridian_strain; // [N/m] prestressed meridional membrane resultant
        let dh0 = linear(r0, 0.5 / radius_ref, r1, 0.5 / radius_ref); // [1/m] radial contribution to hoop strain operator
        let dhv = linear(
            v0,
            -0.5 * n / radius_ref,
            v1,
            -0.5 * n / radius_ref,
        ); // [1/m] azimuthal contribution to hoop strain operator
        let dm = linear(dr, t_r / ds_ref, dy, t_y / ds_ref); // [1/m] meridional strain operator

        let mut local = [[0.0; 6]; 6]; // [N/m] element tangent for the six nodal DOFs
        add_cross(&mut local, dh0, dhv, weight * mat.hoop);
        add_outer(&mut local, dhv, dhv, weight * mat.hoop);
        add_cross(&mut local, dm, dhv, weight * mat.coupling);
        let hoop_difference = linear(dr, 1.0, dv, -n);
        let hoop_weight = weight * mat.hoop / (12.0 * radius_ref * radius_ref); // [N/m] coefficient of hoop strain-difference stiffness
        add_outer(
            &mut local,
            hoop_difference,
            hoop_difference,
            hoop_weight,
        );
        add_outer(&mut local, dr, dr, -hoop_weight);
        add_outer(
            &mut local,
            dv,
            dv,
            radius_ref * meridian_force / ds,
        );

        for xi in points {
            let r = a[0] + xi * d_r; // [m] radius at the quadrature location
            let radial = linear(r0, 1.0 - xi, r1, xi);
            let axial = linear(y0, 1.0 - xi, y1, xi);
            let azimuth = linear(v0, 1.0 - xi, v1, xi);
            let angular_r = linear(radial, n, azimuth, -1.0); // [-] radial angular-gradient shape operator
            let angular_y = axial.map(|v| n * v); // [-] axial angular-gradient shape operator
            let slip = linear(
                linear(radial, t_r, axial, t_y),
                n / r,
                azimuth,
                -t_r / r,
            ); // [1/m] angular part of the in-plane shear operator
            let shear_strain = linear(dv, 1.0 / ds, slip, 1.0); // [1/m] in-plane shear-strain operator per nodal displacement
            let curvature = linear(
                angular_r,
                n * t_y / (r * r),
                angular_y,
                -n * t_r / (r * r),
            ); // [1/m²] bending-curvature operator per nodal displacement
            let twist = linear(
                // [1/m²] twist-curvature operator per nodal displacement
                hoop_difference,
                2.0 * t_y / (ds * r),
                dy,
                -2.0 * t_r * n / (ds * r),
            );
            let thickness_factor = 0.5 * weight * mat.thickness * mat.thickness / 12.0; // [m⁴] reference element measure times thickness squared
            add_outer(
                &mut local,
                shear_strain,
                shear_strain,
                0.5 * weight * mat.shear,
            );
            add_outer(
                &mut local,
                curvature,
                curvature,
                thickness_factor * mat.hoop,
            );
            add_outer(
                &mut local,
                twist,
                twist,
                thickness_factor * mat.shear,
            );
            let hoop_geometric = 0.5 * ds_ref * hoop_force / r; // [N/m] geometric stiffness coefficient from hoop prestress
            add_outer(&mut local, angular_r, angular_r, hoop_geometric);
            add_outer(&mut local, angular_y, angular_y, hoop_geometric);

            // Circumferential contribution to the second variation of -pV.
            // The meridional contribution is already in section.tangent.
            add_outer(
                &mut local,
                azimuth,
                azimuth,
                -0.5 * pressure * d_y,
            );
            add_cross(
                &mut local,
                radial,
                azimuth,
                0.5 * pressure * n * d_y,
            );
            add_cross(&mut local, azimuth, dy, 0.25 * pressure * n * r);
            add_cross(
                &mut local,
                linear(dv, r, azimuth, -d_r),
                axial,
                0.25 * pressure * n,
            );

            // The material traverses a stationary contact deformation. Its
            // rotational energy includes angular gradients in all channels.
            // The axisymmetric radial term is already in section.tangent.
            if omega != 0.0 {
                let radius_ref = (1.0 - xi) * a_ref[0] + xi * b_ref[0]; // [m] reference meridian radius
                let inertia = -0.5 * omega * omega * mat.area_density * radius_ref * ds_ref; // [N/m] centrifugal contribution to the tangent
                let angular_v = linear(radial, 1.0, azimuth, -n); // [-] circumferential angular-gradient shape operator
                add_outer(&mut local, angular_r, angular_r, inertia);
                add_outer(&mut local, angular_y, angular_y, inertia);
                add_outer(&mut local, angular_v, angular_v, inertia);
                add_outer(&mut local, radial, radial, -inertia);
            }
        }
        for (a, row) in local.iter().enumerate() {
            let ai = 3 * i + a;
            if ai < 3 || ai >= size + 3 {
                continue;
            }
            for (b, value) in row.iter().enumerate() {
                let bi = 3 * i + b;
                if (3..size + 3).contains(&bi) {
                    matrix[ai - 3][bi - 3] += value;
                }
            }
        }
    }
    matrix
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        bus::Corner,
        pneumos::{CornerSetup, NaturalConstruction},
    };
    use fabrica::ConfigurationParser;

    /// Regression check: width modes reconstruct more of the crown motion.
    #[test]
    fn width_modes_reconstruct_more_of_the_crown_motion() {
        let parser = ConfigurationParser::from_json(include_str!(
            "../../../../examples/natural_tyre_setup.json"
        ))
        .unwrap();
        let setup = CornerSetup {
            parser: &parser,
            corner: Corner::FrontLeft,
        };
        let construction = NaturalConstruction::from_setup(&setup, 0.003);
        let section = construction.solve(172_368.932_329_2).unwrap();
        let meridian = construction.contact_meridian(&section).unwrap();
        let basis = crown_load_basis(&meridian, section.shoulder_index, true);
        let extra = basis.higher.unwrap();
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let center = meridian.inflated.len() / 2;
        let first = center - section.shoulder_index;
        let last = center + section.shoulder_index;
        let b = 0.5 * (meridian.inflated[last][1] - meridian.inflated[first][1]);
        for harmonic in [2.0, 6.0, 12.0] {
            let lower = factor_positive(
                &modal_stiffness(&meridian, section.pressure, harmonic, 0.0),
                0.0,
            )
            .unwrap();
            for load in 0..2 {
                let response = solve_factored(&lower, &basis.primary[load]);
                let mean = dot(&basis.primary[load], &response);
                let warp = dot(&extra[load], &response);
                let mut energy = [0.0; 3];
                for i in first..last {
                    let ya = meridian.inflated[i][1];
                    let yb = meridian.inflated[i + 1][1];
                    let j = (i - 1) * 3 + 1 + load;
                    for (z, weight) in [
                        (-0.861136311594053, 0.347854845137454),
                        (-0.339981043584856, 0.652145154862546),
                        (0.339981043584856, 0.652145154862546),
                        (0.861136311594053, 0.347854845137454),
                    ] {
                        let t = 0.5 * (1.0 + z);
                        let y = (1.0 - t) * ya + t * yb;
                        let eta = y / b;
                        let exact = (1.0 - t) * response[j] + t * response[j + 3];
                        let (basic, addition) = if load == 0 {
                            (mean, warp * 0.5 * (3.0 * eta * eta - 1.0))
                        } else {
                            (
                                mean * y,
                                warp * b * 0.5 * eta * (5.0 * eta * eta - 3.0),
                            )
                        };
                        let w = weight * (yb - ya) * 0.5;
                        energy[0] += w * (exact - basic).powi(2);
                        energy[1] += w * (exact - basic - addition).powi(2);
                        energy[2] += w * exact.powi(2);
                    }
                }
                let before = (energy[0] / energy[2]).sqrt();
                let after = (energy[1] / energy[2]).sqrt();
                println!("mode {harmonic}, load {load}: width reconstruction {before:.5} -> {after:.5}");
                assert!(after < before);
            }
        }
    }
}
