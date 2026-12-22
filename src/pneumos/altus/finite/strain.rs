//! Finite membrane strains and cavity energy beyond the linear tangent.
//!
//! Computes exact deformed element metrics and subtracts the reference linear/quadratic terms,
//! so the prestressed tangent is not counted twice. Membrane strains are dimensionless;
//! geometry is in m, stresses/resultants in Pa or N/m as appropriate.

use crate::pneumos::natural::ContactMeridian;

pub(super) type Vec3 = [f64; 3];
const GAUSS: [f64; 2] = [0.211_324_865_405_187_13, 0.788_675_134_594_812_9];

pub(super) struct Strip {
    inv_length: f64,
    base_s: Vec3,
    direction: Vec3,
    stretch_s: f64,
    gauss: [Hoop; 2],
    // Membrane stiffness multiplied by the reference surface measure.
    a: f64,
    b: f64,
    d: f64,
    shear: f64,
}

struct Hoop {
    inv_radius: f64,
    stretch: f64,
}

impl Strip {
    /// Build finite membrane integration strips from the reference and inflated meridian.
    pub(super) fn mesh(section: &ContactMeridian, first: usize) -> Vec<Self> {
        (first..section.segments.len())
            .map(|i| {
                let [a, b] = [section.reference[i], section.reference[i + 1]];
                let [u, v] = [section.inflated[i], section.inflated[i + 1]];
                let inv_length = 1.0 / (b[0] - a[0]).hypot(b[1] - a[1]);
                let base_s = [(v[0] - u[0]) * inv_length, (v[1] - u[1]) * inv_length, 0.0];
                let stretch_s = base_s[0].hypot(base_s[1]);
                let material = &section.segments[i];
                let area = 0.5 * (a[0] + b[0]) / inv_length;
                Self {
                    inv_length,
                    base_s,
                    direction: base_s.map(|x| x / stretch_s),
                    stretch_s,
                    gauss: GAUSS.map(|t| {
                        let radius = a[0] + t * (b[0] - a[0]); // [m] physical radius
                        Hoop {
                            inv_radius: 1.0 / radius,
                            stretch: (u[0] + t * (v[0] - u[0])) / radius,
                        }
                    }),
                    a: area * material.hoop,
                    b: area * material.coupling,
                    d: area * material.meridian,
                    shear: area * material.shear,
                }
            })
            .collect()
    }

    /// Accumulate the correction and its gradient in local cylindrical
    /// displacement channels. The angular weight includes both reflections
    /// and the weight of each meridian Gauss point.
    pub(super) fn correction(
        &self,
        u: &[Vec3],
        du: &[Vec3],
        angular_weight: f64,
        pressure: f64, // [Pa] inflation gauge pressure
        grad: &mut [Vec3],
        grad_phi: &mut [Vec3],
    ) -> f64 {
        let ds = std::array::from_fn(|i| u[1][i] - u[0][i]);
        let db = ds.map(|x| self.inv_length * x);
        let b_vec = std::array::from_fn(|i| self.base_s[i] + db[i]);
        let length_b = dot(b_vec, b_vec).sqrt();
        let f = length_b - self.stretch_s;
        let f0 = self.stretch_s - 1.0;
        let f1 = dot(db, self.direction);
        let f2 = (dot(db, db) - f1 * f1) / (2.0 * self.stretch_s);
        let df2 =
            std::array::from_fn::<_, 3, _>(|i| (db[i] - f1 * self.direction[i]) / self.stretch_s);
        let mut value = 0.0;
        for (&t, hoop) in GAUSS.iter().zip(&self.gauss) {
            let x: Vec3 = std::array::from_fn(|i| u[0][i] + t * (u[1][i] - u[0][i]));
            let xp: Vec3 = std::array::from_fn(|i| du[0][i] + t * (du[1][i] - du[0][i]));
            let dp = [xp[0] - x[2], xp[1], xp[2] + x[0]];
            let da = dp.map(|v| hoop.inv_radius * v);
            let a_vec = [da[0], da[1], da[2] + hoop.stretch];
            let length_a = dot(a_vec, a_vec).sqrt();
            let e = length_a - hoop.stretch;
            let e0 = hoop.stretch - 1.0;
            let e1 = da[2];
            let e2 = (da[0] * da[0] + da[1] * da[1]) / (2.0 * hoop.stretch);
            let df1_phi = self.direction.map(|x| x / hoop.stretch);
            let g1 = db[2] / self.stretch_s + dot(da, df1_phi);
            let inv_ab = 1.0 / (length_a * length_b);
            let g = dot(a_vec, b_vec) * inv_ab;
            let pre_e = self.a * e0 + self.b * f0;
            let pre_f = self.b * e0 + self.d * f0;

            // Exact strain energy change less its linear and quadratic
            // parts. The prestressed modal Hessian already contains those.
            value += pre_e * (e - e1 - e2)
                + pre_f * (f - f1 - f2)
                + 0.5
                    * (self.a * (e * e - e1 * e1)
                        + self.d * (f * f - f1 * f1)
                        + 2.0 * self.b * (e * f - e1 * f1)
                        + self.shear * (g * g - g1 * g1));

            let stress_e = pre_e + self.a * e + self.b * f;
            let stress_f = pre_f + self.b * e + self.d * f;
            let linear_e = pre_e + self.a * e1 + self.b * f1;
            let linear_f = pre_f + self.b * e1 + self.d * f1;
            let shear = self.shear * g;
            let shear_linear = self.shear * g1;
            let mut gp = std::array::from_fn::<_, 3, _>(|i| {
                let axial = if i == 2 {
                    linear_e
                } else {
                    pre_e * da[i] / hoop.stretch
                };
                let dg = b_vec[i] * inv_ab - g * a_vec[i] / (length_a * length_a);
                hoop.inv_radius
                    * (stress_e * a_vec[i] / length_a - axial + shear * dg
                        - shear_linear * df1_phi[i])
            });
            let mut gs = std::array::from_fn::<_, 3, _>(|i| {
                let dg = a_vec[i] * inv_ab - g * b_vec[i] / (length_b * length_b);
                let linear_shear = if i == 2 {
                    shear_linear / self.stretch_s
                } else {
                    0.0
                };
                self.inv_length
                    * (stress_f * b_vec[i] / length_b
                        - linear_f * self.direction[i]
                        - pre_f * df2[i]
                        + shear * dg
                        - linear_shear)
            });

            // Only the cubic volume term is absent from H. The pressure
            // flux is 1/2 (r, 0, v) . (meridian tangent x hoop tangent).
            let radial = ds[1] * dp[2] - ds[2] * dp[1];
            let azimuth = ds[0] * dp[1] - ds[1] * dp[0];
            let p = -0.5 * pressure;
            value += p * (x[0] * radial + x[2] * azimuth);
            gp[0] -= p * x[2] * ds[1];
            gp[1] += p * (x[2] * ds[0] - x[0] * ds[2]);
            gp[2] += p * x[0] * ds[1];
            gs[0] += p * x[2] * dp[1];
            gs[1] += p * (x[0] * dp[2] - x[2] * dp[0]);
            gs[2] -= p * x[0] * dp[1];
            let gu = [gp[2] + p * radial, 0.0, -gp[0] + p * azimuth];

            for (j, flow) in [1.0 - t, t].into_iter().enumerate() {
                let sign = 2.0 * j as f64 - 1.0;
                for i in 0..3 {
                    grad[j][i] += angular_weight * (flow * gu[i] + sign * gs[i]);
                    grad_phi[j][i] += angular_weight * flow * gp[i];
                }
            }
        }
        angular_weight * value
    }
}

/// Return the three-component inner product.
fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
