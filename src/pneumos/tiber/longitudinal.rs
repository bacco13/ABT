//! Circumferential compliance and strain of the belt.
//!
//! Projects horizontal tyre force onto shell harmonics for longitudinal stiffness, or
//! evaluates the distributed casing-foundation belt law for spatial strain. The former
//! includes shell extension already and is not added again as a series belt spring.

use super::fourier::HARMONICS;
use prodeodiff::Scalar;

/// Bead-fixed shell compliance to a horizontal, width-uniform unit load.
/// Each block contains [C_rr, C_rv, C_vv] [m/N], including the Fourier
/// normalization (1/(2*pi) at n=0, 1/pi otherwise).
#[derive(Debug)]
pub(super) struct LongitudinalCompliance {
    modes: [[f64; 3]; HARMONICS + 1],
}

impl LongitudinalCompliance {
    /// Cache the work-conjugate compliance blocks at reference inflation
    /// pressure and zero spin. The modal tangent already includes belt
    /// extension and casing shear: no extra compliance is added.
    pub(super) fn from_shell(response: &[[f64; 3]]) -> Self {
        let modes: [[f64; 3]; HARMONICS + 1] = response
            .try_into()
            .expect("longitudinal modal order");
        assert!(modes[0][2] > 0.0, "singular uniform shell twist");
        for &[rr, rv, vv] in &modes[1..] {
            assert!(
                rr > 0.0 && vv > 0.0 && rr * vv > rv * rv,
                "singular longitudinal shell compliance"
            );
        }
        Self { modes }
    }

    /// Horizontal ground-level stiffness Kx = 1/sum(q_n^T C_n q_n) [N/m].
    /// radius and contact half_length [m]; a = half_length/radius [rad].
    /// Unit traction is uniform over the circular arc [-a,a] and projected
    /// crown width; the receiver uses the identical load distribution.
    /// q_r = (sinc((n-1)a)-sinc((n+1)a))/2 (radial sine),
    /// q_v = (sinc((n-1)a)+sinc((n+1)a))/2 (azimuthal cosine).
    /// n=0 is uniform torsion, q_r=0; n>0 permits local shell modes.
    /// Only a fixed-size scalar contraction is performed at runtime.
    pub(super) fn stiffness<V: Scalar>(&self, radius: V, half_length: V) -> V {
        let c = V::from_f64;
        let a = half_length / radius.max(c(1e-6)); // [rad] contact half-angle used in shell projection
        let mut sinc = [V::ONE; HARMONICS + 2];
        // At zero chord the point-load limit exists. The expansion at
        // small a also avoids division by zero in the AD evaluation.
        if a.abs() < c(1e-3) {
            for (n, value) in sinc.iter_mut().enumerate().skip(1) {
                let z = a * c(n as f64);
                let z2 = z * z;
                *value = V::ONE + z2 * (c(-1.0 / 6.0) + z2 * c(1.0 / 120.0));
            }
        } else {
            let (mut previous, mut current) = (V::ZERO, a.sin());
            let cosine = a.cos();
            let twice_cosine = cosine + cosine;
            let inverse_angle = V::ONE / a;
            for (n, value) in sinc.iter_mut().enumerate().skip(1) {
                *value = current * inverse_angle * c(1.0 / n as f64);
                (previous, current) = (current, twice_cosine * current - previous);
            }
        }
        let mut compliance = c(self.modes[0][2]) * sinc[1] * sinc[1]; // [m/N] projected total horizontal shell compliance
        for (n, &[rr, rv, vv]) in self.modes.iter().enumerate().skip(1) {
            let radial = (sinc[n - 1] - sinc[n + 1]) * c(0.5); // [-] normalized radial force harmonic
            let azimuth = (sinc[n - 1] + sinc[n + 1]) * c(0.5); // [-] normalized hoop force harmonic
            compliance = compliance
                + c(rr) * radial * radial
                + c(2.0 * rv) * radial * azimuth
                + c(vv) * azimuth * azimuth;
        }
        V::ONE / compliance
    }
}

/// [-] Fixed axial Fourier truncation used by the projected belt passage.
pub(super) const MODES: usize = 48; // [-] Fixed axial Fourier truncation used by the projected belt passage

/// Spatial strain from the periodic equation -EA u'' + k_s u = q_x.
#[derive(Clone, Copy, Debug)]
pub struct LongitudinalBelt<V> {
    pub(super) inverse_radius: V, // [1/m] reciprocal rolling radius
    pub(super) strain_modes: [[V; 2]; MODES],
}

impl<V: Scalar> LongitudinalBelt<V> {
    /// Solve the periodic longitudinal extension equation in Fourier space.
    /// For circumference L=2*pi*R [m] and k_n=n/R [1/m], the strain
    /// coefficients are gain times the normalized traction transforms,
    /// with gain = 2*Fx*k_n/(K_casing+EA*L*k_n²) [-].
    /// radius and half_length [m], casing_stiffness [N/m] total over L,
    /// ea [N], force [N]. The constant strain mode is zero by periodicity.
    pub(super) fn new(radius: V, half_length: V, casing_stiffness: V, ea: f64, force: V) -> Self {
        let c = V::from_f64;
        let radius = radius.max(c(1.0e-6)); // [m] physical radius
        let length = c(std::f64::consts::TAU) * radius; // [m] full belt circumference
        let inverse_radius = V::ONE / radius; // [1/m] reciprocal rolling radius
        let casing = casing_stiffness.max(V::ZERO); // [N/m] total longitudinal casing support stiffness
                                                    // The same chord angle advances every Fourier mode. Evaluate its
                                                    // fundamental once and generate the rest by the harmonic recurrence.
        let angle = inverse_radius * half_length; // [rad] contact or evaluation azimuth
        let cosine = angle.cos();
        let twice_cosine = cosine + cosine;
        let mut previous = [V::ZERO, V::ONE];
        let mut current = [angle.sin(), cosine];
        let strain_modes = std::array::from_fn(|i| {
            // [-] even and odd longitudinal strain harmonic amplitudes
            let k = c((i + 1) as f64) * inverse_radius; // [1/m] circumferential harmonic wavenumber
            let [cosine, sine] = traction_harmonics(k * half_length, current);
            (previous, current) = (
                current,
                std::array::from_fn(|j| twice_cosine * current[j] - previous[j]),
            );
            let gain = c(2.0) * force * k / (casing + c(ea) * length * k * k); // [-] strain scale from the prescribed shear force and modal stiffness
            [gain * cosine, gain * sine]
        });
        Self {
            inverse_radius,
            strain_modes,
        }
    }

    /// Displacement relative to x=0, the integral of the negative strain.
    pub(super) fn offset(&self, x: V, direction: V) -> V {
        self.strain_modes
            .iter()
            .enumerate()
            .fold(V::ZERO, |sum, (i, &[even, odd])| {
                let k = V::from_f64((i + 1) as f64) * self.inverse_radius; // [1/m] circumferential harmonic wavenumber
                let angle = k * x; // [rad] contact or evaluation azimuth
                sum + (even * (angle.cos() - V::ONE) + direction * odd * angle.sin()) / k
            })
    }

    /// Negative spatial displacement gradient, with x in the fixed tyre frame.
    /// The traction profile reflects when the rolling direction reverses.
    pub(super) fn strain(&self, x: V, direction: V) -> V {
        let angle = x * self.inverse_radius; // [rad] contact or evaluation azimuth
        let cosine = angle.cos();
        let twice_cosine = cosine + cosine;
        let (mut sine_prev, mut sine_now) = (V::ZERO, angle.sin());
        let (mut cosine_prev, mut cosine_now) = (V::ONE, cosine);
        let (mut even_strain, mut odd_strain) = (V::ZERO, V::ZERO); // even_strain [-] even-phase circumferential strain; odd_strain [-] odd-phase circumferential strain
        for [even, odd] in self.strain_modes {
            even_strain = even_strain + even * sine_now;
            odd_strain = odd_strain + odd * cosine_now;
            (sine_prev, sine_now) = (sine_now, twice_cosine * sine_now - sine_prev);
            (cosine_prev, cosine_now) = (
                cosine_now,
                twice_cosine * cosine_now - cosine_prev,
            );
        }
        even_strain - direction * odd_strain
    }
}

/// Cosine and sine transforms of 3/4 (1-t²)(1-t) on [-1, 1].
/// This unit-resultant shape has more shear behind the footprint centre.
/// z = k_n*a [-]; output transform pair is dimensionless. A Taylor
/// expansion evaluates the same integrals for |z|<0.5 to avoid cancellation.
fn traction_harmonics<V: Scalar>(z: V, [sine, cosine]: [V; 2]) -> [V; 2] {
    let c = V::from_f64;
    let z2 = z * z;
    if z.abs() < c(0.5) {
        // Series avoid cancellation when the contact chord is small.
        let cosine = V::ONE
            + z2 * (c(-0.1)
                + z2 * (c(1.0 / 280.0)
                    + z2 * (c(-1.0 / 15120.0) + z2 * (c(1.0 / 1330560.0) - z2 * c(1.0 / 172972800.0)))));
        let sine = z
            * (c(-0.2)
                + z2 * (c(1.0 / 70.0)
                    + z2 * (c(-1.0 / 2520.0) + z2 * (c(1.0 / 166320.0) - z2 * c(1.0 / 17297280.0)))));
        [cosine, sine]
    } else {
        [
            c(3.0) * (sine - z * cosine) / (z2 * z),
            c(3.0) * ((z2 - c(3.0)) * sine + c(3.0) * z * cosine) / (z2 * z2),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression check: shell projection matches direct harmonics including point load.
    #[test]
    fn shell_projection_matches_direct_harmonics_including_point_load() {
        let coefficients: Vec<_> = (0..=HARMONICS)
            .map(|n| {
                let scale = 1e-6 / ((n + 1) * (n + 1)) as f64;
                [scale, -0.25 * scale, 2.0 * scale]
            })
            .collect();
        let shell = LongitudinalCompliance::from_shell(&coefficients);
        let sinc = |v: f64| if v == 0.0 { 1.0 } else { v.sin() / v };
        for a in [0.0, 1e-8, 0.0009999, 0.001, 0.1, 0.3, 0.6] {
            let expected = coefficients
                .iter()
                .enumerate()
                .map(|(n, &[rr, rv, vv])| {
                    let n = n as f64;
                    let radial = 0.5 * (sinc((n - 1.0) * a) - sinc((n + 1.0) * a));
                    let azimuth = 0.5 * (sinc((n - 1.0) * a) + sinc((n + 1.0) * a));
                    rr * radial * radial + 2.0 * rv * radial * azimuth + vv * azimuth * azimuth
                })
                .sum::<f64>();
            assert!((shell.stiffness(0.35, 0.35 * a) * expected - 1.0).abs() < 2e-12);
        }
    }

    /// Regression check: transforms match integrated traction.
    #[test]
    fn transforms_match_integrated_traction() {
        for z in [0.0_f64, 1e-7, 0.12, 0.499999, 0.5, 2.0, 13.0] {
            let mut expected = [0.0; 2];
            let dt = 2.0 / 20000.0;
            for i in 0..20000 {
                let t = -1.0 + (f64::from(i) + 0.5) * dt;
                let q = 0.75 * (1.0 - t * t) * (1.0 - t) * dt;
                expected[0] += q * (z * t).cos();
                expected[1] += q * (z * t).sin();
            }
            for (actual, expected) in traction_harmonics(z, [z.sin(), z.cos()])
                .into_iter()
                .zip(expected)
            {
                assert!((actual - expected).abs() < 3.0e-9);
            }
        }
    }

    /// Regression check: strain is periodic mirrored and bounded by rigid foundation.
    #[test]
    fn strain_is_periodic_mirrored_and_bounded_by_rigid_foundation() {
        let r = 0.350;
        let a = 0.1;
        let ea = 2.07e6;
        let belt = LongitudinalBelt::new(r, a, 5.1e6, ea, 3000.0);
        let rigid = LongitudinalBelt::new(r, a, 5.1e15, ea, 3000.0);
        for x in [-a, -0.05, 0.0, 0.05, a] {
            let strain = belt.strain(x, 1.0);
            assert!((strain - belt.strain(x + std::f64::consts::TAU * r, 1.0)).abs() < 1e-14);
            assert!((strain + belt.strain(-x, -1.0)).abs() < 1e-14);
            assert!(rigid.strain(x, 1.0).abs() < 1e-9);
        }
        assert!(belt.strain(a, 1.0) > 0.0);
        assert!(belt.strain(-a, 1.0) < 0.0);
        assert_eq!(
            LongitudinalBelt::new(r, a, 5.1e6, ea, 0.0).strain(a, 1.0),
            0.0
        );
    }
}
