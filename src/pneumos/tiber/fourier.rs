//! Modal belt mechanics for the full shell and flexural ring.
//!
//! Receives initialisation-time work-conjugate Fourier compliance from the prestressed shell,
//! condenses lateral translation/rotation and width warp, and reconstructs displacement [m],
//! rotation [rad] and spatial derivatives across the patch under Fy [N] and Mz [N m]. The
//! lower-order ring uses its own periodic beam equation instead of the shell tangent.

use prodeodiff::Scalar;

/// [-] Retained force harmonics; the fixed order enables stack/SIMD evaluation.
pub(super) const HARMONICS: usize = 24; // [-] Retained force harmonics; the fixed order enables stack/SIMD evaluation
/// [-] Yaw harmonics; rotation requires the higher spatial frequencies.
pub(super) const MOMENT_HARMONICS: usize = 64; // [-] Yaw harmonics; rotation requires the higher spatial frequencies

/// Crown cross-section response from the bead-constrained laminate shell.
#[derive(Debug)]
pub struct LaminateShear {
    pub(super) reference: ShearCoefficients,
    pub(super) live: Option<LiveShear>,
    pub(super) width: Option<WidthShear>,
    pub(super) longitudinal: Option<super::longitudinal::LongitudinalCompliance>,
}

#[derive(Debug)]
pub(super) struct ShearCoefficients {
    pub(super) uniform_translation: f64, // [m/N] uniform lateral force compliance
    pub(super) uniform_rotation: f64,    // [rad/(N m)] uniform rotational compliance
    translation: [f64; MOMENT_HARMONICS], // [m/N] lateral force compliance by harmonic
    // Rotation per lateral displacement, and rotation compliance with
    // mean lateral translation held fixed, in the cosine force phase.
    pub(super) conditional: [[f64; 2]; MOMENT_HARMONICS], // [rad/m, rad/(N m)] condensed yaw response
}

impl ShearCoefficients {
    /// Condense the symmetric translation/rotation compliance block.
    /// For C = [[H,J],[J,L]], rotation per translation is J/H and
    /// conditional rotational compliance is L-J²/H (Schur complement).
    /// H [m/N], J [rad/N], L [rad/(N m)]; positivity enforces elastic energy.
    pub(super) fn from_shell(response: &[[f64; 3]]) -> Self {
        let uniform_rotation = response[0][2]; // [rad/(N m)] uniform rotational compliance
        assert!(
            uniform_rotation > 0.0,
            "singular uniform belt rotation"
        );
        let conditional = std::array::from_fn(|i| {
            let [translation, cross, rotation] = response[i + 1]; // [m/N, rad/N, rad/(N m)] modal translation, cross and yaw compliance
            let ratio = cross / translation; // [rad/m] crown rotation per unit lateral translation
            let residual = rotation - ratio * cross; // [rad/(N m)] conditional rotational compliance
            assert!(
                translation > 0.0 && residual > 0.0,
                "singular belt shear compliance"
            );
            [ratio, residual]
        });
        Self {
            uniform_translation: response[0][0],
            uniform_rotation,
            translation: std::array::from_fn(|i| response[i + 1][0]),
            conditional,
        }
    }
}

#[derive(Debug)]
pub(super) struct LiveShear {
    pub(super) pressure: f64,           // [Pa] reference or current tyre pressure
    pub(super) pressure_step: f64,      // [Pa] pressure increment used for live correction
    pub(super) omega_squared_step: f64, // [rad²/s²] squared-spin increment used for live correction
    // Slopes with respect to normalized pressure and squared spin. The
    // compliance slope acts on its logarithm to retain positive energy.
    uniform: [[f64; 2]; 2],
    modes: [[[f64; 2]; 3]; MOMENT_HARMONICS],
}

impl LiveShear {
    /// Fit pressure and squared-spin corrections to the reference modal compliance while preserving
    /// positive elastic energy.
    pub(super) fn new(
        pressure: f64,           // [Pa] reference or current tyre pressure
        pressure_step: f64,      // [Pa] pressure increment used for live correction
        omega_squared_step: f64, // [rad²/s²] squared-spin increment used for live correction
        reference: &ShearCoefficients,
        lo: &ShearCoefficients,
        hi: &ShearCoefficients,
        spin: &ShearCoefficients,
    ) -> Self {
        let relative = |at_reference: f64, low: f64, high: f64, spinning: f64| {
            [0.5 * (high / low).ln(), (spinning / at_reference).ln()]
        };
        let uniform = [
            relative(
                reference.uniform_translation,
                lo.uniform_translation,
                hi.uniform_translation,
                spin.uniform_translation,
            ),
            relative(
                reference.uniform_rotation,
                lo.uniform_rotation,
                hi.uniform_rotation,
                spin.uniform_rotation,
            ),
        ];
        let modes = std::array::from_fn(|i| {
            let [r0, c0] = reference.conditional[i];
            let [rlo, clo] = lo.conditional[i];
            let [rhi, chi] = hi.conditional[i];
            let [rw, cw] = spin.conditional[i];
            [
                relative(
                    reference.translation[i],
                    lo.translation[i],
                    hi.translation[i],
                    spin.translation[i],
                ),
                [0.5 * (rhi - rlo), rw - r0],
                relative(c0, clo, chi, cw),
            ]
        });
        Self {
            pressure,
            pressure_step,
            omega_squared_step,
            uniform,
            modes,
        }
    }

    /// Return the bounded, dimensionless pressure and squared-spin coordinates used by live
    /// compliance.
    pub(super) fn coordinates<V: Scalar>(&self, pressure: V, omega: V) -> [V; 2] {
        let c = V::from_f64;
        let limited = |x: V| {
            let a = x.abs();
            if a <= V::ONE {
                x
            } else {
                let excess = (a - V::ONE).min(V::ONE);
                let limited = V::ONE + excess * (V::ONE - c(0.5) * excess);
                if x < V::ZERO {
                    -limited
                } else {
                    limited
                }
            }
        };
        [
            limited((pressure - c(self.pressure)) / c(self.pressure_step)),
            limited(omega * omega / c(self.omega_squared_step)),
        ]
    }
}

/// Evaluate the local linear increment in the two normalized operating coordinates.
fn increment<V: Scalar>(coords: [V; 2], slopes: [f64; 2]) -> V {
    coords[0] * V::from_f64(slopes[0]) + coords[1] * V::from_f64(slopes[1])
}

#[derive(Debug)]
pub(super) struct WidthShear {
    half_width: f64, // [m] lateral half-width
    // First column is width displacement per mean lateral displacement.
    // Second is width displacement per rotation at fixed mean translation.
    modes: Vec<[[f64; 2]; 2]>,
}

impl WidthShear {
    /// Condense higher-width displacements into response to mean lateral translation and fixed-
    /// translation rotation.
    pub(super) fn new(half_width: f64, response: &[[f64; 3]], width: &[[[f64; 2]; 2]]) -> Self {
        let modes = response
            .iter()
            .zip(width)
            .map(|(&[h, cross, angular], width)| {
                let conditional = angular - cross * cross / h;
                assert!(
                    h > 0.0 && conditional > 0.0,
                    "singular width warp response"
                );
                width.map(|[wv, wm]| [wv / h, (wm - cross * wv / h) / conditional])
            })
            .collect();
        Self { half_width, modes }
    }
}

/// Evaluate the second and third Legendre width modes at y [m], with the latter scaled by half-
/// width [m].
pub(super) fn width_shapes<V: Scalar>(y: V, half_width: f64) -> [V; 2] {
    let eta = y / V::from_f64(half_width); // [-] normalized lateral coordinate
    let eta2 = eta * eta; // [-] squared normalized lateral coordinate
    [
        (V::from_f64(3.0) * eta2 - V::ONE) * V::from_f64(0.5),
        eta * (V::from_f64(5.0) * eta2 - V::from_f64(3.0)) * V::from_f64(0.5 * half_width),
    ]
}

#[derive(Debug, Clone, Copy)]
pub(super) struct WidthWarp<V> {
    pub(super) half_width: f64,                // [m] lateral half-width
    pub(super) lateral_mean: V,                // [m] mean higher-mode lateral displacement amplitude
    pub(super) axial_mean: V,                  // [-] mean width-scaled longitudinal warp amplitude
    pub(super) lateral_cosine: [V; HARMONICS], // [m] cosine lateral warp amplitudes
    pub(super) lateral_sine: [V; HARMONICS],   // [m] sine lateral warp amplitudes
    pub(super) axial_cosine: [V; HARMONICS],   // [-] cosine width-scaled longitudinal warp amplitudes
    pub(super) axial_sine: [V; HARMONICS],     // [-] sine width-scaled longitudinal warp amplitudes
}

impl<V: Scalar> WidthWarp<V> {
    /// Initialize a zero-amplitude width-warp series on the prescribed half-width [m].
    fn new(half_width: f64) -> Self {
        Self {
            half_width,
            lateral_mean: V::ZERO,
            axial_mean: V::ZERO,
            lateral_cosine: [V::ZERO; HARMONICS],
            lateral_sine: [V::ZERO; HARMONICS],
            axial_cosine: [V::ZERO; HARMONICS],
            axial_sine: [V::ZERO; HARMONICS],
        }
    }

    /// Evaluate width-warp amplitudes and their longitudinal derivatives at x [m].
    pub(super) fn at(&self, x: V, inverse_radius: V) -> [V; 4] {
        let [mut w, mut slope, mut psi, mut axial] = // w [m] lateral width-warp displacement amplitude; slope [-] longitudinal derivative of lateral warp; psi [-] width-scaled longitudinal warp amplitude; axial [1/m] longitudinal derivative of width-scaled warp
            [self.lateral_mean, V::ZERO, self.axial_mean, V::ZERO];
        for i in 0..HARMONICS {
            let k = V::from_f64((i + 1) as f64) * inverse_radius; // [1/m] circumferential harmonic wavenumber
            let phase = x * k; // [rad] harmonic phase
            let c = phase.cos();
            let s = phase.sin();
            w = w + self.lateral_cosine[i] * c + self.lateral_sine[i] * s;
            slope = slope + k * (self.lateral_sine[i] * c - self.lateral_cosine[i] * s);
            psi = psi + self.axial_cosine[i] * c + self.axial_sine[i] * s;
            axial = axial + k * (self.axial_sine[i] * c - self.axial_cosine[i] * s);
        }
        [w, slope, psi, axial]
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct RotationGradient<V> {
    pub(super) mean: V,
    pub(super) cosine: [V; HARMONICS],
    pub(super) sine: [V; MOMENT_HARMONICS],
}

/// Periodic lateral deflection relative to the centre of a loaded ring.
#[derive(Debug, Clone, Copy)]
pub struct FourierBending<V> {
    pub(super) parabolic_curvature: V, // [1/m] lower-order belt lateral curvature
    pub(super) inverse_radius: V,      // [1/m] reciprocal rolling radius
    pub(super) amplitudes: [V; HARMONICS], // [m] lateral force cosine displacement amplitudes
    pub(super) yaw: [V; MOMENT_HARMONICS], // [m] yaw-induced sine displacement amplitudes
    pub(super) rotation_gradient: Option<RotationGradient<V>>,
    pub(super) width: Option<WidthWarp<V>>,
}

impl<V: Scalar> FourierBending<V> {
    /// A belt profile without load-dependent bending.
    pub fn rigid() -> Self {
        Self {
            parabolic_curvature: V::ZERO,
            inverse_radius: V::from_f64(0.0),
            amplitudes: [V::from_f64(0.0); HARMONICS],
            yaw: [V::from_f64(0.0); MOMENT_HARMONICS],
            rotation_gradient: None,
            width: None,
        }
    }

    /// Create the lower-order belt profile with prescribed lateral curvature [1/m].
    pub(super) fn parabolic(curvature: V) -> Self {
        Self {
            parabolic_curvature: curvature,
            ..Self::rigid()
        }
    }

    /// Centre-relative displacement from lateral-force bending.
    pub(super) fn force_offset(&self, x: V) -> V {
        let angle = x * self.inverse_radius; // [rad] azimuth or integrated cross-section rotation
        self.even_offset(x, angle, angle.cos())
    }

    /// Evaluate the centre-relative even modal displacement [m] using a cancellation-safe cosine
    /// recurrence.
    fn even_offset(&self, x: V, angle: V, cosine: V) -> V {
        // cos(nθ)-1 satisfies an inhomogeneous Chebyshev recurrence. Starting
        // from -2 sin²(θ/2) avoids subtracting near-equal numbers at the centre.
        let half_sine = (angle * V::from_f64(0.5)).sin(); // [-] sine of half azimuth
        let first = V::from_f64(-2.0) * half_sine * half_sine; // [-] first cosine-minus-one recurrence value
        let mut previous = V::from_f64(0.0); // [-] preceding cosine-minus-one recurrence term
        let mut current = first; // [-] current cosine-minus-one recurrence term
        let mut offset = V::from_f64(0.5) * self.parabolic_curvature * x * x; // [m] centre-relative modal displacement
        for amplitude in self.amplitudes {
            offset = offset + amplitude * current;
            (previous, current) = (
                current,
                (cosine * current + first) * V::from_f64(2.0) - previous,
            );
        }
        offset
    }

    /// Return the centre-relative lateral displacement [m] from both force and yaw harmonics.
    pub(super) fn offset(&self, x: V) -> V {
        let angle = x * self.inverse_radius; // [rad] azimuth or integrated cross-section rotation
        let cosine = angle.cos();
        let mut offset = self.even_offset(x, angle, cosine); // [m] centre-relative modal displacement
        let mut previous = V::ZERO;
        let mut current = angle.sin();
        for amplitude in self.yaw {
            offset = offset + amplitude * current;
            (previous, current) = (current, (cosine + cosine) * current - previous);
        }
        offset
    }

    /// Differentiate the lateral belt displacement with respect to x [m] to obtain the local slope
    /// [-].
    pub(super) fn slope(&self, x: V) -> V {
        let angle = x * self.inverse_radius; // [rad] azimuth or integrated cross-section rotation
        let twice_cosine = V::from_f64(2.0) * angle.cos();
        let mut previous = V::from_f64(0.0);
        let mut current = angle.sin();
        let mut slope = previous; // [m] modal derivative with respect to azimuth, before multiplication by 1/R
        for (i, amplitude) in self.amplitudes.iter().enumerate() {
            slope = slope - *amplitude * V::from_f64((i + 1) as f64) * current;
            (previous, current) = (current, twice_cosine * current - previous);
        }
        let mut previous = V::ONE;
        let mut current = angle.cos();
        for (i, amplitude) in self.yaw.iter().enumerate() {
            slope = slope + *amplitude * V::from_f64((i + 1) as f64) * current;
            (previous, current) = (current, twice_cosine * current - previous);
        }
        slope * self.inverse_radius + self.parabolic_curvature * x
    }

    /// Evaluate the local crown rotation gradient [rad/m] from the shell harmonic series.
    pub(super) fn rotation_gradient_at(&self, x: V) -> V {
        let Some(gradient) = &self.rotation_gradient else {
            return V::ZERO;
        };
        let angle = x * self.inverse_radius; // [rad] azimuth or integrated cross-section rotation
        let mut sum = V::ZERO;
        for (i, &amplitude) in gradient.cosine.iter().enumerate() {
            sum = sum + amplitude * (angle * V::from_f64((i + 1) as f64)).cos();
        }
        for (i, &amplitude) in gradient.sine.iter().enumerate() {
            sum = sum + amplitude * (angle * V::from_f64((i + 1) as f64)).sin();
        }
        sum
    }

    /// Integrate the crown rotation gradient using its cached mean rotation.
    pub(super) fn rotation_at(&self, x: V) -> V {
        let Some(rotation) = &self.rotation_gradient else {
            return V::ZERO;
        };
        let mut angle = rotation.mean; // [rad] cross-section yaw rotation
        for (i, &amplitude) in rotation.cosine.iter().enumerate() {
            let k = self.inverse_radius * V::from_f64((i + 1) as f64); // [1/m] circumferential harmonic wavenumber
            angle = angle + amplitude * (x * k).sin() / k;
        }
        for (i, &amplitude) in rotation.sine.iter().enumerate() {
            let k = self.inverse_radius * V::from_f64((i + 1) as f64); // [1/m] circumferential harmonic wavenumber
            angle = angle - amplitude * (x * k).cos() / k;
        }
        angle
    }

    /// Return higher-mode lateral displacement [m], lateral slope [-] and axial strain [-] at x,y
    /// [m].
    pub(super) fn width_at(&self, x: V, y: V) -> [V; 3] {
        let Some(warp) = &self.width else {
            return [V::ZERO; 3];
        };
        let [value, slope, _, axial] = warp.at(x, self.inverse_radius);
        let [p2, bp3] = width_shapes(y, warp.half_width);
        [p2 * value, p2 * slope, bp3 * axial]
    }

    /// Return the local longitudinal and lateral higher-width displacement components [m].
    pub(super) fn warp_displacement(&self, x: V, y: V) -> [V; 2] {
        self.width.as_ref().map_or([V::ZERO; 2], |warp| {
            let [lateral, _, axial, _] = warp.at(x, self.inverse_radius);
            let [p2, bp3] = width_shapes(y, warp.half_width);
            [-bp3 * axial, p2 * lateral]
        })
    }

    /// Evaluate the centre curvature magnitude [1/m] due to the lateral-force modes.
    pub(super) fn load_curvature(&self) -> V {
        let mut curvature = V::from_f64(0.0); // [m] modal displacement weighted by squared mode number; divide by R² below
        for (i, amplitude) in self.amplitudes.iter().enumerate() {
            let n = (i + 1) as f64;
            curvature = curvature + *amplitude * V::from_f64(n * n);
        }
        curvature * self.inverse_radius * self.inverse_radius - self.parabolic_curvature
    }
}

pub struct RingCompliance<V> {
    pub(super) centre: V,                // [m/N] lateral point-force compliance
    pub(super) rotation: V,              // [rad/(N m)] work-conjugate yaw compliance
    moment_modes: [V; MOMENT_HARMONICS], // [1/N] lateral displacement per unit point couple
    inverse_radius: V,                   // [1/m] reciprocal rolling radius
    modes: [V; HARMONICS],               // [m/N] lateral displacement per unit force
    shell: Option<ShellMotion<V>>,
    rotation_follows_slope: bool,
}

struct ShellMotion<V> {
    uniform_rotation: V, // [rad/(N m)] uniform rotational compliance
    angular: [V; MOMENT_HARMONICS],
    gradient: RotationGradient<V>,
    width: Option<WidthWarp<V>>,
}

impl<V: Scalar> RingCompliance<V> {
    /// Belt on an elastic foundation for the crown-only tyres.
    pub(super) fn new(radius: V, nominal_stiffness: V, tension: V, rigidity: f64) -> Self {
        let c = V::from_f64;
        let stiffness = nominal_stiffness.max(c(1.0e-9)); // [N/m] nominal point-load lateral stiffness
        let decay = (stiffness / c(8.0 * rigidity)).cbrt(); // [1/m] beam-on-foundation spatial decay parameter
        let foundation = stiffness * decay * c(0.5); // [N/m²] distributed lateral foundation stiffness
        Self::from_foundation(radius, foundation, tension, rigidity, false)
    }

    /// Periodic Euler–Bernoulli beam with centred point force and couple.
    /// The prescribed foundation is the total lateral support per unit
    /// circumferential length, in N/m².
    pub(super) fn flexural_ring(radius: V, foundation: f64, tension: V, rigidity: f64) -> Self {
        Self::from_foundation(
            radius,
            V::from_f64(foundation),
            tension,
            rigidity,
            true,
        )
    }

    /// Point-force modal compliance on a periodic tensioned flexural ring.
    ///
    /// Governing small-deflection beam equation on x in metres:
    /// EI*d⁴y/dx⁴ - T*d²y/dx² + k_f*y = q(x), with periodic boundary conditions.
    /// k_n = n/R [1/m]; C_n = 1/(pi*R*(k_f+T*k_n²+EI*k_n⁴)) [m/N].
    /// The uniform mode is C_0 = 1/(2*pi*R*k_f).
    /// The point-moment response carries the extra k_n factor; its rotational
    /// compliance sums C_n*k_n² [rad/(N m)].
    ///
    /// radius [m], foundation [N/m²] per circumference length,
    /// tension [N], rigidity [N m²]. Nonnegative tension and a guarded
    /// radius preserve the existing regularization.
    /// See docs/nakajima_ring.md and the modal point-load tests below.
    fn from_foundation(
        radius: V,     // [m] physical radius
        foundation: V, // [N/m²] distributed lateral foundation stiffness
        tension: V,    // [N] circumferential tensile resultant
        rigidity: f64, // [N m²] belt bending rigidity
        rotation_follows_slope: bool,
    ) -> Self {
        let c = V::from_f64;
        let inverse_radius = c(1.0) / (radius * radius + c(1.0e-18)).sqrt(); // [1/m] reciprocal rolling radius
        let inverse_length = inverse_radius * c(0.5 / std::f64::consts::PI); // [1/m] inverse belt circumference
        let tension = tension.max(c(0.0)); // [N] circumferential tensile resultant
        let mut centre = inverse_length / foundation; // [m/N] lateral point-force compliance
        let mut rotation = V::ZERO; // [rad/(N m)] accumulated point-couple compliance
        let mut modes = [V::ZERO; HARMONICS]; // [m/N] point-force compliance by harmonic
        let moment_modes = std::array::from_fn(|i| {
            // [1/N] point-moment lateral displacement compliance by harmonic
            let k = c((i + 1) as f64) * inverse_radius; // [1/m] circumferential harmonic wavenumber
            let k2 = k * k; // [1/m²] squared modal wavenumber
            let compliance = // [m/N] one harmonic lateral force compliance
                c(2.0) * inverse_length / (foundation + tension * k2 + c(rigidity) * k2 * k2);
            if i < HARMONICS {
                modes[i] = compliance;
                centre = centre + compliance;
            }
            rotation = rotation + compliance * k2;
            compliance * k
        });
        Self {
            centre,
            rotation,
            moment_modes,
            inverse_radius,
            modes,
            shell: None,
            rotation_follows_slope,
        }
    }

    /// Work-conjugate translation/yaw block from the bead-constrained
    /// shell. No beam foundation or ring stiffness enters this path.
    pub(super) fn from_shell(radius: V, model: &LaminateShear, pressure: V, omega: V) -> Self {
        let c = V::from_f64;
        let inverse_radius = c(1.0) / (radius * radius + c(1.0e-18)).sqrt(); // [1/m] reciprocal rolling radius
        let coords = model // [-] normalised pressure and squared-spin coordinates
            .live
            .as_ref()
            .map(|live| live.coordinates(pressure, omega));
        let compliance =
            |reference: f64, slopes: [f64; 2], coords: [V; 2]| c(reference) * increment(coords, slopes).exp();
        let mut centre = c(model.reference.uniform_translation); // [m/N] lateral point-force compliance
        let mut rotation = c(model.reference.uniform_rotation); // [rad/(N m)] accumulated yaw compliance
        if let (Some(live), Some(coords)) = (&model.live, coords) {
            centre = compliance(
                model.reference.uniform_translation,
                live.uniform[0],
                coords,
            );
            rotation = compliance(
                model.reference.uniform_rotation,
                live.uniform[1],
                coords,
            );
        }
        let uniform_rotation = rotation; // [rad/(N m)] uniform rotational compliance
        let mut width = model.width.as_ref().map(|projection| {
            let mut warp = WidthWarp::new(projection.half_width);
            warp.lateral_mean = c(projection.modes[0][0][0]) * centre;
            warp.axial_mean = c(projection.modes[0][1][1]) * uniform_rotation;
            warp
        });
        let mut gradient = RotationGradient {
            mean: uniform_rotation,
            cosine: [V::ZERO; HARMONICS],
            sine: [V::ZERO; MOMENT_HARMONICS],
        };
        let mut modes = [V::ZERO; HARMONICS];
        let mut angular_modes = [V::ZERO; MOMENT_HARMONICS];
        let moment_modes = std::array::from_fn(|i| {
            let k = c((i + 1) as f64) * inverse_radius; // [1/m] circumferential harmonic wavenumber
            let reference = model.reference.translation[i];
            let mut translation = c(reference); // [m/N] modal lateral force compliance
            let [mut ratio, mut conditional] = model.reference.conditional[i].map(c);
            if let (Some(live), Some(coords)) = (&model.live, coords) {
                let [translation_slope, ratio_slope, conditional_slope] = live.modes[i];
                translation = compliance(reference, translation_slope, coords);
                ratio = ratio + increment(coords, ratio_slope);
                conditional = conditional * increment(coords, conditional_slope).exp();
            }
            let cross = ratio * translation;
            let angular = conditional + ratio * cross;
            if i < HARMONICS {
                modes[i] = translation;
                centre = centre + translation;
                gradient.cosine[i] = k * cross;
                if let (Some(warp), Some(projection)) = (&mut width, &model.width) {
                    let [w, psi] = projection.modes[i + 1].map(|row| row.map(c));
                    warp.lateral_cosine[i] = w[0] * translation;
                    warp.lateral_sine[i] = -(w[0] * cross + w[1] * conditional);
                    warp.axial_cosine[i] = psi[0] * cross + psi[1] * conditional;
                    warp.axial_sine[i] = psi[0] * translation;
                }
            }
            angular_modes[i] = angular;
            rotation = rotation + angular;
            gradient.sine[i] = -k * angular;
            // The reciprocal term is odd about the contact centre.
            -cross
        });
        let shell = Some(ShellMotion {
            uniform_rotation,
            angular: angular_modes,
            gradient,
            width,
        });
        Self {
            centre,
            rotation,
            moment_modes,
            inverse_radius,
            modes,
            shell,
            rotation_follows_slope: false,
        }
    }

    /// Uniform Mz couple over the chord. Apply its sinc window to the load
    /// and again to the angular readout, so dtheta remains work conjugate.
    pub(super) fn distribute_moment(&mut self, half_length: V) {
        let Some(shell) = &mut self.shell else {
            return;
        };
        let c = V::from_f64;
        let a = half_length * self.inverse_radius;
        let cos = a.cos();
        let (mut prev, mut now) = (V::ZERO, a.sin());
        self.rotation = shell.uniform_rotation;
        for i in 0..MOMENT_HARMONICS {
            let z = c((i + 1) as f64) * a;
            let w = if z.abs() < c(1.0e-3) {
                let z2 = z * z;
                V::ONE - z2 * (c(1.0 / 6.0) - z2 * c(1.0 / 120.0))
            } else {
                now / z
            };
            self.rotation = self.rotation + w * w * shell.angular[i];
            self.moment_modes[i] = self.moment_modes[i] * w;
            shell.gradient.sine[i] = shell.gradient.sine[i] * w;
            if let Some(warp) = &mut shell.width {
                if i < HARMONICS {
                    warp.lateral_sine[i] = warp.lateral_sine[i] * w;
                    warp.axial_cosine[i] = warp.axial_cosine[i] * w;
                }
            }
            (prev, now) = (now, (cos + cos) * now - prev);
        }
    }

    /// Superpose the lateral-force and yaw-moment responses of the prepared belt.
    pub(super) fn deflect(&self, force: V, moment: V) -> FourierBending<V> {
        let yaw = self.moment_modes.map(|gain| gain * moment); // [m] yaw-induced sine displacement amplitudes
        let amplitudes = self.modes.map(|compliance| compliance * force); // [m] lateral force cosine displacement amplitudes
        let rotation_gradient = if self.rotation_follows_slope {
            let curvature_mode = |i, displacement: V| {
                let k = V::from_f64((i + 1) as f64) * self.inverse_radius; // [1/m] circumferential harmonic wavenumber
                -k * k * displacement
            };
            Some(RotationGradient {
                mean: V::ZERO,
                cosine: std::array::from_fn(|i| curvature_mode(i, amplitudes[i])),
                sine: std::array::from_fn(|i| curvature_mode(i, yaw[i])),
            })
        } else {
            self.shell.as_ref().map(|shell| RotationGradient {
                mean: shell.gradient.mean * moment,
                cosine: shell.gradient.cosine.map(|gain| gain * force),
                sine: shell.gradient.sine.map(|gain| gain * moment),
            })
        };
        FourierBending {
            parabolic_curvature: V::ZERO,
            inverse_radius: self.inverse_radius,
            yaw,
            amplitudes,
            width: self
                .shell
                .as_ref()
                .and_then(|shell| shell.width)
                .map(|warp| WidthWarp {
                    half_width: warp.half_width,
                    lateral_mean: warp.lateral_mean * force,
                    axial_mean: warp.axial_mean * moment,
                    lateral_cosine: warp.lateral_cosine.map(|gain| gain * force),
                    lateral_sine: warp.lateral_sine.map(|gain| gain * moment),
                    axial_cosine: warp.axial_cosine.map(|gain| gain * moment),
                    axial_sine: warp.axial_sine.map(|gain| gain * force),
                }),
            rotation_gradient,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        bus::Corner,
        pneumos::{contact_patch::belt_shear_compliance, CornerSetup, NaturalConstruction},
    };
    use fabrica::ConfigurationParser;

    /// Regression check: flexural ring matches the point loads and the midspan rotation.
    #[test]
    fn flexural_ring_matches_the_point_loads_and_the_midspan_rotation() {
        let radius = 0.35_f64;
        let foundation = 90_000.0;
        let tension = 16_500.0;
        let rigidity = 4_600.0;
        let ring = RingCompliance::flexural_ring(radius, foundation, tension, rigidity);
        let length = std::f64::consts::TAU * radius;
        let mut translation = 1.0 / (length * foundation);
        let mut yaw = 0.0;
        for n in 1..=4096 {
            let k = f64::from(n) / radius;
            let compliance = 2.0 / (length * (foundation + tension * k * k + rigidity * k.powi(4)));
            translation += compliance;
            yaw += compliance * k * k;
        }
        assert!((ring.centre / translation - 1.0).abs() < 2.0e-5);
        assert!((ring.rotation / yaw - 1.0).abs() < 0.015);

        let (force, moment) = (1600.0, 120.0);
        let fy = ring.deflect(force, 0.0);
        let mz = ring.deflect(0.0, moment);
        let combined = ring.deflect(force, moment);
        let x = 0.075;
        assert!(fy.offset(x) < 0.0);
        assert!(mz.offset(x) > 0.0);
        assert!((fy.offset(x) - fy.offset(-x)).abs() < 1.0e-13);
        assert!((mz.offset(x) + mz.offset(-x)).abs() < 1.0e-13);
        assert!((combined.slope(0.0) - moment * ring.rotation).abs() < 1.0e-13);
        for x in [-0.10, -0.04, 0.0, 0.03, 0.095] {
            assert!((combined.rotation_at(x) - combined.slope(x)).abs() < 1.0e-13);
            assert!((combined.offset(x) - fy.offset(x) - mz.offset(x)).abs() < 1.0e-13);
        }
    }

    /// Regression check: full shell uses the modal translation and work conjugate yaw.
    #[test]
    fn full_shell_uses_the_modal_translation_and_work_conjugate_yaw() {
        let radius = 0.35;
        let response: Vec<_> = (0..=MOMENT_HARMONICS)
            .map(|i| {
                let scale = 1.0 / (i + 1).pow(2) as f64;
                [1e-6 * scale, 0.5e-6 * scale, 8e-6 * scale]
            })
            .collect();
        let model = LaminateShear {
            reference: ShearCoefficients::from_shell(&response),
            live: None,
            width: None,
            longitudinal: None,
        };
        let mut belt = RingCompliance::from_shell(radius, &model, 172_000.0, 0.0);
        let translation: f64 = response[..=HARMONICS].iter().map(|v| v[0]).sum();
        let point_rotation: f64 = response.iter().map(|v| v[2]).sum();
        assert!((belt.centre / translation - 1.0).abs() < 1e-13);
        assert!((belt.rotation / point_rotation - 1.0).abs() < 1e-13);

        let half_length = 0.08;
        belt.distribute_moment(half_length);
        let loaded = belt.deflect(1200.0, 0.0015 / belt.rotation);
        let average = (0..512)
            .map(|i| {
                let x = half_length * ((i as f64 + 0.5) / 256.0 - 1.0);
                loaded.rotation_at(x)
            })
            .sum::<f64>()
            / 512.0;
        assert!(belt.rotation < point_rotation);
        assert!((average / 0.0015 - 1.0).abs() < 2e-6);
    }

    /// Regression check: live shear tracks an independently linearized rolling shell.
    #[test]
    fn live_shear_tracks_an_independently_linearized_rolling_shell() {
        let parser = ConfigurationParser::from_json(include_str!(
            "../../../examples/natural_tyre_setup.json"
        ))
        .unwrap();
        let setup = CornerSetup {
            parser: &parser,
            corner: Corner::FrontLeft,
        };
        let construction = NaturalConstruction::from_setup(&setup, 0.003);
        let p = 172_368.932_329_2;
        let pressure_step = 0.2 * p;
        let radius = construction.solve(p).unwrap().radius;
        let omega_step = 200.0 / (3.6 * radius);
        let coefficients = |pressure, omega| {
            let section = construction
                .solve_at_spin(pressure, omega)
                .unwrap();
            let meridian = construction
                .contact_meridian_at_spin(&section, omega)
                .unwrap();
            ShearCoefficients::from_shell(
                &belt_shear_compliance(
                    &meridian,
                    pressure,
                    section.shoulder_index,
                    MOMENT_HARMONICS,
                    0,
                    0,
                )
                .unwrap()
                .primary,
            )
        };
        let reference = coefficients(p, 0.0);
        let lo = coefficients(p - pressure_step, 0.0);
        let hi = coefficients(p + pressure_step, 0.0);
        let spin = coefficients(p, omega_step);
        let live = LiveShear::new(
            p,
            pressure_step,
            omega_step * omega_step,
            &reference,
            &lo,
            &hi,
            &spin,
        );
        for pressure_factor in [0.9, 1.1] {
            let pressure = p * pressure_factor;
            let omega = 160.0 / (3.6 * radius);
            let sample = coefficients(pressure, omega);
            let coords = live.coordinates(pressure, omega);
            let metric = |coefficients: &ShearCoefficients| {
                coefficients.uniform_rotation
                    + coefficients
                        .conditional
                        .iter()
                        .map(|v| v[1])
                        .sum::<f64>()
            };
            let target = metric(&sample);
            let old = metric(&reference);
            let updated = reference.uniform_rotation * increment(coords, live.uniform[1]).exp()
                + (0..MOMENT_HARMONICS)
                    .map(|n| reference.conditional[n][1] * increment(coords, live.modes[n][2]).exp())
                    .sum::<f64>();
            let frozen_error = (old / target - 1.0).abs();
            let live_error = (updated / target - 1.0).abs();
            println!(
                "fresh shell at {:.1} psi, 160 km/h: frozen={frozen_error:.6}, live={live_error:.6}",
                pressure / 6894.757293168
            );
            assert!(live_error < 0.01 && live_error < frozen_error);
        }
    }
}
