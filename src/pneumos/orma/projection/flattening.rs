//! Normal-load-induced tangential shell flattening.
//!
//! Maps actual normal rib loads [N] to radial, lateral and circumferential modal displacements
//! [m] using the reference shell tangent. The rolling material displacement and its
//! dimensionless spatial strain supply the x/y brush kinematics, separate from shear-induced
//! belt motion and spin slip.
//!
//! Normal-load induced transport of the tread material through the footprint.
//! The linear tangent is the same prestressed shell used by pressure projection.

use super::{Block, Strip, MODES};
use crate::pneumos::orma::{ContactPassage, LongitudinalPressure};
use prodeodiff::Scalar;

/// Width of the condensed normal-load influence matrix [-].
const BANDS: usize = 8;
/// Pressure integration cells per rib [-]; independent of brush discretisation.
const PRESSURE_CELLS: usize = 12;

/// Reference-pressure compliance from band normal load to shell displacement.
pub(crate) struct ShellFlattening {
    /// [m/N] radial, axial and circumferential modal compliance.
    blocks: Vec<Vec<Block>>,
    enabled: [bool; 2],
}

/// Modal displacement of a material rib in the loaded shell.
/// Band displacements from the normal-loaded (zero shear-roll) shell [m].
pub(crate) struct FlatteningField<V> {
    response: Vec<Vec<[V; 3]>>,
    radius: V,      // [m] physical radius
    half_width: V,  // [m] lateral half-width
    crown: [V; 3],  // [m] even crown drop coefficients
    camber: [V; 2], // [rad] wheel camber in the tyre frame
}

pub(crate) struct FlatteningProfile<V> {
    modes: Vec<[V; 3]>, // [m] cosine radial/axial and negative-sine hoop
    radius: V,          // [m] unloaded centre radius
    local_radius: V,    // [m] unloaded rib radius
    sin_camber: V,      // [-] sine of wheel camber
    cos_camber: V,      // [-] cosine of wheel camber
    enabled: [bool; 2],
}

impl ShellFlattening {
    /// Condense the existing strip blocks into equal-width material bands.
    /// C_band = W C_strip W^T [m/N], with unit-sum area overlap weights W.
    pub(super) fn new(
        strips: &[Strip],
        kernels: &[[Block; MODES + 1]],
        modes: usize,    // [m] radial, lateral and circumferential modal displacement amplitudes
        half_width: f64, // [m] lateral half-width
        enabled: [bool; 2],
    ) -> Self {
        let width = 2.0 * half_width / BANDS as f64; // [m] width of each condensed material band
        let weights: Vec<Vec<f64>> = (0..BANDS) // [-] unit-sum material-strip weights for each condensed band
            .map(|i| {
                let left = -half_width + i as f64 * width;
                let right = left + width;
                let mut w: Vec<_> = strips
                    .iter()
                    .map(|s| (right.min(s.right) - left.max(s.left)).max(0.0))
                    .collect();
                let sum: f64 = w.iter().sum();
                assert!(sum > 0.0, "empty shell flattening band");
                w.iter_mut().for_each(|v| *v /= sum);
                w
            })
            .collect();
        let mut blocks = vec![vec![[[0.0; 3]; 3]; modes + 1]; BANDS * BANDS]; // [m/N] condensed shell influence matrices
        for i in 0..BANDS {
            for j in 0..BANDS {
                for (s, wi) in weights[i]
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| **w > 0.0)
                {
                    for (t, wj) in weights[j]
                        .iter()
                        .enumerate()
                        .filter(|(_, w)| **w > 0.0)
                    {
                        for n in 0..=modes {
                            for a in 0..3 {
                                for b in 0..3 {
                                    blocks[i * BANDS + j][n][a][b] +=
                                        wi * wj * kernels[s * strips.len() + t][n][a][b];
                                }
                            }
                        }
                    }
                }
            }
        }
        Self { blocks, enabled }
    }

    /// Average the piecewise-linear material-band basis over one finite rib.
    ///
    /// The basis is extended constantly beyond the outer band centres.
    /// A moving rib therefore preserves total normal load and has a
    /// continuous first derivative when either rib edge crosses a band.
    /// The same weights distribute force [N] and recover displacement [m],
    /// preserving reciprocity of the condensed compliance.
    fn bands<V: Scalar>(&self, y: V, width: V, live_half_width: V) -> [V; BANDS] {
        let c = V::from_f64;
        let scale = c(BANDS as f64 * 0.5) / live_half_width; // [1/m] conversion from metres to material-band coordinates
        let centre = y * scale + c((BANDS - 1) as f64 * 0.5); // [-] rib centre in the material-band coordinate
        let span = (width * scale).max(c(1.0e-9)); // [-] normalised rib span in band coordinates
        let left = centre - c(0.5) * span; // [-] left rim of rib in band coordinates
        let right = centre + c(0.5) * span; // [-] right rim of rib in band coordinates
                                            // Primitive of clamp(t, 0, 1), dimensionless. It is C1 at
                                            // both ends of each linear interpolation ramp.
        let primitive = |t: V| {
            if t <= V::ZERO {
                V::ZERO
            } else if t >= V::ONE {
                t - c(0.5)
            } else {
                c(0.5) * t * t
            }
        };
        let mut previous = V::ONE;
        std::array::from_fn(|i| {
            let next = if i + 1 == BANDS {
                V::ZERO
            } else {
                (primitive(right - c(i as f64)) - primitive(left - c(i as f64))) / span
            };
            let weight = previous - next;
            previous = next;
            weight
        })
    }

    /// Resolve the actual rib pressure into normal-load harmonics [N],
    /// then apply the reference tangent to recover displacements [m].
    /// Positive road normal projects onto (-cos(gamma) cos(phi),
    /// sin(gamma), +cos(gamma) sin(phi)); the hoop basis is -sin(n phi).
    pub(crate) fn field<V: Scalar>(
        &self,
        passage: &ContactPassage<V>,
        pressure: &LongitudinalPressure,
        radius: V,      // [m] physical radius
        half_width: V,  // [m] lateral half-width
        crown: [V; 3],  // [m] even crown drop coefficients
        camber: [V; 2], // [rad] wheel camber in the tyre frame
    ) -> FlatteningField<V> {
        let c = V::from_f64;
        let modes = self.blocks[0].len(); // [-] number of retained shell modes including the uniform mode
        let [sg, cg] = camber;
        let mut loads = vec![vec![[V::ZERO; 3]; modes]; BANDS]; // [N] normal force projected into band/harmonic channels
        for (i, rib) in passage.ribs.iter().enumerate() {
            if rib.length <= V::ZERO || rib.normal_force <= V::ZERO {
                continue;
            }
            let step = rib.length / c(PRESSURE_CELLS as f64); // [m] length of a pressure integration cell
            let mut weights = [V::ZERO; PRESSURE_CELLS]; // [Pa] cell-averaged pressures before force normalization
            for (k, weight) in weights.iter_mut().enumerate() {
                let lo = c(2.0 * k as f64 / PRESSURE_CELLS as f64 - 1.0); // [-] normalized left pressure-cell edge
                let hi = lo + c(2.0 / PRESSURE_CELLS as f64); // [-] normalized right pressure-cell edge
                let x = (lo + hi) * rib.length * c(0.25); // [m] rolling-direction sample coordinate
                *weight = passage
                    .resolved_node_pressure(i, x, step)
                    .unwrap_or_else(|| rib.mean_contact_pressure() * pressure.average_between(lo, hi));
            }
            let total = weights.iter().fold(V::ZERO, |a, b| a + *b); // [Pa] sum of cell-average pressures for force normalization
            if total <= V::ZERO {
                continue;
            }
            let mut drive = vec![[V::ZERO; 3]; modes]; // [N] rib load in radial, lateral and circumferential harmonic channels
            for (k, weight) in weights.iter().enumerate() {
                let x = (c(k as f64 + 0.5) - c(PRESSURE_CELLS as f64 * 0.5)) * step; // [m] rolling-direction sample coordinate
                let phi = x / radius; // [rad] azimuthal angle
                let (s, q) = (phi.sin(), phi.cos());
                let force = rib.normal_force * *weight / total; // [N] normal force carried by the pressure integration cell
                let (mut sn, mut cn) = (V::ZERO, V::ONE); // [-] sine/cosine recurrence
                for value in &mut drive {
                    value[0] = value[0] - force * cg * q * cn;
                    value[1] = value[1] + force * sg * cn;
                    value[2] = value[2] - force * cg * s * sn;
                    (sn, cn) = (sn * q + cn * s, cn * q - sn * s);
                }
            }
            for (band, weight) in self
                .bands(rib.center, rib.width, half_width)
                .into_iter()
                .enumerate()
            {
                if weight == V::ZERO {
                    continue;
                }
                for (target, source) in loads[band].iter_mut().zip(&drive) {
                    for k in 0..3 {
                        target[k] = target[k] + weight * source[k];
                    }
                }
            }
        }
        let mut response = vec![vec![[V::ZERO; 3]; modes]; BANDS]; // [m] modal displacement recovered by applying shell compliance to load
        for (i, result) in response.iter_mut().enumerate() {
            for (j, load) in loads.iter().enumerate() {
                for (n, coeff) in result.iter_mut().enumerate() {
                    let block = &self.blocks[i * BANDS + j][n]; // [m/N] one condensed shell compliance block
                    for a in 0..3 {
                        for b in 0..3 {
                            coeff[a] = coeff[a] + c(block[a][b]) * load[n][b];
                        }
                    }
                }
            }
        }
        FlatteningField {
            response,
            radius,
            half_width,
            crown,
            camber,
        }
    }

    /// Sample the normal-load response at the final rolling passage ribs.
    /// Shear-induced roll can redistribute the final brush pressure, but does
    /// not feed back into the normal-load shell compliance reconstruction.
    pub(crate) fn profiles<V: Scalar>(
        &self,
        field: FlatteningField<V>,
        passage: &ContactPassage<V>,
    ) -> Vec<FlatteningProfile<V>> {
        let FlatteningField {
            response,
            radius,
            half_width,
            crown,
            camber: [sg, cg],
        } = field;
        passage
            .ribs
            .iter()
            .map(|rib| {
                let weights = self.bands(rib.center, rib.width, half_width); // [-] material-band weights for this final brush rib
                let mut modes = vec![[V::ZERO; 3]; response[0].len()]; // [m] reconstructed radial, lateral and hoop modal amplitudes
                for (weight, band) in weights.into_iter().zip(&response) {
                    if weight == V::ZERO {
                        continue;
                    }
                    for (target, source) in modes.iter_mut().zip(band) {
                        for k in 0..3 {
                            target[k] = target[k] + weight * source[k];
                        }
                    }
                }
                FlatteningProfile {
                    modes,
                    radius,
                    local_radius: local_radius(radius, half_width, crown, rib.center),
                    sin_camber: sg,
                    cos_camber: cg,
                    enabled: self.enabled,
                }
            })
            .collect()
    }
}

/// Return the unloaded radius [m] at the material rib's lateral coordinate.
fn local_radius<V: Scalar>(radius: V, half_width: V, crown: [V; 3], y: V) -> V {
    let u = y / half_width;
    let u2 = u * u; // [-] squared normalized lateral coordinate
    radius - u2 * (crown[0] + u2 * (crown[1] + u2 * crown[2]))
}

impl<V: Scalar> FlatteningProfile<V> {
    /// Normal-load-only tangential displacement [m], with the unloaded
    /// crown differential-rolling term (R_rib - R) x/R removed.
    /// The lateral correction already excludes unloaded spin-slip geometry.
    pub(crate) fn normal_load_position(&self, x: V) -> [V; 2] {
        let mut position = self.position(x); // [m] longitudinal and lateral material-to-road transport
        if self.enabled[0] {
            position[0] = position[0] - (self.local_radius - self.radius) * (x / self.radius);
        }
        position
    }

    /// Material-to-road tangential position correction [m].
    /// phi=x/R; w=sum(w_n cos n phi), v=sum(v_n cos n phi),
    /// u=-sum(u_n sin n phi).
    /// The longitudinal road transport follows the material hoop strain
    /// epsilon_theta=(w+du/dphi)/R_rib [-]. On a flat road, the
    /// incremental material arc length projects along the rolling axis:
    /// D_x=(R_rib-R)*phi + integral_0^phi w(t) dt + u(phi) [m].
    /// This retains the unloaded radius and crown differential rolling,
    /// without the geometric residual of projecting an only approximately
    /// flattened linear shell onto the road.
    /// D_y=cos(gamma)*v+sin(gamma)*(w cos(phi)-u sin(phi)) [m].
    /// The unloaded lateral camber geometry is excluded: Tiber already
    /// accounts for spin slip. The common unloaded R remains unchanged.
    /// This is a linear reference-tangent reconstruction on Orma's existing
    /// footprint, not a nonlinear re-solve of the loaded shell.
    pub(crate) fn position(&self, x: V) -> [V; 2] {
        let phi = x / self.radius; // [rad] azimuthal angle
        let (s, c) = (phi.sin(), phi.cos());
        let (mut sn, mut cn) = (V::ZERO, V::ONE); // [-] sine/cosine recurrence // sn [-] sine of harmonic phase; cn [-] cosine of harmonic phase
        let (mut w, mut v, mut u) = (V::ZERO, V::ZERO, V::ZERO); // [m] radial, lateral, hoop displacement // w [m] radial shell displacement; v [m] lateral shell displacement; u [m] circumferential shell displacement
        let mut integrated_radial = V::ZERO; // [m] integral of radial displacement over azimuth
        for (n, q) in self.modes.iter().enumerate() {
            integrated_radial = integrated_radial
                + if n == 0 {
                    q[0] * phi
                } else {
                    q[0] * sn / V::from_f64(n as f64)
                };
            w = w + q[0] * cn;
            v = v + q[1] * cn;
            u = u - q[2] * sn;
            (sn, cn) = (sn * c + cn * s, cn * c - sn * s);
        }
        [
            if self.enabled[0] {
                (self.local_radius - self.radius) * phi + integrated_radial + u
            } else {
                V::ZERO
            },
            if self.enabled[1] {
                self.cos_camber * v + self.sin_camber * (w * c - u * s)
            } else {
                V::ZERO
            },
        ]
    }
}
