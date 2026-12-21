//! Normal-load induced transport of the tread material through the footprint.
//! The linear tangent is the same prestressed shell used by pressure projection.
use super::{Block, Strip, MODES};
use crate::tyre::orma::{ContactPassage, LongitudinalPressure};
use prodeodiff::Scalar;

/// Width of the condensed normal-load influence matrix [-].
const BANDS: usize = 8;
/// Pressure integration cells per rib [-]; independent of brush discretisation.
const PRESSURE_CELLS: usize = 12;

/// Reference-pressure compliance from band normal load to shell displacement.
pub(crate) struct ShellFlattening {
    /// [m/N] radial, axial and circumferential modal compliance.
    blocks: Vec<Vec<Block>>,
    half_width: f64, // [m]
    enabled: [bool; 2],
}

/// Modal displacement of a material rib in the loaded shell.
/// Band displacements from the normal-loaded (zero shear-roll) shell [m].
pub(crate) struct FlatteningField<V> {
    response: Vec<Vec<[V; 3]>>,
    radius: V,
    half_width: V,
    crown: [V; 3],
    camber: [V; 2],
}

pub(crate) struct FlatteningProfile<V> {
    modes: Vec<[V; 3]>, // [m] cosine radial/axial and negative-sine hoop
    radius: V,          // [m] unloaded centre radius
    local_radius: V,    // [m] unloaded rib radius
    sin_camber: V,
    cos_camber: V,
    enabled: [bool; 2],
}

impl ShellFlattening {
    /// Condense the existing strip blocks into equal-width material bands.
    /// C_band = W C_strip W^T [m/N], with unit-sum area overlap weights W.
    pub(super) fn new(
        strips: &[Strip],
        kernels: &[[Block; MODES + 1]],
        modes: usize,
        half_width: f64,
        enabled: [bool; 2],
    ) -> Self {
        let width = 2.0 * half_width / BANDS as f64;
        let weights: Vec<Vec<f64>> = (0..BANDS)
            .map(|i| {
                let left = -half_width + i as f64 * width;
                let right = left + width;
                let mut w: Vec<_> = strips.iter()
                    .map(|s| (right.min(s.right) - left.max(s.left)).max(0.0))
                    .collect();
                let sum: f64 = w.iter().sum();
                assert!(sum > 0.0, "empty shell flattening band");
                w.iter_mut().for_each(|v| *v /= sum);
                w
            }).collect();
        let mut blocks = vec![vec![[[0.0; 3]; 3]; modes + 1]; BANDS * BANDS];
        for i in 0..BANDS {
            for j in 0..BANDS {
                for (s, wi) in weights[i].iter().enumerate().filter(|(_, w)| **w > 0.0) {
                    for (t, wj) in weights[j].iter().enumerate().filter(|(_, w)| **w > 0.0) {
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
        Self { blocks, half_width, enabled }
    }

    /// Linear interpolation of a material coordinate between band centres.
    /// The same weights distribute load and sample displacement (reciprocity).
    fn bands<V: Scalar>(&self, y: V, live_half_width: V) -> [(usize, V); 2] {
        let reference_y = y / live_half_width * V::from_f64(self.half_width);
        let index = ((reference_y / V::from_f64(self.half_width) + V::ONE)
            * V::from_f64(BANDS as f64 * 0.5) - V::from_f64(0.5))
            .max(V::ZERO).min(V::from_f64((BANDS - 1) as f64));
        let lo = (index.to_f64() as usize).min(BANDS - 2);
        let fraction = index - V::from_f64(lo as f64);
        [(lo, V::ONE - fraction), (lo + 1, fraction)]
    }

    /// Resolve the actual rib pressure into normal-load harmonics [N],
    /// then apply the reference tangent to recover displacements [m].
    /// Positive road normal projects onto (-cos(gamma) cos(phi),
    /// sin(gamma), +cos(gamma) sin(phi)); the hoop basis is -sin(n phi).
    pub(crate) fn field<V: Scalar>(
        &self,
        passage: &ContactPassage<V>,
        pressure: &LongitudinalPressure,
        radius: V,
        half_width: V,
        crown: [V; 3],
        camber: [V; 2],
    ) -> FlatteningField<V> {
        let c = V::from_f64;
        let modes = self.blocks[0].len();
        let [sg, cg] = camber;
        let mut loads = vec![vec![[V::ZERO; 3]; modes]; BANDS];
        for (i, rib) in passage.ribs.iter().enumerate() {
            if rib.length <= V::ZERO || rib.normal_force <= V::ZERO { continue; }
            let step = rib.length / c(PRESSURE_CELLS as f64);
            let mut weights = [V::ZERO; PRESSURE_CELLS];
            for (k, weight) in weights.iter_mut().enumerate() {
                let lo = c(2.0 * k as f64 / PRESSURE_CELLS as f64 - 1.0);
                let hi = lo + c(2.0 / PRESSURE_CELLS as f64);
                let x = (lo + hi) * rib.length * c(0.25);
                *weight = passage.resolved_node_pressure(i, x, step)
                    .unwrap_or_else(|| rib.mean_contact_pressure() * pressure.average_between(lo, hi));
            }
            let total = weights.iter().fold(V::ZERO, |a, b| a + *b);
            if total <= V::ZERO { continue; }
            let mut drive = vec![[V::ZERO; 3]; modes];
            for (k, weight) in weights.iter().enumerate() {
                let x = (c(k as f64 + 0.5) - c(PRESSURE_CELLS as f64 * 0.5)) * step;
                let phi = x / radius;
                let (s, q) = (phi.sin(), phi.cos());
                let force = rib.normal_force * *weight / total;
                let (mut sn, mut cn) = (V::ZERO, V::ONE);
                for value in &mut drive {
                    value[0] = value[0] - force * cg * q * cn;
                    value[1] = value[1] + force * sg * cn;
                    value[2] = value[2] - force * cg * s * sn;
                    (sn, cn) = (sn * q + cn * s, cn * q - sn * s);
                }
            }
            for (band, weight) in self.bands(rib.center, half_width) {
                for (target, source) in loads[band].iter_mut().zip(&drive) {
                    for k in 0..3 { target[k] = target[k] + weight * source[k]; }
                }
            }
        }
        let mut response = vec![vec![[V::ZERO; 3]; modes]; BANDS];
        for (i, result) in response.iter_mut().enumerate() {
            for (j, load) in loads.iter().enumerate() {
                for (n, coeff) in result.iter_mut().enumerate() {
                    let block = &self.blocks[i * BANDS + j][n];
                    for a in 0..3 {
                        for b in 0..3 { coeff[a] = coeff[a] + c(block[a][b]) * load[n][b]; }
                    }
                }
            }
        }
        FlatteningField { response, radius, half_width, crown, camber }
    }

    /// Sample the normal-load response at the final rolling passage ribs.
    /// Shear-induced roll can redistribute the final brush pressure, but does
    /// not feed back into the normal-load shell compliance reconstruction.
    pub(crate) fn profiles<V: Scalar>(
        &self, field: FlatteningField<V>, passage: &ContactPassage<V>,
    ) -> Vec<FlatteningProfile<V>> {
        let FlatteningField { response, radius, half_width, crown, camber: [sg, cg] } = field;
        passage.ribs.iter().map(|rib| {
            let [(i, wi), (j, wj)] = self.bands(rib.center, half_width);
            let modes = response[i].iter().zip(&response[j])
                .map(|(a, b)| std::array::from_fn(|k| wi * a[k] + wj * b[k]))
                .collect();
            FlatteningProfile {
                modes, radius, local_radius: local_radius(radius, half_width, crown, rib.center),
                sin_camber: sg, cos_camber: cg, enabled: self.enabled,
            }
        }).collect()
    }
}

fn local_radius<V: Scalar>(radius: V, half_width: V, crown: [V; 3], y: V) -> V {
    let u = y / half_width;
    let u2 = u * u;
    radius - u2 * (crown[0] + u2 * (crown[1] + u2 * crown[2]))
}

impl<V: Scalar> FlatteningProfile<V> {
    /// Material-to-road tangential position correction [m].
    /// phi=x/R; w=sum(w_n cos n phi), v=sum(v_n cos n phi),
    /// u=-sum(u_n sin n phi).
    /// D_x=(R_rib+w)sin(phi)+u cos(phi)-R phi.
    /// D_y=cos(gamma)*v+sin(gamma)*(w cos(phi)-u sin(phi)).
    /// The unloaded lateral camber geometry is excluded: Tiber already
    /// accounts for spin slip. The common unloaded R remains unchanged.
    /// This is a linear reference-tangent reconstruction on Orma's existing
    /// footprint, not a nonlinear re-solve of the loaded shell.
    pub(crate) fn position(&self, x: V) -> [V; 2] {
        let phi = x / self.radius;
        let (s, c) = (phi.sin(), phi.cos());
        let (mut sn, mut cn) = (V::ZERO, V::ONE);
        let (mut w, mut v, mut u) = (V::ZERO, V::ZERO, V::ZERO);
        for q in &self.modes {
            w = w + q[0] * cn;
            v = v + q[1] * cn;
            u = u - q[2] * sn;
            (sn, cn) = (sn * c + cn * s, cn * c - sn * s);
        }
        [
            if self.enabled[0] { (self.local_radius + w) * s + u * c - x } else { V::ZERO },
            if self.enabled[1] { self.cos_camber * v + self.sin_camber * (w * c - u * s) } else { V::ZERO },
        ]
    }
}
