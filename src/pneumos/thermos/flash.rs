//! Transient tread flash temperature during a contact passage.
//!
//! Evaluates the half-space diffusion response to local heat flux [W/m²] at elapsed time [s]
//! and depth [m]. The returned temperature rise [K] affects the local compound law.

use crate::pneumos::inline_buffer::InlineBuffer;
use crate::pneumos::stria::INLINE_PANELS;
use prodeodiff::Scalar;

// Positive exponential fit to the older panel weights sqrt(j+1) - sqrt(j),
// j >= 1, as sum(weight * pole^(j-1)). The newest panel is integrated exactly.
// The relative error of the older weights is below 0.36% through 10,000 panels.
const MODES: [(f64, f64); 8] = [
    (0.9999537336985364, 0.007801647841646588),
    (0.999519002435333, 0.009684438932792952),
    (0.9981293324323079, 0.01512744986059108),
    (0.9937431162504693, 0.02639222220466722),
    (0.9796198595001668, 0.04657598617989946),
    (0.9344088096094659, 0.07998138570522111),
    (0.7913623860306077, 0.1235375390434015),
    (0.4013892039777207, 0.1046925036247771),
];

// Unit-width surface weights sqrt(lag + 1) - sqrt(lag), rounded to f64.
const UNIFORM_WEIGHTS: [f64; INLINE_PANELS] = [
    1.0,
    0.41421356237309515,
    0.31783724519578205,
    0.2679491924311228,
    0.2360679774997898,
    0.21342176528338808,
    0.19626156828141283,
    0.18267581368159957,
    0.1715728752538097,
    0.16227766016837952,
    0.1543471301870203,
    0.14747682478235458,
    0.14144966032623474,
    0.1361061113099522,
    0.1313259594334757,
    0.12701665379258298,
];

#[derive(Debug, Clone, Copy)]
pub(crate) struct ContactFlash {
    heat_response: f64,  // [K m² s½/J] surface heat-kernel gain including tyre partition
    diffusion_time: f64, // [s] characteristic diffusion time depth²/(4 diffusivity)
    pub(crate) grip_feedback: bool, // [-] include flash rise in local friction
}

impl ContactFlash {
    /// Initialise the half-space flash model with thermal effusivity and tyre heat-partition
    /// fraction.
    pub(super) fn new(effusivity: f64, fraction_to_tyre: f64, grip_feedback: bool) -> Self {
        Self {
            heat_response: 2.0 * fraction_to_tyre / (std::f64::consts::PI.sqrt() * effusivity),
            diffusion_time: 0.0,
            grip_feedback,
        }
    }

    /// Configure flash temperature evaluation at depth [m] with diffusivity [m²/s].
    pub(super) fn at_depth(mut self, depth: f64, diffusivity: f64) -> Self {
        self.diffusion_time = depth * depth / (4.0 * diffusivity);
        self
    }

    /// Return whether this flash configuration supports variable passage panel times.
    pub(crate) fn supports_variable_panels(self) -> bool {
        self.diffusion_time == 0.0
    }

    /// Exact convolution for a short nonuniform surface passage. Edges are
    /// fractions of the total transit time, in the direction of rolling.
    pub(crate) fn start_variable<V: Scalar>(
        self,
        total_time: V, // [s] total material transit time
        edges: impl IntoIterator<Item = V>,
        uniform_split: Option<usize>,
        retain_zero_flux: bool,
    ) -> FlashPassage<V> {
        debug_assert!(self.supports_variable_panels());
        let mut history_edges = InlineBuffer::new(V::ZERO);
        history_edges.extend(edges);
        let uniform_zones = uniform_split.map(|split| {
            let count = history_edges.len() - 1;
            debug_assert!(0 < split && split < count && count <= INLINE_PANELS);
            let boundary = history_edges[split];
            UniformZones {
                split,
                root_step: [
                    ((boundary - history_edges[0]) / V::from_f64(split as f64)).sqrt(),
                    ((history_edges[count] - boundary) / V::from_f64((count - split) as f64)).sqrt(),
                ],
            }
        });
        FlashPassage {
            history: FlashHistory::VariableSurface {
                scale: V::from_f64(self.heat_response) * total_time.sqrt(),
                edges: history_edges,
                fluxes: InlineBuffer::new((0, V::ZERO)),
                index: 0,
                uniform_zones,
                retain_zero_flux,
            },
            rise: V::ZERO,
        }
    }

    /// Initialise flash history for a uniform passage time step [s] and panel count.
    pub(crate) fn start<V: Scalar>(self, panel_time: V, panels: usize) -> FlashPassage<V> {
        let scale = V::from_f64(self.heat_response) * panel_time.sqrt();
        let history = if self.diffusion_time == 0.0 {
            FlashHistory::Surface {
                scale,
                newest: V::ZERO,
                memory: [V::ZERO; MODES.len()],
            }
        } else {
            let diffusion_age = V::from_f64(self.diffusion_time) / panel_time; // [-] dimensionless heat diffusion age
            let weights = (0..panels)
                .map(|lag| scale * depth_weight(lag, diffusion_age))
                .collect();
            FlashHistory::Depth {
                weights,
                fluxes: Vec::with_capacity(panels),
            }
        };
        FlashPassage {
            history,
            rise: V::ZERO,
        }
    }
}

// Substituting r = sqrt(age / panel_time) removes the surface singularity.
// The dimensionless panel weight becomes the integral of exp(-diffusion_age / r²)
// from sqrt(lag) to sqrt(lag+1). Use more quadrature points in the newest panel,
// where a shallow probe has the most rapidly varying response near r = 0.
/// Evaluate the dimensionless integrated diffusion weight at the requested lag and depth.
fn depth_weight<V: Scalar>(lag: usize, diffusion_age: V) -> V {
    const GAUSS_4: [(f64, f64); 2] = [
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    ];
    const GAUSS_12: [(f64, f64); 6] = [
        (0.125_233_408_511_468_9, 0.249_147_045_813_402_8),
        (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
        (0.587_317_954_286_617_5, 0.203_167_426_723_065_9),
        (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
        (0.904_117_256_370_474_9, 0.106_939_325_995_318_4),
        (0.981_560_634_246_719_2, 0.047_175_336_386_511_8),
    ];
    let lo = (lag as f64).sqrt();
    let hi = ((lag + 1) as f64).sqrt();
    let mid = 0.5 * (hi + lo);
    let half = 0.5 / (hi + lo);
    let points: &[(f64, f64)] = if lag == 0 { &GAUSS_12 } else { &GAUSS_4 };
    let sum = points
        .iter()
        .fold(V::ZERO, |sum, &(node, weight)| {
            let left = mid - half * node;
            let right = mid + half * node;
            let pair = (-diffusion_age * V::from_f64(1.0 / (left * left))).exp()
                + (-diffusion_age * V::from_f64(1.0 / (right * right))).exp();
            sum + V::from_f64(weight) * pair
        });
    V::from_f64(half) * sum
}

struct UniformZones<V> {
    split: usize,
    root_step: [V; 2],
}

enum FlashHistory<V> {
    Surface {
        scale: V,
        newest: V,
        memory: [V; MODES.len()],
    },
    Depth {
        weights: Vec<V>,
        fluxes: Vec<V>,
    },
    VariableSurface {
        scale: V,
        edges: InlineBuffer<V, { INLINE_PANELS + 1 }>,
        fluxes: InlineBuffer<(usize, V), INLINE_PANELS>,
        index: usize,
        uniform_zones: Option<UniformZones<V>>,
        retain_zero_flux: bool,
    },
}

pub(crate) struct FlashPassage<V> {
    history: FlashHistory<V>,
    rise: V, // [K] temperature rise above bulk/surface state
}

impl<V: Scalar> FlashPassage<V> {
    /// Return the current local flash temperature increase [K].
    pub(crate) fn rise(&self) -> V {
        self.rise
    }

    /// Advance to the panel end using the generated interface flux in W/m².
    pub(crate) fn advance(&mut self, flux: V) {
        self.rise = match &mut self.history {
            FlashHistory::Surface {
                scale,
                newest,
                memory,
            } => {
                let mut response = flux;
                for (memory, (pole, weight)) in memory.iter_mut().zip(MODES) {
                    *memory = V::from_f64(pole) * *memory + *newest;
                    response = response + V::from_f64(weight) * *memory;
                }
                *newest = flux;
                *scale * response
            }
            FlashHistory::VariableSurface {
                scale,
                edges,
                fluxes,
                index,
                uniform_zones,
                retain_zero_flux,
            } => {
                // A zero passive heat pulse contributes nothing to any later
                // temperature. Keep active pulses for their directional terms.
                if *retain_zero_flux || flux != V::ZERO {
                    fluxes.push((*index, flux));
                }
                *index += 1;
                let (older, within_zone) = uniform_zones
                    .as_ref()
                    .map_or((&fluxes[..], V::ZERO), |zones| {
                        let downstream = *index > zones.split;
                        let split = if downstream {
                            fluxes.partition_point(|&(start, _)| start < zones.split)
                        } else {
                            0
                        };
                        let (older, current) = fluxes.split_at(split);
                        let sum = current
                            .iter()
                            .rev()
                            .fold(V::ZERO, |sum, &(start, flux)| {
                                sum + flux * V::from_f64(UNIFORM_WEIGHTS[*index - start - 1])
                            });
                        (
                            older,
                            zones.root_step[usize::from(downstream)] * sum,
                        )
                    });
                *scale * variable_surface_sum(edges, *index, older, within_zone)
            }
            FlashHistory::Depth { weights, fluxes } => {
                fluxes.push(flux);
                fluxes
                    .iter()
                    .rev()
                    .zip(weights.iter())
                    .fold(V::ZERO, |rise, (&flux, &weight)| {
                        rise + flux * weight
                    })
            }
        };
    }
}

/// Convolve the variable-duration surface heat-flux history with the half-space kernel.
fn variable_surface_sum<V: Scalar>(edges: &[V], index: usize, fluxes: &[(usize, V)], mut rise: V) -> V {
    let time = edges[index];
    let mut younger_edge = index;
    let mut younger_age = V::ZERO;
    for &(start, flux) in fluxes.iter().rev() {
        if start + 1 != younger_edge {
            younger_age = (time - edges[start + 1]).sqrt();
        }
        let older_age = (time - edges[start]).sqrt();
        rise = rise + flux * (older_age - younger_age);
        younger_edge = start;
        younger_age = older_age;
    }
    rise
}

#[cfg(test)]
mod tests {
    use super::*;
    use fabrica::{ModelType, Tangent};

    /// Regression check: depth response matches the analytic constant flux solution.
    #[test]
    fn depth_response_matches_the_analytic_constant_flux_solution() {
        let capacity = 1150.0 * 1700.0;
        let conductivity = 0.21;
        let diffusivity = conductivity / capacity;
        let effusivity = (conductivity * capacity).sqrt();
        let count = 30;
        let flux = 80_000.0;
        // Half of the interface flux enters the rubber. Reference values
        // use the semi-infinite erfc step solution, in K.
        for (depth, time, expected) in [
            (0.0001, 0.006, 0.010_934_859_099_705_239),
            (0.0001, 0.020, 0.690_199_544_452_958_1),
            (0.0003, 0.020, 1.187_550_701_919_114_7e-5),
            (0.0003, 0.050, 0.021_789_783_200_009_988),
        ] {
            type D = Tangent<f64, 1>;
            let mut dt = D::c(time / count as f64);
            D::seed(&mut dt, 0);
            let response = ContactFlash::new(effusivity, 0.5, true).at_depth(depth, diffusivity);
            let mut passage = response.start(dt, count);
            for _ in 0..count {
                passage.advance(D::c(flux));
            }
            assert!((D::value(passage.rise()) / expected - 1.0).abs() < 1e-4);
            let rate = 0.5 * flux / (effusivity * (std::f64::consts::PI * time).sqrt())
                * (-depth * depth / (4.0 * diffusivity * time)).exp();
            let derivative = D::derivative(passage.rise(), 0);
            assert!((derivative / (rate * count as f64) - 1.0).abs() < 1e-4);
        }
    }

    /// Regression check: a surface heat pulse arrives later at depth.
    #[test]
    fn a_surface_heat_pulse_arrives_later_at_depth() {
        let response = ContactFlash::new(640.0, 0.5, true).at_depth(0.0001, 1.0e-7);
        let mut passage = response.start(0.001, 30);
        assert_eq!(passage.rise(), 0.0);
        passage.advance(80_000.0);
        let immediate = passage.rise();
        for _ in 1..30 {
            passage.advance(0.0);
        }
        assert!(passage.rise() > 1000.0 * immediate);
    }

    /// Regression check: constant flux recovers the square root step response.
    #[test]
    fn constant_flux_recovers_the_square_root_step_response() {
        let material_effusivity = 640.0;
        let panel_time = 0.0002_f64;
        let flux = 80_000.0;
        let mut passage = ContactFlash::new(material_effusivity, 0.5, false).start(panel_time, 100);
        for i in 1..=100 {
            passage.advance(flux);
            let exact = flux * (panel_time * i as f64 / std::f64::consts::PI).sqrt() / material_effusivity;
            assert!((passage.rise() / exact - 1.0).abs() < 0.0036);
        }
    }

    /// Regression check: variable panels recover the constant flux response and time derivative.
    #[test]
    fn variable_panels_recover_the_constant_flux_response_and_time_derivative() {
        type D = Tangent<f64, 1>;
        let edges = [0.0, 0.06, 0.29, 0.56, 0.82, 1.0];
        let duration = 0.021_f64;
        let flux = 80_000.0;
        let effusivity = 640.0;
        let mut time = D::c(duration);
        D::seed(&mut time, 0);
        let response = ContactFlash::new(effusivity, 0.5, true);
        let mut passage = response.start_variable(time, edges.map(D::c), None, true);
        for fraction in edges.into_iter().skip(1) {
            passage.advance(D::c(flux));
            let expected = flux * (duration * fraction / std::f64::consts::PI).sqrt() / effusivity;
            assert!((D::value(passage.rise()) - expected).abs() < 1e-12);
            assert!((D::derivative(passage.rise(), 0) - expected / (2.0 * duration)).abs() < 1e-10);
        }
    }

    /// Regression check: sparse variable history retains each pulse across empty panels.
    #[test]
    fn sparse_variable_history_retains_each_pulse_across_empty_panels() {
        let edges = [0.0_f64, 0.07, 0.12, 0.36, 0.53, 0.73, 1.0];
        let fluxes = [0.0, 80_000.0, 0.0, 40_000.0, 0.0, 18_000.0];
        let duration = 0.02_f64;
        let response = ContactFlash::new(640.0, 0.5, true);
        let mut passage = response.start_variable(duration, edges, None, false);
        for (i, flux) in fluxes.into_iter().enumerate() {
            passage.advance(flux);
            let time = edges[i + 1];
            let expected: f64 = (0..=i)
                .map(|j| fluxes[j] * ((time - edges[j]).sqrt() - (time - edges[j + 1]).sqrt()))
                .sum();
            let scale = response.heat_response * duration.sqrt();
            assert!((passage.rise() - scale * expected).abs() < 1e-12);
        }
    }

    /// Regression check: equal spacing within zones preserves the flash kernel and tangents.
    #[test]
    fn equal_spacing_within_zones_preserves_the_flash_kernel_and_tangents() {
        type D = Tangent<f64, 3>;
        let mut duration = D::c(0.02);
        D::seed(&mut duration, 0);
        let response = ContactFlash::new(640.0, 0.5, true);
        for count in [8, 10, 12] {
            let split = count / 4;
            for position in [0.1, 0.37, 0.9] {
                let mut boundary = D::c(position);
                D::seed(&mut boundary, 1);
                let edges: Vec<_> = (0..=count)
                    .map(|i| {
                        if i <= split {
                            boundary * (i as f64 / split as f64)
                        } else {
                            boundary + (D::c(1.0) - boundary) * ((i - split) as f64 / (count - split) as f64)
                        }
                    })
                    .collect();
                let mut reference = response.start_variable(duration, edges.iter().copied(), None, true);
                let mut zoned = response.start_variable(duration, edges, Some(split), true);
                for i in 0..count {
                    let mut flux = D::c(if i % 3 == 0 { 0.0 } else { 20_000.0 * i as f64 });
                    if i == 0 {
                        D::seed(&mut flux, 2);
                    }
                    reference.advance(flux);
                    zoned.advance(flux);
                    assert!((D::value(reference.rise()) - D::value(zoned.rise())).abs() < 1e-11);
                    for j in 0..3 {
                        let want = D::derivative(reference.rise(), j);
                        let got = D::derivative(zoned.rise(), j);
                        assert!((got - want).abs() < 1e-11 * want.abs().max(1.0));
                    }
                }
            }
        }
    }

    /// Regression check: pulse follows integrated green function over the supported grid.
    #[test]
    fn pulse_follows_integrated_green_function_over_the_supported_grid() {
        let mut passage = ContactFlash::new(1.0, 1.0, false).start(1.0_f64, 10_001);
        let scale = 2.0 / std::f64::consts::PI.sqrt();
        assert_eq!(passage.rise(), 0.0);
        passage.advance(1.0);
        assert_eq!(passage.rise(), scale);
        for i in 1..=10_000 {
            passage.advance(0.0);
            let lag = i as f64;
            let exact = scale / ((lag + 1.0).sqrt() + lag.sqrt());
            assert!(
                (passage.rise() / exact - 1.0).abs() < 0.0036,
                "lag {i}"
            );
        }
    }

    /// Regression check: variable flux matches exact panel convolution.
    #[test]
    fn variable_flux_matches_exact_panel_convolution() {
        let fluxes: Vec<_> = (0..480)
            .map(|i| {
                if i < 85 || i > 400 {
                    0.0
                } else {
                    (i * 17 % 22) as f64 * 2e4
                }
            })
            .collect();
        let panel_time = 2e-5_f64;
        let effusivity = (0.21_f64 * 1150.0 * 1700.0).sqrt();
        let mut passage = ContactFlash::new(effusivity, 0.5, false).start(panel_time, fluxes.len());
        let scale = panel_time.sqrt() / (std::f64::consts::PI.sqrt() * effusivity);
        for (i, &flux) in fluxes.iter().enumerate() {
            passage.advance(flux);
            let exact = scale
                * fluxes[..=i]
                    .iter()
                    .rev()
                    .enumerate()
                    .map(|(j, q)| q / (((j + 1) as f64).sqrt() + (j as f64).sqrt()))
                    .sum::<f64>();
            assert!(
                (passage.rise() - exact).abs() <= 0.0036 * exact,
                "panel {i}"
            );
        }
    }
}
