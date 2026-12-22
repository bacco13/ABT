//! Fast Fourier evaluation over the contact arc.
//!
//! Precomputes Chebyshev transforms at initialisation, contracts modal amplitudes at runtime
//! and evaluates displacement and spatial derivatives via Clenshaw recurrence at brush nodes.
//! Exact Fourier evaluation remains available outside the projected arc.

use super::{
    fourier::{width_shapes, HARMONICS, MOMENT_HARMONICS},
    longitudinal::MODES,
    BeltProfile,
};
use fabrica::ModelType;
use prodeodiff::Scalar;
use std::sync::OnceLock;

// Half-chord angles in radians. The three bases represent the same
// harmonics, with shorter recurrences where the footprint permits them.
// [rad] Maximum half-chord angle covered by each precomputed polynomial
// projection. Select the narrowest valid basis; outside the covered arc the
// existing harmonic fallback is used. Keep orders compile-time for SIMD.
const SHORT_ARC: f64 = 0.25; // [rad] short projection angular half-span
const STANDARD_ARC: f64 = 0.40; // [rad] standard projection angular half-span
const LONG_ARC: f64 = 0.55; // [rad] long projection angular half-span
const FORCE_BASIS: usize = 19; // [-] long-arc force polynomial order count
const YAW_BASIS: usize = 34; // [-] long-arc yaw polynomial order count
const AXIAL_BASIS: usize = 29; // [-] long-arc axial polynomial order count
/// [-] Gauss-Chebyshev samples used only at initialisation.
const QUADRATURE: usize = 96; // [-] Chebyshev quadrature sample count
const SHORT_FORCE_BASIS: usize = 13; // [-] short-arc force basis count
const SHORT_YAW_BASIS: usize = 21; // [-] short-arc yaw basis count
const SHORT_AXIAL_BASIS: usize = 19; // [-] short-arc axial basis count
const STANDARD_FORCE_BASIS: usize = 16; // [-] standard-arc force basis count
const STANDARD_YAW_BASIS: usize = 28; // [-] standard-arc yaw basis count
const STANDARD_AXIAL_BASIS: usize = 24; // [-] standard-arc axial basis count

// Each mode contributes to an entire contiguous vector of basis coefficients.
type Transform<const DEGREE: usize, const MODES: usize> = [[f64; DEGREE]; MODES];

struct Projection<const F: usize, const Y: usize, const A: usize> {
    inverse_arc: f64, // [1/rad] inverse precomputed angular span
    lateral_cos: Transform<F, HARMONICS>,
    lateral_sin: Transform<Y, MOMENT_HARMONICS>,
    width_sin: Transform<F, HARMONICS>,
    axial_sin: Transform<A, MODES>,
    axial_cos: Transform<A, MODES>,
}

impl<const F: usize, const Y: usize, const A: usize> Projection<F, Y, A> {
    /// Initialise the precomputed passage projection for the supplied angular arc.
    fn new(arc: f64) -> Self {
        Self {
            inverse_arc: 1.0 / arc,
            lateral_cos: project(arc, false),
            lateral_sin: project(arc, true),
            width_sin: project(arc, true),
            axial_sin: project(arc, true),
            axial_cos: project(arc, false),
        }
    }
}

/// Return the cached short-contact Chebyshev projection.
fn short_projection() -> &'static Projection<SHORT_FORCE_BASIS, SHORT_YAW_BASIS, SHORT_AXIAL_BASIS> {
    static PROJECTION: OnceLock<Projection<SHORT_FORCE_BASIS, SHORT_YAW_BASIS, SHORT_AXIAL_BASIS>> =
        OnceLock::new();
    PROJECTION.get_or_init(|| Projection::new(SHORT_ARC))
}

/// Return the cached standard-contact Chebyshev projection.
fn standard_projection() -> &'static Projection<STANDARD_FORCE_BASIS, STANDARD_YAW_BASIS, STANDARD_AXIAL_BASIS>
{
    static PROJECTION: OnceLock<Projection<STANDARD_FORCE_BASIS, STANDARD_YAW_BASIS, STANDARD_AXIAL_BASIS>> =
        OnceLock::new();
    PROJECTION.get_or_init(|| Projection::new(STANDARD_ARC))
}

/// Return the cached long-contact Chebyshev projection.
fn long_projection() -> &'static Projection<FORCE_BASIS, YAW_BASIS, AXIAL_BASIS> {
    static PROJECTION: OnceLock<Projection<FORCE_BASIS, YAW_BASIS, AXIAL_BASIS>> = OnceLock::new();
    PROJECTION.get_or_init(|| Projection::new(LONG_ARC))
}

/// Precompute the available angular-arc transforms once.
pub(super) fn initialise() {
    short_projection();
    standard_projection();
    long_projection();
}

/// Project the Fourier amplitudes into the cached Chebyshev basis.
fn project<const D: usize, const M: usize>(arc: f64, odd: bool) -> Transform<D, M> {
    // Project the elementary harmonics analytically via Chebyshev-Gauss
    // quadrature. The parity reduction uses T_(2k)(u) = T_k(2u² - 1).
    let mut transform = [[0.0; D]; M];
    for (mode, coeff) in transform.iter_mut().enumerate() {
        let z = arc * (mode + 1) as f64;
        for j in 0..QUADRATURE {
            let phase = std::f64::consts::PI * (j as f64 + 0.5) / QUADRATURE as f64;
            let x = z * phase.cos();
            let value = if odd { x.sin() } else { x.cos() };
            for (k, entry) in coeff.iter_mut().enumerate() {
                let degree = 2 * k + usize::from(odd);
                *entry += value * (degree as f64 * phase).cos();
            }
        }
        for entry in coeff.iter_mut() {
            *entry *= 2.0 / QUADRATURE as f64;
        }
        if odd {
            // Store the sine polynomial divided by u. The coefficients
            // follow T_(2k+1)(u) + T_(2k-1)(u) = 2u T_k(2u² - 1).
            let mut remainder = 0.0;
            for k in (0..D).rev() {
                remainder = coeff[k] - remainder;
                coeff[k] = if k == 0 { remainder } else { 2.0 * remainder };
            }
        } else {
            coeff[0] *= 0.5;
        }
    }
    transform
}

/// Form a weighted combination of projected amplitude arrays.
fn combine<M: ModelType, const D: usize, const N: usize>(
    weights: &Transform<D, N>,
    amplitudes: &[M::Value; N],
) -> [M::Value; D] {
    let mut result = [M::c(0.0); D];
    for (coefficients, &amplitude) in weights.iter().zip(amplitudes) {
        for (value, &coefficient) in result.iter_mut().zip(coefficients) {
            *value = *value + amplitude * M::Scalar::from_f64(coefficient);
        }
    }
    result
}

/// Copy coefficients into a larger zero-padded basis.
fn extend_basis<V: Scalar, const D: usize, const N: usize>(coeff: [V; D]) -> [V; N] {
    let mut result = [V::ZERO; N];
    result[..D].copy_from_slice(&coeff);
    result
}

/// Construct the derivative coefficients of the projected polynomial.
fn derivative<V: Scalar, const D: usize>(coeff: &[V; D]) -> [V; D] {
    let mut slope = [V::ZERO; D];
    let mut next = V::ZERO;
    for k in (1..D).rev() {
        let current = next + V::from_f64((2 * k) as f64) * coeff[k];
        next = slope[k];
        slope[k - 1] = current;
    }
    slope[0] = V::from_f64(0.5) * slope[0];
    slope
}

/// Differentiate the odd-phase basis, including its explicit coordinate factor.
fn odd_derivative<V: Scalar, const D: usize>(coeff: &[V; D]) -> [V; D] {
    // d[u P(2u²-1)]/du = P(v) + 2(v+1) P'(v).
    let slope = derivative(coeff);
    let mut result = *coeff;
    for (k, &value) in slope.iter().enumerate() {
        result[k] = result[k] + value + value;
        if k == 0 {
            result[1] = result[1] + value + value;
        } else {
            result[k - 1] = result[k - 1] + value;
            if k + 1 < D {
                result[k + 1] = result[k + 1] + value;
            }
        }
    }
    result
}

/// Evaluate the Chebyshev series using the Clenshaw recurrence.
fn series<V: Scalar>(coeff: &[V], x: V) -> V {
    let twice = x + x;
    let (mut b, mut next) = (V::ZERO, V::ZERO);
    for &a in coeff[1..].iter().rev() {
        (b, next) = (a + twice * b - next, b);
    }
    coeff[0] + x * b - next
}

/// Advance both Clenshaw recurrences together over the shared orders.
/// Accumulate the extra high orders of the longer series first.
fn series_pair<V: Scalar>(a: &[V], b: &[V], x: V) -> [V; 2] {
    let twice = x + x;
    let shared = a.len().min(b.len());
    let tail = |coeff: &[V]| {
        let (mut value, mut next) = (V::ZERO, V::ZERO);
        for &weight in coeff[shared..].iter().rev() {
            (value, next) = (weight + twice * value - next, value);
        }
        (value, next)
    };
    let (mut av, mut an) = tail(a);
    let (mut bv, mut bn) = tail(b);
    for (&ac, &bc) in a[1..shared].iter().zip(&b[1..shared]).rev() {
        (av, an) = (ac + twice * av - an, av);
        (bv, bn) = (bc + twice * bv - bn, bv);
    }
    [a[0] + x * av - an, b[0] + x * bv - bn]
}

// Both parity terms use the same Chebyshev coordinate. Advance its
// primal and derivative once, then apply them to the two modal sums.
/// Evaluate the two projected series at a fixed set of passage coordinates.
fn stencil_pair<M: ModelType>(
    a: &[M::Value],
    b: &[M::Value],
    x: M::Value,
    differentiate: bool,
) -> [M::Value; 2] {
    if !differentiate {
        return series_pair(a, b, x);
    }
    let x0 = x.to_f64();
    let twice = 2.0 * x0;
    let (mut t0, mut t1) = (1.0, x0);
    let (mut d0, mut d1) = (0.0, 1.0);
    let mut values = [a[0], b[0]];
    let mut slopes = [0.0; 2];
    let mut advance = |coefficients: [Option<M::Value>; 2]| {
        let basis = M::Scalar::from_f64(t1);
        for (i, coefficient) in coefficients.into_iter().enumerate() {
            if let Some(value) = coefficient {
                values[i] = values[i] + value * basis;
                slopes[i] += d1 * value.to_f64();
            }
        }
        (t0, t1) = (t1, twice * t1 - t0);
        (d0, d1) = (d1, 2.0 * t0 + twice * d1 - d0);
    };
    let shared = a.len().min(b.len());
    for (&even, &odd) in a[1..shared].iter().zip(&b[1..shared]) {
        advance([Some(even), Some(odd)]);
    }
    for &even in &a[shared..] {
        advance([Some(even), None]);
    }
    for &odd in &b[shared..] {
        advance([None, Some(odd)]);
    }
    let dx = x - M::Scalar::from_f64(x0);
    [
        values[0] + dx * M::Scalar::from_f64(slopes[0]),
        values[1] + dx * M::Scalar::from_f64(slopes[1]),
    ]
}

/// Advance independent coordinates together so the passive scalar build can
/// vectorize across sampling locations without changing the recurrence.
fn stencil_points<M: ModelType, const N: usize>(
    a: &[M::Value],
    b: &[M::Value],
    u: [M::Value; N],
    differentiate: bool,
) -> [Option<[M::Value; 2]>; N] {
    let arguments = u.map(argument);
    if N == 1 || differentiate || arguments.iter().any(Option::is_none) {
        return arguments.map(|v| v.map(|x| stencil_pair::<M>(a, b, x, differentiate)));
    }
    let x = arguments.map(Option::unwrap);
    let twice = x.map(|value| value + value);
    let shared = a.len().min(b.len());
    let tail = |coefficients: &[M::Value]| {
        let (mut value, mut next) = ([M::Value::ZERO; N], [M::Value::ZERO; N]);
        for &weight in coefficients[shared..].iter().rev() {
            (value, next) = (
                std::array::from_fn(|i| weight + twice[i] * value[i] - next[i]),
                value,
            );
        }
        (value, next)
    };
    let (mut av, mut an) = tail(a);
    let (mut bv, mut bn) = tail(b);
    for (&ac, &bc) in a[1..shared].iter().zip(&b[1..shared]).rev() {
        (av, an) = (
            std::array::from_fn(|i| ac + twice[i] * av[i] - an[i]),
            av,
        );
        (bv, bn) = (
            std::array::from_fn(|i| bc + twice[i] * bv[i] - bn[i]),
            bv,
        );
    }
    std::array::from_fn(|i| Some([a[0] + x[i] * av[i] - an[i], b[0] + x[i] * bv[i] - bn[i]]))
}

struct LateralSeries<V, const SINE: usize> {
    cosine: [V; FORCE_BASIS],
    sine: [V; SINE],
}

impl<V: Scalar, const SINE: usize> LateralSeries<V, SINE> {
    /// Construct the longitudinal derivative of the lateral displacement series.
    fn slope(&self) -> Self {
        Self {
            cosine: derivative(&self.cosine),
            sine: odd_derivative(&self.sine),
        }
    }

    /// Combine the mean lateral series with the scaled higher-width warp series.
    fn with_width(&self, warp: &LateralSeries<V, FORCE_BASIS>, scale: V) -> Self {
        let mut sine = self.sine;
        for (value, term) in sine.iter_mut().zip(&warp.sine) {
            *value = *value + scale * *term;
        }
        Self {
            cosine: std::array::from_fn(|i| self.cosine[i] + scale * warp.cosine[i]),
            sine,
        }
    }
}

struct WidthPassage<V> {
    half_width: f64, // [m] lateral half-width
    lateral: LateralSeries<V, FORCE_BASIS>,
    lateral_slope: Option<LateralSeries<V, FORCE_BASIS>>,
    axial_cos: [V; FORCE_BASIS],
    axial_sin: [V; FORCE_BASIS],
}

pub(crate) struct BeltPassage<'a, V> {
    belt: &'a BeltProfile<V>,
    differentiate: bool,
    inverse_arc: f64, // [1/rad] inverse precomputed angular span
    force_basis: usize,
    yaw_basis: usize,
    axial_basis: usize,
    lateral: LateralSeries<V, YAW_BASIS>,
    lateral_slope: Option<LateralSeries<V, YAW_BASIS>>,
    lateral_at_centre: V,   // [m] lateral displacement evaluated at patch centre
    geometric_curvature: V, // [1/m] non-Fourier lateral curvature contribution
    axial: Option<([V; AXIAL_BASIS], [V; AXIAL_BASIS], V)>,
    rotation_gradient: Option<([V; FORCE_BASIS], [V; YAW_BASIS])>,
    width: Option<WidthPassage<V>>,
}

impl<'a, V: Scalar> BeltPassage<'a, V> {
    /// Prepare the projected runtime belt passage or retain the exact Fourier fallback.
    pub(crate) fn new<M: ModelType<Value = V>, S: super::StructureModel>(
        belt: &'a BeltProfile<V>,
        differentiate: bool,
        needs_lateral_slope: bool,
        longest_half_chord: f64, // [m] longest rib contact half-chord
    ) -> Self {
        let inverse_radius = belt.bending.inverse_radius.to_f64(); // [1/m] reciprocal rolling radius
        let inverse_radius = belt // [1/m] reciprocal rolling radius
            .longitudinal_belt
            .as_ref()
            .map_or(inverse_radius, |axial| {
                inverse_radius.max(axial.inverse_radius.to_f64())
            });
        // Select once for the whole passage from the longest actual row.
        // The scalar choice affects only the numerical representation.
        let half_angle = longest_half_chord * inverse_radius;
        if half_angle <= SHORT_ARC {
            Self::projected::<M, S, SHORT_FORCE_BASIS, SHORT_YAW_BASIS, SHORT_AXIAL_BASIS>(
                belt,
                differentiate,
                needs_lateral_slope,
                short_projection(),
            )
        } else if half_angle <= STANDARD_ARC {
            Self::projected::<M, S, STANDARD_FORCE_BASIS, STANDARD_YAW_BASIS, STANDARD_AXIAL_BASIS>(
                belt,
                differentiate,
                needs_lateral_slope,
                standard_projection(),
            )
        } else {
            Self::projected::<M, S, { FORCE_BASIS }, { YAW_BASIS }, { AXIAL_BASIS }>(
                belt,
                differentiate,
                needs_lateral_slope,
                long_projection(),
            )
        }
    }

    /// Contract the current belt motion into the selected contact-arc basis.
    fn projected<
        M: ModelType<Value = V>,
        S: super::StructureModel,
        const F: usize,
        const Y: usize,
        const A: usize,
    >(
        belt: &'a BeltProfile<V>,
        differentiate: bool,
        needs_lateral_slope: bool,
        transform: &Projection<F, Y, A>,
    ) -> Self {
        let lateral = if S::HARMONIC_BELT {
            LateralSeries {
                cosine: extend_basis(combine::<M, _, _>(
                    &transform.lateral_cos,
                    &belt.bending.amplitudes,
                )),
                sine: extend_basis(combine::<M, _, _>(
                    &transform.lateral_sin,
                    &belt.bending.yaw,
                )),
            }
        } else {
            LateralSeries {
                cosine: [V::ZERO; FORCE_BASIS],
                sine: [V::ZERO; YAW_BASIS],
            }
        };
        let lateral_slope = (S::HARMONIC_BELT && needs_lateral_slope).then(|| lateral.slope());
        let lateral_at_centre = if S::HARMONIC_BELT {
            // [m] lateral displacement evaluated at patch centre
            series(&lateral.cosine[..F], -V::ONE)
        } else {
            V::ZERO
        };
        let axial = belt.longitudinal_belt.as_ref().map(|axial| {
            let sine = axial.strain_modes.map(|part| part[0]);
            let cosine = axial.strain_modes.map(|part| part[1]);
            (
                extend_basis(combine::<M, _, _>(&transform.axial_sin, &sine)),
                extend_basis(combine::<M, _, _>(&transform.axial_cos, &cosine)),
                axial.inverse_radius,
            )
        });
        let rotation_gradient = belt
            .bending
            .rotation_gradient
            .as_ref()
            .map(|gradient| {
                (
                    extend_basis(combine::<M, _, _>(
                        &transform.lateral_cos,
                        &gradient.cosine,
                    )),
                    extend_basis(combine::<M, _, _>(
                        &transform.lateral_sin,
                        &gradient.sine,
                    )),
                )
            });
        let width = belt.bending.width.as_ref().map(|warp| {
            let mut lateral_cos: [V; FORCE_BASIS] = extend_basis(combine::<M, _, _>(
                &transform.lateral_cos,
                &warp.lateral_cosine,
            ));
            lateral_cos[0] = lateral_cos[0] + warp.lateral_mean;
            let lateral = LateralSeries {
                cosine: lateral_cos,
                sine: extend_basis(combine::<M, _, _>(
                    &transform.width_sin,
                    &warp.lateral_sine,
                )),
            };
            WidthPassage {
                half_width: warp.half_width,
                lateral_slope: needs_lateral_slope.then(|| lateral.slope()),
                lateral,
                axial_cos: extend_basis(combine::<M, _, _>(
                    &transform.lateral_cos,
                    &std::array::from_fn(|m| {
                        warp.axial_sine[m] * V::from_f64((m + 1) as f64) * belt.bending.inverse_radius
                    }),
                )),
                axial_sin: extend_basis(combine::<M, _, _>(
                    &transform.width_sin,
                    &std::array::from_fn(|m| {
                        -warp.axial_cosine[m] * V::from_f64((m + 1) as f64) * belt.bending.inverse_radius
                    }),
                )),
            }
        });
        Self {
            belt,
            differentiate,
            inverse_arc: transform.inverse_arc,
            force_basis: F,
            yaw_basis: Y,
            axial_basis: A,
            lateral,
            lateral_slope,
            lateral_at_centre,
            geometric_curvature: belt.curvature + belt.bending.parabolic_curvature,
            axial,
            rotation_gradient,
            width,
        }
    }

    /// Mix the mean and width-dependent lateral harmonics once per rib.
    /// The closure returns the slope or position at x, and at -x when mirrored.
    pub(crate) fn lateral_for_rib<
        M: ModelType<Value = V>,
        S: super::StructureModel,
        const N: usize,
        const MIRROR: bool,
    >(
        &self,
        y: V,
    ) -> impl Fn([V; N], bool) -> [[V; 2]; N] + '_ {
        let combined = self.width.as_ref().map(|width| {
            let [p2, _] = width_shapes(y, width.half_width);
            (
                self.lateral.with_width(&width.lateral, p2),
                self.lateral_slope
                    .as_ref()
                    .zip(width.lateral_slope.as_ref())
                    .map(|(base, warp)| base.with_width(warp, p2)),
            )
        });
        let scale = self.belt.bending.inverse_radius * V::from_f64(self.inverse_arc);
        move |positions, slope| {
            if !S::HARMONIC_BELT {
                return positions.map(|x| {
                    let (even, odd) = if slope {
                        (self.belt.slope, self.geometric_curvature * x)
                    } else {
                        (
                            self.belt.effective_center + V::from_f64(0.5) * self.geometric_curvature * x * x,
                            self.belt.slope * x,
                        )
                    };
                    [even + odd, if MIRROR { even - odd } else { V::ZERO }]
                });
            }
            let series = match (&combined, slope) {
                (Some((position, _)), false) => position,
                (Some((_, slope)), true) => slope.as_ref().expect("prepared belt slope"),
                (None, false) => &self.lateral,
                (None, true) => self
                    .lateral_slope
                    .as_ref()
                    .expect("prepared belt slope"),
            };
            let coordinates = positions.map(|x| x * scale);
            let modes = stencil_points::<M, N>(
                &series.cosine[..self.force_basis],
                &series.sine[..self.yaw_basis],
                coordinates,
                self.differentiate,
            );
            std::array::from_fn(|i| {
                let x = positions[i];
                let Some([cosine, sine]) = modes[i] else {
                    let evaluate = |position| {
                        let [offset, gradient, _] = self.belt.width_at(position, y);
                        if slope {
                            self.belt.slope_at(position) + gradient
                        } else {
                            self.belt.effective_position(position) + offset
                        }
                    };
                    return [evaluate(x), if MIRROR { evaluate(-x) } else { V::ZERO }];
                };
                let u = coordinates[i];
                let (even, odd) = if slope {
                    (
                        self.belt.slope + scale * sine,
                        self.geometric_curvature * x + scale * (V::from_f64(4.0) * u * cosine),
                    )
                } else {
                    (
                        self.belt.effective_center
                            + V::from_f64(0.5) * self.geometric_curvature * x * x
                            + (cosine - self.lateral_at_centre),
                        self.belt.slope * x + u * sine,
                    )
                };
                [even + odd, if MIRROR { even - odd } else { V::ZERO }]
            })
        }
    }

    /// Combine the mean axial strain and laminate rotation once per rib.
    /// Both laws share the same rolling coordinate on the inflated crown.
    pub(crate) fn strain_for_rib<M: ModelType<Value = V>, const N: usize, const MIRROR: bool>(
        &self,
        y: V,
        direction: V,
    ) -> impl Fn([V; N]) -> [[V; 2]; N] + '_ {
        let combined = self
            .rotation_gradient
            .as_ref()
            .map(|(cosine, sine)| {
                let mut even = [V::ZERO; AXIAL_BASIS];
                let mut odd = sine.map(|value| y * value);
                if let Some((mean_odd, mean_even, _)) = &self.axial {
                    for (result, &value) in even.iter_mut().zip(mean_even) {
                        *result = -direction * value;
                    }
                    for (result, &value) in odd.iter_mut().zip(mean_odd) {
                        *result = *result + value;
                    }
                } else {
                    even[0] = self.belt.longitudinal_strain;
                }
                for (result, &value) in even.iter_mut().zip(cosine) {
                    *result = *result + y * value;
                }
                if let Some(width) = &self.width {
                    let [_, arm] = width_shapes(y, width.half_width);
                    for (value, term) in even.iter_mut().zip(width.axial_cos) {
                        *value = *value + arm * term;
                    }
                    for (value, term) in odd.iter_mut().zip(width.axial_sin) {
                        *value = *value + arm * term;
                    }
                }
                (even, odd)
            });
        move |positions| {
            let Some((even, odd)) = &combined else {
                return positions.map(|x| self.mirrored_strain::<M>(x, direction));
            };
            let coordinates =
                positions.map(|x| x * self.belt.bending.inverse_radius * V::from_f64(self.inverse_arc));
            let modes = stencil_points::<M, N>(
                &even[..self.axial_basis],
                &odd[..self.yaw_basis],
                coordinates,
                self.differentiate,
            );
            std::array::from_fn(|i| {
                let x = positions[i];
                let Some([cosine, sine]) = modes[i] else {
                    let evaluate = |position| {
                        self.belt
                            .longitudinal_strain_at(position, direction)
                            + y * self.belt.rotation_gradient_at(position)
                            + self.belt.width_at(position, y)[2]
                    };
                    return [evaluate(x), if MIRROR { evaluate(-x) } else { V::ZERO }];
                };
                let odd = coordinates[i] * sine;
                [cosine + odd, if MIRROR { cosine - odd } else { V::ZERO }]
            })
        }
    }

    /// Strains at x and -x for the same rolling direction.
    pub(crate) fn mirrored_strain<M: ModelType<Value = V>>(&self, x: V, direction: V) -> [V; 2] {
        let Some((sine, cosine, inverse_radius)) = &self.axial else {
            return [self.belt.longitudinal_strain; 2];
        };
        let u = x * *inverse_radius * V::from_f64(self.inverse_arc);
        let Some(v) = argument(u) else {
            return [
                self.belt.longitudinal_strain_at(x, direction),
                self.belt.longitudinal_strain_at(-x, direction),
            ];
        };
        let [cosine, sine] = stencil_pair::<M>(
            &cosine[..self.axial_basis],
            &sine[..self.axial_basis],
            v,
            self.differentiate,
        );
        let even = -direction * cosine;
        let odd = u * sine;
        [even + odd, even - odd]
    }
}

/// Convert the physical longitudinal position [m] into the normalized projection coordinate.
fn argument<V: Scalar>(u: V) -> Option<V> {
    if u.abs() <= V::ONE {
        Some(V::from_f64(2.0) * u * u - V::ONE)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pneumos::structure::{
        fourier::{RotationGradient, WidthWarp},
        FourierBending, LongitudinalBelt,
    };
    use fabrica::{ModelType, Passive, Tangent};

    /// Regression check: paired clenshaw matches separate series of unequal order.
    #[test]
    fn paired_clenshaw_matches_separate_series_of_unequal_order() {
        let short = [2.0, -0.4, 0.12];
        let long = [0.45, 0.8, -0.3, 0.16, 0.035, -0.01];
        for x in [-1.0, -0.7, 0.0, 0.6, 1.0] {
            for (a, b) in [
                (short.as_slice(), long.as_slice()),
                (long.as_slice(), short.as_slice()),
                (long.as_slice(), long.as_slice()),
            ] {
                assert_eq!(series_pair(a, b, x), [series(a, x), series(b, x)]);
            }
        }
    }

    /// Regression check: grouped stencils match scalar stencils inside and outside the arc.
    #[test]
    fn grouped_stencils_match_scalar_stencils_inside_and_outside_the_arc() {
        let even = [2.0, -0.4, 0.12];
        let odd = [0.45, 0.8, -0.3, 0.16, 0.035, -0.01];
        for u in [[-1.0, -0.3, 0.0, 0.9], [-1.01, -0.2, 0.25, 1.0001]] {
            let group = stencil_points::<Passive<f64>, 4>(&even, &odd, u, false);
            assert_eq!(
                group,
                u.map(|x| argument(x).map(|v| series_pair(&even, &odd, v)))
            );
        }
    }

    /// Regression check: precomputed passage preserves harmonics and their first derivatives.
    #[test]
    fn precomputed_passage_preserves_harmonics_and_their_first_derivatives() {
        type Ad = Tangent<f64, 3>;
        let active = |x, d| {
            let mut value = Ad::c(x);
            Ad::seed(&mut value, d);
            value
        };
        let generating_force = active(0.01, 1);
        let generating_yaw = active(-0.005, 2);
        let radius = active(0.35, 2);
        let bending = FourierBending {
            parabolic_curvature: Ad::c(0.0),
            inverse_radius: Ad::c(1.0) / radius,
            amplitudes: std::array::from_fn(|i| generating_force / (i + 1).pow(4) as f64),
            yaw: std::array::from_fn(|i| generating_yaw / (i + 1).pow(3) as f64),
            width: Some(WidthWarp {
                half_width: 0.14,
                lateral_mean: generating_force / 20.0,
                axial_mean: generating_yaw / 15.0,
                lateral_cosine: std::array::from_fn(|i| generating_force / (i + 3).pow(3) as f64),
                lateral_sine: std::array::from_fn(|i| generating_yaw / (i + 4).pow(3) as f64),
                axial_cosine: std::array::from_fn(|i| generating_yaw / (i + 2).pow(3) as f64),
                axial_sine: std::array::from_fn(|i| generating_force / (i + 5).pow(3) as f64),
            }),
            rotation_gradient: Some(RotationGradient {
                mean: 0.0.into(),
                cosine: std::array::from_fn(|i| generating_force / (i + 1).pow(2) as f64),
                sine: std::array::from_fn(|i| generating_yaw / (i + 1).pow(2) as f64),
            }),
        };
        let profile = BeltProfile {
            center: Ad::c(0.003),
            effective_center: Ad::c(0.004),
            curvature: Ad::c(0.05),
            load_curvature: Ad::c(0.0),
            slope: Ad::c(0.01),
            bending,
            camber_longitudinal_factor: Ad::c(0.0),
            longitudinal_strain: Ad::c(0.0),
            longitudinal_belt: Some(LongitudinalBelt::new(
                radius,
                Ad::c(0.095),
                Ad::c(5.1e6),
                2.07e6,
                active(2600.0, 1),
            )),
        };
        for half_chord in [0.08, 0.087499, 0.087501, 0.139999, 0.140001, 0.17] {
            let passage =
                BeltPassage::new::<Ad, super::super::StructuralModel>(&profile, true, true, half_chord);
            for i in -100..=100 {
                let x = active(i as f64 * (0.20 / 100.0), 0);
                let compare = |lhs, rhs| {
                    assert!((Ad::value(lhs) - Ad::value(rhs)).abs() < 1e-11);
                    for d in 0..3 {
                        let a = Ad::derivative(lhs, d);
                        let b = Ad::derivative(rhs, d);
                        assert!(
                            (a - b).abs() < 2e-8 * a.abs().max(1.0),
                            "x={:.5}, direction={d}: {a} vs {b}",
                            Ad::value(x)
                        );
                    }
                };
                let lateral_arm = active(0.12, 1);
                let lateral =
                    passage.lateral_for_rib::<Ad, super::super::StructuralModel, 1, true>(lateral_arm);
                for (position, at) in lateral([x], false)[0].into_iter().zip([x, -x]) {
                    compare(
                        position,
                        profile.effective_position(at) + profile.width_at(at, lateral_arm)[0],
                    );
                }
                for (slope, at) in lateral([x], true)[0].into_iter().zip([x, -x]) {
                    compare(
                        slope,
                        profile.slope_at(at) + profile.width_at(at, lateral_arm)[1],
                    );
                }
                let [du, dv] = profile.warp_displacement(x, lateral_arm);
                let [_, slope, axial] = profile.width_at(x, lateral_arm);
                assert!((Ad::derivative(du, 0) + Ad::value(axial)).abs() < 1e-12);
                assert!((Ad::derivative(dv, 0) - Ad::value(slope)).abs() < 1e-12);
                for direction in [Ad::c(1.0), Ad::c(-1.0)] {
                    let rib_strain = passage.strain_for_rib::<Ad, 1, true>(lateral_arm, direction);
                    for (strain, at) in rib_strain([x])[0].into_iter().zip([x, -x]) {
                        compare(
                            strain,
                            profile.longitudinal_strain_at(at, direction)
                                + lateral_arm * profile.rotation_gradient_at(at)
                                + profile.width_at(at, lateral_arm)[2],
                        );
                    }
                }
            }
        }
    }
}
