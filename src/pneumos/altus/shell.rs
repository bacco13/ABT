//! Initialisation and runtime evaluation of Altus shell force laws.
//!
//! Samples the vertical equilibrium at reference pressure/spin conditions and fits a compact
//! compression law once. Runtime evaluation uses compression [m], pressure [Pa], angular speed
//! [rad/s] and coefficients rather than repeating shell solves.

use super::{
    finite::{FiniteContact, State},
    normal_contact::{ContactState, NormalContact},
};
use crate::pneumos::natural::{
    solver::{factor_positive, solve_factored},
    NaturalConstruction, NaturalSection,
};
use prodeodiff::Scalar;
use std::sync::{Arc, Mutex};

const LINEAR_PRESSURE_STEP: f64 = 0.35; // [-] pressure sampling offset relative to reference
const FINITE_PRESSURE_STEP: f64 = 0.25; // [-] finite-shell pressure sampling offset
const FINITE_LOADS: [f64; 11] = [
    500.0, 1000.0, 1750.0, 2500.0, 3250.0, 4000.0, 5000.0, 6000.0, 7000.0, 8000.0, 9000.0,
];
const MAX_OMEGA: f64 = 260.0; // [rad/s] highest angular speed used for the fit
const MAX_COMPRESSION: f64 = 0.040; // [m] maximum fitted normal compression
const FIT_POINTS: usize = 49; // [-] compression fitting sample count
const COEFFICIENTS: usize = 6; // [-] number of fitted Chebyshev coefficients

#[derive(Debug)]
pub(in crate::pneumos) struct ShellLoadedRadius {
    pressure: f64,      // [Pa] reference inflation pressure
    pressure_step: f64, // [-] fractional inflation-pressure sample offset
    points: Vec<ShellSample>,
}

#[derive(Debug)]
struct ShellSample {
    radius: f64, // [m] interpolated unloaded radius
    law: ShellLaw,
}

#[derive(Debug)]
enum ShellLaw {
    Contact(NormalContact),
    Fitted {
        coefficients: [f64; COEFFICIENTS],
        limit: f64, // [m] maximum compression supported by the fitted law
    },
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(in crate::pneumos) enum ShellModel {
    Finite,
    LinearFit,
    LinearContact,
}

struct CachedFit {
    construction: NaturalConstruction,
    pressure: f64, // [Pa] reference inflation pressure
    model: Arc<ShellLoadedRadius>,
}

// Keep the small coefficient sets for matching corners and repeated builds of
// the same setup. No mesh, contact matrices or runtime state is shared.
static FIT_CACHE: Mutex<Vec<CachedFit>> = Mutex::new(Vec::new());

impl ShellLoadedRadius {
    /// Construct the requested normal shell law, reusing the finite fit for identical
    /// constructions.
    pub(in crate::pneumos) fn new(
        construction: &NaturalConstruction,
        reference: &NaturalSection,
        model: ShellModel,
    ) -> Result<Arc<Self>, &'static str> {
        if model != ShellModel::Finite {
            return Self::build(construction, reference, model).map(Arc::new);
        }
        let mut cache = FIT_CACHE
            .lock()
            .map_err(|_| "invalid shell fit cache")?;
        if let Some(entry) = cache
            .iter()
            .find(|entry| entry.construction == *construction && entry.pressure == reference.pressure)
        {
            return Ok(Arc::clone(&entry.model));
        }
        let fitted = Arc::new(Self::build(construction, reference, model)?);
        if cache.len() >= 8 {
            cache.remove(0);
        }
        cache.push(CachedFit {
            construction: *construction,
            pressure: reference.pressure,
            model: Arc::clone(&fitted),
        });
        Ok(fitted)
    }

    /// Solve the reference sections and construct the force laws at the pressure/spin sample
    /// points.
    fn build(
        construction: &NaturalConstruction,
        reference: &NaturalSection,
        model: ShellModel,
    ) -> Result<Self, &'static str> {
        let pressure_step = if model == ShellModel::Finite {
            // [-] fractional inflation-pressure sample offset
            FINITE_PRESSURE_STEP
        } else {
            LINEAR_PRESSURE_STEP
        };
        let points = std::thread::scope(|scope| {
            let mut threads = Vec::with_capacity(6);
            for omega in [0.0, MAX_OMEGA] {
                for offset in [-pressure_step, 0.0, pressure_step] {
                    threads.push(scope.spawn(move || {
                        let section;
                        let at = if omega == 0.0 && offset == 0.0 {
                            reference
                        } else {
                            section =
                                construction.solve_at_spin(reference.pressure * (1.0 + offset), omega)?;
                            &section
                        };
                        let meridian = construction.contact_meridian_at_spin(at, omega)?;
                        let law = match model {
                            ShellModel::Finite => {
                                let shell = FiniteContact::new(&meridian, at, omega)?;
                                fit_finite(&shell)?
                            }
                            ShellModel::LinearFit => {
                                let contact = NormalContact::new(&meridian, at, omega)?;
                                fit_contact(&contact)?
                            }
                            ShellModel::LinearContact => {
                                ShellLaw::Contact(NormalContact::new(&meridian, at, omega)?)
                            }
                        };
                        Ok(ShellSample {
                            radius: at.radius,
                            law,
                        })
                    }));
                }
            }
            // Collect in pressure/speed order, irrespective of completion order.
            threads
                .into_iter()
                .map(|t| {
                    t.join()
                        .map_err(|_| "loaded-radius initialisation worker panicked")?
                })
                .collect::<Result<Vec<_>, &'static str>>()
        })?;
        Ok(Self {
            pressure: reference.pressure,
            pressure_step,
            points,
        })
    }

    /// Interpolate radius [m] and elastic normal force [N] from precomputed
    /// pressure and spin samples. The pressure coordinate is (p/p0-1)/step;
    /// three quadratic Lagrange weights combine with two linear spin²
    /// weights. Compression = R(p,omega)-height; no tensile contact force.
    pub(in crate::pneumos) fn evaluate<V: Scalar>(&self, height: V, pressure: V, omega: V) -> (V, V) {
        let ratio = pressure / V::from_f64(self.pressure);
        let p = (ratio - V::ONE) / V::from_f64(self.pressure_step);
        let p = saturate_unit(p);
        let speed = omega / V::from_f64(MAX_OMEGA);
        let spin = saturate_unit(speed * speed);
        let pressure_weights = [
            // [-] interpolation weights in normalized pressure
            V::from_f64(0.5) * p * (p - V::ONE),
            V::ONE - p * p,
            V::from_f64(0.5) * p * (p + V::ONE),
        ];
        let weights = [V::ONE - spin, spin]
            .into_iter()
            .flat_map(|s| pressure_weights.map(|w| w * s));
        let radius = self // [m] interpolated unloaded radius
            .points
            .iter()
            .zip(weights.clone())
            .fold(V::ZERO, |r, (point, w)| {
                r + w * V::from_f64(point.radius)
            });
        let compression = radius - height; // [m] normal compression relative to the sampled unloaded radius
        if compression <= V::ZERO {
            return (compression, V::ZERO);
        }
        let force = self // [N] normal force for the sampled compression
            .points
            .iter()
            .zip(weights)
            .fold(V::ZERO, |f, (point, w)| {
                f + w * point.law.force(compression)
            });
        (compression, force)
    }
}

impl ShellLaw {
    /// Elastic force [N] from compression d [m]. A fitted law evaluates
    /// F=(d/d_max)*sum(c_n*T_n(2*d/d_max-1)), coefficients c_n [N].
    /// Continue beyond the fitted interval using its endpoint tangent [N/m].
    /// The reference contact law instead uses the active-set radial tangent.
    fn force<V: Scalar>(&self, compression: V) -> V {
        match self {
            Self::Contact(contact) => {
                let primal = compression.to_f64().min(MAX_COMPRESSION);
                let [force, tangent] = contact
                    .response(primal, &mut ContactState::default())
                    .expect("upright shell normal contact failed");
                V::from_f64(force) + (compression - V::from_f64(primal)) * V::from_f64(tangent)
            }
            Self::Fitted { coefficients, limit } => {
                let end = V::from_f64(*limit);
                let x = compression.min(end) / end;
                let basis = chebyshev(V::from_f64(2.0) * x - V::ONE);
                let force = x * coefficients // [N] normal force for the sampled compression
                    .iter()
                    .zip(basis)
                    .fold(V::ZERO, |a, (&c, t)| a + V::from_f64(c) * t);
                if compression > end {
                    force + (compression - end) * V::from_f64(endpoint_tangent(coefficients, *limit))
                } else {
                    force
                }
            }
        }
    }
}

/// Keep a smooth derivative at the boundary of the sampled pressure and speed range.
fn saturate_unit<V: Scalar>(x: V) -> V {
    let a = x.abs();
    let start = V::from_f64(0.96);
    if a <= start {
        return x;
    }
    let width = V::ONE - start;
    let t = ((a - start) / width).min(V::ONE);
    let limited = start + width * (t + t * t * (V::ONE - t));
    if x >= V::ZERO {
        limited
    } else {
        -limited
    }
}

/// Chebyshev recurrence T_0=1, T_1=x, T_n=2*x*T_(n-1)-T_(n-2) [-].
fn chebyshev<V: Scalar>(x: V) -> [V; COEFFICIENTS] {
    let mut values = [V::ONE; COEFFICIENTS];
    values[1] = x;
    for n in 2..COEFFICIENTS {
        values[n] = V::from_f64(2.0) * x * values[n - 1] - values[n - 2];
    }
    values
}

/// dF/dd at the fit limit [N/m]: T_n(1)=1 and T_n'(1)=n².
fn endpoint_tangent(c: &[f64; COEFFICIENTS], limit: f64) -> f64 {
    c.iter()
        .enumerate()
        .map(|(n, v)| (1 + 2 * n * n) as f64 * v)
        .sum::<f64>()
        / limit
}

/// Sample the linearized unilateral shell contact and fit its compression-to-force response.
fn fit_contact(contact: &NormalContact) -> Result<ShellLaw, &'static str> {
    let mut state = ContactState::default();
    let samples = (1..=FIT_POINTS)
        .map(|i| {
            let compression = MAX_COMPRESSION * i as f64 / FIT_POINTS as f64; // [m] normal compression relative to the sampled unloaded radius
            let [force, _] = contact.response(compression, &mut state)?;
            Ok([compression, force])
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    fit_samples(&samples)
}

/// Sample the nonlinear finite shell at prescribed loads [N] to fit its normal force response.
fn fit_finite(contact: &FiniteContact) -> Result<ShellLaw, &'static str> {
    let mut state = State::default();
    let samples = FINITE_LOADS.map(|load| {
        contact
            .compression(load, &mut state)
            .map(|d| [d, load])
    });
    fit_samples(
        &samples
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?,
    )
}

/// Fit the force [N] versus compression [m] samples in the constrained Chebyshev basis.
fn fit_samples(samples: &[[f64; 2]]) -> Result<ShellLaw, &'static str> {
    let limit = samples
        .last()
        .ok_or("missing loaded-radius fit samples")?[0]; // [m] maximum compression supported by the fitted law
    if samples[0][0] <= 0.0 || samples.windows(2).any(|x| x[1][0] <= x[0][0]) {
        return Err("non-monotone loaded-radius reference samples");
    }
    let mut gram = vec![vec![0.0; COEFFICIENTS]; COEFFICIENTS];
    let mut rhs = vec![0.0; COEFFICIENTS];
    for &[compression, force] in samples {
        let x = compression / limit;
        let basis = chebyshev(2.0 * x - 1.0).map(|t| t * x);
        for (j, &a) in basis.iter().enumerate() {
            for (g, &b) in gram[j].iter_mut().zip(&basis) {
                *g += a * b;
            }
            rhs[j] += a * force;
        }
    }
    let factor = factor_positive(&gram, 0.0).ok_or("singular upright shell force fit")?;
    let coefficients: [f64; COEFFICIENTS] = solve_factored(&factor, &rhs)
        .try_into()
        .expect("fixed shell fit size");
    if endpoint_tangent(&coefficients, limit) <= 0.0 {
        return Err("non-positive upright shell extrapolation slope");
    }
    let law = ShellLaw::Fitted { coefficients, limit };
    let mut last = 0.0;
    for i in 1..=256 {
        let value = law.force(limit * i as f64 / 256.0);
        if !value.is_finite() || value <= last {
            return Err("non-monotone upright shell force fit");
        }
        last = value;
    }
    Ok(law)
}
