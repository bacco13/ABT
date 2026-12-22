//! Load-normalised longitudinal pressure shape for a rib.
//!
//! Evaluates the dimensionless raised-parabolic profile and exact panel averages. Multiplying
//! its mean-one shape by the rib mean pressure [Pa] conserves the prescribed normal force [N].

use crate::pneumos::{brush::BrushModel, CornerSetup};
use prodeodiff::Scalar;

/// Symmetric longitudinal profile with unit mean over the loaded chord.
/// The configured brush grid stores exact panel averages at parametrisation.
#[derive(Debug, Clone)]
pub struct LongitudinalPressure {
    exponent: f64, // [-] raised-parabolic pressure exponent
    panel_factors: Vec<f64>,
}

impl LongitudinalPressure {
    /// Construct the mean-one parabolic pressure profile.
    pub(crate) fn parabolic() -> &'static Self {
        static PROFILE: LongitudinalPressure = LongitudinalPressure {
            exponent: 2.0,
            panel_factors: Vec::new(),
        };
        &PROFILE
    }

    /// Read the longitudinal pressure shape exponent and build its integration coefficients.
    pub(super) fn from_setup(setup: &CornerSetup<'_>) -> Self {
        let exponent = setup.get("longitudinal_pressure_exponent", 2.0); // [-] raised-parabolic pressure exponent
        assert!(
            exponent.is_finite(),
            "longitudinal_pressure_exponent must be finite"
        );
        Self::new(exponent, BrushModel::configured_segments(setup))
    }

    /// Construct and normalise the raised-parabolic longitudinal profile.
    fn new(exponent: f64, count: usize) -> Self {
        let mut profile = Self {
            // [-] normalized mean-one pressure profile
            exponent: exponent.max(2.0),
            panel_factors: Vec::new(),
        };
        profile.panel_factors = (1..=count)
            .map(|index| profile.average(index, count))
            .collect();
        profile
    }

    /// Unit-mean point pressure shape [-]: phi(u)=(1+1/n)*(1-|u|^n).
    /// u=x/a [-] with half chord a [m], exponent n>=2 [-].
    /// phi=0 outside [-1,1]; its average over that interval is one.
    pub fn shape_at<V: Scalar>(&self, coordinate: V) -> V {
        let distance = coordinate.abs(); // [-] normalized longitudinal coordinate
        if distance >= V::ONE {
            return V::ZERO;
        }
        if self.exponent == 2.0 {
            V::from_f64(1.5) * (V::ONE - coordinate * coordinate)
        } else if distance == V::ZERO {
            // The derivative vanishes at midspan for n >= 2.
            V::from_f64(self.midspan_factor())
        } else {
            V::from_f64(self.midspan_factor()) * (V::ONE - distance.powf(V::from_f64(self.exponent)))
        }
    }

    /// Return the ratio of midspan pressure to mean rib pressure [-].
    pub(super) fn midspan_factor(&self) -> f64 {
        1.0 + self.exponent.recip()
    }

    /// Panel index counts from the entry edge (1 through count).
    pub(crate) fn panels(&self, count: usize) -> impl Iterator<Item = f64> + '_ {
        let cached = (self.panel_factors.len() == count).then_some(&self.panel_factors);
        (1..=count).map(move |index| {
            cached.map_or_else(
                || self.average(index, count),
                |factors| factors[index - 1],
            )
        })
    }

    /// Exact normalized panel mean (1/(hi-lo))*integral_lo^hi phi(u) du.
    /// The antiderivative of |u|^n is u*|u|^n/(n+1).
    /// All coordinates and the returned pressure factor are dimensionless.
    pub(crate) fn average_between<V: Scalar>(&self, lo: V, hi: V) -> V {
        // Integrate the common polynomial profiles by dividing the
        // difference of powers algebraically. This removes the division
        // by the interval width and stays well conditioned for close edges.
        let low_squared = lo * lo;
        let high_squared = hi * hi;
        let cross = lo * hi;
        let squares = low_squared + high_squared;
        if self.exponent == 2.0 {
            return V::from_f64(1.5) * (V::ONE - V::from_f64(1.0 / 3.0) * (squares + cross));
        }
        if self.exponent == 4.0 {
            let quartic = squares * (squares + cross) - low_squared * high_squared;
            return V::from_f64(1.25) * (V::ONE - V::from_f64(0.2) * quartic);
        }
        let integral = |x: V| {
            let distance = x.abs(); // [-] normalized longitudinal coordinate
            if distance == V::ZERO {
                V::ZERO
            } else {
                x * distance.powf(V::from_f64(self.exponent))
            }
        };
        V::from_f64(self.midspan_factor())
            * (V::ONE - (integral(hi) - integral(lo)) / (V::from_f64(1.0 + self.exponent) * (hi - lo)))
    }

    /// Evaluate the mean dimensionless pressure shape over the supplied interval.
    fn average(&self, index: usize, count: usize) -> f64 {
        let width = 1.0 / count as f64;
        if self.exponent == 2.0 {
            let mid = 1.0 - (2.0 * index as f64 - 1.0) * width;
            return 1.5 * (1.0 - mid * mid - width * width / 3.0);
        }
        let index = index.min(count + 1 - index);
        let hi = (1.0 - 2.0 * (index - 1) as f64 * width).max(0.0);
        let lo = 1.0 - 2.0 * index as f64 * width;
        let integral = |x: f64| x * x.abs().powf(self.exponent) / (1.0 + self.exponent);
        self.midspan_factor() * (1.0 - (integral(hi) - integral(lo)) / (2.0 * width))
    }
}

impl Default for LongitudinalPressure {
    /// Use the parabolic mean-one longitudinal pressure profile.
    fn default() -> Self {
        Self::parabolic().clone()
    }
}

#[cfg(test)]
mod tests {
    use super::LongitudinalPressure;

    /// Regression check: raised exponent conserves load and flattens the peak.
    #[test]
    fn raised_exponent_conserves_load_and_flattens_the_peak() {
        let parabola = LongitudinalPressure::default();
        for count in [1, 7, 8, 30, 121] {
            let squared = LongitudinalPressure::new(2.5, count);
            let factors: Vec<_> = squared.panels(count).collect();
            let mean = factors.iter().sum::<f64>() / count as f64;
            assert!((mean - 1.0).abs() < 2e-14);
            assert!(factors.iter().all(|&p| p >= 0.0));
            assert!(factors.iter().eq(factors.iter().rev()));
            assert!(squared.shape_at(0.0) < parabola.shape_at(0.0));
            assert!(squared.shape_at(0.9) > parabola.shape_at(0.9));
            assert_eq!(squared.shape_at(1.0), 0.0);
            assert_eq!(squared.shape_at(-1.0), 0.0);
        }
    }

    /// Regression check: nonuniform panels conserve the normal load.
    #[test]
    fn nonuniform_panels_conserve_the_normal_load() {
        let edges: [f64; 9] = [-1.0, -0.92, -0.67, -0.24, 0.0, 0.1, 0.51, 0.91, 1.0];
        for exponent in [2.0, 2.5, 4.0] {
            let pressure = LongitudinalPressure::new(exponent, 16);
            let mut integral = 0.0;
            for edges in edges.windows(2) {
                let mean = pressure.average_between(edges[0], edges[1]);
                assert!(mean > 0.0);
                integral += mean * (edges[1] - edges[0]);
            }
            assert!((integral - 2.0).abs() < 1e-13);
        }
    }
}
