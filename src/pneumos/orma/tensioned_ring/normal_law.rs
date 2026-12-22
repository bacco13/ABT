//! Local normal-contact constitutive laws for one circumferential strip.
//! Converts indentation [m] into chord [m], line load [N/m] and its derivative [N/m²].
//! Contains membrane, load-closed, free-arc tensioned-ring and CLT edge-reaction laws.

use super::{NormalLaw, SectionPatch};
use prodeodiff::Scalar;

impl<V: Scalar> SectionPatch<V> {
    /// Full chord [m] and integrated normal line load [N/m] at a local
    /// indentation [m]. The geometric chord is 2*sqrt(2*d/curvature).
    /// The free-arc tensioned ring matches the flat chord to the
    /// periodic unloaded arc: d=curvature*a*(a/2+1/(lambda*tanh(lambda*(pi*R-a)))),
    /// lambda=sqrt(casing/tension) [1/m]. Fixed Newton corrections refine a.
    pub(super) fn section(&self, indentation: V) -> (V, V) {
        if indentation <= V::ZERO {
            return (V::ZERO, V::ZERO);
        }
        let c = V::from_f64;
        let curvature = self.camber_cos / self.radius; // [1/m] ring curvature
        let NormalLaw::Tensioned { tension, casing } = self.law else {
            let chord = c(2.0) * (c(2.0) * indentation / curvature).sqrt();
            return (
                chord,
                self.geometric_line_load(indentation, chord).0,
            );
        };
        // At the free boundary, join the flat contact to the periodic
        // unloaded arc with matching displacement and slope.
        let b = c(std::f64::consts::PI) * self.radius;
        let lambda = (casing / tension).sqrt();
        let edge = lambda * (lambda * b).tanh();
        // Stable positive solution of the matching equation for a frozen edge impedance.
        let mut a = c(2.) * indentation
            / curvature
            / ((V::ONE / (edge * edge) + c(2.) * indentation / curvature).sqrt() + V::ONE / edge);
        a = a.min(b * c(0.8));
        for _ in 0..8 {
            let tau = (lambda * (b - a)).tanh();
            let span = V::ONE / (lambda * tau);
            let f = curvature * a * (a * c(0.5) + span) - indentation;
            let slope = curvature * (a + span + a * (V::ONE / (tau * tau) - V::ONE));
            a = (a - f / slope).max(V::ZERO).min(b * c(0.999));
        }
        let mean = tension * curvature + casing * (indentation - curvature * a * a / c(6.));
        (c(2.) * a, c(2.) * a * mean)
    }

    /// Road-normal line load [N/m] and approach derivative [N/m²].
    /// For the membrane/load-closed laws: f=L*(p_base+2*k*d/3)
    /// and df/dd=L*(p_base/(2*d)+k).
    /// CLT adds an edge reaction scaled by rigidity*curvature/(2*edge_length),
    /// using a regularized series for 1-exp(-t)*(1+t+t²/2), t=L/edge_length.
    pub(super) fn geometric_line_load(&self, indentation: V, chord: V) -> (V, V) {
        let c = V::from_f64;
        let curvature = self.camber_cos / self.radius; // [1/m] ring curvature
        let chord_rate = chord / (c(2.0) * indentation);
        let (base, casing) = match self.law {
            NormalLaw::Membrane { pressure, casing } => (pressure, casing),
            NormalLaw::LoadClosed { tension, casing } => (tension * curvature, casing),
            NormalLaw::CltBending {
                pressure,
                rigidity,
                edge_length,
            } => {
                let t = chord / edge_length;
                let attenuation = (-t).exp();
                // 1 - exp(-t)*(1+t+t²/2), evaluated without cancellation near lift-off.
                let fill = if t < c(0.25) {
                    let mut term = V::ONE;
                    let mut sum = c(1.0 / 3.0);
                    for n in 1..=9 {
                        term = -term * t / c(n as f64);
                        sum = sum + term / c((n + 3) as f64);
                    }
                    c(0.5) * t * t * t * sum
                } else {
                    V::ONE - attenuation * (V::ONE + t * (V::ONE + c(0.5) * t))
                };
                let scale = rigidity * curvature / (c(2.0) * edge_length);
                let bending = scale * fill;
                let bending_rate = scale * c(0.5) * t * t * attenuation * chord_rate / edge_length;
                return (
                    pressure * chord + bending,
                    pressure * chord_rate + bending_rate,
                );
            }
            NormalLaw::Tensioned { .. } => unreachable!("geometric footprint required"),
        };
        let mean = base + c(2.0 / 3.0) * casing * indentation;
        (
            chord * mean,
            chord * (base / (c(2.0) * indentation) + casing),
        )
    }
}
