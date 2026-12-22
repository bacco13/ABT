//! Longitudinal brush mesh generation.
//!
//! Defines dimensionless panel edges; optionally concentrates panels around predicted
//! elastic/sliding transitions. The current rib length maps these edges to physical distances
//! [m].

use prodeodiff::Scalar;

pub(crate) const PANELS: usize = 16; // [-] number of compact longitudinal intervals
const HALF: usize = PANELS / 2; // [-] intervals on one side of a symmetric split

/// Check whether the configured panel count is supported by the compact adaptive grid.
pub(crate) fn supported(count: usize) -> bool {
    matches!(count, 8 | 10 | 12 | PANELS)
}

pub(super) enum AdaptiveMesh<V> {
    Symmetric([V; HALF + 1]),
    Compact { edges: [V; PANELS + 1], count: usize },
}

impl<V: Scalar> AdaptiveMesh<V> {
    /// Locate likely adhesion from the ratio of full-passage elastic stress
    /// to the pressure cap. The return mapping still resolves the local regime
    /// when the tread actually crosses each interval.
    pub(super) fn new(drive: V, capacity: V, count: usize) -> Self {
        let twice_drive = drive + drive;
        let scale = capacity + twice_drive + V::from_f64(1e-12);
        if count == PANELS {
            // Symmetry reuses even and odd belt samples at opposite coordinates.
            let transition = (capacity - twice_drive) / scale;
            let grading = V::from_f64(0.22) * (V::from_f64(2.0) * transition * transition - V::ONE);
            Self::Symmetric(std::array::from_fn(|i| {
                let u = (HALF - i) as f64 / HALF as f64;
                V::from_f64(u) + grading * V::from_f64(u * (1.0 - u))
            }))
        } else {
            // Give the entry quarter of the panel budget to the expected
            // sticking zone, retaining the rest for the downstream passage.
            // The bounds keep both zones resolved even at very low/high slip.
            let ratio = capacity / scale;
            let transition = V::from_f64(0.10) + V::from_f64(0.80) * ratio * ratio;
            let entry_count = count / 4;
            let mut edges = [V::ZERO; PANELS + 1];
            for (i, edge) in edges[..=count].iter_mut().enumerate() {
                let fraction = if i <= entry_count {
                    transition * V::from_f64(i as f64 / entry_count as f64)
                } else {
                    transition
                        + (V::ONE - transition)
                            * V::from_f64((i - entry_count) as f64 / (count - entry_count) as f64)
                };
                *edge = V::ONE - V::from_f64(2.0) * fraction;
            }
            Self::Compact { edges, count }
        }
    }

    /// Construct the compact graded grid around the estimated stick/slip transition.
    pub(super) fn compact(&self) -> bool {
        matches!(self, Self::Compact { .. })
    }

    /// Construct the grid with uniformly spaced panels on either side of the transition.
    pub(super) fn uniform_split(&self) -> Option<usize> {
        match self {
            Self::Compact { count, .. } => Some(count / 4),
            Self::Symmetric(_) => None,
        }
    }

    /// Return the normalized coordinate of a panel edge.
    pub(super) fn edge(&self, index: usize) -> V {
        match self {
            Self::Symmetric(edges) if index <= HALF => edges[index],
            Self::Symmetric(edges) => -edges[PANELS - index],
            Self::Compact { edges, .. } => edges[index],
        }
    }

    /// Return the normalized panel boundaries for the current mesh.
    pub(super) fn fractions(&self) -> impl Iterator<Item = V> + '_ {
        let count = match self {
            Self::Symmetric(_) => PANELS,
            Self::Compact { count, .. } => *count,
        };
        (0..=count).map(|i| V::from_f64(0.5) * (V::ONE - self.edge(i)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression check: changing the transition moves edges with fixed ends.
    #[test]
    fn changing_the_transition_moves_edges_with_fixed_ends() {
        for count in [8, 10, 12, 16] {
            let slow = AdaptiveMesh::new(0.1, 1.0, count)
                .fractions()
                .collect::<Vec<_>>();
            let fast = AdaptiveMesh::new(0.5, 1.0, count)
                .fractions()
                .collect::<Vec<_>>();
            assert_ne!(slow, fast);
            for edges in [
                slow,
                fast,
                AdaptiveMesh::new(100.0, 0.0, count)
                    .fractions()
                    .collect(),
            ] {
                assert_eq!(edges[0], 0.0);
                assert_eq!(edges[count], 1.0);
                assert!(edges.windows(2).all(|p| p[1] - p[0] > 0.01));
                if count == PANELS {
                    for i in 0..=count {
                        let error: f64 = edges[i] + edges[count - i] - 1.0;
                        assert!(error.abs() < 1e-14);
                    }
                }
            }
        }
    }
}
