//! Lateral contact quadrature with optional shoulder refinement.
//!
//! Defines normalised mesh edges and conservative hat weights independently of physical
//! footprint width. Mapping to the current footprint supplies the rib widths [m].

/// Precomputed rib boundary fractions and conservative pressure-hat weights.
/// All quantities are dimensionless and evaluated once at parametrisation.
#[derive(Debug, Clone)]
pub(super) struct LateralMesh {
    edges: Vec<f64>, // [-] normalized lateral mesh edges
    /// For each linear hat, the fractions of its integral in the left,
    /// own and right rib, respectively. Each column of W sums to one.
    hats: Vec<[f64; 3]>,
}

impl LateralMesh {
    /// Map uniform coordinate t in [0,1] to a footprint boundary fraction:
    /// f(t) = (1-s)*t + s*(1-cos(pi*t))/2, with s in [0,1].
    /// The map is monotone and symmetric; s=0 retains the original uniform
    /// mesh, while s=1 gives full cosine clustering at both footprint edges.
    pub(super) fn new(count: usize, refinement: f64) -> Self {
        assert!(count > 0);
        assert!(
            (0.0..=1.0).contains(&refinement),
            "rib_shoulder_refinement must be in [0, 1]"
        );
        let mut edges = vec![0.0; count + 1]; // [-] normalized lateral mesh edges
                                              // Construct mirrored pairs to avoid numerical asymmetry.
        for i in 0..=count / 2 {
            let t = i as f64 / count as f64; // [-] normalized mesh coordinate
            let f = (1.0 - refinement) * t + 0.5 * refinement * (1.0 - (std::f64::consts::PI * t).cos());
            edges[i] = f;
            edges[count - i] = 1.0 - f;
        }
        let widths: Vec<_> = edges
            .windows(2)
            .map(|edge| edge[1] - edge[0])
            .collect(); // [-] normalized widths of lateral cells
        let hats = widths // [-] normalized hat basis weights
            .iter()
            .enumerate()
            .map(|(i, &w)| {
                // Integral of a unit-height hat in the adjacent rib:
                // A_neighbour = w_neighbour² / (4*(w+w_neighbour)) [-].
                // At an exterior edge the hat is constant up to the edge.
                let side = |neighbour: Option<&f64>| match neighbour {
                    Some(&v) => (v * v / (4.0 * (w + v)), (w + v) / 4.0),
                    None => (0.0, w / 2.0),
                };
                let (left, a) = side(i.checked_sub(1).and_then(|j| widths.get(j)));
                let (right, b) = side(widths.get(i + 1));
                let total = a + b;
                [left / total, 1.0 - (left + right) / total, right / total]
            })
            .collect();
        Self { edges, hats }
    }

    /// Return the number of lateral cells in the mesh.
    pub(super) fn count(&self) -> usize {
        self.hats.len()
    }

    /// Bounds as fractions of the current lateral footprint span [-].
    pub(super) fn bounds(&self, rib: usize) -> [f64; 2] {
        [self.edges[rib], self.edges[rib + 1]]
    }

    /// Column of the conservative linear-hat-to-rib load map W [-].
    pub(super) fn hat(&self, rib: usize) -> [f64; 3] {
        self.hats[rib]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression check: mesh covers the span with mirrored positive widths.
    #[test]
    fn mesh_covers_the_span_with_mirrored_positive_widths() {
        for n in [1, 7, 8, 16, 32] {
            for s in [0.0, 0.5, 0.65, 1.0] {
                let mesh = LateralMesh::new(n, s);
                assert_eq!(mesh.count(), n);
                assert_eq!(mesh.bounds(0)[0], 0.0);
                assert_eq!(mesh.bounds(n - 1)[1], 1.0);
                for i in 0..n {
                    let [a, b] = mesh.bounds(i);
                    let [c, d] = mesh.bounds(n - 1 - i);
                    assert!(b > a);
                    assert!((a + d - 1.0).abs() < 1e-14);
                    assert!((b + c - 1.0).abs() < 1e-14);
                    assert!(mesh.hat(i).iter().all(|w| *w >= 0.0));
                    assert!((mesh.hat(i).iter().sum::<f64>() - 1.0).abs() < 1e-14);
                    if s == 0.0 {
                        assert!((b - a - 1.0 / n as f64).abs() < 1e-14);
                    }
                }
                if n > 2 && s > 0.0 {
                    let [a, b] = mesh.bounds(n / 2);
                    assert!(b - a > mesh.bounds(0)[1]);
                }
            }
        }
    }

    /// Regression check: uniform pressure hats retain the original weights.
    #[test]
    fn uniform_pressure_hats_retain_the_original_weights() {
        let mesh = LateralMesh::new(8, 0.0);
        assert_eq!(mesh.hat(0), [0.0, 0.875, 0.125]);
        assert_eq!(mesh.hat(3), [0.125, 0.75, 0.125]);
        assert_eq!(mesh.hat(7), [0.125, 0.875, 0.0]);
    }

    /// Regression check: hat map preserves constant line pressure.
    #[test]
    fn hat_map_preserves_constant_line_pressure() {
        let mesh = LateralMesh::new(16, 0.65);
        let widths: Vec<_> = (0..mesh.count())
            .map(|i| {
                let [a, b] = mesh.bounds(i);
                b - a
            })
            .collect();
        let mut result = vec![0.0; mesh.count()];
        for (i, &w) in widths.iter().enumerate() {
            // Integral of the physical-space unit-height hat [-].
            let area = |j: Option<usize>| j.map_or(w / 2.0, |j| (w + widths[j]) / 4.0);
            let mass = area(i.checked_sub(1)) + area((i + 1 < widths.len()).then_some(i + 1));
            for (offset, weight) in mesh.hat(i).into_iter().enumerate() {
                if let Some(j) = (i + offset)
                    .checked_sub(1)
                    .filter(|&j| j < widths.len())
                {
                    result[j] += mass * weight;
                }
            }
        }
        for (value, width) in result.iter().zip(widths) {
            assert!((value - width).abs() < 1e-14);
        }
    }
}
