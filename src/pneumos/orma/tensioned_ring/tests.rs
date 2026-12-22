//! Regression tests for normal load closure, shoulder rounding and active footprint derivatives.

use super::*;
use fabrica::{ModelType, Tangent};

/// Convert the ring outline and rib loads into the shared contact representation.
fn patch<V: Scalar>(camber: V, tension: V) -> SectionPatch<V> {
    SectionPatch {
        radius: V::from_f64(0.355),
        half_width: V::from_f64(0.190),
        crown: [0.003, 0.004, 0.014].map(V::from_f64),
        camber_sin: camber.sin(),
        camber_cos: camber.cos(),
        shear_roll: V::ZERO,
        law: NormalLaw::Tensioned {
            tension,
            casing: V::from_f64(20e6),
        },
        pressure_taper: 0.0,
        tolerance: FootprintTolerance::default(),
        project_road_area: false,
        nested_scalar: false,
    }
}

/// Regression check: shoulder rounding matches value and slope at both ends.
#[test]
fn shoulder_rounding_matches_value_and_slope_at_both_ends() {
    type Ad = Tangent<f64, 1>;
    let mut p = patch(Ad::c(0.0), Ad::c(60_000.0));
    p.project_road_area = true;
    p.tolerance.shoulder_transition_m = 0.0003;
    let eps = p.tolerance.shoulder_transition_m;
    let drop = Ad::value(p.crown_terms(p.half_width).0);
    let evaluate = |offset: f64| {
        let mut d = Ad::c(drop + offset);
        Ad::seed(&mut d, 0);
        let (effective, rate) = p.edge_depth(d, 1.0);
        assert!((Ad::derivative(effective, 0) - Ad::value(rate)).abs() < 1e-12);
        (Ad::value(effective), Ad::derivative(effective, 0))
    };
    assert_eq!(evaluate(-2.0 * eps), (drop - 2.0 * eps, 1.0));
    assert_eq!(evaluate(2.0 * eps), (drop, 0.0));
    for offset in [-eps, eps] {
        let a = evaluate(offset - 1e-10);
        let b = evaluate(offset + 1e-10);
        assert!((a.0 - b.0).abs() < 3e-10);
        assert!((a.1 - b.1).abs() < 1e-10);
    }
}

/// Regression check: normal load is carried and camber mirrors.
#[test]
fn normal_load_is_carried_and_camber_mirrors() {
    for load in [1000., 4000., 8000., 16000.] {
        for camber in [0., 0.05236] {
            let a = patch(camber, 60_000.);
            let b = patch(-camber, 60_000.);
            let ha = a.solve_depth(load, 8, None);
            let hb = b.solve_depth(load, 8, None);
            assert!((a.total(ha, a.centre(), 8) / load - 1.).abs() < 1e-9);
            assert!((ha - hb).abs() < 1e-11);
            let ra = a.ribs(ha, load, 8);
            let rb = b.ribs(hb, load, 8);
            for (r, s) in ra.iter().zip(rb.iter().rev()) {
                assert!(r.length > 0. && r.normal_force > 0.);
                assert!((r.center + s.center).abs() < 1e-9);
                assert!((r.normal_force - s.normal_force).abs() < 1e-6);
            }
        }
    }
    let a = patch(0., 60_000.);
    assert!(a.ribs(0., 0., 8).is_empty());
}

/// Regression check: converged rows agree with fresh quadrature.
#[test]
fn converged_rows_agree_with_fresh_quadrature() {
    let laws = [
        NormalLaw::Membrane {
            pressure: 172_369.0,
            casing: 2.0e6,
        },
        NormalLaw::CltBending {
            pressure: 172_369.0,
            rigidity: 4.0,
            edge_length: 0.03,
        },
    ];
    for law in laws {
        for camber in [-0.05, 0.0, 0.05] {
            let mut section = patch(camber, 60_000.0);
            section.law = law;
            section.project_road_area = true;
            section.shear_roll = 0.018;
            for count in [1, 8, CACHED_CONTACT_RIBS, CACHED_CONTACT_RIBS + 1] {
                for load in [0.2, 500.0, 8000.0, 16000.0] {
                    let (depth, rows, _, _) = section.solve_footprint(load, count, None);
                    let reference = section.ribs(depth, load, count);
                    assert_eq!(rows.len(), count);
                    assert_eq!(rows.len(), reference.len());
                    for (row, expected) in rows.iter().zip(&reference) {
                        assert!((row.center - expected.center).abs() < 1e-10);
                        assert!((row.length - expected.length).abs() < 1e-10);
                        assert!((row.normal_force - expected.normal_force).abs() < 1e-9 * load);
                    }
                }
            }
        }
    }
}

/// Regression check: geometric solve matches bracketing at shoulder engagement.
#[test]
fn geometric_solve_matches_bracketing_at_shoulder_engagement() {
    type Ad = Tangent<f64, 2>;
    for camber in [0., -0.04, 0.04] {
        let mut section = patch(camber, 60_000.);
        section.law = NormalLaw::Membrane {
            pressure: 172_369.,
            casing: 2.0e6,
        };
        section.shear_roll = 0.018;
        section.project_road_area = true;
        let centre = section.centre();
        let n = 8;
        for shoulder in [-section.half_width, section.half_width] {
            let onset = section.total(section.crown_terms(shoulder).0, centre, n);
            for load in [onset - 0.25, onset + 0.25] {
                let (depth, ribs, length, width) = section.solve_footprint(load, n, Some(0.01));
                let reference = section.solve_depth(load, n, None);
                let (expected_length, expected_width) = section.dimensions(reference);
                assert!((depth - reference).abs() < 1e-11);
                assert!((length - expected_length).abs() < 1e-10);
                assert!((width - expected_width).abs() < 1e-10);
                assert!(
                    (ribs.iter().map(|rib| rib.normal_force).sum::<f64>() - load).abs() < 1e-8
                );

                let [mut f, mut roll] = [Ad::c(load), Ad::c(section.shear_roll)];
                Ad::seed(&mut f, 0);
                Ad::seed(&mut roll, 1);
                let mut active = patch(Ad::c(camber), Ad::c(60_000.));
                active.law = NormalLaw::Membrane {
                    pressure: Ad::c(172_369.),
                    casing: Ad::c(2.0e6),
                };
                active.shear_roll = roll;
                active.project_road_area = true;
                let (_, _, l, w) = active.solve_footprint(f, n, Some(0.01));
                for (direction, step) in [(0, 1e-2), (1, 1e-7)] {
                    let dimensions = |sign: f64| {
                        let mut trial = section;
                        let mut force = load;
                        if direction == 0 {
                            force += sign * step;
                        } else {
                            trial.shear_roll += sign * step;
                        }
                        let (_, _, length, width) = trial.solve_footprint(force, n, None);
                        [length, width]
                    };
                    let [lower, upper] = [dimensions(-1.0), dimensions(1.0)];
                    for (i, actual) in [l, w].into_iter().enumerate() {
                        let fd = (upper[i] - lower[i]) / (2.0 * step);
                        assert!(
                            (Ad::derivative(actual, direction) - fd).abs()
                                < 2e-5 * fd.abs().max(1e-5)
                        );
                    }
                }
            }
        }
    }
}

/// Regression check: one pass rib tangents match the separate quadrature.
#[test]
fn one_pass_rib_tangents_match_the_separate_quadrature() {
    type Ad = Tangent<f64, 2>;
    for (load, camber, count) in [(0.5, 0.04, 8), (4000.0, 0.0, 8), (12_000.0, -0.05, 20)] {
        for membrane in [true, false] {
            let mut p = patch(Ad::c(camber), Ad::c(60_000.0));
            p.law = if membrane {
                NormalLaw::Membrane {
                    pressure: Ad::c(172_369.0),
                    casing: Ad::c(2.0e6),
                }
            } else {
                NormalLaw::LoadClosed {
                    tension: Ad::c(60_000.0),
                    casing: Ad::c(2.0e6),
                }
            };
            p.project_road_area = true;
            p.shear_roll = Ad::c(0.018);
            let mut target = Ad::c(load);
            Ad::seed(&mut target, 0);
            Ad::seed(&mut p.shear_roll, 1);
            let (depth, ribs, _, _) = p.solve_footprint(target, count, None);
            let reference_depth = p.solve_depth(target, count, None);
            let reference = p.ribs(reference_depth, target, count);
            assert_eq!(ribs.len(), count);
            assert_eq!(reference.len(), count);
            assert!((Ad::value(depth) - Ad::value(reference_depth)).abs() < 1e-12);
            for (rib, expected) in ribs.iter().zip(&reference) {
                for (x, y) in [
                    (rib.area(), expected.area()),
                    (rib.normal_force, expected.normal_force),
                ] {
                    assert!(
                        (Ad::value(x) - Ad::value(y)).abs()
                            <= 1e-8 * Ad::value(y).abs().max(1.0)
                    );
                    for dir in 0..2 {
                        let a = Ad::derivative(x, dir);
                        let b = Ad::derivative(y, dir);
                        assert!(
                            (a - b).abs() <= 2e-6 * b.abs().max(1e-7),
                            "load={load} dir={dir}: {a} vs {b}"
                        );
                    }
                }
            }
        }
    }
}

/// Regression check: moving footprint derivatives agree with finite differences.
#[test]
fn moving_footprint_derivatives_agree_with_finite_differences() {
    type Ad = Tangent<f64, 3>;
    /// Evaluate the scalar outputs used to compare automatic and finite-difference derivatives.
    fn outputs<V: Scalar>(x: [V; 3]) -> [V; 4] {
        let p = patch(x[1], x[2]);
        let depth = p.solve_depth(x[0], 8, None);
        let (l, w) = p.dimensions(depth);
        let moment = p
            .ribs(depth, x[0], 8)
            .iter()
            .fold(V::ZERO, |m, r| m + r.center * r.normal_force);
        [depth, l, w, moment / x[0]]
    }
    for x in [[4000., 0.03, 55_000.], [8000., 0.05236, 75_000.]] {
        let mut active = x.map(Ad::c);
        for (i, v) in active.iter_mut().enumerate() {
            Ad::seed(v, i);
        }
        let result = outputs(active);
        for i in 0..3 {
            let mut lo = x;
            let mut hi = x;
            let step = x[i] * 1e-5;
            lo[i] -= step;
            hi[i] += step;
            let lower = outputs(lo);
            let upper = outputs(hi);
            for j in 0..4 {
                let expected = (upper[j] - lower[j]) / (2. * step);
                let got = Ad::derivative(result[j], i);
                assert!(
                    (got - expected).abs() < expected.abs().max(1e-7) * 2e-3,
                    "case={x:?} output={j} input={i} AD={got} FD={expected}"
                );
            }
        }
    }
}
