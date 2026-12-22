//! Initialisation-time Orma strategy selection.
//!
//! Resolves legacy footprint flags and independent pressure/roll choices into explicit contact
//! strategies before constructing the shell kernels. Incompatible settings are rejected before
//! precomputation.
//!
//! Geometry, normal reaction and pressure projection are separate choices.
//! The enum prevents simultaneous geometric, membrane and tensioned-ring
//! reactions. The parser preserves historical flag precedence and rejection
//! rules (notably free-arc wins over load-closed when both are set).

use super::{
    casing::{Casing, Support},
    projection::ShellProjection,
    Crown,
};
use crate::pneumos::{parameters::DEFAULT_RADIUS, CornerSetup, NaturalConstruction, NaturalSection};
use std::sync::Arc;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RingBoundary {
    FreeArc,
    LoadClosed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum MembraneCorrection {
    Casing,
    CltBending,
}

/// Selected normal law, before construction-dependent data are prepared.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum GeometryChoice {
    Geometric,
    PrescribedRing,
    NaturalRing(RingBoundary),
    ConstructionMembrane {
        correction: Option<MembraneCorrection>,
        taper: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ProjectionChoice {
    Membrane,
    Projected { coupled: bool, roll: bool },
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct FootprintChoice {
    pub geometry: GeometryChoice,
    pub projection: ProjectionChoice,
}

impl FootprintChoice {
    /// Resolve the configured Orma choices and legacy flags before shell initialization.
    pub(super) fn from_setup(setup: &CornerSetup<'_>, natural: bool, rows: usize) -> Self {
        let taper = setup.get("membrane_pressure_taper", 0.0);
        assert!(
            (0.0..=1.0).contains(&taper),
            "membrane_pressure_taper must be in [0, 1]"
        );
        assert!(
            natural || taper == 0.0,
            "membrane_pressure_taper requires construction geometry"
        );
        let ring = setup.get("use_tensioned_ring_patch", 0.0) >= 0.5;
        let load_closed = setup.get("use_load_closed_footprint", 0.0) >= 0.5;
        let casing = setup.get("use_membrane_casing_patch", 0.0) >= 0.5;
        let coupled = setup.get("use_coupled_shell_contact", 0.0) >= 0.5;
        assert!(
            !coupled || (natural && !ring && !load_closed && taper == 0.0 && (4..=16).contains(&rows)),
            "coupled shell contact requires a natural construction, 4–16 ribs and no alternate footprint law"
        );
        assert!(
            !casing || natural,
            "membrane casing correction requires construction geometry"
        );
        let clt = setup.get("use_clt_bending_patch", 0.0) >= 0.5;
        assert!(
            !clt || (natural && !coupled && !ring && !load_closed),
            "CLT bending contact requires a natural construction and its own footprint law"
        );
        assert!(
            !load_closed || natural,
            "load-closed footprint requires construction geometry"
        );
        let geometry = match (natural, ring, load_closed) {
            (true, true, _) => GeometryChoice::NaturalRing(RingBoundary::FreeArc),
            (true, false, true) => GeometryChoice::NaturalRing(RingBoundary::LoadClosed),
            (true, false, false) => GeometryChoice::ConstructionMembrane {
                correction: if clt {
                    Some(MembraneCorrection::CltBending)
                } else if casing || coupled {
                    Some(MembraneCorrection::Casing)
                } else {
                    None
                },
                taper,
            },
            (false, true, _) => GeometryChoice::PrescribedRing,
            (false, false, _) => GeometryChoice::Geometric,
        };
        // Free-arc construction uses its own pressure law. The old flag
        // is intentionally ignored there, even when explicitly enabled.
        let projection =
            if (coupled || setup.get("use_projected_shell_pressure", 0.0) >= 0.5) && !(ring && natural) {
                assert!(
                    natural,
                    "projected shell pressure requires construction geometry"
                );
                ProjectionChoice::Projected {
                    coupled,
                    roll: setup.get("use_shell_contact_roll", 0.0) >= 0.5,
                }
            } else {
                ProjectionChoice::Membrane
            };
        Self { geometry, projection }
    }
}

/// Prepared geometric law. All construction-derived values have SI units;
/// no setup conditions or flags are needed in the runtime footprint path.
#[derive(Debug, Clone, Copy)]
pub(super) enum FootprintStrategy {
    Geometric,
    PrescribedRing {
        foundation: f64,
        casing: Option<Support>,
    },
    NaturalRing(NaturalRingSupport),
    ConstructionMembrane {
        support: Option<ConstructionFootprintSupport>,
        taper: f64,
    },
}

#[derive(Debug, Clone)]
pub(super) struct ProjectedPressure {
    pub shell: Arc<ShellProjection>,
    pub roll: bool,
}

impl GeometryChoice {
    /// Prepare only the geometry and projection required by the selected strategy.
    pub(super) fn prepare(
        self,
        setup: &CornerSetup<'_>,
        natural: Option<&NaturalSection>,
        belt_width: f64, // [m] full belt width
        crown: Crown,
    ) -> FootprintStrategy {
        match self {
            Self::Geometric => FootprintStrategy::Geometric,
            Self::PrescribedRing => {
                let foundation = setup
                    .get("ring_patch_foundation", 20.0e6)
                    .max(1.0);
                let casing = (setup.get("ring_patch_casing_section", 0.0) >= 0.5).then(|| {
                    Casing {
                        bead_radius: setup.get("casing_bead_radius", 0.0),
                        bead_width: setup.get("casing_bead_width", 0.0),
                        free_length: setup.get("casing_free_length", 0.0),
                        ply_angle: setup
                            .get("casing_ply_angle_deg", 50.0)
                            .clamp(0., 90.)
                            .to_radians(),
                        ply_thickness: setup
                            .get("casing_ply_thickness", 0.00045)
                            .max(1.0e-9),
                        fibre_modulus: setup.get("casing_ply_e1", 1.2e9).max(1.),
                        transverse_modulus: setup.get("casing_ply_e2", 35.0e6).max(1.),
                        shear_modulus: setup.get("casing_ply_g12", 12.0e6).max(1.),
                        poisson: setup.get("casing_ply_nu12", 0.30).clamp(0., 0.49),
                    }
                    .support(
                        setup.get("r", DEFAULT_RADIUS),
                        belt_width,
                        crown.coefficients,
                    )
                    .expect("invalid casing section or unstable pressure tangent")
                });
                FootprintStrategy::PrescribedRing { foundation, casing }
            }
            Self::NaturalRing(boundary) => {
                let section = natural.expect("natural ring requires a construction");
                assert!(
                    section.radial_foundation.is_finite() && section.radial_foundation > 0.0,
                    "the construction does not have a positive condensed normal foundation"
                );
                let construction =
                    NaturalConstruction::from_setup(setup, section.radius - section.inflated[0][0]);
                FootprintStrategy::NaturalRing(NaturalRingSupport {
                    casing: section.radial_foundation,
                    tension_per_pa_and_width: section.hoop_tension / (section.pressure * section.belt_width),
                    mass_per_area: 2.0 * construction.belt.thickness * construction.belt.density,
                    boundary,
                })
            }
            Self::ConstructionMembrane { correction, taper } => {
                let support = correction.and_then(|correction| {
                    let section = natural.expect("construction membrane requires a construction");
                    let tread = section.radius - section.inflated[0][0];
                    let construction = NaturalConstruction::from_setup(setup, tread);
                    let extra_foundation = setup
                        .get("membrane_extra_normal_foundation", 0.0)
                        .max(0.0);
                    ConstructionFootprintSupport::new(
                        section,
                        &construction,
                        correction,
                        extra_foundation,
                    )
                });
                // Preserve the historical membrane fallback when a condensed
                // reaction is unavailable.
                FootprintStrategy::ConstructionMembrane { support, taper }
            }
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct NaturalRingSupport {
    pub(super) casing: f64,
    pub(super) tension_per_pa_and_width: f64,
    pub(super) mass_per_area: f64,
    pub(super) boundary: RingBoundary,
}

#[derive(Debug, Clone, Copy)]
pub(super) enum ConstructionReaction {
    Casing {
        stiffness: f64,
        spin_rate: f64,
    },
    CltBending {
        rigidity: f64,
        tension_per_pa: f64,
        mass_per_area: f64,
    },
}

#[derive(Debug, Clone, Copy)]
pub(super) struct ConstructionFootprintSupport {
    pub(super) reaction: ConstructionReaction,
    // Rate with respect to wheel angular speed squared, about standstill.
    pub(super) radius_rate: f64,
    pub(super) half_width_rate: f64,
    pub(super) crown_rate: [f64; 3],
}

impl ConstructionFootprintSupport {
    /// Construct the selected contact-strategy representation.
    fn new(
        section: &NaturalSection,
        construction: &NaturalConstruction,
        correction: MembraneCorrection,
        extra_foundation: f64,
    ) -> Option<Self> {
        let reaction = if correction == MembraneCorrection::CltBending {
            ConstructionReaction::CltBending {
                rigidity: construction.belt.hoop_bending_rigidity().ok()?,
                tension_per_pa: section.hoop_tension / (section.belt_width * section.pressure),
                mass_per_area: 2.0 * construction.belt.thickness * construction.belt.density
                    + construction.tread_thickness * construction.tread_density,
            }
        } else {
            let stiffness = section.radial_casing_material;
            if !stiffness.is_finite() || stiffness <= 0.0 {
                return None;
            }
            ConstructionReaction::Casing {
                stiffness: stiffness + extra_foundation,
                spin_rate: 0.0,
            }
        };
        let mut support = Self {
            reaction,
            radius_rate: 0.0,
            half_width_rate: 0.0,
            crown_rate: [0.0; 3],
        };
        // Differentiate the inflated equilibrium with a small centrifugal
        // potential at initialisation. A valid stationary condensation is
        // still usable if the rotating equilibrium cannot be continued.
        const PROBE_OMEGA: f64 = 40.0; // [rad/s] initialisation-only secant for spin² sensitivity
        if let Ok(rotating) = construction.solve_at_spin(section.pressure, PROBE_OMEGA) {
            let spin_squared = PROBE_OMEGA * PROBE_OMEGA; // [rad²/s²] squared angular speed
            support.radius_rate = (rotating.radius - section.radius) / spin_squared;
            support.half_width_rate = 0.5 * (rotating.belt_width - section.belt_width) / spin_squared;
            support.crown_rate =
                std::array::from_fn(|i| (rotating.crown[i] - section.crown[i]) / spin_squared);
            if let ConstructionReaction::Casing { spin_rate, .. } = &mut support.reaction {
                *spin_rate =
                    (rotating.radial_casing_material - section.radial_casing_material) / spin_squared;
            }
        }
        Some(support)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bus::Corner;
    use fabrica::ConfigurationParser;

    /// Select the contact strategy from the resolved geometry and projection choices.
    fn select(natural: bool, rows: usize, flags: &[(&str, f64)]) -> FootprintChoice {
        let mut parser = ConfigurationParser::from_json("{}").unwrap();
        for (key, value) in flags {
            parser.set(&format!("tyres.fl.{key}"), *value);
        }
        FootprintChoice::from_setup(
            &CornerSetup {
                parser: &parser,
                corner: Corner::FrontLeft,
            },
            natural,
            rows,
        )
    }

    /// Regression check: resolves legacy footprint modes and precedence.
    #[test]
    fn resolves_legacy_footprint_modes_and_precedence() {
        assert_eq!(
            select(false, 8, &[]).geometry,
            GeometryChoice::Geometric
        );
        assert_eq!(
            select(false, 8, &[("use_tensioned_ring_patch", 1.)]).geometry,
            GeometryChoice::PrescribedRing
        );
        assert_eq!(
            select(true, 8, &[]).geometry,
            GeometryChoice::ConstructionMembrane {
                correction: None,
                taper: 0.
            }
        );
        assert_eq!(
            select(true, 8, &[("use_load_closed_footprint", 1.)]).geometry,
            GeometryChoice::NaturalRing(RingBoundary::LoadClosed)
        );
        let both = select(
            true,
            8,
            &[
                ("use_tensioned_ring_patch", 1.),
                ("use_load_closed_footprint", 1.),
                ("use_projected_shell_pressure", 1.),
                ("use_shell_contact_roll", 1.),
            ],
        );
        assert_eq!(
            both.geometry,
            GeometryChoice::NaturalRing(RingBoundary::FreeArc)
        );
        assert_eq!(both.projection, ProjectionChoice::Membrane);
        assert_eq!(
            select(true, 8, &[("use_clt_bending_patch", 1.)]).geometry,
            GeometryChoice::ConstructionMembrane {
                correction: Some(MembraneCorrection::CltBending),
                taper: 0.
            }
        );
    }

    /// Regression check: pressure projection and roll are resolved independently.
    #[test]
    fn pressure_projection_and_roll_are_resolved_independently() {
        let projected = select(
            true,
            8,
            &[
                ("use_load_closed_footprint", 1.),
                ("use_projected_shell_pressure", 1.),
                ("use_shell_contact_roll", 1.),
            ],
        );
        assert_eq!(
            projected.geometry,
            GeometryChoice::NaturalRing(RingBoundary::LoadClosed)
        );
        assert_eq!(
            projected.projection,
            ProjectionChoice::Projected {
                coupled: false,
                roll: true
            }
        );
        let coupled = select(true, 8, &[("use_coupled_shell_contact", 1.)]);
        assert_eq!(
            coupled.geometry,
            GeometryChoice::ConstructionMembrane {
                correction: Some(MembraneCorrection::Casing),
                taper: 0.
            }
        );
        assert_eq!(
            coupled.projection,
            ProjectionChoice::Projected {
                coupled: true,
                roll: false
            }
        );
        assert_eq!(
            select(true, 8, &[("use_shell_contact_roll", 1.)]).projection,
            ProjectionChoice::Membrane
        );
    }

    /// Regression check: rejects incompatible footprint settings before precomputation.
    #[test]
    fn rejects_incompatible_footprint_settings_before_precomputation() {
        use std::panic::catch_unwind;
        let incompatible: &[(bool, usize, &[(&str, f64)])] = &[
            (false, 8, &[("use_membrane_casing_patch", 1.)]),
            (false, 8, &[("use_projected_shell_pressure", 1.)]),
            (false, 8, &[("use_load_closed_footprint", 1.)]),
            (false, 8, &[("membrane_pressure_taper", 0.1)]),
            (true, 3, &[("use_coupled_shell_contact", 1.)]),
            (true, 17, &[("use_coupled_shell_contact", 1.)]),
            (
                true,
                8,
                &[
                    ("use_coupled_shell_contact", 1.),
                    ("membrane_pressure_taper", 0.1),
                ],
            ),
            (
                true,
                8,
                &[
                    ("use_coupled_shell_contact", 1.),
                    ("use_load_closed_footprint", 1.),
                ],
            ),
            (
                true,
                8,
                &[("use_clt_bending_patch", 1.), ("use_tensioned_ring_patch", 1.)],
            ),
        ];
        for &(natural, rows, flags) in incompatible {
            assert!(
                catch_unwind(|| select(natural, rows, flags)).is_err(),
                "{flags:?}"
            );
        }
    }
}
