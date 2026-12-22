//! Contact interfaces and concrete Orma strategies.
//!
//! Implements the common bus-based geometry, pressure and deformation operations for
//! configured, crown-only and construction-based tyres; only the selected strategy computes
//! the corresponding physical response.

use super::{
    configured_rows, midspan_pressures, pressure_centre, read_crown, reset_contact,
    ContactGeometry, ContactPassage, ContactPatch, ContactRib, Crown, LongitudinalPressure,
    NormalLaw, SectionPatch, DEFAULT_ROWS, FRONT_CROWN,
};
use crate::{
    bus::TyreData,
    pneumos::{primitive_base, Compound, CornerSetup, LowSpeedContact},
};
use fabrica::ModelType;
use prodeodiff::Scalar;
use std::fmt::Debug;

/// The solved contact interface consumed by the rolling and stationary brush.
///
/// The scalar type remains generic, so geometry and rib loads can carry
/// derivatives. A passage prepared during the vehicle's first tyre stage is
/// reused during its force stage.
pub trait OrmaModel: Debug + Default {
    /// Evaluate the selected contact geometry and publish its dimensions on the bus.
    fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepare: bool,
    ) -> Option<ContactPassage<M::Value>>;

    /// Return the brush contact passage, including rib loads and pressure information.
    fn passage<M: ModelType>(&self, data: &TyreData<M>) -> ContactPassage<M::Value>;

    /// Publish the lateral normal-pressure centre [m] from the actual rib loads.
    fn pressure_centre<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: &ContactPassage<M::Value>,
    );

    /// Reuse the prepared footprint or evaluate the current one before applying force-dependent
    /// deformation.
    fn force_passage<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepared: Option<ContactPassage<M::Value>>,
    ) -> ContactPassage<M::Value> {
        prepared.unwrap_or_else(|| self.passage::<M>(data))
    }

    /// Apply the selected contact deformation to the passage using the current bus state.
    fn deform<M: ModelType>(
        &self,
        _data: &mut TyreData<M>,
        passage: ContactPassage<M::Value>,
        _compound: &Compound,
        _belt_width: f64,
    ) -> ContactPassage<M::Value> {
        passage
    }

    /// Longitudinal profile used for membrane and load-closed passages.
    fn longitudinal_pressure(&self) -> &LongitudinalPressure {
        LongitudinalPressure::parabolic()
    }

    /// Evaluate the cell-averaged pressure for the chosen contact law.
    ///
    /// `pressure_shape` is the exact cell average of the unit-mean profile.
    /// A custom law must preserve the normal load of the rib.
    fn panel_pressure<M: ModelType>(
        mean: M::Value,
        half_length: M::Value, // [m] contact half-chord
        midpoint: M::Value,
        step: M::Value,
        pressure_shape: f64,
        pressure_curvature: Option<M::Value>,
    ) -> M::Value {
        ContactPatch::passage_pressure::<M>(
            mean,
            half_length,
            midpoint,
            step,
            pressure_shape,
            pressure_curvature,
        )
    }

    /// Return the selected midspan pressure [Pa] for the requested rib.
    fn midspan_pressure<M: ModelType>(
        &self,
        data: &TyreData<M>,
    ) -> Vec<(ContactRib<M::Value>, M::Value)> {
        midspan_pressures::<M, Self>(
            self.passage::<M>(data),
            self.longitudinal_pressure().midspan_factor(),
        )
    }
}

/// Contact on an inflated, construction-derived section.
#[derive(Debug, Clone, Default)]
pub struct OrmaShell(pub(crate) ContactPatch);

impl OrmaShell {
    /// Evaluate the selected footprint section geometry from the bus.
    fn section<M: ModelType>(&self, data: &TyreData<M>) -> SectionPatch<M::Value> {
        self.0
            .build_section::<M, true>(data)
            .expect("construction contact has a section")
    }

    /// Diagnostic nominal passage and material displacement profiles under
    /// normal loading alone. Use the same unrolled pressure and shell
    /// compliance as the production force stage, without a brush traversal.
    /// The caller must first evaluate kinematics and vertical force.
    pub fn normal_load_flattening_passage<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
    ) -> Option<ContactPassage<M::Value>> {
        let flattening = self.0.shell_projection()?.flattening.as_ref()?;
        let mut passage = self.force_passage::<M>(data, None);
        let field = normal_load_field::<M, true>(&self.0, flattening, data, &passage)?;
        passage.shell_flattening = Some(flattening.profiles(field, &passage));
        Some(passage)
    }

    /// Return the selected midspan pressure [Pa] for the requested rib.
    pub fn midspan_pressure<M: ModelType>(
        &self,
        data: &TyreData<M>,
    ) -> Vec<(ContactRib<M::Value>, M::Value)> {
        OrmaModel::midspan_pressure::<M>(self, data)
    }

    /// Return the ring outline when this contact variant supports it.
    pub fn tensioned_ring_outline<M: ModelType>(
        &self,
        data: &TyreData<M>,
        intervals: usize,
    ) -> Vec<(M::Value, M::Value, M::Value)> {
        self.0.tensioned_ring_outline::<M>(data, intervals)
    }

    /// Return the unloaded crown drop [m] at lateral position y [m].
    pub fn crown_drop<M: ModelType>(&self, y: M::Value) -> M::Value {
        self.0.crown_drop::<M>(y)
    }
}

impl OrmaModel for OrmaShell {
    /// Borrow the normalized longitudinal pressure law for this contact strategy.
    fn longitudinal_pressure(&self) -> &LongitudinalPressure {
        &self.0.longitudinal_pressure
    }

    /// Evaluate the selected contact geometry and publish its dimensions on the bus.
    fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepare: bool,
    ) -> Option<ContactPassage<M::Value>> {
        self.0.evaluate_for::<M, true>(data, prepare)
    }

    /// Return the brush contact passage, including rib loads and pressure information.
    fn passage<M: ModelType>(&self, data: &TyreData<M>) -> ContactPassage<M::Value> {
        self.0.section_passage::<M>(data, self.section::<M>(data))
    }

    /// Publish the lateral normal-pressure centre [m] from the actual rib loads.
    fn pressure_centre<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: &ContactPassage<M::Value>,
    ) {
        self.0.pressure_centre::<M>(data, passage);
    }

    /// Reuse the prepared footprint or evaluate the current one before applying force-dependent
    /// deformation.
    fn force_passage<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepared: Option<ContactPassage<M::Value>>,
    ) -> ContactPassage<M::Value> {
        force_passage::<M, Self>(self, self.0.shell_roll(), data, prepared)
    }

    /// Apply the selected contact deformation to the passage using the current bus state.
    fn deform<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: ContactPassage<M::Value>,
        compound: &Compound,
        belt_width: f64, // [m] full belt width
    ) -> ContactPassage<M::Value> {
        deform::<M, true>(&self.0, data, passage, compound, belt_width)
    }
}

impl OrmaModel for ContactPatch {
    /// Borrow the normalized longitudinal pressure law for this contact strategy.
    fn longitudinal_pressure(&self) -> &LongitudinalPressure {
        &self.longitudinal_pressure
    }

    /// Evaluate the selected contact geometry and publish its dimensions on the bus.
    fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepare: bool,
    ) -> Option<ContactPassage<M::Value>> {
        self.evaluate::<M>(data, prepare)
    }

    /// Return the brush contact passage, including rib loads and pressure information.
    fn passage<M: ModelType>(&self, data: &TyreData<M>) -> ContactPassage<M::Value> {
        self.passage::<M>(data)
    }

    /// Publish the lateral normal-pressure centre [m] from the actual rib loads.
    fn pressure_centre<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: &ContactPassage<M::Value>,
    ) {
        self.pressure_centre::<M>(data, passage)
    }

    /// Reuse the prepared footprint or evaluate the current one before applying force-dependent
    /// deformation.
    fn force_passage<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepared: Option<ContactPassage<M::Value>>,
    ) -> ContactPassage<M::Value> {
        force_passage::<M, Self>(self, self.shell_roll(), data, prepared)
    }

    /// Apply the selected contact deformation to the passage using the current bus state.
    fn deform<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: ContactPassage<M::Value>,
        compound: &Compound,
        belt_width: f64, // [m] full belt width
    ) -> ContactPassage<M::Value> {
        deform::<M, false>(self, data, passage, compound, belt_width)
    }
}

/// Reuse the prepared footprint or evaluate the current one before applying force-dependent
/// deformation.
fn force_passage<M: ModelType, C: OrmaModel>(
    contact: &C,
    shell_roll: bool,
    data: &mut TyreData<M>,
    prepared: Option<ContactPassage<M::Value>>,
) -> ContactPassage<M::Value> {
    prepared
        .or_else(|| {
            if shell_roll {
                contact.evaluate::<M>(data, true)
            } else {
                None
            }
        })
        .unwrap_or_else(|| contact.passage::<M>(data))
}

/// Apply the selected contact deformation to the passage using the current bus state.
fn deform<M: ModelType, const CONSTRUCTION: bool>(
    contact: &ContactPatch,
    data: &mut TyreData<M>,
    passage: ContactPassage<M::Value>,
    compound: &Compound,
    belt_width: f64, // [m] full belt width
) -> ContactPassage<M::Value> {
    // Separate pure normal pressure response from the existing shear-driven
    // roll. Their displacement fields are superposed in the brush kinematics.
    let flattening = contact.shell_projection().and_then(|shell| shell.flattening.as_ref());
    let field = flattening.and_then(|flattening| {
        normal_load_field::<M, CONSTRUCTION>(contact, flattening, data, &passage)
    });
    let mut passage = deform_roll::<M, CONSTRUCTION>(contact, data, passage, compound, belt_width);
    if let (Some(flattening), Some(field)) = (flattening, field) {
        passage.shell_flattening = Some(flattening.profiles(field, &passage));
    }
    passage
}

/// Reconstruct the normal-loaded Fourier field using the nominal passage;
/// its load harmonics and reference-tangent response are identical for the
/// production brush and the standalone normal-load diagnostic.
fn normal_load_field<M: ModelType, const CONSTRUCTION: bool>(
    contact: &ContactPatch,
    flattening: &super::projection::flattening::ShellFlattening,
    data: &TyreData<M>,
    passage: &ContactPassage<M::Value>,
) -> Option<super::projection::flattening::FlatteningField<M::Value>> {
    let section = contact.build_section::<M, CONSTRUCTION>(data)?;
    Some(flattening.field(
        passage,
        &contact.longitudinal_pressure,
        section.radius,
        section.half_width,
        section.crown,
        [section.camber_sin, section.camber_cos],
    ))
}

/// Apply the shell roll response before the brush force evaluation.
fn deform_roll<M: ModelType, const CONSTRUCTION: bool>(
    contact: &ContactPatch,
    data: &mut TyreData<M>,
    mut passage: ContactPassage<M::Value>,
    compound: &Compound,
    belt_width: f64, // [m] full belt width
) -> ContactPassage<M::Value> {
    if !contact.shell_roll() || data.f_z <= M::c(0.0) {
        return passage;
    }
    let Some(mut section) = passage
        .section
        .take()
        .or_else(|| contact.build_section::<M, CONSTRUCTION>(data))
    else {
        return passage;
    };
    // Approximate lateral traction by the unrolled rib pressure carrying
    // the friction-limited carcass resultant.
    let force = LowSpeedContact::roll_force::<M>(data, compound, &passage, belt_width);
    let roll = passage
        .nominal_roll
        .unwrap_or_else(|| contact.pressure_weighted_roll::<M>(&section, &passage, true));
    let shear_roll = roll * (force / data.f_z);
    let initial = data.contact_patch_ring_depth.to_f64();
    data.contact_patch_shear_roll = shear_roll;
    section.shear_roll = shear_roll;
    let passage = contact
        .solve_section::<M>(data, section, true, true, Some(initial))
        .unwrap_or(passage);
    data.contact_patch_shell_roll =
        shear_roll + contact.pressure_weighted_roll::<M>(&section, &passage, false);
    passage
}

/// Geometric cambered contact with a supplied inflated crown and normal foundation.
#[derive(Debug, Clone)]
pub struct OrmaCrown {
    nrows: usize,
    belt_width: f64, // [m] full belt width
    crown: Crown,
    longitudinal_pressure: LongitudinalPressure,
    normal_foundation: f64, // [Pa/m] additional normal stress per indentation
    camber_sign: f64, // [-] sign of camber convention
}

impl Default for OrmaCrown {
    /// Initialize the prescribed-crown contact model with its default geometry.
    fn default() -> Self {
        Self {
            nrows: DEFAULT_ROWS,
            belt_width: super::DEFAULT_FRONT_BELT_WIDTH,
            crown: FRONT_CROWN,
            longitudinal_pressure: LongitudinalPressure::default(),
            normal_foundation: 0.0,
            camber_sign: 1.0,
        }
    }
}

impl OrmaCrown {
    /// Read the prescribed-crown contact geometry and pressure law.
    pub(crate) fn parametrise<M: ModelType>(
        &mut self,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        belt_width: f64, // [m] full belt width
    ) {
        self.nrows = configured_rows(setup);
        self.belt_width = belt_width;
        self.crown = read_crown(setup);
        self.longitudinal_pressure = LongitudinalPressure::from_setup(setup);
        self.normal_foundation = setup.get("crown_normal_foundation", 0.0);
        assert!(
            self.normal_foundation.is_finite() && self.normal_foundation >= 0.0,
            "crown_normal_foundation must be finite and nonnegative"
        );
        self.camber_sign = if setup.corner.is_left() { 1.0 } else { -1.0 };
        reset_contact::<M>(data, setup);
    }

    /// Evaluate the selected footprint section geometry from the bus.
    fn section<M: ModelType>(&self, data: &TyreData<M>) -> SectionPatch<M::Value> {
        let camber = (M::c(self.camber_sign) * data.camber) // [rad] wheel camber in the tyre frame
            .max(M::c(-1.0))
            .min(M::c(1.0));
        SectionPatch {
            radius: data.r.max(M::c(1e-6)),
            half_width: M::c(0.5 * self.belt_width),
            crown: self.crown.coefficients.map(M::c),
            camber_sin: camber.sin(),
            camber_cos: camber.cos(),
            shear_roll: M::c(0.0),
            law: NormalLaw::Membrane {
                pressure: ContactPatch::membrane_pressure::<M>(data.inflation_pressure),
                casing: M::c(self.normal_foundation),
            },
            project_road_area: true,
            nested_scalar: !primitive_base::<M>(),
            pressure_taper: 0.0,
            tolerance: Default::default(),
        }
    }

    /// Return the unloaded crown drop [m] at lateral position y [m].
    pub fn crown_drop<M: ModelType>(&self, y: M::Value) -> M::Value {
        Crown::drop(
            self.crown.coefficients.map(M::c),
            y / M::c(0.5 * self.belt_width),
        )
    }

    /// Return the selected midspan pressure [Pa] for the requested rib.
    pub fn midspan_pressure<M: ModelType>(
        &self,
        data: &TyreData<M>,
    ) -> Vec<(ContactRib<M::Value>, M::Value)> {
        OrmaModel::midspan_pressure::<M>(self, data)
    }
}

impl OrmaModel for OrmaCrown {
    /// Borrow the normalized longitudinal pressure law for this contact strategy.
    fn longitudinal_pressure(&self) -> &LongitudinalPressure {
        &self.longitudinal_pressure
    }

    /// Return the local panel-average normal pressure [Pa] for the selected contact strategy.
    fn panel_pressure<M: ModelType>(
        mean: M::Value,
        _half_length: M::Value,
        _midpoint: M::Value,
        _step: M::Value,
        pressure_shape: f64,
        _pressure_curvature: Option<M::Value>,
    ) -> M::Value {
        M::c(pressure_shape) * mean
    }

    /// Evaluate the selected contact geometry and publish its dimensions on the bus.
    fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        prepare: bool,
    ) -> Option<ContactPassage<M::Value>> {
        let (depth, ribs, length, width) = self
            .section::<M>(data)
            .solve_footprint(data.f_z, self.nrows, None);
        data.contact_patch_shear_roll = M::c(0.0);
        data.contact_patch_shell_roll = M::c(0.0);
        let area = ribs.iter().fold(M::c(0.0), |sum, rib| sum + rib.area());
        ContactGeometry::new(depth, length, width, area).publish::<M>(data);
        data.contact_patch_length_unrolled = length;
        prepare.then_some(ContactPassage::from_ribs(ribs, None))
    }

    /// Return the brush contact passage, including rib loads and pressure information.
    fn passage<M: ModelType>(&self, data: &TyreData<M>) -> ContactPassage<M::Value> {
        let ribs =
            self.section::<M>(data)
                .ribs(data.contact_patch_ring_depth, data.f_z, self.nrows);
        ContactPassage::from_ribs(ribs, None)
    }

    /// Publish the lateral normal-pressure centre [m] from the actual rib loads.
    fn pressure_centre<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        passage: &ContactPassage<M::Value>,
    ) {
        pressure_centre::<M>(data, passage, self.camber_sign);
    }
}

pub use self::OrmaCrown as CrownContact;
pub use self::OrmaModel as ContactModel;
pub use self::OrmaShell as ConstructionContact;
