//! Pneumos component selection and initialisation, not runtime orchestration.
//!
//! Defines the compile-time combinations Configured, Forma, Arcus and Corona, and initialises
//! their shared construction, contact and structural properties. See the Pneumos container in
//! the parent module for evaluation order and bus ownership.

use super::{
    AltusConfigured, AltusModel, AltusSpring, CornerSetup, CrownTiber, NaturalConstruction, NaturalSection,
    Orma, OrmaCrown, OrmaModel, OrmaShell, Tiber, TiberLumped, TiberModel, TiberRing,
};
use crate::bus::TyreData;
use fabrica::ModelType;
use std::{fmt::Debug, marker::PhantomData};

/// Choose the contact, structure and loaded-radius types at compile time. Initialisation
/// may solve a natural section or read a crown and component properties.
pub trait PneumosVariant: Debug {
    type Contact: OrmaModel;
    type Structure: TiberModel;
    type Radius: AltusModel;

    /// Initialise the selected contact, structure and construction using the corner setup; return a
    /// natural section if one is solved.
    fn initialise<M: ModelType>(
        contact: &mut Self::Contact,
        structure: &mut Self::Structure,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        tread_thickness: f64, // [m] tread thickness
    ) -> Option<NaturalSection>;
}

/// Compatibility for callers that use construction.enabled in old setups.
#[derive(Debug)]
pub struct Configured;

/// Inflated shape and belt support derived from construction.
#[derive(Debug)]
pub struct Forma<R: AltusModel = AltusConfigured>(PhantomData<R>);

/// Prescribed inflated geometry with independently selected structure and vertical law.
#[derive(Debug)]
pub struct PrescribedCrown<S: CrownTiber, R: AltusModel = AltusSpring>(PhantomData<(S, R)>);

/// Prescribed crown with a Nakajima-type flexural ring.
pub type Arcus = PrescribedCrown<TiberRing>;

/// Prescribed crown with lumped carcass stiffnesses.
pub type Corona = PrescribedCrown<TiberLumped>;

impl PneumosVariant for Configured {
    type Contact = Orma;
    type Structure = Tiber;
    type Radius = AltusConfigured;

    /// Initialise the selected contact, structure and construction using the corner setup; return a
    /// natural section if one is solved.
    fn initialise<M: ModelType>(
        contact: &mut Self::Contact,
        structure: &mut Self::Structure,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        tread_thickness: f64, // [m] tread thickness
    ) -> Option<NaturalSection> {
        structure.parametrise::<M>(data, setup);
        if setup.get("construction.enabled", 0.0) >= 0.5 {
            return Some(initialise_construction::<M>(
                contact,
                structure,
                data,
                setup,
                tread_thickness,
                false,
            ));
        }
        contact.parametrise::<M>(data, setup, structure.belt_width, None, None);
        None
    }
}

impl<R: AltusModel> PneumosVariant for Forma<R> {
    type Contact = OrmaShell;
    type Structure = Tiber;
    type Radius = R;

    /// Initialise the selected contact, structure and construction using the corner setup; return a
    /// natural section if one is solved.
    fn initialise<M: ModelType>(
        contact: &mut Self::Contact,
        structure: &mut Self::Structure,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        tread_thickness: f64, // [m] tread thickness
    ) -> Option<NaturalSection> {
        structure.parametrise::<M>(data, setup);
        Some(initialise_construction::<M>(
            &mut contact.0,
            structure,
            data,
            setup,
            tread_thickness,
            true,
        ))
    }
}

impl<S: CrownTiber, R: AltusModel> PneumosVariant for PrescribedCrown<S, R> {
    type Contact = OrmaCrown;
    type Structure = S;
    type Radius = R;

    /// Initialise the selected contact, structure and construction using the corner setup; return a
    /// natural section if one is solved.
    fn initialise<M: ModelType>(
        contact: &mut Self::Contact,
        structure: &mut Self::Structure,
        data: &mut TyreData<M>,
        setup: &CornerSetup<'_>,
        _tread_thickness: f64,
    ) -> Option<NaturalSection> {
        structure.parametrise_crown::<M>(data, setup);
        contact.parametrise::<M>(data, setup, structure.belt_properties().width);
        None
    }
}

/// Solve the reference inflated construction and pass its geometry and compliance to the wheel,
/// Tiber and Orma.
fn initialise_construction<M: ModelType>(
    contact: &mut Orma,
    structure: &mut Tiber,
    data: &mut TyreData<M>,
    setup: &CornerSetup<'_>,
    tread_thickness: f64, // [m] tread thickness
    require_shell: bool,
) -> NaturalSection {
    let construction = NaturalConstruction::from_setup(setup, tread_thickness);
    let section = construction
        .solve(setup.get("inflation_pressure", 200_000.0))
        .expect("could not initialise natural tyre construction");

    data.r = M::c(section.radius);
    let non_tyre_mass = setup.get("construction.non_tyre_unsprung_mass", -1.0); // [kg] unsprung mass excluding tyre
    let non_tyre_inertia = setup.get("construction.non_tyre_spin_inertia", -1.0); // [kg m²] wheel spin inertia excluding tyre
    if non_tyre_mass >= 0.0 {
        data.m = M::c(non_tyre_mass + section.tyre_mass);
    }
    if non_tyre_inertia >= 0.0 {
        data.j = M::c(non_tyre_inertia + section.tyre_spin_inertia);
    }
    let shear_meridian = (require_shell || setup.get("use_laminate_shear", 1.0) >= 0.5).then(|| {
        construction
            .contact_meridian(&section)
            .expect("could not initialise the belt shear meridian")
    });
    structure.use_natural_section(
        &section,
        &construction,
        setup,
        shear_meridian.as_ref(),
    );
    contact.parametrise::<M>(
        data,
        setup,
        structure.belt_width,
        Some(&section),
        shear_meridian.as_ref(),
    );
    section
}

pub use self::Arcus as NakajimaRing;
pub use self::Configured as Legacy;
pub use self::Corona as CrownLumped;
pub use self::Forma as NaturalShape;
pub use self::PneumosVariant as TyreVariant;
