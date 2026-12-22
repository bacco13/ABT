//! Altus — vertical compliance, loaded radius and normal road force.
//!
//! Selects a linear spring or construction-derived shell law; combines elastic support,
//! damping and unilateral road contact. Consumes wheel height and road geometry [m], velocity
//! [m/s] and pressure [Pa]; publishes compression [m], loaded radius [m] and Fz [N].

use super::{CornerSetup, NaturalConstruction, NaturalSection};
use crate::bus::TyreData;
use fabrica::ModelType;
use prodeodiff::Scalar;
use std::{fmt::Debug, sync::Arc};

mod finite;
mod normal_contact;
mod shell;

use shell::{ShellLoadedRadius, ShellModel};

const FORCE_SOFTENING_N: f64 = 1.0e-6; // [N] force regularization scale

/// Elastic vertical law used by a tyre. The tyre applies its common
/// road-normal damper after evaluating the selected law.
pub trait AltusModel: Debug + Default {
    /// Read the selected vertical-law setup and initialise any construction-dependent coefficients.
    fn parametrise(
        &mut self,
        setup: &CornerSetup<'_>,
        section: Option<&NaturalSection>,
        tread_thickness: f64, // [m] tread thickness
    );

    /// Return compression [m] and elastic normal force [N].
    fn elastic_response<M: ModelType>(
        &self,
        data: &TyreData<M>,
        spring_rate: f64, // [N/m] prescribed vertical spring rate
    ) -> (M::Value, M::Value);
}

/// Fixed linear spring for a typed tyre.
#[derive(Debug, Default)]
pub struct AltusSpring;

impl AltusModel for AltusSpring {
    /// Read the selected vertical-law setup and initialise any construction-dependent coefficients.
    fn parametrise(&mut self, setup: &CornerSetup<'_>, _: Option<&NaturalSection>, _: f64) {
        let mode = setup.get_string("loaded_radius_model", "spring");
        assert_eq!(
            mode,
            "spring",
            "tyres.{} only supports the spring loaded-radius model",
            setup.corner().name()
        );
    }

    /// Return the nonnegative geometric compression [m] and corresponding elastic normal force [N].
    fn elastic_response<M: ModelType>(
        &self,
        data: &TyreData<M>,
        spring_rate: f64, // [N/m] prescribed vertical spring rate
    ) -> (M::Value, M::Value) {
        let compression = data.r - data.r_loaded; // [m] normal geometric indentation
        (compression, compression * M::c(spring_rate))
    }
}

/// Fixed finite-shell fit for a typed construction tyre.
#[derive(Debug, Default)]
pub struct AltusShell(Option<Arc<ShellLoadedRadius>>);

impl AltusShell {
    /// Initialize the configured Altus normal contact strategy.
    fn new(
        setup: &CornerSetup<'_>,
        section: Option<&NaturalSection>,
        tread_thickness: f64, // [m] tread thickness
        mode: ShellModel,
    ) -> Self {
        let section = section.unwrap_or_else(|| {
            panic!(
                "tyres.{}: shell loaded radius requires a natural tyre construction",
                setup.corner().name()
            )
        });
        let construction = NaturalConstruction::from_setup(setup, tread_thickness);
        Self(Some(
            ShellLoadedRadius::new(&construction, section, mode)
                .expect("could not initialise shell loaded radius"),
        ))
    }
}

impl AltusModel for AltusShell {
    /// Read the selected vertical-law setup and initialise any construction-dependent coefficients.
    fn parametrise(
        &mut self,
        setup: &CornerSetup<'_>,
        section: Option<&NaturalSection>,
        tread_thickness: f64, // [m] tread thickness
    ) {
        let mode = setup.get_string("loaded_radius_model", "shell");
        assert_eq!(
            mode,
            "shell",
            "tyres.{} has the typed finite-shell loaded-radius model",
            setup.corner().name()
        );
        *self = Self::new(
            setup,
            section,
            tread_thickness,
            ShellModel::Finite,
        );
    }

    /// Return the nonnegative geometric compression [m] and corresponding elastic normal force [N].
    fn elastic_response<M: ModelType>(&self, data: &TyreData<M>, _: f64) -> (M::Value, M::Value) {
        let shell = self
            .0
            .as_ref()
            .expect("parametrise shell loaded radius before evaluating it");
        // The normal law is fitted upright. Project the road-to-hub
        // height back to the upright equivalent before evaluating it.
        let upright_height = data.r_loaded / data.camber.cos();
        shell.evaluate(
            upright_height,
            data.inflation_pressure,
            data.omega,
        )
    }
}

/// Select the elastic law per corner when parametrising from a setup.
#[derive(Debug, Default)]
pub struct AltusConfigured(Option<AltusShell>);

impl AltusModel for AltusConfigured {
    /// Read the selected vertical-law setup and initialise any construction-dependent coefficients.
    fn parametrise(
        &mut self,
        setup: &CornerSetup<'_>,
        section: Option<&NaturalSection>,
        tread_thickness: f64, // [m] tread thickness
    ) {
        let mode = match setup
            .get_string("loaded_radius_model", "spring")
            .as_str()
        {
            "spring" => None,
            "shell" => Some(ShellModel::Finite),
            "shell_linear" => Some(ShellModel::LinearFit),
            "shell_direct" => Some(ShellModel::LinearContact),
            mode => panic!(
                "unknown loaded_radius_model for {}: {mode}",
                setup.corner().name()
            ),
        };
        self.0 = mode.map(|mode| AltusShell::new(setup, section, tread_thickness, mode));
    }

    /// Return the nonnegative geometric compression [m] and corresponding elastic normal force [N].
    fn elastic_response<M: ModelType>(
        &self,
        data: &TyreData<M>,
        spring_rate: f64, // [N/m] prescribed vertical spring rate
    ) -> (M::Value, M::Value) {
        match &self.0 {
            Some(shell) => shell.elastic_response::<M>(data, spring_rate),
            None => AltusSpring.elastic_response::<M>(data, spring_rate),
        }
    }
}

/// Vertical carcass spring and damper, with the loaded radius kept on the bus.
#[derive(Debug, Clone)]
pub struct Altus {
    pub k_z: f64, // [N/m] vertical spring stiffness
    pub c_z: f64, // [N s/m] vertical damping
}

impl Default for Altus {
    /// Use the default vertical spring-damper and configured normal-law settings.
    fn default() -> Self {
        Self {
            k_z: 300_000.0,
            c_z: 3_000.0,
        }
    }
}

impl Altus {
    /// Read the selected vertical-law setup and initialise any construction-dependent coefficients.
    pub(crate) fn parametrise<M: ModelType>(&mut self, data: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        let defaults = Self::default();
        self.k_z = setup.get("k_z", defaults.k_z).max(0.0); // [N/m] vertical stiffness
        self.c_z = setup.get("c_z", defaults.c_z).max(0.0); // [N s/m] vertical damping
        data.k_z = M::c(self.k_z);
        data.c_z = M::c(self.c_z);
        data.r_loaded = data.r;
    }

    /// Publish loaded radius [m], contact compression [m] and damped unilateral normal force [N] to
    /// the corner bus.
    pub(super) fn evaluate<M: ModelType>(
        &self,
        data: &mut TyreData<M>,
        (compression, elastic_force): (M::Value, M::Value),
    ) {
        data.dz = compression;
        // Wheel and corner velocities are upward-positive.
        // Retain the damper based on relative hub motion.
        data.dz_dot = -(data.w + data.w_corner - data.ground_rise); // [m/s] positive compression rate
        data.contact = if data.dz > M::c(0.0) { M::c(1.0) } else { M::c(0.0) };
        data.f_z = self.damped_force::<M>(data.dz, elastic_force, data.dz_dot);
    }

    /// Spring-damper normal force. Compression is `r - r_loaded`; positive
    /// compression and positive compression rate produce positive `f_z`.
    /// The smooth positive part avoids a hard contact switch and leaves zero
    /// load finite for the patch and brush calculations.
    pub fn vertical_force<M: ModelType>(
        &self,
        compression: M::Value,      // [m] unloaded minus loaded radius
        compression_rate: M::Value, // [m/s] positive compression velocity
    ) -> M::Value {
        self.damped_force::<M>(
            compression,
            compression * M::c(self.k_z),
            compression_rate,
        )
    }

    /// Unilateral spring/damper contact with a smooth positive-part ramp.
    /// F_raw=F_elastic+c_z*dz_dot [N], c_z [N s/m].
    /// For positive compression and force, F_comp=F_raw²/sqrt(F_raw²+eps_F²).
    /// The remaining geometric ramp suppresses damping force before contact.
    /// No tensile normal force is allowed after lift-off.
    fn damped_force<M: ModelType>(
        &self,
        compression: M::Value,      // [m] normal geometric indentation
        elastic_force: M::Value,    // [N] elastic normal support before damping
        compression_rate: M::Value, // [m/s] normal compression velocity
    ) -> M::Value {
        let raw_force = elastic_force + compression_rate * M::c(self.c_z); // [N] elastic plus damping force before unilateral limit
        let softness = M::c(FORCE_SOFTENING_N); // [N] normal-force regularization
        if compression <= M::c(0.0) || raw_force <= M::c(0.0) {
            return M::c(0.0);
        }
        // The positive-part approximation is monotone and has zero slope at
        // zero. A short geometric ramp eliminates damper force before contact.
        let root = (raw_force * raw_force + softness * softness).sqrt(); // [N] smooth norm of the signed normal reaction
        let compressive_force = raw_force * raw_force / root; // [N] nonnegative compressive reaction
        let contact_length = M::c(FORCE_SOFTENING_N / self.k_z.max(1.0)); // [m] numerical transition scale
        let compression_squared = compression * compression; // [m²] squared normal approach
        let contact_weight = // [-] smooth contact activation weight
            compression_squared / (compression_squared + contact_length * contact_length); // [-] smooth contact activation weight
        compressive_force * contact_weight
    }
}

pub use self::Altus as LoadedRadius;
pub use self::AltusConfigured as ConfiguredLoadedRadius;
pub use self::AltusModel as LoadedRadiusModel;
pub use self::AltusShell as ShellRadius;
pub use self::AltusSpring as SpringRadius;
