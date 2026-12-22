//! Tiber initialisation: prescribed geometry, calibration and natural-shell condensation.
//! Resolves setup defaults, derives belt stiffness, and precomputes modal responses.
//! Runtime stiffness, force memory and deformation remain in the other Tiber modules.

use super::fourier::{LiveShear, ShearCoefficients, WidthShear};
use super::longitudinal::LongitudinalCompliance;
use super::{fourier, passage, LaminateShear, RelaxationModel, Tiber};
use crate::bus::TyreData;
use crate::pneumos::{
    natural::ContactMeridian,
    orma,
    parameters::{DEFAULT_FRONT_BELT_WIDTH, DEFAULT_REAR_BELT_WIDTH},
    CornerSetup, NaturalConstruction, NaturalSection,
};
use fabrica::ModelType;

/// Setup-less Tiber has 0.5 m lengths for standalone examples. Historical
/// JSON setups without explicit lengths use these [lateral, longitudinal, yaw]
/// fallbacks [m]. Keep the two behaviours deliberately distinct.
const LEGACY_SETUP_RELAXATION: [f64; 3] = [0.30, 0.25, 0.20];

impl Tiber {
    /// Read carcass stiffness, belt geometry/material, spin-slip factors and relaxation parameters.
    pub(crate) fn parametrise<M: ModelType>(&mut self, d: &mut TyreData<M>, setup: &CornerSetup<'_>) {
        passage::initialise();
        let defaults = Self::default();
        self.natural_tension_per_pa = None;
        self.laminate_shear = None;
        self.belt_bending_rigidity_factor = 1.0;
        self.lateral_stiffness_scale = setup.modifier("k_lat");
        self.torsional_stiffness_scale = setup.modifier("k_tors");
        self.bending_compliance_scale = 1.0 / setup.modifier("k_bend");
        self.k_lateral = setup
            .get("k_lateral", defaults.k_lateral)
            .max(1.0e-9); // [N/m] lateral stiffness
        self.k_longitudinal = setup
            .get("k_longitudinal", defaults.k_longitudinal)
            .max(1.0e-9); // [N/m] longitudinal stiffness
        self.k_lateral_pressure_slope = setup.get(
            "k_lateral_pressure_slope",
            defaults.k_lateral_pressure_slope,
        ); // [N/m/Pa] lateral k_1
        self.k_longitudinal_pressure_slope = setup.get(
            "k_longitudinal_pressure_slope",
            defaults.k_longitudinal_pressure_slope,
        ); // [N/m/Pa] longitudinal k_1
        self.read_belt_and_camber(setup, &defaults);
        self.read_relaxation(setup, &defaults);
        d.relaxation_length_lateral = M::c(self.relaxation_length_lateral);
        d.relaxation_length_longitudinal = M::c(self.relaxation_length_longitudinal);
        d.relaxation_length_torsional = M::c(self.relaxation_length_torsional);
    }

    /// Read the prescribed belt construction, strain and camber settings.
    fn read_belt_and_camber(&mut self, setup: &CornerSetup<'_>, defaults: &Self) {
        self.belt_thickness = setup
            .get("belt_thickness", defaults.belt_thickness)
            .max(1.0e-9); // [m] belt thickness
        let default_width = if setup.corner.is_front() {
            DEFAULT_FRONT_BELT_WIDTH
        } else {
            DEFAULT_REAR_BELT_WIDTH
        }; // [m] axle width
        self.belt_width = setup.get("belt_width", default_width).max(1.0e-9); // [m] belt width
        self.belt_e = setup.get("belt_E", defaults.belt_e).max(1.0e-9); // [Pa] belt modulus
        self.belt_density = setup
            .get("belt_density", defaults.belt_density)
            .max(0.0); // [kg/m^3] effective belt density
        self.belt_axial_stiffness_factor = setup
            .get(
                "belt_axial_stiffness_factor",
                defaults.belt_axial_stiffness_factor,
            )
            .max(1.0e-9); // [-] axial rigidity calibration
        self.belt_strain_factor = setup
            .get("belt_strain_factor", defaults.belt_strain_factor)
            .max(0.0); // [-] strain calibration
        self.use_longitudinal_belt_foundation = setup.get(
            "use_longitudinal_belt_foundation",
            f64::from(defaults.use_longitudinal_belt_foundation),
        ) >= 0.5;
        self.ply_steer_angle = setup.get("ply_steer_angle", defaults.ply_steer_angle); // [rad] ply steer
        self.conicity_camber_angle = setup.get(
            "conicity_camber_angle",
            defaults.conicity_camber_angle,
        ); // [rad] conicity
        self.camber_radius_reduction = setup.get(
            "eps_gamma_x",
            setup.get(
                "camber_radius_reduction",
                defaults.camber_radius_reduction,
            ),
        );
        self.camber_curvature_reduction = setup.get(
            "eps_gamma_y",
            setup.get(
                "camber_curvature_reduction",
                defaults.camber_curvature_reduction,
            ),
        );
        self.camber_lateral_roll_factor = setup.get(
            "camber_lateral_roll_factor",
            defaults.camber_lateral_roll_factor,
        ); // [-] epsyrgamma
        self.lateral_force_arm_reduction = setup.get(
            "lateral_force_arm_reduction",
            defaults.lateral_force_arm_reduction,
        ); // [-] epsyFy
        self.longitudinal_force_yaw_arm_reduction = setup.get(
            "longitudinal_force_yaw_arm_reduction",
            defaults.longitudinal_force_yaw_arm_reduction,
        ); // [-] epsyprime

        // Lateral offset y0 [m] of the force application point.
        self.lateral_offset = setup.get("lateral_offset", defaults.lateral_offset);
    }

    /// Read the relaxation strategy, length scales [m] and standstill speed [m/s].
    fn read_relaxation(&mut self, setup: &CornerSetup<'_>, defaults: &Self) {
        self.relaxation_model = RelaxationModel::from_setup(setup);
        self.relaxation_minimum_length = setup.get_shared(
            "relaxation_minimum_length",
            defaults.relaxation_minimum_length,
        );
        assert!(
            self.relaxation_minimum_length.is_finite() && self.relaxation_minimum_length > 0.0,
            "relaxation_minimum_length must be positive and finite [m]"
        );
        self.relaxation_length_lateral = setup
            .get(
                "relaxation_length_lateral",
                LEGACY_SETUP_RELAXATION[0],
            )
            .max(1.0e-9); // [m] lateral relaxation
        self.relaxation_length_longitudinal = setup
            .get(
                "relaxation_length_longitudinal",
                LEGACY_SETUP_RELAXATION[1],
            )
            .max(1.0e-9); // [m] longitudinal relaxation
        self.relaxation_length_torsional = setup
            .get(
                "relaxation_length_torsional",
                LEGACY_SETUP_RELAXATION[2],
            )
            .max(1.0e-9); // [m] yaw relaxation
        self.standstill_speed = setup
            .get("standstill_speed", defaults.standstill_speed)
            .max(1.0e-9); // [m/s] speed regularisation
    }

    /// Replace prescribed belt and casing properties with those from the inflated natural section
    /// and optional shell modal response.
    pub(crate) fn use_natural_section(
        &mut self,
        section: &NaturalSection,
        construction: &NaturalConstruction,
        setup: &CornerSetup<'_>,
        meridian: Option<&ContactMeridian>,
    ) {
        self.belt_width = section.belt_width;
        self.belt_thickness = 2.0 * construction.belt.thickness;
        self.belt_e = section.belt_ea / (self.belt_width * self.belt_thickness);
        let use_width = meridian.is_some() && setup.get("use_belt_width_warp", 0.0) >= 0.5;
        let bending_factor = setup.get("construction.belt.bending_rigidity_factor", 1.0);
        self.belt_bending_rigidity_factor = if use_width {
            setup.get(
                "construction.belt.warp_bending_rigidity_factor",
                bending_factor,
            )
        } else {
            bending_factor
        };
        assert!(
            self.belt_bending_rigidity_factor > 0.0 && self.belt_bending_rigidity_factor <= 1.0,
            "construction.belt.bending_rigidity_factor must be in (0, 1]"
        );
        self.belt_density = construction.belt.density;
        self.belt_strain_factor = 1.0;
        self.belt_axial_stiffness_factor = 1.0;
        self.k_longitudinal = section.longitudinal_stiffness;
        self.k_longitudinal_pressure_slope = 0.0;
        // Invert the existing infinite-beam conversion solely to pass the
        // condensed foundation to exactly the same periodic ring operator.
        let rigidity = self.belt_bending_rigidity();
        self.k_lateral = 8.0 * rigidity * (section.lateral_foundation / (4.0 * rigidity)).powf(0.75);
        self.k_lateral_pressure_slope = 0.0;
        self.natural_tension_per_pa = Some(section.hoop_tension / section.pressure);
        let use_longitudinal_shell = match setup
            .get_shared_string("longitudinal_stiffness_model", "annular")
            .as_str()
        {
            "annular" => false,
            "fourier_shell" => true,
            other => panic!("unknown longitudinal_stiffness_model: {other}"),
        };
        assert!(
            !use_longitudinal_shell || meridian.is_some(),
            "fourier_shell longitudinal stiffness requires the laminate shell"
        );
        if let Some(meridian) = meridian {
            self.cache_shell_response(
                section,
                construction,
                setup,
                meridian,
                use_width,
                use_longitudinal_shell,
            );
        }
    }

    /// Condense and cache the reference Fourier shell, width warp, and optional live shear response.
    /// Reference pressure [Pa], rolling radius [m], and condensed compliance [m/N].
    /// Called only at initialisation; runtime force evaluation uses the cached coefficients.
    fn cache_shell_response(
        &mut self,
        section: &NaturalSection,
        construction: &NaturalConstruction,
        setup: &CornerSetup<'_>,
        meridian: &ContactMeridian,
        use_width: bool,
        use_longitudinal_shell: bool,
    ) {
        let project =
            |section: &NaturalSection, meridian: &ContactMeridian, width_modes, longitudinal_modes| {
                orma::belt_shear_compliance(
                    meridian,
                    section.pressure,
                    section.shoulder_index,
                    fourier::MOMENT_HARMONICS,
                    width_modes,
                    longitudinal_modes,
                )
                .expect("could not condense the belt shear response")
            };
        let modes = if use_width { fourier::HARMONICS } else { 0 };
        let longitudinal_modes = if use_longitudinal_shell {
            fourier::HARMONICS
        } else {
            0
        };
        let response = project(section, meridian, modes, longitudinal_modes);
        let longitudinal =
            use_longitudinal_shell.then(|| LongitudinalCompliance::from_shell(&response.longitudinal));
        let reference = ShearCoefficients::from_shell(&response.primary);
        let width = use_width.then(|| {
            WidthShear::new(
                section.belt_width * 0.5,
                &response.primary,
                &response.width,
            )
        });
        let live = (setup.get("use_live_belt_shear", 0.0) >= 0.5).then(|| {
            let p = section.pressure; // [Pa] reference inflation pressure

            // Initialisation-only pressure and road-speed secants.
            const PRESSURE_FRACTION: f64 = 0.2; // [-] relative pressure sample step for live shear
            const PROBE_SPEED_KPH: f64 = 200.0; // [km/h] rolling speed for the centrifugal-stiffness sample
            let pressure_step = PRESSURE_FRACTION * p; // [Pa] pressure increment for live compliance
            let omega = (PROBE_SPEED_KPH / 3.6) / section.radius; // [rad/s] angular speed
            let evaluate = |pressure, omega| {
                let free = construction
                    .solve_at_spin(pressure, omega)
                    .expect("could not solve the perturbed belt shape");
                let meridian = construction
                    .contact_meridian_at_spin(&free, omega)
                    .expect("could not linearize the perturbed belt shell");
                ShearCoefficients::from_shell(&project(&free, &meridian, 0, 0).primary)
            };
            let lo = evaluate(p - pressure_step, 0.0);
            let hi = evaluate(p + pressure_step, 0.0);
            let spin = evaluate(p, omega);
            LiveShear::new(
                p,
                pressure_step,
                omega * omega,
                &reference,
                &lo,
                &hi,
                &spin,
            )
        });
        self.laminate_shear = Some(std::sync::Arc::new(LaminateShear {
            reference,
            live,
            width,
            longitudinal,
        }));
    }
}
