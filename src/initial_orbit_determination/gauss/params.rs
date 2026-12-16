//! Parameters of the Gauss IOD method.
//!
//! [`GaussParams`] composes the shared pipeline sections of
//! [`common::params`](crate::initial_orbit_determination::common::params)
//! with the settings of the Gauss solver itself ([`GaussSolverParams`]).
//! [`GaussBuilder`] sets any of them through flat setters and checks the
//! whole configuration when it builds the [`Gauss`] method.
//!
//! ```rust
//! use outfit::initial_orbit_determination::gauss::Gauss;
//!
//! let gauss = Gauss::builder()
//!     .n_noise_realizations(10)
//!     .max_triplets(30)
//!     .aberth_eps(5e-7)
//!     .build()
//!     .unwrap();
//! assert_eq!(gauss.params().monte_carlo.n_noise_realizations, 10);
//! assert_eq!(gauss.params().triplets.max_triplets, 30);
//! ```

use std::fmt;

use crate::initial_orbit_determination::common::params::{
    ge0, gt0, invalid, le, write_param_line, DatasetPreparation, MonteCarlo, OrbitFilter,
    RmsWindow, TripletSelection,
};
use crate::initial_orbit_determination::gauss::Gauss;
use crate::outfit_errors::OutfitError;

/// Settings of the Gauss solver for one triplet.
///
/// Fields
/// -----------------
/// **Geometry**
/// * `min_rho2_au` – Smallest topocentric distance `[AU]` accepted at the
///   central epoch; smaller values are spurious roots. Default: `0.01`.
/// * `r2_min_au`, `r2_max_au` – Range `[AU]` of the central heliocentric
///   distance `r₂` for a root of the degree-8 polynomial to be considered.
///   Default: `0.05` and `200`.
///
/// **Degree-8 polynomial (Aberth–Ehrlich)**
/// * `aberth_max_iter` – Iteration budget. Default: `50`.
/// * `aberth_eps` – Convergence tolerance. Default: `1e-6`.
/// * `root_imag_eps` – Largest imaginary part of a root still treated as
///   real. Default: `1e-6`.
/// * `max_tested_solutions` – Largest number of admissible roots kept per
///   triplet. Default: `3`.
///
/// **Iterative correction**
/// * `newton_eps` – Relative position change below which the correction
///   loop stops. Default: `1e-10`.
/// * `newton_max_it` – Iteration budget of the correction loop. Default: `50`.
/// * `kepler_eps` – Tolerance of the universal Kepler solver used by the
///   correction. Default: `1000 × f64::EPSILON`.
///
/// Validation
/// -----------------
/// * `min_rho2_au > 0`, `0 < r2_min_au ≤ r2_max_au`.
/// * `aberth_max_iter ≥ 1`, `aberth_eps > 0`, `root_imag_eps ≥ 0`,
///   `max_tested_solutions ≥ 1`.
/// * `newton_eps > 0`, `newton_max_it ≥ 1`, `kepler_eps > 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct GaussSolverParams {
    pub min_rho2_au: f64,
    pub r2_min_au: f64,
    pub r2_max_au: f64,
    pub aberth_max_iter: u32,
    pub aberth_eps: f64,
    pub root_imag_eps: f64,
    pub max_tested_solutions: usize,
    pub newton_eps: f64,
    pub newton_max_it: usize,
    pub kepler_eps: f64,
}

impl Default for GaussSolverParams {
    fn default() -> Self {
        Self {
            min_rho2_au: 0.01,
            r2_min_au: 0.05,
            r2_max_au: 200.0,
            aberth_max_iter: 50,
            aberth_eps: 1.0e-6,
            root_imag_eps: 1.0e-6,
            max_tested_solutions: 3,
            newton_eps: 1.0e-10,
            newton_max_it: 50,
            kepler_eps: 1e3 * f64::EPSILON,
        }
    }
}

impl GaussSolverParams {
    /// Check the section (see the type documentation for the rules).
    pub fn validate(&self) -> Result<(), OutfitError> {
        if !ge0(self.root_imag_eps) {
            return Err(invalid("root_imag_eps must be >= 0"));
        }
        if !gt0(self.min_rho2_au) {
            return Err(invalid("min_rho2_au must be > 0"));
        }
        if !gt0(self.aberth_eps) {
            return Err(invalid("aberth_eps must be > 0"));
        }
        if !gt0(self.kepler_eps) {
            return Err(invalid("kepler_eps must be > 0"));
        }
        if !gt0(self.newton_eps) {
            return Err(invalid("newton_eps must be > 0"));
        }
        if self.newton_max_it == 0 {
            return Err(invalid("newton_max_it must be >= 1"));
        }
        if self.aberth_max_iter == 0 {
            return Err(invalid("aberth_max_iter must be >= 1"));
        }
        if self.max_tested_solutions < 1 {
            return Err(invalid("max_tested_solutions must be >= 1"));
        }
        if !(gt0(self.r2_min_au) && gt0(self.r2_max_au) && le(self.r2_min_au, self.r2_max_au)) {
            return Err(invalid("require 0 < r2_min_au <= r2_max_au"));
        }
        Ok(())
    }
}

/// Full configuration of the Gauss IOD method.
///
/// Every field is a section of the pipeline; see each type for its settings,
/// defaults and validation rules. Usually built through [`Gauss::builder`];
/// it can also be written directly and passed to [`Gauss::new`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct GaussParams {
    /// Batch RMS correction of the dataset.
    pub preparation: DatasetPreparation,
    /// Choice of the observation triplets.
    pub triplets: TripletSelection,
    /// Noisy copies of each triplet.
    pub monte_carlo: MonteCarlo,
    /// Observations used to score a candidate orbit.
    pub rms_window: RmsWindow,
    /// Physical plausibility of a candidate orbit.
    pub orbit_filter: OrbitFilter,
    /// Settings of the Gauss solver itself.
    pub solver: GaussSolverParams,
}

impl GaussParams {
    /// Check every section.
    ///
    /// Return
    /// ----------
    /// * `Ok(())`, or the [`OutfitError::InvalidIODParameter`] of the first
    ///   invalid value found.
    pub fn validate(&self) -> Result<(), OutfitError> {
        self.monte_carlo.validate()?;
        self.triplets.validate()?;
        self.rms_window.validate()?;
        self.orbit_filter.validate()?;
        self.preparation.validate()?;
        self.solver.validate()
    }
}

/// Builder of the [`Gauss`] method, with one flat setter per setting of
/// [`GaussParams`].
///
/// Setters can be chained in any order; [`GaussBuilder::build`] validates
/// the result.
#[derive(Debug, Clone, Default)]
pub struct GaussBuilder {
    params: GaussParams,
}

/// Generate the flat setters of [`GaussBuilder`]: `name: type => section`.
macro_rules! setters {
    ($($name:ident: $ty:ty => $section:ident;)*) => {
        $(
            #[doc = concat!("Set `", stringify!($section), ".", stringify!($name), "`.")]
            pub fn $name(mut self, value: $ty) -> Self {
                self.params.$section.$name = value;
                self
            }
        )*
    };
}

impl GaussBuilder {
    /// Builder starting from the default values.
    pub fn new() -> Self {
        Self::default()
    }

    /// Builder starting from existing parameters.
    pub fn from_params(params: GaussParams) -> Self {
        Self { params }
    }

    setters! {
        gap_max: f64 => preparation;

        dt_min: f64 => triplets;
        dt_max_triplet: f64 => triplets;
        optimal_interval_time: f64 => triplets;
        max_obs_for_triplets: usize => triplets;
        max_triplets: u32 => triplets;

        n_noise_realizations: usize => monte_carlo;
        noise_scale: f64 => monte_carlo;
        skip_noise_below_rms: f64 => monte_carlo;

        extf: f64 => rms_window;
        dtmax: f64 => rms_window;

        max_ecc: f64 => orbit_filter;
        max_perihelion_au: f64 => orbit_filter;

        min_rho2_au: f64 => solver;
        r2_min_au: f64 => solver;
        r2_max_au: f64 => solver;
        aberth_max_iter: u32 => solver;
        aberth_eps: f64 => solver;
        root_imag_eps: f64 => solver;
        max_tested_solutions: usize => solver;
        newton_eps: f64 => solver;
        newton_max_it: usize => solver;
        kepler_eps: f64 => solver;
    }

    /// Validate the parameters and build the method.
    ///
    /// Return
    /// ----------
    /// * The [`Gauss`] method, or the [`OutfitError::InvalidIODParameter`] of
    ///   the first invalid value (see [`GaussParams::validate`]).
    pub fn build(self) -> Result<Gauss, OutfitError> {
        Gauss::new(self.params)
    }

    /// Validate and return the parameters alone.
    pub fn build_params(self) -> Result<GaussParams, OutfitError> {
        self.params.validate()?;
        Ok(self.params)
    }
}

impl fmt::Display for GaussParams {
    /// `{}` prints a one-line summary; `{:#}` prints every setting, one per
    /// line and grouped by section.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if !f.alternate() {
            return write!(
                f,
                "GaussParams(n_noise_realizations={}, noise_scale={:.2}, skip_noise_below_rms={:.2}, extf={:.2}, dtmax={:.1}d, dt_min={:.2}d, dt_max_triplet={:.1}d, max_triplets={}, max_ecc={:.2}, perihelion≤{:.1}AU, r2∈[{:.2},{:.1}]AU)",
                self.monte_carlo.n_noise_realizations,
                self.monte_carlo.noise_scale,
                self.monte_carlo.skip_noise_below_rms,
                self.rms_window.extf,
                self.rms_window.dtmax,
                self.triplets.dt_min,
                self.triplets.dt_max_triplet,
                self.triplets.max_triplets,
                self.orbit_filter.max_ecc,
                self.orbit_filter.max_perihelion_au,
                self.solver.r2_min_au,
                self.solver.r2_max_au,
            );
        }

        let p = self;
        writeln!(f, "Gauss IOD Parameters")?;
        writeln!(f, "--------------------")?;

        writeln!(f, "[Dataset preparation]")?;
        write_param_line(
            f,
            format!("gap_max              = {:.3} d", p.preparation.gap_max),
            "Max intra-batch time gap",
        )?;

        writeln!(f, "\n[Triplet selection]")?;
        write_param_line(
            f,
            format!("dt_min               = {:.3} d", p.triplets.dt_min),
            "Minimum span between first/last obs",
        )?;
        write_param_line(
            f,
            format!("dt_max_triplet       = {:.3} d", p.triplets.dt_max_triplet),
            "Maximum allowed triplet span",
        )?;
        write_param_line(
            f,
            format!(
                "optimal_interval_time= {:.3} d",
                p.triplets.optimal_interval_time
            ),
            "Target spacing inside triplet",
        )?;
        write_param_line(
            f,
            format!("max_obs_for_triplets = {}", p.triplets.max_obs_for_triplets),
            "Cap on obs used to build triplets",
        )?;
        write_param_line(
            f,
            format!("max_triplets         = {}", p.triplets.max_triplets),
            "Maximum number of triplets evaluated",
        )?;

        writeln!(f, "\n[Monte Carlo]")?;
        write_param_line(
            f,
            format!(
                "n_noise_realizations = {}",
                p.monte_carlo.n_noise_realizations
            ),
            "Number of noisy copies per triplet",
        )?;
        write_param_line(
            f,
            format!("noise_scale          = {:.3}", p.monte_carlo.noise_scale),
            "Scale factor for RA/DEC uncertainties",
        )?;
        write_param_line(
            f,
            format!(
                "skip_noise_below_rms = {:.3}",
                p.monte_carlo.skip_noise_below_rms
            ),
            "No noisy copies if measured RMS below",
        )?;

        writeln!(f, "\n[RMS window]")?;
        write_param_line(
            f,
            format!("extf                 = {:.3}", p.rms_window.extf),
            "Extrapolation factor for RMS window",
        )?;
        write_param_line(
            f,
            format!("dtmax                = {:.3} d", p.rms_window.dtmax),
            "Minimum RMS evaluation window",
        )?;

        writeln!(f, "\n[Orbit filter]")?;
        write_param_line(
            f,
            format!("max_ecc              = {:.3}", p.orbit_filter.max_ecc),
            "Maximum eccentricity accepted",
        )?;
        write_param_line(
            f,
            format!(
                "max_perihelion_au    = {:.3} AU",
                p.orbit_filter.max_perihelion_au
            ),
            "Maximum perihelion distance",
        )?;

        writeln!(f, "\n[Gauss solver]")?;
        write_param_line(
            f,
            format!("min_rho2_au          = {:.3} AU", p.solver.min_rho2_au),
            "Minimum topocentric distance",
        )?;
        write_param_line(
            f,
            format!("r2_min_au            = {:.3} AU", p.solver.r2_min_au),
            "Minimum heliocentric distance",
        )?;
        write_param_line(
            f,
            format!("r2_max_au            = {:.3} AU", p.solver.r2_max_au),
            "Maximum heliocentric distance",
        )?;
        write_param_line(
            f,
            format!("aberth_max_iter      = {}", p.solver.aberth_max_iter),
            "Max iterations for Aberth solver",
        )?;
        write_param_line(
            f,
            format!("aberth_eps           = {:.1e}", p.solver.aberth_eps),
            "Convergence tolerance for Aberth solver",
        )?;
        write_param_line(
            f,
            format!("root_imag_eps        = {:.1e}", p.solver.root_imag_eps),
            "Max imaginary part for promoted roots",
        )?;
        write_param_line(
            f,
            format!("max_tested_solutions = {}", p.solver.max_tested_solutions),
            "Max Gauss solutions kept",
        )?;
        write_param_line(
            f,
            format!("newton_eps           = {:.1e}", p.solver.newton_eps),
            "Tolerance for Newton–Raphson",
        )?;
        write_param_line(
            f,
            format!("newton_max_it        = {}", p.solver.newton_max_it),
            "Max Newton–Raphson iterations",
        )?;
        write_param_line(
            f,
            format!("kepler_eps           = {:.1e}", p.solver.kepler_eps),
            "Tolerance in Kepler solver",
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_match_previous_iod_params() {
        let p = GaussParams::default();
        assert_eq!(p.monte_carlo.n_noise_realizations, 20);
        assert_eq!(p.monte_carlo.noise_scale, 1.0);
        assert_eq!(p.monte_carlo.skip_noise_below_rms, 1.0);
        assert_eq!(p.rms_window.extf, -1.0);
        assert_eq!(p.rms_window.dtmax, 30.0);
        assert_eq!(p.triplets.dt_min, 0.03);
        assert_eq!(p.triplets.dt_max_triplet, 150.0);
        assert_eq!(p.triplets.optimal_interval_time, 20.0);
        assert_eq!(p.triplets.max_obs_for_triplets, 100);
        assert_eq!(p.triplets.max_triplets, 10);
        assert_eq!(p.preparation.gap_max, 8.0 / 24.0);
        assert_eq!(p.orbit_filter.max_ecc, 5.0);
        assert_eq!(p.orbit_filter.max_perihelion_au, 1.0e3);
        assert_eq!(p.solver.min_rho2_au, 0.01);
        assert_eq!(p.solver.aberth_max_iter, 50);
        assert_eq!(p.solver.aberth_eps, 1.0e-6);
        assert_eq!(p.solver.kepler_eps, 1e3 * f64::EPSILON);
        assert_eq!(p.solver.max_tested_solutions, 3);
        assert_eq!(p.solver.r2_min_au, 0.05);
        assert_eq!(p.solver.r2_max_au, 200.0);
        assert_eq!(p.solver.newton_eps, 1.0e-10);
        assert_eq!(p.solver.newton_max_it, 50);
        assert_eq!(p.solver.root_imag_eps, 1.0e-6);
        assert!(p.validate().is_ok());
    }

    #[test]
    fn setters_write_into_their_section() {
        let p = GaussBuilder::new()
            .gap_max(0.5)
            .max_triplets(7)
            .noise_scale(2.0)
            .skip_noise_below_rms(0.5)
            .extf(1.5)
            .max_ecc(3.0)
            .kepler_eps(1e-12)
            .build_params()
            .unwrap();
        assert_eq!(p.preparation.gap_max, 0.5);
        assert_eq!(p.triplets.max_triplets, 7);
        assert_eq!(p.monte_carlo.noise_scale, 2.0);
        assert_eq!(p.monte_carlo.skip_noise_below_rms, 0.5);
        assert_eq!(p.rms_window.extf, 1.5);
        assert_eq!(p.orbit_filter.max_ecc, 3.0);
        assert_eq!(p.solver.kepler_eps, 1e-12);
    }

    #[test]
    fn build_rejects_invalid_values() {
        let cases = [
            GaussBuilder::new().noise_scale(-1.0),
            GaussBuilder::new().skip_noise_below_rms(-1.0),
            GaussBuilder::new().skip_noise_below_rms(f64::NAN),
            GaussBuilder::new().dt_min(-1.0),
            GaussBuilder::new().dtmax(-1.0),
            GaussBuilder::new().max_ecc(-1.0),
            GaussBuilder::new().max_perihelion_au(0.0),
            GaussBuilder::new().min_rho2_au(0.0),
            GaussBuilder::new().r2_min_au(10.0).r2_max_au(1.0),
            GaussBuilder::new().aberth_max_iter(0),
            GaussBuilder::new().aberth_eps(0.0),
            GaussBuilder::new().root_imag_eps(-1.0),
            GaussBuilder::new().max_tested_solutions(0),
            GaussBuilder::new().newton_eps(0.0),
            GaussBuilder::new().newton_max_it(0),
            GaussBuilder::new().kepler_eps(0.0),
        ];
        for builder in cases {
            assert!(
                matches!(builder.build(), Err(OutfitError::InvalidIODParameter(_))),
                "an invalid configuration was accepted"
            );
        }
    }

    #[test]
    fn display_lists_every_section() {
        let text = format!("{:#}", GaussParams::default());
        for section in [
            "[Dataset preparation]",
            "[Triplet selection]",
            "[Monte Carlo]",
            "[RMS window]",
            "[Orbit filter]",
            "[Gauss solver]",
        ] {
            assert!(text.contains(section), "missing {section}");
        }
        assert!(format!("{}", GaussParams::default()).starts_with("GaussParams("));
    }
}
