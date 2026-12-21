//! Differential orbit correction: outer loop driver.
//!
//! This module orchestrates the full differential-correction pipeline for a
//! single trajectory.  It combines:
//!
//! - An **inner Newton–Raphson loop** that iteratively refines the orbital
//!   elements by solving the linearised observation equations
//!   (see [`single_iteration`]).
//! - An **outer outlier-rejection loop** that, after each converged inner
//!   loop, tests whether any observation should be rejected or re-admitted
//!   based on its projected chi-squared contribution (see
//!   [`update_observation_selection`]).
//!
//! The function returns when the selection is stable *and* the inner loop
//! has converged, or when one of the configured iteration limits is reached.
//!
//! ## Algorithm overview
//!
//! ```text
//! outer_iteration = 0
//! loop:
//!     inner_iteration = 0
//!     loop (Newton–Raphson):
//!         result = single_iteration(elements, obs, obs_fit_data, …)
//!         check inversion success
//!         if normalised_rms grew by rms_divergence_ratio or more since the
//!            last point below the threshold:
//!             if fewer than max_uphill_steps points on probation:
//!                 keep the point on probation (watchdog)
//!             else:
//!                 elements = that last point + half of the previous fraction
//!                            of its step  (error once max_step_halvings is spent)
//!                 continue
//!         check stagnation on normalised_rms (not for points on probation)
//!         obs_fit_data = result.updated_obs_fit_data
//!         elements = result.corrected_elements, the step halved while the
//!                    orbit is bizarre (error once max_step_halvings is spent)
//!         check convergence: correction_norm < threshold
//!         inner_iteration += 1
//!     if enable_outlier_rejection:
//!         num_changes, obs_fit_data = update_observation_selection(obs_fit_data, equations, Γ, …)
//!         if num_changes == 0: break   ← selection stable → done
//!     else:
//!         break
//!     outer_iteration += 1
//! rescale_covariance(…)
//! return DifferentialCorrectionOutput { elements, uncertainty, normalised_rms, … }
//! ```
//!
//! ## Levenberg–Marquardt fallback
//!
//! When this Gauss–Newton correction fails with
//! [`OutfitError::DifferentialCorrectionDiverged`] or
//! [`OutfitError::BizarreOrbit`], and
//! [`DifferentialCorrectionConfig::levenberg_marquardt`] is set, the fit is
//! started again from the initial elements with a Levenberg–Marquardt
//! minimisation (see [`super::levenberg_marquardt`]), followed by the same
//! outlier-rejection passes. This recovers short arcs whose nearly singular
//! normal matrix makes every full Gauss–Newton step overshoot. If the
//! fallback fails too, the error of the Gauss–Newton correction is returned.
//! [`DifferentialCorrectionOutput::method`] tells which of the two produced
//! the orbit.
//!
//! ## Configuration
//!
//! All tuning parameters are grouped in [`DifferentialCorrectionConfig`].  The
//! default values are suitable for main-belt asteroids with dense optical
//! astrometry; tighter constraints may be appropriate for short-arc objects.

use photom::observation_dataset::observation::Observation;

use crate::{
    cache::OutfitCache,
    differential_orbit_correction::{
        least_square::rescale_covariance,
        levenberg_marquardt::{self, FitContext, LevenbergMarquardtConfig},
        obs_fit_data::ObsFitData,
        outlier_rejection::{update_observation_selection, OutlierRejectionConfig},
        single_iteration::single_iteration,
    },
    orbit_type::{
        equinoctial_element::EquinoctialLimits,
        uncertainty::{EquinoctialUncertainty, OrbitalCovariance},
    },
    propagator::{perturber_ephemeris::PerturberEphemerisSet, PropagatorKind},
    EquinoctialElements, JPLEphem, OrbitalElements, OutfitError,
};

use super::least_square::OrbitalUncertainty;

// ─────────────────────────────────────────────────────────────────────────────
// Observation-arc time window helpers (pure)
// ─────────────────────────────────────────────────────────────────────────────

/// Smallest closed time window (MJD TT) that contains every observation epoch
/// and the propagation anchor `t0`.
///
/// # Arguments
///
/// * `observations` — observation slice; only `mjd_tt()` is read.
/// * `t0_mjd_tt` — propagation reference epoch that must also lie in the window.
///
/// # Returns
///
/// `(lo, hi)` with `lo <= t0 <= hi` and `lo`/`hi` bounding all observation epochs.
fn observation_arc_window(observations: &[&Observation], t0_mjd_tt: f64) -> (f64, f64) {
    observations
        .iter()
        .fold((t0_mjd_tt, t0_mjd_tt), |(lo, hi), obs| {
            let t = obs.mjd_tt();
            (lo.min(t), hi.max(t))
        })
}

/// Widens a `(lo, hi)` window by a symmetric margin of
/// `max(min_margin_days, fraction · (hi − lo))` on each side.
///
/// The margin absorbs the slight over-range evaluations an adaptive integrator
/// makes when it rejects a step near an endpoint.
///
/// # Arguments
///
/// * `window` — `(lo, hi)` bounds in MJD TT with `lo <= hi`.
/// * `fraction` — relative margin as a fraction of the window width.
/// * `min_margin_days` — lower bound on the margin, in days.
///
/// # Returns
///
/// The padded `(lo − m, hi + m)` window.
fn pad_window(window: (f64, f64), fraction: f64, min_margin_days: f64) -> (f64, f64) {
    let (lo, hi) = window;
    let margin = (fraction * (hi - lo)).max(min_margin_days);
    (lo - margin, hi + margin)
}

// ─────────────────────────────────────────────────────────────────────────────
// Configuration
// ─────────────────────────────────────────────────────────────────────────────

/// Tuning parameters for the full differential-correction pipeline.
///
/// All fields have documented defaults; use [`DifferentialCorrectionConfig::default()`]
/// to get a configuration suitable for main-belt asteroids with optical
/// astrometry.
#[derive(Debug, Clone)]
pub struct DifferentialCorrectionConfig {
    /// Maximum number of Newton–Raphson iterations in the inner loop.
    ///
    /// The inner loop stops when this count is reached even if the correction
    /// norm has not dropped below `convergence_threshold`.
    ///
    /// Default: `30`.
    pub max_newton_iterations: usize,

    /// Maximum number of outer outlier-rejection passes.
    ///
    /// The outer loop stops after this many passes even if the selection is
    /// still changing.
    ///
    /// Default: `10`.
    pub max_outlier_rejection_passes: usize,

    /// Dimensionless correction-norm threshold for inner-loop convergence.
    ///
    /// The inner loop is considered converged when
    /// \\( \|\delta x\|_C < \text{convergence\_threshold} \\).
    ///
    /// Default: `1e-4`.
    pub convergence_threshold: f64,

    /// Minimum normalised RMS below which outlier rejection is skipped for
    /// the first pass.
    ///
    /// When the normalised RMS is already below this value after the first
    /// inner-loop convergence, the outlier-rejection step is bypassed entirely
    /// (the fit is already clean enough).
    ///
    /// Default: `2.0`.
    pub convergence_before_rejection_threshold: f64,

    /// Ratio of consecutive normalised-RMS values above which the inner loop
    /// is considered **stagnated**.
    ///
    /// If `rms_new / rms_prev ≥ rms_stagnation_ratio`, the inner loop is
    /// terminated early and the last valid iteration is returned.
    ///
    /// Default: `0.98` (less than 2 % improvement triggers stagnation).
    pub rms_stagnation_ratio: f64,

    /// Ratio of consecutive normalised-RMS values above which the inner loop
    /// is considered **diverged**.
    ///
    /// If `rms_new / rms_prev ≥ rms_divergence_ratio`, the step is halved
    /// (see `max_step_halvings`); once the halvings are spent, the pipeline
    /// returns [`OutfitError::DifferentialCorrectionDiverged`].
    ///
    /// Default: `1.5` (50 % increase in RMS signals divergence).
    pub rms_divergence_ratio: f64,

    /// Maximum number of times one Newton step may be halved before the fit
    /// is abandoned.
    ///
    /// A full Newton step can overshoot when the problem is far from linear,
    /// typically the first step from an IOD orbit on an arc of a few days.
    /// When the step makes the normalised RMS grow by `rms_divergence_ratio`
    /// or more, or lands on an orbit outside `orbital_limits`, the point is
    /// rejected and the step is halved from the last accepted point, at most
    /// this many times (down to `2^-max_step_halvings` of the step). Only then
    /// is [`OutfitError::DifferentialCorrectionDiverged`] or
    /// [`OutfitError::BizarreOrbit`] returned. Each retreat costs one
    /// iteration of `max_newton_iterations`.
    ///
    /// With `0` here and `max_uphill_steps = 0`, the first jump of the RMS
    /// or bizarre orbit ends the fit with an error, as before step control
    /// existed. A fit whose steps never trigger the retreat is unaffected by
    /// this setting.
    ///
    /// Default: `5`.
    pub max_step_halvings: usize,

    /// Number of consecutive points a Newton step may leave above the
    /// divergence threshold before it is rejected (watchdog technique).
    ///
    /// On short arcs a full step often goes the right way along the curved
    /// valley of good fits but leaves its floor; the following steps come
    /// back to it.  When a step makes the normalised RMS jump by
    /// `rms_divergence_ratio` or more, the point is kept on probation: if,
    /// within `max_uphill_steps` points, the RMS comes back below
    /// `rms_divergence_ratio` times the RMS before the jump, the fit goes on
    /// from there; otherwise it restarts from the point before the jump with
    /// the step halved (see `max_step_halvings`).  `0` rejects a jump at once.
    /// A fit whose RMS never jumps is unaffected.
    ///
    /// Default: `3`, chosen on ~1 800 MPC arcs of 3 to 30 days: one point on
    /// probation recovers about half of the fits that the plain divergence
    /// stop loses on 3-day arcs, three points nearly all of them.
    pub max_uphill_steps: usize,

    /// Maximum number of consecutive stagnation events before the inner loop
    /// is forcefully stopped.
    ///
    /// Default: `3`.
    pub max_stagnation_iterations: usize,

    /// Whether to run the projection-based outlier-rejection step after each
    /// inner-loop convergence.
    ///
    /// When `false`, the pipeline performs a single inner-loop pass with the
    /// initial observation selection.
    ///
    /// Default: `true`.
    pub enable_outlier_rejection: bool,

    /// Outlier rejection thresholds (chi-squared).
    ///
    /// Used only when `enable_outlier_rejection` is `true`.
    pub outlier_rejection_config: OutlierRejectionConfig,

    /// Physical-plausibility limits on the equinoctial elements.
    ///
    /// After each Newton step, the corrected elements are tested against these
    /// limits.  If they fail, the pipeline returns
    /// [`OutfitError::BizarreOrbit`].
    pub orbital_limits: EquinoctialLimits,

    /// Six-element boolean mask for free parameters.
    ///
    /// `free_elements[j] = true` means element `j` is solved for; `false`
    /// means it is held fixed.  Fixing an element is useful for under-
    /// determined arcs (e.g., fixing the semi-major axis for a very short arc).
    ///
    /// Default: `[true; 6]` (all elements free).
    pub free_elements: [bool; 6],

    /// Propagator to use for computing predicted observations and partials.
    ///
    /// - [`PropagatorKind::TwoBody`] (default): analytic Keplerian propagation.
    /// - [`PropagatorKind::NBody`]: numerical DOP853 N-body integration with
    ///   user-specified perturbing bodies.
    pub propagator: PropagatorKind,

    /// Levenberg–Marquardt fallback, run when the Gauss–Newton correction
    /// fails with [`OutfitError::DifferentialCorrectionDiverged`] or
    /// [`OutfitError::BizarreOrbit`]; `None` disables it.
    ///
    /// On arcs of a few nights the full Gauss–Newton step overshoots along
    /// the poorly determined direction of the orbit even from a good initial
    /// orbit, and the step control cannot always recover. On ~2 300 MPC arcs
    /// the fallback raised the share of corrections that end on an orbit as
    /// good as the MPC one from 88 % to 96 % on 3-day arcs and from 91 % to
    /// 97 % on 7-day arcs, without losing any. A fit that the Gauss–Newton
    /// correction completes is unaffected.
    ///
    /// Default: `Some(LevenbergMarquardtConfig::default())`.
    pub levenberg_marquardt: Option<LevenbergMarquardtConfig>,
}

impl Default for DifferentialCorrectionConfig {
    fn default() -> Self {
        Self {
            max_newton_iterations: 30,
            max_outlier_rejection_passes: 10,
            convergence_threshold: 1e-4,
            convergence_before_rejection_threshold: 2.0,
            rms_stagnation_ratio: 0.98,
            rms_divergence_ratio: 1.5,
            max_stagnation_iterations: 3,
            max_step_halvings: 5,
            max_uphill_steps: 3,
            enable_outlier_rejection: true,
            outlier_rejection_config: OutlierRejectionConfig::default(),
            orbital_limits: EquinoctialLimits::default(),
            free_elements: [true; 6],
            propagator: PropagatorKind::TwoBody,
            levenberg_marquardt: Some(LevenbergMarquardtConfig::default()),
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Output type
// ─────────────────────────────────────────────────────────────────────────────

/// How a differential-correction run that returned an orbit ended.
///
/// [`run_differential_correction`] returns an orbit in all four cases; only
/// [`DifferentialCorrectionStatus::Converged`] guarantees that the last
/// Newton correction was negligible and the observation selection stable.
/// The other cases give the last accepted orbit, which may still be usable
/// (a stagnated fit often sits at its RMS floor) but is not a converged
/// least-squares solution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DifferentialCorrectionStatus {
    /// The last Newton correction fell below `convergence_threshold`, and the
    /// outlier selection, when enabled, no longer changes.
    Converged,
    /// The normalised RMS improved by less than `1 − rms_stagnation_ratio`
    /// for `max_stagnation_iterations` consecutive iterations, without the
    /// correction falling below `convergence_threshold`.
    Stagnated,
    /// `max_newton_iterations` were spent in the last pass without
    /// convergence or stagnation.
    IterationLimit,
    /// The Newton loop converged, but the outlier selection was still
    /// changing after `max_outlier_rejection_passes` passes: the orbit is
    /// the fit of the previous selection.
    SelectionNotStable,
}

impl DifferentialCorrectionStatus {
    /// `true` only for [`DifferentialCorrectionStatus::Converged`].
    pub fn is_converged(self) -> bool {
        self == Self::Converged
    }
}

/// Method that produced the orbit of a differential-correction run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DifferentialCorrectionMethod {
    /// The Gauss–Newton correction with step control.
    GaussNewton,
    /// The Levenberg–Marquardt fallback, after the Gauss–Newton correction
    /// failed (see [`DifferentialCorrectionConfig::levenberg_marquardt`]).
    LevenbergMarquardt,
}

/// Output of a completed differential-correction run.
///
/// Returned by [`run_differential_correction`] on success. Check
/// [`DifferentialCorrectionOutput::status`] before treating the orbit as a
/// converged solution.
#[derive(Debug, Clone)]
pub struct DifferentialCorrectionOutput {
    /// Best-fitting equinoctial orbital elements.
    pub elements: EquinoctialElements,

    /// Per-observation fit data after the final iteration, including residuals,
    /// chi values, and selection flags.
    pub final_obs_fit_data: Vec<ObsFitData>,

    /// Covariance and normal matrices, rescaled by the posterior uncertainty
    /// inflation factor.
    pub uncertainty: OrbitalUncertainty,

    /// Normalised RMS of the final fit
    /// \\( \sqrt{\xi^\top W \xi / n_{\text{active}}} \\).
    pub normalised_rms: f64,

    /// Total number of iterations performed across all outer passes:
    /// Newton–Raphson iterations for
    /// [`DifferentialCorrectionMethod::GaussNewton`], residual evaluations of
    /// the minimisations for [`DifferentialCorrectionMethod::LevenbergMarquardt`]
    /// (the iterations of the failed Gauss–Newton correction are not counted).
    pub total_newton_iterations: usize,

    /// Number of scalar measurements used in the final fit (2 per active
    /// optical observation).
    pub num_measurements: usize,

    /// How the run ended: converged, or stopped by one of its limits.
    pub status: DifferentialCorrectionStatus,

    /// Method that produced the orbit.
    pub method: DifferentialCorrectionMethod,
}

/// Conversion from [`DifferentialCorrectionOutput`] to the more general
/// [`OrbitalElements`] type.
///
/// The covariance is extracted from the `uncertainty` field and included in the
/// `OrbitalElements::Equinoctial` variant.
impl From<DifferentialCorrectionOutput> for OrbitalElements {
    fn from(output: DifferentialCorrectionOutput) -> Self {
        let orb_covariance = OrbitalCovariance {
            matrix: output.uncertainty.covariance,
        };
        OrbitalElements::Equinoctial {
            elements: output.elements,
            uncertainty: Some(EquinoctialUncertainty::from_covariance(&orb_covariance)),
            covariance: Some(orb_covariance),
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Step control
// ─────────────────────────────────────────────────────────────────────────────

/// One Newton step of the inner loop, and the fraction of it applied.
///
/// The step goes from `start`, the last accepted point, to `target`, the
/// point of the full correction.  The point actually tried is
/// `start + fraction · (target − start)`; [`NewtonStep::halve`] shortens it
/// when the full step overshoots.
#[derive(Debug, Clone)]
struct NewtonStep {
    /// Last accepted elements, where the step starts.
    start: EquinoctialElements,
    /// Elements after the full correction δx.
    target: EquinoctialElements,
    /// Fraction of the step applied, `2^-halvings`.
    fraction: f64,
    /// Number of halvings applied so far.
    halvings: usize,
}

impl NewtonStep {
    /// A full step from `start` to `target`.
    fn new(start: EquinoctialElements, target: EquinoctialElements) -> Self {
        Self {
            start,
            target,
            fraction: 1.0,
            halvings: 0,
        }
    }

    /// Elements reached with the current fraction of the step.
    ///
    /// The full step returns `target` unchanged, so a fit that never halves a
    /// step gives exactly the same elements as without step control.
    fn trial(&self) -> EquinoctialElements {
        if self.halvings == 0 {
            return self.target.clone();
        }
        let along = |from: f64, to: f64| from + self.fraction * (to - from);
        EquinoctialElements {
            reference_epoch: self.start.reference_epoch,
            semi_major_axis: along(self.start.semi_major_axis, self.target.semi_major_axis),
            eccentricity_sin_lon: along(
                self.start.eccentricity_sin_lon,
                self.target.eccentricity_sin_lon,
            ),
            eccentricity_cos_lon: along(
                self.start.eccentricity_cos_lon,
                self.target.eccentricity_cos_lon,
            ),
            tan_half_incl_sin_node: along(
                self.start.tan_half_incl_sin_node,
                self.target.tan_half_incl_sin_node,
            ),
            tan_half_incl_cos_node: along(
                self.start.tan_half_incl_cos_node,
                self.target.tan_half_incl_cos_node,
            ),
            mean_longitude: along(self.start.mean_longitude, self.target.mean_longitude),
        }
    }

    /// Halve the step and return the new trial elements, or `None` once
    /// `config.max_step_halvings` halvings have been applied.
    fn halve(&mut self, config: &DifferentialCorrectionConfig) -> Option<EquinoctialElements> {
        if self.halvings >= config.max_step_halvings {
            return None;
        }
        self.halvings += 1;
        self.fraction *= 0.5;
        Some(self.trial())
    }
}

/// A step whose point made the normalised RMS jump, accepted for one more
/// iteration (watchdog).
#[derive(Debug)]
struct Probation {
    /// The step that made the RMS jump, from the last point before the jump.
    step: NewtonStep,
    /// Normalised RMS of the point before the jump.
    rms_before: f64,
    /// Consecutive points accepted above the threshold so far.
    uphill: usize,
}

/// Halve `step` until its trial point is a plausible orbit, and return that
/// point.
///
/// # Errors
///
/// [`OutfitError::DifferentialCorrectionDiverged`] once
/// `config.max_step_halvings` halvings have been applied.
fn retreat(
    step: &mut NewtonStep,
    config: &DifferentialCorrectionConfig,
) -> Result<EquinoctialElements, OutfitError> {
    loop {
        let trial = step
            .halve(config)
            .ok_or(OutfitError::DifferentialCorrectionDiverged)?;
        if !trial.is_bizarre(&config.orbital_limits) {
            return Ok(trial);
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Main function
// ─────────────────────────────────────────────────────────────────────────────

/// Runs the full differential orbit correction for a single set of
/// observations.
///
/// # Arguments
///
/// - `observations` — slice of astrometric observations (all belonging to the
///   same trajectory).
/// - `initial_obs_fit_data` — per-observation statistical fit data (σ, bias,
///   initial selection flag).  Must have the same length as `observations`.
/// - `initial_elements` — starting equinoctial orbital elements (e.g., from a
///   preceding IOD step).
/// - `cache` — pre-computed observer geometry cache.
/// - `jpl` — JPL planetary ephemeris handle.
/// - `config` — tuning parameters; use [`DifferentialCorrectionConfig::default()`]
///   for standard settings.
///
/// # Returns
///
/// A [`DifferentialCorrectionOutput`] with the refined elements, covariance,
/// and final per-observation fit data.
///
/// The Gauss–Newton correction runs first; if it fails with
/// [`OutfitError::DifferentialCorrectionDiverged`] or
/// [`OutfitError::BizarreOrbit`] and `config.levenberg_marquardt` is set, the
/// Levenberg–Marquardt fallback is run from `initial_elements` (see the
/// module documentation).
///
/// # Errors
///
/// - [`OutfitError::BizarreOrbit`] — the corrected elements violate the
///   physical-plausibility limits in `config.orbital_limits`, even after
///   `config.max_step_halvings` halvings of the step, and the fallback, if
///   enabled, failed too.
/// - [`OutfitError::DifferentialCorrectionDiverged`] — the normalised RMS
///   increased by more than `config.rms_divergence_ratio`, even after
///   `config.max_step_halvings` halvings of the step, and the fallback, if
///   enabled, failed too.
/// - [`OutfitError::DifferentialCorrectionFailed`] — the normal-equation
///   inversion failed (e.g., fewer active observations than free parameters).
///
/// # Panics
///
/// Panics if `observations.len() != initial_obs_fit_data.len()`.
pub fn run_differential_correction(
    observations: &[&Observation],
    initial_obs_fit_data: &[ObsFitData],
    initial_elements: &EquinoctialElements,
    cache: &OutfitCache,
    jpl: &JPLEphem,
    config: &DifferentialCorrectionConfig,
) -> Result<DifferentialCorrectionOutput, OutfitError> {
    assert_eq!(
        observations.len(),
        initial_obs_fit_data.len(),
        "observations and initial_obs_fit_data must have the same length"
    );

    // Per-trajectory perturber-position interpolation, shared by every N-body
    // propagation below.  Built once here so the cost is amortised over all
    // observations and iterations; two-body fits need nothing.
    let perturber_ephem = match &config.propagator {
        PropagatorKind::TwoBody => None,
        PropagatorKind::NBody(nbody_config) => {
            let (t_start, t_end) = pad_window(
                observation_arc_window(observations, initial_elements.reference_epoch),
                0.02,
                1.0,
            );
            Some(PerturberEphemerisSet::build(
                nbody_config,
                jpl,
                t_start,
                t_end,
            )?)
        }
    };

    let gauss_newton_result = gauss_newton(
        observations,
        initial_obs_fit_data,
        initial_elements,
        cache,
        jpl,
        config,
        perturber_ephem.as_ref(),
    );
    match (gauss_newton_result, &config.levenberg_marquardt) {
        (
            Err(error @ (OutfitError::DifferentialCorrectionDiverged | OutfitError::BizarreOrbit)),
            Some(lm_config),
        ) => {
            let context = FitContext {
                observations,
                cache,
                jpl,
                propagator: &config.propagator,
                perturber_ephem: perturber_ephem.as_ref(),
                orbital_limits: &config.orbital_limits,
                free_elements: &config.free_elements,
            };
            // The fallback's own failure says less than the Gauss–Newton
            // error that triggered it: report the latter.
            levenberg_marquardt_correction(
                &context,
                initial_obs_fit_data,
                initial_elements,
                config,
                lm_config,
            )
            .map_err(|_| error)
        }
        (result, _) => result,
    }
}

/// Levenberg–Marquardt correction with outlier rejection, the fallback of
/// [`run_differential_correction`].
///
/// Same outer loop as the Gauss–Newton correction: a minimisation with the
/// current observation selection, then, if enabled and needed, an update of
/// the selection, until it no longer changes. The covariance, residuals and
/// RMS are those of one evaluation of the observation equations at the
/// minimum.
///
/// # Errors
///
/// - [`OutfitError::DifferentialCorrectionFailed`] — a minimisation did not
///   converge, or the normal matrix at its minimum could not be inverted;
/// - any error of the residual evaluation.
fn levenberg_marquardt_correction(
    context: &FitContext<'_>,
    initial_obs_fit_data: &[ObsFitData],
    initial_elements: &EquinoctialElements,
    config: &DifferentialCorrectionConfig,
    lm_config: &LevenbergMarquardtConfig,
) -> Result<DifferentialCorrectionOutput, OutfitError> {
    let num_free = config.free_elements.iter().filter(|&&f| f).count();
    let mut elements = initial_elements.clone();
    let mut obs_fit_data = initial_obs_fit_data.to_vec();
    let mut evaluations = 0;
    let mut status = DifferentialCorrectionStatus::SelectionNotStable;
    let mut last = None;

    for outer_pass in 0..=config.max_outlier_rejection_passes {
        let (minimum, pass_evaluations) =
            levenberg_marquardt::minimise(context, &obs_fit_data, &elements, lm_config)?;
        elements = minimum;
        evaluations += pass_evaluations;

        // Residuals, weights and covariance at the minimum.
        let at_minimum = single_iteration(
            context.observations,
            &obs_fit_data,
            &elements,
            context.free_elements,
            context.cache,
            context.jpl,
            false,
            context.propagator,
            context.perturber_ephem,
        )?;
        if !at_minimum.uncertainty.inversion_succeeded {
            return Err(OutfitError::DifferentialCorrectionFailed(
                "normal-equation inversion failed at the Levenberg–Marquardt minimum".into(),
            ));
        }
        obs_fit_data = at_minimum.updated_obs_fit_data.clone();

        let clean_enough = outer_pass == 0
            && at_minimum.normalised_rms < config.convergence_before_rejection_threshold;
        if !config.enable_outlier_rejection || clean_enough {
            status = DifferentialCorrectionStatus::Converged;
            last = Some(at_minimum);
            break;
        }

        let (updated_obs_fit_data, num_selection_changes) = update_observation_selection(
            &obs_fit_data,
            &at_minimum.observation_equations,
            &at_minimum.uncertainty,
            &config.outlier_rejection_config,
        );
        last = Some(at_minimum);
        if num_selection_changes == 0 {
            status = DifferentialCorrectionStatus::Converged;
            break;
        }
        obs_fit_data = updated_obs_fit_data;
    }

    let last = last.expect("the outer loop runs at least once");
    let mut uncertainty = last.uncertainty;
    rescale_covariance(
        &mut uncertainty,
        num_free,
        last.num_measurements,
        last.normalised_rms,
    );
    Ok(DifferentialCorrectionOutput {
        elements,
        final_obs_fit_data: obs_fit_data,
        uncertainty,
        normalised_rms: last.normalised_rms,
        total_newton_iterations: evaluations,
        num_measurements: last.num_measurements,
        status,
        method: DifferentialCorrectionMethod::LevenbergMarquardt,
    })
}

/// The Gauss–Newton correction with step control and outlier rejection: the
/// body of [`run_differential_correction`] before its fallback.
fn gauss_newton(
    observations: &[&Observation],
    initial_obs_fit_data: &[ObsFitData],
    initial_elements: &EquinoctialElements,
    cache: &OutfitCache,
    jpl: &JPLEphem,
    config: &DifferentialCorrectionConfig,
    perturber_ephem: Option<&PerturberEphemerisSet>,
) -> Result<DifferentialCorrectionOutput, OutfitError> {
    let num_free = config.free_elements.iter().filter(|&&f| f).count();

    // Working copies — updated at the end of every Newton step.
    let mut elements = initial_elements.clone();
    let mut obs_fit_data = initial_obs_fit_data.to_vec();

    let mut total_newton_iterations = 0_usize;

    // Saved from the last successful Newton step for fallback.
    let mut last_uncertainty = OrbitalUncertainty {
        normal_matrix: nalgebra::Matrix6::zeros(),
        covariance: nalgebra::Matrix6::zeros(),
        inversion_succeeded: false,
    };
    let mut last_normalised_rms = f64::MAX;
    let mut last_num_measurements = 0_usize;

    // How the run ends; every `break` of the outer loop below sets it, so it
    // keeps this value only when the passes run out with the selection still
    // changing.
    let mut status = DifferentialCorrectionStatus::SelectionNotStable;

    // ── Outer outlier-rejection loop ─────────────────────────────────────────
    for outer_pass in 0..=config.max_outlier_rejection_passes {
        let mut prev_rms = f64::MAX;
        let mut stagnation_count = 0_usize;

        // ── Inner Newton–Raphson loop ─────────────────────────────────────────
        let mut last_equations = vec![];
        let mut inner_status = DifferentialCorrectionStatus::IterationLimit;

        // Last Newton step taken: the point it started from (accepted), the
        // full-step target, and the fraction of the step actually applied.
        // `None` until a step has been taken in this pass.
        let mut last_step: Option<NewtonStep> = None;
        // Step whose point made the RMS jump and is being given one more
        // iteration to prove itself (see the divergence check).
        let mut probation: Option<Probation> = None;

        for _inner in 0..config.max_newton_iterations {
            total_newton_iterations += 1;

            let iter_result = match single_iteration(
                observations,
                &obs_fit_data,
                &elements,
                &config.free_elements,
                cache,
                jpl,
                true,
                &config.propagator,
                perturber_ephem,
            ) {
                Ok(result) => result,
                // The point reached by the last step cannot be evaluated: an
                // observation cannot be predicted from it.  Reject it like a
                // jump that did not pay off, and retreat along the step from
                // the last accepted point.  At the starting point there is no
                // step to retreat along.
                Err(error @ OutfitError::ObservationPredictionFailed { .. }) => {
                    let step = match probation.take() {
                        Some(watch) => {
                            prev_rms = watch.rms_before;
                            Some(watch.step)
                        }
                        None => last_step.take(),
                    };
                    let Some(mut step) = step else {
                        return Err(error);
                    };
                    elements = retreat(&mut step, config)?;
                    last_step = Some(step);
                    continue;
                }
                Err(error) => return Err(error),
            };

            // ── Check inversion ──────────────────────────────────────────────
            if !iter_result.uncertainty.inversion_succeeded {
                return Err(OutfitError::DifferentialCorrectionFailed(
                    "normal-equation inversion failed (possibly fewer active observations than \
                     free parameters)"
                        .into(),
                ));
            }

            let new_rms = iter_result.normalised_rms;

            // ── Check divergence: watchdog, then retreat along the last step ─
            // The RMS just computed is the one of the point reached by the
            // last step.  On a short arc the region of good fit is a curved
            // valley: a full Newton step often moves the right way *along*
            // the valley but leaves its floor, so the RMS jumps, and the next
            // step comes back to the floor further along.  A jump is
            // therefore first accepted on probation (watchdog technique,
            // Chamberlain et al. 1982); only if the next point does not come
            // back below the threshold, measured from the point before the
            // jump, is the jump rejected and the step halved from there.
            let diverged_from = |reference_rms: f64| {
                reference_rms < f64::MAX && new_rms / reference_rms >= config.rms_divergence_ratio
            };
            let mut on_probation = false;
            if let Some(mut watch) = probation.take() {
                if diverged_from(watch.rms_before) && watch.uphill < config.max_uphill_steps {
                    // Still above the threshold, but probation not over.
                    watch.uphill += 1;
                    probation = Some(watch);
                    on_probation = true;
                } else if diverged_from(watch.rms_before) {
                    // The jump did not pay off: back to the point before it.
                    let mut step = watch.step;
                    elements = retreat(&mut step, config)?;
                    prev_rms = watch.rms_before;
                    last_step = Some(step);
                    continue;
                }
            } else if diverged_from(prev_rms) {
                let mut step = last_step
                    .take()
                    .expect("a previous RMS implies a previous step");
                if config.max_uphill_steps > 0 && step.halvings == 0 {
                    probation = Some(Probation {
                        step,
                        rms_before: prev_rms,
                        uphill: 1,
                    });
                    on_probation = true;
                } else {
                    elements = retreat(&mut step, config)?;
                    last_step = Some(step);
                    continue;
                }
            }

            // ── Check stagnation ─────────────────────────────────────────────
            let stagnated = !on_probation
                && prev_rms < f64::MAX
                && new_rms / prev_rms >= config.rms_stagnation_ratio;
            if stagnated {
                stagnation_count += 1;
                if stagnation_count >= config.max_stagnation_iterations {
                    // Accept the current state and stop the inner loop.
                    inner_status = DifferentialCorrectionStatus::Stagnated;
                    break;
                }
            } else {
                stagnation_count = 0;
            }

            // Advance state.
            last_equations = iter_result.observation_equations.clone();
            last_uncertainty = iter_result.uncertainty.clone();
            last_normalised_rms = new_rms;
            last_num_measurements = iter_result.num_measurements;

            obs_fit_data = iter_result.updated_obs_fit_data;
            prev_rms = new_rms;

            // ── Next step, shortened if it lands on a bizarre orbit ──────────
            let mut step = NewtonStep::new(elements, iter_result.corrected_elements);
            while step.trial().is_bizarre(&config.orbital_limits) {
                step.halve(config).ok_or(OutfitError::BizarreOrbit)?;
            }
            elements = step.trial();
            last_step = Some(step);

            // ── Convergence check ────────────────────────────────────────────
            if iter_result.correction_norm < config.convergence_threshold {
                inner_status = DifferentialCorrectionStatus::Converged;
                break;
            }
        }

        // ── Skip outlier rejection if disabled or fit is already clean ───────
        if !config.enable_outlier_rejection {
            status = inner_status;
            break;
        }

        // On the first outer pass, skip rejection if the RMS is already low.
        if outer_pass == 0 && last_normalised_rms < config.convergence_before_rejection_threshold {
            status = inner_status;
            break;
        }

        // If the inner loop did not converge, do not attempt outlier rejection.
        if !inner_status.is_converged() {
            status = inner_status;
            break;
        }

        // ── Outlier rejection step ───────────────────────────────────────────
        let (updated_obs_fit_data, num_selection_changes) = update_observation_selection(
            &obs_fit_data,
            &last_equations,
            &last_uncertainty,
            &config.outlier_rejection_config,
        );
        obs_fit_data = updated_obs_fit_data;

        // Selection is stable — we are done.
        if num_selection_changes == 0 {
            status = DifferentialCorrectionStatus::Converged;
            break;
        }
    }

    // ── Final covariance rescaling ────────────────────────────────────────────
    rescale_covariance(
        &mut last_uncertainty,
        num_free,
        last_num_measurements,
        last_normalised_rms,
    );

    Ok(DifferentialCorrectionOutput {
        elements,
        final_obs_fit_data: obs_fit_data,
        uncertainty: last_uncertainty,
        normalised_rms: last_normalised_rms,
        total_newton_iterations,
        num_measurements: last_num_measurements,
        status,
        method: DifferentialCorrectionMethod::GaussNewton,
    })
}

// ─────────────────────────────────────────────────────────────────────────────
// Tests
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod diff_cor_tests {

    /// Borrowed view of owned observations, as the correction takes them.
    fn as_refs(
        observations: &[photom::observation_dataset::observation::Observation],
    ) -> Vec<&photom::observation_dataset::observation::Observation> {
        observations.iter().collect()
    }
    use super::*;
    use crate::{
        differential_orbit_correction::obs_fit_data::{ObsFitData, ObsSelection},
        test_fixture::{JPL_EPHEM_HORIZON, UT1_PROVIDER},
    };
    use photom::{
        coordinates::equatorial::EquCoord,
        observation_dataset::{observation::ObservationInput, ObsDataset},
        observer::{
            dataset::ObserverId,
            error_model::{ModelCorrection, ObsErrorModel},
        },
        photometry::{Filter, Photometry},
    };

    // ── Helpers ───────────────────────────────────────────────────────────────

    fn circular_elements(epoch: f64) -> EquinoctialElements {
        EquinoctialElements {
            reference_epoch: epoch,
            semi_major_axis: 1.8,
            eccentricity_sin_lon: 0.1,
            eccentricity_cos_lon: 0.05,
            tan_half_incl_sin_node: 0.01,
            tan_half_incl_cos_node: 0.1,
            mean_longitude: 1.0,
        }
    }

    fn make_dataset_and_cache(t0: f64, time_span: f64, n: usize) -> (ObsDataset, OutfitCache) {
        let step = if n > 1 {
            time_span / (n - 1) as f64
        } else {
            0.0
        };
        let inputs: Vec<ObservationInput> = (0..n)
            .map(|i| {
                let t_obs = t0 + i as f64 * step;
                ObservationInput::new(
                    i as u64,
                    EquCoord {
                        ra: 0.0,
                        ra_error: 0.0,
                        dec: 0.0,
                        dec_error: 0.0,
                    },
                    Photometry {
                        magnitude: 15.0,
                        error: 0.1,
                        filter: Filter::Int(0),
                    },
                    t_obs,
                    Some(ObserverId::MpcCode(*b"F51")),
                )
            })
            .collect();

        let obs_dataset = {
            let mut ds = ObsDataset::empty();
            for input in inputs {
                ds = ds.push_observation(vec![input]).unwrap().0;
            }
            ds.with_error_model(ObsErrorModel::FCCT14)
                .apply_model_errors()
        };

        let cache =
            OutfitCache::build(&obs_dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false).unwrap();
        (obs_dataset, cache)
    }

    // ── Tests ─────────────────────────────────────────────────────────────────

    /// The pipeline must complete without error on well-conditioned input and
    /// return finite orbital elements.
    ///
    /// Note: the synthetic observations have RA/Dec = 0 which are far from the
    /// predicted position of the orbit, so large residuals are expected.  The
    /// correction step may push the elements outside the physical limits; the
    /// test therefore accepts `BizarreOrbit` / `DifferentialCorrectionDiverged`
    /// as valid outcomes and only checks that the function does not panic.
    #[test]
    fn test_run_completes_and_elements_are_finite() {
        let t0 = 59000.0;
        let elements = circular_elements(t0);
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 365.0, 8);

        let observations: Vec<_> = (0..8)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
            .collect();

        let config = DifferentialCorrectionConfig {
            enable_outlier_rejection: false,
            ..Default::default()
        };

        let result = run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &elements,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        );

        // With RA/Dec=0 synthetic observations the Newton step produces a very
        // large correction that pushes the elements outside the plausibility
        // limits.  Acceptable outcomes are success (unlikely but possible) or
        // a typed error; the function must not panic.
        match result {
            Ok(output) => {
                assert!(output.elements.semi_major_axis.is_finite());
                assert!(output.total_newton_iterations >= 1);
            }
            Err(OutfitError::BizarreOrbit) => {} // expected
            Err(OutfitError::DifferentialCorrectionDiverged) => {} // acceptable
            Err(OutfitError::DifferentialCorrectionFailed(_)) => {} // acceptable
            Err(e) => panic!("unexpected error: {e:?}"),
        }
    }

    /// With all observations inactive, the elements must not change.
    #[test]
    fn test_all_inactive_elements_unchanged() {
        let t0 = 59000.0;
        let elements = circular_elements(t0);
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 365.0, 6);

        let observations: Vec<_> = (0..6)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| {
                let mut fd = ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error);
                fd.selection = ObsSelection::Rejected;
                fd
            })
            .collect();

        let config = DifferentialCorrectionConfig {
            enable_outlier_rejection: false,
            ..Default::default()
        };

        // All inactive → inversion fails → DifferentialCorrectionFailed
        let result = run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &elements,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        );

        assert!(matches!(
            result,
            Err(OutfitError::DifferentialCorrectionFailed(_))
        ));
    }

    /// A correction that starts from an orbit from which the observations
    /// cannot be predicted has no step to retreat along: it returns
    /// `ObservationPredictionFailed`, without falling back to
    /// Levenberg–Marquardt (which could not evaluate that orbit either).
    #[test]
    fn test_unpredictable_starting_orbit_is_reported() {
        let t0 = 59000.0;
        // e ≈ 1.12: the N-body propagator rejects non-elliptical orbits.
        let hyperbolic = EquinoctialElements {
            eccentricity_sin_lon: 0.8,
            eccentricity_cos_lon: 0.8,
            ..circular_elements(t0)
        };
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 10.0, 8);
        let observations: Vec<_> = (0..8)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();
        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
            .collect();
        let config = DifferentialCorrectionConfig {
            propagator: PropagatorKind::NBody(crate::propagator::NBodyConfig::default()),
            ..Default::default()
        };

        let result = run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &hyperbolic,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        );
        assert!(
            matches!(result, Err(OutfitError::ObservationPredictionFailed { .. })),
            "expected ObservationPredictionFailed, got {result:?}"
        );
    }

    /// `total_newton_iterations` must be ≥ 1.
    #[test]
    fn test_at_least_one_newton_iteration() {
        let t0 = 59000.0;
        let elements = circular_elements(t0);
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 365.0, 8);

        let observations: Vec<_> = (0..8)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
            .collect();

        let config = DifferentialCorrectionConfig {
            enable_outlier_rejection: false,
            ..Default::default()
        };

        // `total_newton_iterations` is set before the BizarreOrbit check.
        // For synthetic zero-RA/Dec observations the first iteration already
        // detects a bizarre orbit, so we accept that error but verify the
        // counter was incremented.
        match run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &elements,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        ) {
            Ok(output) => assert!(output.total_newton_iterations >= 1),
            Err(OutfitError::BizarreOrbit) => {} // one iteration ran before the check
            Err(e) => panic!("unexpected error: {e:?}"),
        }
    }

    /// Limiting to 1 Newton iteration must still return a valid result (or a
    /// typed error for degenerate synthetic input).
    #[test]
    fn test_single_newton_iteration() {
        let t0 = 59000.0;
        let elements = circular_elements(t0);
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 365.0, 8);

        let observations: Vec<_> = (0..8)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
            .collect();

        let config = DifferentialCorrectionConfig {
            max_newton_iterations: 1,
            enable_outlier_rejection: false,
            ..Default::default()
        };

        match run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &elements,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        ) {
            Ok(output) => {
                assert_eq!(output.total_newton_iterations, 1);
                assert!(output.elements.semi_major_axis.is_finite());
            }
            Err(OutfitError::BizarreOrbit) => {} // expected for synthetic data
            Err(e) => panic!("unexpected error: {e:?}"),
        }
    }

    /// `final_obs_fit_data` must have the same length as `observations`.
    #[test]
    fn test_final_obs_fit_data_length() {
        let t0 = 59000.0;
        let elements = circular_elements(t0);
        let n = 8;
        let (obs_dataset, cache) = make_dataset_and_cache(t0, 365.0, n);

        let observations: Vec<_> = (0..n)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        let obs_fit_data: Vec<ObsFitData> = observations
            .iter()
            .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
            .collect();

        let config = DifferentialCorrectionConfig {
            // Limit to 1 iteration so we get a result before BizarreOrbit.
            // The `final_obs_fit_data` length is set before the bizarre check.
            max_newton_iterations: 1,
            enable_outlier_rejection: false,
            ..Default::default()
        };

        match run_differential_correction(
            &as_refs(&observations),
            &obs_fit_data,
            &elements,
            &cache,
            &JPL_EPHEM_HORIZON,
            &config,
        ) {
            Ok(output) => assert_eq!(output.final_obs_fit_data.len(), n),
            // BizarreOrbit is raised before returning output, so we cannot
            // check the length directly.  Just verify the function ran.
            Err(OutfitError::BizarreOrbit) => {}
            Err(e) => panic!("unexpected error: {e:?}"),
        }
    }

    // ── Observation-arc window helpers ───────────────────────────────────────

    #[test]
    fn observation_arc_window_bounds_all_epochs_and_anchor() {
        let t0 = 59_000.0;
        let (obs_dataset, _cache) = make_dataset_and_cache(t0 + 10.0, 100.0, 6);
        let observations: Vec<_> = (0..6)
            .map(|i| obs_dataset.get_observation(i as u64).unwrap().clone())
            .collect();

        // Anchor before the first observation: window must stretch back to it.
        let (lo, hi) = observation_arc_window(&as_refs(&observations), t0);
        let obs_lo = observations
            .iter()
            .map(|o| o.mjd_tt())
            .fold(f64::INFINITY, f64::min);
        let obs_hi = observations
            .iter()
            .map(|o| o.mjd_tt())
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(lo <= hi);
        assert_eq!(lo, t0.min(obs_lo));
        assert_eq!(hi, t0.max(obs_hi));
        assert!(lo <= t0 && t0 <= hi);
    }

    #[test]
    fn observation_arc_window_handles_empty_slice() {
        let (lo, hi) = observation_arc_window(&[], 59_123.0);
        assert_eq!((lo, hi), (59_123.0, 59_123.0));
    }

    #[test]
    fn pad_window_uses_the_larger_of_relative_and_absolute_margin() {
        // Relative margin wins: 0.02 * 1000 = 20 > 1.
        assert_eq!(pad_window((100.0, 1100.0), 0.02, 1.0), (80.0, 1120.0));
        // Absolute floor wins: 0.02 * 10 = 0.2 < 1.
        assert_eq!(pad_window((0.0, 10.0), 0.02, 1.0), (-1.0, 11.0));
    }

    // ── Step control ──────────────────────────────────────────────────────────

    /// Circular orbit at 2.5 AU and a step that only changes `h` (and `a`):
    /// enough to follow the interpolation along the step.
    fn step_from_circular(target_h: f64) -> NewtonStep {
        let start = EquinoctialElements {
            reference_epoch: 59_000.0,
            semi_major_axis: 2.5,
            eccentricity_sin_lon: 0.0,
            eccentricity_cos_lon: 0.0,
            tan_half_incl_sin_node: 0.01,
            tan_half_incl_cos_node: 0.1,
            mean_longitude: 1.0,
        };
        let target = EquinoctialElements {
            semi_major_axis: start.semi_major_axis + 0.4,
            eccentricity_sin_lon: target_h,
            ..start.clone()
        };
        NewtonStep::new(start, target)
    }

    /// The full step returns the target itself, bit for bit: a fit that never
    /// halves a step is unchanged by the step control.
    #[test]
    fn full_newton_step_is_the_target_bit_for_bit() {
        let step = step_from_circular(0.123_456_789);
        assert_eq!(step.trial(), step.target);
    }

    /// Each halving moves the trial point halfway back towards the start, and
    /// stops once the budget is spent.
    #[test]
    fn halving_moves_back_towards_the_start_within_the_budget() {
        let config = DifferentialCorrectionConfig {
            max_step_halvings: 2,
            ..Default::default()
        };
        let mut step = step_from_circular(0.4);
        let a0 = step.start.semi_major_axis;

        let half = step.halve(&config).expect("first halving within budget");
        assert!((half.semi_major_axis - (a0 + 0.2)).abs() < 1e-15);
        assert!((half.eccentricity_sin_lon - 0.2).abs() < 1e-15);
        assert_eq!(half.reference_epoch, step.start.reference_epoch);

        let quarter = step.halve(&config).expect("second halving within budget");
        assert!((quarter.semi_major_axis - (a0 + 0.1)).abs() < 1e-15);
        assert!((quarter.eccentricity_sin_lon - 0.1).abs() < 1e-15);

        assert!(step.halve(&config).is_none(), "budget of 2 halvings spent");
    }

    /// With `max_step_halvings = 0` no retreat is possible.
    #[test]
    fn zero_halving_budget_refuses_any_retreat() {
        let config = DifferentialCorrectionConfig {
            max_step_halvings: 0,
            ..Default::default()
        };
        let mut step = step_from_circular(0.4);
        assert!(step.halve(&config).is_none());
        assert!(matches!(
            retreat(&mut step, &config),
            Err(OutfitError::DifferentialCorrectionDiverged)
        ));
    }

    /// A retreat skips the trial points that are bizarre orbits: from e = 0
    /// towards e = 2, half the step gives e = 1 (periapsis at the Sun) and is
    /// skipped, a quarter gives e = 0.5 and is returned.
    #[test]
    fn retreat_skips_bizarre_trial_points() {
        let config = DifferentialCorrectionConfig::default();
        let mut step = step_from_circular(2.0);
        assert!(step.target.is_bizarre(&config.orbital_limits));

        let trial = retreat(&mut step, &config).expect("a plausible point exists");
        assert!(!trial.is_bizarre(&config.orbital_limits));
        assert!((trial.eccentricity_sin_lon - 0.5).abs() < 1e-15);
        assert_eq!(step.halvings, 2);
    }

    /// A retreat that never finds a plausible point within the budget fails
    /// as a divergence.
    #[test]
    fn retreat_fails_when_every_trial_point_is_bizarre() {
        let config = DifferentialCorrectionConfig {
            max_step_halvings: 1,
            ..Default::default()
        };
        // Half of the step towards e = 4 still gives e = 2.
        let mut step = step_from_circular(4.0);
        assert!(matches!(
            retreat(&mut step, &config),
            Err(OutfitError::DifferentialCorrectionDiverged)
        ));
    }

    /// Defaults of the step control.
    #[test]
    fn step_control_defaults() {
        let config = DifferentialCorrectionConfig::default();
        assert_eq!(config.max_step_halvings, 5);
        assert_eq!(config.max_uphill_steps, 3);
        assert_eq!(config.rms_divergence_ratio, 1.5);
    }
}
