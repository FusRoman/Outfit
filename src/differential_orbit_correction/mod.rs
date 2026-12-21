use nalgebra::Matrix2;
use photom::observation_dataset::observation::Observation;

pub mod diff_cor;
pub mod least_square;
pub mod levenberg_marquardt;
pub mod obs_dataset_api;
pub mod obs_fit_data;
pub mod outlier_rejection;
pub mod single_iteration;

pub use diff_cor::{
    run_differential_correction, DifferentialCorrectionConfig, DifferentialCorrectionMethod,
    DifferentialCorrectionOutput, DifferentialCorrectionStatus,
};
pub use least_square::{
    angular_diff, rescale_covariance, solve_weighted_least_squares, DifferentialCorrectionResult,
    ObservationEquation, OrbitalUncertainty,
};
pub use levenberg_marquardt::LevenbergMarquardtConfig;
pub use obs_dataset_api::FitLSQ;
pub use obs_fit_data::{ObsFitData, ObsSelection};
pub use outlier_rejection::{update_observation_selection, OutlierRejectionConfig};
pub use single_iteration::{single_iteration, SingleIterationResult};

use crate::{
    cache::OutfitCache,
    constants::FitOrbitResult,
    initial_orbit_determination::{api::run_iod_on_observations, IODContext, IODMethod},
    EquinoctialElements, JPLEphem, OutfitError,
};

/// Returns the 2×2 diagonal weight matrix for a single astrometric observation.
///
/// The weight matrix encodes the per-axis measurement precision:
///
/// ```text
/// W = diag(1/σ_α², 1/σ_δ²)
/// ```
///
/// When `rejected` is `true` a zero matrix is returned, which effectively
/// removes the observation from all subsequent linear-algebra steps (normal
/// matrix accumulation, residual summation, etc.).
///
/// # Arguments
///
/// - `obs` — the observation whose RA/Dec errors define the weights.
/// - `rejected` — pass `true` to exclude the observation from the fit.
///
/// # Returns
///
/// A symmetric 2×2 matrix.  The off-diagonal entries are always `0` (no
/// cross-correlation between RA and Dec is assumed).
pub fn observation_weight(obs: &Observation, rejected: bool) -> Matrix2<f64> {
    if rejected {
        return Matrix2::zeros();
    }

    let sa2 = obs.equ_coord().ra_error.powf(2.0);
    let sd2 = obs.equ_coord().dec_error.powf(2.0);
    Matrix2::new(1.0 / sa2, 0.0, 0.0, 1.0 / sd2)
}

/// Differential correction of one trajectory, started from an IOD orbit.
///
/// Builds the starting equinoctial elements, from `initial_orbits` when
/// given or else from an IOD run with `iod_method`, then the per-observation
/// weights from the observation uncertainties, and runs
/// [`run_differential_correction`].
///
/// # Arguments
///
/// - `observations` — time-sorted observations of one trajectory, with their
///   uncertainties already set by the error model.
/// - `cache` — observer geometry cache of the dataset the observations come
///   from.
/// - `jpl` — planetary ephemeris.
/// - `iod_method` — IOD method used when `initial_orbits` is `None`.
/// - `diff_cor_config` — tuning of the correction.
/// - `initial_orbits` — starting orbit, which must be an IOD result; `None`
///   runs `iod_method` first.
/// - `rng` — random generator of the IOD (unused when `initial_orbits` is
///   given).
///
/// # Returns
///
/// `FitOrbitResult::DifferentialCorrection((elements, normalised_rms))`, the
/// elements carrying the covariance of the fit. The run status
/// ([`DifferentialCorrectionStatus`]) is not kept in this result: call
/// [`run_differential_correction`] directly when it matters.
///
/// # Errors
///
/// - Any error of the IOD when `initial_orbits` is `None`.
/// - [`OutfitError::DifferentialCorrectionFailed`] if `initial_orbits` is
///   itself a differential-correction result.
/// - Every error of [`run_differential_correction`]
///   ([`OutfitError::DifferentialCorrectionDiverged`],
///   [`OutfitError::BizarreOrbit`], …). The starting orbit is **not**
///   returned in place of a failed correction: a caller that wants it as a
///   fallback keeps its own copy.
pub fn differential_correction<M: IODMethod>(
    observations: &[&Observation],
    cache: &OutfitCache,
    jpl: &JPLEphem,
    iod_method: &M,
    diff_cor_config: &DifferentialCorrectionConfig,
    initial_orbits: Option<&FitOrbitResult>,
    rng: &mut impl rand::Rng,
) -> Result<FitOrbitResult, OutfitError> {
    // ── Obtain the starting equinoctial elements ──────────────────────────────
    let initial_orbit: FitOrbitResult = match initial_orbits {
        Some(FitOrbitResult::DifferentialCorrection(_)) => {
            return Err(OutfitError::DifferentialCorrectionFailed(
                "differential_correction expects an IOD result as initial orbit, \
             got a DifferentialCorrection result (use differential_correction_from_elements \
             to start from any orbit)"
                    .to_string(),
            ));
        }
        Some(orbit) => orbit.clone(),
        None => {
            run_iod_on_observations(observations, &IODContext::new(cache, jpl), iod_method, rng)?
        }
    };

    let equinoctial_elements = initial_orbit
        .orbital_elements()
        .to_equinoctial()?
        .as_equinoctial()
        .ok_or(OutfitError::InvalidConversion(
            "Conversion to equinoctial elements failed".to_string(),
        ))?;

    let dc_output = differential_correction_from_elements(
        observations,
        &equinoctial_elements,
        cache,
        jpl,
        diff_cor_config,
    )?;
    let normalised_rms = dc_output.normalised_rms;
    Ok(FitOrbitResult::DifferentialCorrection((
        dc_output.into(),
        normalised_rms,
    )))
}

/// Differential correction of one trajectory, started from any orbit.
///
/// Weights every observation by its astrometric uncertainties
/// (`1/σ²`, already set by the error model), then runs
/// [`run_differential_correction`] from `initial_elements`. The start can be
/// an IOD orbit, a previous fit, or the state of another estimator (e.g. a
/// Kalman filter converted to equinoctial elements); unlike
/// [`differential_correction`], nothing requires it to come from an IOD.
///
/// # Arguments
///
/// - `observations` — the observations of one object, possibly from several
///   datasets, with their uncertainties set. Their observer states must be in
///   `cache` (see [`OutfitCache::insert_dataset`]).
/// - `initial_elements` — starting orbit.
/// - `cache` — observer geometry of the observations.
/// - `jpl` — planetary ephemeris.
/// - `config` — tuning of the correction (propagator, outlier rejection,
///   Levenberg–Marquardt fallback, …).
///
/// # Returns
///
/// The full [`DifferentialCorrectionOutput`]: corrected elements, covariance
/// ([`DifferentialCorrectionOutput::uncertainty`]), per-observation residuals
/// and selection, run status and method. Check
/// [`DifferentialCorrectionOutput::status`] before treating the orbit as
/// converged.
///
/// # Errors
///
/// Every error of [`run_differential_correction`]
/// ([`OutfitError::DifferentialCorrectionDiverged`],
/// [`OutfitError::BizarreOrbit`], [`OutfitError::ObservationNotCached`], …).
pub fn differential_correction_from_elements(
    observations: &[&Observation],
    initial_elements: &EquinoctialElements,
    cache: &OutfitCache,
    jpl: &JPLEphem,
    config: &DifferentialCorrectionConfig,
) -> Result<DifferentialCorrectionOutput, OutfitError> {
    let obs_fit_data: Vec<ObsFitData> = observations
        .iter()
        .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
        .collect();
    run_differential_correction(
        observations,
        &obs_fit_data,
        initial_elements,
        cache,
        jpl,
        config,
    )
}
