//! Least-squares orbit fitting entry points for [`ObsDataset`].
//!
//! This module exposes the [`FitLSQ`] trait, which adds differential orbit
//! correction methods directly to
//! [`photom::observation_dataset::ObsDataset`].
//!
//! The main entry point is [`FitLSQ::fit_lsq`], which runs the full
//! differential-correction pipeline for every trajectory in the dataset.
//! When no initial orbit is provided for a trajectory, a preliminary orbit is
//! first derived via the Gauss IOD method and then fed into the
//! differential-correction loop.
//!
//! # Type aliases
//!
//! - [`crate::constants::Chi2`] — scalar quality metric (normalised RMS after
//!   the final iteration).
//! - [`crate::FullOrbitResult`] — batch result map keyed by trajectory ID.

use std::collections::HashMap;

use crate::{
    constants::FitOrbitResult,
    differential_orbit_correction::{
        diff_cor::DifferentialCorrectionConfig, differential_correction,
    },
    initial_orbit_determination::{IODMethod, PreparedDataset},
    FullOrbitResult, JPLEphem, OutfitError,
};
use hifitime::ut1::Ut1Provider;
use photom::{
    observation_dataset::{observation::Observation, ObsDataset},
    observer::error_model::ObsErrorModel,
    TrajId,
};

// ─────────────────────────────────────────────────────────────────────────────
// Trait definition
// ─────────────────────────────────────────────────────────────────────────────

/// Extension trait that adds differential orbit correction to [`ObsDataset`].
///
/// Import this trait to call [`fit_lsq`](FitLSQ::fit_lsq) on any
/// [`ObsDataset`] value.
pub trait FitLSQ {
    /// Run the differential-correction pipeline for **every** trajectory in
    /// the dataset.
    ///
    /// For each trajectory:
    ///
    /// 1. If `initial_orbits` contains an entry for that trajectory, it is
    ///    converted to equinoctial elements and used as the starting point.
    /// 2. Otherwise a preliminary orbit is first derived with `iod_method`
    ///    and used as the starting point.
    /// 3. The differential-correction loop is run using `diff_cor_config`.
    ///
    /// # Arguments
    ///
    /// - `jpl` — JPL planetary ephemeris.
    /// - `ut1_provider` — UT1 time-scale data for Earth orientation.
    /// - `error_model` — astrometric error model applied to every observation
    ///   before the fit.
    /// - `iod_method` — IOD method (for example [`Gauss`](crate::Gauss)) used
    ///   when no initial orbit is provided for a trajectory; its
    ///   [`preparation`](IODMethod::preparation) settings also drive the
    ///   batch correction of the dataset.
    /// - `diff_cor_config` — differential-correction tuning parameters.
    /// - `initial_orbits` — optional map from trajectory ID to a known initial
    ///   orbit.  Trajectories absent from this map (or when the map is `None`)
    ///   will be initialised via IOD.
    /// - `rng` — source of randomness for IOD noise sampling.
    ///
    /// # Returns
    ///
    /// - `Ok(FullOrbitResult)` — one entry per trajectory:
    ///   `Ok(FitOrbitResult::DifferentialCorrection(…))` for a corrected orbit,
    ///   or `Err(OutfitError)` when the IOD or the differential correction of
    ///   that trajectory failed (the initial orbit is not returned in place of
    ///   a failed correction).
    /// - `Err(OutfitError)` — the dataset could not be prepared (see
    ///   *Errors*).
    ///
    /// # Quality metric — normalised RMS
    ///
    /// Each successful entry in the returned map carries a scalar quality
    /// metric (`Chi2`, accessible as the second element of
    /// [`FitOrbitResult::DifferentialCorrection`]).  This is the **normalised
    /// RMS** of the final fit, defined as:
    ///
    /// \\[ \text{normalised\_rms} = \sqrt{\frac{\xi^\top W \xi}{n_{\text{active}}}} \\]
    ///
    /// where **ξ** is the vector of residuals (observed minus computed
    /// positions in RA and Dec), **W** the diagonal weight matrix (inverse
    /// of the per-observation variances), and *n*_active the total number of
    /// active scalar measurements (2 per optical observation).
    ///
    /// This is the **square root of the reduced chi²** (chi² per degree of
    /// freedom, with the number of degrees of freedom approximated by
    /// *n*_active):
    ///
    /// - **≈ 1.0** — residuals are consistent with the reported observation
    ///   uncertainties; the fit is statistically good.
    /// - **> 1.0** — residuals exceed the expected noise; the orbit does not
    ///   fit well, or the uncertainties are under-estimated.
    /// - **< 1.0** — residuals are smaller than the noise; the uncertainties
    ///   may be over-estimated, or the fit is over-constrained.
    ///
    /// Unlike the raw chi² (which grows with the number of observations), the
    /// normalised RMS is directly comparable across trajectories with
    /// different numbers of observations.
    ///
    /// # Errors
    ///
    /// Returns [`OutfitError`] if the shared observer cache cannot be built.
    /// Individual trajectory failures are stored as `Err(…)` entries inside
    /// the returned [`FullOrbitResult`].
    #[allow(clippy::too_many_arguments)]
    fn fit_lsq<M: IODMethod>(
        self,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        iod_method: &M,
        diff_cor_config: &DifferentialCorrectionConfig,
        initial_orbits: Option<&FullOrbitResult>,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError>;
}

// ─────────────────────────────────────────────────────────────────────────────
// Implementation
// ─────────────────────────────────────────────────────────────────────────────

impl FitLSQ for ObsDataset {
    fn fit_lsq<M: IODMethod>(
        self,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        iod_method: &M,
        diff_cor_config: &DifferentialCorrectionConfig,
        initial_orbits: Option<&FullOrbitResult>,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError> {
        // ── 1. Error model, batch correction, cache and base seed ─────────────
        let prepared = PreparedDataset::new(
            self,
            jpl,
            ut1_provider,
            error_model,
            iod_method.preparation(),
            rng,
        )?;

        // ── 2. Iterate over trajectories ──────────────────────────────────────
        let mut result_map = HashMap::with_hasher(ahash::RandomState::new());

        let traj_ids: Vec<TrajId> = prepared
            .dataset()
            .iter_traj_id()
            .ok_or(OutfitError::NoTrajectoryIndex)?
            .cloned()
            .collect();

        for traj_id in &traj_ids {
            let mut local_rng = prepared.trajectory_rng(traj_id);

            let outcome = run_differential_correction_for_trajectory(
                traj_id,
                &prepared,
                iod_method,
                diff_cor_config,
                initial_orbits,
                &mut local_rng,
            );

            result_map.insert(traj_id.clone(), outcome);
        }

        Ok(result_map)
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Internal helpers
// ─────────────────────────────────────────────────────────────────────────────

/// Runs the full pipeline (IOD if needed + differential correction) for a
/// single trajectory.
///
/// Returns `Ok(FitOrbitResult::DifferentialCorrection(…))` on success or an
/// [`OutfitError`] on any failure (IOD failure, bizarre orbit, divergence, …).
fn run_differential_correction_for_trajectory<M: IODMethod>(
    traj_id: &TrajId,
    prepared: &PreparedDataset<'_>,
    iod_method: &M,
    diff_cor_config: &DifferentialCorrectionConfig,
    initial_orbits: Option<&FullOrbitResult>,
    rng: &mut impl rand::Rng,
) -> Result<FitOrbitResult, OutfitError> {
    // Owned, time-sorted observations of the trajectory.
    let observations: Vec<Observation> =
        prepared.trajectory(traj_id)?.into_iter().cloned().collect();

    let orbit = initial_orbits
        .and_then(|map| map.get(traj_id))
        .and_then(|r| r.as_ref().ok());

    let ctx = prepared.context();
    differential_correction(
        observations.as_slice(),
        ctx.cache,
        ctx.jpl,
        iod_method,
        diff_cor_config,
        orbit,
        rng,
    )
}
