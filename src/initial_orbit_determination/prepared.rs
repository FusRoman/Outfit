//! A dataset prepared once for fitting, then fitted trajectory by trajectory.
//!
//! [`PreparedDataset`] is the middle layer of the IOD API, between the
//! one-call entry points of [`FitIOD`](crate::FitIOD) and the building blocks
//! of [`common`](crate::initial_orbit_determination::common). Use it to fit
//! trajectories on demand or as a stream, without rebuilding the cache or
//! keeping every result in memory:
//!
//! ```rust,no_run
//! use outfit::initial_orbit_determination::{gauss::Gauss, PreparedDataset};
//! # fn run(
//! #     dataset: photom::observation_dataset::ObsDataset,
//! #     jpl: &outfit::JPLEphem,
//! #     ut1: &hifitime::ut1::Ut1Provider,
//! # ) -> Result<(), outfit::OutfitError> {
//! use photom::observer::error_model::ObsErrorModel;
//! use rand::{rngs::StdRng, SeedableRng};
//!
//! let gauss = Gauss::default();
//! let prepared = PreparedDataset::new(
//!     dataset,
//!     jpl,
//!     ut1,
//!     ObsErrorModel::FCCT14,
//!     &gauss.params().preparation,
//!     &mut StdRng::seed_from_u64(42),
//! )?;
//!
//! // One trajectory
//! let orbit = prepared.fit("K09R05F", &gauss)?;
//!
//! // Every trajectory, one at a time
//! for (traj_id, result) in prepared.fit_iter(&gauss)? {
//!     println!("{traj_id:?}: {:?}", result.map(|r| r.orbit_quality()));
//! }
//! # Ok(())
//! # }
//! ```

use hifitime::ut1::Ut1Provider;
use photom::{
    observation_dataset::{observation::Observation, ObsDataset},
    observer::error_model::{ModelCorrection, ObsErrorModel},
    TrajId,
};
use rand::{rngs::SmallRng, Rng, SeedableRng};

use crate::{
    cache::OutfitCache,
    constants::FitOrbitResult,
    initial_orbit_determination::{
        common::params::DatasetPreparation,
        method::{IODContext, IODMethod},
    },
    JPLEphem, OutfitError,
};

#[cfg(feature = "parallel")]
use rayon::iter::ParallelIterator;

/// A dataset ready to be fitted: error model applied, uncertainties
/// corrected, observer positions cached, base random seed drawn.
///
/// Every trajectory fitted with [`PreparedDataset::fit`],
/// [`PreparedDataset::fit_iter`] or `par_fit_iter` gets its own random
/// generator seeded from the base seed and the trajectory id, so a result
/// does not depend on the order or on the thread it was computed in.
pub struct PreparedDataset<'a> {
    dataset: ObsDataset,
    cache: OutfitCache,
    jpl: &'a JPLEphem,
    base_seed: u64,
}

impl<'a> PreparedDataset<'a> {
    /// Prepare `dataset` for fitting.
    ///
    /// Steps, in order:
    /// 1. assign `error_model` to every observation and apply it;
    /// 2. correct the uncertainties of observations taken in the same night
    ///    batch (`preparation.gap_max`);
    /// 3. compute the observer positions of every observation
    ///    ([`OutfitCache::build`]);
    /// 4. draw the base seed from `rng` (one draw).
    ///
    /// Return
    /// ----------
    /// * The prepared dataset, or the error of the cache construction (for
    ///   example an observation without observer, or an epoch outside the
    ///   ephemeris).
    pub fn new(
        dataset: ObsDataset,
        jpl: &'a JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        preparation: &DatasetPreparation,
        rng: &mut impl Rng,
    ) -> Result<Self, OutfitError> {
        let dataset = dataset
            .with_error_model(error_model)
            .apply_model_errors()
            .apply_batch_rms_correction(preparation.gap_max);

        let cache = OutfitCache::build(&dataset, jpl, ut1_provider, true)?;

        // All per-trajectory generators derive from this single draw, so the
        // results do not depend on the order trajectories are processed in.
        let base_seed: u64 = rng.random();

        Ok(Self {
            dataset,
            cache,
            jpl,
            base_seed,
        })
    }

    /// Cache and ephemeris, to call a method directly
    /// ([`IODMethod::estimate_best_orbit`]) or a building block.
    pub fn context(&self) -> IODContext<'_> {
        IODContext::new(&self.cache, self.jpl)
    }

    /// The prepared dataset (error model and corrections applied).
    pub fn dataset(&self) -> &ObsDataset {
        &self.dataset
    }

    /// The observer-position cache.
    pub fn cache(&self) -> &OutfitCache {
        &self.cache
    }

    /// The seed every per-trajectory generator is derived from.
    pub fn base_seed(&self) -> u64 {
        self.base_seed
    }

    /// Random generator of one trajectory: `SmallRng` seeded with
    /// `base_seed ^ traj_id.stable_hash()`.
    pub fn trajectory_rng(&self, traj_id: &TrajId) -> SmallRng {
        SmallRng::seed_from_u64(self.base_seed ^ traj_id.stable_hash())
    }

    /// Observations of one trajectory, sorted by increasing time.
    ///
    /// Return
    /// ----------
    /// * The observations, or [`OutfitError::TrajectoryIdNotFound`].
    pub fn trajectory(&self, traj_id: &TrajId) -> Result<Vec<&Observation>, OutfitError> {
        let materialized = self
            .dataset
            .materialize_trajectory(traj_id)
            .ok_or_else(|| OutfitError::TrajectoryIdNotFound(traj_id.clone()))?;

        let mut observations: Vec<&Observation> = materialized.collect_into_vec();
        observations.sort_by(|a, b| a.mjd_tt().total_cmp(&b.mjd_tt()));
        Ok(observations)
    }

    /// Fit one trajectory with its own derived generator
    /// ([`PreparedDataset::trajectory_rng`]).
    ///
    /// The result is the one [`PreparedDataset::fit_iter`] gives for this
    /// trajectory.
    pub fn fit<M: IODMethod>(
        &self,
        traj_id: impl Into<TrajId>,
        method: &M,
    ) -> Result<FitOrbitResult, OutfitError> {
        let traj_id = traj_id.into();
        let mut rng = self.trajectory_rng(&traj_id);
        self.fit_with_rng(&traj_id, method, &mut rng)
    }

    /// Fit one trajectory with a caller-provided generator.
    pub fn fit_with_rng<M: IODMethod>(
        &self,
        traj_id: &TrajId,
        method: &M,
        rng: &mut impl Rng,
    ) -> Result<FitOrbitResult, OutfitError> {
        let observations = self.trajectory(traj_id)?;
        method.fit_observations(&observations, &self.context(), rng)
    }

    /// Fit every trajectory, one at a time, in index order.
    ///
    /// Return
    /// ----------
    /// * An iterator of `(trajectory id, result)`; a failed trajectory is an
    ///   `Err` item and does not stop the iteration.
    /// * [`OutfitError::NoTrajectoryIndex`] if the dataset has no trajectory
    ///   index.
    pub fn fit_iter<'s, M: IODMethod>(
        &'s self,
        method: &'s M,
    ) -> Result<impl Iterator<Item = (TrajId, Result<FitOrbitResult, OutfitError>)> + 's, OutfitError>
    {
        let ids = self
            .dataset
            .iter_traj_id()
            .ok_or(OutfitError::NoTrajectoryIndex)?;
        Ok(ids.map(move |traj_id| (traj_id.clone(), self.fit(traj_id.clone(), method))))
    }

    /// Parallel version of [`PreparedDataset::fit_iter`] (Rayon).
    ///
    /// Each item is identical to the one [`PreparedDataset::fit_iter`] gives,
    /// whatever the number of threads.
    #[cfg(feature = "parallel")]
    pub fn par_fit_iter<'s, M: IODMethod>(
        &'s self,
        method: &'s M,
    ) -> Result<
        impl ParallelIterator<Item = (TrajId, Result<FitOrbitResult, OutfitError>)> + 's,
        OutfitError,
    > {
        let ids = self
            .dataset
            .par_iter_traj_id()
            .ok_or(OutfitError::NoTrajectoryIndex)?;
        Ok(ids.map(move |traj_id| (traj_id.clone(), self.fit(traj_id.clone(), method))))
    }
}
