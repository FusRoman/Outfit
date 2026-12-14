//! One-call IOD entry points on an [`ObsDataset`].
//!
//! [`FitIOD`] adds initial orbit determination to
//! [`photom::observation_dataset::ObsDataset`], for any [`IODMethod`]:
//!
//! - [`FitIOD::fit_iod`] – one trajectory;
//! - [`FitIOD::fit_full_iod`] – every trajectory, results in a
//!   [`FullOrbitResult`] map;
//! - `FitIOD::fit_full_iod_parallel` – same, on several threads (`parallel`
//!   feature).
//!
//! Each call prepares the dataset (error model, batch correction, cache) and
//! then fits. To prepare once and fit on demand or as a stream, use
//! [`PreparedDataset`] directly.

use std::collections::HashMap;

use hifitime::ut1::Ut1Provider;
use photom::{
    observation_dataset::{observation::Observation, ObsDataset},
    observer::error_model::ObsErrorModel,
    TrajId,
};

use crate::{
    constants::FitOrbitResult,
    initial_orbit_determination::{
        method::{IODContext, IODMethod},
        prepared::PreparedDataset,
    },
    FullOrbitResult, JPLEphem, OutfitError,
};

#[cfg(feature = "parallel")]
use rayon::iter::ParallelIterator;

/// Initial orbit determination on an [`ObsDataset`].
///
/// ```rust,no_run
/// use outfit::{FitIOD, Gauss};
/// # fn run(
/// #     dataset: photom::observation_dataset::ObsDataset,
/// #     jpl: &outfit::JPLEphem,
/// #     ut1: &hifitime::ut1::Ut1Provider,
/// # ) -> Result<(), outfit::OutfitError> {
/// use photom::observer::error_model::ObsErrorModel;
/// use rand::{rngs::StdRng, SeedableRng};
///
/// let gauss = Gauss::builder().n_noise_realizations(10).build()?;
/// let orbits = dataset.fit_full_iod(&gauss, jpl, ut1, ObsErrorModel::FCCT14, &mut StdRng::seed_from_u64(42))?;
/// # Ok(())
/// # }
/// ```
pub trait FitIOD {
    /// Fit every trajectory of the dataset with `method`.
    ///
    /// The dataset is prepared once ([`PreparedDataset::new`]); each
    /// trajectory then gets its own generator derived from a single draw of
    /// `rng`, so the results do not depend on the processing order.
    ///
    /// Arguments
    /// -----------------
    /// * `method` – The IOD method and its settings (for example
    ///   [`Gauss`](crate::initial_orbit_determination::gauss::Gauss)).
    /// * `jpl` – Planetary ephemeris.
    /// * `ut1_provider` – UT1 data for Earth orientation.
    /// * `error_model` – Astrometric error model assigned to every
    ///   observation.
    /// * `rng` – Source of the base seed.
    ///
    /// Return
    /// ----------
    /// * One result per trajectory; a trajectory that fails is an `Err`
    ///   entry, not an error of the call.
    /// * An error if the dataset cannot be prepared or has no trajectory
    ///   index.
    fn fit_full_iod<M: IODMethod>(
        self,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError>;

    /// Parallel version of [`FitIOD::fit_full_iod`] (Rayon); same results.
    #[cfg(feature = "parallel")]
    fn fit_full_iod_parallel<M: IODMethod>(
        self,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError>;

    /// Fit one trajectory with `method`.
    ///
    /// The whole dataset is prepared, then the trajectory is fitted with
    /// `rng` itself (after the base-seed draw).
    ///
    /// Return
    /// ----------
    /// * The orbit, or [`OutfitError::TrajectoryIdNotFound`], a preparation
    ///   error, or the method's failure (for example
    ///   [`OutfitError::NoViableOrbit`]).
    fn fit_iod<M: IODMethod>(
        self,
        traj: impl Into<TrajId>,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FitOrbitResult, OutfitError>;
}

impl FitIOD for ObsDataset {
    fn fit_iod<M: IODMethod>(
        self,
        traj: impl Into<TrajId>,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FitOrbitResult, OutfitError> {
        let prepared = PreparedDataset::new(
            self,
            jpl,
            ut1_provider,
            error_model,
            method.preparation(),
            rng,
        )?;
        prepared.fit_with_rng(&traj.into(), method, rng)
    }

    fn fit_full_iod<M: IODMethod>(
        self,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError> {
        let prepared = PreparedDataset::new(
            self,
            jpl,
            ut1_provider,
            error_model,
            method.preparation(),
            rng,
        )?;

        // `ahash::RandomState` has no `Default`, so the map is built by hand.
        let mut map = HashMap::with_hasher(ahash::RandomState::new());
        map.extend(prepared.fit_iter(method)?);
        Ok(map)
    }

    #[cfg(feature = "parallel")]
    fn fit_full_iod_parallel<M: IODMethod>(
        self,
        method: &M,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        error_model: ObsErrorModel,
        rng: &mut impl rand::Rng,
    ) -> Result<FullOrbitResult, OutfitError> {
        let prepared = PreparedDataset::new(
            self,
            jpl,
            ut1_provider,
            error_model,
            method.preparation(),
            rng,
        )?;

        let new_map = || HashMap::with_hasher(ahash::RandomState::new());

        // One map per Rayon task, merged at the end.
        let map = prepared
            .par_fit_iter(method)?
            .fold(new_map, |mut map, (k, v)| {
                map.insert(k, v);
                map
            })
            .reduce(new_map, |mut a, b| {
                a.extend(b);
                a
            });
        Ok(map)
    }
}

/// IOD of an already prepared, owned trajectory (used by the differential
/// correction when no initial orbit is given).
///
/// The observations are sorted by time before fitting.
pub(crate) fn run_iod_on_observations<M: IODMethod>(
    observations: &[Observation],
    ctx: &IODContext<'_>,
    method: &M,
    rng: &mut impl rand::Rng,
) -> Result<FitOrbitResult, OutfitError> {
    let mut refs: Vec<&Observation> = observations.iter().collect();
    refs.sort_by(|a, b| a.mjd_tt().total_cmp(&b.mjd_tt()));
    method.fit_observations(&refs, ctx, rng)
}
