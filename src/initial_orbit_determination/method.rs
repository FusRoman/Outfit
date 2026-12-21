//! The [`IODMethod`] trait implemented by every initial orbit determination
//! method, and the [`IODContext`] it runs in.

use std::fmt;

use photom::observation_dataset::observation::Observation;
use rand::Rng;

use crate::cache::OutfitCache;
use crate::constants::FitOrbitResult;
use crate::initial_orbit_determination::common::params::DatasetPreparation;
use crate::jpl_ephem::JPLEphem;
use crate::outfit_errors::OutfitError;

/// Shared, read-only resources needed to fit an orbit.
///
/// Fields
/// -----------------
/// * `cache` – Observer positions precomputed for every observation to fit,
///   possibly from several datasets (see [`OutfitCache::build`] and
///   [`OutfitCache::insert_dataset`]).
/// * `jpl` – Planetary ephemeris used to compute predicted positions.
///
/// A [`PreparedDataset`](crate::initial_orbit_determination::PreparedDataset)
/// builds both and hands out a context with
/// [`PreparedDataset::context`](crate::initial_orbit_determination::PreparedDataset::context).
#[derive(Clone, Copy)]
pub struct IODContext<'a> {
    pub cache: &'a OutfitCache,
    pub jpl: &'a JPLEphem,
}

impl<'a> IODContext<'a> {
    /// Bundle a cache and an ephemeris.
    pub fn new(cache: &'a OutfitCache, jpl: &'a JPLEphem) -> Self {
        Self { cache, jpl }
    }
}

/// An initial orbit determination (IOD) method.
///
/// A method finds a first orbit for a trajectory from its observations alone,
/// with no prior orbit. Every entry point of the crate is generic over this
/// trait: [`FitIOD`](crate::FitIOD), [`FitLSQ`](crate::FitLSQ) and
/// [`PreparedDataset`](crate::initial_orbit_determination::PreparedDataset)
/// accept any method, including one defined outside the crate.
///
/// Methods built on observation triplets (Gauss) also implement
/// [`TripletIODMethod`](crate::initial_orbit_determination::common::triplet_driver::TripletIODMethod)
/// and get [`IODMethod::estimate_best_orbit`] from
/// [`estimate_best_orbit_over_triplets`](crate::initial_orbit_determination::common::triplet_driver::estimate_best_orbit_over_triplets).
///
/// The trait is used through generics (static dispatch). `Sync` lets the
/// `parallel` entry points share one method between threads.
pub trait IODMethod: Sync {
    /// Raw result of the method for one trajectory (for example
    /// [`GaussResult`](crate::initial_orbit_determination::gauss::GaussResult)).
    type Solution: Clone + fmt::Debug + Send;

    /// How the dataset is prepared before fitting (batch RMS correction).
    fn preparation(&self) -> &DatasetPreparation;

    /// Best orbit of one trajectory.
    ///
    /// Arguments
    /// -----------------
    /// * `observations` – The trajectory, sorted by increasing time. The error
    ///   model must already be applied, and `ctx.cache` must cover every
    ///   observation.
    /// * `ctx` – Cache and ephemeris.
    /// * `rng` – Source of randomness, if the method uses any.
    ///
    /// Return
    /// ----------
    /// * The best solution and its quality score (RMS of the normalized
    ///   residuals for the triplet methods), or the reason no orbit was found.
    fn estimate_best_orbit(
        &self,
        observations: &[&Observation],
        ctx: &IODContext<'_>,
        rng: &mut impl Rng,
    ) -> Result<(Self::Solution, f64), OutfitError>;

    /// Wrap a solution and its score in the [`FitOrbitResult`] variant of the
    /// method.
    fn into_fit_result(solution: Self::Solution, rms: f64) -> FitOrbitResult;

    /// [`IODMethod::estimate_best_orbit`] followed by
    /// [`IODMethod::into_fit_result`].
    fn fit_observations(
        &self,
        observations: &[&Observation],
        ctx: &IODContext<'_>,
        rng: &mut impl Rng,
    ) -> Result<FitOrbitResult, OutfitError> {
        self.estimate_best_orbit(observations, ctx, rng)
            .map(|(solution, rms)| Self::into_fit_result(solution, rms))
    }
}
