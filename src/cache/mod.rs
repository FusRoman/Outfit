//! Observer position cache for trajectory fitting.
//!
//! This module is the public entry point for the two-level observer cache used by
//! Outfit before any trajectory fitting or residual computation. The cache is
//! filled from one or several [`photom::observation_dataset::ObsDataset`]s and
//! then queried with the observations themselves throughout the fitting
//! pipeline, avoiding repeated ephemeris lookups.
//!
//! # Two-level design
//!
//! The cache is split into two complementary layers:
//!
//! ## 1. Body-fixed layer — [`observer_fixed_cache`](crate::cache::observer_fixed_cache)
//!
//! Stores the **time-independent** Earth-fixed (ECEF-like) position and velocity
//! of every observer. Keyed by `ObserverId`. Filled first because the centric
//! layer depends on it.
//!
//! ## 2. Observer-centric layer — [`observer_centric_cache`](crate::cache::observer_centric_cache)
//!
//! Stores the **epoch-dependent** geocentric and heliocentric position (and
//! geocentric velocity) of an observer at an epoch. Keyed by
//! [`ObserverEpoch`]: every observation of one observer at one epoch (all the
//! detections of one exposure) shares a single entry, whatever dataset it
//! comes from.
//!
//! # Several datasets
//!
//! A cache is not tied to a dataset: [`OutfitCache::insert_dataset`] adds the
//! observers and epochs of another dataset, computing only the missing
//! entries. An orbit can then be fitted on observations taken from several
//! datasets (e.g. one dataset per night of a survey). For a long-lived cache,
//! [`OutfitCache::retain_epochs`] drops the entries no longer needed.
//!
//! # Usage
//!
//! ```rust,ignore
//! let mut cache = OutfitCache::build(&night_1, &jpl, &ut1_provider, true)?;
//! cache.insert_dataset(&night_2, &jpl, &ut1_provider)?;
//!
//! // Per-observation accessors (any observation of night_1 or night_2):
//! let geo_pos  = cache.geocentric_position(obs)?;
//! let geo_vel  = cache.geocentric_velocity(obs)?;
//! let helio    = cache.helio_position(obs)?;
//!
//! // Per-observer accessor:
//! let fixed    = cache.fixed(observer_id);
//! ```

pub mod observer_centric_cache;
pub mod observer_fixed_cache;

use hifitime::ut1::Ut1Provider;
use photom::{
    observation_dataset::{observation::Observation, ObsDataset},
    observer::dataset::ObserverId,
    MJDTT,
};

pub use crate::cache::observer_centric_cache::ObserverEpoch;
use crate::{
    cache::{
        observer_centric_cache::{
            compute_centric_entries, CentricObserverCache, ObserverCentricCache,
            ObserverGeocentricPosition, ObserverGeocentricVelocity, ObserverHeliocentricPosition,
        },
        observer_fixed_cache::{BodyFixedObserverCache, ObserverFixedCache},
    },
    JPLEphem, OutfitError,
};

/// Precomputed observer positions, keyed by observer and epoch.
///
/// [`OutfitCache`] holds:
///
/// - a body-fixed layer ([`BodyFixedObserverCache`]): the time-independent
///   Earth-fixed state of each observer;
/// - an observer-centric layer ([`CentricObserverCache`]): the geocentric and
///   heliocentric state of an observer at an epoch, one entry per
///   [`ObserverEpoch`].
///
/// Frames and units:
///
/// - geocentric observer position and velocity: **ecliptic mean J2000**
///   (AU, AU/day);
/// - heliocentric observer position: **equatorial mean J2000** (AU), the
///   frame of the line-of-sight unit vectors built from RA/Dec, with which
///   Gauss IOD combines it directly.
///
/// # Build
///
/// [`OutfitCache::build`] fills the cache from one dataset;
/// [`OutfitCache::insert_dataset`] adds more. The accessors take an
/// [`Observation`] and fail with [`OutfitError::ObservationNotCached`] when
/// its observer state is not in the cache.
#[derive(Debug, Clone)]
pub struct OutfitCache {
    /// Whether the centric entries carry the observer velocities.
    cache_velocity: bool,
    /// Epoch-dependent observer states, one per observer epoch.
    observer_centric: CentricObserverCache,
    /// Time-independent observer states, one per observer.
    observer_fixed: BodyFixedObserverCache,
}

impl OutfitCache {
    /// An empty cache.
    ///
    /// # Arguments
    ///
    /// - `cache_velocity` — whether the entries computed later carry the
    ///   observer velocities (needed by the differential correction and the
    ///   N-body propagation; not by Gauss IOD). If `false`, the velocity fields
    ///   are `None`, to save computation time and memory.
    pub fn new(cache_velocity: bool) -> Self {
        Self {
            cache_velocity,
            observer_centric: CentricObserverCache::new(),
            observer_fixed: BodyFixedObserverCache::new(),
        }
    }

    /// Builds the cache for every observation of `obs_dataset`.
    ///
    /// Shorthand for [`OutfitCache::new`] followed by
    /// [`OutfitCache::insert_dataset`].
    ///
    /// # Arguments
    ///
    /// - `obs_dataset` — the observations to cache; all observers must have
    ///   valid geodetic coordinates and every observation an observer.
    /// - `jpl` — JPL planetary ephemeris (DE440 or compatible) for heliocentric
    ///   Earth positions.
    /// - `ut1_provider` — UT1 time scale data for computing Earth's sidereal angle
    ///   at each observation epoch.
    /// - `cache_velocity` — see [`OutfitCache::new`].
    ///
    /// # Errors
    ///
    /// Every error of [`OutfitCache::insert_dataset`].
    pub fn build(
        obs_dataset: &ObsDataset,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        cache_velocity: bool,
    ) -> Result<Self, OutfitError> {
        let mut cache = Self::new(cache_velocity);
        cache.insert_dataset(obs_dataset, jpl, ut1_provider)?;
        Ok(cache)
    }

    /// Adds the observers and observation epochs of `obs_dataset`.
    ///
    /// Only the observer epochs not yet in the cache are computed: inserting a
    /// dataset twice, or two datasets sharing exposures, costs nothing more.
    /// On error the cache is left unchanged.
    ///
    /// # Arguments
    ///
    /// - `obs_dataset` — the observations to cache.
    /// - `jpl`, `ut1_provider` — see [`OutfitCache::build`].
    ///
    /// # Returns
    ///
    /// The number of observer epochs added.
    ///
    /// # Errors
    ///
    /// - [`OutfitError::ConflictingObserver`] when an observer of the dataset
    ///   is already cached with a different position (two datasets numbering
    ///   their custom observers independently);
    /// - [`OutfitError::ObserverIdIsNone`] when an observation has no observer;
    /// - the dataset's observer iterator errors, and those of the body-fixed
    ///   and centric computations (e.g. an epoch outside the UT1 or JPL range).
    pub fn insert_dataset(
        &mut self,
        obs_dataset: &ObsDataset,
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
    ) -> Result<usize, OutfitError> {
        let mut new_observers = BodyFixedObserverCache::new();
        for (observer_id, observer) in obs_dataset.iter_observer()? {
            let fixed = ObserverFixedCache::try_from(observer)?;
            match self.observer_fixed.get(&observer_id) {
                Some(known) if *known != fixed => {
                    return Err(OutfitError::ConflictingObserver(observer_id))
                }
                Some(_) => {}
                None => {
                    new_observers.insert(observer_id, fixed);
                }
            }
        }

        let mut seen = ahash::AHashSet::new();
        let mut keys = Vec::new();
        for observation in obs_dataset.iter_observations() {
            let key = ObserverEpoch::of(observation)?;
            if !self.observer_centric.contains_key(&key) && seen.insert(key) {
                keys.push(key);
            }
        }

        let entries = {
            let fixed_of = |id: &ObserverId| {
                self.observer_fixed
                    .get(id)
                    .or_else(|| new_observers.get(id))
            };
            let mut needed = BodyFixedObserverCache::new();
            for key in &keys {
                let observer = key.observer();
                if !needed.contains_key(&observer) {
                    let fixed =
                        fixed_of(&observer).ok_or(OutfitError::UnknownObserver(observer))?;
                    needed.insert(observer, fixed.clone());
                }
            }
            compute_centric_entries(jpl, ut1_provider, &keys, &needed, self.cache_velocity)?
        };

        self.observer_fixed.extend(new_observers);
        let n_added = entries.len();
        self.observer_centric.extend(entries);
        Ok(n_added)
    }

    /// Keeps only the observer epochs whose epoch (MJD TT) satisfies `keep`.
    ///
    /// For a long-lived cache fed night after night, this drops the epochs no
    /// fit will need again. Observers are kept.
    pub fn retain_epochs(&mut self, mut keep: impl FnMut(MJDTT) -> bool) {
        self.observer_centric.retain(|key, _| keep(key.mjd_tt()));
    }

    /// Whether the centric entries carry the observer velocities.
    pub fn caches_velocity(&self) -> bool {
        self.cache_velocity
    }

    /// Number of cached observer epochs.
    pub fn len(&self) -> usize {
        self.observer_centric.len()
    }

    /// Whether no observer epoch is cached.
    pub fn is_empty(&self) -> bool {
        self.observer_centric.is_empty()
    }

    /// Number of cached observers.
    pub fn n_observers(&self) -> usize {
        self.observer_fixed.len()
    }

    /// The cached state of the observer of `observation` at its epoch.
    ///
    /// # Errors
    ///
    /// - [`OutfitError::ObserverIdIsNone`] when the observation has no observer;
    /// - [`OutfitError::ObservationNotCached`] when its observer epoch is not
    ///   in the cache.
    pub fn centric(&self, observation: &Observation) -> Result<&ObserverCentricCache, OutfitError> {
        let key = ObserverEpoch::of(observation)?;
        self.observer_centric
            .get(&key)
            .ok_or(OutfitError::ObservationNotCached {
                observer: key.observer(),
                mjd_tt: key.mjd_tt(),
            })
    }

    /// The body-fixed state of `observer_id`, if it is cached.
    pub fn fixed(&self, observer_id: ObserverId) -> Option<&ObserverFixedCache> {
        self.observer_fixed.get(&observer_id)
    }

    /// Geocentric position of the observer of `observation` at its epoch,
    /// **ecliptic mean J2000**, in **AU**.
    ///
    /// # Errors
    ///
    /// See [`OutfitCache::centric`].
    pub fn geocentric_position(
        &self,
        observation: &Observation,
    ) -> Result<&ObserverGeocentricPosition, OutfitError> {
        Ok(&self.centric(observation)?.geo_position)
    }

    /// Geocentric velocity of the observer of `observation` at its epoch,
    /// **ecliptic mean J2000**, in **AU/day**; `None` when the cache does not
    /// carry velocities (see [`OutfitCache::new`]).
    ///
    /// # Errors
    ///
    /// See [`OutfitCache::centric`].
    pub fn geocentric_velocity(
        &self,
        observation: &Observation,
    ) -> Result<Option<&ObserverGeocentricVelocity>, OutfitError> {
        Ok(self.centric(observation)?.geo_velocity.as_ref())
    }

    /// Heliocentric position of the observer of `observation` at its epoch,
    /// **equatorial mean J2000** (unlike the geocentric accessors, which are
    /// ecliptic), in **AU**. Rotate it with
    /// [`ROT_EQUMJ2000_TO_ECLMJ2000`](crate::constants::ROT_EQUMJ2000_TO_ECLMJ2000)
    /// before combining it with ecliptic orbital states.
    ///
    /// # Errors
    ///
    /// See [`OutfitCache::centric`].
    pub fn helio_position(
        &self,
        observation: &Observation,
    ) -> Result<&ObserverHeliocentricPosition, OutfitError> {
        Ok(&self.centric(observation)?.helio_position)
    }
}
