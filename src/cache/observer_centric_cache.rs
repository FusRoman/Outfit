//! Precomputed observer-centric positions for every observation epoch.
//!
//! This module computes and caches the **geocentric** and **heliocentric** position
//! (and velocity) of each observer at the precise epoch of each observation. Unlike
//! the body-fixed quantities in [`crate::cache::observer_fixed_cache`], these values
//! depend on the observation time: Earth's rotation and orbital motion must be
//! integrated at each epoch using the JPL ephemeris and the UT1 time scale.
//!
//! # Workflow
//!
//! 1. For each distinct (observer, epoch) pair, look up the pre-built
//!    [`ObserverFixedCache`] by observer ID.
//! 2. Call [`photom::observer::Observer::pvobs`] with the observation epoch and the
//!    body-fixed cache to obtain the **geocentric position and velocity** in the
//!    mean ecliptic J2000 frame.
//! 3. Call [`photom::observer::Observer::helio_position`] with the JPL ephemeris:
//!    the geocentric vector is rotated to equatorial mean J2000 and added to the
//!    heliocentric Earth position to obtain the **heliocentric position**.
//! 4. Store the results in [`ObserverCentricCache`].
//!
//! # Coordinate system
//!
//! The output vectors are **not** all in the same frame:
//!
//! - geocentric position and velocity: **ecliptic mean J2000**;
//! - heliocentric position and velocity: **equatorial mean J2000**, the frame
//!   of the line-of-sight unit vectors built from RA/Dec.
//!
//! Positions are in **AU**, velocities in **AU/day**.
//!
//! # Organisation
//!
//! - [`ObserverGeocentricPosition`] / [`ObserverGeocentricVelocity`] /
//!   [`ObserverHeliocentricPosition`] — NaN-safe 3-vector type aliases.
//! - [`ObserverCentricCache`] — epoch-dependent position/velocity for one observation.
//! - [`ObserverEpoch`] — key of an entry: one observer at one epoch.
//! - [`CentricObserverCache`] — map from [`ObserverEpoch`] to [`ObserverCentricCache`].
//! - [`compute_centric_entries`] — computes the entries of a set of keys.

use ahash::AHashMap;
use hifitime::{ut1::Ut1Provider, Epoch};
use nalgebra::Vector3;
use ordered_float::NotNan;
use photom::{
    observation_dataset::observation::Observation,
    observer::{dataset::ObserverId, Observer},
    MJDTT,
};

use crate::{
    cache::observer_fixed_cache::{BodyFixedObserverCache, ObserverFixedCache},
    observer_extension::ResolvedObserver,
    JPLEphem, OutfitError,
};

/// Geocentric position of the observer at the epoch of an observation.
///
/// Expressed in the **ecliptic mean J2000** frame, in **AU**.
/// Uses [`NotNan<f64>`] components to enforce NaN-safety at construction time.
pub type ObserverGeocentricPosition = Vector3<NotNan<f64>>;

/// Geocentric velocity of the observer at the epoch of an observation.
///
/// Expressed in the **ecliptic mean J2000** frame, in **AU/day**.
/// Uses [`NotNan<f64>`] components to enforce NaN-safety at construction time.
pub type ObserverGeocentricVelocity = Vector3<NotNan<f64>>;

/// Heliocentric position of the observer at the epoch of an observation.
///
/// This is the heliocentric position of the Earth's centre plus the geocentric
/// observer position rotated from ecliptic to equatorial. Expressed in the
/// **equatorial mean J2000** frame, in **AU**.
/// Uses [`NotNan<f64>`] components to enforce NaN-safety at construction time.
pub type ObserverHeliocentricPosition = Vector3<NotNan<f64>>;

/// Heliocentric velocity of the observer at the epoch of an observation.
///
/// This is the heliocentric velocity of the Earth's centre plus the geocentric
/// observer velocity rotated from ecliptic to equatorial. Expressed in the
/// **equatorial mean J2000** frame, in **AU/day**.
/// Uses [`NotNan<f64>`] components to enforce NaN-safety at construction time.
pub type ObserverHeliocentricVelocity = Vector3<NotNan<f64>>;

/// Geocentric and heliocentric observer state for a single observation epoch.
///
/// Built once per distinct [`ObserverEpoch`] by [`compute_centric_entries`],
/// and shared by every observation made by that observer at that epoch.
///
/// Geocentric vectors are in the **ecliptic mean J2000** frame, heliocentric
/// vectors in the **equatorial mean J2000** frame.
#[derive(Debug, Clone, PartialEq)]
pub struct ObserverCentricCache {
    /// Geocentric position of the observer at the observation epoch, in AU.
    pub geo_position: ObserverGeocentricPosition,
    /// Geocentric velocity of the observer at the observation epoch, in AU/day.
    pub geo_velocity: Option<ObserverGeocentricVelocity>,
    /// Heliocentric position of the observer at the observation epoch, in AU
    /// (equatorial mean J2000).
    pub helio_position: ObserverHeliocentricPosition,
    /// Heliocentric velocity of the observer at the observation epoch, in AU/day
    /// (equatorial mean J2000).
    pub helio_velocity: Option<ObserverHeliocentricVelocity>,
}

impl ObserverCentricCache {
    /// Computes the geocentric and heliocentric observer state at a given observation epoch.
    ///
    /// # Arguments
    ///
    /// - `jpl` — JPL planetary ephemeris used to obtain the geocentric Earth position.
    /// - `ut1_provider` — UT1 time scale data required to compute Earth's sidereal angle
    ///   at the observation epoch.
    /// - `obs_time` — observation epoch as a Modified Julian Date in the TT time scale
    ///   (see [`MJDTT`]).
    /// - `observer_fixed_cache` — precomputed body-fixed position and velocity of the
    ///   observer (see [`ObserverFixedCache`]).
    /// - `cache_velocity` — whether to compute and cache the velocity components. If `false`, the velocity fields will be set to `None` to save computation time and memory.
    ///
    /// # Errors
    ///
    /// Returns [`OutfitError`] if:
    /// - [`photom::observer::Observer::pvobs`] fails (e.g., missing UT1 data for the epoch), or
    /// - [`photom::observer::Observer::helio_position`] fails (e.g., epoch out of range
    ///   for the JPL ephemeris).
    pub fn new(
        jpl: &JPLEphem,
        ut1_provider: &Ut1Provider,
        obs_time: MJDTT,
        observer_fixed_cache: &ObserverFixedCache,
        cache_velocity: bool,
    ) -> Result<Self, OutfitError> {
        let obs_mjd = Epoch::from_mjd_in_time_scale(obs_time, hifitime::TimeScale::TT);
        let (geocentric_pos, geocentric_vel) =
            Observer::pvobs(&obs_mjd, ut1_provider, observer_fixed_cache, cache_velocity)?;

        let heliocentric_pos = Observer::helio_position(jpl, &obs_mjd, &geocentric_pos)?;
        let heliocentric_vel = if cache_velocity {
            Some(Observer::helio_velocity(jpl, &obs_mjd, &geocentric_vel)?)
        } else {
            None
        };

        Ok(Self {
            geo_position: geocentric_pos,
            geo_velocity: if cache_velocity {
                Some(geocentric_vel)
            } else {
                None
            },
            helio_position: heliocentric_pos,
            helio_velocity: heliocentric_vel,
        })
    }
}

/// Key of an observer-centric cache entry: one observer at one epoch.
///
/// The observer state depends only on the observer and on the epoch, so every
/// observation made by the same observer at the same epoch (all the detections
/// of one exposure) shares a single entry. The key carries no dataset index:
/// observations of different [`photom::observation_dataset::ObsDataset`]s resolve to the same entry when
/// they share an observer and an epoch.
///
/// Epochs are compared bit for bit, as stored in the observations
/// ([`Observation::mjd_tt`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ObserverEpoch {
    observer: ObserverId,
    mjd_tt_bits: u64,
}

impl ObserverEpoch {
    /// Key of `observer` at `mjd_tt` (MJD, TT scale).
    pub fn new(observer: ObserverId, mjd_tt: MJDTT) -> Self {
        Self {
            observer,
            mjd_tt_bits: mjd_tt.to_bits(),
        }
    }

    /// Key of the observer of `observation` at its epoch.
    ///
    /// # Errors
    ///
    /// [`OutfitError::ObserverIdIsNone`] when the observation has no observer.
    pub fn of(observation: &Observation) -> Result<Self, OutfitError> {
        let observer = observation
            .observer_id()
            .ok_or(OutfitError::ObserverIdIsNone(*observation.id()))?;
        Ok(Self::new(*observer, observation.mjd_tt()))
    }

    /// The observer.
    pub fn observer(&self) -> ObserverId {
        self.observer
    }

    /// The epoch, MJD in the TT scale.
    pub fn mjd_tt(&self) -> MJDTT {
        f64::from_bits(self.mjd_tt_bits)
    }
}

/// Epoch-dependent observer states, one per [`ObserverEpoch`].
pub type CentricObserverCache = AHashMap<ObserverEpoch, ObserverCentricCache>;

/// Computes the observer-centric state of every key of `keys`.
///
/// Each key is computed with [`ObserverCentricCache::new`] from the body-fixed
/// state of its observer. With the `parallel` feature, keys are computed in
/// parallel.
///
/// # Arguments
///
/// - `jpl` — JPL planetary ephemeris used to compute Earth's heliocentric position.
/// - `ut1_provider` — UT1 time scale data for Earth rotation at each epoch.
/// - `keys` — the observer epochs to compute, without duplicates.
/// - `observer_fixed_cache` — body-fixed state of every observer of `keys`
///   (see [`BodyFixedObserverCache`]).
/// - `cache_velocity` — whether to compute the velocity components. If `false`,
///   the velocity fields are `None`, to save computation time and memory.
///
/// # Returns
///
/// The computed entries, in the order of `keys`.
///
/// # Errors
///
/// - [`OutfitError::UnknownObserver`] when the observer of a key is not in
///   `observer_fixed_cache`;
/// - every error of [`ObserverCentricCache::new`] (e.g. an epoch outside the
///   UT1 or JPL ephemeris range).
pub fn compute_centric_entries(
    jpl: &JPLEphem,
    ut1_provider: &Ut1Provider,
    keys: &[ObserverEpoch],
    observer_fixed_cache: &BodyFixedObserverCache,
    cache_velocity: bool,
) -> Result<Vec<(ObserverEpoch, ObserverCentricCache)>, OutfitError> {
    let compute =
        |key: &ObserverEpoch| -> Result<(ObserverEpoch, ObserverCentricCache), OutfitError> {
            let fixed_cache = observer_fixed_cache
                .get(&key.observer)
                .ok_or(OutfitError::UnknownObserver(key.observer))?;
            let entry = ObserverCentricCache::new(
                jpl,
                ut1_provider,
                key.mjd_tt(),
                fixed_cache,
                cache_velocity,
            )?;
            Ok((*key, entry))
        };

    #[cfg(feature = "parallel")]
    {
        use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
        keys.par_iter().map(compute).collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        keys.iter().map(compute).collect()
    }
}

#[cfg(test)]
mod observer_test {

    use approx::assert_relative_eq;
    use photom::{Meters, Radians};

    use crate::{
        cache::observer_centric_cache::ObserverCentricCache,
        conversion::ToNotNan,
        test_fixture::{JPL_EPHEM_HORIZON, UT1_PROVIDER},
    };

    use super::*;

    fn to_observer(
        longitude: Radians,
        latitude: Radians,
        height: Meters,
        name: Option<String>,
        ra_accuracy: Option<f64>,
        dec_accuracy: Option<f64>,
    ) -> Observer {
        Observer::new(longitude, latitude, height, name, ra_accuracy, dec_accuracy)
            .expect("Failed to create Observer")
    }

    #[test]
    fn body_fixed_coord_test() {
        // longitude, latitude and height of Pan-STARRS 1, Haleakala
        let (lon, lat, h) = (
            203.744090000_f64.to_radians(),
            20.707233557_f64.to_radians(),
            3067.694,
        );
        let pan_starrs = to_observer(lon, lat, h, None, None, None);
        assert_eq!(
            pan_starrs
                .earth_fixed_position()
                .unwrap()
                .map(|x| x.into_inner()),
            Vector3::new(
                -0.00003653799439776371,
                -0.00001607260397528885,
                0.000014988110430544328
            )
        );
    }

    #[test]
    fn pvobs_test() {
        let tmjd = 57028.479297592596;
        let epoch = Epoch::from_mjd_in_time_scale(tmjd, hifitime::TimeScale::TT);
        // longitude, latitude and height of Pan-STARRS 1, Haleakala
        let (lon, lat, h) = (
            203.744090000_f64.to_radians(),
            20.707233557_f64.to_radians(),
            3067.694,
        );

        let pan_starrs = to_observer(lon, lat, h, Some("Pan-STARRS 1".to_string()), None, None);

        let observer_fixed_cache: ObserverFixedCache = (&pan_starrs).try_into().unwrap();

        let (observer_position, observer_velocity) =
            Observer::pvobs(&epoch, &UT1_PROVIDER, &observer_fixed_cache, true).unwrap();

        assert_eq!(
            observer_position.as_slice(),
            [
                -2.086211182493635e-5,
                3.718476815327979e-5,
                2.4978996447997476e-7
            ]
        );
        assert_eq!(
            observer_velocity.as_slice(),
            [
                -0.0002143246535691577,
                -0.00012059801691431748,
                5.262184624215718e-5
            ]
        );

        let (_, observer_velocity) =
            Observer::pvobs(&epoch, &UT1_PROVIDER, &observer_fixed_cache, false).unwrap();

        assert_eq!(observer_velocity.as_slice(), [0.0, 0.0, 0.0]);
    }

    // Exact golden reproduction of the in-house reader's output.
    #[cfg(feature = "ephem-builtin")]
    #[test]
    fn test_helio_pos_obs() {
        let (lon, lat, h) = (203.744090000_f64, 20.707233557_f64, 3067.694_f64);
        let pan_starrs = to_observer(
            lon.to_radians(),
            lat.to_radians(),
            h,
            Some("Pan-STARRS 1".to_string()),
            None,
            None,
        );
        let observer_fixed_cache: ObserverFixedCache = (&pan_starrs).try_into().unwrap();

        let cases = [
            (
                57_028.479_297_592_596,
                [-0.2645666171464416, 0.8689351643701766, 0.3766996211107864],
            ),
            (
                57_049.245_147_592_59,
                [-0.5891631852137017, 0.7238872516824668, 0.3138186516540669],
            ),
            (
                57_063.977_117_592_59,
                [-0.7743280306286552, 0.5612532665812722, 0.24333415479994636],
            ),
        ];

        for (tmjd, expected) in cases {
            let obs = ObserverCentricCache::new(
                &JPL_EPHEM_HORIZON,
                &UT1_PROVIDER,
                tmjd,
                &observer_fixed_cache,
                true,
            )
            .unwrap();

            assert_eq!(obs.helio_position.as_slice(), expected, "tmjd = {tmjd}");
        }
    }

    fn v3(x: f64, y: f64, z: f64) -> Vector3<NotNan<f64>> {
        Vector3::new(x, y, z).to_notnan().unwrap()
    }

    fn to_f64(v: &Vector3<NotNan<f64>>) -> Vector3<f64> {
        v.map(|x| x.into_inner())
    }

    fn assert_v3_eq(actual: &Vector3<NotNan<f64>>, expected: &Vector3<NotNan<f64>>, eps: f64) {
        assert_relative_eq!(to_f64(actual), to_f64(expected), epsilon = eps);
    }

    // Exact golden reproduction of the in-house reader's output.
    #[cfg(feature = "ephem-builtin")]
    #[test]
    fn test_helio_pos_vel_geocenter() {
        let geocenter =
            Observer::from_parallax(0.0, 0.0, 0.0, Some("Geocenter".to_string()), None, None)
                .unwrap();

        let observer_fixed_cache: ObserverFixedCache = (&geocenter).try_into().unwrap();

        let obs = ObserverCentricCache::new(
            &JPL_EPHEM_HORIZON,
            &UT1_PROVIDER,
            59000.0,
            &observer_fixed_cache,
            true,
        )
        .unwrap();

        assert_v3_eq(&obs.geo_position, &v3(0.0, 0.0, 0.0), 1e-10);
        assert_v3_eq(
            &obs.helio_position,
            &v3(
                -0.35112872984703947,
                -0.8726911829575209,
                -0.37831199013326505,
            ),
            1e-10,
        );
        assert_v3_eq(
            obs.helio_velocity.as_ref().unwrap(),
            &v3(
                0.015860197805364396,
                -0.005519387867661577,
                -0.002392757495907968,
            ),
            1e-10,
        );

        assert_v3_eq(&obs.geo_position, &v3(0.0, 0.0, 0.0), 1e-10);
        assert_v3_eq(
            obs.geo_velocity.as_ref().unwrap(),
            &v3(0.0, 0.0, 0.0),
            1e-10,
        );
    }

    #[test]
    fn test_helio_pos_vel_mauna_kea() {
        // MPC code 568 — Mauna Kea (W. M. Keck Observatory)
        // lon = 204.5284°, lat = 19.8260°, h = 4160 m
        let mauna_kea = Observer::from_parallax(
            204.5278_f64.to_radians(),
            0.94171,
            0.33725,
            Some("Maunakea".to_string()),
            None,
            None,
        )
        .unwrap();

        let observer_fixed_cache: ObserverFixedCache = (&mauna_kea).try_into().unwrap();

        let obs = ObserverCentricCache::new(
            &JPL_EPHEM_HORIZON,
            &UT1_PROVIDER,
            59000.0,
            &observer_fixed_cache,
            true,
        )
        .unwrap();

        assert_v3_eq(
            &obs.helio_position,
            &v3(
                -3.511307549159519e-01,
                -8.726510855672746e-01,
                -3.782976072020051e-01,
            ),
            1e-9,
        );
        assert_v3_eq(
            obs.helio_velocity.as_ref().unwrap(),
            &v3(
                1.560756863717671e-02,
                -5.532323168433832e-03,
                -2.392265222947331e-03,
            ),
            1e-8,
        );
        assert_v3_eq(
            &obs.geo_position,
            &v3(
                -2.025068912418855e-06,
                4.250983777758508e-05,
                -2.753744421400818e-06,
            ),
            1e-8,
        );
        assert_v3_eq(
            obs.geo_velocity.as_ref().unwrap(),
            &v3(
                -2.526291681876792e-04,
                -1.167209148779009e-05,
                5.597018763337186e-06,
            ),
            1e-8,
        );
    }
}
