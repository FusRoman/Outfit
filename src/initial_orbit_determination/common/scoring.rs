//! Scoring of a candidate orbit against the observations of a trajectory.
//!
//! A candidate orbit found from a triplet is judged on the observations
//! around that triplet: its score is the RMS of the normalized astrometric
//! residuals over a time window set by [`RmsWindow`]. These functions are
//! shared by every triplet-based IOD method.
//!
//! * [`extract_errors`] – 1-σ astrometric uncertainties of a triplet.
//! * [`select_rms_interval`] – Observations inside the scoring window.
//! * [`score_orbit`] – RMS of the residuals, with optional early pruning.

use std::ops::ControlFlow;

use nalgebra::Vector3;
use photom::{observation_dataset::observation::Observation, Radians};

use crate::{
    ephemeris::observation_ephemeris::ObservationEphemeris,
    initial_orbit_determination::{
        common::{params::RmsWindow, triplets::ObsTriplet},
        method::IODContext,
    },
    EquinoctialElements, OutfitError,
};

/// 1-σ astrometric uncertainties of three observations.
///
/// Arguments
/// -----------------
/// * `observations` – The trajectory.
/// * `idx_obs` – Indices of the three observations in `observations`.
///
/// Return
/// ----------
/// * `(σ_RA, σ_DEC)` `[rad]`, in the order of `idx_obs`.
///
/// Panics
/// ----------
/// * If an index is out of bounds.
pub fn extract_errors(
    observations: &[&Observation],
    idx_obs: Vector3<usize>,
) -> (Vector3<Radians>, Vector3<Radians>) {
    let [i, j, k] = [idx_obs[0], idx_obs[1], idx_obs[2]];
    let [c1, c2, c3] = [
        observations[i].equ_coord(),
        observations[j].equ_coord(),
        observations[k].equ_coord(),
    ];
    (
        Vector3::new(c1.ra_error, c2.ra_error, c3.ra_error),
        Vector3::new(c1.dec_error, c2.dec_error, c3.dec_error),
    )
}

/// Index range of the observations used to score an orbit found from
/// `triplet`.
///
/// The window extends `dt` days before the first and after the last
/// observation of the triplet, with `dt` set by `window` (see [`RmsWindow`]).
///
/// Arguments
/// -----------------
/// * `observations` – The trajectory, sorted by increasing time.
/// * `triplet` – The triplet the orbit was computed from.
/// * `window` – Width of the window.
///
/// Return
/// ----------
/// * `(start, end)`, inclusive indices into `observations`.
/// * [`OutfitError::ObservationNotFound`] if a triplet index is out of bounds.
pub fn select_rms_interval(
    observations: &[&Observation],
    triplet: &ObsTriplet,
    window: &RmsWindow,
) -> Result<(usize, usize), OutfitError> {
    let nobs = observations.len();

    let idx_obs1 = triplet.idx_obs[0];
    let obs1 = observations
        .get(idx_obs1)
        .ok_or(OutfitError::ObservationNotFound(idx_obs1))?;

    let idx_obs3 = triplet.idx_obs[2];
    let obs3 = observations
        .get(idx_obs3)
        .ok_or(OutfitError::ObservationNotFound(idx_obs3))?;

    let first_obs = observations
        .first()
        .ok_or(OutfitError::ObservationNotFound(0))?;
    let last_obs = observations
        .last()
        .ok_or(OutfitError::ObservationNotFound(nobs - 1))?;

    // Half-width of the window around the triplet.
    let mut dt = if window.extf >= 0.0 {
        (obs3.mjd_tt() - obs1.mjd_tt()) * window.extf
    } else {
        10.0 * (last_obs.mjd_tt() - first_obs.mjd_tt())
    };

    if window.dtmax >= 0.0 {
        dt = dt.max(window.dtmax);
    }

    let mut i_start = 0;

    for i in (0..=idx_obs1).rev() {
        if let Some(obs_i) = observations.get(i) {
            if obs1.mjd_tt() - obs_i.mjd_tt() > dt {
                break;
            }
            i_start = i;
        }
    }

    let mut i_end = nobs - 1;

    for i in idx_obs3..nobs {
        if let Some(obs_i) = observations.get(i) {
            if obs_i.mjd_tt() - obs3.mjd_tt() > dt {
                break;
            }
            i_end = i;
        }
    }

    Ok((i_start, i_end))
}

/// RMS of the normalized astrometric residuals of an orbit over the scoring
/// window of `triplet`.
///
/// ```text
/// RMS = sqrt( Σᵢ eᵢ / (2N) )
/// ```
///
/// where `eᵢ` is the squared normalized residual (RA and DEC) of observation
/// `i` from `ObservationEphemeris::ephemeris_error` and `N` the number of
/// observations in the window (see [`select_rms_interval`]).
///
/// Pruning
/// -----------------
/// With `prune_if_rms_ge = Some(threshold)`, the sum stops as soon as the RMS
/// can no longer be below `threshold`, and `threshold` is returned; an
/// ephemeris error also returns `threshold`. This lets a best-orbit search
/// discard bad candidates early. `Some(f64::INFINITY)` never prunes.
///
/// Arguments
/// -----------------
/// * `observations` – The trajectory, sorted by increasing time.
/// * `ctx` – Cache and ephemeris.
/// * `triplet` – The triplet the orbit was computed from.
/// * `orbit` – The orbit to score.
/// * `window` – Width of the scoring window.
/// * `prune_if_rms_ge` – Optional pruning threshold.
///
/// Return
/// ----------
/// * The RMS (or the pruning threshold), or the error of the window selection
///   or, without pruning, of an ephemeris computation.
pub fn score_orbit(
    observations: &[&Observation],
    ctx: &IODContext<'_>,
    triplet: &ObsTriplet,
    orbit: &EquinoctialElements,
    window: &RmsWindow,
    prune_if_rms_ge: Option<f64>,
) -> Result<f64, OutfitError> {
    let (start_obs_rms, end_obs_rms) = select_rms_interval(observations, triplet, window)?;

    let n_obs = (end_obs_rms - start_obs_rms + 1) as f64;

    // RA and DEC both contribute, hence 2N.
    let denom = 2.0 * n_obs;

    let Some(prune) = prune_if_rms_ge else {
        let sum = observations[start_obs_rms..=end_obs_rms]
            .iter()
            .map(|obs| obs.ephemeris_error(ctx.cache, ctx.jpl, orbit))
            .try_fold(0.0, |acc, term| term.map(|v| acc + v))?;

        return Ok((sum / denom).sqrt());
    };

    // RMS² = sum / denom, so stop once sum ≥ prune² · denom.
    let sum_cutoff = if prune.is_finite() {
        prune * prune * denom
    } else {
        f64::INFINITY
    };

    let folded: ControlFlow<f64, f64> = observations[start_obs_rms..=end_obs_rms]
        .iter()
        .map(|obs| obs.ephemeris_error(ctx.cache, ctx.jpl, orbit))
        .try_fold(0.0, |acc, term| match term {
            Ok(v) => {
                let new_sum = acc + v;
                if new_sum >= sum_cutoff {
                    ControlFlow::Break(prune)
                } else {
                    ControlFlow::Continue(new_sum)
                }
            }
            Err(_) => ControlFlow::Break(prune),
        });

    match folded {
        ControlFlow::Continue(sum) => Ok((sum / denom).sqrt()),
        ControlFlow::Break(rms) => Ok(rms),
    }
}

#[cfg(test)]
pub(crate) mod test_obs_ext {
    use photom::observer::error_model::{ModelCorrection, ObsErrorModel};

    use crate::{
        cache::OutfitCache,
        initial_orbit_determination::common::{
            params::{DatasetPreparation, TripletSelection},
            triplets::generate_triplets,
        },
        test_fixture::{DATASET_2015AB, JPL_EPHEM_HORIZON, UT1_PROVIDER},
    };

    use crate::KeplerianElements;
    use approx::assert_relative_eq;
    use nalgebra::Matrix3;
    use photom::observation_dataset::ObsDataset;

    use super::*;

    #[test]
    fn test_select_rms_interval() {
        let corrected_dataset = DATASET_2015AB
            .clone()
            .with_error_model(ObsErrorModel::FCCT14)
            .apply_model_errors();

        let traj = corrected_dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let traj_len = traj.len();

        let cache =
            OutfitCache::build(&corrected_dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false)
                .unwrap();

        let selection = TripletSelection {
            dt_min: 0.03,
            dt_max_triplet: 150.0,
            optimal_interval_time: 20.0,
            max_obs_for_triplets: traj_len,
            max_triplets: 10,
        };
        let window = RmsWindow {
            extf: -1.0,
            dtmax: 30.,
        };

        let triplets = generate_triplets(&traj, &cache, &selection).unwrap();
        let (u1, u2) = select_rms_interval(&traj, triplets.first().unwrap(), &window).unwrap();

        assert_eq!(u1, 0);
        assert_eq!(u2, 36);

        let window = RmsWindow {
            extf: 10.,
            ..window
        };

        let (u1, u2) = select_rms_interval(&traj, triplets.first().unwrap(), &window).unwrap();

        assert_eq!(u1, 14);
        assert_eq!(u2, 36);

        let window = RmsWindow {
            extf: 0.001,
            dtmax: 3.,
        };

        let (u1, u2) = select_rms_interval(&traj, triplets.first().unwrap(), &window).unwrap();

        assert_eq!(u1, 17);
        assert_eq!(u2, 33);
    }

    mod proptests_extract_errors {
        use super::*;
        use photom::{
            coordinates::equatorial::EquCoord,
            observation_dataset::{observation::ObservationInput, ObsDataset},
            observer::dataset::ObserverId,
            photometry::{Filter, Photometry},
        };
        use proptest::prelude::*;

        fn arb_equ_coord() -> impl Strategy<Value = EquCoord> {
            (
                0.0..(2.0 * std::f64::consts::PI),
                0.0..0.01f64,
                (-std::f64::consts::FRAC_PI_2)..std::f64::consts::FRAC_PI_2,
                0.0..0.01f64,
            )
                .prop_map(|(ra, ra_error, dec, dec_error)| EquCoord {
                    ra,
                    ra_error,
                    dec,
                    dec_error,
                })
        }

        fn make_obs_dataset_with_coords(coords: Vec<EquCoord>) -> ObsDataset {
            let inputs: Vec<ObservationInput> = coords
                .into_iter()
                .enumerate()
                .map(|(i, equ_coord)| {
                    ObservationInput::new(
                        i as u64,
                        equ_coord,
                        Photometry {
                            magnitude: 20.0,
                            error: 0.1,
                            filter: Filter::Int(0),
                        },
                        59000.0,
                        Some(ObserverId::MpcCode(*b"F51")),
                    )
                })
                .collect();

            ObsDataset::default().push_observation(inputs).unwrap().0
        }

        proptest! {
            /// `extract_errors` must return the `ra_error` and `dec_error` of each
            /// indexed observation, in the correct vector positions.
            #[test]
            fn proptest_extract_errors_returns_correct_components(
                coord0 in arb_equ_coord(),
                coord1 in arb_equ_coord(),
                coord2 in arb_equ_coord(),
            ) {
                let dataset = make_obs_dataset_with_coords(vec![coord0, coord1, coord2]);
                let obs: Vec<&Observation> = (0..3)
                    .map(|i| dataset.get_observation(i).unwrap())
                    .collect();

                let idx = Vector3::new(0usize, 1, 2);
                let (ra_errors, dec_errors) = extract_errors(&obs, idx);

                prop_assert_eq!(ra_errors[0], coord0.ra_error);
                prop_assert_eq!(ra_errors[1], coord1.ra_error);
                prop_assert_eq!(ra_errors[2], coord2.ra_error);
                prop_assert_eq!(dec_errors[0], coord0.dec_error);
                prop_assert_eq!(dec_errors[1], coord1.dec_error);
                prop_assert_eq!(dec_errors[2], coord2.dec_error);
            }

            /// The index order passed to `extract_errors` must determine which
            /// observation's error ends up at which vector position.
            #[test]
            fn proptest_extract_errors_respects_index_order(
                coord0 in arb_equ_coord(),
                coord1 in arb_equ_coord(),
                coord2 in arb_equ_coord(),
            ) {
                let dataset = make_obs_dataset_with_coords(vec![coord0, coord1, coord2]);
                let obs: Vec<&Observation> = (0..3)
                    .map(|i| dataset.get_observation(i).unwrap())
                    .collect();

                // Permuted index: (2, 0, 1)
                let idx = Vector3::new(2usize, 0, 1);
                let (ra_errors, dec_errors) = extract_errors(&obs, idx);

                prop_assert_eq!(ra_errors[0], coord2.ra_error);
                prop_assert_eq!(ra_errors[1], coord0.ra_error);
                prop_assert_eq!(ra_errors[2], coord1.ra_error);
                prop_assert_eq!(dec_errors[0], coord2.dec_error);
                prop_assert_eq!(dec_errors[1], coord0.dec_error);
                prop_assert_eq!(dec_errors[2], coord1.dec_error);
            }
        }
    }

    // -----------------------------------------------------------------------
    // RMS tests
    //
    // These tests check properties (definition, pruning, sensitivity,
    // optimality, physical accuracy, reproducibility) rather than exact
    // floating-point values: the last bits of a result depend on the CPU, the
    // libm and the compiler, not only on the code. Regression values are kept
    // with a relative tolerance far above rounding noise (~1e-15) and far
    // below the effect of any real bug (>1e-6).
    // -----------------------------------------------------------------------

    /// Relative tolerance of the regression values below.
    #[cfg(feature = "ephem-builtin")]
    pub(crate) const REGRESSION_MAX_RELATIVE: f64 = 1e-9;

    /// 2015 AB dataset with the FCCT14 error model and batch RMS correction.
    pub(crate) fn corrected_dataset_2015ab() -> ObsDataset {
        DATASET_2015AB
            .clone()
            .with_error_model(ObsErrorModel::FCCT14)
            .apply_batch_rms_correction(DatasetPreparation::default().gap_max)
    }

    /// RMS settings of the tests: whole trajectory, 30-day floor.
    fn rms_window() -> RmsWindow {
        RmsWindow {
            extf: -1.0,
            dtmax: 30.,
        }
    }

    /// Triplet of observations 34, 35, 36 of trajectory K09R05F.
    fn reference_triplet() -> ObsTriplet {
        ObsTriplet {
            idx_obs: Vector3::new(34, 35, 36),
            ra: [[
                1.789_797_623_341_267,
                1.789_865_909_348_251,
                1.7899347771316527,
            ]]
            .into(),
            dec: [[
                0.779_178_052_350_181,
                0.779_086_664_971_291_9,
                0.778_996_538_107_973_6,
            ]]
            .into(),
            time: [[
                57070.238017592594,
                57_070.250_007_592_59,
                57070.262067592594,
            ]]
            .into(),
            observer_helio_position: Matrix3::zeros(),
        }
    }

    /// A good orbit of 2015 AB, used as the reference of the RMS tests and as
    /// the expected solution of the best-orbit tests.
    pub(crate) fn reference_orbit_2015ab() -> KeplerianElements {
        KeplerianElements {
            reference_epoch: 57_049.242_334_573_75,
            semi_major_axis: 1.8017360713154256,
            eccentricity: 0.283_559_145_668_705_7,
            inclination: 0.20267383288689386,
            ascending_node_longitude: 7.955_979_023_693_781E-3,
            periapsis_argument: 1.2451951387589135,
            mean_anomaly: 0.44054589015887125,
        }
    }

    /// RMS of `orbit` over the K09R05F arc, without pruning.
    fn rms_of(
        traj: &[&Observation],
        cache: &OutfitCache,
        orbit: KeplerianElements,
        prune_if_rms_ge: Option<f64>,
    ) -> f64 {
        score_orbit(
            traj,
            &IODContext::new(cache, &JPL_EPHEM_HORIZON),
            &reference_triplet(),
            &orbit.into(),
            &rms_window(),
            prune_if_rms_ge,
        )
        .unwrap()
    }

    /// The RMS is `sqrt(sum(ephemeris_error) / (2 N))` over the interval
    /// returned by `select_rms_interval`.
    #[test]
    fn test_rms_matches_its_definition() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false).unwrap();

        let rms = rms_of(&traj, &cache, reference_orbit_2015ab(), None);

        let (start, end) = select_rms_interval(&traj, &reference_triplet(), &rms_window()).unwrap();
        let equinoctial: EquinoctialElements = reference_orbit_2015ab().into();
        let sum: f64 = traj[start..=end]
            .iter()
            .map(|obs| {
                obs.ephemeris_error(&cache, &JPL_EPHEM_HORIZON, &equinoctial)
                    .unwrap()
            })
            .sum();
        let expected = (sum / (2.0 * (end - start + 1) as f64)).sqrt();

        assert!(rms.is_finite() && rms > 0.0, "rms = {rms}");
        assert_relative_eq!(rms, expected, max_relative = 1e-12);
    }

    /// Pruning returns the RMS when it stays below the threshold, and the
    /// threshold itself when the RMS reaches it.
    #[test]
    fn test_rms_pruning_is_consistent() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false).unwrap();
        let orbit = reference_orbit_2015ab();

        let rms = rms_of(&traj, &cache, orbit.clone(), None);

        assert_eq!(
            rms_of(&traj, &cache, orbit.clone(), Some(f64::INFINITY)),
            rms
        );
        assert_eq!(rms_of(&traj, &cache, orbit.clone(), Some(2.0 * rms)), rms);
        assert_eq!(rms_of(&traj, &cache, orbit, Some(0.5 * rms)), 0.5 * rms);
    }

    /// Moving the orbit away from the reference increases the RMS.
    #[test]
    fn test_rms_increases_away_from_reference_orbit() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false).unwrap();

        let reference = reference_orbit_2015ab();
        let reference_rms = rms_of(&traj, &cache, reference.clone(), None);

        type Perturbation = (&'static str, fn(&mut KeplerianElements));
        let perturbations: [Perturbation; 6] = [
            ("a + 1e-3 AU", |k| k.semi_major_axis += 1e-3),
            ("a - 1e-3 AU", |k| k.semi_major_axis -= 1e-3),
            ("e + 1e-3", |k| k.eccentricity += 1e-3),
            ("i + 1e-3 rad", |k| k.inclination += 1e-3),
            ("M + 1e-3 rad", |k| k.mean_anomaly += 1e-3),
            ("M - 1e-3 rad", |k| k.mean_anomaly -= 1e-3),
        ];
        for (label, perturb) in perturbations {
            let mut perturbed = reference.clone();
            perturb(&mut perturbed);
            let perturbed_rms = rms_of(&traj, &cache, perturbed, None);
            assert!(
                perturbed_rms > reference_rms,
                "{label}: rms {perturbed_rms} should exceed the reference rms {reference_rms}"
            );
        }
    }

    /// Regression value of the RMS, computed with the in-house reader.
    #[cfg(feature = "ephem-builtin")]
    #[test]
    fn test_rms_regression_value() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, false).unwrap();

        let rms = rms_of(&traj, &cache, reference_orbit_2015ab(), None);

        assert_relative_eq!(
            rms,
            162.1787041219173,
            max_relative = REGRESSION_MAX_RELATIVE
        );
    }
}
