//! Exact-oracle non-regression tests for the Gauss IOD pipeline. The reference
//! orbits below reproduce the in-house ephemeris reader's arithmetic bit-for-bit,
//! so the whole file is gated on that backend; the ANISE backend is exercised by
//! `test_ephemeris`, `test_diff_cor_nbody` and the parity tests in the library.
#![cfg(feature = "ephem-builtin")]

mod common;

use approx::assert_relative_eq;
use hifitime::ut1::Ut1Provider;
use outfit::jpl_ephem::download_jpl_file::EphemFileSource;
use outfit::orbit_type::keplerian_element::KeplerianElements;
use outfit::orbit_type::OrbitalElements;
use outfit::FitIOD;
use outfit::Gauss;
use outfit::{FullOrbitResult, JPLEphem};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use rand::rngs::StdRng;
use rand::SeedableRng;

use crate::common::approx_equal;

struct ExpectedResult {
    orbit: OrbitalElements,
    rms: f64,
}

/// RMS values regenerated when the IOD score stopped weighting the RA
/// residual by cos²δ (`ra_error` is already the error on the RA coordinate):
/// the selected orbits are unchanged, the RMS grew by 0.5 to 3 %.
///
/// Regenerated again when the Gauss correction started spacing the positions
/// by their emission epochs $t_i - \rho_i / c$ instead of the observation
/// epochs: the RMS fell from 68.9 to 65.3 (K09R05F), 0.578 to 0.368 (8467)
/// and 19.1 to 2.12 (33803), and the semi-major axes moved towards those of
/// the differential correction. The best triplet of K09R05F and 8467 now has
/// another central observation, hence their new reference epochs.
fn expected_results() -> Vec<ExpectedResult> {
    vec![
        ExpectedResult {
            orbit: OrbitalElements::Keplerian {
                elements: KeplerianElements {
                    reference_epoch: 57049.229045139255,
                    semi_major_axis: 1.8017408732527198,
                    eccentricity: 0.2835587902379434,
                    inclination: 0.20266403103412298,
                    ascending_node_longitude: 0.007959395931132054,
                    periapsis_argument: 1.2453753463668755,
                    mean_anomaly: 0.44034637992711356,
                },
                uncertainty: None,
                covariance: None,
            },
            rms: 65.27076884779036,
        },
        ExpectedResult {
            orbit: OrbitalElements::Keplerian {
                elements: KeplerianElements {
                    reference_epoch: 60672.24111257213,
                    semi_major_axis: 3.2119564635279123,
                    eccentricity: 0.059725615558759645,
                    inclination: 0.18310118358938404,
                    ascending_node_longitude: 0.031211986856234362,
                    periapsis_argument: 1.9318732909635716,
                    mean_anomaly: 4.949051442345938,
                },
                uncertainty: None,
                covariance: None,
            },
            rms: 0.36843997926838434,
        },
        ExpectedResult {
            orbit: OrbitalElements::Keplerian {
                elements: KeplerianElements {
                    reference_epoch: 60465.27575702649,
                    semi_major_axis: 2.190386887126038,
                    eccentricity: 0.20357455026284021,
                    inclination: 0.11900454823183022,
                    ascending_node_longitude: 3.09135781735424,
                    periapsis_argument: 2.4744659978037937,
                    mean_anomaly: 4.941936059758809,
                },
                uncertainty: None,
                covariance: None,
            },
            rms: 2.1162500892033385,
        },
    ]
}

/// Load the DE440 in-house Horizon reader explicitly.
///
/// Unlike [`common::load_ephem`], this always resolves to the legacy DE
/// binary reader, regardless of whether `ephem-anise` is also enabled —
/// `JPLEphem::new` (which `common::load_ephem` follows) prefers ANISE
/// whenever it is compiled in, even alongside `ephem-builtin`. This file's
/// oracle values reproduce the Horizon reader's arithmetic bit-for-bit and
/// only agree with ANISE to `~1e-8`, so the tests need this specific reader
/// pinned explicitly rather than left to compile-time backend precedence.
fn load_horizon_ephem() -> JPLEphem {
    let source: EphemFileSource = "horizon:DE440"
        .try_into()
        .expect("failed to parse the Horizon ephemeris source");
    JPLEphem::from_builtin(source)
        .expect("failed to load the DE440 ephemeris through the in-house Horizon reader")
}

fn build_test_fixtures() -> (JPLEphem, Ut1Provider, ObsDataset, Gauss) {
    let ut1_provider = common::load_ut1();

    let jpl_ephem: JPLEphem = load_horizon_ephem();

    let (obs_dataset, errors) = ObsDataset::from_mpc_80_col_files(&[
        "tests/data/2015AB.obs",
        "tests/data/8467.obs",
        "tests/data/33803.obs",
    ]);
    if !errors.is_empty() {
        panic!("Failed to load observation datasets: {:?}", errors);
    }

    let gauss = Gauss::builder()
        .n_noise_realizations(10)
        .noise_scale(1.1)
        .max_obs_for_triplets(130)
        .max_triplets(30)
        .build()
        .unwrap();

    (jpl_ephem, ut1_provider, obs_dataset, gauss)
}

fn assert_iod_results(mut full_orbit: FullOrbitResult, test_epsilon: f64, test_max_relative: f64) {
    // K09R05F
    let expected = &expected_results()[0];
    let best_orbit = full_orbit.remove(&"K09R05F".into()).unwrap().unwrap();
    assert!(approx_equal(
        &expected.orbit,
        best_orbit.orbital_elements(),
        test_epsilon
    ));
    assert_relative_eq!(
        best_orbit.orbit_quality(),
        expected.rms,
        epsilon = test_epsilon,
        max_relative = test_max_relative
    );

    // 8467
    let expected = &expected_results()[1];
    let best_orbit = full_orbit.remove(&8467_u32.into()).unwrap().unwrap();
    assert!(approx_equal(
        &expected.orbit,
        best_orbit.orbital_elements(),
        test_epsilon
    ));
    assert_relative_eq!(
        best_orbit.orbit_quality(),
        expected.rms,
        epsilon = test_epsilon,
        max_relative = test_max_relative
    );

    // 33803
    let expected = &expected_results()[2];
    let best_orbit = full_orbit.remove(&33803_u32.into()).unwrap().unwrap();
    assert!(approx_equal(
        &expected.orbit,
        best_orbit.orbital_elements(),
        test_epsilon
    ));
    assert_relative_eq!(
        best_orbit.orbit_quality(),
        expected.rms,
        epsilon = test_epsilon,
        max_relative = test_max_relative
    );
}

#[test]
fn test_gauss_iod() {
    let test_epsilon = 1e-11;
    let test_max_relative = 1e-11;

    let (jpl_ephem, ut1_provider, obs_dataset, gauss) = build_test_fixtures();

    let full_orbit = obs_dataset
        .fit_full_iod(
            &gauss,
            &jpl_ephem,
            &ut1_provider,
            ObsErrorModel::FCCT14,
            &mut StdRng::seed_from_u64(42),
        )
        .unwrap();

    assert_iod_results(full_orbit, test_epsilon, test_max_relative);
}

#[test]
#[cfg(feature = "parallel")]
fn test_gauss_iod_parallel() {
    let test_epsilon = 1e-11;
    let test_max_relative = 1e-11;

    let (jpl_ephem, ut1_provider, obs_dataset, gauss) = build_test_fixtures();

    let full_orbit = obs_dataset
        .fit_full_iod_parallel(
            &gauss,
            &jpl_ephem,
            &ut1_provider,
            ObsErrorModel::FCCT14,
            &mut StdRng::seed_from_u64(42),
        )
        .unwrap();

    assert_iod_results(full_orbit, test_epsilon, test_max_relative);
}
