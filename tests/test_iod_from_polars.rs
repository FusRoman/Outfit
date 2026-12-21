//! Exact-oracle non-regression test for the Gauss IOD pipeline on a
//! parquet-sourced dataset. The reference orbits reproduce the in-house
//! Horizon ephemeris reader's arithmetic bit-for-bit (`1e-11`), so the whole
//! file is gated on `ephem-builtin` and forces that reader explicitly rather
//! than following `JPLEphem::new`'s compile-time backend precedence — ANISE
//! only agrees with it to `~1e-8`.
#![cfg(feature = "ephem-builtin")]

mod common;

use approx::assert_relative_eq;
use outfit::jpl_ephem::download_jpl_file::EphemFileSource;
use outfit::orbit_type::{keplerian_element::KeplerianElements, OrbitalElements};
use outfit::{FitIOD, Gauss, JPLEphem, OutfitError};
use photom::io::polars::ContiguousChoice;
use photom::{
    io::polars::FromPolarsArgs, observation_dataset::ObsDataset,
    observer::error_model::ObsErrorModel,
};
use polars::{
    lazy::{
        dsl::{col, lit},
        frame::LazyFrame,
    },
    prelude::NamedFrom,
    series::Series,
};
use rand::{rngs::StdRng, SeedableRng};

use crate::common::approx_equal;

#[test]
fn test_iod_from_polars() {
    let test_max_relative = 1e-11;
    let test_epsilon = 1e-11;

    let path_data = "tests/data/test_data_traj_str.parquet";

    let ids = Series::new("".into(), ["14226", "29757", "33279"]);
    let lf = LazyFrame::scan_parquet(path_data.into(), Default::default())
        .expect("scan_parquet must succeed")
        // The file stores RA and Dec in degrees; photom expects radians and
        // converts nothing. The uncertainties are already in radians.
        .with_columns([
            (col("ra") * lit(std::f64::consts::PI / 180.0)).alias("ra"),
            (col("dec") * lit(std::f64::consts::PI / 180.0)).alias("dec"),
        ])
        .filter(col("traj_id").is_in(lit(ids).implode(), true));

    let polars_args = FromPolarsArgs {
        error_model: Some(ObsErrorModel::FCCT14),
        do_rechunk: Some(false),
        contiguous_choice: Some(ContiguousChoice::ContiguousTraj),
    };

    let obs_dataset = ObsDataset::from_lazy(lf, polars_args).unwrap();

    let max_traj_size = obs_dataset
        .iter_traj_id()
        .unwrap()
        .map(|traj_id| obs_dataset.len_trajectory(traj_id).unwrap())
        .max()
        .unwrap();

    let default = Gauss::builder()
        .n_noise_realizations(10)
        .noise_scale(1.1)
        .max_obs_for_triplets(max_traj_size)
        .max_triplets(30)
        .build()
        .unwrap();

    let ut1_provider = common::load_ut1();

    let source: EphemFileSource = "horizon:DE440"
        .try_into()
        .expect("failed to parse the Horizon ephemeris source");
    let jpl_ephem: JPLEphem = JPLEphem::from_builtin(source)
        .expect("failed to load the DE440 ephemeris through the in-house Horizon reader");

    let mut full_orbit = obs_dataset
        .fit_full_iod(
            &default,
            &jpl_ephem,
            &ut1_provider,
            ObsErrorModel::FCCT14,
            &mut StdRng::seed_from_u64(42),
        )
        .unwrap();

    // Reference values regenerated when the parquet RA/Dec (stored in
    // degrees) started being converted to radians before ingestion: the
    // previous values were fitted on meaningless sky positions. Same release:
    // the IOD score no longer weights the RA residual by cos²δ, and the Gauss
    // correction must converge to be kept. Regenerated again when the Gauss
    // correction started spacing the positions by their emission epochs
    // (t_i - rho_i / c) instead of the observation epochs: the RMS fell from
    // 0.0213 to 0.00052 (29757) and from 0.114 to 0.046 (33279).

    // --- traj 14226: a single-night tracklet (~2.3 h) with no admissible
    // Gauss root, whatever the noise realization ---
    match full_orbit.remove(&"14226".into()).unwrap() {
        Err(OutfitError::NoViableOrbit { cause, .. }) => {
            assert!(
                matches!(*cause, OutfitError::GaussNoRootsFound),
                "unexpected cause: {cause:?}"
            );
        }
        other => panic!("14226: expected NoViableOrbit, got {other:?}"),
    }

    // --- traj 29757: a single-night tracklet (~1 h) ---
    let best_orbit = full_orbit.remove(&"29757".into()).unwrap().unwrap();
    let expected_orbit = OrbitalElements::Keplerian {
        elements: KeplerianElements {
            reference_epoch: 60835.25470212471,
            semi_major_axis: 1.0810728954615514,
            eccentricity: 0.901456824872372,
            inclination: 0.6492000830441729,
            ascending_node_longitude: 4.325077654767728,
            periapsis_argument: 3.6273538271382693,
            mean_anomaly: 0.7673378460575455,
        },
        uncertainty: None,
        covariance: None,
    };
    assert!(approx_equal(
        &expected_orbit,
        best_orbit.orbital_elements(),
        test_epsilon
    ));
    assert_relative_eq!(
        best_orbit.orbit_quality(),
        0.0005220978929231912,
        epsilon = test_epsilon,
        max_relative = test_max_relative
    );

    // --- traj 33279: three nights over 55 days, a main-belt orbit ---
    let best_orbit = full_orbit.remove(&"33279".into()).unwrap().unwrap();
    let expected_orbit = OrbitalElements::Keplerian {
        elements: KeplerianElements {
            reference_epoch: 60828.302139134474,
            semi_major_axis: 3.069866562283487,
            eccentricity: 0.12337549169241815,
            inclination: 0.2132036753411878,
            ascending_node_longitude: 2.1559079578775795,
            periapsis_argument: 3.7329507421738364,
            mean_anomaly: 4.6240180890020035,
        },
        uncertainty: None,
        covariance: None,
    };
    assert!(approx_equal(
        &expected_orbit,
        best_orbit.orbital_elements(),
        test_epsilon
    ));
    assert_relative_eq!(
        best_orbit.orbit_quality(),
        0.0460802397443336,
        epsilon = test_epsilon,
        max_relative = test_max_relative
    );
}
