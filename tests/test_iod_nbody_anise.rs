//! Non-regression and cross-backend consistency tests for the Gauss IOD and
//! N-body differential correction pipelines on the **ANISE** backend.
//!
//! `tests/test_gauss_iod.rs` and `tests/test_diff_cor.rs` pin the same
//! reference trajectories (2015AB/K09R05F, 8467, 33803) to the in-house
//! Horizon reader's arithmetic bit-for-bit. This file exercises the same
//! pipelines through ANISE instead, and checks two properties for each
//! trajectory:
//!
//! 1. **Own-backend non-regression**: the fitted elements and orbit quality
//!    reproduce a captured, deterministic ANISE run bit-for-bit (`1e-10`).
//! 2. **Cross-backend consistency**: those same ANISE-fitted elements agree
//!    with the Horizon-backend oracle to a much looser tolerance. ANISE and
//!    the in-house reader parse the same DE440 data through independent code
//!    paths and agree on raw positions to only `~1e-8` AU (see the backend
//!    parity tests in `src/jpl_ephem`), so the fitted elements are expected
//!    to differ slightly — this check guards against a large, real
//!    disagreement rather than requiring identity.
#![cfg(feature = "ephem-anise")]

mod common;

use approx::assert_relative_eq;
use hifitime::ut1::Ut1Provider;
use outfit::jpl_ephem::download_jpl_file::EphemFileSource;
use outfit::jpl_ephem::naif::naif_ids::{
    planet_bary::PlanetaryBary, solar_system_bary::SolarSystemBary, NaifIds,
};
use outfit::orbit_type::{
    equinoctial_element::EquinoctialElements, keplerian_element::KeplerianElements, OrbitalElements,
};
use outfit::{
    propagator::{NBodyConfig, PropagatorKind},
    DifferentialCorrectionConfig, FitIOD, FitLSQ, Gauss, JPLEphem,
};
use photom::TrajId;
use photom::{observation_dataset::ObsDataset, observer::error_model::ObsErrorModel};
use rand::{rngs::StdRng, SeedableRng};

/// Tolerance for cross-backend element comparison (absolute, same units as
/// the element: AU for semi-major axis, radians for angles).
///
/// ANISE and the in-house Horizon reader agree on positions to `~1e-8` AU.
/// Empirically, the largest cross-backend element disagreement observed
/// across the fixtures in this file is `~3e-7` (Gauss IOD, 33803's mean
/// anomaly) — this tolerance keeps a comfortable margin over that without
/// being so loose it would miss a real regression.
const CROSS_BACKEND_ELEMENT_TOL: f64 = 1e-6;

/// Relative tolerance for cross-backend orbit-quality (RMS) comparison.
///
/// Observed cross-backend relative differences are `~2e-4` at most (Gauss
/// IOD, 33803); N-body orbit quality agrees far more closely (`~1e-6`)
/// since the differential corrector converges to a shared physical minimum
/// largely independent of ephemeris precision.
const CROSS_BACKEND_RMS_MAX_RELATIVE: f64 = 1e-3;

/// Tolerance for the own-ANISE non-regression oracle: this backend's
/// arithmetic is deterministic, so this should hold to numerical noise.
const ANISE_ORACLE_TOL: f64 = 1e-10;

/// Relative tolerance for the own-ANISE orbit-quality (RMS) oracle.
///
/// The RMS aggregates every residual of the trajectory, so last-bit
/// differences in `libm` / FMA usage between machines accumulate in it
/// (observed `~1e-14` relative between a dev machine and the CI runner). A
/// relative bound keeps the check independent of the RMS magnitude (from
/// `~0.3` to `~70` across these fixtures) while still catching any real
/// numerical change, which shows up at `>= 1e-9` relative.
const ANISE_ORACLE_RMS_MAX_RELATIVE: f64 = 1e-9;

// The RMS oracles below (ANISE and Horizon) were regenerated when the IOD
// score stopped weighting the RA residual by cos²δ (`ra_error` is already the
// error on the RA coordinate). The fitted elements did not change.
//
// All the oracles below were regenerated again when the Gauss correction
// started spacing the positions by their emission epochs t_i - rho_i / c
// instead of the observation epochs: the Gauss orbits changed, and the best
// triplets got other central observations, hence other reference epochs for
// the differential corrections too. The Horizon values are those of
// `test_gauss_iod.rs` and `test_diff_cor.rs`.

fn load_anise_ephem() -> JPLEphem {
    let source: EphemFileSource = "naif:DE440"
        .try_into()
        .expect("failed to parse the NAIF ephemeris source");
    JPLEphem::from_anise(source).expect("failed to load the DE440 ephemeris through ANISE")
}

fn build_test_fixtures() -> (JPLEphem, Ut1Provider, ObsDataset, Gauss) {
    let ut1_provider = common::load_ut1();

    let jpl_ephem = load_anise_ephem();

    let (obs_dataset, errors) = ObsDataset::from_mpc_80_col_files(&[
        "tests/data/2015AB.obs",
        "tests/data/8467.obs",
        "tests/data/33803.obs",
    ]);
    if !errors.is_empty() {
        panic!("Failed to load observation datasets: {errors:?}");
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

/// Compare two Keplerian element sets component-wise, each within `tol`.
fn keplerian_close(a: &KeplerianElements, b: &KeplerianElements, tol: f64) -> bool {
    (a.semi_major_axis - b.semi_major_axis).abs() < tol
        && (a.eccentricity - b.eccentricity).abs() < tol
        && (a.inclination - b.inclination).abs() < tol
        && (a.ascending_node_longitude - b.ascending_node_longitude).abs() < tol
        && (a.periapsis_argument - b.periapsis_argument).abs() < tol
        && (a.mean_anomaly - b.mean_anomaly).abs() < tol
}

/// Compare two equinoctial element sets component-wise, each within `tol`.
fn equinoctial_close(a: &EquinoctialElements, b: &EquinoctialElements, tol: f64) -> bool {
    (a.semi_major_axis - b.semi_major_axis).abs() < tol
        && (a.eccentricity_sin_lon - b.eccentricity_sin_lon).abs() < tol
        && (a.eccentricity_cos_lon - b.eccentricity_cos_lon).abs() < tol
        && (a.tan_half_incl_sin_node - b.tan_half_incl_sin_node).abs() < tol
        && (a.tan_half_incl_cos_node - b.tan_half_incl_cos_node).abs() < tol
        && (a.mean_longitude - b.mean_longitude).abs() < tol
}

#[test]
fn gauss_iod_anise_matches_horizon_within_tolerance() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss) = build_test_fixtures();

    let mut full_orbit = obs_dataset
        .fit_full_iod(
            &gauss,
            &jpl_ephem,
            &ut1_provider,
            ObsErrorModel::FCCT14,
            &mut StdRng::seed_from_u64(42),
        )
        .unwrap();

    // ---- K09R05F ----
    {
        let best_orbit = full_orbit.remove(&"K09R05F".into()).unwrap().unwrap();
        let OrbitalElements::Keplerian {
            elements: anise, ..
        } = best_orbit.orbital_elements()
        else {
            panic!("expected Keplerian elements");
        };

        let anise_oracle = KeplerianElements {
            reference_epoch: 57049.22904513925,
            semi_major_axis: 1.8017408798603654,
            eccentricity: 0.2835587920119004,
            inclination: 0.20266403165056868,
            ascending_node_longitude: 0.007959394362626401,
            periapsis_argument: 1.245375350421128,
            mean_anomaly: 0.4403463763355935,
        };
        assert!(
            keplerian_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "K09R05F (ANISE, Gauss IOD): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            65.27987123185629,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = KeplerianElements {
            reference_epoch: 57049.229045139255,
            semi_major_axis: 1.8017408732527198,
            eccentricity: 0.2835587902379434,
            inclination: 0.20266403103412298,
            ascending_node_longitude: 0.007959395931132054,
            periapsis_argument: 1.2453753463668755,
            mean_anomaly: 0.44034637992711356,
        };
        assert!(
            keplerian_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "K09R05F (ANISE, Gauss IOD): elements {anise:?} disagree with the Horizon-backend \
             oracle {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            65.27076884779036,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }

    // ---- 8467 ----
    {
        let best_orbit = full_orbit.remove(&8467_u32.into()).unwrap().unwrap();
        let OrbitalElements::Keplerian {
            elements: anise, ..
        } = best_orbit.orbital_elements()
        else {
            panic!("expected Keplerian elements");
        };

        let anise_oracle = KeplerianElements {
            reference_epoch: 60672.24111257211,
            semi_major_axis: 3.2119564742709734,
            eccentricity: 0.059725616264748864,
            inclination: 0.18310118353823815,
            ascending_node_longitude: 0.03121198640286321,
            periapsis_argument: 1.9318732506875014,
            mean_anomaly: 4.949051483418993,
        };
        assert!(
            keplerian_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "8467 (ANISE, Gauss IOD): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            0.3684399863152315,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = KeplerianElements {
            reference_epoch: 60672.24111257213,
            semi_major_axis: 3.2119564635279123,
            eccentricity: 0.059725615558759645,
            inclination: 0.18310118358938404,
            ascending_node_longitude: 0.031211986856234362,
            periapsis_argument: 1.9318732909635716,
            mean_anomaly: 4.949051442345938,
        };
        assert!(
            keplerian_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "8467 (ANISE, Gauss IOD): elements {anise:?} disagree with the Horizon-backend \
             oracle {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            0.36843997926838434,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }

    // ---- 33803 ----
    {
        let best_orbit = full_orbit.remove(&33803_u32.into()).unwrap().unwrap();
        let OrbitalElements::Keplerian {
            elements: anise, ..
        } = best_orbit.orbital_elements()
        else {
            panic!("expected Keplerian elements");
        };

        let anise_oracle = KeplerianElements {
            reference_epoch: 60465.27575702651,
            semi_major_axis: 2.190386750399316,
            eccentricity: 0.20357450581164488,
            inclination: 0.11900455110804899,
            ascending_node_longitude: 3.09135784053435,
            periapsis_argument: 2.4744662159445907,
            mean_anomaly: 4.941935726329588,
        };
        assert!(
            keplerian_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "33803 (ANISE, Gauss IOD): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            2.116987303432365,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = KeplerianElements {
            reference_epoch: 60465.27575702649,
            semi_major_axis: 2.190386887126038,
            eccentricity: 0.20357455026284021,
            inclination: 0.11900454823183022,
            ascending_node_longitude: 3.09135781735424,
            periapsis_argument: 2.4744659978037937,
            mean_anomaly: 4.941936059758809,
        };
        assert!(
            keplerian_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "33803 (ANISE, Gauss IOD): elements {anise:?} disagree with the Horizon-backend \
             oracle {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            best_orbit.orbit_quality(),
            2.1162500892033385,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }
}

#[test]
fn nbody_diff_cor_anise_matches_horizon_within_tolerance() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss) = build_test_fixtures();

    let nbody_config = NBodyConfig {
        perturbing_bodies: vec![
            NaifIds::SSB(SolarSystemBary::Sun),
            NaifIds::PB(PlanetaryBary::Jupiter),
        ],
        abs_tol: 1e-12,
        rel_tol: 1e-12,
        ..NBodyConfig::default()
    };
    let diff_cor_config = DifferentialCorrectionConfig {
        rms_divergence_ratio: 10.0,
        propagator: PropagatorKind::NBody(nbody_config),
        ..DifferentialCorrectionConfig::default()
    };

    let full_orbit = obs_dataset
        .fit_lsq(
            &jpl_ephem,
            &ut1_provider,
            ObsErrorModel::FCCT14,
            &gauss,
            &diff_cor_config,
            None,
            &mut StdRng::seed_from_u64(42),
        )
        .unwrap();

    // ---- 8467 ----
    {
        let orbit = full_orbit
            .get(&TrajId::Int(8467))
            .expect("8467 not found")
            .as_ref()
            .expect("8467 should converge");
        let OrbitalElements::Equinoctial {
            elements: anise, ..
        } = orbit.orbital_elements()
        else {
            panic!("expected equinoctial elements");
        };

        let anise_oracle = EquinoctialElements {
            reference_epoch: 60672.24111257211,
            semi_major_axis: 3.2075709444546137,
            eccentricity_sin_lon: 0.05358176048162065,
            eccentricity_cos_lon: -0.023173722358597784,
            tan_half_incl_sin_node: 0.002888164761192718,
            tan_half_incl_cos_node: 0.09179508468039006,
            mean_longitude: 0.6266380961405548,
        };
        assert!(
            equinoctial_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "8467 (ANISE, N-body): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.3450677515653236,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = EquinoctialElements {
            reference_epoch: 60672.24111257213,
            semi_major_axis: 3.2075709389777534,
            eccentricity_sin_lon: 0.05358176050422315,
            eccentricity_cos_lon: -0.023173723782099843,
            tan_half_incl_sin_node: 0.002888164774651333,
            tan_half_incl_cos_node: 0.09179508466823284,
            mean_longitude: 0.6266380978498057,
        };
        assert!(
            equinoctial_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "8467 (ANISE, N-body): elements {anise:?} disagree with the Horizon-backend oracle \
             {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.3450677501283874,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }

    // ---- 33803 ----
    {
        let orbit = full_orbit
            .get(&TrajId::Int(33803))
            .expect("33803 not found")
            .as_ref()
            .expect("33803 should converge");
        let OrbitalElements::Equinoctial {
            elements: anise, ..
        } = orbit.orbital_elements()
        else {
            panic!("expected equinoctial elements");
        };

        let anise_oracle = EquinoctialElements {
            reference_epoch: 60465.27575702651,
            semi_major_axis: 2.1907001063045106,
            eccentricity_sin_lon: -0.13400272324097207,
            eccentricity_cos_lon: 0.15338008739022008,
            tan_half_incl_sin_node: 0.0029985239943098813,
            tan_half_incl_cos_node: -0.05948593456325637,
            mean_longitude: 4.224793570543208,
        };
        assert!(
            equinoctial_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "33803 (ANISE, N-body): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.4087749465131195,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = EquinoctialElements {
            reference_epoch: 60465.27575702649,
            semi_major_axis: 2.1907001053583666,
            eccentricity_sin_lon: -0.13400272160504278,
            eccentricity_cos_lon: 0.15338008679139478,
            tan_half_incl_sin_node: 0.0029985239878084218,
            tan_half_incl_cos_node: -0.05948593462396307,
            mean_longitude: 4.224793566955437,
        };
        assert!(
            equinoctial_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "33803 (ANISE, N-body): elements {anise:?} disagree with the Horizon-backend oracle \
             {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.4087745379546376,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }

    // ---- K09R05F ----
    {
        let orbit = full_orbit
            .get(&TrajId::from("K09R05F"))
            .expect("K09R05F not found")
            .as_ref()
            .expect("K09R05F should converge");
        let OrbitalElements::Equinoctial {
            elements: anise, ..
        } = orbit.orbital_elements()
        else {
            panic!("expected equinoctial elements");
        };

        let anise_oracle = EquinoctialElements {
            reference_epoch: 57049.22904513925,
            semi_major_axis: 1.8017538953383356,
            eccentricity_sin_lon: 0.26939699423879004,
            eccentricity_cos_lon: 0.0886949176610067,
            tan_half_incl_sin_node: 0.0008307934108925099,
            tan_half_incl_cos_node: 0.10167059620949365,
            mean_longitude: 1.6933792829614336,
        };
        assert!(
            equinoctial_close(anise, &anise_oracle, ANISE_ORACLE_TOL),
            "K09R05F (ANISE, N-body): elements {anise:?} differ from the ANISE oracle beyond {ANISE_ORACLE_TOL}"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.6128051634058126,
            max_relative = ANISE_ORACLE_RMS_MAX_RELATIVE
        );

        let horizon_oracle = EquinoctialElements {
            reference_epoch: 57049.229045139255,
            semi_major_axis: 1.801753895461351,
            eccentricity_sin_lon: 0.2693969940561132,
            eccentricity_cos_lon: 0.08869491853677851,
            tan_half_incl_sin_node: 0.0008307933915925749,
            tan_half_incl_cos_node: 0.10167059628972792,
            mean_longitude: 1.6933792814913489,
        };
        assert!(
            equinoctial_close(anise, &horizon_oracle, CROSS_BACKEND_ELEMENT_TOL),
            "K09R05F (ANISE, N-body): elements {anise:?} disagree with the Horizon-backend oracle \
             {horizon_oracle:?} by more than {CROSS_BACKEND_ELEMENT_TOL} — expected close \
             agreement between backends, not this far apart"
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.6128100688149761,
            max_relative = CROSS_BACKEND_RMS_MAX_RELATIVE
        );
    }
}
