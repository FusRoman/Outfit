mod common;

use hifitime::ut1::Ut1Provider;
use outfit::jpl_ephem::naif::naif_ids::{
    planet_bary::PlanetaryBary, solar_system_bary::SolarSystemBary, NaifIds,
};
use outfit::{
    orbit_type::{equinoctial_element::EquinoctialElements, OrbitalElements},
    propagator::{NBodyConfig, PropagatorKind},
    DifferentialCorrectionConfig, FitLSQ, Gauss, JPLEphem,
};

// Used only by the exact-oracle tests gated on the in-house ephemeris reader.
#[cfg(feature = "ephem-builtin")]
use crate::common::assert_equinoctial_within_sigma;
#[cfg(feature = "ephem-builtin")]
use approx::assert_relative_eq;
#[cfg(feature = "ephem-builtin")]
use outfit::orbit_type::uncertainty::{EquinoctialUncertainty, OrbitalCovariance};
use photom::TrajId;
use photom::{observation_dataset::ObsDataset, observer::error_model::ObsErrorModel};
use rand::{rngs::StdRng, SeedableRng};

/// Borrowed view of owned observations, as the correction takes them.
fn as_refs(
    observations: &[photom::observation_dataset::observation::Observation],
) -> Vec<&photom::observation_dataset::observation::Observation> {
    observations.iter().collect()
}

fn build_test_fixtures() -> (
    JPLEphem,
    Ut1Provider,
    ObsDataset,
    Gauss,
    DifferentialCorrectionConfig,
) {
    build_test_fixtures_with(common::load_ephem())
}

/// Load the DE440 in-house Horizon reader explicitly.
///
/// Unlike [`common::load_ephem`], this always resolves to the legacy DE
/// binary reader (`ephem-builtin`'s [`horizon`](outfit::jpl_ephem::horizon)
/// backend), regardless of whether `ephem-anise` is also enabled — `naif:`
/// sources would instead be resolved by ANISE whenever it is compiled in
/// (see [`outfit::JPLEphem::new`]'s backend precedence). The exact-oracle
/// tests in this file need this: their reference values were captured
/// against this specific reader, and only agree with it to `1e-10` — ANISE
/// and the built-in reader agree with each other to `~1e-8` only.
#[cfg(feature = "ephem-builtin")]
fn load_horizon_ephem() -> JPLEphem {
    let source: outfit::jpl_ephem::download_jpl_file::EphemFileSource = "horizon:DE440"
        .try_into()
        .expect("failed to parse the Horizon ephemeris source");
    JPLEphem::from_builtin(source)
        .expect("failed to load the DE440 ephemeris through the in-house Horizon reader")
}

/// Same as [`build_test_fixtures`], but with an explicitly provided
/// ephemeris backend instead of [`common::load_ephem`]'s compile-time
/// default.
fn build_test_fixtures_with(
    jpl_ephem: JPLEphem,
) -> (
    JPLEphem,
    Ut1Provider,
    ObsDataset,
    Gauss,
    DifferentialCorrectionConfig,
) {
    let ut1_provider = common::load_ut1();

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

    // Default tuning: the three arcs, 8467 included, converge without
    // raising `rms_divergence_ratio` (it used to be forced to 10).
    let diff_cor_config = DifferentialCorrectionConfig::default();

    (jpl_ephem, ut1_provider, obs_dataset, gauss, diff_cor_config)
}

/// Bound on the element drift of [`test_diff_cor`], as a fraction of the
/// oracle's 1-σ uncertainty on each element.
///
/// A fixed absolute tolerance broke on CI for 8467, a ~40-day arc whose
/// semi-major axis is only known to `~7.6e-3` AU: last-bit floating-point
/// differences between machines move such a weakly constrained fit far more
/// than the well-determined 2015AB and 33803. A drift of `1e-4 σ` is
/// statistically meaningless yet still far below any real regression.
#[cfg(feature = "ephem-builtin")]
const NR_SIGMA_FRACTION: f64 = 1e-4;

/// Bound on the drift of the uncertainties and covariance of
/// [`test_diff_cor`], in units of σ (σ_i·σ_j for covariance entries).
#[cfg(feature = "ephem-builtin")]
const NR_COV_FRACTION: f64 = 1e-6;

/// Non-regression test for differential orbit correction.
///
/// Oracle values were captured from a known-good Outfit run with seed 42.
/// Tolerances, scaled by the oracle's own 1-σ uncertainty (see
/// [`common::assert_equinoctial_within_sigma`]):
///   - elements: [`NR_SIGMA_FRACTION`] · σ
///   - uncertainties and covariance: [`NR_COV_FRACTION`] · σ (σ_i·σ_j)
///
/// The reference epoch of each fit is that of its Gauss orbit. The oracles
/// were regenerated when the Gauss correction started spacing the positions
/// by their emission epochs: the best triplet of every trajectory changed its
/// central observation, so the epochs moved by 5 min to 1 h and the mean
/// longitudes with them. Carried to the old epochs, the fitted orbits match
/// the old oracles within the bounds above.
// Exact-oracle reproduction of the in-house ephemeris reader; the ANISE pipeline
// is covered by `test_diff_cor_nbody` (physical bounds) and the library parity
// tests.
#[cfg(feature = "ephem-builtin")]
#[test]
fn test_diff_cor() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss, diff_cor_config) =
        build_test_fixtures_with(load_horizon_ephem());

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

    // -------------------------------------------------------------------------
    // 2015 AB  (MPC packed designation: K09R05F)
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::from("K09R05F"))
            .expect("K09R05F (2015AB) not found in results")
            .as_ref()
            .expect("K09R05F (2015AB) should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 57049.229045139255,
                semi_major_axis: 1.8018372276456807,
                eccentricity_sin_lon: 0.2694103602599231,
                eccentricity_cos_lon: 0.08909600747061287,
                tan_half_incl_sin_node: 0.0008708024189767413,
                tan_half_incl_cos_node: 0.1016659864087824,
                mean_longitude: 1.6927031431855564,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 1.393575619549287e-6,
                eccentricity_sin_lon: 2.3991035723776474e-6,
                eccentricity_cos_lon: 9.380584624576748e-6,
                tan_half_incl_sin_node: 4.2486965578598e-7,
                tan_half_incl_cos_node: 9.938054588960364e-7,
                mean_longitude: 1.569914950883702e-5,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        1.942053007402179e-12,
                        -3.7365542791321963e-13,
                        1.2501119866788948e-11,
                        -3.806955998073133e-13,
                        5.495356214382355e-13,
                        -2.1061175565834587e-11,
                    ],
                    [
                        -3.736554279132197e-13,
                        5.75569795099519e-12,
                        -8.919579569553018e-12,
                        6.829258005794193e-13,
                        -2.1902836865108216e-12,
                        1.4156592474617936e-11,
                    ],
                    [
                        1.2501119866788945e-11,
                        -8.91957956955302e-12,
                        8.799536789884569e-11,
                        -3.1575631053790973e-12,
                        5.930188849670291e-12,
                        -1.4720439701357493e-10,
                    ],
                    [
                        -3.8069559980731333e-13,
                        6.829258005794185e-13,
                        -3.1575631053790973e-12,
                        1.8051422440769715e-13,
                        -3.5751562113033825e-13,
                        5.229093162313165e-12,
                    ],
                    [
                        5.495356214382354e-13,
                        -2.190283686510821e-12,
                        5.93018884967029e-12,
                        -3.5751562113033815e-13,
                        9.876492901315616e-13,
                        -9.67316129857677e-12,
                    ],
                    [
                        -2.1061175565834587e-11,
                        1.4156592474617907e-11,
                        -1.472043970135749e-10,
                        5.2290931623131635e-12,
                        -9.67316129857677e-12,
                        2.4646329530081766e-10,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "K09R05F",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(orbit.orbit_quality(), 1.272e0, max_relative = 1e-3);
    }

    // -------------------------------------------------------------------------
    // 33803
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(33803))
            .expect("33803 not found in results")
            .as_ref()
            .expect("33803 should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 60465.27575702649,
                semi_major_axis: 2.1906141693400336,
                eccentricity_sin_lon: -0.13393967896354883,
                eccentricity_cos_lon: 0.15339325831776798,
                tan_half_incl_sin_node: 0.0029972725769174097,
                tan_half_incl_cos_node: -0.05948928702443411,
                mean_longitude: 4.2247140182740965,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 2.140042156000432e-5,
                eccentricity_sin_lon: 1.3646704396552134e-5,
                eccentricity_cos_lon: 5.318530114172692e-6,
                tan_half_incl_sin_node: 3.449687752255187e-7,
                tan_half_incl_cos_node: 8.503880052282648e-7,
                mean_longitude: 2.6642539487356426e-5,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        4.5797804294589773e-10,
                        -2.4437854261052137e-10,
                        7.203221689254145e-11,
                        -1.883169629821461e-12,
                        -6.327911237940417e-12,
                        4.3439833453071784e-10,
                    ],
                    [
                        -2.443785426105212e-10,
                        1.8623254088687532e-10,
                        -6.032986816841488e-11,
                        7.999773859447045e-15,
                        -6.59875207566087e-13,
                        -3.582882014693658e-10,
                    ],
                    [
                        7.203221689254127e-11,
                        -6.032986816841487e-11,
                        2.8286762575361784e-11,
                        2.0398130598976862e-14,
                        1.4218640627527818e-13,
                        1.2758516747874676e-10,
                    ],
                    [
                        -1.8831696298214626e-12,
                        7.999773859447096e-15,
                        2.0398130598976954e-14,
                        1.1900345588059444e-13,
                        2.643338264231113e-13,
                        3.7571456046347894e-13,
                    ],
                    [
                        -6.327911237940415e-12,
                        -6.598752075660874e-13,
                        1.421864062752784e-13,
                        2.6433382642311137e-13,
                        7.231597594361073e-13,
                        2.605871311774368e-12,
                    ],
                    [
                        4.343983345307175e-10,
                        -3.582882014693658e-10,
                        1.2758516747874678e-10,
                        3.75714560463479e-13,
                        2.605871311774368e-12,
                        7.098249103353464e-10,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "33803",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(orbit.orbit_quality(), 4.344e-1, max_relative = 1e-3);
    }

    // -------------------------------------------------------------------------
    // 8467
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(8467))
            .expect("8467 not found in results")
            .as_ref()
            .expect("8467 should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 60672.24111257213,
                semi_major_axis: 3.2073734821098876,
                eccentricity_sin_lon: 0.05359775221504105,
                eccentricity_cos_lon: -0.023229330025511176,
                tan_half_incl_sin_node: 0.002889035581264724,
                tan_half_incl_cos_node: 0.09179492536534124,
                mean_longitude: 0.6267316656000992,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 0.007583180204396401,
                eccentricity_sin_lon: 0.0024784066923955444,
                eccentricity_cos_lon: 0.000744387996485815,
                tan_half_incl_sin_node: 4.2773834997766716e-5,
                tan_half_incl_cos_node: 5.706393042326542e-5,
                mean_longitude: 0.003334030015203015,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        5.750462201234944e-5,
                        1.8729898716953904e-5,
                        5.6042494299624184e-6,
                        -3.2370077622425253e-7,
                        -4.297318604198175e-7,
                        2.504659922185234e-5,
                    ],
                    [
                        1.8729898716953873e-5,
                        6.142499732911022e-6,
                        1.807184349101623e-6,
                        -1.0560689166497723e-7,
                        -1.4092476725539603e-7,
                        8.251038493910034e-6,
                    ],
                    [
                        5.604249429962421e-6,
                        1.8071843491016235e-6,
                        5.541134893121658e-7,
                        -3.147288780648541e-8,
                        -4.147175138008049e-8,
                        2.4005973951565007e-6,
                    ],
                    [
                        -3.237007762242523e-7,
                        -1.0560689166497725e-7,
                        -3.147288780648541e-8,
                        1.8296009604161725e-9,
                        2.4353471810868774e-9,
                        -1.413741434305101e-7,
                    ],
                    [
                        -4.297318604198177e-7,
                        -1.4092476725539603e-7,
                        -4.147175138008047e-8,
                        2.435347181086877e-9,
                        3.2562921553512775e-9,
                        -1.8928797762814583e-7,
                    ],
                    [
                        2.5046599221852314e-5,
                        8.251038493910034e-6,
                        2.400597395156501e-6,
                        -1.4137414343051008e-7,
                        -1.8928797762814583e-7,
                        1.1115756142274616e-5,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "8467",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(orbit.orbit_quality(), 3.450e-1, max_relative = 1e-3);
    }
}

/// N-body differential orbit correction test.
///
/// Runs the same dataset with Sun + Jupiter as perturbers and verifies:
///
/// 1. All three objects still converge.
/// 2. The fitted semi-major axes are physically consistent with the two-body
///    oracle (no sign flip, reasonable magnitude).
/// 3. For the shortest arc (8467, ~40 days) the N-body elements agree with
///    the two-body oracle within 5e-2 AU / 5e-2 (eccentricity components).
///    Jupiter's perturbation over 40 days at 3.2 AU is measurable but small.
/// 4. The orbit quality (normalised RMS) remains below a generous bound of 5.0
///    for all objects, confirming the fit converged to a good residual level.
///
/// The test intentionally does **not** demand tight element agreement for the
/// longer arcs (2015AB at ~5 years, 33803 at ~5 months), where the best-fit
/// N-body and two-body elements differ by physical amounts (Jovian
/// perturbations accumulate over the arc).  What it does verify is that the
/// propagator produces a self-consistent, converged orbit.
#[test]
fn test_diff_cor_nbody() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss, _) = build_test_fixtures();

    // Perturbers: Sun (central body) + Jupiter (dominant perturber in the
    // main belt).  Default correction settings, as in the 2-body test.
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

    // 2-body oracle values (from test_diff_cor) used as reference below.
    let twobody_sma_k09r05f = 1.801837227645679_f64;
    let twobody_sma_33803 = 2.190614169340076_f64;
    let twobody_sma_8467 = 3.2073734821020743_f64;

    // -------------------------------------------------------------------------
    // 2015 AB  (K09R05F) — 5-year arc, larger N-body/2-body divergence expected
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::from("K09R05F"))
            .expect("K09R05F not found in N-body results")
            .as_ref()
            .expect("K09R05F should converge under N-body propagation");

        let elem = match orbit.orbital_elements() {
            OrbitalElements::Equinoctial { elements, .. } => elements,
            _ => panic!("Expected equinoctial elements for K09R05F"),
        };

        // Semi-major axis must be positive and within 0.3 AU of the 2-body value.
        assert!(
            elem.semi_major_axis > 0.0,
            "K09R05F N-body a must be positive"
        );
        assert!(
            (elem.semi_major_axis - twobody_sma_k09r05f).abs() < 0.3,
            "K09R05F N-body a = {} differs from 2-body oracle {} by more than 0.3 AU",
            elem.semi_major_axis,
            twobody_sma_k09r05f
        );

        // Fit quality must remain physically reasonable.
        assert!(
            orbit.orbit_quality() < 5.0,
            "K09R05F N-body orbit quality {} exceeds bound 5.0",
            orbit.orbit_quality()
        );
    }

    // -------------------------------------------------------------------------
    // 33803 — 5-month arc
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(33803))
            .expect("33803 not found in N-body results")
            .as_ref()
            .expect("33803 should converge under N-body propagation");

        let elem = match orbit.orbital_elements() {
            OrbitalElements::Equinoctial { elements, .. } => elements,
            _ => panic!("Expected equinoctial elements for 33803"),
        };

        assert!(
            elem.semi_major_axis > 0.0,
            "33803 N-body a must be positive"
        );
        assert!(
            (elem.semi_major_axis - twobody_sma_33803).abs() < 0.1,
            "33803 N-body a = {} differs from 2-body oracle {} by more than 0.1 AU",
            elem.semi_major_axis,
            twobody_sma_33803
        );
        assert!(
            orbit.orbit_quality() < 5.0,
            "33803 N-body orbit quality {} exceeds bound 5.0",
            orbit.orbit_quality()
        );
    }

    // -------------------------------------------------------------------------
    // 8467 — 40-day arc (tightest comparison with 2-body oracle)
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(8467))
            .expect("8467 not found in N-body results")
            .as_ref()
            .expect("8467 should converge under N-body propagation");

        let elem = match orbit.orbital_elements() {
            OrbitalElements::Equinoctial { elements, .. } => elements,
            _ => panic!("Expected equinoctial elements for 8467"),
        };

        let twobody_8467 = EquinoctialElements {
            reference_epoch: 60672.2443617134,
            semi_major_axis: twobody_sma_8467,
            eccentricity_sin_lon: 0.053597752212361474,
            eccentricity_cos_lon: -0.023229330026225303,
            tan_half_incl_sin_node: 0.0028890355813102732,
            tan_half_incl_cos_node: 0.09179492536540514,
            mean_longitude: 0.626741395885302,
        };

        // Over a 40-day arc at 3.2 AU, Jovian perturbations produce element
        // changes well below 5e-2 in dimensionless units.
        let a_tol = 5e-2; // AU
        let e_tol = 5e-2; // eccentricity components (dimensionless)

        assert!(
            (elem.semi_major_axis - twobody_8467.semi_major_axis).abs() < a_tol,
            "8467 N-body a = {} differs from 2-body oracle {} by more than {} AU",
            elem.semi_major_axis,
            twobody_8467.semi_major_axis,
            a_tol
        );
        assert!(
            (elem.eccentricity_sin_lon - twobody_8467.eccentricity_sin_lon).abs() < e_tol,
            "8467 N-body h = {} differs from 2-body oracle {} by more than {}",
            elem.eccentricity_sin_lon,
            twobody_8467.eccentricity_sin_lon,
            e_tol
        );
        assert!(
            (elem.eccentricity_cos_lon - twobody_8467.eccentricity_cos_lon).abs() < e_tol,
            "8467 N-body k = {} differs from 2-body oracle {} by more than {}",
            elem.eccentricity_cos_lon,
            twobody_8467.eccentricity_cos_lon,
            e_tol
        );
        assert!(
            orbit.orbit_quality() < 5.0,
            "8467 N-body orbit quality {} exceeds bound 5.0",
            orbit.orbit_quality()
        );
    }
}

/// Helper: dumps a converged N-body orbit as a ready-to-paste oracle block.
/// Run with `cargo test --test test_diff_cor dump_nbody_nonregression_oracle -- --ignored --nocapture`.
#[cfg(feature = "ephem-builtin")]
#[test]
#[ignore = "prints regenerated oracle literals for test_diff_cor_nbody_nonregression"]
fn dump_nbody_nonregression_oracle() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss, _) =
        build_test_fixtures_with(load_horizon_ephem());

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

    for label in ["8467", "33803", "K09R05F"] {
        let key = match label {
            "K09R05F" => TrajId::from("K09R05F"),
            n => TrajId::Int(n.parse().unwrap()),
        };
        let orbit = full_orbit.get(&key).unwrap().as_ref().unwrap();
        let (elements, unc, cov) = match orbit.orbital_elements() {
            OrbitalElements::Equinoctial {
                elements,
                uncertainty,
                covariance,
            } => (
                elements,
                uncertainty.as_ref().unwrap(),
                covariance.as_ref().unwrap(),
            ),
            _ => unreachable!(),
        };
        println!("// ---- {label} ----");
        println!("let expected = OrbitalElements::Equinoctial {{");
        println!("    elements: EquinoctialElements {{");
        println!("        reference_epoch: {:?},", elements.reference_epoch);
        println!("        semi_major_axis: {:?},", elements.semi_major_axis);
        println!(
            "        eccentricity_sin_lon: {:?},",
            elements.eccentricity_sin_lon
        );
        println!(
            "        eccentricity_cos_lon: {:?},",
            elements.eccentricity_cos_lon
        );
        println!(
            "        tan_half_incl_sin_node: {:?},",
            elements.tan_half_incl_sin_node
        );
        println!(
            "        tan_half_incl_cos_node: {:?},",
            elements.tan_half_incl_cos_node
        );
        println!("        mean_longitude: {:?},", elements.mean_longitude);
        println!("    }},");
        println!("    uncertainty: Some(EquinoctialUncertainty {{");
        println!("        semi_major_axis: {:?},", unc.semi_major_axis);
        println!(
            "        eccentricity_sin_lon: {:?},",
            unc.eccentricity_sin_lon
        );
        println!(
            "        eccentricity_cos_lon: {:?},",
            unc.eccentricity_cos_lon
        );
        println!(
            "        tan_half_incl_sin_node: {:?},",
            unc.tan_half_incl_sin_node
        );
        println!(
            "        tan_half_incl_cos_node: {:?},",
            unc.tan_half_incl_cos_node
        );
        println!("        mean_longitude: {:?},", unc.mean_longitude);
        println!("    }}),");
        println!("    covariance: Some(OrbitalCovariance {{");
        println!("        matrix: [");
        for r in 0..6 {
            println!("            [");
            for c in 0..6 {
                println!("                {:?},", cov.matrix[(r, c)]);
            }
            println!("            ],");
        }
        println!("        ]");
        println!("        .into(),");
        println!("    }}),");
        println!("}};");
        println!("// orbit_quality = {:?}", orbit.orbit_quality());
        println!();
    }
}

/// Relative bound on the orbit quality of [`test_diff_cor_nbody_nonregression`].
///
/// The quality is evaluated at the least-squares minimum, so it is only
/// second-order sensitive to the last-bit drift of the fitted elements.
#[cfg(feature = "ephem-builtin")]
const NR_QUALITY_REL_TOL: f64 = 1e-8;

/// Non-regression test for the N-body differential corrector.
///
/// Reference values were captured from a deterministic run of
/// `dump_nbody_nonregression_oracle`. They are compared with the same
/// σ-scaled bounds as [`test_diff_cor`] ([`NR_SIGMA_FRACTION`],
/// [`NR_COV_FRACTION`]): a fixed absolute tolerance of 1e-10 broke on CI for
/// 8467, whose weakly constrained fit (σ(a) ≈ 7.6e-3 AU) turns last-bit
/// floating-point differences between machines into drifts far above 1e-10.
/// Regenerated, as those of [`test_diff_cor`], when the Gauss correction
/// started spacing the positions by their emission epochs: the reference
/// epochs moved with the central observation of the best triplets.
// Exact-oracle reproduction of the in-house ephemeris reader.
#[cfg(feature = "ephem-builtin")]
#[test]
fn test_diff_cor_nbody_nonregression() {
    let (jpl_ephem, ut1_provider, obs_dataset, gauss, _) =
        build_test_fixtures_with(load_horizon_ephem());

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

    // -------------------------------------------------------------------------
    // 8467 — reference N-body final equinoctial elements + orbit quality
    //
    // Reference values regenerated after two numerical changes in the
    // two-body solver: Stumpff values evaluated at the returned universal
    // anomaly, and the Lagrange coefficient g computed from the state in the
    // velocity correction. Elements moved by at most 2e-12 in relative terms
    // (below 1e-10 of their 1-sigma uncertainty), the covariance by about
    // 5e-8 in relative terms. The covariance of this fit amplifies any
    // perturbation at the rounding level by a factor of about 1e5.
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(8467))
            .expect("8467 not found")
            .as_ref()
            .expect("8467 should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 60672.24111257213,
                semi_major_axis: 3.2075709389777534,
                eccentricity_sin_lon: 0.05358176050422315,
                eccentricity_cos_lon: -0.023173723782099843,
                tan_half_incl_sin_node: 0.002888164774651333,
                tan_half_incl_cos_node: 0.09179508466823284,
                mean_longitude: 0.6266380978498057,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 0.007583437823484367,
                eccentricity_sin_lon: 0.0024784506502060046,
                eccentricity_cos_lon: 0.0007444023833249381,
                tan_half_incl_sin_node: 4.277179814241448e-5,
                tan_half_incl_cos_node: 5.706349418963566e-5,
                mean_longitude: 0.00333416070803428,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        5.750852922265331e-5,
                        1.8730853111046882e-5,
                        5.604550657844832e-6,
                        -3.236962537044688e-7,
                        -4.2974296917323185e-7,
                        2.504841915536275e-5,
                    ],
                    [
                        1.873085311104688e-5,
                        6.142717625506567e-6,
                        1.8072493435441867e-6,
                        -1.0560369602991155e-7,
                        -1.4092615574766892e-7,
                        8.251510676698577e-6,
                    ],
                    [
                        5.604550657844832e-6,
                        1.8072493435441865e-6,
                        5.541349082998481e-7,
                        -3.14719798191872e-8,
                        -4.147223254132329e-8,
                        2.4007379079591307e-6,
                    ],
                    [
                        -3.2369625370446865e-7,
                        -1.0560369602991153e-7,
                        -3.1471979819187204e-8,
                        1.8294267163354505e-9,
                        2.435213119122879e-9,
                        -1.4137296736823666e-7,
                    ],
                    [
                        -4.297429691732319e-7,
                        -1.4092615574766892e-7,
                        -4.1472232541323295e-8,
                        2.4352131191228798e-9,
                        3.2562423691305826e-9,
                        -1.8929389893600984e-7,
                    ],
                    [
                        2.504841915536276e-5,
                        8.251510676698575e-6,
                        2.4007379079591307e-6,
                        -1.4137296736823666e-7,
                        -1.8929389893600984e-7,
                        1.1116627626999653e-5,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "8467 (N-body)",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.3450677501283874,
            max_relative = NR_QUALITY_REL_TOL
        );
    }

    // -------------------------------------------------------------------------
    // 33803 — reference N-body final equinoctial elements + orbit quality
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::Int(33803))
            .expect("33803 not found")
            .as_ref()
            .expect("33803 should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 60465.27575702649,
                semi_major_axis: 2.1907001053583666,
                eccentricity_sin_lon: -0.13400272160504278,
                eccentricity_cos_lon: 0.15338008679139478,
                tan_half_incl_sin_node: 0.0029985239878084218,
                tan_half_incl_cos_node: -0.05948593462396307,
                mean_longitude: 4.224793566955437,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 2.1404880687494387e-5,
                eccentricity_sin_lon: 1.3646865456437297e-5,
                eccentricity_cos_lon: 5.318472505354895e-6,
                tan_half_incl_sin_node: 3.4495330867995735e-7,
                tan_half_incl_cos_node: 8.503524401751812e-7,
                mean_longitude: 2.664091822530561e-5,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        4.581689172458702e-10,
                        -2.444486926855356e-10,
                        7.20516929843911e-11,
                        -1.8829447757127393e-12,
                        -6.327633432252064e-12,
                        4.3449633508012114e-10,
                    ],
                    [
                        -2.444486926855357e-10,
                        1.8623693678610157e-10,
                        -6.032989850507215e-11,
                        7.881995607476099e-15,
                        -6.599946115740723e-13,
                        -3.5826993958814123e-10,
                    ],
                    [
                        7.205169298439115e-11,
                        -6.032989850507216e-11,
                        2.8286149790215972e-11,
                        2.0470451583430224e-14,
                        1.4233198392874936e-13,
                        1.275767476517244e-10,
                    ],
                    [
                        -1.8829447757127397e-12,
                        7.881995607476195e-15,
                        2.0470451583430154e-14,
                        1.1899278516924995e-13,
                        2.643075986715128e-13,
                        3.759315091974916e-13,
                    ],
                    [
                        -6.327633432252063e-12,
                        -6.599946115740723e-13,
                        1.4233198392874926e-13,
                        2.6430759867151284e-13,
                        7.230992725118853e-13,
                        2.6060122884488123e-12,
                    ],
                    [
                        4.344963350801205e-10,
                        -3.582699395881412e-10,
                        1.2757674765172436e-10,
                        3.7593150919749176e-13,
                        2.6060122884488123e-12,
                        7.097385238874207e-10,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "33803 (N-body)",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.4087745379546376,
            max_relative = NR_QUALITY_REL_TOL
        );
    }

    // -------------------------------------------------------------------------
    // K09R05F — reference N-body final equinoctial elements + orbit quality
    // -------------------------------------------------------------------------
    {
        let orbit = full_orbit
            .get(&TrajId::from("K09R05F"))
            .expect("K09R05F not found")
            .as_ref()
            .expect("K09R05F should converge");

        let expected = OrbitalElements::Equinoctial {
            elements: EquinoctialElements {
                reference_epoch: 57049.229045139255,
                semi_major_axis: 1.801753895461351,
                eccentricity_sin_lon: 0.2693969940561132,
                eccentricity_cos_lon: 0.08869491853677851,
                tan_half_incl_sin_node: 0.0008307933915925749,
                tan_half_incl_cos_node: 0.10167059628972792,
                mean_longitude: 1.6933792814913489,
            },
            uncertainty: Some(EquinoctialUncertainty {
                semi_major_axis: 8.918427777388457e-7,
                eccentricity_sin_lon: 1.4528054370074319e-6,
                eccentricity_cos_lon: 5.9203192274793786e-6,
                tan_half_incl_sin_node: 2.792168448606831e-7,
                tan_half_incl_cos_node: 6.218091670374523e-7,
                mean_longitude: 9.896710704673536e-6,
            }),
            covariance: Some(OrbitalCovariance {
                matrix: [
                    [
                        7.953835402049402e-13,
                        -1.0232462616220294e-13,
                        5.059207218285701e-12,
                        -1.506691299044208e-13,
                        2.4607676062720094e-13,
                        -8.522441631699659e-12,
                    ],
                    [
                        -1.0232462616220384e-13,
                        2.1106436377983554e-12,
                        -3.090581953673494e-12,
                        2.4837166592190794e-13,
                        -7.926398474773818e-13,
                        4.808576426607642e-12,
                    ],
                    [
                        5.059207218285707e-12,
                        -3.0905819536734746e-12,
                        3.5050179755262025e-11,
                        -1.229538128997259e-12,
                        2.4527485412433202e-12,
                        -5.855830228445405e-11,
                    ],
                    [
                        -1.5066912990442088e-13,
                        2.483716659219083e-13,
                        -1.2295381289972592e-12,
                        7.796204645395478e-14,
                        -1.4540026744106354e-13,
                        2.029740597333224e-12,
                    ],
                    [
                        2.4607676062720094e-13,
                        -7.926398474773832e-13,
                        2.452748541243321e-12,
                        -1.4540026744106354e-13,
                        3.8664664021181026e-13,
                        -3.988792874972387e-12,
                    ],
                    [
                        -8.522441631699662e-12,
                        4.808576426607654e-12,
                        -5.855830228445405e-11,
                        2.029740597333224e-12,
                        -3.9887928749723864e-12,
                        9.794488277199976e-11,
                    ],
                ]
                .into(),
            }),
        };

        assert_equinoctial_within_sigma(
            "K09R05F (N-body)",
            &expected,
            orbit.orbital_elements(),
            NR_SIGMA_FRACTION,
            NR_COV_FRACTION,
        );
        assert_relative_eq!(
            orbit.orbit_quality(),
            0.6128100688149761,
            max_relative = NR_QUALITY_REL_TOL
        );
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Short arc of 33803: step control, run status and error reporting
// ─────────────────────────────────────────────────────────────────────────────

/// A 6-day arc of 33803 ready for the differential correction.
///
/// `tests/data/33803_short_arc.obs` holds 14 observations of 33803 over
/// 6 days (2024 April 1–7, four nights), copied from `tests/data/33803.obs`.
/// From the Gauss orbit, the first full Newton step goes the right way along
/// the curved valley of good fits but leaves its floor: the normalised RMS
/// jumps by far more than `rms_divergence_ratio`, and the next step comes
/// back to the floor.
struct ShortArc<'a> {
    observations: Vec<photom::observation_dataset::observation::Observation>,
    prepared: outfit::PreparedDataset<'a>,
    jpl: &'a JPLEphem,
    /// Gauss orbit of the arc.
    iod: outfit::constants::FitOrbitResult,
    /// The Gauss orbit in equinoctial elements.
    start: EquinoctialElements,
    /// A priori weights of the observations.
    fit_data: Vec<outfit::differential_orbit_correction::ObsFitData>,
}

impl ShortArc<'_> {
    /// `run_differential_correction` from the Gauss orbit.
    fn correct(
        &self,
        config: &DifferentialCorrectionConfig,
    ) -> Result<outfit::DifferentialCorrectionOutput, outfit::outfit_errors::OutfitError> {
        outfit::differential_orbit_correction::run_differential_correction(
            &as_refs(&self.observations),
            &self.fit_data,
            &self.start,
            self.prepared.cache(),
            self.jpl,
            config,
        )
    }
}

/// Levenberg–Marquardt fallback on the short arc of 33803.
///
/// Without step control the Gauss–Newton correction stops on its first RMS
/// jump (see `test_diff_cor_short_arc_step_control`). With the fallback the
/// run still returns an orbit, marked as coming from Levenberg–Marquardt,
/// converged, and as good as the Gauss–Newton one with step control: same
/// RMS to 1 %, and a semi-major axis within its 1σ uncertainty.
#[test]
fn test_diff_cor_levenberg_marquardt_fallback() {
    use outfit::{DifferentialCorrectionMethod, LevenbergMarquardtConfig};

    with_short_arc(|arc| {
        let with_fallback = DifferentialCorrectionConfig {
            levenberg_marquardt: Some(LevenbergMarquardtConfig::default()),
            ..without_step_control()
        };
        let rescued = arc
            .correct(&with_fallback)
            .expect("the fallback should recover the fit");
        assert_eq!(
            rescued.method,
            DifferentialCorrectionMethod::LevenbergMarquardt
        );
        assert!(rescued.status.is_converged(), "status {:?}", rescued.status);
        assert!(rescued.total_newton_iterations > 0);
        assert_eq!(rescued.final_obs_fit_data.len(), arc.observations.len());
        assert!(rescued.uncertainty.inversion_succeeded);

        let reference = arc
            .correct(&DifferentialCorrectionConfig::default())
            .expect("the default correction converges");
        let rms_ratio = rescued.normalised_rms / reference.normalised_rms;
        assert!(
            (rms_ratio - 1.0).abs() < 0.01,
            "RMS {} vs Gauss–Newton {}",
            rescued.normalised_rms,
            reference.normalised_rms
        );
        let sigma_a = reference.uncertainty.covariance[(0, 0)].sqrt();
        let delta_a = (rescued.elements.semi_major_axis - reference.elements.semi_major_axis).abs();
        assert!(
            delta_a < sigma_a,
            "a differs by {delta_a} AU, more than its 1σ = {sigma_a} AU"
        );
    });
}

/// Load the short arc of 33803, run Gauss on it and hand it to `test`.
fn with_short_arc<R>(test: impl FnOnce(&ShortArc<'_>) -> R) -> R {
    use outfit::differential_orbit_correction::ObsFitData;
    use outfit::{IODMethod, PreparedDataset};

    let jpl_ephem = common::load_ephem();
    let ut1_provider = common::load_ut1();
    let (obs_dataset, errors) =
        ObsDataset::from_mpc_80_col_files(&["tests/data/33803_short_arc.obs"]);
    assert!(
        errors.is_empty(),
        "failed to load the short arc: {errors:?}"
    );

    let gauss = Gauss::builder().build().unwrap();
    let prepared = PreparedDataset::new(
        obs_dataset,
        &jpl_ephem,
        &ut1_provider,
        ObsErrorModel::FCCT14,
        gauss.preparation(),
        &mut StdRng::seed_from_u64(42),
    )
    .unwrap();
    let traj_id = TrajId::Int(33803);
    let observations: Vec<_> = prepared
        .trajectory(&traj_id)
        .unwrap()
        .into_iter()
        .cloned()
        .collect();
    assert_eq!(observations.len(), 14);

    let mut rng = prepared.trajectory_rng(&traj_id);
    let iod = prepared
        .fit_with_rng(&traj_id, &gauss, &mut rng)
        .expect("Gauss should succeed on this arc");
    let start = iod
        .orbital_elements()
        .to_equinoctial()
        .unwrap()
        .as_equinoctial()
        .unwrap()
        .clone();
    let fit_data = observations
        .iter()
        .map(|obs| ObsFitData::new(obs.equ_coord().ra_error, obs.equ_coord().dec_error))
        .collect();

    test(&ShortArc {
        observations,
        prepared,
        jpl: &jpl_ephem,
        iod,
        start,
        fit_data,
    })
}

/// Configuration without step control nor Levenberg–Marquardt fallback: the
/// first RMS jump ends the fit, as before `max_uphill_steps`,
/// `max_step_halvings` and `levenberg_marquardt` existed.
fn without_step_control() -> DifferentialCorrectionConfig {
    DifferentialCorrectionConfig {
        max_step_halvings: 0,
        max_uphill_steps: 0,
        levenberg_marquardt: None,
        ..DifferentialCorrectionConfig::default()
    }
}

/// Step control of the differential correction on the short arc of 33803.
///
/// Checks:
/// - without step control the correction stops on the RMS jump with
///   `DifferentialCorrectionDiverged`;
/// - with the default step control it converges, to the same least-squares
///   orbit as a correction that never stops on an RMS jump;
/// - that orbit agrees with the one fitted on the full 5-month arc.
#[test]
fn test_diff_cor_short_arc_step_control() {
    with_short_arc(|arc| {
        assert!(
            matches!(
                arc.correct(&without_step_control()),
                Err(outfit::outfit_errors::OutfitError::DifferentialCorrectionDiverged)
            ),
            "without step control the correction should stop on the RMS jump"
        );

        let fitted = arc
            .correct(&DifferentialCorrectionConfig::default())
            .expect("the default correction should converge");
        assert!(fitted.status.is_converged(), "status {:?}", fitted.status);
        assert_eq!(
            fitted.method,
            outfit::DifferentialCorrectionMethod::GaussNewton,
            "a Gauss–Newton fit that converges must not fall back"
        );
        assert!(
            fitted.normalised_rms < 1.0,
            "normalised RMS {}",
            fitted.normalised_rms
        );

        // Same least-squares orbit as a correction that never stops on a jump.
        let never_stops = DifferentialCorrectionConfig {
            rms_divergence_ratio: f64::INFINITY,
            ..without_step_control()
        };
        let reference = arc
            .correct(&never_stops)
            .expect("the unconstrained correction converges");
        let (got, want) = (&fitted.elements, &reference.elements);
        for (name, g, w) in [
            ("a", got.semi_major_axis, want.semi_major_axis),
            ("h", got.eccentricity_sin_lon, want.eccentricity_sin_lon),
            ("k", got.eccentricity_cos_lon, want.eccentricity_cos_lon),
            ("p", got.tan_half_incl_sin_node, want.tan_half_incl_sin_node),
            ("q", got.tan_half_incl_cos_node, want.tan_half_incl_cos_node),
            ("lambda", got.mean_longitude, want.mean_longitude),
        ] {
            assert!((g - w).abs() < 1e-9, "{name}: {g} vs unconstrained {w}");
        }

        // Consistent with the full-arc orbit of 33803 (a = 2.19061 AU, see
        // `test_diff_cor`): a 6-day arc pins `a` down to a few 1e-4.
        let full_arc_a = 2.190_614_169_340_033_6;
        let relative_error = (fitted.elements.semi_major_axis - full_arc_a).abs() / full_arc_a;
        assert!(
            relative_error < 2e-3,
            "a = {} vs full arc {full_arc_a}",
            fitted.elements.semi_major_axis
        );
    });
}

/// `DifferentialCorrectionOutput::status` tells how the run ended.
///
/// - Default settings: `Converged`.
/// - Convergence out of reach (`convergence_threshold = 0`): the fit sits at
///   its RMS floor, so the stagnation test ends it (`Stagnated`), or, with
///   that test disabled, the iteration cap does (`IterationLimit`, after
///   exactly `max_newton_iterations` iterations).
#[test]
fn test_diff_cor_status() {
    use outfit::DifferentialCorrectionStatus;

    with_short_arc(|arc| {
        let converged = arc
            .correct(&DifferentialCorrectionConfig::default())
            .unwrap();
        assert_eq!(converged.status, DifferentialCorrectionStatus::Converged);

        let unreachable = DifferentialCorrectionConfig {
            convergence_threshold: 0.0,
            ..DifferentialCorrectionConfig::default()
        };
        let stagnated = arc.correct(&unreachable).unwrap();
        assert_eq!(stagnated.status, DifferentialCorrectionStatus::Stagnated);
        assert!(!stagnated.status.is_converged());

        let capped_config = DifferentialCorrectionConfig {
            max_stagnation_iterations: usize::MAX,
            max_newton_iterations: 12,
            ..unreachable
        };
        let capped = arc.correct(&capped_config).unwrap();
        assert_eq!(capped.status, DifferentialCorrectionStatus::IterationLimit);
        assert_eq!(capped.total_newton_iterations, 12);
    });
}

/// `differential_correction` reports a failed correction as an error.
///
/// It used to return the starting IOD orbit, as `Ok`, in place of a failed
/// correction, so that a failure looked like a success. Without step control
/// the correction of the short arc diverges: the error must come out.
#[test]
fn test_differential_correction_reports_failure() {
    use outfit::constants::FitOrbitResult;
    use outfit::differential_orbit_correction::differential_correction;

    with_short_arc(|arc| {
        let gauss = Gauss::builder().build().unwrap();
        let unused_rng = StdRng::seed_from_u64(0);
        let run = |config: &DifferentialCorrectionConfig| {
            differential_correction(
                &as_refs(&arc.observations),
                arc.prepared.cache(),
                arc.jpl,
                &gauss,
                config,
                Some(&arc.iod),
                &mut unused_rng.clone(),
            )
        };

        let failed = run(&without_step_control());
        assert!(
            matches!(
                failed,
                Err(outfit::outfit_errors::OutfitError::DifferentialCorrectionDiverged)
            ),
            "expected DifferentialCorrectionDiverged, got {failed:?}"
        );

        let succeeded = run(&DifferentialCorrectionConfig::default())
            .expect("the default correction converges");
        assert!(matches!(
            succeeded,
            FitOrbitResult::DifferentialCorrection(_)
        ));
    });
}
