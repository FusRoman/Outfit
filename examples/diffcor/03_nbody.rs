//! **Differential correction — with planetary perturbations.**
//!
//! By default the correction propagates the orbit around the Sun alone (two
//! bodies): fast, and enough for short arcs. On long arcs, or for objects
//! that pass near a planet, the pull of the planets moves the object away
//! from that orbit. The N-body propagator integrates the motion under the
//! bodies you choose; it is the only setting to change.
//!
//! Run it with:
//! ```text
//! cargo run --release --example diffcor_nbody
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::jpl_ephem::naif::naif_ids::{
    planet_bary::PlanetaryBary, solar_system_bary::SolarSystemBary, NaifIds,
};
use outfit::propagator::{NBodyConfig, PropagatorKind};
use outfit::{DifferentialCorrectionConfig, FitLSQ, Gauss, JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use photom::TrajId;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load the observations, the ephemeris and the UT1 data.
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let gauss = Gauss::default();

    // Step 2 — The two-body setting (the default).
    let two_body = DifferentialCorrectionConfig::default();

    // Step 3 — The N-body setting.
    //
    // List the bodies whose gravity acts on the object. Their positions come
    // from the JPL ephemeris loaded above. Each extra body costs time: the
    // Sun and the giant planets are the usual choice for the main belt.
    let nbody = DifferentialCorrectionConfig {
        propagator: PropagatorKind::NBody(NBodyConfig {
            perturbing_bodies: vec![
                NaifIds::SSB(SolarSystemBary::Sun),
                NaifIds::PB(PlanetaryBary::Jupiter),
                NaifIds::PB(PlanetaryBary::Saturn),
            ],
            ..NBodyConfig::default()
        }),
        ..DifferentialCorrectionConfig::default()
    };

    // Step 4 — Correct the same object with both settings and compare.
    //
    // With the perturbations modelled, the orbit follows the observations
    // more closely: the normalized RMS goes down.
    for (name, config) in [("two-body", &two_body), ("N-body", &nbody)] {
        let results = dataset.clone().fit_lsq(
            &jpl,
            &ut1,
            ObsErrorModel::FCCT14,
            &gauss,
            config,
            None,
            &mut StdRng::seed_from_u64(42),
        )?;
        match &results[&TrajId::Int(33803)] {
            Ok(fit) => println!("{name:<8} normalized RMS = {:.3}", fit.orbit_quality()),
            Err(error) => println!("{name:<8} failed: {error}"),
        }
    }

    Ok(())
}
