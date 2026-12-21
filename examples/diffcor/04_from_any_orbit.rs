//! **Differential correction — start from any orbit.**
//!
//! `differential_correction_from_elements` corrects an orbit you provide,
//! on observations you provide: nothing has to come from an IOD. The start
//! can be an orbit fitted earlier, a published orbit, or the state of another
//! estimator. It returns the full output of the fit: orbit, covariance,
//! residual of each observation and how the run ended.
//!
//! The use case here: an orbit was fitted on the first week of observations
//! of (33803). Five months of observations are now available; the old orbit
//! is the starting point of the new fit.
//!
//! Run it with:
//! ```text
//! cargo run --example diffcor_from_any_orbit
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{
    differential_correction_from_elements, DifferentialCorrectionConfig, FitLSQ, Gauss, JPLEphem,
    OutfitCache, OutfitError,
};
use photom::observation_dataset::{observation::Observation, ObsDataset};
use photom::observer::error_model::{ModelCorrection, ObsErrorModel};
use photom::TrajId;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let config = DifferentialCorrectionConfig::default();

    // Step 1 — The old orbit, fitted on the first week of observations.
    //
    // Any `EquinoctialElements` works as a start. A published orbit in
    // Keplerian elements converts with `EquinoctialElements::from(keplerian)`.
    let (first_week, _) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803_short_arc.obs"]);
    let old_fit = first_week.fit_lsq(
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &Gauss::default(),
        &config,
        None,
        &mut StdRng::seed_from_u64(42),
    )?;
    let old_orbit = old_fit[&TrajId::Int(33803)]
        .as_ref()
        .expect("the first week can be fitted")
        .orbital_elements()
        .clone()
        .into_equinoctial()?;

    // Step 2 — Prepare the new observations.
    //
    // Each observation needs its uncertainty and the position of its
    // observer at its epoch (the cache). The uncertainties are set as
    // `fit_lsq` sets them: the error model, then a correction for the
    // observations taken in the same night (gap of 8 h at most).
    let (all_obs, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let all_obs = all_obs
        .with_error_model(ObsErrorModel::FCCT14)
        .apply_model_errors()
        .apply_batch_rms_correction(8.0 / 24.0);
    let cache = OutfitCache::build(&all_obs, &jpl, &ut1, true)?;

    // The observations of one object, sorted by time. They could come from
    // several datasets, as long as the cache covers them all
    // (`OutfitCache::insert_dataset` adds a dataset to a cache).
    let mut observations: Vec<&Observation> = all_obs.iter_observations().collect();
    observations.sort_by(|a, b| a.mjd_tt().total_cmp(&b.mjd_tt()));

    // Step 3 — Correct the old orbit on the new observations.
    let output =
        differential_correction_from_elements(&observations, &old_orbit, &cache, &jpl, &config)?;

    // Step 4 — Read the output.
    //
    // Check `status` before trusting the orbit: the run can stop on one of
    // its limits without converging.
    println!("status: {:?} ({:?})", output.status, output.method);
    println!("normalized RMS: {:.3}", output.normalised_rms);
    println!("iterations: {}", output.total_newton_iterations);
    let sigma_a = output.uncertainty.covariance[(0, 0)].sqrt();
    println!(
        "a: {:.6} AU (first week) → {:.6} ± {sigma_a:.1e} AU (five months)",
        old_orbit.semi_major_axis, output.elements.semi_major_axis
    );

    Ok(())
}
