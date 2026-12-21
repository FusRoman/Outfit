//! **Differential correction — from orbits you already have.**
//!
//! `fit_lsq` can start from orbits you computed before instead of running
//! the IOD again: pass them as `initial_orbits`. A typical use: run the IOD
//! once, look at or filter its results, then correct the orbits you keep.
//! Trajectories missing from `initial_orbits` still get their own IOD.
//!
//! Run it with:
//! ```text
//! cargo run --example diffcor_iod_seed
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{DifferentialCorrectionConfig, FitIOD, FitLSQ, Gauss, JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load the observations, the ephemeris and the UT1 data.
    let files = ["tests/data/33803.obs", "tests/data/8467.obs"];
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&files);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let gauss = Gauss::default();

    // Step 2 — Run the IOD.
    //
    // Both calls consume the dataset, hence the clone.
    let iod = dataset.clone().fit_full_iod(
        &gauss,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &mut StdRng::seed_from_u64(42),
    )?;

    // Step 3 — Correct the IOD orbits.
    //
    // `Some(&iod)`: each trajectory starts from its IOD orbit. A trajectory
    // whose IOD failed is corrected from a new IOD run.
    let corrected = dataset.fit_lsq(
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &gauss,
        &DifferentialCorrectionConfig::default(),
        Some(&iod),
        &mut StdRng::seed_from_u64(42),
    )?;

    // Step 4 — Compare the quality before and after.
    //
    // The IOD score is the RMS over the observations around the best triplet;
    // the corrected score is the normalized RMS over the whole arc. Both are
    // ≈ 1 when the orbit fits the observations within their uncertainties.
    for (traj_id, after) in &corrected {
        let before = iod[traj_id].as_ref().map(|orbit| orbit.orbit_quality());
        let after = after.as_ref().map(|orbit| orbit.orbit_quality());
        println!("{traj_id}: IOD RMS {before:.3?} → corrected RMS {after:.3?}");
    }

    Ok(())
}
