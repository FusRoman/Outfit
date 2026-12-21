//! **IOD, level 2 — fit the observations you choose.**
//!
//! The fit functions take a whole trajectory. Sometimes you want an orbit
//! from part of it, or from observations you gathered yourself: the first
//! nights only, tracklets you linked across trajectories, an arc without a
//! suspect night… Any time-sorted list of prepared observations can be given
//! straight to the method with `estimate_best_orbit`.
//!
//! This example fits (33803) from its first 2 months only, then from its
//! whole arc (5 months), and compares both orbits.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_custom_observations
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{Gauss, IODMethod, JPLEphem, OutfitError, PreparedDataset};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use photom::TrajId;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load and prepare the dataset (see `05_prepared_stream.rs`).
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let gauss = Gauss::default();
    let prepared = PreparedDataset::new(
        dataset,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        gauss.preparation(),
        &mut StdRng::seed_from_u64(42),
    )?;

    // Step 2 — Get the observations of the trajectory, sorted by time.
    //
    // They come from the prepared dataset: their uncertainties are set and
    // their observer positions are in the cache.
    let all = prepared.trajectory(&TrajId::Int(33803))?;

    // Step 3 — Choose the observations to fit.
    //
    // Here, the first 60 days of the arc. Any selection works, as long as it
    // stays sorted by time and holds at least 3 observations.
    let t0 = all[0].mjd_tt();
    let first_days: Vec<_> = all
        .iter()
        .copied()
        .filter(|obs| obs.mjd_tt() - t0 < 60.0)
        .collect();
    println!(
        "{} of {} observations selected",
        first_days.len(),
        all.len()
    );

    // Step 4 — Fit the selection, then the whole arc.
    //
    // `context()` gives the method the cache and the ephemeris.
    // `estimate_best_orbit` returns the raw Gauss solution and its RMS.
    let ctx = prepared.context();
    let mut rng = StdRng::seed_from_u64(7);
    let (short, rms_short) = gauss.estimate_best_orbit(&first_days, &ctx, &mut rng)?;
    let (full, rms_full) = gauss.estimate_best_orbit(&all, &ctx, &mut rng)?;

    // Step 5 — Compare.
    //
    // The RMS is computed on the observations each fit was given. A short arc
    // fits its few observations well, but its orbit is less constrained.
    println!(
        "\nFirst 60 days (RMS = {rms_short:.3}):\n{}",
        short.get_orbit()
    );
    println!("\nWhole arc (RMS = {rms_full:.3}):\n{}", full.get_orbit());

    Ok(())
}
