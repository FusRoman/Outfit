//! **IOD, level 1 — tune the Gauss method.**
//!
//! `Gauss::default()` suits most objects. When it does not (a short arc, a
//! noisy object, a tight time budget), `Gauss::builder()` changes any
//! setting; `build()` checks them all. This example builds a fast and a
//! thorough setting, and compares them with the default on the same object.
//!
//! Run it with:
//! ```text
//! cargo run --release --example iod_tune_gauss
//! ```
//! (`--release` matters: the example measures the time of each fit.)

use std::time::Instant;

use hifitime::ut1::Ut1Provider;
use outfit::{FitIOD, Gauss, JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load one object and the ephemeris.
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");

    // Step 2 — A fast setting.
    //
    // Gauss solves triplets of observations. Fewer triplets and no noisy
    // copies of them make the fit much faster, at the risk of missing the
    // best orbit on difficult objects.
    let fast = Gauss::builder()
        .max_triplets(3) // keep the 3 best-spaced triplets (default: 10)
        .n_noise_realizations(0) // solve each triplet only as measured (default: 20)
        .build()?;

    // Step 3 — A thorough setting.
    //
    // More triplets, drawn from more observations, each solved with more
    // noisy copies. `skip_noise_below_rms(0.0)` tries the noisy copies even
    // when a measured triplet already gives a good orbit.
    let thorough = Gauss::builder()
        .max_obs_for_triplets(200) // downsample the arc above 200 observations (default: 100)
        .max_triplets(30)
        .n_noise_realizations(50)
        .noise_scale(1.1) // noise drawn at 1.1 × the astrometric uncertainties
        .skip_noise_below_rms(0.0)
        .build()?;

    // `{:#}` prints every setting, grouped by section, with a comment.
    println!("Thorough setting:\n{:#}", thorough.params());

    // Step 4 — Fit the same object with the three settings.
    //
    // `fit_iod` consumes the dataset, hence the clones.
    for (name, gauss) in [
        ("fast", &fast),
        ("default", &Gauss::default()),
        ("thorough", &thorough),
    ] {
        let start = Instant::now();
        let result = dataset.clone().fit_iod(
            33803u32,
            gauss,
            &jpl,
            &ut1,
            ObsErrorModel::FCCT14,
            &mut StdRng::seed_from_u64(42),
        )?;
        println!(
            "{name:<9} RMS = {:.3}   in {:.2?}",
            result.orbit_quality(),
            start.elapsed()
        );
    }

    Ok(())
}
