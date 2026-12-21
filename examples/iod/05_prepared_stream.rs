//! **IOD, level 2 — prepare once, fit on demand.**
//!
//! Before any fit, a dataset is prepared: error model applied, uncertainties
//! corrected, observer positions computed and cached. `fit_full_iod` does it
//! at every call and returns every orbit at once, in a map.
//!
//! `PreparedDataset` keeps that preparation, so that you can:
//! * stream the results one trajectory at a time, without holding them all
//!   in memory (`fit_iter`), for example to write them to a database as they
//!   come;
//! * fit one trajectory when you need it (`fit`), as many times as you want,
//!   without preparing the dataset again.
//!
//! Results are the same as `fit_full_iod` with the same seed.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_prepared_stream
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{Gauss, IODMethod, JPLEphem, OutfitError, PreparedDataset};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load the observations, the ephemeris and the UT1 data.
    let files = [
        "tests/data/33803.obs",
        "tests/data/8467.obs",
        "tests/data/2015AB.obs",
        "tests/data/K25D50B.obs",
    ];
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&files);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");

    // Step 2 — Prepare the dataset once.
    //
    // `gauss.preparation()` holds the settings of the preparation that belong
    // to the method. The random generator is used once, to draw the seed every
    // trajectory derives its own generator from.
    let gauss = Gauss::default();
    let prepared = PreparedDataset::new(
        dataset,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        gauss.preparation(),
        &mut StdRng::seed_from_u64(42),
    )?;

    // Step 3 — Stream the results.
    //
    // Each trajectory is fitted when the loop asks for it; nothing is kept
    // after the loop body. A failed trajectory is an `Err` item, and the loop
    // goes on.
    for (traj_id, result) in prepared.fit_iter(&gauss)? {
        match result {
            Ok(orbit) => println!("{traj_id}: RMS = {:.3}", orbit.orbit_quality()),
            Err(error) => println!("{traj_id}: failed, {error}"),
        }
    }

    // Step 4 — Fit one trajectory on demand.
    //
    // The orbit is the same as the one streamed above: the generator of a
    // trajectory depends only on the base seed and on its id.
    let orbit = prepared.fit("K09R05F", &gauss)?;
    println!("\n2015 AB on demand:\n{}", orbit.orbital_elements());

    Ok(())
}
