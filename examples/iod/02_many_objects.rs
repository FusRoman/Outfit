//! **IOD, level 1 — many objects at once.**
//!
//! A dataset usually holds many objects. `fit_full_iod` fits every
//! trajectory of the dataset in one call and returns one result per
//! trajectory. A failure (too few observations, no admissible orbit…) is kept
//! for its own trajectory and never stops the others.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_many_objects
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{FitIOD, Gauss, JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load several objects into one dataset.
    //
    // Each object becomes one trajectory: two numbered asteroids, 2015 AB
    // (packed designation K09R05F) and 2025 DB50 (K25D50B).
    let files = [
        "tests/data/33803.obs",
        "tests/data/8467.obs",
        "tests/data/2015AB.obs",
        "tests/data/K25D50B.obs",
    ];
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&files);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");

    // Step 2 — Load the ephemeris and the Earth orientation data.
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");

    // Step 3 — Fit every trajectory.
    //
    // The outer `?` only catches errors that concern the whole dataset (for
    // example an observatory code unknown to the error model). Per-object
    // failures are inside the returned map.
    let gauss = Gauss::default();
    let mut rng = StdRng::seed_from_u64(42);
    let results = dataset.fit_full_iod(&gauss, &jpl, &ut1, ObsErrorModel::FCCT14, &mut rng)?;

    // Step 4 — Go through the results, one per trajectory.
    //
    // The map is keyed by trajectory id; its order is not meaningful.
    // Keplerian elements are easier to read than the equinoctial elements
    // Gauss returns; the conversion fails only for a parabolic orbit.
    for (traj_id, result) in &results {
        let name = traj_id.to_string();
        match result {
            Ok(orbit) => {
                let elements = orbit.orbital_elements().to_keplerian()?;
                let kep = elements.as_keplerian_ref().expect("Keplerian elements");
                println!(
                    "{name:<8} a = {:6.3} AU   e = {:.3}   i = {:5.2}°   RMS = {:.3}",
                    kep.semi_major_axis,
                    kep.eccentricity,
                    kep.inclination.to_degrees(),
                    orbit.orbit_quality()
                );
            }
            // Every `OutfitError` has a readable message.
            Err(error) => println!("{name:<8} failed: {error}"),
        }
    }

    Ok(())
}
