//! **IOD, level 3 — every Gauss root of every triplet.**
//!
//! The Gauss method works on triplets of observations. For each triplet it
//! solves a polynomial of degree 8, which can have several admissible roots,
//! hence several orbits. The fit functions keep the single best one; the
//! building blocks used below let you see them all, for example to study an
//! ambiguous object or to feed your own selection.
//!
//! The loop below is the core of the method, written out by hand:
//! choose the triplets → add noise to each → solve each copy.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_triplets_and_roots
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::initial_orbit_determination::prelude::*;
use outfit::{JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use photom::TrajId;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load and prepare the dataset, get one trajectory.
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/2015AB.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let gauss = Gauss::default();
    let mut rng = StdRng::seed_from_u64(42);
    let prepared = PreparedDataset::new(
        dataset,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        gauss.preparation(),
        &mut rng,
    )?;
    let observations = prepared.trajectory(&TrajId::from("K09R05F"))?;

    // Step 2 — Choose the triplets.
    //
    // `generate_triplets` ranks the triplets by how evenly their observations
    // are spaced, best first, and keeps `max_triplets` of them. The cache
    // gives the position of the observer at each epoch.
    let params = gauss.params();
    let triplets = generate_triplets(&observations, prepared.cache(), &params.triplets)?;
    println!("{} triplets selected", triplets.len());

    // Step 3 — Solve the 3 best triplets.
    for triplet in triplets.into_iter().take(3) {
        println!("\nTriplet of observations {:?}", triplet.idx_obs.as_slice());

        // Step 3a — Add noise.
        //
        // `realizations_iter` yields the triplet as measured, then noisy
        // copies drawn from the astrometric uncertainties of its three
        // observations. Solving the copies finds orbits the measured triplet
        // can miss when its observations are noisy.
        let (err_ra, err_dec) = extract_errors(&observations, triplet.idx_obs);
        let copies = triplet.realizations_iter(&err_ra, &err_dec, 2, 1.0, &mut rng);

        // Step 3b — Solve each copy and print every admissible root.
        //
        // A copy can have no admissible root (the error says why).
        for (i, copy) in copies.enumerate() {
            let label = if i == 0 {
                "measured".to_string()
            } else {
                format!("noisy #{i}")
            };
            match gauss.solve_all(&copy) {
                Ok(roots) => {
                    println!("  {label}: {} root(s)", roots.len());
                    for root in &roots {
                        let kep = root.get_orbit().to_keplerian()?;
                        let kep = kep.as_keplerian_ref().expect("Keplerian elements");
                        println!(
                            "    a = {:7.3} AU   e = {:.3}   i = {:5.2}°",
                            kep.semi_major_axis,
                            kep.eccentricity,
                            kep.inclination.to_degrees()
                        );
                    }
                }
                Err(error) => println!("  {label}: no root, {error}"),
            }
        }
    }

    Ok(())
}
