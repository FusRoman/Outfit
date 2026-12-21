//! **IOD, level 3 — your own choice of the best orbit.**
//!
//! The Gauss method keeps the candidate orbit with the lowest RMS residual,
//! whatever its shape. Your own rule can replace that choice. This example
//! keeps only bound orbits (e < 1) — a rule suited to a main-belt survey —
//! and scores them with the same `score_orbit` function as the method, then
//! compares the result with the built-in search.
//!
//! The loop is the one of `07_triplets_and_roots.rs`, with a score added.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_custom_scoring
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
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/8467.obs"]);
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
    let observations = prepared.trajectory(&TrajId::Int(8467))?;
    let ctx = prepared.context();
    let params = gauss.params();

    // Step 2 — Go through every root of every noisy copy of every triplet.
    let mut best: Option<(f64, GaussResult)> = None;
    for triplet in generate_triplets(&observations, ctx.cache, &params.triplets)? {
        let (err_ra, err_dec) = extract_errors(&observations, triplet.idx_obs);
        let mc = &params.monte_carlo;
        let copies = triplet.realizations_iter(
            &err_ra,
            &err_dec,
            mc.n_noise_realizations,
            mc.noise_scale,
            &mut rng,
        );
        for copy in copies {
            // A copy without admissible root is skipped.
            let Ok(roots) = gauss.solve_all(&copy) else {
                continue;
            };
            for root in roots {
                // Step 3 — Your rule: drop the unbound orbits.
                let elements = root.get_orbit().to_equinoctial()?;
                let equinoctial = elements.as_equinoctial_ref().expect("equinoctial elements");
                let ecc = equinoctial
                    .eccentricity_sin_lon
                    .hypot(equinoctial.eccentricity_cos_lon);
                if ecc >= 1.0 {
                    continue;
                }

                // Step 4 — Score the orbit.
                //
                // RMS of the normalized residuals over the observations around
                // the triplet (window set by `params.rms_window`). `None`: no
                // early stop, every observation of the window is used.
                let rms = score_orbit(
                    &observations,
                    &ctx,
                    &copy,
                    equinoctial,
                    &params.rms_window,
                    None,
                )?;
                if best.as_ref().is_none_or(|(best_rms, _)| rms < *best_rms) {
                    best = Some((rms, root));
                }
            }
        }
    }

    // Step 5 — Compare with the built-in search.
    //
    // `estimate_best_orbit` runs the same loop, keeps any shape of orbit, and
    // stops trying the noisy copies once a measured triplet scores below
    // `skip_noise_below_rms`.
    let (best_rms, best_orbit) = best.ok_or(OutfitError::GaussNoRootsFound)?;
    println!(
        "Best bound orbit (RMS = {best_rms:.3}):\n{}",
        best_orbit.get_orbit()
    );
    let (builtin, builtin_rms) = gauss.estimate_best_orbit(&observations, &ctx, &mut rng)?;
    println!(
        "\nBuilt-in choice (RMS = {builtin_rms:.3}):\n{}",
        builtin.get_orbit()
    );

    Ok(())
}
