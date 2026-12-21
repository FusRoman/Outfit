//! **Differential correction — outlying observations.**
//!
//! A bad measurement (wrong star match, timing error…) pulls the orbit away
//! from the others. The correction finds such observations from their
//! residual and leaves them out of the fit: an observation whose χ² exceeds
//! a threshold is rejected, and is taken back if its χ² later drops below a
//! second, lower threshold.
//!
//! To see it work, this example spoils one observation of (33803) on
//! purpose, by shifting it 5 arcseconds, then fits the orbit with and
//! without the rejection.
//!
//! Run it with:
//! ```text
//! cargo run --example diffcor_outliers
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::differential_orbit_correction::{ObsSelection, OutlierRejectionConfig};
use outfit::initial_orbit_determination::IODContext;
use outfit::{
    differential_correction_from_elements, DifferentialCorrectionConfig, Gauss, IODMethod,
    JPLEphem, OutfitCache, OutfitError,
};
use photom::observation_dataset::observation::{Observation, ObservationInput};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::{ModelCorrection, ObsErrorModel};
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");

    // Step 1 — Load the observations and set their uncertainties.
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");
    let dataset = dataset
        .with_error_model(ObsErrorModel::FCCT14)
        .apply_model_errors();

    // Step 2 — Spoil one observation.
    //
    // Observations cannot be changed in place: copy them as inputs, shift
    // the right ascension of one, and build a new dataset from them.
    let mut inputs: Vec<ObservationInput> = dataset
        .iter_observations()
        .map(|o| {
            ObservationInput::new(
                *o.id(),
                *o.equ_coord(),
                o.photometry().clone(),
                o.mjd_tt(),
                o.observer_id().copied(),
            )
        })
        .collect();
    inputs.sort_by(|a, b| a.mjd_tt.total_cmp(&b.mjd_tt));
    let spoiled_epoch = inputs[60].mjd_tt;
    inputs[60].equ_coord.ra += (5.0_f64 / 3600.0).to_radians();
    let dataset = ObsDataset::empty()
        .with_error_model(ObsErrorModel::FCCT14)
        .push_observation(inputs)
        .expect("distinct observation ids")
        .0;

    // Step 3 — Cache the observer positions and find a starting orbit.
    let cache = OutfitCache::build(&dataset, &jpl, &ut1, true)?;
    let mut observations: Vec<&Observation> = dataset.iter_observations().collect();
    observations.sort_by(|a, b| a.mjd_tt().total_cmp(&b.mjd_tt()));
    let ctx = IODContext::new(&cache, &jpl);
    let (iod, _) = Gauss::default().estimate_best_orbit(
        &observations,
        &ctx,
        &mut StdRng::seed_from_u64(42),
    )?;
    let start = iod.get_orbit().clone().into_equinoctial()?;

    // Step 4 — Two settings: every observation kept, or outliers rejected.
    //
    // The χ² of an observation sums its squared RA and Dec residuals divided
    // by their uncertainties. An observation is rejected above 25 (about 5σ)
    // and taken back below 9 (about 3σ): these are the default thresholds.
    //
    // By default, the rejection is also skipped when the first fit already
    // has a normalized RMS below 2: one bad observation among 129 hardly
    // moves the RMS, so here the rejection is made to always run.
    let keep_all = DifferentialCorrectionConfig {
        enable_outlier_rejection: false,
        ..DifferentialCorrectionConfig::default()
    };
    let reject = DifferentialCorrectionConfig {
        convergence_before_rejection_threshold: 0.0,
        outlier_rejection_config: OutlierRejectionConfig {
            chi_squared_rejection_threshold: 25.0,
            chi_squared_recovery_threshold: 9.0,
        },
        ..DifferentialCorrectionConfig::default()
    };

    for (name, config) in [("keep all", &keep_all), ("reject", &reject)] {
        let output =
            differential_correction_from_elements(&observations, &start, &cache, &jpl, config)?;
        println!(
            "{name:<8}: normalized RMS {:.3}, a = {:.7} AU",
            output.normalised_rms, output.elements.semi_major_axis
        );

        // Step 5 — List the rejected observations.
        //
        // `final_obs_fit_data` follows the order of `observations`: entry i
        // is the fit data of observation i; `chi` is the square root of its χ².
        for (fit, obs) in output.final_obs_fit_data.iter().zip(&observations) {
            if fit.selection == ObsSelection::Rejected {
                let note = if obs.mjd_tt() == spoiled_epoch {
                    "  ← the spoiled one"
                } else {
                    ""
                };
                println!(
                    "    rejected: MJD {:.5}   χ = {:.1}{note}",
                    obs.mjd_tt(),
                    fit.chi
                );
            }
        }
    }

    Ok(())
}
