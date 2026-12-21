//! **Differential correction — a precise orbit in one call.**
//!
//! The Gauss method (IOD) builds an orbit from three observations. The
//! differential correction refines an orbit by least squares on *every*
//! observation, and gives its uncertainty. `fit_lsq` does both: it runs the
//! IOD of each trajectory, then corrects the orbit it found.
//!
//! Run it with:
//! ```text
//! cargo run --example diffcor_fit_lsq
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{DifferentialCorrectionConfig, FitLSQ, Gauss, JPLEphem, OrbitalElements, OutfitError};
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

    // Step 2 — Choose the IOD method and the correction settings.
    //
    // The default correction uses two-body propagation and rejects outlying
    // observations; see `03_nbody.rs` and `05_outliers.rs` to change that.
    let gauss = Gauss::default();
    let config = DifferentialCorrectionConfig::default();

    // Step 3 — Fit every trajectory.
    //
    // `None`: no starting orbit is given, so each trajectory starts from its
    // Gauss orbit (see `02_iod_seed.rs` to give your own).
    let mut rng = StdRng::seed_from_u64(42);
    let results = dataset.fit_lsq(
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &gauss,
        &config,
        None,
        &mut rng,
    )?;

    // Step 4 — Read the orbit and its uncertainty.
    //
    // The quality is now the normalized RMS of the fit: ≈ 1 means the
    // residuals match the observation uncertainties. The 1-σ uncertainties
    // come from the covariance of the fit; converting to Keplerian elements
    // propagates them.
    let fit = results[&TrajId::Int(33803)]
        .as_ref()
        .expect("the correction converges for (33803)");
    println!("normalized RMS: {:.3}", fit.orbit_quality());
    let keplerian = fit.orbital_elements().to_keplerian()?;
    if let OrbitalElements::Keplerian {
        elements,
        uncertainty: Some(sigma),
        ..
    } = &keplerian
    {
        println!(
            "a = {:.6} ± {:.1e} AU",
            elements.semi_major_axis, sigma.semi_major_axis
        );
        println!(
            "e = {:.6} ± {:.1e}",
            elements.eccentricity, sigma.eccentricity
        );
        println!(
            "i = {:.4} ± {:.1e} deg",
            elements.inclination.to_degrees(),
            sigma.inclination.to_degrees()
        );
    }

    Ok(())
}
