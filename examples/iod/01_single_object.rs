//! **IOD, level 1 — your first orbit.**
//!
//! The shortest path from a file of astrometric observations to an orbit:
//! load one object, run the Gauss method with its default settings, print
//! the orbit. Start here.
//!
//! Run it with:
//! ```text
//! cargo run --example iod_single_object
//! ```

use hifitime::ut1::Ut1Provider;
use outfit::{FitIOD, Gauss, JPLEphem, OutfitError};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use photom::TrajId;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load the observations of one object.
    //
    // An MPC 80-column file holds, per line, the epoch, RA, Dec and observatory
    // code of one measurement. Every object of the file becomes one
    // trajectory of the dataset, identified by its MPC designation: here the
    // asteroid (33803).
    let (dataset, errors) = ObsDataset::from_mpc_80_col_files(&["tests/data/33803.obs"]);
    assert!(errors.is_empty(), "unreadable lines: {errors:?}");

    // Step 2 — Load the planetary ephemeris and the Earth orientation data.
    //
    // The ephemeris gives the position of the Earth; the UT1 data give its
    // rotation. Together they place each observatory in space at the epoch of
    // each observation. Both files are downloaded on first use, then cached.
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");

    // Step 3 — Run the Gauss method on the trajectory.
    //
    // `Gauss::default()` is a good start for most objects. The error model
    // gives each observation its astrometric uncertainty (FCCT14: the
    // per-observatory model of Farnocchia et al. 2015). The random generator
    // drives the Monte Carlo noise of the method: a fixed seed gives the same
    // orbit at every run.
    let gauss = Gauss::default();
    let mut rng = StdRng::seed_from_u64(42);
    let result = dataset.fit_iod(
        TrajId::Int(33803),
        &gauss,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &mut rng,
    )?;

    // Step 4 — Read the result.
    //
    // `orbit_quality` is the RMS of the residuals divided by the
    // uncertainties: around 1 means the orbit fits the observations as well as
    // their uncertainties allow. A Gauss orbit is built from three
    // observations only, so over a long arc (5 months here) it is often far
    // from 1; the differential correction (`diffcor` examples) refines it.
    println!("Orbit of (33803):\n{}", result.orbital_elements());
    println!("RMS of normalized residuals: {:.3}", result.orbit_quality());

    Ok(())
}
