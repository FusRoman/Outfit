//! **IOD, level 1 — use every CPU core.**
//!
//! With the `parallel` feature, `fit_full_iod_parallel` spreads the
//! trajectories of a dataset over the CPU cores (Rayon). It takes the same
//! arguments as `fit_full_iod` and returns the same orbits, bit for bit: each
//! trajectory draws its random numbers from a generator seeded by your seed
//! and its own id, whatever the thread that fits it.
//!
//! Run it with:
//! ```text
//! cargo run --release --example iod_parallel --features parallel
//! ```
//! (`--release` matters: the example compares the time of both fits.)

use std::time::Instant;

use hifitime::ut1::Ut1Provider;
use outfit::{FitIOD, Gauss, JPLEphem, OutfitError};
use photom::io::polars::{ContiguousChoice, FromPolarsArgs};
use photom::observation_dataset::ObsDataset;
use photom::observer::error_model::ObsErrorModel;
use polars::lazy::dsl::{col, lit};
use polars::lazy::frame::LazyFrame;
use rand::{rngs::StdRng, SeedableRng};

fn main() -> Result<(), OutfitError> {
    // Step 1 — Load many trajectories from a Parquet file.
    //
    // Parallelism pays off with many independent trajectories. The file
    // stores RA and Dec in degrees, but photom expects radians, hence the
    // conversion. Rows without trajectory and trajectories with fewer than 3
    // observations, the minimum of the Gauss method, are dropped.
    let to_rad = lit(std::f64::consts::PI / 180.0);
    let lf = LazyFrame::scan_parquet(
        "tests/data/test_data_traj_str.parquet".into(),
        Default::default(),
    )
    .expect("readable Parquet file")
    .with_columns([
        (col("ra") * to_rad.clone()).alias("ra"),
        (col("dec") * to_rad).alias("dec"),
    ])
    .filter(col("traj_id").is_not_null())
    .filter(
        col("traj_id")
            .count()
            .over([col("traj_id")])
            .gt_eq(lit(3u32)),
    );
    let args = FromPolarsArgs {
        error_model: Some(ObsErrorModel::FCCT14),
        do_rechunk: Some(false),
        contiguous_choice: Some(ContiguousChoice::ContiguousTraj),
    };
    let dataset = ObsDataset::from_lazy(lf, args).expect("valid observation table");
    let n_traj = dataset.iter_traj_id().map_or(0, |ids| ids.count());
    println!("{n_traj} trajectories");

    // Step 2 — Load the ephemeris and the Earth orientation data.
    let jpl: JPLEphem = "naif:DE440".try_into()?;
    let ut1 = Ut1Provider::download_from_jpl("latest_eop2.long")
        .expect("failed to download the UT1 data");
    let gauss = Gauss::default();

    // Step 3 — Fit on one core.
    let start = Instant::now();
    let sequential = dataset.clone().fit_full_iod(
        &gauss,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &mut StdRng::seed_from_u64(42),
    )?;
    let t_seq = start.elapsed();

    // Step 4 — Fit on every core: only the name of the call changes.
    let start = Instant::now();
    let parallel = dataset.fit_full_iod_parallel(
        &gauss,
        &jpl,
        &ut1,
        ObsErrorModel::FCCT14,
        &mut StdRng::seed_from_u64(42),
    )?;
    let t_par = start.elapsed();

    println!("sequential: {t_seq:.2?}");
    println!(
        "parallel:   {t_par:.2?}  (×{:.1})",
        t_seq.as_secs_f64() / t_par.as_secs_f64()
    );

    // Step 5 — Check that both runs found the same orbits.
    let same = sequential
        .iter()
        .all(|(traj_id, seq)| match (seq, &parallel[traj_id]) {
            (Ok(a), Ok(b)) => a.orbit_quality() == b.orbit_quality(),
            (Err(_), Err(_)) => true,
            _ => false,
        });
    println!("identical results: {same}");

    Ok(())
}
