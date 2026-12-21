//! Criterion benchmarks of the Gauss IOD, from one triplet to a dataset of
//! linking seeds.
//!
//! Workload: LSST-like linking seeds, i.e. 2 or 3 tracklets (2–3
//! observations of one night each) spanning a few days.
//!
//! Groups
//! ------
//! * `gauss_iod/micro` – the steps of one candidate, on the first triplet of
//!   a 6-observation seed of 2015 AB: triplet selection, Monte Carlo
//!   realizations, Gauss solve, conversion to equinoctial elements, scoring.
//! * `gauss_iod/seed` – `Gauss::estimate_best_orbit` on whole seeds of 2015 AB
//!   (3 tracklets × 2 observations over 2 days, and 2 × 3 over 4 days), with
//!   the default settings and without Monte Carlo realizations.
//! * `gauss_iod/dataset` – only when `OUTFIT_BENCH_SEEDS` names a directory
//!   written by the `make-seeds` tool of the validation campaign
//!   (`observations.parquet`, `seeds.parquet`): `PreparedDataset::new`, then
//!   `fit_iter` (and `par_fit_iter` with the `parallel` feature) on the first
//!   `OUTFIT_BENCH_N_SEEDS` seeds (default 500), true and false seeds mixed.
//!
//! Run with `cargo bench --bench gauss_iod` (add `--features parallel` for
//! the parallel dataset bench). To profile one group with `perf`, see
//! `run_perf_bench.sh`.

use std::hint::black_box;
use std::time::Duration;

use criterion::{criterion_group, criterion_main, BatchSize, Criterion, Throughput};
use hifitime::ut1::Ut1Provider;
use outfit::initial_orbit_determination::prelude::*;
use outfit::JPLEphem;
use photom::io::polars::FromPolarsArgs;
use photom::observation_dataset::{observation::Observation, ObsDataset};
use photom::observer::error_model::ObsErrorModel;
use polars::prelude::*;
use rand::{rngs::SmallRng, SeedableRng};

/// Frozen Earth orientation file of the tests.
const EOP_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/latest_eop2_2026-11-02.long"
);

/// Indices into the time-sorted K09R05F (2015 AB) trajectory:
/// 3 tracklets × 2 observations, 2009-09-15 to 2009-09-17.
const SEED_3X2: [usize; 6] = [0, 1, 4, 5, 11, 12];
/// 2 tracklets × 3 observations, 2015-01-02 and 2015-01-06.
const SEED_2X3: [usize; 6] = [14, 15, 16, 20, 21, 22];

fn ephemeris() -> JPLEphem {
    "horizon:DE440"
        .try_into()
        .expect("failed to load the DE440 ephemeris")
}

fn ut1() -> Ut1Provider {
    Ut1Provider::from_eop_file(EOP_FILE).expect("failed to load the frozen EOP file")
}

fn prepare<'a>(dataset: ObsDataset, jpl: &'a JPLEphem, gauss: &Gauss) -> PreparedDataset<'a> {
    PreparedDataset::new(
        dataset,
        jpl,
        &ut1(),
        ObsErrorModel::FCCT14,
        gauss.preparation(),
        &mut SmallRng::seed_from_u64(42),
    )
    .expect("dataset preparation failed")
}

fn subset<'a>(trajectory: &[&'a Observation], indices: &[usize]) -> Vec<&'a Observation> {
    indices.iter().map(|&i| trajectory[i]).collect()
}

fn bench_micro_and_seed(c: &mut Criterion) {
    let jpl = ephemeris();
    let gauss = Gauss::default();
    let dataset = ObsDataset::from_mpc_80_col("tests/data/2015AB.obs").expect("2015AB.obs");
    let prepared = prepare(dataset, &jpl, &gauss);
    let ctx = prepared.context();
    let trajectory = prepared
        .trajectory(&"K09R05F".into())
        .expect("trajectory K09R05F");
    let seed = subset(&trajectory, &SEED_3X2);

    let params = gauss.params();
    let triplets = generate_triplets(&seed, ctx.cache, &params.triplets).unwrap();
    let triplet = triplets.first().expect("the seed has a triplet").clone();
    let (err_ra, err_dec) = extract_errors(&seed, triplet.idx_obs);
    let solution = gauss
        .solve_triplet(&triplet)
        .expect("Gauss solves the triplet");
    let orbit = solution.get_orbit().clone();
    let equinoctial = orbit
        .to_equinoctial()
        .expect("equinoctial conversion")
        .as_equinoctial()
        .expect("equinoctial elements");

    let mut group = c.benchmark_group("gauss_iod/micro");
    group.bench_function("generate_triplets", |b| {
        b.iter(|| generate_triplets(black_box(&seed), ctx.cache, &params.triplets).unwrap())
    });
    group.bench_function("realizations_20", |b| {
        let mut rng = SmallRng::seed_from_u64(1);
        b.iter_batched(
            || triplet.clone(),
            |t| {
                t.realizations_iter(&err_ra, &err_dec, 20, 1.0, &mut rng)
                    .for_each(|r| {
                        black_box(r);
                    })
            },
            BatchSize::SmallInput,
        )
    });
    group.bench_function("solve_triplet", |b| {
        b.iter(|| gauss.solve_triplet(black_box(&triplet)))
    });
    group.bench_function("to_equinoctial", |b| {
        b.iter(|| black_box(&orbit).to_equinoctial())
    });
    group.bench_function("score_orbit_6obs", |b| {
        b.iter(|| {
            score_orbit(
                black_box(&seed),
                &ctx,
                &triplet,
                &equinoctial,
                &params.rms_window,
                None,
            )
        })
    });
    group.finish();

    let no_noise = Gauss::builder()
        .n_noise_realizations(0)
        .build()
        .expect("valid settings");
    let mut group = c.benchmark_group("gauss_iod/seed");
    for (name, indices) in [("3x2_2d", &SEED_3X2), ("2x3_4d", &SEED_2X3)] {
        let seed = subset(&trajectory, indices);
        for (label, method) in [("default", &gauss), ("no_noise", &no_noise)] {
            group.bench_function(format!("{name}/{label}"), |b| {
                b.iter(|| {
                    let mut rng = SmallRng::seed_from_u64(7);
                    method.estimate_best_orbit(black_box(&seed), &ctx, &mut rng)
                })
            });
        }
    }
    group.finish();
}

/// Columns of a `make-seeds` observation file, in `ObsDataset::from_polars`
/// layout.
const SEED_COLUMNS: [&str; 12] = [
    "id",
    "ra",
    "ra_err",
    "dec",
    "dec_err",
    "magnitude",
    "mag_err",
    "filter",
    "mjd_tt",
    "mpc_code_obs",
    "night_id",
    "traj_id",
];

fn load_seed_dataset(dir: &str, n_seeds: usize) -> ObsDataset {
    let seeds = LazyFrame::scan_parquet(
        format!("{dir}/seeds.parquet").as_str().into(),
        Default::default(),
    )
    .expect("seeds.parquet")
    .select([col("traj_id")])
    .limit(n_seeds as IdxSize)
    .collect()
    .expect("read seeds.parquet");
    let ids = seeds
        .column("traj_id")
        .expect("traj_id")
        .as_materialized_series()
        .clone();
    let observations = LazyFrame::scan_parquet(
        format!("{dir}/observations.parquet").as_str().into(),
        Default::default(),
    )
    .expect("observations.parquet")
    .select(SEED_COLUMNS.map(col))
    .filter(col("traj_id").is_in(lit(ids).implode(), true));
    ObsDataset::from_lazy(observations, FromPolarsArgs::default()).expect("seed dataset")
}

fn bench_dataset(c: &mut Criterion) {
    let Ok(dir) = std::env::var("OUTFIT_BENCH_SEEDS") else {
        eprintln!("gauss_iod/dataset skipped: set OUTFIT_BENCH_SEEDS to a make-seeds directory");
        return;
    };
    let n_seeds: usize = std::env::var("OUTFIT_BENCH_N_SEEDS")
        .ok()
        .and_then(|n| n.parse().ok())
        .unwrap_or(500);
    let jpl = ephemeris();
    let gauss = Gauss::default();
    let dataset = load_seed_dataset(&dir, n_seeds);

    let mut group = c.benchmark_group("gauss_iod/dataset");
    group.sample_size(10);
    group.measurement_time(Duration::from_secs(20));
    group.throughput(Throughput::Elements(n_seeds as u64));
    group.bench_function("prepare", |b| {
        b.iter_batched(
            || dataset.clone(),
            |d| prepare(d, &jpl, &gauss),
            BatchSize::LargeInput,
        )
    });
    let prepared = prepare(dataset, &jpl, &gauss);
    group.bench_function("fit_iter", |b| {
        b.iter(|| {
            prepared
                .fit_iter(&gauss)
                .expect("trajectory index")
                .for_each(|r| {
                    let _ = black_box(r);
                })
        })
    });
    #[cfg(feature = "parallel")]
    group.bench_function("par_fit_iter", |b| {
        use rayon::iter::ParallelIterator;
        b.iter(|| {
            prepared
                .par_fit_iter(&gauss)
                .expect("trajectory index")
                .for_each(|r| {
                    let _ = black_box(r);
                })
        })
    });
    group.finish();
}

criterion_group!(benches, bench_micro_and_seed, bench_dataset);
criterion_main!(benches);
