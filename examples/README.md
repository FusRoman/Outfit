# Outfit examples

Each example is a short, step-by-step tutorial for one use case. Read the
files in order within a theme: each one builds on the previous ones.

Run an example from the root of the repository (it reads its observations
from `tests/data/`):

```bash
cargo run --example iod_single_object
```

The first run downloads the JPL ephemeris (DE440) and the Earth orientation
data (UT1), then keeps them in a local cache. Examples that time their fits
are best run with `--release`.

## 1. JPL ephemerides — `ephem/`

Load the planetary ephemeris every fit relies on, and query planet positions.

| File | Use case | Command |
|---|---|---|
| [`01_unified.rs`](ephem/01_unified.rs) | The portable entry point: `JPLEphem::new` picks the backend for you. **Start here.** | `cargo run --example ephem_unified` |
| [`02_horizon.rs`](ephem/02_horizon.rs) | Read a legacy JPL Horizons DE binary file. | `cargo run --example ephem_horizon` |
| [`03_naif.rs`](ephem/03_naif.rs) | Read a NAIF SPK kernel with the built-in reader. | `cargo run --example ephem_naif` |
| [`04_anise.rs`](ephem/04_anise.rs) | Read NAIF kernels with ANISE, including the asteroid kernel. | `cargo run --example ephem_anise --no-default-features --features ephem-anise` |

## 2. Initial orbit determination — `iod/`

Find a first orbit from observations alone, with the Gauss method. The API
has three levels; each level is built on the one below and gives the same
results.

**Level 1 — one call** (`FitIOD`): fit a dataset.

| File | Use case | Command |
|---|---|---|
| [`01_single_object.rs`](iod/01_single_object.rs) | Your first orbit: one object from an MPC file. | `cargo run --example iod_single_object` |
| [`02_many_objects.rs`](iod/02_many_objects.rs) | Fit every object of a dataset and handle the failures. | `cargo run --example iod_many_objects` |
| [`03_tune_gauss.rs`](iod/03_tune_gauss.rs) | Tune the Gauss method: fast vs thorough settings. | `cargo run --release --example iod_tune_gauss` |
| [`04_parallel.rs`](iod/04_parallel.rs) | Use every CPU core, with identical results. | `cargo run --release --example iod_parallel --features parallel` |

**Level 2 — prepare once, fit on demand** (`PreparedDataset`).

| File | Use case | Command |
|---|---|---|
| [`05_prepared_stream.rs`](iod/05_prepared_stream.rs) | Stream the results without holding them all; fit one trajectory on demand. | `cargo run --example iod_prepared_stream` |
| [`06_custom_observations.rs`](iod/06_custom_observations.rs) | Fit observations you choose (part of an arc, linked tracklets…). | `cargo run --example iod_custom_observations` |

**Level 3 — building blocks** (`initial_orbit_determination::prelude`).

| File | Use case | Command |
|---|---|---|
| [`07_triplets_and_roots.rs`](iod/07_triplets_and_roots.rs) | Write the Gauss loop by hand and see every root of every triplet. | `cargo run --example iod_triplets_and_roots` |
| [`08_custom_scoring.rs`](iod/08_custom_scoring.rs) | Replace the choice of the best orbit with your own rule. | `cargo run --example iod_custom_scoring` |

## 3. Differential correction — `diffcor/`

Refine an orbit by least squares on every observation, and get its
uncertainty.

| File | Use case | Command |
|---|---|---|
| [`01_fit_lsq.rs`](diffcor/01_fit_lsq.rs) | IOD then correction in one call; read the orbit and its uncertainty. | `cargo run --example diffcor_fit_lsq` |
| [`02_iod_seed.rs`](diffcor/02_iod_seed.rs) | Correct orbits from an IOD you already ran. | `cargo run --example diffcor_iod_seed` |
| [`03_nbody.rs`](diffcor/03_nbody.rs) | Include the planetary perturbations (N-body propagation). | `cargo run --release --example diffcor_nbody` |
| [`04_from_any_orbit.rs`](diffcor/04_from_any_orbit.rs) | Start from any orbit (an older fit, a published orbit) on any observations. | `cargo run --example diffcor_from_any_orbit` |
| [`05_outliers.rs`](diffcor/05_outliers.rs) | Tune the rejection of outlying observations and list them. | `cargo run --example diffcor_outliers` |
