<p align="center">
  <img src="https://raw.githubusercontent.com/FusRoman/Outfit/main/outfit_logo.jpeg" alt="Outfit Logo" width="160"/>
</p>

<div align="center">
<h1>Outfit</h1>

A fast, safe Rust library to compute the **orbits of asteroids and comets** from telescope observations.
</div>

<p align="center">
  <a href="https://crates.io/crates/outfit">
    <img src="https://img.shields.io/crates/v/outfit.svg" alt="Crates.io"/>
  </a>
  <a href="https://docs.rs/outfit">
    <img src="https://docs.rs/outfit/badge.svg" alt="Docs.rs"/>
  </a>
  <a href="LICENSE">
    <img src="https://img.shields.io/badge/license-CeCILL--C-blue.svg" alt="License: CeCILL-C"/>
  </a>
  <a href="https://github.com/FusRoman/Outfit/actions">
    <img src="https://github.com/FusRoman/Outfit/actions/workflows/ci.yml/badge.svg" alt="CI"/>
  </a>
  <a href="https://codecov.io/gh/FusRoman/Outfit">
    <img src="https://codecov.io/gh/FusRoman/Outfit/branch/main/graph/badge.svg" alt="codecov"/>
  </a>
  <a href="https://www.rust-lang.org/">
    <img src="https://img.shields.io/badge/MSRV-1.94%2B-orange" alt="MSRV"/>
  </a>
</p>

---

## Table of Contents

- [What Outfit does](#what-outfit-does)
- [What you can build with it](#what-you-can-build-with-it)
- [Getting started](#getting-started)
- [Examples](#examples)
- [Capabilities](#capabilities)
- [Cargo feature flags](#cargo-feature-flags)
- [Performance and reproducibility](#performance-and-reproducibility)
- [Documentation](#documentation)
- [Roadmap](#roadmap)
- [License](#license)
- [Acknowledgements](#acknowledgements)

---

## What Outfit does

You give Outfit the positions of a moving object on the sky (right ascension,
declination, time and observatory of each measurement). Outfit gives you its
orbit around the Sun, how well that orbit fits the observations, and where the
object will be seen next.

It works in three steps, each usable on its own:

1. **Initial orbit determination (IOD).** From the observations alone, with no
   prior knowledge of the object, the Gauss method finds a first orbit from
   triplets of observations.
2. **Differential correction.** A least-squares fit refines an orbit on *every*
   observation, rejects outlying measurements, and gives the uncertainty of the
   orbit (covariance matrix).
3. **Ephemeris generation.** From any orbit, Outfit predicts where the object
   appears on the sky for one or several observatories, with its distance,
   phase angle, solar elongation and apparent motion.

Underneath, Outfit reads the JPL planetary ephemerides (DE440 and others),
handles reference frames, time scales and light-time corrections, and
propagates orbits with either a fast two-body model or an N-body integrator
that includes the planets and, optionally, the most massive main-belt
asteroids.

Observations are loaded with the companion crate
[**photom**](https://crates.io/crates/photom), which reads MPC 80-column files,
ADES XML, Parquet tables and LSST alerts.

---

## What you can build with it

- **Survey pipelines.** Compute an orbit for every object detected in a night
  of a survey (LSST, ZTF…), using every CPU core. On a 16-thread desktop
  machine, Outfit fits the initial orbits of about 8 000 trajectories in under
  half a second.
- **Linking systems.** Check whether tracklets seen on different nights belong
  to the same object: fit an orbit on the observations you put together, and
  keep the combinations that fit.
- **Orbit updates.** When new observations of a known object arrive, refine its
  orbit from the previous one instead of starting from scratch.
- **Follow-up planning.** Predict where and when an object will be visible from
  your observatory, with the observing geometry (phase angle, elongation), to
  schedule the next observations.
- **Quality control.** Find the measurements that do not agree with the orbit
  of their object (wrong star match, timing error) from their residuals.
- **Research on orbit determination.** Inspect every root of the Gauss method,
  replace its scoring with your own rule, or plug in a new IOD method: all the
  building blocks are public.

---

## Getting started

Add Outfit and photom to your `Cargo.toml`, with the photom features for the
file formats you read:

```toml
[dependencies]
outfit = "6.0"
photom = { version = "1.0", features = ["mpc_80_col"] }  # also: "ades", "polars"
```

The first run downloads the JPL ephemeris file and the Earth orientation data,
then keeps them in a local cache.

Then follow the examples below, starting with
[`iod/01_single_object.rs`](examples/iod/01_single_object.rs): it goes from an
MPC observation file to an orbit in a few lines.

---

## Examples

The [`examples/`](examples/README.md) folder holds short step-by-step tutorials,
one use case per file. Run them from the root of the repository, for example:

```bash
cargo run --example iod_single_object
```

| Theme | You will learn to… |
|---|---|
| [JPL ephemerides](examples/README.md#1-jpl-ephemerides--ephem) | load DE440 with the default backend, or choose the backend yourself |
| [Initial orbit determination](examples/README.md#2-initial-orbit-determination--iod) | fit one object or a whole dataset, tune the Gauss method, use every core, stream results, fit the observations you choose, write your own Gauss loop and scoring |
| [Differential correction](examples/README.md#3-differential-correction--diffcor) | refine orbits and read their uncertainty, add planetary perturbations, start from any orbit, reject outlying observations |

---

## Capabilities

### Initial orbit determination

- **Gauss method** on observation triplets, with the light-time corrected
  iterative refinement of OrbFit.
- Triplets chosen for their spacing; each one solved as measured and, when
  needed, with Monte Carlo noisy copies to cope with astrometric noise.
- Candidate orbits filtered on eccentricity and perihelion, then ranked by the
  RMS of their residuals over the arc.
- **Three levels of API**, all giving the same results:
  - *one call* on a dataset (`fit_iod`, `fit_full_iod`, `fit_full_iod_parallel`);
  - *prepare once, fit on demand* (`PreparedDataset`), to stream results or fit
    hand-picked observations;
  - *building blocks* (triplets, every Gauss root, scoring), to write your own
    algorithm.
- Methods plug in through the `IODMethod` trait: a new method, yours included,
  works with every entry point.

### Differential correction

- Weighted least squares on all observations, started from an IOD orbit or from
  **any orbit** you provide.
- Step control and a **Levenberg–Marquardt fallback** for short arcs of a few
  nights, where a plain Newton step overshoots.
- **Outlier rejection** by the χ² of each observation, with recovery of
  observations that come back in agreement.
- **Covariance** of the orbit, propagated to Keplerian, equinoctial or cometary
  elements when you convert them.
- A **run status** (converged, stagnated, iteration limit…) so that you know
  how far to trust each orbit.
- **Two-body or N-body** propagation: the Sun, the planets and, with the ANISE
  backend, up to 300 numbered main-belt asteroids as perturbers.
- Observations of one object may come from several datasets (for example one
  per night), sharing one observer cache.

### Ephemeris generation

- Apparent RA/Dec and distances, phase angle, solar elongation, radial velocity
  and apparent angular rates, from any orbit.
- Several observatories in one request; one epoch, a regular grid, or a list of
  epochs for each.
- An epoch that fails is reported on its own without stopping the batch.

### Orbits, frames and ephemerides

- Keplerian, equinoctial and cometary elements, with conversions between them.
- Precession, nutation (IAU 1980), aberration, light-time correction,
  ecliptic ↔ equatorial frames, time scales.
- JPL planetary ephemerides in the legacy Horizons format or as NAIF SPK
  kernels, read by the built-in reader or by [ANISE](https://crates.io/crates/anise).

---

## Cargo feature flags

| Feature | Default | Description |
|---|---|---|
| `ephem-builtin` | ✅ | Built-in reader of the JPL ephemerides, for legacy Horizons files (`horizon:DE440`) and NAIF SPK kernels (`naif:DE440`). |
| `ephem-anise` | | [ANISE](https://crates.io/crates/anise) reader, validated against the NAIF SPICE toolkit. Reads NAIF kernels only (`naif:DE440`), and can also load the main-belt asteroid kernel. |
| `parallel` | | Use every CPU core for batch fits and ephemerides (Rayon). |
| `serde` | | Serialize and deserialize the configuration types. |

At least one `ephem-*` backend must be enabled. With both, the ANISE backend is
used by default.

```toml
# ANISE backend instead of the built-in reader
outfit = { version = "6.0", default-features = false, features = ["ephem-anise"] }
```

---

## Performance and reproducibility

- **Same seed, same orbit**: every random draw comes from the generator you
  pass in. Each trajectory derives its own generator from that seed and its
  id, so results do not depend on the order of the trajectories or on the
  number of threads.
- Build with `--release` for production: the debug build is much slower.
- Observer positions are computed once per dataset and cached; the ephemeris
  files are downloaded once and kept on disk.
- For large batches, enable `parallel` (×8.5 on the IOD of about 8 000
  trajectories in the `iod_parallel` example).

---

## Documentation

- [Examples](examples/README.md): step-by-step tutorials, one use case per file.
- [API documentation](https://docs.rs/outfit) on docs.rs, with the details of
  each method, its parameters and its defaults, including the ephemeris
  generation and the main-belt asteroid perturbers.
- [CHANGELOG](CHANGELOG.md): what changed in each release, and how to migrate.

To build the API documentation locally (the formulas need the KaTeX header):

```bash
RUSTDOCFLAGS="--html-in-header $(pwd)/katex-header.html" cargo doc --no-deps --all-features
```

---

## Roadmap

- **More IOD methods**, such as the Väisälä method for very short arcs, through
  the `IODMethod` trait.

See the issue tracker for details and discussion.

---

## License

This project is licensed under the **CeCILL-C** Free Software License Agreement. See the `LICENSE` file.

---

## Acknowledgements

- The **OrbFit** project and its authors for foundational algorithms and references.
- The maintainers of **JPL** ephemerides and the broader open-source ecosystem (linear algebra, I/O, benchmarking crates) that Outfit builds upon.

## AI Disclosure

D3 — [daliascale.org](https://daliascale.org)

D3: Human and AI act as creative partners. AI shapes ideas or output in meaningful ways, but humans retain authorial control.
