# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [6.0.0] - 2026-12-21

### Breaking

- **`OutfitCache` is keyed by observer and epoch, no longer by dataset index**
  - The observer states were stored by `ObsIndex`, the rank of an
    observation in **one** `ObsDataset`. An orbit could only be fitted on
    observations of the dataset the cache was built from: observations of
    several datasets (one dataset per night of a survey stream) had to be
    copied into a new dataset, and a new cache built, for every fit; and two
    datasets' indices collided.
  - The cache now holds one entry per `ObserverEpoch` (an observer at an
    epoch), shared by every observation of that observer at that epoch,
    whatever its dataset. `OutfitCache::new` makes an empty cache,
    `OutfitCache::insert_dataset` adds a dataset (only the missing observer
    epochs are computed; on error the cache is unchanged),
    `OutfitCache::retain_epochs` drops epochs from a long-lived cache.
    `OutfitCache::build` keeps its signature (`new` + `insert_dataset`).
  - The accessors take the observation and return a `Result`:
    `centric(obs)`, `geocentric_position(obs)`, `geocentric_velocity(obs)`
    (now `Result<Option<&_>>`), `helio_position(obs)`, `fixed(observer_id)`.
    New errors `OutfitError::ObservationNotCached { observer, mjd_tt }` (the
    observation's dataset was not inserted), `OutfitError::UnknownObserver`
    and `OutfitError::ConflictingObserver` (two datasets define one custom
    observer id at different positions).
  - All the observations of one exposure share an entry: the observer
    states are computed once per exposure instead of once per observation.
  - `generate_triplets` returns `Result<Vec<ObsTriplet>, OutfitError>` (a
    selected observation may be missing from the cache).
  - `OutfitCache` and `ObserverEpoch` are re-exported at the crate root.
    `build_centric_observer_cache` is replaced by `compute_centric_entries`
    (one entry per `ObserverEpoch`); `CentricObserverCache` is a map.
  - Numerical results are bit-for-bit identical.
  - Migration:

    | Before | After |
    |---|---|
    | `cache.get_helio_position(obs.index())` | `cache.helio_position(obs)?` |
    | `cache.get_observer_geocentric_position(obs.index())` | `cache.geocentric_position(obs)?` |
    | `cache.get_observer_geocentric_velocity(obs.index())` | `cache.geocentric_velocity(obs)?` |
    | `cache.get_centric(obs.index())` | `cache.centric(obs)?` |
    | `cache.get_fixed(id)`, `cache.get_observer_fixed_cache(id)` | `cache.fixed(id)` |
    | `generate_triplets(…)` | `generate_triplets(…)?` |
    | one dataset and one cache per fit on several datasets | `cache.insert_dataset(&each_dataset, …)?` once, then fit the observations directly |

- **The differential correction takes borrowed observations**
  - `differential_correction`, `run_differential_correction`,
    `single_iteration` take `&[&Observation]` instead of `&[Observation]`,
    like the IOD entry points: the observations stay in their datasets, and
    `FitLSQ` no longer clones each trajectory before the correction.
  - Migration: pass `&observations.iter().collect::<Vec<_>>()` for an owned
    `Vec<Observation>`, or the `Vec<&Observation>` of
    `PreparedDataset::trajectory` directly.

- **IOD module restructured around an `IODMethod` trait; Gauss is now one
  method among others**
  - New trait `initial_orbit_determination::IODMethod`, implemented by the
    new `Gauss` struct. `FitIOD`, `FitLSQ`, `differential_correction` and the
    new `PreparedDataset` accept any `M: IODMethod`, including methods
    defined outside the crate.
  - `IODParams` is removed. Its settings are split into shared sections
    (`common::params::{DatasetPreparation, TripletSelection, MonteCarlo,
    RmsWindow, OrbitFilter}`) and `gauss::GaussSolverParams`, composed in
    `gauss::GaussParams`. Defaults and validation rules are unchanged.
  - New modules: `initial_orbit_determination::{gauss, common, method,
    prepared, api, prelude}`. Removed paths: `gauss_result` (now
    `gauss::GaussResult`), `triplet_generation` (now `common::triplets`),
    `obs_dataset_api` (now `api`).
  - `FitOrbitResult` is `#[non_exhaustive]`: future IOD methods add
    variants; `match` needs a wildcard arm.
  - `generate_triplets` returns `ObsTriplet` values (data only); the noise
    realizations (`realizations_iter`, `generate_noisy_realizations`) moved
    from `GaussObs` to `ObsTriplet`.
  - `GaussObs` is removed, and the solver steps it exposed (`gauss_prelim`,
    `coeff_eight_poly`, `solve_8poly`, `accept_root`, `gibbs_correction`,
    `pos_and_vel_correction`, …) are now internal. To solve one triplet, build
    an `ObsTriplet` (`ObsTriplet::new`) and call `Gauss::solve_all` (every
    admissible solution) or `TripletIODMethod::solve_triplet` (the selected
    one).
  - Numerical results are bit-for-bit identical to the previous version.
  - Migration:

    | Before | After |
    |---|---|
    | `IODParams::builder()…build()?` | `Gauss::builder()…build()?` (same setters) |
    | `IODParams::default()` | `Gauss::default()` |
    | `params.max_triplets` | `gauss.params().triplets.max_triplets` (see the sections) |
    | `params.gap_max` | `gauss.params().preparation.gap_max` |
    | `ds.fit_iod(traj, &jpl, &ut1, &params, model, rng)` | `ds.fit_iod(traj, &gauss, &jpl, &ut1, model, rng)` |
    | `ds.fit_full_iod(&jpl, &ut1, &params, model, rng)` | `ds.fit_full_iod(&gauss, &jpl, &ut1, model, rng)` |
    | `ds.fit_full_iod_parallel(&jpl, &ut1, &params, model, rng)` | `ds.fit_full_iod_parallel(&gauss, &jpl, &ut1, model, rng)` |
    | `ds.fit_lsq(&jpl, &ut1, model, &params, …)` | `ds.fit_lsq(&jpl, &ut1, model, &gauss, …)` |
    | `GaussObs::with_observer_position(idx, ra, dec, t, pos).prelim_orbit(&params)` | `gauss.solve_triplet(&ObsTriplet::new(idx, ra, dec, t, pos))` |
    | `gauss_obs.prelim_orbit_all(&params)` | `gauss.solve_all(&triplet)` |

- **`UniversalPropagResult.psy` renamed to `universal_anomaly`**
  - Same value (the universal anomaly ψ, in AU^½), now under the name used by
    `UniversalKeplerSolution`. Migration: replace `result.psy` with
    `result.universal_anomaly`.
  - `UniversalPropagResult`, `UniversalPropagStmResult` and
    `UniversalPropagPositionPartialsResult` now derive `Clone`, `Copy` and
    `PartialEq`.
- **`velocity_correction` and `velocity_correction_with_guess` return a
  `VelocityCorrection` struct**
  - Fields: `velocity`, `f`, `g`, `universal_anomaly`. Both functions return
    it; previously they returned the tuples `(v, f, g)` and `(v, f, g, ψ)`.
  - Migration: `let (v, f, g, psi) = velocity_correction_with_guess(...)?;`
    becomes `let c = velocity_correction_with_guess(...)?;`, then use
    `c.velocity`, `c.f`, `c.g` and `c.universal_anomaly`.
  - The warm-start argument of `velocity_correction_with_guess` is renamed
    `psi_guess` (it was `chi_guess`); positional calls are unaffected.

- **A failed differential correction is reported as an error**
  - `differential_correction` used to return the starting IOD orbit, as
    `Ok(FitOrbitResult::IODGauss(…))`, when the correction failed
    (divergence, bizarre orbit, singular normal matrix…): a failure looked
    like a success, with the IOD orbit and no covariance. It now returns the
    error of `run_differential_correction`.
  - `FitLSQ::fit_lsq` therefore stores `Err(…)` for such a trajectory
    instead of its IOD orbit; a successful entry is always a
    `FitOrbitResult::DifferentialCorrection`.
  - Migration: a caller that wants the IOD orbit as a fallback keeps it
    (`FitIOD`, `PreparedDataset::fit`) and uses it when the correction
    returns `Err`.
- **`DifferentialCorrectionOutput` has new `status` and `method` fields**
  (see *Added*); a struct literal of this type must set them.
- **`DifferentialCorrectionConfig` has a new `levenberg_marquardt` field**
  (see *Added*). A configuration written as a struct literal without
  `..Default::default()` must set it; `None` keeps the previous behaviour.
- **New `OutfitError::ObservationPredictionFailed { mjd_tt, cause }`
  variant** (see *Fixed*). `OutfitError` is not `#[non_exhaustive]`: an
  exhaustive `match` on it needs a new arm.

### Added

- **Differential correction from any orbit**
  - New `differential_correction_from_elements(observations, initial_elements,
    cache, jpl, config)`, re-exported at the crate root: weights the
    observations by their uncertainties and runs `run_differential_correction`
    from any starting `EquinoctialElements` (an IOD orbit, a previous fit, the
    state of a Kalman filter…). `differential_correction` still requires an
    IOD orbit as start, and now delegates to it.
  - Returns the full `DifferentialCorrectionOutput` (elements, covariance,
    residuals, status, method).
  - New test `test_cache_multi_dataset`: Gauss IOD then this correction on
    the observations of 2015 AB split over three datasets reproduce the
    single-dataset fit bit for bit; a property test checks that any split of
    the observations over datasets, inserted in any order, gives every
    observation the observer state of the single-dataset cache.

- **Run status of the differential correction**
  - New `DifferentialCorrectionStatus`, in
    `DifferentialCorrectionOutput::status`: `Converged`, `Stagnated`
    (the RMS stopped improving before the correction became negligible),
    `IterationLimit` (`max_newton_iterations` spent) or `SelectionNotStable`
    (outlier selection still changing after `max_outlier_rejection_passes`).
    `run_differential_correction` returns an orbit in all four cases; only
    `Converged` guarantees a converged least-squares solution.
  - `DifferentialCorrectionStatus::is_converged`; the type is re-exported at
    the crate root.

- **Levenberg–Marquardt fallback of the differential correction**
  - On arcs of a few nights the normal matrix is nearly singular (condition
    numbers of 10¹³ and more). The full Gauss–Newton step then overshoots
    along the poorly determined direction, even from a Gauss orbit that
    already fits as well as the MPC one (RMS from 0.3 to several thousands
    after one step). The step halving brings it back, but the next
    iteration starts again from a full step, and the fit cycles until it
    fails. The partial derivatives are not at fault: they agree with finite
    differences to 10⁻⁴.
  - When the Gauss–Newton correction fails with
    `DifferentialCorrectionDiverged` or `BizarreOrbit`,
    `run_differential_correction` now starts again from the initial orbit
    with a Levenberg–Marquardt minimisation (MINPACK `lmder`, from the
    `levenberg-marquardt` crate), followed by the same outlier-rejection
    passes. The covariance, residuals and RMS are evaluated at its minimum.
    If the fallback fails too, the Gauss–Newton error is returned.
  - New module `differential_orbit_correction::levenberg_marquardt`; new
    `LevenbergMarquardtConfig` (`ftol` 10⁻³, `xtol` 10⁻¹⁰, `patience` 100)
    in `DifferentialCorrectionConfig::levenberg_marquardt`, enabled by
    default; new `DifferentialCorrectionMethod` (`GaussNewton`,
    `LevenbergMarquardt`) in `DifferentialCorrectionOutput::method`. For the
    fallback, `total_newton_iterations` counts residual evaluations.
  - Restarting the Gauss–Newton correction from the Levenberg–Marquardt
    minimum was tried and fails in 189 of 191 cases: the minimum is final.
  - A fit that the Gauss–Newton correction completes is unchanged bit for
    bit. On the same ~2 300 MPC arcs as the step control below, the share of
    corrections ending on an orbit compatible with the MPC orbit went from
    2.0 % to 25.5 % (1-day arcs), 87.5 % to 95.8 % (3 days), 91.5 % to
    96.8 % (7 days), 94.5 % to 94.9 % (14 days) and 90.9 % to 91.1 %
    (30 days), without losing any; from 3 days on, every correction now
    returns an orbit. The fallback took a median of 12 ms and 14 residual
    evaluations.
  - New tests: `test_diff_cor_levenberg_marquardt_fallback` (the fallback
    recovers the short arc of 33803 without step control, to the same orbit
    as the Gauss–Newton fit), and unit tests of the whitening of the
    residuals.

- **Layered IOD API**
  - `PreparedDataset`: prepare a dataset once (error model, batch
    correction, cache, base seed), then fit with `fit`, `fit_with_rng`,
    `fit_iter` (streaming) or `par_fit_iter` (`parallel` feature). Results
    are identical to `FitIOD`.
  - Public building blocks: `ObsTriplet::new`, `generate_triplets`,
    `extract_errors`, `select_rms_interval`, `score_orbit`,
    `TripletIODMethod` and `estimate_best_orbit_over_triplets` (the shared
    best-orbit search), `Gauss::solve_triplet` and `Gauss::solve_all`.
  - `initial_orbit_determination::prelude` exports all three levels.

- **Analytical state transition matrix of the two-body problem**
  - New `kepler::propagate_universal_with_stm`: propagates a Cartesian state
    like `propagate_universal` and also returns the 6×6 state transition
    matrix `Φ(t1, t0) = ∂(r1, v1)/∂(r0, v0)` in closed form, without a
    second Kepler solve and without heap allocation.
  - New `kepler::propagate_universal_with_position_partials`: same
    propagation, returning only the position rows `∂r1/∂(r0, v0)` (3×6).
  - Elliptic and hyperbolic orbits, forward and backward propagation. The
    propagated state is bit-for-bit identical to `propagate_universal`.
  - Tested against central finite differences and against the algebraic
    properties of the matrix (identity at Δt = 0, composition, inverse,
    symplecticity), with unit and property-based tests.
  - New Criterion groups `propagate_universal_with_stm/scenarios` and
    `propagate_universal_with_position_partials/scenarios`.

### Changed

- **`examples/` reorganised into three themed sub-folders of short tutorials**
  - The examples were flat and uneven: `run_full_iod.rs` and
    `run_full_iod_parallel.rs` were about 220 lines each, with a `match` over
    every variant of `OutfitError`; `fit_iod_parallel.rs` and
    `run_full_iod_parallel.rs` were redundant; levels 2 and 3 of the IOD API
    (`PreparedDataset`, `generate_triplets`, `solve_all`, `score_orbit`) and
    `differential_correction_from_elements` had no example.
  - Each example is now a short step-by-step tutorial on one use case, indexed
    in `examples/README.md` (linked from the README "Documentation" section):
    `examples/ephem/` (the four former `ephem_*` files, moved),
    `examples/iod/` (`iod_*`, levels 1 to 3 of the API) and
    `examples/diffcor/` (`diffcor_*`). `Cargo.toml` declares each example
    explicitly, as sub-folders are not auto-discovered.
  - Migration (removed example names, for `cargo run --example`):
    `fit_full_iod` becomes `iod_many_objects`; `fit_full_iod_parallel` and
    `fit_iod_parallel` become `iod_parallel`; `fit_orbit_iod_then_diffcor`
    becomes `diffcor_iod_seed` + `diffcor_nbody`. `ephem_unified`,
    `ephem_horizon`, `ephem_naif` and `ephem_anise` keep their names.

- **Adaptive Monte Carlo in the Gauss IOD: noisy copies are skipped when a
  measured triplet is already good**
  - `estimate_best_orbit_over_triplets` used to solve every triplet followed
    by its `n_noise_realizations` noisy copies. It now solves all the
    measured triplets first; if the best normalised RMS is below the new
    threshold, the noisy copies are not tried.
  - New field `MonteCarlo::skip_noise_below_rms` (setter
    `GaussBuilder::skip_noise_below_rms`), default `1.0`, must be `>= 0`. A
    code that builds `MonteCarlo` as a struct literal without
    `..Default::default()` must add it. `0` restores the previous behaviour,
    with bit-for-bit identical results (the noise is drawn in the same
    order).
  - On 10 000 synthetic LSST seeds of 2-3 tracklets (16 threads), solves per
    seed went from 184 to 110 and the throughput from 3 448 to 6 218 seeds/s
    (x1.8). The share of true seeds with RMS < 1 is unchanged (94.3 %). 12 %
    of the true seeds keep the orbit without noise, slightly worse (median
    RMS x1.10, still < 1).
  - On the validation pilot (2 342 MPC trajectories, IOD and differential
    correction), the rate of good orbits is identical at every arc length
    (1 to 30 d), no trajectory changes category, and the run is 17 % shorter.
  - Migration: `.skip_noise_below_rms(0.0)` to get the previous results
    exactly.

- **Fewer heap allocations in the Gauss IOD hot path**
  - `velocity_correction_with_guess` and `to_equinoctial_for_ephemeris` built
    their error (`VelocityCorrectionError(String)`, `InvalidConversion`) with
    `ok_or`, so a `String` was allocated and freed on every call, even on
    success. They now use `ok_or_else`. `HorizonRecord::interpolate` keeps its
    three Chebyshev bases in a `SmallVec<[f64; 32]>`, on the stack for DE
    files (DE440: at most 14 coefficients).
  - On 10 000 synthetic LSST seeds of 2-3 tracklets (default settings),
    allocation calls went from 70.1 M to 3.1 M (about 7 000 to 310 per seed,
    the rest mostly from loading) and the sequential time from 2 591 to about
    2 500 µs per seed (-3 to -4 %). Results are bit-for-bit identical (same
    CSV for the 10 000 seeds). No API change.

- **Step control in the differential correction: short arcs no longer fail
  as "diverged"**
  - On an arc of a few days the region of good fits is a curved valley. From
    a Gauss orbit, the first full Newton step often goes the right way along
    the valley but leaves its floor: the normalised RMS jumps (×19 on a
    7-day arc), then the next step comes back to the floor further along.
    The correction used to stop at once on any jump of
    `rms_divergence_ratio` (1.5) or more, and on any step landing on an
    orbit outside `orbital_limits`.
  - A jump is now first accepted on probation (watchdog technique): if,
    within `max_uphill_steps` points, the RMS comes back below the threshold
    measured from the point before the jump, the fit goes on. Otherwise, and
    for a step landing on a bizarre orbit, the step is halved from the last
    accepted point, at most `max_step_halvings` times. Only then are
    `DifferentialCorrectionDiverged` and `BizarreOrbit` returned.
  - New fields of `DifferentialCorrectionConfig`: `max_uphill_steps`
    (default 3) and `max_step_halvings` (default 5). Setting both to 0
    restores the previous behaviour. A configuration written as a struct
    literal without `..Default::default()` must add them.
  - A fit whose RMS never jumps is unchanged bit for bit; all oracles are
    unchanged. On ~2 300 MPC arcs of 500 numbered asteroids (N-body,
    FCCT14 weights), the share of corrections reaching an orbit compatible
    with the MPC orbit went from 0.5 % to 87.5 % (3-day arcs), 8.3 % to
    91.5 % (7 days), 35.2 % to 94.5 % (14 days) and 74.2 % to 90.9 %
    (30 days).
  - New test `test_diff_cor_short_arc_step_control` on a 6-day arc of 33803
    (`tests/data/33803_short_arc.obs`, a subset of `33803.obs`), plus unit
    tests of the step halving.

- **Test fixtures use the default differential-correction settings**
  - `rms_divergence_ratio` was forced to 10 in the fixtures of
    `test_diff_cor`, `test_ephemeris` and `test_iod_nbody_anise`, to let the
    fit of 8467 through. 8467 now converges with the default ratio (1.5),
    with or without step control, so the override is removed. All oracles
    still hold.

- **Gauss correction uses the light-time corrected intervals**
  - Each position of the Gauss correction is where the object was when the
    light left it, at $t_i - \rho_i / c$. The correction now spaces the
    positions by the intervals between these emission epochs, recomputed at
    each iteration, instead of the intervals between the observation epochs
    (the OrbFit convention). The change of distance between the
    observations (35 s of light time on the 2015 AB triplets) no longer
    biases the orbit.
  - On noise-free synthetic triplets the state is recovered to 1e-10
    (relative) instead of 1e-4, and the correction fails on 3 bound orbits
    out of 2000 instead of 85. On noise-free observations computed from the
    differential-correction orbit of 2015 AB, the semi-major axis is
    recovered to 2e-8 AU instead of 2.5e-4 AU.
  - Gauss orbits now differ from those of OrbFit, by about 1e-4 in relative
    terms. The IOD RMS of the test fixtures fell (33803: 19.1 to 2.1; 8467:
    0.58 to 0.37; 2015 AB: 68.9 to 65.3); the best triplets changed, and
    with them the reference epochs of the IOD and differential-correction
    orbits. All Gauss and differential-correction oracles are regenerated.
    One setting got worse: the best-orbit quality of a 2015 AB unit test
    went from 225.9 to 2779. There the noise moves the Gauss orbits by about
    -6e-4 AU in semi-major axis and the old bias (+2.5e-4 AU) happened to
    cancel part of it.

- `propagate_universal` now delegates to an internal
  `propagate_universal_detailed`, which also exposes the intermediate
  quantities needed by the derivatives. A new regression test pins its
  outputs bit for bit.
- **Shared building blocks in `kepler`** (internal, no public API change)
  - `InitialStateScalars` computes `(r0, σ0, α)` and the eccentricity of a
    state once for `propagate_universal`, `velocity_correction` and the state
    transition matrix.
  - `LagrangeCoefficients` holds the formulas of `f, g, ḟ, ġ` and of the
    propagated distance `r1`.
  - `UniversalKeplerParams::kepler_residual` is the single evaluation of the
    universal Kepler residual and its derivative, used by the Newton–Raphson
    and Brent–Dekker solvers.
  - `velocity_correction` now takes `α` from `InitialStateScalars` instead of
    `2E/μ` (no change in the results), and computes the Lagrange coefficient
    from the state, `g = (r0 s1 + σ0 s2)/√μ`, like the propagation and the
    state transition matrix, instead of `g = Δt − s3/√μ`. Both forms are
    equal at the root of the Kepler equation; IOD results move at the
    rounding level (see *Fixed* for the regenerated reference values).
- **Tests**
  - `src/kepler/propagation.rs` is split into `propagation/mod.rs` and one
    test file per family (`real_data`, `bit_exact`, `edge_cases`,
    `invariants`).
  - Shared test fixtures (`kepler::test_fixtures`): reference solver
    configuration, reference epoch, and test states built from orbital
    elements, replacing six copies of the solver configuration.

### Fixed

- **The differential correction no longer drops observations it cannot
  predict**
  - When the propagation to an active observation failed (N-body integrator
    error, light-time iteration not converging…), `single_iteration`
    printed "Observation skipped" on stderr and went on without it. The
    normal equations, the RMS and the covariance were then computed on
    fewer observations than reported as active, and two iterations could
    be compared on different sets of observations: an orbit could look
    better only because it lost its worst residuals.
  - `single_iteration` now returns
    `OutfitError::ObservationPredictionFailed { mjd_tt, cause }` for the
    first active observation it cannot predict.
  - In the Gauss–Newton loop this error at a trial point is handled like a
    rejected jump: the step is halved from the last accepted point (same
    `max_step_halvings` budget). At the starting orbit there is nothing to
    go back to, and the error is returned to the caller.
  - The Levenberg–Marquardt fallback treats such a trial point like an
    unevaluable one (penalised residuals, so MINPACK shrinks its step).
  - A fit where every observation is predicted is unchanged bit for bit;
    all oracles are unchanged. New tests
    `test_unpredictable_observation_fails_the_iteration` and
    `test_unpredictable_starting_orbit_is_reported`.

- **Wrong frame in the documentation of the observer cache**
  - `OutfitCache::get_helio_position`, `ObserverHeliocentricPosition`,
    `ObserverHeliocentricVelocity` and the `helio_*` fields of
    `ObserverCentricCache` were documented in ecliptic mean J2000. They are in
    **equatorial** mean J2000 (the geocentric vectors are ecliptic). Only the
    documentation changes: the code already used them as equatorial.

- **Wrong Earth position with the built-in NAIF ephemeris backend**
  - With a `naif:` source, `JPLEphem::earth_ephemeris` returned the
    Earth–Moon barycenter relative to the Solar System Barycenter instead of
    the Earth relative to the Sun. Every observer position was ~0.005 AU off
    (Sun–barycenter offset, plus ~4 700 km Earth–barycenter offset), which
    gave residuals of hundreds of arcseconds and made differential
    corrections fail. The `horizon:` and ANISE backends were not affected.
  - The NAIF branch now chains the kernel segments
    (Earth–Moon barycenter / SSB + Earth / Earth–Moon barycenter − Sun / SSB)
    and agrees with the Horizon backend to better than 1e-9 AU. The velocity
    is now only returned when requested, as on the other backends.
- **Gauss correction could return an orbit at epoch MJD 0**
  - When no iteration of the Gauss correction loop succeeded, the loop still
    returned a "corrected" state: the preliminary positions and velocity with
    an epoch of `0.0`. That orbit was preferred over the valid preliminary
    one.
  - The correction now fails in that case, and the preliminary orbit is
    kept.
- **Gauss solver hung on a triplet with equal epochs or non-finite inputs**
  - Two equal epochs (or a NaN or infinite angle, epoch or observer
    position) made the coefficients of the degree-8 polynomial NaN, and the
    initial guess of the Aberth root finder then looped forever. The
    trajectory pipeline already discards such triplets, but a triplet built
    directly (`ObsTriplet::new`, then `Gauss::solve_triplet` or
    `Gauss::solve_all`) could block the caller.
  - Such a triplet now fails with `OutfitError::GaussPrelimOrbitFailed`, and
    the root finder rejects non-finite coefficients with
    `OutfitError::PolynomialRootFindingFailed`.
- **IOD scoring of observations near RA = 0**
  - The RA residual of the IOD score was only reduced when larger than π:
    a measured RA just above 0 against a computed RA just below 2π gave a
    residual of nearly 2π, so a good candidate could be ranked as the worst.
  - The difference is now reduced on both sides. Results are unchanged
    whenever the old reduction was already right.
- **IOD score under-weighted the RA residuals by cos²δ**
  - `ra_error` is the uncertainty on the RA coordinate (the on-sky error
    divided by cos δ, photom convention), but the IOD score also multiplied
    the RA residual by cos δ. RA residuals now weigh `(Δα / σα)²`, as in the
    differential correction.
  - IOD RMS values change (oracles regenerated: +0.5 to +3 % on the test
    fixtures); the selected orbits of the fixtures are unchanged.
- **Non-converged Gauss correction reported as a corrected orbit**
  - When the correction loop exhausted `newton_max_it` without reaching
    `newton_eps`, its last iterate was returned as `CorrectedOrbit`. The
    correction must now converge; otherwise the preliminary orbit is kept.
- **Test data and examples fed degrees as radians**
  - `tests/data/test_data_traj_str.parquet` stores RA and Dec in degrees,
    while photom expects radians. `test_iod_from_polars` and the
    `fit_iod_parallel`, `run_full_iod` and `run_full_iod_parallel` examples
    now convert them; the `test_iod_from_polars` oracle is regenerated (one
    single-night trajectory now has no viable Gauss orbit and is tested as
    such, and a three-night trajectory replaces a failing one).
- **One unscorable candidate stopped the whole IOD search**
  - A candidate orbit without an equinoctial form (parabolic, for example)
    made the search for the trajectory return an error immediately.
  - Such a candidate is now skipped and recorded as the last error, like a
    failed solve.
- **Universal propagation panicked on a non-finite initial state**
  - A NaN in the position, velocity or epochs gave a NaN `alpha`, which was
    classified as parabolic; the parabolic preliminary solver then panicked
    (`partial_cmp(...).unwrap()` on NaN roots). Present since 5.0.2.
  - `propagate_universal` (and the STM / position-partials variants) now
    return `OutfitError::DegenerateState` when the position, velocity, `t0`
    or `t1` contains a NaN or an infinity. `UniversalKeplerParams::solve`
    returns the same error when `dt`, `r0`, `sig0`, `mu` or `alpha` is not
    finite, which also covers `velocity_correction`.
  - The root selection of the parabolic preliminary solver no longer panics
    on NaN values.

- **Newton–Raphson Kepler solver could return inconsistent Stumpff values**
  - When the iteration stopped on a step below the absolute tolerance, the
    solver returned the updated universal anomaly `ψ` together with the
    Stumpff values `s0 … s3` of the previous iterate. The mismatch reached
    about `1e-13` in relative terms for `ψ ≈ 6`, and propagated to `f`, `g`,
    `ḟ`, `ġ`, `r1` and the state transition matrix.
  - The step criterion is now `|Δψ| ≤ ε (1 + |ψ|)` only (the absolute
    criterion was a special case of it), and the Stumpff values are always
    evaluated at the returned `ψ`. A property-based test checks that every
    returned solution satisfies `s_funct(ψ, α) == (s0, s1, s2, s3)` bit for
    bit. No measurable performance change.
  - Together with the new form of `g` in `velocity_correction`, results move
    at the rounding level. Reference values were regenerated in
    `test_diff_cor_nbody_nonregression` (8467: elements within `2e-12` in
    relative terms, i.e. below `1e-10` σ; covariance within `5e-8`),
    `test_iod_from_polars` (elements within `3e-10`, normalized RMS within
    `4e-7`), `test_gauss_iod` (RMS within `1e-10` in relative terms), and in
    the unit tests of `velocity_correction` and of the Gauss correction (a
    few ulps) and of `estimate_best_orbit` (RMS within `3e-10` in relative
    terms).
- **Preliminary hyperbolic Kepler solve ran all its iterations**
  - `solve_hyperbolic_kepler_equation` tested the hyperbolic anomaly itself
    instead of the size of its Newton update against the tolerance, so it
    almost never stopped early. A hyperbolic `propagate_universal` is about
    3.5 times faster (761 ns → 215 ns in the `hyperbolic` scenario of the
    benchmark).
  - The root found by the main solver is unchanged; only its starting value
    differs. In the benchmark scenarios, only the nearly parabolic
    hyperbolic case moved, by one unit in the last place on `g`, `ḟ` and `ψ`.
- **Documentation of the `kepler` module**
  - The energy parameter is documented everywhere as `α = (v² − 2μ/r)/μ =
    −1/a`, as used by the code, instead of `α = 2E`; the Kepler equation and
    the Lagrange coefficients are written without the spurious `μ` factors.
  - Corrected units and roles of `s0 … s3` in `UniversalKeplerSolution`, the
    relation with the classical Stumpff functions (`s_n = ψⁿ c_n(−αψ²)`),
    and the arguments and return value of `propagate_universal`.

## [5.0.2] - 2026-11-03

### Fixed

- **Newton–Raphson Kepler solver failed on a warm start of the wrong sign**
  - The universal anomaly ψ always has the sign of Δt. Warm-starting a backward
    propagation with the ψ of a forward step (or vice versa) made the
    sign-change damping halve ψ at every iteration without ever crossing zero,
    so the solver returned `OutfitError::NewtonRaphsonKeplerConvergence`. This
    broke round trips and backward propagations seeded with the previous ψ.
  - New `UniversalKeplerParams::initial_psi`, shared by the Newton and
    Brent–Dekker solvers: a `psi_guess` that is non-finite, zero, or of the
    opposite sign to Δt is dropped in favour of `prelim_kepuni`.
  - The sign-change damping now only applies while ψ has the sign of Δt, and
    the non-finite restart value takes the sign of Δt.

### Changed

- **Tests use a frozen JPL EOP snapshot instead of downloading `latest_eop2.long`**
  - JPL regenerates `latest_eop2.long` daily and revises past UT1−UTC values. A
    recent revision (around the UTC/UT1 leap second handling) shifted golden
    results at the 1e-14 level and broke exact-equality tests.
  - The tests (unit test fixture in `src/lib.rs` and integration tests through
    `tests/common::load_ut1`) now load the UT1 provider from the snapshot
    `tests/data/latest_eop2_2026-11-02.long` with `Ut1Provider::from_eop_file`,
    so results are reproducible and no network access is needed for EOP data.
  - Golden values (orbital elements, RMS, observer positions) in the unit and
    integration tests were regenerated against this snapshot.

- **Tests use a frozen MPC observatory list**
  - photom downloads the MPC `ObsCodes.html` list once into the user cache and
    never refreshes it, so local runs and CI used different observatory
    coordinates. The MPC revised the position of M22 (ATLAS South Africa,
    Sutherland), which broke the `test_diff_cor` oracles for 33803 and 8467 on
    CI only.
  - The list is now frozen in `tests/data/mpc/mpc_obs.html`, and
    `.cargo/config.toml` points photom to it via `PHOTOM_MPC_CACHE_DIR`.

## [5.0.1] - 2026-09-16

### Changed

- Bump the photom dependency to the major first release 1.0.0

## [5.0.0] - 2026-09-11

### Added

- **Alternative planetary ephemeris backend via ANISE (`ephem-anise` feature)**
  - The planetary ephemeris backend is now chosen at compile time by Cargo
    feature. `ephem-builtin` (in the `default` set) keeps the in-house JPL DE /
    NAIF SPK reader; `ephem-anise` swaps in the [`anise`](https://crates.io/crates/anise)
    toolkit, a Rust reimplementation of the NAIF SPICE toolkit validated against
    SPICE to machine precision.
  - New constructors on `JPLEphem`: `from_builtin` and `from_anise`. `JPLEphem::new`
    is unchanged and selects the backend from the enabled features — the ANISE
    backend when both are on; use `from_builtin` to force the in-house reader.
    Building with neither `ephem-builtin` nor `ephem-anise` is a compile error.
  - The ANISE backend reads NAIF SPK kernels only; a `horizon:` (legacy DE binary)
    source returns `OutfitError::InvalidJPLEphemFileSource`. It reuses Outfit's
    existing ephemeris downloader and on-disk cache (no `anise/metaload`).
  - New error variant `OutfitError::AniseEphemerisError(String)` (feature-gated).
  - `earth_ephemeris` under ANISE returns the Earth **geocenter** relative to the
    Sun, matching the built-in Horizon reader (the built-in NAIF reader returns
    the Earth–Moon barycenter relative to the Solar System Barycenter). Parity
    tests check ANISE against the Horizon reader to `1e-8` AU on planet positions
    and `1e-9` AU / `1e-10` AU·day⁻¹ on Earth.
  - `hifitime` requirement bumped to `4.3` (shared, unchanged epoch type). The
    `nalgebra` requirement is unchanged; the ANISE state is converted at the
    backend boundary.

- **Main-belt asteroids as N-body perturbers (ANISE backend)**
  - `NaifIds` gained an `AST(AsteroidNumber)` variant identifying a numbered
    main-belt asteroid by its official minor-planet number (e.g. `1` for
    Ceres); `AsteroidNumber::CERES` / `PALLAS` / `VESTA` are provided for
    convenience.
  - New method `JPLEphem::with_main_belt_asteroids(&mut self)` loads a
    supplementary NAIF SPK kernel (`codes_300ast_20100725.bsp`, downloaded
    and cached like the primary kernel) covering 300 numbered asteroids into
    an existing ANISE-backed handle (built with `JPLEphem::from_anise`), in
    place. Once loaded, any of them can be added to
    `NBodyConfig::perturbing_bodies` like any other body.
  - `propagator::planet_gm::known_main_belt_asteroids()` returns all 300 as
    ready-to-use `NaifIds::AST(_)` perturbers, each with a gravitational
    parameter from the kernel's own published mass table — pick as many or as
    few as needed.
  - This is ANISE-specific: the in-house reader has no code path for
    supplementary small-body kernels, so `NaifIds::AST(_)` only resolves under
    the `ephem-anise` backend.
  - `AsteroidNumber` now carries a name (`.name()`, e.g. `"Ceres"`), sourced
    from the same supplementary kernel's own name table and cross-checked
    against its mass table (both cover exactly the same 300 bodies).
    `Display` uses it (`"Ceres (1)"`), falling back to `"Asteroid {n}"` for a
    number outside the table.
  - New `propagator::planet_gm::known_main_belt_asteroids_by_mass()` — the
    same 300 perturbers as `known_main_belt_asteroids()`, but ordered by
    decreasing gravitational parameter (most perturbing first), which is the
    natural order for picking "the top N" with `.take(n)`. New
    `main_belt_asteroid_catalog()` / `MainBeltAsteroidInfo` bundle name +
    number + GM with a `Display` (`"Ceres (1) — GM = 1.402e-13 AU³/day²"`) for
    browsing the catalog.

### Changed

- **Planetary ephemeris readers are behind `feature = "ephem-builtin"`** (breaking)
  - The `jpl_ephem::horizon` and `jpl_ephem::naif` reader submodules,
    `JPLEphem::HorizonFile` / `JPLEphem::NaifFile`, and
    `JPLEphem::try_into_horizon` / `try_into_naif` now require the
    `ephem-builtin` feature, which is enabled by the `default` feature set. The
    lightweight `horizon_version`, `naif_version` and `naif_ids` modules stay
    available for every feature combination.

- **`JPLEphem::earth_ephemeris` / `body_ephemeris` — explicit output frame** (breaking)
  - Both methods now take an `EphemerisFrame` argument (`Equatorial` or
    `Ecliptic`). JPL DE and NAIF SPK data are stored in equatorial mean J2000
    (ICRF); `EphemerisFrame::Equatorial` returns it unchanged,
    `EphemerisFrame::Ecliptic` rotates the state to ecliptic mean J2000 with
    `ROT_EQUMJ2000_TO_ECLMJ2000`. `EphemerisFrame` is re-exported at the crate
    root and in the prelude.
  - Fixes an out-of-plane perturbation error: the N-body propagator integrates in
    ecliptic mean J2000 but `perturber_ephemeris` sampled `body_ephemeris`
    without rotating, so every perturber sat up to ~2 AU off the ecliptic. It now
    samples in `EphemerisFrame::Ecliptic`. The stray force coupled the fitted
    inclination and ascending node; the ephemeris residuals for the N-body
    reference objects drop accordingly (e.g. K09R05F per-site median from ~2.7″
    to ~0.2″).
  - The four `earth_ephemeris` call sites already treated the output as
    equatorial and now pass `EphemerisFrame::Equatorial` — no numerical change.
    The mislabeled "ecliptic J2000" docs on `body_ephemeris`,
    `HorizonData::ephemeris` and `NaifData::ephemeris` were corrected.
  - Reference values in `test_diff_cor_nbody_nonregression` were regenerated; the
    `tests/test_ephemeris.rs` `*_nbody` thresholds are now 0.3″ / 0.4″ / 0.5″.
    Added frame-consistency unit and property tests in `jpl_ephem` and a
    `perturber_positions_are_ecliptic` guard in `perturber_ephemeris`. The
    Sun-only propagation path is unchanged (rotation-invariant).

### Fixed

- **Built-in NAIF SPK backend — velocity wrong by a factor of ~2/86400²**
  - `EphemerisRecord::interpolate` scaled the Chebyshev derivative by
    `2.0 / radius` instead of the correct chain-rule factor `1.0 / radius`
    (`t = (et - mid) / radius` is linear in `et` with slope `1 / radius`),
    making every interpolated velocity exactly twice too large.
  - Separately, `JPLEphem::earth_ephemeris` and `JPLEphem::body_ephemeris`
    (`JPLEphem::NaifFile` branches, in `jpl_ephem::mod`) *divided* the
    resulting AU/s velocity by `86400.0` where converting AU/s to AU/day
    requires *multiplying* by it (1 day = 86 400 s).
  - Combined, every velocity returned by the built-in NAIF SPK reader
    (`JPLEphem::from_builtin("naif:...")`, and `JPLEphem::new`/`TryFrom<&str>`
    when only `ephem-builtin` is enabled) was off by a factor of
    `2 / 86400² ≈ 2.7 × 10⁻¹⁰` — numerically indistinguishable from zero for
    any practical purpose. Positions were unaffected. This path had no test
    coverage under default features: the shared test fixtures load the
    Horizon reader for `ephem-builtin` builds, so the built-in NAIF reader's
    velocity was only ever exercised together with `ephem-anise`, where
    `JPLEphem::Anise` answers the query instead of `JPLEphem::NaifFile`.
  - Fixed both the interpolation scale factor and the two unit conversions.
    Un-ignored and fixed the existing regression test
    `naif_body_ephemeris_velocity_is_the_position_derivative` (previously
    `#[ignore]`d, documenting the bug), added its property-based counterpart
    `naif_velocity_matches_central_difference` (mirroring the existing
    Horizon-backend property test), and added a property test directly on
    `EphemerisRecord::interpolate` (`velocity_is_the_position_time_derivative`)
    checking the analytic velocity against a central finite difference of the
    position for arbitrary Chebyshev coefficients.

- **`NaifData::ephemeris` (built-in NAIF SPK backend) — panicked instead of
  returning an error**
  - Querying a `(target, center)` pair absent from the loaded kernel, or an
    epoch outside a segment's coverage, made `naif_data::NaifData::ephemeris`
    panic. `NaifIds::AST(_)` (main-belt asteroids) made this easy to trigger,
    since `de440.bsp`-style kernels never carry small bodies, but the bug is
    general — any unsupported body/epoch combination on this backend hit it.
    `ephemeris` now returns `Result<InterpResult, OutfitError>`
    (`OutfitError::EphemerisBodyNotSupported` on failure); the two
    `JPLEphem::NaifFile` call sites in `jpl_ephem::mod` propagate it through
    the existing `body_ephemeris` `Result`, matching how the built-in Horizon
    reader and the ANISE backend already report the same situation.
    `earth_ephemeris` keeps its infallible contract (Earth is always present
    in a real kernel) by panicking with a clear message on failure instead,
    consistent with the ANISE backend's documented behaviour for Earth. This
    is a breaking change to `NaifData::ephemeris`'s public signature.
  - Documented, on `NaifIds`, exactly which variant each backend can resolve
    and what happens when it can't (always an error, never a panic, except
    for the documented `earth_ephemeris` case above).

- **N-body propagator — inverted sign on the indirect perturbation term**
  - `indirect_acceleration` returned `+GM·r_p/|r_p|³` instead of
    `−GM·r_p/|r_p|³`. In the heliocentric equation of motion the indirect term
    subtracts the acceleration imparted by each perturber to the (non-inertial)
    Sun; with the wrong sign the perturbation was added twice in the in-plane
    direction, so enabling planets *degraded* the fit and the residual grew with
    arc length. Fixed the sign; module and function docs updated to match.
  - The direct term and the gravity gradient `∂a/∂r` are unaffected (the
    indirect term does not depend on the small-body position), so the state
    transition matrix and covariance are unchanged. The Sun-only path is
    unchanged bit-for-bit (the Sun's heliocentric position is identically zero,
    so its indirect term is skipped).
  - Added a `#[cfg(test)] mod tests` in `propagator::nbody` with unit and
    property-based tests: the net perturbation (direct + indirect) vanishes as
    the small body approaches the Sun, the indirect term is antiparallel to the
    perturber position, and the gravity gradient is untouched.
  - Reference values in `test_diff_cor_nbody_nonregression` were regenerated and
    the `*_nbody` thresholds in `tests/test_ephemeris.rs` were tightened to the
    residuals now reached (see also the frame fix below).
  - Also realigned the `direct_acceleration` argument doc with the code
    (`r_asteroid − r_perturber`).

- **`JPLEphem::body_ephemeris` — spurious ×86400 on Horizon velocity**
  - The Horizon branch multiplied the returned velocity by `86400.0` (comment
    "AU/s → AU/day"), but the Horizon backend already yields AU/day after
    `InterpResult::to_au()` — there is no per-second quantity anywhere in that
    path. The velocity was therefore 86400× too large. Removed the scaling so
    the Horizon branch matches `earth_ephemeris` and the documented AU/day
    contract; added regression tests (`body_ephemeris(EarthMoon)` vs
    `earth_ephemeris`, and velocity vs a central finite difference of the
    position). No production result changed: the only callers of
    `body_ephemeris` read the position and discard the velocity.
  - Also documented (ignored regression test
    `naif_body_ephemeris_velocity_is_the_position_derivative`): the **NAIF**
    velocity chain is independently wrong — `EphemerisRecord::interpolate`
    scales by `2.0 / radius` instead of `1.0 / radius`, and the NAIF branches of
    `body_ephemeris` / `earth_ephemeris` divide by 86400 where they must
    multiply. This is only reachable with the NAIF backend selected and is left
    for a dedicated fix (it needs the `test_record_interpolation` /
    `test_jpl_ephemeris` oracles regenerated).

- **N-body propagator — time-independent perturber positions**
  - `NBodyOde::diff` ignored its time argument: every perturbing body's
    heliocentric position was sampled once at `t0` (`build_perturber_snapshots`)
    and held fixed for the whole integration arc. The integrated force field was
    therefore static, which is only acceptable for very short arcs (the previous
    doc comment claimed ≲ 30 days). On the observation arcs actually used by the
    fitting pipeline (median ~90 days, up to ~500 days for the backward
    ground-truth propagation) this *degraded* the fit when planetary
    perturbations were enabled instead of improving it.
  - Perturber positions are now evaluated at the current integration epoch from
    a per-arc **piecewise Chebyshev interpolation**
    (`propagator::perturber_ephemeris`), built once per trajectory in
    `run_differential_correction` and reused by every observation propagation.
    The ephemeris-request path (`EphemerisConfig` / `apparent_position`) builds an
    equivalent table on the fly per call.
  - The Sun keeps an exact special case (identically-zero heliocentric position),
    so the Sun-only path is unchanged bit-for-bit; a new
    `tests/test_nbody_propagator.rs` pins it against the analytic two-body
    solution. Reference values in `test_diff_cor_nbody_nonregression` were
    regenerated (Jupiter is now time-dependent).
  - Backward propagation (negative spans) is fully supported: the interpolation
    window covers `[min(t0, t1), max(t0, t1)]` plus a small margin.
  - Fixed an inverted doc comment on `direct_acceleration` (argument is
    `r_asteroid − r_perturber`).

### Added

- **`NBodyConfig::perturber_interp_degree` / `perturber_panel_days`**
  - Tuning knobs for the perturber-position interpolation: Chebyshev degree per
    panel (default `12`) and maximum panel length in days (default `16.0`, which
    keeps the worst body — Mercury — below `1e-10` AU).
- **`propagator::perturber_ephemeris`** module
  - `PerturberEphemerisSet` / `PerturberEphemeris`: per-arc Chebyshev
    interpolation of heliocentric perturber positions, with pure, individually
    tested helpers (Chebyshev–Gauss nodes, series fit, Clenshaw evaluation, panel
    layout/selection) plus property-based tests and an ephemeris oracle test.

## [4.1.0] - 2026-07-20

### Fixed

- **Universal Kepler solver — `alpha`/`mu` scaling bug**
  - `UniversalKeplerParams::alpha` was computed as the raw vis-viva energy
    `2E = v² − 2μ/r`, but the Stumpff engine, the Kepler residual/derivative
    equations, the Lagrange f/g coefficients, and the `prelim_elliptic` /
    `prelim_hyperbolic` / `prelim_parabolic` initial-guess heuristics all
    require the reciprocal-semi-major-axis convention `alpha = -1/a`
    (`= 2E / μ`). The missing division by `μ` made `propagate_universal`
    fail to converge — or converge to a spurious multi-revolution root — on
    real Kalman-filter state vectors (fink-fat), especially for gaps of
    several weeks or more.
  - Fixed across `propagation.rs`, `newton_solver.rs`,
    `brent_dekker_solver.rs`, and `prelim_kepler/{prelim_elliptic,
    prelim_hyperbolic, prelim_parabolic}.rs`.
  - Verified against an independent two-body ODE integration
    (`test_propag`..`test_propag4` in `src/kepler/propagation.rs`).
- **`velocity_correction` — missing `sqrt(mu)` factor on `sig0`**
  - `src/kepler/velocity.rs` computed the radial-velocity proxy as
    `x2.dot(v2)` instead of `x2.dot(v2) / sqrt(mu)`, a second, independent
    bug in the same Lagrange f/g machinery used by the Gauss IOD velocity
    refinement loop (`initial_orbit_determination/gauss.rs`).
  - Fixing it together with the `alpha` bug above restores agreement with
    the Orbfit reference orbit in `gauss_test::test_solve_orbit` to the
    original 1e-13 tolerance (it silently diverged while only one of the
    two bugs was fixed).

### Added

- **`propagate_universal` test coverage** (`src/kepler/propagation.rs`)
  - `tests_propagation_edge_cases` — deterministic tests for quasi-circular,
    high-eccentricity, near-parabolic (both signs of `alpha`), and
    hyperbolic orbits; `dt ≈ 0`; negative `dt`; survey-cadence gaps from 35
    to 400+ days (including multi-revolution gaps); continuity across a gap
    boundary; degenerate (zero-norm) position input; warm-start vs
    cold-start consistency; and agreement between `NewtonRaphson`,
    `BrentDecker`, and `Auto` solver kinds.
  - `tests_propagation_invariants` — property-based tests (`proptest`)
    checking invariants that must hold for any valid two-body state: no
    panics, the Lagrange identity `f·ġ − g·ḟ = 1`, conservation of specific
    orbital energy and angular momentum, forward/backward round-trip
    consistency, solver-kind agreement, chained small steps vs. a single
    large step, and continuity under a tiny input perturbation. Orbits and
    time-of-flight gaps are sampled from distributions matching real
    fink-fat/Kalman-filter usage (periapsis/eccentricity up to `e = 5`,
    survey-cadence gaps biased toward the >30-day inter-lunation and
    inter-season regimes actually seen with ZTF/LSST).

## [4.0.0] - 2026-07-16

### Added

- **`kepler` module split and rewritten** (`src/kepler.rs` → `src/kepler/`)
  - The former monolithic `kepler.rs` (~1800 lines) is now a module tree:
    `angles.rs`, `orbit_type.rs`, `params.rs`, `stumpff.rs`,
    `newton_solver.rs`, `brent_dekker_solver.rs`,
    `universal_kepler_solution.rs`, `velocity.rs`, `propagation.rs`, and
    `prelim_kepler/` (elliptic, hyperbolic, parabolic).
  - New **BrentDekker solver** (`solve_kepuni_brent_dekker`) for the
    universal anomaly ψ, selectable alongside the existing Newton–Raphson
    solver via `SolverKind` / `SolverType`.
  - New **parabolic case** handling in the universal anomaly preliminary
    guess (`prelim_kepler/prelim_parabolic.rs`), previously unsupported.
  - `SolverParams`, `SolverKind`, `SolverType` — new configuration types
    letting callers pick and tune the Kepler solver used during
    propagation/fitting.
  - `UniversalKeplerSolution` — new result container for the universal
    Kepler solve.
  - New `OutfitError` variants: `DegenerateState`,
    `NewtonRaphsonKeplerConvergence`, `BrentDekkerKeplerConvergence`, giving
    solver-specific convergence failures instead of a generic error.

### Changed

- **`serde` feature** — `SolverParams`, `SolverKind`, and `SolverType` now
  derive `Serialize`/`Deserialize` under the new optional `serde` feature,
  so Kepler solver configuration can be read from / written to top-level
  config files.
  - New optional dependency: [`serde`](https://crates.io/crates/serde)
    (`derive` feature).
- **Brent–Dekker solver** now accepts an initial ψ guess when one is
  available, instead of always bracketing from scratch.
- `rayon` is now declared as `dep:rayon` (matching `serde`'s
  `dep:serde`) rather than an implicit optional dependency.

### Breaking

- Major version bump to reflect the `kepler` module restructuring
  (`src/kepler.rs` is gone; all prior `kepler::*` imports still resolve via
  the new `src/kepler/mod.rs` re-exports, but internal submodule paths have
  changed).

## [3.1.0] - 2026-06-15

### Added

- **`differential_correction` public entry point**
  - New standalone `differential_correction` function exposed in the
    `differential_orbit_correction` module.
  - Enables calling the differential correction pipeline directly on a single
    trajectory, outside of the `FitLSQ` trait machinery.
  - Useful for custom pipeline construction or one-off corrections without
    going through `ObsDataset`.

- **`OrbitalElements::ref_epoch`**
  - New method returning the reference epoch of any `OrbitalElements` variant
    (Keplerian, equinoctial, etc.).
  - Provides a uniform accessor regardless of the underlying orbit
    representation.

- **`FitOrbitResult::epoch`**
  - New method returning the epoch associated with a `FitOrbitResult`.
  - Mirrors `OrbitalElements::ref_epoch` at the result level for convenience.

### Changed

- **`TrajectoryFit` trait is now public**
  - Previously a crate-internal trait; now exposed as `pub` for downstream
    users who need finer control over the fitting pipeline.
  - **Note**: the exposed methods are low-level and intended for advanced use
    only. Prefer `FitLSQ` for standard orbit fitting workflows.


## [3.0.0] - 2026-06-03

### Added

- **N-body propagator (`propagator/`)**
  - New `propagator` module exposing two propagation strategies selectable at runtime via `PropagatorKind`:
    - `PropagatorKind::TwoBody` — analytic Keplerian propagation (default, no extra dependencies).
    - `PropagatorKind::NBody(NBodyConfig)` — numerical N-body integration via an 8th-order Dormand–Prince (DOP853) integrator from the `differential-equations` crate.
  - `NBodyConfig` — configuration struct selecting which planetary perturbers to include.
  - `NBodyResult` — propagation output holding the final heliocentric state and the 6×6 State Transition Matrix (STM) Φ.
  - The STM is propagated alongside the trajectory (variational equations `dΦ/dt = A(t)·Φ`), enabling N-body-quality partial derivatives for the differential corrector.
  - `propagator::planet_gm` — planetary GM constants table.
  - New dependency: [`differential-equations`](https://crates.io/crates/differential-equations) (DOP853 integrator).
  - Integration tests for N-body propagation added in `tests/test_diff_cor.rs`.

- **Ephemeris generation (`ephemeris/`)**
  - Entirely new `ephemeris` module providing a complete, type-safe pipeline to predict apparent sky positions and geometric quantities from an orbit:
    - **`EphemerisRequest<O>`** — typed builder pairing observers with generation modes; `O` is one of three zero-cost marker types:
      - `Position` — computes apparent (RA, Dec), geocentric/heliocentric distances → `ApparentPosition`.
      - `Geometry` — computes phase angle, solar elongation, radial velocity, angular rates → `BodyGeometry`.
      - `Combined` — both of the above from a single propagation → `(ApparentPosition, BodyGeometry)`.
    - **`EphemerisMode`** — epoch generation strategy:
      - `Single` — single epoch.
      - `Range { start, end, step }` — uniform grid.
      - `At(Vec<Epoch>)` — arbitrary epoch list.
    - **`EphemerisResult<O>`** — result container; per-entry errors are recorded without short-circuiting the full computation.
      - `successes()`, `errors()`, `by_observer()` accessors.
    - **`EphemerisConfig`** — global configuration (aberration corrections, etc.).
    - **`OrbitalElements::compute`** — entry point: `elements.compute(&request, &jpl, &ut1)`.
    - **`ApparentPosition`** — apparent RA/Dec, geocentric distance, heliocentric distance, light-travel-time corrected.
    - **`BodyGeometry`** — phase angle, solar elongation, radial velocity, apparent angular rates.
    - **Aberration correction** (`aberration.rs`) — stellar aberration applied to apparent positions.
    - **Batch ephemeris (`batch.rs`)** — `FullOrbitResultExt` extension trait on `FullOrbitResult`:
      - `compute_ephemerides(&request, &jpl, &ut1)` — sequential computation over all orbits in a `FullOrbitResult`.
      - `compute_ephemerides_parallel(&request, &jpl, &ut1)` *(feature `parallel`)* — Rayon-parallel variant.
    - Integration tests in `tests/test_ephemeris.rs` (≈780 lines).

- **Orbital uncertainty & Jacobian propagation (`orbit_type/uncertainty.rs`)**
  - New `uncertainty` submodule providing first-order linear covariance propagation across all three orbital element representations:
    - `KeplerianUncertainty` — 1σ standard deviations for (a, e, i, Ω, ω, M).
    - `EquinoctialUncertainty` — 1σ standard deviations for (a, h, k, p, q, λ).
    - `CometaryUncertainty` — 1σ standard deviations for (q, e, i, Ω, ω, ν).
    - Each built via `from_covariance(&OrbitalCovariance)` extracting diagonal variances.
    - `OrbitalCovariance` — full 6×6 symmetric covariance matrix Σ with `propagate(jacobian)` → `Σ' = J Σ Jᵀ`.
  - **Jacobian methods** on orbital element structs:
    - `EquinoctialElements::jacobian_to_keplerian()` — ∂(a,e,i,Ω,ω,M)/∂(a,h,k,p,q,λ).
    - `KeplerianElements::jacobian_to_equinoctial()` and `jacobian_to_cometary()`.
    - `CometaryElements::jacobian_to_keplerian()` and `jacobian_to_equinoctial()`.
  - `OrbitalElements` (the top-level enum) gains:
    - `uncertainty() -> Option<OrbitalCovariance>` — returns the attached covariance if present.
    - Covariance is propagated and converted automatically when calling `into_keplerian()`, `into_equinoctial()`, `into_cometary()`, preserving uncertainty across representations.
  - `DifferentialCorrectionOutput` updated to expose `OrbitalCovariance` through `OrbitalElements` directly.

- **Differential orbit correction (`differential_orbit_correction`)**
  - New module implementing a full **least-squares differential correction** pipeline over optical astrometry, using 2-body (Keplerian) propagation:
    - `DifferentialCorrectionConfig` — configuration struct (max iterations, convergence threshold, RMS divergence ratio, outlier rejection settings).
    - `FitLSQ` trait — top-level entry point on `ObsDataset`: `obs_dataset.fit_lsq(...)` returns a `FullOrbitResult` with converged equinoctial elements and per-observation fit data.
    - `DifferentialCorrectionOutput` — result type holding final `EquinoctialElements`, per-observation `ObsFitData` (residuals, σ, χ, selection status), `OrbitalUncertainty` (normal matrix, covariance, inversion flag), normalised RMS, iteration count, and measurement count.
    - `ObsFitData` — per-observation fit metadata: `residual_ra`, `residual_dec`, `sigma_ra`, `sigma_dec`, `bias_ra`, `bias_dec`, `chi`, and `ObsSelection` (`Active` / `Rejected`).
    - `OrbitalUncertainty` — 6×6 normal matrix and covariance matrix with `inversion_succeeded` flag.
    - **Outlier rejection** (`outlier_rejection.rs`) — iterative χ²-based rejection with configurable threshold.
    - **Single Newton iteration** (`single_iteration.rs`) — computes the design matrix G (∂ρ/∂x), normal matrix GᵀWG, right-hand side, applies the Δx correction to equinoctial elements, and returns `correction_norm`.
    - **Least-squares accumulator** (`least_square.rs`) — builds the weighted normal equations from active observations, computes normalised RMS.
    - `OutfitError::DifferentialCorrectionDiverged` and `OutfitError::DifferentialCorrectionNotConverged` — new error variants.

- **Observation ephemeris (`observation_ephemeris.rs`)**
  - Massively extended module (≈ 800 lines added):
    - Partial derivatives of apparent (topocentric) RA/DEC with respect to equinoctial orbital elements: `∂ρ/∂a`, `∂ρ/∂h`, `∂ρ/∂k`, `∂ρ/∂p`, `∂ρ/∂q` — used to construct the design matrix G for differential correction.
    - Topocentric coordinate computation from equinoctial elements and observer position.
    - Observation weighting via error-model sigmas (`ObsWeight`).

- **Cache extensions (`cache/`)**
  - `observer_centric_cache.rs` extended with observer heliocentric velocity (`helio_velocity`) computation and storage — required by the design matrix G for velocity-dependent partial derivatives.
  - `ObserverCentricCache` now derives `Debug`.

- **`EquinoctialElements` additions**
  - `is_bizarre() -> bool` — returns `true` if the equinoctial orbit has unphysical or degenerate parameters (used during differential correction to reject diverging solutions).
  - Additional conversion utilities and `Display` improvements.

- **`JPLEphem` ergonomics**
  - `impl TryFrom<&str> for JPLEphem` and `impl TryFrom<String> for JPLEphem` — construct directly from a source string (e.g. `"horizon:DE440".try_into()`), without explicitly building an `EphemFileSource` first.
  - `JPLEphem::new` signature generalised to `impl Into<EphemFileSource>` — accepts both `EphemFileSource` values and references.
  - `impl From<&EphemFileSource> for EphemFileSource` added in `download_jpl_file.rs` (clone-based).

- **Constants (`constants.rs`)**
  - Extended with additional physical and astronomical constants required by the differential correction (e.g. Gaussian gravitational constant, AU/day conversions).

- **Integration tests**
  - `tests/test_diff_cor.rs` — non-regression test for the full differential correction pipeline on three real asteroids (2015 AB / K09R05F, 33803, 8467) with seed-42 oracles; uses `approx_equal` from `tests/common/mod.rs`.
  - `tests/test_gauss_iod.rs` and `tests/test_iod_from_polars.rs` — migrated to use `approx_equal` for orbit comparisons.

- **CI improvements**
  - `fmt`, `clippy`, and `semver-pr` jobs now run **only on pull requests** (skipped on push to `main` after merge).
  - `coverage` job runs on both PR and `main`, but only after `fmt`, `clippy`, and `semver-pr` are green (or skipped).
  - Removed the redundant `test` job — coverage via `cargo llvm-cov` already executes all tests.
  - Added a **feature matrix** (`default`, `parallel`) to `clippy` and `coverage` jobs.
  - Codecov uploads use per-feature `flags` (`default` / `parallel`) for granular coverage reporting.

### Changed

- **Orbit display simplified** — `Display` implementations for `KeplerianElements`, `EquinoctialElements`, and `CometaryElements` simplified; `GaussResult` display updated accordingly. Verbose per-field multi-line output replaced by a more compact single-block format.

- **`PropagatorKind` integrated into differential corrector** — `DifferentialCorrectionConfig` now accepts a `PropagatorKind` field; the corrector dispatches to two-body or N-body propagation transparently. Existing configs default to `PropagatorKind::TwoBody` (no migration required).

- **`observation_ephemeris.rs` moved** — `src/observation_ephemeris.rs` relocated to `src/ephemeris/observation_ephemeris.rs`; public re-exports updated in `src/lib.rs`.

- **CI: test thread count capped** — `RUST_TEST_THREADS` set in CI workflow to limit concurrency during `cargo test`, reducing peak memory usage from heavy doctests.

- **`photom` crate extracted** — observation parsing, error models, observer management, and trajectory ingestion have been moved into a dedicated `photom` crate (published on crates.io). Outfit now depends on `photom` as an external dependency.
  - Removed from Outfit: `src/observations/`, `src/observers/`, `src/trajectories/`, `src/error_models/`, `src/outfit.rs`, `src/env_state.rs` and associated modules.
  - Public re-exports updated in `src/lib.rs`; user-facing types (`ObsDataset`, `ObsErrorModel`, `TrajId`, `Observer`, `Observatories`, …) are now accessed via `photom`.

- **`FullOrbitResult` type alias updated**
  - Now defined as `HashMap<TrajId, Option<DifferentialCorrectionOutput>>` — keyed by `TrajId` (from `photom`), value is `None` if differential correction did not converge.

- **`GaussResult` / IOD result types**
  - `GaussResult` now stores `EquinoctialElements` (instead of `KeplerianElements`) as the primary output of Gauss IOD, feeding directly into the differential corrector.

- **`JPLEphem::new` signature** — changed from `fn new(file_source: &EphemFileSource)` to `fn new(source: impl Into<EphemFileSource>)` (see **Added** above).

- **Examples** — `run_full_iod.rs` and `run_full_iod_parallel.rs` updated to use the new `photom`-based API and the `fit_lsq` / `fit_full_iod` entry points.

- **`tests/common/mod.rs`** — fixed a bug in `approx_equal` for `OrbitalElements::Equinoctial`: `ee1.semi_major_axis` was incorrectly compared against `0.0` instead of `ee2.semi_major_axis`.

### Removed

- Removed benchmarks (`benches/`) — `gauss_prelim_orbit`, `load_parquet`, `outfit_gauss_iod`, `solve_kepler_equation` benches removed as part of the photom extraction refactor.
- Removed old examples (`examples/gauss_iod_once.rs`, `examples/parquet_to_orbit.rs`).
- Removed old test files (`tests/outfit_struct_test.rs`, `tests/reader_80col_test.rs`, `tests/test_read_ades.rs`, `tests/trajectories_from_parquet.rs`, `tests/trajectories_from_vec.rs`, `tests/vec_to_iod.rs`).

### Breaking Changes

- **`photom` dependency required** — types previously in `outfit::observations`, `outfit::observers`, `outfit::trajectories`, `outfit::error_models` are now in the `photom` crate. Update imports:
  ```rust
  // Before
  use outfit::observations::ObsDataset;
  use outfit::error_models::ObsErrorModel;

  // After
  use photom::observation_dataset::ObsDataset;
  use photom::observer::error_model::ObsErrorModel;
  ```

- **`FullOrbitResult` keyed by `TrajId` instead of `ObjectNumber`** — update map lookups accordingly.

- **`JPLEphem::new` accepts `impl Into<EphemFileSource>`** — existing call sites passing `&EphemFileSource` continue to work (via `From<&EphemFileSource>`); call sites passing an owned `EphemFileSource` no longer need the `&`.

### Notes

- The differential corrector now supports both **2-body (Keplerian)** and **N-body** propagation via `PropagatorKind`. The default remains `TwoBody`. For well-observed main-belt asteroids, select `NBody` with the appropriate planetary perturbers for higher accuracy. The default `rms_divergence_ratio` (1.5) in `DifferentialCorrectionConfig` can be raised if needed during convergence.
- The `dev` profile no longer emits debug symbols (`debug = false`) to reduce RAM consumption when running doctests.
- Ephemeris computation is designed to be fault-tolerant: individual `(epoch, observer)` errors are captured per-entry inside `EphemerisResult` without aborting the whole batch.

---

## [2.1.0] - 2025-09-18

### Added
- **Observations tabular display (`observations::display`)**
  - New **display adaptor** `ObservationsDisplay` with ergonomic builders:
    - `observations.show()` – compact, fixed-width table,
    - `observations.table_wide()` – diagnostic table,
    - `observations.table_iso()` – timestamp-centric table.
  - **Sorting:** `.sorted()` prints rows **sorted by epoch** (MJD TT asc.); the `#` column always shows the **original index**.
  - **Precision knobs:** `.with_seconds_precision(p)` (sexagesimal + ISO seconds) and `.with_distance_precision(p)` (AU columns in wide mode).
  - **Site labels:** `.with_env(&Outfit)` resolves observer **names**; renders `"Name (#id)"` when available, or falls back to the numeric site id.
  - **Wide/ISO layouts** now use **`comfy-table`** for neat borders and alignment; compact layout keeps a lightweight fixed-width formatter.
  - Convenience: `observations.show_string()` returns an owned string in compact mode.

- **Observation pretty-printing**
  - `impl Display for Observation`:
    - **Compact** one-liner (`{}`):  
      `Obs(site=…, MJD=… TT, RA=HHhMMmSS.sss ± σ", DEC=±DD°MM’SS.sss" ± σ", r_geo=[…] AU, r_hel=[…] AU)`
    - **Pretty** multi-line **alternate** (`{:#}`): adds **ISO TT** and **ISO UTC** timestamps (via `hifitime`), aligned sections, explicit units.

- **Sexagesimal & formatting helpers**
  - `time::fmt_ss(seconds, prec) -> String` — force `"SS.sss"` with a **two-digit** integer part.
  - `conversion::ra_hms_prec(rad, prec) -> (u32, u32, f64)` — RA (rad) → `(HH, MM, SS.sss)` with rounding & carry.
  - `conversion::dec_sdms_prec(rad, prec) -> (char, u32, u32, f64)` — DEC (rad) → `(sign, DD, MM, SS.sss)` with rounding & carry, clamped at **±90°**.
  - `conversion::fmt_vec3_au(&Vector3, prec) -> String` — `[ x, y, z ] AU` in fixed-point with `prec` decimals.

- **`hifitime` ISO renderers**
  - `time::iso_tt_from_epoch(epoch_tt, sec_prec) -> String` — `YYYY-MM-DDThh:mm:SS.sss TT`.
  - `time::iso_utc_from_epoch(epoch_tt, sec_prec) -> String` — `YYYY-MM-DDThh:mm:SS.sssZ`.

- **ObjectNumber conversions (ergonomics)**
  - `From<u8/u16/u32>`, `From<&u32>`, `From<String>`, `From<&String>`, `From<&str>`, `From<Cow<'_, str>>`,
  - `TryFrom<i64/i32/i16/i8>` fallible integer conversions.
  - `Display` renders either the integer or the stored string form.

- **Tests**
  - Added unit tests for **Observations** display:
    - default headers & fixed-width formatting,
    - ISO mode headers and `Z` suffix,
    - wide mode headers, radians & AU distances,
    - `sorted()` ordering while preserving original index in `#`,
    - seconds & distance precision knobs,
    - negative DEC sign preservation.
  - Extended tests for `Observation` display (compact & pretty), RA wrap to 24h, DEC sign, AU vector precision, arcsec uncertainties.

### Changed
- **Wide/ISO rendering** now uses **`comfy-table`** (keeps compact/default mode as fixed-width). This removes manual spacing bugs and improves readability.
- **Sorting builder API:** `ObservationsDisplay::sorted(true)` ➜ **`ObservationsDisplay::sorted()`**.  
  *Migration:* replace `.sorted(true)` with `.sorted()`; remove `.sorted(false)` (default is unsorted).
- **Seconds formatting** is strictly zero-padded: `SS.sss` (e.g., `00.000`).
- **Carry-safe rounding** for RA/DEC seconds (e.g., `59.9995s` → `60.000s` then carried to min/hr or min/deg).
- **Docs** across modules expanded with **Units**, **See also**, **Notes**, and runnable **Examples**.

### Fixed
- **Table alignment**: wide tables had header/data misalignment; `comfy-table` fixes this and ensures right-aligned numerics.
- **Consistent sexagesimal output**: negative DEC strings keep the leading sign and zero-padded seconds.
- Edge cases near RA=24h and DEC=±90° now produce canonical outputs (`00h00m00.000s`, `±90°00'00.000"`).

### Documentation
- **Top-level docs updated**:
  - `observations::display`: overview, layouts (Default/Wide/ISO), sorting, precision, `with_env`, performance notes, and multiple examples.
  - `conversion.rs`: parsing overview, accuracy estimation from decimals, sexagesimal utilities, vector formatting.
  - `time.rs`: calendar/JD/MJD conversions, ISO TT/UTC rendering via `hifitime`, batch scale changes (UTC→TT), and GMST.
- Function-level docstrings enriched with explicit **Arguments/Returns** and **See also** links.

### Dependencies
- New runtime dependency: **`comfy-table`** (actively maintained; used for Wide/ISO layouts).

### Notes
- No behavior-breaking changes in numeric results; **string formatting** is stricter (zero-padding & carry), which may affect golden-file tests and logs.

---

## [2.0.0] - 2025-09-17

### Added
- **Trajectories module split (new folder `trajectories/`)**  
  Public submodules and their roles:
  - `trajectories::batch_reader` — `ObservationBatch` (zero-copy or owned), `observation_from_batch` (crate-private).
  - `trajectories::trajectory_file` — public ingestion trait with `new_from_*` / `add_from_*` entry points.
  - `trajectories::trajectory_fit` — batch Gauss IOD (`TrajectoryFit`), results map, stats, helpers.
  - `trajectories::parquet_reader` — high-throughput Arrow/Parquet ingestion with projection & epoch cache.
  - `trajectories::mpc_80col_reader` — MPC 80-column reader with precise field slicing and CCD filtering.
- **Batch IOD APIs on `TrajectorySet`** (`TrajectoryFit`):
  - `estimate_all_orbits(&mut self, &Outfit, &mut impl Rng, &IODParams) -> FullOrbitResult`
  - `estimate_all_orbits_with_cancel(&mut self, &Outfit, &mut impl Rng, &IODParams, should_cancel: impl FnMut() -> bool) -> FullOrbitResult`
  - `total_observations(&self) -> usize` — total samples across all trajectories.
  - `obs_count_stats(&self) -> Option<ObsCountStats>` — min/p25/median/p95/max of per-trajectory counts.
- **Parallel batch IOD** *(new feature flag `parallel`)*  
  - New dependency: [`rayon`](https://crates.io/crates/rayon) (optional).  
  - `estimate_all_orbits_in_batches_parallel(&mut self, &Outfit, &mut impl Rng, &IODParams, batch_size: usize) -> FullOrbitResult`  
    Runs Initial Orbit Determination (IOD) in **parallel across batches**, each processed sequentially for locality.  
    - Seeds are deterministically derived per object from a global random base seed.
    - Observations are moved by batch, avoiding clones.
    - Supports global, thread-safe progress bar under `progress` feature.
- **Parallel IOD parameter** in [`IODParams`]:
  - New field `batch_size` (active only with feature `parallel`).
  - Controls the number of trajectory batches to process concurrently
    when multi-threading is enabled via Rayon (`batch_size > 1`).
  - Default value: **4**.
- **Result helpers & types**
  - `type FullOrbitResult = HashMap<ObjectNumber, Result<(GaussResult, f64), OutfitError>, RandomState>`
  - `gauss_result_for(&FullOrbitResult, &ObjectNumber)` — borrow solution & RMS if present.
  - `take_gauss_result(&mut FullOrbitResult, &ObjectNumber)` — move solution & RMS out of the map.
  - `ObsCountStats` + `Display` (compact `{}` / pretty `{:#}`).
- **Progress feature**
  - With `--features progress`: live progress bar via `indicatif` + moving-average timing, and a timer-based cooperative cancel in `estimate_all_orbits_with_cancel`.
- **BiMap iteration API**:
  - `iter()` → `(&K, &V)` over the forward map
  - `iter_rev()` → `(&V, &K)` over the reverse map
  - `keys()`, `values()` convenience views
  - `IntoIterator` impls for `&BiMap`, `&mut BiMap`, and `BiMap` (owned)
- **Observer inversion**:
  - `Observer::geodetic_lat_height_wgs84()` — recover **geodetic latitude (deg)** and **ellipsoidal height (m)** from parallax constants `(ρ·cosφ, ρ·sinφ)` using Bowring’s method
- **Observatories pretty-printing**:
  - `impl Display for Observatories` — prints *User-defined observers* first, then *MPC observers* (if available); longitude/latitude in **degrees**, elevation in **kilometers**
  - `Outfit::show_observatories()` — zero-allocation display adaptor for pretty-printing
  - `Outfit::show_observatories_string()` — convenience method returning a formatted `String`
  - `Outfit::write_observatories<W: io::Write>()` — write formatted listing to any writer
- **Observer pretty-printing**:
  - `impl Display for Observer` with **compact** one-line default (`{}`) and **verbose** multi-line **alternate** formatting (`{:#}`) including parallax constants, geocentric latitude `φ_geo`, geocentric distance `ρ` (RE), and optional RA/DEC 1-σ accuracies (arcsec)
- **Angle conversions**:
  - `conversion::arcsec_to_rad(f64) -> f64` — utility to convert **arcseconds → radians**, implemented via `.to_radians()` for numerical consistency
- **ObjectNumber ordering traits**:
  - `ObjectNumber` now derives `PartialOrd` and `Ord` (in addition to `Debug`, `Clone`, `PartialEq`, `Eq`, `Hash`):
    ```rust
    #[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
    pub enum ObjectNumber {
        /// Integer-based MPC designation (e.g. 1, 433…)
        Int(u32),
        /// String-based designation (provisional, comet, etc.)
        String(String),
    }
    ```
  - This allows deterministic sorting of objects (useful for stable iteration in tests & reports).
- **TrajectorySet convenience**:
  - `number_of_trajectories(&self) -> usize` — returns the total number of trajectories
    stored in the set (simple wrapper around `len()`).
- **Error handling**:
  - New `OutfitError::NonFiniteScore(f64)` variant — raised when a non-finite RMS
    value (`NaN`, `±∞`) is produced during orbit scoring in `estimate_best_orbit`.
    Provides the offending floating-point value for diagnostics.

### Changed
- **Folder & paths**  
  Trajectory logic moved out of `observations` into dedicated `trajectories/`. Public docs and examples now reference:
  - `crate::trajectories::batch_reader::ObservationBatch`
  - `crate::trajectories::trajectory_file::TrajectoryFile`
  - `crate::trajectories::trajectory_fit::{TrajectoryFit, FullOrbitResult, ObsCountStats}`
- **Documentation (top-level & modules)**  
  Added/overhauled top-level docs for:
  - `trajectories/mod.rs` — overview, data model, ingestion sources, units/time scales, feature flags, quick-start.
  - `trajectories/trajectory_file.rs` — public ingestion surface (80-col, Parquet, ADES, in-memory batches), error semantics.
  - `trajectories/parquet_reader.rs` — expected schema, null policy, projection & cache, performance notes.
  - `trajectories/mpc_80col_reader.rs` — field map, CCD filter, RA/Dec/time parsing, uncertainty handling.
  - `trajectories/tra
- Documentation expanded and clarified:
  - Docstrings for the inversion routine (units, ellipsoid, numerical notes)
  - Docstrings for `ObservatoriesView` and the Outfit display helpers, including usage examples and “See also” sections
- Display output now explicitly states units and section ordering; internal indices remain hidden from users
- **ObservationBatch now stores angles in radians and supports zero-copy or owned buffers**:
  - Representation switched to **`Cow<'a, [f64]>`** for `ra`, `dec`, and `time`
  - New constructors:
    - `ObservationBatch::from_radians_borrowed(&[f64], &[f64], err_ra_rad, err_dec_rad, &[MJD])`
    - `ObservationBatch::from_degrees_owned(&[f64], &[f64], err_ra_arcsec, err_dec_arcsec, &[MJD])`
  - Internally, RA/DEC and their uncertainties are **radians**; degree/arcsec inputs are converted **once** at construction
  - **Migration note** (source-compatible pattern):
    - **Before**
      ```rust
      let batch = ObservationBatch {
          ra: &ra_deg,
          error_ra: 0.5,           // arcsec
          dec: &dec_deg,
          error_dec: 0.5,          // arcsec
          time: &time_mjd,
      };
      ```
    - **After** (choose one)
      ```rust
      // If your inputs are in degrees / arcseconds:
      let batch = ObservationBatch::from_degrees_owned(&ra_deg, &dec_deg, 0.5, 0.5, &time_mjd);

      // If your inputs are already radians:
      let batch = ObservationBatch::from_radians_borrowed(&ra_rad, &dec_rad, err_ra_rad, err_dec_rad, &time_mjd);
      ```

- **`observation_from_batch` now fills the entire `TrajectorySet`**:
  - Previously returned a single `Observations` vector for one trajectory.
  - Now takes a `&mut TrajectorySet` and **inserts observations for all trajectory IDs found in the batch** (grouping by `trajectory_id`).
  - See **Breaking Changes** for details and migration snippet.
- **`observation_from_batch` performance/clarity improvements** (parity with `parquet_to_trajset`):
  - Resolve observer → compact `u16` **once** before the loop
  - Pre-fetch UT1 provider once
  - Introduce an **epoch-position cache**: unique MJD(TT) → `(geo_pos, helio_pos)` so positions are computed once per timestamp
  - Hot loop no longer performs angle unit conversions; it assumes batch angles/uncertainties are already **radians** (as guaranteed by `ObservationBatch` constructors)

- **`estimate_best_orbit` signature changed**:
  - **Before**
    ```rust
    fn estimate_best_orbit(
        &mut self,
        state: &Outfit,
        error_model: &ErrorModel,
        rng: &mut impl rand::Rng,
        params: &IODParams,
    ) -> Result<(Option<GaussResult>, f64), OutfitError>
    ```
  - **After**
    ```rust
    fn estimate_best_orbit(
        &mut self,
        state: &Outfit,
        error_model: &ErrorModel,
        rng: &mut impl rand::Rng,
        params: &IODParams,
    ) -> Result<(GaussResult, f64), OutfitError>
    ```
  - **Migration note**:
    - Previously, you had to handle `Ok((None, rms))` as a “no solution” case.
    - Now, a successful `Ok` **always** contains a valid `GaussResult`.  
      Absence of a solution is reported as an `Err(OutfitError)`.
    - Typical update:
      ```rust
      // Before
      match obs.estimate_best_orbit(&env, &error_model, &mut rng, &params) {
          Ok((Some(gauss), rms)) => { /* use orbit */ }
          Ok((None, rms)) => { /* no solution */ }
          Err(e) => { /* error */ }
      }

      // After
      match obs.estimate_best_orbit(&env, &error_model, &mut rng, &params) {
          Ok((gauss, rms)) => { /* always valid orbit */ }
          Err(e) => { /* error (includes no-solution case) */ }
      }
      ```


### Fixed
- **Critical bug – `parquet_to_trajset` RA/DEC uncertainties**:
  - Observational uncertainties for RA/DEC provided in **arcseconds** were being treated as **radians**.  
    The routine now **converts arcseconds → radians** (`ArcSec::to_radians()`) once per file before constructing `Observation`s, ensuring correct weighting in the fit and realistic residuals.
- **Documentation**: corrected `Observer` docs — elevation is in **meters** (previously incorrectly stated as kilometers). APIs and internal computations were already in meters; this is a documentation fix only (no breaking change).
- Added unit/integration tests for:
  - BiMap iteration symmetry (`iter` vs `iter_rev`)
  - Observatories `Display` output (presence of headers, user/MPC sections)
  - Outfit display helpers (`show_observatories` vs `show_observatories_string` parity)
  - Geodetic inversion round-trips on real sites (Haleakalā, Mauna Kea, Paranal, Cerro Pachón, La Silla, Kitt Peak, Roque de los Muchachos), with tolerant assertions via `approx`
  - **Integration test `tests/vec_to_iod.rs`** — end-to-end pipeline:
    `Vec<deg/arcsec> → ObservationBatch::from_degrees_owned → TrajectorySet → estimate_all_orbits (Gauss IOD) → gauss_result_for → KeplerianElements`.  
    Uses `approx` with angle wrap-around, seeded RNG (`StdRng::seed_from_u64(42)`) for reproducibility, and `jd_to_mjd` for epoch conversion.
- **`estimate_best_orbit` robustness**:
  - Now explicitly rejects **non-finite RMS scores** (`NaN`, `±∞`) during orbit scoring.
  - Such cases are recorded as `OutfitError::NonFiniteScore(value)` and skipped,
    instead of being considered as valid candidates.
  - This prevents spurious “best orbit” selections when numerical instabilities
    produce invalid residuals.
- **MPC 80-column parsing docs & weighting clarity**  
  Docstrings now explicitly document the `cos δ` factor on RA uncertainties, TT/MJD handling, and the CCD-only policy; errors surface as `OutfitError::Parsing80ColumnFileError`.



### Breaking Changes
- **`TrajectorySet::new_from_vec` and `add_from_vec` signatures changed**:
  - **Before**
    ```rust
    fn new_from_vec(
        env_state: &mut Outfit,
        object_number: &str,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    ) -> Self;

    fn add_from_vec(
        &mut self,
        env_state: &mut Outfit,
        object_number: &str,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    );
    ```
  - **After**
    ```rust
    fn new_from_vec(
        env_state: &mut Outfit,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    ) -> Result<Self, OutfitError>
    where
        Self: Sized;

    fn add_from_vec(
        &mut self,
        env_state: &mut Outfit,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    ) -> Result<(), OutfitError>;
    ```
  - **Migration note**:
    - The `object_number` parameter was removed; the object identity is now taken from `batch.trajectory_id`.
    - Error handling switched to `Result<..., OutfitError>`.
    - Typical update:
      ```rust
      // Before
      let mut ts = TrajectorySet::new_from_vec(&mut env, "33803", &batch, observer);

      // After
      let mut ts = TrajectorySet::new_from_vec(&mut env, &batch, observer)?;
      ```

- **`observation_from_batch` now populates all trajectories**:
  - **Before**: returned `Observations` for a single trajectory.
    ```rust
    pub(crate) fn observation_from_batch(
        env_state: &mut Outfit,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    ) -> Observations
    ```
  - **After**: returns `Result<(), OutfitError>` and appends observations directly into a `TrajectorySet`, grouping by `batch.trajectory_id`.
    ```rust
    pub(crate) fn observation_from_batch(
        trajectories: &mut TrajectorySet,
        env_state: &mut Outfit,
        batch: &ObservationBatch<'_>,
        observer: Arc<Observer>,
    ) -> Result<(), OutfitError>
    ```
  - **Migration note**:
    - If you previously did:
      ```rust
      let obs = observation_from_batch(&mut env, &batch, observer);
      ts.insert(object_number, obs);
      ```
    - You should now do:
      ```rust
      observation_from_batch(&mut ts, &mut env, &batch, observer)?;
      ```
- **`estimate_best_orbit` now returns a *definite* solution on `Ok`**
  This cascades to batch outcomes: `FullOrbitResult` holds `Result<(GaussResult, f64), OutfitError>` (no `Option`).
  - **Migration**:
    ```rust
    // Before:
    match results.get(&obj) {
        Some(Ok((Some(g), rms))) => { /* use */ }
        Some(Ok((None, _)))      => { /* no solution */ }
        Some(Err(e))            => { /* error */ }
        _ => {}
    }

    // After:
    match results.get(&obj) {
        Some(Ok((g, rms))) => { /* always a valid orbit */ }
        Some(Err(e))       => { /* error (includes no-solution cases) */ }
        _ => {}
    }
    ```
- **Ingestion from in-memory batches**  
  `TrajectoryFile::{new_from_vec, add_from_vec}` switched to `Result<…>` and derive object IDs from `ObservationBatch::trajectory_id`.  
  `observation_from_batch` now appends **all** trajectories found in the batch into a provided `&mut TrajectorySet`.


### Notes
- Iteration order for `BiMap`/`Observatories` is hash-based and not guaranteed to be stable; switch to `indexmap` if deterministic insertion order is required.
- With `ObjectNumber: Ord`, you can now sort keys for stable iteration in tests and reports:
  ```rust
  let mut keys: Vec<_> = traj_set.keys().cloned().collect();
  keys.sort();

---

## [1.0.0] - 2025-09-04

### Added
- Extensive new tests across the codebase, including:
  - Property-based testing (proptest) for critical functions: ephemeris computation, velocity correction, universal Kepler solver, and orbit determination
  - Unit and integration tests for observation parsing (80-column, ADES, Parquet), JPL ephemeris, and error models
  - Test data files for real and synthetic observations
- Support for RMS (root mean square) error estimation for 80-column files, with automatic error parsing from MPC format
- JPL ephemeris file reading:
  - Support for both HORIZON and NAIF/SPICE binary formats
  - Interpolation and extraction of solar system body positions
- Parquet file reading for batch observations, with optimized batch loading and error assignment
- ADES (XML) file reading and parsing, supporting both structured and flat ADES formats
- Observer management:
  - Build observers from MPC code or custom coordinates
  - New observer struct and observatory registry
- CI checks for clippy and fmt, and pre-commit hooks for code quality
- Batch processing and benchmarking infrastructure using Criterion
- Equinoctial elements and conversion utilities:
  - Conversion between Keplerian and equinoctial elements
  - Two-body solver and Jacobian computation for equinoctial elements
- Progress indicators (feature-gated): optional real-time progress bars with `indicatif` and loop performance measurement via `IterTimer`
- Extensive documentation:
  - Unified docstrings in English with *Arguments*, *Return*, and *See also* sections
  - Examples integrated directly in Rustdoc (e.g. with `cfg(feature = "jpl-download")`)
- Examples folder: runnable end-to-end examples (`examples/parquet_to_orbit.rs`, `examples/iod.rs`) to demonstrate usage

### Changed
- Major refactor of `kepler.rs` (Keplerian motion, universal variable solver, anomaly conversion), `orb_elem.rs`, `equinoctial_element.rs`, and `initial_orbit_determination/gauss.rs` for clarity, maintainability, and performance
- Refactor and modularization of the orbit determination pipeline: moved and split code into `initial_orbit_determination/`, `keplerian_element.rs`, and `equinoctial_element.rs`
- Refactor and modularization of the observation handling: split `observations.rs` into `observations/mod.rs`, `observations/ades_reader.rs`, `observations/parquet_reader.rs`, `observations/trajectory_ext.rs`, and `observations/observations_ext.rs`
- Refactor and modularization of observer management: new `observers/` folder with `mod.rs`, `bimap.rs`, and `observatories.rs`
- Refactor and improvement of reference frame and rotation utilities in `ref_system.rs`
- Refactor and improvement of error models in `error_models/` and `outfit_errors.rs`
- Refactor and improvement of JPL ephemeris handling: new `jpl_ephem/` folder with submodules for HORIZON and NAIF file support
- Refactor and improve documentation throughout the codebase
- Refactor and optimize triplet selection and Gauss IOD routines
- Refactor and optimize use of nalgebra for vector/matrix operations
- Refactor for better performance and code clarity
- Update README and license (now CeCILL-C)
- Make almost everything public for documentation purposes
- Benchmarks: improved Criterion benches, especially for `prelim_orbit`
- Error handling: switched fully to [`thiserror`] with `#[from]` conversions and improved error messages
- Profiles: added optimized `[profile.bench]` with `required-features = ["jpl-download"]`

### Fixed
- Fix and improve documentation links
- Fix unwraps in production code
- Improve error reporting and handling
- Test infrastructure: fixed JPL-dependent tests by clarifying ephemeris file requirements and adding fallback
- Cargo manifest: audited and removed unused dependencies (via `cargo-udeps`)

### Removed
- Remove dead and unused code

### Security
- No security fixes in this release

---

For a full commit history, see the repository log between `main` and `release-1.0.0`.
