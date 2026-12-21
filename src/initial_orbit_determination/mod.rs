//! # Initial Orbit Determination (IOD)
//!
//! Compute a preliminary orbit for each trajectory of an
//! [`ObsDataset`](photom::observation_dataset::ObsDataset), with no prior
//! knowledge of the object. The orbit can be used as is, or as the starting
//! point of a least-squares fit ([`FitLSQ`](crate::FitLSQ)).
//!
//! ## Methods
//!
//! An IOD method is a type that implements [`IODMethod`]. Every entry point of
//! this module is generic over it, so a new method plugs into the whole API
//! (one-call fits, [`PreparedDataset`], [`FitLSQ`](crate::FitLSQ)) without
//! any other change.
//!
//! | Method | Type | Parameters |
//! |---|---|---|
//! | Gauss (three observations) | [`gauss::Gauss`] | [`gauss::GaussParams`], built with [`gauss::Gauss::builder`] |
//!
//! ## Pipeline of a triplet-based method (Gauss)
//!
//! 1. **Dataset preparation**: error model, per-batch RMS correction of the
//!    uncertainties ([`DatasetPreparation`](common::params::DatasetPreparation)),
//!    observer positions cached.
//! 2. **Triplet selection**: candidate sets of three observations, ranked by
//!    spacing ([`TripletSelection`](common::params::TripletSelection),
//!    [`generate_triplets`](common::triplets::generate_triplets)).
//! 3. **Monte Carlo noise**: once the measured triplets are solved, each
//!    triplet gets noisy copies drawn from the astrometric uncertainties,
//!    unless the best measured orbit already scores below
//!    `skip_noise_below_rms`
//!    ([`MonteCarlo`](common::params::MonteCarlo),
//!    [`ObsTriplet::realizations_iter`](common::triplets::ObsTriplet::realizations_iter)).
//! 4. **Solving**: the method computes an orbit for each realization; Gauss
//!    filters it with [`OrbitFilter`](common::params::OrbitFilter) and
//!    [`GaussSolverParams`](gauss::GaussSolverParams).
//! 5. **Scoring**: each orbit is scored by its RMS residual over a window of the
//!    arc around the triplet ([`RmsWindow`](common::params::RmsWindow),
//!    [`score_orbit`](common::scoring::score_orbit)); the lowest RMS wins
//!    ([`estimate_best_orbit_over_triplets`](common::triplet_driver::estimate_best_orbit_over_triplets)).
//!
//! ## Three levels of API
//!
//! All levels share the same code and give the same results: level 1 is a loop
//! over level 2, and level 2 calls the level 3 building blocks. Everything is
//! available from [`prelude`].
//!
//! ### Level 1: one call
//!
//! [`FitIOD`] on an [`ObsDataset`](photom::observation_dataset::ObsDataset):
//! `fit_iod` (one trajectory), `fit_full_iod` (all of them), and
//! `fit_full_iod_parallel` with the `parallel` feature.
//!
//! ```rust,no_run
//! use outfit::initial_orbit_determination::prelude::*;
//! # fn run(
//! #     dataset: photom::observation_dataset::ObsDataset,
//! #     jpl: &outfit::JPLEphem,
//! #     ut1: &hifitime::ut1::Ut1Provider,
//! # ) -> Result<(), outfit::OutfitError> {
//! use photom::observer::error_model::ObsErrorModel;
//! use rand::{rngs::StdRng, SeedableRng};
//!
//! let gauss = Gauss::builder()
//!     .n_noise_realizations(10)
//!     .max_obs_for_triplets(50)
//!     .max_triplets(30)
//!     .build()?;
//!
//! let mut rng = StdRng::seed_from_u64(42);
//! let orbits = dataset.fit_full_iod(&gauss, jpl, ut1, ObsErrorModel::FCCT14, &mut rng)?;
//! # Ok(())
//! # }
//! ```
//!
//! ### Level 2: prepare once, fit on demand
//!
//! [`PreparedDataset`] keeps the prepared dataset and its cache. Fit one
//! trajectory, stream all of them without building a map, or fit
//! observations you selected yourself (sub-arc, merged tracklets…).
//!
//! ```rust,no_run
//! use outfit::initial_orbit_determination::prelude::*;
//! # fn run(
//! #     dataset: photom::observation_dataset::ObsDataset,
//! #     jpl: &outfit::JPLEphem,
//! #     ut1: &hifitime::ut1::Ut1Provider,
//! # ) -> Result<(), outfit::OutfitError> {
//! use photom::observer::error_model::ObsErrorModel;
//! use rand::{rngs::StdRng, SeedableRng};
//!
//! let gauss = Gauss::default();
//! let mut rng = StdRng::seed_from_u64(42);
//! let prepared = PreparedDataset::new(
//!     dataset,
//!     jpl,
//!     ut1,
//!     ObsErrorModel::FCCT14,
//!     gauss.preparation(),
//!     &mut rng,
//! )?;
//!
//! // Stream every trajectory.
//! for (traj_id, result) in prepared.fit_iter(&gauss)? {
//!     println!("{traj_id:?}: {:?}", result.map(|r| r.orbit_quality()));
//! }
//!
//! // Fit a hand-picked subset of one trajectory (sorted by time).
//! let observations = prepared.trajectory(&"K09R05F".into())?;
//! let first_ten = &observations[..10.min(observations.len())];
//! let (solution, rms) = gauss.estimate_best_orbit(first_ten, &prepared.context(), &mut rng)?;
//! # Ok(())
//! # }
//! ```
//!
//! ### Level 3: building blocks
//!
//! Assemble your own loop: external triplet sources
//! ([`ObsTriplet::new`](common::triplets::ObsTriplet::new)), every admissible
//! Gauss root ([`Gauss::solve_all`](gauss::Gauss::solve_all)), custom scoring.
//!
//! ```rust,no_run
//! use outfit::initial_orbit_determination::prelude::*;
//! # fn run(prepared: &PreparedDataset<'_>) -> Result<(), outfit::OutfitError> {
//! use rand::{rngs::StdRng, SeedableRng};
//!
//! let gauss = Gauss::default();
//! let params = gauss.params();
//! let ctx = prepared.context();
//! let observations = prepared.trajectory(&"K09R05F".into())?;
//! let mut rng = StdRng::seed_from_u64(42);
//!
//! for triplet in generate_triplets(&observations, ctx.cache, &params.triplets)? {
//!     let (err_ra, err_dec) = extract_errors(&observations, triplet.idx_obs);
//!     let realizations = triplet.realizations_iter(
//!         &err_ra,
//!         &err_dec,
//!         params.monte_carlo.n_noise_realizations,
//!         params.monte_carlo.noise_scale,
//!         &mut rng,
//!     );
//!     for realization in realizations {
//!         for solution in gauss.solve_all(&realization)? {
//!             println!("{}", solution.get_orbit());
//!         }
//!     }
//! }
//! # Ok(())
//! # }
//! ```
//!
//! ## See also
//!
//! * [`FitLSQ`](crate::FitLSQ) – least-squares refinement seeded by any [`IODMethod`].
//! * [`gauss`] – the Gauss solver, its parameters and its result type.
//! * [`common`] – building blocks shared by every method.

pub mod api;
pub mod common;
pub mod gauss;
pub mod method;
pub mod prelude;
pub mod prepared;

pub use api::FitIOD;
pub use method::{IODContext, IODMethod};
pub use prepared::PreparedDataset;
