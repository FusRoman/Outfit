//! Best-orbit search shared by the triplet-based IOD methods.
//!
//! A triplet-based method only has to solve one triplet
//! ([`TripletIODMethod::solve_triplet`]). The search around it is the same
//! for every such method and lives in [`estimate_best_orbit_over_triplets`]:
//!
//! 1. select the best-ranked triplets of the trajectory
//!    ([`generate_triplets`]);
//! 2. solve every measured triplet;
//! 3. unless the best of them already scores below
//!    [`MonteCarlo::skip_noise_below_rms`], solve `n_noise_realizations`
//!    noisy copies of each triplet ([`ObsTriplet::realizations_iter`]);
//! 4. score every solution on the observations around its triplet
//!    ([`score_orbit`]), skipping a candidate as soon as it cannot beat the
//!    best score so far;
//! 5. return the solution with the lowest score.

use photom::observation_dataset::observation::Observation;
use rand::Rng;

use crate::{
    initial_orbit_determination::{
        common::{
            params::{MonteCarlo, RmsWindow, TripletSelection},
            scoring::{extract_errors, score_orbit},
            triplets::{generate_triplets, ObsTriplet},
        },
        method::{IODContext, IODMethod},
    },
    orbit_type::OrbitalElements,
    OutfitError,
};

/// An IOD method that computes an orbit from three observations.
///
/// Implementing this trait gives the method the shared best-orbit search
/// [`estimate_best_orbit_over_triplets`]; its
/// [`IODMethod::estimate_best_orbit`] can then simply call it.
pub trait TripletIODMethod: IODMethod {
    /// Which triplets of a trajectory are tried.
    fn triplet_selection(&self) -> &TripletSelection;

    /// How many noisy copies of each triplet are tried.
    fn monte_carlo(&self) -> &MonteCarlo;

    /// Which observations score a candidate orbit.
    fn rms_window(&self) -> &RmsWindow;

    /// Solve one (possibly noisy) triplet.
    ///
    /// Return
    /// ----------
    /// * The method's solution, or the reason this triplet has none. An error
    ///   here does not stop the search: the next candidate is tried.
    fn solve_triplet(&self, triplet: &ObsTriplet) -> Result<Self::Solution, OutfitError>;

    /// Orbit carried by a solution, used to score it.
    fn orbit_of(solution: &Self::Solution) -> &OrbitalElements;
}

/// Best orbit of a trajectory for a triplet-based method.
///
/// See the [module documentation](self) for the steps.
///
/// Arguments
/// -----------------
/// * `method` – The method and its settings.
/// * `observations` – The trajectory, sorted by increasing time.
/// * `ctx` – Cache and ephemeris.
/// * `rng` – Source of the Monte Carlo noise.
///
/// Return
/// ----------
/// * The best solution and its RMS score.
/// * [`OutfitError::NoFeasibleTriplets`] if no triplet satisfies the
///   selection settings.
/// * [`OutfitError::NoViableOrbit`] if no candidate could be solved and
///   scored; it carries the last underlying error and the number of attempts.
/// * The error of a failed conversion to equinoctial elements, immediately.
pub fn estimate_best_orbit_over_triplets<M: TripletIODMethod + ?Sized>(
    method: &M,
    observations: &[&Observation],
    ctx: &IODContext<'_>,
    rng: &mut impl Rng,
) -> Result<(M::Solution, f64), OutfitError> {
    let selection = method.triplet_selection();
    let monte_carlo = method.monte_carlo();
    let window = method.rms_window();

    // Best-ranked triplets first.
    let triplets = generate_triplets(observations, ctx.cache, selection)?;

    if triplets.is_empty() {
        let span = if observations.is_empty() {
            0.0
        } else {
            observations.last().unwrap().mjd_tt() - observations.first().unwrap().mjd_tt()
        };
        return Err(OutfitError::NoFeasibleTriplets {
            span,
            n_obs: observations.len(),
            dt_min: selection.dt_min,
            dt_max: selection.dt_max_triplet,
        });
    }

    let mut search = BestCandidate::<M>::new();

    // Pass 1: every measured triplet. It draws no noise.
    for triplet in &triplets {
        search.try_candidate(method, observations, ctx, window, triplet);
    }

    // Pass 2: the noisy copies, unless a measured triplet already gave a good
    // enough orbit. The noise is drawn in the same order as a single pass
    // over each triplet and its copies would draw it.
    let measured_is_good_enough = search.best_rms < monte_carlo.skip_noise_below_rms;
    if !measured_is_good_enough {
        for triplet in triplets {
            let (error_ra, error_dec) = extract_errors(observations, triplet.idx_obs);
            for realization in triplet
                .realizations_iter(
                    &error_ra,
                    &error_dec,
                    monte_carlo.n_noise_realizations,
                    monte_carlo.noise_scale,
                    rng,
                )
                .skip(1)
            {
                search.try_candidate(method, observations, ctx, window, &realization);
            }
        }
    }

    search.finish()
}

/// Best candidate found so far by [`estimate_best_orbit_over_triplets`].
struct BestCandidate<M: TripletIODMethod + ?Sized> {
    /// +∞ until a candidate is scored; avoids an Option in the hot path.
    best_rms: f64,
    best_solution: Option<M::Solution>,
    /// Last failure, reported if no candidate succeeds.
    last_error: Option<OutfitError>,
    n_attempts: usize,
}

impl<M: TripletIODMethod + ?Sized> BestCandidate<M> {
    fn new() -> Self {
        Self {
            best_rms: f64::INFINITY,
            best_solution: None,
            last_error: None,
            n_attempts: 0,
        }
    }

    /// Solve and score one (possibly noisy) triplet, and keep it if it beats
    /// the best candidate. A failure is recorded and the search goes on.
    fn try_candidate(
        &mut self,
        method: &M,
        observations: &[&Observation],
        ctx: &IODContext<'_>,
        window: &RmsWindow,
        realization: &ObsTriplet,
    ) {
        self.n_attempts += 1;

        let solution = match method.solve_triplet(realization) {
            Ok(solution) => solution,
            Err(e) => {
                self.last_error = Some(e);
                return;
            }
        };

        // A candidate without an equinoctial form (parabolic orbit, …)
        // cannot be scored: skip it, like a failed solve.
        let equinoctial_elements = match M::orbit_of(&solution)
            .to_equinoctial()
            .map(|orbit| orbit.as_equinoctial())
        {
            Ok(Some(elements)) => elements,
            Ok(None) => {
                self.last_error = Some(OutfitError::InvalidConversion(
                    "Conversion to equinoctial elements failed".to_string(),
                ));
                return;
            }
            Err(e) => {
                self.last_error = Some(e);
                return;
            }
        };

        let rms = match score_orbit(
            observations,
            ctx,
            realization,
            &equinoctial_elements,
            window,
            Some(self.best_rms),
        ) {
            Ok(v) if v.is_finite() => v,
            Ok(v) => {
                self.last_error = Some(OutfitError::NonFiniteScore(v));
                return;
            }
            Err(e) => {
                self.last_error = Some(e);
                return;
            }
        };

        if rms < self.best_rms {
            self.best_rms = rms;
            self.best_solution = Some(solution);
        }
    }

    /// The best candidate, or why there is none.
    fn finish(self) -> Result<(M::Solution, f64), OutfitError> {
        if let Some(solution) = self.best_solution {
            Ok((solution, self.best_rms))
        } else {
            let root_cause = match self.last_error {
                Some(e) => e,
                None => panic!("In estimate_best_orbit: no error captured but best_orbit is None, this should not happen"),
            };
            Err(OutfitError::NoViableOrbit {
                cause: Box::new(root_cause),
                attempts: self.n_attempts,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use rand::{rngs::StdRng, SeedableRng};

    use super::*;
    use crate::{
        cache::OutfitCache,
        constants::FitOrbitResult,
        initial_orbit_determination::{
            common::{params::DatasetPreparation, scoring::test_obs_ext::corrected_dataset_2015ab},
            gauss::{Gauss, GaussResult},
        },
        orbit_type::cometary_element::CometaryElements,
        test_fixture::{JPL_EPHEM_HORIZON, UT1_PROVIDER},
    };

    /// Gauss, except that its first solution is a parabolic orbit, which has
    /// no equinoctial form.
    struct FirstSolutionParabolic {
        gauss: Gauss,
        calls: AtomicUsize,
    }

    impl IODMethod for FirstSolutionParabolic {
        type Solution = GaussResult;

        fn preparation(&self) -> &DatasetPreparation {
            self.gauss.preparation()
        }

        fn estimate_best_orbit(
            &self,
            observations: &[&Observation],
            ctx: &IODContext<'_>,
            rng: &mut impl Rng,
        ) -> Result<(GaussResult, f64), OutfitError> {
            estimate_best_orbit_over_triplets(self, observations, ctx, rng)
        }

        fn into_fit_result(solution: GaussResult, rms: f64) -> FitOrbitResult {
            Gauss::into_fit_result(solution, rms)
        }
    }

    impl TripletIODMethod for FirstSolutionParabolic {
        fn triplet_selection(&self) -> &TripletSelection {
            self.gauss.triplet_selection()
        }

        fn monte_carlo(&self) -> &MonteCarlo {
            self.gauss.monte_carlo()
        }

        fn rms_window(&self) -> &RmsWindow {
            self.gauss.rms_window()
        }

        fn solve_triplet(&self, triplet: &ObsTriplet) -> Result<GaussResult, OutfitError> {
            if self.calls.fetch_add(1, Ordering::Relaxed) == 0 {
                return Ok(GaussResult::PrelimOrbit(OrbitalElements::Cometary {
                    elements: CometaryElements {
                        reference_epoch: triplet.time[1],
                        perihelion_distance: 1.0,
                        eccentricity: 1.0,
                        inclination: 0.1,
                        ascending_node_longitude: 0.2,
                        periapsis_argument: 0.3,
                        true_anomaly: 0.4,
                    },
                    uncertainty: None,
                    covariance: None,
                }));
            }
            self.gauss.solve_triplet(triplet)
        }

        fn orbit_of(solution: &GaussResult) -> &OrbitalElements {
            solution.get_orbit()
        }
    }

    /// A candidate whose orbit cannot be scored is skipped: the search goes
    /// on with the other candidates instead of failing.
    #[test]
    fn test_unconvertible_candidate_does_not_stop_the_search() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();
        let method = FirstSolutionParabolic {
            gauss: Gauss::builder()
                .n_noise_realizations(2)
                .max_obs_for_triplets(traj.len())
                .build()
                .unwrap(),
            calls: AtomicUsize::new(0),
        };

        let result = method.estimate_best_orbit(
            &traj,
            &IODContext::new(&cache, &JPL_EPHEM_HORIZON),
            &mut StdRng::seed_from_u64(42),
        );

        let (solution, rms) = result.expect("the other candidates must still be tried");
        assert!(rms.is_finite());
        assert!(!matches!(
            solution.get_orbit(),
            OrbitalElements::Cometary { .. }
        ));
    }

    /// Gauss, counting its triplet solves.
    struct CountingGauss {
        gauss: Gauss,
        solves: AtomicUsize,
    }

    impl IODMethod for CountingGauss {
        type Solution = GaussResult;

        fn preparation(&self) -> &DatasetPreparation {
            self.gauss.preparation()
        }

        fn estimate_best_orbit(
            &self,
            observations: &[&Observation],
            ctx: &IODContext<'_>,
            rng: &mut impl Rng,
        ) -> Result<(GaussResult, f64), OutfitError> {
            estimate_best_orbit_over_triplets(self, observations, ctx, rng)
        }

        fn into_fit_result(solution: GaussResult, rms: f64) -> FitOrbitResult {
            Gauss::into_fit_result(solution, rms)
        }
    }

    impl TripletIODMethod for CountingGauss {
        fn triplet_selection(&self) -> &TripletSelection {
            self.gauss.triplet_selection()
        }

        fn monte_carlo(&self) -> &MonteCarlo {
            self.gauss.monte_carlo()
        }

        fn rms_window(&self) -> &RmsWindow {
            self.gauss.rms_window()
        }

        fn solve_triplet(&self, triplet: &ObsTriplet) -> Result<GaussResult, OutfitError> {
            self.solves.fetch_add(1, Ordering::Relaxed);
            self.gauss.solve_triplet(triplet)
        }

        fn orbit_of(solution: &GaussResult) -> &OrbitalElements {
            solution.get_orbit()
        }
    }

    /// Fit K09R05F with the given threshold; return the RMS and the number
    /// of triplet solves.
    fn fit_k09r05f(skip_noise_below_rms: f64) -> (f64, usize) {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();
        let method = CountingGauss {
            gauss: Gauss::builder()
                .n_noise_realizations(4)
                .skip_noise_below_rms(skip_noise_below_rms)
                .build()
                .unwrap(),
            solves: AtomicUsize::new(0),
        };
        let (_, rms) = method
            .estimate_best_orbit(
                &traj,
                &IODContext::new(&cache, &JPL_EPHEM_HORIZON),
                &mut StdRng::seed_from_u64(42),
            )
            .unwrap();
        (rms, method.solves.load(Ordering::Relaxed))
    }

    /// The noisy copies are tried only when the measured triplets score
    /// above the threshold, and they never worsen the result.
    #[test]
    fn test_noisy_copies_skipped_below_threshold() {
        let (rms_full, solves_full) = fit_k09r05f(0.0);
        let (rms_measured, solves_measured) = fit_k09r05f(f64::INFINITY);

        // Threshold 0: every triplet and its 4 noisy copies.
        assert_eq!(solves_full, 5 * solves_measured);
        assert!(rms_full <= rms_measured);

        // A threshold just above the measured-only RMS skips the noise; just
        // below, it does not.
        assert_eq!(
            fit_k09r05f(rms_measured * 1.001),
            (rms_measured, solves_measured)
        );
        assert_eq!(fit_k09r05f(rms_measured * 0.999), (rms_full, solves_full));
    }
}
