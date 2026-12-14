//! Best-orbit search shared by the triplet-based IOD methods.
//!
//! A triplet-based method only has to solve one triplet
//! ([`TripletIODMethod::solve_triplet`]). The search around it is the same
//! for every such method and lives in [`estimate_best_orbit_over_triplets`]:
//!
//! 1. select the best-ranked triplets of the trajectory
//!    ([`generate_triplets`]);
//! 2. for each triplet, solve the measured triplet and then
//!    `n_noise_realizations` noisy copies of it
//!    ([`ObsTriplet::realizations_iter`]);
//! 3. score every solution on the observations around its triplet
//!    ([`score_orbit`]), skipping a candidate as soon as it cannot beat the
//!    best score so far;
//! 4. return the solution with the lowest score.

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
    let triplets = generate_triplets(observations, ctx.cache, selection);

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

    // +∞ avoids an Option in the hot path.
    let mut best_rms = f64::INFINITY;
    let mut best_solution: Option<M::Solution> = None;

    // Last failure, reported if no candidate succeeds.
    let mut last_error: Option<OutfitError> = None;

    let mut n_attempts: usize = 0;

    for triplet in triplets {
        let (error_ra, error_dec) = extract_errors(observations, triplet.idx_obs);

        // The measured triplet first, then its noisy copies.
        for realization in triplet.realizations_iter(
            &error_ra,
            &error_dec,
            monte_carlo.n_noise_realizations,
            monte_carlo.noise_scale,
            rng,
        ) {
            n_attempts += 1;

            let solution = match method.solve_triplet(&realization) {
                Ok(solution) => solution,
                Err(e) => {
                    last_error = Some(e);
                    continue;
                }
            };

            let equinoctial_elements = M::orbit_of(&solution)
                .to_equinoctial()?
                .as_equinoctial()
                .ok_or(OutfitError::InvalidConversion(
                    "Conversion to equinoctial elements failed".to_string(),
                ))?;

            let rms = match score_orbit(
                observations,
                ctx,
                &realization,
                &equinoctial_elements,
                window,
                Some(best_rms),
            ) {
                Ok(v) if v.is_finite() => v,
                Ok(v) => {
                    last_error = Some(OutfitError::NonFiniteScore(v));
                    continue;
                }
                Err(e) => {
                    last_error = Some(e);
                    continue;
                }
            };

            if rms < best_rms {
                best_rms = rms;
                best_solution = Some(solution);
            }
        }
    }

    if let Some(solution) = best_solution {
        Ok((solution, best_rms))
    } else {
        let root_cause = match last_error {
            Some(e) => e,
            None => panic!("In estimate_best_orbit: no error captured but best_orbit is None, this should not happen"),
        };
        Err(OutfitError::NoViableOrbit {
            cause: Box::new(root_cause),
            attempts: n_attempts,
        })
    }
}
