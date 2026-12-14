//! Gauss method of initial orbit determination.
//!
//! The method computes an orbit from three observations: it solves a
//! degree-8 polynomial for the topocentric distance at the central epoch,
//! rebuilds the three heliocentric positions, estimates the velocity with
//! Gibbs' formula and refines the state iteratively.
//!
//! * [`Gauss`] – The method, implementing [`IODMethod`] and
//!   [`TripletIODMethod`]: pass it to any fitting entry point.
//! * [`GaussParams`] / [`GaussBuilder`] – Its settings.
//! * [`GaussResult`] – Its solution for one triplet (preliminary or
//!   corrected orbit).
//! * [`GaussObs`] – The solver for one triplet, for advanced use.

pub mod params;
pub mod result;
pub mod solver;

pub use params::{GaussBuilder, GaussParams, GaussSolverParams};
pub use result::GaussResult;
pub use solver::GaussObs;

use photom::observation_dataset::observation::Observation;
use rand::Rng;

use crate::{
    constants::FitOrbitResult,
    initial_orbit_determination::{
        common::{
            params::{DatasetPreparation, MonteCarlo, RmsWindow, TripletSelection},
            triplet_driver::{estimate_best_orbit_over_triplets, TripletIODMethod},
            triplets::ObsTriplet,
        },
        method::{IODContext, IODMethod},
    },
    orbit_type::OrbitalElements,
    OutfitError,
};

/// The Gauss IOD method with its settings.
///
/// ```rust
/// use outfit::initial_orbit_determination::gauss::Gauss;
///
/// // Defaults
/// let gauss = Gauss::default();
///
/// // Custom settings, validated by `build`
/// let gauss = Gauss::builder()
///     .n_noise_realizations(10)
///     .noise_scale(1.1)
///     .max_triplets(30)
///     .build()
///     .unwrap();
/// ```
///
/// See also
/// ------------
/// * [`FitIOD`](crate::FitIOD) – Fit every trajectory of a dataset.
/// * [`Gauss::solve_triplet`](TripletIODMethod::solve_triplet) and
///   [`Gauss::solve_all`] – Solve a single triplet.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Gauss {
    params: GaussParams,
}

impl Gauss {
    /// Method with the given settings.
    ///
    /// Return
    /// ----------
    /// * The method, or the [`OutfitError::InvalidIODParameter`] of the first
    ///   invalid setting (see [`GaussParams::validate`]).
    pub fn new(params: GaussParams) -> Result<Self, OutfitError> {
        params.validate()?;
        Ok(Self { params })
    }

    /// Builder starting from the default settings.
    pub fn builder() -> GaussBuilder {
        GaussBuilder::new()
    }

    /// Settings of the method.
    pub fn params(&self) -> &GaussParams {
        &self.params
    }

    /// Every admissible Gauss solution of one triplet, in discovery order
    /// (at most `max_tested_solutions`).
    ///
    /// [`TripletIODMethod::solve_triplet`] picks one of them (the first
    /// corrected orbit, else the first preliminary one).
    pub fn solve_all(&self, triplet: &ObsTriplet) -> Result<Vec<GaussResult>, OutfitError> {
        GaussObs::from(triplet).prelim_orbit_all(&self.params)
    }
}

impl IODMethod for Gauss {
    type Solution = GaussResult;

    fn preparation(&self) -> &DatasetPreparation {
        &self.params.preparation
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
        FitOrbitResult::IODGauss((solution, rms))
    }
}

impl TripletIODMethod for Gauss {
    fn triplet_selection(&self) -> &TripletSelection {
        &self.params.triplets
    }

    fn monte_carlo(&self) -> &MonteCarlo {
        &self.params.monte_carlo
    }

    fn rms_window(&self) -> &RmsWindow {
        &self.params.rms_window
    }

    fn solve_triplet(&self, triplet: &ObsTriplet) -> Result<GaussResult, OutfitError> {
        GaussObs::from(triplet).prelim_orbit(&self.params)
    }

    fn orbit_of(solution: &GaussResult) -> &OrbitalElements {
        solution.get_orbit()
    }
}

#[cfg(test)]
mod best_orbit_tests {
    use super::*;

    use approx::{assert_abs_diff_eq, assert_relative_eq};
    use rand::{rngs::StdRng, SeedableRng};

    use crate::{
        cache::OutfitCache,
        initial_orbit_determination::common::{
            scoring::{score_orbit, test_obs_ext::*},
            triplets::generate_triplets,
        },
        test_fixture::{JPL_EPHEM_HORIZON, UT1_PROVIDER},
        KeplerianElements,
    };

    /// Gauss settings of the best-orbit tests.
    fn best_orbit_gauss(n_obs: usize) -> Gauss {
        Gauss::builder()
            .n_noise_realizations(5)
            .max_obs_for_triplets(n_obs)
            .build()
            .unwrap()
    }

    /// Run `estimate_best_orbit` on K09R05F with a seeded generator.
    fn estimate_best_orbit_2015ab(
        traj: &[&Observation],
        cache: &OutfitCache,
        seed: u64,
    ) -> FitOrbitResult {
        let mut rng = StdRng::seed_from_u64(seed);
        best_orbit_gauss(traj.len())
            .fit_observations(traj, &IODContext::new(cache, &JPL_EPHEM_HORIZON), &mut rng)
            .unwrap()
    }

    /// Keplerian elements of a best-orbit result.
    fn keplerian_of(result: &FitOrbitResult) -> KeplerianElements {
        result
            .orbital_elements()
            .to_keplerian()
            .unwrap()
            .as_keplerian()
            .unwrap()
    }

    /// The best orbit scores at least as well as the Gauss orbit of every
    /// unperturbed triplet, since each triplet is tried without noise first.
    #[test]
    fn test_best_orbit_is_not_worse_than_any_unperturbed_triplet() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();
        let gauss = best_orbit_gauss(traj.len());
        let params = gauss.params();
        let ctx = IODContext::new(&cache, &JPL_EPHEM_HORIZON);

        let best_quality = estimate_best_orbit_2015ab(&traj, &cache, 42).orbit_quality();
        assert!(
            best_quality.is_finite() && best_quality > 0.0,
            "quality = {best_quality}"
        );

        let mut n_scored = 0;
        for triplet in generate_triplets(&traj, &cache, &params.triplets) {
            let Ok(solution) = gauss.solve_triplet(&triplet) else {
                continue;
            };
            let equinoctial = solution
                .get_orbit()
                .to_equinoctial()
                .unwrap()
                .as_equinoctial()
                .unwrap();
            let Ok(rms) = score_orbit(
                &traj,
                &ctx,
                &triplet,
                &equinoctial,
                &params.rms_window,
                None,
            ) else {
                continue;
            };
            n_scored += 1;
            assert!(
                best_quality <= rms * (1.0 + 1e-12),
                "best quality {best_quality} is worse than the unperturbed triplet {:?} ({rms})",
                triplet.idx_obs
            );
        }
        assert!(n_scored > 0, "no unperturbed triplet could be scored");
    }

    /// The best orbit is close to the reference orbit of 2015 AB, within
    /// tolerances meaningful for a Gauss preliminary orbit.
    #[test]
    fn test_best_orbit_is_close_to_reference_orbit() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();

        let orbit = keplerian_of(&estimate_best_orbit_2015ab(&traj, &cache, 42));
        let reference = reference_orbit_2015ab();

        assert_relative_eq!(
            orbit.semi_major_axis,
            reference.semi_major_axis,
            max_relative = 1e-3
        );
        assert_abs_diff_eq!(orbit.eccentricity, reference.eccentricity, epsilon = 1e-3);
        assert_abs_diff_eq!(orbit.inclination, reference.inclination, epsilon = 1e-3);
        assert_abs_diff_eq!(
            orbit.ascending_node_longitude,
            reference.ascending_node_longitude,
            epsilon = 1e-3
        );
        assert_abs_diff_eq!(
            orbit.periapsis_argument,
            reference.periapsis_argument,
            epsilon = 1e-3
        );
        assert_abs_diff_eq!(orbit.mean_anomaly, reference.mean_anomaly, epsilon = 1e-3);
        assert_abs_diff_eq!(
            orbit.reference_epoch,
            reference.reference_epoch,
            epsilon = 0.1
        );
    }

    /// The same seed gives bit-identical results on the same machine.
    #[test]
    fn test_best_orbit_is_reproducible_with_same_seed() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();

        let first = estimate_best_orbit_2015ab(&traj, &cache, 42);
        let second = estimate_best_orbit_2015ab(&traj, &cache, 42);

        assert_eq!(
            first.orbit_quality().to_bits(),
            second.orbit_quality().to_bits()
        );
        assert_eq!(first.orbital_elements(), second.orbital_elements());
    }

    /// Regression value of the best-orbit quality, computed with the in-house
    /// reader.
    #[cfg(feature = "ephem-builtin")]
    #[test]
    fn test_best_orbit_quality_regression_value() {
        let dataset = corrected_dataset_2015ab();
        let traj = dataset
            .materialize_trajectory("K09R05F")
            .unwrap()
            .collect_into_vec();
        let cache = OutfitCache::build(&dataset, &JPL_EPHEM_HORIZON, &UT1_PROVIDER, true).unwrap();

        let quality = estimate_best_orbit_2015ab(&traj, &cache, 42).orbit_quality();

        assert_relative_eq!(
            quality,
            222.16583132287812,
            max_relative = REGRESSION_MAX_RELATIVE
        );
    }
}
