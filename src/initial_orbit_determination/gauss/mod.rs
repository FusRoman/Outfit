//! Gauss method of initial orbit determination.
//!
//! The method computes a heliocentric orbit from three astrometric
//! observations $(\alpha_i, \delta_i)$ at epochs $t_1 < t_2 < t_3$, with the
//! heliocentric observer positions $\mathbf{q}_i$ known.
//!
//! * [`Gauss`] – The method, implementing [`IODMethod`] and
//!   [`TripletIODMethod`]: pass it to any fitting entry point, or call
//!   [`Gauss::solve_all`] / [`TripletIODMethod::solve_triplet`] on one
//!   [`ObsTriplet`].
//! * [`GaussParams`] / [`GaussBuilder`] – Its settings.
//! * [`GaussResult`] – Its solution for one triplet (preliminary or
//!   corrected orbit).
//!
//! ## Algorithm
//!
//! Notation: $\hat{s}_i$ the unit line of sight at epoch $i$, $S$ the matrix
//! of the three lines of sight (one per column), $Q$ the matrix of observer
//! positions, $\rho_i$ the unknown topocentric distances, so that the
//! heliocentric positions are $\mathbf{r}_i = \mathbf{q}_i + \rho_i \hat{s}_i$.
//! $k$ is the Gaussian gravitational constant and $\tau_i = k\,(t_i - t_2)$.
//!
//! 1. **Coplanarity.** Two-body positions satisfy
//!    $c_1 \mathbf{r}_1 - \mathbf{r}_2 + c_3 \mathbf{r}_3 = 0$. Truncating the
//!    $f$–$g$ series at order 2 gives $c(r_2) = a + b / r_2^3$ with $a, b$
//!    functions of $\tau_1, \tau_3$ only.
//! 2. **Degree-8 polynomial.** Solving the coplanarity condition for
//!    $\rho_2$ and using $r_2 = |\mathbf{q}_2 + \rho_2 \hat{s}_2|$ gives
//!    $$r_2^8 + c_6\, r_2^6 + c_3\, r_2^3 + c_0 = 0.$$
//!    Descartes' rule of signs rules out triplets without a positive root;
//!    the other roots are found with the Aberth–Ehrlich method.
//! 3. **Positions.** For each real root $r_2$ in
//!    `[r2_min_au, r2_max_au]`, $\rho = -(S^{-1} Q c) \oslash c$ gives the
//!    three positions; a root with $\rho_2 <$ `min_rho2_au` is spurious. The
//!    central epoch is corrected for light time: $t_2 - \rho_2 / c_{light}$.
//! 4. **Velocity.** Gibbs' formula (Herrick–Gibbs form) estimates
//!    $\mathbf{v}_2$ from the three positions. Orbits beyond `max_ecc` or
//!    `max_perihelion_au` are rejected.
//! 5. **Correction.** The state is refined iteratively with exact $f$–$g$
//!    coefficients from the universal Kepler solution, until the positions
//!    change by less than `newton_eps` (relative). Each position
//!    $\mathbf{r}_i$ is where the object was at its emission epoch
//!    $t_i - \rho_i / c_{light}$, so the $f$–$g$ coefficients use the
//!    intervals between these emission epochs, recomputed from the current
//!    $\rho_i$ at each iteration. If the correction does not converge within
//!    `newton_max_it` iterations, or fails, the preliminary orbit is kept.
//! 6. **Selection.** Up to `max_tested_solutions` roots are solved;
//!    [`TripletIODMethod::solve_triplet`] returns the first corrected orbit,
//!    else the first preliminary one.
//!
//! The orbital elements are expressed in the ecliptic mean J2000 frame, at
//! the light-time corrected central epoch.
//!
//! ## References
//!
//! * Milani, A. & Gronchi, G. F. (2010), *Theory of Orbit Determination*,
//!   Cambridge University Press, chapter 9.
//! * The OrbFit software (`gaussn` routines), whose conventions this
//!   implementation follows, with one deliberate difference: OrbFit spaces
//!   the corrected positions by the intervals between the observation
//!   epochs. That biases the orbit by the change of light time between the
//!   observations (about 1e-4 in relative terms on the 2015 AB triplets of
//!   the tests), so the orbits of Outfit and OrbFit differ by that much.

pub mod params;
pub mod result;
pub(crate) mod solver;

pub use params::{GaussBuilder, GaussParams, GaussSolverParams};
pub use result::GaussResult;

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
    ///
    /// Return
    /// ----------
    /// * Between 1 and `max_tested_solutions` solutions.
    /// * [`OutfitError::GaussPrelimOrbitFailed`] if an input of the triplet is
    ///   not finite or two epochs are equal.
    /// * [`OutfitError::SingularDirectionMatrix`] if the three lines of sight
    ///   are coplanar.
    /// * [`OutfitError::PolynomialRootFindingFailed`] if the root finder
    ///   failed.
    /// * [`OutfitError::GaussNoRootsFound`] if no root gives an admissible
    ///   solution.
    pub fn solve_all(&self, triplet: &ObsTriplet) -> Result<Vec<GaussResult>, OutfitError> {
        solver::solve_all(triplet, &self.params)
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
        solver::solve(triplet, &self.params)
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
        for triplet in generate_triplets(&traj, &cache, &params.triplets).unwrap() {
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
    ///
    /// The value went from 225.9 to 2779 when the Gauss correction started
    /// spacing the positions by their emission epochs instead of the
    /// observation epochs. On noise-free observations computed from the
    /// differential-correction orbit of 2015 AB, the new intervals recover
    /// that orbit to 2e-8 in semi-major axis, against a bias of 2.5e-4 with
    /// the old ones. On the real observations the noise moves the Gauss
    /// orbits by about -6e-4 in semi-major axis, and the old bias happened to
    /// cancel part of it: the lower old value was a coincidence of this
    /// object, not a better orbit.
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
            2779.376883458566,
            max_relative = REGRESSION_MAX_RELATIVE
        );
    }
}
