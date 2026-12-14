#![allow(clippy::doc_overindented_list_items)]
//! Newton–Raphson solver for the universal Kepler equation.
//!
//! This module provides a safeguarded Newton–Raphson solver as the primary
//! solver for the universal Kepler equation. For a more robust but slower
//! alternative, see [`brent_dekker_solver`](crate::kepler::brent_dekker_solver).
//!
//! # Algorithm overview
//!
//! 1. **Initial guess** ([`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni)) — heuristic estimate of  $ \psi_0 $ ,
//!    or a caller-supplied warm start.
//! 2. **Newton–Raphson iteration** — repeated application of
//!    $\psi_{n+1} = \psi_n - K(\psi_n) / K'(\psi_n)$, where
//!
//!    $$K(\psi) = r_0 s_1(\psi, \alpha) + \sigma_0 s_2(\psi, \alpha)
//!      + s_3(\psi, \alpha) - \sqrt{\mu}\, \Delta t,$$
//!
//!    $$K'(\psi) = r_0 s_0(\psi, \alpha) + \sigma_0 s_1(\psi, \alpha)
//!      + s_2(\psi, \alpha).$$
//! 3. **Safeguards** — derivative guard, step limiter, sign-change damping.
//!
//! # Supported regimes
//!
//! * **Elliptic** ( $ \alpha < 0 $ ) and **Hyperbolic** ( $ \alpha > 0 $ ) motions.
//! * **Parabolic** ( $ \alpha = 0 $ ) is not handled and returns `None`.

use crate::kepler::UniversalKeplerSolution;

use super::kepler_equation::KeplerResidual;
use super::params::UniversalKeplerParams;
use super::stumpff::s_funct;

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

/// Maximum number of Newton–Raphson iterations before declaring non-convergence.
const MAX_NEWTON_ITERATIONS: usize = 50;

/// Maximum allowed step magnitude relative to the current  $ |\psi| $ :
///  $ |\Delta\psi| \leq k \cdot (1 + |\psi|) $ .
///
/// Prevents runaway updates on hyperbolic trajectories where  $ \psi $  can grow
/// rapidly.
const MAX_RELATIVE_STEP_FACTOR: f64 = 2.0;

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Solve the **universal Kepler equation** using a safeguarded Newton–Raphson
/// iteration, with an optional warm-start guess.
///
/// # Goal
///
/// Find the universal anomaly $\psi^*$ (AU$^{1/2}$) such that the residual
///
/// $$K(\psi) = r_0 s_1(\psi, \alpha) + \sigma_0 s_2(\psi, \alpha)
///   + s_3(\psi, \alpha) - \sqrt{\mu}\, \Delta t$$
///
/// vanishes. The universal anomaly  $ \psi $  parametrises the along-track
/// progress of a body regardless of orbit type, unifying the classical
/// anomalies (eccentric, hyperbolic, parabolic) into a single variable.
///
/// # Scientific background
///
/// The **universal-variable formulation** unifies elliptic and hyperbolic
/// motion in a single equation. The Stumpff-like functions  $ (s_0, s_1, s_2,
/// s_3) $  appear in the **Lagrange f–g series**, enabling position and velocity
/// propagation across conic regimes by combining geometry ( $ r_0 $ ,  $ \sigma_0 $ )
/// with dynamics ( $ \mu $ ,  $ \alpha $ ) and the time of flight  $ \Delta t $ .
///
/// The energy parameter $\alpha = (v_0^2 - 2\mu/r_0)/\mu = -1/a$ encodes the
/// orbit type:
///
/// | Regime | Condition | Shape |
/// |---|---|---|
/// | Elliptic |  $ \alpha < 0 $  | Closed orbit |
/// | Parabolic |  $ \alpha = 0 $  | Escape at exact escape velocity |
/// | Hyperbolic |  $ \alpha > 0 $  | Open, unbound trajectory |
///
/// # Numerical strategy
///
/// The solver pipeline proceeds in four steps:
///
/// 1. **Tolerance setup** — two tolerances are derived:
///    - Step tolerance: $\varepsilon_\psi$, the `convergency` field of
///      [`SolverParams`](crate::kepler::SolverParams) (default $100\varepsilon$),
///      controls convergence on $|\Delta\psi|$.
///    - Residual tolerance: $\varepsilon_K = 10\varepsilon \cdot (1 + |\sqrt{\mu}\,\Delta t|)$,
///      scale-aware to remain meaningful for both small and large flight times.
/// 2. **Orbit-type guard** — parabolic orbits ( $ \alpha = 0 $ ) are rejected
///    immediately.
/// 3. **Initial guess** ([`initial_psi`](crate::kepler::UniversalKeplerParams::initial_psi))
///    — uses the caller-supplied `psi_guess` (warm start) if it is finite and
///    has the sign of  $ \Delta t $ , otherwise falls back to
///    [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni).
/// 4. **Newton–Raphson loop** with three safeguards applied at each step:
///    - **Derivative guard** — if $|K'(\psi)|$ is too small or non-finite,
///       $ \psi $  is halved to escape a flat region.
///    - **Step limiter** —  $ |\Delta\psi| $  is capped at
///       $ k \cdot (1 + |\psi|) $  with  $ k = 2 $ , preventing overshooting on
///      hyperbolic trajectories.
///    - **Sign-change damping** — if the Newton step would cross zero while
///       $ \psi $  already has the sign of  $ \Delta t $ ,  $ \psi $  is halved
///      instead to avoid oscillations around  $ \psi = 0 $ .
///
/// # Convergence criteria
///
/// The iteration terminates as soon as either of the following holds:
///
/// - **Residual**: $|K(\psi)| \leq \varepsilon_K$;
/// - **Step**: $|\Delta\psi| \leq \varepsilon_\psi \cdot (1 + |\psi|)$, an
///   absolute tolerance for $|\psi| \ll 1$ and a relative one for
///   $|\psi| \gg 1$.
///
/// In both cases the returned Stumpff values are those of the returned
/// $\psi$.
///
/// # Comparison with Brent–Dekker
///
/// | Property | Newton–Raphson | Brent–Dekker |
/// |---|---|---|
/// | Convergence guarantee | No (can diverge) | Yes (within bracket) |
/// | Convergence rate | Quadratic (near root) | Superlinear |
/// | Requires derivative | Yes | No |
/// | Requires bracket | No | Yes |
///
/// Newton–Raphson is preferred when a good initial guess is available and
/// quadratic convergence is desirable. Use the Brent-Dekker method as a fallback when this solver fails to converge.
///
/// # Arguments
///
/// * `params` – Packed parameters of the universal-variable formulation:
///   - `r0` — initial distance $r_0$ (AU),
///   - `sig0` — radial velocity proxy $\sigma_0 = \mathbf{r}_0 \cdot \mathbf{v}_0 / \sqrt{\mu}$ (AU$^{1/2}$),
///   - `mu` — gravitational parameter $\mu$ (AU$^3$/day$^2$),
///   - `alpha` — energy parameter $\alpha$ (1/AU),
///   - `dt` — time of flight $\Delta t$ (days),
///   - `solver_type.params.convergency` — step tolerance $\varepsilon_\psi$,
///   - `solver_type.params.psi_guess` — optional warm start for $\psi_0$. If
///     `None`, not finite, or of the opposite sign to $\Delta t$,
///     [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni)
///     provides the initial guess.
///
/// # Return
///
/// * `Some(UniversalKeplerSolution)` — the converged universal anomaly
///    $ \psi^* $  together with the evaluated Stumpff functions
///    $ (s_0, s_1, s_2, s_3) $  at  $ \psi^* $ .
/// * `None` if any of the following conditions occur:
///   - the orbit is parabolic ( $ \alpha = 0 $ ),
///   - [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni) fails to produce a finite initial guess,
///   - the Newton loop exhausts maximum iteration without meeting any
///     convergence criterion.
///
/// # See also
///
/// * [`solve_kepuni`] – Alias of this function.
/// * [`s_funct`](crate::kepler::s_funct) – Stumpff auxiliary functions.
/// * [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni) – Heuristic initial guess.
pub fn solve_kepuni_with_guess(params: &UniversalKeplerParams) -> Option<UniversalKeplerSolution> {
    let residual_tolerance = compute_residual_tolerance(params.mu.sqrt() * params.dt);

    let psi_initial = params.initial_psi()?;

    run_newton(psi_initial, params, residual_tolerance)
}

/// Solve the universal Kepler equation with a safeguarded Newton–Raphson
/// iteration.
///
/// Same as [`solve_kepuni_with_guess`]: the warm start, if any, is read
/// from `params.solver_type.params.psi_guess`.
///
/// # Arguments
///
/// * `params` – Packed parameters of the universal-variable formulation.
///
/// # Return
///
/// * `Some(UniversalKeplerSolution)` on convergence.
/// * `None` if convergence fails or the orbit is parabolic ( $ \alpha = 0 $ ).
///
/// # See also
///
/// * [`solve_kepuni_with_guess`] – Full description of the algorithm.
pub fn solve_kepuni(params: &UniversalKeplerParams) -> Option<UniversalKeplerSolution> {
    solve_kepuni_with_guess(params)
}

// ---------------------------------------------------------------------------
// Internal pipeline steps
// ---------------------------------------------------------------------------

/// Compute the scale-aware residual tolerance.
///
/// $\varepsilon_K = 10\varepsilon \cdot (1 + |\sqrt{\mu}\,\Delta t|)$
///
/// Mixing an absolute floor  $ 10\varepsilon $  with a relative component
///  $ 10\varepsilon \cdot |\sqrt{\mu}\Delta t| $  keeps the criterion
/// meaningful across the full range of flight times. The residual is
/// compared against  $ \sqrt{\mu}\Delta t $  (not raw  $ \Delta t $ ), so the
/// tolerance is scaled accordingly.
#[inline]
fn compute_residual_tolerance(sqrt_mu_dt: f64) -> f64 {
    10.0 * f64::EPSILON * (1.0 + sqrt_mu_dt.abs())
}

/// Run the core Newton–Raphson iteration loop.
///
/// Returns `Some(UniversalKeplerSolution)` on convergence, or `None` if
/// maximum iteration is exhausted without meeting any convergence
/// criterion.
fn run_newton(
    psi_initial: f64,
    params: &UniversalKeplerParams,
    residual_tolerance: f64,
) -> Option<UniversalKeplerSolution> {
    let mut psi = psi_initial;

    (0..MAX_NEWTON_ITERATIONS).find_map(|_| {
        if !psi.is_finite() {
            // Restart on the side of the root: psi has the sign of dt.
            psi = 0.5 * params.dt.signum();
            return None;
        }

        let KeplerResidual {
            value: residual,
            psi_derivative: derivative,
            stumpff,
        } = params.kepler_residual(psi);

        if residual.abs() <= residual_tolerance {
            return Some(UniversalKeplerSolution::from_raw(psi, stumpff));
        }

        if is_derivative_degenerate(derivative) {
            psi *= 0.5;
            return None;
        }

        let newton_step = compute_safeguarded_step(psi, residual, derivative);
        let psi_candidate = apply_sign_change_damping(psi, newton_step, params.dt);

        psi = psi_candidate;

        check_step_convergence(
            psi,
            newton_step,
            params.solver_type.params.convergency,
            params.alpha,
        )
    })
}

// ---------------------------------------------------------------------------
// Newton step helpers
// ---------------------------------------------------------------------------

/// Return `true` if the derivative is too small or non-finite to produce a
/// reliable Newton step.
#[inline]
fn is_derivative_degenerate(derivative: f64) -> bool {
    !derivative.is_finite() || derivative.abs() < 10.0 * f64::EPSILON
}

/// Compute the Newton step $\Delta\psi = -K(\psi) / K'(\psi)$, capped to
/// prevent overshooting.
///
/// The step magnitude is limited to
///  $ |\Delta\psi| \leq k \cdot (1 + |\psi|) $  with  $ k = $  [`MAX_RELATIVE_STEP_FACTOR`].
#[inline]
fn compute_safeguarded_step(psi: f64, residual: f64, derivative: f64) -> f64 {
    let raw_step = -residual / derivative;
    let max_step = MAX_RELATIVE_STEP_FACTOR * (1.0 + psi.abs());
    raw_step.clamp(-max_step, max_step)
}

/// Apply sign-change damping to the Newton candidate.
///
/// If applying `step` to `psi` would flip the sign of $\psi$ (i.e., cross
/// zero), halve $\psi$ instead. This prevents oscillations around $\psi = 0$
/// that are a common instability pattern in the Newton iteration.
///
/// The damping only applies while $\psi$ is on the side of the root, i.e. has
/// the sign of `dt`. When $\psi$ is on the wrong side, crossing zero is
/// required to reach the root, so the step is applied as is; halving would
/// only drive $\psi$ towards zero without ever changing its sign.
#[inline]
fn apply_sign_change_damping(psi: f64, step: f64, dt: f64) -> f64 {
    let psi_candidate = psi + step;
    if psi_candidate * psi < 0.0 && psi * dt > 0.0 {
        0.5 * psi
    } else {
        psi_candidate
    }
}

/// Check convergence on the step size after updating $\psi$.
///
/// The iteration has converged when the last step satisfies
/// $|\Delta\psi| \leq \varepsilon_\psi \cdot (1 + |\psi|)$: an absolute
/// tolerance for $|\psi| \ll 1$, a relative one for $|\psi| \gg 1$.
///
/// The Stumpff values are evaluated at the updated $\psi$, so that the
/// returned solution is consistent: its Stumpff values are exactly those of
/// its universal anomaly.
///
/// Returns `Some(UniversalKeplerSolution)` on convergence, `None` otherwise.
#[inline]
fn check_step_convergence(
    psi: f64,
    step: f64,
    step_tolerance: f64,
    alpha: f64,
) -> Option<UniversalKeplerSolution> {
    (step.abs() <= step_tolerance * (1.0 + psi.abs()))
        .then(|| UniversalKeplerSolution::from_raw(psi, s_funct(psi, alpha)))
}

#[cfg(test)]
mod tests_sign_change_damping {
    use super::apply_sign_change_damping;

    #[test]
    fn halves_psi_when_crossing_away_from_root_side() {
        // psi already has the sign of dt: crossing zero is damped.
        assert_eq!(apply_sign_change_damping(1.0, -3.0, 10.0), 0.5);
        assert_eq!(apply_sign_change_damping(-1.0, 3.0, -10.0), -0.5);
    }

    #[test]
    fn allows_crossing_when_psi_on_wrong_side() {
        // psi has the opposite sign of dt: the step must cross zero.
        assert_eq!(apply_sign_change_damping(1.0, -3.0, -10.0), -2.0);
        assert_eq!(apply_sign_change_damping(-1.0, 3.0, 10.0), 2.0);
    }

    #[test]
    fn keeps_step_without_sign_change() {
        assert_eq!(apply_sign_change_damping(1.0, 0.5, 10.0), 1.5);
        assert_eq!(apply_sign_change_damping(1.0, -0.5, -10.0), 0.5);
    }
}

#[cfg(test)]
mod tests_solution_consistency {
    //! The solver must return a consistent solution: the Stumpff values it
    //! returns are exactly those of the universal anomaly it returns.

    use proptest::prelude::*;

    use super::solve_kepuni_with_guess;
    use crate::constants::GAUSS_GRAV_SQUARED;
    use crate::kepler::initial_state::InitialStateScalars;
    use crate::kepler::params::UniversalKeplerParams;
    use crate::kepler::stumpff::s_funct;
    use crate::kepler::test_fixtures::{reference_solver_type_with_guess, ConicElements};
    use crate::kepler::UniversalKeplerSolution;

    /// Kepler parameters for a propagation of `elements` over `dt` days.
    fn kepler_params(
        elements: ConicElements,
        dt: f64,
        psi_guess: Option<f64>,
    ) -> UniversalKeplerParams {
        let (position, velocity) = elements.to_state();
        let mu = GAUSS_GRAV_SQUARED;
        let scalars = InitialStateScalars::from_state(&position, &velocity, mu);
        let eccentricity = scalars.eccentricity(&position, &velocity, mu);
        scalars.kepler_params(
            dt,
            eccentricity,
            mu,
            reference_solver_type_with_guess(psi_guess),
        )
    }

    /// Assert that the Stumpff values of `solution` are, bit for bit, those
    /// of its universal anomaly.
    fn assert_consistent(solution: &UniversalKeplerSolution, alpha: f64) {
        let (s0, s1, s2, s3) = s_funct(solution.universal_anomaly, alpha);
        let returned = solution.as_raw_stumpff();
        assert_eq!(
            (s0.to_bits(), s1.to_bits(), s2.to_bits(), s3.to_bits()),
            (
                returned.0.to_bits(),
                returned.1.to_bits(),
                returned.2.to_bits(),
                returned.3.to_bits()
            ),
            "Stumpff values {returned:?} do not match s(psi = {}) = {:?}",
            solution.universal_anomaly,
            (s0, s1, s2, s3)
        );
    }

    /// Warm-starting from a point next to the root makes the solver stop on
    /// the step criterion: the returned solution must still be consistent.
    #[test]
    fn warm_start_next_to_the_root_gives_a_consistent_solution() {
        for (elements, dt) in [
            (ConicElements::elliptic(1.3, 0.2, 0.4), 30.0),
            (ConicElements::elliptic(2.7, 0.6, 2.0), -120.0),
            (ConicElements::from_periapsis(0.8, 1.5, 0.3), 50.0),
        ] {
            let cold = solve_kepuni_with_guess(&kepler_params(elements, dt, None)).unwrap();
            let guess = cold.universal_anomaly * (1.0 + 1e-9);
            let params = kepler_params(elements, dt, Some(guess));
            let warm = solve_kepuni_with_guess(&params).unwrap();
            assert_consistent(&warm, params.alpha);
        }
    }

    fn arb_elements() -> impl Strategy<Value = ConicElements> {
        (0.3..5.0f64, 0.0..3.0f64, -1.5..1.5f64).prop_filter_map(
            "keep the true anomaly inside the asymptotes",
            |(periapsis_distance, eccentricity, true_anomaly)| {
                let in_range =
                    eccentricity < 1.0 || (1.0 + eccentricity * true_anomaly.cos()) > 0.1;
                let away_from_parabolic = (eccentricity - 1.0).abs() > 1e-3;
                (in_range && away_from_parabolic).then(|| {
                    ConicElements::from_periapsis(periapsis_distance, eccentricity, true_anomaly)
                })
            },
        )
    }

    proptest! {
        /// Every solution, cold or warm-started, is consistent.
        #[test]
        fn returned_stumpff_values_match_the_returned_anomaly(
            elements in arb_elements(),
            dt in prop_oneof![-400.0..-0.01f64, 0.01..400.0f64],
            relative_offset in -1e-6..1e-6f64,
        ) {
            let cold_params = kepler_params(elements, dt, None);
            if let Some(cold) = solve_kepuni_with_guess(&cold_params) {
                assert_consistent(&cold, cold_params.alpha);

                let guess = cold.universal_anomaly * (1.0 + relative_offset);
                let warm_params = kepler_params(elements, dt, Some(guess));
                if let Some(warm) = solve_kepuni_with_guess(&warm_params) {
                    assert_consistent(&warm, warm_params.alpha);
                }
            }
        }
    }
}
