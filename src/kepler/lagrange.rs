//! Lagrange coefficients of the universal-variable two-body solution.
//!
//! Once the universal Kepler equation is solved, the propagated state is a
//! linear combination of the initial one:
//!
//! $$\mathbf{r}_1 = f \mathbf{r}_0 + g \mathbf{v}_0, \qquad
//!   \mathbf{v}_1 = \dot f \mathbf{r}_0 + \dot g \mathbf{v}_0,$$
//!
//! with the propagated distance $r_1 = r_0 s_0 + \sigma_0 s_1 + s_2$ and
//!
//! $$f = 1 - \frac{s_2}{r_0}, \quad g = \frac{r_0 s_1 + \sigma_0 s_2}{\sqrt{\mu}}, \quad
//!   \dot f = -\frac{\sqrt{\mu}}{r_0 r_1} s_1, \quad \dot g = 1 - \frac{s_2}{r_1}.$$
//!
//! Along the solution of Kepler's equation, $g$ also equals
//! $\Delta t - s_3 / \sqrt{\mu}$. Both forms are provided: at a numerically
//! converged root they differ by the solver residual divided by
//! $\sqrt{\mu}$ (about $10^{-13}$ day), and each caller keeps the form its
//! reference results were established with.

use nalgebra::Vector3;

use crate::kepler::initial_state::InitialStateScalars;
use crate::kepler::universal_kepler_solution::UniversalKeplerSolution;

/// Propagated heliocentric distance $r_1 = r_0 s_0 + \sigma_0 s_1 + s_2$ (AU).
///
/// It is also the derivative of the Kepler residual with respect to $\psi$.
pub(crate) fn propagated_radius(
    scalars: &InitialStateScalars,
    solution: &UniversalKeplerSolution,
) -> f64 {
    scalars.radius * solution.cos_like
        + scalars.radial_velocity_proxy * solution.sin_like
        + solution.one_minus_cos_like
}

/// The four Lagrange coefficients $f, g, \dot f, \dot g$.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LagrangeCoefficients {
    /// $f$ (dimensionless).
    pub f: f64,
    /// $g$ (days).
    pub g: f64,
    /// $\dot f$ (1/day).
    pub f_dot: f64,
    /// $\dot g$ (dimensionless).
    pub g_dot: f64,
}

impl LagrangeCoefficients {
    /// Coefficients at the solution of Kepler's equation.
    ///
    /// Arguments
    /// ---------
    /// * `scalars` – Invariants $(r_0, \sigma_0, \alpha)$ of the initial state.
    /// * `solution` – Converged $\psi$ and $s_0 \ldots s_3$.
    /// * `propagated_radius` – $r_1$, from [`propagated_radius`].
    /// * `sqrt_mu` – $\sqrt{\mu}$.
    pub(crate) fn new(
        scalars: &InitialStateScalars,
        solution: &UniversalKeplerSolution,
        propagated_radius: f64,
        sqrt_mu: f64,
    ) -> Self {
        let s1 = solution.sin_like;
        let s2 = solution.one_minus_cos_like;
        Self {
            f: Self::f_coefficient(scalars, solution),
            g: Self::g_coefficient(scalars, solution, sqrt_mu),
            f_dot: -(sqrt_mu / (scalars.radius * propagated_radius)) * s1,
            g_dot: 1.0 - s2 / propagated_radius,
        }
    }

    /// $f = 1 - s_2 / r_0$.
    pub(crate) fn f_coefficient(
        scalars: &InitialStateScalars,
        solution: &UniversalKeplerSolution,
    ) -> f64 {
        1.0 - solution.one_minus_cos_like / scalars.radius
    }

    /// $g = (r_0 s_1 + \sigma_0 s_2) / \sqrt{\mu}$, the form used by the
    /// state propagation.
    pub(crate) fn g_coefficient(
        scalars: &InitialStateScalars,
        solution: &UniversalKeplerSolution,
        sqrt_mu: f64,
    ) -> f64 {
        (scalars.radius * solution.sin_like
            + scalars.radial_velocity_proxy * solution.one_minus_cos_like)
            / sqrt_mu
    }

    /// $g = \Delta t - s_3 / \sqrt{\mu}$, the form used by the velocity
    /// correction between two positions.
    pub(crate) fn g_from_time_of_flight(
        solution: &UniversalKeplerSolution,
        time_of_flight: f64,
        sqrt_mu: f64,
    ) -> f64 {
        time_of_flight - solution.time_integral / sqrt_mu
    }

    /// Propagated state $(\mathbf{r}_1, \mathbf{v}_1)$.
    pub(crate) fn apply(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
    ) -> (Vector3<f64>, Vector3<f64>) {
        (
            self.f * position + self.g * velocity,
            self.f_dot * position + self.g_dot * velocity,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::GAUSS_GRAV_SQUARED;
    use crate::kepler::test_fixtures::{reference_solver_type, ConicElements};

    /// Lagrange identity $f \dot g - \dot f g$, equal to 1 for an exact
    /// two-body solution.
    fn wronskian(coefficients: &LagrangeCoefficients) -> f64 {
        coefficients.f * coefficients.g_dot - coefficients.f_dot * coefficients.g
    }

    fn coefficients_for(
        elements: ConicElements,
        time_of_flight: f64,
    ) -> (
        LagrangeCoefficients,
        InitialStateScalars,
        UniversalKeplerSolution,
    ) {
        let (position, velocity) = elements.to_state();
        let scalars = InitialStateScalars::from_state(&position, &velocity, GAUSS_GRAV_SQUARED);
        let eccentricity = scalars.eccentricity(&position, &velocity, GAUSS_GRAV_SQUARED);
        let solution = scalars
            .kepler_params(
                time_of_flight,
                eccentricity,
                GAUSS_GRAV_SQUARED,
                reference_solver_type(),
            )
            .solve()
            .expect("Kepler solve should converge");
        let radius = propagated_radius(&scalars, &solution);
        let coefficients =
            LagrangeCoefficients::new(&scalars, &solution, radius, GAUSS_GRAV_SQUARED.sqrt());
        (coefficients, scalars, solution)
    }

    #[test]
    fn wronskian_is_one() {
        for dt in [-30.0, -1.0, 0.5, 15.0, 400.0] {
            let (elliptic, _, _) = coefficients_for(ConicElements::elliptic(2.4, 0.3, 0.7), dt);
            let (hyperbolic, _, _) =
                coefficients_for(ConicElements::from_periapsis(1.1, 1.6, -0.3), dt);
            assert!((wronskian(&elliptic) - 1.0).abs() < 1e-12, "dt={dt}");
            assert!((wronskian(&hyperbolic) - 1.0).abs() < 1e-12, "dt={dt}");
        }
    }

    #[test]
    fn g_matches_time_of_flight_form() {
        for dt in [-15.0, 2.0, 90.0] {
            let (coefficients, _, solution) =
                coefficients_for(ConicElements::elliptic(1.8, 0.15, 2.0), dt);
            let time_of_flight_form = LagrangeCoefficients::g_from_time_of_flight(
                &solution,
                dt,
                GAUSS_GRAV_SQUARED.sqrt(),
            );
            assert!((coefficients.g - time_of_flight_form).abs() < 1e-11 * dt.abs());
        }
    }

    #[test]
    fn zero_time_of_flight_leaves_state_unchanged() {
        let (coefficients, _, _) = coefficients_for(ConicElements::elliptic(3.0, 0.1, 0.0), 0.0);
        assert!((coefficients.f - 1.0).abs() < 1e-14);
        assert!(coefficients.g.abs() < 1e-10);
        assert!(coefficients.f_dot.abs() < 1e-14);
        assert!((coefficients.g_dot - 1.0).abs() < 1e-14);
    }
}
