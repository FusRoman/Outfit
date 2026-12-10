//! Gradients of the Lagrange coefficients $f, g, \dot f, \dot g$ with respect
//! to the scalar invariants $(r_0, \sigma_0, \alpha)$ of the initial state,
//! at fixed time of flight $\Delta t$.
//!
//! Every gradient in this module is a row vector
//! $\left(\partial/\partial r_0,\ \partial/\partial \sigma_0,\ \partial/\partial \alpha\right)$
//! (type [`ScalarGradient`]).
//!
//! Implicit derivative of the universal anomaly
//! ---------------------------------------------
//! The universal anomaly $\psi$ is defined implicitly by Kepler's equation
//!
//! $$K(\psi; r_0, \sigma_0, \alpha) = r_0 s_1 + \sigma_0 s_2 + s_3 - \sqrt{\mu}\,\Delta t = 0 .$$
//!
//! Since $\partial K / \partial \psi = r_0 s_0 + \sigma_0 s_1 + s_2 = r_1$,
//! the implicit function theorem gives
//!
//! $$\nabla \psi = -\frac{1}{r_1}
//!   \left( s_1,\ s_2,\ r_0 \frac{\partial s_1}{\partial \alpha} +
//!   \sigma_0 \frac{\partial s_2}{\partial \alpha} +
//!   \frac{\partial s_3}{\partial \alpha} \right).$$
//!
//! Total derivatives of $s_k$
//! --------------------------
//! $$\nabla s_k = \frac{\partial s_k}{\partial \psi} \nabla \psi +
//!   \frac{\partial s_k}{\partial \alpha} \, \mathbf{e}_\alpha$$
//!
//! where $\mathbf{e}_\alpha = (0, 0, 1)$.
//!
//! Propagated radius and Lagrange coefficients
//! -------------------------------------------
//! With $\mathbf{e}_r = (1, 0, 0)$ and $\mathbf{e}_\sigma = (0, 1, 0)$:
//!
//! | Quantity | Gradient |
//! |---|---|
//! | $r_1 = r_0 s_0 + \sigma_0 s_1 + s_2$ | $s_0 \mathbf{e}_r + s_1 \mathbf{e}_\sigma + r_0 \nabla s_0 + \sigma_0 \nabla s_1 + \nabla s_2$ |
//! | $f = 1 - s_2 / r_0$ | $-\nabla s_2 / r_0 + (s_2 / r_0^2)\, \mathbf{e}_r$ |
//! | $g = \Delta t - s_3 / \sqrt{\mu}$ | $-\nabla s_3 / \sqrt{\mu}$ |
//! | $\dot f = -\sqrt{\mu}\, s_1 / (r_0 r_1)$ | $-\left(\sqrt{\mu}\, \nabla s_1 + \dot f\,(r_1 \mathbf{e}_r + r_0 \nabla r_1)\right) / (r_0 r_1)$ |
//! | $\dot g = 1 - s_2 / r_1$ | $\left(-\nabla s_2 + (s_2 / r_1) \nabla r_1\right) / r_1$ |
//!
//! The expression used for $g$ follows from Kepler's equation:
//! $(r_0 s_1 + \sigma_0 s_2)/\sqrt{\mu} = \Delta t - s_3/\sqrt{\mu}$ holds
//! identically along the solution, so both forms have the same gradient,
//! and the second one is shorter.

use nalgebra::RowVector3;

use crate::kepler::propagation::InitialStateScalars;

use super::stumpff_partials::ExtendedStumpff;

/// Gradient of a scalar with respect to $(r_0, \sigma_0, \alpha)$.
pub(crate) type ScalarGradient = RowVector3<f64>;

/// Gradients of the four Lagrange coefficients with respect to
/// $(r_0, \sigma_0, \alpha)$.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LagrangeScalarGradients {
    /// $\nabla f$.
    pub f: ScalarGradient,
    /// $\nabla g$.
    pub g: ScalarGradient,
    /// $\nabla \dot f$.
    pub f_dot: ScalarGradient,
    /// $\nabla \dot g$.
    pub g_dot: ScalarGradient,
}

/// Gradients of $f, g, \dot f, \dot g$ with respect to
/// $(r_0, \sigma_0, \alpha)$, at the solution of Kepler's equation.
///
/// Arguments
/// ---------
/// * `scalars` – Invariants $(r_0, \sigma_0, \alpha)$ of the initial state.
/// * `stumpff` – $s_0 \ldots s_5$ at the converged $(\psi, \alpha)$.
/// * `propagated_radius` – $r_1$, which is also $\partial K / \partial \psi$.
/// * `sqrt_mu` – $\sqrt{\mu}$.
pub(crate) fn lagrange_scalar_gradients(
    scalars: &InitialStateScalars,
    stumpff: &ExtendedStumpff,
    propagated_radius: f64,
    sqrt_mu: f64,
) -> LagrangeScalarGradients {
    let initial_radius = scalars.radius;
    let [_, s1, s2, _, _, _] = stumpff.values;

    let psi_gradient = universal_anomaly_gradient(scalars, stumpff, propagated_radius);
    let [ds0, ds1, ds2, ds3] = stumpff_total_gradients(stumpff, &psi_gradient);
    let radius_gradient = propagated_radius_gradient(scalars, stumpff, &[ds0, ds1, ds2]);

    let radius_axis = ScalarGradient::new(1.0, 0.0, 0.0);

    // f_dot * (r0 r1) = -sqrt(mu) s1, differentiated as a product.
    let radii_product = initial_radius * propagated_radius;
    let radii_product_gradient = radius_axis * propagated_radius + radius_gradient * initial_radius;
    let f_dot = -sqrt_mu * s1 / radii_product;

    LagrangeScalarGradients {
        f: -ds2 / initial_radius + radius_axis * (s2 / (initial_radius * initial_radius)),
        g: -ds3 / sqrt_mu,
        f_dot: -(ds1 * sqrt_mu + radii_product_gradient * f_dot) / radii_product,
        g_dot: (-ds2 + radius_gradient * (s2 / propagated_radius)) / propagated_radius,
    }
}

/// Gradient of the universal anomaly $\psi$, obtained by implicit
/// differentiation of Kepler's equation.
///
/// Arguments
/// ---------
/// * `scalars` – Invariants $(r_0, \sigma_0, \alpha)$.
/// * `stumpff` – $s_0 \ldots s_5$ at the converged $(\psi, \alpha)$.
/// * `propagated_radius` – $r_1 = \partial K / \partial \psi$.
pub(crate) fn universal_anomaly_gradient(
    scalars: &InitialStateScalars,
    stumpff: &ExtendedStumpff,
    propagated_radius: f64,
) -> ScalarGradient {
    let [_, s1, s2, _, _, _] = stumpff.values;
    let [_, ds1_dalpha, ds2_dalpha, ds3_dalpha] = stumpff.alpha_partials();

    let kepler_wrt_alpha =
        scalars.radius * ds1_dalpha + scalars.radial_velocity_proxy * ds2_dalpha + ds3_dalpha;

    -ScalarGradient::new(s1, s2, kepler_wrt_alpha) / propagated_radius
}

/// Total gradients $\nabla s_k$ for $k = 0 \ldots 3$, combining the explicit
/// dependence on $\alpha$ and the implicit dependence through $\psi$.
pub(crate) fn stumpff_total_gradients(
    stumpff: &ExtendedStumpff,
    psi_gradient: &ScalarGradient,
) -> [ScalarGradient; 4] {
    let psi_partials = stumpff.psi_partials();
    let alpha_partials = stumpff.alpha_partials();
    core::array::from_fn(|k| {
        psi_gradient * psi_partials[k] + ScalarGradient::new(0.0, 0.0, alpha_partials[k])
    })
}

/// Gradient of the propagated radius $r_1 = r_0 s_0 + \sigma_0 s_1 + s_2$.
///
/// Arguments
/// ---------
/// * `scalars` – Invariants $(r_0, \sigma_0, \alpha)$.
/// * `stumpff` – $s_0 \ldots s_5$ at the converged $(\psi, \alpha)$.
/// * `stumpff_gradients` – $(\nabla s_0, \nabla s_1, \nabla s_2)$.
pub(crate) fn propagated_radius_gradient(
    scalars: &InitialStateScalars,
    stumpff: &ExtendedStumpff,
    stumpff_gradients: &[ScalarGradient; 3],
) -> ScalarGradient {
    let [s0, s1, _, _, _, _] = stumpff.values;
    let [ds0, ds1, ds2] = stumpff_gradients;
    ScalarGradient::new(s0, s1, 0.0)
        + ds0 * scalars.radius
        + ds1 * scalars.radial_velocity_proxy
        + ds2
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kepler::state_transition::test_support::test_solver_type;
    use crate::kepler::{SolverType, UniversalKeplerParams};
    use crate::GAUSS_GRAV;
    use proptest::prelude::*;

    const MU: f64 = GAUSS_GRAV * GAUSS_GRAV;

    /// Solver configuration that only stops on the residual criterion.
    ///
    /// When the solver stops on its step criterion, it returns the Stumpff
    /// values of the previous iterate together with the new $\psi$; the
    /// mismatch is harmless for the propagation but adds noise of order
    /// $r_0 \, \delta\psi / (\sqrt{\mu}\, h)$ to a finite difference of $g$
    /// with step $h$. Disabling the step criterion removes that noise from
    /// the reference.
    fn residual_converged_solver() -> SolverType {
        let mut solver_type = test_solver_type();
        solver_type.params.convergency = 0.0;
        solver_type
    }

    /// Relative step of the finite differences in $(r_0, \sigma_0, \alpha)$.
    const RELATIVE_STEP: f64 = 1e-6;

    /// A point $(r_0, \sigma_0, \alpha)$ with the eccentricity used to seed the
    /// Kepler solver and a time of flight.
    #[derive(Debug, Clone, Copy)]
    struct ScalarState {
        scalars: InitialStateScalars,
        eccentricity: f64,
        time_of_flight: f64,
    }

    /// Everything computed from one Kepler solve at a [`ScalarState`].
    struct Evaluation {
        psi: f64,
        lagrange: [f64; 4],
        gradients: LagrangeScalarGradients,
        psi_gradient: ScalarGradient,
    }

    fn evaluate(state: &ScalarState) -> Evaluation {
        let sqrt_mu = MU.sqrt();
        let scalars = state.scalars;
        let solution = UniversalKeplerParams {
            dt: state.time_of_flight,
            r0: scalars.radius,
            sig0: scalars.radial_velocity_proxy,
            mu: MU,
            alpha: scalars.energy_parameter,
            e0: state.eccentricity,
            solver_type: residual_converged_solver(),
        }
        .solve()
        .expect("Kepler solve should converge");

        let (s0, s1, s2, _) = solution.as_raw_stumpff();
        let r0 = scalars.radius;
        let sigma0 = scalars.radial_velocity_proxy;
        let r1 = r0 * s0 + sigma0 * s1 + s2;
        let stumpff = ExtendedStumpff::from_low_order(
            solution.universal_anomaly,
            scalars.energy_parameter,
            solution.as_raw_stumpff(),
        );

        Evaluation {
            psi: solution.universal_anomaly,
            lagrange: [
                1.0 - s2 / r0,
                (r0 * s1 + sigma0 * s2) / sqrt_mu,
                -sqrt_mu * s1 / (r0 * r1),
                1.0 - s2 / r1,
            ],
            gradients: lagrange_scalar_gradients(&scalars, &stumpff, r1, sqrt_mu),
            psi_gradient: universal_anomaly_gradient(&scalars, &stumpff, r1),
        }
    }

    fn perturbed(state: &ScalarState, component: usize, step: f64) -> ScalarState {
        let mut scalars = state.scalars;
        match component {
            0 => scalars.radius += step,
            1 => scalars.radial_velocity_proxy += step,
            _ => scalars.energy_parameter += step,
        }
        ScalarState { scalars, ..*state }
    }

    fn step_for(state: &ScalarState, component: usize) -> f64 {
        let scalars = state.scalars;
        match component {
            0 => RELATIVE_STEP * scalars.radius,
            1 => RELATIVE_STEP * scalars.radial_velocity_proxy.abs().max(0.1),
            _ => RELATIVE_STEP * scalars.energy_parameter.abs().max(0.01),
        }
    }

    /// Central difference of every output along every input, with the
    /// rounding noise of each quotient.
    struct FiniteDifferences {
        /// $\nabla \psi$ followed by $\nabla f, \nabla g, \nabla \dot f, \nabla \dot g$.
        gradients: [ScalarGradient; 5],
        /// Rounding noise of each entry of `gradients`, about
        /// $100 \varepsilon |\text{value}| / h$.
        noise: [ScalarGradient; 5],
    }

    fn finite_differences(state: &ScalarState) -> FiniteDifferences {
        let center = evaluate(state);
        let center_values = [
            center.psi,
            center.lagrange[0],
            center.lagrange[1],
            center.lagrange[2],
            center.lagrange[3],
        ];
        let mut gradients = [ScalarGradient::zeros(); 5];
        let mut noise = [ScalarGradient::zeros(); 5];
        for component in 0..3 {
            let step = step_for(state, component);
            let plus = evaluate(&perturbed(state, component, step));
            let minus = evaluate(&perturbed(state, component, -step));
            let plus_values = [
                plus.psi,
                plus.lagrange[0],
                plus.lagrange[1],
                plus.lagrange[2],
                plus.lagrange[3],
            ];
            let minus_values = [
                minus.psi,
                minus.lagrange[0],
                minus.lagrange[1],
                minus.lagrange[2],
                minus.lagrange[3],
            ];
            for output in 0..5 {
                gradients[output][component] =
                    (plus_values[output] - minus_values[output]) / (2.0 * step);
                noise[output][component] =
                    100.0 * f64::EPSILON * center_values[output].abs() / step;
            }
        }
        FiniteDifferences { gradients, noise }
    }

    fn assert_close(
        analytic: &ScalarGradient,
        numeric: &ScalarGradient,
        noise: &ScalarGradient,
        label: &str,
    ) {
        let scale = numeric.norm();
        for component in 0..3 {
            let error = (analytic[component] - numeric[component]).abs();
            let allowed = 1e-6 * scale + noise[component];
            assert!(
                error <= allowed,
                "{label}[{component}]: analytic {}, numeric {}, error {error:e} > allowed {allowed:e}",
                analytic[component],
                numeric[component]
            );
        }
    }

    fn check_against_finite_differences(state: &ScalarState) {
        let evaluation = evaluate(state);
        let numeric = finite_differences(state);
        let gradients = evaluation.gradients;
        let analytic = [
            evaluation.psi_gradient,
            gradients.f,
            gradients.g,
            gradients.f_dot,
            gradients.g_dot,
        ];
        let labels = ["psi", "f", "g", "f_dot", "g_dot"];
        for output in 0..5 {
            assert_close(
                &analytic[output],
                &numeric.gradients[output],
                &numeric.noise[output],
                labels[output],
            );
        }
    }

    /// Consistent scalars for a given $(r_0, \alpha)$ and a fraction of the
    /// largest radial velocity allowed by a non-negative angular momentum.
    fn scalar_state(radius: f64, alpha: f64, radial_fraction: f64, dt: f64) -> ScalarState {
        // h^2 / mu = r0 (alpha r0 + 2) - sigma0^2 must stay non-negative.
        let radial_bound = (radius * (alpha * radius + 2.0)).sqrt();
        let sigma0 = radial_fraction * radial_bound;
        let reduced_momentum = radius * (alpha * radius + 2.0) - sigma0 * sigma0;
        ScalarState {
            scalars: InitialStateScalars {
                radius,
                radial_velocity_proxy: sigma0,
                energy_parameter: alpha,
            },
            eccentricity: (1.0 + alpha * reduced_momentum).max(0.0).sqrt(),
            time_of_flight: dt,
        }
    }

    #[test]
    fn elliptic_forward_and_backward() {
        for dt in [1.0, -1.0, 15.0, -15.0] {
            check_against_finite_differences(&scalar_state(2.4, -0.4, 0.3, dt));
        }
    }

    #[test]
    fn hyperbolic_forward_and_backward() {
        for dt in [1.0, -15.0] {
            check_against_finite_differences(&scalar_state(1.3, 0.5, -0.4, dt));
        }
    }

    #[test]
    fn zero_time_of_flight_gives_identity_gradients() {
        let evaluation = evaluate(&scalar_state(2.0, -0.5, 0.2, 0.0));
        let gradients = evaluation.gradients;
        for gradient in [gradients.f, gradients.g, gradients.f_dot, gradients.g_dot] {
            assert!(gradient.norm() < 1e-12, "gradient {gradient}");
        }
    }

    #[test]
    fn psi_gradient_vanishes_along_alpha_at_zero_time() {
        let evaluation = evaluate(&scalar_state(2.0, -0.5, 0.2, 0.0));
        assert!(evaluation.psi_gradient.norm() < 1e-12);
    }

    proptest! {
        #[test]
        fn prop_gradients_match_finite_differences(
            radius in 1.0f64..5.0,
            alpha in prop_oneof![-0.9f64..-0.2, 0.05f64..1.0],
            radial_fraction in -0.9f64..0.9,
            dt in prop_oneof![-15.0f64..-0.5, 0.5f64..15.0],
        ) {
            prop_assume!(alpha * radius > -1.9);
            check_against_finite_differences(&scalar_state(radius, alpha, radial_fraction, dt));
        }
    }
}
