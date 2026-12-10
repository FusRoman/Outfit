//! Analytical state transition matrix of the universal-variable two-body
//! propagation.
//!
//! The public entry points are [`propagate_universal_with_stm`] and
//! [`propagate_universal_with_position_partials`]; the first one documents
//! the model and the derivation. The computation is split into one
//! submodule per step:
//!
//! | Submodule | Step |
//! |---|---|
//! | `initial_scalars` | Jacobian of $(r_0, \sigma_0, \alpha)$ with respect to $(\mathbf{r}_0, \mathbf{v}_0)$ |
//! | `stumpff_partials` | $s_4$, $s_5$ and the partial derivatives of $s_0 \ldots s_3$ in $\psi$ and $\alpha$ |
//! | `lagrange_partials` | Gradients of $\psi$, $r_1$, $f$, $g$, $\dot f$, $\dot g$ with respect to $(r_0, \sigma_0, \alpha)$ |
//! | `assembly` | Chain rule to the Cartesian state and assembly of the matrix rows |
//!
//! Every function of these submodules is pure and allocation-free.

mod assembly;
mod initial_scalars;
mod lagrange_partials;
mod stumpff_partials;

#[cfg(test)]
mod test_support;
#[cfg(test)]
mod tests;

use nalgebra::{Matrix3x6, Matrix6, Vector3};

use crate::kepler::params::SolverType;
use crate::kepler::propagation::{
    propagate_universal_detailed, DetailedUniversalPropagation, UniversalPropagResult,
};
use crate::outfit_errors::OutfitError;
use crate::GAUSS_GRAV;

use assembly::{
    lagrange_state_gradients, position_partials, stack_rows, velocity_partials,
    LagrangeCoefficients, LagrangeStateGradients,
};
use initial_scalars::initial_scalars_jacobian;
use lagrange_partials::lagrange_scalar_gradients;
use stumpff_partials::ExtendedStumpff;

/// Propagated state together with the full state transition matrix.
#[derive(Debug)]
pub struct UniversalPropagStmResult {
    /// Propagated state and Lagrange coefficients, identical to the output
    /// of [`propagate_universal`](crate::kepler::propagate_universal).
    pub propagation: UniversalPropagResult,
    /// State transition matrix
    /// $\Phi(t_1, t_0) = \partial(\mathbf{r}_1, \mathbf{v}_1) / \partial(\mathbf{r}_0, \mathbf{v}_0)$.
    ///
    /// Rows and columns are ordered $(x, y, z, \dot x, \dot y, \dot z)$.
    pub stm: Matrix6<f64>,
}

/// Propagated state together with the position rows of the state transition
/// matrix.
#[derive(Debug)]
pub struct UniversalPropagPositionPartialsResult {
    /// Propagated state and Lagrange coefficients, identical to the output
    /// of [`propagate_universal`](crate::kepler::propagate_universal).
    pub propagation: UniversalPropagResult,
    /// $\partial \mathbf{r}_1 / \partial (\mathbf{r}_0, \mathbf{v}_0)$: the
    /// first three rows of the state transition matrix.
    ///
    /// Columns are ordered $(x_0, y_0, z_0, \dot x_0, \dot y_0, \dot z_0)$.
    pub position_partials: Matrix3x6<f64>,
}

/// Propagate a Cartesian state with the two-body model and return the full
/// state transition matrix.
///
/// Goal
/// ----
/// Given an initial heliocentric state $(\mathbf{r}_0, \mathbf{v}_0)$ at
/// `t0`, compute the state $(\mathbf{r}_1, \mathbf{v}_1)$ at `t1` and the
/// exact derivative of that state with respect to the initial one, the
/// **state transition matrix**
///
/// $$\Phi(t_1, t_0) = \frac{\partial (\mathbf{r}_1, \mathbf{v}_1)}{\partial (\mathbf{r}_0, \mathbf{v}_0)}
///   = \begin{pmatrix}
///       \partial \mathbf{r}_1 / \partial \mathbf{r}_0 & \partial \mathbf{r}_1 / \partial \mathbf{v}_0 \\
///       \partial \mathbf{v}_1 / \partial \mathbf{r}_0 & \partial \mathbf{v}_1 / \partial \mathbf{v}_0
///     \end{pmatrix} \in \mathbb{R}^{6 \times 6}.$$
///
/// Kepler's equation is solved once. The matrix follows in closed form from
/// the quantities of that solution, by implicit differentiation and the
/// chain rule, at the cost of a few dozen floating-point operations and
/// without heap allocation. The propagated state is bit-for-bit identical
/// to the output of [`propagate_universal`](crate::kepler::propagate_universal)
/// for the same inputs.
///
/// Units and conventions
/// ---------------------
/// - Distance in AU, time in days, velocity in AU/day.
/// - Gravitational parameter $\mu = k^2$, with $k$ the Gaussian
///   gravitational constant [`GAUSS_GRAV`].
/// - Rows and columns of $\Phi$ are ordered $(x, y, z, \dot x, \dot y, \dot z)$.
/// - $\Delta t = t_1 - t_0$ may be negative (backward propagation).
///
/// Two-body model
/// --------------
/// The initial state enters through three scalars:
///
/// $$r_0 = \|\mathbf{r}_0\|, \qquad
///   \sigma_0 = \frac{\mathbf{r}_0 \cdot \mathbf{v}_0}{\sqrt{\mu}}, \qquad
///   \alpha = \frac{\|\mathbf{v}_0\|^2}{\mu} - \frac{2}{r_0} = -\frac{1}{a}.$$
///
/// The universal anomaly $\psi$ solves Kepler's equation
///
/// $$K(\psi) = r_0 s_1 + \sigma_0 s_2 + s_3 - \sqrt{\mu}\,\Delta t = 0,$$
///
/// where the Stumpff-like functions are
///
/// $$s_k(\psi, \alpha) = \sum_{j \ge 0} \frac{\alpha^j \psi^{k + 2j}}{(k + 2j)!}.$$
///
/// The propagated state follows from the Lagrange coefficients:
///
/// $$r_1 = r_0 s_0 + \sigma_0 s_1 + s_2,$$
/// $$f = 1 - \frac{s_2}{r_0}, \quad g = \frac{r_0 s_1 + \sigma_0 s_2}{\sqrt{\mu}}, \quad
///   \dot f = -\frac{\sqrt{\mu}\, s_1}{r_0 r_1}, \quad \dot g = 1 - \frac{s_2}{r_1},$$
/// $$\mathbf{r}_1 = f \mathbf{r}_0 + g \mathbf{v}_0, \qquad
///   \mathbf{v}_1 = \dot f \mathbf{r}_0 + \dot g \mathbf{v}_0.$$
///
/// Derivation
/// ----------
/// **1. Initial scalars.** With $\mathbf{x}_0 = (\mathbf{r}_0, \mathbf{v}_0)$:
///
/// | Scalar | $\partial / \partial \mathbf{r}_0$ | $\partial / \partial \mathbf{v}_0$ |
/// |---|---|---|
/// | $r_0$ | $\mathbf{r}_0^\top / r_0$ | $\mathbf{0}$ |
/// | $\sigma_0$ | $\mathbf{v}_0^\top / \sqrt{\mu}$ | $\mathbf{r}_0^\top / \sqrt{\mu}$ |
/// | $\alpha$ | $2\, \mathbf{r}_0^\top / r_0^3$ | $2\, \mathbf{v}_0^\top / \mu$ |
///
/// **2. Stumpff partials.** Term-by-term differentiation of the series gives
/// $\partial s_k / \partial \psi = s_{k-1}$ for $k \ge 1$,
/// $\partial s_0 / \partial \psi = \alpha s_1$, and
/// $\partial s_k / \partial \alpha = (\psi\, s_{k+1} - k\, s_{k+2}) / 2$.
/// The last identity needs $s_4$ and $s_5$ in addition to the solver's
/// $s_0 \ldots s_3$; they are summed from their series when
/// $|\alpha \psi^2|$ is moderate, which stays accurate for nearly
/// parabolic orbits, and from $s_{k+2} = (s_k - \psi^k / k!)/\alpha$
/// otherwise.
///
/// **3. Implicit derivative of $\psi$.** Since
/// $\partial K / \partial \psi = r_0 s_0 + \sigma_0 s_1 + s_2 = r_1$,
///
/// $$\nabla \psi = -\frac{1}{r_1}
///   \left( s_1,\ s_2,\ r_0 \frac{\partial s_1}{\partial \alpha} +
///   \sigma_0 \frac{\partial s_2}{\partial \alpha} +
///   \frac{\partial s_3}{\partial \alpha} \right),$$
///
/// where $\nabla$ denotes the gradient over $(r_0, \sigma_0, \alpha)$.
/// With $\mathbf{e}_\alpha = (0, 0, 1)$, the total gradients of the
/// Stumpff functions are
///
/// $$\nabla s_k = \frac{\partial s_k}{\partial \psi} \nabla \psi +
///   \frac{\partial s_k}{\partial \alpha} \mathbf{e}_\alpha,$$
///
/// and the gradients of $r_1, f, g, \dot f, \dot g$ follow by the chain
/// rule. For
/// $g$, the equivalent form $g = \Delta t - s_3 / \sqrt{\mu}$, which holds
/// along the solution of Kepler's equation, gives the shortest
/// expression: $\nabla g = -\nabla s_3 / \sqrt{\mu}$.
///
/// **4. Assembly.** Each gradient over $(r_0, \sigma_0, \alpha)$ is mapped
/// to $\mathbf{x}_0$ with the Jacobian of step 1. Differentiating the
/// Lagrange relations then gives
///
/// $$\frac{\partial \mathbf{r}_1}{\partial \mathbf{x}_0}
///   = [\, f I_3 \mid g I_3 \,] + \mathbf{r}_0 \frac{\partial f}{\partial \mathbf{x}_0} +
///   \mathbf{v}_0 \frac{\partial g}{\partial \mathbf{x}_0},$$
///
/// $$\frac{\partial \mathbf{v}_1}{\partial \mathbf{x}_0}
///   = [\, \dot f I_3 \mid \dot g I_3 \,] + \mathbf{r}_0 \frac{\partial \dot f}{\partial \mathbf{x}_0} +
///   \mathbf{v}_0 \frac{\partial \dot g}{\partial \mathbf{x}_0},$$
///
/// where each product of a column vector by a row vector is an outer
/// product.
///
/// Properties
/// ----------
/// Up to rounding, the matrix satisfies:
///
/// - $\Phi(t_0, t_0) = I_6$;
/// - composition: $\Phi(t_2, t_0) = \Phi(t_2, t_1)\, \Phi(t_1, t_0)$;
/// - inverse: $\Phi(t_0, t_1) = \Phi(t_1, t_0)^{-1}$;
/// - symplecticity: $\Phi^\top J \Phi = J$ with
///   $J = \begin{pmatrix} 0 & I_3 \\ -I_3 & 0 \end{pmatrix}$, hence
///   $\det \Phi = 1$.
///
/// The Kepler solver stops at a small non-zero residual, so for
/// $\Delta t = 0$ the result differs from $I_6$ by about $10^{-12}$ in the
/// $\partial \mathbf{r}_1 / \partial \mathbf{v}_0$ block, exactly as the
/// propagated $g$ differs from zero.
///
/// Arguments
/// ---------
/// * `position` – Initial heliocentric position $\mathbf{r}_0$ (AU).
/// * `velocity` – Initial heliocentric velocity $\mathbf{v}_0$ (AU/day).
/// * `t0` – Initial epoch (days, MJD).
/// * `t1` – Target epoch (days, MJD); may be earlier than `t0`.
/// * `solver_type` – Kepler solver and its settings.
///
/// Return
/// ------
/// * `Ok(UniversalPropagStmResult)` – Propagated state and
///   $\Phi(t_1, t_0)$.
/// * `Err(OutfitError)` – Same conditions as
///   [`propagate_universal`](crate::kepler::propagate_universal): zero initial
///   position, parabolic orbit ($\alpha = 0$), non-converging Kepler solve,
///   or degenerate propagated radius. Elliptic and hyperbolic orbits are
///   supported, including nearly parabolic ones.
///
/// Example
/// -------
/// The matrix predicts, to first order, the effect of a small change of the
/// initial state on the propagated state:
///
/// ```rust
/// use nalgebra::{Vector3, Vector6};
/// use outfit::kepler::{propagate_universal, propagate_universal_with_stm, SolverType};
///
/// let position = Vector3::new(1.2, 0.7, -0.1);
/// let velocity = Vector3::new(-0.007, 0.009, 0.0007);
/// let (t0, t1) = (60000.0, 60010.0);
///
/// let output = propagate_universal_with_stm(&position, &velocity, t0, t1, SolverType::default())?;
///
/// let velocity_change = Vector3::new(1e-7, -2e-7, 0.0);
/// let predicted_change = output.stm * Vector6::new(0.0, 0.0, 0.0, 1e-7, -2e-7, 0.0);
///
/// let perturbed = propagate_universal(
///     &position, &(velocity + velocity_change), t0, t1, SolverType::default(),
/// )?;
/// let actual_position_change = perturbed.r1 - output.propagation.r1;
/// let predicted_position_change = predicted_change.fixed_rows::<3>(0);
///
/// assert!((actual_position_change - predicted_position_change).norm() < 1e-11);
/// # Ok::<(), outfit::outfit_errors::OutfitError>(())
/// ```
///
/// See also
/// --------
/// * [`propagate_universal_with_position_partials`] – Position rows only.
/// * [`propagate_universal`](crate::kepler::propagate_universal) – Propagation
///   without derivatives.
pub fn propagate_universal_with_stm(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    t0: f64,
    t1: f64,
    solver_type: SolverType,
) -> Result<UniversalPropagStmResult, OutfitError> {
    let detailed = propagate_universal_detailed(position, velocity, t0, t1, solver_type)?;
    let coefficients = lagrange_coefficients(&detailed.result);
    let gradients = lagrange_gradients(position, velocity, &detailed);

    let stm = stack_rows(
        &position_partials(&coefficients, &gradients, position, velocity),
        &velocity_partials(&coefficients, &gradients, position, velocity),
    );

    Ok(UniversalPropagStmResult {
        propagation: detailed.result,
        stm,
    })
}

/// Propagate a Cartesian state with the two-body model and return the
/// derivative of the propagated position with respect to the initial state.
///
/// The result is the first three rows of the matrix returned by
/// [`propagate_universal_with_stm`],
///
/// $$\frac{\partial \mathbf{r}_1}{\partial (\mathbf{r}_0, \mathbf{v}_0)}
///   = \left[\, \frac{\partial \mathbf{r}_1}{\partial \mathbf{r}_0}
///   \;\middle|\; \frac{\partial \mathbf{r}_1}{\partial \mathbf{v}_0} \,\right]
///   \in \mathbb{R}^{3 \times 6},$$
///
/// computed with the same formulas, without the velocity rows. Units,
/// conventions, supported orbits and the derivation are those of
/// [`propagate_universal_with_stm`].
///
/// Arguments
/// ---------
/// * `position` – Initial heliocentric position $\mathbf{r}_0$ (AU).
/// * `velocity` – Initial heliocentric velocity $\mathbf{v}_0$ (AU/day).
/// * `t0` – Initial epoch (days, MJD).
/// * `t1` – Target epoch (days, MJD); may be earlier than `t0`.
/// * `solver_type` – Kepler solver and its settings.
///
/// Return
/// ------
/// * `Ok(UniversalPropagPositionPartialsResult)` – Propagated state and
///   $\partial \mathbf{r}_1 / \partial (\mathbf{r}_0, \mathbf{v}_0)$.
/// * `Err(OutfitError)` – Same conditions as
///   [`propagate_universal_with_stm`].
///
/// Example
/// -------
/// When the initial state depends on parameters $\mathbf{q}$, the
/// derivative of the propagated position with respect to them is
/// $\partial \mathbf{r}_1 / \partial \mathbf{q}
///  = \partial \mathbf{r}_1 / \partial (\mathbf{r}_0, \mathbf{v}_0) \cdot
///  \partial (\mathbf{r}_0, \mathbf{v}_0) / \partial \mathbf{q}$:
///
/// ```rust
/// use nalgebra::{Matrix6x2, Vector3};
/// use outfit::kepler::{propagate_universal_with_position_partials, SolverType};
///
/// // Initial state r0 = d * u, v0 = w + d_dot * u, parametrised by the
/// // distance d along a fixed unit vector u and the radial rate d_dot.
/// let u = Vector3::new(0.6, 0.8, 0.0);
/// let w = Vector3::new(-0.009, 0.007, 0.0005);
/// let (distance, distance_rate) = (2.0, 0.001);
/// let position = u * distance;
/// let velocity = w + u * distance_rate;
///
/// // Columns: d(r0, v0)/d(distance) and d(r0, v0)/d(distance_rate).
/// let mut state_wrt_parameters = Matrix6x2::zeros();
/// state_wrt_parameters.fixed_view_mut::<3, 1>(0, 0).copy_from(&u);
/// state_wrt_parameters.fixed_view_mut::<3, 1>(3, 1).copy_from(&u);
///
/// let output = propagate_universal_with_position_partials(
///     &position, &velocity, 60000.0, 60005.0, SolverType::default(),
/// )?;
/// let position_wrt_parameters = output.position_partials * state_wrt_parameters;
/// assert_eq!(position_wrt_parameters.shape(), (3, 2));
/// # Ok::<(), outfit::outfit_errors::OutfitError>(())
/// ```
pub fn propagate_universal_with_position_partials(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    t0: f64,
    t1: f64,
    solver_type: SolverType,
) -> Result<UniversalPropagPositionPartialsResult, OutfitError> {
    let detailed = propagate_universal_detailed(position, velocity, t0, t1, solver_type)?;
    let coefficients = lagrange_coefficients(&detailed.result);
    let gradients = lagrange_gradients(position, velocity, &detailed);

    Ok(UniversalPropagPositionPartialsResult {
        position_partials: position_partials(&coefficients, &gradients, position, velocity),
        propagation: detailed.result,
    })
}

/// Lagrange coefficients as computed by the propagation.
fn lagrange_coefficients(result: &UniversalPropagResult) -> LagrangeCoefficients {
    LagrangeCoefficients {
        f: result.f_lag,
        g: result.g_lag,
        f_dot: result.f_dot,
        g_dot: result.g_dot,
    }
}

/// Gradients of the Lagrange coefficients with respect to the initial
/// Cartesian state, from the intermediate quantities of a propagation.
fn lagrange_gradients(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    detailed: &DetailedUniversalPropagation,
) -> LagrangeStateGradients {
    let gravitational_parameter = GAUSS_GRAV * GAUSS_GRAV;
    let scalars = &detailed.initial_scalars;

    let stumpff = ExtendedStumpff::from_low_order(
        detailed.kepler_solution.universal_anomaly,
        scalars.energy_parameter,
        detailed.kepler_solution.as_raw_stumpff(),
    );
    let scalar_gradients = lagrange_scalar_gradients(
        scalars,
        &stumpff,
        detailed.propagated_radius,
        gravitational_parameter.sqrt(),
    );
    let scalars_jacobian =
        initial_scalars_jacobian(position, velocity, scalars.radius, gravitational_parameter);

    lagrange_state_gradients(&scalar_gradients, &scalars_jacobian)
}
