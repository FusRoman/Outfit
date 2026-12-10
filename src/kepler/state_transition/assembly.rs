//! Assembly of the state transition matrix from the Lagrange coefficients
//! and their gradients.
//!
//! Chain rule to the Cartesian state
//! ---------------------------------
//! Each Lagrange coefficient $c \in \{f, g, \dot f, \dot g\}$ depends on the
//! initial state only through $(r_0, \sigma_0, \alpha)$, so its gradient with
//! respect to $\mathbf{x}_0 = (\mathbf{r}_0, \mathbf{v}_0)$ is
//!
//! $$\frac{\partial c}{\partial \mathbf{x}_0}
//!   = \nabla c \cdot \frac{\partial (r_0, \sigma_0, \alpha)}{\partial \mathbf{x}_0}
//!   \qquad (1 \times 3 \cdot 3 \times 6).$$
//!
//! Blocks of the matrix
//! --------------------
//! Differentiating $\mathbf{r}_1 = f \mathbf{r}_0 + g \mathbf{v}_0$ and
//! $\mathbf{v}_1 = \dot f \mathbf{r}_0 + \dot g \mathbf{v}_0$ gives the two
//! $3 \times 6$ row blocks
//!
//! $$\frac{\partial \mathbf{r}_1}{\partial \mathbf{x}_0}
//!   = \left[\, f I_3 \;\middle|\; g I_3 \,\right] +
//!   \mathbf{r}_0 \frac{\partial f}{\partial \mathbf{x}_0} +
//!   \mathbf{v}_0 \frac{\partial g}{\partial \mathbf{x}_0}$$
//!
//! $$\frac{\partial \mathbf{v}_1}{\partial \mathbf{x}_0}
//!   = \left[\, \dot f I_3 \;\middle|\; \dot g I_3 \,\right] +
//!   \mathbf{r}_0 \frac{\partial \dot f}{\partial \mathbf{x}_0} +
//!   \mathbf{v}_0 \frac{\partial \dot g}{\partial \mathbf{x}_0}$$
//!
//! where each product of a column vector by a row vector is an outer product.

use nalgebra::{Matrix3, Matrix3x6, Matrix6, RowVector6, Vector3};

use super::lagrange_partials::LagrangeScalarGradients;

/// Gradients of the four Lagrange coefficients with respect to the initial
/// Cartesian state $(x_0, y_0, z_0, \dot x_0, \dot y_0, \dot z_0)$.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LagrangeStateGradients {
    /// $\partial f / \partial \mathbf{x}_0$.
    pub f: RowVector6<f64>,
    /// $\partial g / \partial \mathbf{x}_0$.
    pub g: RowVector6<f64>,
    /// $\partial \dot f / \partial \mathbf{x}_0$.
    pub f_dot: RowVector6<f64>,
    /// $\partial \dot g / \partial \mathbf{x}_0$.
    pub g_dot: RowVector6<f64>,
}

/// Values of the four Lagrange coefficients.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LagrangeCoefficients {
    /// $f$.
    pub f: f64,
    /// $g$ (days).
    pub g: f64,
    /// $\dot f$ (1/day).
    pub f_dot: f64,
    /// $\dot g$.
    pub g_dot: f64,
}

/// Map gradients over $(r_0, \sigma_0, \alpha)$ to gradients over the
/// Cartesian state, by the chain rule.
///
/// Arguments
/// ---------
/// * `scalar_gradients` – Gradients of $f, g, \dot f, \dot g$ over
///   $(r_0, \sigma_0, \alpha)$.
/// * `scalars_jacobian` – $\partial(r_0, \sigma_0, \alpha) / \partial \mathbf{x}_0$.
pub(crate) fn lagrange_state_gradients(
    scalar_gradients: &LagrangeScalarGradients,
    scalars_jacobian: &Matrix3x6<f64>,
) -> LagrangeStateGradients {
    LagrangeStateGradients {
        f: scalar_gradients.f * scalars_jacobian,
        g: scalar_gradients.g * scalars_jacobian,
        f_dot: scalar_gradients.f_dot * scalars_jacobian,
        g_dot: scalar_gradients.g_dot * scalars_jacobian,
    }
}

/// Derivative of $c_r \mathbf{r}_0 + c_v \mathbf{v}_0$ with respect to
/// $\mathbf{x}_0 = (\mathbf{r}_0, \mathbf{v}_0)$.
///
/// $$\left[\, c_r I_3 \;\middle|\; c_v I_3 \,\right] +
///   \mathbf{r}_0 \, \nabla c_r + \mathbf{v}_0 \, \nabla c_v$$
///
/// Arguments
/// ---------
/// * `position_coefficient`, `velocity_coefficient` – $c_r$ and $c_v$.
/// * `position_coefficient_gradient`, `velocity_coefficient_gradient` –
///   $\nabla c_r$ and $\nabla c_v$ over $\mathbf{x}_0$.
/// * `position`, `velocity` – $\mathbf{r}_0$ and $\mathbf{v}_0$.
pub(crate) fn linear_combination_jacobian(
    position_coefficient: f64,
    velocity_coefficient: f64,
    position_coefficient_gradient: &RowVector6<f64>,
    velocity_coefficient_gradient: &RowVector6<f64>,
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
) -> Matrix3x6<f64> {
    let mut block =
        position * position_coefficient_gradient + velocity * velocity_coefficient_gradient;
    let mut position_part = block.fixed_view_mut::<3, 3>(0, 0);
    position_part += Matrix3::from_diagonal_element(position_coefficient);
    let mut velocity_part = block.fixed_view_mut::<3, 3>(0, 3);
    velocity_part += Matrix3::from_diagonal_element(velocity_coefficient);
    block
}

/// Position rows $\partial \mathbf{r}_1 / \partial \mathbf{x}_0$ of the state
/// transition matrix.
pub(crate) fn position_partials(
    coefficients: &LagrangeCoefficients,
    gradients: &LagrangeStateGradients,
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
) -> Matrix3x6<f64> {
    linear_combination_jacobian(
        coefficients.f,
        coefficients.g,
        &gradients.f,
        &gradients.g,
        position,
        velocity,
    )
}

/// Velocity rows $\partial \mathbf{v}_1 / \partial \mathbf{x}_0$ of the state
/// transition matrix.
pub(crate) fn velocity_partials(
    coefficients: &LagrangeCoefficients,
    gradients: &LagrangeStateGradients,
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
) -> Matrix3x6<f64> {
    linear_combination_jacobian(
        coefficients.f_dot,
        coefficients.g_dot,
        &gradients.f_dot,
        &gradients.g_dot,
        position,
        velocity,
    )
}

/// Stack the position rows on top of the velocity rows.
pub(crate) fn stack_rows(
    position_rows: &Matrix3x6<f64>,
    velocity_rows: &Matrix3x6<f64>,
) -> Matrix6<f64> {
    let mut matrix = Matrix6::zeros();
    matrix.fixed_view_mut::<3, 6>(0, 0).copy_from(position_rows);
    matrix.fixed_view_mut::<3, 6>(3, 0).copy_from(velocity_rows);
    matrix
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_gradients_give_scaled_identities() {
        let block = linear_combination_jacobian(
            2.0,
            -3.0,
            &RowVector6::zeros(),
            &RowVector6::zeros(),
            &Vector3::new(1.0, 2.0, 3.0),
            &Vector3::new(0.1, 0.2, 0.3),
        );
        let expected_position = Matrix3::from_diagonal_element(2.0);
        let expected_velocity = Matrix3::from_diagonal_element(-3.0);
        assert_eq!(block.fixed_view::<3, 3>(0, 0), expected_position);
        assert_eq!(block.fixed_view::<3, 3>(0, 3), expected_velocity);
    }

    #[test]
    fn gradients_enter_as_outer_products() {
        let position = Vector3::new(1.0, 2.0, 3.0);
        let velocity = Vector3::new(-1.0, 0.5, 0.25);
        let position_gradient = RowVector6::new(1.0, 0.0, 0.0, 0.0, 0.0, 2.0);
        let velocity_gradient = RowVector6::new(0.0, 1.0, 0.0, 0.0, 0.0, 0.0);
        let block = linear_combination_jacobian(
            0.0,
            0.0,
            &position_gradient,
            &velocity_gradient,
            &position,
            &velocity,
        );
        for row in 0..3 {
            assert_eq!(block[(row, 0)], position[row]);
            assert_eq!(block[(row, 1)], velocity[row]);
            assert_eq!(block[(row, 5)], 2.0 * position[row]);
            assert_eq!(block[(row, 2)], 0.0);
        }
    }

    #[test]
    fn chain_rule_multiplies_by_scalar_jacobian() {
        let scalar_gradients = LagrangeScalarGradients {
            f: nalgebra::RowVector3::new(1.0, 0.0, 0.0),
            g: nalgebra::RowVector3::new(0.0, 1.0, 0.0),
            f_dot: nalgebra::RowVector3::new(0.0, 0.0, 1.0),
            g_dot: nalgebra::RowVector3::new(1.0, 1.0, 1.0),
        };
        let jacobian = Matrix3x6::from_fn(|row, column| (row * 6 + column) as f64);
        let gradients = lagrange_state_gradients(&scalar_gradients, &jacobian);
        assert_eq!(gradients.f, jacobian.row(0).into_owned());
        assert_eq!(gradients.g, jacobian.row(1).into_owned());
        assert_eq!(gradients.f_dot, jacobian.row(2).into_owned());
        assert_eq!(
            gradients.g_dot,
            jacobian.row(0) + jacobian.row(1) + jacobian.row(2)
        );
    }

    #[test]
    fn stacking_keeps_row_order() {
        let top = Matrix3x6::from_element(1.0);
        let bottom = Matrix3x6::from_element(2.0);
        let matrix = stack_rows(&top, &bottom);
        assert_eq!(matrix.fixed_view::<3, 6>(0, 0), top);
        assert_eq!(matrix.fixed_view::<3, 6>(3, 0), bottom);
    }
}
