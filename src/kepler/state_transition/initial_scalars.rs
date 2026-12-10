//! Jacobian of the scalar invariants $(r_0, \sigma_0, \alpha)$ of the initial
//! state with respect to the Cartesian state $(\mathbf{r}_0, \mathbf{v}_0)$.
//!
//! Definitions
//! -----------
//! $$r_0 = \|\mathbf{r}_0\|, \qquad
//!   \sigma_0 = \frac{\mathbf{r}_0 \cdot \mathbf{v}_0}{\sqrt{\mu}}, \qquad
//!   \alpha = \frac{\|\mathbf{v}_0\|^2}{\mu} - \frac{2}{r_0}$$
//!
//! Gradients
//! ---------
//! | Scalar | $\partial / \partial \mathbf{r}_0$ | $\partial / \partial \mathbf{v}_0$ |
//! |---|---|---|
//! | $r_0$ | $\mathbf{r}_0^\top / r_0$ | $\mathbf{0}$ |
//! | $\sigma_0$ | $\mathbf{v}_0^\top / \sqrt{\mu}$ | $\mathbf{r}_0^\top / \sqrt{\mu}$ |
//! | $\alpha$ | $2 \, \mathbf{r}_0^\top / r_0^3$ | $2 \, \mathbf{v}_0^\top / \mu$ |

use nalgebra::{Matrix3x6, Vector3};

use crate::kepler::initial_state::InitialStateScalars;

/// Row index of $r_0$ in the scalar Jacobian.
pub(crate) const RADIUS_ROW: usize = 0;
/// Row index of $\sigma_0$ in the scalar Jacobian.
pub(crate) const RADIAL_VELOCITY_PROXY_ROW: usize = 1;
/// Row index of $\alpha$ in the scalar Jacobian.
pub(crate) const ENERGY_PARAMETER_ROW: usize = 2;

impl InitialStateScalars {
    /// Jacobian $\partial(r_0, \sigma_0, \alpha) / \partial(\mathbf{r}_0, \mathbf{v}_0)$.
    ///
    /// Arguments
    /// ---------
    /// * `position` – Initial position $\mathbf{r}_0$ (AU), from which `self`
    ///   was computed.
    /// * `velocity` – Initial velocity $\mathbf{v}_0$ (AU/day).
    /// * `gravitational_parameter` – $\mu$ (AU³/day²).
    ///
    /// Return
    /// ------
    /// * A $3 \times 6$ matrix whose rows are the gradients of $r_0$,
    ///   $\sigma_0$ and $\alpha$ (see [`RADIUS_ROW`],
    ///   [`RADIAL_VELOCITY_PROXY_ROW`], [`ENERGY_PARAMETER_ROW`]) and whose
    ///   columns are $(x_0, y_0, z_0, \dot x_0, \dot y_0, \dot z_0)$.
    pub(crate) fn jacobian(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        gravitational_parameter: f64,
    ) -> Matrix3x6<f64> {
        let radius = self.radius;
        let sqrt_mu = gravitational_parameter.sqrt();

        let radius_wrt_position = position / radius;
        let proxy_wrt_position = velocity / sqrt_mu;
        let proxy_wrt_velocity = position / sqrt_mu;
        let energy_wrt_position = position * (2.0 / (radius * radius * radius));
        let energy_wrt_velocity = velocity * (2.0 / gravitational_parameter);

        let mut jacobian = Matrix3x6::zeros();
        jacobian
            .fixed_view_mut::<1, 3>(RADIUS_ROW, 0)
            .copy_from(&radius_wrt_position.transpose());
        jacobian
            .fixed_view_mut::<1, 3>(RADIAL_VELOCITY_PROXY_ROW, 0)
            .copy_from(&proxy_wrt_position.transpose());
        jacobian
            .fixed_view_mut::<1, 3>(RADIAL_VELOCITY_PROXY_ROW, 3)
            .copy_from(&proxy_wrt_velocity.transpose());
        jacobian
            .fixed_view_mut::<1, 3>(ENERGY_PARAMETER_ROW, 0)
            .copy_from(&energy_wrt_position.transpose());
        jacobian
            .fixed_view_mut::<1, 3>(ENERGY_PARAMETER_ROW, 3)
            .copy_from(&energy_wrt_velocity.transpose());
        jacobian
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::GAUSS_GRAV_SQUARED;
    use nalgebra::Vector6;
    use proptest::prelude::*;

    const MU: f64 = GAUSS_GRAV_SQUARED;

    /// Independent evaluation of $(r_0, \sigma_0, \alpha)$ from a 6-vector state.
    fn scalars_of(state: &Vector6<f64>) -> Vector3<f64> {
        let position = state.fixed_rows::<3>(0).into_owned();
        let velocity = state.fixed_rows::<3>(3).into_owned();
        let radius = position.norm();
        Vector3::new(
            radius,
            position.dot(&velocity) / MU.sqrt(),
            velocity.norm_squared() / MU - 2.0 / radius,
        )
    }

    fn jacobian_of(state: &Vector6<f64>) -> Matrix3x6<f64> {
        let position = state.fixed_rows::<3>(0).into_owned();
        let velocity = state.fixed_rows::<3>(3).into_owned();
        InitialStateScalars::from_state(&position, &velocity, MU).jacobian(&position, &velocity, MU)
    }

    /// Central differences with a step of $10^{-6}$ times the norm of the
    /// perturbed vector (position or velocity).
    fn central_difference_jacobian(state: &Vector6<f64>) -> Matrix3x6<f64> {
        let position_step = 1e-6 * state.fixed_rows::<3>(0).norm();
        let velocity_step = 1e-6 * state.fixed_rows::<3>(3).norm();
        let mut jacobian = Matrix3x6::zeros();
        for column in 0..6 {
            let step = if column < 3 {
                position_step
            } else {
                velocity_step
            };
            let mut plus = *state;
            let mut minus = *state;
            plus[column] += step;
            minus[column] -= step;
            let derivative = (scalars_of(&plus) - scalars_of(&minus)) / (2.0 * step);
            jacobian.set_column(column, &derivative);
        }
        jacobian
    }

    #[test]
    fn velocity_does_not_affect_radius() {
        let state = Vector6::new(1.2, -0.4, 0.1, 0.003, 0.011, -0.002);
        let jacobian = jacobian_of(&state);
        for column in 3..6 {
            assert_eq!(jacobian[(RADIUS_ROW, column)], 0.0);
        }
    }

    #[test]
    fn radius_gradient_is_unit_vector() {
        let state = Vector6::new(1.2, -0.4, 0.1, 0.003, 0.011, -0.002);
        let jacobian = jacobian_of(&state);
        let gradient = jacobian.fixed_view::<1, 3>(RADIUS_ROW, 0);
        assert!((gradient.norm() - 1.0).abs() < 1e-15);
    }

    proptest! {
        #[test]
        fn prop_matches_finite_differences(
            x in -5.0f64..5.0, y in -5.0f64..5.0, z in -1.0f64..1.0,
            vx in -0.03f64..0.03, vy in -0.03f64..0.03, vz in -0.01f64..0.01,
        ) {
            let state = Vector6::new(x, y, z, vx, vy, vz);
            prop_assume!(state.fixed_rows::<3>(0).norm() > 0.1);
            prop_assume!(state.fixed_rows::<3>(3).norm() > 1e-4);
            let analytic = jacobian_of(&state);
            let numeric = central_difference_jacobian(&state);
            for row in 0..3 {
                let scale = analytic.row(row).norm();
                let error = (analytic.row(row) - numeric.row(row)).norm();
                prop_assert!(error <= 1e-7 * scale, "row {}: error {} scale {}", row, error, scale);
            }
        }
    }
}
