//! Scalar invariants of an initial state, shared by every routine that
//! solves the universal Kepler equation from a Cartesian state.

use nalgebra::Vector3;

use crate::kepler::params::{SolverType, UniversalKeplerParams};

/// Scalars through which an initial state $(\mathbf{r}_0, \mathbf{v}_0)$
/// enters the universal-variable formulation.
///
/// $$r_0 = \|\mathbf{r}_0\|, \qquad
///   \sigma_0 = \frac{\mathbf{r}_0 \cdot \mathbf{v}_0}{\sqrt{\mu}}, \qquad
///   \alpha = \frac{\|\mathbf{v}_0\|^2 - 2\mu / r_0}{\mu} = -\frac{1}{a}$$
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct InitialStateScalars {
    /// Initial heliocentric distance $r_0$ (AU).
    pub radius: f64,
    /// Radial-velocity proxy $\sigma_0$ (AU$^{1/2}$).
    pub radial_velocity_proxy: f64,
    /// Energy parameter $\alpha = -1/a$ (1/AU).
    pub energy_parameter: f64,
}

impl InitialStateScalars {
    /// Compute $(r_0, \sigma_0, \alpha)$ from a Cartesian state.
    ///
    /// Arguments
    /// ---------
    /// * `position` – Position $\mathbf{r}_0$ (AU).
    /// * `velocity` – Velocity $\mathbf{v}_0$ (AU/day).
    /// * `gravitational_parameter` – $\mu$ (AU³/day²).
    ///
    /// The caller is responsible for rejecting a zero position, for which
    /// $\alpha$ is not finite.
    pub(crate) fn from_state(
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        gravitational_parameter: f64,
    ) -> Self {
        let radius = position.norm();
        let radial_velocity_proxy = position.dot(velocity) / gravitational_parameter.sqrt();
        let energy_parameter = (velocity.norm_squared() - 2.0 * gravitational_parameter / radius)
            / gravitational_parameter;
        Self {
            radius,
            radial_velocity_proxy,
            energy_parameter,
        }
    }

    /// Eccentricity $e = \sqrt{1 + \alpha\, h^2 / \mu}$ of the orbit, with
    /// $h = \|\mathbf{r}_0 \times \mathbf{v}_0\|$, clamped at zero.
    ///
    /// The universal Kepler solvers only use it to build their initial
    /// guess.
    pub(crate) fn eccentricity(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        gravitational_parameter: f64,
    ) -> f64 {
        let angular_momentum_squared = position.cross(velocity).norm_squared();
        (1.0 + self.energy_parameter * angular_momentum_squared / gravitational_parameter)
            .sqrt()
            .max(0.0)
    }

    /// Inputs of the universal Kepler equation for a time of flight from
    /// this state.
    ///
    /// Arguments
    /// ---------
    /// * `time_of_flight` – $\Delta t$ (days), of either sign.
    /// * `eccentricity` – Eccentricity used to seed the solver.
    /// * `gravitational_parameter` – $\mu$ (AU³/day²).
    /// * `solver_type` – Solver and its settings.
    pub(crate) fn kepler_params(
        &self,
        time_of_flight: f64,
        eccentricity: f64,
        gravitational_parameter: f64,
        solver_type: SolverType,
    ) -> UniversalKeplerParams {
        UniversalKeplerParams {
            dt: time_of_flight,
            r0: self.radius,
            sig0: self.radial_velocity_proxy,
            mu: gravitational_parameter,
            alpha: self.energy_parameter,
            e0: eccentricity,
            solver_type,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::GAUSS_GRAV_SQUARED;
    use crate::kepler::test_fixtures::ConicElements;
    use approx::assert_relative_eq;

    #[test]
    fn recovers_semi_major_axis_and_eccentricity() {
        let (position, velocity) = ConicElements::elliptic(2.5, 0.2, 1.0).to_state();
        let scalars = InitialStateScalars::from_state(&position, &velocity, GAUSS_GRAV_SQUARED);
        assert_relative_eq!(scalars.energy_parameter, -1.0 / 2.5, max_relative = 1e-12);
        assert_relative_eq!(
            scalars.eccentricity(&position, &velocity, GAUSS_GRAV_SQUARED),
            0.2,
            max_relative = 1e-12
        );
    }

    #[test]
    fn radial_velocity_proxy_vanishes_at_periapsis() {
        let (position, velocity) = ConicElements::from_periapsis(1.3, 1.5, 0.0).to_state();
        let scalars = InitialStateScalars::from_state(&position, &velocity, GAUSS_GRAV_SQUARED);
        assert!(scalars.radial_velocity_proxy.abs() < 1e-15);
        assert_relative_eq!(scalars.radius, 1.3, max_relative = 1e-14);
        assert!(scalars.energy_parameter > 0.0);
    }

    #[test]
    fn circular_orbit_eccentricity_is_clamped_to_zero() {
        let (position, velocity) = ConicElements::elliptic(1.7, 0.0, 0.4).to_state();
        let scalars = InitialStateScalars::from_state(&position, &velocity, GAUSS_GRAV_SQUARED);
        let eccentricity = scalars.eccentricity(&position, &velocity, GAUSS_GRAV_SQUARED);
        assert!((0.0..1e-7).contains(&eccentricity));
    }
}
