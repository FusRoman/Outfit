//! Residual of the universal Kepler equation, shared by every solver.

use crate::kepler::params::UniversalKeplerParams;
use crate::kepler::stumpff::s_funct;

/// Value and $\psi$-derivative of the universal Kepler residual at one
/// value of $\psi$, with the Stumpff values they were computed from.
///
/// $$K(\psi) = r_0 s_1 + \sigma_0 s_2 + s_3 - \sqrt{\mu}\, \Delta t, \qquad
///   K'(\psi) = r_0 s_0 + \sigma_0 s_1 + s_2$$
///
/// $K'(\psi)$ follows from $\mathrm{d}s_k / \mathrm{d}\psi = s_{k-1}$ and
/// equals the propagated distance $r_1$.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct KeplerResidual {
    /// $K(\psi)$ (AU$^{3/2}$).
    pub value: f64,
    /// $K'(\psi)$ (AU).
    pub psi_derivative: f64,
    /// $(s_0, s_1, s_2, s_3)$ at $(\psi, \alpha)$.
    pub stumpff: (f64, f64, f64, f64),
}

impl UniversalKeplerParams {
    /// Evaluate the universal Kepler residual and its derivative at `psi`.
    #[inline]
    pub(crate) fn kepler_residual(&self, psi: f64) -> KeplerResidual {
        let stumpff @ (s0, s1, s2, s3) = s_funct(psi, self.alpha);
        KeplerResidual {
            value: self.r0 * s1 + self.sig0 * s2 + s3 - self.mu.sqrt() * self.dt,
            psi_derivative: self.r0 * s0 + self.sig0 * s1 + s2,
            stumpff,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::constants::GAUSS_GRAV_SQUARED;
    use crate::kepler::test_fixtures::reference_solver_type;
    use crate::kepler::UniversalKeplerParams;

    fn params(time_of_flight: f64) -> UniversalKeplerParams {
        UniversalKeplerParams {
            dt: time_of_flight,
            r0: 2.2,
            sig0: 0.3,
            mu: GAUSS_GRAV_SQUARED,
            alpha: -0.45,
            e0: 0.2,
            solver_type: reference_solver_type(),
        }
    }

    #[test]
    fn residual_at_zero_is_minus_scaled_time_of_flight() {
        let residual = params(3.0).kepler_residual(0.0);
        assert_eq!(residual.value, -GAUSS_GRAV_SQUARED.sqrt() * 3.0);
        assert_eq!(residual.psi_derivative, 2.2);
    }

    #[test]
    fn derivative_matches_finite_difference() {
        let params = params(10.0);
        let (psi, step) = (0.7, 1e-6);
        let numeric = (params.kepler_residual(psi + step).value
            - params.kepler_residual(psi - step).value)
            / (2.0 * step);
        let analytic = params.kepler_residual(psi).psi_derivative;
        assert!((numeric - analytic).abs() < 1e-8 * analytic.abs());
    }

    #[test]
    fn residual_vanishes_at_solution() {
        let params = params(-25.0);
        let solution = params.solve().expect("solver should converge");
        let residual = params.kepler_residual(solution.universal_anomaly);
        assert!(residual.value.abs() < 1e-12);
    }
}
