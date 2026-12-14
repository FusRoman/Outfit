//! Fixtures shared by the tests of the `kepler` module: the reference
//! solver configuration, a reference epoch, and test states built from
//! orbital elements.

use nalgebra::{Rotation3, Vector3};

use crate::kepler::{SolverKind, SolverType};
use crate::GAUSS_GRAV;

/// Reference epoch (MJD). Only time differences matter for two-body motion.
pub(crate) const T0: f64 = 60000.0;

/// Solver configuration used by the tests: Newton–Raphson with
/// Brent–Dekker fallback and the default settings (tolerance
/// $100\,\varepsilon$, no warm start).
pub(crate) fn reference_solver_type() -> SolverType {
    SolverType {
        kind: SolverKind::Auto,
        ..SolverType::default()
    }
}

/// [`reference_solver_type`] with a warm start for the universal anomaly.
pub(crate) fn reference_solver_type_with_guess(psi_guess: Option<f64>) -> SolverType {
    let mut solver_type = reference_solver_type();
    solver_type.params.psi_guess = psi_guess;
    solver_type
}

/// Orientation and shape of a conic orbit, with the position on it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ConicElements {
    /// Periapsis distance $q$ (AU).
    pub periapsis_distance: f64,
    /// Eccentricity $e$.
    pub eccentricity: f64,
    /// True anomaly $\nu$ (rad).
    pub true_anomaly: f64,
    /// Inclination $i$ (rad).
    pub inclination: f64,
    /// Longitude of the ascending node $\Omega$ (rad).
    pub ascending_node: f64,
    /// Argument of periapsis $\omega$ (rad).
    pub periapsis_argument: f64,
}

impl ConicElements {
    /// Elliptic elements from the semi-major axis, with a fixed generic
    /// orientation.
    pub(crate) fn elliptic(semi_major_axis: f64, eccentricity: f64, true_anomaly: f64) -> Self {
        Self {
            periapsis_distance: semi_major_axis * (1.0 - eccentricity),
            eccentricity,
            true_anomaly,
            inclination: 0.3,
            ascending_node: 1.1,
            periapsis_argument: 2.2,
        }
    }

    /// Elements from the periapsis distance, with a fixed generic
    /// orientation. Valid for every eccentricity.
    pub(crate) fn from_periapsis(
        periapsis_distance: f64,
        eccentricity: f64,
        true_anomaly: f64,
    ) -> Self {
        Self {
            periapsis_distance,
            eccentricity,
            true_anomaly,
            inclination: 0.5,
            ascending_node: -0.7,
            periapsis_argument: 0.9,
        }
    }

    /// Heliocentric Cartesian state $(\mathbf{r}, \mathbf{v})$ in AU and AU/day.
    pub(crate) fn to_state(self) -> (Vector3<f64>, Vector3<f64>) {
        let mu = GAUSS_GRAV * GAUSS_GRAV;
        let e = self.eccentricity;
        let nu = self.true_anomaly;
        let semi_latus_rectum = self.periapsis_distance * (1.0 + e);
        let angular_momentum = (mu * semi_latus_rectum).sqrt();
        let radius = semi_latus_rectum / (1.0 + e * nu.cos());

        let position_perifocal = Vector3::new(radius * nu.cos(), radius * nu.sin(), 0.0);
        let velocity_perifocal =
            (mu / angular_momentum) * Vector3::new(-nu.sin(), e + nu.cos(), 0.0);

        let rotation = Rotation3::from_axis_angle(&Vector3::z_axis(), self.ascending_node)
            * Rotation3::from_axis_angle(&Vector3::x_axis(), self.inclination)
            * Rotation3::from_axis_angle(&Vector3::z_axis(), self.periapsis_argument);

        (rotation * position_perifocal, rotation * velocity_perifocal)
    }
}
