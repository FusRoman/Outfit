//! Shared helpers for the tests of the state transition matrix: test
//! states built from orbital elements, a finite-difference reference, and
//! matrix comparison utilities.

use nalgebra::{Matrix3, Matrix6, Rotation3, Vector3, Vector6};
use proptest::prelude::*;

use crate::kepler::{
    propagate_universal, ParabolicPrelimMethod, SolverKind, SolverParams, SolverType,
};
use crate::GAUSS_GRAV;

/// Reference epoch (MJD). Only time differences matter for two-body motion.
pub(crate) const T0: f64 = 60000.0;

/// Relative step used for central finite differences on each state
/// component.
pub(crate) const FINITE_DIFFERENCE_RELATIVE_STEP: f64 = 1e-6;

/// Solver configuration used throughout the tests.
pub(crate) fn test_solver_type() -> SolverType {
    SolverType {
        kind: SolverKind::Auto,
        params: SolverParams {
            convergency: 2.220446049250313e-14,
            psi_guess: None,
            max_iter_prelim_kepuni: 20,
            parabolic_solving_method: ParabolicPrelimMethod::Cardano,
        },
    }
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

/// Concatenate position and velocity into a 6-vector.
pub(crate) fn to_state_vector(position: &Vector3<f64>, velocity: &Vector3<f64>) -> Vector6<f64> {
    Vector6::new(
        position.x, position.y, position.z, velocity.x, velocity.y, velocity.z,
    )
}

/// Propagate a 6-vector state with [`propagate_universal`].
pub(crate) fn propagate_state(state: &Vector6<f64>, t0: f64, t1: f64) -> Vector6<f64> {
    let position = state.fixed_rows::<3>(0).into_owned();
    let velocity = state.fixed_rows::<3>(3).into_owned();
    let result = propagate_universal(&position, &velocity, t0, t1, test_solver_type())
        .expect("propagation of a perturbed state should succeed");
    to_state_vector(&result.r1, &result.v1)
}

/// Number of units in the last place assumed for the rounding noise of a
/// propagated state. It covers the rounding of $\mathbf{r}_1$ and
/// $\mathbf{v}_1$ themselves and the residual left by the Kepler solver.
pub(crate) const PROPAGATION_NOISE_ULPS: f64 = 100.0;

/// Central finite-difference approximation of the state transition matrix,
/// with the steps that were used.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FiniteDifferenceStm {
    /// Approximated matrix.
    pub matrix: Matrix6<f64>,
    /// Step applied to each position component (AU).
    pub position_step: f64,
    /// Step applied to each velocity component (AU/day).
    pub velocity_step: f64,
    /// Norm of the propagated position (AU).
    pub propagated_position_norm: f64,
    /// Norm of the propagated velocity (AU/day).
    pub propagated_velocity_norm: f64,
}

impl FiniteDifferenceStm {
    /// Approximate $\Phi(t_1, t_0)$ by central differences of
    /// [`propagate_universal`].
    ///
    /// Each position component is perturbed by
    /// [`FINITE_DIFFERENCE_RELATIVE_STEP`]` × |r0|` and each velocity
    /// component by [`FINITE_DIFFERENCE_RELATIVE_STEP`]` × |v0|`.
    pub(crate) fn compute(
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        t0: f64,
        t1: f64,
    ) -> Self {
        let state = to_state_vector(position, velocity);
        let position_step = FINITE_DIFFERENCE_RELATIVE_STEP * position.norm();
        let velocity_step = FINITE_DIFFERENCE_RELATIVE_STEP * velocity.norm();

        let mut matrix = Matrix6::zeros();
        for column in 0..6 {
            let step = if column < 3 {
                position_step
            } else {
                velocity_step
            };
            let mut plus = state;
            let mut minus = state;
            plus[column] += step;
            minus[column] -= step;
            let derivative =
                (propagate_state(&plus, t0, t1) - propagate_state(&minus, t0, t1)) / (2.0 * step);
            matrix.set_column(column, &derivative);
        }

        let propagated = propagate_state(&state, t0, t1);
        Self {
            matrix,
            position_step,
            velocity_step,
            propagated_position_norm: propagated.fixed_rows::<3>(0).norm(),
            propagated_velocity_norm: propagated.fixed_rows::<3>(3).norm(),
        }
    }

    /// Rounding noise expected on the Frobenius norm of one $3 \times 3$
    /// block of the difference quotient: about
    /// [`PROPAGATION_NOISE_ULPS`]` × ε × |output| / step` per entry.
    ///
    /// This floor matters only when a perturbation barely moves the output,
    /// for instance the effect of the initial velocity on the position after
    /// a few minutes; for times of flight of a day or more it is negligible
    /// against the relative tolerance.
    fn block_noise_floor(&self, output_is_position: bool, input_is_position: bool) -> f64 {
        let output_norm = if output_is_position {
            self.propagated_position_norm
        } else {
            self.propagated_velocity_norm
        };
        let step = if input_is_position {
            self.position_step
        } else {
            self.velocity_step
        };
        3.0 * PROPAGATION_NOISE_ULPS * f64::EPSILON * output_norm / step
    }

    /// Compare an analytic matrix with this approximation, block by block.
    ///
    /// Each block $B$ must satisfy
    /// $\|B_{\text{analytic}} - B_{\text{numeric}}\|_F \le
    ///  \text{relative\_tolerance} \cdot \|B_{\text{numeric}}\|_F + \text{noise floor}$.
    pub(crate) fn check(
        &self,
        analytic: &Matrix6<f64>,
        relative_tolerance: f64,
    ) -> Result<(), String> {
        for (row, column, name) in BLOCK_LAYOUT {
            let analytic_block = analytic.fixed_view::<3, 3>(row, column);
            let numeric_block = self.matrix.fixed_view::<3, 3>(row, column);
            let error = (analytic_block - numeric_block).norm();
            let floor = self.block_noise_floor(row == 0, column == 0);
            let allowed = relative_tolerance * numeric_block.norm() + floor;
            if error > allowed {
                return Err(format!(
                    "block {name}: error {error:e} > allowed {allowed:e} \
                     (relative error {:e}, noise floor {floor:e})",
                    error / numeric_block.norm()
                ));
            }
        }
        Ok(())
    }
}

/// Top-left corner and name of the four $3 \times 3$ blocks of $\Phi$.
const BLOCK_LAYOUT: [(usize, usize, &str); 4] = [
    (0, 0, "dr1/dr0"),
    (0, 3, "dr1/dv0"),
    (3, 0, "dv1/dr0"),
    (3, 3, "dv1/dv0"),
];

/// The canonical symplectic matrix $J = \begin{pmatrix} 0 & I_3 \\ -I_3 & 0 \end{pmatrix}$.
pub(crate) fn symplectic_unit() -> Matrix6<f64> {
    let mut unit = Matrix6::zeros();
    unit.fixed_view_mut::<3, 3>(0, 3)
        .copy_from(&Matrix3::identity());
    unit.fixed_view_mut::<3, 3>(3, 0)
        .copy_from(&(-Matrix3::identity()));
    unit
}

/// Strategy for elliptic states with $a \in [1, 5]$ AU and $e \in [0, 0.9]$.
pub(crate) fn arb_elliptic_state() -> impl Strategy<Value = (Vector3<f64>, Vector3<f64>)> {
    (
        1.0f64..5.0,
        0.0f64..0.9,
        -std::f64::consts::PI..std::f64::consts::PI,
        0.0f64..std::f64::consts::PI,
        0.0f64..std::f64::consts::TAU,
        0.0f64..std::f64::consts::TAU,
    )
        .prop_map(|(a, e, nu, i, node, omega)| {
            ConicElements {
                periapsis_distance: a * (1.0 - e),
                eccentricity: e,
                true_anomaly: nu,
                inclination: i,
                ascending_node: node,
                periapsis_argument: omega,
            }
            .to_state()
        })
}

/// Strategy for hyperbolic states with $q \in [0.5, 5]$ AU and
/// $e \in [1.05, 3]$, away from the asymptotes.
pub(crate) fn arb_hyperbolic_state() -> impl Strategy<Value = (Vector3<f64>, Vector3<f64>)> {
    (
        0.5f64..5.0,
        1.05f64..3.0,
        -1.0f64..1.0,
        0.0f64..std::f64::consts::PI,
        0.0f64..std::f64::consts::TAU,
        0.0f64..std::f64::consts::TAU,
    )
        .prop_map(|(q, e, nu_fraction, i, node, omega)| {
            let asymptotic_true_anomaly = (-1.0 / e).acos();
            ConicElements {
                periapsis_distance: q,
                eccentricity: e,
                true_anomaly: 0.8 * nu_fraction * asymptotic_true_anomaly,
                inclination: i,
                ascending_node: node,
                periapsis_argument: omega,
            }
            .to_state()
        })
}

/// Strategy mixing elliptic and hyperbolic states.
pub(crate) fn arb_state() -> impl Strategy<Value = (Vector3<f64>, Vector3<f64>)> {
    prop_oneof![4 => arb_elliptic_state(), 1 => arb_hyperbolic_state()]
}

/// Strategy for times of flight of either sign, up to 15 days.
pub(crate) fn arb_time_of_flight() -> impl Strategy<Value = f64> {
    prop_oneof![
        1 => -0.05f64..0.05,
        3 => -15.0f64..15.0,
    ]
}
