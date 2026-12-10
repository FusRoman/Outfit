//! End-to-end tests of the state transition matrix: agreement with finite
//! differences, and the algebraic properties of the matrix (identity at
//! zero time of flight, composition, inverse, symplecticity).

use nalgebra::{Matrix3, Matrix6, Vector3};
use proptest::prelude::*;

use super::test_support::{arb_state, arb_time_of_flight, symplectic_unit, FiniteDifferenceStm};
use super::{propagate_universal_with_position_partials, propagate_universal_with_stm};
use crate::kepler::test_fixtures::{reference_solver_type, ConicElements, T0};
use crate::kepler::{propagate_universal, UniversalPropagResult};
use crate::outfit_errors::OutfitError;
use crate::GAUSS_GRAV;

/// Tolerance on the relative error of each $3 \times 3$ block against
/// central finite differences, on top of their rounding noise (see
/// [`FiniteDifferenceStm::check`]).
const FINITE_DIFFERENCE_TOLERANCE: f64 = 1e-6;

/// Tolerance for the algebraic identities, relative to the size of the
/// matrices involved.
const IDENTITY_TOLERANCE: f64 = 1e-10;

/// Tolerance on $\|\Phi(t_0, t_0) - I_6\|$. The Kepler solver stops once
/// its step falls below an absolute tolerance of about $2 \times 10^{-14}$,
/// so the propagation itself returns $|g| \lesssim r_0 \times 2 \times 10^{-14} / \sqrt{\mu}$
/// (about $10^{-11}$ day for $r_0 = 5$ AU) rather than exactly zero, and the
/// matrix inherits that offset in its upper-right block.
const ZERO_TIME_OF_FLIGHT_TOLERANCE: f64 = 1e-10;

/// One test input: an initial state and a time of flight.
#[derive(Debug, Clone, Copy)]
struct Scenario {
    name: &'static str,
    elements: ConicElements,
    time_of_flight: f64,
}

impl Scenario {
    fn state(&self) -> (Vector3<f64>, Vector3<f64>) {
        self.elements.to_state()
    }
}

/// Orbits covering the supported regimes.
fn reference_orbits() -> [(&'static str, ConicElements); 6] {
    [
        (
            "main_belt_a2.5_e0.2",
            ConicElements::elliptic(2.5, 0.2, 1.0),
        ),
        (
            "main_belt_a2.1_e0.1",
            ConicElements::elliptic(2.1, 0.1, -2.5),
        ),
        (
            "high_eccentricity_e0.95_near_perihelion",
            ConicElements::elliptic(2.5, 0.95, 0.3),
        ),
        (
            "hyperbolic_e1.5",
            ConicElements::from_periapsis(1.2, 1.5, 0.4),
        ),
        (
            "near_parabolic_elliptic",
            ConicElements::from_periapsis(1.0, 1.0 - 1e-4, 0.5),
        ),
        (
            "near_parabolic_hyperbolic",
            ConicElements::from_periapsis(1.0, 1.0 + 1e-4, -0.5),
        ),
    ]
}

/// Every reference orbit combined with times of flight of both signs, from
/// a fraction of an hour to several revolutions.
fn scenarios() -> Vec<Scenario> {
    let times_of_flight = [0.01, 1.0, 15.0, 400.0];
    reference_orbits()
        .into_iter()
        .flat_map(|(name, elements)| {
            times_of_flight.into_iter().flat_map(move |dt| {
                [dt, -dt].map(|time_of_flight| Scenario {
                    name,
                    elements,
                    time_of_flight,
                })
            })
        })
        .collect()
}

fn stm(position: &Vector3<f64>, velocity: &Vector3<f64>, t0: f64, t1: f64) -> Matrix6<f64> {
    propagate_universal_with_stm(position, velocity, t0, t1, reference_solver_type())
        .expect("propagation with STM should succeed")
        .stm
}

/// Relative distance between two matrices, scaled by the given norm.
fn relative_distance(a: &Matrix6<f64>, b: &Matrix6<f64>, scale: f64) -> f64 {
    (a - b).norm() / scale
}

fn assert_same_propagation(actual: &UniversalPropagResult, expected: &UniversalPropagResult) {
    assert_eq!(actual.r1, expected.r1);
    assert_eq!(actual.v1, expected.v1);
    assert_eq!(actual.f_lag.to_bits(), expected.f_lag.to_bits());
    assert_eq!(actual.g_lag.to_bits(), expected.g_lag.to_bits());
    assert_eq!(actual.f_dot.to_bits(), expected.f_dot.to_bits());
    assert_eq!(actual.g_dot.to_bits(), expected.g_dot.to_bits());
    assert_eq!(
        actual.universal_anomaly.to_bits(),
        expected.universal_anomaly.to_bits()
    );
}

/// Deviation from symplecticity, $\|\Phi^\top J \Phi - J\|$, relative to
/// $\|\Phi\|^2$.
fn symplectic_defect(matrix: &Matrix6<f64>) -> f64 {
    let unit = symplectic_unit();
    (matrix.transpose() * unit * matrix - unit).norm() / matrix.norm_squared()
}

// ---------------------------------------------------------------------------
// Agreement with finite differences
// ---------------------------------------------------------------------------

#[test]
fn matches_central_finite_differences() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let t1 = T0 + scenario.time_of_flight;
        let analytic = stm(&position, &velocity, T0, t1);
        let check = FiniteDifferenceStm::compute(&position, &velocity, T0, t1)
            .check(&analytic, FINITE_DIFFERENCE_TOLERANCE);
        assert!(
            check.is_ok(),
            "{} dt={}: {}",
            scenario.name,
            scenario.time_of_flight,
            check.unwrap_err()
        );
    }
}

/// Gravity gradient $G = \mu / r^3 \, (3 \hat{\mathbf{r}} \hat{\mathbf{r}}^\top - I_3)$.
fn gravity_gradient(position: &Vector3<f64>) -> Matrix3<f64> {
    let mu = GAUSS_GRAV * GAUSS_GRAV;
    let radius = position.norm();
    let direction = position / radius;
    (3.0 * direction * direction.transpose() - Matrix3::identity()) * (mu / radius.powi(3))
}

/// For a very short time of flight, finite differences are dominated by
/// rounding, so the matrix is checked against its Taylor expansion instead:
///
/// $$\Phi \approx \begin{pmatrix}
///   I + \tfrac{1}{2} G \Delta t^2 & I \Delta t + \tfrac{1}{6} G \Delta t^3 \\
///   G \Delta t & I + \tfrac{1}{2} G \Delta t^2
/// \end{pmatrix}.$$
///
/// The neglected terms involve the time derivative of $G$, whose relative
/// size is about $3 \Delta t \, v / r$ in the lower-left block and smaller
/// elsewhere; the tolerance is a small multiple of that bound.
#[test]
fn short_arc_matches_gravity_gradient_expansion() {
    for (name, elements) in reference_orbits() {
        let (position, velocity) = elements.to_state();
        for dt in [1e-4, -1e-4] {
            let matrix = stm(&position, &velocity, T0, T0 + dt);
            let gradient = gravity_gradient(&position);
            let tolerance = 10.0 * dt.abs() * velocity.norm() / position.norm() + 1e-9;
            let identity = Matrix3::identity();
            let expected = [
                (0, 0, identity + gradient * (0.5 * dt * dt)),
                (0, 3, identity * dt + gradient * (dt.powi(3) / 6.0)),
                (3, 0, gradient * dt),
                (3, 3, identity + gradient * (0.5 * dt * dt)),
            ];
            for (row, column, block) in expected {
                let actual = matrix.fixed_view::<3, 3>(row, column);
                let error = (actual - block).norm() / block.norm();
                assert!(
                    error < tolerance,
                    "{name} dt={dt}: block ({row}, {column}) relative error {error:e} \
                     (tolerance {tolerance:e})"
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Algebraic properties
// ---------------------------------------------------------------------------

#[test]
fn identity_at_zero_time_of_flight() {
    for (name, elements) in reference_orbits() {
        let (position, velocity) = elements.to_state();
        let matrix = stm(&position, &velocity, T0, T0);
        assert!(
            (matrix - Matrix6::identity()).norm() < ZERO_TIME_OF_FLIGHT_TOLERANCE,
            "{name}: Phi(t0, t0) differs from identity:\n{matrix}"
        );
    }
}

#[test]
fn composition_over_two_steps() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let t_mid = T0 + 0.4 * scenario.time_of_flight;
        let t_end = T0 + scenario.time_of_flight;

        let first =
            propagate_universal_with_stm(&position, &velocity, T0, t_mid, reference_solver_type())
                .expect("first step should succeed");
        let second = stm(&first.propagation.r1, &first.propagation.v1, t_mid, t_end);
        let direct = stm(&position, &velocity, T0, t_end);

        let composed = second * first.stm;
        let scale = second.norm() * first.stm.norm();
        let distance = relative_distance(&composed, &direct, scale);
        assert!(
            distance < IDENTITY_TOLERANCE,
            "{} dt={}: composition defect {distance:e}",
            scenario.name,
            scenario.time_of_flight
        );
    }
}

#[test]
fn backward_matrix_is_inverse_of_forward_matrix() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let t1 = T0 + scenario.time_of_flight;

        let forward =
            propagate_universal_with_stm(&position, &velocity, T0, t1, reference_solver_type())
                .expect("forward propagation should succeed");
        let backward = stm(&forward.propagation.r1, &forward.propagation.v1, t1, T0);

        let product = backward * forward.stm;
        let scale = backward.norm() * forward.stm.norm();
        let distance = relative_distance(&product, &Matrix6::identity(), scale);
        assert!(
            distance < IDENTITY_TOLERANCE,
            "{} dt={}: inverse defect {distance:e}",
            scenario.name,
            scenario.time_of_flight
        );
    }
}

#[test]
fn symplectic_with_unit_determinant() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let matrix = stm(&position, &velocity, T0, T0 + scenario.time_of_flight);

        let defect = symplectic_defect(&matrix);
        assert!(
            defect < IDENTITY_TOLERANCE,
            "{} dt={}: symplectic defect {defect:e}",
            scenario.name,
            scenario.time_of_flight
        );

        let determinant = matrix.determinant();
        assert!(
            (determinant - 1.0).abs() < 1e-8,
            "{} dt={}: determinant {determinant}",
            scenario.name,
            scenario.time_of_flight
        );
    }
}

// ---------------------------------------------------------------------------
// Consistency with the plain propagator and between the two entry points
// ---------------------------------------------------------------------------

#[test]
fn propagation_is_identical_to_propagate_universal() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let t1 = T0 + scenario.time_of_flight;
        let plain = propagate_universal(&position, &velocity, T0, t1, reference_solver_type())
            .expect("plain propagation should succeed");

        let with_stm =
            propagate_universal_with_stm(&position, &velocity, T0, t1, reference_solver_type())
                .expect("propagation with STM should succeed");
        assert_same_propagation(&with_stm.propagation, &plain);

        let with_partials = propagate_universal_with_position_partials(
            &position,
            &velocity,
            T0,
            t1,
            reference_solver_type(),
        )
        .expect("propagation with position partials should succeed");
        assert_same_propagation(&with_partials.propagation, &plain);
    }
}

#[test]
fn position_partials_are_the_top_rows_of_the_stm() {
    for scenario in scenarios() {
        let (position, velocity) = scenario.state();
        let t1 = T0 + scenario.time_of_flight;
        let full = stm(&position, &velocity, T0, t1);
        let partials = propagate_universal_with_position_partials(
            &position,
            &velocity,
            T0,
            t1,
            reference_solver_type(),
        )
        .expect("propagation with position partials should succeed")
        .position_partials;
        assert_eq!(partials, full.fixed_view::<3, 6>(0, 0).into_owned());
    }
}

#[test]
fn zero_position_is_rejected_like_propagate_universal() {
    let position = Vector3::zeros();
    let velocity = Vector3::new(0.01, 0.0, 0.0);
    let result =
        propagate_universal_with_stm(&position, &velocity, T0, T0 + 1.0, reference_solver_type());
    assert!(matches!(result, Err(OutfitError::DegenerateState(_))));

    let result = propagate_universal_with_position_partials(
        &position,
        &velocity,
        T0,
        T0 + 1.0,
        reference_solver_type(),
    );
    assert!(matches!(result, Err(OutfitError::DegenerateState(_))));
}

// ---------------------------------------------------------------------------
// Property-based tests
// ---------------------------------------------------------------------------

proptest! {
    #![proptest_config(ProptestConfig::with_cases(128))]

    #[test]
    fn prop_matches_central_finite_differences(
        (position, velocity) in arb_state(),
        dt in arb_time_of_flight(),
    ) {
        let t1 = T0 + dt;
        let analytic = stm(&position, &velocity, T0, t1);
        let check = FiniteDifferenceStm::compute(&position, &velocity, T0, t1)
            .check(&analytic, FINITE_DIFFERENCE_TOLERANCE);
        prop_assert!(check.is_ok(), "{}", check.unwrap_err());
    }

    #[test]
    fn prop_identity_at_zero_time_of_flight((position, velocity) in arb_state()) {
        let matrix = stm(&position, &velocity, T0, T0);
        prop_assert!((matrix - Matrix6::identity()).norm() < ZERO_TIME_OF_FLIGHT_TOLERANCE);
    }

    #[test]
    fn prop_composition(
        (position, velocity) in arb_state(),
        first_dt in arb_time_of_flight(),
        second_dt in arb_time_of_flight(),
    ) {
        let t_mid = T0 + first_dt;
        let t_end = t_mid + second_dt;
        let first = propagate_universal_with_stm(&position, &velocity, T0, t_mid, reference_solver_type())
            .expect("first step should succeed");
        let second = stm(&first.propagation.r1, &first.propagation.v1, t_mid, t_end);
        let direct = stm(&position, &velocity, T0, t_end);

        let scale = second.norm() * first.stm.norm();
        let distance = relative_distance(&(second * first.stm), &direct, scale);
        prop_assert!(distance < IDENTITY_TOLERANCE, "composition defect {:e}", distance);
    }

    #[test]
    fn prop_inverse(
        (position, velocity) in arb_state(),
        dt in arb_time_of_flight(),
    ) {
        let t1 = T0 + dt;
        let forward = propagate_universal_with_stm(&position, &velocity, T0, t1, reference_solver_type())
            .expect("forward propagation should succeed");
        let backward = stm(&forward.propagation.r1, &forward.propagation.v1, t1, T0);

        let scale = backward.norm() * forward.stm.norm();
        let distance = relative_distance(&(backward * forward.stm), &Matrix6::identity(), scale);
        prop_assert!(distance < IDENTITY_TOLERANCE, "inverse defect {:e}", distance);
    }

    #[test]
    fn prop_symplectic(
        (position, velocity) in arb_state(),
        dt in arb_time_of_flight(),
    ) {
        let matrix = stm(&position, &velocity, T0, T0 + dt);
        let defect = symplectic_defect(&matrix);
        prop_assert!(defect < IDENTITY_TOLERANCE, "symplectic defect {:e}", defect);
        prop_assert!((matrix.determinant() - 1.0).abs() < 1e-8);
    }

    #[test]
    fn prop_propagation_identical_to_propagate_universal(
        (position, velocity) in arb_state(),
        dt in arb_time_of_flight(),
    ) {
        let t1 = T0 + dt;
        let plain = propagate_universal(&position, &velocity, T0, t1, reference_solver_type())
            .expect("plain propagation should succeed");
        let with_stm = propagate_universal_with_stm(&position, &velocity, T0, t1, reference_solver_type())
            .expect("propagation with STM should succeed");
        assert_same_propagation(&with_stm.propagation, &plain);
    }

    #[test]
    fn prop_position_partials_are_top_rows(
        (position, velocity) in arb_state(),
        dt in arb_time_of_flight(),
    ) {
        let t1 = T0 + dt;
        let full = stm(&position, &velocity, T0, t1);
        let partials =
            propagate_universal_with_position_partials(&position, &velocity, T0, t1, reference_solver_type())
                .expect("propagation with position partials should succeed")
                .position_partials;
        prop_assert_eq!(partials, full.fixed_view::<3, 6>(0, 0).into_owned());
    }
}
