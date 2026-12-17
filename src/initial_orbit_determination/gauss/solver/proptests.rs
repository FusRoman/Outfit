//! Property tests of the Gauss solver on synthetic, noise-free triplets.
//!
//! An object is put on a random heliocentric two-body orbit, observed three
//! times from an Earth-like observer (circular orbit of 1 AU in the
//! ecliptic), with the light time taken into account. On almost every
//! scenario the solver must find the true state among its solutions. On
//! arbitrary input it must never panic nor return a non-finite orbit.

use std::f64::consts::TAU;

use nalgebra::{Matrix3, Vector3};
use proptest::prelude::*;
use proptest::strategy::ValueTree;
use proptest::test_runner::{RngSeed, TestRunner};

use super::correction::correct_state;
use super::geometry::GaussGeometry;
use super::polynomial::{real_positive_roots, GaussPolynomial};
use super::preliminary::{accept_root, GaussState};
use super::solve_all;
use crate::constants::{GAUSS_GRAV, ROT_ECLMJ2000_TO_EQUMJ2000, VLIGHT_AU};
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::initial_orbit_determination::gauss::GaussParams;
use crate::kepler::{propagate_universal, SolverType};
use crate::orbit_type::OrbitalElements;

/// Epoch of the initial state of the synthetic orbits (MJD TT).
const REFERENCE_EPOCH: f64 = 60_000.0;

/// Heliocentric state of the object at `REFERENCE_EPOCH` (equatorial J2000).
#[derive(Debug, Clone, Copy)]
struct Truth {
    position: Vector3<f64>,
    velocity: Vector3<f64>,
}

impl Truth {
    fn at(&self, epoch: f64) -> (Vector3<f64>, Vector3<f64>) {
        let state = propagate_universal(
            &self.position,
            &self.velocity,
            REFERENCE_EPOCH,
            epoch,
            SolverType::default(),
        )
        .expect("two-body propagation of the synthetic orbit");
        (state.r1, state.v1)
    }
}

/// Observer on a circular orbit of 1 AU in the ecliptic, at ecliptic
/// longitude `phase` at `REFERENCE_EPOCH`.
fn observer_position(phase: f64, epoch: f64) -> Vector3<f64> {
    let longitude = phase + GAUSS_GRAV * (epoch - REFERENCE_EPOCH);
    ROT_ECLMJ2000_TO_EQUMJ2000 * Vector3::new(longitude.cos(), longitude.sin(), 0.0)
}

/// Exact triplet: the object is seen at the position it had one light time
/// before each observation epoch.
fn observe(truth: &Truth, observer_phase: f64, times: Vector3<f64>) -> ObsTriplet {
    let mut ra = Vector3::zeros();
    let mut dec = Vector3::zeros();
    let mut observers = Matrix3::zeros();
    for obs in 0..3 {
        let observer = observer_position(observer_phase, times[obs]);
        let mut topocentric = truth.at(times[obs]).0 - observer;
        for _ in 0..4 {
            let delay = topocentric.norm() / VLIGHT_AU;
            topocentric = truth.at(times[obs] - delay).0 - observer;
        }
        let direction = topocentric.normalize();
        ra[obs] = direction.y.atan2(direction.x).rem_euclid(TAU);
        dec[obs] = direction.z.asin();
        observers.set_column(obs, &observer);
    }
    ObsTriplet::new(Vector3::new(0, 1, 2), ra, dec, times, observers)
}

/// Corrected states of every admissible root (the states behind the orbits
/// of [`solve_all`]).
fn corrected_states(triplet: &ObsTriplet, params: &GaussParams) -> Vec<GaussState> {
    let geometry = GaussGeometry::new(triplet).unwrap();
    let polynomial = GaussPolynomial::new(triplet, &geometry);
    let solver = &params.solver;
    real_positive_roots(
        &polynomial.coefficients(),
        solver.aberth_max_iter,
        solver.aberth_eps,
        solver.root_imag_eps,
    )
    .unwrap()
    .into_iter()
    .filter_map(|root| accept_root(triplet, &geometry, params, root))
    .filter_map(|state| correct_state(triplet, &geometry, params, &state))
    .collect()
}

/// Largest relative error on the central position and velocity of `state`,
/// against the true state at `epoch`.
fn state_error(truth: &Truth, state: &GaussState, epoch: f64) -> f64 {
    let (position, velocity) = truth.at(epoch);
    let position_error = (state.central_position() - position).norm() / position.norm();
    let velocity_error = (state.velocity - velocity).norm() / velocity.norm();
    position_error.max(velocity_error)
}

/// Smallest [`state_error`] among the corrected states of the triplet, each
/// compared with the true state at its own (light-time corrected) epoch.
fn best_state_error(truth: &Truth, triplet: &ObsTriplet) -> f64 {
    corrected_states(triplet, &GaussParams::default())
        .iter()
        .map(|state| state_error(truth, state, state.epoch))
        .fold(f64::INFINITY, f64::min)
}

/// Tolerance on the recovered state: on noise-free observations the method
/// is exact, up to the convergence threshold `newton_eps` of the correction.
const EXACT_TOLERANCE: f64 = 1e-8;

/// Random heliocentric state, out of the ecliptic plane so that the three
/// lines of sight are not coplanar.
///
/// * `distance` – Heliocentric distance `[AU]`.
/// * `latitude` – Ecliptic latitude of the object, away from 0.
/// * `tilt` – Angle between the orbital plane and the ecliptic, away from 0.
/// * `speed_ratio` – Speed over the local circular speed (below √2: bound
///   orbit, above: hyperbolic).
/// * `radial_ratio` – Radial part of the velocity, relative to the speed.
fn arb_truth(speed_ratio: std::ops::Range<f64>) -> impl Strategy<Value = Truth> {
    (
        1.5..4.0_f64,
        0.0..TAU,
        prop_oneof![-0.6..-0.1_f64, 0.1..0.6_f64],
        prop_oneof![-0.6..-0.1_f64, 0.1..0.6_f64],
        speed_ratio,
        -0.2..0.2_f64,
    )
        .prop_map(
            |(distance, longitude, latitude, tilt, speed_ratio, radial_ratio)| {
                let radial = Vector3::new(
                    latitude.cos() * longitude.cos(),
                    latitude.cos() * longitude.sin(),
                    latitude.sin(),
                );
                // Prograde direction perpendicular to the radius, tilted
                // about the radius.
                let ecliptic_pole = Vector3::z();
                let along = ecliptic_pole.cross(&radial).normalize();
                let across = radial.cross(&along);
                let transverse = along * tilt.cos() + across * tilt.sin();
                let speed = speed_ratio * GAUSS_GRAV / distance.sqrt();
                let velocity = speed
                    * (transverse * (1.0 - radial_ratio.powi(2)).sqrt() + radial * radial_ratio);
                Truth {
                    position: ROT_ECLMJ2000_TO_EQUMJ2000 * (distance * radial),
                    velocity: ROT_ECLMJ2000_TO_EQUMJ2000 * velocity,
                }
            },
        )
}

/// Solar elongation of the object seen by the observer at `epoch`.
fn solar_elongation(truth: &Truth, observer_phase: f64, epoch: f64) -> f64 {
    let observer = observer_position(observer_phase, epoch);
    let topocentric = truth.at(epoch).0 - observer;
    (-observer).angle(&topocentric)
}

/// Smallest solar elongation of the scenarios.
///
/// Towards conjunction the truncated f–g series of the method breaks down:
/// the true root becomes nearly double or complex, and the correction may
/// converge to the neighbouring root. Measured on 400 bound orbits: 17
/// failures with no limit (mostly near 20°), 2 from 60°, 2 in 3000 from 90°.
const MIN_ELONGATION: f64 = std::f64::consts::FRAC_PI_2;

/// Orbit, observer phase and epochs, with the object observable (solar
/// elongation at least [`MIN_ELONGATION`]) at the central epoch.
fn arb_scenario(
    speed_ratio: std::ops::Range<f64>,
) -> impl Strategy<Value = (Truth, f64, Vector3<f64>)> {
    (arb_truth(speed_ratio), 0.0..TAU, arb_times()).prop_filter(
        "object too close to the Sun on the sky",
        |(truth, observer_phase, times)| {
            solar_elongation(truth, *observer_phase, times[1]) >= MIN_ELONGATION
        },
    )
}

/// Observation epochs: two gaps of 3 to 15 days.
fn arb_times() -> impl Strategy<Value = Vector3<f64>> {
    (0.0..30.0_f64, 3.0..15.0_f64, 3.0..15.0_f64).prop_map(|(start, gap_first, gap_last)| {
        let first = REFERENCE_EPOCH + start;
        Vector3::new(first, first + gap_first, first + gap_first + gap_last)
    })
}

/// Share of `cases` scenarios of `strategy` whose true state is recovered
/// within [`EXACT_TOLERANCE`], and the median error.
///
/// The scenarios are drawn from a fixed seed, so the result is
/// deterministic.
fn round_trip_statistics(
    strategy: impl Strategy<Value = (Truth, f64, Vector3<f64>)>,
    cases: usize,
) -> (f64, f64) {
    let config = ProptestConfig {
        rng_seed: RngSeed::Fixed(20_260_101),
        ..ProptestConfig::default()
    };
    let mut runner = TestRunner::new(config);
    let mut errors: Vec<f64> = (0..cases)
        .map(|_| {
            let (truth, observer_phase, times) = strategy
                .new_tree(&mut runner)
                .expect("scenario generation")
                .current();
            best_state_error(&truth, &observe(&truth, observer_phase, times))
        })
        .collect();
    let recovered = errors.iter().filter(|e| **e < EXACT_TOLERANCE).count();
    errors.sort_by(f64::total_cmp);
    (recovered as f64 / cases as f64, errors[cases / 2])
}

/// On noise-free triplets of bound orbits, the true state is recovered.
///
/// The method is not expected to succeed on every geometry: in poorly
/// conditioned ones (nearly coplanar lines of sight), the correction stalls
/// slightly above `newton_eps` and the solver keeps the preliminary orbit.
/// Measured on 4000 scenarios: 3 failures.
#[test]
fn test_round_trip_recovers_bound_orbits() {
    let (recovered, median_error) = round_trip_statistics(arb_scenario(0.8..1.25), 2000);
    assert!(recovered >= 0.995, "recovered {recovered}");
    assert!(median_error < 1e-9, "median error {median_error:e}");
}

/// Same on hyperbolic orbits. Measured on 4000 scenarios: 32 failures (no
/// admissible root, or a stalled correction).
#[test]
fn test_round_trip_recovers_hyperbolic_orbits() {
    let (recovered, median_error) = round_trip_statistics(arb_scenario(1.6..2.2), 2000);
    assert!(recovered >= 0.98, "recovered {recovered}");
    assert!(median_error < 1e-9, "median error {median_error:e}");
}

/// The six elements and the epoch of an orbit.
fn orbit_values(orbit: &OrbitalElements) -> [f64; 7] {
    if let Some(e) = orbit.as_keplerian_ref() {
        [
            e.reference_epoch,
            e.semi_major_axis,
            e.eccentricity,
            e.inclination,
            e.ascending_node_longitude,
            e.periapsis_argument,
            e.mean_anomaly,
        ]
    } else if let Some(e) = orbit.as_equinoctial_ref() {
        [
            e.reference_epoch,
            e.semi_major_axis,
            e.eccentricity_sin_lon,
            e.eccentricity_cos_lon,
            e.tan_half_incl_sin_node,
            e.tan_half_incl_cos_node,
            e.mean_longitude,
        ]
    } else if let Some(e) = orbit.as_cometary_ref() {
        [
            e.reference_epoch,
            e.perihelion_distance,
            e.eccentricity,
            e.inclination,
            e.ascending_node_longitude,
            e.periapsis_argument,
            e.true_anomaly,
        ]
    } else {
        unreachable!("unknown orbital element set")
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    /// On arbitrary triplets (any directions, epochs in any order, any
    /// observer positions), the solver never panics nor hangs, and every
    /// orbit it returns is finite.
    #[test]
    fn proptest_arbitrary_triplets_give_finite_orbits_or_errors(
        ra in prop::array::uniform3(-10.0..10.0_f64),
        dec in prop::array::uniform3(-1.6..1.6_f64),
        first_epoch in 50_000.0..70_000.0_f64,
        gaps in prop::array::uniform2(-30.0..30.0_f64),
        observers in prop::array::uniform9(-2.0..2.0_f64),
    ) {
        let triplet = ObsTriplet::new(
            Vector3::new(0, 1, 2),
            Vector3::from(ra),
            Vector3::from(dec),
            Vector3::new(first_epoch, first_epoch + gaps[0], first_epoch + gaps[0] + gaps[1]),
            Matrix3::from_column_slice(&observers),
        );
        if let Ok(solutions) = solve_all(&triplet, &GaussParams::default()) {
            prop_assert!(!solutions.is_empty());
            for solution in solutions {
                let values = orbit_values(solution.get_orbit());
                prop_assert!(values.iter().all(|value| value.is_finite()), "{values:?}");
            }
        }
    }

    /// Descartes' rule bounds the number of real positive roots found.
    #[test]
    fn proptest_descartes_bound_holds(
        coeff_r2_pow6 in -10.0..10.0_f64,
        coeff_r2_pow3 in -10.0..10.0_f64,
        coeff_constant in -10.0..0.0_f64,
    ) {
        let polynomial = GaussPolynomial { coeff_r2_pow6, coeff_r2_pow3, coeff_constant };
        let roots = real_positive_roots(&polynomial.coefficients(), 50, 1e-6, 1e-6).unwrap();
        prop_assert!(roots.len() as u32 <= polynomial.positive_root_upper_bound());
    }
}
