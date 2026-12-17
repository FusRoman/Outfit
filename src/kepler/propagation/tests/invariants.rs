//! Property-based invariants for [`propagate_universal`].
//!
//! Unlike the `edge_cases` tests, these tests require no external
//! ground truth: they check physical/mathematical invariants that must hold
//! for *any* valid two-body state, sampled broadly across the orbital
//! regimes and time-of-flight gaps a Kalman-filter-driven pipeline (fink-fat,
//! fed by survey cadences such as ZTF/LSST) actually encounters — including
//! gaps well beyond 30 days between observations, not just short arcs.

use crate::kepler::propagation::*;
use crate::kepler::test_fixtures::{reference_solver_type, ConicElements, T0};

use crate::constants::GAUSS_GRAV_SQUARED;
use crate::kepler::SolverKind;
use proptest::prelude::*;

/// Independent reimplementation of the specific-orbital-energy formula
/// (deliberately *not* reusing `InitialStateScalars::from_state`, so
/// this genuinely checks conservation rather than tautologically
/// re-deriving the same number the production code already computed).
fn specific_energy_alpha(position: &Vector3<f64>, velocity: &Vector3<f64>) -> f64 {
    let mu = GAUSS_GRAV_SQUARED;
    let r = position.norm();
    let v2 = velocity.norm_squared();
    (v2 - 2.0 * mu / r) / mu
}

/// Generate a physically plausible heliocentric `(position, velocity)`
/// pair by sampling classical orbital elements `(q, e, true_anomaly, i,
/// Ω, ω)` and converting to Cartesian state via the standard
/// perifocal-frame conic formulas — valid uniformly across elliptic,
/// near-parabolic, and hyperbolic regimes (no Kepler-equation solve
/// needed, since the state is parametrised directly by true anomaly).
///
/// `q` (periapsis distance) spans [0.05, 150] AU and `e` spans [0, 5),
/// matching the plausibility bounds already used for IOD
/// (`GaussSolverParams::r2_min_au`/`r2_max_au`, `OrbitFilter::max_ecc`). The resulting `r0` is
/// filtered back into a comparable [0.02, 500] AU range, since a raw
/// true-anomaly sweep on a near-parabolic/hyperbolic branch can
/// otherwise wander arbitrarily far from the Sun.
fn arb_heliocentric_state() -> impl Strategy<Value = (Vector3<f64>, Vector3<f64>)> {
    (
        0.05f64..150.0,                // periapsis distance q (AU)
        0.0f64..5.0,                   // target eccentricity e
        0.0f64..1.0,                   // true-anomaly fraction
        0.0f64..std::f64::consts::PI,  // inclination
        0.0f64..std::f64::consts::TAU, // ascending node longitude
        0.0f64..std::f64::consts::TAU, // argument of periapsis
    )
        .prop_map(|(q, e, nu_frac, inclination, node, periapsis_arg)| {
            // True anomaly: unrestricted for ellipses; clamped to 90% of
            // the asymptotic angle for parabola/hyperbola so `r` stays
            // finite.
            let true_anomaly = if e < 1.0 {
                nu_frac * std::f64::consts::TAU - std::f64::consts::PI
            } else {
                let nu_max = (-1.0 / e).acos() * 0.9;
                (nu_frac * 2.0 - 1.0) * nu_max
            };

            ConicElements {
                periapsis_distance: q,
                eccentricity: e,
                true_anomaly,
                inclination,
                ascending_node: node,
                periapsis_argument: periapsis_arg,
            }
            .to_state()
        })
        .prop_filter(
            "r0 within a plausible heliocentric range",
            |(position, _)| (0.02..500.0).contains(&position.norm()),
        )
}

/// Time-of-flight strategy weighted to reflect real survey cadence
/// (ZTF/LSST) rather than an arbitrary uniform range: intra-night
/// timescales, inter-night arcs, inter-lunation gaps (the concrete
/// "more than 30 days between detections" case), and inter-season/
/// inter-opposition recoveries. Both signs are included, since the
/// Kalman filter also performs backward (smoothing) corrections.
fn arb_time_of_flight() -> impl Strategy<Value = f64> {
    prop_oneof![
        2 => -0.05f64..0.05,
        3 => -10.0f64..10.0,
        3 => -45.0f64..-20.0,
        3 => 20.0f64..45.0,
        2 => -400.0f64..-90.0,
        2 => 90.0f64..400.0,
    ]
}

proptest! {
    /// `propagate_universal` must never panic, regardless of orbital
    /// regime or gap length: it must always resolve to `Ok`/`Err`, and
    /// every field of an `Ok` result must be finite.
    #[test]
    fn prop_no_panic_ever(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        let result = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type());
        if let Ok(r) = result {
            prop_assert!(r.r1.iter().all(|x| x.is_finite()));
            prop_assert!(r.v1.iter().all(|x| x.is_finite()));
            prop_assert!(r.f_lag.is_finite());
            prop_assert!(r.g_lag.is_finite());
            prop_assert!(r.f_dot.is_finite());
            prop_assert!(r.g_dot.is_finite());
            prop_assert!(r.universal_anomaly.is_finite());
        }
    }

    /// The Lagrange identity `f * g_dot - g * f_dot = 1` must hold to
    /// near machine precision for every converged propagation.
    #[test]
    fn prop_lagrange_identity(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        if let Ok(r) = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type()) {
            let identity = r.f_lag * r.g_dot - r.g_lag * r.f_dot;
            prop_assert!(
                (identity - 1.0).abs() < 1e-8,
                "Lagrange identity violated: f*gdot - g*fdot = {identity}"
            );
        }
    }

    /// Specific orbital energy (hence `alpha`) is conserved by two-body
    /// dynamics: recomputing it from `(r1, v1)` must match the value
    /// from `(r0, v0)`.
    #[test]
    fn prop_energy_conserved(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        if let Ok(r) = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type()) {
            let alpha_before = specific_energy_alpha(&position, &velocity);
            let alpha_after = specific_energy_alpha(&r.r1, &r.v1);
            let scale = 1.0 + alpha_before.abs();
            prop_assert!(
                (alpha_after - alpha_before).abs() < 1e-8 * scale,
                "energy not conserved: before={alpha_before}, after={alpha_after}"
            );
        }
    }

    /// Angular momentum norm `|r x v|` is conserved by two-body
    /// dynamics (planar, central-force motion).
    #[test]
    fn prop_angular_momentum_conserved(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        if let Ok(r) = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type()) {
            let h_before = position.cross(&velocity).norm();
            let h_after = r.r1.cross(&r.v1).norm();
            let scale = 1.0 + h_before;
            prop_assert!(
                (h_after - h_before).abs() < 1e-8 * scale,
                "angular momentum not conserved: before={h_before}, after={h_after}"
            );
        }
    }

    /// Propagating forward by `dt` then backward by the same `dt` must
    /// recover the original state. This is the strongest invariant here:
    /// it needs no external ground truth and directly catches unit/scale
    /// regressions like the one fixed alongside `test_propag`.
    #[test]
    fn prop_round_trip(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        if let Ok(fwd) = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type()) {
            if let Ok(back) = propagate_universal(&fwd.r1, &fwd.v1, T0 + dt, T0, reference_solver_type()) {
                let position_scale = 1.0 + position.norm();
                let velocity_scale = 1.0 + velocity.norm();
                prop_assert!(
                    (back.r1 - position).norm() < 1e-7 * position_scale,
                    "round-trip position mismatch: {:?} vs {:?}", back.r1, position
                );
                prop_assert!(
                    (back.v1 - velocity).norm() < 1e-7 * velocity_scale,
                    "round-trip velocity mismatch: {:?} vs {:?}", back.v1, velocity
                );
            }
        }
    }

    /// When both solvers converge, `NewtonRaphson` and `BrentDecker`
    /// must agree on the propagated state.
    #[test]
    fn prop_solver_kind_agreement(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        let mut newton_solver_type = reference_solver_type();
        newton_solver_type.kind = SolverKind::NewtonRaphson;
        let mut brent_solver_type = reference_solver_type();
        brent_solver_type.kind = SolverKind::BrentDecker;

        let newton = propagate_universal(&position, &velocity, T0, T0 + dt, newton_solver_type);
        let brent = propagate_universal(&position, &velocity, T0, T0 + dt, brent_solver_type);

        if let (Ok(rn), Ok(rb)) = (newton, brent) {
            let scale = 1.0 + rn.r1.norm();
            prop_assert!((rn.r1 - rb.r1).norm() < 1e-7 * scale);
            prop_assert!((rn.v1 - rb.v1).norm() < 1e-7 * scale);
        }
    }

    /// Chaining several small, irregular propagation steps (mimicking a
    /// real sequence of survey detections) must land close to a single
    /// direct propagation over the same total time span.
    #[test]
    fn prop_chained_vs_single_step(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        let t1 = T0 + dt;
        // Irregular, non-uniform fractions of the total span (sums to 1.0).
        let fractions = [0.02, 0.28, 0.1, 0.6];
        let mut times = vec![T0];
        let mut acc = T0;
        for f in fractions {
            acc += dt * f;
            times.push(acc);
        }
        *times.last_mut().unwrap() = t1; // avoid float drift on the endpoint

        let mut pos = position;
        let mut vel = velocity;
        let mut chained_ok = true;
        for window in times.windows(2) {
            match propagate_universal(&pos, &vel, window[0], window[1], reference_solver_type()) {
                Ok(r) => {
                    pos = r.r1;
                    vel = r.v1;
                }
                Err(_) => {
                    chained_ok = false;
                    break;
                }
            }
        }

        if chained_ok {
            if let Ok(direct) = propagate_universal(&position, &velocity, T0, t1, reference_solver_type()) {
                let position_scale = 1.0 + direct.r1.norm();
                let velocity_scale = 1.0 + direct.v1.norm();
                prop_assert!(
                    (pos - direct.r1).norm() < 1e-6 * position_scale,
                    "chained vs single-step position mismatch: {:?} vs {:?}", pos, direct.r1
                );
                prop_assert!(
                    (vel - direct.v1).norm() < 1e-6 * velocity_scale,
                    "chained vs single-step velocity mismatch: {:?} vs {:?}", vel, direct.v1
                );
            }
        }
    }

    /// A tiny relative perturbation (`1e-8`) of the initial position
    /// must not produce a disproportionate change in the propagated
    /// position — guards against pathological ill-conditioning (e.g.
    /// near an internal solver-branch boundary).
    #[test]
    fn prop_continuity_position_perturbation(
        (position, velocity) in arb_heliocentric_state(),
        dt in arb_time_of_flight(),
    ) {
        const EPS: f64 = 1e-8;
        if let Ok(base) = propagate_universal(&position, &velocity, T0, T0 + dt, reference_solver_type()) {
            let perturbed_position = position * (1.0 + EPS);
            if let Ok(perturbed) = propagate_universal(&perturbed_position, &velocity, T0, T0 + dt, reference_solver_type()) {
                let input_delta = (perturbed_position - position).norm();
                let output_delta = (perturbed.r1 - base.r1).norm();
                let output_scale = 1.0 + base.r1.norm();
                prop_assert!(
                    output_delta < 1.0e6 * input_delta.max(1e-300) + 1e-9 * output_scale,
                    "position perturbation amplified disproportionately: input_delta={input_delta}, output_delta={output_delta}"
                );
            }
        }
    }
}
