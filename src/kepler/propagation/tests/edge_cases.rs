//! Deterministic edge-case tests for [`propagate_universal`].
//!
//! Each orbital regime below has its own ground truth, obtained the same way
//! as the `real_data` cases: independent two-body ODE
//! integration (scipy `solve_ivp`, DOP853, `rtol=1e-13`), verified against a
//! classical orbital-elements construction (the state vectors themselves are
//! built from `(q, e, i, Ω, ω, anomaly)` elements, so the elements and the
//! ODE integration are two independent checks on the same number).

use crate::kepler::propagation::*;
use crate::kepler::test_fixtures::{reference_solver_type, T0};

use crate::kepler::SolverKind;

fn assert_vec_close(actual: Vector3<f64>, expected: Vector3<f64>, tol: f64, label: &str) {
    let diff = (actual - expected).norm();
    assert!(
        diff < tol,
        "{label} mismatch: got {actual:?}, expected {expected:?}, diff={diff:e} (tol={tol:e})"
    );
}

#[test]
fn test_quasi_circular_orbit() {
    // a=2.3 AU, e=1e-4: the near-circular MBA orbits a Kalman filter
    // converges to most often.
    let position = Vector3::new(0.21053202031103074, 2.2808559935794808, 0.20574336652469302);
    let velocity = Vector3::new(
        -0.011240896923812553,
        0.0009286862636099264,
        0.0012093812594121695,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 1.0, reference_solver_type())
        .expect("quasi-circular orbit should converge");

    let expected_r1 = Vector3::new(0.19928860805173557, 2.2817569317219633, 0.20695024021604705);
    let expected_v1 = Vector3::new(
        -0.011245882006125182,
        0.0008731863707498086,
        0.0012043612300275948,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_high_eccentricity_near_perihelion() {
    // a=2.5 AU, e=0.95, propagated 2 days from just past perihelion,
    // where s2/s3 vary fastest.
    let position = Vector3::new(
        -0.07334498751332834,
        -0.33895907499571465,
        -0.028392141622553987,
    );
    let velocity = Vector3::new(
        0.016602035346734694,
        -0.03512248571568977,
        -0.00855803655134319,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 2.0, reference_solver_type())
        .expect("high-eccentricity orbit should converge");

    let expected_r1 = Vector3::new(
        -0.03938955874240485,
        -0.4049151331571937,
        -0.045107962550348484,
    );
    let expected_v1 = Vector3::new(
        0.017239827060966013,
        -0.03104380931069492,
        -0.008159597609238184,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_near_parabolic_elliptic() {
    // alpha = -1e-6 (a = 1e6 AU), q = 1.5 AU: stresses the
    // `1/sqrt(|alpha|)` term in `prelim_elliptic` without alpha being
    // exactly zero.
    let position = Vector3::new(-39.52202041820489, -31.796429108199263, -8.899233495929744);
    let velocity = Vector3::new(
        -0.0021940078334573457,
        -0.0024735491628538825,
        -0.0007479533467381286,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 5.0, reference_solver_type())
        .expect("near-parabolic (elliptic side) orbit should converge");

    let expected_r1 = Vector3::new(-39.532989387326914, -31.808795993104074, -8.90297302170826);
    let expected_v1 = Vector3::new(
        -0.0021935798649369708,
        -0.002473204832571767,
        -0.0007478569735428885,
    );

    assert_vec_close(result.r1, expected_r1, 1e-8, "position");
    assert_vec_close(result.v1, expected_v1, 1e-8, "velocity");
}

#[test]
fn test_near_parabolic_hyperbolic() {
    // alpha = +1e-6 (a = -1e6 AU), q = 1.5 AU: same stress as above, on
    // the hyperbolic side (`prelim_hyperbolic`).
    let position = Vector3::new(-39.52295104602465, -31.79684024886987, -8.899322047228939);
    let velocity = Vector3::new(
        0.002194072590815172,
        0.0024735663723493223,
        0.0007479554224776113,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 5.0, reference_solver_type())
        .expect("near-parabolic (hyperbolic side) orbit should converge");

    let expected_r1 = Vector3::new(-39.51197961256531, -31.784471555801662, -8.895582029083993);
    let expected_v1 = Vector3::new(
        0.0021945008425622334,
        0.0024739108884688134,
        0.0007480518443838213,
    );

    assert_vec_close(result.r1, expected_r1, 1e-8, "position");
    assert_vec_close(result.v1, expected_v1, 1e-8, "velocity");
}

#[test]
fn test_hyperbolic_orbit() {
    // a=-1.5 AU, e=2.0: clearly unbound orbit (can occur if a Kalman
    // state estimate momentarily overshoots into an unbound regime).
    let position = Vector3::new(1.249244222099196, 0.79545767943562, 0.31874549259903184);
    let velocity = Vector3::new(
        0.011307076273210306,
        -0.019273992715882825,
        -0.00941294513552841,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 10.0, reference_solver_type())
        .expect("hyperbolic orbit should converge");

    let expected_r1 = Vector3::new(1.356763056837531, 0.5995655052692187, 0.22337735587386795);
    let expected_v1 = Vector3::new(
        0.010175595301664717,
        -0.019879144421132384,
        -0.009648073244003378,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_dt_near_zero_returns_initial_state() {
    // dt = 1e-8 day (~0.9 ms): intra-night cadence limit. The propagated
    // state must be indistinguishable from the initial one.
    let position = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 1e-8, reference_solver_type())
        .expect("near-zero dt propagation should converge");

    assert_vec_close(result.r1, position, 1e-8, "position");
    assert_vec_close(result.v1, velocity, 1e-8, "velocity");
}

#[test]
fn test_negative_dt_backward_propagation() {
    // a=1.8 AU, e=0.3, dt=-10 days: the Kalman filter also performs
    // backward (smoothing) corrections.
    let position = Vector3::new(
        -1.9971284992478424,
        -0.3712522565219666,
        0.07103537618726069,
    );
    let velocity = Vector3::new(
        -0.0011593869551458037,
        -0.010998451678232324,
        -0.0021125210607977427,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 - 10.0, reference_solver_type())
        .expect("backward propagation should converge");

    let expected_r1 = Vector3::new(-1.981969219563329, -0.260669755669865, 0.09202082642052144);
    let expected_v1 = Vector3::new(
        -0.0018771502422668131,
        -0.011112287894550531,
        -0.0020830780553628306,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_gap_35_days_ztf_lsst_cadence() {
    // a=2.2 AU, e=0.15, dt=+35 days: the concrete "gap > 30 days" case
    // reported from real ZTF cadence, and the exact regime where the
    // `alpha`/`mu` scaling bug (fixed by `test_propag`) manifested.
    let position = Vector3::new(-0.5081279057987266, 1.9247110895634725, 0.35100377520249654);
    let velocity = Vector3::new(
        -0.01246619702904591,
        -0.0016710189605835082,
        0.00028431118257845765,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 + 35.0, reference_solver_type())
        .expect("35-day gap propagation should converge");

    let expected_r1 = Vector3::new(-0.9305835567844181, 1.8256992698318637, 0.3534197183411793);
    let expected_v1 = Vector3::new(
        -0.011601678565060293,
        -0.0039348889411689745,
        -0.00014072224048158237,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_gap_45_days_negative() {
    // Same object as the 35-day case, dt=-45 days: a larger gap, backward.
    let position = Vector3::new(-0.5081279057987266, 1.9247110895634725, 0.35100377520249654);
    let velocity = Vector3::new(
        -0.01246619702904591,
        -0.0016710189605835082,
        0.00028431118257845765,
    );

    let result = propagate_universal(&position, &velocity, T0, T0 - 45.0, reference_solver_type())
        .expect("45-day backward gap propagation should converge");

    let expected_r1 = Vector3::new(0.06469927718927299, 1.9271232755936696, 0.3252726272245291);
    let expected_v1 = Vector3::new(
        -0.012836838087040878,
        0.0016190222436126842,
        0.0008615818662658044,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_gap_150_days_short_period_neo() {
    // a=1.0 AU, e=0.4 (period ~365 days), dt=150 days: recovery after a
    // long seasonal gap, still under one full revolution.
    let position = Vector3::new(1.2047460759903845, 0.6820351942449735, -0.09343868944527914);
    let velocity = Vector3::new(
        -0.006617740910480954,
        0.009290304236214792,
        0.0007113219381064047,
    );

    let result = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 + 150.0,
        reference_solver_type(),
    )
    .expect("150-day gap propagation should converge");

    let expected_r1 = Vector3::new(
        -0.6120201957110859,
        0.10949611603813385,
        0.054394854746006055,
    );
    let expected_v1 = Vector3::new(
        -0.0007514307771635531,
        -0.02552809717488894,
        -0.00032308624673825666,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_gap_400_days_multi_revolution() {
    // Same object as the 150-day case, dt=400 days: exceeds the ~365-day
    // period, so `psi` must span more than one revolution — the failure
    // mode directly tied to the root cause fixed alongside `test_propag`.
    let position = Vector3::new(1.2047460759903845, 0.6820351942449735, -0.09343868944527914);
    let velocity = Vector3::new(
        -0.006617740910480954,
        0.009290304236214792,
        0.0007113219381064047,
    );

    let result = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 + 400.0,
        reference_solver_type(),
    )
    .expect("multi-revolution 400-day gap propagation should converge");

    let expected_r1 = Vector3::new(0.8970232454981946, 0.9499966243304765, -0.06285450365091588);
    let expected_v1 = Vector3::new(
        -0.011011765095008376,
        0.005846950052656893,
        0.001037596639746061,
    );

    assert_vec_close(result.r1, expected_r1, 1e-9, "position");
    assert_vec_close(result.v1, expected_v1, 1e-9, "velocity");
}

#[test]
fn test_continuity_across_lunation_gap() {
    // Same object as the 35-day case, evaluated at dt=34.9 and dt=35.1
    // days: both must independently match their ground truth, which
    // rules out a discontinuous jump (e.g. an internal solver-branch or
    // revolution-count flip) between two very close gap lengths.
    let position = Vector3::new(-0.5081279057987266, 1.9247110895634725, 0.35100377520249654);
    let velocity = Vector3::new(
        -0.01246619702904591,
        -0.0016710189605835082,
        0.00028431118257845765,
    );

    let before = propagate_universal(&position, &velocity, T0, T0 + 34.9, reference_solver_type())
        .expect("dt=34.9 propagation should converge");
    let after = propagate_universal(&position, &velocity, T0, T0 + 35.1, reference_solver_type())
        .expect("dt=35.1 propagation should converge");

    assert_vec_close(
        before.r1,
        Vector3::new(-0.9294232358528046, 1.8260924582635572, 0.3534337324049776),
        1e-9,
        "position at dt=34.9",
    );
    assert_vec_close(
        after.r1,
        Vector3::new(-0.9317435714637801, 1.8253054805679922, 0.3534055879680079),
        1e-9,
        "position at dt=35.1",
    );

    // Sanity check on top of the ground-truth match: 0.2 days apart, the
    // two positions should differ by an amount consistent with the
    // local velocity (~|v|*0.2), not by a discontinuous jump.
    let expected_scale = before.v1.norm() * 0.2;
    let actual_gap = (after.r1 - before.r1).norm();
    assert!(
        actual_gap < 10.0 * expected_scale,
        "unexpectedly large jump between dt=34.9 and dt=35.1: {actual_gap} (expected order {expected_scale})"
    );
}

#[test]
fn test_degenerate_position_returns_err() {
    let position = Vector3::new(0.0, 0.0, 0.0);
    let velocity = Vector3::new(0.01, 0.0, 0.0);

    let result = propagate_universal(&position, &velocity, T0, T0 + 1.0, reference_solver_type());

    assert!(
        matches!(result, Err(OutfitError::DegenerateState(_))),
        "expected DegenerateState error, got {result:?}"
    );
}

#[test]
fn test_warm_start_consistent_with_cold_start() {
    let position = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );

    let base = propagate_universal(&position, &velocity, T0, T0 + 10.0, reference_solver_type())
        .expect("base propagation should converge");

    let mut warm_solver_type = reference_solver_type();
    warm_solver_type.params.psi_guess = Some(base.universal_anomaly);

    let warm = propagate_universal(&position, &velocity, T0, T0 + 10.5, warm_solver_type)
        .expect("warm-started propagation should converge");
    let cold = propagate_universal(&position, &velocity, T0, T0 + 10.5, reference_solver_type())
        .expect("cold-started propagation should converge");

    assert_vec_close(warm.r1, cold.r1, 1e-9, "position");
    assert_vec_close(warm.v1, cold.v1, 1e-9, "velocity");
}

/// Newton-only solver type, so that a Newton failure is not hidden by the
/// Brent fallback of `SolverKind::Auto`.
fn newton_solver_type(psi_guess: Option<f64>) -> SolverType {
    let mut solver_type = reference_solver_type();
    solver_type.kind = SolverKind::NewtonRaphson;
    solver_type.params.psi_guess = psi_guess;
    solver_type
}

#[test]
fn test_backward_warm_started_with_forward_psi() {
    let position = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );

    let forward = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 + 10.0,
        newton_solver_type(None),
    )
    .expect("forward propagation should converge");
    assert!(forward.universal_anomaly > 0.0);

    let warm = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 - 10.0,
        newton_solver_type(Some(forward.universal_anomaly)),
    )
    .expect("backward propagation seeded with a forward psi should converge");
    let cold = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 - 10.0,
        newton_solver_type(None),
    )
    .expect("cold backward propagation should converge");

    assert!(warm.universal_anomaly < 0.0);
    assert_vec_close(warm.r1, cold.r1, 1e-9, "position");
    assert_vec_close(warm.v1, cold.v1, 1e-9, "velocity");
}

#[test]
fn test_round_trip_with_warm_start() {
    let position = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );

    let out = propagate_universal(
        &position,
        &velocity,
        T0,
        T0 + 10.0,
        newton_solver_type(None),
    )
    .expect("outbound propagation should converge");

    // The return leg is seeded with the outbound psi, which always has the
    // wrong sign for it.
    let back = propagate_universal(
        &out.r1,
        &out.v1,
        T0 + 10.0,
        T0,
        newton_solver_type(Some(out.universal_anomaly)),
    )
    .expect("return propagation should converge");

    assert_vec_close(back.r1, position, 1e-9, "position");
    assert_vec_close(back.v1, velocity, 1e-9, "velocity");
}

#[test]
fn test_solver_kind_agreement() {
    let position = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );
    let t1 = T0 + 1.992476899875328;

    let mut newton_solver_type = reference_solver_type();
    newton_solver_type.kind = SolverKind::NewtonRaphson;
    let mut brent_solver_type = reference_solver_type();
    brent_solver_type.kind = SolverKind::BrentDecker;
    let mut auto_solver_type = reference_solver_type();
    auto_solver_type.kind = SolverKind::Auto;

    let newton = propagate_universal(&position, &velocity, T0, t1, newton_solver_type)
        .expect("Newton-Raphson should converge");
    let brent = propagate_universal(&position, &velocity, T0, t1, brent_solver_type)
        .expect("Brent-Dekker should converge");
    let auto = propagate_universal(&position, &velocity, T0, t1, auto_solver_type)
        .expect("Auto should converge");

    assert_vec_close(newton.r1, brent.r1, 1e-9, "Newton vs Brent position");
    assert_vec_close(newton.v1, brent.v1, 1e-9, "Newton vs Brent velocity");
    assert_vec_close(newton.r1, auto.r1, 1e-9, "Newton vs Auto position");
    assert_vec_close(newton.v1, auto.v1, 1e-9, "Newton vs Auto velocity");
}
