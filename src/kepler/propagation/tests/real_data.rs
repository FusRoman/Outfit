//! Regression tests of [`propagate_universal`] on real heliocentric states.
//!
//! Each expected state was obtained by independently integrating the
//! two-body equations of motion from the same initial state (DOP853,
//! relative tolerance 1e-13), cross-checked against a classical
//! (a, e, E) Kepler-equation solve carried out with 50 significant digits.

use crate::kepler::propagation::*;
use crate::kepler::test_fixtures::{reference_solver_type, reference_solver_type_with_guess};

#[test]
fn test_propag() {
    let position: Vector3<f64> = Vector3::new(
        -8.264_959_160_036_185e-1,
        3.919_660_608_486_096_3e-1,
        2.229_919_607_182_842_5e-2,
    );
    let velocity: Vector3<f64> = Vector3::new(
        -5.447_367_111_934_2e-3,
        -2.107_596_146_728_544e-2,
        1.560_811_152_125_889_6e-3,
    );
    let t0: f64 = 6.072_555_422_778_894e4;
    let t1: f64 = 6.072_754_670_468_881_5e4;
    let solver_type = reference_solver_type();

    let result = propagate_universal(&position, &velocity, t0, t1, solver_type)
        .expect("propagation should converge on this real fink-fat Kalman-filter state");

    // Ground truth obtained by independently integrating the two-body
    // ODE (scipy `solve_ivp`, DOP853, rtol=1e-13) from the same initial
    // state, cross-checked against a classical (a, e, E) Kepler-equation
    // solve to 50 significant digits (mpmath). This is what exposed the
    // `alpha`/`mu` scaling bug this test was written to catch.
    let expected_r1 = Vector3::new(-0.83670766718652, 0.34968043043198, 0.02539102537652);
    let expected_v1 = Vector3::new(-0.00479883489139, -0.02136507308119, 0.00154221064858);

    assert!(
        (result.r1 - expected_r1).norm() < 1e-9,
        "propagated position mismatch: got {:?}, expected {expected_r1:?}",
        result.r1
    );
    assert!(
        (result.v1 - expected_v1).norm() < 1e-9,
        "propagated velocity mismatch: got {:?}, expected {expected_v1:?}",
        result.v1
    );
}

#[test]
fn test_propag2() {
    let position = Vector3::new(
        -8.209_687_552_250_132e-1,
        3.782_813_412_927_746e-1,
        2.567_330_540_285_757_8e-2,
    );
    let velocity = Vector3::new(
        -5.290_803_826_727_631e-3,
        -2.120_754_244_524_938_2e-2,
        1.601_930_231_829_977e-3,
    );
    let t0 = 6.072_555_414_035_025e4;
    let t1 = 6.072_754_661_725_012_6e4;
    let solver_type = reference_solver_type();

    let result = propagate_universal(&position, &velocity, t0, t1, solver_type)
        .expect("propagation should converge on this real fink-fat Kalman-filter state");

    // Ground truth obtained the same way as in `test_propag`: independent
    // two-body ODE integration (scipy `solve_ivp`, DOP853, rtol=1e-13),
    // cross-checked against a classical (a, e, E) Kepler-equation solve
    // to 50 significant digits (mpmath).
    let expected_r1 = Vector3::new(
        -0.8308499934162212,
        0.33573406780460846,
        0.028843689480680244,
    );
    let expected_v1 = Vector3::new(
        -0.004623556668660562,
        -0.021495885832796668,
        0.0015799033389438464,
    );

    assert!(
        (result.r1 - expected_r1).norm() < 1e-9,
        "propagated position mismatch: got {:?}, expected {expected_r1:?}",
        result.r1
    );
    assert!(
        (result.v1 - expected_v1).norm() < 1e-9,
        "propagated velocity mismatch: got {:?}, expected {expected_v1:?}",
        result.v1
    );
}

#[test]
fn test_propag3() {
    let position = Vector3::new(
        -8.146_048_077_331_896e-1,
        3.625_248_181_551_134_5e-1,
        2.955_823_936_342_896e-2,
    );
    let velocity = Vector3::new(
        -5.110_839_457_442_879e-3,
        -2.135_829_675_942_633_3e-2,
        1.649_090_267_256_617_4e-3,
    );
    let t0 = 6.072_555_403_967_375e4;
    let t1 = 6.072_754_651_657_362_4e4;
    let solver_type = reference_solver_type();

    let result = propagate_universal(&position, &velocity, t0, t1, solver_type)
        .expect("propagation should converge on this real fink-fat Kalman-filter state");

    // Ground truth obtained the same way as in `test_propag`: independent
    // two-body ODE integration (scipy `solve_ivp`, DOP853, rtol=1e-13),
    // cross-checked against a classical (a, e, E) Kepler-equation solve
    // to 50 significant digits (mpmath).
    let expected_r1 = Vector3::new(
        -0.8241054960270079,
        0.31967830644033735,
        0.03281843272600818,
    );
    let expected_v1 = Vector3::new(
        -0.004421449930078581,
        -0.02164520905453043,
        0.0016228438077301268,
    );

    assert!(
        (result.r1 - expected_r1).norm() < 1e-9,
        "propagated position mismatch: got {:?}, expected {expected_r1:?}",
        result.r1
    );
    assert!(
        (result.v1 - expected_v1).norm() < 1e-9,
        "propagated velocity mismatch: got {:?}, expected {expected_v1:?}",
        result.v1
    );
}

#[test]
fn test_propag4() {
    let position: Vector3<f64> = Vector3::new(
        -7.955_255_488_725_416e-1,
        2.548_930_678_464_935_7e-1,
        4.862_868_244_426_771e-2,
    );
    let velocity: Vector3<f64> = Vector3::new(
        4.922_319_532_929_707e-3,
        -2.500_697_952_944_025_4e-2,
        1.270_734_650_756_455_2e-3,
    );
    let t0: f64 = 6.072_754_601_265_45e4;
    let t1: f64 = 6.072_754_948_485_463e4;
    let solver_type = reference_solver_type_with_guess(Some(4.117043559944161));

    let result = propagate_universal(&position, &velocity, t0, t1, solver_type)
        .expect("propagation should converge on this real fink-fat Kalman-filter state");

    // Ground truth obtained the same way as in `test_propag`: independent
    // two-body ODE integration (scipy `solve_ivp`, DOP853, rtol=1e-13),
    // cross-checked against a classical (a, e, E) Kepler-equation solve
    // to 50 significant digits (mpmath).
    let expected_r1 = Vector3::new(-0.795508455171958, 0.25480623783297346, 0.04863309454122529);
    let expected_v1 = Vector3::new(
        0.004923714681911317,
        -0.025007426475553637,
        0.0012706493636607933,
    );

    assert!(
        (result.r1 - expected_r1).norm() < 1e-9,
        "propagated position mismatch: got {:?}, expected {expected_r1:?}",
        result.r1
    );
    assert!(
        (result.v1 - expected_v1).norm() < 1e-9,
        "propagated velocity mismatch: got {:?}, expected {expected_v1:?}",
        result.v1
    );
}
