//! Bit-exact regression tests for [`propagate_universal`].
//!
//! The expected values were produced by this function before its body was
//! moved into `propagate_universal_detailed`; they pin every output bit so
//! that any change in the order of floating-point operations is detected.
//!
//! The `near_parabolic_hyperbolic` case was updated once, by one unit in the
//! last place on `g`, `f_dot` and `psi`, when the preliminary hyperbolic
//! Kepler solve started stopping on the size of its Newton step: its
//! starting value for the main solver changed, not the root.

use crate::kepler::propagation::*;
use crate::kepler::test_fixtures::{reference_solver_type, T0};

struct ExactCase {
    name: &'static str,
    position: [f64; 3],
    velocity: [f64; 3],
    time_of_flight: f64,
    r1: [f64; 3],
    v1: [f64; 3],
    /// `[f, g, f_dot, g_dot]`.
    lagrange: [f64; 4],
    psi: f64,
}

#[rustfmt::skip]
fn cases() -> [ExactCase; 6] {
    [
    ExactCase {
        name: "real_state_forward",
        position: [-8.264_959_160_036_185e-1, 3.919_660_608_486_096_3e-1, 2.229_919_607_182_842_5e-2],
        velocity: [-5.447_367_111_934_2e-3, -2.107_596_146_728_544e-2, 1.560_811_152_125_889_6e-3],
        time_of_flight: 1.992476899875328,
        r1: [-0.8367076671865187, 0.34968043043197755, 0.025391025376517076],
        v1: [-0.0047988348913928, -0.02136507308118518, 0.0015422106485826178],
        lagrange: [0.9992266244859231, 1.99196100865855, -0.0007795357297677337, 0.9992199674774702],
        psi: 0.037621506131694925,
    },
    ExactCase {
        name: "real_state_backward",
        position: [-8.264_959_160_036_185e-1, 3.919_660_608_486_096_3e-1, 2.229_919_607_182_842_5e-2],
        velocity: [-5.447_367_111_934_2e-3, -2.107_596_146_728_544e-2, 1.560_811_152_125_889_6e-3],
        time_of_flight: -12.5,
        r1: [-0.7356373198064934, 0.6419108150372288, 0.0023366162508124573],
        v1: [-0.008911152692914742, -0.018805753116265363, 0.0016167669145568779],
        lagrange: [0.9716998716443701, -12.385553296198292, 0.004365736660586004, 0.9734774733605635],
        psi: -0.22785672862700393,
    },
    ExactCase {
        name: "high_eccentricity_near_perihelion",
        position: [-0.07334498751332834, -0.33895907499571465, -0.028392141622553987],
        velocity: [0.016602035346734694, -0.03512248571568977, -0.00855803655134319],
        time_of_flight: 2.0,
        r1: [-0.0393895587424058, -0.40491513315719285, -0.04510796255034817],
        v1: [0.01723982706096596, -0.031043809310694916, -0.00815959760923817],
        lagrange: [0.9881032944495807, 1.9926993504073014, -0.010985006731770625, 0.9898865733123919],
        psi: 0.09100293018117722,
    },
    ExactCase {
        name: "near_parabolic_hyperbolic",
        position: [-39.52295104602465, -31.79684024886987, -8.899322047228939],
        velocity: [0.002194072590815172, 0.0024735663723493223, 0.0007479554224776113],
        time_of_flight: 5.0,
        r1: [-39.511979612565305, -31.784471555801662, -8.895582029083993],
        v1: [0.0021945008425622334, 0.0024739108884688134, 0.0007480518443838212],
        lagrange: [0.999999972911832, 4.99999995484573, -1.0837024777104156e-8, 0.9999999729030439],
        psi: 0.0016703616214011538,
    },
    ExactCase {
        name: "hyperbolic_backward",
        position: [1.249244222099196, 0.79545767943562, 0.31874549259903184],
        velocity: [0.011307076273210306, -0.019273992715882825, -0.00941294513552841],
        time_of_flight: -10.0,
        r1: [1.131132123242078, 0.9846248713902037, 0.41142017668641806],
        v1: [0.012286388255039249, -0.01854313992515888, -0.009113240338169187],
        lagrange: [0.9958405016143537, -9.986301215597928, 0.0008205997784381133, 0.9959478870634926],
        psi: -0.11222186202080647,
    },
    ExactCase {
        name: "multi_revolution",
        position: [1.2047460759903845, 0.6820351942449735, -0.09343868944527914],
        velocity: [-0.006617740910480954, 0.009290304236214792, 0.0007113219381064047],
        time_of_flight: 400.0,
        r1: [0.8970232454997129, 0.9499966243300829, -0.06285450365105269],
        v1: [-0.011011765094991972, 0.005846950052670644, 0.0010375966397448565],
        lagrange: [0.9308837320957861, 33.91720543040378, -0.004049986548657823, 0.9266847668469582],
        psi: 6.724719320957085,
    },
    ]
}

#[test]
fn outputs_are_bit_identical_to_reference() {
    for case in cases() {
        let result = propagate_universal(
            &Vector3::from(case.position),
            &Vector3::from(case.velocity),
            T0,
            T0 + case.time_of_flight,
            reference_solver_type(),
        )
        .expect("reference case should propagate");

        let actual = [
            result.r1.x,
            result.r1.y,
            result.r1.z,
            result.v1.x,
            result.v1.y,
            result.v1.z,
            result.f_lag,
            result.g_lag,
            result.f_dot,
            result.g_dot,
            result.universal_anomaly,
        ];
        let expected = [
            case.r1[0],
            case.r1[1],
            case.r1[2],
            case.v1[0],
            case.v1[1],
            case.v1[2],
            case.lagrange[0],
            case.lagrange[1],
            case.lagrange[2],
            case.lagrange[3],
            case.psi,
        ];
        for (index, (a, e)) in actual.iter().zip(expected.iter()).enumerate() {
            assert_eq!(
                a.to_bits(),
                e.to_bits(),
                "{}: output #{index} changed: {a:?} != {e:?}",
                case.name
            );
        }
    }
}
