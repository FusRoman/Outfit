//! Step 7: iterative correction of a preliminary state with exact $f$–$g$
//! coefficients.

use nalgebra::Vector3;

use super::geometry::GaussGeometry;
use super::preliminary::{heliocentric_positions, passes_orbit_filter, GaussState};
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::initial_orbit_determination::gauss::GaussParams;
use crate::kepler::velocity_correction_with_guess;

/// New central velocity from the two one-sided $f$–$g$ estimates: their
/// plain mean.
fn mean_velocity(from_first: &Vector3<f64>, from_last: &Vector3<f64>) -> Vector3<f64> {
    (from_first + from_last) * 0.5
}

/// Coplanarity coefficients from the exact Lagrange coefficients of the two
/// sides, $c = (g_3,\ -D,\ -g_1) / D$ with $D = f_1 g_3 - f_3 g_1$
/// (`lagrange_det`).
///
/// Return
/// ----------
/// * `None` if $D$ is not finite or $|D| <$ machine epsilon.
fn coplanarity_from_lagrange(
    f_first: f64,
    g_first: f64,
    f_last: f64,
    g_last: f64,
) -> Option<Vector3<f64>> {
    let lagrange_det = f_first * g_last - f_last * g_first;
    if !lagrange_det.is_finite() || lagrange_det.abs() < f64::EPSILON {
        return None;
    }
    let inv_lagrange_det = 1.0 / lagrange_det;
    Some(Vector3::new(
        g_last * inv_lagrange_det,
        -1.0,
        -g_first * inv_lagrange_det,
    ))
}

/// Iterative correction of a preliminary state with exact $f$–$g$
/// coefficients.
///
/// Each iteration:
/// 1. solves the two-body problem from $\mathbf{r}_2, \mathbf{v}_2$ towards
///    $\mathbf{r}_1$ and $\mathbf{r}_3$ ([`velocity_correction_with_guess`],
///    warm-started on the universal anomaly of the previous iteration) and
///    takes the mean of the two velocity estimates;
/// 2. rebuilds the coplanarity coefficients from the $f$–$g$ coefficients, then the
///    positions and the epoch ([`heliocentric_positions`]);
/// 3. rejects the whole correction if the new orbit fails the orbit filter;
/// 4. stops when the relative change of the positions (Frobenius norm) is at
///    most `newton_eps`, or after `newton_max_it` iterations.
///
/// An iteration whose two-body solutions, $f$–$g$ combination or positions
/// are degenerate is skipped, with the state left unchanged.
///
/// Arguments
/// -----------------
/// * `initial` – Preliminary state, from [`accept_root`](super::preliminary::accept_root). Its epoch is not
///   used.
///
/// Return
/// ----------
/// * The corrected state. **Known issue**: when no iteration succeeds, the
///   returned state is the initial one with an epoch of `0.0`.
/// * `None` if the time intervals are degenerate, or if an iteration produced
///   an orbit failing (or unable to evaluate) the orbit filter.
pub(crate) fn correct_state(
    triplet: &ObsTriplet,
    geometry: &GaussGeometry,
    params: &GaussParams,
    initial: &GaussState,
) -> Option<GaussState> {
    let max_perihelion = params.orbit_filter.max_perihelion_au;
    let max_eccentricity = params.orbit_filter.max_ecc;

    let mut positions = initial.positions;
    let mut velocity = initial.velocity;
    let mut epoch = 0.0_f64;

    // Universal anomaly of each side, reused as the next starting guess.
    let mut psi_guess_first: Option<f64> = None;
    let mut psi_guess_last: Option<f64> = None;

    let dt_first = triplet.time[0] - triplet.time[1];
    let dt_last = triplet.time[2] - triplet.time[1];
    if dt_first.abs() <= f64::EPSILON || dt_last.abs() <= f64::EPSILON {
        return None;
    }

    for _ in 0..params.solver.newton_max_it {
        let position_first = positions.column(0).into_owned();
        let position_central = positions.column(1).into_owned();
        let position_last = positions.column(2).into_owned();

        // 1. Two-body solutions on both sides of the central epoch.
        let from_first = velocity_correction_with_guess(
            &position_first,
            &position_central,
            &velocity,
            dt_first,
            max_perihelion,
            max_eccentricity,
            psi_guess_first,
            params.solver.kepler_eps,
        );
        let from_last = velocity_correction_with_guess(
            &position_last,
            &position_central,
            &velocity,
            dt_last,
            max_perihelion,
            max_eccentricity,
            psi_guess_last,
            params.solver.kepler_eps,
        );
        let (Ok(from_first), Ok(from_last)) = (from_first, from_last) else {
            continue;
        };
        psi_guess_first = Some(from_first.universal_anomaly);
        psi_guess_last = Some(from_last.universal_anomaly);

        if !from_first.g.is_finite() || !from_last.g.is_finite() {
            continue;
        }
        let new_velocity = mean_velocity(&from_first.velocity, &from_last.velocity);

        // 2. New positions and epoch.
        let Some(coplanarity) =
            coplanarity_from_lagrange(from_first.f, from_first.g, from_last.f, from_last.g)
        else {
            continue;
        };
        let Ok((new_positions, new_epoch)) =
            heliocentric_positions(triplet, geometry, &coplanarity, params.solver.min_rho2_au)
        else {
            continue;
        };

        // 3. Orbit filter on the new central state.
        let central_position = new_positions.column(1).into_owned();
        if !passes_orbit_filter(&central_position, &new_velocity, params)? {
            return None;
        }

        // 4. Convergence.
        let positions_norm = new_positions.norm();
        if !positions_norm.is_finite() || positions_norm <= f64::EPSILON {
            continue;
        }
        let relative_change = (new_positions - positions).norm() / positions_norm;

        positions = new_positions;
        velocity = new_velocity;
        epoch = new_epoch;

        if relative_change <= params.solver.newton_eps {
            break;
        }
    }

    Some(GaussState {
        positions,
        velocity,
        epoch,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_orbit_determination::gauss::solver::fixtures::{
        observers_2015ab, triplet_2015ab,
    };
    use crate::initial_orbit_determination::gauss::Gauss;
    use nalgebra::Matrix3;

    #[test]
    fn test_orbit_correction() {
        let triplet = triplet_2015ab(observers_2015ab());

        // Direction matrices as produced by an earlier implementation (they
        // differ from GaussGeometry::new in the last bits).
        let geometry = GaussGeometry {
            line_of_sight: Matrix3::new(
                -5.549_934_652_247_514E-2,
                0.46585594034226024,
                0.883_118_375_634_550_3,
                -6.972_979_004_485_365E-2,
                0.582_735_701_227_938_9,
                0.809_664_658_296_682_1,
                -0.12245931009139571,
                0.665_638_743_839_060_6,
                0.736_158_121_650_706_8,
            )
            .transpose(),
            inv_line_of_sight: Matrix3::new(
                -18.774792915974604,
                41.814_279_122_702_03,
                -23.466669573973437,
                -8.164_790_710_343_109,
                11.489343729350425,
                -2.8418335594428177,
                4.259_482_782_736_117,
                -3.432_964_304_649_721,
                2.434_579_475_328_179E-2,
            )
            .transpose(),
            ..GaussGeometry::new(&triplet).unwrap()
        };

        let initial = GaussState {
            positions: Matrix3::new(
                -0.288_119_690_673_496,
                1.0666372979405205,
                0.751_481_548_179_728_3,
                -0.623_550_051_003_163_9,
                1.011_260_185_597_692,
                0.713_100_363_506_241_4,
                -0.844_585_047_518_766_5,
                0.942_853_945_425_542_1,
                0.665_339_154_117_050_1,
            )
            .transpose(),
            velocity: Vector3::new(
                -1.554_984_513_777_466_3E-2,
                -3.876_936_109_837_657_7E-3,
                -2.701_407_400_297_996_4E-3,
            ),
            epoch: 0.0,
        };

        let params = Gauss::builder()
            .max_ecc(1.0)
            .max_perihelion_au(1e3)
            .newton_eps(1e-10)
            .newton_max_it(50)
            .build_params()
            .unwrap();

        let corrected = correct_state(&triplet, &geometry, &params, &initial).unwrap();

        assert_eq!(
            corrected.positions.as_slice(),
            [
                -0.2878540141559046,
                1.06440723593647,
                0.7472540422835182,
                -0.6231216182863288,
                1.0076797497536536,
                0.7081256342111117,
                -0.8435611164802848,
                0.9372882749205873,
                0.6591838430228917
            ]
        );
        assert_eq!(
            corrected.velocity.as_slice(),
            [
                -0.01552430997997215,
                -0.003984105628190942,
                -0.002764015774295272
            ]
        );
        assert_eq!(corrected.epoch, 57049.24233491307);
    }
}
