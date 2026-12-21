//! Step 7: iterative correction of a preliminary state with exact $f$–$g$
//! coefficients.

use nalgebra::{Matrix3, Vector3};

use super::geometry::GaussGeometry;
use super::preliminary::{heliocentric_positions, passes_orbit_filter, GaussState};
use crate::constants::VLIGHT_AU;
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::initial_orbit_determination::gauss::GaussParams;
use crate::kepler::velocity_correction_with_guess;

/// New central velocity from the two one-sided $f$–$g$ estimates: their
/// plain mean.
fn mean_velocity(from_first: &Vector3<f64>, from_last: &Vector3<f64>) -> Vector3<f64> {
    (from_first + from_last) * 0.5
}

/// Time intervals from the central position to the first and last ones,
/// $(t_1 - \rho_1/c) - (t_2 - \rho_2/c)$ and $(t_3 - \rho_3/c) - (t_2 - \rho_2/c)$.
///
/// Each position is where the object was when the light reaching the
/// observer at $t_i$ left it, one light time $\rho_i / c$ earlier. The
/// intervals between these emission epochs, not between the observation
/// epochs, separate the three positions along the orbit.
///
/// Arguments
/// -----------------
/// * `positions` – Heliocentric positions, one column per epoch `[AU]`.
///
/// Return
/// ----------
/// * `(dt_first, dt_last)` in days.
fn emission_intervals(triplet: &ObsTriplet, positions: &Matrix3<f64>) -> (f64, f64) {
    let emission_epoch = |obs: usize| {
        let distance = (positions.column(obs) - triplet.observer_helio_position.column(obs)).norm();
        triplet.time[obs] - distance / VLIGHT_AU
    };
    let central = emission_epoch(1);
    (emission_epoch(0) - central, emission_epoch(2) - central)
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
///    takes the mean of the two velocity estimates. The time intervals are
///    those between the emission epochs of the current positions
///    ([`emission_intervals`]): unlike OrbFit, which uses the intervals
///    between observation epochs, the solution is then exact on noise-free
///    observations;
/// 2. rebuilds the coplanarity coefficients from the $f$–$g$ coefficients, then the
///    positions and the epoch ([`heliocentric_positions`]);
/// 3. rejects the whole correction if the new orbit fails the orbit filter;
/// 4. succeeds when the relative change of the positions (Frobenius norm) is
///    at most `newton_eps`, and fails after `newton_max_it` iterations
///    without convergence.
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
/// * The state of the iteration that converged.
/// * `None` if the emission intervals are degenerate, if the correction did not
///   converge within `newton_max_it` iterations, or if an iteration produced
///   an orbit failing (or unable to evaluate) the orbit filter. The caller
///   then keeps the preliminary state.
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

    // Universal anomaly of each side, reused as the next starting guess.
    let mut psi_guess_first: Option<f64> = None;
    let mut psi_guess_last: Option<f64> = None;

    for _ in 0..params.solver.newton_max_it {
        let (dt_first, dt_last) = emission_intervals(triplet, &positions);
        if dt_first.abs() <= f64::EPSILON || dt_last.abs() <= f64::EPSILON {
            return None;
        }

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

        if relative_change <= params.solver.newton_eps {
            return Some(GaussState {
                positions: new_positions,
                velocity: new_velocity,
                epoch: new_epoch,
            });
        }

        positions = new_positions;
        velocity = new_velocity;
    }

    // Iteration budget exhausted without convergence.
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_orbit_determination::gauss::solver::fixtures::{
        observers_2015ab, triplet_2015ab,
    };
    use crate::initial_orbit_determination::gauss::Gauss;
    use nalgebra::Matrix3;

    /// With $r_i = f_i r_2 + g_i v_2$, the coefficients returned satisfy
    /// $c_1 r_1 - r_2 + c_3 r_3 = 0$ whatever $r_2$ and $v_2$.
    #[test]
    fn test_coplanarity_from_lagrange_closes_the_triangle() {
        let (f_first, g_first, f_last, g_last) = (0.98, -3.1, 0.97, 2.2);
        let central_position = Vector3::new(0.3, -1.1, 0.4);
        let central_velocity = Vector3::new(0.012, 0.004, -0.002);
        let position = |f: f64, g: f64| f * central_position + g * central_velocity;

        let c = coplanarity_from_lagrange(f_first, g_first, f_last, g_last).unwrap();
        let closure =
            c[0] * position(f_first, g_first) - central_position + c[2] * position(f_last, g_last);
        assert_eq!(c[1], -1.0);
        assert!(closure.norm() < 1e-15);
    }

    #[test]
    fn test_coplanarity_from_lagrange_rejects_degenerate_coefficients() {
        // f1 g3 - f3 g1 = 0.
        assert!(coplanarity_from_lagrange(1.0, 2.0, 0.5, 1.0).is_none());
        assert!(coplanarity_from_lagrange(f64::NAN, 2.0, 0.5, 1.0).is_none());
        assert!(coplanarity_from_lagrange(1.0, f64::INFINITY, 0.5, 1.0).is_none());
    }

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
                -0.2878475400159061,
                1.064352892655587,
                0.7471510242777697,
                -0.6231134809123483,
                1.007611745270496,
                0.7080311474197544,
                -0.843546337102501,
                0.937207940265302,
                0.6590949975200034
            ]
        );
        assert_eq!(
            corrected.velocity.as_slice(),
            [
                -0.015524413822678163,
                -0.003984996161372212,
                -0.002763703223135509
            ]
        );
        assert_eq!(corrected.epoch, 57049.24233558706);
    }

    /// When no iteration of the correction succeeds, there is no corrected
    /// state: the caller must fall back on the preliminary orbit. A zero
    /// velocity makes every two-body solution fail (zero angular momentum).
    #[test]
    fn test_correction_without_successful_iteration_gives_none() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();
        let preliminary = GaussState {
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
            velocity: Vector3::zeros(),
            epoch: 57049.24229942721,
        };

        let corrected = correct_state(&triplet, &geometry, &GaussParams::default(), &preliminary);

        assert_eq!(corrected, None);
    }

    /// A correction that does not reach `newton_eps` within `newton_max_it`
    /// iterations is not a corrected orbit: the caller keeps the preliminary
    /// one. One iteration is not enough to converge on this triplet.
    #[test]
    fn test_correction_without_convergence_gives_none() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();
        let preliminary = GaussState {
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
            epoch: 57049.24229942721,
        };
        let one_iteration = Gauss::builder().newton_max_it(1).build_params().unwrap();
        let enough_iterations = GaussParams::default();

        assert_eq!(
            correct_state(&triplet, &geometry, &one_iteration, &preliminary),
            None
        );
        assert!(correct_state(&triplet, &geometry, &enough_iterations, &preliminary).is_some());
    }
}
