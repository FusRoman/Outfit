//! Gauss solver for one observation triplet.
//!
//! The algorithm and its notation are described in the
//! [`gauss`](crate::initial_orbit_determination::gauss) module
//! documentation. This module implements it as a chain of small steps, each
//! a pure function of its inputs:
//!
//! | Step | Module | Item |
//! |---|---|---|
//! | 1. Time intervals and line-of-sight matrix | [`geometry`] | [`GaussGeometry::new`](geometry::GaussGeometry::new) |
//! | 2. Degree-8 polynomial in $r_2$ | [`polynomial`] | [`GaussPolynomial::new`](polynomial::GaussPolynomial::new) |
//! | 3. Real positive roots | [`polynomial`] | [`GaussPolynomial::positive_root_upper_bound`](polynomial::GaussPolynomial::positive_root_upper_bound), [`real_positive_roots`] |
//! | 4. Positions at the three epochs | [`preliminary`] | [`GaussGeometry::coplanarity_coefficients`](geometry::GaussGeometry::coplanarity_coefficients), [`heliocentric_positions`](preliminary::heliocentric_positions) |
//! | 5. Velocity at the central epoch | [`preliminary`] | [`gibbs_velocity`](preliminary::gibbs_velocity) |
//! | 6. Admissibility filter | [`preliminary`] | [`accept_root`] |
//! | 7. Iterative correction | [`correction`] | [`correct_state`] |
//! | 8. Orbital elements | [`preliminary`] | [`GaussState::orbit`](preliminary::GaussState::orbit) |
//!
//! [`solve_all`] runs the chain on every admissible root, [`solve`] picks one
//! of the solutions.
//!
//! Conventions
//! -----------------
//! * Index `0, 1, 2` of every vector, and column `0, 1, 2` of every matrix,
//!   refer to the three observations in time order; index `1` is the central
//!   epoch $t_2$.
//! * Positions in AU, velocities in AU/day, epochs in MJD (TT), angles in
//!   radians, all vectors in the equatorial mean J2000 frame (the orbital
//!   elements are computed in the ecliptic mean J2000 frame).

mod correction;
mod geometry;
mod polynomial;
mod preliminary;

use smallvec::SmallVec;

use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::initial_orbit_determination::gauss::{GaussParams, GaussResult};
use crate::outfit_errors::OutfitError;

use correction::correct_state;
use geometry::GaussGeometry;
use polynomial::{real_positive_roots, GaussPolynomial};
use preliminary::accept_root;

/// Solution for one root $r_2$: the corrected orbit if the correction
/// succeeds, else the preliminary one; `None` if the root is not admissible.
fn solve_root(
    triplet: &ObsTriplet,
    geometry: &GaussGeometry,
    params: &GaussParams,
    central_distance: f64,
) -> Option<GaussResult> {
    let preliminary = accept_root(triplet, geometry, params, central_distance)?;
    Some(
        match correct_state(triplet, geometry, params, &preliminary) {
            Some(corrected) => GaussResult::CorrectedOrbit(corrected.orbit()),
            None => GaussResult::PrelimOrbit(preliminary.orbit()),
        },
    )
}

/// Every admissible Gauss solution of a triplet, in the root finder's order.
///
/// Roots outside `[r2_min_au, r2_max_au]` are skipped; the scan stops once
/// `max_tested_solutions` solutions are found.
///
/// Return
/// ----------
/// * Between 1 and `max_tested_solutions` solutions.
/// * [`OutfitError::SingularDirectionMatrix`] if the lines of sight are
///   coplanar, [`OutfitError::PolynomialRootFindingFailed`] if the root
///   finder failed, [`OutfitError::GaussNoRootsFound`] if no root gives an
///   admissible solution.
pub(crate) fn solve_all(
    triplet: &ObsTriplet,
    params: &GaussParams,
) -> Result<Vec<GaussResult>, OutfitError> {
    let geometry = GaussGeometry::new(triplet)?;
    let polynomial = GaussPolynomial::new(triplet, &geometry);

    if polynomial.positive_root_upper_bound() == 0 {
        return Err(OutfitError::GaussNoRootsFound);
    }

    let solver_params = &params.solver;
    let roots = real_positive_roots(
        &polynomial.coefficients(),
        solver_params.aberth_max_iter,
        solver_params.aberth_eps,
        solver_params.root_imag_eps,
    )?;

    let mut solutions: SmallVec<[GaussResult; 4]> = SmallVec::new();
    for central_distance in roots {
        if solutions.len() >= solver_params.max_tested_solutions {
            break;
        }
        if !(solver_params.r2_min_au..=solver_params.r2_max_au).contains(&central_distance) {
            continue;
        }
        if let Some(solution) = solve_root(triplet, &geometry, params, central_distance) {
            solutions.push(solution);
        }
    }

    if solutions.is_empty() {
        Err(OutfitError::GaussNoRootsFound)
    } else {
        Ok(solutions.into_vec())
    }
}

/// One Gauss solution of a triplet: the first corrected orbit of
/// [`solve_all`], else its first preliminary orbit.
///
/// Return
/// ----------
/// * The solution, or the error of [`solve_all`].
pub(crate) fn solve(
    triplet: &ObsTriplet,
    params: &GaussParams,
) -> Result<GaussResult, OutfitError> {
    let mut solutions = solve_all(triplet, params)?;
    let chosen = solutions
        .iter()
        .position(GaussResult::is_corrected)
        .unwrap_or(0);
    Ok(solutions.swap_remove(chosen))
}

/// Inputs shared by the step-by-step tests of the solver_params.
#[cfg(test)]
pub(crate) mod fixtures {
    use nalgebra::{Matrix3, Vector3};

    use crate::initial_orbit_determination::common::triplets::ObsTriplet;

    /// Triplet of 2015 AB used by the step-by-step tests.
    pub(crate) fn triplet_2015ab(observer_helio_position: Matrix3<f64>) -> ObsTriplet {
        ObsTriplet {
            idx_obs: Vector3::new(0, 1, 2),
            ra: Vector3::new(1.6893715963476696, 1.6898894500811472, 1.7527345385664372),
            dec: Vector3::new(
                1.082_468_037_385_525,
                0.943_580_504_794_621_6,
                0.827_376_240_789_998_6,
            ),
            time: Vector3::new(
                57028.479297592596,
                57_049.245_147_592_59,
                57_063.977_117_592_59,
            ),
            observer_helio_position,
        }
    }

    pub(crate) fn observers_2015ab() -> Matrix3<f64> {
        Matrix3::new(
            -0.26456661713915464,
            0.868_935_164_369_495,
            0.376_699_621_109_192_2,
            -0.589_163_185_217_412_7,
            0.723_887_251_679_477_7,
            0.313_818_651_652_458_5,
            -0.774_387_443_796_959_6,
            0.561_288_470_926_116_4,
            0.24334971075289916,
        )
        .transpose()
    }
}

#[cfg(test)]
mod tests {
    use nalgebra::{Matrix3, Vector3};

    use super::*;
    use crate::orbit_type::OrbitalElements;
    use crate::orbit_type::{keplerian_element::KeplerianElements, orbit_type_test::approx_equal};

    #[test]
    fn test_solve_orbit() {
        let tol = 1e-13;
        let params = GaussParams::default();

        let triplet = ObsTriplet {
            idx_obs: Vector3::new(0, 1, 2),
            ra: Vector3::new(1.6894680985108945, 1.6898614520910629, 1.7526450904422723),
            dec: Vector3::new(
                1.0825984522657437,
                0.943_679_018_934_623_1,
                0.827_517_321_571_201_4,
            ),
            time: Vector3::new(
                57_028.454_047_592_59,
                57_049.231_857_592_59,
                57_063.959_487_592_59,
            ),
            observer_helio_position: Matrix3::new(
                -0.264_135_633_607_079,
                -0.588_973_552_650_573_5,
                -0.774_192_148_350_372,
                0.869_046_620_910_086,
                0.724_011_718_791_646,
                0.561_510_219_548_918_2,
                0.376_746_685_666_572_5,
                0.313_873_420_677_094,
                0.243_444_791_401_658_5,
            ),
        };

        let solution = solve(&triplet, &params).unwrap();

        // Expected orbit from OrbFit on the same observations; the two agree
        // to about one ulp.
        let expected_orbit = OrbitalElements::Keplerian {
            elements: KeplerianElements {
                reference_epoch: 57_049.229_045_244_22,
                semi_major_axis: 1.8014943988486352,
                eccentricity: 0.283_514_142_249_080_7,
                inclination: 0.20264170920820326,
                ascending_node_longitude: 8.118_562_444_269_591E-3,
                periapsis_argument: 1.244_795_311_814_302,
                mean_anomaly: 0.44065425435816186,
            },
            uncertainty: None,
            covariance: None,
        };
        assert!(approx_equal(solution.get_orbit(), &expected_orbit, tol));

        let triplet = ObsTriplet {
            idx_obs: [[23, 24, 33]].into(),
            ra: [[1.6893715963476699, 1.689861452091063, 1.7527345385664372]].into(),
            dec: [[1.082468037385525, 0.9436790189346231, 0.8273762407899986]].into(),
            time: [[57028.479297592596, 57049.2318575926, 57063.97711759259]].into(),
            observer_helio_position: [
                [-0.2645666171486676, 0.8689351643673471, 0.3766996211112465],
                [-0.5889735526502539, 0.7240117187952059, 0.3138734206791042],
                [-0.7743874438017259, 0.5612884709246775, 0.2433497107566823],
            ]
            .into(),
        };

        let solution = solve(&triplet, &params).unwrap();

        let expected_orbit = OrbitalElements::Keplerian {
            elements: KeplerianElements {
                reference_epoch: 57049.22904525282,
                semi_major_axis: 1.801490008178814,
                eccentricity: 0.28350961635625993,
                inclination: 0.20264261257939395,
                ascending_node_longitude: 0.008105552171682476,
                periapsis_argument: 1.244832121745955,
                mean_anomaly: 0.4406444535028061,
            },
            uncertainty: None,
            covariance: None,
        };
        assert!(approx_equal(solution.get_orbit(), &expected_orbit, tol));

        let triplet = ObsTriplet {
            idx_obs: Vector3::new(0, 1, 2),
            ra: Vector3::new(
                1.6894680552416277,
                1.689_861_821_442_152,
                1.7526488678231147,
            ),
            dec: Vector3::new(
                1.0825994437405373,
                0.943_679_863_334_145,
                0.827_517_360_507_228_6,
            ),
            time: Vector3::new(
                57_028.454_047_592_59,
                57_049.231_857_592_59,
                57_063.959_487_592_59,
            ),
            observer_helio_position: Matrix3::new(
                -0.264_135_633_607_079,
                -0.588_973_552_650_573_5,
                -0.774_192_148_350_372,
                0.869_046_620_910_086,
                0.724_011_718_791_646,
                0.561_510_219_548_918_2,
                0.376_746_685_666_572_5,
                0.313_873_420_677_094,
                0.243_444_791_401_658_5,
            ),
        };

        let solution = solve(&triplet, &params).unwrap();

        // Expected orbit from OrbFit on the same observations.
        let expected_orbfit = OrbitalElements::Keplerian {
            elements: KeplerianElements {
                reference_epoch: 57_049.229_045_608_86,
                semi_major_axis: 1.8013098187420686,
                eccentricity: 0.28347096712267805,
                inclination: 0.202_617_665_872_441_2,
                ascending_node_longitude: 8.194_805_420_465_082E-3,
                periapsis_argument: 1.2446747244785052,
                mean_anomaly: 0.44073731381184733,
            },
            uncertainty: None,
            covariance: None,
        };
        assert!(approx_equal(solution.get_orbit(), &expected_orbfit, tol));
    }
}
