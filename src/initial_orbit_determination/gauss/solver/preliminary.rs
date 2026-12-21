//! Steps 4–6: positions, Gibbs velocity and admissibility of one root.

use nalgebra::{Matrix3, Vector3};
use photom::MJDTT;

use super::geometry::GaussGeometry;
use crate::constants::{GAUSS_GRAV, ROT_EQUMJ2000_TO_ECLMJ2000, VLIGHT_AU};
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::initial_orbit_determination::gauss::GaussParams;
use crate::orb_elem::eccentricity_control;
use crate::orbit_type::OrbitalElements;
use crate::outfit_errors::OutfitError;

/// Heliocentric positions of the object at the three epochs, for a given
/// set of coplanarity coefficients $c$, and the light-time corrected central
/// epoch.
///
/// The positions are $\mathbf{r}_i = \mathbf{q}_i + \rho_i \hat{s}_i$, with
/// the topocentric distances solving $S\,\mathrm{diag}(\rho)\, c = -Q c$:
/// $\rho_i = -(S^{-1} Q c)_i / c_i$. The epoch is $t_2 - \rho_2 / c_{light}$.
///
/// Arguments
/// -----------------
/// * `coplanarity` – Coplanarity coefficients $c$, from
///   [`GaussGeometry::coplanarity_coefficients`] or, during the correction,
///   from the exact $f$–$g$ coefficients.
/// * `min_rho2_au` – Smallest admissible central topocentric distance.
///
/// Return
/// ----------
/// * The positions (one column per epoch) and the epoch, or
///   [`OutfitError::SpuriousRootDetected`] if $\rho_2 <$ `min_rho2_au`.
pub(crate) fn heliocentric_positions(
    triplet: &ObsTriplet,
    geometry: &GaussGeometry,
    coplanarity: &Vector3<f64>,
    min_rho2_au: f64,
) -> Result<(Matrix3<f64>, MJDTT), OutfitError> {
    let observer_positions = triplet.observer_helio_position;
    let combined_observers = observer_positions * coplanarity;
    let scaled_distances = geometry.inv_line_of_sight * combined_observers;
    let topocentric_distances: Vector3<f64> = -scaled_distances.component_div(coplanarity);
    if topocentric_distances[1] < min_rho2_au {
        return Err(OutfitError::SpuriousRootDetected);
    }

    let topocentric_vectors = Matrix3::from_columns(&[
        topocentric_distances[0] * geometry.line_of_sight.column(0),
        topocentric_distances[1] * geometry.line_of_sight.column(1),
        topocentric_distances[2] * geometry.line_of_sight.column(2),
    ]);
    let epoch = triplet.time[1] - topocentric_distances[1] / VLIGHT_AU;

    Ok((observer_positions + topocentric_vectors, epoch))
}

/// Velocity at the central epoch from the three positions (Gibbs' formula,
/// Herrick–Gibbs form).
///
/// With $\tau_{13} = \tau_3 - \tau_1$:
///
/// $$\mathbf{v}_2 = k\,(-d_1 \mathbf{r}_1 + d_2 \mathbf{r}_2 + d_3 \mathbf{r}_3),$$
///
/// with $d_1, d_2, d_3$ (`gibbs_first`, `gibbs_central`, `gibbs_last`):
///
/// $$d_1 = \tau_3\left(\frac{1}{12 r_1^3} - \frac{1}{\tau_1 \tau_{13}}\right),\
///   d_2 = (\tau_1 + \tau_3)\left(\frac{1}{12 r_2^3} - \frac{1}{\tau_1 \tau_3}\right),\
///   d_3 = -\tau_1\left(\frac{1}{12 r_3^3} + \frac{1}{\tau_3 \tau_{13}}\right).$$
///
/// Arguments
/// -----------------
/// * `positions` – Heliocentric positions, one column per epoch.
/// * `scaled_dt_first`, `scaled_dt_last` – Scaled time intervals (see [`GaussGeometry`]).
pub(crate) fn gibbs_velocity(
    positions: &Matrix3<f64>,
    scaled_dt_first: f64,
    scaled_dt_last: f64,
) -> Vector3<f64> {
    let scaled_span = scaled_dt_last - scaled_dt_first;

    let inv_dist_first_cubed = 1.0 / positions.column(0).norm().powi(3);
    let inv_dist_central_cubed = 1.0 / positions.column(1).norm().powi(3);
    let inv_dist_last_cubed = 1.0 / positions.column(2).norm().powi(3);

    let gibbs_first =
        scaled_dt_last * (inv_dist_first_cubed / 12.0 - 1.0 / (scaled_dt_first * scaled_span));
    let gibbs_central = (scaled_dt_first + scaled_dt_last)
        * (inv_dist_central_cubed / 12.0 - 1.0 / (scaled_dt_first * scaled_dt_last));
    let gibbs_last =
        -scaled_dt_first * (inv_dist_last_cubed / 12.0 + 1.0 / (scaled_dt_last * scaled_span));
    let weights = Vector3::new(-gibbs_first, gibbs_central, gibbs_last);

    Vector3::new(
        GAUSS_GRAV * positions.row(0).dot(&weights.transpose()),
        GAUSS_GRAV * positions.row(1).dot(&weights.transpose()),
        GAUSS_GRAV * positions.row(2).dot(&weights.transpose()),
    )
}

/// Dynamical state built by the solver: the three positions, the velocity
/// at the central epoch and the epoch of that state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GaussState {
    /// Heliocentric positions, one column per epoch (AU, equatorial J2000).
    pub positions: Matrix3<f64>,
    /// Heliocentric velocity at the central epoch (AU/day, equatorial J2000).
    pub velocity: Vector3<f64>,
    /// Light-time corrected central epoch (MJD TT).
    pub epoch: MJDTT,
}

impl GaussState {
    /// Heliocentric position at the central epoch.
    pub fn central_position(&self) -> Vector3<f64> {
        self.positions.column(1).into()
    }

    /// Orbital elements of the central state, in the ecliptic mean J2000
    /// frame.
    pub fn orbit(&self) -> OrbitalElements {
        let position = ROT_EQUMJ2000_TO_ECLMJ2000 * self.central_position();
        let velocity = ROT_EQUMJ2000_TO_ECLMJ2000 * self.velocity;
        OrbitalElements::from_orbital_state(&position, &velocity, self.epoch)
    }
}

/// Whether the orbit through `position` with `velocity` passes the
/// eccentricity and perihelion limits of `params`.
///
/// Return
/// ----------
/// * `None` if the test cannot be evaluated (zero angular momentum, see
///   [`eccentricity_control`]).
pub(super) fn passes_orbit_filter(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    params: &GaussParams,
) -> Option<bool> {
    let (accepted, _, _, _) = eccentricity_control(
        position,
        velocity,
        params.orbit_filter.max_perihelion_au,
        params.orbit_filter.max_ecc,
    )?;
    Some(accepted)
}

/// Preliminary state for one root $r_2$ of the polynomial, if admissible.
///
/// Builds the positions ([`heliocentric_positions`]) and the Gibbs velocity
/// ([`gibbs_velocity`]), then applies the orbit filter.
///
/// Return
/// ----------
/// * `None` if $\rho_2$ is below `min_rho2_au`, or if the orbit fails (or
///   cannot evaluate) the eccentricity and perihelion limits.
pub(crate) fn accept_root(
    triplet: &ObsTriplet,
    geometry: &GaussGeometry,
    params: &GaussParams,
    central_distance: f64,
) -> Option<GaussState> {
    let coplanarity = geometry.coplanarity_coefficients(central_distance);
    let (positions, epoch) =
        heliocentric_positions(triplet, geometry, &coplanarity, params.solver.min_rho2_au).ok()?;
    let velocity = gibbs_velocity(
        &positions,
        geometry.scaled_dt_first,
        geometry.scaled_dt_last,
    );
    let state = GaussState {
        positions,
        velocity,
        epoch,
    };

    passes_orbit_filter(&state.central_position(), &velocity, params)?.then_some(state)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_orbit_determination::gauss::solver::fixtures::{
        observers_2015ab, triplet_2015ab,
    };

    #[test]
    fn test_asteroid_position() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();
        let min_rho2_au = GaussParams::default().solver.min_rho2_au;

        let first_root: f64 = 0.732_810_725_466_943_7;
        let positions = heliocentric_positions(
            &triplet,
            &geometry,
            &geometry.coplanarity_coefficients(first_root),
            min_rho2_au,
        );
        assert!(matches!(positions, Err(OutfitError::SpuriousRootDetected)));

        let second_root: f64 = 1.3856312487504951;
        let (positions, epoch) = heliocentric_positions(
            &triplet,
            &geometry,
            &geometry.coplanarity_coefficients(second_root),
            min_rho2_au,
        )
        .unwrap();

        assert_eq!(
            positions.as_slice(),
            [
                -0.28811969067349597,
                1.06663729794052,
                0.7514815481797275,
                -0.6235500510031637,
                1.0112601855976917,
                0.713100363506241,
                -0.8445850475187664,
                0.9428539454255418,
                0.6653391541170498
            ]
        );
        assert_eq!(epoch, 57049.24229942721);
    }

    #[test]
    fn test_positions_satisfy_the_gauss_equations() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();
        let coplanarity = geometry.coplanarity_coefficients(1.3856312487504951);

        let (positions, epoch) =
            heliocentric_positions(&triplet, &geometry, &coplanarity, 0.0).unwrap();

        // c1 r1 - r2 + c3 r3 = 0.
        assert!((positions * coplanarity).norm() < 1e-14);
        // Each position is the observer plus a positive distance along the
        // line of sight.
        let mut central_distance = 0.0;
        for obs in 0..3 {
            let topocentric = positions.column(obs) - triplet.observer_helio_position.column(obs);
            let distance = topocentric.dot(&geometry.line_of_sight.column(obs));
            assert!(distance > 0.0);
            assert!((topocentric - distance * geometry.line_of_sight.column(obs)).norm() < 1e-14);
            if obs == 1 {
                central_distance = distance;
            }
        }
        // Light-time correction of the central epoch.
        assert!((epoch - (triplet.time[1] - central_distance / VLIGHT_AU)).abs() < 1e-9);
    }

    /// On an exact circular orbit, the Herrick–Gibbs velocity matches the
    /// true velocity up to its truncation error, of order τ⁴.
    #[test]
    fn test_gibbs_velocity_on_a_circular_orbit() {
        // Circular orbit of radius 1 AU: the mean motion is k rad/day.
        let (dt_first, dt_last) = (-3.0, 2.0);
        let position_at = |dt: f64| {
            let angle = GAUSS_GRAV * dt;
            Vector3::new(angle.cos(), angle.sin(), 0.0)
        };
        let positions = Matrix3::from_columns(&[
            position_at(dt_first),
            position_at(0.0),
            position_at(dt_last),
        ]);

        let velocity = gibbs_velocity(&positions, GAUSS_GRAV * dt_first, GAUSS_GRAV * dt_last);

        let expected = Vector3::new(0.0, GAUSS_GRAV, 0.0);
        assert!((velocity - expected).norm() < 1e-7 * GAUSS_GRAV);
    }

    #[test]
    fn test_accept_root_applies_the_orbit_filter() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();
        let admissible_root = 1.3856312487504951;
        let spurious_root = 0.732_810_725_466_943_7;
        let mut params = GaussParams::default();

        assert!(accept_root(&triplet, &geometry, &params, admissible_root).is_some());
        assert!(accept_root(&triplet, &geometry, &params, spurious_root).is_none());

        // The orbit of 2015 AB has e ≈ 0.28 and q ≈ 1.29 AU.
        params.orbit_filter.max_ecc = 0.1;
        assert!(accept_root(&triplet, &geometry, &params, admissible_root).is_none());
        params.orbit_filter = GaussParams::default().orbit_filter;
        params.orbit_filter.max_perihelion_au = 1.0;
        assert!(accept_root(&triplet, &geometry, &params, admissible_root).is_none());
    }

    #[test]
    fn test_gibbs_correction() {
        let geometry = GaussGeometry::new(&triplet_2015ab(Matrix3::zeros())).unwrap();

        let positions = Matrix3::new(
            -0.28811969067349597,
            1.06663729794052,
            0.7514815481797275,
            -0.6235500510031637,
            1.0112601855976917,
            0.713100363506241,
            -0.8445850475187664,
            0.9428539454255418,
            0.6653391541170498,
        )
        .transpose();
        let velocity = gibbs_velocity(
            &positions,
            geometry.scaled_dt_first,
            geometry.scaled_dt_last,
        );

        assert_eq!(
            velocity.as_slice(),
            [
                -0.015549845137774663,
                -0.003876936109837664,
                -0.0027014074002979886
            ]
        )
    }
}
