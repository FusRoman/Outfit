//! Step 1: geometry of the triplet, independent of the unknown distance.

use nalgebra::{Matrix3, Vector3};

use crate::constants::GAUSS_GRAV;
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::outfit_errors::OutfitError;

/// Geometry of a triplet that does not depend on the unknown distance $r_2$.
///
/// Fields
/// -----------------
/// * `scaled_dt_first` – $\tau_1 = k\,(t_1 - t_2)$, in units of $1/k$ days ($k$ the
///   Gaussian gravitational constant, [`GAUSS_GRAV`]).
/// * `scaled_dt_last` – $\tau_3 = k\,(t_3 - t_2)$.
/// * `line_of_sight` – Line-of-sight matrix $S$: column $i$ is the unit vector
///   from the observer to the object at epoch $i$.
/// * `inv_line_of_sight` – $S^{-1}$.
/// * `coplanarity_constant` ($a$), `coplanarity_cubic` ($b$) – Coefficients
///   of the $f$–$g$ series truncated at order 2: the coplanarity coefficients
///   are $c(r_2) = a + b / r_2^3$ (see
///   [`GaussGeometry::coplanarity_coefficients`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct GaussGeometry {
    pub scaled_dt_first: f64,
    pub scaled_dt_last: f64,
    pub line_of_sight: Matrix3<f64>,
    pub inv_line_of_sight: Matrix3<f64>,
    pub coplanarity_constant: Vector3<f64>,
    pub coplanarity_cubic: Vector3<f64>,
}

impl GaussGeometry {
    /// Compute the geometry of a triplet.
    ///
    /// With $\tau_{13} = \tau_3 - \tau_1$ (`scaled_span`):
    ///
    /// $$a = \left(\frac{\tau_3}{\tau_{13}},\ -1,\ -\frac{\tau_1}{\tau_{13}}\right),
    ///   \qquad
    ///   b = \left(a_1\,\frac{\tau_{13}^2 - \tau_3^2}{6},\ 0,\
    ///             a_3\,\frac{\tau_{13}^2 - \tau_1^2}{6}\right).$$
    ///
    /// Return
    /// ----------
    /// * The geometry, or [`OutfitError::SingularDirectionMatrix`] if the three
    ///   lines of sight are coplanar (numerically) and $S$ cannot be inverted.
    pub fn new(triplet: &ObsTriplet) -> Result<Self, OutfitError> {
        let scaled_dt_first = GAUSS_GRAV * (triplet.time[0] - triplet.time[1]);
        let scaled_dt_last = GAUSS_GRAV * (triplet.time[2] - triplet.time[1]);
        let scaled_span = scaled_dt_last - scaled_dt_first;
        let coplanarity_constant = Vector3::new(
            scaled_dt_last / scaled_span,
            -1.0,
            -(scaled_dt_first / scaled_span),
        );
        let coplanarity_cubic = Vector3::new(
            coplanarity_constant[0] * (scaled_span.powi(2) - scaled_dt_last.powi(2)) / 6.0,
            0.0,
            coplanarity_constant[2] * (scaled_span.powi(2) - scaled_dt_first.powi(2)) / 6.0,
        );

        let line_of_sight = line_of_sight_matrix(triplet);
        let inv_line_of_sight = line_of_sight
            .try_inverse()
            .ok_or(OutfitError::SingularDirectionMatrix)?;

        Ok(Self {
            scaled_dt_first,
            scaled_dt_last,
            line_of_sight,
            inv_line_of_sight,
            coplanarity_constant,
            coplanarity_cubic,
        })
    }

    /// Coplanarity coefficients $c(r_2) = a + b / r_2^3$ for a candidate
    /// heliocentric distance $r_2$ (`central_distance`) at the central epoch.
    ///
    /// The middle component is always $-1$: the three heliocentric positions
    /// satisfy $c_1 \mathbf{r}_1 - \mathbf{r}_2 + c_3 \mathbf{r}_3 = 0$.
    pub fn coplanarity_coefficients(&self, central_distance: f64) -> Vector3<f64> {
        let inv_central_distance_cubed = 1.0 / central_distance.powi(3);
        Vector3::new(
            self.coplanarity_constant[0] + self.coplanarity_cubic[0] * inv_central_distance_cubed,
            -1.0,
            self.coplanarity_constant[2] + self.coplanarity_cubic[2] * inv_central_distance_cubed,
        )
    }
}

/// Line-of-sight matrix $S$ of a triplet.
///
/// Column $i$ is the unit vector
/// $(\cos\alpha_i \cos\delta_i,\ \sin\alpha_i \cos\delta_i,\ \sin\delta_i)$
/// pointing from the observer to the object at epoch $i$.
fn line_of_sight_matrix(triplet: &ObsTriplet) -> Matrix3<f64> {
    let unit_vector_toward_object = |obs: usize| {
        let (ra, dec) = (triplet.ra[obs], triplet.dec[obs]);
        let cos_dec = f64::cos(dec);
        Vector3::new(
            f64::cos(ra) * cos_dec,
            f64::sin(ra) * cos_dec,
            f64::sin(dec),
        )
    };
    Matrix3::from_columns(&[
        unit_vector_toward_object(0),
        unit_vector_toward_object(1),
        unit_vector_toward_object(2),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_orbit_determination::gauss::solver::fixtures::triplet_2015ab;

    #[test]
    fn test_gauss_prelim() {
        let geometry = GaussGeometry::new(&triplet_2015ab(Matrix3::zeros())).unwrap();

        assert_eq!(geometry.scaled_dt_first, -0.35721620648079105);
        assert_eq!(geometry.scaled_dt_last, 0.25342080566844405);

        assert_eq!(
            geometry.line_of_sight.as_slice(),
            [
                -0.05549934652247514,
                0.46585594034226024,
                0.8831183756345503,
                -0.06972979004485365,
                0.5827357012279389,
                0.8096646582966821,
                -0.12245931009139571,
                0.6656387438390606,
                0.7361581216507068
            ]
        );

        assert_eq!(
            geometry.inv_line_of_sight.as_slice(),
            [
                -18.774792915974594,
                41.814279122702025,
                -23.466669573973437,
                -8.16479071034311,
                11.489343729350427,
                -2.8418335594428186,
                4.259482782736117,
                -3.432964304649723,
                0.024345794753282718
            ]
        );

        assert_eq!(
            geometry.coplanarity_constant.as_slice(),
            [0.41501055557783634, -1.0, 0.5849894444221637]
        );
        assert_eq!(
            geometry.coplanarity_cubic.as_slice(),
            [0.021349212036493866, 0.0, 0.023913797385599792]
        );
    }
}
