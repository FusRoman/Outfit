//! Steps 2–3: the degree-8 polynomial in $r_2$ and its real positive roots.

use aberth::{aberth, StopReason};
use smallvec::SmallVec;

use super::geometry::GaussGeometry;
use crate::initial_orbit_determination::common::triplets::ObsTriplet;
use crate::outfit_errors::OutfitError;

/// The sparse, monic degree-8 polynomial of Gauss' method,
/// $P(r_2) = r_2^8 + c_6\, r_2^6 + c_3\, r_2^3 + c_0$, whose real positive
/// roots are the candidate heliocentric distances $r_2$ at the central epoch.
///
/// Fields: `coeff_r2_pow6` ($c_6$), `coeff_r2_pow3` ($c_3$),
/// `coeff_constant` ($c_0$).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GaussPolynomial {
    pub coeff_r2_pow6: f64,
    pub coeff_r2_pow3: f64,
    pub coeff_constant: f64,
}

impl GaussPolynomial {
    /// Build the polynomial of a triplet.
    ///
    /// Let $Q$ be the matrix of observer positions (one column per epoch),
    /// $\mathbf{q}_2$ its central column and $\hat{s}_2$ the central line of
    /// sight. Projecting the coplanarity condition on the second row of
    /// $S^{-1}$ gives the topocentric distance
    /// $\rho_2 = A_2 + B_2 / r_2^3$, with $A_2 = (S^{-1})_{2} \cdot Q a$
    /// (`rho2_constant`) and $B_2 = (S^{-1})_{2} \cdot Q b$ (`rho2_cubic`),
    /// $a$ and $b$ being the coplanarity coefficients of [`GaussGeometry`].
    /// Combined with
    /// $r_2^2 = \rho_2^2 + 2 \rho_2\, \hat{s}_2 \cdot \mathbf{q}_2 + |\mathbf{q}_2|^2$:
    ///
    /// $$c_6 = -A_2^2 - |\mathbf{q}_2|^2 - 2 A_2\, \hat{s}_2 \cdot \mathbf{q}_2,
    ///   \quad c_3 = -2 B_2 (A_2 + \hat{s}_2 \cdot \mathbf{q}_2),
    ///   \quad c_0 = -B_2^2.$$
    pub fn new(triplet: &ObsTriplet, geometry: &GaussGeometry) -> Self {
        let observer_positions = &triplet.observer_helio_position;
        let observer_positions_transposed = observer_positions.transpose();
        let combined_observers_constant = observer_positions * geometry.coplanarity_constant;
        let combined_observers_cubic = observer_positions * geometry.coplanarity_cubic;

        let inv_line_of_sight_central_row = geometry.inv_line_of_sight.row(1).transpose();
        let rho2_constant = inv_line_of_sight_central_row.dot(&combined_observers_constant);
        let rho2_cubic = inv_line_of_sight_central_row.dot(&combined_observers_cubic);

        let central_observer_distance_sq = observer_positions_transposed
            .row(1)
            .component_mul(&observer_positions_transposed.row(1))
            .sum();
        let central_line_of_sight_dot_observer = geometry
            .line_of_sight
            .column(1)
            .transpose()
            .dot(&observer_positions_transposed.row(1));

        Self {
            coeff_r2_pow6: -(rho2_constant.powi(2))
                - central_observer_distance_sq
                - (2.0 * rho2_constant * central_line_of_sight_dot_observer),
            coeff_r2_pow3: -(2.0
                * rho2_cubic
                * (rho2_constant + central_line_of_sight_dot_observer)),
            coeff_constant: -(rho2_cubic.powi(2)),
        }
    }

    /// The 9 coefficients $[c_0, c_1, \dots, c_8]$, constant term first.
    pub fn coefficients(&self) -> [f64; 9] {
        [
            self.coeff_constant,
            0.0,
            0.0,
            self.coeff_r2_pow3,
            0.0,
            0.0,
            self.coeff_r2_pow6,
            0.0,
            1.0,
        ]
    }

    /// Upper bound on the number of positive real roots, from Descartes'
    /// rule of signs.
    ///
    /// The bound is the number of sign changes in
    /// $(+1, c_6, c_3, c_0)$, zero coefficients skipped. The true count is
    /// this bound minus an even integer, so `0` proves that no positive root
    /// exists and the root finder can be skipped.
    pub fn positive_root_upper_bound(&self) -> u32 {
        let sign = |coefficient: f64| -> i8 {
            if coefficient.abs() <= 0.0 {
                0
            } else if coefficient.is_sign_positive() {
                1
            } else {
                -1
            }
        };

        let mut previous_sign = 0_i8;
        let mut sign_changes = 0_u32;
        for current_sign in [
            1_i8,
            sign(self.coeff_r2_pow6),
            sign(self.coeff_r2_pow3),
            sign(self.coeff_constant),
        ] {
            if current_sign == 0 {
                continue;
            }
            if previous_sign != 0 && current_sign != previous_sign {
                sign_changes += 1;
            }
            previous_sign = current_sign;
        }
        sign_changes
    }
}

/// Real positive roots of a degree-8 polynomial, in the root finder's order.
///
/// All complex roots are computed with the Aberth–Ehrlich method; a root is
/// kept if its real part is $> 0$ and its imaginary part is below
/// `root_imag_eps` in absolute value.
///
/// Arguments
/// -----------------
/// * `coefficients` – $[c_0, \dots, c_8]$, constant term first.
/// * `max_iterations`, `aberth_epsilon` – Aberth iteration budget and convergence
///   threshold.
/// * `root_imag_eps` – Largest $|\mathrm{Im}\, z|$ of a root deemed real.
///
/// Return
/// ----------
/// * The roots, possibly none. Reaching `max_iterations` is not an error:
///   the current roots are used.
/// * [`OutfitError::PolynomialRootFindingFailed`] if a coefficient is not
///   finite or the root finder failed.
pub(crate) fn real_positive_roots(
    coefficients: &[f64; 9],
    max_iterations: u32,
    aberth_epsilon: f64,
    root_imag_eps: f64,
) -> Result<SmallVec<[f64; 8]>, OutfitError> {
    // The Aberth initial guess searches for a radius with an unbounded loop
    // that never ends on a NaN or infinite coefficient.
    if !coefficients
        .iter()
        .all(|coefficient| coefficient.is_finite())
    {
        return Err(OutfitError::PolynomialRootFindingFailed);
    }
    let roots = aberth(coefficients, max_iterations, aberth_epsilon);
    match roots.stop_reason {
        StopReason::Converged(_) | StopReason::MaxIteration(_) => Ok(roots
            .iter()
            .filter(|root| root.re > 0.0 && root.im.abs() < root_imag_eps)
            .map(|root| root.re)
            .collect()),
        StopReason::Failed(_) => Err(OutfitError::PolynomialRootFindingFailed),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initial_orbit_determination::gauss::solver::fixtures::{
        observers_2015ab, triplet_2015ab,
    };

    #[test]
    fn test_coeff_8poly() {
        let triplet = triplet_2015ab(observers_2015ab());
        let geometry = GaussGeometry::new(&triplet).unwrap();

        let polynomial = GaussPolynomial::new(&triplet, &geometry);

        assert_eq!(polynomial.coeff_r2_pow6, -2.615803718759013);
        assert_eq!(polynomial.coeff_r2_pow3, 2.0305173353541064);
        assert_eq!(polynomial.coeff_constant, -0.4771346939201045);
    }

    #[test]
    fn test_solving_polynom() {
        let polynomial = GaussPolynomial {
            coeff_r2_pow6: -2.615_803_718_759_011,
            coeff_r2_pow3: 2.0305173353541064,
            coeff_constant: -0.477_134_693_920_104_8,
        };

        let roots = real_positive_roots(&polynomial.coefficients(), 50, 1e-6, 1e-6).unwrap();

        assert_eq!(
            roots.as_slice(),
            [1.3856312487504954, 0.7328107254669438, 0.9540135094917113]
        );
    }

    #[test]
    fn test_real_positive_roots_of_simple_polynomials() {
        let mut coefficients = [0.0; 9];
        coefficients[8] = 1.0;

        // r^8 - 1: roots on the unit circle, only r = 1 is real and positive.
        coefficients[0] = -1.0;
        let roots = real_positive_roots(&coefficients, 50, 1e-12, 1e-6).unwrap();
        assert_eq!(roots.len(), 1);
        assert!((roots[0] - 1.0).abs() < 1e-10);

        // r^8 + 1: no real root.
        coefficients[0] = 1.0;
        let roots = real_positive_roots(&coefficients, 50, 1e-12, 1e-6).unwrap();
        assert!(roots.is_empty());
    }

    /// Before the check, the Aberth initial guess looped forever on these.
    #[test]
    fn test_non_finite_coefficients_are_rejected() {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let polynomial = GaussPolynomial {
                coeff_r2_pow6: -2.6,
                coeff_r2_pow3: value,
                coeff_constant: -0.47,
            };
            assert!(matches!(
                real_positive_roots(&polynomial.coefficients(), 50, 1e-6, 1e-6),
                Err(OutfitError::PolynomialRootFindingFailed)
            ));
        }
    }

    #[test]
    fn test_roots_are_zeros_of_the_gauss_polynomial() {
        let triplet = triplet_2015ab(observers_2015ab());
        let polynomial = GaussPolynomial::new(&triplet, &GaussGeometry::new(&triplet).unwrap());
        let coefficients = polynomial.coefficients();
        let evaluate = |r: f64| coefficients.iter().rev().fold(0.0, |acc, c| acc * r + c);

        let roots = real_positive_roots(&coefficients, 50, 1e-6, 1e-6).unwrap();
        assert_eq!(roots.len(), 3);
        assert!(roots.len() as u32 <= polynomial.positive_root_upper_bound());
        for root in roots {
            // Relative to the size of the largest term at this root.
            let scale = root.powi(8);
            assert!(evaluate(root).abs() < 1e-10 * scale, "root {root}");
        }
    }

    #[test]
    fn test_descartes_bound() {
        let bound = |coeff_r2_pow6, coeff_r2_pow3, coeff_constant| {
            GaussPolynomial {
                coeff_r2_pow6,
                coeff_r2_pow3,
                coeff_constant,
            }
            .positive_root_upper_bound()
        };
        // +1, -, +, - : three sign changes.
        assert_eq!(bound(-2.6, 2.0, -0.47), 3);
        // All positive: no positive root.
        assert_eq!(bound(1.0, 1.0, 1.0), 0);
        // Zeros are skipped: +1, 0, 0, - : one change.
        assert_eq!(bound(0.0, 0.0, -1.0), 1);
        assert_eq!(bound(-0.0, 0.0, 0.0), 0);
    }
}
