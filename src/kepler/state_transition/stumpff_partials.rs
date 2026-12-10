//! Partial derivatives of the Stumpff-like functions $s_0 \ldots s_3$ with
//! respect to the universal anomaly $\psi$ and the energy parameter $\alpha$.
//!
//! Definitions
//! -----------
//! For $k \ge 0$ the functions are the power series
//!
//! $$s_k(\psi, \alpha) = \sum_{j \ge 0} \frac{\alpha^j \, \psi^{k + 2j}}{(k + 2j)!}$$
//!
//! They satisfy the recurrence $s_k = \psi^k / k! + \alpha \, s_{k+2}$.
//!
//! Derivatives
//! -----------
//! Term-by-term differentiation of the series gives
//!
//! $$\frac{\partial s_k}{\partial \psi} = s_{k-1} \quad (k \ge 1), \qquad
//!   \frac{\partial s_0}{\partial \psi} = \alpha \, s_1$$
//!
//! $$\frac{\partial s_k}{\partial \alpha} = \frac{\psi \, s_{k+1} - k \, s_{k+2}}{2}$$
//!
//! The second identity needs $s_4$ and $s_5$ in addition to the four values
//! returned by the Kepler solver; they are computed by
//! [`higher_order_stumpff`].

use crate::kepler::universal_kepler_solution::UniversalKeplerSolution;

/// Below this value of $|\beta| = |\alpha \psi^2|$, $s_4$ and $s_5$ are
/// evaluated by their power series; above it, by the downward recurrence
/// from $s_2$ and $s_3$.
///
/// The recurrence $s_{k+2} = (s_k - \psi^k/k!)/\alpha$ subtracts two
/// numbers whose difference is of relative size about $|\beta| / 12$, so it
/// amplifies the error of $s_k$ by about $12/|\beta|$ and is only used for
/// large $|\beta|$. Below the threshold, the series reaches a relative
/// accuracy of a few units of machine epsilon on both elliptic and
/// hyperbolic orbits. The value matches the regime switch used for
/// $s_0 \ldots s_3$.
const SERIES_BETA_THRESHOLD: f64 = 100.0;

/// Maximum number of series terms for $s_4$ and $s_5$. For
/// $|\beta| < 100$ the sum stops changing after at most about 30 terms.
const MAX_SERIES_TERMS: usize = 60;

/// Values $s_0 \ldots s_5$ at a given $(\psi, \alpha)$, together with their
/// partial derivatives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ExtendedStumpff {
    /// Universal anomaly $\psi$.
    pub psi: f64,
    /// Energy parameter $\alpha = -1/a$.
    pub alpha: f64,
    /// $[s_0, s_1, s_2, s_3, s_4, s_5]$ evaluated at $(\psi, \alpha)$.
    pub values: [f64; 6],
}

impl ExtendedStumpff {
    /// Extend the four values $(s_0, s_1, s_2, s_3)$ already evaluated at
    /// $(\psi, \alpha)$ with $s_4$ and $s_5$.
    ///
    /// Arguments
    /// ---------
    /// * `psi` – Universal anomaly.
    /// * `alpha` – Energy parameter.
    /// * `low_order` – $(s_0, s_1, s_2, s_3)$ at `(psi, alpha)`.
    pub fn from_low_order(psi: f64, alpha: f64, low_order: (f64, f64, f64, f64)) -> Self {
        let (s0, s1, s2, s3) = low_order;
        let (s4, s5) = higher_order_stumpff(psi, alpha, s2, s3);
        Self {
            psi,
            alpha,
            values: [s0, s1, s2, s3, s4, s5],
        }
    }

    /// Extend the Stumpff values of a converged Kepler solution.
    ///
    /// Arguments
    /// ---------
    /// * `solution` – Universal anomaly and $s_0 \ldots s_3$.
    /// * `alpha` – Energy parameter at which `solution` was computed.
    pub fn from_solution(solution: &UniversalKeplerSolution, alpha: f64) -> Self {
        Self::from_low_order(solution.universal_anomaly, alpha, solution.as_raw_stumpff())
    }

    /// Partial derivatives $\partial s_k / \partial \psi$ for $k = 0 \ldots 3$.
    pub fn psi_partials(&self) -> [f64; 4] {
        let [s0, s1, s2, _, _, _] = self.values;
        [self.alpha * s1, s0, s1, s2]
    }

    /// Partial derivatives $\partial s_k / \partial \alpha$ for $k = 0 \ldots 3$,
    /// from $\partial s_k / \partial \alpha = (\psi s_{k+1} - k s_{k+2}) / 2$.
    pub fn alpha_partials(&self) -> [f64; 4] {
        let psi = self.psi;
        let [_, s1, s2, s3, s4, s5] = self.values;
        [
            0.5 * psi * s1,
            0.5 * (psi * s2 - s3),
            0.5 * (psi * s3 - 2.0 * s4),
            0.5 * (psi * s4 - 3.0 * s5),
        ]
    }
}

/// Compute $s_4(\psi, \alpha)$ and $s_5(\psi, \alpha)$.
///
/// For $|\alpha \psi^2| <$ [`SERIES_BETA_THRESHOLD`], both are summed from
/// their power series, which avoids the cancellation of the recurrence when
/// $\alpha \psi^2$ is small (in particular for nearly parabolic orbits and
/// short times of flight). Otherwise they are obtained from $s_2$ and $s_3$
/// by
///
/// $$s_4 = \frac{s_2 - \psi^2/2}{\alpha}, \qquad s_5 = \frac{s_3 - \psi^3/6}{\alpha}$$
///
/// Arguments
/// ---------
/// * `psi` – Universal anomaly.
/// * `alpha` – Energy parameter.
/// * `s2`, `s3` – $s_2$ and $s_3$ evaluated at `(psi, alpha)`.
///
/// Return
/// ------
/// * `(s4, s5)`.
pub(crate) fn higher_order_stumpff(psi: f64, alpha: f64, s2: f64, s3: f64) -> (f64, f64) {
    let psi_squared = psi * psi;
    let beta = alpha * psi_squared;

    if beta.abs() < SERIES_BETA_THRESHOLD {
        let (kernel_4, kernel_5) = series_kernels_4_5(beta);
        let psi_fourth = psi_squared * psi_squared;
        (psi_fourth * kernel_4, psi_fourth * psi * kernel_5)
    } else {
        let s4 = (s2 - 0.5 * psi_squared) / alpha;
        let s5 = (s3 - psi_squared * psi / 6.0) / alpha;
        (s4, s5)
    }
}

/// Sum the kernels $c_4(\beta)$ and $c_5(\beta)$, where
/// $c_k(\beta) = \sum_{j \ge 0} \beta^j / (k + 2j)!$ and
/// $s_k(\psi, \alpha) = \psi^k \, c_k(\alpha \psi^2)$.
///
/// Successive terms are related by
/// $t_{j+1} = t_j \, \beta / \big((k + 2j + 1)(k + 2j + 2)\big)$; the
/// reciprocal denominators are tabulated in [`SERIES_RATIOS_4`] and
/// [`SERIES_RATIOS_5`]. Both sums are advanced in the same loop and stop
/// once neither changes any more.
///
/// Intended for $|\beta| <$ [`SERIES_BETA_THRESHOLD`].
fn series_kernels_4_5(beta: f64) -> (f64, f64) {
    let mut term_4 = 1.0 / 24.0;
    let mut term_5 = 1.0 / 120.0;
    let mut sum_4 = term_4;
    let mut sum_5 = term_5;

    for (ratio_4, ratio_5) in SERIES_RATIOS_4.iter().zip(SERIES_RATIOS_5.iter()) {
        term_4 *= beta * ratio_4;
        term_5 *= beta * ratio_5;
        let previous = (sum_4, sum_5);
        sum_4 += term_4;
        sum_5 += term_5;
        if (sum_4, sum_5) == previous {
            break;
        }
    }
    (sum_4, sum_5)
}

/// Reciprocal denominators $1 / \big((k + 2j + 1)(k + 2j + 2)\big)$ of the
/// term ratios of $c_k$, for $j = 0 \ldots$ [`MAX_SERIES_TERMS`]` - 1`.
const fn series_ratios(order: usize) -> [f64; MAX_SERIES_TERMS] {
    let mut ratios = [0.0; MAX_SERIES_TERMS];
    let mut j = 0;
    while j < MAX_SERIES_TERMS {
        let low = (order + 2 * j + 1) as f64;
        ratios[j] = 1.0 / (low * (low + 1.0));
        j += 1;
    }
    ratios
}

/// Term ratios of $c_4$ (see [`series_ratios`]).
const SERIES_RATIOS_4: [f64; MAX_SERIES_TERMS] = series_ratios(4);
/// Term ratios of $c_5$ (see [`series_ratios`]).
const SERIES_RATIOS_5: [f64; MAX_SERIES_TERMS] = series_ratios(5);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kepler::s_funct;
    use approx::assert_relative_eq;
    use proptest::prelude::*;

    /// Closed forms of $s_4$ and $s_5$ in terms of circular or hyperbolic
    /// functions. They cancel catastrophically for small $|\alpha \psi^2|$
    /// and are only used as a reference for $|\alpha \psi^2| \gtrsim 0.5$.
    fn closed_form_s4_s5(psi: f64, alpha: f64) -> (f64, f64) {
        if alpha < 0.0 {
            let w = (-alpha).sqrt();
            let x = w * psi;
            let s4 = (x * x / 2.0 - 1.0 + x.cos()) / (alpha * alpha);
            let s5 = (x.powi(3) / 6.0 - x + x.sin()) / (alpha * alpha * w);
            (s4, s5)
        } else {
            let w = alpha.sqrt();
            let x = w * psi;
            let s4 = (x.cosh() - 1.0 - x * x / 2.0) / (alpha * alpha);
            let s5 = (x.sinh() - x - x.powi(3) / 6.0) / (alpha * alpha * w);
            (s4, s5)
        }
    }

    fn extended(psi: f64, alpha: f64) -> ExtendedStumpff {
        ExtendedStumpff::from_low_order(psi, alpha, s_funct(psi, alpha))
    }

    /// $s_4$ and $s_5$ from the recurrence, whatever the size of $\beta$.
    fn by_recurrence(psi: f64, alpha: f64) -> (f64, f64) {
        let (_, _, s2, s3) = s_funct(psi, alpha);
        (
            (s2 - psi * psi / 2.0) / alpha,
            (s3 - psi.powi(3) / 6.0) / alpha,
        )
    }

    #[test]
    fn series_ratios_match_definition() {
        assert_eq!(SERIES_RATIOS_4[0], 1.0 / 30.0);
        assert_eq!(SERIES_RATIOS_4[1], 1.0 / 56.0);
        assert_eq!(SERIES_RATIOS_5[0], 1.0 / 42.0);
        assert_eq!(SERIES_RATIOS_5[1], 1.0 / 72.0);
    }

    #[test]
    fn zero_alpha_reduces_to_monomials() {
        let psi = 1.7;
        let (s4, s5) = higher_order_stumpff(psi, 0.0, psi * psi / 2.0, psi.powi(3) / 6.0);
        assert_relative_eq!(s4, psi.powi(4) / 24.0, max_relative = 1e-15);
        assert_relative_eq!(s5, psi.powi(5) / 120.0, max_relative = 1e-15);
    }

    #[test]
    fn zero_psi_gives_zero() {
        let stumpff = extended(0.0, -0.4);
        assert_eq!(stumpff.values, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert_eq!(stumpff.alpha_partials(), [0.0; 4]);
        assert_eq!(stumpff.psi_partials(), [0.0, 1.0, 0.0, 0.0]);
    }

    #[test]
    fn tiny_beta_matches_leading_terms() {
        // Nearly parabolic regime: the recurrence would lose every digit here.
        let (psi, alpha) = (0.3, -1e-9);
        let (s4, s5) = higher_order_stumpff(psi, alpha, 0.0, 0.0);
        let beta = alpha * psi * psi;
        assert_relative_eq!(
            s4,
            psi.powi(4) / 24.0 * (1.0 + beta / 30.0),
            max_relative = 1e-15
        );
        assert_relative_eq!(
            s5,
            psi.powi(5) / 120.0 * (1.0 + beta / 42.0),
            max_relative = 1e-15
        );
    }

    #[test]
    fn matches_closed_form_in_series_branch() {
        for &(psi, alpha) in &[(2.0, -0.5), (3.0, 0.4), (10.0, -0.8), (12.0, 0.6)] {
            let (s4, s5) = higher_order_stumpff(psi, alpha, 0.0, 0.0);
            let (s4_ref, s5_ref) = closed_form_s4_s5(psi, alpha);
            assert_relative_eq!(s4, s4_ref, max_relative = 1e-12);
            assert_relative_eq!(s5, s5_ref, max_relative = 1e-12);
        }
    }

    #[test]
    fn matches_closed_form_in_recurrence_branch() {
        for &(psi, alpha) in &[(15.0, -0.5), (20.0, 0.3), (40.0, -0.3)] {
            let stumpff = extended(psi, alpha);
            let (s4_ref, s5_ref) = closed_form_s4_s5(psi, alpha);
            assert_relative_eq!(stumpff.values[4], s4_ref, max_relative = 1e-10);
            assert_relative_eq!(stumpff.values[5], s5_ref, max_relative = 1e-10);
        }
    }

    #[test]
    fn branches_agree_at_threshold() {
        for alpha in [-0.5f64, 0.5] {
            let psi_at_threshold = (SERIES_BETA_THRESHOLD / alpha.abs()).sqrt();
            let below = extended(psi_at_threshold * (1.0 - 1e-12), alpha);
            let above = extended(psi_at_threshold * (1.0 + 1e-12), alpha);
            assert_relative_eq!(below.values[4], above.values[4], max_relative = 1e-10);
            assert_relative_eq!(below.values[5], above.values[5], max_relative = 1e-10);
        }
    }

    #[test]
    fn recurrence_holds_for_extended_values() {
        let stumpff = extended(2.3, -0.37);
        let [_, _, s2, s3, s4, s5] = stumpff.values;
        let psi = stumpff.psi;
        assert_relative_eq!(
            s2,
            psi * psi / 2.0 + stumpff.alpha * s4,
            max_relative = 1e-13
        );
        assert_relative_eq!(
            s3,
            psi.powi(3) / 6.0 + stumpff.alpha * s5,
            max_relative = 1e-13
        );
    }

    /// Central finite difference of $(s_0, s_1, s_2, s_3)$ with respect to $\psi$.
    fn psi_central_difference(psi: f64, alpha: f64, step: f64) -> [f64; 4] {
        let plus = s_funct(psi + step, alpha);
        let minus = s_funct(psi - step, alpha);
        difference_quotient(plus, minus, step)
    }

    /// Central finite difference of $(s_0, s_1, s_2, s_3)$ with respect to $\alpha$.
    fn alpha_central_difference(psi: f64, alpha: f64, step: f64) -> [f64; 4] {
        let plus = s_funct(psi, alpha + step);
        let minus = s_funct(psi, alpha - step);
        difference_quotient(plus, minus, step)
    }

    fn difference_quotient(
        plus: (f64, f64, f64, f64),
        minus: (f64, f64, f64, f64),
        step: f64,
    ) -> [f64; 4] {
        let width = 2.0 * step;
        [
            (plus.0 - minus.0) / width,
            (plus.1 - minus.1) / width,
            (plus.2 - minus.2) / width,
            (plus.3 - minus.3) / width,
        ]
    }

    /// Check analytic partials against finite differences, allowing for the
    /// rounding noise of the difference quotient, about
    /// $\varepsilon |s_k| / h$ per function.
    fn partials_agree(
        analytic: [f64; 4],
        numeric: [f64; 4],
        values: &[f64; 6],
        step: f64,
    ) -> Result<(), String> {
        for k in 0..4 {
            let rounding_floor = 1e3 * f64::EPSILON * values[k].abs().max(1.0) / step;
            let tolerance = 1e-6 * analytic[k].abs() + rounding_floor;
            if (analytic[k] - numeric[k]).abs() > tolerance {
                return Err(format!(
                    "k={k}: analytic={}, numeric={}, tolerance={tolerance:e}",
                    analytic[k], numeric[k]
                ));
            }
        }
        Ok(())
    }

    proptest! {
        #[test]
        fn prop_psi_partials_match_finite_differences(
            psi in -30.0f64..30.0,
            alpha in -1.0f64..1.0,
        ) {
            prop_assume!(alpha * psi * psi < 25.0);
            let stumpff = extended(psi, alpha);
            let step = 1e-5 * psi.abs().max(1.0);
            let numeric = psi_central_difference(psi, alpha, step);
            let check = partials_agree(stumpff.psi_partials(), numeric, &stumpff.values, step);
            prop_assert!(check.is_ok(), "{}", check.unwrap_err());
        }

        #[test]
        fn prop_alpha_partials_match_finite_differences(
            psi in -10.0f64..10.0,
            alpha in -1.0f64..1.0,
        ) {
            prop_assume!(alpha * psi * psi < 25.0);
            let stumpff = extended(psi, alpha);
            let step = 1e-5 * alpha.abs().max(0.1);
            let numeric = alpha_central_difference(psi, alpha, step);
            let check = partials_agree(stumpff.alpha_partials(), numeric, &stumpff.values, step);
            prop_assert!(check.is_ok(), "{}", check.unwrap_err());
        }

        #[test]
        fn prop_series_and_recurrence_agree_for_moderate_beta(
            beta_magnitude in 5.0f64..SERIES_BETA_THRESHOLD,
            alpha in prop_oneof![-1.0f64..-0.01, 0.01f64..1.0],
            psi_sign in prop_oneof![Just(1.0f64), Just(-1.0f64)],
        ) {
            // In this range the recurrence loses at most about one digit, so
            // both evaluations must agree closely.
            let psi = psi_sign * (beta_magnitude / alpha.abs()).sqrt();
            let (_, _, s2, s3) = s_funct(psi, alpha);
            let (s4, s5) = higher_order_stumpff(psi, alpha, s2, s3);
            let (s4_rec, s5_rec) = by_recurrence(psi, alpha);
            prop_assert!((s4 - s4_rec).abs() <= 1e-9 * s4.abs());
            prop_assert!((s5 - s5_rec).abs() <= 1e-9 * s5.abs());
        }

        #[test]
        fn prop_extended_values_satisfy_recurrence(
            psi in -50.0f64..50.0,
            alpha in -2.0f64..2.0,
        ) {
            prop_assume!(alpha * psi * psi < 25.0);
            let stumpff = extended(psi, alpha);
            let [_, _, s2, s3, s4, s5] = stumpff.values;
            let psi2 = psi * psi;
            let scale2 = s2.abs().max(psi2 / 2.0);
            let scale3 = s3.abs().max(psi2 * psi.abs() / 6.0);
            prop_assert!((s2 - (psi2 / 2.0 + alpha * s4)).abs() <= 1e-11 * scale2);
            prop_assert!((s3 - (psi2 * psi / 6.0 + alpha * s5)).abs() <= 1e-11 * scale3);
        }

        #[test]
        fn prop_parity_in_psi(
            psi in 0.0f64..20.0,
            alpha in -1.0f64..1.0,
        ) {
            prop_assume!(alpha * psi * psi < 25.0);
            let positive = extended(psi, alpha).values;
            let negative = extended(-psi, alpha).values;
            for (k, (p, n)) in positive.iter().zip(negative.iter()).enumerate() {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                prop_assert!((p - sign * n).abs() <= 1e-13 * p.abs().max(1.0));
            }
        }
    }
}
