//! Levenberg–Marquardt fallback of the differential correction.
//!
//! On arcs of a few nights the normal matrix of the orbit fit is nearly
//! singular (condition numbers of 10¹³ and more): one combination of the
//! elements is barely constrained, and the region of good fits is a long,
//! curved valley. The full Gauss–Newton step of
//! [`run_differential_correction`](super::run_differential_correction) then
//! overshoots along that valley, even from an orbit that already fits as well
//! as the true one; halving the step brings it back, but the next iteration
//! starts again from a full step and the fit cycles until it gives up with
//! [`OutfitError::DifferentialCorrectionDiverged`] or
//! [`OutfitError::BizarreOrbit`].
//!
//! A Levenberg–Marquardt fit does not have this problem: its damping
//! shortens the step most along the poorly determined directions, and its
//! trust region is kept from one iteration to the next. This module runs one
//! when the Gauss–Newton correction fails that way, with the MINPACK `lmder`
//! algorithm of the [`levenberg_marquardt`] crate (Moré 1978).
//!
//! ## The least-squares problem
//!
//! The residuals are those of the Gauss–Newton correction, whitened by the
//! observation weights: for each observation, with `W = L Lᵀ` its 2×2 weight
//! matrix and `ξ` its (RA, Dec) residuals, the two residuals `Lᵀ ξ`, so that
//! their squared norm is the χ² `ξᵀ W ξ` that the Gauss–Newton correction
//! minimises. The Jacobian is `−Lᵀ ∂(α, δ)/∂x`, from the same partial
//! derivatives. Only the free elements are fitted.
//!
//! ## Points where the residuals cannot be computed
//!
//! MINPACK stops as soon as the residuals of a trial point cannot be
//! computed. A trial orbit outside the physical limits, or one for which a
//! propagation fails, is therefore given residuals [`PENALTY`] times larger
//! than those of the starting point. MINPACK rejects any step that raises the
//! residuals tenfold or more and shrinks its trust region tenfold, so such a
//! point is never accepted, and the Jacobian is only requested at accepted
//! points.
//!
//! ## Stopping
//!
//! On the flat floor of a short-arc valley MINPACK keeps lowering the χ² by
//! tiny amounts for hundreds of evaluations. The relative tolerance
//! [`LevenbergMarquardtConfig::ftol`] stops it once a step lowers the χ² by
//! less than that fraction, far below any statistical meaning (a change of
//! the χ² by 1 is one standard deviation).

use levenberg_marquardt::{LeastSquaresProblem, LevenbergMarquardt, TerminationReason};
use nalgebra::{storage::Owned, DMatrix, DVector, Dyn, Vector6};
use photom::observation_dataset::observation::Observation;

use crate::{
    cache::OutfitCache,
    differential_orbit_correction::{
        least_square::ObservationEquation, obs_fit_data::ObsFitData,
        single_iteration::single_iteration,
    },
    orbit_type::equinoctial_element::EquinoctialLimits,
    propagator::{perturber_ephemeris::PerturberEphemerisSet, PropagatorKind},
    EquinoctialElements, JPLEphem, OutfitError,
};

/// Norm of the residuals given to a trial point whose residuals cannot be
/// computed, in units of the norm at the starting point. MINPACK treats a
/// rise by a factor 10 or more as a failed step.
pub const PENALTY: f64 = 1e3;

/// Settings of the Levenberg–Marquardt fallback.
///
/// The defaults were chosen on ~2 300 MPC arcs of 1 to 30 days: with them the
/// fallback recovers the orbits that the Gauss–Newton correction loses on
/// arcs of 3 and 7 days, in a median of about 15 residual evaluations.
#[derive(Debug, Clone, PartialEq)]
pub struct LevenbergMarquardtConfig {
    /// Relative reduction of the χ² below which the fit stops (MINPACK
    /// `ftol`): the fit ends when both the actual and the predicted relative
    /// reductions of the χ² over a step are below this value.
    ///
    /// With `10⁻³` and the χ² of a few units to a few hundred of an arc of
    /// optical astrometry, the fit stops when a step gains less than about
    /// 0.01 to 0.1 in χ², which no statistical test can see. Much smaller
    /// values make the fit crawl along the floor of short-arc valleys until
    /// `patience` is exhausted.
    ///
    /// Default: `1e-3`.
    pub ftol: f64,

    /// Relative size of the trust region below which the fit stops (MINPACK
    /// `xtol`), as a fraction of the scaled elements.
    ///
    /// Default: `1e-10`.
    pub xtol: f64,

    /// Residual evaluations allowed, in units of (free elements + 1)
    /// (MINPACK `patience`). The fit fails once they are spent.
    ///
    /// Default: `100`, i.e. 700 evaluations with six free elements.
    pub patience: usize,
}

impl Default for LevenbergMarquardtConfig {
    fn default() -> Self {
        Self {
            ftol: 1e-3,
            xtol: 1e-10,
            patience: 100,
        }
    }
}

/// Inputs of the orbit fit that do not change during a minimisation.
pub(crate) struct FitContext<'a> {
    /// Observations of the trajectory.
    pub observations: &'a [Observation],
    /// Observer geometry cache.
    pub cache: &'a OutfitCache,
    /// Planetary ephemeris.
    pub jpl: &'a JPLEphem,
    /// Propagator of the predicted observations and of the partials.
    pub propagator: &'a PropagatorKind,
    /// Perturber interpolation for N-body propagation, if any.
    pub perturber_ephem: Option<&'a PerturberEphemerisSet>,
    /// Physical limits; orbits outside them are never accepted.
    pub orbital_limits: &'a EquinoctialLimits,
    /// Elements fitted (`true`) or held fixed (`false`).
    pub free_elements: &'a [bool; 6],
}

/// Residuals of one observation whitened by its weights, `Lᵀ ξ` with
/// `W = L Lᵀ` (2×2 Cholesky), so that `‖Lᵀ ξ‖² = ξᵀ W ξ`, and the matching
/// rows of the Jacobian of the residuals, `−Lᵀ ∂(α, δ)/∂x`.
fn whiten(eq: &ObservationEquation) -> ([f64; 2], [Vector6<f64>; 2]) {
    let l11 = eq.weight_ra.sqrt();
    let l21 = eq.weight_cross / l11;
    let l22 = (eq.weight_dec - l21 * l21).sqrt();
    (
        [
            l11 * eq.residual_ra + l21 * eq.residual_dec,
            l22 * eq.residual_dec,
        ],
        [
            -(eq.d_ra_d_elem * l11 + eq.d_dec_d_elem * l21),
            -(eq.d_dec_d_elem * l22),
        ],
    )
}

/// Elements as a vector `(a, h, k, p, q, λ)`.
fn element_vector(elements: &EquinoctialElements) -> Vector6<f64> {
    Vector6::new(
        elements.semi_major_axis,
        elements.eccentricity_sin_lon,
        elements.eccentricity_cos_lon,
        elements.tan_half_incl_sin_node,
        elements.tan_half_incl_cos_node,
        elements.mean_longitude,
    )
}

/// Elements from a vector `(a, h, k, p, q, λ)` at `epoch`.
fn from_vector(v: &Vector6<f64>, epoch: f64) -> EquinoctialElements {
    EquinoctialElements {
        reference_epoch: epoch,
        semi_major_axis: v[0],
        eccentricity_sin_lon: v[1],
        eccentricity_cos_lon: v[2],
        tan_half_incl_sin_node: v[3],
        tan_half_incl_cos_node: v[4],
        mean_longitude: v[5],
    }
}

/// The orbit fit as a [`LeastSquaresProblem`]: parameters are the free
/// elements, residuals the whitened (RA, Dec) residuals of every observation
/// (zero for an inactive one).
struct OrbitFitProblem<'a> {
    context: &'a FitContext<'a>,
    /// Weights and selection of the observations, fixed during the fit.
    obs_fit_data: &'a [ObsFitData],
    /// Current elements; the fixed ones never change.
    elements: EquinoctialElements,
    /// Indices of the free elements in `(a, h, k, p, q, λ)`.
    free: Vec<usize>,
    /// Observation equations at `elements`, or `None` if they could not be
    /// computed there (penalised point).
    equations: Option<Vec<ObservationEquation>>,
    /// Active observations at the start; a point where fewer remain active
    /// had failed propagations and is penalised.
    active: usize,
    /// Each residual of a penalised point.
    penalty: f64,
    /// Residual evaluations so far.
    evaluations: usize,
}

impl<'a> OrbitFitProblem<'a> {
    /// The problem at `initial`.
    ///
    /// # Errors
    ///
    /// Any error of [`single_iteration`] at `initial`: without residuals at
    /// the starting point there is nothing to minimise.
    fn new(
        context: &'a FitContext<'a>,
        obs_fit_data: &'a [ObsFitData],
        initial: &EquinoctialElements,
    ) -> Result<Self, OutfitError> {
        let equations = Self::evaluate(context, obs_fit_data, initial)?;
        let active = equations.iter().filter(|eq| eq.active).count();
        let norm = equations
            .iter()
            .filter(|eq| eq.active)
            .map(|eq| {
                let (r, _) = whiten(eq);
                r[0] * r[0] + r[1] * r[1]
            })
            .sum::<f64>()
            .sqrt();
        let num_residuals = 2 * context.observations.len();
        Ok(Self {
            context,
            obs_fit_data,
            elements: initial.clone(),
            free: (0..6).filter(|&j| context.free_elements[j]).collect(),
            equations: Some(equations),
            active,
            penalty: PENALTY * norm.max(1.0) / (num_residuals as f64).sqrt(),
            evaluations: 1,
        })
    }

    /// Observation equations at `elements`.
    fn evaluate(
        context: &FitContext<'_>,
        obs_fit_data: &[ObsFitData],
        elements: &EquinoctialElements,
    ) -> Result<Vec<ObservationEquation>, OutfitError> {
        Ok(single_iteration(
            context.observations,
            obs_fit_data,
            elements,
            context.free_elements,
            context.cache,
            context.jpl,
            false,
            context.propagator,
            context.perturber_ephem,
        )?
        .observation_equations)
    }
}

impl LeastSquaresProblem<f64, Dyn, Dyn> for OrbitFitProblem<'_> {
    type ResidualStorage = Owned<f64, Dyn>;
    type JacobianStorage = Owned<f64, Dyn, Dyn>;
    type ParameterStorage = Owned<f64, Dyn>;

    fn set_params(&mut self, x: &DVector<f64>) {
        let mut all = element_vector(&self.elements);
        for (k, &j) in self.free.iter().enumerate() {
            all[j] = x[k];
        }
        self.elements = from_vector(&all, self.elements.reference_epoch);
        self.evaluations += 1;
        self.equations = if self.elements.is_bizarre(self.context.orbital_limits) {
            None
        } else {
            Self::evaluate(self.context, self.obs_fit_data, &self.elements)
                .ok()
                .filter(|eqs| eqs.iter().filter(|eq| eq.active).count() == self.active)
        };
    }

    fn params(&self) -> DVector<f64> {
        let all = element_vector(&self.elements);
        DVector::from_iterator(self.free.len(), self.free.iter().map(|&j| all[j]))
    }

    fn residuals(&self) -> Option<DVector<f64>> {
        let num_residuals = 2 * self.context.observations.len();
        let Some(equations) = &self.equations else {
            return Some(DVector::from_element(num_residuals, self.penalty));
        };
        let mut residuals = DVector::zeros(num_residuals);
        for (i, eq) in equations.iter().enumerate().filter(|(_, eq)| eq.active) {
            let (r, _) = whiten(eq);
            residuals[2 * i] = r[0];
            residuals[2 * i + 1] = r[1];
        }
        Some(residuals)
    }

    fn jacobian(&self) -> Option<DMatrix<f64>> {
        let equations = self.equations.as_ref()?;
        let mut jacobian = DMatrix::zeros(2 * equations.len(), self.free.len());
        for (i, eq) in equations.iter().enumerate().filter(|(_, eq)| eq.active) {
            let (_, rows) = whiten(eq);
            for (k, &j) in self.free.iter().enumerate() {
                jacobian[(2 * i, k)] = rows[0][j];
                jacobian[(2 * i + 1, k)] = rows[1][j];
            }
        }
        Some(jacobian)
    }
}

/// Minimise the χ² of the observations from `initial` by Levenberg–Marquardt.
///
/// The observation weights and selection of `obs_fit_data` are kept fixed.
///
/// # Arguments
///
/// * `context` – Observations, propagation settings and limits.
/// * `obs_fit_data` – Weights and selection of the observations.
/// * `initial` – Starting elements; their epoch is kept.
/// * `config` – Tolerances and budget of the fit.
///
/// # Returns
///
/// The fitted elements and the number of residual evaluations.
///
/// # Errors
///
/// - any error of the residual evaluation at `initial`;
/// - [`OutfitError::DifferentialCorrectionFailed`] when MINPACK stops
///   without a minimum: evaluation budget spent, numerical failure, or a
///   tolerance too small for the machine precision.
pub(crate) fn minimise(
    context: &FitContext<'_>,
    obs_fit_data: &[ObsFitData],
    initial: &EquinoctialElements,
    config: &LevenbergMarquardtConfig,
) -> Result<(EquinoctialElements, usize), OutfitError> {
    let problem = OrbitFitProblem::new(context, obs_fit_data, initial)?;
    let (problem, report) = LevenbergMarquardt::new()
        .with_ftol(config.ftol)
        .with_xtol(config.xtol)
        .with_patience(config.patience)
        .minimize(problem);
    if !report.termination.was_successful() {
        return Err(OutfitError::DifferentialCorrectionFailed(format!(
            "Levenberg–Marquardt fallback did not converge: {}",
            describe(&report.termination)
        )));
    }
    Ok((problem.elements, problem.evaluations))
}

/// A MINPACK termination reason in words.
fn describe(reason: &TerminationReason) -> String {
    match reason {
        TerminationReason::LostPatience => "evaluation budget spent".into(),
        other => format!("{other:?}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_abs_diff_eq;

    fn equation(weight_ra: f64, weight_dec: f64, weight_cross: f64) -> ObservationEquation {
        ObservationEquation {
            d_ra_d_elem: Vector6::new(1.0, 2.0, 3.0, 4.0, 5.0, 6.0),
            d_dec_d_elem: Vector6::new(-1.0, 0.5, 0.0, 2.0, -3.0, 1.0),
            residual_ra: 2e-6,
            residual_dec: -3e-6,
            weight_ra,
            weight_dec,
            weight_cross,
            active: true,
        }
    }

    /// The squared norm of the whitened residuals is the χ² `ξᵀ W ξ`, and
    /// the whitened Jacobian gives the normal matrix `Gᵀ W G` of the
    /// Gauss–Newton correction.
    #[test]
    fn whitening_reproduces_chi2_and_normal_matrix() {
        for eq in [equation(4e10, 9e10, 0.0), equation(4e10, 9e10, 1e10)] {
            let (r, rows) = whiten(&eq);
            let (ra, dec) = (eq.residual_ra, eq.residual_dec);
            let chi2 = eq.weight_ra * ra * ra
                + eq.weight_dec * dec * dec
                + 2.0 * eq.weight_cross * ra * dec;
            assert_abs_diff_eq!(r[0] * r[0] + r[1] * r[1], chi2, epsilon = 1e-12 * chi2);

            let (a, d) = (eq.d_ra_d_elem, eq.d_dec_d_elem);
            let normal = a * a.transpose() * eq.weight_ra
                + d * d.transpose() * eq.weight_dec
                + (d * a.transpose() + a * d.transpose()) * eq.weight_cross;
            let whitened = rows[0] * rows[0].transpose() + rows[1] * rows[1].transpose();
            assert_abs_diff_eq!(
                (whitened - normal).norm(),
                0.0,
                epsilon = 1e-9 * normal.norm()
            );
        }
    }

    #[test]
    fn element_vector_round_trip() {
        let elements = EquinoctialElements {
            reference_epoch: 60000.0,
            semi_major_axis: 2.5,
            eccentricity_sin_lon: 0.1,
            eccentricity_cos_lon: -0.05,
            tan_half_incl_sin_node: 0.02,
            tan_half_incl_cos_node: 0.03,
            mean_longitude: 1.2,
        };
        let back = from_vector(&element_vector(&elements), elements.reference_epoch);
        assert_eq!(back, elements);
    }
}
