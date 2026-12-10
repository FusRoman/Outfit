//! Full Cartesian state propagation via the universal-variable formulation.

use nalgebra::Vector3;

use crate::constants::GAUSS_GRAV_SQUARED;
use crate::kepler::initial_state::InitialStateScalars;
use crate::kepler::lagrange::{propagated_radius, LagrangeCoefficients};
use crate::kepler::params::SolverType;
use crate::kepler::universal_kepler_solution::UniversalKeplerSolution;
use crate::outfit_errors::OutfitError;

/// Output of the universal-variable two-body propagator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UniversalPropagResult {
    /// Propagated position vector (AU).
    pub r1: Vector3<f64>,
    /// Propagated velocity vector (AU/day).
    pub v1: Vector3<f64>,
    /// Lagrange coefficient $f$ such that $\mathbf{r}_1 = f\,\mathbf{r}_0 + g\,\mathbf{v}_0$
    /// (dimensionless): $f = 1 - s_2 / r_0$.
    pub f_lag: f64,
    /// Lagrange coefficient $g$ such that $\mathbf{r}_1 = f\,\mathbf{r}_0 + g\,\mathbf{v}_0$
    /// (days): $g = (r_0 s_1 + \sigma_0 s_2) / \sqrt{\mu}$.
    pub g_lag: f64,
    /// Time derivative of $f$ (1/day): $\dot f = -\sqrt{\mu}\, s_1 / (r_0 r_1)$.
    pub f_dot: f64,
    /// Time derivative of $g$ (dimensionless): $\dot g = 1 - s_2 / r_1$.
    pub g_dot: f64,
    /// Universal anomaly $\psi$ (AU$^{1/2}$).
    ///
    /// Root of the universal Kepler equation
    ///
    /// $$K(\psi) = r_0 s_1 + \sigma_0 s_2 + s_3 - \sqrt{\mu}\,\Delta t = 0.$$
    ///
    /// Passing it as `psi_guess` to a later propagation with a nearby
    /// $\Delta t$ warm-starts the solver.
    pub universal_anomaly: f64,
}

/// Propagate a Cartesian state vector using the universal-variable formulation.
///
/// Goal
/// ----
/// Given an initial heliocentric position $\mathbf{r}_0$ and velocity
/// $\mathbf{v}_0$ at epoch `t0`, compute the state $(\mathbf{r}_1, \mathbf{v}_1)$
/// at epoch `t1` by solving the universal Kepler equation.
///
/// This formulation handles all conic regimes in a unified framework:
///
/// - **Elliptic** ($\alpha < 0$)
/// - **Hyperbolic** ($\alpha > 0$)
///
/// The parabolic case ($\alpha = 0$) is not supported and returns an error.
///
/// Scientific background
/// ---------------------
/// The propagation uses the Lagrange coefficients $f$, $g$, $\dot{f}$,
/// $\dot{g}$, expressed in terms of the Stumpff-like auxiliary functions
/// $s_0, s_1, s_2, s_3$:
///
/// $$\mathbf{r}_1 = f \cdot \mathbf{r}_0 + g \cdot \mathbf{v}_0$$
/// $$\mathbf{v}_1 = \dot{f} \cdot \mathbf{r}_0 + \dot{g} \cdot \mathbf{v}_0$$
///
/// where:
///
/// $$f = 1 - \frac{s_2}{r_0}, \quad g = \frac{r_0 s_1 + \sigma_0 s_2}{\sqrt{\mu}}$$
/// $$\dot{f} = -\frac{\sqrt{\mu}}{r_0 r_1} s_1, \quad \dot{g} = 1 - \frac{s_2}{r_1}$$
///
/// The radius at $t_1$ is recovered from the universal variable relation:
///
/// $$r_1 = r_0 s_0 + \sigma_0 s_1 + s_2$$
///
/// The normalized radial velocity proxy and energy parameter are:
///
/// $$\sigma_0 = \frac{\mathbf{r}_0 \cdot \mathbf{v}_0}{\sqrt{\mu}}, \quad
///   \alpha = \frac{v_0^2 - \frac{2\mu}{r_0}}{\mu} = -\frac{1}{a}$$
///
/// `alpha` is the reciprocal semi-major axis convention (dimension
/// `1/length`) expected by [`s_funct`](crate::kepler::s_funct) and the rest
/// of the universal-variable machinery — *not* the raw vis-viva $2E$ (which
/// has dimension velocity$^2$). This division by $\mu$ is what keeps `alpha`
/// dimensionally consistent with the (mu-free) formulas above.
///
/// The eccentricity is derived from the specific angular momentum
/// $h = \|\mathbf{r}_0 \times \mathbf{v}_0\|$:
///
/// $$e_0 = \sqrt{1 + \frac{\alpha}{\mu} h^2}$$
///
/// Arguments
/// ---------
/// * `position` – Initial heliocentric position vector (AU).
/// * `velocity` – Initial velocity vector (AU/day).
/// * `t0` – Initial epoch (days, MJD).
/// * `t1` – Target epoch (days, MJD).
/// * `solver_type` – Kepler solver ([`SolverKind`](crate::kepler::SolverKind)) and its settings
///   ([`SolverParams`](crate::kepler::SolverParams)): tolerance, optional warm start
///   `psi_guess` for $\psi$ (otherwise the heuristic of
///   [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni) is used), and iteration limits.
///
/// Return
/// ------
/// * `Ok(UniversalPropagResult)` – Position (AU) and velocity (AU/day) at `t1`,
///   the Lagrange coefficients and the universal anomaly $\psi$ (usable as
///   a warm start for a following propagation).
/// * `Err(OutfitError)` – If:
///   - the input position, velocity or epochs contain a NaN or an infinity,
///   - the input position has zero norm,
///   - the orbit is parabolic ($\alpha \approx 0$),
///   - the universal Kepler solver does not converge (see [`UniversalKeplerParams::solve`](crate::kepler::UniversalKeplerParams::solve)),
///   - the propagated radius $r_1$ is degenerate.
///
/// Notes
/// -----
/// - The Lagrange identity $f \dot{g} - g \dot{f} = 1$ is preserved to
///   machine precision by construction.
/// - For nearly parabolic orbits ($|\alpha| \ll 1$), convergence may degrade.
///
/// See also
/// --------
/// * [`UniversalKeplerParams::solve`](crate::kepler::UniversalKeplerParams::solve) – Universal Kepler solver used internally.
/// * [`UniversalKeplerParams`](crate::kepler::UniversalKeplerParams) – Input container for the solver.
/// * [`velocity_correction`](crate::kepler::velocity_correction) – Lagrange-based velocity update from two positions.
pub fn propagate_universal(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    t0: f64,
    t1: f64,
    solver_type: SolverType,
) -> Result<UniversalPropagResult, OutfitError> {
    propagate_universal_detailed(position, velocity, t0, t1, solver_type)
        .map(|detailed| detailed.result)
}

/// Full outcome of a universal-variable propagation: the public result plus
/// the intermediate quantities from which derivatives of the propagated
/// state can be built without solving Kepler's equation a second time.
#[derive(Debug)]
pub(crate) struct DetailedUniversalPropagation {
    /// Public propagation result, identical to [`propagate_universal`]'s.
    pub result: UniversalPropagResult,
    /// Scalar invariants of the initial state.
    pub initial_scalars: InitialStateScalars,
    /// Converged universal anomaly and Stumpff values $s_0 \ldots s_3$.
    pub kepler_solution: UniversalKeplerSolution,
    /// Propagated heliocentric distance $r_1$ (AU).
    pub propagated_radius: f64,
    /// Lagrange coefficients $f, g, \dot f, \dot g$.
    pub lagrange: LagrangeCoefficients,
}

/// Core of [`propagate_universal`], also returning the intermediate
/// quantities of the computation.
///
/// The public result is produced by exactly the same sequence of
/// floating-point operations as [`propagate_universal`], which simply
/// discards the extra fields.
pub(crate) fn propagate_universal_detailed(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    t0: f64,
    t1: f64,
    solver_type: SolverType,
) -> Result<DetailedUniversalPropagation, OutfitError> {
    let gravitational_parameter = GAUSS_GRAV_SQUARED;

    if !(position.iter().all(|c| c.is_finite())
        && velocity.iter().all(|c| c.is_finite())
        && t0.is_finite()
        && t1.is_finite())
    {
        return Err(OutfitError::DegenerateState(format!(
            "initial state or epochs are not finite (r0 = {position:?}, v0 = {velocity:?}, t0 = {t0}, t1 = {t1})"
        )));
    }

    let initial_scalars =
        InitialStateScalars::from_state(position, velocity, gravitational_parameter);
    if initial_scalars.radius < f64::EPSILON {
        return Err(OutfitError::DegenerateState(format!(
            "initial position vector has zero norm ({})",
            initial_scalars.radius
        )));
    }

    let eccentricity = initial_scalars.eccentricity(position, velocity, gravitational_parameter);
    let kepler_solution = initial_scalars
        .kepler_params(t1 - t0, eccentricity, gravitational_parameter, solver_type)
        .solve()?;

    let propagated_radius = propagated_radius(&initial_scalars, &kepler_solution);
    if propagated_radius < f64::EPSILON {
        return Err(OutfitError::DegenerateState(format!(
            "propagated radius r1 is zero or negative ({propagated_radius})"
        )));
    }

    let lagrange = LagrangeCoefficients::new(
        &initial_scalars,
        &kepler_solution,
        propagated_radius,
        gravitational_parameter.sqrt(),
    );
    let (propagated_position, propagated_velocity) = lagrange.apply(position, velocity);

    Ok(DetailedUniversalPropagation {
        result: UniversalPropagResult {
            r1: propagated_position,
            v1: propagated_velocity,
            f_lag: lagrange.f,
            g_lag: lagrange.g,
            f_dot: lagrange.f_dot,
            g_dot: lagrange.g_dot,
            universal_anomaly: kepler_solution.universal_anomaly,
        },
        initial_scalars,
        kepler_solution,
        propagated_radius,
        lagrange,
    })
}

#[cfg(test)]
mod tests;
