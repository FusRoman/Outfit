use crate::kepler::UniversalKeplerParams;

/// Compute a preliminary estimate of the universal anomaly `ψ` for hyperbolic orbits (α > 0).
///
/// This function generates an initial guess of the universal anomaly corresponding
/// to the time `t0 + dt`, given the initial state of an object on a hyperbolic
/// trajectory. The universal anomaly is used as a starting point for solving the
/// universal Kepler equation.
///
/// Algorithm
/// ---------
/// 1. Compute the semi-major axis `a0 = -1 / α` and the hyperbolic mean motion
///    `n = sqrt(μ) · sqrt(α³)`.
/// 2. Compute the initial hyperbolic eccentric anomaly `F₀` from the geometry,
///    using:
///    cosh(F₀) = (1 - r₀ / a₀) / e₀
/// 3. Adjust the sign of `F₀` based on the sign of the radial velocity `sig0`.
/// 4. Compute the mean anomaly at epoch: ℓ₀ = e₀·sinh(F₀) - F₀.
/// 5. Propagate ℓ₀ forward by n·dt to get the target mean anomaly at t₀ + dt.
/// 6. Solve the hyperbolic Kepler equation:
///    e₀·sinh(F) - F = ℓ
///    using Newton-Raphson iterations, with additional handling to avoid
///    divergence for large |F|.
/// 7. Convert the difference (F - F₀) into the universal anomaly `ψ`
///    using the scaling factor 1/√α.
///
/// Arguments
/// ---------
/// * `params` – [`UniversalKeplerParams`](crate::kepler::UniversalKeplerParams) containing `dt`, `r0`, `sig0`, `mu`, `alpha`, and `e0`.
/// * `contr` – Convergence control threshold for the Newton solver.
/// * `max_iter` – Maximum number of Newton-Raphson iterations.
///
/// Returns
/// --------
/// * `psi` – Preliminary value of the universal anomaly at time `t0 + dt`.
///
/// Remarks
/// --------
/// * This function does not handle elliptical (α < 0) or parabolic (α = 0) orbits.
/// * The returned `ψ` is only an initial guess and is refined later by a solver.
///
/// # See also
/// * [`prelim_elliptic`](crate::kepler::prelim_elliptic) – Equivalent routine for elliptical orbits.
/// * [`solve_kepuni`](crate::kepler::solve_kepuni) – Refines ψ by solving the universal Kepler equation.
pub fn prelim_hyperbolic(params: &UniversalKeplerParams) -> f64 {
    // Step 1: semi-major axis (negative for hyperbolic orbits) and hyperbolic
    // mean motion. `alpha` is the reciprocal semi-major-axis convention
    // (alpha = -1/a, i.e. alpha > 0 for a < 0 hyperbolic orbits), so
    // a0 = -1/alpha; mean motion n = sqrt(mu/(-a0)^3) = sqrt(mu) * alpha^{3/2}.
    let semi_major_axis = -1.0 / params.alpha;
    let mean_motion = params.mu.sqrt() * params.alpha.powi(3).sqrt();

    // Step 2: hyperbolic anomaly at epoch, sign-corrected by radial velocity.
    let initial_hyperbolic_anomaly = initial_hyperbolic_anomaly_from_geometry(
        params.r0,
        semi_major_axis,
        params.e0,
        params.sig0,
    );

    // Step 3: mean anomaly at epoch, propagated forward by mean_motion * dt.
    let mean_anomaly_at_epoch =
        params.e0 * initial_hyperbolic_anomaly.sinh() - initial_hyperbolic_anomaly;
    let target_mean_anomaly = mean_anomaly_at_epoch + mean_motion * params.dt;

    // Step 4: solve the hyperbolic Kepler equation for the updated anomaly.
    let updated_hyperbolic_anomaly = solve_hyperbolic_kepler_equation(
        target_mean_anomaly,
        params.e0,
        params.solver_type.params.convergency,
        params.solver_type.params.max_iter_prelim_kepuni,
    );

    // Step 5: convert the anomaly difference into the universal anomaly psi.
    (updated_hyperbolic_anomaly - initial_hyperbolic_anomaly) / params.alpha.sqrt()
}

/// Compute the hyperbolic eccentric anomaly `F0` at the reference epoch from
/// orbital geometry, i.e. from `cosh(F0) = (1 - r0/a0) / e0`. The sign is
/// corrected according to the direction of radial motion (`sig0`).
fn initial_hyperbolic_anomaly_from_geometry(
    radial_distance: f64,
    semi_major_axis: f64,
    eccentricity: f64,
    radial_velocity_proxy: f64,
) -> f64 {
    let hyperbolic_cosine_of_anomaly = (1.0 - radial_distance / semi_major_axis) / eccentricity;

    let mut hyperbolic_anomaly = if hyperbolic_cosine_of_anomaly > 1.0 {
        // Inverse hyperbolic cosine: acosh(x) = ln(x + sqrt(x^2 - 1)).
        (hyperbolic_cosine_of_anomaly + (hyperbolic_cosine_of_anomaly.powi(2) - 1.0).sqrt()).ln()
    } else {
        0.0 // limit case: object very close to pericenter
    };

    if radial_velocity_proxy < 0.0 {
        hyperbolic_anomaly = -hyperbolic_anomaly;
    }

    hyperbolic_anomaly
}

/// Solve the hyperbolic Kepler equation `mean_anomaly = e*sinh(F) - F` for
/// the hyperbolic anomaly `F`, starting from `F = 0`, using up to `max_iter`
/// damped Newton-Raphson iterations. Large `|F|` updates are halved instead
/// of taking a full Newton step, in order to avoid divergence.
///
/// The iteration stops as soon as an update changes `F` by less than
/// `1e3 × convergence_threshold`.
fn solve_hyperbolic_kepler_equation(
    target_mean_anomaly: f64,
    eccentricity: f64,
    convergence_threshold: f64,
    max_iter: usize,
) -> f64 {
    let mut hyperbolic_anomaly: f64 = 0.0;

    for _ in 0..max_iter {
        let previous_anomaly = hyperbolic_anomaly;
        if hyperbolic_anomaly.abs() < 15.0 {
            // Newton-Raphson update.
            let residual =
                eccentricity * hyperbolic_anomaly.sinh() - hyperbolic_anomaly - target_mean_anomaly;
            let residual_derivative = eccentricity * hyperbolic_anomaly.cosh() - 1.0;
            let newton_step = -residual / residual_derivative;
            let candidate_anomaly = hyperbolic_anomaly + newton_step;
            // If the update would cross zero, dampen the step to avoid divergence.
            hyperbolic_anomaly = if hyperbolic_anomaly * candidate_anomaly < 0.0 {
                hyperbolic_anomaly / 2.0
            } else {
                candidate_anomaly
            };
        } else {
            // For very large |F|, reduce it progressively.
            hyperbolic_anomaly /= 2.0;
        }

        // Convergence check on the size of the update.
        if (hyperbolic_anomaly - previous_anomaly).abs() < convergence_threshold * 1e3 {
            break;
        }
    }

    hyperbolic_anomaly
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOLERANCE: f64 = 100.0 * f64::EPSILON;

    fn kepler_residual(anomaly: f64, mean_anomaly: f64, eccentricity: f64) -> f64 {
        eccentricity * anomaly.sinh() - anomaly - mean_anomaly
    }

    #[test]
    fn converges_on_typical_cases() {
        for &(mean_anomaly, eccentricity) in &[
            (0.1, 1.5),
            (-0.4, 2.0),
            (3.0, 1.2),
            (-12.0, 3.5),
            (0.05, 1.05),
        ] {
            let anomaly =
                solve_hyperbolic_kepler_equation(mean_anomaly, eccentricity, TOLERANCE, 50);
            let residual = kepler_residual(anomaly, mean_anomaly, eccentricity);
            assert!(
                residual.abs() < 1e-9 * (1.0 + mean_anomaly.abs()),
                "M={mean_anomaly}, e={eccentricity}: residual {residual}"
            );
        }
    }

    #[test]
    fn zero_mean_anomaly_gives_zero_anomaly() {
        assert_eq!(
            solve_hyperbolic_kepler_equation(0.0, 1.7, TOLERANCE, 20),
            0.0
        );
    }

    #[test]
    fn extra_iterations_do_not_change_a_converged_result() {
        // Once converged, the loop must stop: allowing more iterations
        // returns the same value bit for bit.
        let (mean_anomaly, eccentricity) = (0.8, 1.6);
        let with_twenty =
            solve_hyperbolic_kepler_equation(mean_anomaly, eccentricity, TOLERANCE, 20);
        let with_hundred =
            solve_hyperbolic_kepler_equation(mean_anomaly, eccentricity, TOLERANCE, 100);
        assert_eq!(with_twenty.to_bits(), with_hundred.to_bits());
    }

    #[test]
    fn anomaly_is_odd_in_mean_anomaly() {
        let positive = solve_hyperbolic_kepler_equation(1.3, 2.2, TOLERANCE, 50);
        let negative = solve_hyperbolic_kepler_equation(-1.3, 2.2, TOLERANCE, 50);
        assert!((positive + negative).abs() < 1e-12);
    }
}
