use approx::abs_diff_eq;
use hifitime::ut1::Ut1Provider;
use outfit::{orbit_type::uncertainty::OrbitalCovariance, JPLEphem, OrbitalElements};

/// Ephemeris source string for the planetary backend [`JPLEphem::new`] picks
/// at compile time.
///
/// `JPLEphem::new` builds the ANISE backend whenever `ephem-anise` is
/// enabled — even if `ephem-builtin` is also on — and only falls back to the
/// in-house reader otherwise. ANISE reads NAIF SPK kernels only, so the
/// source token must match that same precedence: `"naif:DE440"` whenever
/// `ephem-anise` is enabled, `"horizon:DE440"` (the in-house legacy DE
/// reader) otherwise.
///
/// # Returns
///
/// `"naif:DE440"` with `ephem-anise` enabled, otherwise `"horizon:DE440"`.
#[allow(dead_code)]
pub fn ephem_spec() -> &'static str {
    if cfg!(feature = "ephem-anise") {
        "naif:DE440"
    } else {
        "horizon:DE440"
    }
}

/// Load the DE440 planetary ephemeris for the active backend.
///
/// # Returns
///
/// A ready-to-query [`JPLEphem`] for the backend selected at compile time.
///
/// # Panics
///
/// Panics if the ephemeris file cannot be resolved, downloaded, or parsed.
#[allow(dead_code)]
pub fn load_ephem() -> JPLEphem {
    ephem_spec()
        .try_into()
        .expect("failed to load the DE440 ephemeris for the active backend")
}

#[allow(dead_code)]
pub fn approx_equal(current: &OrbitalElements, other: &OrbitalElements, tol: f64) -> bool {
    match (current, other) {
        (
            OrbitalElements::Keplerian {
                elements: ke1,
                uncertainty: unc1,
                covariance: cov1,
            },
            OrbitalElements::Keplerian {
                elements: ke2,
                uncertainty: unc2,
                covariance: cov2,
            },
        ) => {
            let elements_eq = abs_diff_eq!(ke1.semi_major_axis, ke2.semi_major_axis, epsilon = tol)
                && abs_diff_eq!(ke1.eccentricity, ke2.eccentricity, epsilon = tol)
                && abs_diff_eq!(ke1.inclination, ke2.inclination, epsilon = tol)
                && abs_diff_eq!(
                    ke1.ascending_node_longitude,
                    ke2.ascending_node_longitude,
                    epsilon = tol
                )
                && abs_diff_eq!(
                    ke1.periapsis_argument,
                    ke2.periapsis_argument,
                    epsilon = tol
                )
                && abs_diff_eq!(ke1.mean_anomaly, ke2.mean_anomaly, epsilon = tol);

            let uncertainty_eq = match (unc1, unc2) {
                (None, None) => true,
                (Some(u1), Some(u2)) => {
                    abs_diff_eq!(u1.semi_major_axis, u2.semi_major_axis, epsilon = tol)
                        && abs_diff_eq!(u1.eccentricity, u2.eccentricity, epsilon = tol)
                        && abs_diff_eq!(u1.inclination, u2.inclination, epsilon = tol)
                        && abs_diff_eq!(
                            u1.ascending_node_longitude,
                            u2.ascending_node_longitude,
                            epsilon = tol
                        )
                        && abs_diff_eq!(u1.periapsis_argument, u2.periapsis_argument, epsilon = tol)
                        && abs_diff_eq!(u1.mean_anomaly, u2.mean_anomaly, epsilon = tol)
                }
                _ => false,
            };

            let covariance_eq = approx_equal_covariance(cov1, cov2, tol);

            elements_eq && uncertainty_eq && covariance_eq
        }

        (
            OrbitalElements::Equinoctial {
                elements: ee1,
                uncertainty: unc1,
                covariance: cov1,
            },
            OrbitalElements::Equinoctial {
                elements: ee2,
                uncertainty: unc2,
                covariance: cov2,
            },
        ) => {
            let elements_eq = abs_diff_eq!(ee1.semi_major_axis, ee2.semi_major_axis, epsilon = tol)
                && abs_diff_eq!(
                    ee1.eccentricity_sin_lon,
                    ee2.eccentricity_sin_lon,
                    epsilon = tol
                )
                && abs_diff_eq!(
                    ee1.eccentricity_cos_lon,
                    ee2.eccentricity_cos_lon,
                    epsilon = tol
                )
                && abs_diff_eq!(
                    ee1.tan_half_incl_sin_node,
                    ee2.tan_half_incl_sin_node,
                    epsilon = tol
                )
                && abs_diff_eq!(
                    ee1.tan_half_incl_cos_node,
                    ee2.tan_half_incl_cos_node,
                    epsilon = tol
                )
                && abs_diff_eq!(ee1.mean_longitude, ee2.mean_longitude, epsilon = tol);

            let uncertainty_eq = match (unc1, unc2) {
                (None, None) => true,
                (Some(u1), Some(u2)) => {
                    abs_diff_eq!(u1.semi_major_axis, u2.semi_major_axis, epsilon = tol)
                        && abs_diff_eq!(
                            u1.eccentricity_sin_lon,
                            u2.eccentricity_sin_lon,
                            epsilon = tol
                        )
                        && abs_diff_eq!(
                            u1.eccentricity_cos_lon,
                            u2.eccentricity_cos_lon,
                            epsilon = tol
                        )
                        && abs_diff_eq!(
                            u1.tan_half_incl_sin_node,
                            u2.tan_half_incl_sin_node,
                            epsilon = tol
                        )
                        && abs_diff_eq!(
                            u1.tan_half_incl_cos_node,
                            u2.tan_half_incl_cos_node,
                            epsilon = tol
                        )
                        && abs_diff_eq!(u1.mean_longitude, u2.mean_longitude, epsilon = tol)
                }
                _ => false,
            };

            let covariance_eq = approx_equal_covariance(cov1, cov2, tol);

            elements_eq && uncertainty_eq && covariance_eq
        }

        (
            OrbitalElements::Cometary {
                elements: ce1,
                uncertainty: unc1,
                covariance: cov1,
            },
            OrbitalElements::Cometary {
                elements: ce2,
                uncertainty: unc2,
                covariance: cov2,
            },
        ) => {
            let elements_eq = abs_diff_eq!(
                ce1.perihelion_distance,
                ce2.perihelion_distance,
                epsilon = tol
            ) && abs_diff_eq!(ce1.eccentricity, ce2.eccentricity, epsilon = tol)
                && abs_diff_eq!(ce1.inclination, ce2.inclination, epsilon = tol)
                && abs_diff_eq!(
                    ce1.ascending_node_longitude,
                    ce2.ascending_node_longitude,
                    epsilon = tol
                )
                && abs_diff_eq!(
                    ce1.periapsis_argument,
                    ce2.periapsis_argument,
                    epsilon = tol
                )
                && abs_diff_eq!(ce1.true_anomaly, ce2.true_anomaly, epsilon = tol);

            let uncertainty_eq = match (unc1, unc2) {
                (None, None) => true,
                (Some(u1), Some(u2)) => {
                    abs_diff_eq!(
                        u1.perihelion_distance,
                        u2.perihelion_distance,
                        epsilon = tol
                    ) && abs_diff_eq!(u1.eccentricity, u2.eccentricity, epsilon = tol)
                        && abs_diff_eq!(u1.inclination, u2.inclination, epsilon = tol)
                        && abs_diff_eq!(
                            u1.ascending_node_longitude,
                            u2.ascending_node_longitude,
                            epsilon = tol
                        )
                        && abs_diff_eq!(u1.periapsis_argument, u2.periapsis_argument, epsilon = tol)
                        && abs_diff_eq!(u1.true_anomaly, u2.true_anomaly, epsilon = tol)
                }
                _ => false,
            };

            let covariance_eq = approx_equal_covariance(cov1, cov2, tol);

            elements_eq && uncertainty_eq && covariance_eq
        }

        _ => false,
    }
}

/// Assert that a fitted equinoctial orbit reproduces an oracle within a
/// fraction of the oracle's own 1-σ uncertainty.
///
/// A fixed absolute tolerance treats every element alike, whereas the
/// sensitivity of a least-squares fit to last-bit floating-point differences
/// (`libm`, FMA, CPU) scales with how weakly the data constrain each
/// direction: a short, poorly constrained arc drifts more than a long one.
/// Scaling every check by the oracle's 1-σ keeps the test hardware
/// independent while staying strict where the orbit is well determined.
///
/// The reference epoch of a fit is that of the Gauss orbit it starts from,
/// the light-time corrected epoch of the central observation of the chosen
/// triplet. A change in the triplet choice moves that epoch, and the mean
/// longitude with it, while the fitted orbit stays the same. The fitted orbit
/// is therefore first carried to the oracle's epoch by two-body motion
/// ([`shift_to_epoch`]), and the epoch itself is checked separately, so a
/// moved epoch is reported as such and not as a drift of the mean longitude.
/// This is exact for a two-body fit only.
///
/// Checks, with `σ_i` the oracle's 1-σ uncertainty on element `i`:
///
/// * reference epoch: `|Δt| ≤` [`EPOCH_TOL_DAYS`];
/// * elements, at the oracle's epoch: `|Δx_i| ≤ sigma_fraction · σ_i`;
/// * uncertainties: `|Δσ_i| ≤ cov_fraction · σ_i`;
/// * covariance: `|ΔC_ij| ≤ cov_fraction · σ_i · σ_j`, i.e. a bound on the
///   change of the correlation-normalised matrix, which stays meaningful for
///   off-diagonal entries close to zero.
///
/// # Panics
///
/// Panics if either orbit is not equinoctial, if the oracle lacks an
/// uncertainty, if exactly one side has a covariance, or if any bound is
/// exceeded. The message names the worst element and covariance entry with
/// their deviation in units of σ, so a CI failure reports the margin needed.
#[allow(dead_code)]
#[track_caller]
pub fn assert_equinoctial_within_sigma(
    label: &str,
    expected: &OrbitalElements,
    actual: &OrbitalElements,
    sigma_fraction: f64,
    cov_fraction: f64,
) {
    const NAMES: [&str; 6] = [
        "semi_major_axis",
        "eccentricity_sin_lon",
        "eccentricity_cos_lon",
        "tan_half_incl_sin_node",
        "tan_half_incl_cos_node",
        "mean_longitude",
    ];

    let (
        OrbitalElements::Equinoctial {
            elements: e_exp,
            uncertainty: u_exp,
            covariance: c_exp,
        },
        OrbitalElements::Equinoctial {
            elements: e_act,
            uncertainty: u_act,
            covariance: c_act,
        },
    ) = (expected, actual)
    else {
        panic!("{label}: expected two equinoctial orbits, got {expected:?} and {actual:?}");
    };

    let u_exp = u_exp
        .as_ref()
        .unwrap_or_else(|| panic!("{label}: the oracle has no uncertainty to scale by"));
    let sigma = [
        u_exp.semi_major_axis,
        u_exp.eccentricity_sin_lon,
        u_exp.eccentricity_cos_lon,
        u_exp.tan_half_incl_sin_node,
        u_exp.tan_half_incl_cos_node,
        u_exp.mean_longitude,
    ];
    let x_exp = [
        e_exp.semi_major_axis,
        e_exp.eccentricity_sin_lon,
        e_exp.eccentricity_cos_lon,
        e_exp.tan_half_incl_sin_node,
        e_exp.tan_half_incl_cos_node,
        e_exp.mean_longitude,
    ];
    let mut failures = Vec::new();

    // Reference epoch, then the fitted orbit carried to the oracle's epoch.
    let epoch_shift = e_exp.reference_epoch - e_act.reference_epoch;
    if exceeds(epoch_shift.abs(), EPOCH_TOL_DAYS) {
        failures.push(format!(
            "reference epoch moved by {epoch_shift:.6e} d (bound {EPOCH_TOL_DAYS:.1e} d): \
             expected {}, got {} (a different central observation of the Gauss triplet; \
             the elements below are compared at the oracle's epoch)",
            e_exp.reference_epoch, e_act.reference_epoch
        ));
    }
    let (x_act, u_act, c_act) = shift_to_epoch(e_act, u_act, c_act, epoch_shift);
    let (u_act, c_act) = (&u_act, &c_act);

    // Elements, in units of σ; the mean longitude difference is taken modulo 2π.
    let (worst_el, worst_el_dev) = worst_deviation((0..6).map(|i| {
        let diff = x_act[i] - x_exp[i];
        let diff = if i == 5 {
            (diff + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI
        } else {
            diff
        };
        (i, diff.abs() / sigma[i])
    }));
    if exceeds(worst_el_dev, sigma_fraction) {
        failures.push(format!(
            "element `{}` deviates by {worst_el_dev:.3e} σ (bound {sigma_fraction:.1e} σ): \
             expected {}, got {}",
            NAMES[worst_el], x_exp[worst_el], x_act[worst_el]
        ));
    }

    // Uncertainties, in units of σ.
    match u_act {
        Some(u) => {
            let s_act = [
                u.semi_major_axis,
                u.eccentricity_sin_lon,
                u.eccentricity_cos_lon,
                u.tan_half_incl_sin_node,
                u.tan_half_incl_cos_node,
                u.mean_longitude,
            ];
            let (worst, dev) =
                worst_deviation((0..6).map(|i| (i, (s_act[i] - sigma[i]).abs() / sigma[i])));
            if exceeds(dev, cov_fraction) {
                failures.push(format!(
                    "uncertainty on `{}` deviates by {dev:.3e} σ (bound {cov_fraction:.1e} σ): \
                     expected {}, got {}",
                    NAMES[worst], sigma[worst], s_act[worst]
                ));
            }
        }
        None => failures.push("the fitted orbit has no uncertainty".to_string()),
    }

    // Covariance, normalised by σ_i·σ_j.
    match (c_exp, c_act) {
        (None, None) => {}
        (Some(c_exp), Some(c_act)) => {
            let ((i, j), dev) = worst_deviation((0..6).flat_map(|i| {
                (0..6).map(move |j| {
                    let dev =
                        (c_act.matrix[(i, j)] - c_exp.matrix[(i, j)]).abs() / (sigma[i] * sigma[j]);
                    ((i, j), dev)
                })
            }));
            if exceeds(dev, cov_fraction) {
                failures.push(format!(
                    "covariance entry ({}, {}) deviates by {dev:.3e} σ_i·σ_j (bound \
                     {cov_fraction:.1e}): expected {}, got {}",
                    NAMES[i],
                    NAMES[j],
                    c_exp.matrix[(i, j)],
                    c_act.matrix[(i, j)]
                ));
            }
        }
        (Some(_), None) => failures.push("the fitted orbit has no covariance".to_string()),
        (None, Some(_)) => failures.push("the oracle has no covariance".to_string()),
    }

    assert!(
        failures.is_empty(),
        "{label}: fitted orbit differs from the oracle:\n  - {}",
        failures.join("\n  - ")
    );
}

/// Bound on the change of the reference epoch in
/// [`assert_equinoctial_within_sigma`], in days (about 1 ms): far above the
/// rounding of a light-time corrected epoch, far below the minutes between
/// two observations of a night.
#[allow(dead_code)]
pub const EPOCH_TOL_DAYS: f64 = 1e-8;

/// Carry a two-body equinoctial orbit, its uncertainty and its covariance
/// forward by `dt` days.
///
/// Only the mean longitude moves, by $n\,\Delta t$ with
/// $n = k / a^{3/2}$. The covariance becomes $\Phi C \Phi^T$, where $\Phi$ is
/// the identity except $\partial\lambda / \partial a = -\tfrac{3}{2}\,(n / a)\,\Delta t$;
/// the uncertainties are the square roots of its diagonal. Without a
/// covariance, the uncertainties are kept as they are.
///
/// Return
/// ----------
/// * The elements in the order of [`assert_equinoctial_within_sigma`], the
///   uncertainty and the covariance at the new epoch.
#[allow(dead_code)]
fn shift_to_epoch(
    elements: &outfit::orbit_type::equinoctial_element::EquinoctialElements,
    uncertainty: &Option<outfit::orbit_type::uncertainty::EquinoctialUncertainty>,
    covariance: &Option<OrbitalCovariance>,
    dt: f64,
) -> (
    [f64; 6],
    Option<outfit::orbit_type::uncertainty::EquinoctialUncertainty>,
    Option<OrbitalCovariance>,
) {
    let a = elements.semi_major_axis;
    let mean_motion = outfit::constants::GAUSS_GRAV / a.powf(1.5);
    let shifted = [
        a,
        elements.eccentricity_sin_lon,
        elements.eccentricity_cos_lon,
        elements.tan_half_incl_sin_node,
        elements.tan_half_incl_cos_node,
        elements.mean_longitude + mean_motion * dt,
    ];

    let mut transition = nalgebra::Matrix6::<f64>::identity();
    transition[(5, 0)] = -1.5 * mean_motion / a * dt;
    let covariance = covariance.as_ref().map(|c| OrbitalCovariance {
        matrix: transition * c.matrix * transition.transpose(),
    });

    let uncertainty = match (uncertainty, &covariance) {
        (Some(u), Some(c)) => {
            let mut u = u.clone();
            u.mean_longitude = c.matrix[(5, 5)].sqrt();
            Some(u)
        }
        (u, _) => u.clone(),
    };
    (shifted, uncertainty, covariance)
}

/// `true` when `deviation` is above `bound` or is NaN (a NaN must fail).
#[allow(dead_code)]
fn exceeds(deviation: f64, bound: f64) -> bool {
    deviation.is_nan() || deviation > bound
}

/// Largest deviation of `items`, with its key; a NaN deviation wins so that it
/// is always reported instead of being skipped by `>` comparisons.
#[allow(dead_code)]
fn worst_deviation<K: Copy + Default>(items: impl Iterator<Item = (K, f64)>) -> (K, f64) {
    items.fold((K::default(), 0.0), |acc, cur| {
        if acc.1.is_nan() || !(cur.1.is_nan() || cur.1 > acc.1) {
            acc
        } else {
            cur
        }
    })
}

/// Compare two optional [`OrbitalCovariance`] matrices entry-wise within `tol`.
///
/// * `(None, None)` → `true`
/// * `(Some, Some)` → all 36 entries within `tol`
/// * mixed         → `false`
#[allow(dead_code)]
fn approx_equal_covariance(
    cov1: &Option<OrbitalCovariance>,
    cov2: &Option<OrbitalCovariance>,
    tol: f64,
) -> bool {
    match (cov1, cov2) {
        (None, None) => true,
        (Some(c1), Some(c2)) => c1
            .matrix
            .iter()
            .zip(c2.matrix.iter())
            .all(|(a, b)| abs_diff_eq!(a, b, epsilon = tol)),
        _ => false,
    }
}

/// Path to the frozen JPL EOP2 file used by every test.
///
/// JPL regenerates `latest_eop2.long` daily and revises past values, which
/// shifts golden results at the 1e-14 level. Tests load this snapshot
/// instead of downloading the live file.
#[allow(dead_code)]
pub const EOP_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/latest_eop2_2026-11-02.long"
);

/// Load the UT1 provider from the frozen EOP file [`EOP_FILE`].
///
/// # Panics
///
/// Panics if the EOP file cannot be read or parsed.
#[allow(dead_code)]
pub fn load_ut1() -> Ut1Provider {
    Ut1Provider::from_eop_file(EOP_FILE).expect("failed to load the frozen EOP file")
}
