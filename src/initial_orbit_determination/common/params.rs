//! Parameter sections shared by the IOD methods.
//!
//! Each section groups the settings of one stage of the IOD pipeline. A
//! method's parameter type (for example
//! [`GaussParams`](crate::initial_orbit_determination::gauss::GaussParams))
//! composes the sections it uses and adds its own solver settings.
//!
//! | Section | Stage |
//! |---|---|
//! | [`DatasetPreparation`] | Error model and batch RMS correction of the dataset |
//! | [`TripletSelection`] | Choice of the observation triplets |
//! | [`MonteCarlo`] | Noisy copies of each triplet |
//! | [`RmsWindow`] | Observations used to score a candidate orbit |
//! | [`OrbitFilter`] | Physical plausibility of a candidate orbit |
//!
//! Every section has a `validate` method returning
//! [`OutfitError::InvalidIODParameter`] on the first invalid value.

use std::cmp::Ordering::{Equal, Greater, Less};
use std::fmt;

use crate::outfit_errors::OutfitError;

/// `x > 0`; `NaN` is rejected.
#[inline]
pub(crate) fn gt0(x: f64) -> bool {
    x.partial_cmp(&0.0) == Some(Greater)
}

/// `x ≥ 0`; `NaN` is rejected.
#[inline]
pub(crate) fn ge0(x: f64) -> bool {
    matches!(x.partial_cmp(&0.0), Some(Greater) | Some(Equal))
}

/// `a ≤ b`; `NaN` is rejected.
#[inline]
pub(crate) fn le(a: f64, b: f64) -> bool {
    matches!(a.partial_cmp(&b), Some(Less) | Some(Equal))
}

/// Shorthand for an [`OutfitError::InvalidIODParameter`] error.
pub(crate) fn invalid(message: &str) -> OutfitError {
    OutfitError::InvalidIODParameter(message.into())
}

/// Width of the `name = value` column in the alternate (`{:#}`) display.
const PARAM_COL: usize = 50;

/// Write one `name = value   # comment` line of the alternate display.
pub(crate) fn write_param_line(
    f: &mut fmt::Formatter<'_>,
    name_value: String,
    comment: &str,
) -> fmt::Result {
    let pad = if name_value.len() < PARAM_COL {
        " ".repeat(PARAM_COL - name_value.len())
    } else {
        " ".to_string()
    };
    writeln!(f, "  {name_value}{pad}# {comment}")
}

// ─────────────────────────────────────────────────────────────────────────────
// Dataset preparation
// ─────────────────────────────────────────────────────────────────────────────

/// Preparation of the dataset before any fit.
///
/// Fields
/// -----------------
/// * `gap_max` – Largest time gap `[day]` between two observations of the same
///   night batch, used by the batch RMS correction of the astrometric
///   uncertainties. Default: `8 h` (`8/24` day).
#[derive(Debug, Clone, PartialEq)]
pub struct DatasetPreparation {
    pub gap_max: f64,
}

impl Default for DatasetPreparation {
    fn default() -> Self {
        Self {
            gap_max: 8.0 / 24.0,
        }
    }
}

impl DatasetPreparation {
    /// Check the section. Always valid today; kept for symmetry with the
    /// other sections.
    pub fn validate(&self) -> Result<(), OutfitError> {
        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Triplet selection
// ─────────────────────────────────────────────────────────────────────────────

/// Choice of the observation triplets of a trajectory.
///
/// Every triplet `(i, j, k)` with a span `t_k − t_i` in
/// `[dt_min, dt_max_triplet]` is scored by how close its two gaps are to
/// `optimal_interval_time`; the `max_triplets` best are kept, best first.
///
/// Fields
/// -----------------
/// * `dt_min` – Shortest triplet span `[day]`. Default: `0.03` (~43 min).
/// * `dt_max_triplet` – Longest triplet span `[day]`. Default: `150`.
/// * `optimal_interval_time` – Target gap `[day]` between consecutive
///   observations of a triplet. Default: `20`.
/// * `max_obs_for_triplets` – Above this number of observations, the
///   trajectory is downsampled uniformly (first and last kept) before the
///   triplets are enumerated. Default: `100`.
/// * `max_triplets` – Number of triplets kept. Default: `10`.
///
/// Validation
/// -----------------
/// * `dt_min ≥ 0`, `dt_max_triplet ≥ 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct TripletSelection {
    pub dt_min: f64,
    pub dt_max_triplet: f64,
    pub optimal_interval_time: f64,
    pub max_obs_for_triplets: usize,
    pub max_triplets: u32,
}

impl Default for TripletSelection {
    fn default() -> Self {
        Self {
            dt_min: 0.03,
            dt_max_triplet: 150.0,
            optimal_interval_time: 20.0,
            max_obs_for_triplets: 100,
            max_triplets: 10,
        }
    }
}

impl TripletSelection {
    /// Check the section (see the type documentation for the rules).
    pub fn validate(&self) -> Result<(), OutfitError> {
        if !ge0(self.dt_min) || !ge0(self.dt_max_triplet) {
            return Err(invalid("time parameters must be non-negative"));
        }
        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Monte Carlo
// ─────────────────────────────────────────────────────────────────────────────

/// Noisy copies of each triplet.
///
/// Each triplet is solved once as measured, then `n_noise_realizations` more
/// times with Gaussian noise added to RA/DEC (see
/// [`ObsTriplet::realizations_iter`](crate::initial_orbit_determination::common::triplets::ObsTriplet::realizations_iter)).
///
/// The measured triplets are all tried first. If the best of them already
/// scores an RMS below `skip_noise_below_rms`, the noisy copies are skipped:
/// most trajectories get a good orbit without noise, and the noise only
/// helps the difficult ones.
///
/// Fields
/// -----------------
/// * `n_noise_realizations` – Number of noisy copies per triplet. More copies
///   make the search more robust and slower. Default: `20`.
/// * `noise_scale` – Factor applied to the astrometric uncertainties when
///   drawing the noise (`1.0` = nominal). Default: `1.0`.
/// * `skip_noise_below_rms` – Normalized RMS (see
///   [`score_orbit`](crate::initial_orbit_determination::common::scoring::score_orbit))
///   below which the best measured-triplet orbit is kept without trying the
///   noisy copies. `0` always tries them. Default: `1.0`.
///
/// Validation
/// -----------------
/// * `noise_scale ≥ 0`.
/// * `skip_noise_below_rms ≥ 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct MonteCarlo {
    pub n_noise_realizations: usize,
    pub noise_scale: f64,
    pub skip_noise_below_rms: f64,
}

impl Default for MonteCarlo {
    fn default() -> Self {
        Self {
            n_noise_realizations: 20,
            noise_scale: 1.0,
            skip_noise_below_rms: 1.0,
        }
    }
}

impl MonteCarlo {
    /// Check the section (see the type documentation for the rules).
    pub fn validate(&self) -> Result<(), OutfitError> {
        if !ge0(self.noise_scale) {
            return Err(invalid("noise_scale must be non-negative"));
        }
        if !ge0(self.skip_noise_below_rms) {
            return Err(invalid("skip_noise_below_rms must be non-negative"));
        }
        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// RMS window
// ─────────────────────────────────────────────────────────────────────────────

/// Observations used to score a candidate orbit.
///
/// A candidate is scored by its RMS residual over the observations within
/// `dt` days before the first and after the last observation of its triplet:
///
/// ```text
/// dt = extf × (t_last − t_first of the triplet)   if extf ≥ 0
/// dt = 10 × (span of the whole trajectory)         if extf < 0
/// dt = max(dt, dtmax)                              if dtmax ≥ 0
/// ```
///
/// Fields
/// -----------------
/// * `extf` – Window width as a multiple of the triplet span; negative values
///   select the whole trajectory. Default: `-1.0`.
/// * `dtmax` – Smallest window `[day]`. Default: `30`.
///
/// Validation
/// -----------------
/// * `dtmax ≥ 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct RmsWindow {
    pub extf: f64,
    pub dtmax: f64,
}

impl Default for RmsWindow {
    fn default() -> Self {
        Self {
            extf: -1.0,
            dtmax: 30.0,
        }
    }
}

impl RmsWindow {
    /// Check the section (see the type documentation for the rules).
    pub fn validate(&self) -> Result<(), OutfitError> {
        if !ge0(self.dtmax) {
            return Err(invalid("time parameters must be non-negative"));
        }
        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Orbit filter
// ─────────────────────────────────────────────────────────────────────────────

/// Physical plausibility of a candidate orbit.
///
/// Fields
/// -----------------
/// * `max_ecc` – Largest eccentricity accepted. Default: `5.0`.
/// * `max_perihelion_au` – Largest perihelion distance `[AU]` accepted.
///   Default: `1000`.
///
/// Validation
/// -----------------
/// * `max_ecc ≥ 0`, `max_perihelion_au > 0`.
#[derive(Debug, Clone, PartialEq)]
pub struct OrbitFilter {
    pub max_ecc: f64,
    pub max_perihelion_au: f64,
}

impl Default for OrbitFilter {
    fn default() -> Self {
        Self {
            max_ecc: 5.0,
            max_perihelion_au: 1.0e3,
        }
    }
}

impl OrbitFilter {
    /// Check the section (see the type documentation for the rules).
    pub fn validate(&self) -> Result<(), OutfitError> {
        if !ge0(self.max_ecc) {
            return Err(invalid("max_ecc must be >= 0"));
        }
        if !gt0(self.max_perihelion_au) {
            return Err(invalid("max_perihelion_au must be > 0"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_valid() {
        assert!(DatasetPreparation::default().validate().is_ok());
        assert!(TripletSelection::default().validate().is_ok());
        assert!(MonteCarlo::default().validate().is_ok());
        assert!(RmsWindow::default().validate().is_ok());
        assert!(OrbitFilter::default().validate().is_ok());
    }

    #[test]
    fn nan_is_rejected() {
        let mc = MonteCarlo {
            noise_scale: f64::NAN,
            ..MonteCarlo::default()
        };
        assert!(mc.validate().is_err());

        let filter = OrbitFilter {
            max_perihelion_au: f64::NAN,
            ..OrbitFilter::default()
        };
        assert!(filter.validate().is_err());
    }

    #[test]
    fn negative_times_are_rejected() {
        let triplets = TripletSelection {
            dt_min: -1.0,
            ..TripletSelection::default()
        };
        assert!(triplets.validate().is_err());

        let window = RmsWindow {
            dtmax: -1.0,
            ..RmsWindow::default()
        };
        assert!(window.validate().is_err());
    }
}
