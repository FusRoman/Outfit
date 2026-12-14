//! Data of one observation triplet, independent of any IOD method.

use nalgebra::{Matrix3, Vector3};
use photom::{Radians, MJDTT};

/// Three astrometric observations of the same object, with the observer's
/// heliocentric position at each epoch.
///
/// This is the input shared by every triplet-based IOD method (Gauss today).
/// It holds data only; build one with [`ObsTriplet::new`] to run a method on
/// observations that do not come from an
/// [`ObsDataset`](photom::observation_dataset::ObsDataset).
///
/// Index `i` of `ra`, `dec` and `time`, and column `i` of
/// `observer_helio_position`, all describe the same observation. Observations
/// are expected in increasing time order.
///
/// Fields
/// -----------------
/// * `idx_obs` – Indices of the three observations in the trajectory they were
///   taken from (used to locate the RMS evaluation window and the astrometric
///   uncertainties).
/// * `ra`, `dec` – Right ascension and declination `[rad]`, equatorial mean
///   J2000 (ICRS-aligned).
/// * `time` – Observation epochs, MJD in the TT scale.
/// * `observer_helio_position` – Heliocentric observer positions `[AU]`,
///   equatorial mean J2000, one column per observation.
///
/// See also
/// ------------
/// * [`generate_triplets`](crate::initial_orbit_determination::common::triplets::generate_triplets) –
///   Builds the best-ranked triplets of a trajectory.
/// * [`ObsTriplet::realizations_iter`] – Monte Carlo noisy copies of a triplet.
#[derive(Debug, PartialEq, Clone)]
pub struct ObsTriplet {
    pub idx_obs: Vector3<usize>,
    pub ra: Vector3<Radians>,
    pub dec: Vector3<Radians>,
    pub time: Vector3<MJDTT>,
    pub observer_helio_position: Matrix3<f64>,
}

impl ObsTriplet {
    /// Build a triplet from raw values.
    ///
    /// Arguments
    /// -----------------
    /// * `idx_obs` – Indices of the three observations in their trajectory.
    /// * `ra`, `dec` – Right ascension and declination `[rad]`.
    /// * `time` – Epochs, MJD (TT).
    /// * `observer_helio_position` – Heliocentric observer positions `[AU]`,
    ///   one column per observation.
    ///
    /// Return
    /// ----------
    /// * The [`ObsTriplet`] holding these values, unchanged.
    pub fn new(
        idx_obs: Vector3<usize>,
        ra: Vector3<Radians>,
        dec: Vector3<Radians>,
        time: Vector3<MJDTT>,
        observer_helio_position: Matrix3<f64>,
    ) -> Self {
        Self {
            idx_obs,
            ra,
            dec,
            time,
            observer_helio_position,
        }
    }
}
