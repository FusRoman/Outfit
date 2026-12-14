//! Building blocks shared by the IOD methods.
//!
//! * [`params`] – Settings of the shared pipeline stages.
//! * [`triplets`] – The [`ObsTriplet`](triplets::ObsTriplet) type and the
//!   selection of the best triplets of a trajectory.
//! * [`noise`] – Monte Carlo noisy copies of a triplet.
//! * [`scoring`] – RMS score of a candidate orbit.
//! * [`triplet_driver`] – The best-orbit search of the triplet-based methods.

pub mod noise;
pub mod params;
pub mod scoring;
pub mod triplet_driver;
pub mod triplets;
