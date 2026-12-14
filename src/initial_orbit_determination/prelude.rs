//! Everything needed to run or build an IOD pipeline, in one import:
//!
//! ```rust
//! use outfit::initial_orbit_determination::prelude::*;
//! ```
//!
//! * One-call API: [`FitIOD`], [`Gauss`].
//! * Pipeline API: [`PreparedDataset`], [`IODContext`], [`IODMethod`].
//! * Building blocks: [`ObsTriplet`], [`generate_triplets`], [`score_orbit`],
//!   [`TripletIODMethod`], [`estimate_best_orbit_over_triplets`], and the
//!   parameter sections.

pub use crate::initial_orbit_determination::{
    api::FitIOD,
    common::{
        params::{DatasetPreparation, MonteCarlo, OrbitFilter, RmsWindow, TripletSelection},
        scoring::{extract_errors, score_orbit, select_rms_interval},
        triplet_driver::{estimate_best_orbit_over_triplets, TripletIODMethod},
        triplets::{generate_triplets, ObsTriplet},
    },
    gauss::{Gauss, GaussBuilder, GaussObs, GaussParams, GaussResult, GaussSolverParams},
    method::{IODContext, IODMethod},
    prepared::PreparedDataset,
};
