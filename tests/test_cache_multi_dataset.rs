//! An [`OutfitCache`] fed by several datasets.
//!
//! The observations of one object are split over several [`ObsDataset`]s
//! (one per night, as a survey stream delivers them). A cache filled with
//! [`OutfitCache::insert_dataset`] must give every observation the same
//! observer state as a cache built on a single dataset holding them all, so
//! that Gauss IOD and the differential correction fitted on observations
//! taken from several datasets reproduce the single-dataset fit exactly.

mod common;

use std::sync::OnceLock;

use hifitime::ut1::Ut1Provider;
use outfit::{
    differential_correction_from_elements, initial_orbit_determination::IODContext, Gauss,
    IODMethod, JPLEphem, OutfitCache, OutfitError,
};
use photom::{
    observation_dataset::{
        observation::{Observation, ObservationInput},
        ObsDataset,
    },
    observer::{
        dataset::ObserverId,
        error_model::{ModelCorrection, ObsErrorModel},
        Observer,
    },
};
use proptest::prelude::*;
use rand::{rngs::StdRng, SeedableRng};

/// Ephemeris and UT1, loaded once for the whole file.
struct Context {
    jpl: JPLEphem,
    ut1: Ut1Provider,
}

fn context() -> &'static Context {
    static CONTEXT: OnceLock<Context> = OnceLock::new();
    CONTEXT.get_or_init(|| Context {
        jpl: common::load_ephem(),
        ut1: common::load_ut1(),
    })
}

/// The observations of 2015 AB (trajectory `K09R05F`), error model applied,
/// as inputs ready to be pushed into new datasets, sorted by time.
fn inputs_2015ab() -> &'static [ObservationInput] {
    static INPUTS: OnceLock<Vec<ObservationInput>> = OnceLock::new();
    INPUTS.get_or_init(|| {
        let (dataset, _) = ObsDataset::from_mpc_80_col_files(&["tests/data/2015AB.obs"]);
        let dataset = dataset
            .with_error_model(ObsErrorModel::FCCT14)
            .apply_model_errors();
        let mut inputs: Vec<ObservationInput> = dataset
            .iter_observations()
            .map(|o| {
                ObservationInput::new(
                    *o.id(),
                    *o.equ_coord(),
                    o.photometry().clone(),
                    o.mjd_tt(),
                    o.observer_id().copied(),
                )
            })
            .collect();
        inputs.sort_by(|a, b| a.mjd_tt.total_cmp(&b.mjd_tt));
        inputs
    })
}

/// A dataset holding `inputs`, in order. The uncertainties of `inputs` are
/// kept as they are; the error model is only needed by photom to resolve
/// MPC-coded observers.
fn dataset_of(inputs: &[ObservationInput]) -> ObsDataset {
    ObsDataset::empty()
        .with_error_model(ObsErrorModel::FCCT14)
        .push_observation(inputs.to_vec())
        .expect("distinct observation ids")
        .0
}

/// The datasets of `inputs` cut at `cuts` (increasing indices into `inputs`).
fn split(inputs: &[ObservationInput], cuts: &[usize]) -> Vec<ObsDataset> {
    let mut bounds = vec![0];
    bounds.extend_from_slice(cuts);
    bounds.push(inputs.len());
    bounds
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| dataset_of(&inputs[w[0]..w[1]]))
        .collect()
}

/// A cache filled with every dataset of `datasets`.
fn cache_of(datasets: &[ObsDataset], cache_velocity: bool) -> OutfitCache {
    let ctx = context();
    let mut cache = OutfitCache::new(cache_velocity);
    for dataset in datasets {
        cache
            .insert_dataset(dataset, &ctx.jpl, &ctx.ut1)
            .expect("dataset inserted");
    }
    cache
}

/// Every observation of `datasets`, sorted by time.
fn observations_of(datasets: &[ObsDataset]) -> Vec<&Observation> {
    let mut observations: Vec<&Observation> = datasets
        .iter()
        .flat_map(|d| d.iter_observations())
        .collect();
    observations.sort_by(|a, b| a.mjd_tt().total_cmp(&b.mjd_tt()));
    observations
}

#[test]
fn split_datasets_give_the_single_dataset_observer_states() {
    let inputs = inputs_2015ab();
    let whole = [dataset_of(inputs)];
    let parts = split(inputs, &[inputs.len() / 3, 2 * inputs.len() / 3]);
    assert_eq!(parts.len(), 3);

    let reference = cache_of(&whole, true);
    let cache = cache_of(&parts, true);
    assert_eq!(cache.len(), reference.len());

    for (o, r) in observations_of(&parts)
        .into_iter()
        .zip(observations_of(&whole))
    {
        assert_eq!(o.id(), r.id());
        assert_eq!(cache.centric(o).unwrap(), reference.centric(r).unwrap());
    }
}

#[test]
fn an_observer_epoch_is_computed_once() {
    let inputs = inputs_2015ab();
    let dataset = dataset_of(inputs);
    let ctx = context();

    let mut cache = OutfitCache::new(false);
    let added = cache.insert_dataset(&dataset, &ctx.jpl, &ctx.ut1).unwrap();
    let distinct: std::collections::HashSet<_> = inputs
        .iter()
        .map(|i| (i.observer, i.mjd_tt.to_bits()))
        .collect();
    assert_eq!(added, distinct.len());
    assert_eq!(cache.len(), distinct.len());

    // Inserting the same observations again, from another dataset, adds nothing.
    let again = dataset_of(inputs);
    assert_eq!(cache.insert_dataset(&again, &ctx.jpl, &ctx.ut1).unwrap(), 0);
    assert_eq!(cache.len(), distinct.len());
}

#[test]
fn a_dataset_not_inserted_is_reported() {
    let inputs = inputs_2015ab();
    let parts = split(inputs, &[inputs.len() / 2]);
    let cache = cache_of(&parts[..1], false);

    let missing = parts[1].iter_observations().next().unwrap();
    match cache.helio_position(missing) {
        Err(OutfitError::ObservationNotCached { mjd_tt, .. }) => {
            assert_eq!(mjd_tt, missing.mjd_tt())
        }
        other => panic!("expected ObservationNotCached, got {other:?}"),
    }
}

#[test]
fn retained_epochs_only_are_kept() {
    let inputs = inputs_2015ab();
    let dataset = [dataset_of(inputs)];
    let mut cache = cache_of(&dataset, false);
    let observations = observations_of(&dataset);
    let cut = observations[observations.len() / 2].mjd_tt();

    cache.retain_epochs(|t| t >= cut);

    for o in observations {
        assert_eq!(cache.helio_position(o).is_ok(), o.mjd_tt() >= cut);
    }
}

/// A dataset with one custom observer at `latitude` (radians) and one
/// observation of it.
fn custom_observer_dataset(latitude: f64, id: u64) -> ObsDataset {
    let observer = Observer::new(0.3, latitude, 100.0, None, None, None).unwrap();
    let (dataset, observer_id) = ObsDataset::empty()
        .with_error_model(ObsErrorModel::FCCT14)
        .push_observer(observer);
    let mut input = inputs_2015ab()[0].clone();
    input.id = id;
    input.observer = Some(observer_id);
    dataset.push_observation(vec![input]).unwrap().0
}

#[test]
fn two_datasets_defining_one_observer_differently_are_refused() {
    let ctx = context();
    let first = custom_observer_dataset(0.5, 1);
    let same = custom_observer_dataset(0.5, 2);
    let different = custom_observer_dataset(0.6, 3);

    let mut cache = OutfitCache::build(&first, &ctx.jpl, &ctx.ut1, false).unwrap();
    cache.insert_dataset(&same, &ctx.jpl, &ctx.ut1).unwrap();
    let before = cache.len();

    match cache.insert_dataset(&different, &ctx.jpl, &ctx.ut1) {
        Err(OutfitError::ConflictingObserver(id)) => assert_eq!(id, ObserverId::IntId(0)),
        other => panic!("expected ConflictingObserver, got {other:?}"),
    }
    assert_eq!(
        cache.len(),
        before,
        "a refused dataset leaves the cache unchanged"
    );
}

/// Gauss IOD followed by a differential correction from its orbit, on
/// observations that may come from several datasets.
fn gauss_then_correction(
    observations: &[&Observation],
    cache: &OutfitCache,
) -> (
    outfit::GaussResult,
    f64,
    outfit::DifferentialCorrectionOutput,
) {
    let ctx = context();
    let gauss = Gauss::default();
    let mut rng = StdRng::seed_from_u64(42);
    let (solution, rms) = gauss
        .estimate_best_orbit(observations, &IODContext::new(cache, &ctx.jpl), &mut rng)
        .expect("Gauss finds an orbit");
    let start = solution
        .get_orbit()
        .to_equinoctial()
        .unwrap()
        .as_equinoctial()
        .unwrap();
    let corrected = differential_correction_from_elements(
        observations,
        &start,
        cache,
        &ctx.jpl,
        &Default::default(),
    )
    .expect("the correction converges");
    (solution, rms, corrected)
}

#[test]
fn fits_on_several_datasets_reproduce_the_single_dataset_fit() {
    let inputs = inputs_2015ab();
    let whole = [dataset_of(inputs)];
    let parts = split(inputs, &[inputs.len() / 3, 2 * inputs.len() / 3]);

    let (gauss_ref, rms_ref, dc_ref) =
        gauss_then_correction(&observations_of(&whole), &cache_of(&whole, true));
    let (gauss, rms, dc) = gauss_then_correction(&observations_of(&parts), &cache_of(&parts, true));

    assert_eq!(rms, rms_ref);
    assert_eq!(gauss.get_orbit(), gauss_ref.get_orbit());
    assert_eq!(dc.elements, dc_ref.elements);
    assert_eq!(dc.normalised_rms, dc_ref.normalised_rms);
    assert_eq!(dc.status, dc_ref.status);
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    /// However the observations are split over datasets, and in whatever
    /// order the datasets are inserted, every observation gets the observer
    /// state of the single-dataset cache.
    #[test]
    fn any_split_gives_the_single_dataset_observer_states(
        cut_fractions in proptest::collection::vec(0.0f64..1.0, 0..6),
        reversed in any::<bool>(),
    ) {
        let inputs = inputs_2015ab();
        let mut cuts: Vec<usize> = cut_fractions
            .iter()
            .map(|f| (f * inputs.len() as f64) as usize)
            .collect();
        cuts.sort_unstable();
        cuts.dedup();

        let whole = [dataset_of(inputs)];
        let mut parts = split(inputs, &cuts);
        if reversed {
            parts.reverse();
        }

        let reference = cache_of(&whole, false);
        let cache = cache_of(&parts, false);
        prop_assert_eq!(cache.len(), reference.len());
        for o in observations_of(&parts) {
            let r = whole[0].get_observation(*o.id()).unwrap();
            prop_assert_eq!(cache.centric(o).unwrap(), reference.centric(r).unwrap());
        }
    }
}
