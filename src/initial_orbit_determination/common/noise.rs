//! Monte Carlo realizations of an observation triplet.
//!
//! A triplet is replayed several times with Gaussian noise added to its
//! right ascensions and declinations, scaled by the astrometric
//! uncertainties. Running the IOD solver on each copy explores the
//! neighbourhood of the measured triplet and makes the best-orbit search
//! robust to measurement errors.

use nalgebra::Vector3;
use rand::Rng;
use rand_distr::StandardNormal;

use crate::initial_orbit_determination::common::triplets::ObsTriplet;

impl ObsTriplet {
    /// Lazy sequence of noisy copies of this triplet.
    ///
    /// The iterator yields the **original triplet first**, then
    /// `n_realizations` copies where every RA/DEC value is perturbed
    /// independently:
    ///
    /// ```text
    /// x' = x + z · σ · noise_scale,   z ~ N(0, 1)
    /// ```
    ///
    /// For each copy, the three RA normals are drawn first, then the three DEC
    /// normals. Epochs, indices and observer positions are left unchanged.
    ///
    /// Being lazy, it lets the caller stop early without drawing the
    /// remaining copies.
    ///
    /// Arguments
    /// -----------------
    /// * `errors_ra`, `errors_dec` – 1-σ uncertainties of the three
    ///   observations `[rad]`.
    /// * `n_realizations` – Number of noisy copies (the original is not
    ///   counted).
    /// * `noise_scale` – Factor applied to the uncertainties (`1.0` =
    ///   nominal).
    /// * `rng` – Source of the standard normal draws.
    ///
    /// Return
    /// ----------
    /// * An iterator of `1 + n_realizations` triplets.
    ///
    /// See also
    /// ------------
    /// * [`ObsTriplet::generate_noisy_realizations`] – Same sequence, collected into a `Vec`.
    pub fn realizations_iter<'a, R: Rng + 'a>(
        self,
        errors_ra: &Vector3<f64>,
        errors_dec: &Vector3<f64>,
        n_realizations: usize,
        noise_scale: f64,
        rng: &'a mut R,
    ) -> impl Iterator<Item = ObsTriplet> + 'a {
        // Scaled sigmas (σ × scale), computed once.
        let s_ra = *errors_ra * noise_scale;
        let s_dec = *errors_dec * noise_scale;

        // i = 0 → original, 1..=n_realizations → noisy copies, then end.
        let mut i = 0usize;

        std::iter::from_fn(move || {
            if i == 0 {
                i += 1;
                return Some(self.clone());
            }
            if i > n_realizations {
                return None;
            }
            i += 1;

            let (z_ra0, z_ra1, z_ra2): (f64, f64, f64) = (
                rng.sample(StandardNormal),
                rng.sample(StandardNormal),
                rng.sample(StandardNormal),
            );
            let (z_dec0, z_dec1, z_dec2): (f64, f64, f64) = (
                rng.sample(StandardNormal),
                rng.sample(StandardNormal),
                rng.sample(StandardNormal),
            );

            let ra = Vector3::new(
                self.ra.x + z_ra0 * s_ra.x,
                self.ra.y + z_ra1 * s_ra.y,
                self.ra.z + z_ra2 * s_ra.z,
            );
            let dec = Vector3::new(
                self.dec.x + z_dec0 * s_dec.x,
                self.dec.y + z_dec1 * s_dec.y,
                self.dec.z + z_dec2 * s_dec.z,
            );

            Some(ObsTriplet {
                idx_obs: self.idx_obs,
                ra,
                dec,
                time: self.time,
                observer_helio_position: self.observer_helio_position,
            })
        })
    }

    /// Eager version of [`ObsTriplet::realizations_iter`]: the original
    /// triplet followed by `n_realizations` noisy copies, in a `Vec`.
    ///
    /// Arguments and draw order are those of
    /// [`ObsTriplet::realizations_iter`].
    pub fn generate_noisy_realizations(
        self,
        errors_ra: &Vector3<f64>,
        errors_dec: &Vector3<f64>,
        n_realizations: usize,
        noise_scale: f64,
        rng: &mut impl Rng,
    ) -> Vec<ObsTriplet> {
        self.realizations_iter(errors_ra, errors_dec, n_realizations, noise_scale, rng)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use nalgebra::{vector, Matrix3};
    use rand::{rngs::StdRng, SeedableRng};

    fn triplet(ra: Vector3<f64>, dec: Vector3<f64>) -> ObsTriplet {
        ObsTriplet::new(
            Vector3::new(0, 1, 2),
            ra,
            dec,
            vector![59000.0, 59001.0, 59002.0],
            Matrix3::identity(),
        )
    }

    #[test]
    fn test_generate_noisy_realizations_count_and_identity() {
        let triplet = triplet(vector![1.0, 2.0, 3.0], vector![0.1, 0.2, 0.3]);

        let errors_ra = vector![1e-6, 1e-6, 1e-6];
        let errors_dec = vector![2e-6, 2e-6, 2e-6];

        let mut rng = StdRng::seed_from_u64(42_u64);

        let realizations =
            triplet
                .clone()
                .generate_noisy_realizations(&errors_ra, &errors_dec, 5, 1.0, &mut rng);

        assert_eq!(realizations.len(), 6); // 1 original + 5 noisy

        assert_eq!(realizations[0].ra, triplet.ra);
        assert_eq!(realizations[0].dec, triplet.dec);

        let some_different = realizations[1..]
            .iter()
            .any(|g| g.ra != triplet.ra || g.dec != triplet.dec);
        assert!(
            some_different,
            "Expected at least one noisy realization to differ"
        );
    }

    #[test]
    fn test_generate_noisy_realizations_with_zero_noise() {
        let triplet = triplet(vector![1.5, 1.6, 1.7], vector![0.9, 1.0, 1.1]);

        let errors_ra = vector![0.0, 0.0, 0.0];
        let errors_dec = vector![0.0, 0.0, 0.0];

        let mut rng = StdRng::seed_from_u64(123);

        let realizations =
            triplet
                .clone()
                .generate_noisy_realizations(&errors_ra, &errors_dec, 3, 1.0, &mut rng);

        for g in realizations {
            assert_eq!(g.ra, triplet.ra);
            assert_eq!(g.dec, triplet.dec);
        }
    }

    #[test]
    fn test_no_noise() {
        let triplet = triplet(vector![1.5, 1.6, 1.7], vector![0.9, 1.0, 1.1]);

        let errors_ra = vector![0.0, 0.0, 0.0];
        let errors_dec = vector![0.0, 0.0, 0.0];

        let mut rng = StdRng::seed_from_u64(123);

        let realizations =
            triplet
                .clone()
                .generate_noisy_realizations(&errors_ra, &errors_dec, 0, 1.0, &mut rng);

        assert_eq!(realizations.len(), 1); // Only the original observation
        assert_eq!(realizations[0], triplet);
    }

    #[test]
    fn test_generate_noisy_realizations_with_custom_scale() {
        let triplet = triplet(vector![1.0, 1.1, 1.2], vector![0.5, 0.6, 0.7]);

        let errors_ra = vector![1e-6, 1e-6, 1e-6];
        let errors_dec = vector![1e-6, 1e-6, 1e-6];

        let mut rng_low = StdRng::seed_from_u64(42);
        let mut rng_high = StdRng::seed_from_u64(42); // same seed

        let low_noise = triplet.clone().generate_noisy_realizations(
            &errors_ra,
            &errors_dec,
            1,
            0.1,
            &mut rng_low,
        );
        let high_noise = triplet.clone().generate_noisy_realizations(
            &errors_ra,
            &errors_dec,
            1,
            10.0,
            &mut rng_high,
        );

        let diff_low = (low_noise[1].ra - triplet.ra).norm();
        let diff_high = (high_noise[1].ra - triplet.ra).norm();

        assert!(
            diff_high > diff_low,
            "High noise should cause greater deviation than low noise"
        );
    }
}
