//! Frozen diffuser speckle, zero-order specular hot spot (`f_0`), and
//! non-uniform microcell illumination weights (`n_eff`) feeding photodetector
//! short-pulse saturation.
//!
//! Speckle draws use `prism_core::rng::speckle_intensity` keyed deterministically
//! via `fs_rand::StreamKey`, so every realization is bit-replayable.

use crate::OpticsError;
use fs_math::det;
use fs_rand::StreamKey;
use prism_core::rng::speckle_intensity;

/// Optical diffuser and detector-array microcell geometry specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiffuserSpeckleSpec {
    /// Laser center wavelength in metres (`> 0`).
    pub wavelength_m: f64,
    /// Distance from diffuser plane to detector active plane in metres (`> 0`).
    pub diffuser_to_detector_m: f64,
    /// Illuminated beam diameter on the diffuser in metres (`> 0`).
    pub illuminated_diameter_m: f64,
    /// Diffuser smooth-lobe `1/e^2` half-angle in radians (`> 0`, `< pi/2`).
    pub diffuser_half_angle_rad: f64,
    /// Specular zero-order ballistic hot-spot energy fraction `f_0` in `[0, 1)`.
    pub zero_order_fraction: f64,
    /// Spatial Gaussian sigma of the zero-order hot spot on the detector plane
    /// in metres (`> 0`, used when `zero_order_fraction > 0`).
    pub zero_order_sigma_m: f64,
    /// Detector microcell grid columns (`>= 1`).
    pub grid_nx: usize,
    /// Detector microcell grid rows (`>= 1`).
    pub grid_ny: usize,
    /// Square microcell pitch `p` in metres (`> 0`).
    pub cell_pitch_m: f64,
    /// Lateral decenter `[x, y]` of the illumination spot on the detector die in metres.
    pub spot_offset_xy_m: [f64; 2],
}

impl DiffuserSpeckleSpec {
    /// Validate diffuser and microcell grid parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        for (field, val) in [
            ("wavelength_m", self.wavelength_m),
            ("diffuser_to_detector_m", self.diffuser_to_detector_m),
            ("illuminated_diameter_m", self.illuminated_diameter_m),
            ("diffuser_half_angle_rad", self.diffuser_half_angle_rad),
            ("zero_order_sigma_m", self.zero_order_sigma_m),
            ("cell_pitch_m", self.cell_pitch_m),
        ] {
            if !val.is_finite() || val <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        if self.diffuser_half_angle_rad >= core::f64::consts::FRAC_PI_2 {
            return Err(OpticsError::InvalidParameter {
                field: "diffuser_half_angle_rad",
                value: self.diffuser_half_angle_rad,
            });
        }
        if !self.zero_order_fraction.is_finite() || !(0.0..1.0).contains(&self.zero_order_fraction)
        {
            return Err(OpticsError::InvalidParameter {
                field: "zero_order_fraction",
                value: self.zero_order_fraction,
            });
        }
        if self.grid_nx == 0 || self.grid_ny == 0 {
            return Err(OpticsError::InvalidParameter {
                field: "grid_size",
                value: 0.0,
            });
        }
        if !self.spot_offset_xy_m.iter().all(|v| v.is_finite()) {
            return Err(OpticsError::InvalidParameter {
                field: "spot_offset_xy_m",
                value: self.spot_offset_xy_m[0],
            });
        }
        Ok(())
    }

    /// Characteristic subjective/objective speckle grain diameter
    /// `d_s = 1.22 * lambda * z / D` at the detector plane in metres.
    #[must_use]
    pub fn speckle_grain_diameter_m(&self) -> f64 {
        1.22 * self.wavelength_m * self.diffuser_to_detector_m / self.illuminated_diameter_m
    }

    /// Effective number of independent speckle modes averaged across one square
    /// microcell of pitch `p`: `M_eff = 1 + (p / d_s)^2`.
    #[must_use]
    pub fn speckle_modes_per_cell(&self) -> f64 {
        let ratio = self.cell_pitch_m / self.speckle_grain_diameter_m();
        1.0 + ratio * ratio
    }

    /// Compute the deterministic smooth (speckle-free, `f_0 = 0`) reference
    /// microcell weight profile across the detector die.
    pub fn smooth_reference_profile(&self) -> Result<SpeckleCellProfile, OpticsError> {
        self.validate()?;
        let cone_w = self.diffuser_to_detector_m * det::tan(self.diffuser_half_angle_rad);
        let n = self.grid_nx * self.grid_ny;
        let cx = 0.5 * (self.grid_nx as f64 - 1.0);
        let cy = 0.5 * (self.grid_ny as f64 - 1.0);
        let mut weights = Vec::with_capacity(n);
        let mut sum = 0.0;
        for iy in 0..self.grid_ny {
            let y = (iy as f64 - cy) * self.cell_pitch_m - self.spot_offset_xy_m[1];
            for ix in 0..self.grid_nx {
                let x = (ix as f64 - cx) * self.cell_pitch_m - self.spot_offset_xy_m[0];
                let w = det::exp(-2.0 * (x * x + y * y) / (cone_w * cone_w));
                weights.push(w);
                sum += w;
            }
        }
        Ok(SpeckleCellProfile::from_unnormalized(
            weights,
            sum,
            self.speckle_grain_diameter_m(),
            self.speckle_modes_per_cell(),
        ))
    }

    /// Sample one deterministic frozen speckle realization (plus optional
    /// zero-order ballistic hot spot `f_0`) across the microcell array.
    pub fn sample_microcell_profile(
        &self,
        seed: u64,
        realization_id: u64,
    ) -> Result<SpeckleCellProfile, OpticsError> {
        self.validate()?;
        let cone_w = self.diffuser_to_detector_m * det::tan(self.diffuser_half_angle_rad);
        let d_s = self.speckle_grain_diameter_m();
        let m_eff = self.speckle_modes_per_cell();
        let n = self.grid_nx * self.grid_ny;
        let cx = 0.5 * (self.grid_nx as f64 - 1.0);
        let cy = 0.5 * (self.grid_ny as f64 - 1.0);

        let mut stream = StreamKey::from_exec_parts(seed, 0x5350_4543, realization_id, 0)
            .map_err(|err| OpticsError::Upstream(format!("invalid stream key: {err:?}")))?
            .stream();

        let mut scattered = Vec::with_capacity(n);
        let mut zero_order = Vec::with_capacity(n);
        let mut sum_scat = 0.0;
        let mut sum_zero = 0.0;

        for iy in 0..self.grid_ny {
            let y = (iy as f64 - cy) * self.cell_pitch_m - self.spot_offset_xy_m[1];
            for ix in 0..self.grid_nx {
                let x = (ix as f64 - cx) * self.cell_pitch_m - self.spot_offset_xy_m[0];
                let r2 = x * x + y * y;
                let cone = det::exp(-2.0 * r2 / (cone_w * cone_w));
                let sp = speckle_intensity(&mut stream, m_eff)?;
                let s_val = cone * sp;
                scattered.push(s_val);
                sum_scat += s_val;

                let z_val = if self.zero_order_fraction > 0.0 {
                    det::exp(-0.5 * r2 / (self.zero_order_sigma_m * self.zero_order_sigma_m))
                } else {
                    0.0
                };
                zero_order.push(z_val);
                sum_zero += z_val;
            }
        }

        let f0 = self.zero_order_fraction;
        let mut combined = Vec::with_capacity(n);
        let mut total = 0.0;
        for i in 0..n {
            let s_norm = if sum_scat > 0.0 {
                scattered[i] / sum_scat
            } else {
                0.0
            };
            let z_norm = if sum_zero > 0.0 {
                zero_order[i] / sum_zero
            } else {
                0.0
            };
            let w = (1.0 - f0) * s_norm + f0 * z_norm;
            combined.push(w);
            total += w;
        }

        Ok(SpeckleCellProfile::from_unnormalized(
            combined, total, d_s, m_eff,
        ))
    }
}

/// Normalized microcell illumination weight map and spatial saturation diagnostics.
#[derive(Debug, Clone, PartialEq)]
pub struct SpeckleCellProfile {
    /// Per-microcell normalized optical fill weights (`sum(weights) == 1.0`).
    pub weights: Vec<f64>,
    /// Characteristic speckle grain diameter `d_s` in metres.
    pub speckle_grain_diameter_m: f64,
    /// Effective speckle modes per microcell `M_eff = 1 + (p / d_s)^2`.
    pub speckle_modes_per_cell: f64,
    /// Effective number of uniformly illuminated microcells `n_eff = 1 / sum(w_i^2)`.
    pub n_eff: f64,
    /// Largest single-microcell weight `max_i w_i`.
    pub max_cell_weight: f64,
    /// Ratio of brightest microcell to array-average weight (`max_i w_i * N_cells`).
    pub peak_to_mean_ratio: f64,
}

impl SpeckleCellProfile {
    fn from_unnormalized(
        mut weights: Vec<f64>,
        sum: f64,
        speckle_grain_diameter_m: f64,
        speckle_modes_per_cell: f64,
    ) -> Self {
        let n = weights.len();
        let mut sum_sq = 0.0;
        let mut max_w = 0.0_f64;
        if sum > 0.0 {
            for w in &mut weights {
                *w /= sum;
                sum_sq += (*w) * (*w);
                max_w = max_w.max(*w);
            }
        }
        let n_eff = if sum_sq > 0.0 { 1.0 / sum_sq } else { 0.0 };
        let peak_to_mean_ratio = max_w * n as f64;
        Self {
            weights,
            speckle_grain_diameter_m,
            speckle_modes_per_cell,
            n_eff,
            max_cell_weight: max_w,
            peak_to_mean_ratio,
        }
    }

    /// Probability that the brightest single microcell fires on a short pulse of
    /// `mean_detected_photons` total primary photoelectrons (`1 - exp(-mu * max_w)`).
    #[must_use]
    pub fn brightest_cell_firing_prob(&self, mean_detected_photons: f64) -> f64 {
        let mu_max = (mean_detected_photons.max(0.0)) * self.max_cell_weight;
        (-det::expm1(-mu_max)).clamp(0.0, 1.0)
    }

    /// Exact expected number of fired microcells under short-pulse Poisson
    /// illumination `sum_i (1 - exp(-mu * w_i))` across this non-uniform weight grid.
    #[must_use]
    pub fn expected_fired_cells(&self, mean_detected_photons: f64) -> f64 {
        let mu = mean_detected_photons.max(0.0);
        let mut acc = 0.0;
        for &w in &self.weights {
            acc += -det::expm1(-mu * w);
        }
        acc
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_speckle_and_zero_order_spike_reduce_neff_and_raise_hot_cell_firing() {
        let base_spec = DiffuserSpeckleSpec {
            wavelength_m: 658.0e-9,
            diffuser_to_detector_m: 0.004,
            illuminated_diameter_m: 0.0002,
            diffuser_half_angle_rad: 0.14,
            zero_order_fraction: 0.0,
            zero_order_sigma_m: 35.0e-6,
            grid_nx: 32,
            grid_ny: 32,
            cell_pitch_m: 35.0e-6,
            spot_offset_xy_m: [0.0, 0.0],
        };
        let smooth = base_spec.smooth_reference_profile().expect("smooth");
        let speckled = base_spec
            .sample_microcell_profile(0x5052_4953, 1)
            .expect("speckled");
        let zero_order_spec = DiffuserSpeckleSpec {
            zero_order_fraction: 0.12,
            ..base_spec
        };
        let with_zero = zero_order_spec
            .sample_microcell_profile(0x5052_4953, 1)
            .expect("zero-order");

        // Weights sum cleanly to 1.0.
        let sum_w: f64 = with_zero.weights.iter().sum();
        assert!((sum_w - 1.0).abs() < 1.0e-12);

        // Frozen speckle cuts effective illuminated microcell count n_eff and
        // raises brightest-cell firing probability; a 12% zero-order spike
        // concentrates energy even harder!
        assert!(
            speckled.n_eff < 0.85 * smooth.n_eff,
            "speckled n_eff={:.1} vs smooth={:.1}",
            speckled.n_eff,
            smooth.n_eff
        );
        assert!(
            with_zero.n_eff < speckled.n_eff,
            "zero-order n_eff={:.1} vs speckled={:.1}",
            with_zero.n_eff,
            speckled.n_eff
        );

        let mu = 150.0; // 150 mean detected photoelectrons on a short pulse
        assert!(with_zero.brightest_cell_firing_prob(mu) > speckled.brightest_cell_firing_prob(mu));
        assert!(speckled.brightest_cell_firing_prob(mu) > smooth.brightest_cell_firing_prob(mu));

        // Stronger non-uniformity causes stronger short-pulse saturation compression
        // (fewer fired cells for the same mean photon budget).
        assert!(with_zero.expected_fired_cells(mu) < speckled.expected_fired_cells(mu));
        assert!(speckled.expected_fired_cells(mu) < smooth.expected_fired_cells(mu));
    }

    #[test]
    fn speckle_profile_is_bit_deterministic_and_modes_scale_with_pitch_ratio() {
        let spec = DiffuserSpeckleSpec {
            wavelength_m: 905.0e-9,
            diffuser_to_detector_m: 0.005,
            illuminated_diameter_m: 0.0004,
            diffuser_half_angle_rad: 0.12,
            zero_order_fraction: 0.05,
            zero_order_sigma_m: 25.0e-6,
            grid_nx: 16,
            grid_ny: 16,
            cell_pitch_m: 25.0e-6,
            spot_offset_xy_m: [0.0, 0.0],
        };
        let a = spec.sample_microcell_profile(42, 7).expect("run a");
        let b = spec.sample_microcell_profile(42, 7).expect("run b");
        assert_eq!(a, b);

        let expected_ds = 1.22 * 905.0e-9 * 0.005 / 0.0004;
        assert!((a.speckle_grain_diameter_m - expected_ds).abs() < 1.0e-15);
        let expected_m = 1.0 + (25.0e-6 / expected_ds).powi(2);
        assert!((a.speckle_modes_per_cell - expected_m).abs() < 1.0e-12);
    }
}
