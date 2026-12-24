//! Isolated bridge to upstream `fs-vfit` (`L3 -> L3`) for compiling measured
//! bench AFE / balun / switch frequency responses `H(i*omega)` into certified
//! stable discrete-time parallel biquad filters.

use crate::AcqError;
use fs_math::c64::C64;
use fs_vfit::discretize::{DigitalFilter, bilinear};
use fs_vfit::{FitOptions, vector_fit_transfer};

/// Fitted discrete-time runtime AFE filter produced by upstream `fs-vfit`.
#[derive(Debug, Clone)]
pub struct MeasuredAfeFilter {
    filter: DigitalFilter,
    weighted_rms: f64,
}

impl MeasuredAfeFilter {
    /// Fit a rational transfer function of order `order` to tabulated complex
    /// frequency response samples `(freqs_hz[i], h_re[i] + j * h_im[i])` using
    /// `fs_vfit::vector_fit_transfer` and discretize via prewarped bilinear map.
    pub fn fit_transfer(
        freqs_hz: &[f64],
        h_re: &[f64],
        h_im: &[f64],
        order: usize,
        dt_s: f64,
        prewarp_hz: f64,
    ) -> Result<Self, AcqError> {
        if freqs_hz.len() < 4 || freqs_hz.len() != h_re.len() || freqs_hz.len() != h_im.len() {
            return Err(AcqError::VfitError(
                "transfer fit requires >= 4 frequency samples with matching lengths".into(),
            ));
        }
        if !dt_s.is_finite() || dt_s <= 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "dt_s",
                value: dt_s,
            });
        }
        if !prewarp_hz.is_finite() || prewarp_hz < 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "prewarp_hz",
                value: prewarp_hz,
            });
        }

        let two_pi = 2.0 * core::f64::consts::PI;
        let omega: Vec<f64> = freqs_hz.iter().map(|&f| two_pi * f).collect();
        let h: Vec<C64> = h_re
            .iter()
            .zip(h_im.iter())
            .map(|(&re, &im)| C64::new(re, im))
            .collect();

        let opts = FitOptions::new(order);

        let outcome = vector_fit_transfer(&omega, &h, &opts)
            .map_err(|e| AcqError::VfitError(format!("vector_fit_transfer failed: {e}")))?;
        let filter = bilinear(&outcome.model, dt_s, two_pi * prewarp_hz)
            .map_err(|e| AcqError::VfitError(format!("bilinear discretization failed: {e}")))?;
        if !filter.is_stable() {
            return Err(AcqError::VfitError(
                "discretized transfer filter failed Jury stability check".into(),
            ));
        }

        Ok(Self {
            filter,
            weighted_rms: outcome.report.weighted_rms,
        })
    }

    /// Weighted RMS residual reported by `fs-vfit`.
    #[must_use]
    pub const fn weighted_rms(&self) -> f64 {
        self.weighted_rms
    }

    /// Evaluate the discretized filter's complex frequency response at `freq_hz`.
    #[must_use]
    pub fn eval_hz(&self, freq_hz: f64) -> (f64, f64) {
        let z = self.filter.eval(2.0 * core::f64::consts::PI * freq_hz);
        (z.re, z.im)
    }

    /// Filter a discrete-time input waveform from zero initial state.
    pub fn apply(&self, input: &[f64]) -> Result<Vec<f64>, AcqError> {
        let mut state = self.filter.zero_state();
        let mut out = Vec::with_capacity(input.len());
        for &x in input {
            let y = self
                .filter
                .step(&mut state, x)
                .map_err(|e| AcqError::VfitError(format!("filter step failed: {e}")))?;
            out.push(y);
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::MeasuredAfeFilter;
    use fs_math::det;

    #[test]
    fn vfit_recovers_bandpass_afe_transfer_and_filters_time_domain() {
        // Synthetic measured AC-coupled wideband AFE: f_L = 5 MHz, f_H = 250 MHz, midband gain = 10.
        let gain = 10.0;
        let w_l = 2.0 * core::f64::consts::PI * 5.0e6;
        let w_h = 2.0 * core::f64::consts::PI * 250.0e6;
        let n_pts = 60usize;
        let f_min = 0.5e6_f64;
        let f_max = 800.0e6_f64;
        let ratio = det::ln(f_max / f_min);

        let mut freqs = Vec::with_capacity(n_pts);
        let mut h_re = Vec::with_capacity(n_pts);
        let mut h_im = Vec::with_capacity(n_pts);
        for i in 0..n_pts {
            let f = f_min * det::exp(ratio * (i as f64) / ((n_pts - 1) as f64));
            let w = 2.0 * core::f64::consts::PI * f;
            // H(j w) = gain * (j w / (w_l + j w)) * (w_h / (w_h + j w))
            let num_re = 0.0;
            let num_im = gain * w * w_h;
            let den_re = w_l * w_h - w * w;
            let den_im = w * (w_l + w_h);
            let den_sq = den_re * den_re + den_im * den_im;
            freqs.push(f);
            h_re.push((num_re * den_re + num_im * den_im) / den_sq);
            h_im.push((num_im * den_re - num_re * den_im) / den_sq);
        }

        let dt_s = 0.2e-9; // 5 GS/s equivalent-time sampling
        let fitted =
            MeasuredAfeFilter::fit_transfer(&freqs, &h_re, &h_im, 2, dt_s, 50.0e6).expect("fit");
        assert!(
            fitted.weighted_rms() < 1.0e-3,
            "rms={}",
            fitted.weighted_rms()
        );

        // Midband (50 MHz) gain must be close to 10.0.
        let (re50, im50) = fitted.eval_hz(50.0e6);
        let mag50 = det::hypot(re50, im50);
        assert!((mag50 - 9.75).abs() < 0.3, "mag50={mag50}");

        // Impulse response runs cleanly and decays.
        let mut impulse = vec![0.0; 256];
        impulse[0] = 1.0;
        let resp = fitted.apply(&impulse).expect("apply");
        assert!(resp[0].abs() > 0.0);
        assert!(resp[255].abs() < resp[0].abs());
    }
}
