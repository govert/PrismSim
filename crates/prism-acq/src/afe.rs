//! Wideband analog front-end (AFE): attenuator states, Schottky input limiter,
//! AC/balun high-pass + amplifier low-pass bilinear cascade, and nonlinear
//! overdrive recovery state machine.

use crate::AcqError;
use fs_math::det;
use fs_rand::Stream;

/// Static analog front-end specification (linear baseline).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AfeSpec {
    /// Transimpedance gain in ohms (`> 0`).
    pub transimpedance_ohm: f64,
    /// Output baseline voltage offset in volts.
    pub offset_v: f64,
}

impl AfeSpec {
    /// Validate AFE parameters.
    pub fn validate(&self) -> Result<(), AcqError> {
        if !self.transimpedance_ohm.is_finite() || self.transimpedance_ohm <= 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "transimpedance_ohm",
                value: self.transimpedance_ohm,
            });
        }
        if !self.offset_v.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "offset_v",
                value: self.offset_v,
            });
        }
        Ok(())
    }
}

/// Wideband dynamic AFE specification with attenuator, limiter, LTI corners,
/// and amplifier overdrive recovery.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WidebandAfeSpec {
    /// Midband transimpedance gain in ohms (`> 0`).
    pub transimpedance_ohm: f64,
    /// Switchable attenuator insertion loss in dB (`>= 0`, e.g. `0.0` or `20.0`).
    pub attenuator_db: f64,
    /// AC-coupling / balun lower `-3 dB` corner in Hz (`0.0` = DC-coupled).
    pub low_cutoff_hz: f64,
    /// Amplifier upper `-3 dB` bandwidth in Hz (`> 0`).
    pub high_cutoff_hz: f64,
    /// Pre-stage limiter soft-clamp level in volts (`> 0`, referred to post-gain output).
    pub limiter_clamp_v: f64,
    /// Output voltage threshold above which amplifier overdrive recovery triggers (`> 0`).
    pub overdrive_threshold_v: f64,
    /// Exponential overdrive recovery tail time constant in seconds (`>= 0`, e.g. `65e-9`).
    pub overdrive_recovery_tau_s: f64,
    /// Overdrive baseline-shift coupling fraction in `[0, 1]`.
    pub overdrive_tail_fraction: f64,
    /// Input-referred / output-referred additive Gaussian noise RMS in volts (`>= 0`).
    pub output_noise_rms_v: f64,
    /// Output DC offset in volts.
    pub offset_v: f64,
}

impl WidebandAfeSpec {
    /// Validate all wideband AFE parameters.
    pub fn validate(&self) -> Result<(), AcqError> {
        for (field, value) in [
            ("transimpedance_ohm", self.transimpedance_ohm),
            ("high_cutoff_hz", self.high_cutoff_hz),
            ("limiter_clamp_v", self.limiter_clamp_v),
            ("overdrive_threshold_v", self.overdrive_threshold_v),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(AcqError::InvalidParameter { field, value });
            }
        }
        for (field, value) in [
            ("attenuator_db", self.attenuator_db),
            ("low_cutoff_hz", self.low_cutoff_hz),
            ("overdrive_recovery_tau_s", self.overdrive_recovery_tau_s),
            ("output_noise_rms_v", self.output_noise_rms_v),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(AcqError::InvalidParameter { field, value });
            }
        }
        if !self.overdrive_tail_fraction.is_finite()
            || !(0.0..=1.0).contains(&self.overdrive_tail_fraction)
        {
            return Err(AcqError::InvalidParameter {
                field: "overdrive_tail_fraction",
                value: self.overdrive_tail_fraction,
            });
        }
        if !self.offset_v.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "offset_v",
                value: self.offset_v,
            });
        }
        Ok(())
    }

    /// Linear voltage attenuation factor `10^(-attenuator_db / 20)`.
    #[must_use]
    pub fn attenuator_gain(&self) -> f64 {
        det::pow(10.0, -self.attenuator_db / 20.0)
    }
}

/// Output voltage trace and saturation/overdrive diagnostics from the wideband AFE.
#[derive(Debug, Clone, PartialEq)]
pub struct AfeOutput {
    /// Conditioned output voltage per time bin (V).
    pub voltage_v: Vec<f64>,
    /// Number of samples that tripped the amplifier overdrive state machine.
    pub overdrive_sample_count: usize,
    /// Peak absolute pre-limiter voltage observed (V).
    pub peak_raw_v: f64,
}

/// Process a detector current trace (amperes) through the wideband AFE chain:
/// transimpedance + attenuator → soft Schottky limiter → bilinear LP/HP cascade
/// → overdrive recovery state machine → optional Philox-keyed noise.
pub fn process_wideband_afe(
    current_a: &[f64],
    dt_s: f64,
    spec: &WidebandAfeSpec,
    mut noise_stream: Option<&mut Stream>,
) -> Result<AfeOutput, AcqError> {
    spec.validate()?;
    if !dt_s.is_finite() || dt_s <= 0.0 {
        return Err(AcqError::InvalidParameter {
            field: "dt_s",
            value: dt_s,
        });
    }

    let gain = spec.transimpedance_ohm * spec.attenuator_gain();
    // Bilinear 1st-order low-pass: H_lp(s) = w_h / (s + w_h)
    let k_lp = core::f64::consts::PI * spec.high_cutoff_hz * dt_s;
    let lp_b = k_lp / (1.0 + k_lp);
    let lp_a = (1.0 - k_lp) / (1.0 + k_lp);

    // Bilinear 1st-order high-pass (AC/balun droop): H_hp(s) = s / (s + w_l)
    let use_hp = spec.low_cutoff_hz > 0.0;
    let k_hp = core::f64::consts::PI * spec.low_cutoff_hz * dt_s;
    let hp_b = 1.0 / (1.0 + k_hp);
    let hp_a = (1.0 - k_hp) / (1.0 + k_hp);

    let od_decay = if spec.overdrive_recovery_tau_s > 0.0 {
        det::exp(-dt_s / spec.overdrive_recovery_tau_s)
    } else {
        0.0
    };

    let mut lp_x_prev = 0.0;
    let mut lp_y_prev = 0.0;
    let mut hp_x_prev = 0.0;
    let mut hp_y_prev = 0.0;
    let mut od_state = 0.0;
    let mut overdrive_sample_count = 0usize;
    let mut peak_raw_v = 0.0_f64;

    let mut voltage_v = Vec::with_capacity(current_a.len());
    for &i_a in current_a {
        if !i_a.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "current_a",
                value: i_a,
            });
        }
        let raw_v = i_a * gain;
        peak_raw_v = peak_raw_v.max(raw_v.abs());

        // Smooth tanh Schottky limiter: linear for |v| << clamp, saturates smoothly at ±clamp.
        let limited = spec.limiter_clamp_v * det::tanh(raw_v / spec.limiter_clamp_v);

        // Low-pass bandwidth stage
        let lp_y = lp_b * (limited + lp_x_prev) + lp_a * lp_y_prev;
        lp_x_prev = limited;
        lp_y_prev = lp_y;

        // Optional AC-coupling / balun high-pass stage
        let lti_y = if use_hp {
            let y = hp_b * (lp_y - hp_x_prev) + hp_a * hp_y_prev;
            hp_x_prev = lp_y;
            hp_y_prev = y;
            y
        } else {
            lp_y
        };

        // Nonlinear overdrive recovery state machine
        od_state *= od_decay;
        if lti_y.abs() > spec.overdrive_threshold_v {
            overdrive_sample_count += 1;
            let excess = lti_y.signum() * (lti_y.abs() - spec.overdrive_threshold_v);
            od_state += spec.overdrive_tail_fraction * excess;
        }

        let mut out_v = lti_y - od_state + spec.offset_v;
        if spec.output_noise_rms_v > 0.0
            && let Some(ref mut s) = noise_stream
        {
            out_v += spec.output_noise_rms_v * s.next_normal();
        }
        voltage_v.push(out_v);
    }

    Ok(AfeOutput {
        voltage_v,
        overdrive_sample_count,
        peak_raw_v,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attenuator_and_overdrive_recovery_behave_physically() {
        let base = WidebandAfeSpec {
            transimpedance_ohm: 1000.0,
            attenuator_db: 0.0,
            low_cutoff_hz: 0.0,
            high_cutoff_hz: 300.0e6,
            limiter_clamp_v: 2.0,
            overdrive_threshold_v: 0.8,
            overdrive_recovery_tau_s: 65.0e-9,
            overdrive_tail_fraction: 0.25,
            output_noise_rms_v: 0.0,
            offset_v: 0.0,
        };
        let dt_s = 1.0e-9;
        let mut currents = vec![0.0; 120];
        // Strong overdrive burst at bins 10..15
        for c in currents.iter_mut().skip(10).take(5) {
            *c = 5.0e-3; // 5 V raw -> clamped to ~2 V -> exceeds 0.8 V overdrive threshold
        }

        let out_0db = process_wideband_afe(&currents, dt_s, &base, None).expect("0dB");
        assert!(out_0db.overdrive_sample_count > 0);
        // Recovery tail creates negative baseline depression after positive overdrive burst.
        assert!(
            out_0db.voltage_v[30] < -0.05,
            "expected overdrive depression, got {}",
            out_0db.voltage_v[30]
        );

        let mut att20 = base;
        att20.attenuator_db = 20.0; // 10x reduction -> 0.5 V raw, no overdrive!
        let out_20db = process_wideband_afe(&currents, dt_s, &att20, None).expect("20dB");
        assert_eq!(out_20db.overdrive_sample_count, 0);
        assert!(out_20db.voltage_v[30].abs() < 1.0e-4);
    }
}
