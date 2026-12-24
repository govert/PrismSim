//! Signed N-bit ADC quantization with rail clipping counters, static INL, and
//! slew-coupled aperture jitter.

use crate::AcqError;
use fs_math::det;
use fs_rand::Stream;
use prism_core::AdcCodes;

/// Signed two's-complement N-bit ADC specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AdcSpec {
    /// Resolution in bits (`1..=24`).
    pub bits: u8,
    /// Bipolar full-scale peak voltage in volts (`> 0`).
    pub full_scale_v: f64,
}

impl AdcSpec {
    /// Validate ADC parameters.
    pub fn validate(&self) -> Result<(), AcqError> {
        if !(1..=24).contains(&self.bits) {
            return Err(AcqError::InvalidBitWidth(self.bits));
        }
        if !self.full_scale_v.is_finite() || self.full_scale_v <= 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "full_scale_v",
                value: self.full_scale_v,
            });
        }
        Ok(())
    }

    /// Minimum representable signed code (`-2^(bits-1)`).
    #[must_use]
    pub const fn min_code(&self) -> i32 {
        -(1_i32 << (self.bits - 1))
    }

    /// Maximum representable signed code (`2^(bits-1) - 1`).
    #[must_use]
    pub const fn max_code(&self) -> i32 {
        (1_i32 << (self.bits - 1)) - 1
    }

    /// Voltage step per LSB (`full_scale_v / 2^(bits-1)`).
    #[must_use]
    pub fn lsb_v(&self) -> f64 {
        self.full_scale_v / f64::from(1_i32 << (self.bits - 1))
    }
}

/// Imperfect ADC specification extending [`AdcSpec`] with static sinusoidal INL,
/// DC offset error, and RMS aperture jitter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AdcImperfectionSpec {
    /// Ideal converter resolution and full-scale range.
    pub adc: AdcSpec,
    /// RMS clock/aperture timing jitter in seconds (`>= 0`, e.g. `5e-12`).
    pub aperture_jitter_rms_s: f64,
    /// Static integral nonlinearity amplitude in LSBs (smooth half-sine bow across FS).
    pub inl_bow_lsb: f64,
    /// Static DC offset error in LSBs.
    pub offset_lsb: f64,
}

impl AdcImperfectionSpec {
    /// Validate ideal and imperfect ADC parameters.
    pub fn validate(&self) -> Result<(), AcqError> {
        self.adc.validate()?;
        if !self.aperture_jitter_rms_s.is_finite() || self.aperture_jitter_rms_s < 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "aperture_jitter_rms_s",
                value: self.aperture_jitter_rms_s,
            });
        }
        if !self.inl_bow_lsb.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "inl_bow_lsb",
                value: self.inl_bow_lsb,
            });
        }
        if !self.offset_lsb.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "offset_lsb",
                value: self.offset_lsb,
            });
        }
        Ok(())
    }
}

/// Digitized single-shot trace with rail clipping counters.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QuantizedTrace {
    /// Quantized ADC codes per sample.
    pub codes: Vec<AdcCodes>,
    /// Number of samples clamped at `min_code`.
    pub clip_low_count: usize,
    /// Number of samples clamped at `max_code`.
    pub clip_high_count: usize,
}

/// Digitize a voltage waveform through an imperfect ADC (INL, offset, slew-coupled
/// aperture jitter, round-ties-even quantization, and exact rail clip counting).
pub fn digitize_voltage(
    voltage_v: &[f64],
    dt_s: f64,
    spec: &AdcImperfectionSpec,
    mut jitter_stream: Option<&mut Stream>,
) -> Result<QuantizedTrace, AcqError> {
    spec.validate()?;
    if !dt_s.is_finite() || dt_s <= 0.0 {
        return Err(AcqError::InvalidParameter {
            field: "dt_s",
            value: dt_s,
        });
    }

    let min_c = spec.adc.min_code();
    let max_c = spec.adc.max_code();
    let lsb_v = spec.adc.lsb_v();
    let n = voltage_v.len();

    let mut codes = Vec::with_capacity(n);
    let mut clip_low_count = 0usize;
    let mut clip_high_count = 0usize;

    for (idx, &v) in voltage_v.iter().enumerate() {
        if !v.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "voltage_v",
                value: v,
            });
        }

        // First-order aperture-jitter perturbation: Δv = (dV/dt) * Δt_jit
        let mut v_eff = v;
        if spec.aperture_jitter_rms_s > 0.0
            && n >= 2
            && let Some(ref mut s) = jitter_stream
        {
            let dv_dt = if idx == 0 {
                (voltage_v[1] - voltage_v[0]) / dt_s
            } else if idx + 1 == n {
                (voltage_v[n - 1] - voltage_v[n - 2]) / dt_s
            } else {
                (voltage_v[idx + 1] - voltage_v[idx - 1]) / (2.0 * dt_s)
            };
            v_eff += dv_dt * spec.aperture_jitter_rms_s * s.next_normal();
        }

        let norm = (v_eff / spec.adc.full_scale_v).clamp(-1.0, 1.0);
        let inl_lsb = spec.inl_bow_lsb * det::sin(core::f64::consts::PI * norm);
        let scaled = (v_eff / lsb_v + inl_lsb + spec.offset_lsb).round_ties_even();

        let code = if scaled <= f64::from(min_c) {
            if scaled < f64::from(min_c) {
                clip_low_count += 1;
            }
            min_c
        } else if scaled >= f64::from(max_c) {
            if scaled > f64::from(max_c) {
                clip_high_count += 1;
            }
            max_c
        } else {
            scaled as i32
        };
        codes.push(AdcCodes(code));
    }

    Ok(QuantizedTrace {
        codes,
        clip_low_count,
        clip_high_count,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use prism_core::rng::stream_for;

    #[test]
    fn aperture_jitter_scales_with_slew_rate() {
        let dt_s = 0.2e-9;
        let adc = AdcImperfectionSpec {
            adc: AdcSpec {
                bits: 12,
                full_scale_v: 1.0,
            },
            aperture_jitter_rms_s: 20.0e-12,
            inl_bow_lsb: 0.0,
            offset_lsb: 0.0,
        };
        // Fast ramp: dV/dt = 0.5 V / ns -> 20 ps jitter = 10 mV (~20 LSB on 12-bit 1V FS)
        let ramp: Vec<f64> = (0..100).map(|i| -0.5 + 0.01 * f64::from(i)).collect();
        let mut s = stream_for(12, 3, 4);
        let ideal = digitize_voltage(
            &ramp,
            dt_s,
            &AdcImperfectionSpec {
                aperture_jitter_rms_s: 0.0,
                ..adc
            },
            None,
        )
        .expect("ideal");
        let jittered = digitize_voltage(&ramp, dt_s, &adc, Some(&mut s)).expect("jit");
        let diffs: usize = ideal
            .codes
            .iter()
            .zip(jittered.codes.iter())
            .filter(|(a, b)| a != b)
            .count();
        assert!(
            diffs > 50,
            "expected slew-coupled jitter codes to differ, got {diffs}"
        );
    }
}
