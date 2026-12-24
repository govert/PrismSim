//! `prism-acq` — L3 analog front-end, ADC, and bit-exact integer accumulator.
//!
//! Consumes detector current waveforms and emits quantized [`AdcCodes`],
//! exact `i64` accumulated traces, and quarantined `ADPT-2026-07` RTL test
//! vectors for out-of-process HDL verification.

use core::fmt;
use prism_core::AdcCodes;

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Structured validation and arithmetic errors for acquisition primitives.
#[derive(Debug, Clone, PartialEq)]
pub enum AcqError {
    /// A continuous front-end or converter parameter was out of range or non-finite.
    InvalidParameter {
        /// Human-readable parameter name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// ADC bit width outside supported `[1, 24]` range.
    InvalidBitWidth(u8),
    /// Shot count must be at least 1.
    ZeroShots,
    /// Checked `i64` accumulator overflowed.
    AccumulatorOverflow,
}

impl fmt::Display for AcqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid acquisition parameter {field}: {value}")
            }
            Self::InvalidBitWidth(bits) => {
                write!(
                    f,
                    "ADC resolution {bits} bits outside supported range 1..=24"
                )
            }
            Self::ZeroShots => write!(f, "accumulation shot count must be at least 1"),
            Self::AccumulatorOverflow => write!(f, "integer accumulator overflowed i64"),
        }
    }
}

impl std::error::Error for AcqError {}

/// Static analog front-end specification (Slice 1 baseline).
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

    /// Minimum representable signed code.
    #[must_use]
    pub const fn min_code(&self) -> i32 {
        -(1_i32 << (self.bits - 1))
    }

    /// Maximum representable signed code.
    #[must_use]
    pub const fn max_code(&self) -> i32 {
        (1_i32 << (self.bits - 1)) - 1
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

/// Exact integer multi-shot accumulated waveform.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AccumulatorTrace {
    /// Number of accumulated shots.
    pub shots: u32,
    /// Exact accumulated integer bin totals.
    pub bins: Vec<i64>,
}

/// Quarantined (`ADPT-2026-07`) RTL verification vector row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RtlVectorRecord {
    /// Sample bin index.
    pub bin_index: usize,
    /// Single-shot signed ADC code.
    pub adc_code: i32,
    /// Expected exact `i64` accumulated bin total after `shots` repetitions.
    pub expected_accum: i64,
}

/// Digitize an input current trace (amperes) through the static AFE and ADC.
pub fn digitize_current(
    current_a: &[f64],
    afe: &AfeSpec,
    adc: &AdcSpec,
) -> Result<QuantizedTrace, AcqError> {
    afe.validate()?;
    adc.validate()?;

    let min_c = adc.min_code();
    let max_c = adc.max_code();
    let lsb_v = adc.full_scale_v / f64::from(1_i32 << (adc.bits - 1));

    let mut codes = Vec::with_capacity(current_a.len());
    let mut clip_low_count = 0usize;
    let mut clip_high_count = 0usize;

    for &i_a in current_a {
        if !i_a.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "current_a",
                value: i_a,
            });
        }
        let v = i_a * afe.transimpedance_ohm + afe.offset_v;
        let scaled = (v / lsb_v).round_ties_even();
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

/// Accumulate a stationary quantized trace identically over `shots` repetitions
/// using checked `i64` arithmetic.
pub fn accumulate_stationary(
    trace: &QuantizedTrace,
    shots: u32,
) -> Result<AccumulatorTrace, AcqError> {
    if shots == 0 {
        return Err(AcqError::ZeroShots);
    }
    let shots_i64 = i64::from(shots);
    let mut bins = Vec::with_capacity(trace.codes.len());
    for &code in &trace.codes {
        let total = i64::from(code.0)
            .checked_mul(shots_i64)
            .ok_or(AcqError::AccumulatorOverflow)?;
        bins.push(total);
    }
    Ok(AccumulatorTrace { shots, bins })
}

/// Build deterministic RTL verification vectors for out-of-process HDL checks.
#[must_use]
pub fn build_rtl_vector_set(
    single_shot: &QuantizedTrace,
    accumulated: &AccumulatorTrace,
) -> Vec<RtlVectorRecord> {
    single_shot
        .codes
        .iter()
        .zip(accumulated.bins.iter())
        .enumerate()
        .map(|(bin_index, (code, &expected_accum))| RtlVectorRecord {
            bin_index,
            adc_code: code.0,
            expected_accum,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantization_and_accumulation_are_bit_exact() {
        let afe = AfeSpec {
            transimpedance_ohm: 1000.0,
            offset_v: 0.0,
        };
        let adc = AdcSpec {
            bits: 8,
            full_scale_v: 1.0,
        };
        let currents = [0.0, 0.5e-3, 2.0e-3, -2.0e-3];
        let q = digitize_current(&currents, &afe, &adc).expect("digitize");
        assert_eq!(
            q.codes,
            vec![AdcCodes(0), AdcCodes(64), AdcCodes(127), AdcCodes(-128)]
        );
        assert_eq!(q.clip_high_count, 1);
        assert_eq!(q.clip_low_count, 1);

        let acc = accumulate_stationary(&q, 16).expect("accumulate");
        assert_eq!(acc.bins, vec![0, 1024, 2032, -2048]);
    }
}
