//! `prism-acq` — L3 wideband analog front-end, imperfect N-bit ADC, bit-exact
//! integer equivalent-time Vernier accumulator, and quarantined `ADPT-2026-07`
//! RTL verification vectors.
//!
//! Directly integrates upstream [`fs_vfit`] (`L3 -> L3`) inside
//! [`upstream_bridge`] so measured bench AFE/balun transfer functions compile
//! into certified stable discrete-time parallel biquad filters.

pub mod adc;
pub mod afe;
mod upstream_bridge;
pub mod vernier;

pub use adc::{AdcImperfectionSpec, AdcSpec, QuantizedTrace, digitize_voltage};
pub use afe::{AfeOutput, AfeSpec, WidebandAfeSpec, process_wideband_afe};
pub use upstream_bridge::MeasuredAfeFilter;
pub use vernier::{
    BankSelect, DualBankAccumulator, DualBankSnapshot, SupervisionSummary, VernierSpec,
    synthesize_vernier_superframe,
};

use core::fmt;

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
    /// Vernier `(shots, bins)` ratio is zero or not coprime.
    InvalidVernierRatio {
        /// Shots per superframe `M`.
        shots: u32,
        /// Bins per superframe `N`.
        bins: u32,
    },
    /// Input trace length did not match expected superframe length.
    LengthMismatch {
        /// Expected sample count.
        expected: usize,
        /// Supplied sample count.
        actual: usize,
    },
    /// Attempted to snapshot dual-bank histograms outside an even `(Bank A, Bank B)` pair boundary.
    UnbalancedPairSnapshot {
        /// Completed `Bank A` superframes.
        bank_a_frames: u32,
        /// Completed `Bank B` superframes.
        bank_b_frames: u32,
    },
    /// Upstream `fs-vfit` fitting or discretization failure.
    VfitError(String),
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
            Self::InvalidVernierRatio { shots, bins } => {
                write!(
                    f,
                    "Vernier ratio ({shots}, {bins}) must be positive and coprime"
                )
            }
            Self::LengthMismatch { expected, actual } => {
                write!(f, "expected {expected} samples, received {actual}")
            }
            Self::UnbalancedPairSnapshot {
                bank_a_frames,
                bank_b_frames,
            } => write!(
                f,
                "cannot freeze pair snapshot with unbalanced banks (A={bank_a_frames}, B={bank_b_frames})"
            ),
            Self::VfitError(msg) => write!(f, "fs-vfit transfer filter error: {msg}"),
        }
    }
}

impl std::error::Error for AcqError {}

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

/// Digitize an input current trace (amperes) through the static AFE and ideal ADC.
pub fn digitize_current(
    current_a: &[f64],
    afe: &AfeSpec,
    adc: &AdcSpec,
) -> Result<QuantizedTrace, AcqError> {
    afe.validate()?;
    adc.validate()?;

    let mut voltages = Vec::with_capacity(current_a.len());
    for &i_a in current_a {
        if !i_a.is_finite() {
            return Err(AcqError::InvalidParameter {
                field: "current_a",
                value: i_a,
            });
        }
        voltages.push(i_a * afe.transimpedance_ohm + afe.offset_v);
    }

    let imp = AdcImperfectionSpec {
        adc: *adc,
        aperture_jitter_rms_s: 0.0,
        inl_bow_lsb: 0.0,
        offset_lsb: 0.0,
    };
    digitize_voltage(&voltages, 1.0e-9, &imp, None)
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
    use prism_core::AdcCodes;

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
