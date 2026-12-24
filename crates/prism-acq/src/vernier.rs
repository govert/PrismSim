//! Bit-exact integer equivalent-time Vernier sampler, phase-slip de-rotation,
//! dual-bank (`Bank A` / `Bank B`) checked `i64` accumulator, runtime
//! self-supervision metrics, and quarantined `ADPT-2026-07` RTL vectors.

use crate::AcqError;
use prism_core::{AdcCodes, SPEED_OF_LIGHT_M_S};

const fn gcd_u32(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Exact rational equivalent-time Vernier time-base specification.
///
/// With `f_adc` and coprime `(shots_per_superframe = M, bins_per_superframe = N)`:
/// - `f_eq = M * f_adc`, `dt_eq = 1 / (M * f_adc)`
/// - One superframe takes `N` ADC clock cycles (`M` laser shots) and visits every
///   equivalent-time bin `k = (M * n + phase_slip) mod N` **exactly once**.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VernierSpec {
    /// Physical ADC sampling clock in Hz (`> 0`, e.g. `80_000_000.0`).
    pub adc_clock_hz: f64,
    /// Laser shots per Vernier superframe `M` (`>= 1`, coprime to `N`, e.g. `63`).
    pub shots_per_superframe: u32,
    /// Equivalent-time bins per superframe `N` (`>= 2`, coprime to `M`, e.g. `4096`).
    pub bins_per_superframe: u32,
}

impl VernierSpec {
    /// Validate clock positivity and exact coprimality `gcd(M, N) == 1`.
    pub fn validate(&self) -> Result<(), AcqError> {
        if !self.adc_clock_hz.is_finite() || self.adc_clock_hz <= 0.0 {
            return Err(AcqError::InvalidParameter {
                field: "adc_clock_hz",
                value: self.adc_clock_hz,
            });
        }
        if self.shots_per_superframe == 0 || self.bins_per_superframe < 2 {
            return Err(AcqError::InvalidVernierRatio {
                shots: self.shots_per_superframe,
                bins: self.bins_per_superframe,
            });
        }
        if gcd_u32(self.shots_per_superframe, self.bins_per_superframe) != 1 {
            return Err(AcqError::InvalidVernierRatio {
                shots: self.shots_per_superframe,
                bins: self.bins_per_superframe,
            });
        }
        Ok(())
    }

    /// Equivalent-time sampling rate `M * f_adc` in Hz.
    #[must_use]
    pub fn equivalent_sample_rate_hz(&self) -> f64 {
        self.adc_clock_hz * f64::from(self.shots_per_superframe)
    }

    /// Equivalent-time bin width `dt_eq = 1 / (M * f_adc)` in seconds.
    #[must_use]
    pub fn equivalent_dt_s(&self) -> f64 {
        1.0 / self.equivalent_sample_rate_hz()
    }

    /// Unambiguous Vernier period `N * dt_eq` in seconds.
    #[must_use]
    pub fn unambiguous_period_s(&self) -> f64 {
        f64::from(self.bins_per_superframe) * self.equivalent_dt_s()
    }

    /// Unambiguous one-way optical range `c * T / (2 * n_group)` in metres.
    #[must_use]
    pub fn unambiguous_range_m(&self, group_index: f64) -> f64 {
        SPEED_OF_LIGHT_M_S * self.unambiguous_period_s() / (2.0 * group_index)
    }

    /// Exact integer Vernier permutation mapping ADC sample `n ∈ [0, N)` and
    /// TX phase-slip offset `phase_slip` to equivalent-time bin `k ∈ [0, N)`.
    #[must_use]
    pub const fn sample_to_bin(&self, sample_idx: u32, phase_slip: u32) -> usize {
        let m = self.shots_per_superframe as u64;
        let n = self.bins_per_superframe as u64;
        let k = (sample_idx as u64 * m + phase_slip as u64) % n;
        k as usize
    }
}

/// Which dual-bank accumulator histogram receives a superframe.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BankSelect {
    /// Even superframe bank (`Bank A`).
    BankA,
    /// Odd superframe bank (`Bank B`).
    BankB,
}

/// Atomic pair-boundary frozen snapshot of dual-bank Vernier histograms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DualBankSnapshot {
    /// Frozen `Bank A` exact `i64` histogram.
    pub bank_a: Vec<i64>,
    /// Frozen `Bank B` exact `i64` histogram.
    pub bank_b: Vec<i64>,
    /// Number of complete `(Bank A, Bank B)` superframe pairs accumulated.
    pub pair_count: u32,
    /// Maximum per-superframe clip count observed across the pair window.
    pub clip_max: u32,
    /// Last applied TX phase-slip value.
    pub last_phase_slip: u32,
}

impl DualBankSnapshot {
    /// Runtime self-supervision consistency metrics comparing `Bank A` vs `Bank B`.
    #[must_use]
    pub fn supervision_summary(&self) -> SupervisionSummary {
        let mut max_abs_diff = 0i64;
        let mut sum_sq = 0.0_f64;
        for (&a, &b) in self.bank_a.iter().zip(self.bank_b.iter()) {
            let d = (a - b).abs();
            if d > max_abs_diff {
                max_abs_diff = d;
            }
            let df = d as f64;
            sum_sq += df * df;
        }
        let rms = if self.bank_a.is_empty() {
            0.0
        } else {
            fs_math::det::sqrt(sum_sq / (self.bank_a.len() as f64))
        };
        SupervisionSummary {
            bank_ab_max_abs_diff: max_abs_diff,
            bank_ab_rms_diff: rms,
            any_clipping: self.clip_max > 0,
            clip_max: self.clip_max,
        }
    }
}

/// Runtime self-supervision diagnostics derived from dual-bank A/B histograms.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SupervisionSummary {
    /// Maximum `|BankA[k] - BankB[k]|` across all bins.
    pub bank_ab_max_abs_diff: i64,
    /// RMS difference between `Bank A` and `Bank B` across all bins.
    pub bank_ab_rms_diff: f64,
    /// True if any ADC rail clip occurred during the accumulation window.
    pub any_clipping: bool,
    /// Maximum clip counter observed in any superframe.
    pub clip_max: u32,
}

/// Bit-exact dual-bank Vernier accumulator mirroring FPGA `Bank A` / `Bank B` hardware.
#[derive(Debug, Clone)]
pub struct DualBankAccumulator {
    spec: VernierSpec,
    bank_a: Vec<i64>,
    bank_b: Vec<i64>,
    superframes_a: u32,
    superframes_b: u32,
    clip_max: u32,
    last_phase_slip: u32,
}

impl DualBankAccumulator {
    /// Create a zero-initialized dual-bank accumulator for `spec`.
    pub fn new(spec: VernierSpec) -> Result<Self, AcqError> {
        spec.validate()?;
        let n = spec.bins_per_superframe as usize;
        Ok(Self {
            spec,
            bank_a: vec![0; n],
            bank_b: vec![0; n],
            superframes_a: 0,
            superframes_b: 0,
            clip_max: 0,
            last_phase_slip: 0,
        })
    }

    /// Ingest one full superframe (`N` sequential ADC samples in arrival order)
    /// into `bank` with TX `phase_slip`, de-rotating each sample into its exact
    /// equivalent-time bin `k = (M * n + phase_slip) mod N`.
    pub fn ingest_superframe(
        &mut self,
        adc_samples_in_arrival_order: &[AdcCodes],
        bank: BankSelect,
        phase_slip: u32,
        clip_count_in_superframe: u32,
    ) -> Result<(), AcqError> {
        let n = self.spec.bins_per_superframe as usize;
        if adc_samples_in_arrival_order.len() != n {
            return Err(AcqError::LengthMismatch {
                expected: n,
                actual: adc_samples_in_arrival_order.len(),
            });
        }
        let target = match bank {
            BankSelect::BankA => &mut self.bank_a,
            BankSelect::BankB => &mut self.bank_b,
        };
        for (sample_idx, &code) in adc_samples_in_arrival_order.iter().enumerate() {
            let bin = self.spec.sample_to_bin(sample_idx as u32, phase_slip);
            target[bin] = target[bin]
                .checked_add(i64::from(code.0))
                .ok_or(AcqError::AccumulatorOverflow)?;
        }
        match bank {
            BankSelect::BankA => self.superframes_a = self.superframes_a.saturating_add(1),
            BankSelect::BankB => self.superframes_b = self.superframes_b.saturating_add(1),
        }
        if clip_count_in_superframe > self.clip_max {
            self.clip_max = clip_count_in_superframe;
        }
        self.last_phase_slip = phase_slip;
        Ok(())
    }

    /// Freeze an atomic snapshot only when an equal number of `Bank A` and `Bank B`
    /// superframes have completed (enforcing pair-boundary coherence).
    pub fn atomic_pair_snapshot(&self) -> Result<DualBankSnapshot, AcqError> {
        if self.superframes_a == 0 || self.superframes_a != self.superframes_b {
            return Err(AcqError::UnbalancedPairSnapshot {
                bank_a_frames: self.superframes_a,
                bank_b_frames: self.superframes_b,
            });
        }
        Ok(DualBankSnapshot {
            bank_a: self.bank_a.clone(),
            bank_b: self.bank_b.clone(),
            pair_count: self.superframes_a,
            clip_max: self.clip_max,
            last_phase_slip: self.last_phase_slip,
        })
    }
}

/// Generate sequential ADC arrival-order samples for a stationary equivalent-time
/// waveform `eq_time_codes` (length `N`) observed at TX phase slip `phase_slip`.
pub fn synthesize_vernier_superframe(
    spec: &VernierSpec,
    eq_time_codes: &[AdcCodes],
    phase_slip: u32,
) -> Result<Vec<AdcCodes>, AcqError> {
    spec.validate()?;
    let n = spec.bins_per_superframe as usize;
    if eq_time_codes.len() != n {
        return Err(AcqError::LengthMismatch {
            expected: n,
            actual: eq_time_codes.len(),
        });
    }
    let mut arrival = Vec::with_capacity(n);
    for sample_idx in 0..spec.bins_per_superframe {
        let bin = spec.sample_to_bin(sample_idx, phase_slip);
        arrival.push(eq_time_codes[bin]);
    }
    Ok(arrival)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vernier_64_63_is_exact_bijection_and_matches_5_04_gsps_121_79m() {
        let spec = VernierSpec {
            adc_clock_hz: 80_000_000.0,
            shots_per_superframe: 63,
            bins_per_superframe: 4096,
        };
        spec.validate().expect("coprime 63/4096");
        assert!((spec.equivalent_sample_rate_hz() - 5.04e9).abs() < 1.0);
        // Unambiguous range at air group index n_g = 1.000276 is ~121.787 m
        let r_max = spec.unambiguous_range_m(1.000_276);
        assert!((r_max - 121.787).abs() < 0.01, "r_max={r_max}");

        // Bijection check across multiple phase slips
        for slip in [0u32, 1, 17, 62] {
            let mut seen = vec![false; 4096];
            for n in 0..4096u32 {
                let k = spec.sample_to_bin(n, slip);
                assert!(!seen[k], "duplicate bin {k} at slip {slip}");
                seen[k] = true;
            }
            assert!(seen.iter().all(|&x| x));
        }
    }

    #[test]
    fn dual_bank_accumulator_derotates_phase_slips_bit_exactly() {
        let spec = VernierSpec {
            adc_clock_hz: 80_000_000.0,
            shots_per_superframe: 63,
            bins_per_superframe: 256,
        };
        // Ramp waveform in equivalent-time domain
        let eq_codes: Vec<AdcCodes> = (0..256_i32).map(|i| AdcCodes(i % 127)).collect();
        let mut acc = DualBankAccumulator::new(spec).expect("acc");

        for pair in 0..4u32 {
            let slip_a = (pair * 7) % 63;
            let slip_b = (pair * 7 + 3) % 63;
            let sf_a = synthesize_vernier_superframe(&spec, &eq_codes, slip_a).expect("sf a");
            let sf_b = synthesize_vernier_superframe(&spec, &eq_codes, slip_b).expect("sf b");
            acc.ingest_superframe(&sf_a, BankSelect::BankA, slip_a, 0)
                .expect("ingest a");
            // Mid-pair snapshot must refuse!
            assert!(acc.atomic_pair_snapshot().is_err());
            acc.ingest_superframe(&sf_b, BankSelect::BankB, slip_b, 2)
                .expect("ingest b");
        }

        let snap = acc.atomic_pair_snapshot().expect("balanced snapshot");
        assert_eq!(snap.pair_count, 4);
        assert_eq!(snap.clip_max, 2);
        for (i, code) in eq_codes.iter().enumerate() {
            let expected = 4 * i64::from(code.0);
            assert_eq!(snap.bank_a[i], expected);
            assert_eq!(snap.bank_b[i], expected);
        }
        let sup = snap.supervision_summary();
        assert_eq!(sup.bank_ab_max_abs_diff, 0);
        assert!(sup.any_clipping);
    }

    #[test]
    fn non_coprime_vernier_ratio_is_refused() {
        let bad = VernierSpec {
            adc_clock_hz: 80_000_000.0,
            shots_per_superframe: 64,
            bins_per_superframe: 4096,
        };
        assert!(bad.validate().is_err());
    }
}
