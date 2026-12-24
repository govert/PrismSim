//! `prism-photodet` — L3 photodetection models for PrismSim.
//!
//! Provides:
//! - [`model`]: physical 2D microcell SiPM/SPAD model (`V_br(T)`, `V_ov` laws,
//!   series-resistor anode droop, and exact short-pulse saturation / first-arrival walk).
//! - [`campbell`]: exact `[S]` Campbell cumulants and [`fs_fft`]-backed characteristic
//!   function inversion (`FFT-CF`) for rail-clipped and non-Gaussian regimes.
//! - [`mc_auditor`]: independent `[F]` Philox-keyed per-cell event Monte Carlo auditor
//!   with cell recovery memory, Borel prompt crosstalk, and Hawkes afterpulsing.

pub mod campbell;
pub mod mc_auditor;
pub mod model;

pub use campbell::{
    CampbellMoments, ClippedMoments, FftCfDistribution, borel_pmf_table, borel_raw_moments,
    campbell_cumulants, gaussian_impulse_kernel, invert_bin_fft_cf,
};
pub use mc_auditor::{EventMcAuditReport, EventMcConfig, run_event_mc_audit};
pub use model::{SipmOperatingPoint, SipmSpec, saturate_short_pulse_bins};

use core::fmt;
use prism_core::{Avalanches, TimeResolvedIrradiance};

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Structured validation errors for photodetector specifications.
#[derive(Debug, Clone, PartialEq)]
pub enum PhotodetError {
    /// A detector parameter was non-finite or outside its physical domain.
    InvalidParameter {
        /// Human-readable parameter name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// Detector requires at least one microcell.
    ZeroMicrocells,
}

impl fmt::Display for PhotodetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid detector parameter {field}: {value}")
            }
            Self::ZeroMicrocells => write!(f, "microcell_count must be at least 1"),
        }
    }
}

impl std::error::Error for PhotodetError {}

/// Validated photodetector specification for linear mean-field expected-current mode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DetectorSpec {
    /// Photon detection efficiency in `[0, 1]`.
    pub pde: f64,
    /// Number of independent microcells (`>= 1`).
    pub microcell_count: u32,
    /// Aggregate dark count rate in Hz (`>= 0`).
    pub dark_count_rate_hz: f64,
    /// Delivered charge per triggered avalanche in coulombs (`> 0`).
    pub single_cell_charge_c: f64,
}

impl DetectorSpec {
    /// Validate all detector parameters against physical bounds.
    pub fn validate(&self) -> Result<(), PhotodetError> {
        if !self.pde.is_finite() || !(0.0..=1.0).contains(&self.pde) {
            return Err(PhotodetError::InvalidParameter {
                field: "pde",
                value: self.pde,
            });
        }
        if self.microcell_count == 0 {
            return Err(PhotodetError::ZeroMicrocells);
        }
        if !self.dark_count_rate_hz.is_finite() || self.dark_count_rate_hz < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "dark_count_rate_hz",
                value: self.dark_count_rate_hz,
            });
        }
        if !self.single_cell_charge_c.is_finite() || self.single_cell_charge_c <= 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "single_cell_charge_c",
                value: self.single_cell_charge_c,
            });
        }
        Ok(())
    }
}

/// Time-binned expected detector response aligned to an incident irradiance grid.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectorCurrentTrace {
    /// Uniform bin width in seconds.
    pub dt_s: f64,
    /// Expected avalanche count per bin.
    pub mean_avalanches: Vec<Avalanches>,
    /// Expected output photocurrent in amperes per bin.
    pub current_a: Vec<f64>,
}

impl DetectorCurrentTrace {
    /// Total expected avalanche count over the trace.
    #[must_use]
    pub fn total_avalanches(&self) -> Avalanches {
        Avalanches(self.mean_avalanches.iter().map(|a| a.0).sum())
    }

    /// Total integrated charge in coulombs over the trace.
    #[must_use]
    pub fn total_charge_c(&self) -> f64 {
        self.current_a.iter().copied().sum::<f64>() * self.dt_s
    }
}

/// Evaluate the deterministic linear-mode expected current spine.
pub fn simulate_expected_current(
    irradiance: &TimeResolvedIrradiance,
    spec: &DetectorSpec,
) -> Result<DetectorCurrentTrace, PhotodetError> {
    spec.validate()?;
    let dt_s = irradiance.dt().value();
    let dark_per_bin = spec.dark_count_rate_hz * dt_s;
    let mut mean_avalanches = Vec::with_capacity(irradiance.len());
    let mut current_a = Vec::with_capacity(irradiance.len());

    for idx in 0..irradiance.len() {
        let n_av = spec.pde * irradiance.bin_mean_photons(idx).0 + dark_per_bin;
        mean_avalanches.push(Avalanches(n_av));
        current_a.push(n_av * spec.single_cell_charge_c / dt_s);
    }

    Ok(DetectorCurrentTrace {
        dt_s,
        mean_avalanches,
        current_a,
    })
}

/// Convert an incident [`TimeResolvedIrradiance`] into primary per-bin photoelectron
/// expectations for a solved [`SipmOperatingPoint`], including steady dark counts.
#[must_use]
pub fn primary_photoelectrons_per_bin(
    irradiance: &TimeResolvedIrradiance,
    op: &SipmOperatingPoint,
) -> Vec<f64> {
    let dt_s = irradiance.dt().value();
    let dark = op.dcr_hz * dt_s;
    let eff_pde = op.pde * op.steady_active_cell_fraction;
    (0..irradiance.len())
        .map(|i| eff_pde * irradiance.bin_mean_photons(i).0 + dark)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fs_qty::units;

    #[test]
    fn charge_conservation_holds_on_linear_spine() {
        let wf = TimeResolvedIrradiance::new(
            units::seconds(0.0),
            units::seconds(1.0e-9),
            units::meters(905.0e-9),
            vec![1.0e-3, 2.0e-3, 1.0e-3],
        )
        .expect("valid waveform");

        let spec = DetectorSpec {
            pde: 0.15,
            microcell_count: 1024,
            dark_count_rate_hz: 1.0e5,
            single_cell_charge_c: 1.602_176_634e-13,
        };

        let trace = simulate_expected_current(&wf, &spec).expect("valid trace");
        let expected_avalanches =
            spec.pde * wf.total_mean_photons().0 + spec.dark_count_rate_hz * 3.0e-9;
        let expected_charge = expected_avalanches * spec.single_cell_charge_c;

        assert!((trace.total_avalanches().0 - expected_avalanches).abs() <= 1.0e-9);
        assert!((trace.total_charge_c() - expected_charge).abs() <= 1.0e-22);
    }

    #[test]
    fn invalid_detector_spec_is_rejected() {
        let bad = DetectorSpec {
            pde: 1.5,
            microcell_count: 64,
            dark_count_rate_hz: 0.0,
            single_cell_charge_c: 1.0e-13,
        };
        assert!(bad.validate().is_err());
    }
}
