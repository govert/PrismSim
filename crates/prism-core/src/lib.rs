//! `prism-core` — L1 bedrock types for PrismSim.
//!
//! Provides detection-stage count tags over FrankenSim's 6-base [`fs_qty`],
//! deterministic RNG helpers over [`fs_rand::Stream`], and the pure
//! [`TimeResolvedIrradiance`] data contract shared between L5 optical transport
//! and L3 photodetection.

use core::fmt;
use fs_qty::{Energy, Length, Time, units};

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Exact SI 2019 Planck constant in J·s.
pub const PLANCK_H_J_S: f64 = 6.626_070_15e-34;

/// Exact SI 2019 speed of light in vacuum in m/s.
pub const SPEED_OF_LIGHT_M_S: f64 = 299_792_458.0;

/// Structured validation errors for `prism-core` primitives.
#[derive(Debug, Clone, PartialEq)]
pub enum CoreError {
    /// A required physical quantity was NaN, infinite, or out of domain.
    InvalidQuantity {
        /// Human-readable field identifier.
        field: &'static str,
        /// Rejected scalar value.
        value: f64,
    },
    /// A waveform had zero time bins.
    EmptyWaveform,
}

impl fmt::Display for CoreError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidQuantity { field, value } => {
                write!(f, "invalid {field}: {value}")
            }
            Self::EmptyWaveform => {
                write!(f, "time-resolved waveform must contain at least one bin")
            }
        }
    }
}

impl std::error::Error for CoreError {}

/// Solid angle in steradians.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct SolidAngle(f64);

impl SolidAngle {
    /// Construct a validated non-negative finite solid angle in steradians.
    pub fn steradians(sr: f64) -> Result<Self, CoreError> {
        if !sr.is_finite() || sr < 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "solid_angle_sr",
                value: sr,
            });
        }
        Ok(Self(sr))
    }

    /// Return the value in steradians.
    #[must_use]
    pub const fn as_sr(self) -> f64 {
        self.0
    }
}

/// Detection-stage count: incident optical photons (mean or realized).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Photons(pub f64);

/// Detection-stage count: primary photoelectrons generated in the detector.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct PhotoElectrons(pub f64);

/// Detection-stage count: triggered avalanche / microcell events.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Avalanches(pub f64);

/// Detection-stage count: signed integer ADC output code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct AdcCodes(pub i32);

/// Pure, immutable time-binned incident optical power waveform at a detector plane.
///
/// Sits at L1 so L5 optical transport (`prism-optics`) produces it and L3
/// detection (`prism-photodet`) consumes it with zero layer-rule violations.
#[derive(Debug, Clone, PartialEq)]
pub struct TimeResolvedIrradiance {
    t0: Time,
    dt: Time,
    wavelength: Length,
    watts: Vec<f64>,
}

impl TimeResolvedIrradiance {
    /// Construct a validated time-resolved optical power waveform.
    pub fn new(t0: Time, dt: Time, wavelength: Length, watts: Vec<f64>) -> Result<Self, CoreError> {
        if !t0.value().is_finite() {
            return Err(CoreError::InvalidQuantity {
                field: "t0_s",
                value: t0.value(),
            });
        }
        if !dt.value().is_finite() || dt.value() <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "dt_s",
                value: dt.value(),
            });
        }
        if !wavelength.value().is_finite() || wavelength.value() <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "wavelength_m",
                value: wavelength.value(),
            });
        }
        if watts.is_empty() {
            return Err(CoreError::EmptyWaveform);
        }
        for &w in &watts {
            if !w.is_finite() || w < 0.0 {
                return Err(CoreError::InvalidQuantity {
                    field: "watts",
                    value: w,
                });
            }
        }
        Ok(Self {
            t0,
            dt,
            wavelength,
            watts,
        })
    }

    /// Start timestamp of bin 0.
    #[must_use]
    pub const fn t0(&self) -> Time {
        self.t0
    }

    /// Uniform bin width.
    #[must_use]
    pub const fn dt(&self) -> Time {
        self.dt
    }

    /// Center optical wavelength.
    #[must_use]
    pub const fn wavelength(&self) -> Length {
        self.wavelength
    }

    /// Incident optical power in watts for each time bin.
    #[must_use]
    pub fn watts(&self) -> &[f64] {
        &self.watts
    }

    /// Number of time bins.
    #[must_use]
    pub fn len(&self) -> usize {
        self.watts.len()
    }

    /// Returns `true` if the waveform has zero bins (always `false` for validated instances).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.watts.is_empty()
    }

    /// Center timestamp of bin `index`.
    #[must_use]
    pub fn bin_center_time(&self, index: usize) -> Time {
        units::seconds(self.t0.value() + (index as f64 + 0.5) * self.dt.value())
    }

    /// Single-photon energy `h * c / lambda` in joules.
    #[must_use]
    pub fn photon_energy(&self) -> Energy {
        units::joules(PLANCK_H_J_S * SPEED_OF_LIGHT_M_S / self.wavelength.value())
    }

    /// Total integrated optical energy across all bins.
    #[must_use]
    pub fn total_energy(&self) -> Energy {
        let sum_w: f64 = self.watts.iter().copied().sum();
        units::joules(sum_w * self.dt.value())
    }

    /// Mean photon count in bin `index`.
    #[must_use]
    pub fn bin_mean_photons(&self, index: usize) -> Photons {
        let e_bin = self.watts[index] * self.dt.value();
        Photons(e_bin / self.photon_energy().value())
    }

    /// Total integrated mean photon count across all bins.
    #[must_use]
    pub fn total_mean_photons(&self) -> Photons {
        Photons(self.total_energy().value() / self.photon_energy().value())
    }
}

/// Deterministic photon-counting RNG facade keyed by [`fs_rand::StreamKey`].
pub mod rng {
    use fs_rand::{Stream, StreamKey};

    /// Derive a fresh deterministic [`Stream`] at index 0 for a logical PrismSim kernel.
    #[must_use]
    pub fn stream_for(seed: u64, kernel: u32, tile: u32) -> Stream {
        StreamKey { seed, kernel, tile }.stream()
    }

    /// Draw a single deterministic `f64` in `[0, 1)` from `stream`.
    pub fn next_unit_f64(stream: &mut Stream) -> f64 {
        stream.next_f64()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn irradiance_energy_and_photon_conservation() {
        let wf = TimeResolvedIrradiance::new(
            units::seconds(0.0),
            units::seconds(1.0e-9),
            units::meters(905.0e-9),
            vec![0.0, 1.0e-3, 2.0e-3, 1.0e-3],
        )
        .expect("valid waveform");

        let expected_energy = 4.0e-12;
        assert!((wf.total_energy().value() - expected_energy).abs() <= 1.0e-24);

        let e_photon = PLANCK_H_J_S * SPEED_OF_LIGHT_M_S / 905.0e-9;
        let expected_photons = expected_energy / e_photon;
        assert!((wf.total_mean_photons().0 - expected_photons).abs() <= 1.0e-6);
    }

    #[test]
    fn irradiance_rejects_invalid_inputs() {
        assert!(
            TimeResolvedIrradiance::new(
                units::seconds(0.0),
                units::seconds(0.0),
                units::meters(905.0e-9),
                vec![1.0],
            )
            .is_err()
        );
        assert!(
            TimeResolvedIrradiance::new(
                units::seconds(0.0),
                units::seconds(1.0e-9),
                units::meters(905.0e-9),
                vec![],
            )
            .is_err()
        );
        assert!(
            TimeResolvedIrradiance::new(
                units::seconds(0.0),
                units::seconds(1.0e-9),
                units::meters(905.0e-9),
                vec![-0.1],
            )
            .is_err()
        );
    }

    #[test]
    fn rng_stream_is_deterministic() {
        let mut a = rng::stream_for(42, 1, 0);
        let mut b = rng::stream_for(42, 1, 0);
        assert_eq!(
            rng::next_unit_f64(&mut a).to_bits(),
            rng::next_unit_f64(&mut b).to_bits()
        );
    }
}
