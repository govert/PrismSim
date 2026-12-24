//! `prism-core` — L1 bedrock types for PrismSim.
//!
//! Provides detection-stage count tags over FrankenSim's 6-base [`fs_qty`],
//! 300–1200 nm spectral curves and physical illuminants ([`spectra`]),
//! deterministic discrete photon-counting and speckle RNG over
//! [`fs_rand::Stream`] ([`rng`]), pure hierarchical imperfect-component and
//! statistical reliability contracts ([`imperfection`]), and the pure
//! [`TimeResolvedIrradiance`] data contract shared between L5 optical transport
//! and L3 photodetection.

pub mod imperfection;
pub mod rng;
pub mod spectra;

use core::fmt;
use fs_qty::{Energy, Length, Time, units};

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Exact SI 2019 Planck constant in J·s.
pub const PLANCK_H_J_S: f64 = 6.626_070_15e-34;

/// Exact SI 2019 speed of light in vacuum in m/s.
pub const SPEED_OF_LIGHT_M_S: f64 = 299_792_458.0;

/// Exact SI 2019 Boltzmann constant in J/K.
pub const BOLTZMANN_K_J_K: f64 = 1.380_649e-23;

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
    /// Two time-resolved waveforms had incompatible grids or wavelengths.
    IncompatibleWaveforms(&'static str),
    /// A spectral curve or wavelength grid violated monotonicity or length invariants.
    InvalidSpectrum(&'static str),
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
            Self::IncompatibleWaveforms(msg) => write!(f, "incompatible waveforms: {msg}"),
            Self::InvalidSpectrum(msg) => write!(f, "invalid spectrum: {msg}"),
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

    /// Superpose a constant non-negative background optical power (in watts) onto every bin.
    pub fn with_constant_background_w(&self, background_w: f64) -> Result<Self, CoreError> {
        if !background_w.is_finite() || background_w < 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "background_w",
                value: background_w,
            });
        }
        let watts = self.watts.iter().map(|&w| w + background_w).collect();
        Self::new(self.t0, self.dt, self.wavelength, watts)
    }

    /// Superpose another time-aligned waveform (e.g. signal + stray + foreground dust).
    pub fn superpose(&self, other: &Self) -> Result<Self, CoreError> {
        if self.len() != other.len() {
            return Err(CoreError::IncompatibleWaveforms("bin count mismatch"));
        }
        if (self.t0.value() - other.t0.value()).abs() > 1.0e-18
            || (self.dt.value() - other.dt.value()).abs() > 1.0e-18
        {
            return Err(CoreError::IncompatibleWaveforms("time grid mismatch"));
        }
        if (self.wavelength.value() - other.wavelength.value()).abs() > 1.0e-15 {
            return Err(CoreError::IncompatibleWaveforms("wavelength mismatch"));
        }
        let watts = self
            .watts
            .iter()
            .zip(other.watts.iter())
            .map(|(&a, &b)| a + b)
            .collect();
        Self::new(self.t0, self.dt, self.wavelength, watts)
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

        let bg = wf.with_constant_background_w(0.5e-3).expect("bg");
        let combined = wf.superpose(&bg).expect("superpose");
        assert!(
            (combined.total_energy().value() - (expected_energy * 2.0 + 2.0e-12)).abs() < 1.0e-24
        );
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
