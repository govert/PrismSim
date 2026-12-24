//! `prism-optics` — L5 active optical transport for PrismSim.
//!
//! Directly reuses upstream [`fs_render`] (minimal features) via an internal
//! [`upstream_bridge`] and emits [`prism_core::TimeResolvedIrradiance`] for
//! downstream L3 photodetection.

mod upstream_bridge;

use core::fmt;
use fs_math::det;
use fs_qty::units;
use prism_core::{CoreError, SPEED_OF_LIGHT_M_S, TimeResolvedIrradiance};

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Structured validation errors for active optical transport.
#[derive(Debug, Clone, PartialEq)]
pub enum OpticsError {
    /// A physical parameter was non-finite or outside its valid domain.
    InvalidParameter {
        /// Human-readable field name.
        field: &'static str,
        /// Rejected value.
        value: f64,
    },
    /// Time grid requires at least one bin.
    ZeroBins,
    /// Propagated error from [`prism_core`].
    Core(CoreError),
}

impl fmt::Display for OpticsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid optical parameter {field}: {value}")
            }
            Self::ZeroBins => write!(f, "bin_count must be at least 1"),
            Self::Core(err) => write!(f, "core error: {err}"),
        }
    }
}

impl std::error::Error for OpticsError {}

impl From<CoreError> for OpticsError {
    fn from(value: CoreError) -> Self {
        Self::Core(value)
    }
}

/// Slice 1 thin-lens semi-analytic single-scatter lidar return specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SingleScatterSpec {
    /// Transmitted optical pulse energy in joules (`> 0`).
    pub pulse_energy_j: f64,
    /// Gaussian pulse full-width at half-maximum in seconds (`> 0`).
    pub pulse_fwhm_s: f64,
    /// Center wavelength in metres (`> 0`).
    pub wavelength_m: f64,
    /// One-way range to planar Lambertian target in metres (`> 0`).
    pub target_range_m: f64,
    /// Hemispherical target albedo in `[0, 1]`.
    pub target_reflectance: f64,
    /// Effective receiver collecting aperture area in m^2 (`> 0`).
    pub rx_aperture_area_m2: f64,
    /// Round-trip optical transmittance in `[0, 1]`.
    pub optical_transmittance: f64,
    /// Start timestamp of bin 0 in seconds.
    pub t0_s: f64,
    /// Uniform time bin width in seconds (`> 0`).
    pub dt_s: f64,
    /// Number of time bins (`>= 1`).
    pub bin_count: usize,
}

impl SingleScatterSpec {
    /// Validate all physical inputs.
    pub fn validate(&self) -> Result<(), OpticsError> {
        let positive = [
            ("pulse_energy_j", self.pulse_energy_j),
            ("pulse_fwhm_s", self.pulse_fwhm_s),
            ("wavelength_m", self.wavelength_m),
            ("target_range_m", self.target_range_m),
            ("rx_aperture_area_m2", self.rx_aperture_area_m2),
            ("dt_s", self.dt_s),
        ];
        for (field, value) in positive {
            if !value.is_finite() || value <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        let unit_interval = [
            ("target_reflectance", self.target_reflectance),
            ("optical_transmittance", self.optical_transmittance),
        ];
        for (field, value) in unit_interval {
            if !value.is_finite() || !(0.0..=1.0).contains(&value) {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        if !self.t0_s.is_finite() {
            return Err(OpticsError::InvalidParameter {
                field: "t0_s",
                value: self.t0_s,
            });
        }
        if self.bin_count == 0 {
            return Err(OpticsError::ZeroBins);
        }
        Ok(())
    }

    /// Expected analytic received optical energy in joules for the unity-overlap
    /// clear-air single-scatter lidar equation.
    #[must_use]
    pub fn analytic_received_energy_j(&self) -> f64 {
        let brdf = upstream_bridge::lambertian_brdf_sr_inv(self.target_reflectance);
        let solid_angle = self.rx_aperture_area_m2 / (self.target_range_m * self.target_range_m);
        self.pulse_energy_j * self.optical_transmittance * brdf * solid_angle
    }

    /// Round-trip vacuum time-of-flight peak timestamp in seconds (`2R / c`).
    #[must_use]
    pub fn round_trip_tof_s(&self) -> f64 {
        2.0 * self.target_range_m / SPEED_OF_LIGHT_M_S
    }
}

/// Evaluate the Slice 1 semi-analytic single-scatter transient return waveform.
pub fn simulate_single_scatter_return(
    spec: &SingleScatterSpec,
) -> Result<TimeResolvedIrradiance, OpticsError> {
    spec.validate()?;

    let e_rx = spec.analytic_received_energy_j();
    let t_peak = spec.round_trip_tof_s();
    let sigma = spec.pulse_fwhm_s / (2.0 * det::sqrt(2.0 * det::ln(2.0)));
    let inv_norm = 1.0 / (sigma * det::sqrt(2.0 * core::f64::consts::PI));

    let mut watts = Vec::with_capacity(spec.bin_count);
    for idx in 0..spec.bin_count {
        let t = spec.t0_s + (idx as f64 + 0.5) * spec.dt_s;
        let z = (t - t_peak) / sigma;
        let power = e_rx * inv_norm * det::exp(-0.5 * z * z);
        watts.push(power.max(0.0));
    }

    Ok(TimeResolvedIrradiance::new(
        units::seconds(spec.t0_s),
        units::seconds(spec.dt_s),
        units::meters(spec.wavelength_m),
        watts,
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_scatter_conserves_analytic_lidar_energy() {
        let spec = SingleScatterSpec {
            pulse_energy_j: 1.0e-7,
            pulse_fwhm_s: 4.0e-9,
            wavelength_m: 905.0e-9,
            target_range_m: 15.0,
            target_reflectance: 0.5,
            rx_aperture_area_m2: 1.0e-4,
            optical_transmittance: 0.8,
            t0_s: 0.0,
            dt_s: 0.25e-9,
            bin_count: 800,
        };
        let wf = simulate_single_scatter_return(&spec).expect("simulate");
        let analytic = spec.analytic_received_energy_j();
        let numeric = wf.total_energy().value();
        let rel_err = (numeric - analytic).abs() / analytic;
        assert!(rel_err < 1.0e-6, "rel_err={rel_err} exceeded 1e-6");

        let (peak_idx, _) = wf
            .watts()
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.total_cmp(b))
            .expect("non-empty");
        let peak_t = wf.bin_center_time(peak_idx).value();
        assert!((peak_t - spec.round_trip_tof_s()).abs() <= spec.dt_s);
    }
}
