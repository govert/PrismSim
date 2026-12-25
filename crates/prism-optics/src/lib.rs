//! `prism-optics` — L5 active optical transport for PrismSim.
//!
//! Directly reuses upstream [`fs_render`] (minimal features) via an internal
//! [`upstream_bridge`] and emits [`prism_core::TimeResolvedIrradiance`] for
//! downstream L3 photodetection.
//!
//! Slice 1 implements:
//! - Paraxial thin-lens receiver head geometry (effective aperture minus central
//!   obscuration, field-stop FOV solid angle, encircled energy, and ambient
//!   background radiometry).
//! - Symmetric Gaussian and asymmetric Exponentially-Modified Gaussian (EMG)
//!   transmitted pulse shapes with exact unit-energy normalization via `fs_math::det`.
//! - Air group-index round-trip delay (`2 n_g R / c`), two-way Beer–Lambert
//!   extinction (`exp(-2 κ R)`), homogeneous single-scatter dust lidar return,
//!   and optional internal `t_0` reference tap superposition.

pub mod asbuilt;
pub mod dust_stray;
pub mod filter;
pub mod glass;
pub mod granular;
pub mod mc_falsifier;
pub mod sequential_overlap;
pub mod speckle;
mod upstream_bridge;

use core::fmt;
use fs_math::det;
use fs_qty::units;
use prism_core::{CoreError, SPEED_OF_LIGHT_M_S, TimeResolvedIrradiance};

/// Crate version string for provenance stamping.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Default standard-atmosphere optical group refractive index at ~658–905 nm.
pub const STANDARD_AIR_GROUP_INDEX: f64 = 1.000_276;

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
    /// Central obscuration diameter exceeded receiver aperture diameter.
    ObscurationExceedsAperture,
    /// Propagated error from [`prism_core`].
    Core(CoreError),
    /// Error surfaced by an upstream FrankenSim kernel or data loader.
    Upstream(String),
}

impl fmt::Display for OpticsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { field, value } => {
                write!(f, "invalid optical parameter {field}: {value}")
            }
            Self::ZeroBins => write!(f, "bin_count must be at least 1"),
            Self::ObscurationExceedsAperture => {
                write!(
                    f,
                    "central obscuration diameter must be smaller than aperture diameter"
                )
            }
            Self::Core(err) => write!(f, "core error: {err}"),
            Self::Upstream(msg) => write!(f, "upstream optics error: {msg}"),
        }
    }
}

impl std::error::Error for OpticsError {}

impl From<CoreError> for OpticsError {
    fn from(value: CoreError) -> Self {
        Self::Core(value)
    }
}

/// Normalized transmitted optical pulse temporal profile (`∫ p(t) dt = 1`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PulseShape {
    /// Symmetric Gaussian pulse specified by full-width at half-maximum in seconds.
    Gaussian {
        /// Pulse FWHM in seconds (`> 0`).
        fwhm_s: f64,
    },
    /// Asymmetric Exponentially-Modified Gaussian (Gaussian core convolved with
    /// causal exponential tail `exp(-t / tail_tau_s) / tail_tau_s`).
    Emg {
        /// Gaussian core standard deviation in seconds (`> 0`).
        sigma_s: f64,
        /// Exponential decay tail constant in seconds (`> 0`).
        tail_tau_s: f64,
    },
}

impl PulseShape {
    /// Validate temporal pulse parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        match *self {
            Self::Gaussian { fwhm_s } => {
                if !fwhm_s.is_finite() || fwhm_s <= 0.0 {
                    return Err(OpticsError::InvalidParameter {
                        field: "fwhm_s",
                        value: fwhm_s,
                    });
                }
            }
            Self::Emg {
                sigma_s,
                tail_tau_s,
            } => {
                if !sigma_s.is_finite() || sigma_s <= 0.0 {
                    return Err(OpticsError::InvalidParameter {
                        field: "sigma_s",
                        value: sigma_s,
                    });
                }
                if !tail_tau_s.is_finite() || tail_tau_s <= 0.0 {
                    return Err(OpticsError::InvalidParameter {
                        field: "tail_tau_s",
                        value: tail_tau_s,
                    });
                }
            }
        }
        Ok(())
    }

    /// Evaluate the normalized temporal density (`1 / s`) at offset `dt_from_origin_s`.
    #[must_use]
    pub fn density(&self, dt_from_origin_s: f64) -> f64 {
        match *self {
            Self::Gaussian { fwhm_s } => {
                let sigma = fwhm_s / (2.0 * det::sqrt(2.0 * det::ln(2.0)));
                let z = dt_from_origin_s / sigma;
                det::exp(-0.5 * z * z) / (sigma * det::sqrt(2.0 * core::f64::consts::PI))
            }
            Self::Emg {
                sigma_s,
                tail_tau_s,
            } => {
                // Exact EMG density:
                // (1 / (2 tau)) * exp((sigma^2 / (2 tau^2)) - dt / tau) * erfc((sigma / tau - dt / sigma) / sqrt(2))
                let lam = 1.0 / tail_tau_s;
                let u = (sigma_s * lam - dt_from_origin_s / sigma_s) / core::f64::consts::SQRT_2;
                let exponent = 0.5 * sigma_s * sigma_s * lam * lam - lam * dt_from_origin_s;
                if u > 26.0 || exponent < -700.0 {
                    return 0.0;
                }
                // For large positive u where exp(exponent) could overflow while erfc(u) underflows,
                // use asymptotic scaled erfc: erfc(u) ≈ exp(-u^2) / (sqrt(pi) * u).
                if exponent > 600.0 {
                    let arg = -0.5 * (dt_from_origin_s / sigma_s) * (dt_from_origin_s / sigma_s);
                    let denom = 2.0 * tail_tau_s * det::sqrt(core::f64::consts::PI) * u.max(1.0);
                    return (det::exp(arg) / denom).max(0.0);
                }
                (0.5 * lam * det::exp(exponent) * det::erfc(u)).max(0.0)
            }
        }
    }
}

/// Paraxial thin-lens receiver head specification (Slice 1 clear-aperture / coaxial obscuration).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThinLensHead {
    /// Receiver lens focal length in metres (`> 0`).
    pub focal_length_m: f64,
    /// Clear receiver aperture diameter in metres (`> 0`).
    pub rx_aperture_diameter_m: f64,
    /// Optional central obscuration diameter in metres (`>= 0`, `< rx_aperture_diameter_m`).
    pub central_obscuration_diameter_m: f64,
    /// Field stop aperture diameter in metres (`> 0`).
    pub field_stop_diameter_m: f64,
    /// Fraction of on-axis target energy encircled by the field stop in `(0, 1]`.
    pub encircled_energy: f64,
    /// Round-trip optical transmittance (lens × filter × window) in `[0, 1]`.
    pub optical_transmittance: f64,
}

impl ThinLensHead {
    /// Validate thin-lens receiver geometry.
    pub fn validate(&self) -> Result<(), OpticsError> {
        for (field, value) in [
            ("focal_length_m", self.focal_length_m),
            ("rx_aperture_diameter_m", self.rx_aperture_diameter_m),
            ("field_stop_diameter_m", self.field_stop_diameter_m),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        if !self.central_obscuration_diameter_m.is_finite()
            || self.central_obscuration_diameter_m < 0.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "central_obscuration_diameter_m",
                value: self.central_obscuration_diameter_m,
            });
        }
        if self.central_obscuration_diameter_m >= self.rx_aperture_diameter_m {
            return Err(OpticsError::ObscurationExceedsAperture);
        }
        if !(self.encircled_energy.is_finite()
            && self.encircled_energy > 0.0
            && self.encircled_energy <= 1.0)
        {
            return Err(OpticsError::InvalidParameter {
                field: "encircled_energy",
                value: self.encircled_energy,
            });
        }
        if !self.optical_transmittance.is_finite()
            || !(0.0..=1.0).contains(&self.optical_transmittance)
        {
            return Err(OpticsError::InvalidParameter {
                field: "optical_transmittance",
                value: self.optical_transmittance,
            });
        }
        Ok(())
    }

    /// Net receiver collecting aperture area `π/4 (D_rx^2 - D_obs^2)` in `m^2`.
    #[must_use]
    pub fn effective_aperture_area_m2(&self) -> f64 {
        let d_rx = self.rx_aperture_diameter_m;
        let d_obs = self.central_obscuration_diameter_m;
        0.25 * core::f64::consts::PI * (d_rx * d_rx - d_obs * d_obs)
    }

    /// Paraxial field-of-view solid angle `π/4 (d_stop / f)^2` in steradians.
    #[must_use]
    pub fn fov_solid_angle_sr(&self) -> f64 {
        let theta = self.field_stop_diameter_m / self.focal_length_m;
        0.25 * core::f64::consts::PI * theta * theta
    }

    /// Continuous background optical power entering the detector (watts) from
    /// an extended ambient scene of in-band radiance `ambient_radiance_w_sr_m2`
    /// scaled by filter out-of-band leakage factor `bg_oob_mult >= 1.0`.
    #[must_use]
    pub fn ambient_background_power_w(
        &self,
        ambient_radiance_w_sr_m2: f64,
        bg_oob_mult: f64,
    ) -> f64 {
        ambient_radiance_w_sr_m2
            * self.effective_aperture_area_m2()
            * self.fov_solid_angle_sr()
            * self.optical_transmittance
            * bg_oob_mult
    }
}

/// Extended Slice 1 thin-lens active ToF lidar scene specification supporting
/// air group index, EMG/Gaussian pulse shape, two-way Beer–Lambert dust extinction,
/// homogeneous single-scatter foreground backscatter, internal `t_0` tap, and
/// continuous ambient background flux.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ActiveLidarScene {
    /// Receiver thin-lens geometry.
    pub head: ThinLensHead,
    /// Transmitted optical pulse energy in joules (`> 0`).
    pub pulse_energy_j: f64,
    /// Temporal pulse profile (Gaussian or asymmetric EMG).
    pub pulse_shape: PulseShape,
    /// Center wavelength in metres (`> 0`).
    pub wavelength_m: f64,
    /// Air optical group refractive index (`>= 1.0`).
    pub air_group_index: f64,
    /// One-way range to planar Lambertian target in metres (`> 0`).
    pub target_range_m: f64,
    /// Hemispherical target albedo in `[0, 1]`.
    pub target_reflectance: f64,
    /// Homogeneous atmospheric extinction coefficient `κ` in `1 / m` (`>= 0`).
    pub dust_extinction_m_inv: f64,
    /// Lidar ratio `S = κ / β` in steradians (`> 0`; used when `dust_extinction_m_inv > 0`).
    pub dust_lidar_ratio_sr: f64,
    /// Minimum range in metres where geometric overlap admits foreground dust scatter (`> 0`).
    pub overlap_start_range_m: f64,
    /// Optional internal `t_0` reference tap optical fraction (`>= 0`).
    pub t0_tap_fraction: f64,
    /// Optional internal `t_0` reference tap optical delay in seconds (`>= 0`).
    pub t0_tap_delay_s: f64,
    /// Continuous ambient in-band scene radiance in `W / (sr · m^2)` (`>= 0`).
    pub ambient_radiance_w_sr_m2: f64,
    /// Out-of-band filter leakage multiplier (`>= 1.0`).
    pub bg_oob_mult: f64,
    /// Start timestamp of bin 0 in seconds.
    pub t0_s: f64,
    /// Uniform time bin width in seconds (`> 0`).
    pub dt_s: f64,
    /// Number of time bins (`>= 1`).
    pub bin_count: usize,
}

impl ActiveLidarScene {
    /// Validate all scene parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        self.head.validate()?;
        self.pulse_shape.validate()?;
        for (field, value) in [
            ("pulse_energy_j", self.pulse_energy_j),
            ("wavelength_m", self.wavelength_m),
            ("target_range_m", self.target_range_m),
            ("dust_lidar_ratio_sr", self.dust_lidar_ratio_sr),
            ("overlap_start_range_m", self.overlap_start_range_m),
            ("dt_s", self.dt_s),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        if !self.air_group_index.is_finite() || self.air_group_index < 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "air_group_index",
                value: self.air_group_index,
            });
        }
        if !self.target_reflectance.is_finite() || !(0.0..=1.0).contains(&self.target_reflectance) {
            return Err(OpticsError::InvalidParameter {
                field: "target_reflectance",
                value: self.target_reflectance,
            });
        }
        for (field, value) in [
            ("dust_extinction_m_inv", self.dust_extinction_m_inv),
            ("t0_tap_fraction", self.t0_tap_fraction),
            ("t0_tap_delay_s", self.t0_tap_delay_s),
            ("ambient_radiance_w_sr_m2", self.ambient_radiance_w_sr_m2),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        if !self.bg_oob_mult.is_finite() || self.bg_oob_mult < 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "bg_oob_mult",
                value: self.bg_oob_mult,
            });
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

    /// Round-trip time-of-flight to the target in seconds (`2 n_g R / c`).
    #[must_use]
    pub fn target_tof_s(&self) -> f64 {
        2.0 * self.air_group_index * self.target_range_m / SPEED_OF_LIGHT_M_S
    }

    /// Two-way atmospheric Beer–Lambert transmission `exp(-2 κ R)`.
    #[must_use]
    pub fn two_way_transmission(&self, range_m: f64) -> f64 {
        det::exp(-2.0 * self.dust_extinction_m_inv * range_m)
    }

    /// Analytic target return optical energy in joules (excluding tap, dust, and ambient).
    #[must_use]
    pub fn analytic_target_energy_j(&self) -> f64 {
        let brdf = upstream_bridge::lambertian_brdf_sr_inv(self.target_reflectance);
        let a_rx = self.head.effective_aperture_area_m2();
        let solid_angle = a_rx / (self.target_range_m * self.target_range_m);
        self.pulse_energy_j
            * self.head.optical_transmittance
            * self.head.encircled_energy
            * brdf
            * solid_angle
            * self.two_way_transmission(self.target_range_m)
    }

    /// Simulate the full time-resolved optical return waveform (target + internal `t_0` tap
    /// + single-scatter homogeneous dust foreground + continuous ambient background).
    pub fn simulate(&self) -> Result<TimeResolvedIrradiance, OpticsError> {
        self.validate()?;

        let e_target = self.analytic_target_energy_j();
        let t_target = self.target_tof_s();
        let e_tap = self.pulse_energy_j * self.t0_tap_fraction;
        let bg_w = self
            .head
            .ambient_background_power_w(self.ambient_radiance_w_sr_m2, self.bg_oob_mult);

        let a_rx = self.head.effective_aperture_area_m2();
        let c_eff = SPEED_OF_LIGHT_M_S / (2.0 * self.air_group_index);
        let beta = self.dust_extinction_m_inv / self.dust_lidar_ratio_sr;

        let mut watts = Vec::with_capacity(self.bin_count);
        for idx in 0..self.bin_count {
            let t = self.t0_s + (idx as f64 + 0.5) * self.dt_s;
            let mut p = bg_w + e_target * self.pulse_shape.density(t - t_target);
            if e_tap > 0.0 {
                p += e_tap * self.pulse_shape.density(t - self.t0_tap_delay_s);
            }
            if beta > 0.0 && t > 0.0 {
                let r = c_eff * t;
                if r >= self.overlap_start_range_m && r <= self.target_range_m {
                    // Single-scatter lidar equation for a thin slab of thickness c_eff * dt:
                    let p_dust = self.pulse_energy_j
                        * c_eff
                        * self.head.optical_transmittance
                        * (a_rx / (r * r))
                        * beta
                        * self.two_way_transmission(r);
                    p += p_dust;
                }
            }
            watts.push(p.max(0.0));
        }

        Ok(TimeResolvedIrradiance::new(
            units::seconds(self.t0_s),
            units::seconds(self.dt_s),
            units::meters(self.wavelength_m),
            watts,
        )?)
    }
}

/// Slice 1 thin-lens semi-analytic single-scatter lidar return specification (simplified baseline).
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
    let shape = PulseShape::Gaussian {
        fwhm_s: spec.pulse_fwhm_s,
    };

    let mut watts = Vec::with_capacity(spec.bin_count);
    for idx in 0..spec.bin_count {
        let t = spec.t0_s + (idx as f64 + 0.5) * spec.dt_s;
        watts.push((e_rx * shape.density(t - t_peak)).max(0.0));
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

    #[test]
    fn emg_pulse_conserves_unit_area_and_shifts_mean_by_tail_tau() {
        let shape = PulseShape::Emg {
            sigma_s: 0.6e-9,
            tail_tau_s: 1.2e-9,
        };
        let dt = 0.05e-9;
        let mut area = 0.0;
        let mut mean_t = 0.0;
        for i in -200..=600 {
            let t = f64::from(i) * dt;
            let p = shape.density(t);
            area += p * dt;
            mean_t += t * p * dt;
        }
        assert!((area - 1.0).abs() < 1.0e-5, "emg area={area}");
        // Exact EMG mean is +tail_tau_s = 1.2 ns!
        assert!((mean_t - 1.2e-9).abs() < 1.0e-11, "emg mean_t={mean_t}");
    }

    #[test]
    fn active_lidar_scene_applies_group_index_beer_lambert_tap_and_background() {
        let head = ThinLensHead {
            focal_length_m: 0.050,
            rx_aperture_diameter_m: 0.022,
            central_obscuration_diameter_m: 0.003,
            field_stop_diameter_m: 200.0e-6,
            encircled_energy: 0.90,
            optical_transmittance: 0.65,
        };
        let scene = ActiveLidarScene {
            head,
            pulse_energy_j: 0.6e-9,
            pulse_shape: PulseShape::Emg {
                sigma_s: 0.7e-9,
                tail_tau_s: 0.5e-9,
            },
            wavelength_m: 658.0e-9,
            air_group_index: STANDARD_AIR_GROUP_INDEX,
            target_range_m: 50.0,
            target_reflectance: 0.02,
            dust_extinction_m_inv: 0.016,
            dust_lidar_ratio_sr: 30.0,
            overlap_start_range_m: 1.0,
            t0_tap_fraction: 3.1e-8,
            t0_tap_delay_s: 2.0e-9,
            ambient_radiance_w_sr_m2: 1.0,
            bg_oob_mult: 1.5,
            t0_s: 0.0,
            dt_s: 0.2e-9,
            bin_count: 2000,
        };
        let wf = scene.simulate().expect("simulate active scene");
        assert!(wf.total_energy().value() > scene.analytic_target_energy_j());

        // Compare air-index delay against vacuum delay: 50 m -> ~13.8 mm -> ~92 ps extra round-trip
        let vacuum_tof = 2.0 * scene.target_range_m / SPEED_OF_LIGHT_M_S;
        let delta_tof = scene.target_tof_s() - vacuum_tof;
        assert!(
            (delta_tof - 92.06e-12).abs() < 1.0e-12,
            "delta_tof={delta_tof}"
        );
    }
}
