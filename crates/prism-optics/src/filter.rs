//! Spectral bandpass filter `T(lambda, theta)` with angle-tuned blue-shift,
//! tilt-wavemeter inversion, out-of-band (OOB) NIR leakage auditing against
//! realistic ambient spectra, and exact normal-incidence thin-film Airy Fresnel
//! reflectance.

use crate::OpticsError;
use fs_math::det;
use prism_core::spectra::{
    LineSpectrum, SPECTRUM_MAX_M, SPECTRUM_MIN_M, SpectralCurve, uniform_wavelength_grid,
};

/// Dielectric interference bandpass filter specification with explicit visible
/// and NIR out-of-band blocking grades.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BandpassFilterCard {
    /// Normal-incidence center wavelength `lambda_0` in metres (`> 0`).
    pub center_wavelength_m: f64,
    /// Passband full-width at half-maximum in metres (`> 0`).
    pub fwhm_m: f64,
    /// Peak passband transmittance in `(0, 1]`.
    pub peak_transmittance: f64,
    /// Effective spacer refractive index `n_eff` (`>= 1.0`, typically `1.8–2.1`).
    pub effective_index: f64,
    /// Super-Gaussian passband shape order `p >= 1.0` (`1.0` = Gaussian, `3.0` = flat-top).
    pub super_gaussian_order: f64,
    /// Out-of-band blocking optical density below `blocking_cutoff_m` (`>= 0`).
    pub blocking_od_vis: f64,
    /// Out-of-band blocking optical density at/above `blocking_cutoff_m` (`>= 0`).
    pub blocking_od_nir: f64,
    /// Wavelength transition between visible and NIR blocking regimes in metres
    /// (commonly `900e-9`, where many low-cost visible filters lose blocking).
    pub blocking_cutoff_m: f64,
}

impl BandpassFilterCard {
    /// Validate filter parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        for (field, val) in [
            ("center_wavelength_m", self.center_wavelength_m),
            ("fwhm_m", self.fwhm_m),
            ("blocking_cutoff_m", self.blocking_cutoff_m),
        ] {
            if !val.is_finite() || val <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        if !self.peak_transmittance.is_finite()
            || self.peak_transmittance <= 0.0
            || self.peak_transmittance > 1.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "peak_transmittance",
                value: self.peak_transmittance,
            });
        }
        if !self.effective_index.is_finite() || self.effective_index < 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "effective_index",
                value: self.effective_index,
            });
        }
        if !self.super_gaussian_order.is_finite() || self.super_gaussian_order < 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "super_gaussian_order",
                value: self.super_gaussian_order,
            });
        }
        for (field, val) in [
            ("blocking_od_vis", self.blocking_od_vis),
            ("blocking_od_nir", self.blocking_od_nir),
        ] {
            if !val.is_finite() || val < 0.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        Ok(())
    }

    /// Angle-tuned passband center wavelength `lambda(theta) = lambda_0 * sqrt(1 - sin^2(theta) / n_eff^2)`.
    #[must_use]
    pub fn shifted_center_wavelength_m(&self, aoi_rad: f64) -> f64 {
        let sin_t = det::sin(aoi_rad);
        let ratio = sin_t / self.effective_index;
        self.center_wavelength_m * det::sqrt((1.0 - ratio * ratio).max(0.0))
    }

    /// Solve the incidence angle `theta` in `[0, pi/2]` that shifts this filter's
    /// peak onto `target_wavelength_m <= center_wavelength_m`.
    pub fn solve_peak_tilt_rad(&self, target_wavelength_m: f64) -> Result<f64, OpticsError> {
        self.validate()?;
        if !target_wavelength_m.is_finite()
            || target_wavelength_m <= 0.0
            || target_wavelength_m > self.center_wavelength_m
        {
            return Err(OpticsError::InvalidParameter {
                field: "target_wavelength_m",
                value: target_wavelength_m,
            });
        }
        let ratio = target_wavelength_m / self.center_wavelength_m;
        let sin_theta = self.effective_index * det::sqrt((1.0 - ratio * ratio).max(0.0));
        if sin_theta > 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "target_wavelength_m",
                value: target_wavelength_m,
            });
        }
        Ok(det::asin(sin_theta))
    }

    /// Evaluate filter transmittance `T(lambda, theta)` in `[0, 1]`.
    #[must_use]
    pub fn transmittance(&self, wavelength_m: f64, aoi_rad: f64) -> f64 {
        let cwl = self.shifted_center_wavelength_m(aoi_rad);
        let od = if wavelength_m < self.blocking_cutoff_m {
            self.blocking_od_vis
        } else {
            self.blocking_od_nir
        };
        let floor = det::exp(-od * det::ln(10.0)).clamp(0.0, self.peak_transmittance);
        let half_w = 0.5 * self.fwhm_m;
        let u = (wavelength_m - cwl).abs() / half_w;
        // Super-Gaussian passband: T = floor + (peak - floor) * exp(-ln(2) * u^(2p))
        let exponent = -det::ln(2.0) * det::pow(u, 2.0 * self.super_gaussian_order);
        let pass = if exponent < -700.0 {
            0.0
        } else {
            det::exp(exponent)
        };
        (floor + (self.peak_transmittance - floor) * pass).clamp(0.0, 1.0)
    }
}

/// Invert a tilt-wavemeter peak transmission angle `peak_aoi_rad` measured on
/// a calibrated interference filter `(known_cwl_m, effective_index)` to recover
/// the unknown laser emission wavelength in metres.
pub fn invert_tilt_wavelength_m(
    peak_aoi_rad: f64,
    known_cwl_m: f64,
    effective_index: f64,
) -> Result<f64, OpticsError> {
    if !peak_aoi_rad.is_finite() || peak_aoi_rad.abs() > core::f64::consts::FRAC_PI_2 {
        return Err(OpticsError::InvalidParameter {
            field: "peak_aoi_rad",
            value: peak_aoi_rad,
        });
    }
    if !known_cwl_m.is_finite() || known_cwl_m <= 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "known_cwl_m",
            value: known_cwl_m,
        });
    }
    if !effective_index.is_finite() || effective_index < 1.0 {
        return Err(OpticsError::InvalidParameter {
            field: "effective_index",
            value: effective_index,
        });
    }
    let sin_t = det::sin(peak_aoi_rad);
    let ratio = sin_t / effective_index;
    Ok(known_cwl_m * det::sqrt((1.0 - ratio * ratio).max(0.0)))
}

/// Detector-weighted spectral throughput and out-of-band (OOB) leakage audit
/// report for a [`BandpassFilterCard`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilterOobReport {
    /// Angle-shifted passband center wavelength in metres.
    pub shifted_cwl_m: f64,
    /// Detector-weighted laser signal transmittance in `[0, 1]`.
    pub signal_transmittance: f64,
    /// Relative detector-weighted ambient flux inside `|lambda - cwl| <= 1.5 * FWHM`.
    pub ambient_inband_flux: f64,
    /// Relative detector-weighted OOB ambient flux below `blocking_cutoff_m`.
    pub ambient_oob_vis_flux: f64,
    /// Relative detector-weighted OOB ambient flux at/above `blocking_cutoff_m`.
    pub ambient_oob_nir_flux: f64,
    /// Out-of-band background multiplier `total_ambient / ambient_inband_flux >= 1.0`.
    pub bg_oob_mult: f64,
    /// Fraction of total transmitted ambient photocurrent originating in the NIR
    /// OOB band (`>= blocking_cutoff_m`).
    pub nir_leakage_fraction: f64,
}

/// Evaluate detector-weighted laser signal transmittance and ambient OOB NIR
/// leakage over `300–1200 nm`.
pub fn evaluate_filter_oob(
    filter: &BandpassFilterCard,
    aoi_rad: f64,
    signal_line: &LineSpectrum,
    ambient_spectrum: &SpectralCurve,
    detector_pde: &SpectralCurve,
) -> Result<FilterOobReport, OpticsError> {
    filter.validate()?;
    signal_line.validate()?;
    if !aoi_rad.is_finite() || aoi_rad.abs() > core::f64::consts::FRAC_PI_2 {
        return Err(OpticsError::InvalidParameter {
            field: "aoi_rad",
            value: aoi_rad,
        });
    }

    let shifted_cwl_m = filter.shifted_center_wavelength_m(aoi_rad);

    // Fine 0.5 nm grid around the laser line for exact signal transmittance.
    let sig_lo = (signal_line.effective_center_m() - 6.0 * signal_line.fwhm_m).max(SPECTRUM_MIN_M);
    let sig_hi = (signal_line.effective_center_m() + 6.0 * signal_line.fwhm_m).min(SPECTRUM_MAX_M);
    let sig_grid = uniform_wavelength_grid(sig_lo, sig_hi, 401)?;
    let mut sig_num = 0.0;
    let mut sig_den = 0.0;
    for i in 0..sig_grid.len() - 1 {
        let l0 = sig_grid[i];
        let l1 = sig_grid[i + 1];
        let dl = l1 - l0;
        let d0 = signal_line.density_at(l0) * detector_pde.eval(l0);
        let d1 = signal_line.density_at(l1) * detector_pde.eval(l1);
        let n0 = d0 * filter.transmittance(l0, aoi_rad);
        let n1 = d1 * filter.transmittance(l1, aoi_rad);
        sig_num += 0.5 * (n0 + n1) * dl;
        sig_den += 0.5 * (d0 + d1) * dl;
    }
    let signal_transmittance = if sig_den > 0.0 {
        (sig_num / sig_den).clamp(0.0, 1.0)
    } else {
        0.0
    };

    // Full 300–1200 nm integration (1 nm steps = 901 points) for ambient OOB leakage.
    let full_grid = uniform_wavelength_grid(SPECTRUM_MIN_M, SPECTRUM_MAX_M, 901)?;
    let inband_half = 1.5 * filter.fwhm_m;
    let mut inband = 0.0;
    let mut oob_vis = 0.0;
    let mut oob_nir = 0.0;
    for i in 0..full_grid.len() - 1 {
        let l0 = full_grid[i];
        let l1 = full_grid[i + 1];
        let dl = l1 - l0;
        let mid = 0.5 * (l0 + l1);
        let f0 =
            ambient_spectrum.eval(l0) * filter.transmittance(l0, aoi_rad) * detector_pde.eval(l0);
        let f1 =
            ambient_spectrum.eval(l1) * filter.transmittance(l1, aoi_rad) * detector_pde.eval(l1);
        let flux = 0.5 * (f0 + f1) * dl;
        if (mid - shifted_cwl_m).abs() <= inband_half {
            inband += flux;
        } else if mid < filter.blocking_cutoff_m {
            oob_vis += flux;
        } else {
            oob_nir += flux;
        }
    }

    let total_amb = inband + oob_vis + oob_nir;
    let bg_oob_mult = if inband > 0.0 {
        (total_amb / inband).max(1.0)
    } else {
        1.0
    };
    let nir_leakage_fraction = if total_amb > 0.0 {
        (oob_nir / total_amb).clamp(0.0, 1.0)
    } else {
        0.0
    };

    Ok(FilterOobReport {
        shifted_cwl_m,
        signal_transmittance,
        ambient_inband_flux: inband,
        ambient_oob_vis_flux: oob_vis,
        ambient_oob_nir_flux: oob_nir,
        bg_oob_mult,
        nir_leakage_fraction,
    })
}

/// Exact normal-incidence single-layer thin-film Airy Fresnel reflectance `R`
/// for media `n0 -> n1 (thickness_m) -> n2` at `wavelength_m`.
pub fn single_layer_fresnel_reflectance(
    n0: f64,
    n1: f64,
    n2: f64,
    thickness_m: f64,
    wavelength_m: f64,
) -> Result<f64, OpticsError> {
    for (field, val) in [
        ("n0", n0),
        ("n1", n1),
        ("n2", n2),
        ("wavelength_m", wavelength_m),
    ] {
        if !val.is_finite() || val <= 0.0 {
            return Err(OpticsError::InvalidParameter { field, value: val });
        }
    }
    if !thickness_m.is_finite() || thickness_m < 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "thickness_m",
            value: thickness_m,
        });
    }
    let r01 = (n0 - n1) / (n0 + n1);
    let r12 = (n1 - n2) / (n1 + n2);
    let phase = 2.0 * core::f64::consts::PI * n1 * thickness_m / wavelength_m;
    let cos_2delta = det::cos(2.0 * phase);
    let num = r01 * r01 + r12 * r12 + 2.0 * r01 * r12 * cos_2delta;
    let den = 1.0 + r01 * r01 * r12 * r12 + 2.0 * r01 * r12 * cos_2delta;
    Ok((num / den).clamp(0.0, 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use prism_core::spectra::{blackbody_illuminant, warm_white_led};

    fn silicon_sipm_pde_curve() -> SpectralCurve {
        // Representative silicon SiPM PDE across 300–1200 nm (still responsive
        // in 900–1050 nm NIR!).
        let wl = vec![
            300e-9, 420e-9, 500e-9, 658e-9, 800e-9, 905e-9, 1000e-9, 1100e-9, 1200e-9,
        ];
        let pde = vec![0.10, 0.45, 0.48, 0.28, 0.14, 0.06, 0.02, 0.003, 0.0];
        SpectralCurve::new(wl, pde).expect("pde curve")
    }

    #[test]
    fn tilt_wavemeter_inverts_blue_shift_to_machine_precision() {
        let filter = BandpassFilterCard {
            center_wavelength_m: 670.0e-9,
            fwhm_m: 10.0e-9,
            peak_transmittance: 0.92,
            effective_index: 2.0,
            super_gaussian_order: 2.0,
            blocking_od_vis: 4.0,
            blocking_od_nir: 4.0,
            blocking_cutoff_m: 900.0e-9,
        };
        let true_laser_m = 658.0e-9;
        let peak_aoi = filter.solve_peak_tilt_rad(true_laser_m).expect("tilt");
        let recovered =
            invert_tilt_wavelength_m(peak_aoi, filter.center_wavelength_m, filter.effective_index)
                .expect("invert");
        assert!(
            (recovered - true_laser_m).abs() < 1.0e-15,
            "recovered={recovered} vs {true_laser_m}"
        );
        // Transmittance at peak tilt equals peak_transmittance.
        assert!(
            (filter.transmittance(true_laser_m, peak_aoi) - filter.peak_transmittance).abs()
                < 1.0e-12
        );
    }

    #[test]
    fn unblocked_nir_filter_exposes_halogen_vs_white_led_oob_leakage_split() {
        // Low-cost 658 nm VIS-only filter with good VIS blocking (OD4) but
        // unblocked NIR passband opening above 900 nm (OD 0.7 -> ~20% T).
        let leaky_filter = BandpassFilterCard {
            center_wavelength_m: 658.0e-9,
            fwhm_m: 10.0e-9,
            peak_transmittance: 0.88,
            effective_index: 1.95,
            super_gaussian_order: 2.5,
            blocking_od_vis: 4.0,
            blocking_od_nir: 0.7,
            blocking_cutoff_m: 900.0e-9,
        };
        let blocked_filter = BandpassFilterCard {
            blocking_od_nir: 4.5,
            ..leaky_filter
        };
        let laser = LineSpectrum {
            center_m: 658.0e-9,
            fwhm_m: 1.5e-9,
            shift_m: 0.0,
        };
        let pde = silicon_sipm_pde_curve();
        let grid = uniform_wavelength_grid(SPECTRUM_MIN_M, SPECTRUM_MAX_M, 901).expect("grid");
        let halogen = blackbody_illuminant(&grid, 2850.0).expect("halogen");
        let white_led = warm_white_led(&grid).expect("white led");

        let hal_leaky =
            evaluate_filter_oob(&leaky_filter, 0.0, &laser, &halogen, &pde).expect("hal leaky");
        let led_leaky =
            evaluate_filter_oob(&leaky_filter, 0.0, &laser, &white_led, &pde).expect("led leaky");
        let hal_blocked =
            evaluate_filter_oob(&blocked_filter, 0.0, &laser, &halogen, &pde).expect("hal blocked");

        // Halogen has massive NIR power (>900 nm), so bg_oob_mult spikes on the leaky filter,
        // while white LED emits virtually nothing above 750 nm.
        assert!(
            hal_leaky.bg_oob_mult > 1.3 * led_leaky.bg_oob_mult,
            "halogen bg_oob_mult ({:.3}) should strongly exceed white LED ({:.3})",
            hal_leaky.bg_oob_mult,
            led_leaky.bg_oob_mult
        );
        assert!(hal_leaky.nir_leakage_fraction > 0.25);
        assert!(led_leaky.nir_leakage_fraction < 0.02);
        // Upgrading to OD 4.5 NIR blocking crushes the halogen NIR leak.
        assert!(hal_blocked.bg_oob_mult < 1.05);
        assert!(hal_blocked.nir_leakage_fraction < 0.005);
        // Signal transmittance stays high (>85%) across both filters.
        assert!(hal_leaky.signal_transmittance > 0.85);
    }

    #[test]
    fn single_layer_airy_fresnel_matches_uncoated_and_quarter_wave_ar_oracles() {
        let n0 = 1.0;
        let n2 = 1.5143; // N-BK7 near 658 nm
        let lambda = 658.0e-9;

        // Uncoated (zero thickness): exact Fresnel ((n0 - n2)/(n0 + n2))^2 ≈ 4.185%.
        let r_uncoated = single_layer_fresnel_reflectance(n0, 1.38, n2, 0.0, lambda).expect("r0");
        let exact_fresnel = ((n0 - n2) / (n0 + n2)).powi(2);
        assert!((r_uncoated - exact_fresnel).abs() < 1.0e-14);

        // Ideal quarter-wave AR coating (n1 = sqrt(n0 * n2), d = lambda / (4 * n1)) -> R = 0.
        let n1_ideal = det::sqrt(n0 * n2);
        let d_qw = lambda / (4.0 * n1_ideal);
        let r_qw = single_layer_fresnel_reflectance(n0, n1_ideal, n2, d_qw, lambda).expect("rqw");
        assert!(r_qw < 1.0e-15, "quarter-wave AR reflectance={r_qw}");

        // Half-wave absentee layer returns exact uncoated Fresnel reflectance.
        let d_hw = lambda / (2.0 * n1_ideal);
        let r_hw = single_layer_fresnel_reflectance(n0, n1_ideal, n2, d_hw, lambda).expect("rhw");
        assert!((r_hw - exact_fresnel).abs() < 1.0e-14);
    }
}
