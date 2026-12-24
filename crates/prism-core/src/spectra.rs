//! 300–1200 nm spectral curves, physical illuminants, and laser line spectra.
//!
//! All spectral quantities use coherent SI base units (`wavelength` in metres)
//! and deterministic [`fs_math::det`] transcendental evaluation.

use crate::{BOLTZMANN_K_J_K, CoreError, PLANCK_H_J_S, SPEED_OF_LIGHT_M_S};
use fs_math::det;

/// Default lower wavelength bound for active silicon-detector radiometry (300 nm).
pub const SPECTRUM_MIN_M: f64 = 300.0e-9;

/// Default upper wavelength bound for active silicon-detector radiometry (1200 nm).
pub const SPECTRUM_MAX_M: f64 = 1200.0e-9;

/// Tabulated non-negative spectral function over a strictly increasing wavelength grid (m).
#[derive(Debug, Clone, PartialEq)]
pub struct SpectralCurve {
    wavelengths_m: Vec<f64>,
    values: Vec<f64>,
}

impl SpectralCurve {
    /// Construct a validated spectral curve.
    pub fn new(wavelengths_m: Vec<f64>, values: Vec<f64>) -> Result<Self, CoreError> {
        if wavelengths_m.len() < 2 || wavelengths_m.len() != values.len() {
            return Err(CoreError::InvalidSpectrum(
                "spectral curve requires at least 2 points with matching grid/value lengths",
            ));
        }
        for i in 0..wavelengths_m.len() {
            let lam = wavelengths_m[i];
            let val = values[i];
            if !lam.is_finite() || lam <= 0.0 {
                return Err(CoreError::InvalidQuantity {
                    field: "wavelength_m",
                    value: lam,
                });
            }
            if !val.is_finite() || val < 0.0 {
                return Err(CoreError::InvalidQuantity {
                    field: "spectral_value",
                    value: val,
                });
            }
            if i > 0 && !(lam > wavelengths_m[i - 1]) {
                return Err(CoreError::InvalidSpectrum(
                    "wavelength grid must be strictly increasing",
                ));
            }
        }
        Ok(Self {
            wavelengths_m,
            values,
        })
    }

    /// Wavelength grid in metres.
    #[must_use]
    pub fn wavelengths_m(&self) -> &[f64] {
        &self.wavelengths_m
    }

    /// Spectral values aligned to `wavelengths_m`.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// Linearly interpolate the spectral curve at `wavelength_m`, returning `0.0` outside support.
    #[must_use]
    pub fn eval(&self, wavelength_m: f64) -> f64 {
        if !wavelength_m.is_finite()
            || wavelength_m < self.wavelengths_m[0]
            || wavelength_m > self.wavelengths_m[self.wavelengths_m.len() - 1]
        {
            return 0.0;
        }
        match self
            .wavelengths_m
            .binary_search_by(|w| w.total_cmp(&wavelength_m))
        {
            Ok(idx) => self.values[idx],
            Err(hi) => {
                let lo = hi - 1;
                let t = (wavelength_m - self.wavelengths_m[lo])
                    / (self.wavelengths_m[hi] - self.wavelengths_m[lo]);
                self.values[lo] + t * (self.values[hi] - self.values[lo])
            }
        }
    }

    /// Trapezoidal integral over the full wavelength grid.
    #[must_use]
    pub fn integrate(&self) -> f64 {
        let mut total = 0.0;
        for i in 0..self.wavelengths_m.len() - 1 {
            let dl = self.wavelengths_m[i + 1] - self.wavelengths_m[i];
            total += 0.5 * (self.values[i] + self.values[i + 1]) * dl;
        }
        total
    }

    /// Trapezoidal overlap integral `∫ self(λ) * other(λ) dλ` on the merged grid of both curves.
    #[must_use]
    pub fn integrate_product(&self, other: &Self) -> f64 {
        let mut grid = Vec::with_capacity(self.wavelengths_m.len() + other.wavelengths_m.len());
        grid.extend_from_slice(&self.wavelengths_m);
        grid.extend_from_slice(&other.wavelengths_m);
        grid.sort_by(f64::total_cmp);
        grid.dedup();
        if grid.len() < 2 {
            return 0.0;
        }
        let mut total = 0.0;
        for i in 0..grid.len() - 1 {
            let l0 = grid[i];
            let l1 = grid[i + 1];
            let f0 = self.eval(l0) * other.eval(l0);
            let f1 = self.eval(l1) * other.eval(l1);
            total += 0.5 * (f0 + f1) * (l1 - l0);
        }
        total
    }

    /// Return a new curve scaled so that `integrate() == target_integral`.
    pub fn normalized_to(&self, target_integral: f64) -> Result<Self, CoreError> {
        if !target_integral.is_finite() || target_integral <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "target_integral",
                value: target_integral,
            });
        }
        let current = self.integrate();
        if !current.is_finite() || current <= 0.0 {
            return Err(CoreError::InvalidSpectrum(
                "cannot normalize a zero-integral spectral curve",
            ));
        }
        let scale = target_integral / current;
        let values = self.values.iter().map(|&v| v * scale).collect();
        Self::new(self.wavelengths_m.clone(), values)
    }
}

/// Parametric Gaussian laser emission line spectrum with optional pulsed chirp shift.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineSpectrum {
    /// Nominal center wavelength in metres (`> 0`).
    pub center_m: f64,
    /// Spectral full-width at half-maximum in metres (`> 0`).
    pub fwhm_m: f64,
    /// Signed thermal or pulsed-chirp center shift in metres.
    pub shift_m: f64,
}

impl LineSpectrum {
    /// Validate line-spectrum parameters.
    pub fn validate(&self) -> Result<(), CoreError> {
        if !self.center_m.is_finite() || self.center_m <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "center_m",
                value: self.center_m,
            });
        }
        if !self.fwhm_m.is_finite() || self.fwhm_m <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "fwhm_m",
                value: self.fwhm_m,
            });
        }
        if !self.shift_m.is_finite() || self.center_m + self.shift_m <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "shift_m",
                value: self.shift_m,
            });
        }
        Ok(())
    }

    /// Effective center wavelength including thermal/chirp shift in metres.
    #[must_use]
    pub const fn effective_center_m(&self) -> f64 {
        self.center_m + self.shift_m
    }

    /// Unit-integral Gaussian spectral density (`1 / m`) at `wavelength_m`.
    #[must_use]
    pub fn density_at(&self, wavelength_m: f64) -> f64 {
        let sigma = self.fwhm_m / (2.0 * det::sqrt(2.0 * det::ln(2.0)));
        let z = (wavelength_m - self.effective_center_m()) / sigma;
        det::exp(-0.5 * z * z) / (sigma * det::sqrt(2.0 * core::f64::consts::PI))
    }

    /// Sample this line spectrum onto `grid_m` as a [`SpectralCurve`].
    pub fn to_curve(&self, grid_m: &[f64]) -> Result<SpectralCurve, CoreError> {
        self.validate()?;
        let values = grid_m.iter().map(|&lam| self.density_at(lam)).collect();
        SpectralCurve::new(grid_m.to_vec(), values)
    }
}

/// Build a uniform wavelength grid `[start_m, end_m]` with `points >= 2`.
pub fn uniform_wavelength_grid(
    start_m: f64,
    end_m: f64,
    points: usize,
) -> Result<Vec<f64>, CoreError> {
    if points < 2
        || !start_m.is_finite()
        || !end_m.is_finite()
        || start_m <= 0.0
        || end_m <= start_m
    {
        return Err(CoreError::InvalidSpectrum(
            "uniform wavelength grid requires 0 < start_m < end_m and points >= 2",
        ));
    }
    let step = (end_m - start_m) / ((points - 1) as f64);
    Ok((0..points).map(|i| start_m + (i as f64) * step).collect())
}

/// Exact SI Planck spectral radiance `B_λ(T)` in `W / (sr · m^3)`.
pub fn planck_spectral_radiance(wavelength_m: f64, temperature_k: f64) -> Result<f64, CoreError> {
    if !wavelength_m.is_finite() || wavelength_m <= 0.0 {
        return Err(CoreError::InvalidQuantity {
            field: "wavelength_m",
            value: wavelength_m,
        });
    }
    if !temperature_k.is_finite() || temperature_k <= 0.0 {
        return Err(CoreError::InvalidQuantity {
            field: "temperature_k",
            value: temperature_k,
        });
    }
    let x = PLANCK_H_J_S * SPEED_OF_LIGHT_M_S / (wavelength_m * BOLTZMANN_K_J_K * temperature_k);
    if x > 700.0 {
        return Ok(0.0);
    }
    let denom = det::expm1(x);
    if denom <= 0.0 {
        return Ok(0.0);
    }
    let c1 = 2.0 * PLANCK_H_J_S * SPEED_OF_LIGHT_M_S * SPEED_OF_LIGHT_M_S;
    let lam5 = det::powi(wavelength_m, 5);
    Ok(c1 / (lam5 * denom))
}

/// Normalized Planckian blackbody illuminant on `grid_m` (e.g., 2850 K halogen/tungsten
/// or 5778 K solar continuum proxy; integrated area = 1.0).
pub fn blackbody_illuminant(
    grid_m: &[f64],
    temperature_k: f64,
) -> Result<SpectralCurve, CoreError> {
    let mut vals = Vec::with_capacity(grid_m.len());
    for &lam in grid_m {
        vals.push(planck_spectral_radiance(lam, temperature_k)?);
    }
    SpectralCurve::new(grid_m.to_vec(), vals)?.normalized_to(1.0)
}

/// Normalized narrowband Gaussian LED spectrum (e.g., 850 nm or 940 nm OOB test LED).
pub fn narrowband_led(
    grid_m: &[f64],
    center_m: f64,
    fwhm_m: f64,
) -> Result<SpectralCurve, CoreError> {
    let line = LineSpectrum {
        center_m,
        fwhm_m,
        shift_m: 0.0,
    };
    line.to_curve(grid_m)?.normalized_to(1.0)
}

/// Analytic phosphor-converted warm-white LED spectrum (450 nm blue pump + 590 nm phosphor,
/// normalized to unit integral over `grid_m`; negligible NIR emission > 800 nm).
pub fn warm_white_led(grid_m: &[f64]) -> Result<SpectralCurve, CoreError> {
    let blue = LineSpectrum {
        center_m: 450.0e-9,
        fwhm_m: 22.0e-9,
        shift_m: 0.0,
    };
    let phosphor = LineSpectrum {
        center_m: 590.0e-9,
        fwhm_m: 120.0e-9,
        shift_m: 0.0,
    };
    let vals: Vec<f64> = grid_m
        .iter()
        .map(|&lam| 0.22 * blue.density_at(lam) + 0.78 * phosphor.density_at(lam))
        .collect();
    SpectralCurve::new(grid_m.to_vec(), vals)?.normalized_to(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planck_matches_stefan_boltzmann_law() {
        // Exact SI Stefan-Boltzmann constant sigma = 5.670374419e-8 W / (m^2 K^4).
        let temp_k = 3000.0;
        let grid = uniform_wavelength_grid(150.0e-9, 25_000.0e-9, 6000).expect("grid");
        let vals: Vec<f64> = grid
            .iter()
            .map(|&lam| {
                core::f64::consts::PI * planck_spectral_radiance(lam, temp_k).expect("planck")
            })
            .collect();
        let curve = SpectralCurve::new(grid, vals).expect("curve");
        let numeric = curve.integrate();
        let sigma = 5.670_374_419e-8;
        let exact = sigma * det::powi(temp_k, 4);
        let rel_err = (numeric - exact).abs() / exact;
        assert!(rel_err < 2.0e-3, "Stefan-Boltzmann rel_err={rel_err}");
    }

    #[test]
    fn halogen_has_much_stronger_nir_fraction_than_warm_white_led() {
        let grid = uniform_wavelength_grid(SPECTRUM_MIN_M, SPECTRUM_MAX_M, 901).expect("grid");
        let halogen = blackbody_illuminant(&grid, 2850.0).expect("halogen");
        let led = warm_white_led(&grid).expect("led");
        let nir_mask = SpectralCurve::new(
            vec![300.0e-9, 899.9e-9, 900.0e-9, 1200.0e-9],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .expect("mask");
        let halogen_nir = halogen.integrate_product(&nir_mask);
        let led_nir = led.integrate_product(&nir_mask);
        assert!(
            halogen_nir > 0.35,
            "expected >35% NIR in halogen, got {halogen_nir}"
        );
        assert!(
            led_nir < 1.0e-4,
            "expected <0.01% NIR in white LED, got {led_nir}"
        );
    }
}
