//! Pure L1 data contracts for hierarchical imperfect-component distributions
//! and multi-stress statistical reliability kinetics.
//!
//! These types live at L1 so L3 physics components, L5 optical transport, and
//! L4 `prism-twin` trade-space / tolerance / lot-drift engines share one
//! canonical schema with zero upward dependencies.

use crate::CoreError;
use fs_math::det;
use fs_rand::Stream;

/// Boltzmann constant in `eV / K` (exact SI 2019 `k_B / e`).
pub const BOLTZMANN_EV_PER_K: f64 = 8.617_333_262e-5;

/// Hierarchical parameter uncertainty descriptor separating intra-lot unit spread,
/// lot-to-lot vendor drift, and linearized thermal sensitivity.
#[derive(Debug, Clone, PartialEq)]
pub struct ParameterSpread {
    /// Stable parameter identifier (e.g. `"diode_wavelength_m"`, `"lens_ee150"`).
    pub name: String,
    /// Human-readable physical unit label (e.g. `"m"`, `"1"`, `"V"`).
    pub unit: String,
    /// Nominal value at `ref_temp_k`.
    pub nominal: f64,
    /// Intra-lot unit-to-unit `1σ` standard deviation (`>= 0`).
    pub sigma_unit: f64,
    /// Lot-to-lot / vendor-batch `1σ` standard deviation (`>= 0`).
    pub sigma_lot: f64,
    /// Linearized thermal coefficient per kelvin around `ref_temp_k`.
    pub temp_coeff_per_k: f64,
    /// Reference temperature in kelvin (`> 0`).
    pub ref_temp_k: f64,
    /// Declared lower validity bound.
    pub valid_min: f64,
    /// Declared upper validity bound (`>= valid_min`).
    pub valid_max: f64,
}

impl ParameterSpread {
    /// Validate finiteness, non-negative spreads, and validity-domain ordering.
    pub fn validate(&self) -> Result<(), CoreError> {
        if !self.nominal.is_finite() {
            return Err(CoreError::InvalidQuantity {
                field: "nominal",
                value: self.nominal,
            });
        }
        if !self.sigma_unit.is_finite() || self.sigma_unit < 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "sigma_unit",
                value: self.sigma_unit,
            });
        }
        if !self.sigma_lot.is_finite() || self.sigma_lot < 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "sigma_lot",
                value: self.sigma_lot,
            });
        }
        if !self.temp_coeff_per_k.is_finite() {
            return Err(CoreError::InvalidQuantity {
                field: "temp_coeff_per_k",
                value: self.temp_coeff_per_k,
            });
        }
        if !self.ref_temp_k.is_finite() || self.ref_temp_k <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "ref_temp_k",
                value: self.ref_temp_k,
            });
        }
        if !self.valid_min.is_finite()
            || !self.valid_max.is_finite()
            || self.valid_min > self.valid_max
        {
            return Err(CoreError::InvalidQuantity {
                field: "valid_bounds",
                value: self.valid_min,
            });
        }
        Ok(())
    }

    /// Combined marginal prior `1σ` (`sqrt(sigma_unit^2 + sigma_lot^2)`).
    #[must_use]
    pub fn total_prior_sigma(&self) -> f64 {
        det::hypot(self.sigma_unit, self.sigma_lot)
    }

    /// Nominal value shifted linearly to `temp_k`.
    #[must_use]
    pub fn nominal_at_temp(&self, temp_k: f64) -> f64 {
        self.nominal + self.temp_coeff_per_k * (temp_k - self.ref_temp_k)
    }

    /// Draw a lot-level offset `Δ_lot ~ N(0, sigma_lot^2)` from `stream`.
    #[must_use]
    pub fn sample_lot_offset(&self, stream: &mut Stream) -> f64 {
        if self.sigma_lot == 0.0 {
            0.0
        } else {
            self.sigma_lot * stream.next_normal()
        }
    }

    /// Draw one unit realization given a pre-sampled `lot_offset` at `temp_k`,
    /// clamped to `[valid_min, valid_max]`.
    #[must_use]
    pub fn sample_unit_given_lot(&self, stream: &mut Stream, lot_offset: f64, temp_k: f64) -> f64 {
        let unit_offset = if self.sigma_unit == 0.0 {
            0.0
        } else {
            self.sigma_unit * stream.next_normal()
        };
        (self.nominal_at_temp(temp_k) + lot_offset + unit_offset)
            .clamp(self.valid_min, self.valid_max)
    }
}

/// Pure L1 imperfect-component descriptor carrying hierarchical parameter spreads
/// and cost/calibration metadata for trade-space modeling.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentImperfectionCard {
    /// Component identifier (generic class or part family tag).
    pub component_id: String,
    /// Functional subsystem category (e.g. `"lens"`, `"filter"`, `"sipm"`, `"emitter"`).
    pub category: String,
    /// Optional lot identifier for Mondrian drift segmentation.
    pub lot_id: Option<String>,
    /// Hierarchical parameter spreads owned by this component.
    pub parameters: Vec<ParameterSpread>,
    /// Direct unit BOM cost in USD (`>= 0`).
    pub unit_cost_usd: f64,
    /// Per-unit incoming screening cost in USD (`>= 0`).
    pub incoming_screen_cost_usd: f64,
    /// Incremental factory calibration time in seconds (`>= 0`).
    pub calibration_time_s: f64,
    /// Explicit declared validity & no-claim note.
    pub validity_note: String,
}

impl ComponentImperfectionCard {
    /// Validate card costs and every enclosed parameter spread.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (field, value) in [
            ("unit_cost_usd", self.unit_cost_usd),
            ("incoming_screen_cost_usd", self.incoming_screen_cost_usd),
            ("calibration_time_s", self.calibration_time_s),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(CoreError::InvalidQuantity { field, value });
            }
        }
        for param in &self.parameters {
            param.validate()?;
        }
        Ok(())
    }

    /// Look up a parameter spread by name.
    #[must_use]
    pub fn parameter(&self, name: &str) -> Option<&ParameterSpread> {
        self.parameters.iter().find(|p| p.name == name)
    }
}

/// Multi-stress Weibull + Arrhenius–Eyring statistical reliability law (`Estimated` authority).
///
/// Characteristic life scales as:
/// `eta(T, s) = eta_ref * exp((E_a / k_B) * (1/T - 1/T_ref)) * s^(-n_stress)`
/// where `s > 0` is a dimensionless operating stress ratio (e.g. peak power / reference power).
#[derive(Debug, Clone, PartialEq)]
pub struct WeibullArrheniusLaw {
    /// Weibull shape parameter `β > 0` (`< 1` infant mortality, `= 1` constant hazard, `> 1` wear-out).
    pub beta_shape: f64,
    /// Characteristic life `η_ref` (63.2% failure quantile) in hours at `(ref_temp_k, stress = 1.0)`.
    pub eta_ref_hours: f64,
    /// Thermal activation energy `E_a` in electron-volts (`>= 0`).
    pub activation_energy_ev: f64,
    /// Reference junction/case temperature in kelvin (`> 0`).
    pub ref_temp_k: f64,
    /// Inverse power-law stress exponent `n_stress >= 0`.
    pub stress_exponent: f64,
    /// Mandatory disclosure naming the empirical test cohort backing this law.
    pub empirical_wall_note: String,
}

impl WeibullArrheniusLaw {
    /// Validate reliability law parameters.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (field, value) in [
            ("beta_shape", self.beta_shape),
            ("eta_ref_hours", self.eta_ref_hours),
            ("ref_temp_k", self.ref_temp_k),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(CoreError::InvalidQuantity { field, value });
            }
        }
        for (field, value) in [
            ("activation_energy_ev", self.activation_energy_ev),
            ("stress_exponent", self.stress_exponent),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(CoreError::InvalidQuantity { field, value });
            }
        }
        Ok(())
    }

    /// Characteristic life `η(T, stress_ratio)` in operating hours.
    pub fn scale_hours(&self, temp_k: f64, stress_ratio: f64) -> Result<f64, CoreError> {
        self.validate()?;
        if !temp_k.is_finite() || temp_k <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "temp_k",
                value: temp_k,
            });
        }
        if !stress_ratio.is_finite() || stress_ratio <= 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "stress_ratio",
                value: stress_ratio,
            });
        }
        let arrhenius = det::exp(
            (self.activation_energy_ev / BOLTZMANN_EV_PER_K)
                * (1.0 / temp_k - 1.0 / self.ref_temp_k),
        );
        let stress_factor = det::pow(stress_ratio, -self.stress_exponent);
        Ok(self.eta_ref_hours * arrhenius * stress_factor)
    }

    /// Survival probability `S(t) = exp(-(t / η)^β)` at `hours >= 0`.
    pub fn survival_prob(
        &self,
        hours: f64,
        temp_k: f64,
        stress_ratio: f64,
    ) -> Result<f64, CoreError> {
        if !hours.is_finite() || hours < 0.0 {
            return Err(CoreError::InvalidQuantity {
                field: "hours",
                value: hours,
            });
        }
        if hours == 0.0 {
            self.validate()?;
            return Ok(1.0);
        }
        let eta = self.scale_hours(temp_k, stress_ratio)?;
        Ok(det::exp(-det::pow(hours / eta, self.beta_shape)))
    }

    /// Operating hours until cumulative failure fraction `p_fail ∈ (0, 1)` (e.g. `0.10` for B10 life).
    pub fn b_life_hours(
        &self,
        failure_fraction: f64,
        temp_k: f64,
        stress_ratio: f64,
    ) -> Result<f64, CoreError> {
        if !(failure_fraction.is_finite() && 0.0 < failure_fraction && failure_fraction < 1.0) {
            return Err(CoreError::InvalidQuantity {
                field: "failure_fraction",
                value: failure_fraction,
            });
        }
        let eta = self.scale_hours(temp_k, stress_ratio)?;
        Ok(eta * det::pow(-det::ln(1.0 - failure_fraction), 1.0 / self.beta_shape))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::stream_for;

    #[test]
    fn hierarchical_parameter_spread_separates_lot_and_unit_variance() {
        let spread = ParameterSpread {
            name: "diode_wavelength_m".into(),
            unit: "m".into(),
            nominal: 658.0e-9,
            sigma_unit: 0.5e-9,
            sigma_lot: 1.5e-9,
            temp_coeff_per_k: 0.22e-9,
            ref_temp_k: 298.15,
            valid_min: 645.0e-9,
            valid_max: 675.0e-9,
        };
        spread.validate().expect("valid");
        assert!((spread.total_prior_sigma() - det::hypot(0.5e-9, 1.5e-9)).abs() < 1.0e-20);
        assert!((spread.nominal_at_temp(323.15) - (658.0e-9 + 25.0 * 0.22e-9)).abs() < 1.0e-20);

        let mut s = stream_for(77, 1, 0);
        let lot = spread.sample_lot_offset(&mut s);
        let u1 = spread.sample_unit_given_lot(&mut s, lot, 298.15);
        assert!((spread.valid_min..=spread.valid_max).contains(&u1));
    }

    #[test]
    fn weibull_arrhenius_b_life_inverts_survival_probability() {
        let law = WeibullArrheniusLaw {
            beta_shape: 1.8,
            eta_ref_hours: 20_000.0,
            activation_energy_ev: 0.45,
            ref_temp_k: 298.15,
            stress_exponent: 2.0,
            empirical_wall_note:
                "Estimated from multi-unit short-pulse cohort; COD not extrapolated".into(),
        };
        let b10_hot = law.b_life_hours(0.10, 323.15, 1.25).expect("b10");
        let surv = law.survival_prob(b10_hot, 323.15, 1.25).expect("surv");
        assert!((surv - 0.90).abs() < 1.0e-12);

        // Higher temperature and higher stress must reduce B10 life monotonically.
        let b10_ref = law.b_life_hours(0.10, 298.15, 1.0).expect("b10 ref");
        assert!(b10_hot < b10_ref);
    }
}
