//! Granular bulk-material reflectance (`Hapke 2012` IMSA + shadow-hiding
//! opposition surge), wet-facet GGX microfacet mixture, and oblique-incidence
//! pulse depth broadening (`D tan θ`).

use crate::OpticsError;
use fs_math::det;
use prism_core::SPEED_OF_LIGHT_M_S;

/// Hapke (2012) isotropic-multiple-scattering granular BRDF combined with an
/// optional wet-facet Trowbridge–Reitz GGX microfacet specular component.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HapkeGranularBrdf {
    /// Particle single-scattering albedo `w` in `(0, 1]`.
    pub single_scattering_albedo: f64,
    /// Single-term Henyey–Greenstein phase asymmetry `g_hg` in `(-1, 1)`
    /// (negative values denote rough backscattering particles).
    pub asymmetry_g: f64,
    /// Shadow-hiding opposition effect (SHOE) peak amplitude `B_S0 >= 0`.
    pub opposition_amplitude: f64,
    /// SHOE angular half-width parameter `h_S > 0` in radians.
    pub opposition_angular_width: f64,
    /// Areal fraction of specular wet/glazed facets in `[0, 1]`.
    pub wet_facet_fraction: f64,
    /// GGX microfacet RMS slope roughness `α > 0` for the wet component.
    pub wet_roughness_alpha: f64,
    /// Refractive index `n_wet >= 1.0` of the surface wetting film (e.g. `1.333`).
    pub wet_refractive_index: f64,
}

impl HapkeGranularBrdf {
    /// Validate granular BRDF parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        if !self.single_scattering_albedo.is_finite()
            || self.single_scattering_albedo <= 0.0
            || self.single_scattering_albedo > 1.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "single_scattering_albedo",
                value: self.single_scattering_albedo,
            });
        }
        if !self.asymmetry_g.is_finite() || self.asymmetry_g.abs() >= 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "asymmetry_g",
                value: self.asymmetry_g,
            });
        }
        if !self.opposition_amplitude.is_finite() || self.opposition_amplitude < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "opposition_amplitude",
                value: self.opposition_amplitude,
            });
        }
        if !self.opposition_angular_width.is_finite() || self.opposition_angular_width <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "opposition_angular_width",
                value: self.opposition_angular_width,
            });
        }
        if !self.wet_facet_fraction.is_finite() || !(0.0..=1.0).contains(&self.wet_facet_fraction) {
            return Err(OpticsError::InvalidParameter {
                field: "wet_facet_fraction",
                value: self.wet_facet_fraction,
            });
        }
        if !self.wet_roughness_alpha.is_finite() || self.wet_roughness_alpha <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "wet_roughness_alpha",
                value: self.wet_roughness_alpha,
            });
        }
        if !self.wet_refractive_index.is_finite() || self.wet_refractive_index < 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "wet_refractive_index",
                value: self.wet_refractive_index,
            });
        }
        Ok(())
    }

    /// Representative dry whole-grain / wheat bed (high albedo, moderate surge).
    #[must_use]
    pub const fn dry_grain() -> Self {
        Self {
            single_scattering_albedo: 0.68,
            asymmetry_g: -0.12,
            opposition_amplitude: 0.75,
            opposition_angular_width: 0.08,
            wet_facet_fraction: 0.0,
            wet_roughness_alpha: 0.25,
            wet_refractive_index: 1.333,
        }
    }

    /// Representative dark dry bituminous coal pile (very low albedo, strong
    /// backscattering & opposition surge).
    #[must_use]
    pub const fn dry_coal() -> Self {
        Self {
            single_scattering_albedo: 0.08,
            asymmetry_g: -0.25,
            opposition_amplitude: 1.10,
            opposition_angular_width: 0.06,
            wet_facet_fraction: 0.0,
            wet_roughness_alpha: 0.22,
            wet_refractive_index: 1.333,
        }
    }

    /// Representative wet mineral ore / damp coal with specular water facets.
    #[must_use]
    pub const fn wet_mineral_ore() -> Self {
        Self {
            single_scattering_albedo: 0.14,
            asymmetry_g: -0.18,
            opposition_amplitude: 0.50,
            opposition_angular_width: 0.08,
            wet_facet_fraction: 0.25,
            wet_roughness_alpha: 0.20,
            wet_refractive_index: 1.333,
        }
    }

    /// Hapke analytic two-stream Chandrasekhar `H(mu, w)` function.
    #[must_use]
    pub fn chandrasekhar_h(mu: f64, w: f64) -> f64 {
        let gamma = det::sqrt((1.0 - w).max(0.0));
        (1.0 + 2.0 * mu) / (1.0 + 2.0 * mu * gamma)
    }

    /// Shadow-hiding opposition surge `B_S(g) = B_S0 / (1 + tan(g/2) / h_S)`.
    #[must_use]
    pub fn opposition_surge(&self, phase_angle_rad: f64) -> f64 {
        if self.opposition_amplitude == 0.0 {
            return 0.0;
        }
        let half_g = 0.5 * phase_angle_rad.abs().min(core::f64::consts::PI - 1.0e-6);
        self.opposition_amplitude / (1.0 + det::tan(half_g) / self.opposition_angular_width)
    }

    /// Single-term Henyey–Greenstein phase function at phase angle `g`
    /// (`g = 0` corresponds to `180°` backscatter where `cos(θ_s) = -cos(g)`).
    #[must_use]
    pub fn phase_function(&self, phase_angle_rad: f64) -> f64 {
        let g = self.asymmetry_g;
        let denom = (1.0 + g * g + 2.0 * g * det::cos(phase_angle_rad)).max(1.0e-12);
        (1.0 - g * g) / (denom * det::sqrt(denom))
    }

    /// Evaluate the dry Hapke (2012) bidirectional reflectance distribution
    /// function `f_r(mu0, mu, phase_angle_rad)` in `sr^-1` (strictly reciprocal
    /// in `mu0` and `mu`).
    pub fn eval_hapke_brdf_sr_inv(
        &self,
        mu0: f64,
        mu: f64,
        phase_angle_rad: f64,
    ) -> Result<f64, OpticsError> {
        self.validate()?;
        for (field, val) in [("mu0", mu0), ("mu", mu)] {
            if !val.is_finite() || val <= 0.0 || val > 1.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        if !phase_angle_rad.is_finite()
            || phase_angle_rad < 0.0
            || phase_angle_rad > core::f64::consts::PI
        {
            return Err(OpticsError::InvalidParameter {
                field: "phase_angle_rad",
                value: phase_angle_rad,
            });
        }
        let w = self.single_scattering_albedo;
        let b_s = self.opposition_surge(phase_angle_rad);
        let p_g = self.phase_function(phase_angle_rad);
        let h0 = Self::chandrasekhar_h(mu0, w);
        let h1 = Self::chandrasekhar_h(mu, w);
        let f_r = (w / (4.0 * core::f64::consts::PI))
            * (1.0 / (mu0 + mu))
            * ((1.0 + b_s) * p_g + h0 * h1 - 1.0);
        Ok(f_r.max(0.0))
    }

    /// Evaluate the monostatic (`ω_i = ω_o`, `phase = 0`) GGX wet-facet specular
    /// BRDF contribution in `sr^-1` at surface incidence angle `incidence_rad`.
    #[must_use]
    pub fn eval_wet_ggx_monostatic_sr_inv(&self, incidence_rad: f64) -> f64 {
        let mu = det::cos(incidence_rad).clamp(1.0e-6, 1.0);
        let a2 = self.wet_roughness_alpha * self.wet_roughness_alpha;
        let r0 = (self.wet_refractive_index - 1.0) / (self.wet_refractive_index + 1.0);
        let f0 = r0 * r0;
        let d_denom = mu * mu * (a2 - 1.0) + 1.0;
        let ndf = a2 / (core::f64::consts::PI * d_denom * d_denom);
        let tan2 = (1.0 - mu * mu) / (mu * mu);
        let g2 = 1.0 / det::sqrt(1.0 + a2 * tan2);
        (f0 * ndf * g2 / (4.0 * mu * mu)).max(0.0)
    }

    /// Combined monostatic/quasi-monostatic BRDF `f_r` in `sr^-1` blending dry
    /// Hapke granular backscatter and wet-facet GGX microfacet glint at
    /// `incidence_rad` and small biaxial phase angle `phase_angle_rad`.
    pub fn eval_monostatic_brdf_sr_inv(
        &self,
        incidence_rad: f64,
        phase_angle_rad: f64,
    ) -> Result<f64, OpticsError> {
        self.validate()?;
        if !incidence_rad.is_finite()
            || incidence_rad < 0.0
            || incidence_rad >= core::f64::consts::FRAC_PI_2
        {
            return Err(OpticsError::InvalidParameter {
                field: "incidence_rad",
                value: incidence_rad,
            });
        }
        let mu = det::cos(incidence_rad);
        let dry = self.eval_hapke_brdf_sr_inv(mu, mu, phase_angle_rad)?;
        let wet = self.eval_wet_ggx_monostatic_sr_inv(incidence_rad);
        Ok((1.0 - self.wet_facet_fraction) * dry + self.wet_facet_fraction * wet)
    }

    /// Equivalent Lambertian reflectance `ρ_eq = π · f_r` at `(incidence_rad, phase_angle_rad)`.
    pub fn equivalent_lambertian_albedo(
        &self,
        incidence_rad: f64,
        phase_angle_rad: f64,
    ) -> Result<f64, OpticsError> {
        Ok(core::f64::consts::PI
            * self.eval_monostatic_brdf_sr_inv(incidence_rad, phase_angle_rad)?)
    }
}

/// Temporal Gaussian pulse broadening standard deviation `σ_depth` (seconds)
/// caused by a laser spot of `1/e^2` diameter `spot_diameter_m` striking an
/// oblique granular slope at incidence angle `incidence_rad` (e.g. a `35°`
/// angle-of-repose grain/coal pile).
pub fn oblique_depth_broadening_sigma_s(
    spot_diameter_m: f64,
    incidence_rad: f64,
    air_group_index: f64,
) -> Result<f64, OpticsError> {
    if !spot_diameter_m.is_finite() || spot_diameter_m < 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "spot_diameter_m",
            value: spot_diameter_m,
        });
    }
    if !incidence_rad.is_finite()
        || incidence_rad < 0.0
        || incidence_rad >= core::f64::consts::FRAC_PI_2
    {
        return Err(OpticsError::InvalidParameter {
            field: "incidence_rad",
            value: incidence_rad,
        });
    }
    if !air_group_index.is_finite() || air_group_index < 1.0 {
        return Err(OpticsError::InvalidParameter {
            field: "air_group_index",
            value: air_group_index,
        });
    }
    // For a Gaussian beam of 1/e^2 diameter D, intensity spatial sigma is D / 4.
    let sigma_xy = 0.25 * spot_diameter_m;
    let sigma_z = sigma_xy * det::tan(incidence_rad);
    Ok(2.0 * air_group_index * sigma_z / SPEED_OF_LIGHT_M_S)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::STANDARD_AIR_GROUP_INDEX;

    #[test]
    fn hapke_brdf_is_strictly_reciprocal_and_exhibits_opposition_surge() {
        let coal = HapkeGranularBrdf::dry_coal();
        let f_ab = coal.eval_hapke_brdf_sr_inv(0.8, 0.5, 0.2).expect("f_ab");
        let f_ba = coal.eval_hapke_brdf_sr_inv(0.5, 0.8, 0.2).expect("f_ba");
        assert!((f_ab - f_ba).abs() < 1.0e-15, "reciprocity violation");

        // Coaxial monostatic (phase = 0) gets strong opposition surge compared
        // to wider off-axis phase angle (0.3 rad).
        let f_zero = coal.eval_monostatic_brdf_sr_inv(0.0, 0.0).expect("g=0");
        let f_wide = coal.eval_monostatic_brdf_sr_inv(0.0, 0.30).expect("g=0.3");
        assert!(
            f_zero > 1.5 * f_wide,
            "expected strong opposition surge: f(0)={f_zero:.5} vs f(0.3)={f_wide:.5}"
        );
    }

    #[test]
    fn wet_facets_boost_normal_glint_and_drop_sharply_at_oblique_angles() {
        let wet = HapkeGranularBrdf::wet_mineral_ore();
        let dry = HapkeGranularBrdf {
            wet_facet_fraction: 0.0,
            ..wet
        };
        let r_wet_0 = wet.eval_monostatic_brdf_sr_inv(0.0, 0.0).expect("wet 0");
        let r_dry_0 = dry.eval_monostatic_brdf_sr_inv(0.0, 0.0).expect("dry 0");
        assert!(
            r_wet_0 > 1.2 * r_dry_0,
            "wet glint at 0 deg should brighten return: wet={r_wet_0:.5}, dry={r_dry_0:.5}"
        );

        let r_wet_50 = wet
            .eval_monostatic_brdf_sr_inv(50.0_f64.to_radians(), 0.0)
            .expect("wet 50");
        let r_dry_50 = dry
            .eval_monostatic_brdf_sr_inv(50.0_f64.to_radians(), 0.0)
            .expect("dry 50");
        // Wet GGX specular glint collapses at 50 deg incidence, darkening the
        // wet surface below the dry Hapke surface at oblique angles.
        assert!(
            wet.eval_wet_ggx_monostatic_sr_inv(50.0_f64.to_radians())
                < 0.05 * wet.eval_wet_ggx_monostatic_sr_inv(0.0)
        );
        assert!(r_wet_50 < r_dry_50);
    }

    #[test]
    fn oblique_pile_incidence_broadens_pulse_proportional_to_d_tan_theta() {
        let sig_0 =
            oblique_depth_broadening_sigma_s(0.050, 0.0, STANDARD_AIR_GROUP_INDEX).expect("0 deg");
        let sig_45 = oblique_depth_broadening_sigma_s(
            0.050,
            core::f64::consts::FRAC_PI_4,
            STANDARD_AIR_GROUP_INDEX,
        )
        .expect("45 deg");
        assert!(sig_0.abs() < 1.0e-20);
        // D=50 mm -> sigma_xy = 12.5 mm; at 45 deg sigma_z = 12.5 mm -> 2*n_g*12.5mm/c ≈ 83.4 ps.
        assert!((sig_45 - 83.41e-12).abs() < 0.5e-12, "sig_45={sig_45}");
    }
}
