//! Layered participating dust (`EmpiricalDust`) audited directly against
//! upstream `fs-render` Lorenz–Mie physics, window-fouling BSDF, and a
//! time-binned optical [`StrayLedger`].

use crate::upstream_bridge::evaluate_mie_sphere;
use crate::{OpticsError, PulseShape, STANDARD_AIR_GROUP_INDEX};
use fs_math::det;
use prism_core::SPEED_OF_LIGHT_M_S;

/// One homogeneous axial dust slab `[z_start_m, z_end_m)` in a layered plume.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DustLayer {
    /// Slab near range in metres (`>= 0`).
    pub z_start_m: f64,
    /// Slab far range in metres (`> z_start_m`).
    pub z_end_m: f64,
    /// Extinction coefficient `κ` in `1 / m` (`>= 0`).
    pub extinction_m_inv: f64,
    /// Lidar ratio `S = κ / β` in steradians (`> 0`).
    pub lidar_ratio_sr: f64,
    /// Henyey–Greenstein phase asymmetry `g` in `(-1, 1)` (used by MC falsifier).
    pub asymmetry_g: f64,
}

impl DustLayer {
    /// Validate slab parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        if !self.z_start_m.is_finite() || self.z_start_m < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "z_start_m",
                value: self.z_start_m,
            });
        }
        if !self.z_end_m.is_finite() || self.z_end_m <= self.z_start_m {
            return Err(OpticsError::InvalidParameter {
                field: "z_end_m",
                value: self.z_end_m,
            });
        }
        if !self.extinction_m_inv.is_finite() || self.extinction_m_inv < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "extinction_m_inv",
                value: self.extinction_m_inv,
            });
        }
        if !self.lidar_ratio_sr.is_finite() || self.lidar_ratio_sr <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "lidar_ratio_sr",
                value: self.lidar_ratio_sr,
            });
        }
        if !self.asymmetry_g.is_finite() || self.asymmetry_g.abs() >= 1.0 {
            return Err(OpticsError::InvalidParameter {
                field: "asymmetry_g",
                value: self.asymmetry_g,
            });
        }
        Ok(())
    }

    /// Backscatter coefficient `β = κ / S` in `1 / (m · sr)`.
    #[must_use]
    pub fn backscatter_m_inv_sr(&self) -> f64 {
        self.extinction_m_inv / self.lidar_ratio_sr
    }
}

/// Piecewise-constant axial dust extinction/backscatter profile (`EmpiricalDust`),
/// supporting both homogeneous clouds and localized silo filling curtains.
#[derive(Debug, Clone, PartialEq)]
pub struct LayeredDustProfile {
    /// Non-overlapping slabs ordered by increasing `z_start_m`.
    pub layers: Vec<DustLayer>,
}

impl LayeredDustProfile {
    /// Construct a validated layered dust profile.
    pub fn new(mut layers: Vec<DustLayer>) -> Result<Self, OpticsError> {
        for layer in &layers {
            layer.validate()?;
        }
        layers.sort_by(|a, b| a.z_start_m.total_cmp(&b.z_start_m));
        for pair in layers.windows(2) {
            if pair[0].z_end_m > pair[1].z_start_m {
                return Err(OpticsError::InvalidParameter {
                    field: "overlapping_dust_layer_z",
                    value: pair[1].z_start_m,
                });
            }
        }
        Ok(Self { layers })
    }

    /// One-way optical depth `τ(R) = ∫_0^R κ(z) dz`.
    #[must_use]
    pub fn optical_depth_to(&self, range_m: f64) -> f64 {
        if range_m <= 0.0 {
            return 0.0;
        }
        let mut tau = 0.0;
        for layer in &self.layers {
            if range_m <= layer.z_start_m {
                break;
            }
            let hi = range_m.min(layer.z_end_m);
            tau += layer.extinction_m_inv * (hi - layer.z_start_m).max(0.0);
        }
        tau
    }

    /// Two-way Beer–Lambert transmission `exp(-2 τ(R))`.
    #[must_use]
    pub fn two_way_transmission(&self, range_m: f64) -> f64 {
        det::exp(-2.0 * self.optical_depth_to(range_m))
    }

    /// Local `(extinction_m_inv, backscatter_m_inv_sr, asymmetry_g)` at axial
    /// range `z_m` (returns `(0, 0, 0)` in clear gaps).
    #[must_use]
    pub fn properties_at(&self, z_m: f64) -> (f64, f64, f64) {
        for layer in &self.layers {
            if z_m >= layer.z_start_m && z_m < layer.z_end_m {
                return (
                    layer.extinction_m_inv,
                    layer.backscatter_m_inv_sr(),
                    layer.asymmetry_g,
                );
            }
        }
        (0.0, 0.0, 0.0)
    }
}

/// Lorenz–Mie physics audit comparing an empirical dust layer `(κ, S, g)`
/// against an exact upstream `fs-render::volumes` spherical Mie particle model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MieDustAuditReport {
    /// Particle size parameter `x = 2 π r n_host / λ`.
    pub size_parameter: f64,
    /// Number of retained Wiscombe Mie multipoles.
    pub multipoles: usize,
    /// Exact Mie extinction coefficient `κ_mie = ρ_mass * κ_mass` in `1 / m`.
    pub mie_extinction_m_inv: f64,
    /// Exact Mie `180°` backscatter coefficient `β_mie` in `1 / (m · sr)`.
    pub mie_backscatter_m_inv_sr: f64,
    /// Exact Mie lidar ratio `S_mie = κ_mie / β_mie` in steradians.
    pub mie_lidar_ratio_sr: f64,
    /// Exact Mie phase asymmetry `g_mie`.
    pub mie_asymmetry_g: f64,
    /// Ratio `empirical_kappa / mie_extinction_m_inv`.
    pub kappa_ratio_emp_to_mie: f64,
    /// Ratio `empirical_lidar_ratio / mie_lidar_ratio_sr`.
    pub lidar_ratio_emp_to_mie: f64,
}

/// Audit an empirical dust layer against upstream `fs-render`'s exact Lorenz–Mie
/// sphere solver at dispersed particle mass concentration `mass_conc_kg_m3`.
#[allow(clippy::too_many_arguments)]
pub fn audit_dust_against_upstream_mie(
    empirical: &DustLayer,
    radius_m: f64,
    particle_index_n: f64,
    extinction_k: f64,
    particle_density_kg_m3: f64,
    mass_conc_kg_m3: f64,
    wavelength_nm: f64,
) -> Result<MieDustAuditReport, OpticsError> {
    empirical.validate()?;
    if !mass_conc_kg_m3.is_finite() || mass_conc_kg_m3 <= 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "mass_conc_kg_m3",
            value: mass_conc_kg_m3,
        });
    }
    let mie = evaluate_mie_sphere(
        radius_m,
        particle_index_n,
        extinction_k,
        1.000_276,
        particle_density_kg_m3,
        wavelength_nm,
    )?;
    let mie_kappa = mass_conc_kg_m3 * mie.mass_extinction_m2_kg;
    let mie_beta = mie_kappa / mie.lidar_ratio_sr;
    Ok(MieDustAuditReport {
        size_parameter: mie.size_parameter,
        multipoles: mie.multipoles,
        mie_extinction_m_inv: mie_kappa,
        mie_backscatter_m_inv_sr: mie_beta,
        mie_lidar_ratio_sr: mie.lidar_ratio_sr,
        mie_asymmetry_g: mie.asymmetry_g,
        kappa_ratio_emp_to_mie: empirical.extinction_m_inv / mie_kappa.max(1.0e-30),
        lidar_ratio_emp_to_mie: empirical.lidar_ratio_sr / mie.lidar_ratio_sr.max(1.0e-30),
    })
}

/// Protective optical window fouling transmittance and near-range glare model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowFoulingSpec {
    /// Axial distance from reference plane to window in metres (`>= 0`).
    pub window_z_m: f64,
    /// Clean single-pass window transmittance in `(0, 1]`.
    pub clean_transmittance: f64,
    /// Single-pass dust-layer optical depth `τ_f >= 0` on the outer glass face.
    pub fouling_optical_depth: f64,
    /// Effective optical backscatter coupling fraction into the RX aperture per
    /// unit fouling optical depth (`>= 0`; scales `(1 - exp(-τ_f))`).
    pub glare_coupling_fraction: f64,
    /// Residual clean-window internal reflection coupling into RX (`>= 0`).
    pub clean_reflection_coupling: f64,
}

impl WindowFoulingSpec {
    /// Validate window fouling parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        if !self.window_z_m.is_finite() || self.window_z_m < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "window_z_m",
                value: self.window_z_m,
            });
        }
        if !self.clean_transmittance.is_finite()
            || self.clean_transmittance <= 0.0
            || self.clean_transmittance > 1.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "clean_transmittance",
                value: self.clean_transmittance,
            });
        }
        for (field, val) in [
            ("fouling_optical_depth", self.fouling_optical_depth),
            ("glare_coupling_fraction", self.glare_coupling_fraction),
            ("clean_reflection_coupling", self.clean_reflection_coupling),
        ] {
            if !val.is_finite() || val < 0.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        Ok(())
    }

    /// Two-way optical transmittance through the fouled window (`T_clean^2 * exp(-2 τ_f)`).
    #[must_use]
    pub fn two_way_transmittance(&self) -> f64 {
        self.clean_transmittance
            * self.clean_transmittance
            * det::exp(-2.0 * self.fouling_optical_depth)
    }

    /// Total window-glare stray energy coupled back into the receiver (J).
    #[must_use]
    pub fn glare_energy_j(&self, pulse_energy_j: f64) -> f64 {
        let dust_scatter = -det::expm1(-self.fouling_optical_depth);
        pulse_energy_j
            * (self.clean_reflection_coupling + self.glare_coupling_fraction * dust_scatter)
    }

    /// Round-trip arrival delay of the window glare pulse in seconds.
    #[must_use]
    pub fn glare_delay_s(&self) -> f64 {
        2.0 * STANDARD_AIR_GROUP_INDEX * self.window_z_m / SPEED_OF_LIGHT_M_S
    }
}

/// Classification of discrete internal/near-field optical stray-light channels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrayChannelKind {
    /// Direct reflection + dust backscatter off the front protective window.
    WindowGlare,
    /// Intentional internal `t_0` optical reference tap.
    InternalT0Tap,
    /// Two-bounce sequential lens ghost reflection.
    LensGhost,
    /// Mechanical housing / baffle grazing scatter.
    BaffleScatter,
    /// TX-to-RX biaxial septum optical leakage.
    SeptumLeak,
}

impl StrayChannelKind {
    /// Stable machine-readable channel identifier.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::WindowGlare => "window-glare",
            Self::InternalT0Tap => "internal-t0-tap",
            Self::LensGhost => "lens-ghost",
            Self::BaffleScatter => "baffle-scatter",
            Self::SeptumLeak => "septum-leak",
        }
    }
}

/// One discrete stray-light arrival channel booked in [`StrayLedger`].
#[derive(Debug, Clone, PartialEq)]
pub struct StrayEntry {
    /// Stray channel category.
    pub kind: StrayChannelKind,
    /// Human-readable description.
    pub label: String,
    /// Mean arrival timestamp in seconds (`>= 0`).
    pub delay_s: f64,
    /// Coupled stray optical energy entering the detector in joules (`>= 0`).
    pub energy_j: f64,
    /// Temporal shape of this stray return.
    pub pulse_shape: PulseShape,
}

/// Summary accounting for all stray channels relative to a target return.
#[derive(Debug, Clone, PartialEq)]
pub struct StrayLedgerSummary {
    /// Total summed stray energy across all booked channels in joules.
    pub total_stray_energy_j: f64,
    /// Signal-to-stray energy ratio `target_energy_j / total_stray_energy_j`.
    pub signal_to_stray_ratio: f64,
    /// Dominant stray channel kind (highest energy), if any entries exist.
    pub dominant_channel: Option<StrayChannelKind>,
    /// Energy of the dominant stray channel in joules.
    pub dominant_energy_j: f64,
}

/// Time-binned optical stray-light ledger tracking window glare, ghosts,
/// baffles, septum leaks, and `t_0` taps cleanly without mixing them into
/// target single-scatter energy.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StrayLedger {
    entries: Vec<StrayEntry>,
}

impl StrayLedger {
    /// Create an empty stray-light ledger.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            entries: Vec::new(),
        }
    }

    /// Book one validated stray-light entry.
    pub fn record(&mut self, entry: StrayEntry) -> Result<(), OpticsError> {
        entry.pulse_shape.validate()?;
        if !entry.delay_s.is_finite() || entry.delay_s < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "delay_s",
                value: entry.delay_s,
            });
        }
        if !entry.energy_j.is_finite() || entry.energy_j < 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "energy_j",
                value: entry.energy_j,
            });
        }
        self.entries.push(entry);
        Ok(())
    }

    /// Borrow all recorded stray entries.
    #[must_use]
    pub fn entries(&self) -> &[StrayEntry] {
        &self.entries
    }

    /// Summarize total stray energy, dominant channel, and signal-to-stray ratio.
    #[must_use]
    pub fn summarize(&self, target_energy_j: f64) -> StrayLedgerSummary {
        let mut total = 0.0;
        let mut dom_kind = None;
        let mut dom_energy = 0.0;
        for e in &self.entries {
            total += e.energy_j;
            if e.energy_j > dom_energy || dom_kind.is_none() {
                dom_energy = e.energy_j;
                dom_kind = Some(e.kind);
            }
        }
        let ssr = if total > 0.0 {
            target_energy_j / total
        } else {
            f64::INFINITY
        };
        StrayLedgerSummary {
            total_stray_energy_j: total,
            signal_to_stray_ratio: ssr,
            dominant_channel: dom_kind,
            dominant_energy_j: dom_energy,
        }
    }

    /// Synthesize the superposed time-binned stray optical power waveform (W)
    /// across `bin_count` uniform bins starting at `t0_s` with width `dt_s`.
    pub fn render_power_bins(
        &self,
        t0_s: f64,
        dt_s: f64,
        bin_count: usize,
    ) -> Result<Vec<f64>, OpticsError> {
        if !t0_s.is_finite() || !dt_s.is_finite() || dt_s <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "dt_s",
                value: dt_s,
            });
        }
        if bin_count == 0 {
            return Err(OpticsError::ZeroBins);
        }
        let mut watts = vec![0.0; bin_count];
        for entry in &self.entries {
            if entry.energy_j == 0.0 {
                continue;
            }
            for (idx, slot) in watts.iter_mut().enumerate() {
                let t = t0_s + (idx as f64 + 0.5) * dt_s;
                *slot += entry.energy_j * entry.pulse_shape.density(t - entry.delay_s);
            }
        }
        Ok(watts)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layered_dust_integrates_piecewise_optical_depth_and_audits_against_upstream_mie() {
        let curtain = DustLayer {
            z_start_m: 1.0,
            z_end_m: 5.0,
            extinction_m_inv: 0.08,
            lidar_ratio_sr: 30.0,
            asymmetry_g: 0.72,
        };
        let ambient = DustLayer {
            z_start_m: 5.0,
            z_end_m: 60.0,
            extinction_m_inv: 0.005,
            lidar_ratio_sr: 25.0,
            asymmetry_g: 0.65,
        };
        let profile = LayeredDustProfile::new(vec![ambient, curtain]).expect("layered profile");
        // Optical depth to 25 m = 0.08 * 4 + 0.005 * 20 = 0.32 + 0.10 = 0.42
        let tau = profile.optical_depth_to(25.0);
        assert!((tau - 0.42).abs() < 1.0e-12, "tau={tau}");
        assert!((profile.two_way_transmission(25.0) - det::exp(-0.84)).abs() < 1.0e-12);

        // Audit against upstream fs-render Lorenz-Mie for 2.5 um mineral dust sphere
        // (n = 1.53, k = 0.005, rho = 2600 kg/m^3, 50 mg/m^3 dispersed mass).
        let audit =
            audit_dust_against_upstream_mie(&curtain, 2.5e-6, 1.53, 0.005, 2600.0, 5.0e-5, 658.0)
                .expect("upstream mie audit");
        assert!(audit.size_parameter > 20.0);
        assert!(audit.multipoles > 25);
        assert!(audit.mie_extinction_m_inv > 0.0);
        assert!(audit.mie_lidar_ratio_sr.is_finite() && audit.mie_lidar_ratio_sr > 1.0);
        assert!(audit.mie_asymmetry_g > 0.4 && audit.mie_asymmetry_g < 0.98);
    }

    #[test]
    fn window_fouling_and_stray_ledger_conserve_channel_energies() {
        let win = WindowFoulingSpec {
            window_z_m: 0.030,
            clean_transmittance: 0.985,
            fouling_optical_depth: 0.15,
            glare_coupling_fraction: 2.0e-6,
            clean_reflection_coupling: 1.0e-8,
        };
        win.validate().expect("valid window");
        assert!(win.two_way_transmittance() < 0.75);

        let pulse_e = 1.0e-9;
        let glare_e = win.glare_energy_j(pulse_e);
        let mut ledger = StrayLedger::new();
        let shape = PulseShape::Gaussian { fwhm_s: 2.0e-9 };
        ledger
            .record(StrayEntry {
                kind: StrayChannelKind::WindowGlare,
                label: "dusty front window".to_string(),
                delay_s: win.glare_delay_s() + 4.0e-9,
                energy_j: glare_e,
                pulse_shape: shape,
            })
            .expect("record glare");
        ledger
            .record(StrayEntry {
                kind: StrayChannelKind::InternalT0Tap,
                label: "internal t0 reference".to_string(),
                delay_s: 2.0e-9,
                energy_j: 3.0e-17,
                pulse_shape: shape,
            })
            .expect("record tap");

        let summary = ledger.summarize(5.0e-15);
        assert_eq!(
            summary.dominant_channel,
            Some(StrayChannelKind::WindowGlare)
        );
        assert!((summary.total_stray_energy_j - (glare_e + 3.0e-17)).abs() < 1.0e-28);

        let dt = 0.1e-9;
        let bins = ledger.render_power_bins(0.0, dt, 200).expect("render");
        let numeric_e: f64 = bins.iter().sum::<f64>() * dt;
        let rel = (numeric_e - summary.total_stray_energy_j).abs() / summary.total_stray_energy_j;
        assert!(rel < 1.0e-3, "stray energy conservation rel={rel}");
    }
}
