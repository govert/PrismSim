//! Real optical glasses and polymers backed by `data/matdb/` TSV packs and
//! upstream `fs-render` Sellmeier dispersion laws.
//!
//! Covers published catalog optical materials used in active-optics designs:
//! - SCHOTT N-BK7 borosilicate crown (`517642.251`)
//! - SCHOTT B 270 i superwite crown (window/substrate glass)
//! - SCHOTT N-SF11 dense flint (`785257.322`) for achromatic doublets
//! - Zeonex E48R cyclic olefin polymer (molded aspheric optics, large negative `dn/dT`)

use crate::OpticsError;
use crate::upstream_bridge::BridgedGlass;
use std::collections::BTreeMap;
use std::path::Path;

/// Published optical material dispersion and thermo-optical specification.
#[derive(Debug, Clone, PartialEq)]
pub struct OpticalGlassSpec {
    /// Material identifier (matching `data/matdb/<name>`).
    pub id: String,
    /// Three-term Sellmeier oscillator strengths `[B1, B2, B3]` (dimensionless).
    pub sellmeier_b: [f64; 3],
    /// Three-term Sellmeier squared resonance wavelengths `[C1, C2, C3]` in `um^2`.
    pub sellmeier_c_um2: [f64; 3],
    /// Valid wavelength support `(min_nm, max_nm)`.
    pub wavelength_bounds_nm: (f64, f64),
    /// Reference temperature in kelvin (typically `293.15 K`).
    pub reference_temp_k: f64,
    /// Catalog relative thermo-optic coefficient `dn/dT` in `1 / K`.
    pub dn_dt_per_k: f64,
    /// Linear coefficient of thermal expansion in `1 / K`.
    pub cte_per_k: f64,
    /// Published catalog tolerance on refractive index `±Δn` (95% catalog grade).
    pub index_tolerance_abs: f64,
    /// Published catalog reference index at helium d-line (`587.5618 nm`).
    pub catalog_nd: f64,
    /// Published catalog Abbe number `V_d`.
    pub catalog_vd: f64,
}

impl OpticalGlassSpec {
    /// Validate dispersion parameters and construct an upstream `fs-render`
    /// `SellmeierIor` glass handle.
    pub(crate) fn to_bridged(&self) -> Result<BridgedGlass, OpticsError> {
        BridgedGlass::try_new(
            self.sellmeier_b,
            self.sellmeier_c_um2,
            self.wavelength_bounds_nm,
        )
    }

    /// Evaluate the phase refractive index `n(lambda)` at `wavelength_nm` and
    /// `temperature_k` using the upstream `fs-render` Sellmeier evaluator plus
    /// first-order thermo-optic shift `dn/dT · (T - T_ref)`.
    pub fn phase_index_at(
        &self,
        wavelength_nm: f64,
        temperature_k: f64,
    ) -> Result<f64, OpticsError> {
        if !temperature_k.is_finite() || temperature_k <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "temperature_k",
                value: temperature_k,
            });
        }
        let n0 = self.to_bridged()?.phase_index(wavelength_nm)?;
        Ok(n0 + self.dn_dt_per_k * (temperature_k - self.reference_temp_k))
    }

    /// Evaluate the optical group refractive index `n_g(lambda) = n - lambda dn/dlambda`
    /// at the reference temperature via upstream `fs-render`.
    pub fn group_index(&self, wavelength_nm: f64) -> Result<f64, OpticsError> {
        self.to_bridged()?.group_index(wavelength_nm)
    }

    /// Compute the Abbe number `V_d = (n_d - 1) / (n_F - n_C)` from the
    /// Sellmeier curve (`587.5618 nm`, `486.1327 nm`, `656.2725 nm`).
    pub fn computed_abbe_vd(&self) -> Result<f64, OpticsError> {
        let g = self.to_bridged()?;
        let nd = g.phase_index(587.5618)?;
        let nf = g.phase_index(486.1327)?;
        let nc = g.phase_index(656.2725)?;
        Ok((nd - 1.0) / (nf - nc))
    }

    /// SCHOTT N-BK7 borosilicate crown optical glass (`517642.251`).
    #[must_use]
    pub fn schott_nbk7() -> Self {
        Self {
            id: "schott-nbk7".to_string(),
            sellmeier_b: [1.039_612_12, 0.231_792_344, 1.010_469_45],
            sellmeier_c_um2: [0.006_000_698_67, 0.020_017_914_4, 103.560_653],
            wavelength_bounds_nm: (300.0, 2500.0),
            reference_temp_k: 293.15,
            dn_dt_per_k: 1.6e-6,
            cte_per_k: 7.1e-6,
            index_tolerance_abs: 0.0005,
            catalog_nd: 1.516_80,
            catalog_vd: 64.17,
        }
    }

    /// SCHOTT B 270 i superwite crown window glass.
    #[must_use]
    pub fn schott_b270() -> Self {
        Self {
            id: "schott-b270".to_string(),
            sellmeier_b: [1.059_631_42, 0.229_442_956, 1.106_473_97],
            sellmeier_c_um2: [0.003_520_365_49, 0.032_098_963, 95.281_358],
            wavelength_bounds_nm: (360.0, 2000.0),
            reference_temp_k: 293.15,
            dn_dt_per_k: 2.8e-6,
            cte_per_k: 9.4e-6,
            index_tolerance_abs: 0.0015,
            catalog_nd: 1.522_99,
            catalog_vd: 58.50,
        }
    }

    /// SCHOTT N-SF11 dense flint optical glass (`785258.322`).
    #[must_use]
    pub fn schott_nsf11() -> Self {
        Self {
            id: "schott-nsf11".to_string(),
            sellmeier_b: [1.737_596_95, 0.313_747_346, 1.898_781_01],
            sellmeier_c_um2: [0.013_188_707, 0.062_306_814_2, 155.236_29],
            wavelength_bounds_nm: (380.0, 2500.0),
            reference_temp_k: 293.15,
            dn_dt_per_k: 1.13e-5,
            cte_per_k: 8.5e-6,
            index_tolerance_abs: 0.0005,
            catalog_nd: 1.784_72,
            catalog_vd: 25.76,
        }
    }

    /// Zeonex E48R cyclic olefin polymer (1-term Sultanova et al. 2009 Sellmeier).
    #[must_use]
    pub fn zeonex_e48r() -> Self {
        Self {
            id: "zeonex-e48r".to_string(),
            sellmeier_b: [1.2969, 0.0, 0.0],
            sellmeier_c_um2: [0.011_721, 0.0, 0.0],
            wavelength_bounds_nm: (436.0, 1052.0),
            reference_temp_k: 293.15,
            dn_dt_per_k: -1.2e-4,
            cte_per_k: 6.0e-5,
            index_tolerance_abs: 0.0010,
            catalog_nd: 1.530_52,
            catalog_vd: 51.79,
        }
    }

    /// Parse a `frankensim.matdb-source.v1` `properties.tsv` bundle directory
    /// under `data/matdb/<material>/`.
    pub fn load_from_matdb_dir(dir: &Path) -> Result<Self, OpticsError> {
        let props_path = dir.join("properties.tsv");
        let text = std::fs::read_to_string(&props_path).map_err(|err| {
            OpticsError::Upstream(format!("cannot read {}: {err}", props_path.display()))
        })?;
        let id = dir
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown")
            .to_string();

        let mut scalars: BTreeMap<String, f64> = BTreeMap::new();
        let mut uncert_abs: BTreeMap<String, f64> = BTreeMap::new();
        let mut wl_min_nm = 300.0_f64;
        let mut wl_max_nm = 2500.0_f64;
        let mut found_wl = false;

        for (line_idx, raw) in text.lines().enumerate() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if line_idx == 0 {
                if line != "frankensim.matdb-source.v1" {
                    return Err(OpticsError::Upstream(format!(
                        "unexpected matdb header in {}: {line}",
                        props_path.display()
                    )));
                }
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            match cols.first().copied() {
                Some("scalar") if cols.len() >= 6 => {
                    let key = cols[1];
                    let val: f64 = cols[4].parse().map_err(|_| {
                        OpticsError::Upstream(format!(
                            "invalid scalar value for {key} in {}",
                            props_path.display()
                        ))
                    })?;
                    scalars.insert(key.to_string(), val);
                }
                Some("uncertainty") if cols.len() >= 5 => {
                    let key = cols[1];
                    if cols[2] == "absolute"
                        && let Ok(val) = cols[3].parse::<f64>()
                    {
                        uncert_abs.insert(key.to_string(), val);
                    }
                }
                Some("validity")
                    if cols.len() >= 6 && cols[1] == "b1" && cols[2] == "wavelength" =>
                {
                    if let (Ok(lo), Ok(hi)) = (cols[3].parse::<f64>(), cols[4].parse::<f64>()) {
                        let scale = if cols[5] == "m" { 1.0e9 } else { 1.0 };
                        wl_min_nm = lo * scale;
                        wl_max_nm = hi * scale;
                        found_wl = true;
                    }
                }
                _ => {}
            }
        }

        let req = |k: &str| -> Result<f64, OpticsError> {
            scalars.get(k).copied().ok_or_else(|| {
                OpticsError::Upstream(format!("missing scalar `{k}` in {}", props_path.display()))
            })
        };

        let spec = Self {
            id,
            sellmeier_b: [
                req("b1")?,
                scalars.get("b2").copied().unwrap_or(0.0),
                scalars.get("b3").copied().unwrap_or(0.0),
            ],
            sellmeier_c_um2: [
                req("c1")?,
                scalars.get("c2").copied().unwrap_or(0.0),
                scalars.get("c3").copied().unwrap_or(0.0),
            ],
            wavelength_bounds_nm: if found_wl {
                (wl_min_nm, wl_max_nm)
            } else {
                (400.0, 1050.0)
            },
            reference_temp_k: 293.15,
            dn_dt_per_k: req("dn-dt")?,
            cte_per_k: req("cte")?,
            index_tolerance_abs: uncert_abs.get("nd").copied().unwrap_or(0.001),
            catalog_nd: req("nd")?,
            catalog_vd: req("vd")?,
        };
        // Validate against upstream SellmeierIor immediately.
        let _ = spec.to_bridged()?;
        Ok(spec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn matdb_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
            .join("matdb")
    }

    #[test]
    fn builtin_glasses_match_published_nd_and_abbe_numbers() {
        for glass in [
            OpticalGlassSpec::schott_nbk7(),
            OpticalGlassSpec::schott_b270(),
            OpticalGlassSpec::schott_nsf11(),
            OpticalGlassSpec::zeonex_e48r(),
        ] {
            let nd = glass.phase_index_at(587.5618, 293.15).expect("eval d-line");
            assert!(
                (nd - glass.catalog_nd).abs() < 2.0e-4,
                "{}: computed nd={nd:.6} vs catalog {:.6}",
                glass.id,
                glass.catalog_nd
            );
            let vd = glass.computed_abbe_vd().expect("abbe");
            assert!(
                (vd - glass.catalog_vd).abs() < 0.35,
                "{}: computed vd={vd:.2} vs catalog {:.2}",
                glass.id,
                glass.catalog_vd
            );
            // Normal dispersion in VIS/NIR requires group index n_g > phase index n.
            let n658 = glass.phase_index_at(658.0, 293.15).expect("658nm");
            let ng658 = glass.group_index(658.0).expect("ng 658nm");
            assert!(
                ng658 > n658,
                "{}: expected normal dispersion n_g ({ng658}) > n ({n658})",
                glass.id
            );
        }
    }

    #[test]
    fn matdb_tsv_packs_load_and_match_builtin_prescriptions() {
        let root = matdb_root();
        let expected = [
            ("schott-nbk7", OpticalGlassSpec::schott_nbk7()),
            ("schott-b270", OpticalGlassSpec::schott_b270()),
            ("schott-nsf11", OpticalGlassSpec::schott_nsf11()),
            ("zeonex-e48r", OpticalGlassSpec::zeonex_e48r()),
        ];
        for (dir_name, builtin) in expected {
            let loaded =
                OpticalGlassSpec::load_from_matdb_dir(&root.join(dir_name)).expect("load matdb");
            assert_eq!(loaded.id, builtin.id);
            for wl in [486.1327, 587.5618, 658.0, 905.0] {
                let n_disk = loaded.phase_index_at(wl, 293.15).expect("disk index");
                let n_builtin = builtin.phase_index_at(wl, 293.15).expect("builtin index");
                assert!(
                    (n_disk - n_builtin).abs() < 1.0e-12,
                    "{dir_name} @ {wl} nm: disk={n_disk} builtin={n_builtin}"
                );
            }
            assert!((loaded.dn_dt_per_k - builtin.dn_dt_per_k).abs() < 1.0e-15);
            assert!((loaded.index_tolerance_abs - builtin.index_tolerance_abs).abs() < 1.0e-15);
        }
    }

    #[test]
    fn zeonex_thermo_optic_shift_is_two_orders_stronger_than_nbk7() {
        let nbk7 = OpticalGlassSpec::schott_nbk7();
        let zeonex = OpticalGlassSpec::zeonex_e48r();
        let dt = 40.0; // +40 K warm soak
        let dn_nbk7 = (nbk7.phase_index_at(658.0, 293.15 + dt).unwrap()
            - nbk7.phase_index_at(658.0, 293.15).unwrap())
        .abs();
        let dn_zeonex = (zeonex.phase_index_at(658.0, 293.15 + dt).unwrap()
            - zeonex.phase_index_at(658.0, 293.15).unwrap())
        .abs();
        assert!(dn_zeonex > 50.0 * dn_nbk7);
    }
}
