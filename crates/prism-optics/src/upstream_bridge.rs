//! Isolated bridge to medium-velocity upstream `fs-render` and `fs-asbuilt`
//! touchpoints.
//!
//! Per `docs/ARCHITECTURE.md` §4.2, all non-bedrock `fs-render` imports in
//! `prism-optics` stay localized to this internal module.

use crate::OpticsError;
use fs_alloc::{ArenaConfig, ArenaPool};
use fs_exec::{Budget, CancelGate, Cx, ExecMode, StreamKey};
use fs_geom::{Point3, Vec3};
use fs_render::camera::{LensSurface, SequentialLens};
use fs_render::charts::Ray;
use fs_render::dielectric::{
    BeerLambertAbsorption, DielectricGlass, GlassProvenance, SellmeierIor,
};
use fs_render::volumes::transport::scattering::mie::{MieBudget, MieSphere};

/// Evaluate the upstream `fs-render` Lambertian reflectance factor `rho / pi`
/// and verify upstream `fs-render` radiometric consistency.
#[must_use]
pub(crate) fn lambertian_brdf_sr_inv(albedo: f64) -> f64 {
    fs_render::Lambertian { albedo }.brdf()
}

/// Run a deterministic local closure under a clock-free [`fs_exec::Cx`].
pub(crate) fn with_local_cx<T>(seed: u64, kernel_id: u64, f: impl FnOnce(&Cx<'_>) -> T) -> T {
    let gate = CancelGate::new_clock_free();
    let pool = ArenaPool::new(ArenaConfig::default());
    pool.scope(|arena| {
        let cx = Cx::new(
            &gate,
            arena,
            StreamKey {
                seed,
                kernel_id,
                tile: 0,
                iteration: 0,
            },
            Budget::default(),
            ExecMode::Deterministic,
        );
        f(&cx)
    })
}

/// Validated upstream `fs-render` Sellmeier glass wrapper.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BridgedGlass {
    ior: SellmeierIor,
    glass: DielectricGlass,
}

impl BridgedGlass {
    pub(crate) fn try_new(
        b: [f64; 3],
        c_um2: [f64; 3],
        wavelength_bounds_nm: (f64, f64),
    ) -> Result<Self, OpticsError> {
        let ior = SellmeierIor::try_new_in_band(b, c_um2, wavelength_bounds_nm).map_err(|err| {
            OpticsError::Upstream(format!("invalid Sellmeier dispersion: {err:?}"))
        })?;
        let glass =
            DielectricGlass::new(ior, BeerLambertAbsorption::CLEAR, GlassProvenance::Custom);
        Ok(Self { ior, glass })
    }

    pub(crate) fn phase_index(&self, wavelength_nm: f64) -> Result<f64, OpticsError> {
        self.ior
            .eval(wavelength_nm)
            .map_err(|err| OpticsError::Upstream(format!("Sellmeier eval failed: {err:?}")))
    }

    pub(crate) fn group_index(&self, wavelength_nm: f64) -> Result<f64, OpticsError> {
        self.ior
            .group_index(wavelength_nm)
            .map_err(|err| OpticsError::Upstream(format!("Sellmeier group_index failed: {err:?}")))
    }

    #[must_use]
    pub(crate) const fn dielectric(self) -> DielectricGlass {
        self.glass
    }
}

/// Surface description passed into the upstream `SequentialLens` builder.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BridgedSurface {
    pub(crate) vertex_z_m: f64,
    pub(crate) curvature_per_m: f64,
    pub(crate) conic_constant: f64,
    pub(crate) even_coefficients: [f64; 7],
    pub(crate) clear_radius_m: f64,
    pub(crate) medium_after: Option<BridgedGlass>,
}

/// Traced scene-side ray returned by [`BridgedLens::trace_sensor_rays`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TracedSceneRay {
    pub(crate) origin: [f64; 3],
    pub(crate) dir: [f64; 3],
    pub(crate) transmittance: f64,
    pub(crate) optical_path_m: f64,
}

/// Wrapper over upstream [`fs_render::camera::SequentialLens`].
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct BridgedLens {
    inner: SequentialLens,
}

impl BridgedLens {
    pub(crate) fn try_new(
        reference_wavelength_nm: f64,
        surfaces: &[BridgedSurface],
    ) -> Result<Self, OpticsError> {
        let mut built = Vec::with_capacity(surfaces.len());
        for s in surfaces {
            let medium = s.medium_after.map(BridgedGlass::dielectric);
            let surf = if s.conic_constant == 0.0
                && s.even_coefficients.iter().all(|&coeff| coeff == 0.0)
            {
                LensSurface::try_new(s.vertex_z_m, s.curvature_per_m, s.clear_radius_m, medium)
            } else {
                LensSurface::try_new_aspheric(
                    s.vertex_z_m,
                    s.curvature_per_m,
                    s.conic_constant,
                    s.even_coefficients,
                    s.clear_radius_m,
                    medium,
                )
            }
            .map_err(|err| OpticsError::Upstream(format!("invalid lens surface: {err:?}")))?;
            built.push(surf);
        }
        let inner = SequentialLens::try_new(reference_wavelength_nm, &built)
            .map_err(|err| OpticsError::Upstream(format!("invalid sequential lens: {err:?}")))?;
        Ok(Self { inner })
    }

    /// Paraxial `(effective_focal_length_m, object_focus_from_sensor_m)` at the
    /// lens's reference wavelength.
    pub(crate) fn reference_focus(&self) -> Result<(f64, f64), OpticsError> {
        self.inner
            .reference_focus()
            .map_err(|err| OpticsError::Upstream(format!("reference_focus failed: {err:?}")))
    }

    /// Paraxial `(effective_focal_length_m, object_focus_from_sensor_m)` at an
    /// arbitrary admitted wavelength in nanometres.
    pub(crate) fn paraxial_focus_at(&self, wavelength_nm: f64) -> Result<(f64, f64), OpticsError> {
        self.inner
            .paraxial_focus_at(wavelength_nm)
            .map_err(|err| OpticsError::Upstream(format!("paraxial_focus_at failed: {err:?}")))
    }

    /// Trace a batch of sensor-plane rays (`z = 0`, `dir.z > 0`) through the
    /// sequential lens at `wavelength_nm` under a single deterministic `Cx`.
    pub(crate) fn trace_sensor_rays(
        &self,
        rays: &[([f64; 3], [f64; 3])],
        wavelength_nm: f64,
    ) -> Result<Vec<Option<TracedSceneRay>>, OpticsError> {
        with_local_cx(0x5052_4953_4D02, 0x0201, |cx| {
            let mut out = Vec::with_capacity(rays.len());
            for &(origin, dir) in rays {
                let ray = Ray {
                    origin: Point3::new(origin[0], origin[1], origin[2]),
                    dir: Vec3::new(dir[0], dir[1], dir[2]),
                };
                let traced = self
                    .inner
                    .trace_ray(cx, ray, wavelength_nm)
                    .map_err(|err| OpticsError::Upstream(format!("trace_ray failed: {err:?}")))?;
                out.push(traced.map(|r| TracedSceneRay {
                    origin: [r.ray.origin.x, r.ray.origin.y, r.ray.origin.z],
                    dir: [r.ray.dir.x, r.ray.dir.y, r.ray.dir.z],
                    transmittance: r.transmittance,
                    optical_path_m: r.optical_path_m,
                }));
            }
            Ok(out)
        })
    }
}

/// 2D rigid registration result bridged from `fs-asbuilt`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BridgedRegistration2d {
    pub(crate) rotation_rad: f64,
    pub(crate) tx_m: f64,
    pub(crate) ty_m: f64,
    pub(crate) residual_rms_m: f64,
    pub(crate) well_posed_r8: bool,
}

/// Solve a 2D rigid registration via `fs_asbuilt::register` and evaluate the
/// explicit R8 noise screen (`fs_asbuilt::well_posed`).
pub(crate) fn register_2d_rigid(
    correspondences: &[([f64; 2], [f64; 2])],
    deviation_under_review_m: f64,
) -> Result<BridgedRegistration2d, OpticsError> {
    let mut fids = Vec::with_capacity(correspondences.len());
    for &(design, measured) in correspondences {
        let d = fs_asbuilt::Point2::new(design[0], design[1])
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt point2: {err:?}")))?;
        let m = fs_asbuilt::Point2::new(measured[0], measured[1])
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt point2: {err:?}")))?;
        fids.push(fs_asbuilt::Fiducial::new(d, m));
    }
    with_local_cx(0x5052_4953_4D03, 0x0301, |cx| {
        let reg = fs_asbuilt::register(&fids, cx)
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt register: {err:?}")))?;
        let well_posed_r8 = fs_asbuilt::well_posed(&reg, deviation_under_review_m);
        Ok(BridgedRegistration2d {
            rotation_rad: reg.rotation_rad(),
            tx_m: reg.tx(),
            ty_m: reg.ty(),
            residual_rms_m: reg.residual_rms(),
            well_posed_r8,
        })
    })
}

/// 3D rigid Kabsch registration result bridged from `fs-asbuilt::rigid3`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BridgedRegistration3d {
    pub(crate) rotation: [[f64; 3]; 3],
    pub(crate) translation_m: [f64; 3],
    pub(crate) rotation_angle_rad: f64,
    pub(crate) residual_rms_m: f64,
    pub(crate) coplanar_design: bool,
}

/// Solve a 3D rigid Kabsch registration via `fs_asbuilt::rigid3::register3`.
pub(crate) fn register_3d_rigid(
    correspondences: &[([f64; 3], [f64; 3])],
) -> Result<BridgedRegistration3d, OpticsError> {
    let mut fids = Vec::with_capacity(correspondences.len());
    for &(design, measured) in correspondences {
        let d = fs_asbuilt::rigid3::Point3::new(design[0], design[1], design[2])
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt point3: {err:?}")))?;
        let m = fs_asbuilt::rigid3::Point3::new(measured[0], measured[1], measured[2])
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt point3: {err:?}")))?;
        fids.push(fs_asbuilt::rigid3::Fiducial3::new(d, m));
    }
    with_local_cx(0x5052_4953_4D03, 0x0302, |cx| {
        let reg = fs_asbuilt::rigid3::register3(&fids, cx)
            .map_err(|err| OpticsError::Upstream(format!("fs-asbuilt register3: {err:?}")))?;
        Ok(BridgedRegistration3d {
            rotation: *reg.rotation(),
            translation_m: reg.translation(),
            rotation_angle_rad: reg.rotation_angle_rad(),
            residual_rms_m: reg.residual_rms(),
            coplanar_design: reg.condition().coplanar_design(),
        })
    })
}

/// Exact Lorenz–Mie dust optics evaluated via upstream `fs-render::volumes`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BridgedMieOptics {
    pub(crate) size_parameter: f64,
    pub(crate) multipoles: usize,
    pub(crate) extinction_m2: f64,
    pub(crate) scattering_m2: f64,
    pub(crate) absorption_m2: f64,
    pub(crate) mass_extinction_m2_kg: f64,
    pub(crate) asymmetry_g: f64,
    pub(crate) backscatter_phase_sr_inv: f64,
    pub(crate) lidar_ratio_sr: f64,
}

/// Evaluate exact Lorenz–Mie extinction, scattering, asymmetry `g`, and
/// monostatic `180°` lidar ratio `S = C_ext / (C_sca * P(-1))` using upstream
/// `fs-render`'s `MieSphere`.
pub(crate) fn evaluate_mie_sphere(
    radius_m: f64,
    particle_index_n: f64,
    extinction_k: f64,
    host_index_n: f64,
    particle_density_kg_m3: f64,
    wavelength_nm: f64,
) -> Result<BridgedMieOptics, OpticsError> {
    let sphere = MieSphere::try_new(
        radius_m,
        particle_index_n,
        extinction_k,
        host_index_n,
        particle_density_kg_m3,
    )
    .map_err(|err| OpticsError::Upstream(format!("fs-render MieSphere: {err:?}")))?;
    with_local_cx(0x5052_4953_4D04, 0x0401, |cx| {
        let sol = sphere
            .at_wavelength(cx, wavelength_nm, MieBudget::default())
            .map_err(|err| {
                OpticsError::Upstream(format!("fs-render Mie at_wavelength: {err:?}"))
            })?;
        let cs = sol.cross_sections();
        let ext_m2 = cs.extinction_m2();
        let p_back = sol
            .eval_cos(-1.0)
            .map_err(|err| OpticsError::Upstream(format!("fs-render Mie eval_cos(-1): {err:?}")))?;
        let beta_cross = cs.scattering_m2 * p_back;
        let lidar_ratio_sr = if beta_cross > 0.0 {
            ext_m2 / beta_cross
        } else {
            f64::INFINITY
        };
        Ok(BridgedMieOptics {
            size_parameter: sol.size_parameter(),
            multipoles: sol.multipoles(),
            extinction_m2: ext_m2,
            scattering_m2: cs.scattering_m2,
            absorption_m2: cs.absorption_m2,
            mass_extinction_m2_kg: cs.mass_scattering_m2_kg + cs.mass_absorption_m2_kg,
            asymmetry_g: cs.mean_cosine,
            backscatter_phase_sr_inv: p_back,
            lidar_ratio_sr,
        })
    })
}

#[cfg(test)]
mod tests {
    use super::lambertian_brdf_sr_inv;

    #[test]
    fn upstream_lambertian_furnace_matches_brdf() {
        let albedo = 0.42;
        let furnace = fs_render::Lambertian { albedo }.furnace_radiance(1.0, 4);
        assert!((furnace - albedo).abs() <= 1.0e-12);
        assert!((lambertian_brdf_sr_inv(albedo) - albedo / core::f64::consts::PI).abs() <= 1.0e-15);
    }
}
