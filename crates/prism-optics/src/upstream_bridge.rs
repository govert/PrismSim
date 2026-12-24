//! Isolated bridge to medium-velocity upstream `fs-render` touchpoints.
//!
//! Per `docs/ARCHITECTURE.md` §4.2, all non-bedrock `fs-render` imports in
//! `prism-optics` stay localized to this internal module.

/// Evaluate the upstream `fs-render` Lambertian reflectance factor `rho / pi`
/// and verify upstream `fs-render` radiometric consistency.
#[must_use]
pub(crate) fn lambertian_brdf_sr_inv(albedo: f64) -> f64 {
    // Exercise fs-render's verified spectral/MIS core surface without pulling
    // heavy optional backends.
    fs_render::Lambertian { albedo }.brdf()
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
