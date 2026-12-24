//! As-built 2D/3D optomechanical carrier alignment, remount repeatability, and
//! mechanical creep assessment powered by upstream `fs-asbuilt`.
//!
//! Translates measured datum/fiducial correspondences (`design -> measured`)
//! directly into field-stop clearance margins, optical-axis tilt boresight walk,
//! and axial defocus, while preserving `fs-asbuilt`'s explicit R8 noise screen
//! (`well_posed`) and advisory-only claim discipline.

use crate::OpticsError;
use crate::upstream_bridge::{register_2d_rigid, register_3d_rigid};
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_math::det;

/// 2D rigid carrier remount alignment and field-stop clearance report.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CarrierAlignmentReport {
    /// Recovered rigid in-plane rotation in radians (design -> measured).
    pub rotation_rad: f64,
    /// Recovered x translation at coordinate origin in metres.
    pub tx_m: f64,
    /// Recovered y translation at coordinate origin in metres.
    pub ty_m: f64,
    /// Global RMS fiducial fit residual in metres (fit diagnostic only).
    pub residual_rms_m: f64,
    /// Upstream `fs-asbuilt::well_posed` R8 advisory noise-screen result.
    pub well_posed_r8: bool,
    /// Induced lateral displacement `[dx, dy]` at the optical axis in metres.
    pub optical_axis_shift_xy_m: [f64; 2],
    /// Scalar lateral decenter magnitude `hypot(dx, dy)` at the optical axis in metres.
    pub lateral_decenter_m: f64,
    /// Remaining radial clearance margin `stop_half_aperture - spot_radius - lateral_decenter`
    /// in metres (negative indicates field-stop clipping).
    pub clearance_margin_m: f64,
    /// Whether `clearance_margin_m >= 0.0`.
    pub within_clearance: bool,
    /// Explicit evidence claim class (advisory modeled registration).
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

/// Register a 2D carrier remount/datum scan against design fiducials via
/// `fs-asbuilt::register` and evaluate field-stop clearance plus the explicit
/// R8 noise screen (`fs-asbuilt::well_posed`).
pub fn assess_carrier_remount_2d(
    correspondences: &[([f64; 2], [f64; 2])],
    optical_axis_design_xy_m: [f64; 2],
    stop_half_aperture_m: f64,
    beam_spot_radius_m: f64,
    deviation_under_review_m: f64,
) -> Result<CarrierAlignmentReport, OpticsError> {
    if !optical_axis_design_xy_m.iter().all(|v| v.is_finite()) {
        return Err(OpticsError::InvalidParameter {
            field: "optical_axis_design_xy_m",
            value: optical_axis_design_xy_m[0],
        });
    }
    if !stop_half_aperture_m.is_finite() || stop_half_aperture_m <= 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "stop_half_aperture_m",
            value: stop_half_aperture_m,
        });
    }
    if !beam_spot_radius_m.is_finite() || beam_spot_radius_m < 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "beam_spot_radius_m",
            value: beam_spot_radius_m,
        });
    }
    if !deviation_under_review_m.is_finite() || deviation_under_review_m < 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "deviation_under_review_m",
            value: deviation_under_review_m,
        });
    }

    let reg = register_2d_rigid(correspondences, deviation_under_review_m)?;
    let c = det::cos(reg.rotation_rad);
    let s = det::sin(reg.rotation_rad);
    let ax = optical_axis_design_xy_m[0];
    let ay = optical_axis_design_xy_m[1];
    let mapped_x = c * ax - s * ay + reg.tx_m;
    let mapped_y = s * ax + c * ay + reg.ty_m;
    let dx = mapped_x - ax;
    let dy = mapped_y - ay;
    let lateral_decenter_m = det::hypot(dx, dy);
    let clearance_margin_m = stop_half_aperture_m - beam_spot_radius_m - lateral_decenter_m;

    Ok(CarrierAlignmentReport {
        rotation_rad: reg.rotation_rad,
        tx_m: reg.tx_m,
        ty_m: reg.ty_m,
        residual_rms_m: reg.residual_rms_m,
        well_posed_r8: reg.well_posed_r8,
        optical_axis_shift_xy_m: [dx, dy],
        lateral_decenter_m,
        clearance_margin_m,
        within_clearance: clearance_margin_m >= 0.0,
        claim_class: ClaimClass::ShortHorizonReachability,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

/// 3D rigid optomechanical pose, defocus, and optical-axis tilt report via
/// `fs-asbuilt::rigid3::register3`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OptomechPose3dReport {
    /// Row-major `SO(3)` rotation matrix (design -> measured).
    pub rotation: [[f64; 3]; 3],
    /// Rigid translation vector `[tx, ty, tz]` in metres.
    pub translation_m: [f64; 3],
    /// Total 3D rotation angle in radians.
    pub rotation_angle_rad: f64,
    /// Global 3D RMS fiducial fit residual in metres.
    pub residual_rms_m: f64,
    /// Whether the design datum configuration was coplanar.
    pub coplanar_design: bool,
    /// Induced lateral decenter `hypot(dx, dy)` at the optical axis in metres.
    pub lateral_decenter_m: f64,
    /// Induced axial defocus `dz` at the optical axis in metres.
    pub axial_defocus_m: f64,
    /// Tilt angle between nominal `+z` optical axis and rotated `+z` axis in radians.
    pub optical_axis_tilt_rad: f64,
    /// Paraxial focal-plane boresight shift `f * tan(tilt)` in metres.
    pub tilt_induced_spot_shift_m: f64,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

/// Register a 3D optomechanical datum scan (e.g. lens barrel, kinematic mount,
/// or carrier creep measurement) via `fs-asbuilt::rigid3::register3`.
pub fn assess_optomech_pose_3d(
    correspondences: &[([f64; 3], [f64; 3])],
    optical_axis_design_xyz_m: [f64; 3],
    focal_length_m: f64,
) -> Result<OptomechPose3dReport, OpticsError> {
    if !optical_axis_design_xyz_m.iter().all(|v| v.is_finite()) {
        return Err(OpticsError::InvalidParameter {
            field: "optical_axis_design_xyz_m",
            value: optical_axis_design_xyz_m[0],
        });
    }
    if !focal_length_m.is_finite() || focal_length_m <= 0.0 {
        return Err(OpticsError::InvalidParameter {
            field: "focal_length_m",
            value: focal_length_m,
        });
    }

    let reg = register_3d_rigid(correspondences)?;
    let r = reg.rotation;
    let a = optical_axis_design_xyz_m;
    let mapped = [
        r[0][0] * a[0] + r[0][1] * a[1] + r[0][2] * a[2] + reg.translation_m[0],
        r[1][0] * a[0] + r[1][1] * a[1] + r[1][2] * a[2] + reg.translation_m[1],
        r[2][0] * a[0] + r[2][1] * a[1] + r[2][2] * a[2] + reg.translation_m[2],
    ];
    let dx = mapped[0] - a[0];
    let dy = mapped[1] - a[1];
    let dz = mapped[2] - a[2];
    let lateral_decenter_m = det::hypot(dx, dy);

    // Angle between nominal [0, 0, 1] and R * [0, 0, 1] = [r02, r12, r22].
    let sin_tilt = det::hypot(r[0][2], r[1][2]);
    let cos_tilt = r[2][2].clamp(-1.0, 1.0);
    let optical_axis_tilt_rad = det::atan2(sin_tilt, cos_tilt);
    let tilt_induced_spot_shift_m = focal_length_m * det::tan(optical_axis_tilt_rad);

    Ok(OptomechPose3dReport {
        rotation: r,
        translation_m: reg.translation_m,
        rotation_angle_rad: reg.rotation_angle_rad,
        residual_rms_m: reg.residual_rms_m,
        coplanar_design: reg.coplanar_design,
        lateral_decenter_m,
        axial_defocus_m: dz,
        optical_axis_tilt_rad,
        tilt_induced_spot_shift_m,
        claim_class: ClaimClass::ShortHorizonReachability,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

/// Summary envelope across multiple 2D carrier remount or thermal-creep trials.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RemountEnvelopeSummary {
    /// Total number of assessed trials.
    pub trial_count: usize,
    /// Worst-case lateral decenter at the optical axis in metres.
    pub max_lateral_decenter_m: f64,
    /// Worst-case (minimum) field-stop clearance margin in metres.
    pub min_clearance_margin_m: f64,
    /// Worst-case fiducial fit RMS residual in metres.
    pub max_residual_rms_m: f64,
    /// Fraction of trials passing field-stop clearance in `[0, 1]`.
    pub clearance_pass_fraction: f64,
    /// Fraction of trials passing the R8 `well_posed` noise screen in `[0, 1]`.
    pub r8_well_posed_fraction: f64,
}

/// Summarize a slice of [`CarrierAlignmentReport`]s from repeated remount or
/// creep measurements.
pub fn summarize_remount_envelope(
    reports: &[CarrierAlignmentReport],
) -> Result<RemountEnvelopeSummary, OpticsError> {
    if reports.is_empty() {
        return Err(OpticsError::InvalidParameter {
            field: "reports.len",
            value: 0.0,
        });
    }
    let mut max_decenter = 0.0_f64;
    let mut min_margin = f64::INFINITY;
    let mut max_rms = 0.0_f64;
    let mut pass_clearance = 0_usize;
    let mut pass_r8 = 0_usize;
    for r in reports {
        max_decenter = max_decenter.max(r.lateral_decenter_m);
        min_margin = min_margin.min(r.clearance_margin_m);
        max_rms = max_rms.max(r.residual_rms_m);
        if r.within_clearance {
            pass_clearance += 1;
        }
        if r.well_posed_r8 {
            pass_r8 += 1;
        }
    }
    let n = reports.len() as f64;
    Ok(RemountEnvelopeSummary {
        trial_count: reports.len(),
        max_lateral_decenter_m: max_decenter,
        min_clearance_margin_m: min_margin,
        max_residual_rms_m: max_rms,
        clearance_pass_fraction: pass_clearance as f64 / n,
        r8_well_posed_fraction: pass_r8 as f64 / n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn transform_2d(p: [f64; 2], theta: f64, tx: f64, ty: f64) -> [f64; 2] {
        let c = det::cos(theta);
        let s = det::sin(theta);
        [c * p[0] - s * p[1] + tx, s * p[0] + c * p[1] + ty]
    }

    #[test]
    fn carrier_remount_2d_recovers_exact_pose_and_distinguishes_stop_clearance() {
        let design = [
            [-0.015, -0.010],
            [0.015, -0.010],
            [0.015, 0.010],
            [-0.015, 0.010],
        ];
        // Realistic +/-50 um carrier reseat with slight 1.5 mrad yaw.
        let true_theta = 1.5e-3;
        let true_tx = 42.0e-6;
        let true_ty = -27.0e-6;
        let corrs: Vec<_> = design
            .iter()
            .map(|&p| (p, transform_2d(p, true_theta, true_tx, true_ty)))
            .collect();

        // Compare narrow 38 um keyhole half-width (19 um) vs 200 um circular radius (100 um).
        let keyhole_report =
            assess_carrier_remount_2d(&corrs, [0.0, 0.0], 19.0e-6, 12.0e-6, 10.0e-6)
                .expect("keyhole reg");
        let circular_report =
            assess_carrier_remount_2d(&corrs, [0.0, 0.0], 100.0e-6, 12.0e-6, 10.0e-6)
                .expect("circular reg");

        assert!((keyhole_report.rotation_rad - true_theta).abs() < 1.0e-12);
        assert!((keyhole_report.tx_m - true_tx).abs() < 1.0e-12);
        assert!((keyhole_report.ty_m - true_ty).abs() < 1.0e-12);
        assert!(keyhole_report.residual_rms_m < 1.0e-15);
        assert!(keyhole_report.well_posed_r8);

        let expected_decenter = det::hypot(true_tx, true_ty); // ~49.93 um
        assert!((keyhole_report.lateral_decenter_m - expected_decenter).abs() < 1.0e-12);
        assert!(!keyhole_report.within_clearance);
        assert!(keyhole_report.clearance_margin_m < 0.0);
        assert!(circular_report.within_clearance);
        assert!(circular_report.clearance_margin_m > 35.0e-6);

        let summary = summarize_remount_envelope(&[keyhole_report, circular_report])
            .expect("envelope summary");
        assert_eq!(summary.trial_count, 2);
        assert!((summary.clearance_pass_fraction - 0.5).abs() < 1.0e-12);
        assert!((summary.r8_well_posed_fraction - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn r8_noise_screen_rejects_excessive_fiducial_residual() {
        let design = [[-0.01, -0.01], [0.01, -0.01], [0.01, 0.01], [-0.01, 0.01]];
        // Inject non-rigid distortion (+/-40 um) exceeding the 15 um deviation under review.
        let measured = [
            [-0.01 + 40.0e-6, -0.01],
            [0.01 - 40.0e-6, -0.01],
            [0.01 + 40.0e-6, 0.01],
            [-0.01 - 40.0e-6, 0.01],
        ];
        let corrs: Vec<_> = design.into_iter().zip(measured).collect();
        let report =
            assess_carrier_remount_2d(&corrs, [0.0, 0.0], 100.0e-6, 10.0e-6, 15.0e-6).expect("reg");
        assert!(report.residual_rms_m > 15.0e-6);
        assert!(!report.well_posed_r8);
    }

    #[test]
    fn optomech_pose_3d_recovers_defocus_and_barrel_tilt_boresight_walk() {
        let design = [
            [-0.020, -0.020, 0.0],
            [0.020, -0.020, 0.0],
            [0.020, 0.020, 0.0],
            [-0.020, 0.020, 0.0],
            [0.0, 0.0, 0.030],
        ];
        // Pure tilt about Y axis by 2.0 mrad + 85 um axial defocus + 30 um lateral shift.
        let tilt = 2.0e-3;
        let c = det::cos(tilt);
        let s = det::sin(tilt);
        let t = [30.0e-6, -15.0e-6, 85.0e-6];
        let corrs: Vec<_> = design
            .iter()
            .map(|&p| {
                let m = [
                    c * p[0] + s * p[2] + t[0],
                    p[1] + t[1],
                    -s * p[0] + c * p[2] + t[2],
                ];
                (p, m)
            })
            .collect();

        let report = assess_optomech_pose_3d(&corrs, [0.0, 0.0, 0.0], 0.050).expect("3d pose");
        assert!(!report.coplanar_design);
        assert!(report.residual_rms_m < 1.0e-14);
        assert!((report.axial_defocus_m - 85.0e-6).abs() < 1.0e-12);
        assert!((report.optical_axis_tilt_rad - tilt).abs() < 1.0e-12);
        // 50 mm focal length * 2.0 mrad tilt = 100 um focal-plane boresight shift!
        assert!((report.tilt_induced_spot_shift_m - 100.0e-6).abs() < 1.0e-9);
    }
}
