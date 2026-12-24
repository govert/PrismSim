//! Real-glass sequential lens prescriptions, 3D non-axisymmetric overlap `O(R)`,
//! keyhole/circular field stops, astigmatic `M^2` Gaussian beam clipping, and
//! measured through-focus PSF stack virtual-stop integration.
//!
//! All sequential ray tracing delegates to upstream `fs-render`'s exact
//! `SequentialLens` through [`crate::upstream_bridge`].

use crate::OpticsError;
use crate::glass::OpticalGlassSpec;
use crate::upstream_bridge::{BridgedLens, BridgedSurface};
use fs_math::det;

/// Receiver focal-plane field stop geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FieldStop {
    /// Circular pinhole or detector active circle at `(center_xy_m)`.
    Circular {
        /// Aperture radius in metres (`> 0`).
        radius_m: f64,
        /// Lateral decenter `[x, y]` in metres relative to the optical axis.
        center_xy_m: [f64; 2],
    },
    /// Keyhole field stop: narrow biaxial-parallax slot optionally terminated
    /// with a circular far-field endcap at `+slot_length_m / 2` along the slot axis.
    Keyhole {
        /// Full slot width transverse to parallax in metres (`> 0`).
        slot_width_m: f64,
        /// Total slot length along the parallax axis in metres (`> 0`).
        slot_length_m: f64,
        /// Center `[x, y]` of the rectangular slot in metres.
        center_xy_m: [f64; 2],
        /// Slot long-axis orientation angle in radians (`0` aligns length with `+x`).
        orientation_rad: f64,
        /// Optional circular far-field endcap radius in metres (`>= 0`).
        far_end_radius_m: f64,
    },
}

impl FieldStop {
    /// Validate field-stop dimensions.
    pub fn validate(&self) -> Result<(), OpticsError> {
        match *self {
            Self::Circular {
                radius_m,
                center_xy_m,
            } => {
                if !radius_m.is_finite() || radius_m <= 0.0 {
                    return Err(OpticsError::InvalidParameter {
                        field: "radius_m",
                        value: radius_m,
                    });
                }
                if !center_xy_m.iter().all(|v| v.is_finite()) {
                    return Err(OpticsError::InvalidParameter {
                        field: "center_xy_m",
                        value: center_xy_m[0],
                    });
                }
            }
            Self::Keyhole {
                slot_width_m,
                slot_length_m,
                center_xy_m,
                orientation_rad,
                far_end_radius_m,
            } => {
                for (field, value) in [
                    ("slot_width_m", slot_width_m),
                    ("slot_length_m", slot_length_m),
                ] {
                    if !value.is_finite() || value <= 0.0 {
                        return Err(OpticsError::InvalidParameter { field, value });
                    }
                }
                if !far_end_radius_m.is_finite() || far_end_radius_m < 0.0 {
                    return Err(OpticsError::InvalidParameter {
                        field: "far_end_radius_m",
                        value: far_end_radius_m,
                    });
                }
                if !orientation_rad.is_finite() || !center_xy_m.iter().all(|v| v.is_finite()) {
                    return Err(OpticsError::InvalidParameter {
                        field: "orientation_rad",
                        value: orientation_rad,
                    });
                }
            }
        }
        Ok(())
    }

    /// Return `true` if focal-plane point `[x, y]` lies inside the open stop.
    #[must_use]
    pub fn contains(&self, xy_m: [f64; 2]) -> bool {
        match *self {
            Self::Circular {
                radius_m,
                center_xy_m,
            } => {
                let dx = xy_m[0] - center_xy_m[0];
                let dy = xy_m[1] - center_xy_m[1];
                dx * dx + dy * dy <= radius_m * radius_m
            }
            Self::Keyhole {
                slot_width_m,
                slot_length_m,
                center_xy_m,
                orientation_rad,
                far_end_radius_m,
            } => {
                let dx = xy_m[0] - center_xy_m[0];
                let dy = xy_m[1] - center_xy_m[1];
                let c = det::cos(orientation_rad);
                let s = det::sin(orientation_rad);
                let u = c * dx + s * dy;
                let v = -s * dx + c * dy;
                let in_rect = u.abs() <= 0.5 * slot_length_m && v.abs() <= 0.5 * slot_width_m;
                if in_rect {
                    return true;
                }
                if far_end_radius_m > 0.0 {
                    let du = u - 0.5 * slot_length_m;
                    return du * du + v * v <= far_end_radius_m * far_end_radius_m;
                }
                false
            }
        }
    }

    /// Bounding box `(x_min, x_max, y_min, y_max)` in metres on the focal plane.
    #[must_use]
    pub fn bounding_box_m(&self) -> (f64, f64, f64, f64) {
        match *self {
            Self::Circular {
                radius_m,
                center_xy_m,
            } => (
                center_xy_m[0] - radius_m,
                center_xy_m[0] + radius_m,
                center_xy_m[1] - radius_m,
                center_xy_m[1] + radius_m,
            ),
            Self::Keyhole {
                slot_width_m,
                slot_length_m,
                center_xy_m,
                orientation_rad,
                far_end_radius_m,
            } => {
                let half_l = 0.5 * slot_length_m;
                let half_w = 0.5 * slot_width_m;
                let c = det::cos(orientation_rad).abs();
                let s = det::sin(orientation_rad).abs();
                let u_ext = half_l + far_end_radius_m;
                let v_ext = half_w.max(far_end_radius_m);
                let rx = c * u_ext + s * v_ext;
                let ry = s * u_ext + c * v_ext;
                (
                    center_xy_m[0] - rx,
                    center_xy_m[0] + rx,
                    center_xy_m[1] - ry,
                    center_xy_m[1] + ry,
                )
            }
        }
    }

    /// Open focal-plane area in `m^2` (exact for Circular; deterministic 128×128
    /// quadrature for Keyhole when the endcap overlaps the slot).
    #[must_use]
    pub fn area_m2(&self) -> f64 {
        match *self {
            Self::Circular { radius_m, .. } => core::f64::consts::PI * radius_m * radius_m,
            Self::Keyhole {
                slot_width_m,
                slot_length_m,
                far_end_radius_m,
                ..
            } => {
                if far_end_radius_m <= 0.0 {
                    return slot_width_m * slot_length_m;
                }
                let (x0, x1, y0, y1) = self.bounding_box_m();
                let n = 128_usize;
                let dx = (x1 - x0) / n as f64;
                let dy = (y1 - y0) / n as f64;
                let mut inside = 0_usize;
                for ix in 0..n {
                    let x = x0 + (ix as f64 + 0.5) * dx;
                    for iy in 0..n {
                        let y = y0 + (iy as f64 + 0.5) * dy;
                        if self.contains([x, y]) {
                            inside += 1;
                        }
                    }
                }
                inside as f64 * dx * dy
            }
        }
    }
}

/// Pupil-plane aperture obstruction (coaxial fold mirror, stalk, or septum).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ApertureObstruction {
    /// Unobstructed clear circular pupil.
    None,
    /// Coaxial circular central obstruction of radius `radius_m`.
    CentralCircle {
        /// Obstruction radius in metres (`>= 0`).
        radius_m: f64,
    },
    /// Rectangular central mirror/spider obstruction centered on-axis.
    CentralRect {
        /// Half-width along `x` in metres (`>= 0`).
        half_width_m: f64,
        /// Half-height along `y` in metres (`>= 0`).
        half_height_m: f64,
    },
    /// Split-pupil septum blocking all rays with `x < axis_offset_m`.
    HalfPlaneSeptum {
        /// Septum edge `x` coordinate in metres.
        axis_offset_m: f64,
    },
}

impl ApertureObstruction {
    /// Return `true` if pupil point `[x, y]` is obstructed.
    #[must_use]
    pub fn is_blocked(&self, xy_m: [f64; 2]) -> bool {
        match *self {
            Self::None => false,
            Self::CentralCircle { radius_m } => {
                xy_m[0] * xy_m[0] + xy_m[1] * xy_m[1] <= radius_m * radius_m
            }
            Self::CentralRect {
                half_width_m,
                half_height_m,
            } => xy_m[0].abs() <= half_width_m && xy_m[1].abs() <= half_height_m,
            Self::HalfPlaneSeptum { axis_offset_m } => xy_m[0] < axis_offset_m,
        }
    }
}

/// Real-glass sequential receiver lens backed by upstream `fs-render` `SequentialLens`.
#[derive(Debug, Clone, PartialEq)]
pub struct SequentialLensPrescription {
    /// Human-readable prescription identifier.
    pub name: String,
    /// Design reference wavelength in nanometres.
    pub reference_wavelength_nm: f64,
    /// Rearmost surface vertex coordinate in metres (measured from sensor `z = 0`).
    pub rear_vertex_z_m: f64,
    /// Frontmost (scene-side) surface vertex coordinate in metres.
    pub front_vertex_z_m: f64,
    /// Clear aperture radius in metres.
    pub clear_radius_m: f64,
    lens: BridgedLens,
}

struct OverlapGrids {
    sensor_pts: Vec<[f64; 2]>,
    pupil_pts: Vec<[f64; 2]>,
    d_a_sensor: f64,
    clear_area_fraction: f64,
}

impl SequentialLensPrescription {
    /// Cemented 50 mm EFL, 22 mm clear-aperture `N-SF11` / `N-BK7` achromatic
    /// doublet positioned at its `658 nm` infinity focus (sensor at `z = 0`).
    ///
    /// Adding a positive `sensor_defocus_m` shifts the lens further from the
    /// sensor (e.g. thermal barrel growth or near-range focusing).
    pub fn achromat_doublet_50mm(sensor_defocus_m: f64) -> Result<Self, OpticsError> {
        if !sensor_defocus_m.is_finite() {
            return Err(OpticsError::InvalidParameter {
                field: "sensor_defocus_m",
                value: sensor_defocus_m,
            });
        }
        let crown = OpticalGlassSpec::schott_nbk7().to_bridged()?;
        let flint = OpticalGlassSpec::schott_nsf11().to_bridged()?;
        let clear_radius_m = 0.010; // 20 mm clear aperture stop
        let front_clear_radius_m = 0.012; // oversized front cap avoids on-axis self-vignetting
        let t_flint = 0.0025;
        let t_crown = 0.0055;
        let c0 = 3.5;
        let c1 = 20.6;
        let c2 = -44.0;

        // Compute exact paraxial BFL from a trial placement so sensor_defocus_m = 0
        // focuses the doublet at ~50 m (hyperfocal) at 658 nm.
        let build_surfaces = |z0: f64| {
            [
                BridgedSurface {
                    vertex_z_m: z0,
                    curvature_per_m: c0,
                    conic_constant: 0.0,
                    even_coefficients: [0.0; 7],
                    clear_radius_m,
                    medium_after: Some(flint),
                },
                BridgedSurface {
                    vertex_z_m: z0 + t_flint,
                    curvature_per_m: c1,
                    conic_constant: 0.0,
                    even_coefficients: [0.0; 7],
                    clear_radius_m: front_clear_radius_m,
                    medium_after: Some(crown),
                },
                BridgedSurface {
                    vertex_z_m: z0 + t_flint + t_crown,
                    curvature_per_m: c2,
                    conic_constant: 0.0,
                    even_coefficients: [0.0; 7],
                    clear_radius_m: front_clear_radius_m,
                    medium_after: None,
                },
            ]
        };
        let mut z0 = 0.048;
        let target_focus_m = 50.0;
        for _ in 0..3 {
            let trial = BridgedLens::try_new(658.0, &build_surfaces(z0))?;
            let (efl, obj_focus) = trial.reference_focus()?;
            let beyond_front = obj_focus - (z0 + t_flint + t_crown);
            let dz = (efl * efl / beyond_front) - (efl * efl / target_focus_m);
            z0 -= dz;
        }
        let z0_final = z0 + sensor_defocus_m;
        let lens = BridgedLens::try_new(658.0, &build_surfaces(z0_final))?;
        Ok(Self {
            name: "achromat-doublet-nbk7-nsf11-50mm".to_string(),
            reference_wavelength_nm: 658.0,
            rear_vertex_z_m: z0_final,
            front_vertex_z_m: z0_final + t_flint + t_crown,
            clear_radius_m,
            lens,
        })
    }

    /// Molded 50 mm EFL, 22 mm clear-aperture `Zeonex E48R` plano-aspheric
    /// singlet using the Cartesian-oval prolate-ellipsoid front surface
    /// (`k = -1 / n^2` at `658 nm`) to minimize on-axis spherical aberration.
    pub fn zeonex_asphere_50mm(sensor_defocus_m: f64) -> Result<Self, OpticsError> {
        if !sensor_defocus_m.is_finite() {
            return Err(OpticsError::InvalidParameter {
                field: "sensor_defocus_m",
                value: sensor_defocus_m,
            });
        }
        let zeonex_spec = OpticalGlassSpec::zeonex_e48r();
        let zeonex = zeonex_spec.to_bridged()?;
        let n_ref = zeonex.phase_index(658.0)?;
        let clear_radius_m = 0.010; // 20 mm clear aperture stop
        let front_clear_radius_m = 0.012;
        let thickness = 0.0050;
        let c_front = -1.0 / ((n_ref - 1.0) * 0.050);
        let conic_k = -1.0 / (n_ref * n_ref);
        // Paraxial BFL of a plano-convex lens of thickness d is f - d / n.
        // Add +50 um hyperfocal offset (~50 m nominal object focus) so the
        // paraxial conjugate stays strictly finite and positive across 436–905 nm.
        let z0 = (0.050 - thickness / n_ref) + 50.0e-6 + sensor_defocus_m;

        let surfaces = [
            BridgedSurface {
                vertex_z_m: z0,
                curvature_per_m: 0.0,
                conic_constant: 0.0,
                even_coefficients: [0.0; 7],
                clear_radius_m,
                medium_after: Some(zeonex),
            },
            BridgedSurface {
                vertex_z_m: z0 + thickness,
                curvature_per_m: c_front,
                conic_constant: conic_k,
                even_coefficients: [0.0; 7],
                clear_radius_m: front_clear_radius_m,
                medium_after: None,
            },
        ];
        let lens = BridgedLens::try_new(658.0, &surfaces)?;
        Ok(Self {
            name: "zeonex-e48r-asphere-50mm".to_string(),
            reference_wavelength_nm: 658.0,
            rear_vertex_z_m: z0,
            front_vertex_z_m: z0 + thickness,
            clear_radius_m,
            lens,
        })
    }

    /// Paraxial `(effective_focal_length_m, object_focus_from_sensor_m)` at the
    /// prescription's reference wavelength.
    pub fn reference_focus(&self) -> Result<(f64, f64), OpticsError> {
        self.lens.reference_focus()
    }

    /// Paraxial `(effective_focal_length_m, object_focus_from_sensor_m)` at
    /// `wavelength_nm` (exposes real longitudinal chromatic aberration).
    pub fn paraxial_focus_at(&self, wavelength_nm: f64) -> Result<(f64, f64), OpticsError> {
        self.lens.paraxial_focus_at(wavelength_nm)
    }

    /// Build stratified sensor/pupil grids for reciprocal overlap ray tracing.
    fn sample_overlap_grids(
        &self,
        config: &OverlapGeometryConfig,
    ) -> Result<OverlapGrids, OpticsError> {
        let (x0, x1, y0, y1) = config.field_stop.bounding_box_m();
        let span_x = (x1 - x0).max(1.0e-12);
        let span_y = (y1 - y0).max(1.0e-12);
        let min_span = span_x.min(span_y);
        let ns_x = ((config.stop_grid_n as f64) * (span_x / min_span))
            .round()
            .clamp(config.stop_grid_n as f64, (config.stop_grid_n * 8) as f64)
            as usize;
        let ns_y = ((config.stop_grid_n as f64) * (span_y / min_span))
            .round()
            .clamp(config.stop_grid_n as f64, (config.stop_grid_n * 8) as f64)
            as usize;
        let dx_s = span_x / ns_x as f64;
        let dy_s = span_y / ns_y as f64;

        let mut sensor_pts = Vec::new();
        for ix in 0..ns_x {
            let x = x0 + (ix as f64 + 0.5) * dx_s;
            for iy in 0..ns_y {
                let y = y0 + (iy as f64 + 0.5) * dy_s;
                if config.field_stop.contains([x, y]) {
                    sensor_pts.push([x, y]);
                }
            }
        }
        if sensor_pts.is_empty() {
            return Err(OpticsError::InvalidParameter {
                field: "stop_grid_n",
                value: config.stop_grid_n as f64,
            });
        }

        let np = config.pupil_grid_n;
        let r_p = self.clear_radius_m;
        let dp = (2.0 * r_p) / np as f64;
        let mut pupil_pts = Vec::new();
        let mut total_clear_pupil_pts = 0_usize;
        for ix in 0..np {
            let x = -r_p + (ix as f64 + 0.5) * dp;
            for iy in 0..np {
                let y = -r_p + (iy as f64 + 0.5) * dp;
                if x * x + y * y <= r_p * r_p {
                    total_clear_pupil_pts += 1;
                    if !config.obstruction.is_blocked([x, y]) {
                        pupil_pts.push([x, y]);
                    }
                }
            }
        }
        if total_clear_pupil_pts == 0 || pupil_pts.is_empty() {
            return Err(OpticsError::ObscurationExceedsAperture);
        }
        let clear_area_fraction = pupil_pts.len() as f64 / total_clear_pupil_pts as f64;
        Ok(OverlapGrids {
            sensor_pts,
            pupil_pts,
            d_a_sensor: dx_s * dy_s,
            clear_area_fraction,
        })
    }

    /// Compute the 3D non-axisymmetric geometric overlap `O(R)` at each requested
    /// target range in `ranges_m` by tracing reciprocal rays from the `FieldStop`
    /// through the real-glass `SequentialLens` and evaluating the TX beam footprint
    /// on the target plane at `z = front_vertex_z_m + R`.
    pub fn trace_overlap_curve(
        &self,
        config: &OverlapGeometryConfig,
        ranges_m: &[f64],
    ) -> Result<Vec<OverlapSample>, OpticsError> {
        config.validate()?;
        if ranges_m.is_empty() {
            return Err(OpticsError::InvalidParameter {
                field: "ranges_m.len",
                value: 0.0,
            });
        }
        for &r in ranges_m {
            if !r.is_finite() || r <= 0.0 {
                return Err(OpticsError::InvalidParameter {
                    field: "range_m",
                    value: r,
                });
            }
        }

        let OverlapGrids {
            sensor_pts,
            pupil_pts,
            d_a_sensor,
            clear_area_fraction,
        } = self.sample_overlap_grids(config)?;

        let mut raw_rays = Vec::with_capacity(sensor_pts.len() * pupil_pts.len());
        for &sp in &sensor_pts {
            for &pp in &pupil_pts {
                let dir = [pp[0] - sp[0], pp[1] - sp[1], self.rear_vertex_z_m];
                raw_rays.push(([sp[0], sp[1], 0.0], dir));
            }
        }

        let traced = self
            .lens
            .trace_sensor_rays(&raw_rays, config.wavelength_nm)?;
        if !traced.iter().any(Option::is_some) {
            return Err(OpticsError::Upstream(
                "no sensor rays transmitted through SequentialLens".to_string(),
            ));
        }

        let (efl_m, _) = self.paraxial_focus_at(config.wavelength_nm)?;
        let n_p = pupil_pts.len();
        let n_s = sensor_pts.len();

        let mut results = Vec::with_capacity(ranges_m.len());
        for &range_m in ranges_m {
            let z_target = self.front_vertex_z_m + range_m;
            let wx = det::hypot(
                config.tx_waist_radius_xy_m[0],
                config.tx_divergence_half_rad_xy[0] * range_m,
            );
            let wy = det::hypot(
                config.tx_waist_radius_xy_m[1],
                config.tx_divergence_half_rad_xy[1] * range_m,
            );
            let tx_cx = config.tx_origin_xy_m[0] + config.tx_pointing_rad_xy[0] * range_m;
            let tx_cy = config.tx_origin_xy_m[1] + config.tx_pointing_rad_xy[1] * range_m;

            let mag = range_m / efl_m.abs();
            let d_a_target = d_a_sensor * mag * mag;
            let a_beam = 0.5 * core::f64::consts::PI * wx * wy;
            let cell_scale = d_a_target / a_beam;

            // Integrate over the field stop per pupil sample so each pupil
            // sub-aperture independently saturates at 1.0 when the beam sits
            // wholly inside the stop.
            let mut sum_pupil_overlap = 0.0;
            let mut sum_fresnel = 0.0;
            let mut valid_rays = 0_usize;
            for ip in 0..n_p {
                let mut pupil_capture = 0.0;
                for is in 0..n_s {
                    let Some(ray) = traced[is * n_p + ip] else {
                        continue;
                    };
                    if ray.dir[2] <= 0.0 {
                        continue;
                    }
                    let s = (z_target - ray.origin[2]) / ray.dir[2];
                    if s <= 0.0 {
                        continue;
                    }
                    let hit_x = ray.origin[0] + s * ray.dir[0];
                    let hit_y = ray.origin[1] + s * ray.dir[1];
                    let ux = (hit_x - tx_cx) / wx;
                    let uy = (hit_y - tx_cy) / wy;
                    pupil_capture += cell_scale * det::exp(-2.0 * (ux * ux + uy * uy));
                    sum_fresnel += ray.transmittance;
                    valid_rays += 1;
                }
                sum_pupil_overlap += pupil_capture.clamp(0.0, 1.0);
            }

            let captured_fraction = (sum_pupil_overlap / n_p as f64).clamp(0.0, 1.0);
            let mean_t = if valid_rays > 0 {
                sum_fresnel / valid_rays as f64
            } else {
                0.0
            };

            results.push(OverlapSample {
                range_m,
                geometric_overlap: captured_fraction * clear_area_fraction,
                stop_encircled_fraction: captured_fraction,
                clear_pupil_fraction: clear_area_fraction,
                mean_fresnel_transmittance: mean_t,
            });
        }
        Ok(results)
    }
}

/// Configuration for 3D non-axisymmetric overlap tracing through a
/// [`SequentialLensPrescription`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OverlapGeometryConfig {
    /// Tracing wavelength in nanometres.
    pub wavelength_nm: f64,
    /// Focal-plane field stop (`Circular` or `Keyhole`).
    pub field_stop: FieldStop,
    /// Pupil-plane aperture obstruction.
    pub obstruction: ApertureObstruction,
    /// TX aperture origin offset `[x, y]` in metres relative to RX optical axis
    /// (`[0, 0]` = coaxial; `[0.018, 0.0]` = 18 mm biaxial baseline).
    pub tx_origin_xy_m: [f64; 2],
    /// TX beam pointing offset `[theta_x, theta_y]` in radians relative to RX axis.
    pub tx_pointing_rad_xy: [f64; 2],
    /// TX `1/e^2` beam waist radii `[w0_x, w0_y]` in metres at `z = 0`.
    pub tx_waist_radius_xy_m: [f64; 2],
    /// TX `1/e^2` half-angle far-field divergence `[div_x, div_y]` in radians.
    pub tx_divergence_half_rad_xy: [f64; 2],
    /// Stratified sampling grid size across the field stop (`>= 5`).
    pub stop_grid_n: usize,
    /// Stratified sampling grid size across the pupil (`>= 5`).
    pub pupil_grid_n: usize,
}

impl OverlapGeometryConfig {
    /// Validate overlap tracing parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        self.field_stop.validate()?;
        if !self.wavelength_nm.is_finite() || self.wavelength_nm <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "wavelength_nm",
                value: self.wavelength_nm,
            });
        }
        for (field, pair) in [
            ("tx_waist_radius_xy_m", self.tx_waist_radius_xy_m),
            ("tx_divergence_half_rad_xy", self.tx_divergence_half_rad_xy),
        ] {
            for v in pair {
                if !v.is_finite() || v <= 0.0 {
                    return Err(OpticsError::InvalidParameter { field, value: v });
                }
            }
        }
        if self.stop_grid_n < 3 {
            return Err(OpticsError::InvalidParameter {
                field: "stop_grid_n",
                value: self.stop_grid_n as f64,
            });
        }
        if self.pupil_grid_n < 3 {
            return Err(OpticsError::InvalidParameter {
                field: "pupil_grid_n",
                value: self.pupil_grid_n as f64,
            });
        }
        Ok(())
    }
}

/// Range-resolved overlap output sample from [`SequentialLensPrescription::trace_overlap_curve`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OverlapSample {
    /// One-way target range in metres.
    pub range_m: f64,
    /// Net geometric overlap `O(R) = stop_encircled_fraction * clear_pupil_fraction` in `[0, 1]`.
    pub geometric_overlap: f64,
    /// Fraction of TX beam energy collected inside the field stop (excluding pupil obstruction).
    pub stop_encircled_fraction: f64,
    /// Unobstructed fraction of the circular clear aperture.
    pub clear_pupil_fraction: f64,
    /// Average Fresnel transmittance of traced rays across all lens interfaces.
    pub mean_fresnel_transmittance: f64,
}

/// Astigmatic `M^2` Gaussian laser beam propagation and aperture/slit clipping model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AstigmaticBeam {
    /// Wavelength in metres (`> 0`).
    pub wavelength_m: f64,
    /// Fast/slow axis `1/e^2` waist radii `[w0_x, w0_y]` in metres (`> 0`).
    pub waist_radius_xy_m: [f64; 2],
    /// Fast/slow axis waist axial positions `[z0_x, z0_y]` in metres.
    pub waist_z_xy_m: [f64; 2],
    /// Fast/slow axis beam quality factors `[M_x^2, M_y^2]` (`>= 1.0`).
    pub m2_xy: [f64; 2],
}

impl AstigmaticBeam {
    /// Validate astigmatic beam parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        if !self.wavelength_m.is_finite() || self.wavelength_m <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "wavelength_m",
                value: self.wavelength_m,
            });
        }
        for (field, val) in [
            ("waist_radius_x", self.waist_radius_xy_m[0]),
            ("waist_radius_y", self.waist_radius_xy_m[1]),
        ] {
            if !val.is_finite() || val <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        for (field, val) in [("m2_x", self.m2_xy[0]), ("m2_y", self.m2_xy[1])] {
            if !val.is_finite() || val < 1.0 {
                return Err(OpticsError::InvalidParameter { field, value: val });
            }
        }
        Ok(())
    }

    /// Rayleigh ranges `[z_Rx, z_Ry]` in metres (`pi w_0^2 / (M^2 lambda)`).
    #[must_use]
    pub fn rayleigh_ranges_m(&self) -> [f64; 2] {
        [
            core::f64::consts::PI * self.waist_radius_xy_m[0] * self.waist_radius_xy_m[0]
                / (self.m2_xy[0] * self.wavelength_m),
            core::f64::consts::PI * self.waist_radius_xy_m[1] * self.waist_radius_xy_m[1]
                / (self.m2_xy[1] * self.wavelength_m),
        ]
    }

    /// `1/e^2` beam radii `[w_x(z), w_y(z)]` in metres at axial plane `z_m`.
    #[must_use]
    pub fn radii_at_m(&self, z_m: f64) -> [f64; 2] {
        let zr = self.rayleigh_ranges_m();
        let rx = (z_m - self.waist_z_xy_m[0]) / zr[0];
        let ry = (z_m - self.waist_z_xy_m[1]) / zr[1];
        [
            self.waist_radius_xy_m[0] * det::hypot(1.0, rx),
            self.waist_radius_xy_m[1] * det::hypot(1.0, ry),
        ]
    }

    /// Exact 1D `D99` full-width diameters `[D99_x, D99_y]` containing 99% of
    /// optical power along each independent axis (`2 * 1.28791465 * w`).
    #[must_use]
    pub fn d99_full_widths_at_m(&self, z_m: f64) -> [f64; 2] {
        // erf(sqrt(2) * a / w) = 0.99 => sqrt(2)*a/w = 1.8213863677184494
        const TWO_A_OVER_W_99: f64 = 2.575_829_303_548_900_4;
        let w = self.radii_at_m(z_m);
        [w[0] * TWO_A_OVER_W_99, w[1] * TWO_A_OVER_W_99]
    }

    /// Exact closed-form power transmittance through a centered rectangular
    /// aperture `[-half_w_x, +half_w_x] × [-half_w_y, +half_w_y]` at plane `z_m`
    /// using `fs_math::det::erf`.
    #[must_use]
    pub fn rectangular_aperture_transmittance(
        &self,
        half_width_x_m: f64,
        half_width_y_m: f64,
        z_m: f64,
    ) -> f64 {
        let w = self.radii_at_m(z_m);
        let tx = det::erf(core::f64::consts::SQRT_2 * half_width_x_m.max(0.0) / w[0]);
        let ty = det::erf(core::f64::consts::SQRT_2 * half_width_y_m.max(0.0) / w[1]);
        (tx * ty).clamp(0.0, 1.0)
    }

    /// Power transmittance through a centered circular clear aperture of radius
    /// `radius_m` at plane `z_m` (exact closed form `1 - exp(-2 R^2 / w^2)` for
    /// circularly symmetric beams, deterministic 64-point angular Gauss-like
    /// integration for astigmatic beams).
    #[must_use]
    pub fn circular_aperture_transmittance(&self, radius_m: f64, z_m: f64) -> f64 {
        let r = radius_m.max(0.0);
        let w = self.radii_at_m(z_m);
        if (w[0] - w[1]).abs() <= 1.0e-12 * w[0].max(w[1]) {
            return (-det::expm1(-2.0 * (r * r) / (w[0] * w[0]))).clamp(0.0, 1.0);
        }
        // In polar coordinates for an elliptical Gaussian:
        //   T = (1 / (2 pi)) ∫_0^{2 pi} [1 - exp(-2 r^2 (cos^2(phi)/wx^2 + sin^2(phi)/wy^2))] dphi
        // wait: Jacobian is exact in scaled coordinates u = x/wx, v = y/wy!
        // In (u, v) plane the boundary is u^2 * wx^2 + v^2 * wy^2 = r^2,
        // i.e. rho_max(psi)^2 = r^2 / (wx^2 cos^2(psi) + wy^2 sin^2(psi)).
        let n_ang = 128_usize;
        let dpsi = 2.0 * core::f64::consts::PI / n_ang as f64;
        let mut acc = 0.0;
        for i in 0..n_ang {
            let psi = (i as f64 + 0.5) * dpsi;
            let c = det::cos(psi);
            let s = det::sin(psi);
            let denom = (w[0] * c) * (w[0] * c) + (w[1] * s) * (w[1] * s);
            let rho2 = (r * r) / denom;
            acc += -det::expm1(-2.0 * rho2);
        }
        (acc / n_ang as f64).clamp(0.0, 1.0)
    }

    /// Fresnel diffraction number `N_F = a^2 / (lambda * z)` of a narrow slot
    /// of full width `slot_width_m` observed at downstream propagation distance
    /// `distance_m` (`N_F << 1` indicates strong Fraunhofer slot diffraction).
    #[must_use]
    pub fn slot_fresnel_number(&self, slot_width_m: f64, distance_m: f64) -> f64 {
        let half_w = 0.5 * slot_width_m;
        (half_w * half_w) / (self.wavelength_m * distance_m)
    }
}

/// Measured or simulated 2D PSF slice at a specific defocus plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PsfSlice {
    /// Axial defocus offset in metres relative to nominal best focus.
    pub defocus_m: f64,
    /// Grid columns (x dimension).
    pub nx: usize,
    /// Grid rows (y dimension).
    pub ny: usize,
    /// Square pixel pitch in metres (`> 0`).
    pub pixel_pitch_m: f64,
    /// Row-major non-negative intensity samples (`len == nx * ny`).
    pub intensity: Vec<f64>,
}

impl PsfSlice {
    /// Validate dimensions and non-negative finite pixel samples.
    pub fn validate(&self) -> Result<(), OpticsError> {
        if self.nx == 0 || self.ny == 0 || self.intensity.len() != self.nx * self.ny {
            return Err(OpticsError::InvalidParameter {
                field: "psf_grid_len",
                value: self.intensity.len() as f64,
            });
        }
        if !self.pixel_pitch_m.is_finite() || self.pixel_pitch_m <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "pixel_pitch_m",
                value: self.pixel_pitch_m,
            });
        }
        let mut total = 0.0;
        for &v in &self.intensity {
            if !v.is_finite() || v < 0.0 {
                return Err(OpticsError::InvalidParameter {
                    field: "psf_intensity",
                    value: v,
                });
            }
            total += v;
        }
        if total <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "psf_total",
                value: total,
            });
        }
        Ok(())
    }

    /// Generate a synthetic centered Gaussian PSF slice (useful for tests and
    /// analytical cross-checks).
    pub fn synthetic_gaussian(
        defocus_m: f64,
        nx: usize,
        ny: usize,
        pixel_pitch_m: f64,
        sigma_x_m: f64,
        sigma_y_m: f64,
    ) -> Result<Self, OpticsError> {
        if sigma_x_m <= 0.0 || sigma_y_m <= 0.0 {
            return Err(OpticsError::InvalidParameter {
                field: "sigma_m",
                value: sigma_x_m.min(sigma_y_m),
            });
        }
        let mut intensity = Vec::with_capacity(nx * ny);
        let cx = 0.5 * (nx as f64 - 1.0);
        let cy = 0.5 * (ny as f64 - 1.0);
        for iy in 0..ny {
            let y = (iy as f64 - cy) * pixel_pitch_m;
            for ix in 0..nx {
                let x = (ix as f64 - cx) * pixel_pitch_m;
                let g = det::exp(
                    -0.5 * ((x * x) / (sigma_x_m * sigma_x_m) + (y * y) / (sigma_y_m * sigma_y_m)),
                );
                intensity.push(g);
            }
        }
        let slice = Self {
            defocus_m,
            nx,
            ny,
            pixel_pitch_m,
            intensity,
        };
        slice.validate()?;
        Ok(slice)
    }

    /// Integrate encircled energy fraction inside an arbitrary virtual
    /// [`FieldStop`] placed on the PSF grid.
    pub fn encircled_energy(&self, stop: &FieldStop) -> Result<f64, OpticsError> {
        self.validate()?;
        stop.validate()?;
        let cx = 0.5 * (self.nx as f64 - 1.0);
        let cy = 0.5 * (self.ny as f64 - 1.0);
        let mut inside = 0.0;
        let mut total = 0.0;
        for iy in 0..self.ny {
            let y = (iy as f64 - cy) * self.pixel_pitch_m;
            for ix in 0..self.nx {
                let x = (ix as f64 - cx) * self.pixel_pitch_m;
                let w = self.intensity[iy * self.nx + ix];
                total += w;
                if stop.contains([x, y]) {
                    inside += w;
                }
            }
        }
        Ok((inside / total).clamp(0.0, 1.0))
    }
}

/// Through-focus PSF stack allowing measured optical bench data to be evaluated
/// against candidate virtual field stops (`Circular` or `Keyhole`).
#[derive(Debug, Clone, PartialEq)]
pub struct PsfStack {
    /// Ordered defocus slices.
    pub slices: Vec<PsfSlice>,
}

impl PsfStack {
    /// Evaluate `(defocus_m, encircled_energy)` across every slice in the stack.
    pub fn through_focus_ee(&self, stop: &FieldStop) -> Result<Vec<(f64, f64)>, OpticsError> {
        stop.validate()?;
        let mut out = Vec::with_capacity(self.slices.len());
        for slice in &self.slices {
            out.push((slice.defocus_m, slice.encircled_energy(stop)?));
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn real_glass_doublet_is_achromatic_compared_to_zeonex_singlet() {
        let doublet = SequentialLensPrescription::achromat_doublet_50mm(0.0).expect("doublet");
        let singlet = SequentialLensPrescription::zeonex_asphere_50mm(0.0).expect("singlet");

        let (f_d_658, obj_d_658) = doublet.paraxial_focus_at(658.0).expect("d658");
        let (f_d_486, _) = doublet.paraxial_focus_at(486.1327).expect("d486");
        let (f_s_658, _) = singlet.paraxial_focus_at(658.0).expect("s658");
        let (f_s_486, _) = singlet.paraxial_focus_at(486.1327).expect("s486");

        // Both lenses have ~50 mm EFL at 658 nm, and the doublet focuses near ~50 m.
        assert!((f_d_658 - 0.050).abs() < 0.005, "doublet efl={f_d_658}");
        assert!(
            (obj_d_658 - 50.0).abs() < 1.0,
            "doublet focus={obj_d_658:.3} m"
        );
        assert!((f_s_658 - 0.050).abs() < 0.001, "singlet efl={f_s_658}");

        // The cemented N-BK7/N-SF11 doublet has dramatically lower F–C chromatic
        // focal shift than the single-element Zeonex asphere.
        let shift_doublet = (f_d_658 - f_d_486).abs();
        let shift_singlet = (f_s_658 - f_s_486).abs();
        assert!(
            shift_doublet < 0.25 * shift_singlet,
            "expected achromat shift ({shift_doublet:.6} m) << singlet shift ({shift_singlet:.6} m)"
        );
    }

    #[test]
    fn biaxial_keyhole_recovers_near_range_overlap_versus_circular_pinhole() {
        let lens = SequentialLensPrescription::zeonex_asphere_50mm(0.0).expect("lens");
        let ranges = [2.5, 5.0, 25.0, 100.0];

        let pinhole_cfg = OverlapGeometryConfig {
            wavelength_nm: 658.0,
            field_stop: FieldStop::Circular {
                radius_m: 100.0e-6,
                center_xy_m: [0.0, 0.0],
            },
            obstruction: ApertureObstruction::None,
            tx_origin_xy_m: [0.025, 0.0], // 25 mm biaxial baseline
            tx_pointing_rad_xy: [0.0, 0.0],
            tx_waist_radius_xy_m: [0.002, 0.002],
            tx_divergence_half_rad_xy: [0.0005, 0.0005],
            stop_grid_n: 17,
            pupil_grid_n: 7,
        };

        // Keyhole slot extending along the biaxial parallax axis (-x on sensor
        // corresponds to +x in scene space after lens inversion), with its
        // circular far-field endcap centered on the optical axis [0, 0].
        let keyhole_cfg = OverlapGeometryConfig {
            field_stop: FieldStop::Keyhole {
                slot_width_m: 160.0e-6,
                slot_length_m: 1.0e-3,
                center_xy_m: [-0.50e-3, 0.0],
                orientation_rad: 0.0,
                far_end_radius_m: 100.0e-6,
            },
            ..pinhole_cfg
        };

        let pinhole = lens
            .trace_overlap_curve(&pinhole_cfg, &ranges)
            .expect("pinhole overlap");
        let keyhole = lens
            .trace_overlap_curve(&keyhole_cfg, &ranges)
            .expect("keyhole overlap");

        // At near range (2.5 m), biaxial parallax shifts the spot off-axis by
        // f * b / R ≈ 0.050 * 0.025 / 2.5 = 500 um, missing the 100 um pinhole
        // while landing squarely inside the keyhole slot.
        assert!(
            keyhole[0].geometric_overlap > 5.0 * pinhole[0].geometric_overlap,
            "near-range keyhole ({:.4}) should strongly exceed pinhole ({:.4})",
            keyhole[0].geometric_overlap,
            pinhole[0].geometric_overlap
        );
        // At far range (100 m), both converge to high overlap.
        assert!(
            pinhole[3].geometric_overlap > 0.75,
            "far-range pinhole overlap={:.4}",
            pinhole[3].geometric_overlap
        );
        assert!(
            keyhole[3].geometric_overlap > 0.75,
            "far-range keyhole overlap={:.4}",
            keyhole[3].geometric_overlap
        );

        // Coaxial central fold-mirror obstruction reduces clear_pupil_fraction
        // according to 1 - (r_obs / r_clear)^2.
        let coax_cfg = OverlapGeometryConfig {
            obstruction: ApertureObstruction::CentralCircle { radius_m: 0.004 },
            tx_origin_xy_m: [0.0, 0.0],
            pupil_grid_n: 15,
            ..pinhole_cfg
        };
        let coax = lens
            .trace_overlap_curve(&coax_cfg, &[50.0])
            .expect("coaxial overlap");
        let expected_clear = 1.0 - (0.004_f64 / lens.clear_radius_m).powi(2);
        assert!(
            (coax[0].clear_pupil_fraction - expected_clear).abs() < 0.04,
            "clear_pupil_fraction={:.4} vs expected {expected_clear:.4}",
            coax[0].clear_pupil_fraction
        );
    }

    #[test]
    fn astigmatic_beam_d99_and_circular_clipping_match_closed_form_oracles() {
        let beam = AstigmaticBeam {
            wavelength_m: 658.0e-9,
            waist_radius_xy_m: [1.0e-3, 1.0e-3],
            waist_z_xy_m: [0.0, 0.0],
            m2_xy: [1.2, 2.5],
        };
        beam.validate().expect("valid beam");

        // At z = 0, w_x = w_y = 1.0 mm, so circular aperture at R = w gives 1 - e^-2.
        let t_circ = beam.circular_aperture_transmittance(1.0e-3, 0.0);
        let expected_circ = 1.0 - det::exp(-2.0);
        assert!(
            (t_circ - expected_circ).abs() < 1.0e-12,
            "t_circ={t_circ} vs {expected_circ}"
        );

        // At z = 5 m, D99 full-width slit passes 0.99 * 0.99 = 0.9801 of total power!
        let d99 = beam.d99_full_widths_at_m(5.0);
        let t_d99 = beam.rectangular_aperture_transmittance(0.5 * d99[0], 0.5 * d99[1], 5.0);
        assert!(
            (t_d99 - 0.99 * 0.99).abs() < 1.0e-6,
            "t_d99={t_d99} vs {}",
            0.99 * 0.99
        );

        // Slow axis (M^2 = 2.5) diverges faster than fast axis (M^2 = 1.2) in far field.
        let w_far = beam.radii_at_m(20.0);
        assert!(w_far[1] > 1.8 * w_far[0], "w_far={w_far:?}");

        // Narrow 38 um slot observed 15 mm downstream has tiny Fresnel number (strong diffraction).
        let nf = beam.slot_fresnel_number(38.0e-6, 0.015);
        assert!(nf < 0.05, "expected Fraunhofer slot regime, N_F={nf}");
    }

    #[test]
    fn psf_stack_integrates_virtual_circular_and_keyhole_stops() {
        let best_focus =
            PsfSlice::synthetic_gaussian(0.0, 101, 101, 2.0e-6, 15.0e-6, 15.0e-6).expect("psf0");
        let defocused = PsfSlice::synthetic_gaussian(120.0e-6, 101, 101, 2.0e-6, 40.0e-6, 40.0e-6)
            .expect("psf1");
        let stack = PsfStack {
            slices: vec![best_focus, defocused],
        };

        let stop = FieldStop::Circular {
            radius_m: 30.0e-6,
            center_xy_m: [0.0, 0.0],
        };
        let curve = stack.through_focus_ee(&stop).expect("through-focus");
        // Analytic 2D circular Gaussian EE at r = 2*sigma is 1 - exp(-2) = 0.8647.
        let exact_best = 1.0 - det::exp(-2.0);
        assert!(
            (curve[0].1 - exact_best).abs() < 0.015,
            "best focus EE={:.4} vs exact {exact_best:.4}",
            curve[0].1
        );
        // Defocused PSF spills strongly outside the 30 um radius stop.
        assert!(curve[1].1 < 0.35, "defocused EE={:.4}", curve[1].1);
    }
}
