//! Wall-snapped CAD spline probes, boundary-layer normal rakes, and engineering gradient KPIs.
//!
//! Evaluates centripetal Catmull-Rom curves resampled uniformly by arc length, snaps samples onto
//! the CAD surface via Ericson closest-point projection, and computes 2nd-order one-sided
//! wall-normal thermal derivatives (`dT/dn`), convective heat flux (`q_w`), `HTC`, tangential
//! gradients (`dT/ds`, `dp/ds`), and trapezoidal line integrals.

use glam::DVec3;

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::render::raycast::{project_point_to_surface, SurfaceHit};
use crate::render::volume_grid::VolumeGrid3D;
use crate::state::post_state::detect_dominant_axis;
use crate::state::spline_probe_eval::{
    analytic_bl_temp, analytic_pressure_and_cp, analytic_tau_w, analytic_u_inf,
    central_or_onesided_diff, solve_spalding_uplus,
};

const RHO_GAS_KG_M3: f64 = 3.2_f64;
const MU_GAS_PA_S: f64 = 4.6e-5_f64;
const DEFAULT_K_FLUID_W_MK: f64 = 0.085_f64;
const DEFAULT_T_REF_K: f64 = 900.0_f64;
const KAPPA_VON_KARMAN: f64 = 0.41_f64;
const SPALDING_B: f64 = 5.2_f64;
const BL_LOG_STRETCH: f64 = 50.0_f64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProbeKind {
    Line,
    WallSpline,
    BoundaryLayerNormalRake,
}

impl ProbeKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::Line => "Line",
            Self::WallSpline => "Wall Spline",
            Self::BoundaryLayerNormalRake => "BL Normal Rake",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProbePickMode {
    None,
    PickLineStart,
    PickLineEnd,
    AppendSplinePoint,
    PickBlNormalPoint,
}

impl ProbePickMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::None => "Idle",
            Self::PickLineStart => "Pick Line Start",
            Self::PickLineEnd => "Pick Line End",
            Self::AppendSplinePoint => "Append Spline Pt",
            Self::PickBlNormalPoint => "Pick BL Point",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ProbeControlPoint {
    pub world_pos: [f64; 3],
    pub rel_pos: [f32; 3],
    pub wall_normal: [f32; 3],
    pub patch_id: Option<u32>,
    pub patch_name: String,
}

#[derive(Clone, Debug)]
pub struct EngineeringSample {
    pub s_m: f64,
    pub s_norm: f64,
    pub world_pos: [f64; 3],
    pub rel_pos: [f32; 3],
    pub wall_normal: [f32; 3],
    pub patch_name: String,
    pub temp_k: f64,
    pub dt_ds_k_m: f64,
    pub dt_dn_k_m: f64,
    pub q_w_w_m2: f64,
    pub htc_w_m2k: f64,
    pub p_pa: f64,
    pub dp_ds_pa_m: f64,
    pub cp: f64,
    pub u_mag_ms: f64,
    pub y_plus: f64,
    pub u_plus: f64,
    pub tau_w_pa: f64,
}

#[derive(Clone, Debug, Default)]
pub struct ProbeKpiSummary {
    pub total_length_m: f64,
    pub t_min_k: f64,
    pub t_mean_k: f64,
    pub t_max_k: f64,
    pub max_abs_dt_ds: f64,
    pub max_abs_dt_dn: f64,
    pub q_w_mean_w_m2: f64,
    pub q_w_max_w_m2: f64,
    pub q_line_integral_w_m: f64,
    pub p_drop_pa: f64,
    pub u_max_ms: f64,
    pub yplus_max: f64,
}

#[derive(Clone, Debug)]
pub struct EngineeringProbe {
    pub id: u32,
    pub name: String,
    pub kind: ProbeKind,
    pub visible: bool,
    pub snap_to_wall: bool,
    pub n_samples: usize,
    pub k_fluid_w_mk: f64,
    pub t_ref_k: f64,
    pub control_points: Vec<ProbeControlPoint>,
    pub samples: Vec<EngineeringSample>,
    pub kpis: ProbeKpiSummary,
    pub from_backend: bool,
}

#[derive(Clone, Debug)]
pub struct SplineProbeStore {
    pub probes: Vec<EngineeringProbe>,
    pub active_probe_idx: usize,
    pub pick_mode: ProbePickMode,
    pub hovered_sample: Option<usize>,
    pub show_normal_needles: bool,
}

#[inline]
fn surface_midpoint(surf: &SurfaceRenderData) -> DVec3 {
    (DVec3::from(surf.aabb_min) + DVec3::from(surf.aabb_max)) * 0.5_f64
}

#[inline]
fn surface_diag(surf: &SurfaceRenderData) -> f64 {
    (DVec3::from(surf.aabb_max) - DVec3::from(surf.aabb_min)).length().max(1.0e-5_f64)
}

#[inline]
pub(crate) fn resolve_patch_name(surf: &SurfaceRenderData, patch_id: u32) -> String {
    surf.patch_names
        .get(patch_id as usize)
        .cloned()
        .unwrap_or_else(|| format!("patch_{patch_id}"))
}

#[inline]
fn norm_aabb_coords(p: DVec3, surf: &SurfaceRenderData) -> (f64, f64, f64) {
    let sx = (surf.aabb_max[0] - surf.aabb_min[0]).abs().max(1.0e-6_f64);
    let sy = (surf.aabb_max[1] - surf.aabb_min[1]).abs().max(1.0e-6_f64);
    let sz = (surf.aabb_max[2] - surf.aabb_min[2]).abs().max(1.0e-6_f64);
    (
        ((p.x - surf.aabb_min[0]) / sx).clamp(0.0_f64, 1.0_f64),
        ((p.y - surf.aabb_min[1]) / sy).clamp(0.0_f64, 1.0_f64),
        ((p.z - surf.aabb_min[2]) / sz).clamp(0.0_f64, 1.0_f64),
    )
}

/// Barry-Goldman centripetal Catmull-Rom interpolation (`alpha = 0.5`) over one segment.
pub(crate) fn catmull_rom_segment(p0: DVec3, p1: DVec3, p2: DVec3, p3: DVec3, u: f64) -> DVec3 {
    let knot_dt = |a: DVec3, b: DVec3| -> f64 { (b - a).length().max(1.0e-9_f64).sqrt() };
    let t0 = 0.0_f64;
    let t1 = t0 + knot_dt(p0, p1);
    let t2 = t1 + knot_dt(p1, p2);
    let t3 = t2 + knot_dt(p2, p3);
    let t = t1 + u.clamp(0.0_f64, 1.0_f64) * (t2 - t1);

    let lerp_t = |a: DVec3, b: DVec3, ta: f64, tb: f64| -> DVec3 {
        let denom = (tb - ta).max(1.0e-12_f64);
        a * ((tb - t) / denom) + b * ((t - ta) / denom)
    };

    let a1 = lerp_t(p0, p1, t0, t1);
    let a2 = lerp_t(p1, p2, t1, t2);
    let a3 = lerp_t(p2, p3, t2, t3);
    let b1 = lerp_t(a1, a2, t0, t2);
    let b2 = lerp_t(a2, a3, t1, t3);
    lerp_t(b1, b2, t1, t2)
}

/// Evaluates a centripetal Catmull-Rom curve passing through all `pts`,
/// resampled uniformly by arc length to `n_samples` points.
pub(crate) fn eval_centripetal_catmull_rom(pts: &[DVec3], n_samples: usize) -> Vec<(DVec3, f64)> {
    if pts.len() < 2 || n_samples == 0 {
        return Vec::new();
    }
    if n_samples == 1 {
        return vec![(pts[0], 0.0_f64)];
    }

    let dense = if pts.len() == 2 {
        let steps = (n_samples * 4).max(32);
        (0..=steps)
            .map(|i| {
                let u = (i as f64) / (steps as f64);
                pts[0].lerp(pts[1], u)
            })
            .collect::<Vec<_>>()
    } else {
        let n_seg = pts.len() - 1;
        let per_seg = ((n_samples * 8) / n_seg).max(24);
        let p_start = pts[0] * 2.0_f64 - pts[1];
        let p_end = pts[pts.len() - 1] * 2.0_f64 - pts[pts.len() - 2];
        let mut out = Vec::with_capacity(n_seg * per_seg + 1);
        for seg in 0..n_seg {
            let p0 = if seg == 0 { p_start } else { pts[seg - 1] };
            let p1 = pts[seg];
            let p2 = pts[seg + 1];
            let p3 = if seg + 2 < pts.len() { pts[seg + 2] } else { p_end };
            let start_step = usize::from(seg > 0);
            for step in start_step..=per_seg {
                let u = (step as f64) / (per_seg as f64);
                out.push(catmull_rom_segment(p0, p1, p2, p3, u));
            }
        }
        out
    };

    resample_polyline_uniform(&dense, n_samples)
}

fn resample_polyline_uniform(dense: &[DVec3], n_samples: usize) -> Vec<(DVec3, f64)> {
    if dense.is_empty() || n_samples == 0 {
        return Vec::new();
    }
    if dense.len() == 1 || n_samples == 1 {
        return vec![(dense[0], 0.0_f64)];
    }

    let mut cum = Vec::with_capacity(dense.len());
    cum.push(0.0_f64);
    for i in 1..dense.len() {
        let seg = (dense[i] - dense[i - 1]).length();
        cum.push(cum[i - 1] + seg);
    }
    let total = *cum.last().unwrap_or(&0.0_f64);
    if total <= 1.0e-12_f64 {
        return (0..n_samples).map(|_| (dense[0], 0.0_f64)).collect();
    }

    let mut out = Vec::with_capacity(n_samples);
    let mut cursor = 0usize;
    for i in 0..n_samples {
        let s = total * (i as f64) / ((n_samples - 1) as f64);
        if i == 0 {
            out.push((dense[0], 0.0_f64));
            continue;
        }
        if i + 1 == n_samples {
            out.push((*dense.last().unwrap(), total));
            continue;
        }
        while cursor + 2 < cum.len() && cum[cursor + 1] < s {
            cursor += 1;
        }
        let s0 = cum[cursor];
        let s1 = cum[cursor + 1];
        let t = if s1 > s0 + 1.0e-15_f64 {
            ((s - s0) / (s1 - s0)).clamp(0.0_f64, 1.0_f64)
        } else {
            0.0_f64
        };
        out.push((dense[cursor].lerp(dense[cursor + 1], t), s));
    }
    out
}

fn make_control_point_from_hit(hit: &SurfaceHit, patch_name: String) -> ProbeControlPoint {
    ProbeControlPoint {
        world_pos: hit.world_pos,
        rel_pos: hit.rel_pos,
        wall_normal: hit.normal,
        patch_id: Some(hit.patch_id),
        patch_name,
    }
}

fn blade_axis_order(surf: &SurfaceRenderData) -> (usize, usize, usize) {
    let span = detect_dominant_axis(surf.aabb_min, surf.aabb_max);
    let spans = [
        (surf.aabb_max[0] - surf.aabb_min[0]).abs(),
        (surf.aabb_max[1] - surf.aabb_min[1]).abs(),
        (surf.aabb_max[2] - surf.aabb_min[2]).abs(),
    ];
    let (a, b) = ((span + 1) % 3, (span + 2) % 3);
    let (chord, thick) = if span == 1 && spans[0] >= spans[2] {
        (0, 2)
    } else if spans[a] >= spans[b] {
        (a, b)
    } else {
        (b, a)
    };
    (span, chord, thick)
}

fn build_chord_spline_probe(id: u32, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) -> EngineeringProbe {
    let diag = surface_diag(surf);
    let (span_ax, chord_ax, thick_ax) = blade_axis_order(surf);
    let mid_span = 0.5_f64 * (surf.aabb_min[span_ax] + surf.aabb_max[span_ax]);
    let c0 = surf.aabb_min[chord_ax];
    let hc = (surf.aabb_max[chord_ax] - surf.aabb_min[chord_ax]).max(1.0e-5_f64);
    let thick_hi = surf.aabb_max[thick_ax] + 0.17_f64 * diag;
    let origin = surface_midpoint(surf);
    let mut fallback_n = [0.0_f32; 3];
    fallback_n[thick_ax] = 1.0_f32;

    let mut cps = Vec::with_capacity(4);
    for frac in [0.06_f64, 0.34_f64, 0.64_f64, 0.92_f64] {
        let mut seed = [0.0_f64; 3];
        seed[chord_ax] = c0 + frac * hc;
        seed[span_ax] = mid_span;
        seed[thick_ax] = thick_hi;
        if let Some(hit) = project_point_to_surface(seed, surf, None) {
            let name = resolve_patch_name(surf, hit.patch_id);
            cps.push(make_control_point_from_hit(&hit, name));
        } else {
            cps.push(ProbeControlPoint {
                world_pos: seed,
                rel_pos: camera_relative_f32(DVec3::from(seed), origin),
                wall_normal: fallback_n,
                patch_id: None,
                patch_name: "free_space".into(),
            });
        }
    }

    let mut probe = EngineeringProbe {
        id,
        name: "Chord Wall Spline (mid-span)".into(),
        kind: ProbeKind::WallSpline,
        visible: true,
        snap_to_wall: true,
        n_samples: 48,
        k_fluid_w_mk: DEFAULT_K_FLUID_W_MK,
        t_ref_k: DEFAULT_T_REF_K,
        control_points: cps,
        samples: Vec::new(),
        kpis: ProbeKpiSummary::default(),
        from_backend: false,
    };
    probe.recompute(surf, grid);
    probe
}

fn build_le_span_spline_probe(id: u32, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) -> EngineeringProbe {
    let diag = surface_diag(surf);
    let (span_ax, chord_ax, thick_ax) = blade_axis_order(surf);
    let c_le = surf.aabb_min[chord_ax] - 0.02_f64 * diag;
    let s0 = surf.aabb_min[span_ax];
    let hs = (surf.aabb_max[span_ax] - surf.aabb_min[span_ax]).max(1.0e-5_f64);
    let mid_thick = 0.5_f64 * (surf.aabb_min[thick_ax] + surf.aabb_max[thick_ax]);
    let origin = surface_midpoint(surf);
    let mut fallback_n = [0.0_f32; 3];
    fallback_n[chord_ax] = -1.0_f32;

    let mut cps = Vec::with_capacity(4);
    for frac in [0.15_f64, 0.38_f64, 0.62_f64, 0.85_f64] {
        let mut seed = [0.0_f64; 3];
        seed[chord_ax] = c_le;
        seed[span_ax] = s0 + frac * hs;
        seed[thick_ax] = mid_thick;
        if let Some(hit) = project_point_to_surface(seed, surf, None) {
            let name = resolve_patch_name(surf, hit.patch_id);
            cps.push(make_control_point_from_hit(&hit, name));
        } else {
            cps.push(ProbeControlPoint {
                world_pos: seed,
                rel_pos: camera_relative_f32(DVec3::from(seed), origin),
                wall_normal: fallback_n,
                patch_id: None,
                patch_name: "free_space".into(),
            });
        }
    }

    let mut probe = EngineeringProbe {
        id,
        name: "LE Spanwise Gradient".into(),
        kind: ProbeKind::WallSpline,
        visible: true,
        snap_to_wall: true,
        n_samples: 40,
        k_fluid_w_mk: DEFAULT_K_FLUID_W_MK,
        t_ref_k: DEFAULT_T_REF_K,
        control_points: cps,
        samples: Vec::new(),
        kpis: ProbeKpiSummary::default(),
        from_backend: false,
    };
    probe.recompute(surf, grid);
    probe
}

impl EngineeringProbe {
    /// Recomputes sample geometry, wall-normal derivatives, heat flux, `HTC`,
    /// tangential gradients, and KPI summary values.
    pub fn recompute(&mut self, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) {
        self.samples.clear();
        self.kpis = ProbeKpiSummary::default();
        if self.control_points.is_empty() {
            return;
        }

        let n = self.n_samples.clamp(12, 128);
        let origin = surface_midpoint(surf);
        let diag = surface_diag(surf);
        let dn = (0.004_f64 * diag).max(1.0e-5_f64);

        let mut raw_pts: Vec<(DVec3, DVec3, String, f64, f64)> = Vec::with_capacity(n);
        if self.kind == ProbeKind::BoundaryLayerNormalRake {
            let p0 = DVec3::from(self.control_points[0].world_pos);
            let n0 = DVec3::new(
                f64::from(self.control_points[0].wall_normal[0]),
                f64::from(self.control_points[0].wall_normal[1]),
                f64::from(self.control_points[0].wall_normal[2]),
            )
            .normalize_or(DVec3::Z);
            let patch = self.control_points[0].patch_name.clone();
            let bl_len = (0.06_f64 * diag).max(1.0e-4_f64);
            let denom = (n - 1) as f64;
            for i in 0..n {
                let xi = (i as f64) / denom;
                let frac = ((1.0_f64 + BL_LOG_STRETCH).powf(xi) - 1.0_f64) / BL_LOG_STRETCH;
                let s_m = frac * bl_len;
                raw_pts.push((p0 + n0 * s_m, n0, patch.clone(), s_m, s_m));
            }
        } else {
            if self.control_points.len() < 2 {
                return;
            }
            let curve_pts: Vec<DVec3> = if self.kind == ProbeKind::Line {
                let first = DVec3::from(self.control_points[0].world_pos);
                let last = DVec3::from(self.control_points.last().unwrap().world_pos);
                vec![first, last]
            } else {
                self.control_points.iter().map(|c| DVec3::from(c.world_pos)).collect()
            };

            let sampled = eval_centripetal_catmull_rom(&curve_pts, n);
            let fallback_n = DVec3::new(
                f64::from(self.control_points[0].wall_normal[0]),
                f64::from(self.control_points[0].wall_normal[1]),
                f64::from(self.control_points[0].wall_normal[2]),
            )
            .normalize_or(DVec3::Z);

            for (idx, (pt, _)) in sampled.into_iter().enumerate() {
                let (pos, normal, patch_name) = if self.snap_to_wall {
                    if let Some(hit) = project_point_to_surface(pt.to_array(), surf, None) {
                        let hn = DVec3::new(
                            f64::from(hit.normal[0]),
                            f64::from(hit.normal[1]),
                            f64::from(hit.normal[2]),
                        )
                        .normalize_or(fallback_n);
                        (DVec3::from(hit.world_pos), hn, resolve_patch_name(surf, hit.patch_id))
                    } else {
                        (pt, fallback_n, "free_space".into())
                    }
                } else {
                    (pt, fallback_n, "free_space".into())
                };
                let s_m = if idx == 0 {
                    0.0_f64
                } else {
                    raw_pts[idx - 1].3 + (pos - raw_pts[idx - 1].0).length()
                };
                raw_pts.push((pos, normal, patch_name, s_m, 0.0_f64));
            }
        }

        let total_len = raw_pts.last().map(|r| r.3).unwrap_or(0.0_f64);
        let use_grid = self.from_backend && grid.is_some();

        let eval_temp = |world_pt: DVec3, n_dist: f64| -> f64 {
            if use_grid {
                if let Some(g) = grid {
                    let rel = camera_relative_f32(world_pt, origin);
                    let val = f64::from(g.sample_scalar_trilinear(rel));
                    if val.is_finite() {
                        return val;
                    }
                }
            }
            let (u, v, w) = norm_aabb_coords(world_pt, surf);
            analytic_bl_temp(u, v, w, n_dist, diag, self.t_ref_k)
        };

        let mut s_vec = Vec::with_capacity(raw_pts.len());
        self.samples.reserve(raw_pts.len());

        for (pos, normal, patch_name, s_m, n_dist) in raw_pts {
            let t0 = eval_temp(pos, n_dist);
            let t1 = eval_temp(pos + normal * dn, n_dist + dn);
            let t2 = eval_temp(pos + normal * (2.0_f64 * dn), n_dist + 2.0_f64 * dn);
            // 2nd-order one-sided wall-normal derivative: (-3 T0 + 4 T1 - T2) / (2 dn).
            let dt_dn = (-3.0_f64 * t0 + 4.0_f64 * t1 - t2) / (2.0_f64 * dn);
            let q_w = -self.k_fluid_w_mk * dt_dn;
            let dt_ref = t0 - self.t_ref_k;
            let htc = if dt_ref.abs() > 0.5_f64 { q_w / dt_ref } else { 0.0_f64 };

            let (u, v, w) = norm_aabb_coords(pos, surf);
            let (p_pa, cp) = analytic_pressure_and_cp(u, v, w);
            let tau_w = analytic_tau_w(u, v);
            let u_tau = (tau_w / RHO_GAS_KG_M3).sqrt();
            let u_inf = analytic_u_inf(u, v, w);

            let (y_plus, u_plus, u_mag_ms) = if self.kind == ProbeKind::BoundaryLayerNormalRake {
                let yp = (RHO_GAS_KG_M3 * u_tau * n_dist / MU_GAS_PA_S).max(0.0_f64);
                let up = solve_spalding_uplus(yp, KAPPA_VON_KARMAN, SPALDING_B);
                let u_val = if use_grid {
                    let vel = grid.unwrap().sample_velocity_trilinear(camera_relative_f32(pos, origin));
                    let mag = (f64::from(vel[0]).powi(2)
                        + f64::from(vel[1]).powi(2)
                        + f64::from(vel[2]).powi(2))
                    .sqrt();
                    if mag.is_finite() { mag } else { (up * u_tau).min(u_inf) }
                } else {
                    (up * u_tau).min(u_inf)
                };
                (yp, up, u_val)
            } else {
                let y1_m = 1.5e-6_f64 * (0.6_f64 + 0.8_f64 * u);
                let yp = (RHO_GAS_KG_M3 * u_tau * y1_m / MU_GAS_PA_S).clamp(0.15_f64, 1.4_f64);
                let up = solve_spalding_uplus(yp, KAPPA_VON_KARMAN, SPALDING_B);
                let u_val = if use_grid {
                    let vel = grid.unwrap().sample_velocity_trilinear(camera_relative_f32(pos, origin));
                    let mag = (f64::from(vel[0]).powi(2)
                        + f64::from(vel[1]).powi(2)
                        + f64::from(vel[2]).powi(2))
                    .sqrt();
                    if mag.is_finite() { mag } else { u_inf }
                } else {
                    u_inf
                };
                (yp, up, u_val)
            };

            let s_norm = if total_len > 1.0e-12_f64 { s_m / total_len } else { 0.0_f64 };
            s_vec.push(s_m);
            self.samples.push(EngineeringSample {
                s_m,
                s_norm,
                world_pos: pos.to_array(),
                rel_pos: camera_relative_f32(pos, origin),
                wall_normal: [normal.x as f32, normal.y as f32, normal.z as f32],
                patch_name,
                temp_k: t0,
                dt_ds_k_m: 0.0_f64,
                dt_dn_k_m: dt_dn,
                q_w_w_m2: q_w,
                htc_w_m2k: htc,
                p_pa,
                dp_ds_pa_m: 0.0_f64,
                cp,
                u_mag_ms,
                y_plus,
                u_plus,
                tau_w_pa: tau_w,
            });
        }

        let m = self.samples.len();
        for i in 0..m {
            let dt_ds = central_or_onesided_diff(&s_vec, |k| self.samples[k].temp_k, i);
            let dp_ds = central_or_onesided_diff(&s_vec, |k| self.samples[k].p_pa, i);
            self.samples[i].dt_ds_k_m = dt_ds;
            self.samples[i].dp_ds_pa_m = dp_ds;
        }

        let mut kpi = ProbeKpiSummary {
            total_length_m: total_len,
            t_min_k: f64::INFINITY,
            t_max_k: f64::NEG_INFINITY,
            q_w_max_w_m2: f64::NEG_INFINITY,
            ..ProbeKpiSummary::default()
        };
        let mut t_sum = 0.0_f64;
        let mut q_sum = 0.0_f64;
        for s in &self.samples {
            kpi.t_min_k = kpi.t_min_k.min(s.temp_k);
            kpi.t_max_k = kpi.t_max_k.max(s.temp_k);
            t_sum += s.temp_k;
            q_sum += s.q_w_w_m2;
            kpi.max_abs_dt_ds = kpi.max_abs_dt_ds.max(s.dt_ds_k_m.abs());
            kpi.max_abs_dt_dn = kpi.max_abs_dt_dn.max(s.dt_dn_k_m.abs());
            kpi.q_w_max_w_m2 = kpi.q_w_max_w_m2.max(s.q_w_w_m2);
            kpi.u_max_ms = kpi.u_max_ms.max(s.u_mag_ms);
            kpi.yplus_max = kpi.yplus_max.max(s.y_plus);
        }
        if m > 0 {
            kpi.t_mean_k = t_sum / (m as f64);
            kpi.q_w_mean_w_m2 = q_sum / (m as f64);
            kpi.p_drop_pa = self.samples[0].p_pa - self.samples[m - 1].p_pa;
        } else {
            kpi.t_min_k = 0.0_f64;
            kpi.t_max_k = 0.0_f64;
            kpi.q_w_max_w_m2 = 0.0_f64;
        }
        let mut q_int = 0.0_f64;
        for i in 0..m.saturating_sub(1) {
            let ds = self.samples[i + 1].s_m - self.samples[i].s_m;
            q_int += 0.5_f64 * (self.samples[i].q_w_w_m2 + self.samples[i + 1].q_w_w_m2) * ds;
        }
        kpi.q_line_integral_w_m = q_int;
        self.kpis = kpi;
    }
}

impl SplineProbeStore {
    /// Seeds two ready-to-use CAD-snapped wall splines spanning chord and leading edge.
    pub fn from_surface(surf: &SurfaceRenderData) -> Self {
        let p1 = build_chord_spline_probe(1, surf, None);
        let p2 = build_le_span_spline_probe(2, surf, None);
        Self {
            probes: vec![p1, p2],
            active_probe_idx: 0,
            pick_mode: ProbePickMode::None,
            hovered_sample: None,
            show_normal_needles: true,
        }
    }

    fn next_probe_id(&self) -> u32 {
        self.probes.iter().map(|p| p.id).max().unwrap_or(0) + 1
    }

    pub fn active(&self) -> Option<&EngineeringProbe> {
        self.probes.get(self.active_probe_idx)
    }

    pub fn active_mut(&mut self) -> Option<&mut EngineeringProbe> {
        self.probes.get_mut(self.active_probe_idx)
    }

    pub fn add_preset_chord_spline(&mut self, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) {
        let id = self.next_probe_id();
        self.probes.push(build_chord_spline_probe(id, surf, grid));
        self.active_probe_idx = self.probes.len() - 1;
        self.pick_mode = ProbePickMode::None;
        self.hovered_sample = None;
    }

    pub fn add_preset_le_span_spline(&mut self, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) {
        let id = self.next_probe_id();
        self.probes.push(build_le_span_spline_probe(id, surf, grid));
        self.active_probe_idx = self.probes.len() - 1;
        self.pick_mode = ProbePickMode::None;
        self.hovered_sample = None;
    }

    pub fn start_new_probe(&mut self, kind: ProbeKind, pick_mode: ProbePickMode) {
        let id = self.next_probe_id();
        let name = format!("{} #{}", kind.label(), id);
        self.probes.push(EngineeringProbe {
            id,
            name,
            kind,
            visible: true,
            snap_to_wall: kind != ProbeKind::BoundaryLayerNormalRake,
            n_samples: if kind == ProbeKind::BoundaryLayerNormalRake { 32 } else { 48 },
            k_fluid_w_mk: DEFAULT_K_FLUID_W_MK,
            t_ref_k: DEFAULT_T_REF_K,
            control_points: Vec::new(),
            samples: Vec::new(),
            kpis: ProbeKpiSummary::default(),
            from_backend: false,
        });
        self.active_probe_idx = self.probes.len() - 1;
        self.pick_mode = pick_mode;
        self.hovered_sample = None;
    }

    pub fn apply_surface_hit(
        &mut self,
        hit: &SurfaceHit,
        patch_name: String,
        surf: &SurfaceRenderData,
        grid: Option<&VolumeGrid3D>,
    ) {
        let mode = self.pick_mode;
        if mode == ProbePickMode::None {
            return;
        }
        if self.probes.is_empty() {
            let kind = match mode {
                ProbePickMode::PickLineStart | ProbePickMode::PickLineEnd => ProbeKind::Line,
                ProbePickMode::AppendSplinePoint => ProbeKind::WallSpline,
                ProbePickMode::PickBlNormalPoint => ProbeKind::BoundaryLayerNormalRake,
                ProbePickMode::None => return,
            };
            self.start_new_probe(kind, mode);
        }

        let cp = make_control_point_from_hit(hit, patch_name);
        let idx = self.active_probe_idx.min(self.probes.len() - 1);
        let probe = &mut self.probes[idx];

        match mode {
            ProbePickMode::PickLineStart => {
                probe.kind = ProbeKind::Line;
                probe.control_points.clear();
                probe.control_points.push(cp);
                probe.samples.clear();
                probe.kpis = ProbeKpiSummary::default();
                self.pick_mode = ProbePickMode::PickLineEnd;
            }
            ProbePickMode::PickLineEnd => {
                probe.kind = ProbeKind::Line;
                if probe.control_points.len() >= 2 {
                    probe.control_points[1] = cp;
                } else {
                    probe.control_points.push(cp);
                }
                probe.recompute(surf, grid);
                self.pick_mode = ProbePickMode::None;
            }
            ProbePickMode::AppendSplinePoint => {
                probe.kind = ProbeKind::WallSpline;
                probe.control_points.push(cp);
                if probe.control_points.len() >= 2 {
                    probe.recompute(surf, grid);
                }
            }
            ProbePickMode::PickBlNormalPoint => {
                probe.kind = ProbeKind::BoundaryLayerNormalRake;
                probe.snap_to_wall = false;
                probe.control_points = vec![cp];
                probe.recompute(surf, grid);
                self.pick_mode = ProbePickMode::None;
            }
            ProbePickMode::None => {}
        }
        self.hovered_sample = None;
    }

    pub fn recompute_active(&mut self, surf: &SurfaceRenderData, grid: Option<&VolumeGrid3D>) {
        if let Some(probe) = self.probes.get_mut(self.active_probe_idx) {
            probe.recompute(surf, grid);
        }
    }

    pub fn remove_active_probe(&mut self) {
        if self.probes.is_empty() {
            return;
        }
        let idx = self.active_probe_idx.min(self.probes.len() - 1);
        self.probes.remove(idx);
        if self.probes.is_empty() {
            self.active_probe_idx = 0;
            self.pick_mode = ProbePickMode::None;
        } else {
            self.active_probe_idx = idx.min(self.probes.len() - 1);
        }
        self.hovered_sample = None;
    }

    pub fn clear_active_points(&mut self) {
        if let Some(probe) = self.probes.get_mut(self.active_probe_idx) {
            probe.control_points.clear();
            probe.samples.clear();
            probe.kpis = ProbeKpiSummary::default();
        }
        self.hovered_sample = None;
    }
}
