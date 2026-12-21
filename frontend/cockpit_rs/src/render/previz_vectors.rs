//! 3D velocity vector arrows and in-situ slice cross-marker builders for post-processing overlays.

use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::render::colormaps::build_lut_rgba;
use crate::render::previz::ArrowInstanceGpu;
use crate::render::previz_gizmos::{push_line, GizmoLineVertexGpu};
use crate::state::post_state::PostState;

const MAX_VECTOR_ARROWS: usize = 400;
const MAX_SLICE_MARKERS: usize = 512;

fn srgb_u8_to_linear(v: u8) -> f32 {
    let s = f32::from(v) / 255.0_f32;
    if s <= 0.04045_f32 {
        s / 12.92_f32
    } else {
        ((s + 0.055_f32) / 1.055_f32).powf(2.4_f32)
    }
}

fn sample_lut_linear_rgba(lut: &[u8; 256 * 4], t: f32) -> [f32; 4] {
    let idx = ((t.clamp(0.0_f32, 1.0_f32) * 255.0_f32).round() as usize).min(255);
    let base = idx * 4;
    [
        srgb_u8_to_linear(lut[base]),
        srgb_u8_to_linear(lut[base + 1]),
        srgb_u8_to_linear(lut[base + 2]),
        1.0_f32,
    ]
}

fn domain_diag(surf: &SurfaceRenderData) -> f64 {
    (DVec3::from(surf.aabb_max) - DVec3::from(surf.aabb_min))
        .length()
        .max(1.0e-6_f64)
}

fn tri_centroid_rel(surf: &SurfaceRenderData, tri_idx: usize, render_origin: DVec3) -> Option<[f32; 3]> {
    let base = tri_idx * 3;
    let i0 = *surf.indices.get(base)? as usize;
    let i1 = *surf.indices.get(base + 1)? as usize;
    let i2 = *surf.indices.get(base + 2)? as usize;
    let p0 = DVec3::from(*surf.positions_f64.get(i0)?);
    let p1 = DVec3::from(*surf.positions_f64.get(i1)?);
    let p2 = DVec3::from(*surf.positions_f64.get(i2)?);
    let c = (p0 + p1 + p2) / 3.0_f64;
    if !c.is_finite() {
        return None;
    }
    Some(camera_relative_f32(c, render_origin))
}

/// Appends up to `400` strided 3D velocity-vector arrow instances colored by the active colormap.
pub(super) fn append_velocity_vector_arrows(
    out: &mut Vec<ArrowInstanceGpu>,
    surf: &SurfaceRenderData,
    post: &PostState,
    render_origin: DVec3,
) {
    if !post.show_velocity_vectors || post.cell_vectors.is_empty() {
        return;
    }
    let n_tris = surf.indices.len() / 3;
    if n_tris == 0 {
        return;
    }

    let has_cell_map = surf.tri_cell_id.len() == n_tris
        && (n_tris <= 1 || surf.tri_cell_id.iter().any(|&cid| cid != 0));
    let stride = n_tris.div_ceil(MAX_VECTOR_ARROWS).max(1);
    let base_scale = (domain_diag(surf) * 0.04_f64).clamp(1.0e-5_f64, 2.0_f64) as f32;

    let mut samples: Vec<([f32; 3], [f32; 3], f32)> = Vec::with_capacity(MAX_VECTOR_ARROWS);
    let mut max_speed = 0.0_f32;
    let mut sum_speed = 0.0_f64;

    for tri_idx in (0..n_tris).step_by(stride) {
        let cell_idx = if has_cell_map {
            surf.tri_cell_id[tri_idx] as usize
        } else {
            tri_idx
        };
        let Some(&raw_v) = post.cell_vectors.get(cell_idx) else {
            continue;
        };
        if !raw_v.iter().all(|c| c.is_finite()) {
            continue;
        }
        let v = Vec3::from(raw_v);
        let speed = v.length();
        if !speed.is_finite() || speed <= 1.0e-8_f32 {
            continue;
        }
        let Some(origin) = tri_centroid_rel(surf, tri_idx, render_origin) else {
            continue;
        };
        samples.push((origin, (v / speed).to_array(), speed));
        max_speed = max_speed.max(speed);
        sum_speed += f64::from(speed);
    }

    if samples.is_empty() || max_speed <= 1.0e-8_f32 {
        return;
    }
    let mean_speed = (sum_speed / (samples.len() as f64)).max(1.0e-8_f64) as f32;
    let lut = build_lut_rgba(post.colormap, post.discrete_bands);
    out.reserve(samples.len());
    for (origin, dir, speed) in samples {
        let scale = base_scale * (speed / mean_speed).clamp(0.35_f32, 1.4_f32);
        let color = sample_lut_linear_rgba(&lut, speed / max_speed);
        out.push(ArrowInstanceGpu {
            origin,
            scale,
            dir,
            _pad: 0.0_f32,
            color,
        });
    }
}

/// Appends up to `512` strided 3-axis cross markers for backend in-situ slice sample points.
pub(super) fn append_insitu_slice_markers(
    out: &mut Vec<GizmoLineVertexGpu>,
    surf: &SurfaceRenderData,
    post: &PostState,
    render_origin: DVec3,
) {
    let n = post.insitu_slice_points.len();
    if n == 0 {
        return;
    }
    let arm = (domain_diag(surf) * 0.012_f64).clamp(1.0e-5_f64, 0.5_f64) as f32;
    let stride = n.div_ceil(MAX_SLICE_MARKERS).max(1);
    let has_scalars = post.insitu_slice_scalars.len() == n;
    let pink = [
        srgb_u8_to_linear(0xFC),
        srgb_u8_to_linear(0x75),
        srgb_u8_to_linear(0xB4),
        1.0_f32,
    ];

    let scalar_lut = if has_scalars {
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for &s in &post.insitu_slice_scalars {
            if s.is_finite() {
                lo = lo.min(s);
                hi = hi.max(s);
            }
        }
        if !lo.is_finite() || !hi.is_finite() {
            None
        } else {
            let span = if (hi - lo).abs() < 1.0e-6_f32 { 1.0_f32 } else { hi - lo };
            Some((build_lut_rgba(post.colormap, post.discrete_bands), lo, span))
        }
    } else {
        None
    };

    for i in (0..n).step_by(stride) {
        let p = DVec3::from(post.insitu_slice_points[i]);
        if !p.is_finite() {
            continue;
        }
        let c = Vec3::from(camera_relative_f32(p, render_origin));
        let col = match &scalar_lut {
            Some((lut, lo, span)) => {
                let s = post.insitu_slice_scalars[i];
                if s.is_finite() {
                    sample_lut_linear_rgba(lut, (s - *lo) / *span)
                } else {
                    pink
                }
            }
            None => pink,
        };
        push_line(out, c - Vec3::X * arm, c + Vec3::X * arm, col);
        push_line(out, c - Vec3::Y * arm, c + Vec3::Y * arm, col);
        push_line(out, c - Vec3::Z * arm, c + Vec3::Z * arm, col);
    }
}
