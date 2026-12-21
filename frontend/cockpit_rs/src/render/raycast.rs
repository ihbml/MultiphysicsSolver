//! Double-precision (`f64`) CAD surface raycasting and closest-point wall projection.
//!
//! Uses Reverse-Z NDC unprojection with `CameraState::view_proj_relative`,
//! Möller–Trumbore ray-triangle intersection, and Ericson's Voronoi-region
//! closest-point-on-triangle projection for wall-snapped engineering probes.

use glam::DVec3;
use glam::Vec4;

use crate::io::SurfaceRenderData;
use crate::render::camera::{camera_relative_f32, CameraState};

const RAY_MIN_T: f64 = 1.0e-7_f64;
const BARY_EPS: f64 = 1.0e-9_f64;
const DET_EPS: f64 = 1.0e-12_f64;
const AREA2_EPS: f64 = 1.0e-24_f64;

/// Result of a ray-surface intersection or closest-point projection onto a CAD mesh.
#[derive(Clone, Debug)]
pub struct SurfaceHit {
    pub world_pos: [f64; 3],
    pub rel_pos: [f32; 3],
    pub normal: [f32; 3],
    pub tri_idx: usize,
    pub patch_id: u32,
    pub distance: f64,
}

#[inline]
fn surface_midpoint(surf: &SurfaceRenderData) -> DVec3 {
    (DVec3::from(surf.aabb_min) + DVec3::from(surf.aabb_max)) * 0.5_f64
}

#[inline]
fn triangle_vertices(surf: &SurfaceRenderData, tri_idx: usize) -> Option<(DVec3, DVec3, DVec3)> {
    let base = tri_idx.checked_mul(3)?;
    let i0 = *surf.indices.get(base)? as usize;
    let i1 = *surf.indices.get(base + 1)? as usize;
    let i2 = *surf.indices.get(base + 2)? as usize;
    let v0 = DVec3::from(*surf.positions_f64.get(i0)?);
    let v1 = DVec3::from(*surf.positions_f64.get(i1)?);
    let v2 = DVec3::from(*surf.positions_f64.get(i2)?);
    Some((v0, v1, v2))
}

/// Double-sided Möller–Trumbore ray-triangle intersection in `f64`.
fn moller_trumbore(orig: DVec3, dir: DVec3, v0: DVec3, v1: DVec3, v2: DVec3) -> Option<f64> {
    let e1 = v1 - v0;
    let e2 = v2 - v0;
    let h = dir.cross(e2);
    let det = e1.dot(h);
    if det.abs() < DET_EPS {
        return None;
    }
    let inv_det = 1.0_f64 / det;
    let s = orig - v0;
    let u = inv_det * s.dot(h);
    if u < -BARY_EPS || u > 1.0_f64 + BARY_EPS {
        return None;
    }
    let q = s.cross(e1);
    let v = inv_det * dir.dot(q);
    if v < -BARY_EPS || u + v > 1.0_f64 + BARY_EPS {
        return None;
    }
    let t = inv_det * e2.dot(q);
    if t > RAY_MIN_T {
        Some(t)
    } else {
        None
    }
}

/// Closest point on triangle `(a, b, c)` to point `p` (Ericson, *Real-Time Collision Detection*, 5.1.5).
fn closest_point_on_triangle(p: DVec3, a: DVec3, b: DVec3, c: DVec3) -> DVec3 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0_f64 && d2 <= 0.0_f64 {
        return a;
    }

    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0_f64 && d4 <= d3 {
        return b;
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0_f64 && d1 >= 0.0_f64 && d3 <= 0.0_f64 {
        let denom = d1 - d3;
        let v = if denom.abs() > AREA2_EPS { d1 / denom } else { 0.0_f64 };
        return a + ab * v;
    }

    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0_f64 && d5 <= d6 {
        return c;
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0_f64 && d2 >= 0.0_f64 && d6 <= 0.0_f64 {
        let denom = d2 - d6;
        let w = if denom.abs() > AREA2_EPS { d2 / denom } else { 0.0_f64 };
        return a + ac * w;
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0_f64 && (d4 - d3) >= 0.0_f64 && (d5 - d6) >= 0.0_f64 {
        let denom = (d4 - d3) + (d5 - d6);
        let w = if denom.abs() > AREA2_EPS { (d4 - d3) / denom } else { 0.0_f64 };
        return b + (c - b) * w;
    }

    let denom_sum = va + vb + vc;
    if denom_sum.abs() <= AREA2_EPS {
        return a;
    }
    let denom = 1.0_f64 / denom_sum;
    let v = vb * denom;
    let w = vc * denom;
    a + ab * v + ac * w
}

/// Casts a picking ray from screen pixel coordinates `(pixel_xy)` through the active Reverse-Z
/// camera against all triangles in `surf`, returning the closest valid hit.
pub fn raycast_surface_from_screen(
    camera: &CameraState,
    vp_size: [f32; 2],
    pixel_xy: [f32; 2],
    surf: &SurfaceRenderData,
    render_origin: DVec3,
) -> Option<SurfaceHit> {
    if !vp_size[0].is_finite()
        || !vp_size[1].is_finite()
        || vp_size[0] <= 1.0_f32
        || vp_size[1] <= 1.0_f32
        || !pixel_xy[0].is_finite()
        || !pixel_xy[1].is_finite()
    {
        return None;
    }

    let n_tris = surf.indices.len() / 3;
    if n_tris == 0 || surf.positions_f64.is_empty() {
        return None;
    }

    let aspect = vp_size[0] / vp_size[1];
    let ndc_x = (pixel_xy[0] / vp_size[0]) * 2.0_f32 - 1.0_f32;
    let ndc_y = 1.0_f32 - (pixel_xy[1] / vp_size[1]) * 2.0_f32;
    let (_view, _vp, inv_vp) = camera.view_proj_relative(aspect, render_origin);

    let unproject = |ndc_z: f32| -> Option<DVec3> {
        let clip = Vec4::new(ndc_x, ndc_y, ndc_z, 1.0_f32);
        let p = inv_vp * clip;
        if !p.w.is_finite() || p.w.abs() < 1.0e-12_f32 {
            return None;
        }
        let rel = p.truncate() / p.w;
        if !rel.is_finite() {
            return None;
        }
        Some(render_origin + DVec3::new(f64::from(rel.x), f64::from(rel.y), f64::from(rel.z)))
    };

    // Reverse-Z maps near plane to z = 1.0 and finite distance behind near to z = 0.25.
    let p_near = unproject(1.0_f32)?;
    let p_far = unproject(0.25_f32)?;
    let mut dir = (p_far - p_near).normalize_or_zero();
    if dir.length_squared() < 0.5_f64 {
        return None;
    }

    let eye = camera.eye_world();
    let eye_fwd = (camera.target - eye).normalize_or_zero();
    if eye_fwd.length_squared() > 0.5_f64 && dir.dot(eye_fwd) < 0.0_f64 {
        dir = -dir;
    }

    let mut best_t = f64::INFINITY;
    let mut best_hit: Option<SurfaceHit> = None;

    for tri_idx in 0..n_tris {
        let Some((v0, v1, v2)) = triangle_vertices(surf, tri_idx) else {
            continue;
        };
        let cross = (v1 - v0).cross(v2 - v0);
        if cross.length_squared() < AREA2_EPS {
            continue;
        }
        if let Some(t) = moller_trumbore(eye, dir, v0, v1, v2) {
            if t < best_t {
                best_t = t;
                let hit_world = eye + dir * t;
                let mut n = cross.normalize_or_zero();
                if n.dot(dir) > 0.0_f64 {
                    n = -n;
                }
                let patch_id = surf.tri_group_id.get(tri_idx).copied().unwrap_or(0);
                best_hit = Some(SurfaceHit {
                    world_pos: hit_world.to_array(),
                    rel_pos: camera_relative_f32(hit_world, render_origin),
                    normal: [n.x as f32, n.y as f32, n.z as f32],
                    tri_idx,
                    patch_id,
                    distance: t,
                });
            }
        }
    }

    best_hit
}

/// Projects an arbitrary world-space point `p_world` onto the closest point on `surf`,
/// optionally restricted to triangles matching `patch_filter`.
pub fn project_point_to_surface(
    p_world: [f64; 3],
    surf: &SurfaceRenderData,
    patch_filter: Option<u32>,
) -> Option<SurfaceHit> {
    let n_tris = surf.indices.len() / 3;
    if n_tris == 0 || surf.positions_f64.is_empty() {
        return None;
    }

    let p = DVec3::from(p_world);
    let render_origin = surface_midpoint(surf);
    let mut best_d2 = f64::INFINITY;
    let mut best_hit: Option<SurfaceHit> = None;

    for tri_idx in 0..n_tris {
        let patch_id = surf.tri_group_id.get(tri_idx).copied().unwrap_or(0);
        if let Some(filter) = patch_filter {
            if patch_id != filter {
                continue;
            }
        }
        let Some((v0, v1, v2)) = triangle_vertices(surf, tri_idx) else {
            continue;
        };
        let cross = (v1 - v0).cross(v2 - v0);
        if cross.length_squared() < AREA2_EPS {
            continue;
        }
        let q = closest_point_on_triangle(p, v0, v1, v2);
        let d2 = (q - p).length_squared();
        if d2 < best_d2 {
            best_d2 = d2;
            let mut n = cross.normalize_or_zero();
            if (p - q).length_squared() > 1.0e-18_f64 && n.dot(p - q) < 0.0_f64 {
                n = -n;
            }
            best_hit = Some(SurfaceHit {
                world_pos: q.to_array(),
                rel_pos: camera_relative_f32(q, render_origin),
                normal: [n.x as f32, n.y as f32, n.z as f32],
                tri_idx,
                patch_id,
                distance: d2.sqrt(),
            });
        }
    }

    best_hit
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{build_demo_turbine_blade, CfdGeo01Owned};
    use glam::Vec3;

    #[test]
    fn raycast_hits_center_of_demo_turbine_blade() {
        let surf = build_demo_turbine_blade();
        let origin = surface_midpoint(&surf);
        let mut cam = CameraState::default();
        cam.fit_aabb(surf.aabb_min, surf.aabb_max);

        let vp = [1280.0_f32, 720.0_f32];
        let hit = raycast_surface_from_screen(&cam, vp, [640.0, 360.0], &surf, origin)
            .expect("center pixel ray should hit demo turbine blade");
        let n_len = Vec3::from(hit.normal).length();
        assert!((n_len - 1.0_f32).abs() < 1.0e-4_f32, "expected unit normal, got {n_len}");
        assert!(hit.distance > 0.0_f64);
        assert!(hit.tri_idx < surf.triangle_count());

        let miss = raycast_surface_from_screen(&cam, vp, [2.0, 2.0], &surf, origin);
        assert!(miss.is_none(), "far viewport corner should miss blade");
    }

    #[test]
    fn project_point_to_surface_snaps_offset_point_onto_plane() {
        let geo = CfdGeo01Owned {
            version: 1,
            vertices_f64: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 1.0],
                [3.0, 0.0, 1.0],
                [2.0, 1.0, 1.0],
            ],
            normals_f32: vec![[0.0, 0.0, 1.0]; 6],
            triangles: vec![[0, 1, 2], [3, 4, 5]],
            face_group_id: vec![0, 5],
            audit_json: serde_json::json!({}),
        };
        let surf = SurfaceRenderData::from_cfdgeo01("PlaneTest", geo, vec!["Lower".into()]);

        let offset = [0.25, 0.25, 0.40];
        let hit = project_point_to_surface(offset, &surf, None).expect("projection hit");
        assert_eq!(hit.patch_id, 0);
        assert!((hit.world_pos[0] - 0.25).abs() < 1.0e-12);
        assert!((hit.world_pos[1] - 0.25).abs() < 1.0e-12);
        assert!(hit.world_pos[2].abs() < 1.0e-12);
        assert!((hit.distance - 0.40).abs() < 1.0e-12);
        assert!((hit.normal[2] - 1.0).abs() < 1.0e-6);

        let filtered = project_point_to_surface(offset, &surf, Some(5)).expect("filtered hit");
        assert_eq!(filtered.patch_id, 5);
        assert!((filtered.world_pos[2] - 1.0).abs() < 1.0e-12);
    }
}
