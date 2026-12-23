//! Structured 3D scalar and velocity volume grid in render-origin-relative metres.
//!
//! Used as the shared backing field for GPU 3D volume raymarching (`RGBA8` texture
//! packing), Kuhn 6-tetrahedra isosurface extraction, and RK4 streamline advection.

use std::f32::consts::PI;

use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::state::post_state::{detect_dominant_axis, PostState, ScalarFieldId};

pub const DEFAULT_GRID_DIMS: [usize; 3] = [28, 28, 28];

const MAX_IDW_SAMPLES: usize = 256;
const MAX_VEL_SAMPLES: usize = 192;
const EDGE_FADE_FRAC: f32 = 0.08;

/// Uniform Cartesian 3D field grid storing scalars and SI velocities (`m/s`)
/// in render-origin-relative coordinates (`pos_world - render_origin`).
#[derive(Clone, Debug)]
pub struct VolumeGrid3D {
    pub dims: [usize; 3],
    pub min_rel: [f32; 3],
    pub max_rel: [f32; 3],
    /// Flat scalar storage indexed by `x + y * nx + z * nx * ny`.
    pub scalars: Vec<f32>,
    /// Flat SI velocity storage (`m/s`) indexed by `x + y * nx + z * nx * ny`.
    pub velocities: Vec<[f32; 3]>,
    pub min_val: f32,
    pub max_val: f32,
    pub from_backend: bool,
}

impl VolumeGrid3D {
    /// Builds a `DEFAULT_GRID_DIMS` volume around `surf`, splatting backend in-situ
    /// slice samples when available for `field`, or evaluating a physically motivated
    /// analytical blade-passage field otherwise.
    pub fn build(
        surf: &SurfaceRenderData,
        post: &PostState,
        render_origin: DVec3,
        field: ScalarFieldId,
    ) -> Self {
        let dims = DEFAULT_GRID_DIMS;
        let (raw_min, raw_max) = surface_bounds_rel(surf, render_origin);
        let raw_span = [
            (raw_max[0] - raw_min[0]).abs(),
            (raw_max[1] - raw_min[1]).abs(),
            (raw_max[2] - raw_min[2]).abs(),
        ];
        let max_span = raw_span[0].max(raw_span[1]).max(raw_span[2]).max(1e-3);
        let span = [
            raw_span[0].max(max_span * 0.10),
            raw_span[1].max(max_span * 0.10),
            raw_span[2].max(max_span * 0.10),
        ];

        let z_span = detect_dominant_axis(surf.aabb_min, surf.aabb_max) == 2;
        // Pad +20% upstream, +35% downstream, +18% span, +40% pitch (Z-span remaps X/Y/Z -> pitch/chord/span).
        let (min_rel, max_rel) = if z_span {
            ([raw_min[0] - 0.40 * span[0], raw_min[1] - 0.20 * span[1], raw_min[2] - 0.18 * span[2]],
             [raw_max[0] + 0.40 * span[0], raw_max[1] + 0.35 * span[1], raw_max[2] + 0.18 * span[2]])
        } else {
            ([raw_min[0] - 0.20 * span[0], raw_min[1] - 0.18 * span[1], raw_min[2] - 0.40 * span[2]],
             [raw_max[0] + 0.35 * span[0], raw_max[1] + 0.18 * span[1], raw_max[2] + 0.40 * span[2]])
        };

        let [nx, ny, nz] = dims;
        let total = nx * ny * nz;
        let grid_span = [
            (max_rel[0] - min_rel[0]).max(1e-6),
            (max_rel[1] - min_rel[1]).max(1e-6),
            (max_rel[2] - min_rel[2]).max(1e-6),
        ];
        let diag = Vec3::from(grid_span).length().max(1e-6);

        let vel_samples = collect_backend_velocity_samples(surf, post, render_origin);
        let vel_r2_max = (0.28 * diag) * (0.28 * diag);
        let vel_eps2 = (0.045 * diag) * (0.045 * diag);

        let mut velocities = Vec::with_capacity(total);
        for z in 0..nz {
            let w = z as f32 / (nz - 1) as f32;
            let pz = min_rel[2] + w * grid_span[2];
            for y in 0..ny {
                let v = y as f32 / (ny - 1) as f32;
                let py = min_rel[1] + v * grid_span[1];
                for x in 0..nx {
                    let u = x as f32 / (nx - 1) as f32;
                    let px = min_rel[0] + u * grid_span[0];
                    let (cu, cv, cw) = if z_span { (v, w, u) } else { (u, v, w) };
                    let bv = eval_blade_passage_velocity(cu, cv, cw);
                    let base_vel = if z_span { [bv[2], bv[0], bv[1]] } else { bv };
                    let vel = if vel_samples.is_empty() {
                        base_vel
                    } else {
                        blend_velocity_idw([px, py, pz], base_vel, &vel_samples, vel_r2_max, vel_eps2)
                    };
                    velocities.push(vel);
                }
            }
        }

        let slice_samples = if field == post.active_field {
            collect_backend_scalar_samples(post, render_origin)
        } else {
            Vec::new()
        };
        let from_backend = slice_samples.len() >= 16;

        let mut scalars = Vec::with_capacity(total);
        if from_backend {
            let spacing = [
                grid_span[0] / (nx - 1) as f32,
                grid_span[1] / (ny - 1) as f32,
                grid_span[2] / (nz - 1) as f32,
            ];
            let mean_h = (spacing[0] + spacing[1] + spacing[2]) / 3.0;
            let eps2 = (0.65 * mean_h) * (0.65 * mean_h);
            let r2_max = (0.45 * diag) * (0.45 * diag);

            for z in 0..nz {
                let pz = min_rel[2] + (z as f32 / (nz - 1) as f32) * grid_span[2];
                for y in 0..ny {
                    let py = min_rel[1] + (y as f32 / (ny - 1) as f32) * grid_span[1];
                    for x in 0..nx {
                        let px = min_rel[0] + (x as f32 / (nx - 1) as f32) * grid_span[0];
                        scalars.push(splat_scalar_idw([px, py, pz], &slice_samples, r2_max, eps2));
                    }
                }
            }
        } else {
            for z in 0..nz {
                let w = z as f32 / (nz - 1) as f32;
                for y in 0..ny {
                    let v = y as f32 / (ny - 1) as f32;
                    for x in 0..nx {
                        let u = x as f32 / (nx - 1) as f32;
                        let idx = x + y * nx + z * nx * ny;
                        let (cu, cv, cw) = if z_span { (v, w, u) } else { (u, v, w) };
                        scalars.push(eval_analytical_scalar(field, cu, cv, cw, velocities[idx]));
                    }
                }
            }
        }

        let (min_val, max_val) = compute_finite_range(&scalars);
        Self {
            dims,
            min_rel,
            max_rel,
            scalars,
            velocities,
            min_val,
            max_val,
            from_backend,
        }
    }

    /// Constructs a grid by evaluating `scalar_fn` and `vel_fn` at every node position.
    pub fn from_fn(
        dims: [usize; 3],
        min_rel: [f32; 3],
        max_rel: [f32; 3],
        scalar_fn: impl Fn([f32; 3]) -> f32,
        vel_fn: impl Fn([f32; 3]) -> [f32; 3],
    ) -> Self {
        let dims = [dims[0].max(2), dims[1].max(2), dims[2].max(2)];
        let [nx, ny, nz] = dims;
        let span = [
            (max_rel[0] - min_rel[0]).max(1e-6),
            (max_rel[1] - min_rel[1]).max(1e-6),
            (max_rel[2] - min_rel[2]).max(1e-6),
        ];
        let total = nx * ny * nz;
        let mut scalars = Vec::with_capacity(total);
        let mut velocities = Vec::with_capacity(total);

        for z in 0..nz {
            let pz = min_rel[2] + (z as f32 / (nz - 1) as f32) * span[2];
            for y in 0..ny {
                let py = min_rel[1] + (y as f32 / (ny - 1) as f32) * span[1];
                for x in 0..nx {
                    let px = min_rel[0] + (x as f32 / (nx - 1) as f32) * span[0];
                    let p = [px, py, pz];
                    scalars.push(scalar_fn(p));
                    velocities.push(vel_fn(p));
                }
            }
        }

        let (min_val, max_val) = compute_finite_range(&scalars);
        Self {
            dims,
            min_rel,
            max_rel: [min_rel[0] + span[0], min_rel[1] + span[1], min_rel[2] + span[2]],
            scalars,
            velocities,
            min_val,
            max_val,
            from_backend: false,
        }
    }

    #[inline]
    pub fn idx(&self, x: usize, y: usize, z: usize) -> usize {
        x + y * self.dims[0] + z * self.dims[0] * self.dims[1]
    }

    #[inline]
    pub fn span(&self) -> [f32; 3] {
        [
            (self.max_rel[0] - self.min_rel[0]).max(1e-6),
            (self.max_rel[1] - self.min_rel[1]).max(1e-6),
            (self.max_rel[2] - self.min_rel[2]).max(1e-6),
        ]
    }

    #[inline]
    pub fn diag(&self) -> f32 {
        Vec3::from(self.span()).length().max(1e-6)
    }

    #[inline]
    pub fn cell_spacing(&self) -> [f32; 3] {
        let s = self.span();
        [
            s[0] / self.dims[0].saturating_sub(1).max(1) as f32,
            s[1] / self.dims[1].saturating_sub(1).max(1) as f32,
            s[2] / self.dims[2].saturating_sub(1).max(1) as f32,
        ]
    }

    #[inline]
    pub fn node_pos(&self, x: usize, y: usize, z: usize) -> [f32; 3] {
        let s = self.cell_spacing();
        [
            self.min_rel[0] + x as f32 * s[0],
            self.min_rel[1] + y as f32 * s[1],
            self.min_rel[2] + z as f32 * s[2],
        ]
    }

    #[inline]
    pub fn contains(&self, p_rel: [f32; 3]) -> bool {
        p_rel[0] >= self.min_rel[0]
            && p_rel[0] <= self.max_rel[0]
            && p_rel[1] >= self.min_rel[1]
            && p_rel[1] <= self.max_rel[1]
            && p_rel[2] >= self.min_rel[2]
            && p_rel[2] <= self.max_rel[2]
    }

    pub fn sample_scalar_trilinear(&self, p_rel: [f32; 3]) -> f32 {
        let (x0, y0, z0, fx, fy, fz) = self.trilinear_coords(p_rel);
        let x1 = (x0 + 1).min(self.dims[0] - 1);
        let y1 = (y0 + 1).min(self.dims[1] - 1);
        let z1 = (z0 + 1).min(self.dims[2] - 1);

        let c000 = self.scalars[self.idx(x0, y0, z0)];
        let c100 = self.scalars[self.idx(x1, y0, z0)];
        let c010 = self.scalars[self.idx(x0, y1, z0)];
        let c110 = self.scalars[self.idx(x1, y1, z0)];
        let c001 = self.scalars[self.idx(x0, y0, z1)];
        let c101 = self.scalars[self.idx(x1, y0, z1)];
        let c011 = self.scalars[self.idx(x0, y1, z1)];
        let c111 = self.scalars[self.idx(x1, y1, z1)];

        let c00 = c000 + fx * (c100 - c000);
        let c10 = c010 + fx * (c110 - c010);
        let c01 = c001 + fx * (c101 - c001);
        let c11 = c011 + fx * (c111 - c011);

        let c0 = c00 + fy * (c10 - c00);
        let c1 = c01 + fy * (c11 - c01);
        c0 + fz * (c1 - c0)
    }

    pub fn sample_velocity_trilinear(&self, p_rel: [f32; 3]) -> [f32; 3] {
        let (x0, y0, z0, fx, fy, fz) = self.trilinear_coords(p_rel);
        let x1 = (x0 + 1).min(self.dims[0] - 1);
        let y1 = (y0 + 1).min(self.dims[1] - 1);
        let z1 = (z0 + 1).min(self.dims[2] - 1);

        let v000 = Vec3::from(self.velocities[self.idx(x0, y0, z0)]);
        let v100 = Vec3::from(self.velocities[self.idx(x1, y0, z0)]);
        let v010 = Vec3::from(self.velocities[self.idx(x0, y1, z0)]);
        let v110 = Vec3::from(self.velocities[self.idx(x1, y1, z0)]);
        let v001 = Vec3::from(self.velocities[self.idx(x0, y0, z1)]);
        let v101 = Vec3::from(self.velocities[self.idx(x1, y0, z1)]);
        let v011 = Vec3::from(self.velocities[self.idx(x0, y1, z1)]);
        let v111 = Vec3::from(self.velocities[self.idx(x1, y1, z1)]);

        let v00 = v000.lerp(v100, fx);
        let v10 = v010.lerp(v110, fx);
        let v01 = v001.lerp(v101, fx);
        let v11 = v011.lerp(v111, fx);

        let v0 = v00.lerp(v10, fy);
        let v1 = v01.lerp(v11, fy);
        v0.lerp(v1, fz).to_array()
    }

    /// Computes the true SI scalar gradient `[unit/m]` via central differences with
    /// half-cell step `h = cell_spacing * 0.5`, switching cleanly to one-sided
    /// differences at domain boundaries.
    pub fn sample_gradient_central(&self, p_rel: [f32; 3]) -> [f32; 3] {
        let p = [
            p_rel[0].clamp(self.min_rel[0], self.max_rel[0]),
            p_rel[1].clamp(self.min_rel[1], self.max_rel[1]),
            p_rel[2].clamp(self.min_rel[2], self.max_rel[2]),
        ];
        let sp = self.cell_spacing();
        let mut grad = [0.0_f32; 3];
        for axis in 0..3 {
            let h = 0.5 * sp[axis];
            let mut p_lo = p;
            let mut p_hi = p;
            p_lo[axis] = (p[axis] - h).max(self.min_rel[axis]);
            p_hi[axis] = (p[axis] + h).min(self.max_rel[axis]);
            let denom = p_hi[axis] - p_lo[axis];
            if denom > 1e-12 {
                let s_hi = self.sample_scalar_trilinear(p_hi);
                let s_lo = self.sample_scalar_trilinear(p_lo);
                grad[axis] = (s_hi - s_lo) / denom;
            }
        }
        grad
    }

    /// Packs the volume into tightly interleaved `RGBA8` texels (`nx * ny * nz * 4` bytes):
    /// - `R`: normalized scalar in `[0, 255]`
    /// - `G`: normalized gradient magnitude in `[0, 255]`
    /// - `B`: smooth domain-edge fade mask (`255` interior, fades across outer 8%)
    /// - `A`: `255`
    pub fn pack_rgba8_volume(&self) -> Vec<u8> {
        let [nx, ny, nz] = self.dims;
        let total = nx * ny * nz;
        let sp = self.cell_spacing();
        let mut grad_mags = Vec::with_capacity(total);
        let mut max_grad = 0.0_f32;

        for z in 0..nz {
            let zm = z.saturating_sub(1);
            let zp = (z + 1).min(nz - 1);
            let dz = (zp - zm).max(1) as f32 * sp[2];
            for y in 0..ny {
                let ym = y.saturating_sub(1);
                let yp = (y + 1).min(ny - 1);
                let dy = (yp - ym).max(1) as f32 * sp[1];
                for x in 0..nx {
                    let xm = x.saturating_sub(1);
                    let xp = (x + 1).min(nx - 1);
                    let dx = (xp - xm).max(1) as f32 * sp[0];
                    let gx = (self.scalars[self.idx(xp, y, z)] - self.scalars[self.idx(xm, y, z)]) / dx;
                    let gy = (self.scalars[self.idx(x, yp, z)] - self.scalars[self.idx(x, ym, z)]) / dy;
                    let gz = (self.scalars[self.idx(x, y, zp)] - self.scalars[self.idx(x, y, zm)]) / dz;
                    let g = (gx * gx + gy * gy + gz * gz).sqrt();
                    let g_finite = if g.is_finite() { g } else { 0.0 };
                    max_grad = max_grad.max(g_finite);
                    grad_mags.push(g_finite);
                }
            }
        }

        let val_inv = 1.0 / (self.max_val - self.min_val).max(1e-5);
        let grad_inv = 1.0 / max_grad.max(1e-6);
        let mut out = Vec::with_capacity(total * 4);

        for z in 0..nz {
            let w = z as f32 / (nz - 1).max(1) as f32;
            let dz_edge = w.min(1.0 - w);
            for y in 0..ny {
                let v = y as f32 / (ny - 1).max(1) as f32;
                let dy_edge = v.min(1.0 - v);
                for x in 0..nx {
                    let u = x as f32 / (nx - 1).max(1) as f32;
                    let dx_edge = u.min(1.0 - u);
                    let i = self.idx(x, y, z);

                    let s_raw = self.scalars[i];
                    let s_norm = if s_raw.is_finite() {
                        ((s_raw - self.min_val) * val_inv).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let g_norm = (grad_mags[i] * grad_inv).clamp(0.0, 1.0);
                    let edge_d = dx_edge.min(dy_edge).min(dz_edge);
                    let mask = smoothstep(0.0, EDGE_FADE_FRAC, edge_d);

                    out.push(to_u8_unit(s_norm));
                    out.push(to_u8_unit(g_norm));
                    out.push(to_u8_unit(mask));
                    out.push(255);
                }
            }
        }

        out
    }

    #[inline]
    fn trilinear_coords(&self, p_rel: [f32; 3]) -> (usize, usize, usize, f32, f32, f32) {
        let span = self.span();
        let u = ((p_rel[0] - self.min_rel[0]) / span[0]).clamp(0.0, 1.0);
        let v = ((p_rel[1] - self.min_rel[1]) / span[1]).clamp(0.0, 1.0);
        let w = ((p_rel[2] - self.min_rel[2]) / span[2]).clamp(0.0, 1.0);

        let max_x = self.dims[0].saturating_sub(1);
        let max_y = self.dims[1].saturating_sub(1);
        let max_z = self.dims[2].saturating_sub(1);

        let gx = u * max_x as f32;
        let gy = v * max_y as f32;
        let gz = w * max_z as f32;

        let x0 = (gx.floor() as usize).min(max_x);
        let y0 = (gy.floor() as usize).min(max_y);
        let z0 = (gz.floor() as usize).min(max_z);

        let fx = (gx - x0 as f32).clamp(0.0, 1.0);
        let fy = (gy - y0 as f32).clamp(0.0, 1.0);
        let fz = (gz - z0 as f32).clamp(0.0, 1.0);
        (x0, y0, z0, fx, fy, fz)
    }
}

fn surface_bounds_rel(surf: &SurfaceRenderData, render_origin: DVec3) -> ([f32; 3], [f32; 3]) {
    let a = camera_relative_f32(DVec3::from(surf.aabb_min), render_origin);
    let b = camera_relative_f32(DVec3::from(surf.aabb_max), render_origin);
    let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
    let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
    if lo.iter().chain(hi.iter()).all(|v| v.is_finite()) {
        (lo, hi)
    } else {
        ([-0.05, -0.05, -0.05], [0.05, 0.05, 0.05])
    }
}

fn collect_backend_scalar_samples(post: &PostState, render_origin: DVec3) -> Vec<[f32; 4]> {
    let n_pts = post.insitu_slice_points.len();
    if n_pts < 16 || post.insitu_slice_scalars.len() != n_pts {
        return Vec::new();
    }
    let stride = (n_pts + MAX_IDW_SAMPLES - 1) / MAX_IDW_SAMPLES;
    let mut samples = Vec::with_capacity(MAX_IDW_SAMPLES.min(n_pts));
    for i in (0..n_pts).step_by(stride.max(1)) {
        let s = post.insitu_slice_scalars[i];
        let p = post.insitu_slice_points[i];
        if !s.is_finite() || !p[0].is_finite() || !p[1].is_finite() || !p[2].is_finite() {
            continue;
        }
        let rel = camera_relative_f32(DVec3::from(p), render_origin);
        samples.push([rel[0], rel[1], rel[2], s]);
    }
    samples
}

fn collect_backend_velocity_samples(
    surf: &SurfaceRenderData,
    post: &PostState,
    render_origin: DVec3,
) -> Vec<([f32; 3], [f32; 3])> {
    let n_tris = surf.tri_group_id.len().min(surf.indices.len() / 3);
    if n_tris == 0 || post.cell_vectors.is_empty() {
        return Vec::new();
    }
    let per_tri = post.cell_vectors.len() == n_tris;
    let has_cell_ids = surf.tri_cell_id.len() >= n_tris && surf.tri_cell_id.iter().any(|&c| c > 0);
    if !per_tri && !has_cell_ids {
        return Vec::new();
    }

    let stride = (n_tris + MAX_VEL_SAMPLES - 1) / MAX_VEL_SAMPLES;
    let mut samples = Vec::with_capacity(MAX_VEL_SAMPLES.min(n_tris));
    for t in (0..n_tris).step_by(stride.max(1)) {
        let v_idx = if per_tri {
            t
        } else {
            surf.tri_cell_id[t] as usize
        };
        let Some(&vel) = post.cell_vectors.get(v_idx) else {
            continue;
        };
        if !vel[0].is_finite() || !vel[1].is_finite() || !vel[2].is_finite() {
            continue;
        }
        let v_mag2 = vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2];
        if v_mag2 < 1e-10 {
            continue;
        }
        let base = t * 3;
        let i0 = surf.indices[base] as usize;
        let i1 = surf.indices[base + 1] as usize;
        let i2 = surf.indices[base + 2] as usize;
        let (Some(&p0), Some(&p1), Some(&p2)) = (
            surf.positions_f64.get(i0),
            surf.positions_f64.get(i1),
            surf.positions_f64.get(i2),
        ) else {
            continue;
        };
        let c = DVec3::new(
            (p0[0] + p1[0] + p2[0]) / 3.0,
            (p0[1] + p1[1] + p2[1]) / 3.0,
            (p0[2] + p1[2] + p2[2]) / 3.0,
        );
        samples.push((camera_relative_f32(c, render_origin), vel));
    }
    samples
}

fn splat_scalar_idw(p: [f32; 3], samples: &[[f32; 4]], r2_max: f32, eps2: f32) -> f32 {
    let mut w_sum = 0.0_f32;
    let mut v_sum = 0.0_f32;
    let mut best_d2 = f32::INFINITY;
    let mut best_v = samples[0][3];

    for s in samples {
        let dx = p[0] - s[0];
        let dy = p[1] - s[1];
        let dz = p[2] - s[2];
        let d2 = dx * dx + dy * dy + dz * dz;
        if d2 < best_d2 {
            best_d2 = d2;
            best_v = s[3];
        }
        if d2 <= r2_max {
            let w = 1.0 / (d2 + eps2);
            w_sum += w;
            v_sum += w * s[3];
        }
    }

    if w_sum > 1e-12 {
        v_sum / w_sum
    } else {
        best_v
    }
}

fn blend_velocity_idw(
    p: [f32; 3],
    base: [f32; 3],
    samples: &[([f32; 3], [f32; 3])],
    r2_max: f32,
    eps2: f32,
) -> [f32; 3] {
    let mut w_sum = 0.0_f32;
    let mut vx = 0.0_f32;
    let mut vy = 0.0_f32;
    let mut vz = 0.0_f32;
    let mut min_d2 = f32::INFINITY;

    for &(sp, sv) in samples {
        let dx = p[0] - sp[0];
        let dy = p[1] - sp[1];
        let dz = p[2] - sp[2];
        let d2 = dx * dx + dy * dy + dz * dz;
        if d2 < min_d2 {
            min_d2 = d2;
        }
        if d2 <= r2_max {
            let w = 1.0 / (d2 + eps2);
            w_sum += w;
            vx += w * sv[0];
            vy += w * sv[1];
            vz += w * sv[2];
        }
    }

    if w_sum <= 1e-12 {
        return base;
    }
    let alpha = (1.0 - (min_d2 / r2_max).sqrt()).clamp(0.0, 0.85);
    let inv = 1.0 / w_sum;
    [
        base[0] * (1.0 - alpha) + vx * inv * alpha,
        base[1] * (1.0 - alpha) + vy * inv * alpha,
        base[2] * (1.0 - alpha) + vz * inv * alpha,
    ]
}

/// Swirling 3D turbine blade-passage velocity field (`m/s`) over normalized `[0, 1]^3`.
fn eval_blade_passage_velocity(u: f32, v: f32, w: f32) -> [f32; 3] {
    let zc = w - 0.5;
    let blade_env = (PI * v).sin().powf(0.65);

    // Axial inflow accelerated strongly across the suction side (+Z) near x/c ~ 0.35.
    let accel_x = (-((u - 0.42) / 0.24).powi(2)).exp();
    let suction_boost = 1.0 + 0.65 * smoothstep(-0.08, 0.28, zc) * (-((zc - 0.14) / 0.22).powi(2)).exp();
    let wake_gauss = (-((zc + 0.06 * (u - 0.55).max(0.0)) / 0.11).powi(2)).exp();
    let wake_defect = 0.48 * smoothstep(0.56, 0.72, u) * wake_gauss * blade_env;

    // Slight stagnation slowdown right upstream of the leading edge.
    let stag_d2 = ((u - 0.21) / 0.09).powi(2) + (zc / 0.14).powi(2);
    let stag_slow = 0.55 * (-stag_d2).exp() * blade_env;

    let ux = (118.0 + 135.0 * accel_x * suction_boost * (0.45 + 0.55 * blade_env)
        - 88.0 * wake_defect
        - 62.0 * stag_slow)
        .max(18.0);

    // Strong turning / deflection past blade camber + helical passage secondary swirl.
    let turn_env = smoothstep(0.14, 0.72, u);
    let uz_turn = -74.0 * turn_env * (0.45 + 0.55 * blade_env)
        + 42.0 * (-((u - 0.30) / 0.14).powi(2)).exp() * zc.signum() * (-zc * zc / 0.055).exp();

    // Twin tip (v ~ 0.78) and hub (v ~ 0.22) streamwise vortex cores.
    let swirl_env = smoothstep(0.28, 0.72, u) * (1.0 - 0.18 * u);
    let (dy_t, dz_t) = (v - 0.78, w - 0.55);
    let (dy_h, dz_h) = (v - 0.22, w - 0.45);
    let r2_t = dy_t * dy_t + dz_t * dz_t + 0.008;
    let r2_h = dy_h * dy_h + dz_h * dz_h + 0.008;
    let gamma_t = 5.4 * swirl_env * (-((dy_t * dy_t + dz_t * dz_t) / 0.055)).exp() / r2_t;
    let gamma_h = -4.2 * swirl_env * (-((dy_h * dy_h + dz_h * dz_h) / 0.055)).exp() / r2_h;

    let uy = (-dz_t * gamma_t - dz_h * gamma_h).clamp(-95.0, 95.0);
    let uz = (uz_turn + dy_t * gamma_t + dy_h * gamma_h).clamp(-115.0, 115.0);
    [ux, uy, uz]
}

fn eval_analytical_scalar(field: ScalarFieldId, u: f32, v: f32, w: f32, vel: [f32; 3]) -> f32 {
    let zc = w - 0.5;
    let span_env = 0.62 + 0.38 * (PI * v).sin();

    match field {
        ScalarFieldId::Temperature => {
            // Vivid hot leading-edge thermal envelope + buoyant trailing wake plume for 3D iso/volume clarity.
            let le_d2 = ((u - 0.24) / 0.17).powi(2) + (zc / 0.24).powi(2);
            let le_core = (-le_d2).exp();
            let wake_path_z = zc + 0.12 * (u - 0.24).max(0.0);
            let plume_decay = (-((u - 0.22).max(0.0) / 0.68)).exp();
            let plume = smoothstep(0.14, 0.30, u)
                * plume_decay
                * (-(wake_path_z / (0.20 + 0.12 * u)).powi(2)).exp();
            let upper_roll = 0.55 * (-((u - 0.56) / 0.26).powi(2) - ((v - 0.72) / 0.20).powi(2) - ((zc + 0.08) / 0.20).powi(2)).exp();
            let hot_mix = (0.98 * le_core + 0.88 * plume + upper_roll).clamp(0.0, 1.0) * (0.48 + 0.52 * (PI * v).sin());
            (1073.0 + 340.0 * hot_mix + 10.0 * (w - 0.5)).clamp(1073.0, 1413.0)
        }
        ScalarFieldId::Pressure => {
            // Stagnation dome upstream of LE + suction-side low-pressure trough.
            let stag_d2 = ((u - 0.20) / 0.11).powi(2) + (zc / 0.15).powi(2);
            let stag = 32_000.0 * (-stag_d2).exp() * span_env;
            let suct_d2 = ((u - 0.44) / 0.22).powi(2) + ((zc - 0.13) / 0.16).powi(2);
            let suction = -42_000.0 * (-suct_d2).exp() * span_env;
            stag + suction + 5_500.0 * u * (0.75 + 0.25 * (PI * v).sin())
        }
        ScalarFieldId::VelocityMag => Vec3::from(vel).length(),
        ScalarFieldId::Cp => {
            let stag_d2 = ((u - 0.20) / 0.11).powi(2) + (zc / 0.15).powi(2);
            let stag = 1.02 * (-stag_d2).exp() * (0.8 + 0.2 * (PI * v).sin());
            let suct_d2 = ((u - 0.44) / 0.21).powi(2) + ((zc - 0.13) / 0.16).powi(2);
            let trough = 1.38 * (-suct_d2).exp() * span_env;
            (stag - trough + 0.18 * u.powf(0.9)).clamp(-1.45, 1.05)
        }
        ScalarFieldId::YPlus => {
            let body_d2 = ((u - 0.46) / 0.26).powi(2) + (zc / 0.13).powi(2);
            let shell = (-body_d2).exp();
            let wave = 0.5 + 0.5 * (PI * u * 1.6).sin();
            (0.24 + 0.92 * shell * (0.65 + 0.35 * wave) * span_env).clamp(0.15, 1.4)
        }
        ScalarFieldId::QCriterion => {
            // Coherent twin tip/hub vortex cores stretching from trailing edge to wake outlet [0, 4.5e5].
            let stream_mask = smoothstep(0.28, 0.44, u) * (1.0 - 0.12 * smoothstep(0.88, 1.0, u));
            let tip_y = v - (0.76 - 0.06 * u);
            let tip_z = w - (0.58 + 0.07 * (u - 0.45).sin());
            let hub_y = v - (0.24 + 0.05 * u);
            let hub_z = w - (0.42 - 0.06 * (u - 0.45).sin());
            let tip_core = (-((tip_y * tip_y + tip_z * tip_z) / 0.022)).exp();
            let hub_core = (-((hub_y * hub_y + hub_z * hub_z) / 0.026)).exp();
            let te_shear = 0.52
                * (-((u - 0.70) / 0.20).powi(2)).exp()
                * (-(zc / 0.12).powi(2)).exp()
                * (PI * v).sin().powi(2);
            (4.5e5 * (stream_mask * (tip_core + 0.90 * hub_core) + te_shear)).clamp(0.0, 4.5e5)
        }
        ScalarFieldId::Skewness => {
            let base = 0.14 + 0.22 * u + 0.12 * (PI * v).sin() + 0.08 * w;
            let hotspot_d2 = ((u - 0.22) / 0.075).powi(2)
                + ((v - 0.50) / 0.095).powi(2)
                + (zc / 0.11).powi(2);
            (base + 3.65 * (-hotspot_d2).exp()).clamp(0.12, 4.21)
        }
        ScalarFieldId::NonOrthogonality => {
            let ridge = 18.0 * (-((u - 0.76) / 0.14).powi(2)).exp() * (-(zc / 0.18).powi(2)).exp();
            let mod_wave = 14.0 * (0.5 + 0.5 * (u * 11.0 + v * 7.0 + w * 9.0).sin());
            (6.0 + mod_wave + ridge + 10.0 * (v - 0.5).abs() * 2.0).clamp(2.0, 68.0)
        }
    }
}

fn compute_finite_range(values: &[f32]) -> (f32, f32) {
    let mut lo = f32::INFINITY;
    let mut hi = f32::NEG_INFINITY;
    for &v in values {
        if v.is_finite() {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        return (0.0, 1.0);
    }
    if hi - lo < 1e-5 {
        hi = lo + 1e-5;
    }
    (lo, hi)
}

#[inline]
fn smoothstep(edge0: f32, edge1: f32, x: f32) -> f32 {
    let t = ((x - edge0) / (edge1 - edge0).max(1e-6)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[inline]
fn to_u8_unit(v: f32) -> u8 {
    (v.clamp(0.0, 1.0) * 255.0).round() as u8
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trilinear_and_central_gradient_exact_on_linear_field() {
        let grid = VolumeGrid3D::from_fn(
            [10, 8, 9],
            [-0.4, 0.1, -0.2],
            [0.8, 0.9, 0.7],
            |p| 2.0 * p[0] - 3.0 * p[1] + 5.0 * p[2] + 10.0,
            |p| [p[0], -p[1], 2.0 * p[2]],
        );

        let probes = [
            [0.15, 0.45, 0.25],
            [-0.4, 0.1, -0.2],
            [0.8, 0.9, 0.7],
            [0.37, 0.62, -0.05],
        ];
        for p in probes {
            let expected = 2.0 * p[0] - 3.0 * p[1] + 5.0 * p[2] + 10.0;
            let s = grid.sample_scalar_trilinear(p);
            assert!((s - expected).abs() < 1e-4, "p={p:?} s={s} expected={expected}");

            let g = grid.sample_gradient_central(p);
            assert!((g[0] - 2.0).abs() < 1e-3, "p={p:?} gx={}", g[0]);
            assert!((g[1] + 3.0).abs() < 1e-3, "p={p:?} gy={}", g[1]);
            assert!((g[2] - 5.0).abs() < 1e-3, "p={p:?} gz={}", g[2]);
        }
    }

    #[test]
    fn pack_rgba8_volume_length_and_alpha() {
        let grid = VolumeGrid3D::from_fn(
            [6, 5, 4],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
            |p| p[0] + 0.5 * p[1] + 0.25 * p[2],
            |_| [1.0, 0.0, 0.0],
        );
        let packed = grid.pack_rgba8_volume();
        assert_eq!(packed.len(), 6 * 5 * 4 * 4);
        assert!(packed.chunks_exact(4).all(|px| px[3] == 255));
        // Outer corner has edge mask faded to 0; interior point has mask 255.
        assert_eq!(packed[2], 0);
        let center_idx = grid.idx(3, 2, 2) * 4;
        assert_eq!(packed[center_idx + 2], 255);
        assert_eq!(packed[center_idx + 3], 255);
    }
}
