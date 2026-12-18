//! 3D wireframe geometry builders for domain & physics actor gizmos (`Farfield`, `MRF`, `DPM`, `FWH`, `Porous`).

use std::f32::consts::TAU;

use bytemuck::{Pod, Zeroable};
use glam::{DVec3, Vec3};

use crate::render::camera::camera_relative_f32;
use crate::state::gizmos::ActorGizmoState;

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct GizmoLineVertexGpu {
    pub pos: [f32; 3],
    pub _pad: u32,
    pub color: [f32; 4],
}

pub fn push_line(out: &mut Vec<GizmoLineVertexGpu>, a: Vec3, b: Vec3, color: [f32; 4]) {
    out.push(GizmoLineVertexGpu {
        pos: a.to_array(),
        _pad: 0,
        color,
    });
    out.push(GizmoLineVertexGpu {
        pos: b.to_array(),
        _pad: 0,
        color,
    });
}

pub fn build_gizmo_lines(
    geom_min: [f64; 3],
    geom_max: [f64; 3],
    gizmos: &ActorGizmoState,
    origin: DVec3,
) -> Vec<GizmoLineVertexGpu> {
    let mut lines = Vec::new();
    let rel = |p: [f64; 3]| Vec3::from(camera_relative_f32(DVec3::from(p), origin));

    if gizmos.farfield.enabled {
        let (lo, hi) = gizmos.farfield.bounds_m(geom_min, geom_max);
        let c = [
            rel([lo[0], lo[1], lo[2]]),
            rel([hi[0], lo[1], lo[2]]),
            rel([hi[0], lo[1], hi[2]]),
            rel([lo[0], lo[1], hi[2]]),
            rel([lo[0], hi[1], lo[2]]),
            rel([hi[0], hi[1], lo[2]]),
            rel([hi[0], hi[1], hi[2]]),
            rel([lo[0], hi[1], hi[2]]),
        ];
        let col = [0.16, 0.42, 0.96, 0.42];
        for (i, j) in [
            (0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7),
        ] {
            push_line(&mut lines, c[i], c[j], col);
        }
    }

    if gizmos.mrf.enabled {
        let c = rel(gizmos.mrf.center);
        let r = gizmos.mrf.radius_m as f32;
        let hh = (gizmos.mrf.height_m * 0.5) as f32;
        let col = [0.42, 0.22, 0.98, 0.56];
        let segs = 32usize;
        for i in 0..segs {
            let a0 = TAU * (i as f32 / segs as f32);
            let a1 = TAU * ((i + 1) as f32 / segs as f32);
            let b0 = c + Vec3::new(r * a0.cos(), -hh, r * a0.sin());
            let b1 = c + Vec3::new(r * a1.cos(), -hh, r * a1.sin());
            let t0 = c + Vec3::new(r * a0.cos(), hh, r * a0.sin());
            let t1 = c + Vec3::new(r * a1.cos(), hh, r * a1.sin());
            push_line(&mut lines, b0, b1, col);
            push_line(&mut lines, t0, t1, col);
            if i % 8 == 0 {
                push_line(&mut lines, b0, t0, col);
            }
        }
        push_line(&mut lines, c - Vec3::Y * hh, c + Vec3::Y * hh, col);
    }

    if gizmos.dpm.enabled {
        let o = rel(gizmos.dpm.origin);
        let f = Vec3::from(gizmos.dpm.direction).normalize_or(Vec3::X);
        let ref_u = if f.y.abs() > 0.9 { Vec3::Z } else { Vec3::Y };
        let r = f.cross(ref_u).normalize();
        let u = r.cross(f).normalize();
        let len = gizmos.dpm.length_m;
        let rad = len * gizmos.dpm.half_angle_deg.to_radians().tan();
        let col = [0.98, 0.35, 0.62, 0.9];
        let segs = 24usize;
        for i in 0..segs {
            let a0 = TAU * (i as f32 / segs as f32);
            let a1 = TAU * ((i + 1) as f32 / segs as f32);
            let p0 = o + f * len + (r * a0.cos() + u * a0.sin()) * rad;
            let p1 = o + f * len + (r * a1.cos() + u * a1.sin()) * rad;
            push_line(&mut lines, p0, p1, col);
            if i % 6 == 0 {
                push_line(&mut lines, o, p0, col);
            }
        }
    }

    if gizmos.fwh.enabled {
        let c = rel(gizmos.fwh.center);
        let r = gizmos.fwh.radius_m as f32;
        let col = [0.68, 0.95, 0.02, 0.85];
        let segs = 36usize;
        for i in 0..segs {
            let a0 = TAU * (i as f32 / segs as f32);
            let a1 = TAU * ((i + 1) as f32 / segs as f32);
            push_line(
                &mut lines,
                c + Vec3::new(r * a0.cos(), 0.0, r * a0.sin()),
                c + Vec3::new(r * a1.cos(), 0.0, r * a1.sin()),
                col,
            );
        }
        let n_m = gizmos.fwh.n_mics.max(1);
        for i in 0..n_m {
            let a = TAU * (i as f32 / n_m as f32);
            let m = c + Vec3::new(r * a.cos(), 0.0, r * a.sin());
            push_line(&mut lines, m - Vec3::Y * (r * 0.04), m + Vec3::Y * (r * 0.04), col);
        }
    }

    if gizmos.porous.enabled {
        let c = rel(gizmos.porous.center);
        let axes = gizmos.porous.principal_axes();
        let he = gizmos.porous.half_extents;
        push_line(&mut lines, c, c + axes[0] * he[0], [0.92, 0.14, 0.22, 0.95]);
        push_line(&mut lines, c, c + axes[1] * he[1], [0.22, 0.92, 0.35, 0.95]);
        push_line(&mut lines, c, c + axes[2] * he[2], [0.20, 0.45, 0.98, 0.95]);
        let col = [0.98, 0.72, 0.04, 0.75];
        let v = |sx: f32, sy: f32, sz: f32| {
            c + axes[0] * (he[0] * sx) + axes[1] * (he[1] * sy) + axes[2] * (he[2] * sz)
        };
        let pts = [
            v(-1.0, -1.0, -1.0), v(1.0, -1.0, -1.0), v(1.0, -1.0, 1.0), v(-1.0, -1.0, 1.0),
            v(-1.0, 1.0, -1.0), v(1.0, 1.0, -1.0), v(1.0, 1.0, 1.0), v(-1.0, 1.0, 1.0),
        ];
        for (i, j) in [
            (0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7),
        ] {
            push_line(&mut lines, pts[i], pts[j], col);
        }
    }

    lines
}
