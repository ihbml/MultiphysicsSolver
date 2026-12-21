//! RK4 streamline integrator producing parallel-transported crossed double ribbons
//! so streamlines remain crisp from every camera angle with zero flat vanishing.

use bytemuck::{Pod, Zeroable};
use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::camera::camera_relative_f32;
use crate::render::volume_grid::VolumeGrid3D;
use crate::state::post_viz_state::{StreamlineSeedMode, StreamlineState};

/// GPU vertex format for streamline crossed-ribbon triangles (40 bytes, tightly packed).
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct StreamlineVertexGpu {
    pub pos: [f32; 3],
    pub normal: [f32; 3],
    pub scalar: f32,
    pub arc_s: f32,
    pub speed_norm: f32,
    pub line_phase: f32,
}

struct TracePoint {
    pos: Vec3,
    speed: f32,
    arc_s: f32,
}

/// Integrates forward RK4 streamlines from seeds defined by `cfg.seed_mode` and tessellates
/// each polyline into two orthogonal quad ribbons using a parallel-transport frame.
#[allow(clippy::too_many_arguments)]
pub fn build_streamline_ribbons(
    grid: &VolumeGrid3D,
    surf: &SurfaceRenderData,
    cfg: &StreamlineState,
    selected_patch: Option<u32>,
    section_origin: [f32; 3],
    section_normal: [f32; 3],
    render_origin: DVec3,
) -> Vec<StreamlineVertexGpu> {
    if !cfg.enabled || cfg.n_lines == 0 {
        return Vec::new();
    }

    let n_lines = cfg.n_lines.clamp(1, 256);
    let max_steps = cfg.max_steps.clamp(20, 220);
    let seeds = generate_seeds(
        grid,
        surf,
        cfg.seed_mode,
        n_lines,
        selected_patch,
        section_origin,
        section_normal,
        render_origin,
    );

    let sp = grid.cell_spacing();
    let cell_step = (sp[0] + sp[1] + sp[2]) / 3.0;
    let mean_speed = estimate_mean_speed(grid);
    let dt = (0.35 * cell_step) / mean_speed.max(1e-3);

    let mut traces: Vec<Vec<TracePoint>> = Vec::with_capacity(seeds.len());
    let mut max_speed = 1e-4_f32;

    for seed in seeds {
        let trace = integrate_rk4(grid, seed, dt, max_steps);
        if trace.len() >= 3 {
            for pt in &trace {
                max_speed = max_speed.max(pt.speed);
            }
            traces.push(trace);
        }
    }

    if traces.is_empty() {
        return Vec::new();
    }

    let half_w = 0.5 * grid.diag() * 0.0018 * cfg.ribbon_width_factor.clamp(0.25, 3.0);
    let speed_inv = 1.0 / max_speed.max(1e-4);
    let mut out = Vec::with_capacity(traces.len() * max_steps * 12);

    for (line_idx, trace) in traces.iter().enumerate() {
        let phase = ((line_idx as f32) * 0.618_034_f32).fract();
        emit_crossed_ribbons(grid, trace, half_w, speed_inv, phase, cfg.color_by_speed, &mut out);
    }

    out
}

#[allow(clippy::too_many_arguments)]
fn generate_seeds(
    grid: &VolumeGrid3D,
    surf: &SurfaceRenderData,
    mode: StreamlineSeedMode,
    n_lines: usize,
    selected_patch: Option<u32>,
    section_origin: [f32; 3],
    section_normal: [f32; 3],
    render_origin: DVec3,
) -> Vec<[f32; 3]> {
    let raw = match mode {
        StreamlineSeedMode::InletRake => inlet_rake_seeds(grid, n_lines),
        StreamlineSeedMode::LeadingEdge => leading_edge_seeds(grid, surf, n_lines, render_origin),
        StreamlineSeedMode::SelectedPatch => selected_patch
            .map(|pid| patch_seeds(grid, surf, pid, n_lines, render_origin))
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| leading_edge_seeds(grid, surf, n_lines, render_origin)),
        StreamlineSeedMode::SectionPlane => {
            section_plane_seeds(grid, n_lines, section_origin, section_normal)
        }
    };

    raw.into_iter().map(|p| clamp_inside_grid(grid, p)).collect()
}

fn inlet_rake_seeds(grid: &VolumeGrid3D, n_lines: usize) -> Vec<[f32; 3]> {
    let span = grid.span();
    let x = grid.min_rel[0] + 0.14 * span[0];
    let n_z = ((n_lines as f32).sqrt().round() as usize).clamp(1, 3).min(n_lines);
    let n_y = (n_lines + n_z - 1) / n_z;

    let mut seeds = Vec::with_capacity(n_lines);
    for iz in 0..n_z {
        let wz = if n_z == 1 {
            0.5
        } else {
            0.34 + (iz as f32 / (n_z - 1) as f32) * 0.32
        };
        let stagger = if n_z > 1 && iz % 2 == 1 { 0.35 } else { 0.0 };
        for iy in 0..n_y {
            if seeds.len() >= n_lines {
                break;
            }
            let ty = (iy as f32 + 0.5 + stagger * 0.35) / n_y as f32;
            let wy = 0.22 + ty.clamp(0.0, 1.0) * 0.56;
            seeds.push([
                x,
                grid.min_rel[1] + wy * span[1],
                grid.min_rel[2] + wz * span[2],
            ]);
        }
    }
    seeds
}

fn leading_edge_seeds(
    grid: &VolumeGrid3D,
    surf: &SurfaceRenderData,
    n_lines: usize,
    render_origin: DVec3,
) -> Vec<[f32; 3]> {
    let span = grid.span();
    let offset_x = -0.03 * span[0];
    let mut le_pts: Vec<[f32; 3]> = surf
        .positions_f64
        .iter()
        .map(|&p| camera_relative_f32(DVec3::from(p), render_origin))
        .filter(|p| p.iter().all(|c| c.is_finite()))
        .collect();

    if le_pts.is_empty() {
        return (0..n_lines)
            .map(|i| {
                let frac = if n_lines == 1 {
                    0.5
                } else {
                    0.18 + (i as f32 / (n_lines - 1) as f32) * 0.64
                };
                [
                    grid.min_rel[0] + 0.18 * span[0],
                    grid.min_rel[1] + frac * span[1],
                    grid.min_rel[2] + 0.50 * span[2],
                ]
            })
            .collect();
    }

    let mut min_x = f32::INFINITY;
    let mut max_x = f32::NEG_INFINITY;
    for p in &le_pts {
        min_x = min_x.min(p[0]);
        max_x = max_x.max(p[0]);
    }
    let thresh_x = min_x + (max_x - min_x).max(1e-4) * 0.14;
    le_pts.retain(|p| p[0] <= thresh_x);
    if le_pts.is_empty() {
        return inlet_rake_seeds(grid, n_lines);
    }
    le_pts.sort_by(|a, b| a[1].partial_cmp(&b[1]).unwrap_or(std::cmp::Ordering::Equal));

    stride_pick_positions(&le_pts, n_lines)
        .into_iter()
        .map(|p| [p[0] + offset_x, p[1], p[2]])
        .collect()
}

fn patch_seeds(
    grid: &VolumeGrid3D,
    surf: &SurfaceRenderData,
    patch_id: u32,
    n_lines: usize,
    render_origin: DVec3,
) -> Vec<[f32; 3]> {
    let n_tris = surf.tri_group_id.len().min(surf.indices.len() / 3);
    let offset_mag = 0.025 * grid.diag();
    let mut candidates = Vec::new();

    for t in 0..n_tris {
        if surf.tri_group_id[t] != patch_id {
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
        let r0 = Vec3::from(camera_relative_f32(DVec3::from(p0), render_origin));
        let r1 = Vec3::from(camera_relative_f32(DVec3::from(p1), render_origin));
        let r2 = Vec3::from(camera_relative_f32(DVec3::from(p2), render_origin));
        let centroid = (r0 + r1 + r2) / 3.0;
        let n = normalize_or_fallback((r1 - r0).cross(r2 - r0), Vec3::X);
        let p = centroid + n * offset_mag;
        if p.is_finite() {
            candidates.push(p.to_array());
        }
    }

    stride_pick_positions(&candidates, n_lines)
}

fn section_plane_seeds(
    grid: &VolumeGrid3D,
    n_lines: usize,
    origin: [f32; 3],
    normal: [f32; 3],
) -> Vec<[f32; 3]> {
    let n = normalize_or_fallback(Vec3::from(normal), Vec3::Y);
    let ref_axis = if n.y.abs() < 0.85 { Vec3::Y } else { Vec3::X };
    let u_axis = normalize_or_fallback(n.cross(ref_axis), Vec3::Z);
    let v_axis = normalize_or_fallback(n.cross(u_axis), Vec3::X);

    let span = Vec3::from(grid.span());
    let radius = 0.36 * span.x.max(span.y).max(span.z);
    let center = Vec3::from(origin);

    let cols = ((n_lines as f32).sqrt().ceil() as usize).max(1);
    let rows = (n_lines + cols - 1) / cols;
    let mut seeds = Vec::with_capacity(n_lines);
    for r in 0..rows {
        let fv = if rows == 1 {
            0.0
        } else {
            (r as f32 / (rows - 1) as f32) * 2.0 - 1.0
        };
        for c in 0..cols {
            if seeds.len() >= n_lines {
                break;
            }
            let fu = if cols == 1 {
                0.0
            } else {
                (c as f32 / (cols - 1) as f32) * 2.0 - 1.0
            };
            let p = center + (u_axis * fu + v_axis * fv) * radius;
            seeds.push(p.to_array());
        }
    }
    seeds
}

fn integrate_rk4(
    grid: &VolumeGrid3D,
    seed: [f32; 3],
    dt: f32,
    max_steps: usize,
) -> Vec<TracePoint> {
    let mut trace = Vec::with_capacity(max_steps + 1);
    let mut p = Vec3::from(seed);
    let mut arc_s = 0.0_f32;

    let v0 = Vec3::from(grid.sample_velocity_trilinear(p.to_array()));
    let s0 = v0.length();
    if !s0.is_finite() || s0 < 1e-4 {
        return trace;
    }
    trace.push(TracePoint { pos: p, speed: s0, arc_s });

    for _ in 0..max_steps {
        let k1 = Vec3::from(grid.sample_velocity_trilinear(p.to_array()));
        let k1_len = k1.length();
        if !k1_len.is_finite() || k1_len < 1e-4 {
            break;
        }
        let k2 = Vec3::from(grid.sample_velocity_trilinear((p + 0.5 * dt * k1).to_array()));
        let k3 = Vec3::from(grid.sample_velocity_trilinear((p + 0.5 * dt * k2).to_array()));
        let k4 = Vec3::from(grid.sample_velocity_trilinear((p + dt * k3).to_array()));

        let delta = (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        if !delta.is_finite() {
            break;
        }
        let next = p + delta;
        if !grid.contains(next.to_array()) {
            if let Some(exit_p) = clip_segment_to_grid(grid, p, next) {
                let seg_len = (exit_p - p).length();
                if seg_len > 1e-7 {
                    arc_s += seg_len;
                    let v_exit = Vec3::from(grid.sample_velocity_trilinear(exit_p.to_array()));
                    trace.push(TracePoint {
                        pos: exit_p,
                        speed: v_exit.length(),
                        arc_s,
                    });
                }
            }
            break;
        }

        let seg_len = (next - p).length();
        if seg_len < 1e-8 {
            break;
        }
        p = next;
        arc_s += seg_len;
        let v_curr = Vec3::from(grid.sample_velocity_trilinear(p.to_array()));
        let speed = v_curr.length();
        if !speed.is_finite() || speed < 1e-4 {
            break;
        }
        trace.push(TracePoint { pos: p, speed, arc_s });
    }

    trace
}

fn emit_crossed_ribbons(
    grid: &VolumeGrid3D,
    trace: &[TracePoint],
    half_w: f32,
    speed_inv: f32,
    line_phase: f32,
    color_by_speed: bool,
    out: &mut Vec<StreamlineVertexGpu>,
) {
    let n = trace.len();
    if n < 3 {
        return;
    }

    let mut t_prev = normalize_or_fallback(trace[1].pos - trace[0].pos, Vec3::X);
    let up = if t_prev.y.abs() < 0.9 { Vec3::Y } else { Vec3::Z };
    let mut b1 = normalize_or_fallback(t_prev.cross(up), Vec3::Z);
    let mut b2 = normalize_or_fallback(t_prev.cross(b1), Vec3::Y);

    let sample_scalar = |pt: &TracePoint| -> f32 {
        if color_by_speed {
            pt.speed
        } else {
            grid.sample_scalar_trilinear(pt.pos.to_array())
        }
    };

    let mut prev_s = sample_scalar(&trace[0]);
    let mut prev_sn = (trace[0].speed * speed_inv).clamp(0.0, 1.0);
    let mut prev_b1 = b1;
    let mut prev_b2 = b2;

    for i in 1..n {
        let tangent = if i + 1 < n {
            normalize_or_fallback(trace[i + 1].pos - trace[i - 1].pos, t_prev)
        } else {
            normalize_or_fallback(trace[i].pos - trace[i - 1].pos, t_prev)
        };

        // Parallel-transport b1 onto the plane orthogonal to the updated tangent.
        let b1_proj = b1 - tangent * b1.dot(tangent);
        b1 = if b1_proj.length_squared() > 1e-8 {
            b1_proj.normalize()
        } else {
            let alt = if tangent.y.abs() < 0.9 { Vec3::Y } else { Vec3::Z };
            normalize_or_fallback(tangent.cross(alt), Vec3::Z)
        };
        b2 = normalize_or_fallback(tangent.cross(b1), prev_b2);
        t_prev = tangent;

        let curr_s = sample_scalar(&trace[i]);
        let curr_sn = (trace[i].speed * speed_inv).clamp(0.0, 1.0);
        let p0 = trace[i - 1].pos;
        let p1 = trace[i].pos;
        let s0 = trace[i - 1].arc_s;
        let s1 = trace[i].arc_s;

        // Ribbon A (width along b1, normal along b2) and Ribbon B (width along b2, normal along b1).
        emit_ribbon_quad(
            p0, prev_b1, prev_b2, prev_s, s0, prev_sn,
            p1, b1, b2, curr_s, s1, curr_sn,
            half_w, line_phase, out,
        );
        emit_ribbon_quad(
            p0, prev_b2, prev_b1, prev_s, s0, prev_sn,
            p1, b2, b1, curr_s, s1, curr_sn,
            half_w, line_phase, out,
        );

        prev_b1 = b1;
        prev_b2 = b2;
        prev_s = curr_s;
        prev_sn = curr_sn;
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_ribbon_quad(
    p0: Vec3,
    w0: Vec3,
    n0: Vec3,
    sc0: f32,
    arc0: f32,
    sn0: f32,
    p1: Vec3,
    w1: Vec3,
    n1: Vec3,
    sc1: f32,
    arc1: f32,
    sn1: f32,
    half_w: f32,
    line_phase: f32,
    out: &mut Vec<StreamlineVertexGpu>,
) {
    let a = StreamlineVertexGpu {
        pos: (p0 - w0 * half_w).to_array(),
        normal: n0.to_array(),
        scalar: sc0,
        arc_s: arc0,
        speed_norm: sn0,
        line_phase,
    };
    let b = StreamlineVertexGpu {
        pos: (p0 + w0 * half_w).to_array(),
        normal: n0.to_array(),
        scalar: sc0,
        arc_s: arc0,
        speed_norm: sn0,
        line_phase,
    };
    let c = StreamlineVertexGpu {
        pos: (p1 + w1 * half_w).to_array(),
        normal: n1.to_array(),
        scalar: sc1,
        arc_s: arc1,
        speed_norm: sn1,
        line_phase,
    };
    let d = StreamlineVertexGpu {
        pos: (p1 - w1 * half_w).to_array(),
        normal: n1.to_array(),
        scalar: sc1,
        arc_s: arc1,
        speed_norm: sn1,
        line_phase,
    };

    out.push(a);
    out.push(b);
    out.push(c);
    out.push(a);
    out.push(c);
    out.push(d);
}

fn estimate_mean_speed(grid: &VolumeGrid3D) -> f32 {
    if grid.velocities.is_empty() {
        return 1.0;
    }
    let mut sum = 0.0_f64;
    let mut count = 0usize;
    for &v in &grid.velocities {
        let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if len.is_finite() {
            sum += f64::from(len);
            count += 1;
        }
    }
    if count == 0 {
        1.0
    } else {
        (sum / count as f64).max(1e-3) as f32
    }
}

fn clip_segment_to_grid(grid: &VolumeGrid3D, p0: Vec3, p1: Vec3) -> Option<Vec3> {
    let dir = p1 - p0;
    let mut t_max = 1.0_f32;
    for axis in 0..3 {
        let d = dir[axis];
        if d > 1e-12 {
            t_max = t_max.min((grid.max_rel[axis] - p0[axis]) / d);
        } else if d < -1e-12 {
            t_max = t_max.min((grid.min_rel[axis] - p0[axis]) / d);
        }
    }
    if t_max >= 0.0 && t_max <= 1.0 {
        Some(p0 + dir * t_max)
    } else {
        None
    }
}

fn clamp_inside_grid(grid: &VolumeGrid3D, p: [f32; 3]) -> [f32; 3] {
    let span = grid.span();
    let eps = [0.01 * span[0], 0.01 * span[1], 0.01 * span[2]];
    [
        p[0].clamp(grid.min_rel[0] + eps[0], grid.max_rel[0] - eps[0]),
        p[1].clamp(grid.min_rel[1] + eps[1], grid.max_rel[1] - eps[1]),
        p[2].clamp(grid.min_rel[2] + eps[2], grid.max_rel[2] - eps[2]),
    ]
}

fn stride_pick_positions(items: &[[f32; 3]], count: usize) -> Vec<[f32; 3]> {
    if items.is_empty() || count == 0 {
        return Vec::new();
    }
    if items.len() <= count {
        return items.to_vec();
    }
    let denom = count.saturating_sub(1).max(1) as f32;
    let max_idx = (items.len() - 1) as f32;
    (0..count)
        .map(|i| items[((i as f32 / denom) * max_idx).round() as usize])
        .collect()
}

#[inline]
fn normalize_or_fallback(v: Vec3, fallback: Vec3) -> Vec3 {
    let len2 = v.length_squared();
    if len2 > 1e-16 && v.is_finite() {
        v / len2.sqrt()
    } else {
        fallback
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;

    #[test]
    fn uniform_x_flow_generates_straight_ribbons_with_monotonic_arc_s() {
        let grid = VolumeGrid3D::from_fn(
            [12, 12, 12],
            [-0.5, -0.5, -0.5],
            [0.5, 0.5, 0.5],
            |p| 300.0 + 100.0 * p[0],
            |_| [10.0, 0.0, 0.0],
        );
        let surf = build_demo_turbine_blade();
        let cfg = StreamlineState {
            enabled: true,
            seed_mode: StreamlineSeedMode::InletRake,
            n_lines: 4,
            max_steps: 100,
            ribbon_width_factor: 1.0,
            animate_pulses: true,
            pulse_speed: 1.0,
            color_by_speed: false,
        };

        let verts = build_streamline_ribbons(
            &grid,
            &surf,
            &cfg,
            None,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            DVec3::ZERO,
        );
        assert!(!verts.is_empty());
        assert_eq!(verts.len() % 12, 0);

        let mut min_x = f32::INFINITY;
        let mut max_x = f32::NEG_INFINITY;
        for v in &verts {
            min_x = min_x.min(v.pos[0]);
            max_x = max_x.max(v.pos[0]);
            let n_len = Vec3::from(v.normal).length();
            assert!((n_len - 1.0).abs() < 1e-3, "non-unit normal: {}", v.normal[0]);
            assert!((v.speed_norm - 1.0).abs() < 1e-3);
        }
        assert!(max_x - min_x > 0.85, "expected ribbons spanning +X, got [{min_x}, {max_x}]");

        // Verify monotonic arc_s along each crossed-ribbon segment belonging to the same line phase.
        let mut prev_phase = verts[0].line_phase;
        let mut prev_arc = -1.0_f32;
        for seg in verts.chunks_exact(12) {
            let phase = seg[0].line_phase;
            let arc0 = seg[0].arc_s;
            let arc1 = seg[2].arc_s;
            if (phase - prev_phase).abs() > 1e-6 {
                prev_phase = phase;
                prev_arc = -1.0;
            }
            assert!(arc0 >= prev_arc - 1e-6);
            assert!(arc1 > arc0);
            prev_arc = arc1;
        }

        let mut disabled = cfg;
        disabled.enabled = false;
        assert!(build_streamline_ribbons(
            &grid,
            &surf,
            &disabled,
            None,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            DVec3::ZERO,
        )
        .is_empty());
    }
}
