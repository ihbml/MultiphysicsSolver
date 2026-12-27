//! Watertight 6-tetrahedra Kuhn marching-tetrahedra isosurface extractor.
//!
//! Sharing the main cube diagonal `(0,0,0) -> (1,1,1)` guarantees matching face
//! diagonals between every pair of adjacent grid cubes (zero cracks).

use bytemuck::{Pod, Zeroable};
use glam::Vec3;

use crate::render::volume_grid::VolumeGrid3D;

/// GPU vertex format for extracted 3D isosurface triangles (32 bytes, tightly packed).
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct IsoVertexGpu {
    pub pos: [f32; 3],
    pub normal: [f32; 3],
    pub scalar: f32,
    pub layer_idx: u32,
}

// 8 cube corner offsets matching indices:
// 0:(0,0,0) 1:(1,0,0) 2:(1,1,0) 3:(0,1,0)
// 4:(0,0,1) 5:(1,0,1) 6:(1,1,1) 7:(0,1,1)
const CORNER_OFFSETS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];

// Six Kuhn simplexes sharing main diagonal 0 -> 6.
const KUHN_TETS: [[usize; 4]; 6] = [
    [0, 1, 2, 6],
    [0, 1, 5, 6],
    [0, 3, 2, 6],
    [0, 3, 7, 6],
    [0, 4, 5, 6],
    [0, 4, 7, 6],
];

/// Extracts a triangulated isosurface at `iso_value` from `grid`.
///
/// If `color_grid` is provided, each vertex's `scalar` attribute is trilinearly sampled
/// from `color_grid`; otherwise `iso_value` is written directly. Vertex normals point
/// down the scalar gradient (`-grad(f)`), which points outward for high-value cores
/// such as hot thermal plumes or Q-criterion vortex cores.
pub fn extract_isosurface(
    grid: &VolumeGrid3D,
    color_grid: Option<&VolumeGrid3D>,
    iso_value: f32,
    layer_idx: u32,
) -> Vec<IsoVertexGpu> {
    if !iso_value.is_finite()
        || grid.dims[0] < 2
        || grid.dims[1] < 2
        || grid.dims[2] < 2
        || iso_value < grid.min_val
        || iso_value > grid.max_val
    {
        return Vec::new();
    }

    let [nx, ny, nz] = grid.dims;
    let mut out = Vec::new();
    let mut corner_pos = [[0.0_f32; 3]; 8];
    let mut corner_val = [0.0_f32; 8];

    for z in 0..(nz - 1) {
        for y in 0..(ny - 1) {
            for x in 0..(nx - 1) {
                let mut n_above = 0usize;
                for c in 0..8 {
                    let [ox, oy, oz] = CORNER_OFFSETS[c];
                    let ix = x + ox;
                    let iy = y + oy;
                    let iz = z + oz;
                    corner_pos[c] = grid.node_pos(ix, iy, iz);
                    let v = grid.scalars[grid.idx(ix, iy, iz)];
                    corner_val[c] = v;
                    if v >= iso_value {
                        n_above += 1;
                    }
                }
                if n_above == 0 || n_above == 8 {
                    continue;
                }

                for tet in KUHN_TETS {
                    polygonize_tet(
                        grid,
                        color_grid,
                        iso_value,
                        layer_idx,
                        [
                            corner_pos[tet[0]],
                            corner_pos[tet[1]],
                            corner_pos[tet[2]],
                            corner_pos[tet[3]],
                        ],
                        [
                            corner_val[tet[0]],
                            corner_val[tet[1]],
                            corner_val[tet[2]],
                            corner_val[tet[3]],
                        ],
                        &mut out,
                    );
                }
            }
        }
    }

    out
}

#[allow(clippy::too_many_arguments)]
fn polygonize_tet(
    grid: &VolumeGrid3D,
    color_grid: Option<&VolumeGrid3D>,
    iso: f32,
    layer_idx: u32,
    pos: [[f32; 3]; 4],
    val: [f32; 4],
    out: &mut Vec<IsoVertexGpu>,
) {
    let mut inside = [0usize; 4];
    let mut outside = [0usize; 4];
    let mut n_in = 0usize;
    let mut n_out = 0usize;

    for i in 0..4 {
        if val[i] >= iso {
            inside[n_in] = i;
            n_in += 1;
        } else {
            outside[n_out] = i;
            n_out += 1;
        }
    }

    match n_in {
        1 => {
            let a = inside[0];
            let p0 = interp_edge(pos[a], pos[outside[0]], val[a], val[outside[0]], iso);
            let p1 = interp_edge(pos[a], pos[outside[1]], val[a], val[outside[1]], iso);
            let p2 = interp_edge(pos[a], pos[outside[2]], val[a], val[outside[2]], iso);
            emit_oriented_tri(grid, color_grid, iso, layer_idx, p0, p1, p2, out);
        }
        3 => {
            let a = outside[0];
            let p0 = interp_edge(pos[a], pos[inside[0]], val[a], val[inside[0]], iso);
            let p1 = interp_edge(pos[a], pos[inside[1]], val[a], val[inside[1]], iso);
            let p2 = interp_edge(pos[a], pos[inside[2]], val[a], val[inside[2]], iso);
            emit_oriented_tri(grid, color_grid, iso, layer_idx, p0, p1, p2, out);
        }
        2 => {
            let (i0, i1) = (inside[0], inside[1]);
            let (o0, o1) = (outside[0], outside[1]);
            // Cyclic quad ordering: (i0,o0) -> (i0,o1) -> (i1,o1) -> (i1,o0).
            let p00 = interp_edge(pos[i0], pos[o0], val[i0], val[o0], iso);
            let p01 = interp_edge(pos[i0], pos[o1], val[i0], val[o1], iso);
            let p11 = interp_edge(pos[i1], pos[o1], val[i1], val[o1], iso);
            let p10 = interp_edge(pos[i1], pos[o0], val[i1], val[o0], iso);
            emit_oriented_tri(grid, color_grid, iso, layer_idx, p00, p01, p11, out);
            emit_oriented_tri(grid, color_grid, iso, layer_idx, p00, p11, p10, out);
        }
        _ => {}
    }
}

#[inline]
fn interp_edge(p0: [f32; 3], p1: [f32; 3], v0: f32, v1: f32, iso: f32) -> [f32; 3] {
    let denom = v1 - v0;
    let t = if denom.abs() > 1e-12 {
        ((iso - v0) / denom).clamp(0.0, 1.0)
    } else {
        0.5
    };
    [
        p0[0] + t * (p1[0] - p0[0]),
        p0[1] + t * (p1[1] - p0[1]),
        p0[2] + t * (p1[2] - p0[2]),
    ]
}

#[allow(clippy::too_many_arguments)]
fn emit_oriented_tri(
    grid: &VolumeGrid3D,
    color_grid: Option<&VolumeGrid3D>,
    iso: f32,
    layer_idx: u32,
    p0: [f32; 3],
    p1: [f32; 3],
    p2: [f32; 3],
    out: &mut Vec<IsoVertexGpu>,
) {
    let v0 = Vec3::from(p0);
    let v1 = Vec3::from(p1);
    let v2 = Vec3::from(p2);
    let geo = (v1 - v0).cross(v2 - v0);
    let geo_len2 = geo.length_squared();
    let span = grid.span();
    let min_cell_h = (span[0] / (grid.dims[0].saturating_sub(1).max(1) as f32))
        .min(span[1] / (grid.dims[1].saturating_sub(1).max(1) as f32))
        .min(span[2] / (grid.dims[2].saturating_sub(1).max(1) as f32));
    let area2_eps = (min_cell_h * min_cell_h * 1.0e-6_f32).max(1.0e-30_f32);
    if geo_len2 < area2_eps {
        return;
    }
    let geo_n = geo / geo_len2.sqrt();

    let n0 = neg_grad_normal(grid, p0, geo_n);
    let n1 = neg_grad_normal(grid, p1, geo_n);
    let n2 = neg_grad_normal(grid, p2, geo_n);
    let n_avg = n0 + n1 + n2;

    let s0 = sample_iso_color(color_grid, p0, iso);
    let s1 = sample_iso_color(color_grid, p1, iso);
    let s2 = sample_iso_color(color_grid, p2, iso);

    let (va, vb, vc) = if geo.dot(n_avg) < 0.0 {
        (
            IsoVertexGpu { pos: p0, normal: n0.to_array(), scalar: s0, layer_idx },
            IsoVertexGpu { pos: p2, normal: n2.to_array(), scalar: s2, layer_idx },
            IsoVertexGpu { pos: p1, normal: n1.to_array(), scalar: s1, layer_idx },
        )
    } else {
        (
            IsoVertexGpu { pos: p0, normal: n0.to_array(), scalar: s0, layer_idx },
            IsoVertexGpu { pos: p1, normal: n1.to_array(), scalar: s1, layer_idx },
            IsoVertexGpu { pos: p2, normal: n2.to_array(), scalar: s2, layer_idx },
        )
    };
    out.push(va);
    out.push(vb);
    out.push(vc);
}

#[inline]
fn neg_grad_normal(grid: &VolumeGrid3D, p: [f32; 3], fallback: Vec3) -> Vec3 {
    let g = Vec3::from(grid.sample_gradient_central(p));
    let neg_g = -g;
    let len2 = neg_g.length_squared();
    if len2 > 1e-16 && neg_g.is_finite() {
        neg_g / len2.sqrt()
    } else if fallback.length_squared() > 1e-16 && fallback.is_finite() {
        fallback.normalize()
    } else {
        Vec3::Y
    }
}

#[inline]
fn sample_iso_color(color_grid: Option<&VolumeGrid3D>, p: [f32; 3], iso: f32) -> f32 {
    color_grid
        .map(|cg| cg.sample_scalar_trilinear(p))
        .unwrap_or(iso)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extracts_sphere_isosurface_with_unit_normals_and_consistent_winding() {
        let grid = VolumeGrid3D::from_fn(
            [16, 16, 16],
            [-1.0, -1.0, -1.0],
            [1.0, 1.0, 1.0],
            |p| p[0] * p[0] + p[1] * p[1] + p[2] * p[2],
            |_| [0.0, 0.0, 0.0],
        );
        let color_grid = VolumeGrid3D::from_fn(
            [8, 8, 8],
            [-1.0, -1.0, -1.0],
            [1.0, 1.0, 1.0],
            |p| 100.0 + 50.0 * p[0],
            |_| [0.0, 0.0, 0.0],
        );

        let verts = extract_isosurface(&grid, Some(&color_grid), 0.25, 2);
        assert!(!verts.is_empty());
        assert_eq!(verts.len() % 3, 0);

        for v in &verts {
            let p = Vec3::from(v.pos);
            let n = Vec3::from(v.normal);
            let r = p.length();
            assert!((0.44..=0.56).contains(&r), "unexpected radius {r} at {p:?}");
            assert!((n.length() - 1.0).abs() < 1e-3, "non-unit normal {n:?}");
            // For f = r^2, -grad(f) = -2p points toward origin.
            assert!(p.dot(n) < 0.0, "inconsistent normal orientation at {p:?}: {n:?}");
            assert_eq!(v.layer_idx, 2);
            let expected_s = 100.0 + 50.0 * v.pos[0];
            assert!((v.scalar - expected_s).abs() < 1e-3);
        }

        for tri in verts.chunks_exact(3) {
            let geo = (Vec3::from(tri[1].pos) - Vec3::from(tri[0].pos))
                .cross(Vec3::from(tri[2].pos) - Vec3::from(tri[0].pos));
            let n_avg = Vec3::from(tri[0].normal)
                + Vec3::from(tri[1].normal)
                + Vec3::from(tri[2].normal);
            assert!(geo.dot(n_avg) >= 0.0, "flipped triangle winding");
        }
    }
}
