//! Zero-copy-validated binary readers for `CFDGEO01` and `CFDMSH02` matching
//! `backend/ipc/binary_buffers.py` byte-for-byte, plus topological crease/open-boundary
//! edge extraction and a smooth procedural turbine blade fallback mesh.

use std::collections::HashMap;
use std::f64::consts::TAU;

use glam::{DVec3, Vec3};
use thiserror::Error;

pub const MAGIC_CFDGEO01: [u8; 8] = *b"CFDGEO01";
pub const MAGIC_CFDMSH02: [u8; 8] = *b"CFDMSH02";
pub const HEADER_SIZE: usize = 32;

#[derive(Debug, Error)]
pub enum BufferError {
    #[error("buffer too short: need at least {expected} bytes, got {actual}")]
    Truncated { expected: usize, actual: usize },
    #[error("invalid magic bytes: expected {expected:?}, got {actual:?}")]
    InvalidMagic { expected: [u8; 8], actual: [u8; 8] },
    #[error("unsupported buffer version {0}")]
    UnsupportedVersion(u32),
    #[error("integer overflow while computing buffer layout")]
    LayoutOverflow,
    #[error("invalid UTF-8 in embedded JSON: {0}")]
    InvalidUtf8(#[from] std::str::Utf8Error),
    #[error("invalid embedded JSON payload: {0}")]
    InvalidJson(#[from] serde_json::Error),
}

#[derive(Debug, Clone)]
pub struct CfdGeo01Owned {
    pub version: u32,
    pub vertices_f64: Vec<[f64; 3]>,
    pub normals_f32: Vec<[f32; 3]>,
    pub triangles: Vec<[u32; 3]>,
    pub face_group_id: Vec<u32>,
    pub audit_json: serde_json::Value,
}

#[derive(Debug, Clone)]
pub struct CfdMsh02Owned {
    pub version: u32,
    pub n_cells: usize,
    pub skewness: Vec<f32>,
    pub non_orthogonality: Vec<f32>,
    pub aspect_ratio: Vec<f32>,
    pub volume: Vec<f32>,
    pub wsrd_weights: Vec<f32>,
    pub amips_energy: Vec<f32>,
    pub folded_faces: Vec<u32>,
    pub summary_json: serde_json::Value,
}

#[repr(u32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeKind {
    Crease = 0,
    Boundary = 1,
}

#[derive(Debug, Clone, Copy)]
pub struct EdgeSegment {
    pub p0: [f64; 3],
    pub p1: [f64; 3],
    pub kind: EdgeKind,
}

#[derive(Debug, Clone)]
pub struct SurfaceRenderData {
    pub name: String,
    pub positions_f64: Vec<[f64; 3]>,
    pub normals_f32: Vec<[f32; 3]>,
    pub indices: Vec<u32>,
    pub tri_group_id: Vec<u32>,
    pub tri_cell_id: Vec<u32>,
    pub edges: Vec<EdgeSegment>,
    pub patch_names: Vec<String>,
    pub aabb_min: [f64; 3],
    pub aabb_max: [f64; 3],
    pub open_edge_count: usize,
    pub crease_edge_count: usize,
    pub audit_json: serde_json::Value,
}

impl SurfaceRenderData {
    pub fn from_cfdgeo01(
        name: impl Into<String>,
        geo: CfdGeo01Owned,
        patch_names: Vec<String>,
    ) -> Self {
        let mut indices = Vec::with_capacity(geo.triangles.len() * 3);
        for t in &geo.triangles {
            indices.extend_from_slice(t);
        }
        let tri_cell_id = vec![0u32; geo.triangles.len()];
        let (aabb_min, aabb_max) = compute_aabb(&geo.vertices_f64);
        let diag = (DVec3::from(aabb_max) - DVec3::from(aabb_min)).length().max(1e-6);
        let edges = extract_crease_and_boundary_edges(
            &geo.vertices_f64,
            &geo.triangles,
            28.0,
            (diag * 1e-5).max(1e-9),
        );
        let open_edge_count = edges.iter().filter(|e| e.kind == EdgeKind::Boundary).count();
        let crease_edge_count = edges.len().saturating_sub(open_edge_count);

        let max_group = geo.face_group_id.iter().copied().max().unwrap_or(0) as usize;
        let resolved_names = if patch_names.len() > max_group {
            patch_names
        } else {
            let mut names = patch_names;
            while names.len() <= max_group {
                names.push(format!("Patch_{:02}", names.len()));
            }
            names
        };

        Self {
            name: name.into(),
            positions_f64: geo.vertices_f64,
            normals_f32: geo.normals_f32,
            indices,
            tri_group_id: geo.face_group_id,
            tri_cell_id,
            edges,
            patch_names: resolved_names,
            aabb_min,
            aabb_max,
            open_edge_count,
            crease_edge_count,
            audit_json: geo.audit_json,
        }
    }

    pub fn triangle_count(&self) -> usize {
        self.indices.len() / 3
    }

    pub fn vertex_count(&self) -> usize {
        self.positions_f64.len()
    }
}

pub fn compute_aabb(pts: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    if pts.is_empty() {
        return ([0.0; 3], [0.0; 3]);
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for p in pts {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    (min, max)
}

fn read_u32_le(buf: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes(buf[offset..offset + 4].try_into().unwrap())
}

fn read_f32_le(buf: &[u8], offset: usize) -> f32 {
    f32::from_le_bytes(buf[offset..offset + 4].try_into().unwrap())
}

fn read_f64_le(buf: &[u8], offset: usize) -> f64 {
    f64::from_le_bytes(buf[offset..offset + 8].try_into().unwrap())
}

/// Parses a Paket 1 (`CFDGEO01`) flat binary buffer produced by `backend/ipc/binary_buffers.py`.
pub fn parse_cfdgeo01(buf: &[u8]) -> Result<CfdGeo01Owned, BufferError> {
    if buf.len() < HEADER_SIZE {
        return Err(BufferError::Truncated {
            expected: HEADER_SIZE,
            actual: buf.len(),
        });
    }
    let magic: [u8; 8] = buf[0..8].try_into().unwrap();
    if magic != MAGIC_CFDGEO01 {
        return Err(BufferError::InvalidMagic {
            expected: MAGIC_CFDGEO01,
            actual: magic,
        });
    }
    let version = read_u32_le(buf, 8);
    if version != 1 {
        return Err(BufferError::UnsupportedVersion(version));
    }
    let n_v = read_u32_le(buf, 12) as usize;
    let n_t = read_u32_le(buf, 16) as usize;
    let audit_len = read_u32_le(buf, 20) as usize;

    let v_bytes = n_v.checked_mul(24).ok_or(BufferError::LayoutOverflow)?;
    let n_bytes = n_v.checked_mul(12).ok_or(BufferError::LayoutOverflow)?;
    let t_bytes = n_t.checked_mul(12).ok_or(BufferError::LayoutOverflow)?;
    let fg_bytes = n_t.checked_mul(4).ok_or(BufferError::LayoutOverflow)?;

    let total = HEADER_SIZE
        .checked_add(v_bytes)
        .and_then(|x| x.checked_add(n_bytes))
        .and_then(|x| x.checked_add(t_bytes))
        .and_then(|x| x.checked_add(fg_bytes))
        .and_then(|x| x.checked_add(audit_len))
        .ok_or(BufferError::LayoutOverflow)?;

    if buf.len() < total {
        return Err(BufferError::Truncated {
            expected: total,
            actual: buf.len(),
        });
    }

    let mut off = HEADER_SIZE;
    let mut vertices_f64 = Vec::with_capacity(n_v);
    for _ in 0..n_v {
        vertices_f64.push([
            read_f64_le(buf, off),
            read_f64_le(buf, off + 8),
            read_f64_le(buf, off + 16),
        ]);
        off += 24;
    }

    let mut normals_f32 = Vec::with_capacity(n_v);
    for _ in 0..n_v {
        normals_f32.push([
            read_f32_le(buf, off),
            read_f32_le(buf, off + 4),
            read_f32_le(buf, off + 8),
        ]);
        off += 12;
    }

    let mut triangles = Vec::with_capacity(n_t);
    for _ in 0..n_t {
        triangles.push([
            read_u32_le(buf, off),
            read_u32_le(buf, off + 4),
            read_u32_le(buf, off + 8),
        ]);
        off += 12;
    }

    let mut face_group_id = Vec::with_capacity(n_t);
    for _ in 0..n_t {
        face_group_id.push(read_u32_le(buf, off));
        off += 4;
    }

    let audit_json = if audit_len > 0 {
        let s = std::str::from_utf8(&buf[off..off + audit_len])?;
        serde_json::from_str(s)?
    } else {
        serde_json::json!({})
    };

    Ok(CfdGeo01Owned {
        version,
        vertices_f64,
        normals_f32,
        triangles,
        face_group_id,
        audit_json,
    })
}

/// Packs a `CFDGEO01` buffer matching `backend/ipc/binary_buffers.py` (used in tests).
pub fn pack_cfdgeo01(
    vertices: &[[f64; 3]],
    normals: &[[f32; 3]],
    triangles: &[[u32; 3]],
    face_group_id: &[u32],
    audit_json: &serde_json::Value,
) -> Vec<u8> {
    let audit_bytes = serde_json::to_vec(audit_json).unwrap_or_default();
    let total = HEADER_SIZE
        + vertices.len() * 24
        + normals.len() * 12
        + triangles.len() * 12
        + face_group_id.len() * 4
        + audit_bytes.len();
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(&MAGIC_CFDGEO01);
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(vertices.len() as u32).to_le_bytes());
    out.extend_from_slice(&(triangles.len() as u32).to_le_bytes());
    out.extend_from_slice(&(audit_bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(&[0u8; 8]);
    for v in vertices {
        for c in v {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
    for n in normals {
        for c in n {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
    for t in triangles {
        for idx in t {
            out.extend_from_slice(&idx.to_le_bytes());
        }
    }
    for fg in face_group_id {
        out.extend_from_slice(&fg.to_le_bytes());
    }
    out.extend_from_slice(&audit_bytes);
    out
}

/// Parses a Paket 2 (`CFDMSH02`) mesh quality buffer produced by `backend/ipc/binary_buffers.py`.
pub fn parse_cfdmsh02(buf: &[u8]) -> Result<CfdMsh02Owned, BufferError> {
    if buf.len() < HEADER_SIZE {
        return Err(BufferError::Truncated {
            expected: HEADER_SIZE,
            actual: buf.len(),
        });
    }
    let magic: [u8; 8] = buf[0..8].try_into().unwrap();
    if magic != MAGIC_CFDMSH02 {
        return Err(BufferError::InvalidMagic {
            expected: MAGIC_CFDMSH02,
            actual: magic,
        });
    }
    let version = read_u32_le(buf, 8);
    if version != 1 {
        return Err(BufferError::UnsupportedVersion(version));
    }
    let n_cells = read_u32_le(buf, 12) as usize;
    let n_folded = read_u32_le(buf, 16) as usize;
    let sum_len = read_u32_le(buf, 20) as usize;

    let field_bytes = n_cells.checked_mul(4).ok_or(BufferError::LayoutOverflow)?;
    let six_fields = field_bytes.checked_mul(6).ok_or(BufferError::LayoutOverflow)?;
    let folded_bytes = n_folded.checked_mul(4).ok_or(BufferError::LayoutOverflow)?;
    let total = HEADER_SIZE
        .checked_add(six_fields)
        .and_then(|x| x.checked_add(folded_bytes))
        .and_then(|x| x.checked_add(sum_len))
        .ok_or(BufferError::LayoutOverflow)?;

    if buf.len() < total {
        return Err(BufferError::Truncated {
            expected: total,
            actual: buf.len(),
        });
    }

    let mut off = HEADER_SIZE;
    let mut read_f32_vec = |count: usize| -> Vec<f32> {
        let mut v = Vec::with_capacity(count);
        for _ in 0..count {
            v.push(read_f32_le(buf, off));
            off += 4;
        }
        v
    };

    let skewness = read_f32_vec(n_cells);
    let non_orthogonality = read_f32_vec(n_cells);
    let aspect_ratio = read_f32_vec(n_cells);
    let volume = read_f32_vec(n_cells);
    let wsrd_weights = read_f32_vec(n_cells);
    let amips_energy = read_f32_vec(n_cells);

    let mut folded_faces = Vec::with_capacity(n_folded);
    for _ in 0..n_folded {
        folded_faces.push(read_u32_le(buf, off));
        off += 4;
    }

    let summary_json = if sum_len > 0 {
        let s = std::str::from_utf8(&buf[off..off + sum_len])?;
        serde_json::from_str(s)?
    } else {
        serde_json::json!({})
    };

    Ok(CfdMsh02Owned {
        version,
        n_cells,
        skewness,
        non_orthogonality,
        aspect_ratio,
        volume,
        wsrd_weights,
        amips_energy,
        folded_faces,
        summary_json,
    })
}

/// Packs a `CFDMSH02` buffer matching `backend/ipc/binary_buffers.py` (used in tests).
#[allow(clippy::too_many_arguments)]
pub fn pack_cfdmsh02(
    skewness: &[f32],
    non_orthogonality: &[f32],
    aspect_ratio: &[f32],
    volume: &[f32],
    wsrd_weights: &[f32],
    amips_energy: &[f32],
    folded_faces: &[u32],
    summary_json: &serde_json::Value,
) -> Vec<u8> {
    let sum_bytes = serde_json::to_vec(summary_json).unwrap_or_default();
    let n_cells = skewness.len();
    let mut out = Vec::with_capacity(
        HEADER_SIZE + n_cells * 24 + folded_faces.len() * 4 + sum_bytes.len(),
    );
    out.extend_from_slice(&MAGIC_CFDMSH02);
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&(n_cells as u32).to_le_bytes());
    out.extend_from_slice(&(folded_faces.len() as u32).to_le_bytes());
    out.extend_from_slice(&(sum_bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(&[0u8; 8]);
    for slice in [
        skewness,
        non_orthogonality,
        aspect_ratio,
        volume,
        wsrd_weights,
        amips_energy,
    ] {
        for v in slice {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    for f in folded_faces {
        out.extend_from_slice(&f.to_le_bytes());
    }
    out.extend_from_slice(&sum_bytes);
    out
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct QuantPos(i64, i64, i64);

impl QuantPos {
    fn from_dvec3(p: DVec3, inv_eps: f64) -> Self {
        Self(
            (p.x * inv_eps).round() as i64,
            (p.y * inv_eps).round() as i64,
            (p.z * inv_eps).round() as i64,
        )
    }
}

/// Extracts topological sharp B-Rep crease edges and open (non-watertight) boundary edges.
pub fn extract_crease_and_boundary_edges(
    vertices: &[[f64; 3]],
    triangles: &[[u32; 3]],
    crease_angle_deg: f64,
    quantize_eps: f64,
) -> Vec<EdgeSegment> {
    if vertices.is_empty() || triangles.is_empty() {
        return Vec::new();
    }
    let inv_eps = 1.0 / quantize_eps.max(1e-9);
    let cos_threshold = crease_angle_deg.to_radians().cos();

    struct Bucket {
        p0: [f64; 3],
        p1: [f64; 3],
        normals: Vec<DVec3>,
    }

    let mut map: HashMap<(QuantPos, QuantPos), Bucket> = HashMap::with_capacity(triangles.len() * 2);

    for tri in triangles {
        let (i0, i1, i2) = (tri[0] as usize, tri[1] as usize, tri[2] as usize);
        if i0 >= vertices.len() || i1 >= vertices.len() || i2 >= vertices.len() {
            continue;
        }
        let v0 = DVec3::from(vertices[i0]);
        let v1 = DVec3::from(vertices[i1]);
        let v2 = DVec3::from(vertices[i2]);
        let n_raw = (v1 - v0).cross(v2 - v0);
        let len_sq = n_raw.length_squared();
        if len_sq < 1e-24 {
            continue;
        }
        let n = n_raw / len_sq.sqrt();

        for (a, b) in [(v0, v1), (v1, v2), (v2, v0)] {
            let qa = QuantPos::from_dvec3(a, inv_eps);
            let qb = QuantPos::from_dvec3(b, inv_eps);
            if qa == qb {
                continue;
            }
            let key = if qa < qb { (qa, qb) } else { (qb, qa) };
            let entry = map.entry(key).or_insert_with(|| Bucket {
                p0: a.to_array(),
                p1: b.to_array(),
                normals: Vec::with_capacity(2),
            });
            entry.normals.push(n);
        }
    }

    let mut out = Vec::new();
    for bucket in map.into_values() {
        if bucket.normals.len() == 1 {
            out.push(EdgeSegment {
                p0: bucket.p0,
                p1: bucket.p1,
                kind: EdgeKind::Boundary,
            });
        } else {
            let mut is_crease = false;
            'pairs: for i in 0..bucket.normals.len() {
                for j in (i + 1)..bucket.normals.len() {
                    if bucket.normals[i].dot(bucket.normals[j]) < cos_threshold {
                        is_crease = true;
                        break 'pairs;
                    }
                }
            }
            if is_crease {
                out.push(EdgeSegment {
                    p0: bucket.p0,
                    p1: bucket.p1,
                    kind: EdgeKind::Crease,
                });
            }
        }
    }
    out
}

/// Smooth, watertight procedural gas-turbine airfoil blade with 4 distinct patches.
/// Uses strictly non-overlapping chordwise quad-strip end-caps (zero coplanar Z-fighting)
/// and split flat-cap vertices so 90-degree edges stay razor sharp.
pub fn build_demo_turbine_blade() -> SurfaceRenderData {
    let n_span = 32usize;
    let n_half = 24usize; // 24 segments per side -> 48 profile vertices around closed airfoil
    let n_prof = n_half * 2;
    let span = 0.14_f64; // 140 mm blade height

    // Closed NACA-style cambered airfoil helper: returns (x, y, z) on ring `is`, index `ip`.
    let airfoil_pt = |is: usize, ip: usize| -> [f64; 3] {
        let s = is as f64 / n_span as f64;
        let y = (s - 0.5) * span;
        let chord = 0.062 - 0.010 * s;
        let twist = (-12.0 + 26.0 * s).to_radians();
        let (ct, st) = (twist.cos(), twist.sin());

        let theta = TAU * (ip as f64) / (n_prof as f64);
        let xc = 0.5 * (1.0 - theta.cos()); // 0 at LE (ip=0), 1 at TE (ip=n_half)
        let camber = 0.10 * (4.0 * xc * (1.0 - xc));
        // Exact closed trailing-edge NACA thickness (-0.1036 * xc^4 -> 0 at xc=1)
        let thick = (0.14
            * (0.2969 * xc.sqrt() - 0.1260 * xc - 0.3516 * xc * xc
                + 0.2843 * xc.powi(3)
                - 0.1036 * xc.powi(4)))
        .max(0.0);
        let side = if ip == 0 || ip == n_half {
            0.0
        } else if ip < n_half {
            1.0
        } else {
            -1.0
        };
        let lx = (xc - 0.38) * chord;
        let lz = (camber + side * thick) * chord;
        let x = lx * ct - lz * st;
        let z = lx * st + lz * ct;
        [x, y, z]
    };

    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut normals_f32: Vec<[f32; 3]> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut face_groups: Vec<u32> = Vec::new();

    // 1. Airfoil skin vertices + smooth area-weighted normals
    for is in 0..=n_span {
        for ip in 0..n_prof {
            positions.push(airfoil_pt(is, ip));
        }
    }
    let skin_v_count = positions.len();
    let mut skin_normals = vec![Vec3::ZERO; skin_v_count];

    for is in 0..n_span {
        for ip in 0..n_prof {
            let ip_next = (ip + 1) % n_prof;
            let a = (is * n_prof + ip) as u32;
            let b = (is * n_prof + ip_next) as u32;
            let c = ((is + 1) * n_prof + ip_next) as u32;
            let d = ((is + 1) * n_prof + ip) as u32;

            let group = if ip < 3 || ip >= n_prof - 3 {
                1 // Leading_Edge_Inlet
            } else if (n_half - 2..=n_half + 1).contains(&ip) {
                2 // Trailing_Edge_Outlet
            } else {
                0 // Blade_Wall
            };

            for tri in [[a, b, c], [a, c, d]] {
                let p0 = DVec3::from(positions[tri[0] as usize]);
                let p1 = DVec3::from(positions[tri[1] as usize]);
                let p2 = DVec3::from(positions[tri[2] as usize]);
                let n = (p1 - p0).cross(p2 - p0).as_vec3();
                if n.length_squared() > 1e-18 {
                    skin_normals[tri[0] as usize] += n;
                    skin_normals[tri[1] as usize] += n;
                    skin_normals[tri[2] as usize] += n;
                    triangles.push(tri);
                    face_groups.push(group);
                }
            }
        }
    }
    for n in skin_normals {
        normals_f32.push(n.normalize_or(Vec3::X).to_array());
    }

    // 2. Strictly non-overlapping chordwise quad-strip caps (split vertices for crisp flat normals!)
    let mut add_airfoil_cap = |is: usize, flip_down: bool, group: u32| {
        let base = positions.len() as u32;
        let flat_n = if flip_down { [0.0, -1.0, 0.0] } else { [0.0, 1.0, 0.0] };
        for ip in 0..n_prof {
            positions.push(airfoil_pt(is, ip));
            normals_f32.push(flat_n);
        }
        // Leading-edge triangle: (0, 1, n_prof - 1)
        let le_tri = if flip_down {
            [base, base + (n_prof - 1) as u32, base + 1]
        } else {
            [base, base + 1, base + (n_prof - 1) as u32]
        };
        triangles.push(le_tri);
        face_groups.push(group);

        // Interior chordwise quads bridging upper `ip` to matching lower `n_prof - ip`
        for ip in 1..(n_half - 1) {
            let u0 = base + ip as u32;
            let u1 = base + (ip + 1) as u32;
            let l0 = base + (n_prof - ip) as u32;
            let l1 = base + (n_prof - ip - 1) as u32;
            if flip_down {
                triangles.push([u0, l0, l1]);
                triangles.push([u0, l1, u1]);
            } else {
                triangles.push([u0, u1, l1]);
                triangles.push([u0, l1, l0]);
            }
            face_groups.push(group);
            face_groups.push(group);
        }

        // Trailing-edge triangle: (n_half - 1, n_half, n_half + 1)
        let te_tri = if flip_down {
            [base + (n_half - 1) as u32, base + (n_half + 1) as u32, base + n_half as u32]
        } else {
            [base + (n_half - 1) as u32, base + n_half as u32, base + (n_half + 1) as u32]
        };
        triangles.push(te_tri);
        face_groups.push(group);
    };

    add_airfoil_cap(0, true, 3); // Bottom Root_Dovetail cap
    add_airfoil_cap(n_span, false, 0); // Top Blade_Wall tip cap

    let geo = CfdGeo01Owned {
        version: 1,
        vertices_f64: positions,
        normals_f32,
        triangles,
        face_group_id: face_groups,
        audit_json: serde_json::json!({
            "is_watertight": true,
            "open_edges": 0,
            "non_manifold_edges": 0,
            "source": "Procedural Demo Turbine Blade"
        }),
    };

    SurfaceRenderData::from_cfdgeo01(
        "Turbine_Blade_Rev1 (Demo)",
        geo,
        vec![
            "Blade_Wall".into(),
            "Leading_Edge_Inlet".into(),
            "Trailing_Edge_Outlet".into(),
            "Root_Dovetail".into(),
        ],
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cfdgeo01_roundtrip_and_bounds_checks() {
        let verts = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let norms = vec![[0.0, 0.0, 1.0]; 3];
        let tris = vec![[0, 1, 2]];
        let fg = vec![7u32];
        let audit = serde_json::json!({"is_watertight": false, "open_edges": 3});

        let raw = pack_cfdgeo01(&verts, &norms, &tris, &fg, &audit);
        let parsed = parse_cfdgeo01(&raw).expect("valid CFDGEO01");
        assert_eq!(parsed.vertices_f64, verts);
        assert_eq!(parsed.normals_f32, norms);
        assert_eq!(parsed.triangles, tris);
        assert_eq!(parsed.face_group_id, fg);
        assert_eq!(parsed.audit_json["open_edges"], 3);

        // Truncated buffer rejected
        assert!(matches!(
            parse_cfdgeo01(&raw[..raw.len() - 1]),
            Err(BufferError::Truncated { .. })
        ));
        // Bad magic rejected
        let mut bad = raw.clone();
        bad[0] = b'X';
        assert!(matches!(
            parse_cfdgeo01(&bad),
            Err(BufferError::InvalidMagic { .. })
        ));
    }

    #[test]
    fn cfdmsh02_roundtrip_and_bounds_checks() {
        let skew = vec![0.1f32, 0.45, 3.8];
        let non_ortho = vec![5.0f32, 22.0, 68.5];
        let ar = vec![1.2f32, 4.0, 15.0];
        let vol = vec![1e-6f32, 2e-6, 5e-7];
        let wsrd = vec![1.0f32, 0.9, 0.8];
        let amips = vec![3.0f32, 3.2, 5.1];
        let folded = vec![12u32, 99];
        let summary = serde_json::json!({"n_cells": 3, "max_skewness": 3.8});

        let raw = pack_cfdmsh02(
            &skew, &non_ortho, &ar, &vol, &wsrd, &amips, &folded, &summary,
        );
        let parsed = parse_cfdmsh02(&raw).expect("valid CFDMSH02");
        assert_eq!(parsed.n_cells, 3);
        assert_eq!(parsed.skewness, skew);
        assert_eq!(parsed.non_orthogonality, non_ortho);
        assert_eq!(parsed.folded_faces, folded);
        assert_eq!(parsed.summary_json["n_cells"], 3);

        assert!(matches!(
            parse_cfdmsh02(&raw[..16]),
            Err(BufferError::Truncated { .. })
        ));
    }

    #[test]
    fn crease_and_boundary_edge_extraction() {
        // Watertight unit cube: 12 sharp 90-deg crease edges, 0 open boundary edges.
        let v = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let t = vec![
            [0, 2, 1], [0, 3, 2], // -Z
            [4, 5, 6], [4, 6, 7], // +Z
            [0, 1, 5], [0, 5, 4], // -Y
            [2, 3, 7], [2, 7, 6], // +Y
            [0, 4, 7], [0, 7, 3], // -X
            [1, 2, 6], [1, 6, 5], // +X
        ];
        let edges = extract_crease_and_boundary_edges(&v, &t, 28.0, 1e-5);
        let creases = edges.iter().filter(|e| e.kind == EdgeKind::Crease).count();
        let bounds = edges.iter().filter(|e| e.kind == EdgeKind::Boundary).count();
        assert_eq!(creases, 12);
        assert_eq!(bounds, 0);

        // Single open quad (2 triangles): 0 creases, 4 open boundary edges.
        let q_edges = extract_crease_and_boundary_edges(&v[..4], &[[0, 1, 2], [0, 2, 3]], 28.0, 1e-5);
        assert_eq!(
            q_edges.iter().filter(|e| e.kind == EdgeKind::Boundary).count(),
            4
        );
    }

    #[test]
    fn demo_blade_is_watertight_and_non_degenerate() {
        let blade = build_demo_turbine_blade();
        assert_eq!(blade.open_edge_count, 0, "demo blade must be strictly watertight");
        assert!(blade.triangle_count() > 2000);
        for tri in blade.indices.chunks_exact(3) {
            let p0 = DVec3::from(blade.positions_f64[tri[0] as usize]);
            let p1 = DVec3::from(blade.positions_f64[tri[1] as usize]);
            let p2 = DVec3::from(blade.positions_f64[tri[2] as usize]);
            let area2 = (p1 - p0).cross(p2 - p0).length();
            assert!(area2 > 1e-12, "degenerate triangle found in demo blade");
        }
        for n in &blade.normals_f32 {
            let len = Vec3::from(*n).length();
            assert!((len - 1.0).abs() < 1e-3, "non-unit normal: {len}");
        }
    }
}
