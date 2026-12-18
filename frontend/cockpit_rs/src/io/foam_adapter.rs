//! Adapter bridging `foam_fast_io::FoamMesh` (arbitrary unstructured polyhedral N-gon faces)
//! and `ShmFieldRing` (`CFDFLD03`) directly into our GPU SoA surface buffers.

use foam_fast_io::shm_ring::ShmFieldRing;
use foam_fast_io::FoamMesh;
use glam::{DVec3, Vec3};

use crate::io::binary_buffers::{
    compute_aabb, extract_crease_and_boundary_edges, EdgeKind, SurfaceRenderData,
};

/// Extracts all boundary patches of an unstructured `FoamMesh` (arbitrary N-gon faces)
/// into our indexed SoA `SurfaceRenderData`, preserving exact `tri_cell_id` (owner cell)
/// and `tri_group_id` (boundary patch index) for flat per-cell scalar visualization.
pub fn foam_mesh_to_surface(name: impl Into<String>, mesh: &FoamMesh) -> SurfaceRenderData {
    let positions_f64 = mesh.points.clone();
    let mut normals_acc = vec![Vec3::ZERO; positions_f64.len()];
    let mut indices = Vec::new();
    let mut triangles = Vec::new();
    let mut tri_group_id = Vec::new();
    let mut tri_cell_id = Vec::new();
    let mut patch_names = Vec::with_capacity(mesh.boundaries.len());

    for (patch_idx, patch) in mesh.boundaries.iter().enumerate() {
        patch_names.push(patch.name.clone());
        let end_face = (patch.start_face + patch.n_faces).min(mesh.n_faces());
        for f in patch.start_face..end_face {
            let nodes = mesh.face_nodes_slice(f);
            if nodes.len() < 3 {
                continue;
            }
            let owner_cell = mesh.owner.get(f).copied().unwrap_or(0) as u32;
            let n0 = nodes[0];
            let p0 = DVec3::from(positions_f64[n0]);
            for k in 1..(nodes.len() - 1) {
                let n1 = nodes[k];
                let n2 = nodes[k + 1];
                let p1 = DVec3::from(positions_f64[n1]);
                let p2 = DVec3::from(positions_f64[n2]);
                let tri_n = (p1 - p0).cross(p2 - p0).as_vec3();
                normals_acc[n0] += tri_n;
                normals_acc[n1] += tri_n;
                normals_acc[n2] += tri_n;

                let t = [n0 as u32, n1 as u32, n2 as u32];
                indices.extend_from_slice(&t);
                triangles.push(t);
                tri_group_id.push(patch_idx as u32);
                tri_cell_id.push(owner_cell);
            }
        }
    }

    let normals_f32: Vec<[f32; 3]> = normals_acc
        .into_iter()
        .map(|n| n.normalize_or(Vec3::Y).to_array())
        .collect();
    let (aabb_min, aabb_max) = compute_aabb(&positions_f64);
    let diag = (DVec3::from(aabb_max) - DVec3::from(aabb_min)).length().max(1e-6);
    let edges = extract_crease_and_boundary_edges(
        &positions_f64,
        &triangles,
        28.0,
        (diag * 1e-5).max(1e-9),
    );
    let open_edge_count = edges.iter().filter(|e| e.kind == EdgeKind::Boundary).count();
    let crease_edge_count = edges.len().saturating_sub(open_edge_count);

    SurfaceRenderData {
        name: name.into(),
        positions_f64,
        normals_f32,
        indices,
        tri_group_id,
        tri_cell_id,
        edges,
        patch_names,
        aabb_min,
        aabb_max,
        open_edge_count,
        crease_edge_count,
        audit_json: serde_json::json!({
            "source": "foam_fast_io::FoamMesh",
            "n_cells": mesh.n_cells,
            "n_faces": mesh.n_faces(),
            "n_patches": mesh.boundaries.len(),
            "is_watertight": open_edge_count == 0
        }),
    }
}

/// Opens a live OS Shared-Memory `CFDFLD03` triple-buffer SPMC ring created by the solver.
pub fn open_shm_ring(name: &str) -> Result<ShmFieldRing, String> {
    ShmFieldRing::open(name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use foam_fast_io::FoamBoundaryPatch;

    #[test]
    fn foam_mesh_ngon_fan_triangulation_and_cell_mapping() {
        // Construct a minimal FoamMesh with 1 pentagon boundary face (owner cell 42)
        // and 1 quad boundary face (owner cell 7).
        let mut mesh = FoamMesh::new();
        mesh.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.2, 0.8, 0.0],
            [0.5, 1.3, 0.0],
            [-0.2, 0.8, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        mesh.face_offsets = vec![0, 5, 9];
        mesh.face_nodes = vec![0, 1, 2, 3, 4, 5, 6, 7, 8];
        mesh.owner = vec![42, 7];
        mesh.neighbour = vec![];
        mesh.n_cells = 43;
        mesh.boundaries = vec![
            FoamBoundaryPatch {
                name: "inlet_pentagon".into(),
                patch_type: "patch".into(),
                start_face: 0,
                n_faces: 1,
            },
            FoamBoundaryPatch {
                name: "outlet_quad".into(),
                patch_type: "patch".into(),
                start_face: 1,
                n_faces: 1,
            },
        ];

        let surf = foam_mesh_to_surface("test_poly", &mesh);
        // Pentagon -> 3 triangles, Quad -> 2 triangles = 5 triangles total.
        assert_eq!(surf.triangle_count(), 5);
        assert_eq!(surf.tri_cell_id, vec![42, 42, 42, 7, 7]);
        assert_eq!(surf.tri_group_id, vec![0, 0, 0, 1, 1]);
        assert_eq!(surf.patch_names, vec!["inlet_pentagon", "outlet_quad"]);
    }
}
