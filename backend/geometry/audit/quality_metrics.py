"""OpenFOAM surfaceCheck geometric quality metrics for triangulated surface meshes."""

from __future__ import annotations

from typing import List, Optional, Set, Tuple
import numpy as np

from backend.geometry.models import SurfaceMesh

try:
    from scipy.spatial import cKDTree
    HAS_CKDTREE = True
except ImportError:
    HAS_CKDTREE = False


class QualityMetrics:
    """Evaluates geometric quality metrics matching OpenFOAM surfaceCheck utility."""

    @staticmethod
    def compute_triangle_areas(vertices: np.ndarray, faces: np.ndarray) -> np.ndarray:
        """Compute exact Euclidean area for every triangle face (vectorized)."""
        if len(faces) == 0 or len(vertices) == 0:
            return np.empty(0, dtype=np.float64)
        v0 = vertices[faces[:, 0]]
        v1 = vertices[faces[:, 1]]
        v2 = vertices[faces[:, 2]]
        return 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1)

    @staticmethod
    def compute_surface_area(mesh: SurfaceMesh) -> float:
        """Compute exact total triangle surface area of a SurfaceMesh in square metres."""
        if len(mesh.faces) == 0 or len(mesh.vertices) == 0:
            return 0.0
        return float(np.sum(QualityMetrics.compute_triangle_areas(mesh.vertices, mesh.faces)))

    @staticmethod
    def _unique_undirected_edges(faces: np.ndarray, n_verts: int) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """Extract unique sorted undirected edges (E, 2) int32 and optional int64 keys."""
        if len(faces) == 0:
            return np.empty((0, 2), dtype=np.int32), np.empty(0, dtype=np.int64)
        edges = np.vstack((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
        edges = np.sort(edges, axis=1)
        if 0 < n_verts < 1_000_000_000:
            nv = np.int64(n_verts)
            keys = edges[:, 0].astype(np.int64) * nv + edges[:, 1].astype(np.int64)
            ukeys = np.unique(keys)
            u_edges = np.empty((len(ukeys), 2), dtype=np.int32)
            u_edges[:, 0] = (ukeys // nv).astype(np.int32)
            u_edges[:, 1] = (ukeys % nv).astype(np.int32)
            return u_edges, ukeys
        u_edges = np.unique(edges, axis=0).astype(np.int32)
        return u_edges, None

    @staticmethod
    def compute_edge_lengths(mesh: SurfaceMesh) -> Tuple[np.ndarray, float, float, float]:
        """Compute Euclidean lengths of all unique mesh edges.

        Returns:
            Tuple of (all_lengths_array, min_length, max_length, avg_length).
        """
        if len(mesh.faces) == 0:
            return np.empty(0, dtype=np.float64), 0.0, 0.0, 0.0

        edge_array, _ = QualityMetrics._unique_undirected_edges(mesh.faces, len(mesh.vertices))
        if len(edge_array) == 0:
            return np.empty(0, dtype=np.float64), 0.0, 0.0, 0.0

        v0 = mesh.vertices[edge_array[:, 0]]
        v1 = mesh.vertices[edge_array[:, 1]]
        lengths = np.linalg.norm(v1 - v0, axis=1)

        min_len = float(np.min(lengths))
        max_len = float(np.max(lengths))
        avg_len = float(np.mean(lengths))

        return lengths, min_len, max_len, avg_len

    @staticmethod
    def find_illegal_faces(
        mesh: SurfaceMesh,
        area_tol: float = 1e-14,
        areas: Optional[np.ndarray] = None,
    ) -> List[int]:
        """Detect illegal triangles: duplicate vertex indices or near-zero area.

        Matches OpenFOAM surfaceCheck illegalFaces rule.

        Args:
            mesh: Input SurfaceMesh.
            area_tol: Minimum allowable face area in square meters.
            areas: Optional precomputed triangle area array of shape (F,).

        Returns:
            List of illegal face indices.
        """
        if len(mesh.faces) == 0:
            return []

        f = mesh.faces
        dup_mask = (f[:, 0] == f[:, 1]) | (f[:, 0] == f[:, 2]) | (f[:, 1] == f[:, 2])
        tri_areas = areas if areas is not None else QualityMetrics.compute_triangle_areas(mesh.vertices, f)
        illegal_mask = dup_mask | (tri_areas < area_tol)
        return np.flatnonzero(illegal_mask).tolist()

    @staticmethod
    def compute_equilateral_quality(
        mesh: SurfaceMesh,
        min_q_tol: float = 1e-5,
        areas: Optional[np.ndarray] = None,
    ) -> Tuple[float, float, List[int], List[int]]:
        """Compute OpenFOAM equilateral triangle quality Q = 4*sqrt(3)*Area / (a^2 + b^2 + c^2).

        Q is in [0, 1] where 1.0 is a perfect equilateral triangle.
        Values < min_q_tol (default 1e-5) are flagged as bad faces in OpenFOAM.

        Returns:
            Tuple of (quality_min, quality_max, histogram_20_bins, bad_faces_indices).
        """
        if len(mesh.faces) == 0:
            return 0.0, 0.0, [0] * 20, []

        v0 = mesh.vertices[mesh.faces[:, 0]]
        v1 = mesh.vertices[mesh.faces[:, 1]]
        v2 = mesh.vertices[mesh.faces[:, 2]]

        e0 = v1 - v0
        e1 = v2 - v1
        e2 = v0 - v2

        a2 = np.einsum("ij,ij->i", e0, e0)
        b2 = np.einsum("ij,ij->i", e1, e1)
        c2 = np.einsum("ij,ij->i", e2, e2)

        tri_areas = areas if areas is not None else 0.5 * np.linalg.norm(np.cross(e0, -e2), axis=1)

        denominator = a2 + b2 + c2
        safe_denom = np.where(denominator < 1e-18, 1e-18, denominator)

        q = (4.0 * np.sqrt(3.0) * tri_areas) / safe_denom
        q = np.clip(q, 0.0, 1.0)

        q_min = float(np.min(q))
        q_max = float(np.max(q))
        bad_faces = np.flatnonzero(q < min_q_tol).tolist()

        bin_counts, _ = np.histogram(q, bins=20, range=(0.0, 1.0))
        histogram = [int(c) for c in bin_counts]

        return q_min, q_max, histogram, bad_faces

    @staticmethod
    def find_close_unconnected_points(
        mesh: SurfaceMesh, tol_rel: float = 1e-6
    ) -> List[Tuple[int, int]]:
        """Identify point pairs closer than tol_rel * diag(BBox) not connected by a mesh edge.

        Matches OpenFOAM surfaceCheck closePoints check.

        Returns:
            List of (vertex_u, vertex_v) pairs.
        """
        n_verts = len(mesh.vertices)
        if n_verts < 2:
            return []

        bbox = mesh.get_bounding_box()
        dist_threshold = max(tol_rel * bbox.diagonal, 1e-12)

        u_edges, ukeys = QualityMetrics._unique_undirected_edges(mesh.faces, n_verts)

        if HAS_CKDTREE:
            tree = cKDTree(mesh.vertices)
            pairs_arr = tree.query_pairs(r=dist_threshold, output_type="ndarray")
            if len(pairs_arr) == 0:
                return []
            pairs_arr = np.sort(pairs_arr, axis=1)
        elif n_verts <= 1000:
            diff = mesh.vertices[:, np.newaxis, :] - mesh.vertices[np.newaxis, :, :]
            dists = np.linalg.norm(diff, axis=-1)
            iu = np.triu_indices(n_verts, k=1)
            close_mask = dists[iu] < dist_threshold
            if not np.any(close_mask):
                return []
            pairs_arr = np.column_stack((iu[0][close_mask], iu[1][close_mask]))
        else:
            return []

        if ukeys is not None and len(ukeys) > 0:
            nv = np.int64(n_verts)
            pkeys = pairs_arr[:, 0].astype(np.int64) * nv + pairs_arr[:, 1].astype(np.int64)
            pos = np.searchsorted(ukeys, pkeys)
            in_bounds = pos < len(ukeys)
            connected = np.zeros(len(pkeys), dtype=bool)
            connected[in_bounds] = ukeys[pos[in_bounds]] == pkeys[in_bounds]
            unconn = pairs_arr[~connected]
            return [(int(u), int(v)) for u, v in unconn]

        mesh_edges: Set[Tuple[int, int]] = {(int(u), int(v)) for u, v in u_edges}
        return [
            (int(u), int(v))
            for u, v in pairs_arr
            if (int(u), int(v)) not in mesh_edges
        ]
