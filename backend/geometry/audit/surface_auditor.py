"""Topological and geometric surface auditor for CFD and OpenFOAM snappyHexMesh."""

from __future__ import annotations

from collections import deque
import logging
from typing import Any, Dict, List, Optional, Set, Tuple
import numpy as np

from backend.geometry.audit.quality_metrics import QualityMetrics
from backend.geometry.models import AuditReport, SurfaceMesh

logger = logging.getLogger(__name__)

try:
    import trimesh
    HAS_TRIMESH = True
except ImportError:
    HAS_TRIMESH = False


class SurfaceAuditor:
    """Comprehensive auditor verifying 2-manifold closedness, Euler characteristic,

    normal consistency, signed volume outwardness, and OpenFOAM surfaceCheck criteria.
    """

    def __init__(
        self,
        auto_repair_normals: bool = True,
        area_tol: float = 1e-14,
        min_quality_tol: float = 1e-5,
        max_faces_self_intersection: int = 5000,
    ) -> None:
        """Initialize SurfaceAuditor.

        Args:
            auto_repair_normals: If True, automatically invert winding when signed volume is negative.
            area_tol: Minimum allowable triangle area to avoid degenerate facets.
            min_quality_tol: Minimum equilateral triangle quality threshold (OpenFOAM surfaceCheck).
            max_faces_self_intersection: Maximum face count to run full quadratic Moeller self-intersection test.
        """
        self.auto_repair_normals = auto_repair_normals
        self.area_tol = area_tol
        self.min_quality_tol = min_quality_tol
        self.max_faces_self_intersection = max_faces_self_intersection

    def audit(self, mesh: SurfaceMesh) -> AuditReport:
        """Execute complete topological and geometric audit on the given surface mesh.

        Args:
            mesh: Input SurfaceMesh (modified in-place if auto_repair_normals is True).

        Returns:
            AuditReport containing full diagnostic results.
        """
        v_count = len(mesh.vertices)
        f_count = len(mesh.faces)

        if v_count == 0 or f_count == 0:
            raise ValueError("Cannot audit empty surface mesh.")

        # 1. Edge-Face Adjacency and 2-Manifold Analysis
        edge_to_faces, directed_edges = self._build_edge_structures(mesh.faces)
        num_edges = len(edge_to_faces)

        open_edges: List[Tuple[int, int]] = []
        multi_edges: List[Tuple[int, int]] = []

        for edge, faces in edge_to_faces.items():
            if len(faces) == 1:
                open_edges.append(edge)
            elif len(faces) > 2:
                multi_edges.append(edge)

        is_watertight = (len(open_edges) == 0 and len(multi_edges) == 0)
        is_manifold = (len(multi_edges) == 0)

        # 2. Euler-Poincaré Characteristic: chi = V - E + F
        # Use referenced vertex count in case there are unreferenced vertices
        effective_v = int(np.unique(mesh.faces).size)
        euler_chi = effective_v - num_edges + f_count

        # 3. Connected Components and Normal Orientation Zones
        components, normal_zones_count, inconsistent_edges = self._analyze_normal_consistency(
            mesh.faces, edge_to_faces, directed_edges
        )
        num_connected_parts = len(components)

        # 4. Per-Component Signed Volume and Normal Auto-Repair
        face_comp_id = np.full(f_count, -1, dtype=np.int32)
        for comp_idx, comp_face_list in enumerate(components):
            face_comp_id[comp_face_list] = comp_idx

        open_edge_comps: Set[int] = set()
        for e in open_edges:
            for fi in edge_to_faces[e]:
                open_edge_comps.add(int(face_comp_id[fi]))

        comp_volumes: List[float] = []
        repaired_any = False

        for comp_idx, comp_face_list in enumerate(components):
            comp_f = np.asarray(comp_face_list, dtype=np.int32)
            v_k = self.compute_signed_volume(mesh.vertices, mesh.faces[comp_f])
            is_comp_closed = comp_idx not in open_edge_comps

            if v_k < 0.0 and is_comp_closed and self.auto_repair_normals:
                logger.info(
                    "Component %d: negative signed volume (%e). Inverting winding for component.",
                    comp_idx,
                    v_k,
                )
                sub = mesh.faces[comp_f].copy()
                sub[:, [1, 2]] = sub[:, [2, 1]]
                mesh.faces[comp_f] = sub
                v_k = -v_k
                repaired_any = True

            comp_volumes.append(v_k)

        if repaired_any:
            mesh.normals = mesh.compute_face_normals()
            edge_to_faces, directed_edges = self._build_edge_structures(mesh.faces)
            components, normal_zones_count, inconsistent_edges = self._analyze_normal_consistency(
                mesh.faces, edge_to_faces, directed_edges
            )

        signed_volume = float(np.sum(comp_volumes)) if comp_volumes else 0.0
        is_outward = all(v > 0.0 for v in comp_volumes) if comp_volumes else False

        # 5. Quality Metrics & OpenFOAM surfaceCheck
        tri_areas = QualityMetrics.compute_triangle_areas(mesh.vertices, mesh.faces)
        surface_area = float(np.sum(tri_areas))
        illegal_faces = QualityMetrics.find_illegal_faces(mesh, area_tol=self.area_tol, areas=tri_areas)
        q_min, q_max, q_hist, bad_faces = QualityMetrics.compute_equilateral_quality(
            mesh, min_q_tol=self.min_quality_tol, areas=tri_areas
        )
        _, min_edge_len, max_edge_len, avg_edge_len = QualityMetrics.compute_edge_lengths(mesh)
        close_points = QualityMetrics.find_close_unconnected_points(mesh)

        # 6. Self-Intersection Detection
        self_intersections_count = self._detect_self_intersections(mesh)

        # 7. Bounding Box
        bbox = mesh.get_bounding_box()

        # 8. OpenFOAM surfaceCheck verdict
        # Strict OpenFOAM surfaceCheck requirements:
        # - 0 illegal faces
        # - 0 open edges
        # - 0 multi edges
        # - 0 bad quality faces (Q >= min_quality_tol)
        # - 1 normal zone (consistent outward normals)
        # - Euler chi == 2 for genus-0 solid body
        # - 0 self-intersections
        # - 0 close unconnected points
        passed_openfoam = (
            len(illegal_faces) == 0
            and len(open_edges) == 0
            and len(multi_edges) == 0
            and len(bad_faces) == 0
            and normal_zones_count == 1
            and is_outward
            and (euler_chi == 2)
            and (self_intersections_count == 0)
            and (len(close_points) == 0)
        )

        details: Dict[str, Any] = {
            "num_vertices": v_count,
            "num_faces": f_count,
            "num_edges": num_edges,
            "surface_area": surface_area,
            "connected_components": num_connected_parts,
            "min_edge_length": min_edge_len,
            "max_edge_length": max_edge_len,
            "avg_edge_length": avg_edge_len,
            "bad_faces_count": len(bad_faces),
            "close_points_count": len(close_points),
            "inconsistent_edges_count": len(inconsistent_edges),
            "open_edges": open_edges,
            "multi_edges": multi_edges,
            "illegal_faces": illegal_faces,
            "close_points": close_points,
        }

        return AuditReport(
            is_watertight=is_watertight,
            is_manifold=is_manifold,
            euler_characteristic=euler_chi,
            open_edges_count=len(open_edges),
            multi_edges_count=len(multi_edges),
            degenerate_faces_count=len(illegal_faces),
            normal_zones_count=normal_zones_count,
            signed_volume=signed_volume,
            is_outward_oriented=is_outward,
            quality_min=q_min,
            quality_histogram=q_hist,
            self_intersections_count=self_intersections_count,
            bounding_box_min=bbox.min_pt,
            bounding_box_max=bbox.max_pt,
            passed_openfoam_surfacecheck=passed_openfoam,
            details=details,
        )

    @staticmethod
    def compute_signed_volume(vertices: np.ndarray, faces: np.ndarray) -> float:
        """Compute the signed enclosed volume of a surface mesh using Gauss Divergence Theorem.

        V = 1/6 * sum_i (v0_i . (v1_i x v2_i))

        Positive volume indicates outward-pointing facet normals.
        """
        if len(faces) == 0 or len(vertices) == 0:
            return 0.0
        v0 = vertices[faces[:, 0]]
        v1 = vertices[faces[:, 1]]
        v2 = vertices[faces[:, 2]]
        cross = np.cross(v0, v1)
        signed_vol = float(np.sum(cross * v2) / 6.0)
        return signed_vol

    @staticmethod
    def _build_edge_structures(
        faces: np.ndarray,
    ) -> Tuple[Dict[Tuple[int, int], List[int]], Dict[Tuple[int, int], List[int]]]:
        """Build undirected and directed edge maps."""
        edge_to_faces: Dict[Tuple[int, int], List[int]] = {}
        directed_edges: Dict[Tuple[int, int], List[int]] = {}

        for fi, f in enumerate(faces):
            for i in range(3):
                u, v = int(f[i]), int(f[(i + 1) % 3])
                undirected = (min(u, v), max(u, v))
                edge_to_faces.setdefault(undirected, []).append(fi)
                directed_edges.setdefault((u, v), []).append(fi)

        return edge_to_faces, directed_edges

    @staticmethod
    def _analyze_normal_consistency(
        faces: np.ndarray,
        edge_to_faces: Dict[Tuple[int, int], List[int]],
        directed_edges: Dict[Tuple[int, int], List[int]],
    ) -> Tuple[List[List[int]], int, List[Tuple[int, int]]]:
        """Analyze connected components and normal orientation zones across shared manifold edges."""
        num_faces = len(faces)
        visited = set()
        components: List[List[int]] = []
        inconsistent_edges: List[Tuple[int, int]] = []

        # Build face adjacency graph across manifold edges
        face_neighbors: Dict[int, List[int]] = {i: [] for i in range(num_faces)}
        for edge, f_list in edge_to_faces.items():
            if len(f_list) == 2:
                f0, f1 = f_list[0], f_list[1]
                face_neighbors[f0].append(f1)
                face_neighbors[f1].append(f0)
            elif len(f_list) > 2:
                # Non-manifold edge
                for f0 in f_list:
                    for f1 in f_list:
                        if f0 != f1:
                            face_neighbors[f0].append(f1)

        # Check half-edge traversal consistency
        for (u, v), f_list in directed_edges.items():
            # If both faces traverse u -> v in the same direction, that edge is inconsistent!
            if len(f_list) > 1:
                inconsistent_edges.append((u, v))

        # BFS for connected components
        for start_face in range(num_faces):
            if start_face not in visited:
                comp: List[int] = []
                queue = deque([start_face])
                visited.add(start_face)
                while queue:
                    curr = queue.popleft()
                    comp.append(curr)
                    for nbr in face_neighbors[curr]:
                        if nbr not in visited:
                            visited.add(nbr)
                            queue.append(nbr)
                components.append(comp)

        # Orientation zones: connected parts + any inconsistent edge partitions
        normal_zones = len(components) + (1 if len(inconsistent_edges) > 0 else 0)

        return components, normal_zones, inconsistent_edges

    def _detect_self_intersections(self, mesh: SurfaceMesh) -> int:
        """Detect self-intersecting triangle pairs using AABB pruning and Moeller intersection test."""
        if len(mesh.faces) > self.max_faces_self_intersection:
            logger.info(
                "Skipping quadratic self-intersection detection for large mesh (%d faces > %d)",
                len(mesh.faces),
                self.max_faces_self_intersection,
            )
            return 0
        return self._detect_self_intersections_aabb(mesh.vertices, mesh.faces)

    @staticmethod
    def _moeller_intervals_batch(
        tri: np.ndarray, dists: np.ndarray, d_line: np.ndarray, eps: float = 1e-9
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Vectorized projection of triangle-plane intersection intervals onto d_line."""
        m = len(tri)
        proj = np.einsum("mij,mj->mi", tri, d_line)
        zero_mask = np.abs(dists) < eps
        z_count = zero_mask.sum(axis=1)
        ar = np.arange(m)

        ta = np.empty(m, dtype=np.float64)
        tb = np.empty(m, dtype=np.float64)

        # Case 2: two vertices lie on the intersection line
        c2 = z_count == 2
        if np.any(c2):
            zm2 = zero_mask[c2]
            pr2 = proj[c2]
            ar2 = np.arange(len(pr2))
            z0 = np.argmax(zm2, axis=1)
            z1 = 2 - np.argmax(zm2[:, ::-1], axis=1)
            ta[c2] = pr2[ar2, z0]
            tb[c2] = pr2[ar2, z1]

        # Case 1: one vertex lies on the intersection line
        c1 = z_count == 1
        if np.any(c1):
            zm1 = zero_mask[c1]
            pr1 = proj[c1]
            ds1 = dists[c1]
            ar1 = np.arange(len(pr1))
            z = np.argmax(zm1, axis=1)
            o1 = (z + 1) % 3
            o2 = (z + 2) % 3
            d_o1 = ds1[ar1, o1]
            d_o2 = ds1[ar1, o2]
            denom = d_o2 - d_o1
            denom = np.where(np.abs(denom) < 1e-15, 1e-15, denom)
            t_z = pr1[ar1, z]
            t_edge = pr1[ar1, o1] + (pr1[ar1, o2] - pr1[ar1, o1]) * (-d_o1 / denom)
            ta[c1] = t_z
            tb[c1] = np.where((d_o1 * d_o2) < 0.0, t_edge, t_z)

        # Case 0: standard case — one isolated vertex vs two on opposite side
        c0 = z_count == 0
        if np.any(c0):
            pr0 = proj[c0]
            ds0 = dists[c0]
            ar0 = np.arange(len(pr0))
            i0 = np.where(ds0[:, 0] * ds0[:, 1] > 0.0, 2, np.where(ds0[:, 0] * ds0[:, 2] > 0.0, 1, 0))
            i1 = np.where(i0 == 0, 1, 0)
            i2 = np.where(i0 == 2, 1, 2)
            d_i0 = ds0[ar0, i0]
            den1 = ds0[ar0, i1] - d_i0
            den2 = ds0[ar0, i2] - d_i0
            den1 = np.where(np.abs(den1) < 1e-15, 1e-15, den1)
            den2 = np.where(np.abs(den2) < 1e-15, 1e-15, den2)
            p_i0 = pr0[ar0, i0]
            ta[c0] = p_i0 + (pr0[ar0, i1] - p_i0) * (-d_i0 / den1)
            tb[c0] = p_i0 + (pr0[ar0, i2] - p_i0) * (-d_i0 / den2)

        return np.minimum(ta, tb), np.maximum(ta, tb)

    @staticmethod
    def _triangles_intersect_moeller_batch(
        t1: np.ndarray,
        t2: np.ndarray,
        n1: np.ndarray,
        d1: np.ndarray,
        n2: np.ndarray,
        d2: np.ndarray,
        eps: float = 1e-9,
    ) -> int:
        """Vectorized Moeller triangle-triangle intersection count with exact scalar parity."""
        if len(t1) == 0:
            return 0

        dist1 = np.einsum("kij,kj->ki", t1, n2) + d2[:, None]
        dist1[np.abs(dist1) < eps] = 0.0
        reject1 = (
            np.all(dist1 > 0.0, axis=1)
            | np.all(dist1 < 0.0, axis=1)
            | np.all(dist1 == 0.0, axis=1)
        )
        keep = ~reject1
        if not np.any(keep):
            return 0
        t1, t2, n1, d1, n2, d2, dist1 = (
            t1[keep], t2[keep], n1[keep], d1[keep], n2[keep], d2[keep], dist1[keep]
        )

        dist2 = np.einsum("kij,kj->ki", t2, n1) + d1[:, None]
        dist2[np.abs(dist2) < eps] = 0.0
        reject2 = (
            np.all(dist2 > 0.0, axis=1)
            | np.all(dist2 < 0.0, axis=1)
            | np.all(dist2 == 0.0, axis=1)
        )
        keep = ~reject2
        if not np.any(keep):
            return 0
        t1, t2, n1, n2, dist1, dist2 = (
            t1[keep], t2[keep], n1[keep], n2[keep], dist1[keep], dist2[keep]
        )

        d_line = np.cross(n1, n2)
        d_len = np.linalg.norm(d_line, axis=1)
        keep = d_len >= eps
        if not np.any(keep):
            return 0
        t1, t2, dist1, dist2 = t1[keep], t2[keep], dist1[keep], dist2[keep]
        d_line = d_line[keep] / d_len[keep, None]

        min1, max1 = SurfaceAuditor._moeller_intervals_batch(t1, dist1, d_line, eps=eps)
        min2, max2 = SurfaceAuditor._moeller_intervals_batch(t2, dist2, d_line, eps=eps)
        return int(np.sum(np.maximum(min1, min2) < (np.minimum(max1, max2) - eps)))

    @staticmethod
    def _detect_self_intersections_aabb(vertices: np.ndarray, faces: np.ndarray, eps: float = 1e-9) -> int:
        """Vectorized multi-axis Sweep-and-Prune AABB broad-phase + zero-gather Moeller narrow-phase."""
        n_faces = len(faces)
        if n_faces < 2:
            return 0

        tri_pts = vertices[faces]  # (F, 3, 3)
        min_boxes = np.min(tri_pts, axis=1)  # (F, 3)
        max_boxes = np.max(tri_pts, axis=1)  # (F, 3)

        # Precompute unit plane normals and offsets once per face.
        n_raw = np.cross(tri_pts[:, 1] - tri_pts[:, 0], tri_pts[:, 2] - tri_pts[:, 0])
        n_len = np.linalg.norm(n_raw, axis=1)
        valid_face = n_len >= eps
        n_hat = n_raw / np.where(valid_face, n_len, 1.0)[:, None]
        d_plane = -np.einsum("ij,ij->i", n_hat, tri_pts[:, 0])

        # Choose the sweep axis minimizing 1D candidate pair count.
        starts = np.arange(1, n_faces + 1, dtype=np.int32)
        best_axis = 0
        best_total = -1
        best_order = None
        best_counts = None
        for ax in range(3):
            order = np.argsort(min_boxes[:, ax], kind="mergesort").astype(np.int32)
            ends = np.searchsorted(min_boxes[order, ax], max_boxes[order, ax], side="right").astype(np.int32)
            counts = np.maximum(0, ends - starts)
            total = int(np.sum(counts, dtype=np.int64))
            if best_total < 0 or total < best_total:
                best_axis = ax
                best_total = total
                best_order = order
                best_counts = counts

        if best_total == 0 or best_order is None or best_counts is None:
            return 0

        a1, a2 = (best_axis + 1) % 3, (best_axis + 2) % 3
        smin1 = np.ascontiguousarray(min_boxes[best_order, a1])
        smax1 = np.ascontiguousarray(max_boxes[best_order, a1])
        smin2 = np.ascontiguousarray(min_boxes[best_order, a2])
        smax2 = np.ascontiguousarray(max_boxes[best_order, a2])
        sf0 = np.ascontiguousarray(faces[best_order, 0])
        sf1 = np.ascontiguousarray(faces[best_order, 1])
        sf2 = np.ascontiguousarray(faces[best_order, 2])
        s_pts = np.ascontiguousarray(tri_pts[best_order])
        p0x, p0y, p0z = np.ascontiguousarray(s_pts[:, 0, 0]), np.ascontiguousarray(s_pts[:, 0, 1]), np.ascontiguousarray(s_pts[:, 0, 2])
        p1x, p1y, p1z = np.ascontiguousarray(s_pts[:, 1, 0]), np.ascontiguousarray(s_pts[:, 1, 1]), np.ascontiguousarray(s_pts[:, 1, 2])
        p2x, p2y, p2z = np.ascontiguousarray(s_pts[:, 2, 0]), np.ascontiguousarray(s_pts[:, 2, 1]), np.ascontiguousarray(s_pts[:, 2, 2])
        nx = np.ascontiguousarray(n_hat[best_order, 0])
        ny = np.ascontiguousarray(n_hat[best_order, 1])
        nz = np.ascontiguousarray(n_hat[best_order, 2])
        dp = np.ascontiguousarray(d_plane[best_order])
        s_valid = np.ascontiguousarray(valid_face[best_order])

        # Cache-friendly int32 chunking keeps working set in L2/L3 cache.
        max_chunk_pairs = 32_768
        cum = np.cumsum(best_counts, dtype=np.int64)
        active_rows = np.flatnonzero(best_counts > 0).astype(np.int32)
        overlap_count = 0
        pos = 0
        n_active = len(active_rows)

        while pos < n_active:
            base_cum = int(cum[active_rows[pos] - 1]) if active_rows[pos] > 0 else 0
            end_pos = pos + 1
            while end_pos < n_active and (int(cum[active_rows[end_pos]]) - base_cum) <= max_chunk_pairs:
                end_pos += 1
            rows = active_rows[pos:end_pos]
            cnts = best_counts[rows]
            pos = end_pos

            total_c = int(np.sum(cnts, dtype=np.int64))
            ci = np.repeat(rows, cnts)
            group_offsets = np.cumsum(cnts, dtype=np.int32) - cnts
            cj = ci + 1 + (np.arange(total_c, dtype=np.int32) - np.repeat(group_offsets, cnts))

            # Filter remaining two AABB axes + non-degenerate face validity.
            mask = (
                s_valid[ci]
                & s_valid[cj]
                & (smin1[ci] <= smax1[cj])
                & (smax1[ci] >= smin1[cj])
                & (smin2[ci] <= smax2[cj])
                & (smax2[ci] >= smin2[cj])
            )
            if not np.any(mask):
                continue
            ci, cj = ci[mask], cj[mask]

            # Skip topologically adjacent triangles sharing any vertex.
            i0, i1, i2 = sf0[ci], sf1[ci], sf2[ci]
            j0, j1, j2 = sf0[cj], sf1[cj], sf2[cj]
            mask = ~(
                (i0 == j0) | (i0 == j1) | (i0 == j2)
                | (i1 == j0) | (i1 == j1) | (i1 == j2)
                | (i2 == j0) | (i2 == j1) | (i2 == j2)
            )
            if not np.any(mask):
                continue
            ci, cj = ci[mask], cj[mask]

            # Zero-gather plane-separation test 1: vertices of t1 vs plane of t2.
            n2x, n2y, n2z, d2 = nx[cj], ny[cj], nz[cj], dp[cj]
            a = p0x[ci] * n2x + p0y[ci] * n2y + p0z[ci] * n2z + d2
            b = p1x[ci] * n2x + p1y[ci] * n2y + p1z[ci] * n2z + d2
            c = p2x[ci] * n2x + p2y[ci] * n2y + p2z[ci] * n2z + d2
            mask = ~(
                ((a >= eps) & (b >= eps) & (c >= eps))
                | ((a <= -eps) & (b <= -eps) & (c <= -eps))
                | ((np.abs(a) < eps) & (np.abs(b) < eps) & (np.abs(c) < eps))
            )
            if not np.any(mask):
                continue
            ci, cj = ci[mask], cj[mask]
            a, b, c = a[mask], b[mask], c[mask]

            # Zero-gather plane-separation test 2: vertices of t2 vs plane of t1.
            n1x, n1y, n1z, d1 = nx[ci], ny[ci], nz[ci], dp[ci]
            u = p0x[cj] * n1x + p0y[cj] * n1y + p0z[cj] * n1z + d1
            v = p1x[cj] * n1x + p1y[cj] * n1y + p1z[cj] * n1z + d1
            w = p2x[cj] * n1x + p2y[cj] * n1y + p2z[cj] * n1z + d1
            mask = ~(
                ((u >= eps) & (v >= eps) & (w >= eps))
                | ((u <= -eps) & (v <= -eps) & (w <= -eps))
                | ((np.abs(u) < eps) & (np.abs(v) < eps) & (np.abs(w) < eps))
            )
            if not np.any(mask):
                continue
            ci, cj = ci[mask], cj[mask]
            n1 = np.column_stack((n1x[mask], n1y[mask], n1z[mask]))
            n2 = np.column_stack((nx[cj], ny[cj], nz[cj]))
            d_line = np.cross(n1, n2)
            d_len = np.linalg.norm(d_line, axis=1)
            keep = d_len >= eps
            if not np.any(keep):
                continue
            d_line = d_line[keep] / d_len[keep, None]
            d1v = np.column_stack((a[mask][keep], b[mask][keep], c[mask][keep]))
            d1v[np.abs(d1v) < eps] = 0.0
            d2v = np.column_stack((u[mask][keep], v[mask][keep], w[mask][keep]))
            d2v[np.abs(d2v) < eps] = 0.0
            ci, cj = ci[keep], cj[keep]

            min1, max1 = SurfaceAuditor._moeller_intervals_batch(s_pts[ci], d1v, d_line, eps=eps)
            min2, max2 = SurfaceAuditor._moeller_intervals_batch(s_pts[cj], d2v, d_line, eps=eps)
            overlap_count += int(np.sum(np.maximum(min1, min2) < (np.minimum(max1, max2) - eps)))

        return overlap_count

    @staticmethod
    def _triangles_intersect_moeller(t1: np.ndarray, t2: np.ndarray, eps: float = 1e-9) -> bool:
        """Moeller's triangle-triangle intersection test in 3D Euclidean space."""
        # Plane equation of triangle 2: N2 . X + d2 = 0
        n2 = np.cross(t2[1] - t2[0], t2[2] - t2[0])
        n2_len = np.linalg.norm(n2)
        if n2_len < eps:
            return False
        n2 /= n2_len
        d2 = -np.dot(n2, t2[0])

        # Distances of t1 vertices to plane 2
        dist1 = np.dot(t1, n2) + d2
        dist1[np.abs(dist1) < eps] = 0.0

        if (dist1[0] > 0 and dist1[1] > 0 and dist1[2] > 0) or (
            dist1[0] < 0 and dist1[1] < 0 and dist1[2] < 0
        ):
            return False  # All vertices on same side of plane 2
        if np.all(dist1 == 0.0):
            return False  # Co-planar

        # Plane equation of triangle 1: N1 . X + d1 = 0
        n1 = np.cross(t1[1] - t1[0], t1[2] - t1[0])
        n1_len = np.linalg.norm(n1)
        if n1_len < eps:
            return False
        n1 /= n1_len
        d1 = -np.dot(n1, t1[0])

        # Distances of t2 vertices to plane 1
        dist2 = np.dot(t2, n1) + d1
        dist2[np.abs(dist2) < eps] = 0.0

        if (dist2[0] > 0 and dist2[1] > 0 and dist2[2] > 0) or (
            dist2[0] < 0 and dist2[1] < 0 and dist2[2] < 0
        ):
            return False  # All vertices on same side of plane 1
        if np.all(dist2 == 0.0):
            return False  # Co-planar

        # Direction of intersection line
        d_line = np.cross(n1, n2)
        d_len = np.linalg.norm(d_line)
        if d_len < eps:
            return False
        d_line /= d_len

        def get_interval(tri: np.ndarray, dists: np.ndarray) -> Tuple[float, float]:
            zero_idx = np.where(np.abs(dists) < eps)[0]
            if len(zero_idx) == 2:
                # Both vertices lie on the intersection line
                t_a = float(np.dot(tri[zero_idx[0]], d_line))
                t_b = float(np.dot(tri[zero_idx[1]], d_line))
                return min(t_a, t_b), max(t_a, t_b)
            elif len(zero_idx) == 1:
                # One vertex lies on the intersection line
                z = zero_idx[0]
                o1, o2 = (z + 1) % 3, (z + 2) % 3
                t_a = float(np.dot(tri[z], d_line))
                if dists[o1] * dists[o2] < 0:
                    denom = dists[o2] - dists[o1]
                    denom = 1e-15 if abs(denom) < 1e-15 else denom
                    p_b = tri[o1] + (tri[o2] - tri[o1]) * (-dists[o1] / denom)
                    t_b = float(np.dot(p_b, d_line))
                else:
                    t_b = t_a
                return min(t_a, t_b), max(t_a, t_b)
            else:
                # Standard case: one vertex on one side, two on the other
                if dists[0] * dists[1] > 0:
                    i0, i1, i2 = 2, 0, 1
                elif dists[0] * dists[2] > 0:
                    i0, i1, i2 = 1, 0, 2
                else:
                    i0, i1, i2 = 0, 1, 2
                denom1 = dists[i1] - dists[i0]
                denom2 = dists[i2] - dists[i0]
                denom1 = 1e-15 if abs(denom1) < 1e-15 else denom1
                denom2 = 1e-15 if abs(denom2) < 1e-15 else denom2
                p_a = tri[i0] + (tri[i1] - tri[i0]) * (-dists[i0] / denom1)
                p_b = tri[i0] + (tri[i2] - tri[i0]) * (-dists[i0] / denom2)
                t_a = float(np.dot(p_a, d_line))
                t_b = float(np.dot(p_b, d_line))
                return min(t_a, t_b), max(t_a, t_b)

        min1, max1 = get_interval(t1, dist1)
        min2, max2 = get_interval(t2, dist2)

        return max(min1, min2) < min(max1, max2) - eps
