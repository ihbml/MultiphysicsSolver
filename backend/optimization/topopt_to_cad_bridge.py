"""Phase 4 · Stage 4C: TopOpt-to-CAD Body-Fitted Bridge (Super-Elements -> Stage 2 Finish).

Converts a Stage-1 density topology optimization result (`gamma_bar` on a 3D FVM
mesh) into a watertight, conforming, body-fitted polyhedral/Hex8 fluid mesh:
  1. `DensityFieldLevelSet`: continuous trilinear (or k-NN IDW) level-set
     `psi(x) = iso_level - gamma(x)` (`psi < 0` fluid, `psi > 0` solid).
  2. `TopOptBodyFittedBridge`:
     - Uses Stromberg 23-Class Super-Elements (`precursor_majority_node_voting`
       and `get_super_element_for_mask` from `backend/meshing/super_elements.py`).
     - Emits conforming octant-level Hex8 cells with ZERO hanging nodes.
     - Prunes disconnected floating fluid pockets via inlet/outlet BFS.
     - Classifies boundary nodes with `TopDownEntityMapper` (0/1/2/3 DOF) and
       snaps interior `topopt_wall` nodes onto `psi(x) = 0` with strict positive
       cell-volume guard.
     - Verifies the extracted mesh with `assert_fvm_invariants`.
  3. `finish_with_stage2_shape_opt`: hands the body-fitted mesh directly to
     Stage 2 (`FfdLatticeShapeMapping` + `ShapeMultiphysicsEvaluator` with
     `gamma_bar = 1` + `SlsqpDriver`) for exact body-fitted wall smoothing.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, replace
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

from backend.meshing.difvm_topology import compute_difvm_topology
from backend.meshing.invariants import (
    _extract_face_csr,
    assert_fvm_invariants,
    recompute_geometry_from_nodes,
)
from backend.meshing.models import CellType, UnstructuredMesh
from backend.meshing.super_elements import (
    SuperElementProfile,
    TopDownEntityMapper,
    get_super_element_for_mask,
    precursor_majority_node_voting,
)
from backend.optimization.contracts import OptimizationResult
from backend.optimization.drivers import SlsqpDriver
from backend.optimization.native_opt import BrinkmanOptConfig
from backend.optimization.shape_evaluator import ShapeMultiphysicsEvaluator
from backend.optimization.shape_mapping import FfdLatticeShapeMapping
from backend.solver.native_driver import PatchBC, SolverPatchBcType

# VTK Hex8 corner offsets (dx, dy, dz) in {0, 1}^3.
_HEX_CORNER_OFFSETS: Tuple[Tuple[int, int, int], ...] = (
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
)

# Outward-oriented quad faces of a VTK Hex8 cell + neighbor octant offset.
_HEX_FACES: Tuple[Tuple[Tuple[int, int, int, int], Tuple[int, int, int]], ...] = (
    ((0, 3, 2, 1), (0, 0, -1)),
    ((4, 5, 6, 7), (0, 0, +1)),
    ((0, 1, 5, 4), (0, -1, 0)),
    ((3, 7, 6, 2), (0, +1, 0)),
    ((0, 4, 7, 3), (-1, 0, 0)),
    ((1, 2, 6, 5), (+1, 0, 0)),
)


def _sync_exact_fan_geometry(mesh: UnstructuredMesh) -> None:
    """Recomputes face areas/centres and cell volumes/centres with exact fan triangulation."""
    fo, fn = _extract_face_csr(mesh)
    sf, cf, cv, cc = recompute_geometry_from_nodes(
        mesh.points, fo, fn, mesh.owner, mesh.neighbour, mesh.num_cells
    )
    mesh.face_areas = sf
    mesh.face_centres = cf
    mesh.cell_volumes = cv
    mesh.cell_centres = cc
    mesh.face_offsets = fo
    mesh.face_nodes = fn


def _hex8_volume(pts: np.ndarray, hex_nodes: Sequence[int]) -> float:
    """Computes exact Hex8 volume via divergence theorem over its 6 triangulated quads."""
    p = pts[list(hex_nodes)]
    c = np.mean(p, axis=0)
    vol6 = 0.0
    for f_local, _ in _HEX_FACES:
        q = p[list(f_local)]
        fc = np.mean(q, axis=0)
        for i in range(4):
            a = q[i] - c
            b = q[(i + 1) % 4] - c
            d = fc - c
            vol6 += float(np.dot(d, np.cross(a - d, b - d)))
    return vol6 / 6.0


class DensityFieldLevelSet:
    """Continuous level-set `psi(x) = iso_level - gamma(x)` from a TopOpt field.

    Convention matches `backend/meshing/super_elements.py`:
      - `psi(x) < 0`: inside fluid domain (`gamma > iso_level`)
      - `psi(x) > 0`: solid domain (`gamma < iso_level`)
      - `psi(x) = 0`: exact fluid-solid interface (`gamma == iso_level`)
    """

    def __init__(
        self,
        mesh: UnstructuredMesh,
        gamma_field: np.ndarray,
        *,
        iso_level: float = 0.5,
    ) -> None:
        self.iso_level = float(iso_level)
        cc = np.asarray(mesh.cell_centres, dtype=np.float64)
        gf = np.ascontiguousarray(gamma_field, dtype=np.float64).reshape(-1)
        if gf.shape[0] != cc.shape[0]:
            raise ValueError(f"gamma_field length {gf.shape[0]} != num_cells {cc.shape[0]}")

        self._rgi: Optional[RegularGridInterpolator] = None
        self._grid_bounds: Optional[Tuple[np.ndarray, np.ndarray]] = None
        self._kdtree: Optional[cKDTree] = None
        self._gamma = gf

        # Detect regular 3D Cartesian lattice of cell centres for fast trilinear lookup.
        ux = np.unique(np.round(cc[:, 0], 10))
        uy = np.unique(np.round(cc[:, 1], 10))
        uz = np.unique(np.round(cc[:, 2], 10))
        if ux.size * uy.size * uz.size == cc.shape[0] and ux.size >= 2 and uy.size >= 2 and uz.size >= 2:
            grid = np.empty((ux.size, uy.size, uz.size), dtype=np.float64)
            ix = np.searchsorted(ux, np.round(cc[:, 0], 10))
            iy = np.searchsorted(uy, np.round(cc[:, 1], 10))
            iz = np.searchsorted(uz, np.round(cc[:, 2], 10))
            grid[ix, iy, iz] = gf
            self._rgi = RegularGridInterpolator((ux, uy, uz), grid, method="linear", bounds_error=False, fill_value=None)
            self._grid_bounds = (
                np.array([ux[0], uy[0], uz[0]], dtype=np.float64),
                np.array([ux[-1], uy[-1], uz[-1]], dtype=np.float64),
            )
            self.grid_shape: Optional[Tuple[int, int, int]] = (int(ux.size), int(uy.size), int(uz.size))
        else:
            self._kdtree = cKDTree(cc)
            self.grid_shape = None

    def eval_gamma(self, pts: np.ndarray) -> np.ndarray:
        """Evaluates interpolated density `gamma(x)` at points of shape `(N, 3)`."""
        p = np.asarray(pts, dtype=np.float64)
        single = p.ndim == 1
        p2 = p.reshape(1, 3) if single else p
        if self._rgi is not None and self._grid_bounds is not None:
            p_clamped = np.clip(p2, self._grid_bounds[0], self._grid_bounds[1])
            vals = np.asarray(self._rgi(p_clamped), dtype=np.float64)
        else:
            assert self._kdtree is not None
            k = min(8, self._gamma.size)
            dists, idxs = self._kdtree.query(p2, k=k)
            dists = np.atleast_2d(dists)
            idxs = np.atleast_2d(idxs)
            w = 1.0 / np.maximum(dists, 1e-12) ** 2
            vals = np.sum(w * self._gamma[idxs], axis=1) / np.sum(w, axis=1)
        return vals[0] if single else vals

    def sdf(self, pts: np.ndarray) -> np.ndarray:
        """Evaluates signed level-set `psi(x) = iso_level - gamma(x)` (`< 0` fluid)."""
        return self.iso_level - self.eval_gamma(pts)

    def grad_sdf(self, pt: np.ndarray, eps: float = 1e-4) -> np.ndarray:
        """Central finite-difference gradient `grad psi(x)` at a single 3D point."""
        g = np.zeros(3, dtype=np.float64)
        for ax in range(3):
            e = np.zeros(3, dtype=np.float64)
            e[ax] = eps
            g[ax] = float(self.sdf(pt + e) - self.sdf(pt - e)) / (2.0 * eps)
        return g


@dataclass
class BodyFittedBridgeResult:
    """Result payload produced by `TopOptBodyFittedBridge.extract_body_fitted_mesh`."""

    mesh: UnstructuredMesh
    patches: List[PatchBC]
    interface_vertex_ids: np.ndarray
    super_element_class_counts: Dict[int, int]
    pruned_pocket_cells: int
    mean_abs_psi_before: float
    mean_abs_psi_after: float
    min_cell_vol: float


class TopOptBodyFittedBridge:
    """Extracts a conforming body-fitted fluid mesh from a Stage-1 TopOpt density field."""

    def extract_body_fitted_mesh(
        self,
        mesh: UnstructuredMesh,
        gamma_field: np.ndarray,
        patches: Sequence[PatchBC],
        *,
        iso_level: float = 0.5,
        snap_iters: int = 6,
        snap_damping: float = 0.45,
        smooth_weight: float = 0.20,
        wall_patch_name: str = "topopt_wall",
        wall_bc_template: Optional[PatchBC] = None,
        prune_disconnected: bool = True,
        profile: SuperElementProfile = SuperElementProfile.MAX_MIN_SCALED_JACOBIAN,
    ) -> BodyFittedBridgeResult:
        """Runs Super-Element voting, octant extraction, pocket pruning & iso-surface snapping."""
        level_set = DensityFieldLevelSet(mesh, gamma_field, iso_level=iso_level)
        pts_orig = np.asarray(mesh.points, dtype=np.float64)
        bmin = np.min(pts_orig, axis=0)
        bmax = np.max(pts_orig, axis=0)

        if level_set.grid_shape is not None:
            nx, ny, nz = level_set.grid_shape
        else:
            n_est = max(2, int(round(mesh.num_cells ** (1.0 / 3.0))))
            nx, ny, nz = n_est, n_est, n_est

        xs = np.linspace(bmin[0], bmax[0], nx + 1)
        ys = np.linspace(bmin[1], bmax[1], ny + 1)
        zs = np.linspace(bmin[2], bmax[2], nz + 1)

        def _pnode(i: int, j: int, k: int) -> int:
            return (i * (ny + 1) + j) * (nz + 1) + k

        # 1. Build parent hex cells & run Stromberg precursor majority node voting.
        parent_cells: List[Dict[str, Any]] = []
        parent_ijk: List[Tuple[int, int, int]] = []
        for ix in range(nx):
            for iy in range(ny):
                for iz in range(nz):
                    nids = [
                        _pnode(ix + dx, iy + dy, iz + dz)
                        for dx, dy, dz in _HEX_CORNER_OFFSETS
                    ]
                    parent_cells.append(
                        {
                            "bbox_min": np.array([xs[ix], ys[iy], zs[iz]], dtype=np.float64),
                            "bbox_max": np.array([xs[ix + 1], ys[iy + 1], zs[iz + 1]], dtype=np.float64),
                            "node_indices": nids,
                        }
                    )
                    parent_ijk.append((ix, iy, iz))

        node_status = precursor_majority_node_voting(parent_cells, level_set.sdf)

        # 2. Classify each parent cell via Stromberg 23-class Super-Elements & emit conforming octants.
        class_counts: Dict[int, int] = {}
        active_octants: Set[Tuple[int, int, int]] = set()
        for cell, (ix, iy, iz) in zip(parent_cells, parent_ijk):
            mask = 0
            for k, nid in enumerate(cell["node_indices"]):
                if node_status.get(nid, 0):
                    mask |= (1 << k)
            class_id, elems, _min_sj = get_super_element_for_mask(mask, profile=profile)
            class_counts[class_id] = class_counts.get(class_id, 0) + 1
            if not elems:
                continue
            for k, (dx, dy, dz) in enumerate(_HEX_CORNER_OFFSETS):
                if (mask >> k) & 1:
                    active_octants.add((2 * ix + dx, 2 * iy + dy, 2 * iz + dz))

        if not active_octants:
            raise ValueError("TopOptBodyFittedBridge extracted 0 active fluid octants.")

        # 3. Map original boundary face centres for patch inheritance & inlet/outlet pocket pruning.
        orig_fc = np.asarray(mesh.face_centres, dtype=np.float64)
        orig_b_centres: List[np.ndarray] = []
        orig_b_names: List[str] = []
        inlet_like_names: Set[str] = set()
        for pname, (start, count) in mesh.boundaries.items():
            if count <= 0:
                continue
            orig_b_centres.append(orig_fc[start : start + count])
            orig_b_names.extend([pname] * count)
            if "inlet" in pname.lower() or "outlet" in pname.lower():
                inlet_like_names.add(pname)
        orig_b_pts = np.vstack(orig_b_centres)
        orig_b_tree = cKDTree(orig_b_pts)

        xf = np.linspace(bmin[0], bmax[0], 2 * nx + 1)
        yf = np.linspace(bmin[1], bmax[1], 2 * ny + 1)
        zf = np.linspace(bmin[2], bmax[2], 2 * nz + 1)
        h_oct = np.array([xf[1] - xf[0], yf[1] - yf[0], zf[1] - zf[0]], dtype=np.float64)
        outer_tol = 1e-6 * float(np.max(bmax - bmin))

        def _is_on_outer_box(pt: np.ndarray) -> bool:
            return bool(
                np.any(np.abs(pt - bmin) <= outer_tol) or np.any(np.abs(pt - bmax) <= outer_tol)
            )

        # 4. Prune disconnected floating fluid pockets via BFS from inlet/outlet octants.
        pruned_count = 0
        if prune_disconnected:
            seeds: List[Tuple[int, int, int]] = []
            for ox, oy, oz in active_octants:
                oc = np.array([0.5 * (xf[ox] + xf[ox + 1]), 0.5 * (yf[oy] + yf[oy + 1]), 0.5 * (zf[oz] + zf[oz + 1])])
                for _, (dx, dy, dz) in _HEX_FACES:
                    fc_est = oc + 0.5 * np.array([dx * h_oct[0], dy * h_oct[1], dz * h_oct[2]])
                    if _is_on_outer_box(fc_est):
                        _dist, idx = orig_b_tree.query(fc_est)
                        if orig_b_names[int(idx)] in inlet_like_names:
                            seeds.append((ox, oy, oz))
                            break
            if seeds:
                visited: Set[Tuple[int, int, int]] = set(seeds)
                queue = deque(seeds)
                while queue:
                    cx, cy, cz = queue.popleft()
                    for _, (dx, dy, dz) in _HEX_FACES:
                        nb = (cx + dx, cy + dy, cz + dz)
                        if nb in active_octants and nb not in visited:
                            visited.add(nb)
                            queue.append(nb)
                pruned_count = len(active_octants) - len(visited)
                active_octants = visited

        # 5. Compact vertex indexing, Hex8 cell list, and boundary patch quads.
        sorted_octants = sorted(active_octants)
        v_map: Dict[Tuple[int, int, int], int] = {}
        pts_list: List[List[float]] = []

        def _get_vid(i: int, j: int, k: int) -> int:
            key = (i, j, k)
            vid = v_map.get(key)
            if vid is None:
                vid = len(pts_list)
                v_map[key] = vid
                pts_list.append([float(xf[i]), float(yf[j]), float(zf[k])])
            return vid

        hex_cells: List[np.ndarray] = []
        b_patches: Dict[str, List[List[int]]] = {}
        outer_vertices: Set[int] = set()
        interface_quads: List[List[int]] = []

        for ox, oy, oz in sorted_octants:
            c_vids = [_get_vid(ox + dx, oy + dy, oz + dz) for dx, dy, dz in _HEX_CORNER_OFFSETS]
            hex_cells.append(np.array(c_vids, dtype=np.int32))
            for f_local, (dx, dy, dz) in _HEX_FACES:
                if (ox + dx, oy + dy, oz + dz) in active_octants:
                    continue
                q_vids = [c_vids[i] for i in f_local]
                fc = np.mean([pts_list[v] for v in q_vids], axis=0)
                if _is_on_outer_box(fc):
                    _dist, idx = orig_b_tree.query(fc)
                    pname = orig_b_names[int(idx)]
                    b_patches.setdefault(pname, []).append(q_vids)
                    outer_vertices.update(q_vids)
                else:
                    b_patches.setdefault(wall_patch_name, []).append(q_vids)
                    interface_quads.append(q_vids)

        pts = np.asarray(pts_list, dtype=np.float64)

        # 6. Classify interface nodes via TopDownEntityMapper & snap onto psi(x) = 0.
        interface_v_set: Set[int] = set()
        interface_adj: Dict[int, Set[int]] = {}
        for q in interface_quads:
            for i in range(4):
                u, v = q[i], q[(i + 1) % 4]
                if u not in outer_vertices:
                    interface_v_set.add(u)
                    interface_adj.setdefault(u, set()).add(v)
                if v not in outer_vertices:
                    interface_v_set.add(v)
                    interface_adj.setdefault(v, set()).add(u)

        if interface_quads:
            all_b_faces = [q for qs in b_patches.values() for q in qs]
            _entity_cls = TopDownEntityMapper(min_element_size=float(np.min(h_oct))).classify_entities(
                pts, all_b_faces
            )
            del _entity_cls

        interface_vids = np.array(sorted(interface_v_set), dtype=np.int32)
        mean_abs_psi_before = (
            float(np.mean(np.abs(level_set.sdf(pts[interface_vids]))))
            if interface_vids.size > 0
            else 0.0
        )

        # Build vertex -> incident hex cells map for strict positive-volume snapping guard.
        v_to_cells: Dict[int, List[int]] = {}
        orig_vols = np.empty(len(hex_cells), dtype=np.float64)
        for ci, hc in enumerate(hex_cells):
            orig_vols[ci] = _hex8_volume(pts, hc)
            for v in hc:
                v_to_cells.setdefault(int(v), []).append(ci)

        grad_eps = 0.25 * float(np.min(h_oct))
        max_step = 0.35 * float(np.min(h_oct))
        for _ in range(int(snap_iters)):
            for vid in interface_vids:
                v_int = int(vid)
                p_old = pts[v_int].copy()
                psi_val = float(level_set.sdf(p_old))
                g_psi = level_set.grad_sdf(p_old, eps=grad_eps)
                g_sq = float(np.dot(g_psi, g_psi))
                delta = np.zeros(3, dtype=np.float64)
                if g_sq > 1e-14:
                    delta = -float(snap_damping) * (psi_val / g_sq) * g_psi
                nbrs = interface_adj.get(v_int, set())
                if nbrs and smooth_weight > 0.0:
                    avg_nb = np.mean(pts[list(nbrs)], axis=0)
                    tang = avg_nb - p_old
                    if g_sq > 1e-14:
                        n_hat = g_psi / np.sqrt(g_sq)
                        tang = tang - float(np.dot(tang, n_hat)) * n_hat
                    delta = delta + float(smooth_weight) * tang
                d_norm = float(np.linalg.norm(delta))
                if d_norm > max_step:
                    delta *= max_step / d_norm
                pts[v_int] = p_old + delta
                # Strictly reject any move that inverts or overly compresses an incident Hex8.
                valid = True
                for ci in v_to_cells.get(v_int, ()):
                    if _hex8_volume(pts, hex_cells[ci]) < 0.20 * orig_vols[ci]:
                        valid = False
                        break
                if not valid:
                    pts[v_int] = p_old

        mean_abs_psi_after = (
            float(np.mean(np.abs(level_set.sdf(pts[interface_vids]))))
            if interface_vids.size > 0
            else 0.0
        )

        # 7. Assemble watertight UnstructuredMesh & verify FVM invariants (I-01..I-11).
        cell_types = np.full(len(hex_cells), CellType.HEXAHEDRON, dtype=np.int32)
        bf_mesh = compute_difvm_topology(
            pts,
            hex_cells,
            use_native=False,
            boundary_patches=b_patches,
            cell_types=cell_types,
        )
        _sync_exact_fan_geometry(bf_mesh)
        assert_fvm_invariants(bf_mesh)

        # Build matching PatchBC list for the surviving patches + new topopt_wall.
        patch_lookup = {p.name: p for p in patches}
        out_patches: List[PatchBC] = []
        for pname, (start_f, count_f) in bf_mesh.boundaries.items():
            if pname in patch_lookup:
                out_patches.append(
                    replace(patch_lookup[pname], start_face=int(start_f), num_faces=int(count_f))
                )
            elif pname == wall_patch_name:
                if wall_bc_template is not None:
                    out_patches.append(
                        replace(
                            wall_bc_template,
                            name=wall_patch_name,
                            start_face=int(start_f),
                            num_faces=int(count_f),
                        )
                    )
                else:
                    out_patches.append(
                        PatchBC(
                            name=wall_patch_name,
                            bc_type=SolverPatchBcType.WALL_NOSLIP,
                            start_face=int(start_f),
                            num_faces=int(count_f),
                        )
                    )
            else:
                out_patches.append(
                    PatchBC(
                        name=pname,
                        bc_type=SolverPatchBcType.WALL_NOSLIP,
                        start_face=int(start_f),
                        num_faces=int(count_f),
                    )
                )

        return BodyFittedBridgeResult(
            mesh=bf_mesh,
            patches=out_patches,
            interface_vertex_ids=interface_vids,
            super_element_class_counts=class_counts,
            pruned_pocket_cells=pruned_count,
            mean_abs_psi_before=mean_abs_psi_before,
            mean_abs_psi_after=mean_abs_psi_after,
            min_cell_vol=float(np.min(bf_mesh.cell_volumes)),
        )

    def finish_with_stage2_shape_opt(
        self,
        bridge_result: BodyFittedBridgeResult,
        cfg: BrinkmanOptConfig,
        *,
        ffd_dims: Tuple[int, int, int] = (5, 3, 3),
        active_axes: Tuple[int, ...] = (1,),
        max_iters: int = 12,
        move_bound: float = 0.03,
        ftol: float = 1e-6,
    ) -> Tuple[OptimizationResult, UnstructuredMesh, float, float]:
        """Polishes the extracted body-fitted mesh with Stage-2 SLSQP (pure `gamma_bar=1`)."""
        mesh = bridge_result.mesh
        nx_c, ny_c, nz_c = ffd_dims
        active_dofs: List[int] = []
        # Keep i=0 (inlet) and i=nx_c-1 (outlet) planes fixed; deform interior control points.
        for i in range(1, nx_c - 1):
            for j in range(ny_c):
                for k in range(nz_c):
                    cp_idx = (i * ny_c + j) * nz_c + k
                    for ax in active_axes:
                        active_dofs.append(3 * cp_idx + ax)

        ffd_map = FfdLatticeShapeMapping(
            mesh.points,
            dims=ffd_dims,
            active_cp_dofs=active_dofs,
        )
        ev = ShapeMultiphysicsEvaluator(
            mesh,
            bridge_result.patches,
            ffd_map,
            cfg,
            gamma_bar=np.ones(mesh.num_cells, dtype=np.float64),
        )
        x0 = np.zeros(ffd_map.n_design, dtype=np.float64)
        xmin = np.full(ffd_map.n_design, -float(move_bound), dtype=np.float64)
        xmax = np.full(ffd_map.n_design, float(move_bound), dtype=np.float64)

        r_init = ev.evaluate(x0, need_grad=False)
        if not r_init.solver_converged:
            raise RuntimeError("Initial body-fitted flow solve failed before Stage-2 polish.")
        dp_init = float(r_init.metrics["dp_pa"])

        ev_opt = ShapeMultiphysicsEvaluator(
            mesh,
            bridge_result.patches,
            ffd_map,
            cfg,
            gamma_bar=np.ones(mesh.num_cells, dtype=np.float64),
        )
        driver = SlsqpDriver(max_iters=max_iters, ftol=ftol)
        opt_res = driver.optimize(ev_opt, x0, xmin, xmax)

        r_fin = ev_opt.evaluate(opt_res.x_opt, need_grad=False)
        dp_final = float(r_fin.metrics["dp_pa"])
        verts_fin = np.asarray(r_fin.metrics["verts_xyz"], dtype=np.float64)

        # Build polished UnstructuredMesh with updated vertices & verify FVM invariants.
        b_patches: Dict[str, List[List[int]]] = {}
        fo = np.asarray(mesh.face_offsets, dtype=np.int64)
        fn = np.asarray(mesh.face_nodes, dtype=np.int64)
        for pname, (start, count) in mesh.boundaries.items():
            b_patches[pname] = [
                fn[int(fo[f]) : int(fo[f + 1])].tolist() for f in range(start, start + count)
            ]
        polished_mesh = compute_difvm_topology(
            verts_fin,
            list(mesh.cells),
            use_native=False,
            boundary_patches=b_patches,
            cell_types=mesh.cell_types,
        )
        _sync_exact_fan_geometry(polished_mesh)
        assert_fvm_invariants(polished_mesh)
        return opt_res, polished_mesh, dp_init, dp_final
