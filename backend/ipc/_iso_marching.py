"""_iso_marching.py
================
Exact unstructured polyhedral Marching Tetrahedra helper used by `post.isosurface`.
Decomposes active polyhedral cells into sub-tetrahedra `(cell_centre, face_centre, v_a, v_b)`
with canonical virtual vertex IDs for crack-free topological edge sharing.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np


def cell_to_vertex_and_face_scalars(mesh: Any, cell_vals: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Interpolate cell-centred scalars to mesh vertices (IDW) and face centres."""
    n_pts = int(mesh.n_points)
    n_int = int(mesh.n_internal_faces)
    owner = np.asarray(mesh.owner, dtype=np.int64)
    nb = np.asarray(mesh.neighbour, dtype=np.int64)
    fo = np.asarray(mesh.face_offsets, dtype=np.int64)
    fn = np.asarray(mesh.face_nodes, dtype=np.int64)
    pts = np.asarray(mesh.points, dtype=np.float64)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)

    f_vals = cell_vals[owner].copy()
    if n_int > 0:
        f_vals[:n_int] = 0.5 * (cell_vals[owner[:n_int]] + cell_vals[nb[:n_int]])

    v_sum = np.zeros(n_pts, dtype=np.float64)
    v_w = np.zeros(n_pts, dtype=np.float64)
    face_lens = np.diff(fo)
    rep_owner = np.repeat(owner, face_lens)
    d_own = 1.0 / np.maximum(np.linalg.norm(pts[fn] - cc[rep_owner], axis=1), 1e-12)
    np.add.at(v_sum, fn, d_own * cell_vals[rep_owner])
    np.add.at(v_w, fn, d_own)
    if n_int > 0:
        int_lens = face_lens[:n_int]
        fn_int = fn[: int(fo[n_int])]
        rep_nb = np.repeat(nb[:n_int], int_lens)
        d_nb = 1.0 / np.maximum(np.linalg.norm(pts[fn_int] - cc[rep_nb], axis=1), 1e-12)
        np.add.at(v_sum, fn_int, d_nb * cell_vals[rep_nb])
        np.add.at(v_w, fn_int, d_nb)

    v_vals = np.where(v_w > 0.0, v_sum / np.maximum(v_w, 1e-30), 0.0)
    return v_vals, f_vals


def compute_vertex_normals(verts: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Compute area-weighted unit vertex normals for a triangulated surface."""
    if len(verts) == 0:
        return np.zeros((0, 3), dtype=np.float32)
    vn = np.zeros((len(verts), 3), dtype=np.float64)
    if len(tris) > 0:
        v0 = verts[tris[:, 0]]
        fn = np.cross(verts[tris[:, 1]] - v0, verts[tris[:, 2]] - v0)
        np.add.at(vn, tris[:, 0], fn)
        np.add.at(vn, tris[:, 1], fn)
        np.add.at(vn, tris[:, 2], fn)
    lens = np.linalg.norm(vn, axis=1, keepdims=True)
    lens[lens < 1e-15] = 1.0
    return (vn / lens).astype(np.float32)


def extract_unstructured_isosurfaces(
    mesh: Any,
    iso_cell: np.ndarray,
    iso_values: Sequence[float],
    col_cell: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return `(verts_f64, normals_f32, tris_u32, face_group_u32, vertex_color_f32)`."""
    v_iso, f_iso = cell_to_vertex_and_face_scalars(mesh, iso_cell)
    has_col = col_cell is not None
    v_col, f_col = cell_to_vertex_and_face_scalars(mesh, col_cell) if has_col else (None, None)

    n_pts = int(mesh.n_points)
    n_faces = int(mesh.n_faces)
    n_cells = int(mesh.n_cells)
    n_int = int(mesh.n_internal_faces)
    pts = np.asarray(mesh.points, dtype=np.float64)
    fc = np.asarray(mesh.face_centres, dtype=np.float64)
    cc = np.asarray(mesh.cell_centres, dtype=np.float64)
    fo = np.asarray(mesh.face_offsets, dtype=np.int64)
    fn = np.asarray(mesh.face_nodes, dtype=np.int64)
    owner = np.asarray(mesh.owner, dtype=np.int64)
    nb = np.asarray(mesh.neighbour, dtype=np.int64)

    cell_faces: List[List[int]] = [[] for _ in range(n_cells)]
    for f_i in range(n_faces):
        cell_faces[int(owner[f_i])].append(f_i)
        if f_i < n_int:
            cell_faces[int(nb[f_i])].append(f_i)

    verts_out: List[List[float]] = []
    cols_out: List[float] = []
    tris_out: List[Tuple[int, int, int]] = []
    fgrp_out: List[int] = []
    edge_vmap: Dict[Tuple[int, int, int], int] = {}

    def _edge_vertex(
        iso_idx: int,
        iso_val: float,
        id_a: int,
        p_a: np.ndarray,
        s_a: float,
        c_a: float,
        id_b: int,
        p_b: np.ndarray,
        s_b: float,
        c_b: float,
    ) -> int:
        key = (id_a, id_b, iso_idx) if id_a < id_b else (id_b, id_a, iso_idx)
        cached = edge_vmap.get(key)
        if cached is not None:
            return cached
        denom = s_b - s_a
        t = 0.5 if abs(denom) < 1e-20 else float(np.clip((iso_val - s_a) / denom, 0.0, 1.0))
        p = p_a + t * (p_b - p_a)
        vid = len(verts_out)
        verts_out.append([float(p[0]), float(p[1]), float(p[2])])
        if has_col:
            cols_out.append(float(c_a + t * (c_b - c_a)))
        edge_vmap[key] = vid
        return vid

    def _emit_tri(va: int, vb: int, vc: int, iso_idx: int, grad_hint: np.ndarray) -> None:
        if va == vb or vb == vc or vc == va:
            return
        pa = np.asarray(verts_out[va])
        pb = np.asarray(verts_out[vb])
        pc = np.asarray(verts_out[vc])
        nrm = np.cross(pb - pa, pc - pa)
        if float(np.dot(nrm, nrm)) < 1e-30:
            return
        if float(np.dot(nrm, grad_hint)) < 0.0:
            vb, vc = vc, vb
        tris_out.append((va, vb, vc))
        fgrp_out.append(iso_idx)

    for c_i in range(n_cells):
        c_faces = cell_faces[c_i]
        if not c_faces:
            continue
        c_val = float(iso_cell[c_i])
        c_col = float(col_cell[c_i]) if col_cell is not None else 0.0
        c_min = c_val
        c_max = c_val
        for f_i in c_faces:
            fv = float(f_iso[f_i])
            if fv < c_min:
                c_min = fv
            if fv > c_max:
                c_max = fv
            for vi in fn[int(fo[f_i]) : int(fo[f_i + 1])]:
                vv = float(v_iso[int(vi)])
                if vv < c_min:
                    c_min = vv
                if vv > c_max:
                    c_max = vv
        active_isos = [(idx, float(iv)) for idx, iv in enumerate(iso_values) if c_min <= float(iv) <= c_max]
        if not active_isos:
            continue

        pc = cc[c_i]
        id_c = n_pts + n_faces + c_i
        for f_i in c_faces:
            pf = fc[f_i]
            id_f = n_pts + f_i
            sf = float(f_iso[f_i])
            cf = float(f_col[f_i]) if f_col is not None else 0.0
            f_nodes = fn[int(fo[f_i]) : int(fo[f_i + 1])]
            nn_f = len(f_nodes)
            if nn_f < 3:
                continue
            for k in range(nn_f):
                ia = int(f_nodes[k])
                ib = int(f_nodes[(k + 1) % nn_f])
                t_ids = (id_c, id_f, ia, ib)
                t_pts = (pc, pf, pts[ia], pts[ib])
                t_s = (c_val, sf, float(v_iso[ia]), float(v_iso[ib]))
                t_c = (
                    (c_col, cf, float(v_col[ia]), float(v_col[ib]))
                    if v_col is not None
                    else (0.0, 0.0, 0.0, 0.0)
                )
                for iso_idx, iso_val in active_isos:
                    ins = [m for m in range(4) if t_s[m] > iso_val]
                    outs = [m for m in range(4) if t_s[m] <= iso_val]
                    if not ins or not outs:
                        continue
                    p_in = sum((t_pts[m] for m in ins), np.zeros(3)) / len(ins)
                    p_out = sum((t_pts[m] for m in outs), np.zeros(3)) / len(outs)
                    grad_hint = p_out - p_in

                    def _ev(m1: int, m2: int) -> int:
                        return _edge_vertex(
                            iso_idx,
                            iso_val,
                            t_ids[m1],
                            t_pts[m1],
                            t_s[m1],
                            t_c[m1],
                            t_ids[m2],
                            t_pts[m2],
                            t_s[m2],
                            t_c[m2],
                        )

                    if len(ins) == 1:
                        a = ins[0]
                        b, c, d = outs
                        _emit_tri(_ev(a, b), _ev(a, c), _ev(a, d), iso_idx, grad_hint)
                    elif len(ins) == 3:
                        a = outs[0]
                        b, c, d = ins
                        _emit_tri(_ev(a, b), _ev(a, c), _ev(a, d), iso_idx, grad_hint)
                    else:
                        a, b = ins
                        c, d = outs
                        q0, q1, q2, q3 = _ev(a, c), _ev(a, d), _ev(b, d), _ev(b, c)
                        _emit_tri(q0, q1, q2, iso_idx, grad_hint)
                        _emit_tri(q0, q2, q3, iso_idx, grad_hint)

    v_arr = np.asarray(verts_out, dtype=np.float64).reshape(-1, 3) if verts_out else np.zeros((0, 3), dtype=np.float64)
    t_arr = np.asarray(tris_out, dtype=np.uint32).reshape(-1, 3) if tris_out else np.zeros((0, 3), dtype=np.uint32)
    fg_arr = np.asarray(fgrp_out, dtype=np.uint32)
    vn_arr = compute_vertex_normals(v_arr, t_arr)
    col_arr = np.asarray(cols_out, dtype=np.float32) if cols_out else np.zeros(len(v_arr), dtype=np.float32)
    return v_arr, vn_arr, t_arr, fg_arr, col_arr
