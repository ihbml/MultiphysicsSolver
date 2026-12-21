"""Vectorized geometry, Jacobian validity, and FVM metric helpers for Strategy-C BL."""

from __future__ import annotations

from typing import Dict, List, Set, Tuple
import numpy as np


def precompute_bl_wedges(
    cap_faces: List[np.ndarray],
    cap_to_strand: Dict[int, int],
    n_layers: int,
    base_off: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Precompute wedge vertex indices (W, 6) and owning cap-face index (W,)."""
    wedges: List[Tuple[int, int, int, int, int, int]] = []
    face_ids: List[int] = []
    for fi, f_nodes in enumerate(cap_faces):
        m = len(f_nodes)
        s_ids = [cap_to_strand[int(v)] for v in f_nodes]
        for k in range(n_layers):
            bot = [base_off + s * n_layers + k for s in s_ids]
            top = [
                int(f_nodes[idx]) if k == n_layers - 1 else (base_off + s_ids[idx] * n_layers + k + 1)
                for idx in range(m)
            ]
            for j in range(1, m - 1):
                wedges.append((bot[0], bot[j + 1], bot[j], top[0], top[j + 1], top[j]))
                face_ids.append(fi)
    if not wedges:
        return np.empty((0, 6), dtype=np.int64), np.empty(0, dtype=np.int64)
    return np.asarray(wedges, dtype=np.int64), np.asarray(face_ids, dtype=np.int64)


def check_bl_stack_validity_vec(
    all_pts: np.ndarray,
    wedges: np.ndarray,
    wedge_face_ids: np.ndarray,
    cap_face_strands: List[List[int]],
) -> Tuple[bool, Set[int], float]:
    """Vectorized quadratic prism Jacobian bound (Snippet 25) and split-tet positivity check."""
    if len(wedges) == 0:
        return True, set(), 1.0
    p0, p1, p2 = all_pts[wedges[:, 0]], all_pts[wedges[:, 1]], all_pts[wedges[:, 2]]
    q0, q1, q2 = all_pts[wedges[:, 3]], all_pts[wedges[:, 4]], all_pts[wedges[:, 5]]

    a, b = p1 - p0, p2 - p0
    at, bt = q1 - q0, q2 - q0
    da, db = at - a, bt - b
    max_ab = (
        np.maximum(np.linalg.norm(a, axis=1), np.linalg.norm(at, axis=1))
        * np.maximum(np.linalg.norm(b, axis=1), np.linalg.norm(bt, axis=1))
    )

    def _det3(u: np.ndarray, v: np.ndarray, w: np.ndarray) -> np.ndarray:
        return np.einsum("ij,ij->i", u, np.cross(v, w))

    bound = np.ones(len(wedges), dtype=np.float64)
    for d in (q0 - p0, q1 - p1, q2 - p2):
        a_c = _det3(da, db, d)
        b_c = _det3(da, b, d) + _det3(a, db, d)
        c_c = _det3(a, b, d)
        m = np.minimum(c_c, a_c + b_c + c_c)
        pos_a = a_c > 0.0
        safe_2a = np.where(pos_a, 2.0 * a_c, 1.0)
        t_star = np.where(pos_a, -b_c / safe_2a, -1.0)
        in_int = pos_a & (t_star > 0.0) & (t_star < 1.0)
        if np.any(in_int):
            ts = t_star[in_int]
            m[in_int] = np.minimum(m[in_int], (a_c[in_int] * ts + b_c[in_int]) * ts + c_c[in_int])
        denom = max_ab * np.linalg.norm(d, axis=1)
        b_i = np.where(denom > 0.0, m / np.where(denom > 0.0, denom, 1.0), -1.0)
        np.minimum(bound, b_i, out=bound)

    tet0 = _det3(p1 - p0, p2 - p0, q0 - p0)
    tet1 = _det3(p2 - p1, q0 - p1, q1 - p1)
    tet2 = _det3(q0 - p2, q1 - p2, q2 - p2)
    bad_mask = (~np.isfinite(bound)) | (bound <= 1e-9) | (tet0 <= 1e-18) | (tet1 <= 1e-18) | (tet2 <= 1e-18)
    min_bound = float(np.min(bound[np.isfinite(bound)])) if np.any(np.isfinite(bound)) else -1.0
    if not np.any(bad_mask):
        return True, set(), min_bound
    bad_strands: Set[int] = set()
    for fi in np.unique(wedge_face_ids[bad_mask]).tolist():
        bad_strands.update(cap_face_strands[fi])
    return False, bad_strands, min_bound


def recompute_geometry_vec(
    points: np.ndarray,
    face_offsets: np.ndarray,
    face_nodes: np.ndarray,
    owner: np.ndarray,
    neighbour: np.ndarray,
    n_cells: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Newell triangle-fan geometry matching invariants.recompute_geometry_from_nodes."""
    pts = np.asarray(points, dtype=np.float64)
    n_faces = len(face_offsets) - 1
    sf = np.zeros((n_faces, 3), dtype=np.float64)
    cf = np.zeros((n_faces, 3), dtype=np.float64)
    cell_vol = np.zeros(n_cells, dtype=np.float64)
    cell_mom = np.zeros((n_cells, 3), dtype=np.float64)
    cell_ref = np.zeros((n_cells, 3), dtype=np.float64)
    cell_cnt = np.zeros(n_cells, dtype=np.int64)
    if n_faces <= 0 or n_cells <= 0:
        return sf, cf, cell_vol, cell_ref

    deg = face_offsets[1:] - face_offsets[:-1]
    groups: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for m in np.unique(deg):
        mi = int(m)
        if mi < 3:
            continue
        f_idx = np.flatnonzero(deg == mi)
        f_pts = pts[face_nodes[face_offsets[f_idx, None] + np.arange(mi, dtype=np.int64)[None, :]]]
        p0 = f_pts[:, 0:1, :]
        rel = f_pts - p0
        c_rel = rel.mean(axis=1, keepdims=True)
        d = rel - c_rel
        tri_s = 0.5 * np.cross(d, np.roll(d, -1, axis=1))
        tri_a = np.linalg.norm(tri_s, axis=2)
        tot_a = tri_a.sum(axis=1)
        sf[f_idx] = tri_s.sum(axis=1)
        tri_c = p0 + (c_rel + rel + np.roll(rel, -1, axis=1)) / 3.0
        ok_a = tot_a > 1e-30
        cf[f_idx] = np.where(
            ok_a[:, None],
            (tri_c * tri_a[:, :, None]).sum(axis=1) / np.where(ok_a, tot_a, 1.0)[:, None],
            p0[:, 0, :] + c_rel[:, 0, :],
        )
        groups.append((f_idx, tri_s, tri_c))

    valid_ow = (owner >= 0) & (owner < n_cells)
    valid_nb = (neighbour >= 0) & (neighbour < n_cells)
    np.add.at(cell_ref, owner[valid_ow], cf[valid_ow])
    np.add.at(cell_cnt, owner[valid_ow], 1)
    np.add.at(cell_ref, neighbour[valid_nb], cf[valid_nb])
    np.add.at(cell_cnt, neighbour[valid_nb], 1)
    nz = cell_cnt > 0
    cell_ref[nz] /= cell_cnt[nz, None]

    for f_idx, tri_s, tri_c in groups:
        ow_g, nb_g = owner[f_idx], neighbour[f_idx]
        m_ow = (ow_g >= 0) & (ow_g < n_cells)
        if np.any(m_ow):
            r0 = cell_ref[ow_g[m_ow]][:, None, :]
            tv = np.einsum("kmj,kmj->km", tri_c[m_ow] - r0, tri_s[m_ow]) / 3.0
            np.add.at(cell_vol, ow_g[m_ow], tv.sum(axis=1))
            np.add.at(cell_mom, ow_g[m_ow], ((0.25 * r0 + 0.75 * tri_c[m_ow]) * tv[:, :, None]).sum(axis=1))
        m_nb = (nb_g >= 0) & (nb_g < n_cells)
        if np.any(m_nb):
            r0 = cell_ref[nb_g[m_nb]][:, None, :]
            tv = -np.einsum("kmj,kmj->km", tri_c[m_nb] - r0, tri_s[m_nb]) / 3.0
            np.add.at(cell_vol, nb_g[m_nb], tv.sum(axis=1))
            np.add.at(cell_mom, nb_g[m_nb], ((0.25 * r0 + 0.75 * tri_c[m_nb]) * tv[:, :, None]).sum(axis=1))

    nz_v = np.abs(cell_vol)[:, None] > 1e-30
    cell_cc = np.where(nz_v, cell_mom / np.where(nz_v, cell_vol[:, None], 1.0), cell_ref)
    return sf, cf, cell_vol, cell_cc


def split_nonplanar_quad(
    pts: np.ndarray,
    quad: Tuple[int, int, int, int],
    warp_tol: float = 0.1,
) -> List[np.ndarray]:
    """Return [quad] if planar within warp_tol, else 2 triangles along the shorter diagonal."""
    p0, p1, p2, p3 = pts[quad[0]], pts[quad[1]], pts[quad[2]], pts[quad[3]]
    e01, e02, e03 = p1 - p0, p2 - p0, p3 - p0
    n = np.cross(e01, e02) + np.cross(e02, e03)
    n_len = float(np.linalg.norm(n))
    if n_len > 1e-30:
        dist = abs(float(np.dot(e03, n))) / n_len
        if dist <= warp_tol * np.sqrt(0.5 * n_len):
            return [np.array(quad, dtype=np.int64)]
    d02 = float(np.dot(e02, e02))
    d13 = float(np.dot(p3 - p1, p3 - p1))
    if d02 <= d13:
        return [
            np.array((quad[0], quad[1], quad[2]), dtype=np.int64),
            np.array((quad[0], quad[2], quad[3]), dtype=np.int64),
        ]
    return [
        np.array((quad[0], quad[1], quad[3]), dtype=np.int64),
        np.array((quad[1], quad[2], quad[3]), dtype=np.int64),
    ]


def compute_fvm_metrics(
    sf: np.ndarray,
    cf: np.ndarray,
    cell_cc: np.ndarray,
    owner: np.ndarray,
    neighbour: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute vectorized non-orthogonal decomposition, angle, skewness, and stabilization mask."""
    n_faces = len(sf)
    delta_f = np.zeros((n_faces, 3), dtype=np.float64)
    k_f = np.zeros((n_faces, 3), dtype=np.float64)
    non_ortho = np.zeros(n_faces, dtype=np.float64)
    skewness = np.zeros(n_faces, dtype=np.float64)
    stab_mask = np.zeros(n_faces, dtype=np.int32)

    int_mask = neighbour >= 0
    if np.any(int_mask):
        idx_i = np.where(int_mask)[0]
        ow_i, nb_i, s_i = owner[idx_i], neighbour[idx_i], sf[idx_i]
        df = cell_cc[nb_i] - cell_cc[ow_i]
        sf_dot_df = np.einsum("ij,ij->i", s_i, df)
        valid = sf_dot_df > 1e-15
        delta = np.where(
            valid[:, None],
            df * (np.einsum("ij,ij->i", s_i, s_i) / np.where(valid, sf_dot_df, 1.0))[:, None],
            s_i,
        )
        delta_f[idx_i] = delta
        k_f[idx_i] = np.where(valid[:, None], s_i - delta, 0.0)

        s_norm, df_norm = np.linalg.norm(s_i, axis=1), np.linalg.norm(df, axis=1)
        theta = np.degrees(np.arccos(np.clip(sf_dot_df / np.maximum(s_norm * df_norm, 1e-30), -1.0, 1.0)))
        non_ortho[idx_i] = np.where((s_norm > 1e-15) & (df_norm > 1e-15), theta, 0.0)

        nf = s_i / np.maximum(s_norm, 1e-30)[:, None]
        df_dot_nf = np.einsum("ij,ij->i", df, nf)
        t_proj = np.einsum("ij,ij->i", cf[idx_i] - cell_cc[ow_i], nf) / np.where(np.abs(df_dot_nf) > 1e-15, df_dot_nf, 1.0)
        skew = np.linalg.norm(cf[idx_i] - (cell_cc[ow_i] + df * t_proj[:, None]), axis=1) / np.maximum(df_norm, 1e-30)
        skew = np.where((np.abs(df_dot_nf) > 1e-15) & (df_norm > 1e-15), skew, 0.0)
        skewness[idx_i] = skew

        mask_i = np.zeros(len(idx_i), dtype=np.int32)
        mask_i[(theta >= 40.0) | (skew >= 0.4)] = 1
        mask_i[(theta >= 65.0) | (skew >= 0.7)] = 2
        mask_i[(theta >= 75.0) | (skew >= 1.0) | (~valid)] = 3
        stab_mask[idx_i] = mask_i

    bnd_mask = ~int_mask
    if np.any(bnd_mask):
        delta_f[bnd_mask] = cf[bnd_mask] - cell_cc[owner[bnd_mask]]
    return delta_f, k_f, non_ortho, skewness, stab_mask
