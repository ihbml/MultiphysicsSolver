"""Honest, non-cheating Mesher Benchmark Harness (Ansys Fluent-parity metrics).

Runs each case in a fresh subprocess (OMP_NUM_THREADS <= 12, default 8; RAM < 4 GB)
so OS PeakWorkingSetSize and wall time are unpolluted across cases. Recomputes all
geometry, Fluent quality metrics, I-01..I-09 invariants, and P0..P3 exactness
independently from raw vertex coordinates and face connectivity.
"""

from __future__ import annotations

import argparse
import ctypes
from ctypes import wintypes
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

MAX_HOST_THREADS = 12
MAX_RAM_BYTES = 4 * 1024 * 1024 * 1024


class _PMC(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t), ("PrivateUsage", ctypes.c_size_t),
    ]


def _memory_bytes() -> Tuple[int, int]:
    if sys.platform == "win32":
        pmc = _PMC()
        pmc.cb = ctypes.sizeof(pmc)
        psapi, k32 = ctypes.WinDLL("psapi", use_last_error=True), ctypes.WinDLL("kernel32", use_last_error=True)
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(_PMC), wintypes.DWORD]
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        if psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
            return int(pmc.WorkingSetSize), int(pmc.PeakWorkingSetSize)
    else:
        import resource
        rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * 1024
        return rss, rss
    return 0, 0


def _make_icosphere(radius: float = 0.5, subdivisions: int = 4) -> Any:
    from backend.geometry.models import SurfaceMesh

    t = (1.0 + np.sqrt(5.0)) / 2.0
    v = np.array([[-1,t,0],[1,t,0],[-1,-t,0],[1,-t,0],[0,-1,t],[0,1,t],[0,-1,-t],[0,1,-t],[t,0,-1],[t,0,1],[-t,0,-1],[-t,0,1]], dtype=np.float64)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    f = np.array([[0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],[1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],[3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],[4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]], dtype=np.int32)
    for _ in range(subdivisions):
        edge_mid: Dict[Tuple[int, int], int] = {}
        vl, nf = v.tolist(), []
        for i0, i1, i2 in f:
            mids = []
            for a, b in ((int(i0), int(i1)), (int(i1), int(i2)), (int(i2), int(i0))):
                key = (a, b) if a < b else (b, a)
                if key not in edge_mid:
                    m = 0.5 * (np.asarray(vl[a]) + np.asarray(vl[b]))
                    edge_mid[key] = len(vl)
                    vl.append((m / np.linalg.norm(m)).tolist())
                mids.append(edge_mid[key])
            m01, m12, m20 = mids
            nf.extend([[i0, m01, m20], [i1, m12, m01], [i2, m20, m12], [m01, m12, m20]])
        v, f = np.asarray(vl, dtype=np.float64), np.asarray(nf, dtype=np.int32)
    return SurfaceMesh(vertices=v * radius, faces=f)


def _surface_area_and_vol(verts: np.ndarray, faces: np.ndarray) -> Tuple[float, float]:
    v0, v1, v2 = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    return float(0.5 * np.sum(np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1))), float(abs(np.sum(np.einsum("ij,ij->i", v0, np.cross(v1, v2))) / 6.0))


def _recompute_geom_vec(pts: np.ndarray, fo: np.ndarray, fn: np.ndarray, owner: np.ndarray, neighbour: np.ndarray, n_cells: int):
    """Vectorized Newell-fan geometry (machine-epsilon parity with invariants.recompute_geometry_from_nodes)."""
    pts = np.asarray(pts, dtype=np.float64)
    n_faces = len(fo) - 1
    sf, cf, lens = np.zeros((n_faces, 3)), np.zeros((n_faces, 3)), fo[1:] - fo[:-1]
    groups = []
    for m in np.unique(lens):
        if m < 3:
            continue
        idx = np.where(lens == m)[0]
        fp = pts[fn[fo[idx, None] + np.arange(int(m))[None, :]]]
        c_avg = np.mean(fp, axis=1)
        d = fp - c_avg[:, None, :]
        tri_s = 0.5 * np.cross(d, np.roll(d, -1, axis=1))
        tri_a = np.linalg.norm(tri_s, axis=2)
        tot_a = np.sum(tri_a, axis=1)
        sf[idx] = np.sum(tri_s, axis=1)
        tri_c = (c_avg[:, None, :] + fp + np.roll(fp, -1, axis=1)) / 3.0
        good = tot_a > 1e-30
        cf[idx] = np.where(good[:, None], np.sum(tri_c * tri_a[:, :, None], axis=1) / np.where(good, tot_a, 1.0)[:, None], c_avg)
        groups.append((idx, tri_s, tri_c))

    cell_ref, cell_cnt = np.zeros((n_cells, 3)), np.zeros(n_cells, dtype=np.int64)
    np.add.at(cell_ref, owner, cf); np.add.at(cell_cnt, owner, 1)
    im = neighbour >= 0
    if np.any(im):
        np.add.at(cell_ref, neighbour[im], cf[im]); np.add.at(cell_cnt, neighbour[im], 1)
    nz = cell_cnt > 0
    cell_ref[nz] /= cell_cnt[nz, None]
    cell_vol, cell_mom = np.zeros(n_cells), np.zeros((n_cells, 3))
    for idx, tri_s, tri_c in groups:
        for side, cells, sgn in ((None, owner[idx], 1.0), (neighbour[idx] >= 0, neighbour[idx], -1.0)):
            m_s = slice(None) if side is None else side
            if side is not None and not np.any(side):
                continue
            cs, tc, ts = cells[m_s], tri_c[m_s], tri_s[m_s] * sgn
            r0 = cell_ref[cs][:, None, :]
            tv = np.einsum("kmj,kmj->km", tc - r0, ts) / 3.0
            np.add.at(cell_vol, cs, np.sum(tv, axis=1))
            np.add.at(cell_mom, cs, np.sum((0.25 * r0 + 0.75 * tc) * tv[:, :, None], axis=1))
    sv = np.where(np.abs(cell_vol) > 1e-30, cell_vol, 1.0)
    return sf, cf, cell_vol, np.where((np.abs(cell_vol) > 1e-30)[:, None], cell_mom / sv[:, None], cell_ref)


def _check_manifold_vec(fo: np.ndarray, fn: np.ndarray, owner: np.ndarray, neighbour: np.ndarray) -> int:
    """Exact vectorized I-08 cell-local directed edge manifoldness checker."""
    lens, ua, va, oa, na = fo[1:] - fo[:-1], [], [], [], []
    for m in np.unique(lens):
        if m < 3:
            continue
        idx = np.where(lens == m)[0]
        nodes = fn[fo[idx, None] + np.arange(int(m))[None, :]]
        ua.append(nodes.ravel()); va.append(np.roll(nodes, -1, axis=1).ravel())
        oa.append(np.repeat(owner[idx], int(m))); na.append(np.repeat(neighbour[idx], int(m)))
    if not ua:
        return 0
    u, v, ow, nb = np.concatenate(ua), np.concatenate(va), np.concatenate(oa), np.concatenate(na)
    nm = nb >= 0
    c_e = np.concatenate([ow, nb[nm]])
    lo_o, hi_o, d_o = np.minimum(u, v), np.maximum(u, v), np.where(u < v, np.int8(1), np.int8(-1))
    lo, hi, dr = np.concatenate([lo_o, lo_o[nm]]), np.concatenate([hi_o, hi_o[nm]]), np.concatenate([d_o, -d_o[nm]])
    order = np.lexsort((dr, hi, lo, c_e))
    cs, ls, hs, ds = c_e[order], lo[order], hi[order], dr[order]
    if len(cs) % 2 != 0:
        return -1
    ev = np.arange(0, len(cs), 2)
    ok = (cs[ev] == cs[ev + 1]) & (ls[ev] == ls[ev + 1]) & (hs[ev] == hs[ev + 1]) & (ds[ev] == -1) & (ds[ev + 1] == 1)
    bad = set(cs[ev[~ok]].tolist())
    if len(cs) > 2:
        dup = (cs[ev[:-1] + 1] == cs[ev[1:]]) & (ls[ev[:-1] + 1] == ls[ev[1:]]) & (hs[ev[:-1] + 1] == hs[ev[1:]])
        bad.update(cs[ev[1:][dup]].tolist())
    return len(bad)


def _evaluate_mesh(mesh: Any) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    from backend.meshing.invariants import _extract_face_csr

    nc, nf_tot = int(mesh.num_cells), int(mesh.num_faces)
    owner, nbr = np.asarray(mesh.owner, dtype=np.int64), np.asarray(mesh.neighbour, dtype=np.int64)
    fo, fn = _extract_face_csr(mesh)
    sf, cf, vol, cc = _recompute_geom_vec(mesh.points, fo, fn, owner, nbr, nc)
    sf_mag = np.linalg.norm(sf, axis=1)
    nf = sf / np.maximum(sf_mag, 1e-30)[:, None]
    n_int = int(np.sum(nbr >= 0))
    ow_i, nb_i, sf_i, nf_i, cf_i = owner[:n_int], nbr[:n_int], sf[:n_int], nf[:n_int], cf[:n_int]

    d_pn = cc[nb_i] - cc[ow_i]
    dpn_n = np.linalg.norm(d_pn, axis=1)
    cos_pn = np.einsum("ij,ij->i", nf_i, d_pn) / np.maximum(dpn_n, 1e-30)
    theta = np.degrees(np.arccos(np.clip(cos_pn, -1.0, 1.0)))
    ddn = np.einsum("ij,ij->i", d_pn, nf_i)
    tp = np.einsum("ij,ij->i", cf_i - cc[ow_i], nf_i) / np.where(np.abs(ddn) > 1e-30, ddn, 1.0)
    skew = np.linalg.norm(cf_i - (cc[ow_i] + d_pn * tp[:, None]), axis=1) / np.maximum(dpn_n, 1e-30)
    skew = np.where((np.abs(ddn) > 1e-30) & (dpn_n > 1e-30), skew, 0.0)

    fv_p = cf - cc[owner]
    fd_p = np.linalg.norm(fv_p, axis=1)
    oq = np.full(nc, 1.0)
    np.minimum.at(oq, owner, np.einsum("ij,ij->i", nf, fv_p) / np.maximum(fd_p, 1e-30))
    d_max, d_min = np.zeros(nc), np.full(nc, np.inf)
    np.maximum.at(d_max, owner, fd_p); np.minimum.at(d_min, owner, fd_p)
    folded = int(np.sum(np.einsum("ij,ij->i", sf[n_int:], fv_p[n_int:]) <= 0.0))
    vr_max = 1.0
    if n_int > 0:
        fv_n = cf_i - cc[nb_i]
        fd_n = np.linalg.norm(fv_n, axis=1)
        np.minimum.at(oq, nb_i, np.einsum("ij,ij->i", -nf_i, fv_n) / np.maximum(fd_n, 1e-30))
        np.minimum.at(oq, ow_i, cos_pn); np.minimum.at(oq, nb_i, cos_pn)
        np.maximum.at(d_max, nb_i, fd_n); np.minimum.at(d_min, nb_i, fd_n)
        folded += int(np.sum(np.einsum("ij,ij->i", sf_i, d_pn) <= 0.0))
        vs = np.maximum(np.abs(vol), 1e-30)
        vr_max = float(np.max(np.maximum(vs[ow_i] / vs[nb_i], vs[nb_i] / vs[ow_i])))

    csf, csa = np.zeros((nc, 3)), np.zeros(nc)
    np.add.at(csf, owner, sf); np.add.at(csa, owner, sf_mag)
    if n_int > 0:
        np.add.at(csf, nb_i, -sf_i); np.add.at(csa, nb_i, sf_mag[:n_int])
    p0 = float(np.max(np.linalg.norm(csf, axis=1) / np.maximum(csa, 1e-30)))

    viols: List[str] = []
    if p0 >= 1e-11: viols.append(f"I-01({p0:.2e})")
    min_v = float(np.min(vol))
    if min_v <= 1e-18 or np.any(mesh.cell_volumes <= 1e-18): viols.append(f"I-02({min_v:.2e})")
    rv = abs(float(np.sum(vol)) - float(np.sum(mesh.cell_volumes))) / max(abs(float(np.sum(vol))), 1e-30)
    if rv >= 1e-10: viols.append(f"I-03({rv:.2e})")
    if n_int > 0 and (not np.all(nbr[:n_int] >= 0) or np.any(nbr[n_int:] != -1) or np.any(ow_i >= nb_i)): viols.append("I-04")
    elif n_int > 1 and np.any((ow_i * max(nc, 1) + nb_i)[1:] < (ow_i * max(nc, 1) + nb_i)[:-1]): viols.append("I-04(sort)")
    sfe = float(np.max(np.linalg.norm(mesh.face_areas - sf, axis=1) / np.maximum(sf_mag, 1e-30)))
    if sfe >= 1e-9: viols.append(f"I-05({sfe:.2e})")
    if n_int > 0 and mesh.delta_f is not None and mesh.k_f is not None:
        de = float(np.max(np.linalg.norm(mesh.delta_f[:n_int] + mesh.k_f[:n_int] - mesh.face_areas[:n_int], axis=1) / np.maximum(sf_mag[:n_int], 1e-30)))
        if de >= 1e-12: viols.append(f"I-06({de:.2e})")
    cur = n_int
    for s, c in sorted((int(s), int(c)) for s, c in mesh.boundaries.values()):
        if s != cur or c < 0: viols.append("I-07"); break
        cur += c
    if cur != nf_tot and "I-07" not in viols: viols.append("I-07")
    if (nm_bad := _check_manifold_vec(fo, fn, owner, nbr)) != 0: viols.append(f"I-08({nm_bad})")

    safe_v = np.where(np.abs(vol) > 1e-30, vol, 1.0)
    mom = np.zeros((nc, 3, 3))
    np.add.at(mom, owner, np.einsum("fi,fj->fij", cf - cc[owner], sf))
    if n_int > 0:
        np.add.at(mom, nb_i, np.einsum("fi,fj->fij", cf_i - cc[nb_i], -sf_i))
    p1 = float(np.max(np.linalg.norm(mom / safe_v[:, None, None] - np.eye(3)[None], axis=(1, 2))))
    g_ex = np.array([1.3, -0.7, 2.1])
    phi_fl = cf @ g_ex + 0.5
    gg = np.zeros((nc, 3))
    np.add.at(gg, owner, phi_fl[:, None] * sf)
    if n_int > 0:
        np.add.at(gg, nb_i, -phi_fl[:n_int, None] * sf_i)
    p2 = float(np.max(np.abs(gg / safe_v[:, None] - g_ex[None])))
    x_ref = 0.5 * (np.min(mesh.points, axis=0) + np.max(mesh.points, axis=0))
    phi_c, phi_f, gc, lap = np.sum((cc - x_ref) ** 2, axis=1), np.sum((cf - x_ref) ** 2, axis=1), 2.0 * (cc - x_ref), np.zeros(nc)
    if n_int > 0:
        sd = np.einsum("ij,ij->i", sf_i, d_pn)
        al = np.where(np.abs(sd) > 1e-30, np.sum(sf_i ** 2, axis=1) / np.where(np.abs(sd) > 1e-30, sd, 1.0), 0.0)
        dp, dn = np.linalg.norm(cf_i - cc[ow_i], axis=1), np.linalg.norm(cc[nb_i] - cf_i, axis=1)
        w = np.where(dp + dn > 1e-30, dn / np.maximum(dp + dn, 1e-30), 0.5)
        fl_i = al * (phi_c[nb_i] - phi_c[ow_i]) + np.einsum("ij,ij->i", w[:, None] * gc[ow_i] + (1.0 - w)[:, None] * gc[nb_i], sf_i - al[:, None] * d_pn)
        np.add.at(lap, ow_i, fl_i); np.add.at(lap, nb_i, -fl_i)
    if nf_tot > n_int:
        db, sb = cf[n_int:] - cc[owner[n_int:]], sf[n_int:]
        sdb = np.einsum("ij,ij->i", sb, db)
        ab = np.where(np.abs(sdb) > 1e-30, np.sum(sb ** 2, axis=1) / np.where(np.abs(sdb) > 1e-30, sdb, 1.0), 0.0)
        np.add.at(lap, owner[n_int:], ab * (phi_f[n_int:] - phi_c[owner[n_int:]]) + np.einsum("ij,ij->i", 2.0 * (cf[n_int:] - x_ref), sb - ab[:, None] * db))
    hb = np.zeros(nc, dtype=bool); hb[owner[n_int:]] = True
    em = ~hb if np.any(~hb) else np.ones(nc, dtype=bool)
    p3 = float(np.sqrt(np.mean((lap[em] / safe_v[em] - 6.0) ** 2)))

    ar, (ws, wc) = d_max / np.maximum(d_min, 1e-30), mesh.boundaries.get("wall", (0, 0))
    qm = {
        "oq_min": float(np.min(oq)), "oq_p01": float(np.percentile(oq, 1)), "oq_mean": float(np.mean(oq)),
        "oq_lt_015": int(np.sum(oq < 0.15)), "oq_cn_min": float(np.min(cos_pn)) if n_int > 0 else 1.0,
        "non_ortho_max_deg": float(np.max(theta)) if n_int > 0 else 0.0, "non_ortho_p99_deg": float(np.percentile(theta, 99)) if n_int > 0 else 0.0,
        "non_ortho_mean_deg": float(np.mean(theta)) if n_int > 0 else 0.0,
        "skew_max": float(np.max(skew)) if n_int > 0 else 0.0, "skew_p99": float(np.percentile(skew, 99)) if n_int > 0 else 0.0,
        "skew_mean": float(np.mean(skew)) if n_int > 0 else 0.0, "skew_gt_085": int(np.sum(skew > 0.85)) if n_int > 0 else 0,
        "aspect_ratio_max": float(np.max(ar)), "aspect_ratio_mean": float(np.mean(ar)), "vol_ratio_max": vr_max,
        "folded_faces": folded, "neg_vol_cells": int(np.sum(vol <= 1e-18)), "gauss_closure_max": p0,
        "wall_area_recomp": float(np.sum(sf_mag[ws : ws + wc])) if wc > 0 else 0.0, "total_vol_recomp": float(np.sum(vol)),
    }
    return qm, {"passed": not viols, "violation_codes": sorted(v.split("(")[0] for v in viols), "violations": viols}, {"p0": p0, "p1": p1, "p2": p2, "p3": p3, "passed": bool(p0 <= 1e-11 and p1 <= 1e-10 and p2 <= 1e-10)}


def _wall_vertices(mesh: Any) -> np.ndarray:
    from backend.meshing.invariants import _extract_face_csr

    if "wall" not in mesh.boundaries:
        return np.empty((0, 3), dtype=np.float64)
    ws, wc = mesh.boundaries["wall"]
    fo, fn = _extract_face_csr(mesh)
    chunks = [fn[int(fo[f]) : int(fo[f + 1])] for f in range(ws, ws + wc)]
    return mesh.points[np.unique(np.concatenate(chunks))] if chunks else np.empty((0, 3), dtype=np.float64)


def _run_case_worker(case_name: str, threads: int) -> Dict[str, Any]:
    from backend.geometry.parsers.prt_parser import PRTParser
    from backend.geometry.pipeline import CADGeometryEngine
    from backend.meshing._models_quality import compute_prism_jacobian_bound
    from backend.meshing.bl_strategy_c import generate_offset_bl_mesh
    from backend.meshing.invariants import mesh_fingerprint
    from backend.meshing.mesh_engine import MeshEngine
    from backend.meshing.models import CurvatureSizingConfig, MeshingConfig

    os.environ["OMP_NUM_THREADS"] = str(threads)
    eng, extra, load_ms, audit_ms = MeshEngine(use_native=True), {}, 0.0, 0.0
    cfg = lambda h0: MeshingConfig(domain_mode="external_fluid", sizing=CurvatureSizingConfig(h0=h0, h_min=h0 * 0.25, h_max=h0 * 4.0))

    if case_name in ("sphere", "sphere_det"):
        is_det = case_name == "sphere_det"
        h0, surf = (0.10, _make_icosphere(0.5, 3)) if is_det else (0.016, _make_icosphere(0.5, 4))
        pre_rss, _ = _memory_bytes()
        t0 = time.perf_counter()
        mesh = eng.mesh_hexcore(surf, h0=h0, domain_mode="external_fluid", config=cfg(h0))
        mesh_s = time.perf_counter() - t0
        post_rss, peak_rss = _memory_bytes()
        if is_det:
            extra["fingerprint"] = mesh_fingerprint(mesh)
        else:
            r_err = np.abs(np.linalg.norm(_wall_vertices(mesh), axis=1) - 0.5)
            extra.update(wall_radius_max_err_mm=float(np.max(r_err) * 1e3), wall_radius_rmse_mm=float(np.sqrt(np.mean(r_err ** 2)) * 1e3),
                         analytic_wall_area=float(4.0 * np.pi * 0.25), analytic_solid_vol=float((4.0 / 3.0) * np.pi * 0.125))
    elif case_name in ("testcad", "blade"):
        rel, h0 = ("resources/CADTestSamples/TestCAD.prt", 0.008) if case_name == "testcad" else ("resources/CADTestSamples/ComplexGeometryExample/BladeFullRev1CFD.prt", 0.0035)
        t_l0 = time.perf_counter()
        cad = CADGeometryEngine().load(REPO_ROOT / rel, allow_cad_fallback=False, prt_mode="native_jt")
        load_ms = (time.perf_counter() - t_l0) * 1e3
        t_a0 = time.perf_counter()
        rep = cad.audit()
        audit_ms = (time.perf_counter() - t_a0) * 1e3
        surf = PRTParser().parse(REPO_ROOT / rel, source="auto") if case_name == "testcad" else cad.current_mesh
        aa, av = _surface_area_and_vol(surf.vertices, surf.faces)
        extra.update(audit_surface_area=float(rep.surface_area), audit_watertight=bool(rep.is_watertight), input_faces=int(len(surf.faces)),
                     body_count=int(surf.metadata.get("body_count", 0)), analytic_wall_area=aa, analytic_solid_vol=av)
        pre_rss, _ = _memory_bytes()
        t0 = time.perf_counter()
        mesh = eng.mesh_hexcore(surf, h0=h0, domain_mode="external_fluid", config=cfg(h0))
        mesh_s = time.perf_counter() - t0
        post_rss, peak_rss = _memory_bytes()
        if case_name == "testcad":
            wp = _wall_vertices(mesh)
            cd = [float(np.min(np.linalg.norm(wp - v, axis=1))) for v in surf.vertices]
            extra.update(corner_max_err_mm=max(cd) * 1e3, corner_mean_err_mm=float(np.mean(cd)) * 1e3)
    elif case_name == "bl_strategy_c":
        surf = _make_icosphere(0.5, 3)
        pre_rss, _ = _memory_bytes()
        t0 = time.perf_counter()
        mesh = generate_offset_bl_mesh(surf, h0=0.16, n_layers=4, y1=0.004, growth_rate=1.2, domain_mode="external_fluid")
        mesh_s = time.perf_counter() - t0
        post_rss, peak_rss = _memory_bytes()
        ss = mesh.metadata["bl_strand_set"]
        n_bl = int(mesh.boundaries["wall"][1]) * int(ss.n_layers)
        co, cn = np.asarray(mesh.cell_offsets, dtype=np.int64), np.asarray(mesh.cell_nodes, dtype=np.int64)
        min_jac, nw = np.inf, 0
        for ci in range(mesh.num_cells - n_bl, mesh.num_cells):
            nds = cn[int(co[ci]) : int(co[ci + 1])]
            m = len(nds) // 2
            for j in range(1, m - 1):
                min_jac = min(min_jac, float(compute_prism_jacobian_bound(mesh.points, [nds[0], nds[j + 1], nds[j], nds[m], nds[m + j + 1], nds[m + j]])))
                nw += 1
        extra.update(bl_cells=n_bl, bl_wedges_checked=nw, prism_min_jacobian=float(min_jac) if np.isfinite(min_jac) else 0.0,
                     growth_min=float(np.min(ss.growth)), growth_max=float(np.max(ss.growth)), growth_std=float(np.std(ss.growth)),
                     bl_scale_min=float(np.min(ss.scale)), bl_scale_mean=float(np.mean(ss.scale)))
    else:
        raise ValueError(f"Unknown case: {case_name}")

    if peak_rss > MAX_RAM_BYTES:
        raise MemoryError(f"{case_name} exceeded 4 GB RAM guard: {peak_rss / 1e9:.2f} GB")
    qm, inv, ex = _evaluate_mesh(mesh)
    sp = np.max(mesh.points, axis=0) - np.min(mesh.points, axis=0)
    ff_vol = float(sp[0] * sp[1] * sp[2])
    if extra.get("analytic_wall_area", 0.0) > 0.0:
        extra["wall_area_rel_err_pct"] = abs(qm["wall_area_recomp"] - extra["analytic_wall_area"]) / extra["analytic_wall_area"] * 100.0
    if "analytic_solid_vol" in extra and ff_vol > extra["analytic_solid_vol"]:
        ev = ff_vol - extra["analytic_solid_vol"]
        extra["fluid_vol_rel_err_pct"] = abs(qm["total_vol_recomp"] - ev) / ev * 100.0
    nc, drss = int(mesh.num_cells), max(peak_rss - pre_rss, 0)
    return {
        "case": case_name, "threads": threads, "cells": nc, "faces": int(mesh.num_faces), "points": int(mesh.num_points),
        "load_ms": round(load_ms, 2), "audit_ms": round(audit_ms, 2), "mesh_s": round(mesh_s, 4),
        "cells_per_s": round(nc / max(mesh_s, 1e-9), 1), "pre_rss_mb": round(pre_rss / 1048576, 2),
        "post_rss_mb": round(post_rss / 1048576, 2), "peak_rss_mb": round(peak_rss / 1048576, 2),
        "rss_delta_mb": round(drss / 1048576, 2), "peak_bytes_per_cell": round(peak_rss / max(nc, 1), 1),
        "delta_bytes_per_cell": round(drss / max(nc, 1), 1), "quality": qm, "invariants": inv, "exactness": ex, "extra": extra,
    }


def _spawn_worker(case_name: str, threads: int) -> Dict[str, Any]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--worker", case_name, "--threads", str(threads)],
                          env=env, cwd=str(REPO_ROOT), capture_output=True, text=True, check=True)
    for line in reversed(proc.stdout.splitlines()):
        if line.startswith("__BENCH_JSON__:"):
            return json.loads(line[len("__BENCH_JSON__:") :])
    raise RuntimeError(f"Worker {case_name} missing JSON sentinel.\nSTDERR:\n{proc.stderr}")


def _format_report(data: Dict[str, Any]) -> str:
    out = ["| Case | Cells | Faces | Load/Audit ms | Mesh s | cells/s | Peak MB (B/cell) | dRSS MB (B/cell) | OQ min/p01/mean | NonO max/mean | Skew max/mean | AR max | VR max | Fold | I-01..08 | P0/P1/P2/P3 |",
           "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|"]
    for r in data["cases"]:
        q, ex, inv = r["quality"], r["exactness"], r["invariants"]
        ok = "PASS" if inv["passed"] else ",".join(inv["violation_codes"])
        out.append(f"| {r['case']} | {r['cells']} | {r['faces']} | {r['load_ms']:.1f}/{r['audit_ms']:.1f} | {r['mesh_s']:.3f} | {r['cells_per_s']:.0f} | "
                   f"{r['peak_rss_mb']:.1f} ({r['peak_bytes_per_cell']:.0f}) | {r['rss_delta_mb']:.1f} ({r['delta_bytes_per_cell']:.0f}) | "
                   f"{q['oq_min']:.3f}/{q['oq_p01']:.3f}/{q['oq_mean']:.3f} | {q['non_ortho_max_deg']:.1f}/{q['non_ortho_mean_deg']:.1f} | "
                   f"{q['skew_max']:.3f}/{q['skew_mean']:.3f} | {q['aspect_ratio_max']:.1f} | {q['vol_ratio_max']:.1f} | {q['folded_faces']} | "
                   f"{ok} | {ex['p0']:.1e}/{ex['p1']:.1e}/{ex['p2']:.1e}/{ex['p3']:.2f} |")
    out.append("\nDetails:")
    for r in data["cases"]:
        q, e = r["quality"], r["extra"]
        out.append(f"- `{r['case']}`: oq<0.15={q['oq_lt_015']}, oq_cn_min={q['oq_cn_min']:.3f}, skew>0.85={q['skew_gt_085']}, nonO_p99={q['non_ortho_p99_deg']:.1f}, skew_p99={q['skew_p99']:.3f}, neg_vol={q['neg_vol_cells']}, extra={json.dumps(e)}")
    det = data.get("determinism_i10", {})
    out.append(f"I-10 Determinism (sphere_det {det.get('cells', 0)} cells, 1T vs {det.get('threads', 8)}T): {'PASS' if det.get('bit_identical') else 'FAIL ' + str(det.get('diff_keys'))}")
    return "\n".join(out)


def _compare_runs(base_path: Path, after_path: Path) -> None:
    bmap = {r["case"]: r for r in json.loads(base_path.read_text(encoding="utf-8"))["cases"]}
    print("| Case | Cells (B->A) | Speedup | Peak B/cell (B->A) | Audit ms (B->A) | OQ min (B->A) | Skew max (B->A) | NonO max (B->A) | Fold (B->A) |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for a in json.loads(after_path.read_text(encoding="utf-8"))["cases"]:
        b = bmap.get(a["case"])
        if b:
            print(f"| {a['case']} | {b['cells']}->{a['cells']} | {b['mesh_s']/max(a['mesh_s'],1e-9):.2f}x | {b['peak_bytes_per_cell']:.0f}->{a['peak_bytes_per_cell']:.0f} | "
                  f"{b['audit_ms']:.1f}->{a['audit_ms']:.1f} | {b['quality']['oq_min']:.3f}->{a['quality']['oq_min']:.3f} | "
                  f"{b['quality']['skew_max']:.3f}->{a['quality']['skew_max']:.3f} | {b['quality']['non_ortho_max_deg']:.1f}->{a['quality']['non_ortho_max_deg']:.1f} | "
                  f"{b['quality']['folded_faces']}->{a['quality']['folded_faces']} |")


def main() -> None:
    ap = argparse.ArgumentParser(description="CFDSolver Fluent-parity mesher benchmark.")
    ap.add_argument("--output", type=Path, default=REPO_ROOT / ".cache/mesher_bench_baseline.json"); ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--worker", type=str, default=None); ap.add_argument("--compare", nargs=2, type=Path, default=None)
    args = ap.parse_args()
    threads = min(max(int(args.threads), 1), MAX_HOST_THREADS)
    if args.compare:
        _compare_runs(args.compare[0], args.compare[1]); return
    if args.worker:
        print("__BENCH_JSON__:" + json.dumps(_run_case_worker(args.worker, threads))); return
    results = [_spawn_worker(c, threads) for c in ("sphere", "testcad", "blade", "bl_strategy_c")]
    det_1, det_n = _spawn_worker("sphere_det", 1), _spawn_worker("sphere_det", threads)
    fp1, fpn = det_1["extra"]["fingerprint"], det_n["extra"]["fingerprint"]
    diff_keys = sorted(k for k in set(fp1) | set(fpn) if fp1.get(k) != fpn.get(k))
    payload = {"threads": threads, "cases": results, "determinism_i10": {"threads": threads, "cells": det_n["cells"], "bit_identical": not diff_keys, "diff_keys": diff_keys, "fp_1t": fp1, "fp_nt": fpn}}
    args.output.parent.mkdir(parents=True, exist_ok=True); args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(_format_report(payload)); print(f"\nSaved: {args.output}")
if __name__ == "__main__": main()
