"""post3d_handlers.py
==================
Backend IPC handlers for Frontend Paket 3.E (Milestone M9 3D Visualization):
  - `post.volume_grid` (`CFDVOL01`, 52-byte LE header `<8sI3I6fI`, x-fastest `f32`)
  - `post.isosurface` (exact unstructured Marching Tetrahedra -> `CFDGEO01` + `CFDFLD01`)
  - `post.streamlines` (native C++20 `polyMesh` Cell-Walk RK4 with arc length & sampled fields)
  - `post.wall_probe` / `post.spline_probe` (boundary snapping, FVM wall gradients & normal profiles)
  - `post.transient_manifest` (global min/max ranges across sorted time directories)
"""

from __future__ import annotations

from pathlib import Path
import struct
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import cKDTree

from backend.ipc._iso_marching import extract_unstructured_isosurfaces
from backend.ipc.binary_buffers import pack_geometry_buffer
from backend.ipc.dimensions import validate_si_dimensions
from backend.ipc.frontend_v03_handlers import pack_field_binary_f32
from backend.ipc.results_compare_handlers import (
    atomic_write_bytes,
    load_case_mesh_and_bcs,
    resolve_field_file,
)
from backend.native_rust.foam_reader import FoamReader, list_time_dirs
from backend.solver.insitu_postproc import compute_insitu_fields, trace_streamlines

_CFDVOL01_MAGIC = b"CFDVOL01"
_CFDVOL01_VERSION = 1
_CFDVOL01_HDR_FMT = "<8sI3I6fI"
assert struct.calcsize(_CFDVOL01_HDR_FMT) == 52


def _resolve_time_dir(case_dir: Path, requested: Optional[Any], fallback: str = "1") -> str:
    if requested is not None and str(requested).strip():
        return str(requested).strip()
    times = list_time_dirs(case_dir)
    return str(times[-1].time_dir) if times else fallback


def _expand_field(raw: Any, n_cells: int, is_vec: bool) -> np.ndarray:
    arr = np.asarray(raw, dtype=np.float64)
    if is_vec:
        arr2 = arr.reshape(-1, 3)
        return np.tile(arr2[0], (n_cells, 1)) if arr2.shape[0] == 1 and n_cells > 1 else arr2
    arr1 = arr.ravel()
    return np.full(n_cells, float(arr1[0]), dtype=np.float64) if arr1.shape[0] == 1 and n_cells > 1 else arr1


def _load_field_or_derived(
    cdir: Path,
    time_dir: str,
    fname: str,
    mesh: Any,
    *,
    unstructured_cache: Optional[Dict[str, Any]] = None,
) -> Tuple[np.ndarray, List[int], bool]:
    """Load an OpenFOAM field or derive `Q_criterion` / `|U|` natively if absent on disk."""
    n_cells = int(mesh.n_cells)
    norm_name = str(fname).strip()
    if norm_name in ("|U|", "U_mag", "Umag"):
        u_arr, _dims, _ = _load_field_or_derived(cdir, time_dir, "U", mesh, unstructured_cache=unstructured_cache)
        return np.linalg.norm(u_arr, axis=1), [0, 1, -1, 0, 0, 0, 0], False

    try:
        fpath = resolve_field_file(cdir, time_dir, norm_name)
        fdict = FoamReader.load_field(fpath, n_cells=n_cells, mesh=mesh)
        is_vec = bool(fdict["is_vector"])
        arr = _expand_field(fdict["internal_field"], n_cells, is_vec)
        return arr, validate_si_dimensions(fdict["dimensions"]), is_vec
    except FileNotFoundError:
        if norm_name.lower() in ("q_criterion", "qcriterion", "q"):
            u_arr, _u_dims, _ = _load_field_or_derived(cdir, time_dir, "U", mesh, unstructured_cache=unstructured_cache)
            if unstructured_cache is None or "pair" not in unstructured_cache:
                pair = load_case_mesh_and_bcs(cdir)
                if unstructured_cache is not None:
                    unstructured_cache["pair"] = pair
            else:
                pair = unstructured_cache["pair"]
            insitu = compute_insitu_fields(pair[0], u_arr, pair[1])
            return np.asarray(insitu.q_criterion, dtype=np.float64).ravel(), [0, 0, -2, 0, 0, 0, 0], False
        raise


def _finite_minmax(arr: np.ndarray, is_vec: bool) -> Tuple[float, float]:
    vals = np.linalg.norm(arr, axis=-1) if (is_vec and arr.ndim >= 2) else arr
    fin = vals[np.isfinite(vals)]
    if fin.size == 0:
        return 0.0, 0.0
    return float(np.min(fin)), float(np.max(fin))


# ---------------------------------------------------------------------------
# 1. `post.volume_grid` (`CFDVOL01`, 52-byte LE header, x-fastest float32)
# ---------------------------------------------------------------------------

def pack_volume_grid_cfdvol01(
    data: np.ndarray,
    nx: int,
    ny: int,
    nz: int,
    bounds_m: Sequence[float],
    components: int,
) -> bytes:
    """Pack a regular 3D grid `(nz, ny, nx[, components])` into 52-byte-header `CFDVOL01`."""
    if nx < 1 or ny < 1 or nz < 1 or components not in (1, 3):
        raise ValueError(f"Invalid CFDVOL01 shape ({nx}, {ny}, {nz}, comps={components})")
    if len(bounds_m) != 6:
        raise ValueError("bounds_m must have 6 floats: [xmin, ymin, zmin, xmax, ymax, zmax]")
    expected = int(nx) * int(ny) * int(nz) * int(components)
    arr = np.ascontiguousarray(data, dtype="<f4").ravel()
    if arr.size != expected:
        raise ValueError(f"CFDVOL01 payload size {arr.size} != expected {expected}")
    b = [float(x) for x in bounds_m]
    hdr = struct.pack(
        _CFDVOL01_HDR_FMT,
        _CFDVOL01_MAGIC,
        _CFDVOL01_VERSION,
        int(nx),
        int(ny),
        int(nz),
        b[0], b[1], b[2], b[3], b[4], b[5],
        int(components),
    )
    return hdr + arr.tobytes()


def run_post_volume_grid(params: Dict[str, Any]) -> Dict[str, Any]:
    """Resample an unstructured FVM field onto a regular `CFDVOL01` voxel grid."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("post.volume_grid requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    poly_dir = cdir / "constant" / "polyMesh"
    if not poly_dir.exists():
        raise FileNotFoundError(f"polyMesh not found in case_dir: {poly_dir}")
    mesh = FoamReader.load_mesh(poly_dir)
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    field_name = str(params.get("field", "T"))
    nx = max(1, int(params.get("nx", 32)))
    ny = max(1, int(params.get("ny", 32)))
    nz = max(1, int(params.get("nz", 32)))

    pts = np.asarray(mesh.points, dtype=np.float64)
    pmin = pts.min(axis=0)
    pmax = pts.max(axis=0)
    bounds_raw = params.get("bounds_m")
    if isinstance(bounds_raw, (list, tuple)) and len(bounds_raw) == 6:
        bounds = [float(v) for v in bounds_raw]
    else:
        bounds = [float(pmin[0]), float(pmin[1]), float(pmin[2]), float(pmax[0]), float(pmax[1]), float(pmax[2])]

    arr, dims, is_vec = _load_field_or_derived(cdir, time_dir, field_name, mesh)
    comps = 3 if is_vec else 1
    centres = np.asarray(mesh.cell_centres, dtype=np.float64)
    vols = np.asarray(mesh.cell_volumes, dtype=np.float64)
    h_cells = np.cbrt(np.maximum(vols, 1e-30))
    h_med = float(np.median(h_cells)) if h_cells.size else 1e-3

    xs = np.linspace(bounds[0], bounds[3], nx)
    ys = np.linspace(bounds[1], bounds[4], ny)
    zs = np.linspace(bounds[2], bounds[5], nz)
    gz, gy, gx = np.meshgrid(zs, ys, xs, indexing="ij")
    qpts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])  # exact x-fastest order

    dists, nn = cKDTree(centres).query(qpts, k=1)
    nn_idx = np.asarray(nn, dtype=np.int64).ravel()
    dists_arr = np.asarray(dists, dtype=np.float64).ravel()
    in_aabb = np.all((qpts >= (pmin - 1e-9)) & (qpts <= (pmax + 1e-9)), axis=1)
    outside = (~in_aabb) | (dists_arr > np.maximum(2.0 * h_cells[nn_idx], 2.0 * h_med))

    if is_vec:
        grid = arr[nn_idx].astype(np.float32, copy=True)
        grid[outside] = np.nan
        grid = grid.reshape(nz, ny, nx, 3)
    else:
        grid = arr[nn_idx].astype(np.float32, copy=True)
        grid[outside] = np.nan
        grid = grid.reshape(nz, ny, nx)

    vmin, vmax = _finite_minmax(grid.astype(np.float64), is_vec)
    buf = pack_volume_grid_cfdvol01(grid, nx, ny, nz, bounds, comps)
    out_path = str(params.get("output_buffer_path") or (cdir / f"vol_{field_name}.cfdvol01"))
    saved = atomic_write_bytes(out_path, buf)
    return {
        "format": "CFDVOL01",
        "field": field_name,
        "dimensions": dims,
        "nx": nx,
        "ny": ny,
        "nz": nz,
        "components": comps,
        "bounds_m": bounds,
        "min_value": vmin,
        "max_value": vmax,
        "binary_buffer_path": saved,
        "binary_buffer_bytes": int(len(buf)),
    }


# ---------------------------------------------------------------------------
# 2. `post.isosurface` (Exact unstructured Marching Tetrahedra -> CFDGEO01 + CFDFLD01)
# ---------------------------------------------------------------------------

def run_post_isosurface(params: Dict[str, Any]) -> Dict[str, Any]:
    """Extract exact unstructured iso-surfaces via sub-tetrahedra Marching Tetrahedra."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("post.isosurface requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    poly_dir = cdir / "constant" / "polyMesh"
    if not poly_dir.exists():
        raise FileNotFoundError(f"polyMesh not found in case_dir: {poly_dir}")
    mesh = FoamReader.load_mesh(poly_dir)
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    field_name = str(params.get("field", "T"))
    iso_values = [float(v) for v in (params.get("iso_values") or [])]
    if not iso_values:
        raise ValueError("post.isosurface requires non-empty 'iso_values'")

    u_cache: Dict[str, Any] = {}
    iso_raw, _iso_dims, iso_is_vec = _load_field_or_derived(cdir, time_dir, field_name, mesh, unstructured_cache=u_cache)
    iso_cell = np.linalg.norm(iso_raw, axis=1) if iso_is_vec else iso_raw

    color_name = params.get("color_by_field")
    col_cell: Optional[np.ndarray] = None
    col_dims: List[int] = [0] * 7
    if color_name:
        c_raw, col_dims, c_vec = _load_field_or_derived(cdir, time_dir, str(color_name), mesh, unstructured_cache=u_cache)
        col_cell = np.linalg.norm(c_raw, axis=1) if c_vec else c_raw

    v_arr, vn_arr, t_arr, fg_arr, col_arr = extract_unstructured_isosurfaces(
        mesh, iso_cell, iso_values, col_cell=col_cell
    )

    geo_bytes, _desc = pack_geometry_buffer(
        v_arr, vn_arr, t_arr, face_group_id=fg_arr,
        audit_report={"field": field_name, "iso_values": iso_values},
        dataset_id=f"iso_{field_name}",
    )
    geo_path = atomic_write_bytes(
        str(params.get("output_geometry_path") or (cdir / f"iso_{field_name}.cfdgeo01")),
        geo_bytes,
    )
    resp: Dict[str, Any] = {
        "field": field_name,
        "iso_values": iso_values,
        "color_by_field": str(color_name) if color_name else None,
        "n_vertices": int(len(v_arr)),
        "n_triangles": int(len(t_arr)),
        "geometry_format": "CFDGEO01",
        "geometry_buffer_path": geo_path,
        "geometry_buffer_bytes": int(len(geo_bytes)),
    }
    if color_name or params.get("output_scalar_path"):
        fld_bytes, _ne, _nc = pack_field_binary_f32(col_arr, col_dims, is_vector=False)
        out_s = str(params.get("output_scalar_path") or (cdir / f"iso_{field_name}_{color_name or 'val'}.cfdfld01"))
        s_path = atomic_write_bytes(out_s, fld_bytes)
        cmin, cmax = _finite_minmax(col_arr.astype(np.float64), False)
        resp.update({
            "scalar_format": "CFDFLD01",
            "scalar_location": "point",
            "scalar_buffer_path": s_path,
            "scalar_buffer_bytes": int(len(fld_bytes)),
            "dimensions": col_dims,
            "color_min": cmin,
            "color_max": cmax,
        })
    return resp


# ---------------------------------------------------------------------------
# 3. `post.streamlines` (Exact native C++20 `polyMesh` Cell-Walk RK4)
# ---------------------------------------------------------------------------

def run_post_streamlines(params: Dict[str, Any]) -> Dict[str, Any]:
    """Trace RK4 streamlines directly in `polyMesh` with arc length & sampled fields."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("post.streamlines requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    mesh_obj, patch_bcs = load_case_mesh_and_bcs(cdir)
    fm = FoamReader.load_mesh(cdir / "constant" / "polyMesh")
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    seeds_raw = params.get("seeds") or []
    if not seeds_raw:
        raise ValueError("post.streamlines requires non-empty 'seeds'")
    seeds = np.asarray(seeds_raw, dtype=np.float64).reshape(-1, 3)
    direction = str(params.get("direction", "forward")).lower()
    max_steps = max(2, int(params.get("max_steps", 400)))
    step_size_m = max(1e-7, float(params.get("step_size_m", 0.001)))
    sample_names = [str(f) for f in (params.get("sample_fields") or ["U", "p", "T"])]

    u_arr, u_dims, _ = _load_field_or_derived(cdir, time_dir, "U", fm)
    u_mag = np.linalg.norm(u_arr, axis=1)
    u_unit = np.where(u_mag[:, None] >= 1e-10, u_arr / np.maximum(u_mag[:, None], 1e-12), 0.0)

    loaded: Dict[str, Tuple[np.ndarray, List[int], bool]] = {"U": (u_arr, u_dims, True)}
    dims_out: Dict[str, List[int]] = {}
    for fn_s in sample_names:
        if fn_s not in loaded:
            loaded[fn_s] = _load_field_or_derived(cdir, time_dir, fn_s, fm)
        dims_out[fn_s] = loaded[fn_s][1]

    fwd_lines = trace_streamlines(mesh_obj, u_unit, seeds, patch_bcs, dt_step=step_size_m, max_steps=max_steps) if direction in ("forward", "both") else [[] for _ in range(len(seeds))]
    bwd_lines = trace_streamlines(mesh_obj, -u_unit, seeds, patch_bcs, dt_step=step_size_m, max_steps=max_steps) if direction in ("backward", "both") else [[] for _ in range(len(seeds))]

    cc = np.asarray(fm.cell_centres, dtype=np.float64)
    cell_tree = cKDTree(cc)
    pmin = np.asarray(fm.points, dtype=np.float64).min(axis=0)
    pmax = np.asarray(fm.points, dtype=np.float64).max(axis=0)
    h_med = float(np.cbrt(max(float(np.median(fm.cell_volumes)), 1e-30)))
    bnd_mask = np.asarray(mesh_obj.neighbour) < 0
    bnd_idx = np.flatnonzero(bnd_mask)
    bnd_fc = np.asarray(fm.face_centres, dtype=np.float64)[bnd_idx] if len(bnd_idx) else np.zeros((0, 3))
    bnd_tree = cKDTree(bnd_fc) if len(bnd_idx) else None
    patch_by_face: Dict[int, str] = {}
    for bp in fm.boundaries:
        for fi in range(int(bp.start_face), int(bp.start_face + bp.n_faces)):
            patch_by_face[fi] = str(bp.patch_type).lower() + ":" + str(bp.name).lower()

    out_lines: List[Dict[str, Any]] = []
    for s_idx in range(len(seeds)):
        f_pts = np.asarray(fwd_lines[s_idx], dtype=np.float64).reshape(-1, 3) if len(fwd_lines[s_idx]) else np.zeros((0, 3))
        b_pts = np.asarray(bwd_lines[s_idx], dtype=np.float64).reshape(-1, 3) if len(bwd_lines[s_idx]) else np.zeros((0, 3))
        if direction == "both":
            if len(b_pts) > 1 and len(f_pts) > 0:
                pts_line = np.vstack([b_pts[::-1][:-1], f_pts])
            elif len(f_pts) > 0:
                pts_line = f_pts
            else:
                pts_line = b_pts[::-1]
        elif direction == "backward":
            pts_line = b_pts
        else:
            pts_line = f_pts

        if len(pts_line) == 0:
            out_lines.append({
                "seed_index": s_idx,
                "termination_reason": "out_of_domain",
                "points": [],
                "s_m": [],
                "fields": {fn_s: [] for fn_s in sample_names},
            })
            continue

        segs = np.linalg.norm(np.diff(pts_line, axis=0), axis=1) if len(pts_line) > 1 else np.zeros(0)
        s_m = np.concatenate([[0.0], np.cumsum(segs)]) if len(pts_line) > 1 else np.array([0.0])
        _, nn = cell_tree.query(pts_line, k=1)
        nn_idx = np.asarray(nn, dtype=np.int64).ravel()
        sampled = {fn_s: loaded[fn_s][0][nn_idx].tolist() for fn_s in sample_names}

        end_pt = pts_line[-1]
        if np.any(end_pt < pmin - h_med) or np.any(end_pt > pmax + h_med):
            reason = "out_of_domain"
        elif (direction != "both" and len(pts_line) >= max_steps) or (direction == "both" and (len(f_pts) >= max_steps or len(b_pts) >= max_steps)):
            reason = "max_steps"
        elif float(u_mag[nn_idx[-1]]) < 1e-4:
            reason = "stagnation"
        elif bnd_tree is not None:
            _d, bi = bnd_tree.query(end_pt, k=1)
            f_hit = int(bnd_idx[int(bi)])
            ptag = patch_by_face.get(f_hit, "")
            reason = "wall_hit" if "wall" in ptag else "exit_boundary"
        else:
            reason = "exit_boundary"

        out_lines.append({
            "seed_index": s_idx,
            "termination_reason": reason,
            "points": pts_line.tolist(),
            "s_m": s_m.tolist(),
            "fields": sampled,
        })

    return {"dimensions": dims_out, "streamlines": out_lines}


# ---------------------------------------------------------------------------
# 4. `post.wall_probe` & `post.spline_probe`
# ---------------------------------------------------------------------------

def _resample_catmull_rom(points: np.ndarray, n_samples: int) -> np.ndarray:
    n_in = len(points)
    if n_in < 2 or n_samples <= n_in:
        return points
    ts = np.linspace(0.0, float(n_in - 1), n_samples)
    out = np.zeros((n_samples, 3), dtype=np.float64)
    for i, t in enumerate(ts):
        seg = min(int(t), n_in - 2)
        u = t - seg
        p0 = points[max(seg - 1, 0)]
        p1 = points[seg]
        p2 = points[seg + 1]
        p3 = points[min(seg + 2, n_in - 1)]
        u2, u3 = u * u, u * u * u
        out[i] = 0.5 * (
            (2.0 * p1)
            + (-p0 + p2) * u
            + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * u2
            + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * u3
        )
    return out


def _extract_patch_face_value(fdict: Dict[str, Any], patch_name: str, local_idx: int, owner_cell: int, n_cells: int) -> Tuple[Any, bool]:
    is_vec = bool(fdict["is_vector"])
    bf = (fdict.get("boundary_fields") or {}).get(patch_name)
    if bf is not None and bf.get("data") is not None and not bool(bf.get("is_fallback", False)):
        d = bf["data"]
        if np.ndim(d) == 0:
            return float(d), False
        arr = np.asarray(d, dtype=np.float64)
        if is_vec:
            arr2 = arr.reshape(-1, 3)
            val = arr2[0] if arr2.shape[0] == 1 else arr2[min(local_idx, arr2.shape[0] - 1)]
            return val, False
        arr1 = arr.ravel()
        val = float(arr1[0] if arr1.shape[0] == 1 else arr1[min(local_idx, arr1.shape[0] - 1)])
        return val, False
    internal = _expand_field(fdict["internal_field"], n_cells, is_vec)
    return (internal[owner_cell] if is_vec else float(internal[owner_cell])), True


def run_post_wall_or_spline_probe(params: Dict[str, Any], *, is_spline: bool = False) -> Dict[str, Any]:
    """Snap a polyline or Catmull-Rom spline to wall patches and compute FVM wall gradients."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError(f"post.{'spline' if is_spline else 'wall'}_probe requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    fm = FoamReader.load_mesh(cdir / "constant" / "polyMesh")
    time_dir = _resolve_time_dir(cdir, params.get("time_dir"), fallback="1")
    pts_raw = params.get("points") or []
    if not pts_raw:
        raise ValueError("Probe requires non-empty 'points'")
    qpts = np.asarray(pts_raw, dtype=np.float64).reshape(-1, 3)
    if is_spline and params.get("n_samples"):
        qpts = _resample_catmull_rom(qpts, max(2, int(params["n_samples"])))

    req_fields = [str(f) for f in (params.get("fields") or ["T", "p", "U"])]
    offsets = [float(x) for x in (params.get("normal_offsets_m") or [0.0, 2e-5, 1e-4, 5e-4, 2e-3])]
    kappa_fluid = float(params.get("kappa_fluid", 0.025))
    mu_fluid = float(params.get("mu_fluid", 1.81e-5))
    t_ref = float(params.get("t_ref", 300.0))

    req_patches = {str(p) for p in (params.get("snap_to_patches") or [])}
    cand_faces: List[int] = []
    cand_meta: List[Tuple[str, int]] = []
    for bp in fm.boundaries:
        ptype = str(bp.patch_type).lower()
        pname = str(bp.name)
        if req_patches:
            if pname not in req_patches:
                continue
        elif ptype in ("empty", "symmetry", "symmetryplane"):
            continue
        elif ptype != "wall" and "wall" not in pname.lower():
            continue
        for li in range(int(bp.n_faces)):
            cand_faces.append(int(bp.start_face) + li)
            cand_meta.append((pname, li))
    if not cand_faces:
        for bp in fm.boundaries:
            if str(bp.patch_type).lower() in ("empty", "symmetry", "symmetryplane"):
                continue
            for li in range(int(bp.n_faces)):
                cand_faces.append(int(bp.start_face) + li)
                cand_meta.append((str(bp.name), li))

    fc_all = np.asarray(fm.face_centres, dtype=np.float64)
    fa_all = np.asarray(fm.face_areas, dtype=np.float64)
    cc_all = np.asarray(fm.cell_centres, dtype=np.float64)
    owner_all = np.asarray(fm.owner, dtype=np.int64)
    n_cells = int(fm.n_cells)

    cf_arr = np.asarray(cand_faces, dtype=np.int64)
    _, hit_idx = cKDTree(fc_all[cf_arr]).query(qpts, k=1)
    hit_idx = np.asarray(hit_idx, dtype=np.int64).ravel()
    pts_snapped = fc_all[cf_arr[hit_idx]]
    segs = np.linalg.norm(np.diff(pts_snapped, axis=0), axis=1) if len(pts_snapped) > 1 else np.zeros(0)
    s_m = np.concatenate([[0.0], np.cumsum(segs)]) if len(pts_snapped) > 1 else np.array([0.0])

    raw_fdicts: Dict[str, Dict[str, Any]] = {}
    expanded: Dict[str, np.ndarray] = {}
    for fn_s in set(req_fields) | {"T", "p", "U"}:
        try:
            fd = FoamReader.load_field(resolve_field_file(cdir, time_dir, fn_s), n_cells=n_cells, mesh=fm)
            raw_fdicts[fn_s] = fd
            expanded[fn_s] = _expand_field(fd["internal_field"], n_cells, bool(fd["is_vector"]))
        except FileNotFoundError:
            continue

    patch_hits: List[str] = []
    any_fallback = False
    wall_fields: Dict[str, List[Any]] = {fn_s: [] for fn_s in req_fields if fn_s in raw_fdicts}
    dT_dn_out: List[float] = []
    q_w_out: List[float] = []
    htc_out: List[float] = []
    tau_w_out: List[float] = []
    normal_profiles: List[Dict[str, Any]] = []
    cell_tree = cKDTree(cc_all)

    for st_i, hi in enumerate(hit_idx):
        f_global = int(cf_arr[hi])
        pname, li = cand_meta[int(hi)]
        own = int(owner_all[f_global])
        patch_hits.append(pname)
        sf_vec = fa_all[f_global]
        n_in = -sf_vec / max(float(np.linalg.norm(sf_vec)), 1e-30)  # inward: wall -> fluid
        y_n = max(abs(float(np.dot(cc_all[own] - fc_all[f_global], n_in))), 1e-12)

        station_w: Dict[str, Any] = {}
        for fn_s in wall_fields:
            val, is_fb = _extract_patch_face_value(raw_fdicts[fn_s], pname, li, own, n_cells)
            if is_fb:
                any_fallback = True
            station_w[fn_s] = val
            wall_fields[fn_s].append(val.tolist() if isinstance(val, np.ndarray) else float(val))

        if "T" in raw_fdicts:
            t_w, _ = _extract_patch_face_value(raw_fdicts["T"], pname, li, own, n_cells)
            t_own = float(expanded["T"][own])
            dT_dn = (t_own - float(t_w)) / y_n
            q_w = -kappa_fluid * dT_dn
            htc = abs(q_w) / max(abs(float(t_w) - t_ref), 1e-6)
        else:
            dT_dn = q_w = htc = 0.0
        dT_dn_out.append(float(dT_dn))
        q_w_out.append(float(q_w))
        htc_out.append(float(htc))

        if "U" in expanded:
            u_own = expanded["U"][own]
            u_tan = u_own - float(np.dot(u_own, n_in)) * n_in
            tau_w = mu_fluid * float(np.linalg.norm(u_tan)) / y_n
        else:
            tau_w = 0.0
        tau_w_out.append(float(tau_w))

        prof_pts = pts_snapped[st_i][None, :] + np.asarray(offsets, dtype=np.float64)[:, None] * n_in[None, :]
        _, pnn = cell_tree.query(prof_pts, k=1)
        pnn = np.asarray(pnn, dtype=np.int64).ravel()
        prof_fields: Dict[str, List[float]] = {}
        for fn_s in req_fields:
            if fn_s not in expanded:
                continue
            if bool(raw_fdicts[fn_s]["is_vector"]):
                vals_p = np.linalg.norm(expanded[fn_s][pnn], axis=1)
                if offsets and offsets[0] == 0.0 and fn_s in station_w:
                    vals_p[0] = float(np.linalg.norm(station_w[fn_s]))
                prof_fields[f"{fn_s}_mag"] = vals_p.tolist()
            else:
                vals_p = expanded[fn_s][pnn].copy()
                if offsets and offsets[0] == 0.0 and fn_s in station_w:
                    vals_p[0] = float(station_w[fn_s])
                prof_fields[fn_s] = vals_p.tolist()
        normal_profiles.append({
            "station_index": st_i,
            "offsets_m": offsets,
            "fields": prof_fields,
        })

    def _tan_grad(vals: List[Any]) -> List[float]:
        if len(vals) < 2 or float(s_m[-1] - s_m[0]) < 1e-15:
            return [0.0] * len(vals)
        arr_v = np.asarray(vals, dtype=np.float64)
        ds = np.diff(s_m)
        if np.any(ds <= 1e-15):
            return [0.0] * len(vals)
        return np.gradient(arr_v, s_m).tolist()

    return {
        "patch_hits": patch_hits,
        "value_source": "owner_cell_fallback" if any_fallback else "boundary_field",
        "normal_convention": "inward_unit_normal_wall_to_fluid",
        "s_m": s_m.tolist(),
        "points_snapped": pts_snapped.tolist(),
        "wall_fields": wall_fields,
        "wall_gradients": {
            "dT_dn_k_per_m": dT_dn_out,
            "q_w_w_per_m2": q_w_out,
            "htc_w_per_m2k": htc_out,
            "tau_w_pa": tau_w_out,
            "dT_ds_k_per_m": _tan_grad(wall_fields.get("T", [])),
            "dp_ds_pa_per_m": _tan_grad(wall_fields.get("p", [])),
        },
        "normal_profiles": normal_profiles,
    }


# ---------------------------------------------------------------------------
# 5. `post.transient_manifest`
# ---------------------------------------------------------------------------

def run_post_transient_manifest(params: Dict[str, Any]) -> Dict[str, Any]:
    """Scan sorted OpenFOAM time directories and compute global min/max per field."""
    case_dir_raw = params.get("case_dir")
    if not case_dir_raw:
        raise ValueError("post.transient_manifest requires 'case_dir'")
    cdir = Path(str(case_dir_raw))
    if not cdir.exists():
        raise FileNotFoundError(f"Case directory does not exist: {cdir}")
    steps = list_time_dirs(cdir)
    times = [float(s.time) for s in steps]
    time_dirs = [str(s.time_dir) for s in steps]
    if params.get("fields"):
        req_fields = [str(f) for f in params["fields"]]
    elif steps:
        req_fields = sorted(set(steps[-1].available_fields))
    else:
        req_fields = []

    ranges: Dict[str, Dict[str, Any]] = {}
    for fname in req_fields:
        gmin: Optional[float] = None
        gmax: Optional[float] = None
        dims_f: List[int] = [0] * 7
        for td in time_dirs:
            try:
                fpath = resolve_field_file(cdir, td, fname)
                fd = FoamReader.load_field(fpath)
            except FileNotFoundError:
                continue
            dims_f = validate_si_dimensions(fd["dimensions"])
            is_vec = bool(fd["is_vector"])
            arr = np.asarray(fd["internal_field"], dtype=np.float64)
            lmin, lmax = _finite_minmax(arr, is_vec)
            gmin = lmin if gmin is None else min(gmin, lmin)
            gmax = lmax if gmax is None else max(gmax, lmax)
        if gmin is not None and gmax is not None:
            ranges[fname] = {"min": gmin, "max": gmax, "dimensions": dims_f}

    return {
        "case_dir": str(cdir),
        "times": times,
        "time_dirs": time_dirs,
        "field_ranges": ranges,
    }
