"""Pure-Python ISO/IEC 14306 (JT v9.x) Tri-Strip Set Shape LOD decoder.

Implements:
- JT v9.x file header, TOC, segment, and element parsing (LE/BE, zlib).
- Int32CDP2 entropy & transform codecs:
  - Codec 0: Null (uncompressed Int32 array)
  - Codec 1: Bitlength2 (fixed-width mode 0 and variable-width run mode 1)
  - Codec 3: Arithmetic (16-bit range decoder + Mk.2 probability context table + OOB)
  - Codec 4: Chopper (bit-plane MSB/LSB split pseudo-codec)
- DualVFMesh valence-driven topological decoder (ISO/IEC 14306 Annex D) with
  Lag1 predictor reconstruction and split-face handling.
- Float32 (sign+exp, mantissa) and uniform-quantized vertex coordinate decoding.

Zero external dependencies beyond Python stdlib and NumPy.
"""

from __future__ import annotations

from dataclasses import dataclass
import struct
from typing import List, Optional, Tuple
import zlib

import numpy as np

from backend.geometry.parsers._jt_codecs import (
    _read_int32_cdp2,
    _unpack_f32_pair,
    _unpack_lag1,
)

# ISO/IEC 14306 JT v9.x Object Type GUIDs
TRI_STRIP_SET_SHAPE_LOD_GUID = "10dd10ab-2ac8-11d1-9b6b-0080c7bb5997"
TRANSFORM_ATTR_GUID = "10dd1083-2ac8-11d1-9b6b-0080c7bb5997"
END_OF_ELEMENTS_GUID = "ffffffff-ffff-ffff-ffff-ffffffffffff"

# Segment types that carry zlib compression wrapper in JT v9.x
_ZLIB_SEG_TYPES = frozenset(
    (1, 2, 3, 4, 17, 18, 20, 23, 24, 30, 31, 32, 33)
)
# Shape LOD segment types (6..16; type 7 is LOD0 / highest detail in NX JT)
_SHAPE_LOD_SEG_TYPES = frozenset(range(6, 17))


@dataclass
class JTDecodedBody:
    """Decoded geometry from a single embedded JT stream."""

    vertices: np.ndarray  # shape (V, 3), float64, SI metres
    faces: np.ndarray  # shape (F, 3), int32
    jt_version: str
    lod_segment_type: int
    lod_segment_bytes: int
    dummy_faces_dropped: int
    vertex_bindings: int
    quantized_coords: bool


def _read_guid(buf: bytes, offset: int, endian: str) -> str:
    if offset + 16 > len(buf):
        raise ValueError(f"Truncated JT GUID at offset {offset}")
    d1, d2, d3 = struct.unpack_from(endian + "IHH", buf, offset)
    d4 = buf[offset + 8 : offset + 16]
    return f"{d1:08x}-{d2:04x}-{d3:04x}-{d4[:2].hex()}-{d4[2:].hex()}"


def _decode_dual_vf_mesh(
    arrays: List[List[int]],
) -> Tuple[int, List[List[int]], List[int], List[int]]:
    """Decode DualVFMesh connectivity from the 24 Topologically Compressed Rep vectors.

    In the dual graph, each dual face corresponds to one primal vertex and each dual
    vertex corresponds to one primal polygon face (dummy cap when group < 0 or flag != 0).
    Returns (primal_vertex_count, primal_faces, vertex_groups, vertex_flags).
    """
    fd_lists = [arrays[i] for i in range(8)]
    fd_pos = [0] * 8
    v_val_in = arrays[8]
    v_grp = arrays[9]
    v_flg = _unpack_lag1(arrays[10])
    split_syms = _unpack_lag1(arrays[22])
    split_pos = arrays[23]
    if len(v_grp) != len(v_val_in) or len(v_flg) != len(v_val_in):
        raise ValueError(
            f"DualVFMesh length mismatch: val={len(v_val_in)} grp={len(v_grp)} flg={len(v_flg)}"
        )
    if len(split_syms) != len(split_pos):
        raise ValueError(
            f"DualVFMesh split length mismatch: syms={len(split_syms)} pos={len(split_pos)}"
        )

    sp_idx = 0
    f_vtx: List[List[Optional[int]]] = []
    f_vslot: List[List[int]] = []
    f_empty: List[int] = []
    f_val: List[int] = []

    v_face: List[List[Optional[int]]] = []
    v_fslot: List[List[int]] = []
    v_empty: List[int] = []
    v_val: List[int] = []

    active: List[int] = []
    v_cursor = 0

    def degree_context(v: int) -> int:
        val = v_val[v]
        if val == 3 or val == 4:
            n_known = 0
            tot = 0
            for fid in v_face[v]:
                if fid is not None:
                    n_known += 1
                    tot += f_val[fid]
            target = (6 if val == 3 else 4) * n_known
            base = 0 if val == 3 else 3
            if tot < target:
                return base
            return base + 1 if tot == target else base + 2
        return 6 if val == 5 else 7

    def new_face(deg: int) -> int:
        fid = len(f_vtx)
        f_vtx.append([None] * deg)
        f_vslot.append([-1] * deg)
        f_empty.append(deg)
        f_val.append(deg)
        active.append(fid)
        return fid

    def new_vertex(val: int) -> int:
        nonlocal v_cursor
        if val <= 0:
            raise ValueError(f"Invalid dual vertex valence {val} at cursor {v_cursor}")
        vid = len(v_face)
        v_face.append([None] * val)
        v_fslot.append([-1] * val)
        v_empty.append(val)
        v_val.append(val)
        v_cursor += 1
        return vid

    def set_vf(v: int, vs: int, f: int, fs: int) -> None:
        if v_face[v][vs] is None:
            v_face[v][vs] = f
            v_fslot[v][vs] = fs
            v_empty[v] -= 1
        elif v_face[v][vs] != f or v_fslot[v][vs] != fs:
            raise ValueError(
                f"DualVFMesh vertex conflict v={v}[{vs}] has ({v_face[v][vs]},{v_fslot[v][vs]}) "
                f"expected ({f},{fs})"
            )
        if f_vtx[f][fs] is None:
            f_vtx[f][fs] = v
            f_vslot[f][fs] = vs
            f_empty[f] -= 1
        elif f_vtx[f][fs] != v or f_vslot[f][fs] != vs:
            raise ValueError(
                f"DualVFMesh face conflict f={f}[{fs}] has ({f_vtx[f][fs]},{f_vslot[f][fs]}) "
                f"expected ({v},{vs})"
            )

    def add_vtx_to_face(f: int, fs: int, v: int, vs: int) -> None:
        """Attach (v, vs) <-> (f, fs) and propagate oriented dual-edge incidences."""
        stack: List[Tuple[int, int, int, int]] = [(f, fs, v, vs)]
        while stack:
            cf, cfs, cv, cvs = stack.pop()
            if f_vtx[cf][cfs] is not None and v_face[cv][cvs] is not None:
                if f_vtx[cf][cfs] != cv or v_face[cv][cvs] != cf:
                    raise ValueError(f"DualVFMesh zipper conflict at f={cf}[{cfs}], v={cv}[{cvs}]")
                continue
            set_vf(cv, cvs, cf, cfs)

            p_fs = (cfs - 1) % f_val[cf]
            pv = f_vtx[cf][p_fs]
            if pv is not None:
                pvs = (f_vslot[cf][p_fs] - 1) % v_val[pv]
                cvs_next = (cvs + 1) % v_val[cv]
                pf = v_face[pv][pvs]
                if pf is not None:
                    pfs = (v_fslot[pv][pvs] - 1) % f_val[pf]
                    if f_vtx[pf][pfs] is None or v_face[cv][cvs_next] is None:
                        stack.append((pf, pfs, cv, cvs_next))
                pf2 = v_face[cv][cvs_next]
                if pf2 is not None:
                    pfs2 = (v_fslot[cv][cvs_next] + 1) % f_val[pf2]
                    if f_vtx[pf2][pfs2] is None or v_face[pv][pvs] is None:
                        stack.append((pf2, pfs2, pv, pvs))

            n_fs = (cfs + 1) % f_val[cf]
            nv = f_vtx[cf][n_fs]
            if nv is not None:
                nvs = (f_vslot[cf][n_fs] + 1) % v_val[nv]
                cvs_prev = (cvs - 1) % v_val[cv]
                nf = v_face[nv][nvs]
                if nf is not None:
                    nfs = (v_fslot[nv][nvs] + 1) % f_val[nf]
                    if f_vtx[nf][nfs] is None or v_face[cv][cvs_prev] is None:
                        stack.append((nf, nfs, cv, cvs_prev))
                nf2 = v_face[cv][cvs_prev]
                if nf2 is not None:
                    nfs2 = (v_fslot[cv][cvs_prev] - 1) % f_val[nf2]
                    if f_vtx[nf2][nfs2] is None or v_face[nv][nvs] is None:
                        stack.append((nf2, nfs2, nv, nvs))

    def next_active_face() -> int:
        while active:
            start = max(0, len(active) - 16)
            best_f = -1
            best_e = 1 << 30
            i = len(active) - 1
            while i >= start:
                fid = active[i]
                if f_empty[fid] == 0:
                    active.pop(i)
                    start = max(0, len(active) - 16)
                    if i >= len(active):
                        i = len(active) - 1
                        continue
                    i -= 1
                    continue
                if f_empty[fid] < best_e:
                    best_e = f_empty[fid]
                    best_f = fid
                i -= 1
            if best_f != -1:
                return best_f
        return -1

    def complete_vertex(v: int) -> None:
        nonlocal sp_idx
        for vs in range(v_val[v]):
            if v_face[v][vs] is not None:
                continue
            ctx = degree_context(v)
            p = fd_pos[ctx]
            if p >= len(fd_lists[ctx]):
                raise ValueError(f"DualVFMesh exhausted faceDegrees[{ctx}] at v={v}[{vs}]")
            deg = fd_lists[ctx][p]
            fd_pos[ctx] = p + 1
            if deg == 0:
                if sp_idx >= len(split_syms):
                    raise ValueError(f"DualVFMesh exhausted splitFaceSyms at v={v}[{vs}]")
                sym = split_syms[sp_idx]
                spos = split_pos[sp_idx]
                sp_idx += 1
                if sym <= 0 or sym > len(active):
                    raise ValueError(f"DualVFMesh invalid split sym={sym} (active={len(active)})")
                tf = active[len(active) - sym]
                if spos < 0 or spos >= f_val[tf]:
                    raise ValueError(f"DualVFMesh invalid split pos={spos} for deg={f_val[tf]}")
                # Do not eagerly zipper split references; subsequent split symbols target them.
                set_vf(v, vs, tf, spos)
            elif deg > 0:
                nf = new_face(deg)
                add_vtx_to_face(nf, 0, v, vs)
            else:
                raise ValueError(f"DualVFMesh invalid face degree {deg}")

    while v_cursor < len(v_val_in):
        seed = new_vertex(v_val_in[v_cursor])
        complete_vertex(seed)
        while True:
            fid = next_active_face()
            if fid == -1:
                break
            deg = f_val[fid]
            s0 = -1
            for k in range(deg):
                if f_vtx[fid][k] is None and f_vtx[fid][(k - 1) % deg] is not None:
                    s0 = k
                    break
            if s0 == -1:
                for k in range(deg):
                    if f_vtx[fid][k] is None:
                        s0 = k
                        break
            for k in range(deg):
                s = (s0 + k) % deg
                if f_vtx[fid][s] is None:
                    nv = new_vertex(v_val_in[v_cursor])
                    add_vtx_to_face(fid, s, nv, 0)
                    complete_vertex(nv)

    for ctx in range(8):
        if fd_pos[ctx] != len(fd_lists[ctx]):
            raise ValueError(
                f"DualVFMesh unconsumed faceDegrees[{ctx}]: {fd_pos[ctx]} != {len(fd_lists[ctx])}"
            )
    if sp_idx != len(split_syms):
        raise ValueError(f"DualVFMesh unconsumed splitFaceSyms: {sp_idx} != {len(split_syms)}")

    primal_faces: List[List[int]] = []
    for ring in v_face:
        if any(f is None for f in ring):
            raise ValueError("DualVFMesh incomplete dual vertex ring")
        primal_faces.append([f for f in ring if f is not None])
    return len(f_vtx), primal_faces, v_grp, v_flg


def _decode_tri_strip_lod_element(
    elem_data: bytes, endian: str, jt_version: str, seg_type: int, seg_bytes: int
) -> JTDecodedBody:
    if len(elem_data) < 24:
        raise ValueError(f"Truncated Tri-Strip Set Shape LOD header ({len(elem_data)} B)")
    # ObjectID(i32), BaseLODVer(u16), VertexLODVer(u16), Binding(u64),
    # TopoMeshVer(u16), VertexRecordsObjID(i32), TopologicallyCompressedRepVer(u16)
    _, _, _, _, _, _, _ = struct.unpack_from(endian + "iHHQHiH", elem_data, 0)
    pos = 24

    arrays: List[List[int]] = []
    for _ in range(24):
        vec, pos = _read_int32_cdp2(elem_data, pos, endian)
        arrays.append(vec)

    if pos + 29 > len(elem_data):
        raise ValueError(f"Truncated Topologically Compressed Vertex Records header at {pos}")
    _topo_hash, vertex_bindings = struct.unpack_from(endian + "IQ", elem_data, pos)
    pos += 12
    # QuantizationParameters (4 bytes)
    pos += 4
    num_unique_v, _num_v_recs, _num_coords = struct.unpack_from(endian + "iii", elem_data, pos)
    pos += 12
    num_comp = elem_data[pos]
    pos += 1
    if num_comp != 3:
        raise ValueError(f"Expected 3 vertex coordinate components, got {num_comp}")
    if pos + 9 * num_comp > len(elem_data):
        raise ValueError(f"Truncated UniformQuantizerData at offset {pos}")
    quantizers = [struct.unpack_from(endian + "ffB", elem_data, pos + 9 * i) for i in range(num_comp)]
    pos += 9 * num_comp

    quantized = any(q[2] != 0 for q in quantizers)
    coords: List[List[float]] = []
    for mn, mx, qbits in quantizers:
        if qbits == 0:
            hi, pos = _read_int32_cdp2(elem_data, pos, endian)
            lo, pos = _read_int32_cdp2(elem_data, pos, endian)
            coords.append(_unpack_f32_pair(hi, lo))
        else:
            if qbits > 31:
                raise ValueError(f"Invalid coordinate quantization bits {qbits}")
            qvals, pos = _read_int32_cdp2(elem_data, pos, endian)
            q_primal = _unpack_lag1(qvals)
            max_q = float((1 << qbits) - 1)
            coords.append([mn + (float(q) / max_q) * (mx - mn) for q in q_primal])

    n_verts = len(coords[0])
    if n_verts != num_unique_v or len(coords[1]) != n_verts or len(coords[2]) != n_verts:
        raise ValueError(
            f"Vertex coordinate count mismatch: {[len(c) for c in coords]} vs declared {num_unique_v}"
        )

    primal_v_count, primal_faces, v_grp, v_flg = _decode_dual_vf_mesh(arrays)
    if primal_v_count != n_verts:
        raise ValueError(
            f"DualVFMesh vertex count {primal_v_count} != coordinate array count {n_verts}"
        )

    tris: List[Tuple[int, int, int]] = []
    dummy_dropped = 0
    for idx, poly in enumerate(primal_faces):
        if v_grp[idx] < 0 or v_flg[idx] != 0 or len(poly) < 3:
            dummy_dropped += 1
            continue
        p0 = poly[0]
        for k in range(1, len(poly) - 1):
            tris.append((p0, poly[k], poly[k + 1]))

    vertices = np.column_stack(coords).astype(np.float64) if n_verts else np.empty((0, 3), dtype=np.float64)
    faces = np.asarray(tris, dtype=np.int32).reshape((-1, 3)) if tris else np.empty((0, 3), dtype=np.int32)
    return JTDecodedBody(
        vertices=vertices,
        faces=faces,
        jt_version=jt_version,
        lod_segment_type=seg_type,
        lod_segment_bytes=seg_bytes,
        dummy_faces_dropped=dummy_dropped,
        vertex_bindings=int(vertex_bindings),
        quantized_coords=quantized,
    )


def _check_lsg_transforms(seg_payload: bytes, endian: str) -> None:
    """Reject JT streams carrying Geometric Transform Attribute Elements until applied."""
    pos = 0
    while pos + 4 <= len(seg_payload):
        elem_len = struct.unpack_from(endian + "I", seg_payload, pos)[0]
        if elem_len < 16 or pos + 4 + elem_len > len(seg_payload):
            break
        guid = _read_guid(seg_payload, pos + 4, endian)
        if guid == END_OF_ELEMENTS_GUID:
            break
        if guid == TRANSFORM_ATTR_GUID:
            raise ValueError(
                f"JT LSG contains Geometric Transform Attribute ({guid}) at payload offset {pos}; "
                "transform application is not yet supported"
            )
        pos += 4 + elem_len


def _read_segment_payload(jt_bytes: bytes, seg_off: int, seg_len: int, endian: str) -> Tuple[int, bytes]:
    if seg_off < 0 or seg_len < 24 or seg_off + seg_len > len(jt_bytes):
        raise ValueError(f"JT segment out of bounds: off={seg_off} len={seg_len} total={len(jt_bytes)}")
    seg = jt_bytes[seg_off : seg_off + seg_len]
    seg_type, _declared_len = struct.unpack_from(endian + "II", seg, 16)
    pos = 24
    if seg_type in _ZLIB_SEG_TYPES:
        if pos + 9 > len(seg):
            raise ValueError(f"Truncated JT zlib header in segment type {seg_type}")
        comp_flag, comp_len, _comp_alg = struct.unpack_from(endian + "IiB", seg, pos)
        pos += 9
        if comp_flag == 2:
            raw_len = comp_len - 1
            if raw_len < 0 or pos + raw_len > len(seg):
                raise ValueError(f"Truncated zlib stream in JT segment type {seg_type}")
            return seg_type, zlib.decompress(seg[pos : pos + raw_len])
    return seg_type, seg[pos:]


def decode_jt_stream(jt_bytes: bytes) -> JTDecodedBody:
    """Decode the highest-resolution Tri-Strip Set Shape LOD from an ISO-14306 JT v9.x stream."""
    if len(jt_bytes) < 109 or not jt_bytes[:8].startswith(b"Version "):
        raise ValueError("Invalid JT stream header")
    version_line = jt_bytes[:80].split(b"\n", 1)[0].split(b"\x00", 1)[0]
    jt_version = version_line.decode("ascii", errors="replace").strip()
    byte_order = jt_bytes[80]
    if byte_order == 0:
        endian = "<"
    elif byte_order == 1:
        endian = ">"
    else:
        raise ValueError(f"Invalid JT byte order flag: {byte_order}")

    _empty, toc_off = struct.unpack_from(endian + "II", jt_bytes, 81)
    if toc_off + 4 > len(jt_bytes):
        raise ValueError(f"JT TOC offset {toc_off} out of bounds ({len(jt_bytes)} B)")
    entry_count = struct.unpack_from(endian + "i", jt_bytes, toc_off)[0]
    if entry_count <= 0 or toc_off + 4 + entry_count * 28 > len(jt_bytes):
        raise ValueError(f"Invalid JT TOC entry count {entry_count}")

    lod_candidates: List[Tuple[int, int, int, int]] = []  # (priority, seg_len, seg_off, seg_type)
    lsg_entries: List[Tuple[int, int]] = []
    ep = toc_off + 4
    for _ in range(entry_count):
        seg_off, seg_len, seg_attr = struct.unpack_from(endian + "III", jt_bytes, ep + 16)
        ep += 28
        seg_type = (seg_attr >> 24) & 0xFF
        if seg_type == 1:
            lsg_entries.append((seg_off, seg_len))
        elif seg_type in _SHAPE_LOD_SEG_TYPES:
            priority = 1 if seg_type == 7 else 0
            lod_candidates.append((priority, seg_len, seg_off, seg_type))

    for seg_off, seg_len in lsg_entries:
        _, lsg_payload = _read_segment_payload(jt_bytes, seg_off, seg_len, endian)
        _check_lsg_transforms(lsg_payload, endian)

    if not lod_candidates:
        raise ValueError(f"No Shape LOD segments (types 6..16) found in JT stream ({jt_version})")

    lod_candidates.sort(key=lambda item: (item[0], item[1]), reverse=True)
    _, best_len, best_off, best_type = lod_candidates[0]
    actual_type, payload = _read_segment_payload(jt_bytes, best_off, best_len, endian)

    pos = 0
    seen_guids: List[str] = []
    while pos + 4 <= len(payload):
        elem_len = struct.unpack_from(endian + "I", payload, pos)[0]
        if elem_len < 16 or pos + 4 + elem_len > len(payload):
            break
        guid = _read_guid(payload, pos + 4, endian)
        if guid == END_OF_ELEMENTS_GUID:
            break
        seen_guids.append(guid)
        if guid == TRI_STRIP_SET_SHAPE_LOD_GUID:
            elem_data = payload[pos + 21 : pos + 4 + elem_len]
            return _decode_tri_strip_lod_element(
                elem_data, endian, jt_version, actual_type, best_len
            )
        pos += 4 + elem_len

    raise ValueError(
        f"No Tri-Strip Set Shape LOD Element ({TRI_STRIP_SET_SHAPE_LOD_GUID}) in segment "
        f"type {best_type} at offset {best_off}; found GUIDs={seen_guids}"
    )
