"""Siemens NX (.prt) parser using SPLMSSTR container + embedded ISO-14306 JT v9.x streams.

Decodes geometry directly from the `.prt` bytes with zero external CAD libraries or
companion-file fallbacks. Internal coordinates from Siemens NX JT streams are already
in SI metres (`m`).
"""

from __future__ import annotations

from pathlib import Path
import struct
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np

from backend.geometry.models import SurfaceMesh
from backend.geometry.parsers.base_parser import BaseParser
from backend.geometry.parsers.jt_decoder import JTDecodedBody, decode_jt_stream

_SPLMSSTR_MAGIC = b"SPLMSSTR"
_FASTLOAD_JT_KEY = "/Root/FastLoad/JT"
_DISPLAY_JT_KEY = "/Root/UG_PART/DisplayJT"
_JT_CONTAINER_MAGIC = 9


def _parse_splmsstr_directory(data: bytes) -> Dict[str, Tuple[int, int]]:
    """Parse SPLMSSTR HEADER and FOOTER stream tables into `{name: (offset, length)}`."""
    if len(data) < 35 or data[:8] != _SPLMSSTR_MAGIC:
        raise ValueError("Not a Siemens NX SPLMSSTR .prt file (missing SPLMSSTR magic)")

    _index_off, footer_off = struct.unpack_from("<QQ", data, 9)
    streams: Dict[str, Tuple[int, int]] = {}

    if data[25:31] == b"HEADER":
        hdr_count = struct.unpack_from("<I", data, 31)[0]
        pos = 35
        for _ in range(hdr_count):
            if pos + 4 > len(data):
                raise ValueError("Truncated SPLMSSTR HEADER entry length")
            name_len = struct.unpack_from("<I", data, pos)[0]
            pos += 4
            if pos + name_len + 16 > len(data):
                raise ValueError("Truncated SPLMSSTR HEADER entry payload")
            name = data[pos : pos + name_len].decode("utf-8", errors="replace")
            pos += name_len
            raw = data[pos : pos + 16]
            pos += 16
            if not name.endswith("/"):
                off, length = struct.unpack("<QQ", raw)
                if off + length > len(data):
                    raise ValueError(
                        f"SPLMSSTR stream {name!r} out of bounds: off={off} len={length} file={len(data)}"
                    )
                streams[name] = (off, length)

    if footer_off + 10 <= len(data) and data[footer_off : footer_off + 6] == b"FOOTER":
        ftr_count = struct.unpack_from("<I", data, footer_off + 6)[0]
        fp = footer_off + 10
        for _ in range(ftr_count):
            if fp + 4 > len(data):
                raise ValueError("Truncated SPLMSSTR FOOTER entry length")
            name_len = struct.unpack_from("<I", data, fp)[0]
            fp += 4
            if fp + name_len + 16 > len(data):
                raise ValueError("Truncated SPLMSSTR FOOTER entry payload")
            name = data[fp : fp + name_len].decode("utf-8", errors="replace")
            fp += name_len
            off, length = struct.unpack_from("<QQ", data, fp)
            fp += 16
            if off + length > len(data):
                raise ValueError(
                    f"SPLMSSTR footer stream {name!r} out of bounds: off={off} len={length} file={len(data)}"
                )
            streams[name] = (off, length)

    return streams


def _extract_jt_blobs(blob: bytes, stream_name: str) -> List[Tuple[int, bytes]]:
    """Split an NX JT container stream into `(tag, jt_bytes)` entries."""
    if len(blob) < 12:
        raise ValueError(f"Truncated JT container {stream_name!r} ({len(blob)} B)")
    magic, count, _reserved = struct.unpack_from("<III", blob, 0)
    if magic != _JT_CONTAINER_MAGIC:
        raise ValueError(f"Unexpected JT container magic {magic} in {stream_name!r} (expected 9)")
    table_end = 12 + count * 16
    if count <= 0 or table_end > len(blob):
        raise ValueError(f"Invalid JT container count {count} in {stream_name!r}")

    pairs = [struct.unpack_from("<QQ", blob, 12 + i * 16) for i in range(count)]
    entries: List[Tuple[int, bytes]] = []
    for idx, (tag, rel_off) in enumerate(pairs):
        if rel_off < table_end or rel_off >= len(blob):
            raise ValueError(
                f"JT entry #{idx} (tag=0x{tag:x}) offset {rel_off} out of bounds in {stream_name!r}"
            )
        end_off = pairs[idx + 1][1] if idx + 1 < count else len(blob)
        if end_off <= rel_off or end_off > len(blob):
            raise ValueError(
                f"JT entry #{idx} (tag=0x{tag:x}) invalid span [{rel_off}, {end_off}) in {stream_name!r}"
            )
        entries.append((int(tag), blob[rel_off:end_off]))
    return entries


def _compute_body_metrics(vertices: np.ndarray, faces: np.ndarray) -> Dict[str, Any]:
    """Compute bounding box, surface area, signed volume, and edge manifold stats."""
    if len(vertices) == 0 or len(faces) == 0:
        return {
            "bbox_min": [0.0, 0.0, 0.0],
            "bbox_max": [0.0, 0.0, 0.0],
            "surface_area": 0.0,
            "signed_volume": 0.0,
            "open_edges": 0,
            "multi_edges": 0,
            "is_watertight": False,
        }
    v0 = vertices[faces[:, 0]]
    v1 = vertices[faces[:, 1]]
    v2 = vertices[faces[:, 2]]
    cross = np.cross(v1 - v0, v2 - v0)
    area = float(0.5 * np.linalg.norm(cross, axis=1).sum())
    signed_vol = float(np.sum(np.einsum("ij,ij->i", v0, np.cross(v1, v2))) / 6.0)

    edge_counts: Dict[Tuple[int, int], int] = {}
    for a, b, c in faces.tolist():
        for u, w in ((a, b), (b, c), (c, a)):
            if u == w:
                continue
            key = (u, w) if u < w else (w, u)
            edge_counts[key] = edge_counts.get(key, 0) + 1
    open_edges = sum(1 for cnt in edge_counts.values() if cnt == 1)
    multi_edges = sum(1 for cnt in edge_counts.values() if cnt > 2)

    return {
        "bbox_min": [float(x) for x in vertices.min(axis=0)],
        "bbox_max": [float(x) for x in vertices.max(axis=0)],
        "surface_area": area,
        "signed_volume": signed_vol,
        "open_edges": int(open_edges),
        "multi_edges": int(multi_edges),
        "is_watertight": bool(open_edges == 0 and multi_edges == 0),
    }


def _select_jt_stream(
    streams: Dict[str, Tuple[int, int]], source: str
) -> Tuple[str, str, Tuple[int, int]]:
    src = source.lower()
    if src == "auto":
        if _FASTLOAD_JT_KEY in streams:
            return "fastload", _FASTLOAD_JT_KEY, streams[_FASTLOAD_JT_KEY]
        if _DISPLAY_JT_KEY in streams:
            return "display", _DISPLAY_JT_KEY, streams[_DISPLAY_JT_KEY]
        raise ValueError(
            "Siemens NX .prt file contains neither /Root/FastLoad/JT nor /Root/UG_PART/DisplayJT"
        )
    if src == "fastload":
        if _FASTLOAD_JT_KEY not in streams:
            raise ValueError("Requested source='fastload' but /Root/FastLoad/JT is absent")
        return "fastload", _FASTLOAD_JT_KEY, streams[_FASTLOAD_JT_KEY]
    if src == "display":
        if _DISPLAY_JT_KEY not in streams:
            raise ValueError("Requested source='display' but /Root/UG_PART/DisplayJT is absent")
        return "display", _DISPLAY_JT_KEY, streams[_DISPLAY_JT_KEY]
    raise ValueError(f"Unknown PRT JT source {source!r}; expected 'auto', 'fastload', or 'display'")


class PRTParser(BaseParser):
    """Parser for Siemens NX `.prt` files containing embedded ISO-14306 JT v9.x streams."""

    def parse(
        self,
        file_path: Union[str, Path],
        *,
        source: str = "auto",
        body_index: Optional[int] = None,
        **kwargs: Any,
    ) -> SurfaceMesh:
        """Parse a Siemens NX `.prt` file into a triangulated `SurfaceMesh` in SI metres.

        Args:
            file_path: Path to the `.prt` file.
            source: Which embedded JT container to decode:
                - `"auto"` (default): prefers `/Root/FastLoad/JT` (watertight 2-manifold
                  solids), falling back to `/Root/UG_PART/DisplayJT`.
                - `"fastload"`: decode `/Root/FastLoad/JT`.
                - `"display"`: decode `/Root/UG_PART/DisplayJT` (higher-res NX display
                  cache; may have un-welded B-Rep face seams / T-junctions).
            body_index: Optional 0-based index selecting a single JT body stream.
            **kwargs: Unused extra parser options.

        Returns:
            `SurfaceMesh` with vertices in SI metres (`m`), triangle faces, computed unit
            normals, per-body patches, and rich per-body metadata.
        """
        del kwargs
        path = self.validate_file(file_path)
        data = path.read_bytes()
        streams = _parse_splmsstr_directory(data)
        jt_source, stream_name, (off, length) = _select_jt_stream(streams, source)
        jt_entries = _extract_jt_blobs(data[off : off + length], stream_name)

        if body_index is not None:
            if body_index < 0 or body_index >= len(jt_entries):
                raise ValueError(
                    f"body_index={body_index} out of range for {len(jt_entries)} JT bodies in {path}"
                )
            selected = [(body_index, jt_entries[body_index])]
        else:
            selected = list(enumerate(jt_entries))

        all_verts: List[np.ndarray] = []
        all_faces: List[np.ndarray] = []
        patches: Dict[str, np.ndarray] = {}
        body_reports: List[Dict[str, Any]] = []
        v_offset = 0
        f_offset = 0
        jt_versions: List[str] = []

        for idx, (tag, jt_bytes) in selected:
            try:
                decoded: JTDecodedBody = decode_jt_stream(jt_bytes)
            except Exception as exc:
                raise ValueError(
                    f"Failed decoding JT body #{idx} (tag=0x{tag:x}) in {stream_name} of {path}: {exc}"
                ) from exc

            patch_name = f"body_{idx}_0x{tag:x}"
            n_v = len(decoded.vertices)
            n_f = len(decoded.faces)
            if decoded.jt_version not in jt_versions:
                jt_versions.append(decoded.jt_version)

            metrics = _compute_body_metrics(decoded.vertices, decoded.faces)
            body_reports.append(
                {
                    "index": idx,
                    "tag": f"0x{tag:x}",
                    "patch_name": patch_name,
                    "vertex_count": n_v,
                    "face_count": n_f,
                    "dummy_faces_dropped": decoded.dummy_faces_dropped,
                    "lod_segment_type": decoded.lod_segment_type,
                    "lod_segment_bytes": decoded.lod_segment_bytes,
                    "quantized_coords": decoded.quantized_coords,
                    "jt_version": decoded.jt_version,
                    **metrics,
                }
            )

            all_verts.append(decoded.vertices)
            if n_f > 0:
                all_faces.append(decoded.faces + v_offset)
                patches[patch_name] = np.arange(f_offset, f_offset + n_f, dtype=np.int32)
            v_offset += n_v
            f_offset += n_f

        if not all_verts or v_offset == 0 or f_offset == 0:
            raise ValueError(f"No triangulated geometry decoded from {path} ({stream_name})")

        vertices = np.vstack(all_verts).astype(np.float64, copy=False)
        faces = np.vstack(all_faces).astype(np.int32, copy=False)

        return SurfaceMesh(
            vertices=vertices,
            faces=faces,
            patches=patches,
            metadata={
                "source_file": str(path),
                "format": "nx_prt_jt",
                "jt_source": jt_source,
                "jt_stream": stream_name,
                "jt_versions": jt_versions,
                "units": "m",
                "source_unit": "m",
                "body_count": len(body_reports),
                "available_streams": sorted(
                    k for k in (_FASTLOAD_JT_KEY, _DISPLAY_JT_KEY) if k in streams
                ),
                "bodies": body_reports,
            },
        )
