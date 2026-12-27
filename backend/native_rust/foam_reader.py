"""foam_reader.py
==============
Unified OpenFOAM polyMesh and Field reader for CFDSolver.
Provides:
1. Native high-speed Rust FFI bridge (`foam_fast_io`) when compiled.
2. High-performance vectorized Python/NumPy fallback implementing the exact same API.
3. Automated geometric precomputations (SoA format matching ARCHITECTURE.md).
4. BoundaryField dictionary parsing with zeroGradient / calculated owner-cell fallback.
5. Case time directory discovery (reconstructed vs processor_only).
6. format binary; header support and binary list decoders.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass, field
import gzip
import logging
import os
from pathlib import Path
import re
import struct
import sys
from typing import Any, Dict, List, Optional, Tuple, Union
import numpy as np

logger = logging.getLogger(__name__)

_RUST_LIB_CACHE: Optional[ctypes.CDLL] = None
_RUST_LIB_ATTEMPTED: bool = False


def _find_rust_foam_fast_io_lib() -> Optional[Path]:
    crate_dir = Path(__file__).resolve().parent / "foam_fast_io" / "target"
    if sys.platform == "win32":
        names = ["foam_fast_io.dll"]
    elif sys.platform == "darwin":
        names = ["libfoam_fast_io.dylib"]
    else:
        names = ["libfoam_fast_io.so"]
    for profile in ("release", "debug"):
        for name in names:
            cand = crate_dir / profile / name
            if cand.is_file():
                return cand
    return None


def _load_rust_foam_fast_io() -> Optional[ctypes.CDLL]:
    """Load the compiled Rust `foam_fast_io` CDLL and configure fixed-width FFI signatures."""
    global _RUST_LIB_CACHE, _RUST_LIB_ATTEMPTED
    if os.environ.get("CFD_DISABLE_RUST_IO", "").strip().lower() in ("1", "true", "yes"):
        return None
    if _RUST_LIB_ATTEMPTED:
        return _RUST_LIB_CACHE
    _RUST_LIB_ATTEMPTED = True
    lib_path = _find_rust_foam_fast_io_lib()
    if lib_path is None:
        return None
    try:
        lib = ctypes.CDLL(str(lib_path))
        lib.foam_mesh_load.argtypes = [ctypes.c_char_p]
        lib.foam_mesh_load.restype = ctypes.c_void_p
        lib.foam_mesh_free.argtypes = [ctypes.c_void_p]
        lib.foam_mesh_free.restype = None
        lib.foam_last_error.argtypes = []
        lib.foam_last_error.restype = ctypes.c_char_p

        for fn_name in (
            "foam_mesh_get_n_points_u64",
            "foam_mesh_get_n_cells_u64",
            "foam_mesh_get_n_faces_u64",
            "foam_mesh_get_n_internal_faces_u64",
            "foam_mesh_get_n_face_nodes_u64",
            "foam_mesh_get_n_patches_u64",
        ):
            fn = getattr(lib, fn_name)
            fn.argtypes = [ctypes.c_void_p]
            fn.restype = ctypes.c_uint64

        for fn_name in (
            "foam_mesh_get_points_ptr",
            "foam_mesh_get_cell_centres_ptr",
            "foam_mesh_get_cell_volumes_ptr",
            "foam_mesh_get_face_areas_ptr",
            "foam_mesh_get_face_centres_ptr",
            "foam_mesh_get_face_magnitudes_ptr",
            "foam_mesh_get_delta_f_ptr",
            "foam_mesh_get_k_f_ptr",
        ):
            fn = getattr(lib, fn_name)
            fn.argtypes = [ctypes.c_void_p]
            fn.restype = ctypes.POINTER(ctypes.c_double)

        for fn_name in (
            "foam_mesh_get_face_offsets_i64_ptr",
            "foam_mesh_get_face_nodes_i64_ptr",
            "foam_mesh_get_owner_i64_ptr",
            "foam_mesh_get_neighbour_i64_ptr",
        ):
            fn = getattr(lib, fn_name)
            fn.argtypes = [ctypes.c_void_p]
            fn.restype = ctypes.POINTER(ctypes.c_int64)

        lib.foam_mesh_get_patch_info.argtypes = [
            ctypes.c_void_p,
            ctypes.c_uint64,
            ctypes.c_char_p,
            ctypes.c_uint64,
            ctypes.c_char_p,
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_uint64),
        ]
        lib.foam_mesh_get_patch_info.restype = ctypes.c_int32

        # CFDFLD03 SPMC Ring bindings
        lib.cfdfld03_ring_create.argtypes = [ctypes.c_uint64]
        lib.cfdfld03_ring_create.restype = ctypes.c_void_p
        lib.cfdfld03_ring_free.argtypes = [ctypes.c_void_p]
        lib.cfdfld03_ring_free.restype = None
        lib.cfdfld03_ring_publish_f64.argtypes = [
            ctypes.c_void_p,
            ctypes.c_uint64,
            ctypes.c_double,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_uint64,
        ]
        lib.cfdfld03_ring_publish_f64.restype = ctypes.c_int32
        lib.cfdfld03_ring_read_latest_f64.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
        ]
        lib.cfdfld03_ring_read_latest_f64.restype = ctypes.c_int32

        _RUST_LIB_CACHE = lib
        return lib
    except Exception as exc:
        logger.debug("Could not load Rust foam_fast_io library at %s: %s", lib_path, exc)
        return None


@dataclass
class TimeStepInfo:
    """Information about an OpenFOAM case time directory."""
    time: float
    time_dir: str
    reconstructed: bool
    available_fields: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "time": self.time,
            "time_dir": self.time_dir,
            "reconstructed": self.reconstructed,
            "available_fields": list(self.available_fields),
        }


class FoamBoundaryPatch:
    """Represents a boundary patch in OpenFOAM."""
    def __init__(self, name: str, patch_type: str, start_face: int, n_faces: int):
        self.name = name
        self.patch_type = patch_type
        self.start_face = start_face
        self.n_faces = n_faces

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "type": self.patch_type,
            "start_face": self.start_face,
            "n_faces": self.n_faces,
            "count": self.n_faces,
        }

    def __repr__(self) -> str:
        return f"FoamBoundaryPatch(name='{self.name}', type='{self.patch_type}', start={self.start_face}, count={self.n_faces})"


class FoamMesh:
    """Unstructured polyhedral mesh Structure of Arrays (SoA) representation."""

    def __init__(
        self,
        points: np.ndarray,
        face_offsets: np.ndarray,
        face_nodes: np.ndarray,
        owner: np.ndarray,
        neighbour: np.ndarray,
        n_cells: int,
        boundaries: List[FoamBoundaryPatch],
        *,
        precomputed_geometry: Optional[Dict[str, np.ndarray]] = None,
    ):
        self.points = points  # (n_points, 3) float64
        self.face_offsets = face_offsets  # (n_faces + 1,) int64
        self.face_nodes = face_nodes  # (total_nodes,) int64
        self.owner = owner  # (n_faces,) int64
        self.neighbour = neighbour  # (n_internal_faces,) int64
        self.n_cells = n_cells
        self.boundaries = boundaries

        if precomputed_geometry is not None:
            self.face_centres = precomputed_geometry["face_centres"]
            self.face_areas = precomputed_geometry["face_areas"]
            self.face_magnitudes = precomputed_geometry["face_magnitudes"]
            self.cell_centres = precomputed_geometry["cell_centres"]
            self.cell_volumes = precomputed_geometry["cell_volumes"]
            self.delta_f = precomputed_geometry["delta_f"]
            self.k_f = precomputed_geometry["k_f"]
        else:
            # Precomputed geometric properties
            self.face_centres = None  # (n_faces, 3)
            self.face_areas = None  # (n_faces, 3) Sf vector
            self.face_magnitudes = None  # (n_faces,) |Sf|
            self.cell_centres = None  # (n_cells, 3)
            self.cell_volumes = None  # (n_cells,)
            self.delta_f = None  # (n_faces, 3)
            self.k_f = None  # (n_faces, 3) non-orthogonal correction

            self.compute_geometry()

    @property
    def n_points(self) -> int:
        return len(self.points)

    @property
    def n_faces(self) -> int:
        return len(self.owner)

    @property
    def n_internal_faces(self) -> int:
        return len(self.neighbour)

    @property
    def n_boundary_faces(self) -> int:
        return self.n_faces - self.n_internal_faces

    def face_nodes_slice(self, face_idx: int) -> np.ndarray:
        start = self.face_offsets[face_idx]
        end = self.face_offsets[face_idx + 1]
        return self.face_nodes[start:end]

    def compute_geometry(self) -> None:
        """Computes face areas, face centres, cell volumes, and cell centres."""
        n_faces = self.n_faces
        n_cells = self.n_cells

        face_centres = np.zeros((n_faces, 3), dtype=np.float64)
        face_areas = np.zeros((n_faces, 3), dtype=np.float64)
        face_magnitudes = np.zeros(n_faces, dtype=np.float64)

        for f in range(n_faces):
            nodes = self.face_nodes_slice(f)
            pts = self.points[nodes]
            c_approx = np.mean(pts, axis=0)

            # Decompose into triangles from c_approx
            v0 = pts - c_approx
            v1 = np.roll(pts, -1, axis=0) - c_approx

            tri_normals = 0.5 * np.cross(v0, v1)
            tri_areas = np.linalg.norm(tri_normals, axis=1)

            total_area = np.sum(tri_areas)
            f_normal = np.sum(tri_normals, axis=0)

            face_areas[f] = f_normal
            face_magnitudes[f] = np.linalg.norm(f_normal)

            if total_area > 1e-15:
                tri_centroids = (c_approx + pts + np.roll(pts, -1, axis=0)) / 3.0
                face_centres[f] = np.sum(tri_centroids * tri_areas[:, None], axis=0) / total_area
            else:
                face_centres[f] = c_approx

        self.face_centres = face_centres
        self.face_areas = face_areas
        self.face_magnitudes = face_magnitudes

        # Cell volumes and centres via divergence theorem
        cell_volumes = np.zeros(n_cells, dtype=np.float64)
        sum_pyr_c = np.zeros((n_cells, 3), dtype=np.float64)

        for f in range(n_faces):
            o = self.owner[f]
            sf = face_areas[f]
            cf = face_centres[f]

            vol_o = np.dot(cf, sf) / 3.0
            cell_volumes[o] += vol_o
            pyr_c = 0.75 * cf
            sum_pyr_c[o] += pyr_c * vol_o

            if f < self.n_internal_faces:
                n = self.neighbour[f]
                vol_n = -np.dot(cf, sf) / 3.0
                cell_volumes[n] += vol_n
                sum_pyr_c[n] += pyr_c * vol_n

        cell_centres = np.zeros((n_cells, 3), dtype=np.float64)
        valid = cell_volumes > 1e-15
        cell_centres[valid] = sum_pyr_c[valid] / cell_volumes[valid, None]

        self.cell_volumes = cell_volumes
        self.cell_centres = cell_centres

        # delta_f and k_f
        delta_f = np.zeros((n_faces, 3), dtype=np.float64)
        k_f = np.zeros((n_faces, 3), dtype=np.float64)

        n_internal = self.n_internal_faces
        for f in range(n_internal):
            o = self.owner[f]
            n = self.neighbour[f]
            d = self.cell_centres[n] - self.cell_centres[o]
            sf = self.face_areas[f]
            sf_dot_d = np.dot(sf, d)

            if abs(sf_dot_d) > 1e-15:
                factor = (self.face_magnitudes[f] ** 2) / sf_dot_d
                delta = factor * d
                delta_f[f] = delta
                k_f[f] = sf - delta
            else:
                delta_f[f] = sf

        for f in range(n_internal, n_faces):
            o = self.owner[f]
            delta_f[f] = self.face_centres[f] - self.cell_centres[o]

        self.delta_f = delta_f
        self.k_f = k_f

    def total_volume(self) -> float:
        return float(np.sum(self.cell_volumes))

    def bounding_box(self) -> Tuple[np.ndarray, np.ndarray]:
        return np.min(self.points, axis=0), np.max(self.points, axis=0)

    def validate_topology(self) -> bool:
        assert len(self.owner) == self.n_faces
        assert len(self.neighbour) == self.n_internal_faces
        assert np.all(self.owner < self.n_cells)
        assert np.all(self.neighbour < self.n_cells)
        return True


class FoamReader:
    """Orchestrates high-speed reading of OpenFOAM polyMesh and fields."""

    @staticmethod
    def _read_raw(path: Union[str, Path]) -> bytes:
        p = Path(path)
        if not p.exists():
            gz = p.with_name(p.name + ".gz")
            if gz.exists():
                with gzip.open(gz, "rb") as f:
                    return f.read()
            raise FileNotFoundError(f"Neither {p} nor {gz} found")
        if p.suffix == ".gz":
            with gzip.open(p, "rb") as f:
                return f.read()
        with open(p, "rb") as f:
            return f.read()

    @staticmethod
    def _check_format_binary(data: bytes) -> bool:
        """Inspects FoamFile header to determine if format is binary."""
        header_chunk = data[:2048].decode("latin1", errors="ignore")
        match = re.search(r"format\s+(binary|ascii)\s*;", header_chunk)
        if match:
            return match.group(1).lower() == "binary"
        return False

    @staticmethod
    def _strip_comments(text: str) -> str:
        """Strips both block /* ... */ and line // comments cleanly."""
        text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
        text = re.sub(r"//.*", "", text)
        return text

    @classmethod
    def has_native_rust(cls) -> bool:
        """Return True if the compiled Rust `foam_fast_io` native library is loaded."""
        return _load_rust_foam_fast_io() is not None

    @classmethod
    def _load_mesh_rust(cls, poly_dir: Path) -> Optional[FoamMesh]:
        lib = _load_rust_foam_fast_io()
        if lib is None:
            return None
        ptr = lib.foam_mesh_load(str(poly_dir).encode("utf-8"))
        if not ptr:
            return None
        try:
            n_points = int(lib.foam_mesh_get_n_points_u64(ptr))
            n_cells = int(lib.foam_mesh_get_n_cells_u64(ptr))
            n_faces = int(lib.foam_mesh_get_n_faces_u64(ptr))
            n_int = int(lib.foam_mesh_get_n_internal_faces_u64(ptr))
            n_fn = int(lib.foam_mesh_get_n_face_nodes_u64(ptr))
            n_patches = int(lib.foam_mesh_get_n_patches_u64(ptr))

            def _copy_f64(getter_name: str, shape: Tuple[int, ...]) -> np.ndarray:
                p = getattr(lib, getter_name)(ptr)
                if not p or 0 in shape:
                    return np.zeros(shape, dtype=np.float64)
                return np.array(np.ctypeslib.as_array(p, shape=shape), dtype=np.float64, copy=True)

            def _copy_i64(getter_name: str, length: int) -> np.ndarray:
                p = getattr(lib, getter_name)(ptr)
                if not p or length == 0:
                    return np.zeros(length, dtype=np.int64)
                return np.array(np.ctypeslib.as_array(p, shape=(length,)), dtype=np.int64, copy=True)

            points = _copy_f64("foam_mesh_get_points_ptr", (n_points, 3))
            face_offsets = _copy_i64("foam_mesh_get_face_offsets_i64_ptr", n_faces + 1)
            face_nodes = _copy_i64("foam_mesh_get_face_nodes_i64_ptr", n_fn)
            owner = _copy_i64("foam_mesh_get_owner_i64_ptr", n_faces)
            neighbour = _copy_i64("foam_mesh_get_neighbour_i64_ptr", n_int)

            geom = {
                "face_centres": _copy_f64("foam_mesh_get_face_centres_ptr", (n_faces, 3)),
                "face_areas": _copy_f64("foam_mesh_get_face_areas_ptr", (n_faces, 3)),
                "face_magnitudes": _copy_f64("foam_mesh_get_face_magnitudes_ptr", (n_faces,)),
                "cell_centres": _copy_f64("foam_mesh_get_cell_centres_ptr", (n_cells, 3)),
                "cell_volumes": _copy_f64("foam_mesh_get_cell_volumes_ptr", (n_cells,)),
                "delta_f": _copy_f64("foam_mesh_get_delta_f_ptr", (n_faces, 3)),
                "k_f": _copy_f64("foam_mesh_get_k_f_ptr", (n_faces, 3)),
            }

            boundaries: List[FoamBoundaryPatch] = []
            name_buf = ctypes.create_string_buffer(256)
            type_buf = ctypes.create_string_buffer(128)
            start_f = ctypes.c_uint64(0)
            cnt_f = ctypes.c_uint64(0)
            for idx in range(n_patches):
                rc = lib.foam_mesh_get_patch_info(
                    ptr,
                    idx,
                    name_buf,
                    len(name_buf),
                    type_buf,
                    len(type_buf),
                    ctypes.byref(start_f),
                    ctypes.byref(cnt_f),
                )
                if rc == 0:
                    boundaries.append(
                        FoamBoundaryPatch(
                            name=name_buf.value.decode("utf-8", errors="ignore"),
                            patch_type=type_buf.value.decode("utf-8", errors="ignore"),
                            start_face=int(start_f.value),
                            n_faces=int(cnt_f.value),
                        )
                    )

            mesh = FoamMesh(
                points=points,
                face_offsets=face_offsets,
                face_nodes=face_nodes,
                owner=owner,
                neighbour=neighbour,
                n_cells=n_cells,
                boundaries=boundaries,
                precomputed_geometry=geom,
            )
            mesh.validate_topology()
            return mesh
        finally:
            lib.foam_mesh_free(ptr)

    @classmethod
    def load_mesh(cls, poly_mesh_dir: Union[str, Path], *, prefer_rust: bool = True) -> FoamMesh:
        """Loads complete OpenFOAM polyMesh from directory (Rust FFI first, Python fallback)."""
        poly_dir = Path(poly_mesh_dir)
        if prefer_rust:
            rust_mesh = cls._load_mesh_rust(poly_dir)
            if rust_mesh is not None:
                return rust_mesh

        points = cls.parse_points(cls._read_raw(poly_dir / "points"))
        face_offsets, face_nodes = cls.parse_faces(cls._read_raw(poly_dir / "faces"))
        owner = cls.parse_label_list(cls._read_raw(poly_dir / "owner"))
        neighbour = cls.parse_label_list(cls._read_raw(poly_dir / "neighbour"))
        boundaries = cls.parse_boundary(cls._read_raw(poly_dir / "boundary"))

        max_o = int(np.max(owner)) if len(owner) > 0 else 0
        max_n = int(np.max(neighbour)) if len(neighbour) > 0 else 0
        n_cells = max(max_o, max_n) + 1

        mesh = FoamMesh(
            points=points,
            face_offsets=face_offsets,
            face_nodes=face_nodes,
            owner=owner,
            neighbour=neighbour,
            n_cells=n_cells,
            boundaries=boundaries,
        )
        mesh.validate_topology()
        return mesh

    @staticmethod
    def parse_points(data: bytes) -> np.ndarray:
        is_binary = FoamReader._check_format_binary(data)
        if is_binary:
            # Standard OpenFOAM binary layout: <count>\n( followed immediately by raw bytes (or legacy (\n)
            header_match = re.search(rb"\n\s*(\d+)\s*\n\s*\(", data)
            if not header_match:
                raise ValueError("Could not find binary points count and '(' delimiter in header")
            n_points = int(header_match.group(1))
            data_start = header_match.end()
            # Legacy compatibility: only skip a single '\n' if the file ends with ')\n' shifted by 1 byte
            expected_bytes = n_points * 3 * 8
            if (
                data_start < len(data)
                and data[data_start : data_start + 1] == b"\n"
                and data_start + 1 + expected_bytes <= len(data)
                and data[data_start + expected_bytes : data_start + expected_bytes + 1] != b")"
                and data[data_start + 1 + expected_bytes : data_start + 1 + expected_bytes + 2] == b"\n)"
            ):
                data_start += 1
            pts_bytes = data[data_start : data_start + expected_bytes]
            if len(pts_bytes) < expected_bytes:
                raise ValueError("Truncated binary points payload")
            points = np.frombuffer(pts_bytes, dtype=np.float64, count=n_points * 3).reshape(n_points, 3)
            return np.array(points, dtype=np.float64, copy=True)

        text = FoamReader._strip_comments(data.decode("utf-8", errors="ignore"))
        tokens = text.replace("(", " ( ").replace(")", " ) ").split()

        idx = 0
        n_points = 0
        while idx < len(tokens):
            t = tokens[idx]
            if t.isdigit() and idx + 1 < len(tokens) and tokens[idx + 1] == "(":
                n_points = int(t)
                idx += 2
                break
            idx += 1

        points = np.zeros((n_points, 3), dtype=np.float64)
        p_idx = 0
        while idx < len(tokens) and p_idx < n_points:
            t = tokens[idx]
            if t == "(":
                x = float(tokens[idx + 1])
                y = float(tokens[idx + 2])
                z = float(tokens[idx + 3])
                points[p_idx] = [x, y, z]
                p_idx += 1
                idx += 5
            elif t == ")":
                break
            else:
                idx += 1

        return points

    @staticmethod
    def parse_faces(data: bytes) -> Tuple[np.ndarray, np.ndarray]:
        if FoamReader._check_format_binary(data) and re.search(rb"class\s+faceCompactList\s*;", data[:2048]):
            matches = list(re.finditer(rb"\n\s*(\d+)\s*\n\s*\(", data))
            if len(matches) >= 2:
                elem_bytes = 4 if b"label=32" in data[: matches[0].end()] else 8
                dt = np.int32 if elem_bytes == 4 else np.int64

                def _read_compact_labels(m: re.Match) -> np.ndarray:
                    cnt = int(m.group(1))
                    start = m.end()
                    exp_bytes = cnt * elem_bytes
                    if (
                        start < len(data)
                        and data[start : start + 1] == b"\n"
                        and start + 1 + exp_bytes <= len(data)
                        and data[start + exp_bytes : start + exp_bytes + 1] != b")"
                        and data[start + 1 + exp_bytes : start + 1 + exp_bytes + 2] == b"\n)"
                    ):
                        start += 1
                    raw = data[start : start + exp_bytes]
                    if len(raw) < exp_bytes:
                        raise ValueError("Truncated binary faceCompactList payload")
                    return np.array(np.frombuffer(raw, dtype=dt, count=cnt), dtype=np.int64, copy=True)

                return _read_compact_labels(matches[0]), _read_compact_labels(matches[1])

        text = FoamReader._strip_comments(data.decode("utf-8", errors="ignore"))
        lines = [l.strip() for l in text.splitlines() if l.strip()]

        idx = 0
        n_faces = 0
        while idx < len(lines):
            l = lines[idx]
            if l.isdigit() and idx + 1 < len(lines) and lines[idx + 1] == "(":
                n_faces = int(l)
                idx += 2
                break
            idx += 1

        face_offsets = [0]
        face_nodes = []

        while idx < len(lines) and len(face_offsets) <= n_faces:
            l = lines[idx]
            if l == ")":
                break
            if "(" in l and l.endswith(")"):
                parts = l.split("(", 1)
                nodes = [int(v) for v in parts[1][:-1].split()]
                face_nodes.extend(nodes)
                face_offsets.append(len(face_nodes))
            idx += 1

        return np.array(face_offsets, dtype=np.int64), np.array(face_nodes, dtype=np.int64)

    @staticmethod
    def parse_label_list(data: bytes) -> np.ndarray:
        is_binary = FoamReader._check_format_binary(data)
        if is_binary:
            header_match = re.search(rb"\n\s*(\d+)\s*\n\s*\(", data)
            if not header_match:
                raise ValueError("Could not find binary labelList count and '(' delimiter in header")
            n_labels = int(header_match.group(1))
            data_start = header_match.end()
            # Determine label byte-width from FoamFile arch ("label=32" vs "label=64") if present
            header_prefix = data[:data_start]
            if b"label=32" in header_prefix:
                elem_bytes = 4
            elif b"label=64" in header_prefix:
                elem_bytes = 8
            else:
                elem_bytes = 8 if (len(data) - data_start) >= n_labels * 8 else 4

            expected_bytes = n_labels * elem_bytes
            if (
                data_start < len(data)
                and data[data_start : data_start + 1] == b"\n"
                and data_start + 1 + expected_bytes <= len(data)
                and data[data_start + expected_bytes : data_start + expected_bytes + 1] != b")"
                and data[data_start + 1 + expected_bytes : data_start + 1 + expected_bytes + 2] == b"\n)"
            ):
                data_start += 1

            raw = data[data_start : data_start + expected_bytes]
            if len(raw) < expected_bytes:
                raise ValueError("Truncated binary labelList payload")
            dt = np.int64 if elem_bytes == 8 else np.int32
            labels = np.frombuffer(raw, dtype=dt, count=n_labels)
            return np.array(labels, dtype=np.int64, copy=True)

        text = FoamReader._strip_comments(data.decode("utf-8", errors="ignore"))
        tokens = text.replace("(", " ( ").replace(")", " ) ").split()

        idx = 0
        n_labels = 0
        while idx < len(tokens):
            t = tokens[idx]
            if t.isdigit() and idx + 1 < len(tokens) and tokens[idx + 1] == "(":
                n_labels = int(t)
                idx += 2
                break
            idx += 1

        labels = []
        while idx < len(tokens) and len(labels) < n_labels:
            t = tokens[idx]
            if t == ")":
                break
            if t.isdigit() or (t.startswith("-") and t[1:].isdigit()):
                labels.append(int(t))
            idx += 1

        return np.array(labels, dtype=np.int64)

    @staticmethod
    def parse_boundary(data: bytes) -> List[FoamBoundaryPatch]:
        text = data.decode("utf-8", errors="ignore")
        clean = ""
        for line in text.splitlines():
            line = line.split("//")[0]
            if "/*" in line and "*/" in line:
                p1, rest = line.split("/*", 1)
                p2 = rest.split("*/", 1)[1]
                line = p1 + p2
            clean += " " + line

        tokens = clean.replace(";", " ; ").replace("{", " { ").replace("}", " } ").replace("(", " ( ").replace(")", " ) ").split()

        idx = 0
        while idx < len(tokens):
            if tokens[idx].isdigit() and idx + 1 < len(tokens) and tokens[idx + 1] == "(":
                idx += 2
                break
            idx += 1

        patches = []
        while idx < len(tokens):
            tok = tokens[idx]
            if tok == ")":
                break
            patch_name = tok
            idx += 1
            if idx < len(tokens) and tokens[idx] == "{":
                idx += 1
                p_type = "patch"
                n_faces = 0
                start_face = 0
                while idx < len(tokens) and tokens[idx] != "}":
                    k = tokens[idx]
                    if k == "type":
                        p_type = tokens[idx + 1]
                        idx += 2
                    elif k == "nFaces":
                        n_faces = int(tokens[idx + 1])
                        idx += 2
                    elif k == "startFace":
                        start_face = int(tokens[idx + 1])
                        idx += 2
                    else:
                        idx += 1
                patches.append(FoamBoundaryPatch(patch_name, p_type, start_face, n_faces))
            idx += 1

        return patches

    @classmethod
    def load_field(
        cls,
        field_path: Union[str, Path],
        n_cells: Optional[int] = None,
        mesh: Optional[Any] = None,
    ) -> Dict[str, Any]:
        """Loads a volScalarField or volVectorField including boundaryField and owner fallbacks.

        Args:
            field_path: Path to field file (e.g. 0/U, 0/p, 0/T).
            n_cells: Optional expected cell count for uniform internalField sizing.
            mesh: Optional FoamMesh or UnstructuredMesh for zeroGradient/calculated fallback.

        Returns:
            Dictionary containing:
            - name: Field name
            - dimensions: 7-element SI dimension vector [kg, m, s, K, mol, A, cd]
            - internal_field: NumPy array of shape (N,) or (N, 3)
            - is_vector: Boolean
            - boundary_fields: Dict mapping patch_name -> dict(type, data, source, is_fallback)
        """
        raw = cls._read_raw(field_path)
        is_binary = cls._check_format_binary(raw)
        bin_lists: Dict[str, Tuple[np.ndarray, bool]] = {}
        if is_binary:
            arch_head = raw[:2048].decode("latin-1", errors="ignore")
            scalar_dt = np.dtype("<f4") if re.search(r"scalar\s*=\s*32", arch_head) else np.dtype("<f8")
            list_re = re.compile(rb"nonuniform\s+List<(scalar|vector)>\s+(\d+)\s*\(")
            sanitized = bytearray()
            cursor = 0
            b_idx = 0
            while cursor < len(raw):
                m = list_re.search(raw, cursor)
                if not m:
                    sanitized.extend(raw[cursor:])
                    break
                sanitized.extend(raw[cursor : m.start()])
                is_vec_m = m.group(1) == b"vector"
                cnt_m = int(m.group(2))
                comps = 3 if is_vec_m else 1
                # OpenFOAM writes raw IEEE-754 bytes immediately after '('.
                b_start = m.end()
                byte_len = cnt_m * comps * scalar_dt.itemsize
                b_end = b_start + byte_len
                if b_end <= len(raw):
                    arr = np.frombuffer(raw, dtype=scalar_dt, count=cnt_m * comps, offset=b_start).astype(np.float64, copy=True)
                    if is_vec_m:
                        arr = arr.reshape(cnt_m, 3)
                    placeholder = f"__BIN_LIST_{b_idx}__"
                    bin_lists[placeholder] = (arr, is_vec_m)
                    sanitized.extend(f" {placeholder} ".encode("ascii"))
                    b_idx += 1
                    close_pos = b_end
                    if close_pos < len(raw) and raw[close_pos : close_pos + 1] == b")":
                        close_pos += 1
                    cursor = close_pos
                else:
                    sanitized.extend(raw[m.start() : m.end()])
                    cursor = m.end()
            text = sanitized.decode("utf-8", errors="ignore")
        else:
            text = raw.decode("utf-8", errors="ignore")
        clean_text = cls._strip_comments(text)
        tokens = clean_text.replace(";", " ; ").replace("[", " [ ").replace("]", " ] ").replace("(", " ( ").replace(")", " ) ").replace("{", " { ").replace("}", " } ").split()

        result: Dict[str, Any] = {
            "name": Path(field_path).name.replace(".gz", ""),
            "dimensions": [0] * 7,
            "internal_field": None,
            "is_vector": False,
            "boundary_fields": {},
        }

        raw_boundaries: Dict[str, Dict[str, Any]] = {}
        idx = 0
        while idx < len(tokens):
            tok = tokens[idx]
            if tok == "dimensions":
                if idx + 1 < len(tokens) and tokens[idx + 1] == "[":
                    dims = [int(v) for v in tokens[idx + 2 : idx + 9]]
                    result["dimensions"] = dims
                    idx += 9
            elif tok == "internalField":
                kind = tokens[idx + 1]
                if kind in bin_lists:
                    arr_b, is_vec_b = bin_lists[kind]
                    result["internal_field"] = arr_b
                    result["is_vector"] = is_vec_b
                    idx += 2
                elif kind == "uniform":
                    val_tok = tokens[idx + 2]
                    if val_tok == "(":
                        vx = float(tokens[idx + 3])
                        vy = float(tokens[idx + 4])
                        vz = float(tokens[idx + 5])
                        count = n_cells if n_cells is not None else 1
                        result["internal_field"] = np.tile([vx, vy, vz], (count, 1))
                        result["is_vector"] = True
                        idx += 7
                    else:
                        s = float(val_tok)
                        count = n_cells if n_cells is not None else 1
                        result["internal_field"] = np.full(count, s, dtype=np.float64)
                        result["is_vector"] = False
                        idx += 3
                elif kind == "nonuniform":
                    type_tok = tokens[idx + 1 + 1]
                    is_vec = "vector" in type_tok
                    count = int(tokens[idx + 3])
                    result["is_vector"] = is_vec
                    idx += 5  # past '('
                    if is_vec:
                        vecs = np.zeros((count, 3), dtype=np.float64)
                        for c in range(count):
                            assert tokens[idx] == "("
                            vecs[c, 0] = float(tokens[idx + 1])
                            vecs[c, 1] = float(tokens[idx + 2])
                            vecs[c, 2] = float(tokens[idx + 3])
                            idx += 5
                        result["internal_field"] = vecs
                    else:
                        vals = np.zeros(count, dtype=np.float64)
                        for c in range(count):
                            vals[c] = float(tokens[idx])
                            idx += 1
                        result["internal_field"] = vals
            elif tok == "boundaryField":
                if idx + 1 < len(tokens) and tokens[idx + 1] == "{":
                    idx += 2
                    while idx < len(tokens) and tokens[idx] != "}":
                        patch_name = tokens[idx]
                        idx += 1
                        if idx < len(tokens) and tokens[idx] == "{":
                            idx += 1
                            ptype = "patch"
                            pdata: Optional[Union[float, np.ndarray]] = None
                            is_uniform = True

                            while idx < len(tokens) and tokens[idx] != "}":
                                key = tokens[idx]
                                if key == "type":
                                    ptype = tokens[idx + 1]
                                    idx += 2
                                elif key == "value":
                                    vkind = tokens[idx + 1]
                                    if vkind in bin_lists:
                                        pdata = bin_lists[vkind][0]
                                        is_uniform = False
                                        idx += 2
                                    elif vkind == "uniform":
                                        val_tok = tokens[idx + 2]
                                        if val_tok == "(":
                                            vx = float(tokens[idx + 3])
                                            vy = float(tokens[idx + 4])
                                            vz = float(tokens[idx + 5])
                                            pdata = np.array([vx, vy, vz], dtype=np.float64)
                                            idx += 7
                                        else:
                                            pdata = float(val_tok)
                                            idx += 3
                                    elif vkind == "nonuniform":
                                        type_tok = tokens[idx + 2]
                                        is_v = "vector" in type_tok
                                        count = int(tokens[idx + 3])
                                        is_uniform = False
                                        idx += 5
                                        if is_v:
                                            v_arr = np.zeros((count, 3), dtype=np.float64)
                                            for c in range(count):
                                                if tokens[idx] == "(":
                                                    v_arr[c, 0] = float(tokens[idx + 1])
                                                    v_arr[c, 1] = float(tokens[idx + 2])
                                                    v_arr[c, 2] = float(tokens[idx + 3])
                                                    idx += 5
                                                else:
                                                    idx += 1
                                            pdata = v_arr
                                        else:
                                            s_arr = np.zeros(count, dtype=np.float64)
                                            for c in range(count):
                                                s_arr[c] = float(tokens[idx])
                                                idx += 1
                                            pdata = s_arr
                                    else:
                                        idx += 1
                                else:
                                    idx += 1
                            raw_boundaries[patch_name] = {
                                "type": ptype,
                                "data": pdata,
                                "is_uniform": is_uniform,
                            }
                        idx += 1
            idx += 1

        # Resolve boundary fields and fallback
        patch_info: Dict[str, Tuple[int, int]] = {}
        owner_array: Optional[np.ndarray] = None

        if mesh is not None:
            if hasattr(mesh, "boundaries"):
                if isinstance(mesh.boundaries, list):
                    patch_info = {b.name: (b.start_face, b.n_faces) for b in mesh.boundaries}
                elif isinstance(mesh.boundaries, dict):
                    patch_info = {k: (v[0], v[1]) for k, v in mesh.boundaries.items()}
            if hasattr(mesh, "owner"):
                owner_array = np.asarray(mesh.owner, dtype=np.int64)

        internal_f = result["internal_field"]
        is_vec = result["is_vector"]

        for p_name, p_dict in raw_boundaries.items():
            ptype = p_dict["type"]
            pdata = p_dict["data"]
            fell_back = False

            if (pdata is None or ptype in ("zeroGradient", "calculated")) and owner_array is not None and p_name in patch_info:
                start_f, n_f = patch_info[p_name]
                face_owners = owner_array[start_f : start_f + n_f]
                if internal_f is not None:
                    pdata = internal_f[face_owners].copy()
                    fell_back = True

            source_str = "owner_cell_fallback" if fell_back else "boundary_field"
            result["boundary_fields"][p_name] = {
                "type": ptype,
                "data": pdata,
                "values": pdata,
                "source": source_str,
                "is_fallback": fell_back,
            }

        return result

    @staticmethod
    def write_field(
        field_path: Union[str, Path],
        field_name: str,
        dimensions: Sequence[int],
        internal_field: Union[float, Sequence[float], np.ndarray],
        boundary_fields: Optional[Dict[str, Any]] = None,
        write_binary: bool = False,
    ) -> Path:
        """Delegates to module-level :func:`write_field` for OpenFOAM field export."""
        return write_field(
            field_path=field_path,
            field_name=field_name,
            dimensions=dimensions,
            internal_field=internal_field,
            boundary_fields=boundary_fields,
            write_binary=write_binary,
        )


def list_time_dirs(case_path: Union[str, Path]) -> List[TimeStepInfo]:
    """Discovers numeric time directories in an OpenFOAM case.

    Tags reconstructed vs processor_only status and lists available fields.

    Args:
        case_path: Path to case directory.

    Returns:
        List of TimeStepInfo instances sorted in ascending numerical time order.
    """
    case_dir = Path(case_path).resolve()
    if not case_dir.exists():
        raise FileNotFoundError(f"Case directory does not exist: {case_dir}")

    time_map: Dict[str, Tuple[float, bool]] = {}

    # 1. Root case directory
    for item in case_dir.iterdir():
        if item.is_dir():
            name = item.name
            try:
                t_val = float(name)
                time_map[name] = (t_val, True)
            except ValueError:
                pass

    # 2. Decomposed processor directories
    proc_idx = 0
    while True:
        proc_dir = case_dir / f"processor{proc_idx}"
        if not proc_dir.exists():
            break
        for item in proc_dir.iterdir():
            if item.is_dir():
                name = item.name
                try:
                    t_val = float(name)
                    if name not in time_map:
                        time_map[name] = (t_val, False)
                except ValueError:
                    pass
        proc_idx += 1

    time_steps: List[TimeStepInfo] = []
    for dir_name, (t_val, reconstructed) in time_map.items():
        target_dir = case_dir / dir_name if reconstructed else case_dir / "processor0" / dir_name
        available_fields: List[str] = []
        if target_dir.exists():
            for f_item in target_dir.iterdir():
                if f_item.is_file():
                    fname = f_item.name
                    if not fname.startswith(".") and fname != "uniform":
                        clean_name = fname[:-3] if fname.endswith(".gz") else fname
                        if clean_name not in available_fields:
                            available_fields.append(clean_name)
        available_fields.sort()

        time_steps.append(
            TimeStepInfo(
                time=t_val,
                time_dir=dir_name,
                reconstructed=reconstructed,
                available_fields=available_fields,
            )
        )

    time_steps.sort(key=lambda x: x.time)
    return time_steps


def write_field(
    field_path: Union[str, Path],
    field_name: str,
    dimensions: Sequence[int],
    internal_field: Union[float, Sequence[float], np.ndarray],
    boundary_fields: Optional[Dict[str, Any]] = None,
    write_binary: bool = False,
) -> Path:
    """Exports a volScalarField or volVectorField to standard OpenFOAM syntax (ASCII or Binary).

    Args:
        field_path: Destination file path.
        field_name: Field name (e.g. 'U', 'p', 'T').
        dimensions: 7-element SI dimensions list [kg, m, s, K, mol, A, cd].
        internal_field: Scalar value, array, or vector array.
        boundary_fields: Optional dict mapping patch names to dict(type=..., data=...).
        write_binary: If True, writes binary IEEE-754 little-endian payload with format binary;.

    Returns:
        Path to the written field file.
    """
    p = Path(field_path).resolve()
    p.parent.mkdir(parents=True, exist_ok=True)

    dims = [int(d) for d in dimensions]
    if len(dims) != 7:
        raise ValueError(f"OpenFOAM dimensions must have exactly 7 entries, got {dims}")

    arr = np.asarray(internal_field)
    is_vector = (arr.ndim == 2 and arr.shape[1] == 3) or (
        arr.ndim == 1 and len(arr) == 3 and isinstance(internal_field, (list, tuple)) and not hasattr(internal_field[0], "__len__")
    )

    if arr.ndim == 0:
        is_vector = False
        is_uniform = True
    elif arr.ndim == 1 and len(arr) == 3 and isinstance(internal_field, (list, tuple)) and not hasattr(internal_field[0], "__len__"):
        is_vector = True
        is_uniform = True
    elif arr.ndim == 1:
        is_vector = False
        is_uniform = False
    elif arr.ndim == 2 and arr.shape[1] == 3:
        is_vector = True
        is_uniform = False
    else:
        is_vector = False
        is_uniform = True

    class_name = "volVectorField" if is_vector else "volScalarField"
    fmt = "binary" if write_binary else "ascii"

    header = (
        "/*--------------------------------*- C++ -*----------------------------------*\\\n"
        "| =========                 |                                                 |\n"
        "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
        "|  \\\\    /   O peration     | Version:  2406                                  |\n"
        "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
        "|    \\\\/     M anipulation  |                                                 |\n"
        "\\*---------------------------------------------------------------------------*/\n"
        "FoamFile\n"
        "{\n"
        "    version     2.0;\n"
        f"    format      {fmt};\n"
        f"    class       {class_name};\n"
        '    location    "0";\n'
        f"    object      {field_name};\n"
        "}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
    )

    dim_str = f"dimensions      [{' '.join(str(d) for d in dims)}];\n\n"

    # Internal field block
    if is_uniform:
        if is_vector:
            v = arr.flatten()
            internal_str = f"internalField   uniform ({v[0]:.15g} {v[1]:.15g} {v[2]:.15g});\n\n"
            int_bytes = None
        else:
            val = float(arr)
            internal_str = f"internalField   uniform {val:.15g};\n\n"
            int_bytes = None
    else:
        count = len(arr)
        type_token = "List<vector>" if is_vector else "List<scalar>"
        if write_binary:
            internal_str = f"internalField   nonuniform {type_token} {count}\n(\n"
            int_bytes = np.ascontiguousarray(arr, dtype=np.float64).tobytes()
        else:
            lines = [f"internalField   nonuniform {type_token} {count}\n(\n"]
            if is_vector:
                for row in arr:
                    lines.append(f"({row[0]:.15g} {row[1]:.15g} {row[2]:.15g})\n")
            else:
                for val in arr:
                    lines.append(f"{val:.15g}\n")
            lines.append(")\n;\n\n")
            internal_str = "".join(lines)
            int_bytes = None

    # Boundary field block
    b_lines = ["boundaryField\n{\n"]
    b_dict = boundary_fields or {}

    for pname, pinfo in b_dict.items():
        b_lines.append(f"    {pname}\n    {{\n")
        ptype = pinfo.get("type", "patch") if isinstance(pinfo, dict) else "patch"
        b_lines.append(f"        type            {ptype};\n")

        pdata = pinfo.get("data") if isinstance(pinfo, dict) else pinfo
        if pdata is not None:
            p_arr = np.asarray(pdata)
            if p_arr.ndim == 0:
                b_lines.append(f"        value           uniform {float(p_arr):.15g};\n")
            elif p_arr.ndim == 1 and len(p_arr) == 3 and isinstance(pdata, (list, tuple)) and not hasattr(pdata[0], "__len__"):
                pv = p_arr.flatten()
                b_lines.append(f"        value           uniform ({pv[0]:.15g} {pv[1]:.15g} {pv[2]:.15g});\n")
            else:
                p_count = len(p_arr)
                p_is_vec = (p_arr.ndim == 2 and p_arr.shape[1] == 3)
                p_type_tok = "List<vector>" if p_is_vec else "List<scalar>"
                b_lines.append(f"        value           nonuniform {p_type_tok} {p_count}\n(\n")
                if p_is_vec:
                    for row in p_arr:
                        b_lines.append(f"({row[0]:.15g} {row[1]:.15g} {row[2]:.15g})\n")
                else:
                    for val in p_arr:
                        b_lines.append(f"{val:.15g}\n")
                b_lines.append(");\n")
        b_lines.append("    }\n")
    b_lines.append("}\n\n// ************************************************************************* //\n")

    boundary_str = "".join(b_lines)

    if write_binary:
        with open(p, "wb") as f:
            f.write(header.encode("utf-8"))
            f.write(dim_str.encode("utf-8"))
            f.write(internal_str.encode("utf-8"))
            if int_bytes is not None:
                f.write(int_bytes)
                f.write(b"\n);\n\n")
            f.write(boundary_str.encode("utf-8"))
    else:
        with open(p, "w", encoding="utf-8") as f:
            f.write(header)
            f.write(dim_str)
            f.write(internal_str)
            f.write(boundary_str)

    return p
