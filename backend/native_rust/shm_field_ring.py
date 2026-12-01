"""Cross-Process OS Shared-Memory CFDFLD03 Multi-Field SPMC Ring (Python FFI Wrapper)."""

from __future__ import annotations

import ctypes
from typing import Any, Dict, List, Optional, Tuple
import numpy as np

from backend.native_rust.foam_reader import _load_rust_foam_fast_io

_SHM_BOUND = False


def _bind_shm_abi(lib: ctypes.CDLL) -> ctypes.CDLL:
    global _SHM_BOUND
    if _SHM_BOUND:
        return lib
    lib.cfdfld03_shm_create.argtypes = [ctypes.c_char_p, ctypes.c_uint64]
    lib.cfdfld03_shm_create.restype = ctypes.c_void_p
    lib.cfdfld03_shm_open.argtypes = [ctypes.c_char_p]
    lib.cfdfld03_shm_open.restype = ctypes.c_void_p
    lib.cfdfld03_shm_close.argtypes = [ctypes.c_void_p]
    lib.cfdfld03_shm_close.restype = None

    lib.cfdfld03_shm_begin_publish.argtypes = [
        ctypes.c_void_p,
        ctypes.c_uint64,
        ctypes.c_double,
    ]
    lib.cfdfld03_shm_begin_publish.restype = ctypes.c_int32

    lib.cfdfld03_shm_append_field_f32.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int32,
        ctypes.c_char_p,
        ctypes.c_uint32,
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_uint64,
    ]
    lib.cfdfld03_shm_append_field_f32.restype = ctypes.c_int32

    lib.cfdfld03_shm_append_field_f64.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int32,
        ctypes.c_char_p,
        ctypes.c_uint32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_uint64,
    ]
    lib.cfdfld03_shm_append_field_f64.restype = ctypes.c_int32

    lib.cfdfld03_shm_commit_publish.argtypes = [ctypes.c_void_p, ctypes.c_int32]
    lib.cfdfld03_shm_commit_publish.restype = ctypes.c_int32

    lib.cfdfld03_shm_read_field_f32.argtypes = [
        ctypes.c_void_p,
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint32),
    ]
    lib.cfdfld03_shm_read_field_f32.restype = ctypes.c_int32

    lib.cfdfld03_shm_read_field_f64.argtypes = [
        ctypes.c_void_p,
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint32),
    ]
    lib.cfdfld03_shm_read_field_f64.restype = ctypes.c_int32

    lib.cfdfld03_shm_field_count.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.cfdfld03_shm_field_count.restype = ctypes.c_int32

    lib.cfdfld03_shm_field_name.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int32,
        ctypes.c_char_p,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.cfdfld03_shm_field_name.restype = ctypes.c_int32

    _SHM_BOUND = True
    return lib


def _require_shm_lib() -> ctypes.CDLL:
    lib = _load_rust_foam_fast_io()
    if lib is None or not hasattr(lib, "cfdfld03_shm_create"):
        raise RuntimeError(
            "Rust foam_fast_io library with cfdfld03_shm_* support is not available."
        )
    return _bind_shm_abi(lib)


class ShmFieldRingWriter:
    """Owner/producer handle for cross-process OS Shared-Memory CFDFLD03 Multi-Field Ring."""

    def __init__(self, name: str, slot_payload_bytes: int):
        self.lib = _require_shm_lib()
        self.name = name
        self._handle = self.lib.cfdfld03_shm_create(
            name.encode("utf-8"), int(slot_payload_bytes)
        )
        if not self._handle:
            raise RuntimeError(f"Failed to create OS shared-memory ring '{name}'")

    def close(self) -> None:
        if getattr(self, "_handle", None):
            self.lib.cfdfld03_shm_close(self._handle)
            self._handle = None

    def __enter__(self) -> "ShmFieldRingWriter":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()

    def publish_fields(
        self, step_id: int, sim_time: float, fields: Dict[str, np.ndarray]
    ) -> int:
        if not self._handle:
            raise RuntimeError("ShmFieldRingWriter is closed")
        slot_idx = int(
            self.lib.cfdfld03_shm_begin_publish(
                self._handle, int(step_id), float(sim_time)
            )
        )
        if slot_idx < 0:
            raise RuntimeError(f"begin_publish failed with rc={slot_idx}")

        for fname, arr in fields.items():
            np_arr = np.asarray(arr)
            if np_arr.ndim == 1:
                comps = 1
            elif np_arr.ndim == 2:
                comps = int(np_arr.shape[1])
            else:
                raise ValueError(f"Field '{fname}' must be 1D or 2D, got {np_arr.ndim}D")

            name_b = fname.encode("utf-8")[:15]
            if np_arr.dtype == np.float32:
                c_arr = np.ascontiguousarray(np_arr, dtype=np.float32)
                rc = int(
                    self.lib.cfdfld03_shm_append_field_f32(
                        self._handle,
                        slot_idx,
                        name_b,
                        comps,
                        c_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                        int(c_arr.size),
                    )
                )
            else:
                c_arr = np.ascontiguousarray(np_arr, dtype=np.float64)
                rc = int(
                    self.lib.cfdfld03_shm_append_field_f64(
                        self._handle,
                        slot_idx,
                        name_b,
                        comps,
                        c_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                        int(c_arr.size),
                    )
                )
            if rc != 0:
                raise RuntimeError(f"append_field '{fname}' failed with rc={rc}")

        rc = int(self.lib.cfdfld03_shm_commit_publish(self._handle, slot_idx))
        if rc != 0:
            raise RuntimeError(f"commit_publish failed with rc={rc}")
        return slot_idx


class ShmFieldRingReader:
    """Consumer handle for cross-process OS Shared-Memory CFDFLD03 Multi-Field Ring."""

    def __init__(self, name: str):
        self.lib = _require_shm_lib()
        self.name = name
        self._handle = self.lib.cfdfld03_shm_open(name.encode("utf-8"))
        if not self._handle:
            raise RuntimeError(f"Failed to open OS shared-memory ring '{name}'")

    def close(self) -> None:
        if getattr(self, "_handle", None):
            self.lib.cfdfld03_shm_close(self._handle)
            self._handle = None

    def __enter__(self) -> "ShmFieldRingReader":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()

    def list_fields(self) -> Tuple[int, float, List[Tuple[str, int, int, int]]]:
        if not self._handle:
            raise RuntimeError("ShmFieldRingReader is closed")
        step_out = ctypes.c_uint64(0)
        time_out = ctypes.c_double(0.0)
        n = int(
            self.lib.cfdfld03_shm_field_count(
                self._handle, ctypes.byref(step_out), ctypes.byref(time_out)
            )
        )
        if n <= 0:
            return int(step_out.value), float(time_out.value), []
        items: List[Tuple[str, int, int, int]] = []
        name_buf = ctypes.create_string_buffer(32)
        dtype_out = ctypes.c_uint32(0)
        comps_out = ctypes.c_uint32(0)
        len_out = ctypes.c_uint64(0)
        for i in range(n):
            rc = int(
                self.lib.cfdfld03_shm_field_name(
                    self._handle,
                    i,
                    name_buf,
                    32,
                    ctypes.byref(dtype_out),
                    ctypes.byref(comps_out),
                    ctypes.byref(len_out),
                )
            )
            if rc == 0:
                items.append(
                    (
                        name_buf.value.decode("utf-8", errors="replace"),
                        int(dtype_out.value),
                        int(comps_out.value),
                        int(len_out.value),
                    )
                )
        return int(step_out.value), float(time_out.value), items

    def read_field(self, name: str, dtype: int, expected_len: int) -> Optional[Tuple[int, float, np.ndarray]]:
        if not self._handle:
            raise RuntimeError("ShmFieldRingReader is closed")
        step_out = ctypes.c_uint64(0)
        time_out = ctypes.c_double(0.0)
        len_out = ctypes.c_uint64(0)
        comps_out = ctypes.c_uint32(0)
        cap = max(int(expected_len), 1)
        name_b = name.encode("utf-8")

        if dtype == 0:
            buf = np.empty(cap, dtype=np.float32)
            rc = int(
                self.lib.cfdfld03_shm_read_field_f32(
                    self._handle,
                    name_b,
                    ctypes.byref(step_out),
                    ctypes.byref(time_out),
                    buf.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    cap,
                    ctypes.byref(len_out),
                    ctypes.byref(comps_out),
                )
            )
        else:
            buf = np.empty(cap, dtype=np.float64)
            rc = int(
                self.lib.cfdfld03_shm_read_field_f64(
                    self._handle,
                    name_b,
                    ctypes.byref(step_out),
                    ctypes.byref(time_out),
                    buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    cap,
                    ctypes.byref(len_out),
                    ctypes.byref(comps_out),
                )
            )
        if rc == 1:
            return None
        if rc == -4:
            return self.read_field(name, dtype, int(len_out.value))
        if rc != 0:
            raise RuntimeError(f"read_field '{name}' failed with rc={rc}")
        actual = int(len_out.value)
        comps = max(1, int(comps_out.value))
        out = buf[:actual].copy()
        if comps > 1 and actual % comps == 0:
            out = out.reshape((actual // comps, comps))
        return int(step_out.value), float(time_out.value), out

    def read_latest_fields(self) -> Tuple[int, float, Dict[str, np.ndarray]]:
        step, sim_time, meta = self.list_fields()
        out: Dict[str, np.ndarray] = {}
        for fname, dtype, _comps, flen in meta:
            res = self.read_field(fname, dtype, max(1, flen))
            if res is not None:
                step, sim_time, arr = res
                out[fname] = arr
        return step, sim_time, out
