"""Agnocast-principle variable-size zero-copy SHM slab pool (`CFDFLD04`) client.

Provides `ShmSlabPublisher`, `ShmSlabSubscriber`, `SlabLease`, and `SlabStats`
ctypes wrappers over the compiled Rust `foam_fast_io` native library
(`foam_shm_slab_*` C-ABI).
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from pathlib import Path
import sys
from typing import Any, Dict, Optional, Tuple, Union

import numpy as np

from backend.native_rust.foam_reader import _load_rust_foam_fast_io

SHM_DTYPE_F32 = 0
SHM_DTYPE_F64 = 1
SHM_DTYPE_BYTES = 2
SHM_DTYPE_I64 = 3
SHM_DTYPE_I32 = 4

_DTYPE_TO_NUMPY: Dict[int, Any] = {
    SHM_DTYPE_F32: np.float32,
    SHM_DTYPE_F64: np.float64,
    SHM_DTYPE_BYTES: np.uint8,
    SHM_DTYPE_I64: np.int64,
    SHM_DTYPE_I32: np.int32,
}
_DTYPE_TO_CTYPE: Dict[int, Any] = {
    SHM_DTYPE_F32: ctypes.c_float,
    SHM_DTYPE_F64: ctypes.c_double,
    SHM_DTYPE_BYTES: ctypes.c_uint8,
    SHM_DTYPE_I64: ctypes.c_int64,
    SHM_DTYPE_I32: ctypes.c_int32,
}
_NUMPY_TO_SHM_DTYPE: Dict[Any, int] = {
    np.dtype(np.float32): SHM_DTYPE_F32,
    np.dtype(np.float64): SHM_DTYPE_F64,
    np.dtype(np.uint8): SHM_DTYPE_BYTES,
    np.dtype(np.int64): SHM_DTYPE_I64,
    np.dtype(np.int32): SHM_DTYPE_I32,
}

_SLAB_LIB_CACHE: Optional[ctypes.CDLL] = None


class _FoamSlabLeaseInfoC(ctypes.Structure):
    """C-ABI mirror of `FoamSlabLeaseInfo` in `ffi.rs`."""

    _fields_ = [
        ("seq", ctypes.c_uint64), ("step_id", ctypes.c_uint64), ("sim_time", ctypes.c_double),
        ("extent_offset", ctypes.c_uint64), ("extent_len", ctypes.c_uint64),
        ("payload_len", ctypes.c_uint64), ("data_ptr", ctypes.c_void_p),
        ("desc_idx", ctypes.c_uint32), ("lease_slot", ctypes.c_uint32),
        ("num_fields", ctypes.c_uint32), ("flags", ctypes.c_uint32),
        ("crc32c", ctypes.c_uint32), ("active_readers", ctypes.c_uint32),
    ]


class _FoamSlabStatsC(ctypes.Structure):
    """C-ABI mirror of `FoamSlabStats` in `ffi.rs`."""

    _fields_ = [
        ("pool_bytes", ctypes.c_uint64), ("latest_seq", ctypes.c_uint64),
        ("total_published", ctypes.c_uint64), ("total_bytes_published", ctypes.c_uint64),
        ("active_extents", ctypes.c_uint32), ("reclaimed_leases", ctypes.c_uint32),
        ("used_bytes", ctypes.c_uint64), ("free_bytes", ctypes.c_uint64),
    ]


@dataclass(frozen=True)
class SlabStats:
    """Telemetry snapshot of a `CFDFLD04` shared-memory slab pool."""

    pool_bytes: int
    latest_seq: int
    total_published: int
    total_bytes_published: int
    active_extents: int
    reclaimed_leases: int
    used_bytes: int
    free_bytes: int


def _fallback_lib_paths() -> Tuple[Path, ...]:
    """Return candidate paths to the compiled `foam_fast_io` shared library."""
    rust_root = Path(__file__).resolve().parents[1] / "native_rust" / "foam_fast_io"
    if sys.platform == "win32":
        lib_name = "foam_fast_io.dll"
    elif sys.platform == "darwin":
        lib_name = "libfoam_fast_io.dylib"
    else:
        lib_name = "libfoam_fast_io.so"
    return (
        rust_root / "target" / "release" / lib_name,
        rust_root / lib_name,
        rust_root / "target" / "debug" / lib_name,
    )


def _bind_slab_abi(lib: ctypes.CDLL) -> ctypes.CDLL:
    """Configure ctypes signatures for all `foam_shm_slab_*` entrypoints."""
    vp, cp = ctypes.c_void_p, ctypes.c_char_p
    u32, u64, i32, f64 = ctypes.c_uint32, ctypes.c_uint64, ctypes.c_int32, ctypes.c_double
    u8p, u32p, u64p = ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(u32), ctypes.POINTER(u64)
    sigs = {
        "foam_last_error": ([], cp),
        "foam_shm_slab_create": ([cp, u64], vp),
        "foam_shm_slab_open": ([cp], vp),
        "foam_shm_slab_close": ([vp], None),
        "foam_shm_slab_publish_bytes": ([vp, u64, f64, u32, u8p, u64, u64p], i32),
        "foam_shm_slab_begin_fields": ([vp, u64, f64, u32, u64, u32], i32),
        "foam_shm_slab_write_field": ([vp, i32, u32, cp, u32, u32, u64, u8p, u64], i32),
        "foam_shm_slab_commit_fields": ([vp, i32, u64p], i32),
        "foam_shm_slab_wait_for_next": ([vp, u64, u32, u64p], i32),
        "foam_shm_slab_acquire_latest": ([vp, ctypes.POINTER(_FoamSlabLeaseInfoC)], i32),
        "foam_shm_slab_acquire_seq": ([vp, u64, ctypes.POINTER(_FoamSlabLeaseInfoC)], i32),
        "foam_shm_slab_release_lease": ([vp, u32, u32], i32),
        "foam_shm_slab_verify_lease_crc": ([vp, u32], i32),
        "foam_shm_slab_lease_field_info": (
            [vp, u32, u32, cp, u64, u32p, u32p, u64p, u64p, ctypes.POINTER(vp)],
            i32,
        ),
        "foam_shm_slab_reclaim_dead": ([vp], i32),
        "foam_shm_slab_stats": ([vp, ctypes.POINTER(_FoamSlabStatsC)], i32),
        "foam_shm_slab_desc_refcount": ([vp, u32], i32),
    }
    for name, (argtypes, restype) in sigs.items():
        fn = getattr(lib, name)
        fn.argtypes = argtypes
        fn.restype = restype
    return lib


def load_shm_slab_lib() -> ctypes.CDLL:
    """Load the compiled `foam_fast_io` native library with `CFDFLD04` slab ABI."""
    global _SLAB_LIB_CACHE
    if _SLAB_LIB_CACHE is not None:
        return _SLAB_LIB_CACHE

    lib = _load_rust_foam_fast_io()
    if lib is not None and hasattr(lib, "foam_shm_slab_create"):
        _SLAB_LIB_CACHE = _bind_slab_abi(lib)
        return _SLAB_LIB_CACHE

    for candidate in _fallback_lib_paths():
        if candidate.is_file():
            loaded = ctypes.CDLL(str(candidate))
            if hasattr(loaded, "foam_shm_slab_create"):
                _SLAB_LIB_CACHE = _bind_slab_abi(loaded)
                return _SLAB_LIB_CACHE

    raise RuntimeError(
        "Rust foam_fast_io library with foam_shm_slab_* symbols is not available. "
        "Build backend/native_rust/foam_fast_io with `cargo build --release`."
    )


def _last_error(lib: ctypes.CDLL) -> str:
    """Return the thread-local error message from `foam_last_error()`."""
    raw = lib.foam_last_error()
    return raw.decode("utf-8", errors="replace") if raw else "unknown native error"


def _read_stats(lib: ctypes.CDLL, handle: ctypes.c_void_p) -> SlabStats:
    """Fetch `SlabStats` from an open slab pool handle."""
    raw = _FoamSlabStatsC()
    rc = int(lib.foam_shm_slab_stats(handle, ctypes.byref(raw)))
    if rc != 0:
        raise RuntimeError(f"foam_shm_slab_stats failed (rc={rc}): {_last_error(lib)}")
    return SlabStats(
        int(raw.pool_bytes), int(raw.latest_seq), int(raw.total_published),
        int(raw.total_bytes_published), int(raw.active_extents),
        int(raw.reclaimed_leases), int(raw.used_bytes), int(raw.free_bytes),
    )


class SlabLease:
    """Zero-copy read lease pinning a variable-size extent in shared memory.

    Use as a context manager (`with sub.acquire_latest() as lease:`) or call
    `release()` explicitly so the publisher can recycle the slab extent.
    """

    def __init__(
        self,
        lib: ctypes.CDLL,
        pool_handle: ctypes.c_void_p,
        info: _FoamSlabLeaseInfoC,
    ) -> None:
        self._lib = lib
        self._pool_handle = pool_handle
        self._released = False
        self.seq = int(info.seq)
        self.step_id = int(info.step_id)
        self.sim_time = float(info.sim_time)
        self.extent_offset = int(info.extent_offset)
        self.extent_len = int(info.extent_len)
        self.payload_len = int(info.payload_len)
        self.data_ptr = int(info.data_ptr or 0)
        self.desc_idx = int(info.desc_idx)
        self.lease_slot = int(info.lease_slot)
        self.num_fields = int(info.num_fields)
        self.flags = int(info.flags)
        self.crc32c = int(info.crc32c)
        self.active_readers = int(info.active_readers)

    def _ensure_active(self) -> None:
        if self._released or not self._pool_handle:
            raise RuntimeError("SlabLease has already been released")

    def verify_crc(self) -> bool:
        """Verify CRC32C checksum over the pinned slab extent."""
        self._ensure_active()
        return int(self._lib.foam_shm_slab_verify_lease_crc(self._pool_handle, self.desc_idx)) == 0

    def as_memoryview(self) -> memoryview:
        """Return a zero-copy read-only `memoryview` over the raw SHM payload."""
        self._ensure_active()
        if self.payload_len == 0:
            return memoryview(b"")
        if not self.data_ptr:
            raise RuntimeError("SlabLease has null data pointer")
        buf = (ctypes.c_uint8 * self.payload_len).from_address(self.data_ptr)
        return memoryview(buf).toreadonly()

    def as_bytes(self) -> bytes:
        """Return an owned `bytes` copy of the pinned raw SHM payload."""
        self._ensure_active()
        return b"" if self.payload_len == 0 else ctypes.string_at(self.data_ptr, self.payload_len)

    def fields(self) -> Dict[str, np.ndarray]:
        """Return zero-copy read-only NumPy views for a multi-field snapshot."""
        self._ensure_active()
        out: Dict[str, np.ndarray] = {}
        name_buf = ctypes.create_string_buffer(32)
        dtype_c, comps_c = ctypes.c_uint32(0), ctypes.c_uint32(0)
        count_c, byte_len_c, ptr_c = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_void_p(0)

        for idx in range(self.num_fields):
            rc = int(
                self._lib.foam_shm_slab_lease_field_info(
                    self._pool_handle, self.desc_idx, idx, name_buf, 32,
                    ctypes.byref(dtype_c), ctypes.byref(comps_c),
                    ctypes.byref(count_c), ctypes.byref(byte_len_c), ctypes.byref(ptr_c),
                )
            )
            if rc != 0:
                raise RuntimeError(
                    f"lease_field_info[{idx}] failed (rc={rc}): {_last_error(self._lib)}"
                )
            fname = name_buf.value.decode("utf-8", errors="replace")
            dt_code, comps, count = int(dtype_c.value), max(1, int(comps_c.value)), int(count_c.value)
            if count == 0 or not ptr_c.value:
                arr = np.empty((0,), dtype=_DTYPE_TO_NUMPY[dt_code])
            else:
                typed_ptr = ctypes.cast(ptr_c.value, ctypes.POINTER(_DTYPE_TO_CTYPE[dt_code]))
                arr = np.ctypeslib.as_array(typed_ptr, shape=(count,))
                if comps > 1 and count % comps == 0:
                    arr = arr.reshape((count // comps, comps))
            arr.flags.writeable = False
            out[fname] = arr
        return out

    def copy_fields(self) -> Dict[str, np.ndarray]:
        """Return owned NumPy copies safe to retain after releasing the lease."""
        return {k: np.array(v, copy=True) for k, v in self.fields().items()}

    def release(self) -> None:
        """Release the reader lease and decrement the extent reference count."""
        if not self._released and self._pool_handle:
            self._released = True
            self._lib.foam_shm_slab_release_lease(self._pool_handle, self.lease_slot, self.desc_idx)

    def __enter__(self) -> "SlabLease":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.release()

    def __del__(self) -> None:
        try:
            self.release()
        except Exception:
            pass


class _SlabPoolBase:
    """Shared lifecycle and telemetry base for slab publisher/subscriber."""

    def __init__(self, name: str, handle: ctypes.c_void_p) -> None:
        self._lib = load_shm_slab_lib()
        self.name = name
        self._handle = handle

    def _require_open(self) -> ctypes.c_void_p:
        if not self._handle:
            raise RuntimeError(f"{type(self).__name__} is closed")
        return self._handle

    def reclaim_dead(self) -> int:
        """Immediately reclaim reader leases belonging to exited OS PIDs."""
        return int(self._lib.foam_shm_slab_reclaim_dead(self._require_open()))

    def stats(self) -> SlabStats:
        """Return live telemetry statistics for this slab pool."""
        return _read_stats(self._lib, self._require_open())

    def desc_refcount(self, desc_idx: int) -> int:
        """Return the live active reader refcount for descriptor `desc_idx`."""
        return int(self._lib.foam_shm_slab_desc_refcount(self._require_open(), int(desc_idx)))

    def close(self) -> None:
        """Unmap and close the shared-memory slab pool handle."""
        if getattr(self, "_handle", None):
            self._lib.foam_shm_slab_close(self._handle)
            self._handle = None

    def __enter__(self) -> Any:
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    def __del__(self) -> None:
        self.close()


class ShmSlabPublisher(_SlabPoolBase):
    """Owner/publisher handle for a `CFDFLD04` variable-size SHM slab pool."""

    def __init__(self, name: str, pool_bytes: int = 16 * 1024 * 1024) -> None:
        lib = load_shm_slab_lib()
        handle = lib.foam_shm_slab_create(name.encode("utf-8"), int(pool_bytes))
        if not handle:
            raise RuntimeError(
                f"Failed to create CFDFLD04 slab pool '{name}': {_last_error(lib)}"
            )
        super().__init__(name, handle)

    def publish_bytes(
        self,
        step_id: int,
        sim_time: float,
        payload: Union[bytes, bytearray, memoryview, np.ndarray],
        flags: int = 0,
    ) -> int:
        """Publish a variable-size byte blob into an exact-fit 64B-aligned extent."""
        handle = self._require_open()
        raw = bytes(payload) if not isinstance(payload, (bytes, bytearray)) else payload
        nbytes = len(raw)
        if nbytes == 0:
            data_ptr = ctypes.POINTER(ctypes.c_uint8)()
        elif isinstance(raw, bytearray):
            data_ptr = (ctypes.c_uint8 * nbytes).from_buffer(raw)
        else:
            data_ptr = ctypes.cast(ctypes.c_char_p(raw), ctypes.POINTER(ctypes.c_uint8))
        out_seq = ctypes.c_uint64(0)
        rc = int(
            self._lib.foam_shm_slab_publish_bytes(
                handle, int(step_id), float(sim_time), int(flags),
                data_ptr, nbytes, ctypes.byref(out_seq),
            )
        )
        if rc != 0:
            raise RuntimeError(f"publish_bytes failed (rc={rc}): {_last_error(self._lib)}")
        return int(out_seq.value)

    def publish_fields(
        self,
        step_id: int,
        sim_time: float,
        fields: Dict[str, np.ndarray],
        flags: int = 0,
    ) -> int:
        """Publish named 1D/2D NumPy fields into a single 64B-aligned slab extent."""
        handle = self._require_open()
        if not fields:
            raise ValueError("fields mapping must not be empty")

        prepared = []
        total_aligned = 0
        for fname, arr in fields.items():
            np_arr = np.asarray(arr)
            if np_arr.ndim not in (1, 2):
                raise ValueError(f"Field '{fname}' must be 1D or 2D, got {np_arr.ndim}D")
            comps = 1 if np_arr.ndim == 1 else int(np_arr.shape[1])
            if np_arr.dtype not in _NUMPY_TO_SHM_DTYPE:
                np_arr = np_arr.astype(np.float64)
            c_arr = np.ascontiguousarray(np_arr)
            total_aligned += (c_arr.nbytes + 63) & ~63
            prepared.append((fname, _NUMPY_TO_SHM_DTYPE[c_arr.dtype], comps, c_arr))

        desc_idx = int(
            self._lib.foam_shm_slab_begin_fields(
                handle, int(step_id), float(sim_time), int(flags), total_aligned, len(prepared)
            )
        )
        if desc_idx < 0:
            raise RuntimeError(f"begin_fields failed (rc={desc_idx}): {_last_error(self._lib)}")

        for idx, (fname, dt_code, comps, c_arr) in enumerate(prepared):
            rc = int(
                self._lib.foam_shm_slab_write_field(
                    handle, desc_idx, idx, fname.encode("utf-8")[:15], dt_code, comps,
                    int(c_arr.size), c_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                    int(c_arr.nbytes),
                )
            )
            if rc != 0:
                raise RuntimeError(f"write_field '{fname}' failed (rc={rc}): {_last_error(self._lib)}")

        out_seq = ctypes.c_uint64(0)
        rc = int(self._lib.foam_shm_slab_commit_fields(handle, desc_idx, ctypes.byref(out_seq)))
        if rc != 0:
            raise RuntimeError(f"commit_fields failed (rc={rc}): {_last_error(self._lib)}")
        return int(out_seq.value)


class ShmSlabSubscriber(_SlabPoolBase):
    """Consumer handle for a `CFDFLD04` variable-size SHM slab pool."""

    def __init__(self, name: str) -> None:
        lib = load_shm_slab_lib()
        handle = lib.foam_shm_slab_open(name.encode("utf-8"))
        if not handle:
            raise RuntimeError(
                f"Failed to open CFDFLD04 slab pool '{name}': {_last_error(lib)}"
            )
        super().__init__(name, handle)

    def wait_for_next(self, last_seq: int, timeout_ms: int = 1000) -> Optional[int]:
        """Block on OS event until `latest_seq > last_seq` or `timeout_ms` elapses."""
        out_seq = ctypes.c_uint64(0)
        rc = int(
            self._lib.foam_shm_slab_wait_for_next(
                self._require_open(), int(last_seq), int(timeout_ms), ctypes.byref(out_seq)
            )
        )
        if rc == 0:
            return int(out_seq.value)
        if rc == 1:
            return None
        raise RuntimeError(f"wait_for_next failed (rc={rc}): {_last_error(self._lib)}")

    def _acquire_with(self, fn_name: str, verify_crc: bool, *args: Any) -> Optional[SlabLease]:
        handle = self._require_open()
        info = _FoamSlabLeaseInfoC()
        rc = int(getattr(self._lib, fn_name)(handle, *args, ctypes.byref(info)))
        if rc == 1:
            return None
        if rc != 0:
            raise RuntimeError(f"{fn_name} failed (rc={rc}): {_last_error(self._lib)}")
        lease = SlabLease(self._lib, handle, info)
        if verify_crc and not lease.verify_crc():
            lease.release()
            raise RuntimeError(f"CRC32C mismatch on slab seq={lease.seq}")
        return lease

    def acquire_latest(self, verify_crc: bool = True) -> Optional[SlabLease]:
        """Pin and return a zero-copy `SlabLease` for the most recent publish."""
        return self._acquire_with("foam_shm_slab_acquire_latest", verify_crc)

    def acquire_seq(self, target_seq: int, verify_crc: bool = True) -> Optional[SlabLease]:
        """Pin and return a zero-copy `SlabLease` for a specific sequence number."""
        return self._acquire_with("foam_shm_slab_acquire_seq", verify_crc, int(target_seq))

    def read_latest_bytes(
        self, verify_crc: bool = True
    ) -> Optional[Tuple[int, int, float, bytes]]:
        """Acquire, verify, copy, and release the latest raw byte payload."""
        lease = self.acquire_latest(verify_crc=verify_crc)
        if lease is None:
            return None
        with lease:
            return lease.seq, lease.step_id, lease.sim_time, lease.as_bytes()

    def read_latest_fields(
        self, verify_crc: bool = True
    ) -> Optional[Tuple[int, int, float, Dict[str, np.ndarray]]]:
        """Acquire, verify, copy, and release the latest multi-field snapshot."""
        lease = self.acquire_latest(verify_crc=verify_crc)
        if lease is None:
            return None
        with lease:
            return lease.seq, lease.step_id, lease.sim_time, lease.copy_fields()
