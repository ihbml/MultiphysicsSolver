"""Asynchronous non-blocking binary checkpoint writer for CFD solver loops.

Decouples solver time-stepping from disk I/O via a dedicated background writer
thread and bounded queue (`drop_oldest` or `block` backpressure). Writes atomic
`.mphys` / VTK-HDF-compatible binary snapshots (`MPHYS001`..`MPHYSEOF`) and an
atomic `checkpoint_index.json` catalog with CRC32 + SHA-256 verification.
"""

from __future__ import annotations

from collections import deque
from dataclasses import asdict, dataclass, field
import hashlib
import json
import os
from pathlib import Path
import struct
import threading
import time
from typing import Any, Deque, Dict, List, Literal, Mapping, Optional, Sequence, Tuple, Union
import zlib

import numpy as np

from backend.ipc.dimensions import get_field_dimensions, validate_si_dimensions

MPHYS_HEADER_MAGIC = b"MPHYS001"
MPHYS_FOOTER_MAGIC = b"MPHYSEOF"
MPHYS_HEADER_SIZE = 64
BackpressurePolicy = Literal["drop_oldest", "block"]


@dataclass(frozen=True)
class CheckpointMetrics:
    """Throughput, latency, and backpressure telemetry for checkpoint writes."""

    submitted_count: int = 0
    written_count: int = 0
    dropped_count: int = 0
    failed_count: int = 0
    pending_count: int = 0
    queue_high_watermark: int = 0
    total_bytes_written: int = 0
    total_write_s: float = 0.0
    avg_write_mb_s: float = 0.0
    avg_submit_latency_ms: float = 0.0
    max_submit_latency_ms: float = 0.0
    last_error: str = ""

    def to_dict(self) -> Dict[str, Any]:
        """Serializes metrics to a plain dictionary."""
        return asdict(self)


@dataclass
class _CheckpointTask:
    step_index: int
    sim_time: float
    mesh_revision: int
    fields: Dict[str, np.ndarray]
    dimensions: Dict[str, List[int]]
    metadata: Dict[str, Any] = field(default_factory=dict)


def _atomic_write_bytes(target: Path, payload: bytes, sync_fsync: bool) -> None:
    """Writes bytes to a sibling temp file and atomically replaces `target`."""
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.parent / f".{target.name}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        with open(tmp_path, "wb") as fh:
            fh.write(payload)
            fh.flush()
            if sync_fsync:
                os.fsync(fh.fileno())
        os.replace(tmp_path, target)
    except Exception:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass
        raise


def _serialize_mphys_snapshot(task: _CheckpointTask, zlib_level: int) -> Tuple[bytes, Dict[str, Any]]:
    """Packs fields into an `.mphys` / VTK-HDF-compatible binary snapshot."""
    body, field_catalog, offset = bytearray(), {}, MPHYS_HEADER_SIZE
    overall_hasher = hashlib.sha256()

    for name in sorted(task.fields.keys()):
        arr = np.ascontiguousarray(task.fields[name])
        raw = arr.tobytes()
        compressed = zlib.compress(raw, level=zlib_level) if zlib_level > 0 else raw
        overall_hasher.update(raw)
        field_catalog[name] = {
            "vtkhdf_path": f"/VTKHDF/CellData/{name}", "dtype": str(arr.dtype),
            "shape": [int(s) for s in arr.shape], "si_dimensions": list(task.dimensions[name]),
            "byte_offset": offset, "compressed_bytes": len(compressed), "raw_bytes": len(raw),
            "compression": "zlib" if zlib_level > 0 else "none", "crc32": zlib.crc32(raw) & 0xFFFFFFFF,
        }
        body.extend(compressed)
        offset += len(compressed)

    footer_doc: Dict[str, Any] = {
        "format": "mphys.checkpoint.v1", "vtkhdf_compatible": True, "vtkhdf_version": [2, 1],
        "step_index": int(task.step_index), "sim_time": float(task.sim_time),
        "mesh_revision": int(task.mesh_revision), "fields": field_catalog,
        "metadata": task.metadata, "payload_sha256": overall_hasher.hexdigest(),
    }
    footer_bytes = json.dumps(footer_doc, separators=(",", ":")).encode("utf-8")

    header = bytearray(MPHYS_HEADER_SIZE)
    header[0:8] = MPHYS_HEADER_MAGIC
    struct.pack_into(
        "<HHQQIIII", header, 8, 1, 0x0100, offset, int(task.mesh_revision),
        1 if zlib_level > 0 else 0, 0, 0, len(field_catalog),
    )
    full_bytes = bytes(header) + bytes(body) + footer_bytes + struct.pack("<Q", len(footer_bytes)) + MPHYS_FOOTER_MAGIC
    index_entry = {
        "step_index": int(task.step_index), "sim_time": float(task.sim_time),
        "mesh_revision": int(task.mesh_revision), "field_names": sorted(field_catalog.keys()),
        "vtkhdf_group_prefix": "/VTKHDF/CellData", "total_bytes": len(full_bytes),
        "payload_sha256": footer_doc["payload_sha256"], "file_sha256": hashlib.sha256(full_bytes).hexdigest(),
    }
    return full_bytes, index_entry


def read_checkpoint_snapshot(snapshot_path: Union[str, Path]) -> Dict[str, Any]:
    """Reads and integrity-verifies an `.mphys` binary checkpoint snapshot."""
    raw = Path(snapshot_path).read_bytes()
    if len(raw) < MPHYS_HEADER_SIZE + 16:
        raise ValueError(f"Truncated checkpoint file: {len(raw)} bytes")
    if raw[:8] != MPHYS_HEADER_MAGIC or raw[-8:] != MPHYS_FOOTER_MAGIC:
        raise ValueError("Invalid checkpoint MPHYS001/MPHYSEOF magic bytes.")

    footer_offset = struct.unpack_from("<Q", raw, 12)[0]
    footer_len = struct.unpack_from("<Q", raw, len(raw) - 16)[0]
    if footer_offset + footer_len + 16 != len(raw):
        raise ValueError("Checkpoint footer offset/length mismatch.")

    footer = json.loads(raw[footer_offset : footer_offset + footer_len].decode("utf-8"))
    fields_out: Dict[str, np.ndarray] = {}
    dims_out: Dict[str, List[int]] = {}
    hasher = hashlib.sha256()

    for name in sorted(footer["fields"].keys()):
        entry = footer["fields"][name]
        off, clen = int(entry["byte_offset"]), int(entry["compressed_bytes"])
        chunk = raw[off : off + clen]
        decompressed = zlib.decompress(chunk) if entry["compression"] == "zlib" else chunk
        if len(decompressed) != int(entry["raw_bytes"]):
            raise ValueError(f"Field '{name}' raw byte size mismatch.")
        if (zlib.crc32(decompressed) & 0xFFFFFFFF) != int(entry["crc32"]):
            raise ValueError(f"Field '{name}' CRC32 mismatch.")
        hasher.update(decompressed)
        fields_out[name] = np.frombuffer(
            decompressed, dtype=np.dtype(entry["dtype"])
        ).reshape(tuple(int(s) for s in entry["shape"])).copy()
        dims_out[name] = list(entry["si_dimensions"])

    actual_sha = hasher.hexdigest()
    if actual_sha != str(footer["payload_sha256"]):
        raise ValueError("Checkpoint SHA-256 payload mismatch.")
    return {
        "step_index": int(footer["step_index"]), "sim_time": float(footer["sim_time"]),
        "mesh_revision": int(footer["mesh_revision"]),
        "vtkhdf_compatible": bool(footer.get("vtkhdf_compatible", False)),
        "fields": fields_out, "dimensions": dims_out,
        "metadata": dict(footer.get("metadata", {})), "payload_sha256": actual_sha,
    }


def list_checkpoints(checkpoint_dir: Union[str, Path]) -> List[Dict[str, Any]]:
    """Loads committed checkpoint entries from `checkpoint_index.json`."""
    index_path = Path(checkpoint_dir) / "checkpoint_index.json"
    if not index_path.is_file():
        return []
    return list(json.loads(index_path.read_text(encoding="utf-8")).get("checkpoints", []))


class AsyncCheckpointWriter:
    """Background-threaded, bounded-queue binary checkpoint writer."""

    def __init__(
        self,
        checkpoint_dir: Union[str, Path],
        *,
        max_queue_size: int = 4,
        backpressure: BackpressurePolicy = "drop_oldest",
        zlib_level: int = 1,
        sync_fsync: bool = False,
        block_timeout_s: Optional[float] = 30.0,
        retain_last_k: int = 0,
    ) -> None:
        if max_queue_size <= 0:
            raise ValueError(f"max_queue_size must be positive, got {max_queue_size}")
        if backpressure not in ("drop_oldest", "block"):
            raise ValueError(f"Invalid backpressure policy: {backpressure!r}")
        if not (0 <= zlib_level <= 9):
            raise ValueError(f"zlib_level must be in [0, 9], got {zlib_level}")
        if int(retain_last_k) < 0:
            raise ValueError(f"retain_last_k must be >= 0, got {retain_last_k}")

        self._dir = Path(checkpoint_dir)
        self._dir.mkdir(parents=True, exist_ok=True)
        self._index_path = self._dir / "checkpoint_index.json"
        self._max_queue_size = int(max_queue_size)
        self._backpressure: BackpressurePolicy = backpressure
        self._zlib_level = int(zlib_level)
        self._sync_fsync = bool(sync_fsync)
        self._block_timeout_s = block_timeout_s
        self._retain_last_k = int(retain_last_k)

        self._lock = threading.Lock()
        self._cond = threading.Condition(self._lock)
        self._queue: Deque[_CheckpointTask] = deque()
        self._in_flight = False
        self._closed = False
        self._stop_requested = False

        self._submitted_count = 0
        self._written_count = 0
        self._dropped_count = 0
        self._failed_count = 0
        self._queue_high_watermark = 0
        self._total_bytes_written = 0
        self._total_write_s = 0.0
        self._total_submit_ms = 0.0
        self._max_submit_ms = 0.0
        self._last_error = ""
        self._index_entries: List[Dict[str, Any]] = []

        self._worker = threading.Thread(
            target=self._worker_loop, name="cfd-async-checkpoint-writer", daemon=True
        )
        self._worker.start()

    @property
    def checkpoint_dir(self) -> Path:
        """Returns the target checkpoint directory."""
        return self._dir

    def submit(
        self,
        step_index: int,
        sim_time: float,
        fields: Mapping[str, np.ndarray],
        *,
        mesh_revision: int = 1,
        dimensions: Optional[Mapping[str, Sequence[int]]] = None,
        metadata: Optional[Dict[str, Any]] = None,
        copy_arrays: bool = True,
    ) -> bool:
        """Enqueues a solver snapshot without performing disk I/O on caller thread."""
        t0 = time.perf_counter()
        if not fields:
            raise ValueError("Cannot submit checkpoint with empty `fields` mapping.")

        prepared_fields: Dict[str, np.ndarray] = {}
        prepared_dims: Dict[str, List[int]] = {}
        for name, arr in fields.items():
            np_arr = np.asarray(arr)
            prepared_fields[name] = np_arr.copy() if copy_arrays else np_arr
            prepared_dims[name] = (
                validate_si_dimensions(dimensions[name])
                if (dimensions is not None and name in dimensions)
                else get_field_dimensions(name)
            )
        task = _CheckpointTask(
            step_index=int(step_index), sim_time=float(sim_time),
            mesh_revision=int(mesh_revision), fields=prepared_fields,
            dimensions=prepared_dims, metadata=dict(metadata) if metadata else {},
        )

        with self._cond:
            if self._closed:
                raise RuntimeError("Cannot submit to a closed AsyncCheckpointWriter.")
            if len(self._queue) >= self._max_queue_size:
                if self._backpressure == "drop_oldest":
                    self._queue.popleft()
                    self._dropped_count += 1
                else:
                    deadline = (
                        None if self._block_timeout_s is None
                        else (time.perf_counter() + self._block_timeout_s)
                    )
                    while len(self._queue) >= self._max_queue_size and not self._closed:
                        rem = None if deadline is None else (deadline - time.perf_counter())
                        if rem is not None and rem <= 0.0:
                            raise TimeoutError("Timed out waiting for checkpoint queue capacity.")
                        self._cond.wait(timeout=rem)
                    if self._closed:
                        raise RuntimeError("AsyncCheckpointWriter closed while waiting.")

            self._queue.append(task)
            self._submitted_count += 1
            self._queue_high_watermark = max(self._queue_high_watermark, len(self._queue))
            submit_ms = (time.perf_counter() - t0) * 1000.0
            self._total_submit_ms += submit_ms
            self._max_submit_ms = max(self._max_submit_ms, submit_ms)
            self._cond.notify_all()
        return True

    def _worker_loop(self) -> None:
        while True:
            with self._cond:
                while not self._queue and not self._stop_requested:
                    self._cond.wait()
                if not self._queue and self._stop_requested:
                    return
                task = self._queue.popleft()
                self._in_flight = True
                self._cond.notify_all()

            t0 = time.perf_counter()
            err_msg, bytes_written = "", 0
            try:
                payload, entry = _serialize_mphys_snapshot(task, self._zlib_level)
                filename = f"checkpoint_step_{task.step_index:08d}.mphys"
                _atomic_write_bytes(self._dir / filename, payload, self._sync_fsync)
                entry["filename"] = filename
                entry["written_at_epoch_s"] = time.time()
                self._index_entries.append(entry)
                while self._retain_last_k > 0 and len(self._index_entries) > self._retain_last_k:
                    evicted = self._index_entries.pop(0)
                    evicted_name = str(evicted.get("filename", ""))
                    if evicted_name:
                        try:
                            (self._dir / evicted_name).unlink()
                        except OSError:
                            pass
                index_bytes = json.dumps({
                    "format": "mphys.checkpoint_index.v1",
                    "vtkhdf_compatible": True,
                    "checkpoints": self._index_entries,
                }, indent=2).encode("utf-8")
                _atomic_write_bytes(self._index_path, index_bytes, self._sync_fsync)
                bytes_written = len(payload)
            except Exception as exc:  # pragma: no cover
                err_msg = f"{type(exc).__name__}: {exc}"

            elapsed_s = max(time.perf_counter() - t0, 1e-9)
            with self._cond:
                self._in_flight = False
                if err_msg:
                    self._failed_count += 1
                    self._last_error = err_msg
                else:
                    self._written_count += 1
                    self._total_bytes_written += bytes_written
                    self._total_write_s += elapsed_s
                self._cond.notify_all()

    def flush(self, timeout: Optional[float] = 30.0) -> bool:
        """Blocks until all queued and in-flight snapshots finish writing."""
        deadline = None if timeout is None else (time.perf_counter() + timeout)
        with self._cond:
            while self._queue or self._in_flight:
                rem = None if deadline is None else (deadline - time.perf_counter())
                if rem is not None and rem <= 0.0:
                    return False
                self._cond.wait(timeout=rem)
            return True

    def get_metrics(self) -> CheckpointMetrics:
        """Returns a thread-safe snapshot of throughput and queue metrics."""
        with self._lock:
            avg_mb_s = (
                (self._total_bytes_written / (1024.0 * 1024.0)) / self._total_write_s
                if self._total_write_s > 0.0 else 0.0
            )
            avg_submit = self._total_submit_ms / self._submitted_count if self._submitted_count else 0.0
            return CheckpointMetrics(
                submitted_count=self._submitted_count, written_count=self._written_count,
                dropped_count=self._dropped_count, failed_count=self._failed_count,
                pending_count=len(self._queue) + (1 if self._in_flight else 0),
                queue_high_watermark=self._queue_high_watermark,
                total_bytes_written=self._total_bytes_written, total_write_s=self._total_write_s,
                avg_write_mb_s=avg_mb_s, avg_submit_latency_ms=avg_submit,
                max_submit_latency_ms=self._max_submit_ms, last_error=self._last_error,
            )

    def close(self, timeout: Optional[float] = 30.0) -> CheckpointMetrics:
        """Drains pending checkpoints, stops the worker thread, returns metrics."""
        with self._cond:
            self._closed = True
            self._stop_requested = True
            self._cond.notify_all()
        if self._worker.is_alive():
            self._worker.join(timeout=timeout)
        return self.get_metrics()

    def __enter__(self) -> "AsyncCheckpointWriter":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()


__all__ = [
    "AsyncCheckpointWriter", "BackpressurePolicy", "CheckpointMetrics",
    "MPHYS_FOOTER_MAGIC", "MPHYS_HEADER_MAGIC", "list_checkpoints", "read_checkpoint_snapshot",
]
