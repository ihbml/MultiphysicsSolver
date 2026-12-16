"""Binary Hilbert-chunk codec for remote CFD field data-plane streaming.

Strictly binary framing compatible with `backend.ipc.binary_buffers` Paket 3
(`MAGIC_PAKET3_FIELD = b"CFDFLD03"`, `FIELD_HEADER_SIZE = 64`,
`CHUNK_ENTRY_SIZE = 32`). Never encodes field arrays as Base64 or JSON.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from enum import IntEnum
import struct
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple
import zlib

import numpy as np

from backend.ipc.binary_buffers import (
    CHUNK_ENTRY_SIZE,
    FIELD_HEADER_SIZE,
    MAGIC_PAKET3_FIELD,
    _CHUNK_ENTRY_FMT,
    _FIELD_HEADER_FMT,
)
from backend.ipc.dimensions import validate_si_dimensions

_RESERVED_FMT = "<IHHH"  # adler32 (4B), n_components (2B), ndim (2B), table_crc16 (2B)
_CRC32C_POLY = 0x82F63B78


def _build_crc32c_table() -> Tuple[int, ...]:
    table: List[int] = []
    for i in range(256):
        crc = i
        for _ in range(8):
            crc = (crc >> 1) ^ _CRC32C_POLY if (crc & 1) else (crc >> 1)
        table.append(crc)
    return tuple(table)


_CRC32C_TABLE = _build_crc32c_table()


def crc32c(data: bytes) -> int:
    """Computes Castagnoli CRC32C checksum over a byte sequence."""
    crc = 0xFFFFFFFF
    table = _CRC32C_TABLE
    for b in data:
        crc = table[(crc ^ b) & 0xFF] ^ (crc >> 8)
    return (crc ^ 0xFFFFFFFF) & 0xFFFFFFFF


class RemoteChunkCodecMode(IntEnum):
    """Compression codecs stored in the CFDFLD03 `compression` header byte."""

    RAW_F32 = 0
    FP16_XOR_ZLIB = 1
    F32_XOR_ZLIB = 2


@dataclass(frozen=True)
class RemoteChunkCodecStats:
    """Measured compression, reconstruction error, and integrity telemetry."""

    n_values: int
    n_chunks: int
    raw_bytes: int
    encoded_bytes: int
    compression_ratio: float
    max_abs_error: float
    max_rel_error: float
    payload_crc32: int
    payload_adler32: int
    table_crc32c_16: int
    codec_mode: RemoteChunkCodecMode
    encode_ms: float

    def to_dict(self) -> Dict[str, Any]:
        """Serializes codec telemetry into a plain dictionary."""
        d = asdict(self)
        d["codec_mode"] = int(self.codec_mode)
        return d


def _encode_chunk_fp16_xor_zlib(
    chunk: np.ndarray, zlib_level: int
) -> Tuple[bytes, float, float, float, float]:
    """Encodes one FP32 chunk via affine-normalized FP16 + XOR-delta + zlib."""
    if chunk.size == 0:
        return b"", 0.0, 0.0, 0.0, 0.0
    min_v = float(np.min(chunk))
    max_v = float(np.max(chunk))
    span = max_v - min_v
    if span <= 0.0:
        fp16_norm = np.zeros(chunk.size, dtype=np.float16)
        recon = np.full(chunk.size, np.float32(min_v), dtype=np.float32)
    else:
        norm = np.clip((chunk.astype(np.float64) - min_v) / span, 0.0, 1.0)
        fp16_norm = norm.astype(np.float16)
        recon = np.float32(min_v) + fp16_norm.astype(np.float32) * np.float32(span)

    max_abs = float(np.max(np.abs(chunk - recon)))
    max_rel = max_abs / max(float(np.max(np.abs(chunk))), 1e-12)

    bits = fp16_norm.view(np.uint16)
    xor_delta = np.empty_like(bits)
    xor_delta[0] = bits[0]
    if bits.size > 1:
        xor_delta[1:] = np.bitwise_xor(bits[1:], bits[:-1])
    msb = (xor_delta >> 8).astype(np.uint8)
    lsb = (xor_delta & 0xFF).astype(np.uint8)
    return zlib.compress(msb.tobytes() + lsb.tobytes(), level=zlib_level), min_v, max_v, max_abs, max_rel


def _decode_chunk_fp16_xor_zlib(
    payload: bytes, count: int, min_v: float, max_v: float
) -> np.ndarray:
    """Decodes one FP16 + XOR-delta + zlib Hilbert chunk back to float32."""
    if count == 0:
        return np.empty(0, dtype=np.float32)
    try:
        raw_planes = zlib.decompress(payload)
    except zlib.error as exc:
        raise ValueError(f"Corrupted zlib chunk payload: {exc}") from exc
    if len(raw_planes) != count * 2:
        raise ValueError(
            f"Decompressed FP16 chunk length mismatch: expected {count * 2}, got {len(raw_planes)}"
        )
    msb = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=0)
    lsb = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=count)
    xor_delta = (msb.astype(np.uint16) << 8) | lsb.astype(np.uint16)
    bits = np.bitwise_xor.accumulate(xor_delta)
    fp16_norm = bits.view(np.float16).astype(np.float32)
    span = float(max_v) - float(min_v)
    if span <= 0.0:
        return np.full(count, np.float32(min_v), dtype=np.float32)
    return np.float32(min_v) + fp16_norm * np.float32(span)


def _encode_chunk_f32_xor_zlib(
    chunk: np.ndarray, zlib_level: int
) -> Tuple[bytes, float, float, float, float]:
    """Encodes one FP32 chunk losslessly via uint32 XOR-delta + 4-plane zlib."""
    if chunk.size == 0:
        return b"", 0.0, 0.0, 0.0, 0.0
    min_v, max_v = float(np.min(chunk)), float(np.max(chunk))
    bits = chunk.view(np.uint32)
    xor_delta = np.empty_like(bits)
    xor_delta[0] = bits[0]
    if bits.size > 1:
        xor_delta[1:] = np.bitwise_xor(bits[1:], bits[:-1])
    planes = b"".join(((xor_delta >> s) & 0xFF).astype(np.uint8).tobytes() for s in (24, 16, 8, 0))
    return zlib.compress(planes, level=zlib_level), min_v, max_v, 0.0, 0.0


def _decode_chunk_f32_xor_zlib(payload: bytes, count: int) -> np.ndarray:
    """Decodes one lossless FP32 XOR-delta + 4-plane zlib chunk."""
    if count == 0:
        return np.empty(0, dtype=np.float32)
    try:
        raw_planes = zlib.decompress(payload)
    except zlib.error as exc:
        raise ValueError(f"Corrupted zlib FP32 chunk payload: {exc}") from exc
    if len(raw_planes) != count * 4:
        raise ValueError(
            f"Decompressed FP32 chunk length mismatch: expected {count * 4}, got {len(raw_planes)}"
        )
    b3 = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=0).astype(np.uint32)
    b2 = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=count).astype(np.uint32)
    b1 = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=2 * count).astype(np.uint32)
    b0 = np.frombuffer(raw_planes, dtype=np.uint8, count=count, offset=3 * count).astype(np.uint32)
    bits = np.bitwise_xor.accumulate((b3 << 24) | (b2 << 16) | (b1 << 8) | b0)
    return bits.view(np.float32).copy()


def encode_hilbert_chunks(
    values: np.ndarray,
    *,
    mesh_revision: int = 1,
    step_index: int = 0,
    sim_time: float = 0.0,
    dimensions: Optional[Sequence[int]] = None,
    chunk_size: int = 16384,
    codec: RemoteChunkCodecMode = RemoteChunkCodecMode.FP16_XOR_ZLIB,
    zlib_level: int = 6,
    location: int = 0,
    value_source: int = 0,
    hilbert_keys: Optional[Sequence[int]] = None,
) -> Tuple[bytes, RemoteChunkCodecStats]:
    """Encodes a CFD field array into a strictly binary `CFDFLD03` chunk stream.

    Returns `(frame_bytes, stats)` with `meta_len == 0` (zero Base64/JSON).
    """
    t0 = time.perf_counter()
    if chunk_size <= 0:
        raise ValueError(f"chunk_size must be positive, got {chunk_size}")
    if not (0 <= zlib_level <= 9):
        raise ValueError(f"zlib_level must be in [0, 9], got {zlib_level}")

    arr = np.ascontiguousarray(values, dtype=np.float32)
    if arr.ndim not in (1, 2):
        raise ValueError(f"Expected 1D or 2D field array, got shape {arr.shape}")
    if arr.size > 0 and not np.all(np.isfinite(arr)):
        raise ValueError("Cannot encode field array containing NaN or Inf values.")

    ndim = int(arr.ndim)
    n_components = int(arr.shape[1]) if ndim == 2 else 1
    if n_components > 65535:
        raise ValueError(f"Too many components ({n_components}); max 65535")

    flat = arr.ravel()
    n_values = int(flat.size)
    dims = validate_si_dimensions(list(dimensions) if dimensions is not None else [0] * 7)
    if any(d < -128 or d > 127 for d in dims):
        raise ValueError(f"SI dimensions out of int8 range: {dims}")

    codec_mode = RemoteChunkCodecMode(int(codec))
    n_chunks = (n_values + chunk_size - 1) // chunk_size if n_values > 0 else 0
    chunk_table = bytearray()
    payload_buf = bytearray()
    max_abs_err = 0.0
    max_rel_err = 0.0

    for c_idx in range(n_chunks):
        start_el = c_idx * chunk_size
        end_el = min((c_idx + 1) * chunk_size, n_values)
        slice_arr = flat[start_el:end_el]
        if codec_mode == RemoteChunkCodecMode.FP16_XOR_ZLIB:
            encoded, min_v, max_v, c_abs, c_rel = _encode_chunk_fp16_xor_zlib(slice_arr, zlib_level)
        elif codec_mode == RemoteChunkCodecMode.F32_XOR_ZLIB:
            encoded, min_v, max_v, c_abs, c_rel = _encode_chunk_f32_xor_zlib(slice_arr, zlib_level)
        else:
            encoded = slice_arr.tobytes()
            min_v = float(np.min(slice_arr)) if slice_arr.size > 0 else 0.0
            max_v = float(np.max(slice_arr)) if slice_arr.size > 0 else 0.0
            c_abs, c_rel = 0.0, 0.0

        max_abs_err = max(max_abs_err, c_abs)
        max_rel_err = max(max_rel_err, c_rel)
        h_start = (
            int(hilbert_keys[c_idx])
            if (hilbert_keys is not None and c_idx < len(hilbert_keys))
            else int(start_el)
        )
        byte_off = len(payload_buf)
        payload_buf.extend(encoded)
        chunk_table.extend(
            struct.pack(_CHUNK_ENTRY_FMT, h_start, start_el, end_el - start_el, byte_off, len(encoded), min_v, max_v)
        )

    payload_bytes = bytes(payload_buf)
    table_bytes = bytes(chunk_table)
    payload_crc = zlib.crc32(payload_bytes) & 0xFFFFFFFF
    payload_adler = zlib.adler32(payload_bytes) & 0xFFFFFFFF
    table_crc16 = crc32c(table_bytes) & 0xFFFF
    reserved = struct.pack(_RESERVED_FMT, payload_adler, n_components, ndim, table_crc16)

    header = struct.pack(
        _FIELD_HEADER_FMT,
        MAGIC_PAKET3_FIELD, 1, int(mesh_revision), int(step_index), n_values, n_chunks,
        float(sim_time), dims[0], dims[1], dims[2], dims[3], dims[4], dims[5], dims[6],
        int(location) & 0xFF, int(value_source) & 0xFF, int(codec_mode) & 0xFF,
        payload_crc, 0, reserved,
    )
    frame = header + table_bytes + payload_bytes
    raw_bytes = n_values * 4
    ratio = (float(raw_bytes) / float(len(frame))) if len(frame) > 0 else 1.0
    stats = RemoteChunkCodecStats(
        n_values=n_values, n_chunks=n_chunks, raw_bytes=raw_bytes, encoded_bytes=len(frame),
        compression_ratio=ratio, max_abs_error=max_abs_err, max_rel_error=max_rel_err,
        payload_crc32=payload_crc, payload_adler32=payload_adler, table_crc32c_16=table_crc16,
        codec_mode=codec_mode, encode_ms=(time.perf_counter() - t0) * 1000.0,
    )
    return frame, stats


def _decode_single_payload(
    codec_mode: RemoteChunkCodecMode, payload: bytes, count: int, min_v: float, max_v: float
) -> np.ndarray:
    if codec_mode == RemoteChunkCodecMode.FP16_XOR_ZLIB:
        return _decode_chunk_fp16_xor_zlib(payload, count, min_v, max_v)
    if codec_mode == RemoteChunkCodecMode.F32_XOR_ZLIB:
        return _decode_chunk_f32_xor_zlib(payload, count)
    if len(payload) != count * 4:
        raise ValueError(f"Raw FP32 chunk size mismatch: expected {count * 4}, got {len(payload)}")
    return np.frombuffer(payload, dtype=np.float32, count=count).copy()


def decode_hilbert_chunks(
    frame: bytes, *, chunk_indices: Optional[Sequence[int]] = None
) -> Dict[str, Any]:
    """Decodes and integrity-checks a binary `CFDFLD03` Hilbert-chunk frame."""
    if len(frame) < FIELD_HEADER_SIZE:
        raise ValueError(f"Truncated CFDFLD03 frame: {len(frame)} < {FIELD_HEADER_SIZE} bytes")
    unpacked = struct.unpack(_FIELD_HEADER_FMT, frame[:FIELD_HEADER_SIZE])
    if unpacked[0] != MAGIC_PAKET3_FIELD:
        raise ValueError(f"Invalid CFDFLD03 magic {unpacked[0]!r}, expected {MAGIC_PAKET3_FIELD!r}")

    version, mesh_revision, step_index, n_values, n_chunks = unpacked[1:6]
    sim_time, dims = float(unpacked[6]), list(unpacked[7:14])
    location, value_source, compression = int(unpacked[14]), int(unpacked[15]), int(unpacked[16])
    expected_crc, meta_len = int(unpacked[17]), int(unpacked[18])
    expected_adler, n_components, ndim, expected_table_crc16 = struct.unpack(_RESERVED_FMT, unpacked[19])

    try:
        codec_mode = RemoteChunkCodecMode(compression)
    except ValueError as exc:
        raise ValueError(f"Unsupported CFDFLD03 compression codec: {compression}") from exc

    table_start = FIELD_HEADER_SIZE
    payload_start = table_start + n_chunks * CHUNK_ENTRY_SIZE
    if len(frame) < payload_start + meta_len:
        raise ValueError("Truncated CFDFLD03 chunk table or metadata.")
    table_bytes = frame[table_start:payload_start]
    if codec_mode != RemoteChunkCodecMode.RAW_F32:
        actual_table_crc16 = crc32c(table_bytes) & 0xFFFF
        if actual_table_crc16 != expected_table_crc16:
            raise ValueError(
                f"Hilbert chunk table CRC32C mismatch: expected 0x{expected_table_crc16:04x}, "
                f"got 0x{actual_table_crc16:04x}"
            )

    payload_bytes = frame[payload_start : len(frame) - meta_len]
    actual_crc = zlib.crc32(payload_bytes) & 0xFFFFFFFF
    if actual_crc != expected_crc:
        raise ValueError(f"CFDFLD03 payload CRC32 mismatch: expected 0x{expected_crc:08x}, got 0x{actual_crc:08x}")
    if codec_mode != RemoteChunkCodecMode.RAW_F32:
        actual_adler = zlib.adler32(payload_bytes) & 0xFFFFFFFF
        if actual_adler != expected_adler:
            raise ValueError(
                f"CFDFLD03 payload Adler32 mismatch: expected 0x{expected_adler:08x}, got 0x{actual_adler:08x}"
            )

    chunks: List[Dict[str, Any]] = []
    for i in range(n_chunks):
        off = i * CHUNK_ENTRY_SIZE
        h_start, c_off, c_cnt, b_off, b_len, min_v, max_v = struct.unpack(
            _CHUNK_ENTRY_FMT, table_bytes[off : off + CHUNK_ENTRY_SIZE]
        )
        if b_off + b_len > len(payload_bytes) or c_off + c_cnt > n_values:
            raise ValueError(f"Chunk {i} byte or element bounds out of range.")
        chunks.append({
            "chunk_index": i, "hilbert_start": int(h_start), "cell_offset": int(c_off),
            "cell_count": int(c_cnt), "byte_offset": int(b_off), "byte_length": int(b_len),
            "min_val": float(min_v), "max_val": float(max_v),
        })

    selected = list(range(n_chunks)) if chunk_indices is None else [int(idx) for idx in chunk_indices]
    for idx in selected:
        if idx < 0 or idx >= n_chunks:
            raise ValueError(f"chunk_index {idx} out of range [0, {n_chunks})")

    if chunk_indices is None:
        out_flat = np.empty(n_values, dtype=np.float32)
        for idx in selected:
            c = chunks[idx]
            c_payload = payload_bytes[c["byte_offset"] : c["byte_offset"] + c["byte_length"]]
            out_flat[c["cell_offset"] : c["cell_offset"] + c["cell_count"]] = _decode_single_payload(
                codec_mode, c_payload, c["cell_count"], c["min_val"], c["max_val"]
            )
        values_out = (
            out_flat.reshape((n_values // n_components, n_components))
            if (ndim == 2 and n_components > 1 and n_values % n_components == 0)
            else out_flat
        )
    else:
        parts = [
            _decode_single_payload(
                codec_mode,
                payload_bytes[chunks[idx]["byte_offset"] : chunks[idx]["byte_offset"] + chunks[idx]["byte_length"]],
                chunks[idx]["cell_count"], chunks[idx]["min_val"], chunks[idx]["max_val"],
            )
            for idx in selected
        ]
        values_out = np.concatenate(parts) if parts else np.empty(0, dtype=np.float32)

    return {
        "version": int(version), "mesh_revision": int(mesh_revision), "step_index": int(step_index),
        "sim_time": sim_time, "dimensions": dims, "n_values": int(n_values), "n_chunks": int(n_chunks),
        "location": location, "value_source": value_source, "compression": int(codec_mode),
        "payload_crc32": actual_crc, "chunks": chunks, "values": values_out,
    }


__all__ = [
    "RemoteChunkCodecMode",
    "RemoteChunkCodecStats",
    "crc32c",
    "decode_hilbert_chunks",
    "encode_hilbert_chunks",
]
