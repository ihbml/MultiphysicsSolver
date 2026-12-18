"""Low-level ISO/IEC 14306 (JT v9.x) Int32CDP2 and bit-stream codecs.

Implements:
- MSB-first 32-bit word and raw-byte bit readers.
- Codec 0: Null (uncompressed Int32 array)
- Codec 1: Bitlength2 (fixed-width mode 0 and variable-width run mode 1)
- Codec 3: Arithmetic (16-bit range decoder + Mk.2 probability context table + OOB)
- Codec 4: Chopper (bit-plane MSB/LSB split pseudo-codec)
- Lag1 predictor inversion and IEEE-754 float32 (sign+exp, mantissa) lane unpacking.

Zero external dependencies beyond Python stdlib and NumPy.
"""

from __future__ import annotations

import struct
from typing import List, Tuple

import numpy as np

_MAX_CHOPPER_DEPTH = 16


class _WordBitReader:
    """MSB-first bit reader over a sequence of 32-bit code words."""

    __slots__ = ("_words", "_bit_len", "_pos")

    def __init__(self, words: Tuple[int, ...], bit_len: int) -> None:
        self._words = words
        self._bit_len = bit_len
        self._pos = 0

    @property
    def pos(self) -> int:
        return self._pos

    def read(self, n: int) -> int:
        if n <= 0:
            return 0
        out = 0
        words = self._words
        nw = len(words)
        pos = self._pos
        rem = n
        while rem > 0:
            wi = pos >> 5
            if wi >= nw:
                out <<= rem
                pos += rem
                break
            bi = pos & 31
            take = min(rem, 32 - bi)
            shift = 32 - bi - take
            out = (out << take) | ((words[wi] >> shift) & ((1 << take) - 1))
            pos += take
            rem -= take
        self._pos = pos
        return out

    def read_signed(self, n: int) -> int:
        if n <= 0:
            return 0
        val = self.read(n)
        if val & (1 << (n - 1)):
            val -= 1 << n
        return val


class _ByteBitReader:
    """MSB-first bit reader over a raw byte buffer starting at a byte offset."""

    __slots__ = ("_data", "_bit_pos")

    def __init__(self, data: bytes, byte_offset: int) -> None:
        self._data = data
        self._bit_pos = byte_offset * 8

    def read(self, n: int) -> int:
        if n <= 0:
            return 0
        out = 0
        data = self._data
        nbytes = len(data)
        bp = self._bit_pos
        for _ in range(n):
            bi = bp >> 3
            if bi >= nbytes:
                raise ValueError(f"Unexpected EOF reading JT probability table at byte {bi}")
            out = (out << 1) | ((data[bi] >> (7 - (bp & 7))) & 1)
            bp += 1
        self._bit_pos = bp
        return out

    def byte_pos(self) -> int:
        return (self._bit_pos + 7) // 8


def _wrap_i32(v: int) -> int:
    v &= 0xFFFFFFFF
    return v - 0x100000000 if (v & 0x80000000) else v


def _unpack_lag1(values: List[int]) -> List[int]:
    """Invert JT Lag1 predictor (first 4 entries are unmodified primers)."""
    out = list(values)
    for i in range(4, len(out)):
        out[i] = _wrap_i32(out[i] + out[i - 1])
    return out


def _decode_bitlength2(
    buf: bytes, pos: int, value_count: int, endian: str
) -> Tuple[List[int], int]:
    if pos + 4 > len(buf):
        raise ValueError(f"Truncated Bitlength2 header at offset {pos}")
    bit_len = struct.unpack_from(endian + "i", buf, pos)[0]
    pos += 4
    if bit_len < 0:
        raise ValueError(f"Invalid Bitlength2 codeText bit length {bit_len} at offset {pos - 4}")
    n_words = (bit_len + 31) // 32
    end = pos + n_words * 4
    if end > len(buf):
        raise ValueError(f"Truncated Bitlength2 codeText ({n_words} words) at offset {pos}")
    words = struct.unpack_from(f"{endian}{n_words}I", buf, pos)
    br = _WordBitReader(words, bit_len)

    mode = br.read(1)
    if mode == 0:
        min_bits = br.read(6)
        max_bits = br.read(6)
        min_val = br.read_signed(min_bits)
        max_val = br.read_signed(max_bits)
        span = max_val - min_val
        if span < 0:
            raise ValueError(f"Invalid Bitlength2 range [{min_val}, {max_val}] at offset {pos}")
        width = span.bit_length()
        vals = [_wrap_i32(min_val + br.read(width)) for _ in range(value_count)]
    else:
        mean = br.read_signed(32)
        wdb = br.read(3)
        rlb = br.read(3)
        if wdb == 0 or rlb == 0:
            raise ValueError(f"Invalid Bitlength2 variable params wdb={wdb}, rlb={rlb} at {pos}")
        d_min = -(1 << (wdb - 1))
        d_max = (1 << (wdb - 1)) - 1
        width = 0
        vals = []
        while len(vals) < value_count:
            while True:
                if br.pos + wdb > bit_len:
                    raise ValueError(f"Bitlength2 variable delta overrun at bit {br.pos}/{bit_len}")
                delta = br.read_signed(wdb)
                width += delta
                if delta != d_min and delta != d_max:
                    break
            if width < 0 or width > 32:
                raise ValueError(f"Invalid Bitlength2 variable width {width} at bit {br.pos}")
            if br.pos + rlb > bit_len:
                raise ValueError(f"Bitlength2 variable run_len overrun at bit {br.pos}/{bit_len}")
            run_len = br.read(rlb)
            if len(vals) + run_len > value_count:
                raise ValueError(
                    f"Bitlength2 variable run_len overflow: {len(vals)}+{run_len} > {value_count}"
                )
            for _ in range(run_len):
                vals.append(_wrap_i32(mean + br.read_signed(width)))

    if br.pos != bit_len:
        raise ValueError(f"Bitlength2 bit count mismatch: read {br.pos} != declared {bit_len}")
    return vals, end


def _decode_arithmetic(
    buf: bytes, pos: int, value_count: int, endian: str, depth: int
) -> Tuple[List[int], int]:
    if pos + 4 > len(buf):
        raise ValueError(f"Truncated Arithmetic header at offset {pos}")
    bit_len = struct.unpack_from(endian + "i", buf, pos)[0]
    pos += 4
    if bit_len < 0:
        raise ValueError(f"Invalid Arithmetic bit length {bit_len} at offset {pos - 4}")
    n_words = (bit_len + 31) // 32
    end = pos + n_words * 4
    if end > len(buf):
        raise ValueError(f"Truncated Arithmetic codeText ({n_words} words) at offset {pos}")
    words = struct.unpack_from(f"{endian}{n_words}I", buf, pos)

    bbr = _ByteBitReader(buf, end)
    n_entries = bbr.read(16)
    sym_bits = bbr.read(6)
    occ_bits = bbr.read(6)
    val_bits = bbr.read(6)
    min_val = _wrap_i32(bbr.read(32))
    if n_entries == 0:
        raise ValueError(f"Empty Arithmetic probability context table at offset {end}")

    sym_tags: List[int] = []
    sym_vals: List[int] = []
    cum: List[int] = [0]
    for _ in range(n_entries):
        sym_tags.append(bbr.read(sym_bits))
        occ = bbr.read(occ_bits)
        sym_vals.append(_wrap_i32(bbr.read(val_bits) + min_val))
        cum.append(cum[-1] + occ)

    next_pos = bbr.byte_pos()
    total = cum[-1]
    if total <= 0:
        raise ValueError(f"Invalid Arithmetic cumulative frequency {total} at offset {end}")

    oob, next_pos = _read_int32_cdp2(buf, next_pos, endian, depth + 1)

    br = _WordBitReader(words, bit_len)
    low = 0x0000
    high = 0xFFFF
    code = br.read(16)
    out: List[int] = []
    oob_idx = 0

    for _ in range(value_count):
        rng = high - low + 1
        scaled = ((code - low + 1) * total - 1) // rng
        lo_k = 0
        hi_k = n_entries - 1
        while lo_k < hi_k:
            mid = (lo_k + hi_k) >> 1
            if cum[mid + 1] <= scaled:
                lo_k = mid + 1
            else:
                hi_k = mid
        if sym_tags[lo_k] == 0:
            if oob_idx >= len(oob):
                raise ValueError(f"Arithmetic OOB stream exhausted at index {oob_idx}")
            out.append(oob[oob_idx])
            oob_idx += 1
        else:
            out.append(sym_vals[lo_k])

        high = low + (rng * cum[lo_k + 1]) // total - 1
        low = low + (rng * cum[lo_k]) // total
        while True:
            if (high & 0x8000) == (low & 0x8000):
                pass
            elif (low & 0x4000) and not (high & 0x4000):
                code ^= 0x4000
                low &= 0x3FFF
                high |= 0x4000
            else:
                break
            low = (low << 1) & 0xFFFF
            high = ((high << 1) | 1) & 0xFFFF
            code = ((code << 1) | br.read(1)) & 0xFFFF

    if oob_idx != len(oob):
        raise ValueError(f"Arithmetic OOB count mismatch: consumed {oob_idx} != {len(oob)}")
    return out, next_pos


def _read_int32_cdp2(
    buf: bytes, pos: int, endian: str, depth: int = 0
) -> Tuple[List[int], int]:
    """Decode one ISO/IEC 14306 Int32CDP2 compressed integer vector."""
    if depth > _MAX_CHOPPER_DEPTH:
        raise ValueError(f"Int32CDP2 recursion depth exceeded {depth} at offset {pos}")
    if pos + 4 > len(buf):
        raise ValueError(f"Truncated Int32CDP2 value_count at offset {pos}")
    value_count = struct.unpack_from(endian + "i", buf, pos)[0]
    pos += 4
    if value_count == 0:
        return [], pos
    if value_count < 0:
        raise ValueError(f"Negative Int32CDP2 value_count {value_count} at offset {pos - 4}")
    if pos >= len(buf):
        raise ValueError(f"Truncated Int32CDP2 codec byte at offset {pos}")

    codec = buf[pos]
    pos += 1
    if codec == 0:  # NullCodec
        if pos + 4 > len(buf):
            raise ValueError(f"Truncated NullCodec length at offset {pos}")
        n_bytes = struct.unpack_from(endian + "i", buf, pos)[0]
        pos += 4
        if n_bytes != value_count * 4 or pos + n_bytes > len(buf):
            raise ValueError(
                f"Invalid NullCodec byte length {n_bytes} for {value_count} values at offset {pos}"
            )
        return list(struct.unpack_from(f"{endian}{value_count}i", buf, pos)), pos + n_bytes
    if codec == 1:  # Bitlength2
        return _decode_bitlength2(buf, pos, value_count, endian)
    if codec == 3:  # Arithmetic
        return _decode_arithmetic(buf, pos, value_count, endian, depth)
    if codec == 4:  # Chopper
        if pos >= len(buf):
            raise ValueError(f"Truncated Chopper chop_bits at offset {pos}")
        chop_bits = buf[pos]
        pos += 1
        if chop_bits == 0:
            return _read_int32_cdp2(buf, pos, endian, depth + 1)
        if pos + 5 > len(buf):
            raise ValueError(f"Truncated Chopper bias/span at offset {pos}")
        value_bias = struct.unpack_from(endian + "i", buf, pos)[0]
        span_bits = buf[pos + 4]
        pos += 5
        if chop_bits > span_bits or span_bits > 32:
            raise ValueError(
                f"Invalid Chopper parameters chop={chop_bits}, span={span_bits} at offset {pos - 5}"
            )
        msb, pos = _read_int32_cdp2(buf, pos, endian, depth + 1)
        lsb, pos = _read_int32_cdp2(buf, pos, endian, depth + 1)
        if len(msb) != value_count or len(lsb) != value_count:
            raise ValueError(
                f"Chopper length mismatch: msb={len(msb)}, lsb={len(lsb)}, expected={value_count}"
            )
        shift = span_bits - chop_bits
        return [_wrap_i32((l | (m << shift)) + value_bias) for m, l in zip(msb, lsb)], pos

    raise ValueError(
        f"Unsupported Int32CDP2 codec ID {codec} (value_count={value_count}) at offset {pos - 1}"
    )


def _unpack_f32_pair(hi: List[int], lo: List[int]) -> List[float]:
    """Reconstruct IEEE-754 float32 values from Lag1-predicted (sign+exp, mantissa) lanes."""
    if len(hi) != len(lo):
        raise ValueError(f"Float32CDP lane mismatch: hi={len(hi)} != lo={len(lo)}")
    h = _unpack_lag1(hi)
    l = _unpack_lag1(lo)
    bits = np.array([((a & 0x1FF) << 23) | (b & 0x007FFFFF) for a, b in zip(h, l)], dtype=np.uint32)
    return bits.view(np.float32).astype(np.float64).tolist()
