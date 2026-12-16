//! Binary Hilbert-chunk codec (`CFDFLD03`), byte-compatible with `backend/ipc/remote_chunk_codec.py`.

use std::io::{Read, Write};
use std::time::Instant;

use flate2::{read::ZlibDecoder, write::ZlibEncoder, Compression};
use half::f16;
use serde::{Deserialize, Serialize};

pub const MAGIC_PAKET3_FIELD: &[u8; 8] = b"CFDFLD03";
pub const FIELD_HEADER_SIZE: usize = 64;
pub const CHUNK_ENTRY_SIZE: usize = 32;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum RemoteChunkCodecMode {
    RawF32 = 0,
    Fp16XorZlib = 1,
    F32XorZlib = 2,
}

impl TryFrom<u8> for RemoteChunkCodecMode {
    type Error = String;
    fn try_from(v: u8) -> Result<Self, Self::Error> {
        match v {
            0 => Ok(Self::RawF32),
            1 => Ok(Self::Fp16XorZlib),
            2 => Ok(Self::F32XorZlib),
            other => Err(format!("Unsupported CFDFLD03 compression codec: {other}")),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RemoteChunkCodecStats {
    pub n_values: usize,
    pub n_chunks: usize,
    pub raw_bytes: usize,
    pub encoded_bytes: usize,
    pub compression_ratio: f64,
    pub max_abs_error: f64,
    pub max_rel_error: f64,
    pub payload_crc32: u32,
    pub payload_adler32: u32,
    pub table_crc32c_16: u16,
    pub codec_mode: u8,
    pub encode_ms: f64,
}

#[derive(Debug, Clone)]
pub struct DecodedFieldFrame {
    pub version: u32,
    pub mesh_revision: u32,
    pub step_index: u32,
    pub sim_time: f64,
    pub dimensions: [i8; 7],
    pub n_values: usize,
    pub n_chunks: usize,
    pub n_components: u16,
    pub ndim: u16,
    pub location: u8,
    pub value_source: u8,
    pub compression: u8,
    pub payload_crc32: u32,
    pub values: Vec<f32>,
}

fn zlib_compress(data: &[u8], level: u32) -> Result<Vec<u8>, String> {
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::new(level));
    enc.write_all(data).map_err(|e| format!("zlib write error: {e}"))?;
    enc.finish().map_err(|e| format!("zlib finish error: {e}"))
}

fn zlib_decompress(data: &[u8]) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    ZlibDecoder::new(data).read_to_end(&mut out).map_err(|e| format!("Corrupted zlib payload: {e}"))?;
    Ok(out)
}

fn minmax_f32(s: &[f32]) -> (f32, f32) {
    s.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |(mn, mx), &v| (mn.min(v), mx.max(v)))
}

fn encode_chunk_fp16(chunk: &[f32], level: u32) -> Result<(Vec<u8>, f32, f32, f64, f64), String> {
    if chunk.is_empty() { return Ok((Vec::new(), 0.0, 0.0, 0.0, 0.0)); }
    let (min_v, max_v) = minmax_f32(chunk);
    let span = (max_v as f64) - (min_v as f64);
    let n = chunk.len();
    let mut planes = vec![0u8; n * 2];
    let (mut prev, mut max_abs, mut max_mag) = (0u16, 0.0f64, 0.0f64);
    for (i, &v) in chunk.iter().enumerate() {
        let (bits, recon) = if span <= 0.0 {
            (0u16, min_v)
        } else {
            let h = f16::from_f64((((v as f64) - (min_v as f64)) / span).clamp(0.0, 1.0));
            (h.to_bits(), min_v + h.to_f32() * (span as f32))
        };
        max_abs = max_abs.max((v - recon).abs() as f64);
        max_mag = max_mag.max(v.abs() as f64);
        let delta = if i == 0 { bits } else { bits ^ prev };
        prev = bits;
        planes[i] = (delta >> 8) as u8;
        planes[n + i] = (delta & 0xFF) as u8;
    }
    Ok((zlib_compress(&planes, level)?, min_v, max_v, max_abs, max_abs / max_mag.max(1e-12)))
}

fn decode_chunk_fp16(payload: &[u8], count: usize, min_v: f32, max_v: f32) -> Result<Vec<f32>, String> {
    if count == 0 { return Ok(Vec::new()); }
    let raw = zlib_decompress(payload)?;
    if raw.len() != count * 2 {
        return Err(format!("Decompressed FP16 length mismatch: expected {}, got {}", count * 2, raw.len()));
    }
    let span = (max_v as f64) - (min_v as f64);
    let mut acc = 0u16;
    Ok((0..count).map(|i| {
        acc ^= ((raw[i] as u16) << 8) | (raw[count + i] as u16);
        if span <= 0.0 { min_v } else { min_v + f16::from_bits(acc).to_f32() * (span as f32) }
    }).collect())
}

fn encode_chunk_f32(chunk: &[f32], level: u32) -> Result<(Vec<u8>, f32, f32, f64, f64), String> {
    if chunk.is_empty() { return Ok((Vec::new(), 0.0, 0.0, 0.0, 0.0)); }
    let (min_v, max_v) = minmax_f32(chunk);
    let n = chunk.len();
    let mut planes = vec![0u8; n * 4];
    let mut prev = 0u32;
    for (i, &v) in chunk.iter().enumerate() {
        let bits = v.to_bits();
        let d = if i == 0 { bits } else { bits ^ prev };
        prev = bits;
        planes[i] = ((d >> 24) & 0xFF) as u8;
        planes[n + i] = ((d >> 16) & 0xFF) as u8;
        planes[2 * n + i] = ((d >> 8) & 0xFF) as u8;
        planes[3 * n + i] = (d & 0xFF) as u8;
    }
    Ok((zlib_compress(&planes, level)?, min_v, max_v, 0.0, 0.0))
}

fn decode_chunk_f32(payload: &[u8], count: usize) -> Result<Vec<f32>, String> {
    if count == 0 { return Ok(Vec::new()); }
    let raw = zlib_decompress(payload)?;
    if raw.len() != count * 4 {
        return Err(format!("Decompressed FP32 length mismatch: expected {}, got {}", count * 4, raw.len()));
    }
    let mut acc = 0u32;
    Ok((0..count).map(|i| {
        acc ^= ((raw[i] as u32) << 24)
            | ((raw[count + i] as u32) << 16)
            | ((raw[2 * count + i] as u32) << 8)
            | (raw[3 * count + i] as u32);
        f32::from_bits(acc)
    }).collect())
}

#[allow(clippy::too_many_arguments)]
pub fn encode_hilbert_chunks(
    values: &[f32], n_components: u16, ndim: u16, mesh_revision: u32, step_index: u32,
    sim_time: f64, dimensions: [i8; 7], chunk_size: usize, codec: RemoteChunkCodecMode, zlib_level: u32,
) -> Result<(Vec<u8>, RemoteChunkCodecStats), String> {
    let t0 = Instant::now();
    if chunk_size == 0 { return Err("chunk_size must be positive".to_string()); }
    if zlib_level > 9 { return Err(format!("zlib_level must be in [0, 9], got {zlib_level}")); }
    if ndim != 1 && ndim != 2 { return Err(format!("Expected ndim 1 or 2, got {ndim}")); }
    if values.iter().any(|v| !v.is_finite()) {
        return Err("Cannot encode field array containing NaN or Inf values.".to_string());
    }
    let n_values = values.len();
    let n_chunks = if n_values > 0 { n_values.div_ceil(chunk_size) } else { 0 };
    let mut table = Vec::with_capacity(n_chunks * CHUNK_ENTRY_SIZE);
    let mut payload = Vec::new();
    let (mut max_abs_error, mut max_rel_error) = (0.0f64, 0.0f64);

    for c_idx in 0..n_chunks {
        let start = c_idx * chunk_size;
        let end = ((c_idx + 1) * chunk_size).min(n_values);
        let slice = &values[start..end];
        let (enc, min_v, max_v, c_abs, c_rel) = match codec {
            RemoteChunkCodecMode::Fp16XorZlib => encode_chunk_fp16(slice, zlib_level)?,
            RemoteChunkCodecMode::F32XorZlib => encode_chunk_f32(slice, zlib_level)?,
            RemoteChunkCodecMode::RawF32 => {
                let (mn, mx) = if slice.is_empty() { (0.0, 0.0) } else { minmax_f32(slice) };
                let mut raw = Vec::with_capacity(slice.len() * 4);
                for &v in slice { raw.extend_from_slice(&v.to_le_bytes()); }
                (raw, mn, mx, 0.0, 0.0)
            }
        };
        max_abs_error = max_abs_error.max(c_abs);
        max_rel_error = max_rel_error.max(c_rel);
        let (byte_off, byte_len) = (payload.len() as u32, enc.len() as u32);
        payload.extend_from_slice(&enc);
        table.extend_from_slice(&(start as u64).to_le_bytes());
        table.extend_from_slice(&(start as u32).to_le_bytes());
        table.extend_from_slice(&((end - start) as u32).to_le_bytes());
        table.extend_from_slice(&byte_off.to_le_bytes());
        table.extend_from_slice(&byte_len.to_le_bytes());
        table.extend_from_slice(&min_v.to_le_bytes());
        table.extend_from_slice(&max_v.to_le_bytes());
    }

    let payload_crc32 = crc32fast::hash(&payload);
    let payload_adler32 = adler2::adler32_slice(&payload);
    let table_crc32c_16 = (foam_fast_io::shm_os::crc32c(&table) & 0xFFFF) as u16;

    let mut frame = Vec::with_capacity(FIELD_HEADER_SIZE + table.len() + payload.len());
    frame.extend_from_slice(MAGIC_PAKET3_FIELD);
    for w in [1u32, mesh_revision, step_index, n_values as u32, n_chunks as u32] {
        frame.extend_from_slice(&w.to_le_bytes());
    }
    frame.extend_from_slice(&sim_time.to_le_bytes());
    for d in dimensions { frame.push(d as u8); }
    frame.extend_from_slice(&[0u8, 0u8, codec as u8]);
    frame.extend_from_slice(&payload_crc32.to_le_bytes());
    frame.extend_from_slice(&0u32.to_le_bytes());
    frame.extend_from_slice(&payload_adler32.to_le_bytes());
    frame.extend_from_slice(&n_components.to_le_bytes());
    frame.extend_from_slice(&ndim.to_le_bytes());
    frame.extend_from_slice(&table_crc32c_16.to_le_bytes());
    debug_assert_eq!(frame.len(), FIELD_HEADER_SIZE);
    frame.extend_from_slice(&table);
    frame.extend_from_slice(&payload);

    let (raw_bytes, encoded_bytes) = (n_values * 4, frame.len());
    let stats = RemoteChunkCodecStats {
        n_values, n_chunks, raw_bytes, encoded_bytes,
        compression_ratio: if encoded_bytes > 0 { raw_bytes as f64 / encoded_bytes as f64 } else { 1.0 },
        max_abs_error, max_rel_error, payload_crc32, payload_adler32, table_crc32c_16,
        codec_mode: codec as u8, encode_ms: t0.elapsed().as_secs_f64() * 1000.0,
    };
    Ok((frame, stats))
}

#[inline] fn rd_u32(b: &[u8], o: usize) -> u32 { u32::from_le_bytes(b[o..o+4].try_into().unwrap()) }
#[inline] fn rd_u16(b: &[u8], o: usize) -> u16 { u16::from_le_bytes(b[o..o+2].try_into().unwrap()) }
#[inline] fn rd_f32(b: &[u8], o: usize) -> f32 { f32::from_le_bytes(b[o..o+4].try_into().unwrap()) }

pub fn decode_hilbert_chunks(frame: &[u8]) -> Result<DecodedFieldFrame, String> {
    if frame.len() < FIELD_HEADER_SIZE { return Err(format!("Truncated frame: {} < {FIELD_HEADER_SIZE}", frame.len())); }
    if &frame[0..8] != MAGIC_PAKET3_FIELD { return Err("Invalid CFDFLD03 magic".to_string()); }
    let (version, mesh_revision, step_index) = (rd_u32(frame, 8), rd_u32(frame, 12), rd_u32(frame, 16));
    let (n_values, n_chunks) = (rd_u32(frame, 20) as usize, rd_u32(frame, 24) as usize);
    let sim_time = f64::from_le_bytes(frame[28..36].try_into().unwrap());
    let dimensions: [i8; 7] = std::array::from_fn(|i| frame[36 + i] as i8);
    let (location, value_source, compression) = (frame[43], frame[44], frame[45]);
    let (expected_crc, meta_len, expected_adler) = (rd_u32(frame, 46), rd_u32(frame, 50) as usize, rd_u32(frame, 54));
    let (n_components, ndim, expected_tcrc) = (rd_u16(frame, 58), rd_u16(frame, 60), rd_u16(frame, 62));

    let codec_mode = RemoteChunkCodecMode::try_from(compression)?;
    let table_len = n_chunks.checked_mul(CHUNK_ENTRY_SIZE).ok_or("Chunk table overflow")?;
    let payload_start = FIELD_HEADER_SIZE.checked_add(table_len).ok_or("Frame offset overflow")?;
    if frame.len() < payload_start.saturating_add(meta_len) { return Err("Truncated CFDFLD03 chunk table.".to_string()); }
    let table = &frame[FIELD_HEADER_SIZE..payload_start];
    if codec_mode != RemoteChunkCodecMode::RawF32 {
        let actual = (foam_fast_io::shm_os::crc32c(table) & 0xFFFF) as u16;
        if actual != expected_tcrc { return Err(format!("Table CRC32C mismatch: 0x{expected_tcrc:04x} != 0x{actual:04x}")); }
    }
    let payload = &frame[payload_start..frame.len() - meta_len];
    let actual_crc = crc32fast::hash(payload);
    if actual_crc != expected_crc { return Err(format!("Payload CRC32 mismatch: 0x{expected_crc:08x} != 0x{actual_crc:08x}")); }
    if codec_mode != RemoteChunkCodecMode::RawF32 {
        let actual_adler = adler2::adler32_slice(payload);
        if actual_adler != expected_adler { return Err(format!("Payload Adler32 mismatch: 0x{expected_adler:08x} != 0x{actual_adler:08x}")); }
    }

    let mut values = vec![0.0f32; n_values];
    for i in 0..n_chunks {
        let e = &table[i * CHUNK_ENTRY_SIZE..(i + 1) * CHUNK_ENTRY_SIZE];
        let (c_off, c_cnt) = (rd_u32(e, 8) as usize, rd_u32(e, 12) as usize);
        let (b_off, b_len) = (rd_u32(e, 16) as usize, rd_u32(e, 20) as usize);
        let (min_v, max_v) = (rd_f32(e, 24), rd_f32(e, 28));
        if b_off.saturating_add(b_len) > payload.len() || c_off.saturating_add(c_cnt) > n_values {
            return Err(format!("Chunk {i} byte or element bounds out of range."));
        }
        let cp = &payload[b_off..b_off + b_len];
        let dec = match codec_mode {
            RemoteChunkCodecMode::Fp16XorZlib => decode_chunk_fp16(cp, c_cnt, min_v, max_v)?,
            RemoteChunkCodecMode::F32XorZlib => decode_chunk_f32(cp, c_cnt)?,
            RemoteChunkCodecMode::RawF32 => {
                if cp.len() != c_cnt * 4 { return Err(format!("Raw FP32 chunk size mismatch: {}", cp.len())); }
                (0..c_cnt).map(|k| rd_f32(cp, k * 4)).collect()
            }
        };
        values[c_off..c_off + c_cnt].copy_from_slice(&dec);
    }

    Ok(DecodedFieldFrame {
        version, mesh_revision, step_index, sim_time, dimensions, n_values, n_chunks,
        n_components, ndim, location, value_source, compression, payload_crc32: actual_crc, values,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_all_modes_and_corruption_detection() {
        let data: Vec<f32> = (0..2000).map(|i| 101_325.0 + (i as f32 * 0.015).sin() * 250.0).collect();
        let dims = [1, -1, -2, 0, 0, 0, 0];
        for mode in [RemoteChunkCodecMode::RawF32, RemoteChunkCodecMode::Fp16XorZlib, RemoteChunkCodecMode::F32XorZlib] {
            let (mut frame, stats) = encode_hilbert_chunks(&data, 1, 1, 7, 42, 0.25, dims, 512, mode, 6).unwrap();
            assert_eq!(stats.n_values, data.len());
            let dec = decode_hilbert_chunks(&frame).unwrap();
            assert_eq!((dec.mesh_revision, dec.step_index, dec.dimensions), (7, 42, dims));
            let max_err = data.iter().zip(&dec.values).map(|(a, b)| (a - b).abs()).fold(0.0f32, f32::max);
            if mode == RemoteChunkCodecMode::Fp16XorZlib { assert!(max_err < 1.0); } else { assert_eq!(max_err, 0.0); }
            let last = frame.len() - 1;
            frame[last] ^= 0xFF;
            assert!(decode_hilbert_chunks(&frame).is_err());
            frame[last] ^= 0xFF;
            if mode != RemoteChunkCodecMode::RawF32 {
                frame[FIELD_HEADER_SIZE] ^= 0x01;
                assert!(decode_hilbert_chunks(&frame).is_err());
            }
        }
    }
}
