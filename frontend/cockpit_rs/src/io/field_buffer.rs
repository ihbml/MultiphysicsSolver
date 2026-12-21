//! Zero-copy-validated binary reader for `CFDFLD01` float32 field buffers
//! matching `pack_field_binary_f32` in `backend/ipc/frontend_v03_handlers.py`.
//!
//! Header layout (52 bytes, little-endian, `struct.pack('<8sIQI7i', ...)`):
//! - `0..8`:   magic `b"CFDFLD01"` (`[u8; 8]`)
//! - `8..12`:  version `1` (`u32`)
//! - `12..20`: `n_elements` (`u64`)
//! - `20..24`: `n_components` (`u32`, `1` for scalar or `3` for vector)
//! - `24..52`: SI `dimensions` (`[i32; 7]` for `[kg, m, s, K, mol, A, cd]`)
//! - `52..`:   contiguous `f32` payload (`n_elements * n_components` values)

pub const MAGIC_CFDFLD01: &[u8; 8] = b"CFDFLD01";
pub const CFDFLD01_HEADER_SIZE: usize = 52;

#[derive(Debug, Clone)]
pub struct CfdFld01Owned {
    pub version: u32,
    pub n_elements: usize,
    pub n_components: usize,
    pub dimensions: [i32; 7],
    pub values: Vec<f32>,
}

impl CfdFld01Owned {
    /// Returns per-element scalar values (clones scalars; computes Euclidean norm for vectors).
    pub fn to_scalar_magnitudes(&self) -> Vec<f32> {
        if self.n_components == 1 {
            return self.values.clone();
        }
        if self.n_components == 3 {
            return self
                .values
                .chunks_exact(3)
                .map(|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())
                .collect();
        }
        self.values.clone()
    }
}

/// Parses a little-endian `CFDFLD01` field buffer with strict bounds and header validation.
pub fn parse_cfdfld01(bytes: &[u8]) -> Result<CfdFld01Owned, String> {
    if bytes.len() < CFDFLD01_HEADER_SIZE {
        return Err(format!("CFDFLD01 buffer too short: need >= {CFDFLD01_HEADER_SIZE}, got {}", bytes.len()));
    }
    if &bytes[0..8] != MAGIC_CFDFLD01 {
        return Err(format!("Invalid CFDFLD01 magic: expected {MAGIC_CFDFLD01:?}, got {:?}", &bytes[0..8]));
    }
    let version = u32::from_le_bytes(bytes[8..12].try_into().map_err(|_| "header slice error")?);
    if version != 1 {
        return Err(format!("Unsupported CFDFLD01 version: expected 1, got {version}"));
    }
    let n_elements_u64 = u64::from_le_bytes(bytes[12..20].try_into().map_err(|_| "header slice error")?);
    let n_elements = usize::try_from(n_elements_u64)
        .map_err(|_| format!("CFDFLD01 n_elements exceeds usize: {n_elements_u64}"))?;
    let n_components_u32 = u32::from_le_bytes(bytes[20..24].try_into().map_err(|_| "header slice error")?);
    if n_components_u32 != 1 && n_components_u32 != 3 {
        return Err(format!("Invalid CFDFLD01 component count: expected 1 or 3, got {n_components_u32}"));
    }
    let n_components = n_components_u32 as usize;

    let mut dimensions = [0i32; 7];
    for (i, slot) in dimensions.iter_mut().enumerate() {
        let s = 24 + i * 4;
        *slot = i32::from_le_bytes(bytes[s..s + 4].try_into().map_err(|_| "header slice error")?);
    }

    let n_floats = n_elements.checked_mul(n_components).ok_or("CFDFLD01 element count overflow")?;
    let expected_payload = n_floats.checked_mul(4).ok_or("CFDFLD01 payload size overflow")?;
    let expected_total = CFDFLD01_HEADER_SIZE.checked_add(expected_payload).ok_or("CFDFLD01 total size overflow")?;
    if bytes.len() < expected_total {
        return Err(format!("CFDFLD01 buffer truncated: need >= {expected_total}, got {}", bytes.len()));
    }

    let mut values = Vec::with_capacity(n_floats);
    for chunk in bytes[CFDFLD01_HEADER_SIZE..expected_total].chunks_exact(4) {
        let raw: [u8; 4] = chunk.try_into().map_err(|_| "payload slice error")?;
        values.push(f32::from_le_bytes(raw));
    }

    Ok(CfdFld01Owned {
        version,
        n_elements,
        n_components,
        dimensions,
        values,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pack_test(version: u32, n_elems: u64, n_comps: u32, dims: [i32; 7], vals: &[f32]) -> Vec<u8> {
        let mut out = Vec::with_capacity(CFDFLD01_HEADER_SIZE + vals.len() * 4);
        out.extend_from_slice(MAGIC_CFDFLD01);
        out.extend_from_slice(&version.to_le_bytes());
        out.extend_from_slice(&n_elems.to_le_bytes());
        out.extend_from_slice(&n_comps.to_le_bytes());
        for d in dims {
            out.extend_from_slice(&d.to_le_bytes());
        }
        for v in vals {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    #[test]
    fn scalar_round_trip() {
        let dims = [1, -1, -2, 0, 0, 0, 0];
        let vals = [101325.0_f32, 101300.5, 101280.25];
        let buf = pack_test(1, 3, 1, dims, &vals);
        assert_eq!(buf.len(), CFDFLD01_HEADER_SIZE + 12);
        let parsed = parse_cfdfld01(&buf).expect("parse scalar");
        assert_eq!(parsed.version, 1);
        assert_eq!(parsed.n_elements, 3);
        assert_eq!(parsed.n_components, 1);
        assert_eq!(parsed.dimensions, dims);
        assert_eq!(parsed.values, vals);
        assert_eq!(parsed.to_scalar_magnitudes(), vals);
    }

    #[test]
    fn vector_magnitude() {
        let dims = [0, 1, -1, 0, 0, 0, 0];
        let vals = [3.0_f32, 4.0, 0.0, 1.0, 2.0, 2.0];
        let buf = pack_test(1, 2, 3, dims, &vals);
        let parsed = parse_cfdfld01(&buf).expect("parse vector");
        assert_eq!(parsed.n_elements, 2);
        assert_eq!(parsed.n_components, 3);
        let mags = parsed.to_scalar_magnitudes();
        assert_eq!(mags.len(), 2);
        assert!((mags[0] - 5.0).abs() < 1e-6);
        assert!((mags[1] - 3.0).abs() < 1e-6);
    }

    #[test]
    fn rejects_invalid_headers_and_truncated_payload() {
        assert!(parse_cfdfld01(&[0u8; 48]).is_err());

        let mut bad_magic = pack_test(1, 0, 1, [0; 7], &[]);
        bad_magic[0] = b'X';
        assert!(parse_cfdfld01(&bad_magic).is_err());

        let bad_ver = pack_test(2, 0, 1, [0; 7], &[]);
        assert!(parse_cfdfld01(&bad_ver).is_err());

        let bad_comp = pack_test(1, 1, 2, [0; 7], &[1.0, 2.0]);
        assert!(parse_cfdfld01(&bad_comp).is_err());

        let trunc = pack_test(1, 2, 3, [0; 7], &[1.0, 2.0, 3.0]);
        assert!(parse_cfdfld01(&trunc).is_err());
    }
}
