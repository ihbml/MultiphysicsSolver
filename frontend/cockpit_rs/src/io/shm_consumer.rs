//! Live OS Shared-Memory (`CFDFLD03`) consumer wrapping `foam_fast_io::shm_ring::ShmFieldRing`.

use foam_fast_io::shm_os::{SHM_DTYPE_F32, SHM_DTYPE_F64};
use foam_fast_io::shm_ring::ShmFieldRing;

#[derive(Debug, Clone)]
pub struct ShmResiduals {
    pub iter: u32,
    pub res_u: f64,
    pub res_p: f64,
    pub res_t: f64,
    pub courant_max: f64,
    pub max_cont_err: f64,
}

#[derive(Debug, Clone)]
pub struct ShmSnapshot {
    pub step_id: u64,
    pub sim_time: f64,
    pub field_names: Vec<String>,
    pub residuals: Option<ShmResiduals>,
    pub active_field_name: Option<String>,
    pub scalars: Vec<f32>,
    pub vectors: Vec<[f32; 3]>,
}

pub struct ShmConsumer {
    ring_name: String,
    ring: ShmFieldRing,
    last_step_id: u64,
    scratch: Vec<u8>,
}

impl ShmConsumer {
    pub fn open(name: &str) -> Result<Self, String> {
        let ring = ShmFieldRing::open(name)?;
        Ok(Self {
            ring_name: name.to_string(),
            ring,
            last_step_id: 0,
            scratch: Vec::new(),
        })
    }

    pub fn ring_name(&self) -> &str {
        &self.ring_name
    }

    pub fn last_step_id(&self) -> u64 {
        self.last_step_id
    }

    pub fn poll_latest(&mut self, preferred_field: &str) -> Option<ShmSnapshot> {
        let (step_id, sim_time, meta) = self.ring.list_fields()?;
        if step_id <= self.last_step_id {
            return None;
        }

        let field_names: Vec<String> = meta.iter().map(|(name, _, _, _)| name.clone()).collect();
        let residuals = if field_names.iter().any(|n| n == "residuals") {
            match self
                .ring
                .read_field_typed("residuals", SHM_DTYPE_F64, &mut self.scratch)
            {
                Ok(Some((_st, _tm, count, _comps))) if count >= 6 && self.scratch.len() >= 48 => {
                    let mut vals = [0.0_f64; 6];
                    for (slot, c) in vals.iter_mut().zip(self.scratch.chunks_exact(8).take(6)) {
                        *slot = f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]);
                    }
                    Some(ShmResiduals {
                        iter: vals[0].round().max(0.0) as u32,
                        res_u: vals[1],
                        res_p: vals[2],
                        res_t: vals[3],
                        courant_max: vals[4],
                        max_cont_err: vals[5],
                    })
                }
                _ => None,
            }
        } else {
            None
        };

        let active_field_name = if field_names.iter().any(|n| n == preferred_field) {
            Some(preferred_field.to_string())
        } else {
            ["T", "p", "U"]
                .iter()
                .find(|cand| field_names.iter().any(|n| n == **cand))
                .map(|s| (*s).to_string())
        };

        let mut scalars = Vec::new();
        let mut vectors = Vec::new();
        if let Some(ref fname) = active_field_name {
            let meta_dtype = meta
                .iter()
                .find(|(name, _, _, _)| name == fname)
                .map(|(_, dtype, _, _)| *dtype);
            let read_out = if meta_dtype == Some(SHM_DTYPE_F64) {
                self.ring
                    .read_field_typed(fname, SHM_DTYPE_F64, &mut self.scratch)
                    .ok()
                    .flatten()
                    .map(|(_st, _tm, _count, comps)| (SHM_DTYPE_F64, comps))
            } else {
                match self
                    .ring
                    .read_field_typed(fname, SHM_DTYPE_F32, &mut self.scratch)
                {
                    Ok(Some((_st, _tm, _count, comps))) => Some((SHM_DTYPE_F32, comps)),
                    Ok(None) => self
                        .ring
                        .read_field_typed(fname, SHM_DTYPE_F64, &mut self.scratch)
                        .ok()
                        .flatten()
                        .map(|(_st, _tm, _count, comps)| (SHM_DTYPE_F64, comps)),
                    Err(_) => None,
                }
            };
            if let Some((dtype, comps)) = read_out {
                let vals: Vec<f32> = if dtype == SHM_DTYPE_F64 {
                    self.scratch
                        .chunks_exact(8)
                        .map(|c| {
                            f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])
                                as f32
                        })
                        .collect()
                } else {
                    self.scratch
                        .chunks_exact(4)
                        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
                        .collect()
                };
                if comps == 3 && vals.len() % 3 == 0 {
                    let n_vecs = vals.len() / 3;
                    scalars.reserve(n_vecs);
                    vectors.reserve(n_vecs);
                    for v in vals.chunks_exact(3) {
                        vectors.push([v[0], v[1], v[2]]);
                        scalars.push((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt());
                    }
                } else {
                    scalars = vals;
                }
            }
        }

        self.last_step_id = step_id;
        Some(ShmSnapshot {
            step_id,
            sim_time,
            field_names,
            residuals,
            active_field_name,
            scalars,
            vectors,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::time::{SystemTime, UNIX_EPOCH};

    static TEST_COUNTER: AtomicU64 = AtomicU64::new(0);

    fn f32_to_le_bytes(vals: &[f32]) -> Vec<u8> {
        let mut out = Vec::with_capacity(vals.len() * 4);
        for v in vals {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    fn f64_to_le_bytes(vals: &[f64]) -> Vec<u8> {
        let mut out = Vec::with_capacity(vals.len() * 8);
        for v in vals {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    #[test]
    fn shm_consumer_reads_published_fields_and_residuals() {
        let seq = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos();
        let ring_name = format!("shm_consumer_test_{}_{}_{}", std::process::id(), seq, ts);

        let mut writer = ShmFieldRing::create(&ring_name, 65_536).expect("create test ring");
        let slot = writer.begin_publish(7, 0.007).expect("begin publish");
        let p = [101325.0_f32, 101320.0, 101315.0, 101310.0];
        let t = [300.0_f32, 305.5, 310.25, 315.0];
        let u = [3.0_f32, 4.0, 0.0, 1.0, 2.0, 2.0, 0.0, 0.0, 6.0, -3.0, 0.0, 4.0];
        let res = [7.0_f64, 1.2e-4, 2.3e-4, 3.4e-5, 0.42, 5.6e-9];
        writer.append_field_bytes(slot, "p", SHM_DTYPE_F32, 1, 4, &f32_to_le_bytes(&p)).expect("append p");
        writer.append_field_bytes(slot, "T", SHM_DTYPE_F32, 1, 4, &f32_to_le_bytes(&t)).expect("append T");
        writer.append_field_bytes(slot, "U", SHM_DTYPE_F32, 3, 12, &f32_to_le_bytes(&u)).expect("append U");
        writer.append_field_bytes(slot, "residuals", SHM_DTYPE_F64, 1, 6, &f64_to_le_bytes(&res)).expect("append residuals");
        writer.commit_publish(slot).expect("commit publish");

        let mut consumer = ShmConsumer::open(&ring_name).expect("open consumer");
        assert_eq!(consumer.ring_name(), ring_name);
        assert_eq!(consumer.last_step_id(), 0);

        let snap = consumer.poll_latest("U").expect("expected snapshot");
        assert_eq!(snap.step_id, 7);
        assert!((snap.sim_time - 0.007).abs() < 1e-12);
        assert_eq!(snap.active_field_name.as_deref(), Some("U"));
        assert_eq!(snap.field_names, vec!["p", "T", "U", "residuals"]);
        assert_eq!(snap.vectors.len(), 4);
        assert_eq!(snap.scalars.len(), 4);
        assert!(snap.scalars.iter().all(|v| v.is_finite()));
        assert_eq!(snap.vectors[0], [3.0, 4.0, 0.0]);
        assert!((snap.scalars[0] - 5.0).abs() < 1e-6);
        assert!((snap.scalars[1] - 3.0).abs() < 1e-6);
        assert!((snap.scalars[2] - 6.0).abs() < 1e-6);
        assert!((snap.scalars[3] - 5.0).abs() < 1e-6);

        let r = snap.residuals.expect("expected residuals");
        assert_eq!(r.iter, 7);
        assert!((r.res_u - 1.2e-4).abs() < 1e-15);
        assert!((r.res_p - 2.3e-4).abs() < 1e-15);
        assert!((r.res_t - 3.4e-5).abs() < 1e-15);
        assert!((r.courant_max - 0.42).abs() < 1e-15);
        assert!((r.max_cont_err - 5.6e-9).abs() < 1e-18);

        assert_eq!(consumer.last_step_id(), 7);
        assert!(consumer.poll_latest("U").is_none());
    }

    #[test]
    fn shm_consumer_reads_f64_fields_and_residuals() {
        let seq = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos();
        let ring_name = format!("shm_consumer_f64_test_{}_{}_{}", std::process::id(), seq, ts);

        let mut writer = ShmFieldRing::create(&ring_name, 65_536).expect("create f64 ring");
        let t = [300.25_f64, 312.5, 325.75];
        let u = [3.0_f64, 4.0, 0.0, 0.0, 5.0, 12.0];
        let res = [12.0_f64, 5.0e-5, 6.0e-5, 7.0e-6, 0.35, 1.2e-10];

        let slot = writer.begin_publish(12, 0.25).expect("begin publish T");
        writer.append_field_bytes(slot, "T", SHM_DTYPE_F64, 1, 3, &f64_to_le_bytes(&t)).expect("append T f64");
        writer.append_field_bytes(slot, "U", SHM_DTYPE_F64, 3, 6, &f64_to_le_bytes(&u)).expect("append U f64");
        writer.append_field_bytes(slot, "residuals", SHM_DTYPE_F64, 1, 6, &f64_to_le_bytes(&res)).expect("append res");
        writer.commit_publish(slot).expect("commit T");

        let mut consumer = ShmConsumer::open(&ring_name).expect("open f64 consumer");
        let snap_t = consumer.poll_latest("T").expect("expected f64 scalar snapshot");
        assert_eq!(snap_t.active_field_name.as_deref(), Some("T"));
        assert!(snap_t.vectors.is_empty());
        assert_eq!(snap_t.scalars.len(), 3);
        assert!((snap_t.scalars[0] - 300.25).abs() < 1e-5);
        assert!((snap_t.scalars[2] - 325.75).abs() < 1e-5);
        let r = snap_t.residuals.expect("expected residuals");
        assert_eq!(r.iter, 12);
        assert!((r.courant_max - 0.35).abs() < 1e-15);

        let slot2 = writer.begin_publish(13, 0.50).expect("begin publish U");
        writer.append_field_bytes(slot2, "U", SHM_DTYPE_F64, 3, 6, &f64_to_le_bytes(&u)).expect("append U f64");
        writer.commit_publish(slot2).expect("commit U");

        let snap_u = consumer.poll_latest("U").expect("expected f64 vector snapshot");
        assert_eq!(snap_u.active_field_name.as_deref(), Some("U"));
        assert_eq!(snap_u.vectors, vec![[3.0, 4.0, 0.0], [0.0, 5.0, 12.0]]);
        assert_eq!(snap_u.scalars.len(), 2);
        assert!((snap_u.scalars[0] - 5.0).abs() < 1e-5);
        assert!((snap_u.scalars[1] - 13.0).abs() < 1e-5);
    }
}
