//! shm_ring.rs - Cross-Process OS Shared-Memory CFDFLD03 Multi-Field Triple-Buffer SPMC Ring.

use crate::shm_os::{
    align_up_64, align_up_8, crc32c, crc32c_update, current_pid, now_epoch_ms, os_shm,
    sanitize_shm_name, ShmFieldEntry, ShmReaderLease, ShmRingHeader, ShmSlotHeader,
    FIELD_ENTRY_SIZE, HEADER_SIZE, RING_META_SIZE, SHM_DTYPE_F32, SHM_DTYPE_F64,
    SHM_LEASE_TIMEOUT_MS, SHM_MAGIC, SHM_MAX_FIELDS, SHM_MAX_READERS, SHM_VERSION,
    SLOT_HEADER_SIZE, SLOT_META_SIZE,
};
use std::ffi::{c_void, CStr};
use std::os::raw::c_char;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{fence, AtomicU64, Ordering};

fn encode_field_name(name: &str) -> [u8; 16] {
    let mut buf = [0u8; 16];
    let bytes = name.as_bytes();
    let n = bytes.len().min(15);
    buf[..n].copy_from_slice(&bytes[..n]);
    buf
}

fn decode_field_name(buf: &[u8; 16]) -> &str {
    let end = buf.iter().position(|&b| b == 0).unwrap_or(16);
    std::str::from_utf8(&buf[..end]).unwrap_or("")
}

struct LeaseGuard<'a> {
    ring: &'a ShmFieldRing,
    lease_idx: Option<usize>,
    slot_idx: usize,
    my_pid: u32,
}

impl<'a> Drop for LeaseGuard<'a> {
    fn drop(&mut self) {
        if let Some(li) = self.lease_idx {
            let lease = &unsafe { self.ring.lease_table() }[li];
            lease.slot_idx.store(u32::MAX, Ordering::Release);
            lease.lease_ms.store(0, Ordering::Release);
            let _ = lease.pid.compare_exchange(
                self.my_pid,
                0,
                Ordering::AcqRel,
                Ordering::Relaxed,
            );
        } else {
            unsafe { self.ring.slot_header(self.slot_idx) }
                .readers
                .fetch_sub(1, Ordering::Release);
        }
    }
}

pub struct ShmFieldRing {
    mapping: os_shm::Mapping,
    is_owner: bool,
}

impl ShmFieldRing {
    pub fn create(name: &str, slot_payload_bytes: usize) -> Result<Self, String> {
        let clean = sanitize_shm_name(name)?;
        if slot_payload_bytes == 0 || slot_payload_bytes > 1024 * 1024 * 1024 {
            return Err("Invalid slot_payload_bytes".to_string());
        }
        let aligned_payload = align_up_64(slot_payload_bytes);
        let slot_stride = align_up_64(SLOT_META_SIZE + aligned_payload);
        let total_bytes = RING_META_SIZE + 3 * slot_stride;
        let mapping = os_shm::create(&clean, total_bytes)?;

        unsafe {
            std::ptr::write_bytes(mapping.ptr.as_ptr(), 0, total_bytes);
            let hdr = &mut *(mapping.ptr.as_ptr() as *mut ShmRingHeader);
            hdr.magic = SHM_MAGIC;
            hdr.version = SHM_VERSION;
            hdr.max_fields = SHM_MAX_FIELDS as u32;
            hdr.slot_payload_bytes = aligned_payload as u64;
            hdr.slot_stride_bytes = slot_stride as u64;
            hdr.latest_slot = AtomicU64::new(0);
            hdr.has_published = AtomicU64::new(0);
            hdr.total_bytes = total_bytes as u64;
            let leases = std::slice::from_raw_parts(
                mapping.ptr.as_ptr().add(HEADER_SIZE) as *const ShmReaderLease,
                SHM_MAX_READERS,
            );
            for lease in leases {
                lease.pid.store(0, Ordering::Relaxed);
                lease.slot_idx.store(u32::MAX, Ordering::Relaxed);
                lease.lease_ms.store(0, Ordering::Relaxed);
            }
        }
        fence(Ordering::SeqCst);
        Ok(Self { mapping, is_owner: true })
    }

    pub fn open(name: &str) -> Result<Self, String> {
        let clean = sanitize_shm_name(name)?;
        let mapping = os_shm::open(&clean)?;
        let hdr = unsafe { &*(mapping.ptr.as_ptr() as *const ShmRingHeader) };
        if hdr.magic != SHM_MAGIC || hdr.version != SHM_VERSION {
            return Err("Invalid CFDFLD03 shared memory header".to_string());
        }
        Ok(Self { mapping, is_owner: false })
    }

    #[inline]
    fn header(&self) -> &ShmRingHeader {
        unsafe { &*(self.mapping.ptr.as_ptr() as *const ShmRingHeader) }
    }

    #[inline]
    unsafe fn lease_table(&self) -> &[ShmReaderLease] {
        std::slice::from_raw_parts(
            self.mapping.ptr.as_ptr().add(HEADER_SIZE) as *const ShmReaderLease,
            SHM_MAX_READERS,
        )
    }

    fn acquire_reader_lease(&self, slot_idx: usize) -> LeaseGuard<'_> {
        let my_pid = current_pid();
        let now = now_epoch_ms();
        let leases = unsafe { self.lease_table() };
        for (li, lease) in leases.iter().enumerate() {
            if lease.pid.compare_exchange(0, my_pid, Ordering::AcqRel, Ordering::Acquire).is_ok() {
                lease.lease_ms.store(now, Ordering::Release);
                lease.slot_idx.store(slot_idx as u32, Ordering::Release);
                fence(Ordering::SeqCst);
                return LeaseGuard { ring: self, lease_idx: Some(li), slot_idx, my_pid };
            }
        }
        // Fallback when all SHM_MAX_READERS lease entries are concurrently occupied
        unsafe { self.slot_header(slot_idx) }.readers.fetch_add(1, Ordering::AcqRel);
        fence(Ordering::SeqCst);
        LeaseGuard { ring: self, lease_idx: None, slot_idx, my_pid }
    }

    fn reclaim_stale_and_count_readers(&self, target_slot: usize) -> u32 {
        let now = now_epoch_ms();
        let mut active = unsafe { self.slot_header(target_slot) }.readers.load(Ordering::Acquire);
        let leases = unsafe { self.lease_table() };
        for lease in leases {
            let pid = lease.pid.load(Ordering::Acquire);
            if pid == 0 {
                continue;
            }
            let lslot = lease.slot_idx.load(Ordering::Acquire);
            let lms = lease.lease_ms.load(Ordering::Acquire);
            let expired = lms > 0 && now.saturating_sub(lms) > SHM_LEASE_TIMEOUT_MS;
            if expired || !os_shm::is_pid_alive(pid) {
                if lease.pid.compare_exchange(pid, 0, Ordering::AcqRel, Ordering::Acquire).is_ok() {
                    lease.slot_idx.store(u32::MAX, Ordering::Release);
                    lease.lease_ms.store(0, Ordering::Release);
                }
                continue;
            }
            if lslot == target_slot as u32 {
                active += 1;
            }
        }
        active
    }

    #[inline]
    unsafe fn slot_base(&self, slot_idx: usize) -> *mut u8 {
        let stride = self.header().slot_stride_bytes as usize;
        self.mapping.ptr.as_ptr().add(RING_META_SIZE + slot_idx * stride)
    }

    #[inline]
    unsafe fn slot_header(&self, slot_idx: usize) -> &mut ShmSlotHeader {
        &mut *(self.slot_base(slot_idx) as *mut ShmSlotHeader)
    }

    #[inline]
    unsafe fn slot_entries(&self, slot_idx: usize) -> &mut [ShmFieldEntry] {
        let ptr = self.slot_base(slot_idx).add(SLOT_HEADER_SIZE) as *mut ShmFieldEntry;
        std::slice::from_raw_parts_mut(ptr, SHM_MAX_FIELDS)
    }

    #[inline]
    unsafe fn slot_payload(&self, slot_idx: usize) -> &mut [u8] {
        let ptr = self.slot_base(slot_idx).add(SLOT_META_SIZE);
        std::slice::from_raw_parts_mut(ptr, self.header().slot_payload_bytes as usize)
    }

    fn compute_slot_meta_crc(hdr: &ShmSlotHeader, entries: &[ShmFieldEntry]) -> u32 {
        let mut c = crc32c(&hdr.step_id.to_le_bytes());
        c = crc32c_update(c, &hdr.sim_time.to_bits().to_le_bytes());
        c = crc32c_update(c, &hdr.num_fields.to_le_bytes());
        c = crc32c_update(c, &hdr.used_bytes.to_le_bytes());
        let n = (hdr.num_fields as usize).min(SHM_MAX_FIELDS);
        for e in &entries[..n] {
            let bytes = unsafe {
                std::slice::from_raw_parts((e as *const ShmFieldEntry) as *const u8, FIELD_ENTRY_SIZE)
            };
            c = crc32c_update(c, bytes);
        }
        c
    }

    pub fn begin_publish(&mut self, step_id: u64, sim_time: f64) -> Result<usize, String> {
        if !self.is_owner {
            return Err("Reader mapping cannot publish".to_string());
        }
        let hdr = self.header();
        let latest = hdr.latest_slot.load(Ordering::Acquire) as usize;
        let published = hdr.has_published.load(Ordering::Acquire) > 0;

        let mut chosen: Option<usize> = None;
        for spin in 0..10_000 {
            for idx in 0..3 {
                if published && idx == latest {
                    continue;
                }
                if self.reclaim_stale_and_count_readers(idx) == 0 {
                    chosen = Some(idx);
                    break;
                }
            }
            if chosen.is_some() {
                break;
            }
            if spin > 100 {
                std::thread::yield_now();
            }
        }
        let slot_idx = match chosen {
            Some(i) => i,
            None => (0..3)
                .find(|&i| self.reclaim_stale_and_count_readers(i) == 0)
                .ok_or_else(|| "All 3 SHM slots pinned by readers".to_string())?,
        };

        unsafe {
            let sh = self.slot_header(slot_idx);
            let prev = sh.seq.load(Ordering::Acquire);
            let odd = if prev % 2 == 0 { prev + 1 } else { prev };
            sh.seq.store(odd, Ordering::Release);
            fence(Ordering::SeqCst);
            sh.num_fields = 0;
            sh.step_id = step_id;
            sh.sim_time = sim_time;
            sh.used_bytes = 0;
            sh.crc32c = 0;
        }
        Ok(slot_idx)
    }

    pub fn append_field_bytes(
        &mut self,
        slot_idx: usize,
        name: &str,
        dtype: u32,
        components: u32,
        count: u64,
        raw: &[u8],
    ) -> Result<(), String> {
        if slot_idx >= 3 {
            return Err("Invalid slot_idx".to_string());
        }
        let cap = self.header().slot_payload_bytes as usize;
        unsafe {
            let sh = self.slot_header(slot_idx);
            let fidx = sh.num_fields as usize;
            if fidx >= SHM_MAX_FIELDS {
                return Err("Exceeded SHM_MAX_FIELDS".to_string());
            }
            let off = align_up_8(sh.used_bytes as usize);
            if off + raw.len() > cap {
                return Err("Slot payload capacity exceeded".to_string());
            }
            let payload = self.slot_payload(slot_idx);
            payload[off..off + raw.len()].copy_from_slice(raw);
            let entries = self.slot_entries(slot_idx);
            entries[fidx] = ShmFieldEntry {
                name: encode_field_name(name),
                dtype,
                components,
                offset: off as u64,
                len: count,
                crc32c: crc32c(raw),
                _pad: 0,
            };
            sh.used_bytes = (off + raw.len()) as u64;
            sh.num_fields = (fidx + 1) as u32;
        }
        Ok(())
    }

    pub fn commit_publish(&mut self, slot_idx: usize) -> Result<(), String> {
        if slot_idx >= 3 {
            return Err("Invalid slot_idx".to_string());
        }
        unsafe {
            let sh = self.slot_header(slot_idx);
            let entries = self.slot_entries(slot_idx);
            sh.crc32c = Self::compute_slot_meta_crc(sh, entries);
            fence(Ordering::SeqCst);
            let odd = sh.seq.load(Ordering::Acquire);
            sh.seq.store(odd + 1, Ordering::Release);
            let hdr = self.header();
            hdr.latest_slot.store(slot_idx as u64, Ordering::Release);
            hdr.has_published.store(1, Ordering::Release);
        }
        Ok(())
    }

    pub fn read_field_typed(
        &self,
        name: &str,
        expected_dtype: u32,
        out_bytes: &mut Vec<u8>,
    ) -> Result<Option<(u64, f64, u64, u32)>, String> {
        let hdr = self.header();
        if hdr.has_published.load(Ordering::Acquire) == 0 {
            return Ok(None);
        }
        let elem_size = if expected_dtype == SHM_DTYPE_F32 { 4 } else { 8 };

        for _ in 0..64 {
            let idx = hdr.latest_slot.load(Ordering::Acquire) as usize;
            if idx >= 3 {
                continue;
            }
            let sh = unsafe { self.slot_header(idx) };
            let _lease = self.acquire_reader_lease(idx);

            let seq1 = sh.seq.load(Ordering::Acquire);
            if seq1 == 0 || seq1 % 2 != 0 {
                std::hint::spin_loop();
                continue;
            }

            let entries = unsafe { self.slot_entries(idx) };
            let meta_crc = Self::compute_slot_meta_crc(sh, entries);
            let step_id = sh.step_id;
            let sim_time = sh.sim_time;
            let nf = (sh.num_fields as usize).min(SHM_MAX_FIELDS);
            let expected_crc = sh.crc32c;

            let matched = entries[..nf].iter().copied().find(|e| decode_field_name(&e.name) == name);
            let mut read_res: Result<Option<(u64, f64, u64, u32)>, String> = Ok(None);
            if meta_crc == expected_crc {
                if let Some(entry) = matched {
                    if entry.dtype != expected_dtype {
                        read_res = Err(format!("dtype mismatch for field '{}'", name));
                    } else {
                        let byte_len = (entry.len as usize) * elem_size;
                        let off = entry.offset as usize;
                        let payload = unsafe { self.slot_payload(idx) };
                        if off + byte_len <= payload.len() {
                            out_bytes.clear();
                            out_bytes.extend_from_slice(&payload[off..off + byte_len]);
                            read_res = if crc32c(out_bytes) == entry.crc32c {
                                Ok(Some((step_id, sim_time, entry.len, entry.components)))
                            } else {
                                Err("CRC32C mismatch".to_string())
                            };
                        } else {
                            read_res = Err("Out-of-bounds field offset".to_string());
                        }
                    }
                }
            }

            fence(Ordering::SeqCst);
            let seq2 = sh.seq.load(Ordering::Acquire);
            drop(_lease);
            if seq1 == seq2 && meta_crc == expected_crc {
                return read_res;
            }
        }
        Ok(None)
    }

    pub fn list_fields(&self) -> Option<(u64, f64, Vec<(String, u32, u32, u64)>)> {
        let hdr = self.header();
        if hdr.has_published.load(Ordering::Acquire) == 0 {
            return None;
        }
        for _ in 0..64 {
            let idx = hdr.latest_slot.load(Ordering::Acquire) as usize;
            if idx >= 3 {
                continue;
            }
            let sh = unsafe { self.slot_header(idx) };
            let _lease = self.acquire_reader_lease(idx);
            let seq1 = sh.seq.load(Ordering::Acquire);
            if seq1 == 0 || seq1 % 2 != 0 {
                continue;
            }
            let entries = unsafe { self.slot_entries(idx) };
            let nf = (sh.num_fields as usize).min(SHM_MAX_FIELDS);
            let list = entries[..nf]
                .iter()
                .map(|e| (decode_field_name(&e.name).to_string(), e.dtype, e.components, e.len))
                .collect();
            let (step, time) = (sh.step_id, sh.sim_time);
            fence(Ordering::SeqCst);
            let seq2 = sh.seq.load(Ordering::Acquire);
            drop(_lease);
            if seq1 == seq2 {
                return Some((step, time, list));
            }
        }
        None
    }
}

unsafe fn append_field_c<T>(
    handle: *mut c_void,
    slot_idx: i32,
    name_utf8: *const c_char,
    dtype: u32,
    components: u32,
    data: *const T,
    count: u64,
) -> i32 {
    if handle.is_null() || name_utf8.is_null() || (count > 0 && data.is_null()) || slot_idx < 0 {
        return -1;
    }
    let Ok(name) = CStr::from_ptr(name_utf8).to_str() else {
        return -1;
    };
    let n_bytes = (count as usize) * std::mem::size_of::<T>();
    let raw = if count == 0 { &[][..] } else { std::slice::from_raw_parts(data as *const u8, n_bytes) };
    match (&mut *(handle as *mut ShmFieldRing)).append_field_bytes(slot_idx as usize, name, dtype, components, count, raw) {
        Ok(()) => 0,
        Err(_) => -3,
    }
}

unsafe fn read_field_c<T>(
    handle: *const c_void,
    name_utf8: *const c_char,
    dtype: u32,
    step_out: *mut u64,
    time_out: *mut f64,
    out_buf: *mut T,
    out_cap: u64,
    out_len: *mut u64,
    out_components: *mut u32,
) -> i32 {
    if handle.is_null() || name_utf8.is_null() || out_len.is_null() {
        return -1;
    }
    let Ok(name) = CStr::from_ptr(name_utf8).to_str() else {
        return -1;
    };
    let mut buf = Vec::new();
    match (&*(handle as *const ShmFieldRing)).read_field_typed(name, dtype, &mut buf) {
        Err(_) => -5,
        Ok(None) => 1,
        Ok(Some((step, t, len, comps))) => {
            *out_len = len;
            if !out_components.is_null() { *out_components = comps; }
            if !step_out.is_null() { *step_out = step; }
            if !time_out.is_null() { *time_out = t; }
            if len > out_cap { return -4; }
            if len > 0 {
                if out_buf.is_null() { return -1; }
                std::ptr::copy_nonoverlapping(buf.as_ptr(), out_buf as *mut u8, buf.len());
            }
            0
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_create(name_utf8: *const c_char, slot_payload_bytes: u64) -> *mut c_void {
    catch_unwind(AssertUnwindSafe(|| {
        if name_utf8.is_null() { return std::ptr::null_mut(); }
        let Ok(name) = CStr::from_ptr(name_utf8).to_str() else { return std::ptr::null_mut(); };
        ShmFieldRing::create(name, slot_payload_bytes as usize)
            .map(|r| Box::into_raw(Box::new(r)) as *mut c_void)
            .unwrap_or(std::ptr::null_mut())
    }))
    .unwrap_or(std::ptr::null_mut())
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_open(name_utf8: *const c_char) -> *mut c_void {
    catch_unwind(AssertUnwindSafe(|| {
        if name_utf8.is_null() { return std::ptr::null_mut(); }
        let Ok(name) = CStr::from_ptr(name_utf8).to_str() else { return std::ptr::null_mut(); };
        ShmFieldRing::open(name)
            .map(|r| Box::into_raw(Box::new(r)) as *mut c_void)
            .unwrap_or(std::ptr::null_mut())
    }))
    .unwrap_or(std::ptr::null_mut())
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_close(handle: *mut c_void) {
    let _ = catch_unwind(AssertUnwindSafe(|| {
        if !handle.is_null() { drop(Box::from_raw(handle as *mut ShmFieldRing)); }
    }));
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_begin_publish(handle: *mut c_void, step_id: u64, sim_time: f64) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { return -1; }
        (&mut *(handle as *mut ShmFieldRing)).begin_publish(step_id, sim_time).map(|i| i as i32).unwrap_or(-2)
    }))
    .unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_append_field_f32(
    h: *mut c_void, s: i32, n: *const c_char, c: u32, d: *const f32, cnt: u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| append_field_c(h, s, n, SHM_DTYPE_F32, c, d, cnt))).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_append_field_f64(
    h: *mut c_void, s: i32, n: *const c_char, c: u32, d: *const f64, cnt: u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| append_field_c(h, s, n, SHM_DTYPE_F64, c, d, cnt))).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_commit_publish(handle: *mut c_void, slot_idx: i32) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || slot_idx < 0 { return -1; }
        (&mut *(handle as *mut ShmFieldRing)).commit_publish(slot_idx as usize).map(|_| 0).unwrap_or(-2)
    }))
    .unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_read_field_f32(
    h: *const c_void, n: *const c_char, st: *mut u64, tm: *mut f64,
    out: *mut f32, cap: u64, olen: *mut u64, ocomp: *mut u32,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| read_field_c(h, n, SHM_DTYPE_F32, st, tm, out, cap, olen, ocomp))).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_read_field_f64(
    h: *const c_void, n: *const c_char, st: *mut u64, tm: *mut f64,
    out: *mut f64, cap: u64, olen: *mut u64, ocomp: *mut u32,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| read_field_c(h, n, SHM_DTYPE_F64, st, tm, out, cap, olen, ocomp))).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_field_count(handle: *const c_void, step_out: *mut u64, time_out: *mut f64) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { return -1; }
        match (&*(handle as *const ShmFieldRing)).list_fields() {
            None => 0,
            Some((step, t, fields)) => {
                if !step_out.is_null() { *step_out = step; }
                if !time_out.is_null() { *time_out = t; }
                fields.len() as i32
            }
        }
    }))
    .unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn cfdfld03_shm_field_name(
    handle: *const c_void, idx: i32, name_buf: *mut c_char, name_cap: u64,
    dtype_out: *mut u32, components_out: *mut u32, len_out: *mut u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || name_buf.is_null() || name_cap == 0 || idx < 0 { return -1; }
        match (&*(handle as *const ShmFieldRing)).list_fields() {
            None => 1,
            Some((_step, _t, fields)) => {
                let ui = idx as usize;
                if ui >= fields.len() { return -2; }
                let (ref fname, dtype, comps, flen) = fields[ui];
                let bytes = fname.as_bytes();
                let copy_len = bytes.len().min((name_cap as usize) - 1);
                std::ptr::copy_nonoverlapping(bytes.as_ptr(), name_buf as *mut u8, copy_len);
                *name_buf.add(copy_len) = 0;
                if !dtype_out.is_null() { *dtype_out = dtype; }
                if !components_out.is_null() { *components_out = comps; }
                if !len_out.is_null() { *len_out = flen; }
                0
            }
        }
    }))
    .unwrap_or(-99)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_shm_multifield_publish_read_and_crc32c() {
        let shm_name = format!("unit_test_ring_{}", std::process::id());
        let mut writer = ShmFieldRing::create(&shm_name, 4096).expect("create shm");
        let reader = ShmFieldRing::open(&shm_name).expect("open shm");

        let slot = writer.begin_publish(42, 1.5).expect("begin");
        let p = [101.5_f32, -2.25_f32, 0.0_f32, 3.5_f32];
        let u = [1.0_f64, 2.0_f64, 3.0_f64, -1.0_f64, 0.5_f64, 0.25_f64];
        let p_bytes = unsafe { std::slice::from_raw_parts(p.as_ptr() as *const u8, p.len() * 4) };
        let u_bytes = unsafe { std::slice::from_raw_parts(u.as_ptr() as *const u8, u.len() * 8) };

        writer.append_field_bytes(slot, "p", SHM_DTYPE_F32, 1, p.len() as u64, p_bytes).expect("append p");
        writer.append_field_bytes(slot, "U", SHM_DTYPE_F64, 3, u.len() as u64, u_bytes).expect("append U");
        writer.commit_publish(slot).expect("commit");

        let (_step, _t, list) = reader.list_fields().expect("list");
        assert_eq!(list.len(), 2);
        let mut out = Vec::new();
        let (st, tm, len, comps) = reader.read_field_typed("p", SHM_DTYPE_F32, &mut out).unwrap().expect("read p");
        assert_eq!((st, len, comps), (42, 4, 1));
        assert!((tm - 1.5).abs() < 1e-12);
        assert_eq!(out, p_bytes);
        let (_st2, _tm2, len2, comps2) = reader.read_field_typed("U", SHM_DTYPE_F64, &mut out).unwrap().expect("read U");
        assert_eq!((len2, comps2), (6, 3));
        assert_eq!(out, u_bytes);
    }

    #[test]
    fn test_shm_crash_lease_reclaims_dead_pid() {
        let shm_name = format!("unit_test_crash_lease_{}", std::process::id());
        let mut writer = ShmFieldRing::create(&shm_name, 4096).expect("create shm");

        // Simulate 3 crashed readers pinning all 3 slots with a non-existent PID
        let dead_pid: u32 = 999_999_991;
        let now = now_epoch_ms();
        {
            let leases = unsafe { writer.lease_table() };
            for s in 0..3 {
                leases[s].pid.store(dead_pid, Ordering::Release);
                leases[s].slot_idx.store(s as u32, Ordering::Release);
                leases[s].lease_ms.store(now, Ordering::Release);
            }
        }

        // Writer must reclaim the dead PID leases and publish without wedging
        let slot = writer.begin_publish(1, 0.1).expect("reclaim dead PID leases");
        let vals = [42.0_f64, 43.0_f64];
        let raw = unsafe { std::slice::from_raw_parts(vals.as_ptr() as *const u8, vals.len() * 8) };
        writer.append_field_bytes(slot, "T", SHM_DTYPE_F64, 1, 2, raw).expect("append T");
        writer.commit_publish(slot).expect("commit");

        // Verify all 3 dead leases are cleared after a few publishes
        for step in 2..=6 {
            let s = writer.begin_publish(step, step as f64 * 0.1).expect("publish after reclaim");
            writer.append_field_bytes(s, "T", SHM_DTYPE_F64, 1, 2, raw).expect("append");
            writer.commit_publish(s).expect("commit");
        }
        let leases = unsafe { writer.lease_table() };
        for s in 0..3 {
            assert_eq!(leases[s].pid.load(Ordering::Acquire), 0);
        }
    }
}
