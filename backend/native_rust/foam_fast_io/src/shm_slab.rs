//! shm_slab.rs - Agnocast-Principle Variable-Size Zero-Copy SHM Slab Pool (`CFDFLD04`).
//!
//! 64-entry cache-line-aligned descriptor ring + shared 64-byte-aligned variable-size slab heap,
//! per-reader OS-PID leases with instant dead-PID reclamation, and OS event-driven wakeup.

use crate::shm_os::{
    align_up_64, crc32c, current_pid, decode_field_name, dtype_elem_size, encode_field_name,
    now_epoch_ms, os_shm, sanitize_shm_name, ShmFieldEntry, ShmSlabDescriptor, ShmSlabHeader,
    ShmSlabReaderLease, DESC_STATE_FREE, DESC_STATE_PUBLISHED, DESC_STATE_RETIRED,
    DESC_STATE_WRITING, FIELD_ENTRY_SIZE, SHM_MAX_FIELDS, SHM_SLAB_DESC_COUNT, SHM_SLAB_MAGIC,
    SHM_SLAB_MAX_READERS, SHM_SLAB_VERSION, SLAB_DESCS_OFFSET, SLAB_HEAP_OFFSET,
    SLAB_LEASES_OFFSET, SLAB_NO_DESC, SLAB_TOTAL_BYTES_OFFSET,
};
#[cfg(test)]
use crate::shm_os::{SHM_DTYPE_F32, SHM_DTYPE_F64};
use std::sync::atomic::{fence, AtomicU32, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

const LEASE_PID_RECLAIMING: u32 = u32::MAX;

#[derive(Clone, Copy, Debug)]
pub struct SlabLeaseHandle {
    pub seq: u64, pub step_id: u64, pub sim_time: f64,
    pub extent_offset: u64, pub extent_len: u64, pub payload_len: u64,
    pub data_ptr: *const u8, pub desc_idx: u32, pub lease_slot: u32,
    pub num_fields: u16, pub flags: u16, pub crc32c: u32, pub active_readers: u32,
}

#[derive(Clone, Copy, Debug)]
pub struct SlabPoolStats {
    pub pool_bytes: u64, pub latest_seq: u64, pub total_published: u64,
    pub total_bytes_published: u64, pub active_extents: u32,
    pub reclaimed_leases: u32, pub used_bytes: u64, pub free_bytes: u64,
}

#[derive(Clone, Debug)]
pub struct SlabFieldView {
    pub name: String, pub dtype: u32, pub components: u32,
    pub count: u64, pub byte_len: u64, pub data_ptr: *const u8,
}

#[inline]
fn atomic_dec_sat(atom: &AtomicU32) {
    let mut cur = atom.load(Ordering::Acquire);
    while cur > 0 {
        match atom.compare_exchange_weak(cur, cur - 1, Ordering::AcqRel, Ordering::Acquire) {
            Ok(_) => break,
            Err(next) => cur = next,
        }
    }
}

#[inline]
fn slab_event_name(clean: &str, slot: usize) -> String { format!("cfdfld04_ev_{}_r{}", clean, slot) }

pub struct ShmSlabPool {
    mapping: os_shm::Mapping, clean_name: String, is_owner: bool,
    reader_slot: Option<usize>, my_event: Option<os_shm::OsEvent>,
    pub_events: Mutex<[Option<os_shm::OsEvent>; SHM_SLAB_MAX_READERS]>,
    pending_desc: Option<usize>, pending_write_off: usize,
}

unsafe impl Send for ShmSlabPool {}
unsafe impl Sync for ShmSlabPool {}

impl ShmSlabPool {
    pub fn create(name: &str, pool_bytes: usize) -> Result<Self, String> {
        let clean = sanitize_shm_name(name)?;
        if !(4096..=2 * 1024 * 1024 * 1024).contains(&pool_bytes) {
            return Err("pool_bytes must be between 4096 and 2 GiB".to_string());
        }
        let aligned_pool = align_up_64(pool_bytes);
        let total_bytes = SLAB_HEAP_OFFSET + aligned_pool;
        let mapping = os_shm::create_prefixed("cfdfld04_", &clean, total_bytes)?;
        unsafe {
            std::ptr::write_bytes(mapping.ptr.as_ptr(), 0, total_bytes);
            let hdr = &mut *(mapping.ptr.as_ptr() as *mut ShmSlabHeader);
            hdr.magic = SHM_SLAB_MAGIC; hdr.version = SHM_SLAB_VERSION;
            hdr.desc_count = SHM_SLAB_DESC_COUNT as u32; hdr.total_bytes = total_bytes as u64;
            hdr.pool_offset = SLAB_HEAP_OFFSET as u64; hdr.pool_bytes = aligned_pool as u64;
            hdr.max_readers = SHM_SLAB_MAX_READERS as u32; hdr.max_fields = SHM_MAX_FIELDS as u32;
            hdr.publisher_pid = AtomicU32::new(current_pid());
            hdr.latest_desc_idx = AtomicU32::new(SLAB_NO_DESC);
            let leases = std::slice::from_raw_parts(mapping.ptr.as_ptr().add(SLAB_LEASES_OFFSET) as *const ShmSlabReaderLease, SHM_SLAB_MAX_READERS);
            for lease in leases { lease.pinned_desc.store(SLAB_NO_DESC, Ordering::Relaxed); }
        }
        fence(Ordering::SeqCst);
        Ok(Self {
            mapping, clean_name: clean, is_owner: true, reader_slot: None, my_event: None,
            pub_events: Mutex::new(std::array::from_fn(|_| None)),
            pending_desc: None, pending_write_off: 0,
        })
    }

    pub fn open(name: &str) -> Result<Self, String> {
        let clean = sanitize_shm_name(name)?;
        let mapping = os_shm::open_prefixed("cfdfld04_", &clean, SLAB_TOTAL_BYTES_OFFSET, SLAB_HEAP_OFFSET)?;
        let hdr = unsafe { &*(mapping.ptr.as_ptr() as *const ShmSlabHeader) };
        if hdr.magic != SHM_SLAB_MAGIC || hdr.version != SHM_SLAB_VERSION {
            return Err("Invalid CFDFLD04 shared-memory slab header".to_string());
        }
        let mut pool = Self {
            mapping, clean_name: clean, is_owner: false, reader_slot: None, my_event: None,
            pub_events: Mutex::new(std::array::from_fn(|_| None)),
            pending_desc: None, pending_write_off: 0,
        };
        let slot = pool.claim_free_lease_slot(1)?;
        pool.my_event = Some(os_shm::OsEvent::create(&slab_event_name(&pool.clean_name, slot))?);
        pool.reader_slot = Some(slot);
        Ok(pool)
    }

    #[inline]
    pub fn header(&self) -> &ShmSlabHeader { unsafe { &*(self.mapping.ptr.as_ptr() as *const ShmSlabHeader) } }

    #[inline]
    pub fn lease_table(&self) -> &[ShmSlabReaderLease] {
        unsafe { std::slice::from_raw_parts(self.mapping.ptr.as_ptr().add(SLAB_LEASES_OFFSET) as *const ShmSlabReaderLease, SHM_SLAB_MAX_READERS) }
    }

    #[inline]
    unsafe fn descriptors_mut(&self) -> &mut [ShmSlabDescriptor] {
        std::slice::from_raw_parts_mut(self.mapping.ptr.as_ptr().add(SLAB_DESCS_OFFSET) as *mut ShmSlabDescriptor, SHM_SLAB_DESC_COUNT)
    }

    #[inline]
    fn descriptors(&self) -> &[ShmSlabDescriptor] {
        unsafe { std::slice::from_raw_parts(self.mapping.ptr.as_ptr().add(SLAB_DESCS_OFFSET) as *const ShmSlabDescriptor, SHM_SLAB_DESC_COUNT) }
    }

    #[inline]
    fn heap_ptr(&self) -> *mut u8 { unsafe { self.mapping.ptr.as_ptr().add(SLAB_HEAP_OFFSET) } }

    #[inline]
    fn pool_bytes(&self) -> usize { self.header().pool_bytes as usize }

    fn claim_free_lease_slot(&self, init_state: u32) -> Result<usize, String> {
        let (my_pid, now) = (current_pid(), now_epoch_ms());
        for pass in 0..2 {
            if pass == 1 { self.reclaim_dead_readers(); }
            for (idx, lease) in self.lease_table().iter().enumerate() {
                if lease.pid.compare_exchange(0, my_pid, Ordering::AcqRel, Ordering::Acquire).is_ok() {
                    lease.pinned_desc.store(SLAB_NO_DESC, Ordering::Release);
                    lease.pinned_seq.store(0, Ordering::Release);
                    lease.lease_ms.store(now, Ordering::Release);
                    lease.last_seen_seq.store(0, Ordering::Release);
                    lease.state.store(init_state, Ordering::Release);
                    return Ok(idx);
                }
            }
        }
        Err("All SHM slab reader slots are occupied by live processes".to_string())
    }

    /// Immediately reclaim any reader slot whose OS PID has exited (zero timeout wait).
    pub fn reclaim_dead_readers(&self) -> u32 {
        let (hdr, leases, descs) = (self.header(), self.lease_table(), self.descriptors());
        let mut reclaimed = 0u32;
        for (slot, lease) in leases.iter().enumerate() {
            let pid = lease.pid.load(Ordering::Acquire);
            if pid == 0 || pid == LEASE_PID_RECLAIMING || os_shm::is_pid_alive(pid) { continue; }
            if lease.pid.compare_exchange(pid, LEASE_PID_RECLAIMING, Ordering::AcqRel, Ordering::Acquire).is_ok() {
                let pdesc = lease.pinned_desc.swap(SLAB_NO_DESC, Ordering::AcqRel);
                let pseq = lease.pinned_seq.swap(0, Ordering::AcqRel);
                lease.lease_ms.store(0, Ordering::Release);
                lease.state.store(0, Ordering::Release);
                hdr.waiter_mask.fetch_and(!(1u32 << slot), Ordering::AcqRel);
                if (pdesc as usize) < SHM_SLAB_DESC_COUNT && descs[pdesc as usize].seq.load(Ordering::Acquire) == pseq {
                    atomic_dec_sat(&descs[pdesc as usize].refcount);
                }
                hdr.reclaimed_leases.fetch_add(1, Ordering::Relaxed);
                lease.pid.store(0, Ordering::Release);
                reclaimed += 1;
            }
        }
        reclaimed
    }

    pub fn count_live_readers(&self, desc_idx: usize) -> u32 {
        if desc_idx >= SHM_SLAB_DESC_COUNT { return 0; }
        self.reclaim_dead_readers();
        let desc = &self.descriptors()[desc_idx];
        let target_seq = desc.seq.load(Ordering::SeqCst);
        if target_seq == 0 { desc.refcount.store(0, Ordering::Release); return 0; }
        let mut live = 0u32;
        for lease in self.lease_table() {
            let pid = lease.pid.load(Ordering::Acquire);
            if pid != 0 && pid != LEASE_PID_RECLAIMING
                && lease.pinned_desc.load(Ordering::SeqCst) == desc_idx as u32
                && lease.pinned_seq.load(Ordering::Acquire) == target_seq
            {
                live += 1;
            }
        }
        desc.refcount.store(live, Ordering::Release);
        live
    }

    fn clear_descriptor(&self, idx: usize) {
        let d = &mut unsafe { self.descriptors_mut() }[idx];
        d.seq.store(0, Ordering::Release);
        d.extent_offset = 0; d.extent_len = 0; d.payload_len = 0; d.num_fields = 0;
        d.state.store(DESC_STATE_FREE, Ordering::Release);
    }

    fn recycle_retired_descriptors(&self) {
        for i in 0..SHM_SLAB_DESC_COUNT {
            if self.descriptors()[i].state.load(Ordering::Acquire) == DESC_STATE_RETIRED && self.count_live_readers(i) == 0 {
                self.clear_descriptor(i);
            }
        }
    }

    fn retire_oldest_published(&self, allow_retire_latest: bool) -> bool {
        let latest_idx = self.header().latest_desc_idx.load(Ordering::Acquire) as usize;
        let descs = self.descriptors();
        let mut oldest: Option<(usize, u64)> = None;
        for i in 0..SHM_SLAB_DESC_COUNT {
            if descs[i].state.load(Ordering::Acquire) != DESC_STATE_PUBLISHED { continue; }
            if !allow_retire_latest && i == latest_idx { continue; }
            let seq = descs[i].seq.load(Ordering::Acquire);
            if seq != 0 && oldest.map_or(true, |(_, b)| seq < b) { oldest = Some((i, seq)); }
        }
        if let Some((idx, _)) = oldest {
            if allow_retire_latest && idx == latest_idx && self.count_live_readers(idx) > 0 {
                return false;
            }
            descs[idx].state.store(DESC_STATE_RETIRED, Ordering::SeqCst);
            if self.count_live_readers(idx) == 0 { self.clear_descriptor(idx); }
            return true;
        }
        false
    }

    fn find_free_extent(&self, need: u64) -> Option<u64> {
        let pool_bytes = self.pool_bytes() as u64;
        if need == 0 || need > pool_bytes { return None; }
        let mut occupied = [(0u64, 0u64); SHM_SLAB_DESC_COUNT];
        let mut n_occ = 0usize;
        for d in self.descriptors() {
            if d.state.load(Ordering::Acquire) != DESC_STATE_FREE && d.extent_len > 0 {
                occupied[n_occ] = (d.extent_offset, d.extent_offset + d.extent_len);
                n_occ += 1;
            }
        }
        occupied[..n_occ].sort_unstable_by_key(|&(s, _)| s);
        let cursor = self.header().write_cursor.load(Ordering::Relaxed) % pool_bytes;
        let mut gaps = [(0u64, 0u64); SHM_SLAB_DESC_COUNT + 1];
        let (mut n_gaps, mut pos) = (0usize, 0u64);
        for &(s, e) in &occupied[..n_occ] {
            if s > pos { gaps[n_gaps] = (pos, s); n_gaps += 1; }
            if e > pos { pos = e; }
        }
        if pos < pool_bytes { gaps[n_gaps] = (pos, pool_bytes); n_gaps += 1; }
        for &(gs, ge) in &gaps[..n_gaps] {
            if ge > cursor {
                let start = gs.max(cursor);
                if ge.saturating_sub(start) >= need { return Some(start); }
            }
        }
        gaps[..n_gaps].iter().find(|&&(gs, ge)| ge.saturating_sub(gs) >= need).map(|&(gs, _)| gs)
    }

    fn alloc_desc_and_extent(&mut self, extent_len: usize) -> Result<(usize, u64), String> {
        if !self.is_owner { return Err("Subscriber mapping cannot publish".to_string()); }
        if let Some(old) = self.pending_desc.take() {
            self.clear_descriptor(old);
            self.pending_write_off = 0;
        }
        let need = align_up_64(extent_len.max(64)) as u64;
        if need > self.pool_bytes() as u64 {
            return Err(format!("Payload extent {} exceeds pool_bytes {}", need, self.pool_bytes()));
        }
        self.reclaim_dead_readers();
        self.recycle_retired_descriptors();
        let mut tried_latest = false;
        for _ in 0..=SHM_SLAB_DESC_COUNT + 2 {
            let free_desc = (0..SHM_SLAB_DESC_COUNT)
                .find(|&i| self.descriptors()[i].state.load(Ordering::Acquire) == DESC_STATE_FREE);
            if let (Some(di), Some(off)) = (free_desc, self.find_free_extent(need)) {
                let d = &mut unsafe { self.descriptors_mut() }[di];
                d.state.store(DESC_STATE_WRITING, Ordering::Release);
                d.extent_offset = off;
                d.extent_len = need;
                d.refcount.store(0, Ordering::Release);
                self.header().write_cursor.store((off + need) % (self.pool_bytes() as u64), Ordering::Relaxed);
                return Ok((di, off));
            }
            if self.retire_oldest_published(false) { continue; }
            self.reclaim_dead_readers();
            self.recycle_retired_descriptors();
            if !tried_latest {
                tried_latest = true;
                if self.retire_oldest_published(true) { continue; }
            }
            break;
        }
        Err("Slab heap or descriptor ring exhausted by active readers".to_string())
    }

    fn finalize_publish(&self, desc_idx: usize, payload_len: u64, crc: u32) -> u64 {
        let hdr = self.header();
        let new_seq = hdr.latest_seq.load(Ordering::Acquire) + 1;
        unsafe {
            let desc = &mut self.descriptors_mut()[desc_idx];
            desc.crc32c = crc;
            desc.seq.store(new_seq, Ordering::Release);
            fence(Ordering::SeqCst);
            desc.state.store(DESC_STATE_PUBLISHED, Ordering::Release);
        }
        hdr.latest_desc_idx.store(desc_idx as u32, Ordering::Release);
        hdr.latest_seq.store(new_seq, Ordering::SeqCst);
        hdr.total_published.fetch_add(1, Ordering::Relaxed);
        hdr.total_bytes_published.fetch_add(payload_len, Ordering::Relaxed);
        let active = self.descriptors().iter().filter(|d| d.state.load(Ordering::Acquire) != DESC_STATE_FREE).count() as u32;
        hdr.active_extents.store(active, Ordering::Relaxed);
        self.notify_readers();
        new_seq
    }

    pub fn notify_readers(&self) {
        fence(Ordering::SeqCst);
        let mask = self.header().waiter_mask.load(Ordering::SeqCst);
        if mask == 0 { return; }
        if let Ok(mut cache) = self.pub_events.lock() {
            for slot in 0..SHM_SLAB_MAX_READERS {
                if (mask & (1u32 << slot)) != 0 {
                    if cache[slot].is_none() {
                        cache[slot] = os_shm::OsEvent::open(&slab_event_name(&self.clean_name, slot)).ok();
                    }
                    if let Some(ref ev) = cache[slot] { ev.notify(); }
                }
            }
        }
    }

    pub fn publish_bytes(&mut self, step_id: u64, sim_time: f64, flags: u16, payload: &[u8]) -> Result<u64, String> {
        let (di, off) = self.alloc_desc_and_extent(payload.len())?;
        let crc = crc32c(payload);
        unsafe {
            if !payload.is_empty() {
                std::ptr::copy_nonoverlapping(payload.as_ptr(), self.heap_ptr().add(off as usize), payload.len());
            }
            let desc = &mut self.descriptors_mut()[di];
            desc.step_id = step_id; desc.sim_time = sim_time;
            desc.payload_len = payload.len() as u64; desc.num_fields = 0; desc.flags = flags;
        }
        Ok(self.finalize_publish(di, payload.len() as u64, crc))
    }

    pub fn begin_fields(&mut self, step_id: u64, sim_time: f64, flags: u16, total_payload_bytes: usize, num_fields: usize) -> Result<usize, String> {
        if num_fields == 0 || num_fields > SHM_MAX_FIELDS {
            return Err("num_fields must be in 1..=16".to_string());
        }
        let meta_bytes = align_up_64(num_fields * FIELD_ENTRY_SIZE);
        let (di, off) = self.alloc_desc_and_extent(meta_bytes + align_up_64(total_payload_bytes))?;
        unsafe {
            std::ptr::write_bytes(self.heap_ptr().add(off as usize), 0, meta_bytes);
            let desc = &mut self.descriptors_mut()[di];
            desc.step_id = step_id; desc.sim_time = sim_time; desc.payload_len = 0;
            desc.num_fields = num_fields as u16; desc.flags = flags; desc.crc32c = 0;
        }
        self.pending_desc = Some(di);
        self.pending_write_off = 0;
        Ok(di)
    }

    pub fn write_field(&mut self, desc_idx: usize, field_idx: usize, name: &str, dtype: u32, components: u32, count: u64, raw: &[u8]) -> Result<(), String> {
        if self.pending_desc != Some(desc_idx) || desc_idx >= SHM_SLAB_DESC_COUNT {
            return Err("Descriptor not open for multi-field write".to_string());
        }
        let elem_sz = dtype_elem_size(dtype).ok_or_else(|| "Unsupported dtype".to_string())?;
        if (count as usize) * elem_sz != raw.len() {
            return Err("Field byte_len does not match count * elem_size".to_string());
        }
        let d = &self.descriptors()[desc_idx];
        let (ext_off, ext_len, nf) = (d.extent_offset as usize, d.extent_len as usize, d.num_fields as usize);
        if field_idx >= nf { return Err("field_idx out of bounds".to_string()); }
        let meta_bytes = align_up_64(nf * FIELD_ENTRY_SIZE);
        let rel_off = align_up_64(self.pending_write_off);
        if meta_bytes + rel_off + raw.len() > ext_len {
            return Err("Multi-field extent capacity exceeded".to_string());
        }
        unsafe {
            let base = self.heap_ptr().add(ext_off);
            if !raw.is_empty() {
                std::ptr::copy_nonoverlapping(raw.as_ptr(), base.add(meta_bytes + rel_off), raw.len());
            }
            *((base as *mut ShmFieldEntry).add(field_idx)) = ShmFieldEntry {
                name: encode_field_name(name), dtype, components, offset: rel_off as u64,
                len: count, crc32c: crc32c(raw), _pad: 0,
            };
            self.pending_write_off = rel_off + raw.len();
            self.descriptors_mut()[desc_idx].payload_len = self.pending_write_off as u64;
        }
        Ok(())
    }

    pub fn commit_fields(&mut self, desc_idx: usize) -> Result<u64, String> {
        if self.pending_desc != Some(desc_idx) || desc_idx >= SHM_SLAB_DESC_COUNT {
            return Err("Descriptor not open for commit".to_string());
        }
        let d = &self.descriptors()[desc_idx];
        let (ext_off, payload_len, nf) = (d.extent_offset as usize, d.payload_len as usize, d.num_fields as usize);
        let meta_bytes = align_up_64(nf * FIELD_ENTRY_SIZE);
        let crc = unsafe { crc32c(std::slice::from_raw_parts(self.heap_ptr().add(ext_off), meta_bytes + payload_len)) };
        self.pending_desc = None;
        self.pending_write_off = 0;
        Ok(self.finalize_publish(desc_idx, payload_len as u64, crc))
    }

    pub fn wait_for_next(&self, last_seq: u64, timeout_ms: u32) -> Result<Option<u64>, String> {
        let hdr = self.header();
        let cur = hdr.latest_seq.load(Ordering::Acquire);
        if cur > last_seq { return Ok(Some(cur)); }
        if timeout_ms == 0 { return Ok(None); }
        let slot = self.reader_slot.ok_or_else(|| "Publisher cannot wait_for_next".to_string())?;
        let ev = self.my_event.as_ref().ok_or_else(|| "Subscriber OS event missing".to_string())?;
        let bit = 1u32 << slot;
        let deadline = Instant::now() + Duration::from_millis(timeout_ms as u64);
        loop {
            hdr.waiter_mask.fetch_or(bit, Ordering::SeqCst);
            let now_seq = hdr.latest_seq.load(Ordering::SeqCst);
            if now_seq > last_seq { hdr.waiter_mask.fetch_and(!bit, Ordering::AcqRel); return Ok(Some(now_seq)); }
            let now = Instant::now();
            if now >= deadline {
                hdr.waiter_mask.fetch_and(!bit, Ordering::AcqRel);
                let final_seq = hdr.latest_seq.load(Ordering::Acquire);
                return Ok(if final_seq > last_seq { Some(final_seq) } else { None });
            }
            let rem_ms = (deadline - now).as_millis().min(u32::MAX as u128) as u32;
            let _ = ev.wait_timeout_ms(rem_ms.max(1));
            hdr.waiter_mask.fetch_and(!bit, Ordering::AcqRel);
            let after = hdr.latest_seq.load(Ordering::Acquire);
            if after > last_seq { return Ok(Some(after)); }
        }
    }

    fn claim_lease_slot(&self) -> Result<(usize, bool), String> {
        if let Some(p) = self.reader_slot {
            if self.lease_table()[p].pinned_desc.load(Ordering::Acquire) == SLAB_NO_DESC { return Ok((p, false)); }
        }
        Ok((self.claim_free_lease_slot(2)?, true))
    }

    fn pin_descriptor(&self, desc_idx: usize, expected_seq: Option<u64>) -> Result<Option<SlabLeaseHandle>, String> {
        if desc_idx >= SHM_SLAB_DESC_COUNT { return Ok(None); }
        let (lease_slot, temporary) = self.claim_lease_slot()?;
        let (lease, desc) = (&self.lease_table()[lease_slot], &self.descriptors()[desc_idx]);
        let (seq1, st1) = (desc.seq.load(Ordering::Acquire), desc.state.load(Ordering::Acquire));
        if seq1 == 0 || st1 != DESC_STATE_PUBLISHED || expected_seq.map_or(false, |e| e != seq1) {
            if temporary { lease.state.store(0, Ordering::Release); lease.pid.store(0, Ordering::Release); }
            return Ok(None);
        }
        lease.pinned_seq.store(seq1, Ordering::Relaxed);
        lease.lease_ms.store(now_epoch_ms(), Ordering::Relaxed);
        lease.pinned_desc.store(desc_idx as u32, Ordering::SeqCst);
        lease.state.store(2, Ordering::Release);
        if desc.state.load(Ordering::SeqCst) != DESC_STATE_PUBLISHED || desc.seq.load(Ordering::SeqCst) != seq1 {
            lease.pinned_desc.store(SLAB_NO_DESC, Ordering::Release);
            lease.pinned_seq.store(0, Ordering::Release);
            if temporary { lease.state.store(0, Ordering::Release); lease.pid.store(0, Ordering::Release); }
            else { lease.state.store(1, Ordering::Release); }
            return Ok(None);
        }
        let readers = desc.refcount.fetch_add(1, Ordering::AcqRel) + 1;
        lease.last_seen_seq.store(seq1, Ordering::Relaxed);
        Ok(Some(SlabLeaseHandle {
            seq: seq1, step_id: desc.step_id, sim_time: desc.sim_time,
            extent_offset: desc.extent_offset, extent_len: desc.extent_len, payload_len: desc.payload_len,
            data_ptr: unsafe { self.heap_ptr().add(desc.extent_offset as usize) as *const u8 },
            desc_idx: desc_idx as u32, lease_slot: lease_slot as u32,
            num_fields: desc.num_fields, flags: desc.flags, crc32c: desc.crc32c, active_readers: readers,
        }))
    }

    pub fn acquire_latest(&self) -> Result<Option<SlabLeaseHandle>, String> {
        let hdr = self.header();
        if hdr.latest_seq.load(Ordering::Acquire) == 0 { return Ok(None); }
        for _ in 0..32 {
            let di = hdr.latest_desc_idx.load(Ordering::Acquire) as usize;
            if di >= SHM_SLAB_DESC_COUNT { return Ok(None); }
            if let Some(h) = self.pin_descriptor(di, None)? { return Ok(Some(h)); }
            std::hint::spin_loop();
        }
        Ok(None)
    }

    pub fn acquire_seq(&self, target_seq: u64) -> Result<Option<SlabLeaseHandle>, String> {
        if target_seq == 0 { return Ok(None); }
        let descs = self.descriptors();
        for i in 0..SHM_SLAB_DESC_COUNT {
            if descs[i].state.load(Ordering::Acquire) == DESC_STATE_PUBLISHED && descs[i].seq.load(Ordering::Acquire) == target_seq {
                return self.pin_descriptor(i, Some(target_seq));
            }
        }
        Ok(None)
    }

    pub fn release_lease(&self, lease_slot: u32, desc_idx: u32) -> Result<(), String> {
        let ls = lease_slot as usize;
        if ls >= SHM_SLAB_MAX_READERS { return Err("Invalid lease_slot".to_string()); }
        let lease = &self.lease_table()[ls];
        lease.pinned_desc.store(SLAB_NO_DESC, Ordering::Release);
        lease.pinned_seq.store(0, Ordering::Release);
        if self.reader_slot == Some(ls) {
            lease.state.store(1, Ordering::Release);
        } else {
            lease.state.store(0, Ordering::Release);
            let _ = lease.pid.compare_exchange(current_pid(), 0, Ordering::AcqRel, Ordering::Relaxed);
        }
        if (desc_idx as usize) < SHM_SLAB_DESC_COUNT {
            atomic_dec_sat(&self.descriptors()[desc_idx as usize].refcount);
        }
        Ok(())
    }

    pub fn verify_desc_crc(&self, desc_idx: usize) -> Result<bool, String> {
        if desc_idx >= SHM_SLAB_DESC_COUNT { return Err("Invalid desc_idx".to_string()); }
        let d = &self.descriptors()[desc_idx];
        let (ext_off, ext_len, payload_len) = (d.extent_offset as usize, d.extent_len as usize, d.payload_len as usize);
        let meta_bytes = if d.num_fields > 0 { align_up_64(d.num_fields as usize * FIELD_ENTRY_SIZE) } else { 0 };
        if ext_off + ext_len > self.pool_bytes() || meta_bytes + payload_len > ext_len {
            return Err("Corrupt descriptor extent bounds".to_string());
        }
        let slice = unsafe { std::slice::from_raw_parts(self.heap_ptr().add(ext_off), meta_bytes + payload_len) };
        Ok(crc32c(slice) == d.crc32c)
    }

    pub fn field_view(&self, desc_idx: usize, field_idx: usize) -> Result<SlabFieldView, String> {
        if desc_idx >= SHM_SLAB_DESC_COUNT { return Err("Invalid desc_idx".to_string()); }
        let d = &self.descriptors()[desc_idx];
        let nf = d.num_fields as usize;
        if field_idx >= nf || nf == 0 { return Err("field_idx out of bounds".to_string()); }
        let (ext_off, ext_len) = (d.extent_offset as usize, d.extent_len as usize);
        let meta_bytes = align_up_64(nf * FIELD_ENTRY_SIZE);
        if ext_off + ext_len > self.pool_bytes() || meta_bytes > ext_len {
            return Err("Corrupt multi-field extent".to_string());
        }
        let entry = unsafe { *((self.heap_ptr().add(ext_off) as *const ShmFieldEntry).add(field_idx)) };
        let elem_sz = dtype_elem_size(entry.dtype).ok_or_else(|| "Unknown dtype".to_string())?;
        let byte_len = (entry.len as usize) * elem_sz;
        let rel_off = entry.offset as usize;
        if meta_bytes + rel_off + byte_len > ext_len { return Err("Field out of extent bounds".to_string()); }
        Ok(SlabFieldView {
            name: decode_field_name(&entry.name).to_string(), dtype: entry.dtype, components: entry.components,
            count: entry.len, byte_len: byte_len as u64,
            data_ptr: unsafe { self.heap_ptr().add(ext_off + meta_bytes + rel_off) as *const u8 },
        })
    }

    pub fn stats(&self) -> SlabPoolStats {
        let hdr = self.header();
        let (mut used, mut active) = (0u64, 0u32);
        for d in self.descriptors() {
            if d.state.load(Ordering::Acquire) != DESC_STATE_FREE {
                used = used.saturating_add(d.extent_len);
                active += 1;
            }
        }
        SlabPoolStats {
            pool_bytes: hdr.pool_bytes, latest_seq: hdr.latest_seq.load(Ordering::Acquire),
            total_published: hdr.total_published.load(Ordering::Relaxed),
            total_bytes_published: hdr.total_bytes_published.load(Ordering::Relaxed),
            active_extents: active, reclaimed_leases: hdr.reclaimed_leases.load(Ordering::Relaxed),
            used_bytes: used, free_bytes: hdr.pool_bytes.saturating_sub(used),
        }
    }
}

impl Drop for ShmSlabPool {
    fn drop(&mut self) {
        if let Some(slot) = self.reader_slot {
            self.header().waiter_mask.fetch_and(!(1u32 << slot), Ordering::AcqRel);
            let lease = &self.lease_table()[slot];
            let pdesc = lease.pinned_desc.swap(SLAB_NO_DESC, Ordering::AcqRel);
            lease.pinned_seq.store(0, Ordering::Release);
            lease.lease_ms.store(0, Ordering::Release);
            lease.state.store(0, Ordering::Release);
            if (pdesc as usize) < SHM_SLAB_DESC_COUNT {
                atomic_dec_sat(&self.descriptors()[pdesc as usize].refcount);
            }
            let _ = lease.pid.compare_exchange(current_pid(), 0, Ordering::AcqRel, Ordering::Relaxed);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::thread;

    #[test]
    fn test_slab_variable_size_exact_fit_and_multireader_refcounts() {
        let name = format!("unit_slab_varsz_{}", std::process::id());
        let mut pub_pool = ShmSlabPool::create(&name, 512 * 1024).expect("create slab");
        let sub1 = ShmSlabPool::open(&name).expect("open sub1");
        let sub2 = ShmSlabPool::open(&name).expect("open sub2");
        let small = vec![0xABu8; 64];
        let huge = (0..(256 * 1024)).map(|i| (i % 251) as u8).collect::<Vec<u8>>();
        let medium = vec![0x5Cu8; 4096];

        let s1 = pub_pool.publish_bytes(1, 0.01, 0, &small).expect("pub small");
        let l1 = sub1.acquire_latest().unwrap().expect("sub1 small");
        let l2 = sub2.acquire_latest().unwrap().expect("sub2 small");
        assert_eq!((l1.seq, l1.payload_len, l1.extent_len), (s1, 64, 64));
        assert_eq!(pub_pool.count_live_readers(l1.desc_idx as usize), 2);
        assert!(sub1.verify_desc_crc(l1.desc_idx as usize).unwrap());

        let s2 = pub_pool.publish_bytes(2, 0.02, 1, &huge).expect("pub huge");
        let l_huge = sub1.acquire_seq(s2).unwrap().expect("sub1 huge");
        assert_eq!((l_huge.payload_len, l_huge.extent_len), (256 * 1024, 256 * 1024));
        assert!(sub1.verify_desc_crc(l_huge.desc_idx as usize).unwrap());

        sub1.release_lease(l1.lease_slot, l1.desc_idx).unwrap();
        sub2.release_lease(l2.lease_slot, l2.desc_idx).unwrap();
        assert_eq!(pub_pool.count_live_readers(l1.desc_idx as usize), 0);
        sub1.release_lease(l_huge.lease_slot, l_huge.desc_idx).unwrap();

        let s3 = pub_pool.publish_bytes(3, 0.03, 2, &medium).expect("pub medium");
        let l_med = sub2.acquire_latest().unwrap().expect("sub2 med");
        assert_eq!((l_med.seq, l_med.payload_len, l_med.extent_len), (s3, 4096, 4096));
        let slice = unsafe { std::slice::from_raw_parts(l_med.data_ptr, l_med.payload_len as usize) };
        assert_eq!(slice, medium.as_slice());
        sub2.release_lease(l_med.lease_slot, l_med.desc_idx).unwrap();
    }

    #[test]
    fn test_slab_multifield_zero_copy_alignment() {
        let name = format!("unit_slab_fields_{}", std::process::id());
        let mut pub_pool = ShmSlabPool::create(&name, 64 * 1024).expect("create");
        let sub = ShmSlabPool::open(&name).expect("open");
        let p = [1.5_f32, -2.0_f32, 3.25_f32, 4.0_f32];
        let u = [10.0_f64, 20.0_f64, 30.0_f64];
        let p_raw = unsafe { std::slice::from_raw_parts(p.as_ptr() as *const u8, p.len() * 4) };
        let u_raw = unsafe { std::slice::from_raw_parts(u.as_ptr() as *const u8, u.len() * 8) };
        let di = pub_pool.begin_fields(7, 0.7, 3, 128, 2).expect("begin");
        pub_pool.write_field(di, 0, "p", SHM_DTYPE_F32, 1, 4, p_raw).expect("p");
        pub_pool.write_field(di, 1, "U", SHM_DTYPE_F64, 3, 3, u_raw).expect("U");
        let seq = pub_pool.commit_fields(di).expect("commit");
        let lease = sub.acquire_latest().unwrap().expect("lease");
        assert_eq!((lease.seq, lease.num_fields), (seq, 2));
        assert!(sub.verify_desc_crc(lease.desc_idx as usize).unwrap());
        let fv_u = sub.field_view(lease.desc_idx as usize, 1).unwrap();
        assert_eq!((fv_u.name.as_str(), fv_u.dtype, fv_u.components, fv_u.count), ("U", SHM_DTYPE_F64, 3, 3));
        assert_eq!((fv_u.data_ptr as usize) % 64, 0);
        let u_out = unsafe { std::slice::from_raw_parts(fv_u.data_ptr as *const f64, 3) };
        assert_eq!(u_out, &u);
        sub.release_lease(lease.lease_slot, lease.desc_idx).unwrap();
    }

    #[test]
    fn test_slab_event_driven_wait_for_next() {
        let name = format!("unit_slab_event_{}", std::process::id());
        let mut pub_pool = ShmSlabPool::create(&name, 64 * 1024).expect("create");
        let sub = Arc::new(ShmSlabPool::open(&name).expect("open"));
        let sub_c = Arc::clone(&sub);
        let t0 = Instant::now();
        let handle = thread::spawn(move || sub_c.wait_for_next(0, 2000).unwrap());
        thread::sleep(Duration::from_millis(25));
        let seq = pub_pool.publish_bytes(10, 1.0, 0, b"agnocast-event-wakeup").unwrap();
        assert_eq!(handle.join().unwrap(), Some(seq));
        assert!(t0.elapsed().as_millis() < 500);
    }

    #[test]
    fn test_slab_instant_dead_pid_reclaim() {
        let name = format!("unit_slab_deadpid_{}", std::process::id());
        let mut pub_pool = ShmSlabPool::create(&name, 64 * 1024).expect("create");
        let payload = vec![7u8; 40 * 1024];
        let s1 = pub_pool.publish_bytes(1, 0.1, 0, &payload).expect("pub1");
        let desc_idx = pub_pool.header().latest_desc_idx.load(Ordering::Acquire);
        {
            let lease = &pub_pool.lease_table()[0];
            lease.pid.store(999_999_993u32, Ordering::Release);
            lease.pinned_desc.store(desc_idx, Ordering::Release);
            lease.pinned_seq.store(s1, Ordering::Release);
            lease.lease_ms.store(now_epoch_ms(), Ordering::Release);
        }
        let t0 = Instant::now();
        let s2 = pub_pool.publish_bytes(2, 0.2, 0, &payload).expect("reclaim & pub2");
        assert_eq!(s2, 2);
        assert!(t0.elapsed().as_millis() < 250);
        assert_eq!(pub_pool.stats().reclaimed_leases, 1);
        assert_eq!(pub_pool.lease_table()[0].pid.load(Ordering::Acquire), 0);
    }
}
