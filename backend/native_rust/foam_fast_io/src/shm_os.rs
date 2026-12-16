//! shm_os.rs - OS Shared-Memory Mapping (Windows CreateFileMappingW / Unix shm_open) & CRC32C.

use std::ffi::c_void;
use std::ptr::NonNull;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};

pub const SHM_MAGIC: [u8; 8] = *b"CFDFLD03";
pub const SHM_VERSION: u32 = 3;
pub const SHM_SLAB_MAGIC: [u8; 8] = *b"CFDFLD04";
pub const SHM_SLAB_VERSION: u32 = 4;
pub const SHM_MAX_FIELDS: usize = 16;
pub const SHM_MAX_READERS: usize = 8;
pub const SHM_LEASE_TIMEOUT_MS: u64 = 5_000;
pub const SHM_DTYPE_F32: u32 = 0;
pub const SHM_DTYPE_F64: u32 = 1;
pub const SHM_DTYPE_BYTES: u32 = 2;
pub const SHM_DTYPE_I64: u32 = 3;
pub const SHM_DTYPE_I32: u32 = 4;

pub const fn align_up_64(v: usize) -> usize {
    (v + 63) & !63
}

pub const fn align_up_8(v: usize) -> usize {
    (v + 7) & !7
}

const fn make_crc32c_table() -> [u32; 256] {
    let mut table = [0u32; 256];
    let mut i = 0usize;
    while i < 256 {
        let mut crc = i as u32;
        let mut bit = 0;
        while bit < 8 {
            crc = if (crc & 1) != 0 {
                (crc >> 1) ^ 0x82F6_3B78
            } else {
                crc >> 1
            };
            bit += 1;
        }
        table[i] = crc;
        i += 1;
    }
    table
}

const CRC32C_TABLE: [u32; 256] = make_crc32c_table();

#[inline]
pub fn crc32c_update(mut crc: u32, data: &[u8]) -> u32 {
    crc = !crc;
    for &b in data {
        let idx = ((crc ^ (b as u32)) & 0xFF) as usize;
        crc = (crc >> 8) ^ CRC32C_TABLE[idx];
    }
    !crc
}

#[inline]
pub fn crc32c(data: &[u8]) -> u32 {
    crc32c_update(0, data)
}

#[repr(C, align(64))]
pub struct ShmRingHeader {
    pub magic: [u8; 8],
    pub version: u32,
    pub max_fields: u32,
    pub slot_payload_bytes: u64,
    pub slot_stride_bytes: u64,
    pub latest_slot: AtomicU64,
    pub has_published: AtomicU64,
    pub total_bytes: u64,
    pub _pad: [u8; 8],
}

#[repr(C, align(16))]
pub struct ShmReaderLease {
    pub pid: AtomicU32,
    pub slot_idx: AtomicU32,
    pub lease_ms: AtomicU64,
}

#[repr(C, align(64))]
pub struct ShmSlotHeader {
    pub seq: AtomicU64,
    pub readers: AtomicU32,
    pub num_fields: u32,
    pub step_id: u64,
    pub sim_time: f64,
    pub used_bytes: u64,
    pub crc32c: u32,
    pub _pad: u32,
    pub _pad2: [u64; 2],
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ShmFieldEntry {
    pub name: [u8; 16],
    pub dtype: u32,
    pub components: u32,
    pub offset: u64,
    pub len: u64,
    pub crc32c: u32,
    pub _pad: u32,
}

pub const HEADER_SIZE: usize = std::mem::size_of::<ShmRingHeader>();
pub const LEASE_SIZE: usize = std::mem::size_of::<ShmReaderLease>();
pub const LEASE_TABLE_SIZE: usize = SHM_MAX_READERS * LEASE_SIZE;
pub const RING_META_SIZE: usize = HEADER_SIZE + LEASE_TABLE_SIZE;
pub const SLOT_HEADER_SIZE: usize = std::mem::size_of::<ShmSlotHeader>();
pub const FIELD_ENTRY_SIZE: usize = std::mem::size_of::<ShmFieldEntry>();
pub const SLOT_META_SIZE: usize = SLOT_HEADER_SIZE + SHM_MAX_FIELDS * FIELD_ENTRY_SIZE;

const _: () = assert!(HEADER_SIZE == 64);
const _: () = assert!(LEASE_SIZE == 16);
const _: () = assert!(LEASE_TABLE_SIZE == 128);
const _: () = assert!(RING_META_SIZE == 192);
const _: () = assert!(RING_META_SIZE % 64 == 0);
const _: () = assert!(SLOT_HEADER_SIZE == 64);
const _: () = assert!(FIELD_ENTRY_SIZE == 48);
const _: () = assert!(SLOT_META_SIZE % 64 == 0);

pub const SHM_SLAB_DESC_COUNT: usize = 64;
pub const SHM_SLAB_MAX_READERS: usize = 16;
pub const SLAB_NO_DESC: u32 = u32::MAX;
pub const DESC_STATE_FREE: u32 = 0;
pub const DESC_STATE_WRITING: u32 = 1;
pub const DESC_STATE_PUBLISHED: u32 = 2;
pub const DESC_STATE_RETIRED: u32 = 3;

#[repr(C, align(64))]
pub struct ShmSlabHeader {
    pub magic: [u8; 8],
    pub version: u32,
    pub desc_count: u32,
    pub total_bytes: u64,
    pub pool_offset: u64,
    pub pool_bytes: u64,
    pub max_readers: u32,
    pub max_fields: u32,
    pub publisher_pid: AtomicU32,
    pub flags: AtomicU32,
    pub _pad0: [u8; 8],
    pub latest_seq: AtomicU64,
    pub latest_desc_idx: AtomicU32,
    pub waiter_mask: AtomicU32,
    pub write_cursor: AtomicU64,
    pub active_extents: AtomicU32,
    pub reclaimed_leases: AtomicU32,
    pub total_published: AtomicU64,
    pub total_bytes_published: AtomicU64,
    pub _pad1: [u8; 16],
}

#[repr(C, align(64))]
pub struct ShmSlabReaderLease {
    pub pid: AtomicU32,
    pub pinned_desc: AtomicU32,
    pub pinned_seq: AtomicU64,
    pub lease_ms: AtomicU64,
    pub last_seen_seq: AtomicU64,
    pub state: AtomicU32,
    pub _pad: [u8; 28],
}

#[repr(C, align(64))]
pub struct ShmSlabDescriptor {
    pub seq: AtomicU64,
    pub state: AtomicU32,
    pub refcount: AtomicU32,
    pub step_id: u64,
    pub sim_time: f64,
    pub extent_offset: u64,
    pub extent_len: u64,
    pub payload_len: u64,
    pub crc32c: u32,
    pub num_fields: u16,
    pub flags: u16,
}

pub const SLAB_HEADER_SIZE: usize = std::mem::size_of::<ShmSlabHeader>();
pub const SLAB_LEASE_SIZE: usize = std::mem::size_of::<ShmSlabReaderLease>();
pub const SLAB_DESC_SIZE: usize = std::mem::size_of::<ShmSlabDescriptor>();
pub const SLAB_LEASES_OFFSET: usize = SLAB_HEADER_SIZE;
pub const SLAB_DESCS_OFFSET: usize = SLAB_LEASES_OFFSET + SHM_SLAB_MAX_READERS * SLAB_LEASE_SIZE;
pub const SLAB_HEAP_OFFSET: usize = SLAB_DESCS_OFFSET + SHM_SLAB_DESC_COUNT * SLAB_DESC_SIZE;
pub const SLAB_TOTAL_BYTES_OFFSET: usize = 16;

const _: () = assert!(SLAB_HEADER_SIZE == 128 && SLAB_LEASE_SIZE == 64 && SLAB_DESC_SIZE == 64);
const _: () = assert!(SLAB_LEASES_OFFSET % 64 == 0 && SLAB_DESCS_OFFSET % 64 == 0 && SLAB_HEAP_OFFSET % 64 == 0);

pub fn dtype_elem_size(dtype: u32) -> Option<usize> {
    match dtype {
        SHM_DTYPE_F32 | SHM_DTYPE_I32 => Some(4),
        SHM_DTYPE_F64 | SHM_DTYPE_I64 => Some(8),
        SHM_DTYPE_BYTES => Some(1),
        _ => None,
    }
}

pub fn encode_field_name(name: &str) -> [u8; 16] {
    let mut buf = [0u8; 16];
    let bytes = name.as_bytes();
    let n = bytes.len().min(15);
    buf[..n].copy_from_slice(&bytes[..n]);
    buf
}

pub fn decode_field_name(buf: &[u8; 16]) -> &str {
    let end = buf.iter().position(|&b| b == 0).unwrap_or(16);
    std::str::from_utf8(&buf[..end]).unwrap_or("")
}

pub fn now_epoch_ms() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_millis() as u64)
        .unwrap_or(0)
}

pub fn current_pid() -> u32 {
    std::process::id()
}

pub fn sanitize_shm_name(name: &str) -> Result<String, String> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return Err("Shared memory name must not be empty".to_string());
    }
    Ok(trimmed
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' || c == '.' {
                c
            } else {
                '_'
            }
        })
        .collect())
}

/// Atomically reclaim a PID lease slot immediately if the owning OS process has exited.
/// Returns `Some(dead_pid)` if this call cleared the dead PID back to `0`.
pub fn reclaim_if_dead_pid(pid_slot: &AtomicU32) -> Option<u32> {
    let pid = pid_slot.load(Ordering::Acquire);
    if pid == 0 || pid == u32::MAX {
        return None;
    }
    if !os_shm::is_pid_alive(pid)
        && pid_slot
            .compare_exchange(pid, 0, Ordering::AcqRel, Ordering::Acquire)
            .is_ok()
    {
        return Some(pid);
    }
    None
}

#[cfg(windows)]
pub mod os_shm {
    use super::*;
    use std::ptr;

    type Handle = *mut c_void;
    const PAGE_READWRITE: u32 = 0x04;
    const FILE_MAP_ALL_ACCESS: u32 = 0x000F_001F;
    const FILE_MAP_READ: u32 = 0x0004;
    const SYNCHRONIZE: u32 = 0x0010_0000;
    const EVENT_MODIFY_STATE: u32 = 0x0002;
    const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
    const STILL_ACTIVE: u32 = 259;
    const ERROR_ACCESS_DENIED: u32 = 5;
    const WAIT_OBJECT_0: u32 = 0x0000_0000;
    const WAIT_TIMEOUT: u32 = 0x0000_0102;

    #[link(name = "kernel32")]
    extern "system" {
        fn CreateFileMappingW(
            file: isize,
            attrs: *const c_void,
            protect: u32,
            max_high: u32,
            max_low: u32,
            name: *const u16,
        ) -> Handle;
        fn OpenFileMappingW(
            desired_access: u32,
            inherit_handle: i32,
            name: *const u16,
        ) -> Handle;
        fn MapViewOfFile(
            mapping: Handle,
            desired_access: u32,
            offset_high: u32,
            offset_low: u32,
            bytes_to_map: usize,
        ) -> *mut c_void;
        fn UnmapViewOfFile(base_addr: *const c_void) -> i32;
        fn CloseHandle(obj: Handle) -> i32;
        fn OpenProcess(desired_access: u32, inherit_handle: i32, process_id: u32) -> Handle;
        fn GetExitCodeProcess(process: Handle, exit_code: *mut u32) -> i32;
        fn GetLastError() -> u32;
        fn CreateEventW(
            attrs: *const c_void,
            manual_reset: i32,
            initial_state: i32,
            name: *const u16,
        ) -> Handle;
        fn OpenEventW(desired_access: u32, inherit_handle: i32, name: *const u16) -> Handle;
        fn SetEvent(event: Handle) -> i32;
        fn ResetEvent(event: Handle) -> i32;
        fn WaitForSingleObject(handle: Handle, milliseconds: u32) -> u32;
    }

    pub fn is_pid_alive(pid: u32) -> bool {
        if pid == 0 || pid == u32::MAX {
            return false;
        }
        if pid == current_pid() {
            return true;
        }
        unsafe {
            let h = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION | SYNCHRONIZE, 0, pid);
            if !h.is_null() {
                let wait_rc = WaitForSingleObject(h, 0);
                if wait_rc == WAIT_OBJECT_0 {
                    CloseHandle(h);
                    return false;
                }
                let mut code: u32 = 0;
                let ok = GetExitCodeProcess(h, &mut code);
                CloseHandle(h);
                return wait_rc == WAIT_TIMEOUT && ok != 0 && code == STILL_ACTIVE;
            }
            if GetLastError() == ERROR_ACCESS_DENIED {
                let h_ro = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
                if h_ro.is_null() {
                    return GetLastError() == ERROR_ACCESS_DENIED;
                }
                let mut code: u32 = 0;
                let ok = GetExitCodeProcess(h_ro, &mut code);
                CloseHandle(h_ro);
                return ok != 0 && code == STILL_ACTIVE;
            }
            false
        }
    }

    pub struct OsEvent {
        handle: Handle,
    }

    unsafe impl Send for OsEvent {}
    unsafe impl Sync for OsEvent {}

    fn to_wide_event(event_name: &str) -> Vec<u16> {
        format!("Local\\{}", event_name)
            .encode_utf16()
            .chain(std::iter::once(0))
            .collect()
    }

    impl OsEvent {
        pub fn create(event_name: &str) -> Result<Self, String> {
            let wide = to_wide_event(event_name);
            let h = unsafe { CreateEventW(ptr::null(), 0, 0, wide.as_ptr()) };
            if h.is_null() {
                return Err(format!("CreateEventW failed for '{}'", event_name));
            }
            Ok(Self { handle: h })
        }

        pub fn open(event_name: &str) -> Result<Self, String> {
            let wide = to_wide_event(event_name);
            let h = unsafe { OpenEventW(EVENT_MODIFY_STATE | SYNCHRONIZE, 0, wide.as_ptr()) };
            if !h.is_null() {
                return Ok(Self { handle: h });
            }
            Self::create(event_name)
        }

        #[inline]
        pub fn notify(&self) -> bool {
            unsafe { SetEvent(self.handle) != 0 }
        }

        #[inline]
        pub fn reset(&self) -> bool {
            unsafe { ResetEvent(self.handle) != 0 }
        }

        #[inline]
        pub fn wait_timeout_ms(&self, timeout_ms: u32) -> bool {
            unsafe { WaitForSingleObject(self.handle, timeout_ms) == WAIT_OBJECT_0 }
        }
    }

    impl Drop for OsEvent {
        fn drop(&mut self) {
            unsafe {
                CloseHandle(self.handle);
            }
        }
    }

    pub struct Mapping {
        handle: Handle,
        pub ptr: NonNull<u8>,
        #[allow(dead_code)]
        pub len: usize,
    }

    unsafe impl Send for Mapping {}
    unsafe impl Sync for Mapping {}

    fn to_wide_prefixed(prefix: &str, clean_name: &str) -> Vec<u16> {
        format!("Local\\{}{}", prefix, clean_name)
            .encode_utf16()
            .chain(std::iter::once(0))
            .collect()
    }

    pub fn create_prefixed(
        prefix: &str,
        clean_name: &str,
        total_bytes: usize,
    ) -> Result<Mapping, String> {
        let wide = to_wide_prefixed(prefix, clean_name);
        let max_high = ((total_bytes as u64) >> 32) as u32;
        let max_low = (total_bytes as u64 & 0xFFFF_FFFF) as u32;
        let handle = unsafe {
            CreateFileMappingW(-1isize, ptr::null(), PAGE_READWRITE, max_high, max_low, wide.as_ptr())
        };
        if handle.is_null() {
            return Err("CreateFileMappingW failed".to_string());
        }
        let view = unsafe { MapViewOfFile(handle, FILE_MAP_ALL_ACCESS, 0, 0, total_bytes) };
        match NonNull::new(view as *mut u8) {
            Some(ptr) => Ok(Mapping { handle, ptr, len: total_bytes }),
            None => {
                unsafe { CloseHandle(handle) };
                Err("MapViewOfFile failed in create".to_string())
            }
        }
    }

    pub fn open_prefixed(
        prefix: &str,
        clean_name: &str,
        total_bytes_offset: usize,
        min_header_size: usize,
    ) -> Result<Mapping, String> {
        let wide = to_wide_prefixed(prefix, clean_name);
        let handle = unsafe { OpenFileMappingW(FILE_MAP_READ | 0x0002, 0, wide.as_ptr()) };
        if handle.is_null() {
            return Err(format!("OpenFileMappingW failed for '{}'", clean_name));
        }
        let probe_len = min_header_size.max(total_bytes_offset + std::mem::size_of::<u64>());
        let hdr_view = unsafe { MapViewOfFile(handle, FILE_MAP_ALL_ACCESS, 0, 0, probe_len) };
        if hdr_view.is_null() {
            unsafe { CloseHandle(handle) };
            return Err("MapViewOfFile header failed".to_string());
        }
        let total_bytes = unsafe {
            *((hdr_view as *const u8).add(total_bytes_offset) as *const u64) as usize
        };
        unsafe { UnmapViewOfFile(hdr_view) };
        if total_bytes < min_header_size {
            unsafe { CloseHandle(handle) };
            return Err("Invalid shared memory total_bytes".to_string());
        }
        let view = unsafe { MapViewOfFile(handle, FILE_MAP_ALL_ACCESS, 0, 0, total_bytes) };
        match NonNull::new(view as *mut u8) {
            Some(ptr) => Ok(Mapping { handle, ptr, len: total_bytes }),
            None => {
                unsafe { CloseHandle(handle) };
                Err("MapViewOfFile full failed".to_string())
            }
        }
    }

    pub fn create(clean_name: &str, total_bytes: usize) -> Result<Mapping, String> {
        create_prefixed("cfdfld03_", clean_name, total_bytes)
    }

    pub fn open(clean_name: &str) -> Result<Mapping, String> {
        open_prefixed("cfdfld03_", clean_name, 48, HEADER_SIZE)
    }

    impl Drop for Mapping {
        fn drop(&mut self) {
            unsafe {
                UnmapViewOfFile(self.ptr.as_ptr() as *const c_void);
                CloseHandle(self.handle);
            }
        }
    }
}

#[cfg(unix)]
pub mod os_shm {
    use super::*;
    use std::collections::HashMap;
    use std::ffi::CString;
    use std::os::raw::c_char;
    use std::sync::{Arc, Condvar, Mutex, OnceLock};
    use std::time::Duration;

    const O_CREAT: i32 = 0o100;
    const O_RDWR: i32 = 0o2;
    const PROT_READ: i32 = 0x1;
    const PROT_WRITE: i32 = 0x2;
    const MAP_SHARED: i32 = 0x01;

    extern "C" {
        fn shm_open(name: *const c_char, oflag: i32, mode: u32) -> i32;
        fn shm_unlink(name: *const c_char) -> i32;
        fn ftruncate(fd: i32, length: i64) -> i32;
        fn mmap(addr: *mut c_void, len: usize, prot: i32, flags: i32, fd: i32, off: i64) -> *mut c_void;
        fn munmap(addr: *mut c_void, len: usize) -> i32;
        fn close(fd: i32) -> i32;
        fn kill(pid: i32, sig: i32) -> i32;
    }

    pub fn is_pid_alive(pid: u32) -> bool {
        if pid == 0 || pid == u32::MAX {
            return false;
        }
        if pid == current_pid() {
            return true;
        }
        unsafe {
            if kill(pid as i32, 0) == 0 {
                // On Linux, also treat zombie ('Z') / dead ('X') processes as exited immediately.
                #[cfg(target_os = "linux")]
                if let Ok(stat) = std::fs::read_to_string(format!("/proc/{}/stat", pid)) {
                    if let Some(rparen) = stat.rfind(')') {
                        if let Some(state_ch) = stat[rparen + 1..].trim_start().chars().next() {
                            if state_ch == 'Z' || state_ch == 'X' || state_ch == 'x' {
                                return false;
                            }
                        }
                    }
                }
                true
            } else {
                std::io::Error::last_os_error().raw_os_error() == Some(1)
            }
        }
    }

    type EventState = Arc<(Mutex<bool>, Condvar)>;

    fn event_registry() -> &'static Mutex<HashMap<String, EventState>> {
        static REG: OnceLock<Mutex<HashMap<String, EventState>>> = OnceLock::new();
        REG.get_or_init(|| Mutex::new(HashMap::new()))
    }

    pub struct OsEvent {
        state: EventState,
    }

    impl OsEvent {
        pub fn create(event_name: &str) -> Result<Self, String> {
            let mut map = event_registry().lock().map_err(|_| "event registry poisoned".to_string())?;
            let state = map
                .entry(event_name.to_string())
                .or_insert_with(|| Arc::new((Mutex::new(false), Condvar::new())))
                .clone();
            Ok(Self { state })
        }

        pub fn open(event_name: &str) -> Result<Self, String> {
            Self::create(event_name)
        }

        pub fn notify(&self) -> bool {
            if let Ok(mut signaled) = self.state.0.lock() {
                *signaled = true;
                self.state.1.notify_all();
                true
            } else {
                false
            }
        }

        pub fn reset(&self) -> bool {
            if let Ok(mut signaled) = self.state.0.lock() {
                *signaled = false;
                true
            } else {
                false
            }
        }

        pub fn wait_timeout_ms(&self, timeout_ms: u32) -> bool {
            let Ok(mut signaled) = self.state.0.lock() else {
                return false;
            };
            if *signaled {
                *signaled = false;
                return true;
            }
            if timeout_ms == 0 {
                return false;
            }
            let dur = Duration::from_millis(timeout_ms as u64);
            match self.state.1.wait_timeout_while(signaled, dur, |s| !*s) {
                Ok((mut guard, _)) => {
                    if *guard {
                        *guard = false;
                        true
                    } else {
                        false
                    }
                }
                Err(_) => false,
            }
        }
    }

    pub struct Mapping {
        pub ptr: NonNull<u8>,
        pub len: usize,
        unlink_name: Option<CString>,
    }

    unsafe impl Send for Mapping {}
    unsafe impl Sync for Mapping {}

    fn shm_cname(prefix: &str, clean_name: &str) -> Result<CString, String> {
        CString::new(format!("/{}{}", prefix, clean_name)).map_err(|e| e.to_string())
    }

    pub fn create_prefixed(
        prefix: &str,
        clean_name: &str,
        total_bytes: usize,
    ) -> Result<Mapping, String> {
        let cname = shm_cname(prefix, clean_name)?;
        let fd = unsafe { shm_open(cname.as_ptr(), O_CREAT | O_RDWR, 0o600) };
        if fd < 0 {
            return Err("shm_open create failed".to_string());
        }
        if unsafe { ftruncate(fd, total_bytes as i64) } != 0 {
            unsafe { close(fd) };
            return Err("ftruncate failed".to_string());
        }
        let view = unsafe { mmap(std::ptr::null_mut(), total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0) };
        unsafe { close(fd) };
        if view == (-1isize) as *mut c_void || view.is_null() {
            return Err("mmap failed".to_string());
        }
        Ok(Mapping { ptr: unsafe { NonNull::new_unchecked(view as *mut u8) }, len: total_bytes, unlink_name: Some(cname) })
    }

    pub fn open_prefixed(
        prefix: &str,
        clean_name: &str,
        total_bytes_offset: usize,
        min_header_size: usize,
    ) -> Result<Mapping, String> {
        let cname = shm_cname(prefix, clean_name)?;
        let fd = unsafe { shm_open(cname.as_ptr(), O_RDWR, 0o600) };
        if fd < 0 {
            return Err("shm_open read failed".to_string());
        }
        let probe_len = min_header_size.max(total_bytes_offset + std::mem::size_of::<u64>());
        let hdr_view = unsafe { mmap(std::ptr::null_mut(), probe_len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0) };
        if hdr_view == (-1isize) as *mut c_void || hdr_view.is_null() {
            unsafe { close(fd) };
            return Err("mmap header failed".to_string());
        }
        let total_bytes = unsafe {
            *((hdr_view as *const u8).add(total_bytes_offset) as *const u64) as usize
        };
        unsafe { munmap(hdr_view, probe_len) };
        if total_bytes < min_header_size {
            unsafe { close(fd) };
            return Err("Invalid shared memory size".to_string());
        }
        let view = unsafe { mmap(std::ptr::null_mut(), total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0) };
        unsafe { close(fd) };
        if view == (-1isize) as *mut c_void || view.is_null() {
            return Err("mmap full failed".to_string());
        }
        Ok(Mapping { ptr: unsafe { NonNull::new_unchecked(view as *mut u8) }, len: total_bytes, unlink_name: None })
    }

    pub fn create(clean_name: &str, total_bytes: usize) -> Result<Mapping, String> {
        create_prefixed("cfdfld03_", clean_name, total_bytes)
    }

    pub fn open(clean_name: &str) -> Result<Mapping, String> {
        open_prefixed("cfdfld03_", clean_name, 48, HEADER_SIZE)
    }

    impl Drop for Mapping {
        fn drop(&mut self) {
            unsafe {
                munmap(self.ptr.as_ptr() as *mut c_void, self.len);
                if let Some(ref c) = self.unlink_name {
                    shm_unlink(c.as_ptr());
                }
            }
        }
    }
}
