//! shm_os.rs - OS Shared-Memory Mapping (Windows CreateFileMappingW / Unix shm_open) & CRC32C.

use std::ffi::c_void;
use std::ptr::NonNull;
use std::sync::atomic::{AtomicU32, AtomicU64};

pub const SHM_MAGIC: [u8; 8] = *b"CFDFLD03";
pub const SHM_VERSION: u32 = 3;
pub const SHM_MAX_FIELDS: usize = 16;
pub const SHM_MAX_READERS: usize = 8;
pub const SHM_LEASE_TIMEOUT_MS: u64 = 5_000;
pub const SHM_DTYPE_F32: u32 = 0;
pub const SHM_DTYPE_F64: u32 = 1;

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

#[cfg(windows)]
pub mod os_shm {
    use super::*;
    use std::ptr;

    type Handle = *mut c_void;
    const PAGE_READWRITE: u32 = 0x04;
    const FILE_MAP_ALL_ACCESS: u32 = 0x000F_001F;
    const FILE_MAP_READ: u32 = 0x0004;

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
    }

    pub fn is_pid_alive(pid: u32) -> bool {
        if pid == 0 {
            return false;
        }
        if pid == current_pid() {
            return true;
        }
        const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
        const STILL_ACTIVE: u32 = 259;
        const ERROR_ACCESS_DENIED: u32 = 5;
        unsafe {
            let h = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
            if h.is_null() {
                return GetLastError() == ERROR_ACCESS_DENIED;
            }
            let mut code: u32 = 0;
            let ok = GetExitCodeProcess(h, &mut code);
            CloseHandle(h);
            ok != 0 && code == STILL_ACTIVE
        }
    }

    pub struct Mapping {
        handle: Handle,
        pub ptr: NonNull<u8>,
        #[allow(dead_code)]
        pub len: usize,
    }

    fn to_wide_local(clean_name: &str) -> Vec<u16> {
        format!("Local\\cfdfld03_{}", clean_name)
            .encode_utf16()
            .chain(std::iter::once(0))
            .collect()
    }

    pub fn create(clean_name: &str, total_bytes: usize) -> Result<Mapping, String> {
        let wide = to_wide_local(clean_name);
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

    pub fn open(clean_name: &str) -> Result<Mapping, String> {
        let wide = to_wide_local(clean_name);
        let handle = unsafe { OpenFileMappingW(FILE_MAP_READ | 0x0002, 0, wide.as_ptr()) };
        if handle.is_null() {
            return Err(format!("OpenFileMappingW failed for '{}'", clean_name));
        }
        let hdr_view = unsafe { MapViewOfFile(handle, FILE_MAP_ALL_ACCESS, 0, 0, HEADER_SIZE) };
        if hdr_view.is_null() {
            unsafe { CloseHandle(handle) };
            return Err("MapViewOfFile header failed".to_string());
        }
        let total_bytes = unsafe { (*(hdr_view as *const ShmRingHeader)).total_bytes as usize };
        unsafe { UnmapViewOfFile(hdr_view) };
        if total_bytes < HEADER_SIZE {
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
    use std::ffi::CString;
    use std::os::raw::c_char;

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
        if pid == 0 {
            return false;
        }
        if pid == current_pid() {
            return true;
        }
        unsafe {
            if kill(pid as i32, 0) == 0 {
                true
            } else {
                std::io::Error::last_os_error().raw_os_error() == Some(1)
            }
        }
    }

    pub struct Mapping {
        pub ptr: NonNull<u8>,
        pub len: usize,
        unlink_name: Option<CString>,
    }

    fn shm_cname(clean_name: &str) -> Result<CString, String> {
        CString::new(format!("/cfdfld03_{}", clean_name)).map_err(|e| e.to_string())
    }

    pub fn create(clean_name: &str, total_bytes: usize) -> Result<Mapping, String> {
        let cname = shm_cname(clean_name)?;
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

    pub fn open(clean_name: &str) -> Result<Mapping, String> {
        let cname = shm_cname(clean_name)?;
        let fd = unsafe { shm_open(cname.as_ptr(), O_RDWR, 0o600) };
        if fd < 0 {
            return Err("shm_open read failed".to_string());
        }
        let hdr_view = unsafe { mmap(std::ptr::null_mut(), HEADER_SIZE, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0) };
        if hdr_view == (-1isize) as *mut c_void || hdr_view.is_null() {
            unsafe { close(fd) };
            return Err("mmap header failed".to_string());
        }
        let total_bytes = unsafe { (*(hdr_view as *const ShmRingHeader)).total_bytes as usize };
        unsafe { munmap(hdr_view, HEADER_SIZE) };
        if total_bytes < HEADER_SIZE {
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
