//! ffi.rs - C-ABI compatibility layer for Python ctypes, C++20, and Modern Fortran.

use crate::mesh::FoamMesh;
use crate::parser::load_poly_mesh;
use crate::shm_slab::{ShmSlabPool, SlabLeaseHandle};
use std::cell::RefCell;
use std::ffi::{c_void, CStr, CString};
use std::os::raw::c_char;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;

thread_local! {
    static LAST_ERROR: RefCell<Option<CString>> = const { RefCell::new(None) };
}

fn set_last_error(msg: impl AsRef<str>) {
    let clean = msg.as_ref().replace('\0', " ");
    LAST_ERROR.with(|slot| {
        *slot.borrow_mut() = CString::new(clean).ok();
    });
}

#[no_mangle]
pub unsafe extern "C" fn foam_last_error() -> *const c_char {
    LAST_ERROR.with(|slot| match slot.borrow().as_ref() {
        Some(c) => c.as_ptr(),
        None => std::ptr::null(),
    })
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_load(dir_path: *const c_char) -> *mut FoamMesh {
    catch_unwind(AssertUnwindSafe(|| {
        if dir_path.is_null() {
            set_last_error("foam_mesh_load received null path");
            return std::ptr::null_mut();
        }
        let c_str = match CStr::from_ptr(dir_path).to_str() {
            Ok(s) => s,
            Err(e) => {
                set_last_error(format!("Invalid UTF-8 path: {}", e));
                return std::ptr::null_mut();
            }
        };
        let path = Path::new(c_str);
        match load_poly_mesh(path) {
            Ok(mut mesh) => {
                mesh.sync_i64_indices();
                Box::into_raw(Box::new(mesh))
            }
            Err(e) => {
                set_last_error(e);
                std::ptr::null_mut()
            }
        }
    }))
    .unwrap_or_else(|_| {
        set_last_error("Panic caught in foam_mesh_load");
        std::ptr::null_mut()
    })
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_free(ptr: *mut FoamMesh) {
    let _ = catch_unwind(AssertUnwindSafe(|| {
        if !ptr.is_null() {
            drop(Box::from_raw(ptr));
        }
    }));
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_points(ptr: *const FoamMesh) -> usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).n_points() }
    }))
    .unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_cells(ptr: *const FoamMesh) -> usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).n_cells }
    }))
    .unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_faces(ptr: *const FoamMesh) -> usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).n_faces() }
    }))
    .unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_internal_faces(ptr: *const FoamMesh) -> usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).n_internal_faces() }
    }))
    .unwrap_or(0)
}

// Fixed-width 64-bit getters (AUD-034)
#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_points_u64(ptr: *const FoamMesh) -> u64 {
    foam_mesh_get_n_points(ptr) as u64
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_cells_u64(ptr: *const FoamMesh) -> u64 {
    foam_mesh_get_n_cells(ptr) as u64
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_faces_u64(ptr: *const FoamMesh) -> u64 {
    foam_mesh_get_n_faces(ptr) as u64
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_internal_faces_u64(ptr: *const FoamMesh) -> u64 {
    foam_mesh_get_n_internal_faces(ptr) as u64
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_face_nodes_u64(ptr: *const FoamMesh) -> u64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).face_nodes_i64.len() as u64 }
    }))
    .unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_n_patches_u64(ptr: *const FoamMesh) -> u64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0 } else { (*ptr).boundaries.len() as u64 }
    }))
    .unwrap_or(0)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_points_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).points.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).points.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_owner_ptr(ptr: *const FoamMesh) -> *const usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).owner.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).owner.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_neighbour_ptr(ptr: *const FoamMesh) -> *const usize {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).neighbour.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).neighbour.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_face_offsets_i64_ptr(ptr: *const FoamMesh) -> *const i64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).face_offsets_i64.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).face_offsets_i64.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_face_nodes_i64_ptr(ptr: *const FoamMesh) -> *const i64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).face_nodes_i64.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).face_nodes_i64.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_owner_i64_ptr(ptr: *const FoamMesh) -> *const i64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).owner_i64.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).owner_i64.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_neighbour_i64_ptr(ptr: *const FoamMesh) -> *const i64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).neighbour_i64.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).neighbour_i64.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_cell_centres_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).cell_centres.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).cell_centres.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_cell_volumes_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).cell_volumes.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).cell_volumes.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_face_areas_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).face_areas.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).face_areas.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_face_centres_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).face_centres.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).face_centres.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_face_magnitudes_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).face_magnitudes.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).face_magnitudes.as_ptr()
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_delta_f_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).delta_f.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).delta_f.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_k_f_ptr(ptr: *const FoamMesh) -> *const f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() || (*ptr).k_f.is_empty() {
            std::ptr::null()
        } else {
            (*ptr).k_f.as_ptr() as *const f64
        }
    }))
    .unwrap_or(std::ptr::null())
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_total_volume(ptr: *const FoamMesh) -> f64 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() { 0.0 } else { (*ptr).total_volume() }
    }))
    .unwrap_or(f64::NAN)
}

#[no_mangle]
pub unsafe extern "C" fn foam_mesh_get_patch_info(
    ptr: *const FoamMesh,
    patch_idx: u64,
    name_buf: *mut c_char,
    name_cap: u64,
    type_buf: *mut c_char,
    type_cap: u64,
    out_start_face: *mut u64,
    out_n_faces: *mut u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if ptr.is_null() {
            return -1;
        }
        let mesh = &*ptr;
        let idx = patch_idx as usize;
        if idx >= mesh.boundaries.len() {
            return -2;
        }
        let p = &mesh.boundaries[idx];
        let write_str = |src: &str, dst: *mut c_char, cap: u64| {
            if dst.is_null() || cap == 0 {
                return;
            }
            let bytes = src.as_bytes();
            let n = bytes.len().min((cap as usize).saturating_sub(1));
            std::ptr::copy_nonoverlapping(bytes.as_ptr(), dst as *mut u8, n);
            *(dst as *mut u8).add(n) = 0;
        };
        write_str(&p.name, name_buf, name_cap);
        write_str(&p.patch_type, type_buf, type_cap);
        if !out_start_face.is_null() {
            *out_start_face = p.start_face as u64;
        }
        if !out_n_faces.is_null() {
            *out_n_faces = p.n_faces as u64;
        }
        0
    }))
    .unwrap_or(-99)
}

// =============================================================================
// CFDFLD04 Variable-Size Zero-Copy SHM Slab Pool C-ABI (`foam_shm_slab_*`)
// =============================================================================

#[repr(C)]
pub struct FoamSlabLeaseInfo {
    pub seq: u64,
    pub step_id: u64,
    pub sim_time: f64,
    pub extent_offset: u64,
    pub extent_len: u64,
    pub payload_len: u64,
    pub data_ptr: *const u8,
    pub desc_idx: u32,
    pub lease_slot: u32,
    pub num_fields: u32,
    pub flags: u32,
    pub crc32c: u32,
    pub active_readers: u32,
}

#[repr(C)]
pub struct FoamSlabStats {
    pub pool_bytes: u64,
    pub latest_seq: u64,
    pub total_published: u64,
    pub total_bytes_published: u64,
    pub active_extents: u32,
    pub reclaimed_leases: u32,
    pub used_bytes: u64,
    pub free_bytes: u64,
}

#[inline]
unsafe fn write_lease_info(out: *mut FoamSlabLeaseInfo, h: SlabLeaseHandle) {
    *out = FoamSlabLeaseInfo {
        seq: h.seq, step_id: h.step_id, sim_time: h.sim_time,
        extent_offset: h.extent_offset, extent_len: h.extent_len, payload_len: h.payload_len,
        data_ptr: h.data_ptr, desc_idx: h.desc_idx, lease_slot: h.lease_slot,
        num_fields: h.num_fields as u32, flags: h.flags as u32,
        crc32c: h.crc32c, active_readers: h.active_readers,
    };
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_create(name_utf8: *const c_char, pool_bytes: u64) -> *mut c_void {
    catch_unwind(AssertUnwindSafe(|| {
        if name_utf8.is_null() { set_last_error("null name"); return std::ptr::null_mut(); }
        let Ok(name) = CStr::from_ptr(name_utf8).to_str() else { set_last_error("invalid UTF-8"); return std::ptr::null_mut(); };
        match ShmSlabPool::create(name, pool_bytes as usize) {
            Ok(p) => Box::into_raw(Box::new(p)) as *mut c_void,
            Err(e) => { set_last_error(e); std::ptr::null_mut() }
        }
    })).unwrap_or_else(|_| { set_last_error("Panic in foam_shm_slab_create"); std::ptr::null_mut() })
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_open(name_utf8: *const c_char) -> *mut c_void {
    catch_unwind(AssertUnwindSafe(|| {
        if name_utf8.is_null() { set_last_error("null name"); return std::ptr::null_mut(); }
        let Ok(name) = CStr::from_ptr(name_utf8).to_str() else { set_last_error("invalid UTF-8"); return std::ptr::null_mut(); };
        match ShmSlabPool::open(name) {
            Ok(p) => Box::into_raw(Box::new(p)) as *mut c_void,
            Err(e) => { set_last_error(e); std::ptr::null_mut() }
        }
    })).unwrap_or_else(|_| { set_last_error("Panic in foam_shm_slab_open"); std::ptr::null_mut() })
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_close(handle: *mut c_void) {
    let _ = catch_unwind(AssertUnwindSafe(|| {
        if !handle.is_null() { drop(Box::from_raw(handle as *mut ShmSlabPool)); }
    }));
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_publish_bytes(
    handle: *mut c_void, step_id: u64, sim_time: f64, flags: u32,
    data: *const u8, len: u64, out_seq: *mut u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || (len > 0 && data.is_null()) { set_last_error("null pointer"); return -1; }
        let slice = if len == 0 { &[][..] } else { std::slice::from_raw_parts(data, len as usize) };
        match (&mut *(handle as *mut ShmSlabPool)).publish_bytes(step_id, sim_time, (flags & 0xFFFF) as u16, slice) {
            Ok(seq) => { if !out_seq.is_null() { *out_seq = seq; } 0 }
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_begin_fields(
    handle: *mut c_void, step_id: u64, sim_time: f64, flags: u32,
    total_payload_bytes: u64, num_fields: u32,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { set_last_error("null handle"); return -1; }
        let pool = &mut *(handle as *mut ShmSlabPool);
        match pool.begin_fields(step_id, sim_time, (flags & 0xFFFF) as u16, total_payload_bytes as usize, num_fields as usize) {
            Ok(di) => di as i32,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_write_field(
    handle: *mut c_void, desc_idx: i32, field_idx: u32, name_utf8: *const c_char,
    dtype: u32, components: u32, count: u64, data: *const u8, byte_len: u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || name_utf8.is_null() || desc_idx < 0 || (byte_len > 0 && data.is_null()) {
            set_last_error("invalid argument");
            return -1;
        }
        let Ok(name) = CStr::from_ptr(name_utf8).to_str() else { set_last_error("invalid UTF-8"); return -1; };
        let slice = if byte_len == 0 { &[][..] } else { std::slice::from_raw_parts(data, byte_len as usize) };
        match (&mut *(handle as *mut ShmSlabPool)).write_field(desc_idx as usize, field_idx as usize, name, dtype, components, count, slice) {
            Ok(()) => 0,
            Err(e) => { set_last_error(e); -3 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_commit_fields(handle: *mut c_void, desc_idx: i32, out_seq: *mut u64) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || desc_idx < 0 { set_last_error("invalid argument"); return -1; }
        match (&mut *(handle as *mut ShmSlabPool)).commit_fields(desc_idx as usize) {
            Ok(seq) => { if !out_seq.is_null() { *out_seq = seq; } 0 }
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_wait_for_next(
    handle: *const c_void, last_seq: u64, timeout_ms: u32, out_seq: *mut u64,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { set_last_error("null handle"); return -1; }
        match (&*(handle as *const ShmSlabPool)).wait_for_next(last_seq, timeout_ms) {
            Ok(Some(seq)) => { if !out_seq.is_null() { *out_seq = seq; } 0 }
            Ok(None) => 1,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_acquire_latest(handle: *const c_void, out_info: *mut FoamSlabLeaseInfo) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || out_info.is_null() { set_last_error("null pointer"); return -1; }
        match (&*(handle as *const ShmSlabPool)).acquire_latest() {
            Ok(Some(info)) => { write_lease_info(out_info, info); 0 }
            Ok(None) => 1,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_acquire_seq(handle: *const c_void, target_seq: u64, out_info: *mut FoamSlabLeaseInfo) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || out_info.is_null() { set_last_error("null pointer"); return -1; }
        match (&*(handle as *const ShmSlabPool)).acquire_seq(target_seq) {
            Ok(Some(info)) => { write_lease_info(out_info, info); 0 }
            Ok(None) => 1,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_release_lease(handle: *const c_void, lease_slot: u32, desc_idx: u32) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { return -1; }
        match (&*(handle as *const ShmSlabPool)).release_lease(lease_slot, desc_idx) {
            Ok(()) => 0,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_verify_lease_crc(handle: *const c_void, desc_idx: u32) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { return -1; }
        match (&*(handle as *const ShmSlabPool)).verify_desc_crc(desc_idx as usize) {
            Ok(true) => 0,
            Ok(false) => -5,
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_lease_field_info(
    handle: *const c_void, desc_idx: u32, field_idx: u32,
    name_buf: *mut c_char, name_cap: u64, out_dtype: *mut u32,
    out_components: *mut u32, out_count: *mut u64, out_byte_len: *mut u64, out_ptr: *mut *const u8,
) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { return -1; }
        match (&*(handle as *const ShmSlabPool)).field_view(desc_idx as usize, field_idx as usize) {
            Ok(fv) => {
                if !name_buf.is_null() && name_cap > 0 {
                    let bytes = fv.name.as_bytes();
                    let n = bytes.len().min((name_cap as usize).saturating_sub(1));
                    std::ptr::copy_nonoverlapping(bytes.as_ptr(), name_buf as *mut u8, n);
                    *(name_buf as *mut u8).add(n) = 0;
                }
                if !out_dtype.is_null() { *out_dtype = fv.dtype; }
                if !out_components.is_null() { *out_components = fv.components; }
                if !out_count.is_null() { *out_count = fv.count; }
                if !out_byte_len.is_null() { *out_byte_len = fv.byte_len; }
                if !out_ptr.is_null() { *out_ptr = fv.data_ptr; }
                0
            }
            Err(e) => { set_last_error(e); -2 }
        }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_reclaim_dead(handle: *const c_void) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { -1 } else { (&*(handle as *const ShmSlabPool)).reclaim_dead_readers() as i32 }
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_stats(handle: *const c_void, out_stats: *mut FoamSlabStats) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() || out_stats.is_null() { return -1; }
        let s = (&*(handle as *const ShmSlabPool)).stats();
        *out_stats = FoamSlabStats {
            pool_bytes: s.pool_bytes, latest_seq: s.latest_seq,
            total_published: s.total_published, total_bytes_published: s.total_bytes_published,
            active_extents: s.active_extents, reclaimed_leases: s.reclaimed_leases,
            used_bytes: s.used_bytes, free_bytes: s.free_bytes,
        };
        0
    })).unwrap_or(-99)
}

#[no_mangle]
pub unsafe extern "C" fn foam_shm_slab_desc_refcount(handle: *const c_void, desc_idx: u32) -> i32 {
    catch_unwind(AssertUnwindSafe(|| {
        if handle.is_null() { -1 } else { (&*(handle as *const ShmSlabPool)).count_live_readers(desc_idx as usize) as i32 }
    })).unwrap_or(-99)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ffi_null_safety_with_catch_unwind() {
        unsafe {
            assert!(foam_mesh_load(std::ptr::null()).is_null());
            assert!(!foam_last_error().is_null());
            foam_mesh_free(std::ptr::null_mut());
            assert_eq!(foam_mesh_get_n_cells_u64(std::ptr::null()), 0);
            assert_eq!(foam_mesh_get_n_faces_u64(std::ptr::null()), 0);
            assert_eq!(foam_mesh_get_n_patches_u64(std::ptr::null()), 0);
            assert!(foam_mesh_get_face_offsets_i64_ptr(std::ptr::null()).is_null());
            assert_eq!(
                foam_mesh_get_patch_info(
                    std::ptr::null(),
                    0,
                    std::ptr::null_mut(),
                    0,
                    std::ptr::null_mut(),
                    0,
                    std::ptr::null_mut(),
                    std::ptr::null_mut(),
                ),
                -1
            );
        }
    }
}
