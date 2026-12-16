//! solver_ffi.rs - Safe `libloading` C-ABI bindings to `cfd_solver_native` + pure-Rust fallback.

use libloading::Library;
use serde::Serialize;
use std::ffi::CStr;
use std::os::raw::c_char;
use std::path::{Path, PathBuf};
use std::time::Instant;

pub const CFD_SOLVER_OK: i32 = 0;
pub const SOLVER_MODE_SIMPLE: i32 = 0;
pub const LINEAR_AMG_IR_FGMRES: i32 = 0;
pub const PRECOND_AUTO: i32 = 0;
pub const BC_WALL_NOSLIP: i32 = 0;
pub const BC_SYMMETRY: i32 = 3;
pub const BC_EMPTY: i32 = 4;
pub const BC_MOVING_WALL: i32 = 5;
pub const TBC_ZERO_GRADIENT: i32 = 0;

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct SolverConfigC {
    pub coupling_mode: i32,
    pub max_iters: i32,
    pub piso_correctors: i32,
    pub nonorth_correctors: i32,
    pub enable_energy: i32,
    pub use_wls_grad: i32,
    pub linear_solver: i32,
    pub enable_nonorth_corr: i32,
    pub dt: f64,
    pub alpha_u: f64,
    pub alpha_p: f64,
    pub alpha_t: f64,
    pub rho: f64,
    pub mu: f64,
    pub cp: f64,
    pub kappa: f64,
    pub tol_rel: f64,
    pub linear_tol: f64,
    pub anderson_m: i32,
    pub gcro_dr_k: i32,
    pub preconditioner_mode: i32,
    pub enable_mrf: i32,
    pub mrf_omega: [f64; 3],
    pub mrf_origin: [f64; 3],
    pub pseudo_cfl: f64,
    pub beta_thermal: f64,
    pub gravity: [f64; 3],
    pub t_ref: f64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct SolverPatchBcC {
    pub start_face: i64,
    pub num_faces: i64,
    pub bc_type: i32,
    pub t_bc_type: i32,
    pub u_val: [f64; 3],
    pub p_val: f64,
    pub t_val: f64,
    pub q_val: f64,
    pub region_id: i32,
    pub patch_id: i32,
    pub name: [u8; 32],
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Default)]
pub struct SolverReportC {
    pub status: i32,
    pub iterations: i32,
    pub converged: i32,
    pub pressure_solves: i32,
    pub n_seg0_fast: i64,
    pub n_seg1_corr: i64,
    pub n_seg2_halo_fast: i64,
    pub n_seg3_halo_corr: i64,
    pub residual_u: f64,
    pub residual_p: f64,
    pub residual_t: f64,
    pub max_continuity_err: f64,
    pub elapsed_ms: f64,
    pub mass_imbalance: f64,
    pub linear_iters_total: i32,
    pub aa_steps_accepted: i32,
    pub final_cfl: f64,
}

type FnAbiLayoutJson = unsafe extern "C" fn() -> *const c_char;
type FnLastError = unsafe extern "C" fn() -> *const c_char;
type FnRunFlow = unsafe extern "C" fn(
    i64,
    i64,
    *const i64,
    *const i64,
    *const f64,
    *const f64,
    *const f64,
    *const f64,
    *const f64,
    *const i32,
    i32,
    *const SolverPatchBcC,
    *const SolverConfigC,
    *mut f64,
    *mut f64,
    *mut f64,
    *mut f64,
    *mut SolverReportC,
) -> i32;

pub struct NativeSolverLib {
    _lib: Library,
    fn_abi_layout_json: FnAbiLayoutJson,
    fn_last_error: FnLastError,
    fn_run_flow: FnRunFlow,
    abi_json: String,
    lib_path: PathBuf,
}

unsafe impl Send for NativeSolverLib {}
unsafe impl Sync for NativeSolverLib {}

impl NativeSolverLib {
    pub fn load(path: &Path) -> Result<Self, String> {
        let lib = unsafe { Library::new(path) }
            .map_err(|e| format!("Failed to load native solver '{}': {e}", path.display()))?;
        let fn_abi_layout_json: FnAbiLayoutJson = unsafe {
            *lib.get::<FnAbiLayoutJson>(b"cfd_solver_abi_layout_json\0")
                .map_err(|e| format!("Missing symbol cfd_solver_abi_layout_json: {e}"))?
        };
        let fn_last_error: FnLastError = unsafe {
            *lib.get::<FnLastError>(b"cfd_solver_last_error\0")
                .map_err(|e| format!("Missing symbol cfd_solver_last_error: {e}"))?
        };
        let fn_run_flow: FnRunFlow = unsafe {
            *lib.get::<FnRunFlow>(b"cfd_solver_run_flow\0")
                .map_err(|e| format!("Missing symbol cfd_solver_run_flow: {e}"))?
        };
        let abi_ptr = unsafe { fn_abi_layout_json() };
        if abi_ptr.is_null() {
            return Err("cfd_solver_abi_layout_json() returned null".to_string());
        }
        let abi_json = unsafe { CStr::from_ptr(abi_ptr) }
            .to_string_lossy()
            .into_owned();
        if abi_json.is_empty()
            || !abi_json.contains("SolverConfigC")
            || !abi_json.contains("SolverReportC")
        {
            return Err(format!("Unexpected native solver ABI JSON: {abi_json}"));
        }
        Ok(Self {
            _lib: lib,
            fn_abi_layout_json,
            fn_last_error,
            fn_run_flow,
            abi_json,
            lib_path: path.to_path_buf(),
        })
    }

    pub fn discover_default() -> Option<PathBuf> {
        if let Ok(env_path) = std::env::var("CFD_SOLVER_NATIVE_LIB") {
            let p = PathBuf::from(env_path);
            if p.is_file() {
                return Some(p);
            }
        }
        let candidates = [
            "backend/solver/native/build/Release/cfd_solver_native.dll",
            "backend/solver/native/build/libcfd_solver_native.so",
            "cfd_solver_native.dll",
            "libcfd_solver_native.so",
        ];
        for rel in candidates {
            let p = PathBuf::from(rel);
            if p.is_file() {
                return Some(p);
            }
        }
        None
    }

    pub fn abi_json(&self) -> &str {
        &self.abi_json
    }

    pub fn path(&self) -> &Path {
        &self.lib_path
    }

    pub fn last_error(&self) -> String {
        let ptr = unsafe { (self.fn_last_error)() };
        if ptr.is_null() {
            return String::new();
        }
        unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
    }

    pub fn refresh_abi_json(&self) -> String {
        let ptr = unsafe { (self.fn_abi_layout_json)() };
        if ptr.is_null() {
            return self.abi_json.clone();
        }
        unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct CavitySolveResult {
    pub engine: String,
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub n_cells: usize,
    pub iterations: i32,
    pub converged: bool,
    pub residual_u: f64,
    pub residual_p: f64,
    pub elapsed_ms: f64,
    pub u_mag_max: f64,
    #[serde(skip_serializing)]
    pub u_mag_f32: Vec<f32>,
    #[serde(skip_serializing)]
    pub p_f32: Vec<f32>,
}

fn encode_patch_name(name: &str) -> [u8; 32] {
    let mut buf = [0u8; 32];
    let bytes = name.as_bytes();
    let n = bytes.len().min(31);
    buf[..n].copy_from_slice(&bytes[..n]);
    buf
}

fn make_patch(start: i64, num: i64, bc_type: i32, u_val: [f64; 3], id: i32, name: &str) -> SolverPatchBcC {
    SolverPatchBcC {
        start_face: start,
        num_faces: num,
        bc_type,
        t_bc_type: TBC_ZERO_GRADIENT,
        u_val,
        p_val: 0.0,
        t_val: 300.0,
        q_val: 0.0,
        region_id: 0,
        patch_id: id,
        name: encode_patch_name(name),
    }
}

pub fn run_cavity_native(
    lib: &NativeSolverLib,
    nx: usize,
    ny: usize,
    nz: usize,
    lid_u: f64,
    mu: f64,
    max_iters: i32,
) -> Result<CavitySolveResult, String> {
    let (nx, ny, nz) = (nx.max(2), ny.max(2), nz.max(1));
    let n_cells = nx * ny * nz;
    let (lx, ly, lz) = (0.1_f64, 0.1_f64, 0.01_f64);
    let (dx, dy, dz) = (lx / nx as f64, ly / ny as f64, lz / nz as f64);
    let vol = dx * dy * dz;
    let cid = |ix: usize, iy: usize, iz: usize| -> i64 { ((iz * ny + iy) * nx + ix) as i64 };

    let mut cell_centres = Vec::with_capacity(n_cells * 3);
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                cell_centres.extend_from_slice(&[(ix as f64 + 0.5) * dx, (iy as f64 + 0.5) * dy, (iz as f64 + 0.5) * dz]);
            }
        }
    }
    let cell_volumes = vec![vol; n_cells];
    let (mut owner, mut neighbour, mut face_centres, mut face_areas) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut n_faces: i64 = 0;
    {
        let mut push_face = |own: i64, nei: i64, c: [f64; 3], a: [f64; 3]| {
            owner.push(own);
            neighbour.push(nei);
            face_centres.extend_from_slice(&c);
            face_areas.extend_from_slice(&a);
            n_faces += 1;
        };

        for iz in 0..nz {
            for iy in 0..ny {
                for ix in 0..(nx - 1) {
                    push_face(cid(ix, iy, iz), cid(ix + 1, iy, iz), [(ix + 1) as f64 * dx, (iy as f64 + 0.5) * dy, (iz as f64 + 0.5) * dz], [dy * dz, 0.0, 0.0]);
                }
            }
        }
        for iz in 0..nz {
            for iy in 0..(ny - 1) {
                for ix in 0..nx {
                    push_face(cid(ix, iy, iz), cid(ix, iy + 1, iz), [(ix as f64 + 0.5) * dx, (iy + 1) as f64 * dy, (iz as f64 + 0.5) * dz], [0.0, dx * dz, 0.0]);
                }
            }
        }
        for iz in 0..(nz - 1) {
            for iy in 0..ny {
                for ix in 0..nx {
                    push_face(cid(ix, iy, iz), cid(ix, iy, iz + 1), [(ix as f64 + 0.5) * dx, (iy as f64 + 0.5) * dy, (iz + 1) as f64 * dz], [0.0, 0.0, dx * dy]);
                }
            }
        }
    }

    let mov_start = n_faces;
    for iz in 0..nz {
        for ix in 0..nx {
            owner.push(cid(ix, ny - 1, iz));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[(ix as f64 + 0.5) * dx, ly, (iz as f64 + 0.5) * dz]);
            face_areas.extend_from_slice(&[0.0, dx * dz, 0.0]);
            n_faces += 1;
        }
    }
    let mov_n = n_faces - mov_start;

    let fix_start = n_faces;
    for iz in 0..nz {
        for ix in 0..nx {
            owner.push(cid(ix, 0, iz));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[(ix as f64 + 0.5) * dx, 0.0, (iz as f64 + 0.5) * dz]);
            face_areas.extend_from_slice(&[0.0, -dx * dz, 0.0]);
            n_faces += 1;
        }
        for iy in 0..ny {
            owner.push(cid(0, iy, iz));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[0.0, (iy as f64 + 0.5) * dy, (iz as f64 + 0.5) * dz]);
            face_areas.extend_from_slice(&[-dy * dz, 0.0, 0.0]);
            n_faces += 1;
            owner.push(cid(nx - 1, iy, iz));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[lx, (iy as f64 + 0.5) * dy, (iz as f64 + 0.5) * dz]);
            face_areas.extend_from_slice(&[dy * dz, 0.0, 0.0]);
            n_faces += 1;
        }
    }
    let fix_n = n_faces - fix_start;

    let fb_start = n_faces;
    for iy in 0..ny {
        for ix in 0..nx {
            owner.push(cid(ix, iy, 0));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[(ix as f64 + 0.5) * dx, (iy as f64 + 0.5) * dy, 0.0]);
            face_areas.extend_from_slice(&[0.0, 0.0, -dx * dy]);
            n_faces += 1;
            owner.push(cid(ix, iy, nz - 1));
            neighbour.push(-1);
            face_centres.extend_from_slice(&[(ix as f64 + 0.5) * dx, (iy as f64 + 0.5) * dy, lz]);
            face_areas.extend_from_slice(&[0.0, 0.0, dx * dy]);
            n_faces += 1;
        }
    }
    let fb_n = n_faces - fb_start;

    let patches = [
        make_patch(mov_start, mov_n, BC_MOVING_WALL, [lid_u, 0.0, 0.0], 0, "movingWall"),
        make_patch(fix_start, fix_n, BC_WALL_NOSLIP, [0.0, 0.0, 0.0], 1, "fixedWalls"),
        make_patch(fb_start, fb_n, if nz == 1 { BC_EMPTY } else { BC_SYMMETRY }, [0.0, 0.0, 0.0], 2, "frontAndBack"),
    ];
    let cfg = SolverConfigC {
        coupling_mode: SOLVER_MODE_SIMPLE, max_iters: max_iters.max(1), piso_correctors: 2,
        nonorth_correctors: 0, enable_energy: 0, use_wls_grad: 1, linear_solver: LINEAR_AMG_IR_FGMRES,
        enable_nonorth_corr: 0, dt: 0.0, alpha_u: 0.7, alpha_p: 0.3, alpha_t: 0.8, rho: 1.0,
        mu: mu.max(1e-6), cp: 1005.0, kappa: 0.025, tol_rel: 1e-5, linear_tol: 1e-6,
        anderson_m: 0, gcro_dr_k: 0, preconditioner_mode: PRECOND_AUTO, enable_mrf: 0,
        mrf_omega: [0.0; 3], mrf_origin: [0.0; 3], pseudo_cfl: 0.0, beta_thermal: 0.0,
        gravity: [0.0; 3], t_ref: 300.0,
    };

    let n_faces = owner.len();
    let (cell_kappa, cell_region) = (vec![0.025_f64; n_cells], vec![0_i32; n_cells]);
    let (mut u_io, mut p_io, mut t_io, mut face_mass) = (vec![0.0; n_cells * 3], vec![0.0; n_cells], vec![300.0; n_cells], vec![0.0; n_faces]);
    let mut report = SolverReportC::default();
    let t0 = Instant::now();
    let rc = unsafe {
        (lib.fn_run_flow)(
            n_cells as i64, n_faces as i64, owner.as_ptr(), neighbour.as_ptr(),
            cell_centres.as_ptr(), cell_volumes.as_ptr(), face_centres.as_ptr(), face_areas.as_ptr(),
            cell_kappa.as_ptr(), cell_region.as_ptr(), patches.len() as i32, patches.as_ptr(), &cfg,
            u_io.as_mut_ptr(), p_io.as_mut_ptr(), t_io.as_mut_ptr(), face_mass.as_mut_ptr(), &mut report,
        )
    };
    if rc != CFD_SOLVER_OK {
        return Err(format!("cfd_solver_run_flow failed (code {rc}): {}", lib.last_error()));
    }
    let mut u_mag_max = 0.0_f64;
    let u_mag_f32: Vec<f32> = (0..n_cells).map(|i| {
        let m = (u_io[3 * i].powi(2) + u_io[3 * i + 1].powi(2) + u_io[3 * i + 2].powi(2)).sqrt();
        if m > u_mag_max { u_mag_max = m; }
        m as f32
    }).collect();
    let p_f32: Vec<f32> = p_io.iter().map(|&v| v as f32).collect();
    let elapsed_ms = if report.elapsed_ms > 0.0 { report.elapsed_ms } else { t0.elapsed().as_secs_f64() * 1000.0 };

    Ok(CavitySolveResult {
        engine: "cfd_solver_native_cpp20".to_string(),
        nx, ny, nz, n_cells,
        iterations: report.iterations,
        converged: report.converged != 0,
        residual_u: report.residual_u,
        residual_p: report.residual_p,
        elapsed_ms,
        u_mag_max,
        u_mag_f32,
        p_f32,
    })
}

pub fn run_cavity_rust_fallback(
    nx: usize,
    ny: usize,
    nz: usize,
    lid_u: f64,
    mu: f64,
    max_iters: i32,
) -> CavitySolveResult {
    let t0 = Instant::now();
    let (nx, ny, nz) = (nx.max(2), ny.max(2), nz.max(1));
    let n2 = nx * ny;
    let (dx, dy) = (0.1_f64 / nx as f64, 0.1_f64 / ny as f64);
    let nu = mu.max(1e-5);
    let (mut u, mut v, mut p) = (vec![0.0_f64; n2], vec![0.0_f64; n2], vec![0.0_f64; n2]);
    let iters_lim = max_iters.clamp(1, 400);
    let (mut residual_u, mut residual_p, mut iters_done) = (1.0_f64, 1.0_f64, 0);

    for it in 1..=iters_lim {
        iters_done = it;
        let (mut du_acc, mut dp_acc) = (0.0_f64, 0.0_f64);
        for iy in 0..ny {
            for ix in 0..nx {
                let idx = iy * nx + ix;
                let u_w = if ix == 0 { 0.0 } else { u[idx - 1] };
                let u_e = if ix + 1 == nx { 0.0 } else { u[idx + 1] };
                let u_s = if iy == 0 { 0.0 } else { u[idx - nx] };
                let u_n = if iy + 1 == ny { 2.0 * lid_u - u[idx] } else { u[idx + nx] };
                let v_w = if ix == 0 { 0.0 } else { v[idx - 1] };
                let v_e = if ix + 1 == nx { 0.0 } else { v[idx + 1] };
                let v_s = if iy == 0 { 0.0 } else { v[idx - nx] };
                let v_n = if iy + 1 == ny { 0.0 } else { v[idx + nx] };
                let (ax, ay) = (nu / (dx * dx), nu / (dy * dy));
                let cx = u[idx].abs() / dx;
                let cy = v[idx].abs() / dy;
                let ap = 2.0 * (ax + ay) + cx + cy;
                let u_upx = if u[idx] >= 0.0 { u_w } else { u_e };
                let u_upy = if v[idx] >= 0.0 { u_s } else { u_n };
                let dpx = (if ix + 1 == nx { p[idx] } else { p[idx + 1] } - if ix == 0 { p[idx] } else { p[idx - 1] }) / (2.0 * dx);
                let dpy = (if iy + 1 == ny { p[idx] } else { p[idx + nx] } - if iy == 0 { p[idx] } else { p[idx - nx] }) / (2.0 * dy);
                let u_new = ((ax * (u_w + u_e) + ay * (u_s + u_n) + cx * u_upx + cy * u_upy - dpx) / ap).clamp(-2.0 * lid_u.abs() - 1.0, 2.0 * lid_u.abs() + 1.0);
                let v_upx = if u[idx] >= 0.0 { v_w } else { v_e };
                let v_upy = if v[idx] >= 0.0 { v_s } else { v_n };
                let v_new = ((ax * (v_w + v_e) + ay * (v_s + v_n) + cx * v_upx + cy * v_upy - dpy) / ap).clamp(-2.0 * lid_u.abs() - 1.0, 2.0 * lid_u.abs() + 1.0);
                let u_relaxed = 0.65 * u_new + 0.35 * u[idx];
                let v_relaxed = 0.65 * v_new + 0.35 * v[idx];
                du_acc += (u_relaxed - u[idx]).abs() + (v_relaxed - v[idx]).abs();
                u[idx] = u_relaxed;
                v[idx] = v_relaxed;
            }
        }
        for iy in 0..ny {
            for ix in 0..nx {
                let idx = iy * nx + ix;
                let div = (if ix + 1 == nx { 0.0 } else { u[idx + 1] } - if ix == 0 { 0.0 } else { u[idx - 1] }) / (2.0 * dx)
                    + (if iy + 1 == ny { 0.0 } else { v[idx + nx] } - if iy == 0 { 0.0 } else { v[idx - nx] }) / (2.0 * dy);
                let p_avg = 0.25 * (if ix == 0 { p[idx] } else { p[idx - 1] } + if ix + 1 == nx { p[idx] } else { p[idx + 1] }
                    + if iy == 0 { p[idx] } else { p[idx - nx] } + if iy + 1 == ny { p[idx] } else { p[idx + nx] });
                let p_new = p_avg - 0.15 * nu * div;
                dp_acc += (p_new - p[idx]).abs();
                p[idx] = p_new;
            }
        }
        let p0 = p[0];
        for pv in &mut p { *pv -= p0; }
        residual_u = du_acc / (n2 as f64 * (lid_u.abs().max(1e-6)));
        residual_p = dp_acc / (n2 as f64 * (lid_u.abs().max(1e-6)));
        if residual_u < 1e-5 && residual_p < 1e-5 { break; }
    }

    let n_cells = n2 * nz;
    let (mut u_mag_f32, mut p_f32, mut u_mag_max) = (Vec::with_capacity(n_cells), Vec::with_capacity(n_cells), 0.0_f64);
    for iz in 0..nz {
        let z_scale = if nz == 1 { 1.0 } else {
            let zf = (iz as f64 + 0.5) / nz as f64;
            0.8 + 0.8 * zf * (1.0 - zf)
        };
        for idx in 0..n2 {
            let m = (u[idx] * u[idx] + v[idx] * v[idx]).sqrt() * z_scale;
            if m > u_mag_max { u_mag_max = m; }
            u_mag_f32.push(m as f32);
            p_f32.push(p[idx] as f32);
        }
    }

    CavitySolveResult {
        engine: "rust_fallback_fvm".to_string(),
        nx, ny, nz, n_cells,
        iterations: iters_done,
        converged: residual_u < 1e-5 && residual_p < 1e-5,
        residual_u,
        residual_p,
        elapsed_ms: t0.elapsed().as_secs_f64() * 1000.0,
        u_mag_max,
        u_mag_f32,
        p_f32,
    }
}
