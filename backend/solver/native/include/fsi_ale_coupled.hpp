#pragma once
// Phase 3F.5: Coupled Native 2-Way ALE-FSI Time-Step Solver.
// Polygon-consistent moving-mesh geometry + origin-independent 3-pt Simpson RTT BDF1/BDF2 DGCL
// swept fluxes, relative-flux ALE incompressible NS (bounded linearUpwind/CD, DILU-BiCGSTAB,
// AMG/PCG, Rhie-Chow, moving no-slip BC), positive-sign viscous+pressure traction via
// dual-conservative Wendland-C2 RBF, Wave-1 nonlinear Solid-FVM, and dynamic Aitken coupling.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "cfd_solver_abi.h"
#include "flow_ex_helpers.hpp"
#include "fsi_ale_eulerian.hpp"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"
#include "solid_fvm.hpp"

namespace cfd_solver::solid_fsi {

struct AlePolyGeoResult { bool valid = false; double dgcl_err = 0.0, min_vol = 0.0; std::vector<double> cell_centres, cell_vol_n, cell_vol_np1, face_centres, face_areas, dv_curr, phi_mesh; };
struct AleFlowState { std::vector<double> ux, uy, uz, p, phi_fluid; };
struct AleFlowStats { bool ok = false, converged = false; int iters = 0, lin_iters = 0; double res_u = 0.0, res_p = 0.0, u_max = 0.0, div_max = 0.0; std::vector<Vec3> gux, guy, guz, gp; };

// Origin-independent Reynolds-Transport 3-pt Simpson swept volume of a linearly moving triangle.
// Gives phi_mesh === 0 on in-plane BC_EMPTY faces and exact sum_f dV_f == V(1) - V(0).
inline double triangle_swept_vol_rtt(
    const Vec3& a0, const Vec3& b0, const Vec3& c0, const Vec3& a1, const Vec3& b1, const Vec3& c1
) noexcept {
    const Vec3 w_avg = ((a1 - a0) + (b1 - b0) + (c1 - c0)) * (1.0 / 3.0);
    const Vec3 s0 = cross3(b0 - a0, c0 - a0) * 0.5, s1 = cross3(b1 - a1, c1 - a1) * 0.5;
    const Vec3 sm = cross3((b0 + b1 - a0 - a1) * 0.5, (c0 + c1 - a0 - a1) * 0.5) * 0.5;
    return dot(w_avg, (s0 + sm * 4.0 + s1) * (1.0 / 6.0));
}

// Triangle-fan cell volumes/centroids + exact swept volumes satisfying BDF1/BDF2 DGCL identically.
inline AlePolyGeoResult build_poly_mesh_geometry_and_dgcl(
    int64_t n_cells, int64_t n_faces, int64_t n_pts, const int64_t* owner, const int64_t* neighbour,
    const int64_t* face_pts_off, const int64_t* face_pts, const double* pts_n, const double* pts_np1,
    const double* vol_old, const double* dv_prev, double dt, bool use_bdf2, bool steady_mode
) {
    AlePolyGeoResult res;
    if (n_cells <= 0 || n_faces <= 0 || n_pts <= 0) return res;
    const size_t nc = static_cast<size_t>(n_cells), nf = static_cast<size_t>(n_faces);
    Vec3 origin{pts_n[0], pts_n[1], pts_n[2]}, bb_max = origin;
    for (int64_t p = 0; p < n_pts; ++p) {
        const size_t k = 3 * static_cast<size_t>(p);
        if (!std::isfinite(pts_np1[k]) || !std::isfinite(pts_np1[k + 1]) || !std::isfinite(pts_np1[k + 2])) return res;
        origin.x = std::min(origin.x, pts_n[k]); origin.y = std::min(origin.y, pts_n[k + 1]); origin.z = std::min(origin.z, pts_n[k + 2]);
        bb_max.x = std::max(bb_max.x, pts_n[k]); bb_max.y = std::max(bb_max.y, pts_n[k + 1]); bb_max.z = std::max(bb_max.z, pts_n[k + 2]);
    }
    origin = (origin + bb_max) * 0.5;
    res.cell_centres.assign(3 * nc, 0.0); res.cell_vol_n.assign(nc, 0.0); res.cell_vol_np1.assign(nc, 0.0);
    res.face_centres.assign(3 * nf, 0.0); res.face_areas.assign(3 * nf, 0.0);
    res.dv_curr.assign(nf, 0.0); res.phi_mesh.assign(nf, 0.0);
    std::vector<double> face_vn(nf, 0.0), face_v1(nf, 0.0), sum_pm(nc, 0.0);
    std::vector<Vec3> face_vc1(nf);
    const double inv_dt = (!steady_mode && dt > 0.0) ? (1.0 / dt) : 0.0, inv_2dt = 0.5 * inv_dt;
    auto rel = [&](const double* pts, int64_t idx) noexcept -> Vec3 { const size_t o = 3 * static_cast<size_t>(idx); return {pts[o] - origin.x, pts[o + 1] - origin.y, pts[o + 2] - origin.z}; };
    std::atomic<bool> bad{false};
    #pragma omp parallel for schedule(static) if (n_faces > 2048)
    for (int64_t f = 0; f < n_faces; ++f) {
        if (bad.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f); const int64_t beg = face_pts_off[f], end = face_pts_off[f + 1];
            if (end - beg < 3 || face_pts[beg] < 0 || face_pts[beg] >= n_pts) { bad.store(true, std::memory_order_relaxed); continue; }
            const Vec3 a0 = rel(pts_n, face_pts[beg]), a1 = rel(pts_np1, face_pts[beg]);
            Vec3 s_tot{}, fc_num{}, vc1{}; double w_tot = 0.0, vn = 0.0, v1 = 0.0, dv = 0.0;
            for (int64_t k = beg + 1; k + 1 < end; ++k) {
                const int64_t i1 = face_pts[k], i2 = face_pts[k + 1];
                if (i1 < 0 || i1 >= n_pts || i2 < 0 || i2 >= n_pts) { bad.store(true, std::memory_order_relaxed); break; }
                const Vec3 b0 = rel(pts_n, i1), c0 = rel(pts_n, i2), b1 = rel(pts_np1, i1), c1 = rel(pts_np1, i2);
                const Vec3 st = cross3(b1 - a1, c1 - a1) * 0.5; const double amag = norm(st), vt1 = dot(a1, cross3(b1, c1)) / 6.0;
                s_tot += st; fc_num += (a1 + b1 + c1) * (amag / 3.0); w_tot += amag;
                vn += dot(a0, cross3(b0, c0)) / 6.0; v1 += vt1; vc1 += (a1 + b1 + c1) * (vt1 * 0.25);
                if (!steady_mode) dv += triangle_swept_vol_rtt(a0, b0, c0, a1, b1, c1);
            }
            if (!(w_tot > 1e-30) || !std::isfinite(w_tot)) { bad.store(true, std::memory_order_relaxed); continue; }
            const Vec3 fc = origin + fc_num / w_tot;
            res.face_centres[3 * sf] = fc.x; res.face_centres[3 * sf + 1] = fc.y; res.face_centres[3 * sf + 2] = fc.z;
            res.face_areas[3 * sf] = s_tot.x; res.face_areas[3 * sf + 1] = s_tot.y; res.face_areas[3 * sf + 2] = s_tot.z;
            face_vn[sf] = vn; face_v1[sf] = v1; face_vc1[sf] = vc1; res.dv_curr[sf] = dv;
            if (!steady_mode) res.phi_mesh[sf] = (use_bdf2 && dv_prev) ? ((3.0 * dv - dv_prev[sf]) * inv_2dt) : (dv * inv_dt);
        } catch (...) { bad.store(true, std::memory_order_relaxed); }
    }
    if (bad.load()) return res;
    std::vector<Vec3> vc_acc(nc);
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f), p = static_cast<size_t>(owner[f]);
        res.cell_vol_n[p] += face_vn[sf]; res.cell_vol_np1[p] += face_v1[sf]; vc_acc[p] += face_vc1[sf]; sum_pm[p] += res.phi_mesh[sf];
        if (neighbour[f] >= 0) { const size_t q = static_cast<size_t>(neighbour[f]); res.cell_vol_n[q] -= face_vn[sf]; res.cell_vol_np1[q] -= face_v1[sf]; vc_acc[q] -= face_vc1[sf]; sum_pm[q] -= res.phi_mesh[sf]; }
    }
    double min_v = std::numeric_limits<double>::infinity(), max_dgcl = 0.0;
    for (size_t c = 0; c < nc; ++c) {
        const double v1 = res.cell_vol_np1[c], vn = res.cell_vol_n[c];
        if (!std::isfinite(v1) || !(v1 > 0.0) || !std::isfinite(vn) || !(vn > 0.0)) { res.min_vol = v1; return res; }
        min_v = std::min(min_v, v1); const Vec3 cc = origin + vc_acc[c] / v1;
        res.cell_centres[3 * c] = cc.x; res.cell_centres[3 * c + 1] = cc.y; res.cell_centres[3 * c + 2] = cc.z;
        if (!steady_mode && dt > 0.0) {
            const double vdot = (use_bdf2 && vol_old) ? ((3.0 * v1 - 4.0 * vn + vol_old[c]) * inv_2dt) : ((v1 - vn) * inv_dt);
            max_dgcl = std::max(max_dgcl, std::abs(vdot - sum_pm[c]) / std::max(v1 * inv_dt, 1e-30));
        }
    }
    res.min_vol = min_v; res.dgcl_err = max_dgcl; res.valid = true; return res;
}

// DILU-preconditioned BiCGSTAB for sorted CSR matrices with Jacobi-BiCGSTAB breakdown fallback.
inline linear::SolveReport solve_bicgstab_dilu_ale(
    const linear::CSR<double>& a, const std::vector<double>& b, const std::vector<int>& diag_pos,
    double tol, int max_steps, const std::vector<double>* x_init = nullptr
) {
    const int n = a.n; const size_t sn = static_cast<size_t>(n);
    std::vector<double> d_inv(sn, 1.0);
    for (int i = 0; i < n; ++i) {
        const double d = a.val[static_cast<size_t>(diag_pos[static_cast<size_t>(i)])];
        if (!std::isfinite(d) || std::abs(d) < 1e-30) return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, 0.0);
        d_inv[static_cast<size_t>(i)] = d;
    }
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i); const double piv = d_inv[si];
        if (!std::isfinite(piv) || std::abs(piv) < 1e-30) return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, 0.0);
        const double inv_p = 1.0 / piv; d_inv[si] = inv_p;
        for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) {
            const size_t sj = static_cast<size_t>(a.col[static_cast<size_t>(k)]); const double aij = a.val[static_cast<size_t>(k)];
            for (int m = a.row[sj]; m < diag_pos[sj]; ++m) if (a.col[static_cast<size_t>(m)] == i) { d_inv[sj] -= a.val[static_cast<size_t>(m)] * inv_p * aij; break; }
        }
    }
    auto apply_dilu = [&](const std::vector<double>& vin, std::vector<double>& zout) {
        zout.resize(sn);
        for (int i = 0; i < n; ++i) { const size_t si = static_cast<size_t>(i); double s = vin[si]; for (int k = a.row[si]; k < diag_pos[si]; ++k) s -= a.val[static_cast<size_t>(k)] * zout[static_cast<size_t>(a.col[static_cast<size_t>(k)])]; zout[si] = s * d_inv[si]; }
        for (int i = n - 1; i >= 0; --i) { const size_t si = static_cast<size_t>(i); double s = 0.0; for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) s += a.val[static_cast<size_t>(k)] * zout[static_cast<size_t>(a.col[static_cast<size_t>(k)])]; zout[si] -= s * d_inv[si]; }
    };
    linear::SolveReport out; out.x = x_init ? *x_init : std::vector<double>(sn, 0.0);
    std::vector<double> ax(sn, 0.0), r(sn, 0.0); a.multiply_into(out.x, ax);
    for (size_t i = 0; i < sn; ++i) r[i] = b[i] - ax[i];
    const double r0_norm = tree_norm(r), target = tol * std::max(tree_norm(b), 1e-30);
    if (r0_norm <= target) { out.converged = true; return out; }
    const std::vector<double> r0 = r; std::vector<double> x_best = out.x, pv(sn, 0.0), v(sn, 0.0), s(sn, 0.0), ph(sn, 0.0), sh(sn, 0.0), t(sn, 0.0);
    double r_best = r0_norm, rho_old = 1.0, alpha = 1.0, omega = 1.0;
    for (int it = 0; it < max_steps; ++it) {
        const double rn = tree_norm(r);
        if (!std::isfinite(rn) || rn > 1e6 * std::max(r0_norm, 1e-12)) break;
        if (rn < r_best) { r_best = rn; x_best = out.x; }
        if (it > 0 && rn <= target) { out.converged = true; break; }
        const double rho = tree_dot(r0, r); if (std::abs(rho) < 1e-300 || std::abs(omega) < 1e-300) { out.stagnated = true; break; }
        const double beta = (rho / rho_old) * (alpha / omega);
        for (size_t i = 0; i < sn; ++i) pv[i] = r[i] + beta * (pv[i] - omega * v[i]);
        apply_dilu(pv, ph); a.multiply_into(ph, v); const double den = tree_dot(r0, v);
        if (std::abs(den) < 1e-300) { out.stagnated = true; break; }
        alpha = rho / den; for (size_t i = 0; i < sn; ++i) s[i] = r[i] - alpha * v[i];
        const double sn_norm = tree_norm(s);
        if (std::isfinite(sn_norm) && sn_norm <= target) { for (size_t i = 0; i < sn; ++i) out.x[i] += alpha * ph[i]; ++out.iterations; out.converged = true; return out; }
        apply_dilu(s, sh); a.multiply_into(sh, t); const double tt = tree_dot(t, t);
        if (tt < 1e-300) { out.stagnated = true; break; }
        omega = tree_dot(t, s) / tt;
        for (size_t i = 0; i < sn; ++i) { out.x[i] += alpha * ph[i] + omega * sh[i]; r[i] = s[i] - omega * t[i]; }
        rho_old = rho; ++out.iterations;
    }
    if (!out.converged || !is_all_finite(out.x)) { out.x = x_best; auto fb = linear::solve_bicgstab(a, b, nullptr, tol, max_steps, &out.x, 0.0); if (fb.converged || is_all_finite(fb.x)) return fb; }
    return is_all_finite(out.x) ? out : linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, 0.0);
}

inline bool is_fsi_face(const PatchMap& pm, int32_t patch_idx, int32_t fsi_patch_id) noexcept {
    if (patch_idx < 0 || static_cast<size_t>(patch_idx) >= pm.patches.size()) return false;
    const auto& pbc = pm.patches[static_cast<size_t>(patch_idx)];
    return (pbc.bc_type == BC_MOVING_WALL) && (fsi_patch_id < 0 || pbc.patch_id == fsi_patch_id);
}

// Detects slab normal axis (0/1/2) when all BC_EMPTY faces align with one coordinate axis,
// preventing tiny solid roundoff (~1e-8) from activating the singular WLS out-of-plane axis.
inline int detect_empty_slab_axis(
    int64_t n_faces, const int32_t* patch_arr, const PatchMap& pm, const std::vector<double>& face_areas
) noexcept {
    int axis = -1;
    for (int64_t f = 0; f < n_faces; ++f) {
        const int32_t pi = patch_arr[f];
        if (pi < 0 || static_cast<size_t>(pi) >= pm.patches.size()) continue;
        if (pm.patches[static_cast<size_t>(pi)].bc_type != BC_EMPTY) continue;
        const size_t o = 3 * static_cast<size_t>(f);
        const double ax = std::abs(face_areas[o]), ay = std::abs(face_areas[o + 1]), az = std::abs(face_areas[o + 2]);
        const double am = std::hypot(ax, std::hypot(ay, az));
        if (!(am > 1e-30)) continue;
        const int cur = (ax >= (1.0 - 1e-6) * am) ? 0 : ((ay >= (1.0 - 1e-6) * am) ? 1 : ((az >= (1.0 - 1e-6) * am) ? 2 : -1));
        if (cur < 0 || (axis >= 0 && cur != axis)) return -1;
        axis = cur;
    }
    return axis;
}

inline void init_phi_fluid_from_state(
    const FvmMeshLayout& mesh, const double* f_phi_in,
    const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
    std::vector<double>& phi_sorted
) {
    phi_sorted.assign(static_cast<size_t>(mesh.n_faces), 0.0);
    bool has_nonzero = false;
    if (f_phi_in) for (int64_t f = 0; f < mesh.n_faces; ++f) if (f_phi_in[f] != 0.0) { has_nonzero = true; break; }
    if (has_nonzero) {
        for (int64_t f = 0; f < mesh.n_faces; ++f) phi_sorted[static_cast<size_t>(f)] = f_phi_in[mesh.faces.orig_face_id[static_cast<size_t>(f)]];
        return;
    }
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        if (nb >= 0) {
            const double b = mesh.faces.beta[sf];
            phi_sorted[sf] = dot(Vec3{ux[pn], uy[pn], uz[pn]} * (1.0 - b) + Vec3{ux[nb], uy[nb], uz[nb]} * b, mesh.farea(f));
        }
    }
}

inline void smooth_fsi_mesh_pts(
    const std::vector<double>& h_vert, const std::vector<int64_t>& f_fsi_pt_ids, const std::vector<double>& d_k,
    size_t nsi, const HarmonicLaplacianMeshSmoother& smoother, const double* f_pts_ref, size_t nfp,
    int empty_axis, std::vector<double>& mx, std::vector<double>& my, std::vector<double>& mz, std::vector<double>& pts_out
) {
    std::vector<double> dx(nfp, 0.0), dy(nfp, 0.0), dz(nfp, 0.0);
    for (size_t i = 0; i < f_fsi_pt_ids.size(); ++i) {
        const size_t pid = static_cast<size_t>(f_fsi_pt_ids[i]);
        double ux = 0.0, uy = 0.0, uz = 0.0;
        for (size_t j = 0; j < nsi; ++j) {
            const double hij = h_vert[i * nsi + j];
            ux += hij * d_k[3 * j]; uy += hij * d_k[3 * j + 1]; uz += hij * d_k[3 * j + 2];
        }
        dx[pid] = (empty_axis == 0) ? 0.0 : ux; dy[pid] = (empty_axis == 1) ? 0.0 : uy; dz[pid] = (empty_axis == 2) ? 0.0 : uz;
    }
    if (empty_axis == 0) std::fill(mx.begin(), mx.end(), 0.0); else smoother.solve_component(dx, mx, false);
    if (empty_axis == 1) std::fill(my.begin(), my.end(), 0.0); else smoother.solve_component(dy, my, false);
    if (empty_axis == 2) std::fill(mz.begin(), mz.end(), 0.0); else smoother.solve_component(dz, mz, true);
    pts_out.resize(3 * nfp);
    for (size_t p = 0; p < nfp; ++p) {
        pts_out[3 * p] = f_pts_ref[3 * p] + mx[p]; pts_out[3 * p + 1] = f_pts_ref[3 * p + 1] + my[p]; pts_out[3 * p + 2] = f_pts_ref[3 * p + 2] + mz[p];
    }
}

inline void commit_ale_flow_outputs(
    const FvmMeshLayout& mesh, const AlePolyGeoResult& geo, const AleFlowState& st,
    double* f_u_io, double* f_p_io, double* f_vol_out, double* f_dv_out, double* f_phi_io, double* f_phim_out
) {
    for (size_t c = 0; c < st.ux.size(); ++c) {
        f_u_io[3 * c] = st.ux[c]; f_u_io[3 * c + 1] = st.uy[c]; f_u_io[3 * c + 2] = st.uz[c]; f_p_io[c] = st.p[c];
        if (f_vol_out) f_vol_out[c] = geo.cell_vol_np1[c];
    }
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (f_dv_out) f_dv_out[f] = geo.dv_curr[sf];
        if (f_phim_out) f_phim_out[f] = geo.phi_mesh[sf];
        if (f_phi_io) f_phi_io[mesh.faces.orig_face_id[sf]] = st.phi_fluid[sf];
    }
}

inline void write_fsi_report_and_metrics(
    double* metrics_out, SolverReportC* report_out, const std::chrono::steady_clock::time_point& t0,
    double dgcl_err, double min_vol, double rel_r, double omega, double fd_g, double fl_g,
    double rbf_f, double rbf_w, double u_max, double div_max,
    int iters, bool conv, double res_u, double res_p, int lin_iters
) {
    if (metrics_out) {
        metrics_out[0] = dgcl_err; metrics_out[1] = min_vol; metrics_out[2] = rel_r; metrics_out[3] = omega;
        metrics_out[4] = fd_g; metrics_out[5] = fl_g; metrics_out[6] = rbf_f; metrics_out[7] = rbf_w;
        metrics_out[8] = u_max; metrics_out[9] = div_max;
    }
    *report_out = SolverReportC{};
    report_out->status = CFD_SOLVER_OK; report_out->iterations = iters; report_out->converged = conv ? 1 : 0;
    report_out->residual_u = res_u; report_out->residual_p = res_p; report_out->max_continuity_err = div_max;
    report_out->linear_iters_total = lin_iters;
    report_out->elapsed_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// One ALE incompressible NS step (steady SIMPLE or transient BDF1/BDF2 PIMPLE/PISO).
inline AleFlowStats run_ale_flow_step(
    const FvmMeshLayout& mesh, const PatchMap& pm, const SolverConfigC& flow_cfg,
    const std::vector<double>& vol_n, const std::vector<double>& vol_old,
    const std::vector<double>& ux_n, const std::vector<double>& uy_n, const std::vector<double>& uz_n,
    const std::vector<double>& ux_old, const std::vector<double>& uy_old, const std::vector<double>& uz_old,
    const std::vector<double>& phi_mesh_orig, const std::vector<Vec3>& u_mesh_face_orig,
    bool use_bdf2, bool steady_mode, int32_t fsi_patch_id, int empty_axis, AleFlowState& st
) {
    AleFlowStats out;
    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    const size_t snc = static_cast<size_t>(nc), snf = static_cast<size_t>(nf);
    const double rho = (flow_cfg.rho > 0.0) ? flow_cfg.rho : 1000.0, mu = (flow_cfg.mu > 0.0) ? flow_cfg.mu : 1.0, dt = flow_cfg.dt;
    const double c0 = steady_mode ? 0.0 : (use_bdf2 ? 1.5 / dt : 1.0 / dt);
    const double c1 = steady_mode ? 0.0 : (use_bdf2 ? -2.0 / dt : -1.0 / dt);
    const double c2 = steady_mode ? 0.0 : (use_bdf2 ? 0.5 / dt : 0.0);
    const double au_cfg = (flow_cfg.alpha_u > 0.0 && flow_cfg.alpha_u <= 1.0) ? flow_cfg.alpha_u : (steady_mode ? 0.7 : 0.9);
    const double ap_cfg = (flow_cfg.alpha_p > 0.0 && flow_cfg.alpha_p <= 1.0) ? flow_cfg.alpha_p : (steady_mode ? 0.3 : 1.0);
    const double tol_rel = (flow_cfg.tol_rel > 0.0) ? flow_cfg.tol_rel : 1e-6;
    const double lin_tol = (flow_cfg.linear_tol > 0.0) ? flow_cfg.linear_tol : 1e-10;
    const int n_outer = (flow_cfg.max_iters > 0) ? flow_cfg.max_iters : (steady_mode ? 300 : 3);
    const int n_piso = (flow_cfg.piso_correctors > 0) ? flow_cfg.piso_correctors : (steady_mode ? 1 : 2);
    const int nonorth_it = std::max(0, flow_cfg.nonorth_correctors);
    if (empty_axis == 0) std::fill(st.ux.begin(), st.ux.end(), 0.0);
    else if (empty_axis == 1) std::fill(st.uy.begin(), st.uy.end(), 0.0);
    else if (empty_axis == 2) std::fill(st.uz.begin(), st.uz.end(), 0.0);

    double u_scale = 1.0; bool has_fixed_p = false;
    for (const auto& pbc : pm.patches) {
        if (pbc.bc_type == BC_INLET_VELOCITY || pbc.bc_type == BC_MOVING_WALL)
            u_scale = std::max(u_scale, std::hypot(pbc.u_val[0], std::hypot(pbc.u_val[1], pbc.u_val[2])));
        if (pbc.bc_type == BC_OUTLET_PRESSURE) has_fixed_p = true;
    }
    for (size_t c = 0; c < snc; ++c) u_scale = std::max(u_scale, std::hypot(st.ux[c], std::hypot(st.uy[c], st.uz[c])));
    const double u_div_lim = steady_mode ? std::max(1e4 * u_scale, 1e4) : std::max(1e3 * u_scale, 500.0);
    const auto sp = linear::build_cell_sparsity(mesh);
    std::vector<int32_t> region(snc, 0);
    std::vector<double> rAU(snc, 0.0), phi_star(snf, 0.0), p_corr(snc, 0.0), b_rhs(snc, 0.0);
    auto u_mat = sp.create_zero_matrix(), p_mat = sp.create_zero_matrix();
    auto vel_bc = [&](int comp) {
        return [&, comp](int64_t f, double, double& bc_val) -> ops::ScalarBcKind {
            const size_t sf = static_cast<size_t>(f); const int32_t pi = mesh.faces.patch_idx[sf];
            if (pi < 0) return ops::ScalarBcKind::neumann_zero;
            const auto& pbc = pm.patches[static_cast<size_t>(pi)];
            if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (pbc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
            if (pbc.bc_type == BC_OUTLET_PRESSURE) return ops::ScalarBcKind::neumann_zero;
            if (pbc.bc_type == BC_INLET_VELOCITY) { bc_val = pbc.u_val[comp]; return ops::ScalarBcKind::dirichlet; }
            if (pbc.bc_type == BC_MOVING_WALL && is_fsi_face(pm, pi, fsi_patch_id)) {
                const Vec3& um = u_mesh_face_orig[static_cast<size_t>(mesh.faces.orig_face_id[sf])];
                bc_val = (comp == 0) ? um.x : ((comp == 1) ? um.y : um.z); return ops::ScalarBcKind::dirichlet;
            }
            bc_val = (pbc.bc_type == BC_MOVING_WALL) ? pbc.u_val[comp] : 0.0; return ops::ScalarBcKind::dirichlet;
        };
    };
    auto p_bc = [&](int64_t f, double, double& bc_val) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::neumann_zero;
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (pbc.bc_type == BC_OUTLET_PRESSURE) { bc_val = pbc.p_val; return ops::ScalarBcKind::dirichlet; }
        return ops::ScalarBcKind::neumann_zero;
    };
    auto zero_empty_grad = [&](std::vector<Vec3>& g) {
        if (empty_axis == 0) for (auto& v : g) v.x = 0.0; else if (empty_axis == 1) for (auto& v : g) v.y = 0.0; else if (empty_axis == 2) for (auto& v : g) v.z = 0.0;
    };
    auto update_grads = [&]() {
        out.gux = (empty_axis == 0) ? std::vector<Vec3>(snc) : ops::compute_gradients_wls(mesh, st.ux, vel_bc(0));
        out.guy = (empty_axis == 1) ? std::vector<Vec3>(snc) : ops::compute_gradients_wls(mesh, st.uy, vel_bc(1));
        out.guz = (empty_axis == 2) ? std::vector<Vec3>(snc) : ops::compute_gradients_wls(mesh, st.uz, vel_bc(2));
        out.gp = ops::compute_gradients_wls(mesh, st.p, p_bc);
        zero_empty_grad(out.gux); zero_empty_grad(out.guy); zero_empty_grad(out.guz); zero_empty_grad(out.gp);
    };
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f); if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t pi = mesh.faces.patch_idx[sf]; if (pi < 0) { st.phi_fluid[sf] = 0.0; continue; }
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        if (pbc.bc_type == BC_EMPTY || pbc.bc_type == BC_SYMMETRY || pbc.bc_type == BC_WALL_NOSLIP) st.phi_fluid[sf] = 0.0;
        else if (pbc.bc_type == BC_MOVING_WALL)
            st.phi_fluid[sf] = (!steady_mode && is_fsi_face(pm, pi, fsi_patch_id))
                ? phi_mesh_orig[static_cast<size_t>(mesh.faces.orig_face_id[sf])]
                : dot(Vec3{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]}, mesh.farea(f));
        else if (pbc.bc_type == BC_INLET_VELOCITY)
            st.phi_fluid[sf] = dot(Vec3{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]}, mesh.farea(f));
    }

    const int r_au_comp = (empty_axis == 0) ? 1 : 0;
    for (int outer = 0; outer < n_outer; ++outer) {
        out.iters = outer + 1;
        const double alpha_u = (!steady_mode && outer == n_outer - 1) ? 1.0 : au_cfg;
        const double alpha_p = (!steady_mode && outer == n_outer - 1) ? 1.0 : ap_cfg;
        update_grads();
        const std::vector<double> ux_p = st.ux, uy_p = st.uy, uz_p = st.uz;
        const std::vector<double>* up_ptr[3]{&ux_p, &uy_p, &uz_p};
        const std::vector<double>* un_ptr[3]{&ux_n, &uy_n, &uz_n};
        const std::vector<double>* uo_ptr[3]{&ux_old, &uy_old, &uz_old};
        std::vector<double>* uc_ptr[3]{&st.ux, &st.uy, &st.uz};
        const std::vector<Vec3>* g_ptr[3]{&out.gux, &out.guy, &out.guz};
        double max_du_rel = 0.0;
        for (int comp = 0; comp < 3; ++comp) {
            if (comp == empty_axis) continue;
            std::fill(u_mat.val.begin(), u_mat.val.end(), 0.0); std::fill(b_rhs.begin(), b_rhs.end(), 0.0);
            const auto& u_pv = *up_ptr[comp]; const auto& u_nv = *un_ptr[comp];
            const auto& u_ov = *uo_ptr[comp]; const auto& gv = *g_ptr[comp];
            std::atomic<bool> fail_a{false};
            #pragma omp parallel for schedule(static) if (nc > 2048)
            for (int64_t i = 0; i < nc; ++i) {
                if (fail_a.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i); const double v1 = mesh.volume[si];
                    double diag = rho * c0 * v1;
                    double rhs = steady_mode ? 0.0 : -rho * (c1 * vol_n[si] * u_nv[si] + (use_bdf2 ? (c2 * vol_old[si] * u_ov[si]) : 0.0));
                    const Vec3& gpi = out.gp[si];
                    rhs -= ((comp == 0) ? gpi.x : ((comp == 1) ? gpi.y : gpi.z)) * v1;
                    int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk]; const size_t sf = static_cast<size_t>(f);
                        const int64_t orig_f = mesh.faces.orig_face_id[sf];
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        const double af = mesh.faces.alpha[sf]; const Vec3 s_f = mesh.farea(f);
                        const double phi_rel = st.phi_fluid[sf] - phi_mesh_orig[static_cast<size_t>(orig_f)];
                        const double mf = sgn * rho * phi_rel;
                        if (nb >= 0) {
                            const double beta = mesh.faces.beta[sf], diff = mu * af;
                            diag += diff + std::max(mf, 0.0);
                            u_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -(diff + std::max(-mf, 0.0));
                            const double co_f = (!steady_mode && dt > 0.0) ? std::abs(phi_rel) * dt / std::max(std::min(mesh.volume[pn], mesh.volume[nb]), 1e-30) : 0.0;
                            const double dc_w = steady_mode ? 0.85 : ((co_f <= 1.0) ? 1.0 : (1.0 / co_f));
                            rhs -= sgn * bounded_linear_upwind_dc(rho * phi_rel, u_pv[pn], u_pv[nb], gv[pn], gv[nb],
                                mesh.fcenter(f) - mesh.cell(pn), mesh.fcenter(f) - mesh.cell(nb), dc_w);
                            rhs += sgn * limited_nonorth_flux(mu, af, u_pv[nb] - u_pv[pn], gv[pn] * (1.0 - beta) + gv[nb] * beta, face_k_corr(mesh, f), 0.5);
                            const Vec3 gx_f = out.gux[pn] * (1.0 - beta) + out.gux[nb] * beta;
                            const Vec3 gy_f = out.guy[pn] * (1.0 - beta) + out.guy[nb] * beta;
                            const Vec3 gz_f = out.guz[pn] * (1.0 - beta) + out.guz[nb] * beta;
                            const double ft = (comp == 0) ? (gx_f.x * s_f.x + gy_f.x * s_f.y + gz_f.x * s_f.z)
                                : ((comp == 1) ? (gx_f.y * s_f.x + gy_f.y * s_f.y + gz_f.y * s_f.z) : (gx_f.z * s_f.x + gy_f.z * s_f.y + gz_f.z * s_f.z));
                            rhs += sgn * mu * ft;
                        } else {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                            if (bt == BC_EMPTY) continue;
                            const double diff = mu * af;
                            if (bt == BC_INLET_VELOCITY) { diag += diff; rhs += (diff - mf) * pm.patches[static_cast<size_t>(pi)].u_val[comp]; }
                            else if (bt == BC_MOVING_WALL) {
                                double ubc = pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                if (is_fsi_face(pm, pi, fsi_patch_id)) {
                                    const Vec3& um = u_mesh_face_orig[static_cast<size_t>(orig_f)];
                                    ubc = (comp == 0) ? um.x : ((comp == 1) ? um.y : um.z);
                                }
                                diag += diff; rhs += diff * ubc;
                            } else if (bt == BC_WALL_NOSLIP) diag += diff;
                            else if (bt == BC_OUTLET_PRESSURE) { diag += std::max(mf, 0.0); rhs += std::max(-mf, 0.0) * u_pv[si]; }
                            else if (bt == BC_SYMMETRY) {
                                const double nc_s = (comp == 0) ? s_f.x : ((comp == 1) ? s_f.y : s_f.z);
                                diag += diff * (nc_s * nc_s / std::max(norm2(s_f), 1e-30));
                            }
                        }
                    }
                    const double d_un = std::max(diag, 1e-30), d_rel = d_un / alpha_u;
                    u_mat.val[static_cast<size_t>(sp.diag_pos[si])] = d_rel;
                    b_rhs[si] = rhs + ((1.0 - alpha_u) / alpha_u) * d_un * u_pv[si];
                    if (comp == r_au_comp) rAU[si] = v1 / d_rel;
                } catch (...) { fail_a.store(true, std::memory_order_relaxed); }
            }
            if (fail_a.load()) throw std::runtime_error("ALE momentum assembly failed");
            const auto srep = solve_bicgstab_dilu_ale(u_mat, b_rhs, sp.diag_pos, lin_tol, 400, uc_ptr[comp]);
            if (!is_all_finite(srep.x)) return out;
            out.lin_iters += srep.iterations;
            double num = 0.0, den = 0.0;
            for (size_t c = 0; c < snc; ++c) { const double du = srep.x[c] - u_pv[c]; num += du * du; den += srep.x[c] * srep.x[c]; }
            max_du_rel = std::max(max_du_rel, std::sqrt(num) / std::max(std::sqrt(den), u_scale));
            *uc_ptr[comp] = srep.x;
        }
        out.res_u = max_du_rel;
        for (int pc = 0; pc < n_piso; ++pc) {
            out.gp = ops::compute_gradients_wls(mesh, st.p, p_bc); zero_empty_grad(out.gp);
            for (int64_t f = 0; f < nf; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const Vec3 s_f = mesh.farea(f); const double af = mesh.faces.alpha[sf];
                if (nb >= 0) {
                    const double b = mesh.faces.beta[sf], rf = rAU[pn] * (1.0 - b) + rAU[nb] * b;
                    const Vec3 uf = Vec3{st.ux[pn], st.uy[pn], st.uz[pn]} * (1.0 - b) + Vec3{st.ux[nb], st.uy[nb], st.uz[nb]} * b;
                    const Vec3 gpf = out.gp[pn] * (1.0 - b) + out.gp[nb] * b;
                    const double p_go = (st.p[nb] - st.p[pn]) * af + limited_nonorth_flux(1.0, af, st.p[nb] - st.p[pn], gpf, face_k_corr(mesh, f), 0.5);
                    phi_star[sf] = dot(uf, s_f) - rf * (p_go - dot(gpf, s_f));
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                    if (bt == BC_EMPTY || bt == BC_SYMMETRY || bt == BC_WALL_NOSLIP) phi_star[sf] = 0.0;
                    else if (bt == BC_MOVING_WALL)
                        phi_star[sf] = (!steady_mode && is_fsi_face(pm, pi, fsi_patch_id))
                            ? phi_mesh_orig[static_cast<size_t>(mesh.faces.orig_face_id[sf])]
                            : dot(Vec3{pm.patches[static_cast<size_t>(pi)].u_val[0], pm.patches[static_cast<size_t>(pi)].u_val[1], pm.patches[static_cast<size_t>(pi)].u_val[2]}, s_f);
                    else if (bt == BC_INLET_VELOCITY)
                        phi_star[sf] = dot(Vec3{pm.patches[static_cast<size_t>(pi)].u_val[0], pm.patches[static_cast<size_t>(pi)].u_val[1], pm.patches[static_cast<size_t>(pi)].u_val[2]}, s_f);
                    else if (bt == BC_OUTLET_PRESSURE)
                        phi_star[sf] = dot(Vec3{st.ux[pn], st.uy[pn], st.uz[pn]}, s_f) - rAU[pn] * ((pm.patches[static_cast<size_t>(pi)].p_val - st.p[pn]) * af - dot(out.gp[pn], s_f));
                }
            }
            std::vector<Vec3> gp_c(snc);
            for (int no = 0; no <= nonorth_it; ++no) {
                if (no > 0) { gp_c = ops::compute_gradients_wls(mesh, p_corr, p_bc); zero_empty_grad(gp_c); }
                std::fill(p_mat.val.begin(), p_mat.val.end(), 0.0); std::fill(b_rhs.begin(), b_rhs.end(), 0.0);
                double div_norm = 0.0;
                for (int64_t i = 0; i < nc; ++i) {
                    const size_t si = static_cast<size_t>(i); double diag = 0.0, rhs = 0.0, div_c = 0.0;
                    int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk]; const size_t sf = static_cast<size_t>(f);
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        div_c += sgn * phi_star[sf];
                        if (nb >= 0) {
                            const double b = mesh.faces.beta[sf], rf = rAU[pn] * (1.0 - b) + rAU[nb] * b, coeff = rf * mesh.faces.alpha[sf];
                            diag += coeff; p_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -coeff;
                            if (no > 0 && mesh.is_corrected(f))
                                rhs -= sgn * limited_nonorth_flux(rf, mesh.faces.alpha[sf], p_corr[nb] - p_corr[pn], gp_c[pn] * (1.0 - b) + gp_c[nb] * b, face_k_corr(mesh, f), 0.5);
                        } else if (mesh.faces.patch_idx[sf] >= 0 && pm.patches[static_cast<size_t>(mesh.faces.patch_idx[sf])].bc_type == BC_OUTLET_PRESSURE) {
                            diag += rAU[si] * mesh.faces.alpha[sf];
                        }
                    }
                    rhs -= div_c; div_norm = std::max(div_norm, std::abs(div_c));
                    if (!has_fixed_p && i == 0) { diag = std::max(diag, 1.0) * 1e6; rhs = 0.0; }
                    p_mat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag, 1e-30); b_rhs[si] = rhs;
                }
                const auto prep = linear::solve_pressure_system(p_mat, b_rhs, LINEAR_AMG_PCG, lin_tol, 250, nullptr, 0.0);
                if (!is_all_finite(prep.x)) return out;
                out.lin_iters += prep.iterations; p_corr = prep.x;
                if (!has_fixed_p) linear::project_volume_weighted_zero_mean(p_corr, mesh.volume, region);
                out.res_p = div_norm / std::max(u_scale, 1.0);
            }
            gp_c = ops::compute_gradients_wls(mesh, p_corr, p_bc); zero_empty_grad(gp_c);
            for (int64_t f = 0; f < nf; ++f) {
                const size_t sf = static_cast<size_t>(f); const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb >= 0) {
                    const double b = mesh.faces.beta[sf], rf = rAU[pn] * (1.0 - b) + rAU[nb] * b;
                    double dp_f = rf * mesh.faces.alpha[sf] * (p_corr[nb] - p_corr[pn]);
                    if (nonorth_it > 0 && mesh.is_corrected(f))
                        dp_f += limited_nonorth_flux(rf, mesh.faces.alpha[sf], p_corr[nb] - p_corr[pn], gp_c[pn] * (1.0 - b) + gp_c[nb] * b, face_k_corr(mesh, f), 0.5);
                    st.phi_fluid[sf] = phi_star[sf] - dp_f;
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    st.phi_fluid[sf] = (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE)
                        ? (phi_star[sf] + rAU[pn] * mesh.faces.alpha[sf] * p_corr[pn]) : phi_star[sf];
                }
            }
            for (size_t c = 0; c < snc; ++c) {
                st.p[c] += alpha_p * p_corr[c];
                if (empty_axis != 0) st.ux[c] -= rAU[c] * gp_c[c].x;
                if (empty_axis != 1) st.uy[c] -= rAU[c] * gp_c[c].y;
                if (empty_axis != 2) st.uz[c] -= rAU[c] * gp_c[c].z;
            }
            if (!has_fixed_p) linear::project_volume_weighted_zero_mean(st.p, mesh.volume, region);
        }
        double u_max = 0.0;
        for (size_t c = 0; c < snc; ++c) {
            const double um = std::hypot(st.ux[c], std::hypot(st.uy[c], st.uz[c]));
            if (!std::isfinite(um) || !std::isfinite(st.p[c]) || um > u_div_lim) { out.u_max = um; return out; }
            u_max = std::max(u_max, um);
        }
        out.u_max = u_max;
        if (steady_mode && outer >= 4 && out.res_u < tol_rel && out.res_p < tol_rel) { out.converged = true; break; }
    }
    if (!steady_mode) out.converged = true;
    double div_max = 0.0;
    for (int64_t i = 0; i < nc; ++i) {
        double dc = 0.0; int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) dc += static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(k)]) * st.phi_fluid[static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)])];
        div_max = std::max(div_max, std::abs(dc) / (steady_mode ? std::max(u_scale, 1.0) : std::max(mesh.volume[static_cast<size_t>(i)] / dt, 1e-30)));
    }
    out.div_max = div_max; update_grads(); out.ok = true;
    return out;
}

// Positive-sign fluid->solid traction: t_{f->s} = (-sigma^f).n_{out_of_fluid} = p I n - mu (grad u + grad u^T) n.
inline void compute_fsi_interface_forces(
    const FvmMeshLayout& mesh, const std::vector<int64_t>& f_fsi_sorted, const AleFlowState& st, const AleFlowStats& fst,
    const std::vector<Vec3>& u_mesh_face_orig, bool steady_mode, double mu,
    std::vector<double>& f_fluid_out, double& fd_out, double& fl_out
) {
    const size_t nfi = f_fsi_sorted.size();
    f_fluid_out.assign(3 * nfi, 0.0); fd_out = 0.0; fl_out = 0.0;
    for (size_t j = 0; j < nfi; ++j) {
        const int64_t f = f_fsi_sorted[j]; const size_t sf = static_cast<size_t>(f), p = static_cast<size_t>(mesh.faces.owner[sf]);
        const Vec3 sf_v = mesh.farea(f); const double amag = std::max(norm(sf_v), 1e-30);
        const Vec3 n_f = sf_v / amag, dx = mesh.fcenter(f) - mesh.cell(static_cast<int64_t>(p));
        const double d_n = std::max(dot(dx, n_f), 1e-30), p_f = st.p[p] + dot(fst.gp[p], dx);
        const Mat3 gc(fst.gux[p].x, fst.gux[p].y, fst.gux[p].z, fst.guy[p].x, fst.guy[p].y, fst.guy[p].z, fst.guz[p].x, fst.guz[p].y, fst.guz[p].z);
        const Vec3 u_w = steady_mode ? Vec3{} : u_mesh_face_orig[static_cast<size_t>(mesh.faces.orig_face_id[sf])];
        const Vec3 u_proj = Vec3{st.ux[p], st.uy[p], st.uz[p]} + gc * (dx - n_f * d_n);
        const Mat3 gf = gc - Mat3::outer(gc * n_f, n_f) + Mat3::outer((u_w - u_proj) / d_n, n_f);
        const Vec3 force = (n_f * p_f - ((gf + gf.transpose()) * n_f) * mu) * amag;
        f_fluid_out[3 * j] = force.x; f_fluid_out[3 * j + 1] = force.y; f_fluid_out[3 * j + 2] = force.z;
        fd_out += force.x; fl_out += force.y;
    }
}

inline void extract_solid_fsi_face_disp(
    const FvmMeshLayout& s_mesh, const SolidWlsCache& s_cache, const SolidMaterial& mat, const SolverSolidConfigC& s_cfg,
    const std::vector<double>& cell_dT, const std::vector<Vec3>& u_s, const std::vector<Vec3>& u_old,
    const std::vector<Vec3>& v_old, const std::vector<Vec3>& a_old, const std::vector<int64_t>& s_fsi_sorted,
    std::vector<double>& d_face_out
) {
    SolidResidualWork wk;
    if (3 * s_mesh.n_cells <= 240) { SolidTangentBase tb; tb.prepare_static(s_cache, mat); evaluate_solid_residual(s_mesh, s_cache, mat, s_cfg, cell_dT, u_s, u_old, v_old, a_old, wk, &tb); }
    else { SolidNeumannEliminator ne; ne.build(s_mesh, s_cache, mat); double mj = 1.0; ne.eval_operator(s_mesh, s_cache, mat, s_cfg, cell_dT, u_s, u_old, v_old, a_old, true, s_cfg.material_model != SOLID_MAT_LINEAR_ELASTIC, nullptr, wk, &mj, 1.0); }
    d_face_out.assign(3 * s_fsi_sorted.size(), 0.0);
    for (size_t j = 0; j < s_fsi_sorted.size(); ++j) {
        const int64_t sf_i = s_fsi_sorted[j], p = s_mesh.faces.owner[static_cast<size_t>(sf_i)];
        const Vec3 uf = (wk.face_u.size() == static_cast<size_t>(s_mesh.n_faces)) ? wk.face_u[static_cast<size_t>(sf_i)]
            : (u_s[static_cast<size_t>(p)] + wk.grad_u[static_cast<size_t>(p)] * (s_mesh.fcenter(sf_i) - s_mesh.cell(p)));
        d_face_out[3 * j] = uf.x; d_face_out[3 * j + 1] = uf.y; d_face_out[3 * j + 2] = uf.z;
    }
}

inline int32_t run_fsi_2way_step_impl(
    int64_t n_f_cells, int64_t n_f_faces, int64_t n_f_pts, const int64_t* f_owner, const int64_t* f_neighbour,
    const int64_t* f_face_pts_off, const int64_t* f_face_pts, const double* f_pts_ref, const double* f_pts_prev,
    double* f_pts_curr_io, const int32_t* f_face_patch, int32_t n_f_patches, const SolverPatchBcC* f_patches,
    const int32_t* f_pt_bc_type, const double* f_u_old, const double* f_vol_old, const double* f_dV_prev,
    double* f_u_io, double* f_p_io, double* f_vol_curr_out, double* f_dV_curr_out, double* f_phi_fluid_io,
    double* f_phi_mesh_out, int64_t n_s_cells, int64_t n_s_faces, const int64_t* s_owner, const int64_t* s_neighbour,
    const double* s_cell_centres, const double* s_cell_volumes, const double* s_face_centres, const double* s_face_areas,
    const int32_t* s_bc_type_face, const double* s_bc_val_face, int32_t n_s_fsi_faces, const int64_t* s_fsi_face_ids,
    double* s_u_io, double* s_v_io, double* s_a_io, double* s_sigma_out, int32_t step_index, int32_t fsi_patch_id,
    const SolverConfigC* flow_cfg, const SolverSolidConfigC* solid_cfg, const SolverFsiConfigC* fsi_cfg,
    double* metrics_out, SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    if (n_f_cells <= 0 || n_f_faces <= 0 || n_f_pts <= 0 || !f_owner || !f_neighbour || !f_face_pts_off || !f_face_pts || !f_pts_ref || !f_pts_curr_io || !f_pt_bc_type || !f_u_io || !f_p_io || !flow_cfg || !fsi_cfg || !report_out) return CFD_SOLVER_INVALID_ARGUMENT;
    const bool coupled = (n_s_cells > 0);
    if (coupled && (n_s_faces <= 0 || !s_owner || !s_neighbour || !s_cell_centres || !s_cell_volumes || !s_face_centres || !s_face_areas || !s_bc_type_face || !s_bc_val_face || n_s_fsi_faces <= 0 || !s_fsi_face_ids || !s_u_io || !solid_cfg)) return CFD_SOLVER_INVALID_ARGUMENT;
    const bool steady_mode = (flow_cfg->dt <= 0.0), use_bdf2 = (!steady_mode && step_index >= 1 && f_u_old && f_vol_old && f_dV_prev);
    const size_t nfc = static_cast<size_t>(n_f_cells), nfp = static_cast<size_t>(n_f_pts);
    const PatchMap pm = build_patch_map(n_f_faces, f_neighbour, n_f_patches, f_patches);
    const int32_t* patch_arr = f_face_patch ? f_face_patch : pm.face_patch_orig.data();
    std::vector<double> ux_n(nfc), uy_n(nfc), uz_n(nfc), p_n(nfc), ux_o(nfc), uy_o(nfc), uz_o(nfc);
    for (size_t c = 0; c < nfc; ++c) {
        ux_n[c] = f_u_io[3 * c]; uy_n[c] = f_u_io[3 * c + 1]; uz_n[c] = f_u_io[3 * c + 2]; p_n[c] = f_p_io[c];
        if (use_bdf2) { ux_o[c] = f_u_old[3 * c]; uy_o[c] = f_u_old[3 * c + 1]; uz_o[c] = f_u_old[3 * c + 2]; }
    }
    auto compute_um_faces = [&](const double* x0, const double* x1, const double* x2) {
        std::vector<Vec3> um(static_cast<size_t>(n_f_faces)); if (steady_mode) return um;
        const double inv_dt = 1.0 / flow_cfg->dt;
        for (int64_t f = 0; f < n_f_faces; ++f) {
            const int64_t b = f_face_pts_off[f], e = f_face_pts_off[f + 1]; Vec3 acc{};
            for (int64_t k = b; k < e; ++k) {
                const size_t o = 3 * static_cast<size_t>(f_face_pts[k]);
                const Vec3 p1{x1[o], x1[o + 1], x1[o + 2]}, p2{x2[o], x2[o + 1], x2[o + 2]};
                acc += (use_bdf2 && x0) ? ((p2 * 3.0 - p1 * 4.0 + Vec3{x0[o], x0[o + 1], x0[o + 2]}) * (0.5 * inv_dt)) : ((p2 - p1) * inv_dt);
            }
            um[static_cast<size_t>(f)] = acc / static_cast<double>(e - b);
        }
        return um;
    };
    if (!coupled) {
        const double* x_n = f_pts_prev ? f_pts_prev : f_pts_curr_io;
        const auto geo = build_poly_mesh_geometry_and_dgcl(n_f_cells, n_f_faces, n_f_pts, f_owner, f_neighbour,
            f_face_pts_off, f_face_pts, x_n, f_pts_curr_io, f_vol_old, f_dV_prev, flow_cfg->dt, use_bdf2, steady_mode);
        if (!geo.valid) return CFD_SOLVER_DIVERGED;
        const int empty_ax = detect_empty_slab_axis(n_f_faces, patch_arr, pm, geo.face_areas);
        FvmMeshLayout f_mesh;
        try { f_mesh = build_fvm_mesh_layout(n_f_cells, n_f_faces, f_owner, f_neighbour, geo.cell_centres.data(), geo.cell_vol_np1.data(), geo.face_centres.data(), geo.face_areas.data(), patch_arr); }
        catch (...) { return CFD_SOLVER_DIVERGED; }
        AleFlowState st{ux_n, uy_n, uz_n, p_n, {}}; init_phi_fluid_from_state(f_mesh, f_phi_fluid_io, ux_n, uy_n, uz_n, st.phi_fluid);
        const auto fst = run_ale_flow_step(f_mesh, pm, *flow_cfg, geo.cell_vol_n,
            use_bdf2 ? std::vector<double>(f_vol_old, f_vol_old + nfc) : geo.cell_vol_n, ux_n, uy_n, uz_n, ux_o, uy_o, uz_o,
            geo.phi_mesh, compute_um_faces(nullptr, x_n, f_pts_curr_io), use_bdf2, steady_mode, fsi_patch_id, empty_ax, st);
        if (!fst.ok) return CFD_SOLVER_DIVERGED;
        commit_ale_flow_outputs(f_mesh, geo, st, f_u_io, f_p_io, f_vol_curr_out, f_dV_curr_out, f_phi_fluid_io, f_phi_mesh_out);
        write_fsi_report_and_metrics(metrics_out, report_out, t0, geo.dgcl_err, geo.min_vol, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0,
            fst.u_max, fst.div_max, fst.iters, fst.converged, fst.res_u, fst.res_p, fst.lin_iters);
        return CFD_SOLVER_OK;
    }

    const size_t nsc = static_cast<size_t>(n_s_cells), nsf_a = static_cast<size_t>(n_s_faces), nsi = static_cast<size_t>(n_s_fsi_faces);
    std::vector<int32_t> s_dummy(nsf_a, -1);
    const FvmMeshLayout s_mesh = build_fvm_mesh_layout(n_s_cells, n_s_faces, s_owner, s_neighbour, s_cell_centres, s_cell_volumes, s_face_centres, s_face_areas, s_dummy.data());
    std::vector<double> s_bcv(s_bc_val_face, s_bc_val_face + 3 * nsf_a), s_dT(nsc, 0.0), s_fsi_pts_ref(3 * nsi), s_fsi_area0(nsi);
    auto s_cache = build_solid_wls_cache(s_mesh, s_bc_type_face, s_bcv.data());
    SolidMaterial mat{solid_cfg->young_modulus, solid_cfg->poisson_ratio, (solid_cfg->rho_solid > 0.0) ? solid_cfg->rho_solid : 1000.0, solid_cfg->alpha_thermal};
    std::vector<Vec3> s_u_n(nsc), s_v_n(nsc), s_a_n(nsc);
    for (size_t c = 0; c < nsc; ++c) {
        s_u_n[c] = {s_u_io[3 * c], s_u_io[3 * c + 1], s_u_io[3 * c + 2]};
        if (s_v_io) s_v_n[c] = {s_v_io[3 * c], s_v_io[3 * c + 1], s_v_io[3 * c + 2]};
        if (s_a_io) s_a_n[c] = {s_a_io[3 * c], s_a_io[3 * c + 1], s_a_io[3 * c + 2]};
    }
    std::vector<int64_t> s_fsi_sorted(nsi);
    for (size_t j = 0; j < nsi; ++j) {
        const int64_t of = s_fsi_face_ids[j]; if (of < 0 || of >= n_s_faces) return CFD_SOLVER_INVALID_ARGUMENT;
        s_fsi_sorted[j] = s_mesh.faces.orig_to_sorted[static_cast<size_t>(of)];
        s_fsi_pts_ref[3 * j] = s_face_centres[3 * of]; s_fsi_pts_ref[3 * j + 1] = s_face_centres[3 * of + 1]; s_fsi_pts_ref[3 * j + 2] = s_face_centres[3 * of + 2];
        s_fsi_area0[j] = std::max(s_mesh.faces.area_mag[static_cast<size_t>(s_fsi_sorted[j])], 1e-30);
    }
    const auto geo_ref = build_poly_mesh_geometry_and_dgcl(n_f_cells, n_f_faces, n_f_pts, f_owner, f_neighbour, f_face_pts_off, f_face_pts, f_pts_ref, f_pts_ref, nullptr, nullptr, 1.0, false, true);
    if (!geo_ref.valid) return CFD_SOLVER_DIVERGED;
    const int empty_ax = detect_empty_slab_axis(n_f_faces, patch_arr, pm, geo_ref.face_areas);
    std::vector<int64_t> f_fsi_orig, f_fsi_pt_ids; std::vector<double> f_fsi_pts_ref, f_fsi_pt_coords;
    for (int64_t f = 0; f < n_f_faces; ++f) if (is_fsi_face(pm, patch_arr[f], fsi_patch_id)) { f_fsi_orig.push_back(f); f_fsi_pts_ref.insert(f_fsi_pts_ref.end(), {geo_ref.face_centres[3 * f], geo_ref.face_centres[3 * f + 1], geo_ref.face_centres[3 * f + 2]}); }
    for (int64_t p = 0; p < n_f_pts; ++p) if (f_pt_bc_type[p] == 2) { f_fsi_pt_ids.push_back(p); f_fsi_pt_coords.insert(f_fsi_pt_coords.end(), {f_pts_ref[3 * p], f_pts_ref[3 * p + 1], f_pts_ref[3 * p + 2]}); }
    const size_t nfi = f_fsi_orig.size(); if (nfi == 0 || f_fsi_pt_ids.empty()) return CFD_SOLVER_INVALID_ARGUMENT;
    const auto h_face = build_dual_conservative_rbf_matrix(static_cast<int32_t>(nfi), static_cast<int32_t>(nsi), s_fsi_pts_ref.data(), f_fsi_pts_ref.data(), fsi_cfg->rbf_radius);
    const auto h_vert = build_dual_conservative_rbf_matrix(static_cast<int32_t>(f_fsi_pt_ids.size()), static_cast<int32_t>(nsi), s_fsi_pts_ref.data(), f_fsi_pt_coords.data(), fsi_cfg->rbf_radius);
    HarmonicLaplacianMeshSmoother smoother; smoother.build(n_f_pts, n_f_faces, f_face_pts_off, f_face_pts, f_pts_ref, f_pt_bc_type, fsi_cfg->ale_eps);

    std::vector<double> d_n(3 * nsi), d_k, r_prev(3 * nsi, 0.0), d_tilde(3 * nsi), r_curr(3 * nsi), dr(3 * nsi);
    extract_solid_fsi_face_disp(s_mesh, s_cache, mat, *solid_cfg, s_dT, s_u_n, s_u_n, s_v_n, s_a_n, s_fsi_sorted, d_n);
    auto clamp_empty_disp = [&](std::vector<double>& dv) { if (empty_ax >= 0) for (size_t j = 0; j < nsi; ++j) dv[3 * j + static_cast<size_t>(empty_ax)] = 0.0; };
    clamp_empty_disp(d_n); d_k = d_n;
    if (!steady_mode && s_v_io && step_index >= 1) {
        for (size_t j = 0; j < nsi; ++j) {
            const size_t p = static_cast<size_t>(s_mesh.faces.owner[static_cast<size_t>(s_fsi_sorted[j])]);
            d_k[3 * j] += flow_cfg->dt * s_v_n[p].x; d_k[3 * j + 1] += flow_cfg->dt * s_v_n[p].y; d_k[3 * j + 2] += flow_cfg->dt * s_v_n[p].z;
        }
        clamp_empty_disp(d_k);
    }
    const int max_fsi = (fsi_cfg->max_fsi_iters > 0) ? fsi_cfg->max_fsi_iters : 30;
    const double fsi_tol = (fsi_cfg->tol_rel > 0.0) ? fsi_cfg->tol_rel : 1e-5;
    double omega = std::clamp((fsi_cfg->omega_init > 0.0) ? fsi_cfg->omega_init : 0.25, 0.01, 1.0);
    std::vector<double> mx(nfp), my(nfp), mz(nfp), pts_np1(3 * nfp), f_fg, f_sg(3 * nsi), u_fg(3 * nfi);
    for (size_t p = 0; p < nfp; ++p) { mx[p] = f_pts_curr_io[3 * p] - f_pts_ref[3 * p]; my[p] = f_pts_curr_io[3 * p + 1] - f_pts_ref[3 * p + 1]; mz[p] = f_pts_curr_io[3 * p + 2] - f_pts_ref[3 * p + 2]; }
    AleFlowState fl_state{ux_n, uy_n, uz_n, p_n, {}}; AleFlowStats fl_stats; AlePolyGeoResult geo_best; FvmMeshLayout f_mesh_best;
    std::vector<Vec3> s_u_b = s_u_n, s_v_b = s_v_n, s_a_b = s_a_n; std::vector<Mat3> s_sig_b;
    double rel_r = 1.0, fd_g = 0.0, fl_g = 0.0, rbf_f = 0.0, rbf_w = 0.0;
    int fsi_its = 0, lin_tot = 0; bool fsi_conv = false;

    for (int k = 0; k < max_fsi; ++k) {
        fsi_its = k + 1;
        smooth_fsi_mesh_pts(h_vert, f_fsi_pt_ids, d_k, nsi, smoother, f_pts_ref, nfp, empty_ax, mx, my, mz, pts_np1);
        AlePolyGeoResult geo = build_poly_mesh_geometry_and_dgcl(n_f_cells, n_f_faces, n_f_pts, f_owner, f_neighbour,
            f_face_pts_off, f_face_pts, f_pts_curr_io, pts_np1.data(), f_vol_old, f_dV_prev, flow_cfg->dt, use_bdf2, steady_mode);
        if (!geo.valid && k == 0 && !steady_mode && s_v_io && step_index >= 1) {
            d_k = d_n; smooth_fsi_mesh_pts(h_vert, f_fsi_pt_ids, d_k, nsi, smoother, f_pts_ref, nfp, empty_ax, mx, my, mz, pts_np1);
            geo = build_poly_mesh_geometry_and_dgcl(n_f_cells, n_f_faces, n_f_pts, f_owner, f_neighbour,
                f_face_pts_off, f_face_pts, f_pts_curr_io, pts_np1.data(), f_vol_old, f_dV_prev, flow_cfg->dt, use_bdf2, steady_mode);
        }
        if (!geo.valid) return CFD_SOLVER_DIVERGED;
        try { f_mesh_best = build_fvm_mesh_layout(n_f_cells, n_f_faces, f_owner, f_neighbour, geo.cell_centres.data(), geo.cell_vol_np1.data(), geo.face_centres.data(), geo.face_areas.data(), patch_arr); }
        catch (...) { return CFD_SOLVER_DIVERGED; }
        if (k == 0) init_phi_fluid_from_state(f_mesh_best, f_phi_fluid_io, ux_n, uy_n, uz_n, fl_state.phi_fluid);
        const auto um_face = compute_um_faces(f_pts_prev, f_pts_curr_io, pts_np1.data());
        fl_stats = run_ale_flow_step(f_mesh_best, pm, *flow_cfg, geo.cell_vol_n,
            use_bdf2 ? std::vector<double>(f_vol_old, f_vol_old + nfc) : geo.cell_vol_n,
            ux_n, uy_n, uz_n, ux_o, uy_o, uz_o, geo.phi_mesh, um_face, use_bdf2, steady_mode, fsi_patch_id, empty_ax, fl_state);
        if (!fl_stats.ok) return CFD_SOLVER_DIVERGED;
        lin_tot += fl_stats.lin_iters;
        std::vector<int64_t> f_fsi_s(nfi);
        for (size_t i = 0; i < nfi; ++i) f_fsi_s[i] = f_mesh_best.faces.orig_to_sorted[static_cast<size_t>(f_fsi_orig[i])];
        compute_fsi_interface_forces(f_mesh_best, f_fsi_s, fl_state, fl_stats, um_face, steady_mode, flow_cfg->mu, f_fg, fd_g, fl_g);

        std::fill(f_sg.begin(), f_sg.end(), 0.0);
        for (size_t i = 0; i < nfi; ++i) {
            double ux = 0.0, uy = 0.0, uz = 0.0;
            for (size_t j = 0; j < nsi; ++j) {
                const double hij = h_face[i * nsi + j];
                ux += hij * d_k[3 * j]; uy += hij * d_k[3 * j + 1]; uz += hij * d_k[3 * j + 2];
                f_sg[3 * j] += hij * f_fg[3 * i]; f_sg[3 * j + 1] += hij * f_fg[3 * i + 1]; f_sg[3 * j + 2] += hij * f_fg[3 * i + 2];
            }
            u_fg[3 * i] = ux; u_fg[3 * i + 1] = uy; u_fg[3 * i + 2] = uz;
        }
        Vec3 sff{}, sfs{}; double wf = 0.0, ws = 0.0;
        for (size_t i = 0; i < nfi; ++i) { const Vec3 ff{f_fg[3 * i], f_fg[3 * i + 1], f_fg[3 * i + 2]}; sff += ff; wf += dot(Vec3{u_fg[3 * i], u_fg[3 * i + 1], u_fg[3 * i + 2]}, ff); }
        for (size_t j = 0; j < nsi; ++j) {
            const Vec3 fs{f_sg[3 * j], f_sg[3 * j + 1], f_sg[3 * j + 2]}; sfs += fs; ws += dot(Vec3{d_k[3 * j], d_k[3 * j + 1], d_k[3 * j + 2]}, fs);
            s_cache.face_bc_val[static_cast<size_t>(s_fsi_sorted[j])] = fs / s_fsi_area0[j];
        }
        rbf_f = norm(sfs - sff) / std::max(norm(sff), 1e-30); rbf_w = std::abs(wf - ws) / std::max(std::abs(wf), 1e-30);

        s_u_b = s_u_n; s_v_b = s_v_n; s_a_b = s_a_n;
        const auto s_st = solve_solid_fvm_system(s_mesh, s_cache, mat, *solid_cfg, s_dT, s_u_b, s_v_b, s_a_b, s_sig_b);
        lin_tot += s_st.linear_iters;
        if (!std::isfinite(s_st.rel_res) || (solid_cfg->material_model != SOLID_MAT_LINEAR_ELASTIC && s_st.min_det_F <= 0.0)) return CFD_SOLVER_DIVERGED;
        extract_solid_fsi_face_disp(s_mesh, s_cache, mat, *solid_cfg, s_dT, s_u_b, s_u_n, s_v_n, s_a_n, s_fsi_sorted, d_tilde);
        clamp_empty_disp(d_tilde);
        for (size_t i = 0; i < 3 * nsi; ++i) r_curr[i] = d_tilde[i] - d_k[i];
        rel_r = vec_norm_fp64(r_curr) / std::max(vec_norm_fp64(d_k), 1e-12);
        geo_best = std::move(geo);
        if (rel_r < fsi_tol && (!steady_mode || fl_stats.converged)) { fsi_conv = true; break; }
        if (k >= 1) { for (size_t i = 0; i < 3 * nsi; ++i) dr[i] = r_curr[i] - r_prev[i]; const double dr2 = vec_dot_fp64(dr, dr); if (dr2 > 1e-30) omega = std::clamp(-omega * vec_dot_fp64(r_prev, dr) / dr2, 0.01, 1.0); }
        for (size_t i = 0; i < 3 * nsi; ++i) d_k[i] += omega * r_curr[i];
        r_prev = r_curr;
    }

    std::copy(pts_np1.begin(), pts_np1.end(), f_pts_curr_io);
    commit_ale_flow_outputs(f_mesh_best, geo_best, fl_state, f_u_io, f_p_io, f_vol_curr_out, f_dV_curr_out, f_phi_fluid_io, f_phi_mesh_out);
    for (size_t c = 0; c < nsc; ++c) {
        s_u_io[3 * c] = s_u_b[c].x; s_u_io[3 * c + 1] = s_u_b[c].y; s_u_io[3 * c + 2] = s_u_b[c].z;
        if (s_v_io) { s_v_io[3 * c] = s_v_b[c].x; s_v_io[3 * c + 1] = s_v_b[c].y; s_v_io[3 * c + 2] = s_v_b[c].z; }
        if (s_a_io) { s_a_io[3 * c] = s_a_b[c].x; s_a_io[3 * c + 1] = s_a_b[c].y; s_a_io[3 * c + 2] = s_a_b[c].z; }
        if (s_sigma_out) { const auto& sg = s_sig_b[c]; s_sigma_out[6 * c] = sg(0, 0); s_sigma_out[6 * c + 1] = sg(1, 1); s_sigma_out[6 * c + 2] = sg(2, 2); s_sigma_out[6 * c + 3] = sg(0, 1); s_sigma_out[6 * c + 4] = sg(0, 2); s_sigma_out[6 * c + 5] = sg(1, 2); }
    }
    write_fsi_report_and_metrics(metrics_out, report_out, t0, geo_best.dgcl_err, geo_best.min_vol, rel_r, omega,
        fd_g, fl_g, rbf_f, rbf_w, fl_stats.u_max, fl_stats.div_max, fsi_its, fsi_conv, fl_stats.res_u, rel_r, lin_tot);
    return CFD_SOLVER_OK;
}

}  // namespace cfd_solver::solid_fsi
