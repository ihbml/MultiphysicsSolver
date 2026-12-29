#pragma once

#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"
#include "multiphase_vof.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::vof {

// Zero-fill Diagonal Incomplete LU (DILU / symmetric DIC) preconditioner on sorted CSR.
struct DiluPrecond {
    int n = 0;
    std::vector<double> inv_d;
    std::vector<int> diag_pos;
    bool spd_ok = true;

    void build(const linear::CSR<double>& a, const linear::SparsityMap& sp) {
        n = a.n; diag_pos = sp.diag_pos; spd_ok = true;
        inv_d.assign(static_cast<size_t>(n), 1.0);
        std::vector<double> dw(static_cast<size_t>(n), 1.0);
        for (int i = 0; i < n; ++i) dw[static_cast<size_t>(i)] = a.val[static_cast<size_t>(diag_pos[static_cast<size_t>(i)])];
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double aii = a.val[static_cast<size_t>(diag_pos[si])];
            double di = dw[si];
            if (!std::isfinite(di) || std::abs(di) < 1e-20 * std::max(std::abs(aii), 1e-30)) { di = (std::abs(aii) > 1e-30) ? aii : 1.0; spd_ok = false; }
            else if (di <= 0.0) spd_ok = false;
            const double id = 1.0 / di;
            inv_d[si] = id;
            for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) {
                const int j = a.col[static_cast<size_t>(k)];
                const double aij = a.val[static_cast<size_t>(k)];
                if (std::abs(aij) < 1e-300) continue;
                for (int jk = a.row[static_cast<size_t>(j)]; jk < diag_pos[static_cast<size_t>(j)]; ++jk) {
                    if (a.col[static_cast<size_t>(jk)] == i) { dw[static_cast<size_t>(j)] -= a.val[static_cast<size_t>(jk)] * id * aij; break; }
                }
            }
        }
    }

    void apply(const linear::CSR<double>& a, const std::vector<double>& r, std::vector<double>& z) const {
        z.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            double s = r[si];
            for (int k = a.row[si]; k < diag_pos[si]; ++k) s -= a.val[static_cast<size_t>(k)] * z[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            z[si] = s * inv_d[si];
        }
        for (int i = n - 1; i >= 0; --i) {
            const size_t si = static_cast<size_t>(i);
            double s = 0.0;
            for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) s += a.val[static_cast<size_t>(k)] * z[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            z[si] -= inv_d[si] * s;
        }
    }
};

struct VofLinearResult { int iterations = 0; bool converged = false; };

inline VofLinearResult solve_bicgstab_dilu(
    const linear::CSR<double>& a, const linear::SparsityMap& sp,
    const std::vector<double>& b, std::vector<double>& x, double tol = 1e-10, int max_iters = 200
) {
    VofLinearResult res;
    const size_t ns = static_cast<size_t>(a.n);
    DiluPrecond pre; pre.build(a, sp);
    std::vector<double> ax(ns), r(ns);
    a.multiply_into(x, ax);
    for (size_t i = 0; i < ns; ++i) r[i] = b[i] - ax[i];
    const double target = tol * std::max(tree_norm(b), 1e-30);
    if (tree_norm(r) <= target) { res.converged = true; return res; }
    std::vector<double> r0 = r, p(ns), v(ns), s(ns), t(ns), ph(ns), sh(ns);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    for (int it = 0; it < max_iters; ++it) {
        const double rho = tree_dot(r0, r);
        if (std::abs(rho) < 1e-300 || std::abs(omega) < 1e-300) break;
        const double beta = (rho / rho_old) * (alpha / omega);
        for (size_t i = 0; i < ns; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        pre.apply(a, p, ph); a.multiply_into(ph, v);
        const double den = tree_dot(r0, v);
        if (std::abs(den) < 1e-300) break;
        alpha = rho / den;
        for (size_t i = 0; i < ns; ++i) s[i] = r[i] - alpha * v[i];
        if (tree_norm(s) <= target) { for (size_t i = 0; i < ns; ++i) x[i] += alpha * ph[i]; res = {it + 1, true}; return res; }
        pre.apply(a, s, sh); a.multiply_into(sh, t);
        const double tt = tree_dot(t, t);
        if (tt < 1e-300) break;
        omega = tree_dot(t, s) / tt;
        for (size_t i = 0; i < ns; ++i) { x[i] += alpha * ph[i] + omega * sh[i]; r[i] = s[i] - omega * t[i]; }
        rho_old = rho; res.iterations = it + 1;
        if (tree_norm(r) <= target) { res.converged = true; return res; }
        if ((it & 15) == 15) { a.multiply_into(x, ax); for (size_t i = 0; i < ns; ++i) r[i] = b[i] - ax[i]; }
    }
    return res;
}

// Pure-FP64 DIC/DILU-PCG for symmetric positive definite p_rgh Poisson (immune to FP32 1000:1 cancellation)
inline VofLinearResult solve_pcg_dic(
    const linear::CSR<double>& a, const linear::SparsityMap& sp,
    const std::vector<double>& b, std::vector<double>& x, double tol = 1e-12, int max_iters = 800
) {
    VofLinearResult res;
    const size_t ns = static_cast<size_t>(a.n);
    DiluPrecond pre; pre.build(a, sp);
    std::vector<double> inv_jac(ns, 1.0);
    if (!pre.spd_ok) {
        for (size_t i = 0; i < ns; ++i) { const double d = a.val[static_cast<size_t>(sp.diag_pos[i])]; inv_jac[i] = (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0; }
    }
    auto apply_pc = [&](const std::vector<double>& rin, std::vector<double>& zout) {
        if (pre.spd_ok) pre.apply(a, rin, zout);
        else for (size_t i = 0; i < ns; ++i) zout[i] = rin[i] * inv_jac[i];
    };
    const double b_norm = tree_norm(b);
    if (b_norm <= 1e-300) { std::fill(x.begin(), x.end(), 0.0); res.converged = true; return res; }
    std::vector<double> ax(ns), r(ns), z(ns), p(ns), ap(ns);
    a.multiply_into(x, ax);
    for (size_t i = 0; i < ns; ++i) r[i] = b[i] - ax[i];
    const double target = tol * b_norm;
    if (tree_norm(r) <= target) { res.converged = true; return res; }
    apply_pc(r, z); p = z;
    double rz = tree_dot(r, z);
    if (rz <= 0.0 || !std::isfinite(rz)) return res;
    for (int it = 0; it < max_iters; ++it) {
        a.multiply_into(p, ap);
        const double pap = tree_dot(p, ap);
        if (pap <= 1e-300 || !std::isfinite(pap)) break;
        const double a_cg = rz / pap;
        for (size_t i = 0; i < ns; ++i) { x[i] += a_cg * p[i]; r[i] -= a_cg * ap[i]; }
        res.iterations = it + 1;
        if (tree_norm(r) <= target) { res.converged = true; break; }
        apply_pc(r, z);
        const double rz_new = tree_dot(r, z);
        if (rz_new <= 1e-300 || !std::isfinite(rz_new)) break;
        const double b_cg = rz_new / rz;
        for (size_t i = 0; i < ns; ++i) p[i] = z[i] + b_cg * p[i];
        rz = rz_new;
        if ((it % 40) == 39) {
            a.multiply_into(x, ax);
            for (size_t i = 0; i < ns; ++i) r[i] = b[i] - ax[i];
            if (tree_norm(r) <= target) { res.converged = true; break; }
            apply_pc(r, z); p = z; rz = tree_dot(r, z);
            if (rz <= 1e-300 || !std::isfinite(rz)) break;
        }
    }
    return res;
}

// Least-squares face-gradient reconstruction matching the p_rgh / dp_eq face stencil identically.
struct FaceReconstructOps {
    std::vector<std::array<double, 9>> inv_m;
    std::vector<Vec3> d_pn_hat;
    std::vector<double> d_pn_mag;

    void build(const FvmMeshLayout& mesh, const PatchMap& pm) {
        const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
        d_pn_hat.assign(static_cast<size_t>(nf), Vec3{});
        d_pn_mag.assign(static_cast<size_t>(nf), 1.0);
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb >= 0) {
                const Vec3 d = mesh.cell(nb) - mesh.cell(pn);
                const double dm = std::max(norm(d), 1e-30);
                d_pn_mag[sf] = dm; d_pn_hat[sf] = d / dm;
            } else {
                d_pn_mag[sf] = std::max(norm(mesh.fcenter(f) - mesh.cell(pn)), 1e-30);
                d_pn_hat[sf] = mesh.farea(f) / std::max(mesh.faces.area_mag[sf], 1e-30);
            }
        }
        inv_m.assign(static_cast<size_t>(nc), {});
        for (int64_t i = 0; i < nc; ++i) {
            double M[3][3]{}, minv[3][3]{};
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                if (mesh.faces.neighbor[sf] < 0) {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_EMPTY) continue;
                }
                const double w = mesh.faces.area_mag[sf];
                const double n3[3]{d_pn_hat[sf].x, d_pn_hat[sf].y, d_pn_hat[sf].z};
                for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) M[r][c] += w * n3[r] * n3[c];
            }
            const double eps = 1e-12 * std::max(M[0][0] + M[1][1] + M[2][2], 1e-30);
            for (int ax = 0; ax < 3; ++ax) {
                if (M[ax][ax] < eps) continue;
                double e[3]{0.0, 0.0, 0.0}, acp[3][3];
                e[ax] = 1.0;
                for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) acp[r][c] = M[r][c];
                const Vec3 col = ops::solve_3x3_regularized(acp, e);
                minv[0][ax] = col.x; minv[1][ax] = col.y; minv[2][ax] = col.z;
            }
            for (int r = 0; r < 3; ++r) if (M[r][r] < eps) minv[r][0] = minv[r][1] = minv[r][2] = 0.0;
            auto& dst = inv_m[static_cast<size_t>(i)];
            for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) dst[static_cast<size_t>(3 * r + c)] = minv[r][c];
        }
    }

    void reconstruct(const FvmMeshLayout& mesh, const PatchMap& pm, const std::vector<double>& dp_pn, std::vector<Vec3>& out) const {
        const int64_t nc = mesh.n_cells;
        out.assign(static_cast<size_t>(nc), Vec3{});
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (nc > 2048)
        for (int64_t i = 0; i < nc; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                double rhs[3]{0.0, 0.0, 0.0};
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                    if (mesh.faces.neighbor[sf] < 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_EMPTY) continue;
                    }
                    // Both dp_pn and d_pn_hat are oriented owner->neighbor; do NOT multiply by cell sign.
                    const double w = mesh.faces.area_mag[sf] * (dp_pn[sf] / d_pn_mag[sf]);
                    rhs[0] += w * d_pn_hat[sf].x; rhs[1] += w * d_pn_hat[sf].y; rhs[2] += w * d_pn_hat[sf].z;
                }
                const auto& m = inv_m[si];
                out[si] = {m[0] * rhs[0] + m[1] * rhs[1] + m[2] * rhs[2], m[3] * rhs[0] + m[4] * rhs[1] + m[5] * rhs[2], m[6] * rhs[0] + m[7] * rhs[1] + m[8] * rhs[2]};
            } catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("OpenMP failure in FaceReconstructOps::reconstruct");
    }
};

inline double limited_lu_dc(double m_orig, double phi_p, double phi_n, const Vec3& gp, const Vec3& gn, const Vec3& xfp, const Vec3& xfn) noexcept {
    const double phi_upw = (m_orig >= 0.0) ? phi_p : phi_n;
    const double phi_lu = (m_orig >= 0.0) ? (phi_p + dot(gp, xfp)) : (phi_n + dot(gn, xfn));
    return m_orig * (std::clamp(phi_lu, std::min(phi_p, phi_n), std::max(phi_p, phi_n)) - phi_upw);
}

// Coupled 2-phase variable-rho(alpha), mu(alpha) + balanced-force CSF + p_rgh PIMPLE solver
inline int32_t run_vof_pimple_solver(
    const FvmMeshLayout& mesh, const PatchMap& pm, const SolverVofConfigC& cfg,
    const double* patch_alpha_inlet, const double* exact_kappa_cell,
    int32_t n_steps, int32_t n_outer_in, int32_t n_corr_in, double max_alpha_co_in, double c_alpha_in,
    std::vector<double>& alpha, std::vector<double>& u_xyz, std::vector<double>& p_rgh,
    std::vector<double>& phi_orig, std::vector<double>& kappa_out, SolverReportC& report
) {
    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    const size_t ncs = static_cast<size_t>(nc), nfs = static_cast<size_t>(nf);
    const double dt = cfg.dt;
    if (!(dt > 0.0) || n_steps <= 0) return CFD_SOLVER_INVALID_ARGUMENT;

    const int n_outer = std::clamp(n_outer_in > 0 ? n_outer_in : 2, 1, 10);
    const int n_corr = std::clamp(n_corr_in > 0 ? n_corr_in : 2, 1, 8);
    const double max_alpha_co = (max_alpha_co_in > 0.0) ? max_alpha_co_in : 0.25;
    const double c_alpha = (c_alpha_in >= 0.0) ? c_alpha_in : 0.0;
    const double thinc_beta = (cfg.thinc_beta > 0.0) ? cfg.thinc_beta : 1.5;
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};

    const linear::SparsityMap sp = linear::build_cell_sparsity(mesh);
    const HFGrid2D hf_grid = build_hf_grid_2d(mesh);
    FaceReconstructOps recon; recon.build(mesh, pm);

    bool has_fixed_p = false;
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) { has_fixed_p = true; break; }
    }
    const int64_t p_anchor = 0;

    // Physical divergence guard reference scale (includes capillary & buoyancy scales)
    double h_min = 1e30, xmin = 1e30, xmax = -1e30, ymin = 1e30, ymax = -1e30, zmin = 1e30, zmax = -1e30;
    for (int64_t i = 0; i < nc; ++i) {
        const Vec3 p = mesh.cell(i);
        xmin = std::min(xmin, p.x); xmax = std::max(xmax, p.x); ymin = std::min(ymin, p.y); ymax = std::max(ymax, p.y);
        zmin = std::min(zmin, p.z); zmax = std::max(zmax, p.z);
        h_min = std::min(h_min, std::cbrt(std::max(mesh.volume[static_cast<size_t>(i)], 1e-30)));
    }
    const double l_dom = std::max({xmax - xmin, ymax - ymin, zmax - zmin, h_min});
    double u_scale = 1.0;
    for (const auto& bc : pm.patches) {
        if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL)
            u_scale = std::max(u_scale, std::hypot(bc.u_val[0], std::hypot(bc.u_val[1], bc.u_val[2])));
    }
    for (size_t i = 0; i < ncs; ++i) u_scale = std::max(u_scale, std::hypot(u_xyz[3 * i], std::hypot(u_xyz[3 * i + 1], u_xyz[3 * i + 2])));
    const double u_buoy = std::sqrt(std::max(norm(grav) * l_dom, 0.0));
    const double u_cap = (cfg.enable_csf && cfg.sigma > 0.0) ? std::sqrt(cfg.sigma / std::max(std::min(cfg.rho_l, cfg.rho_g) * h_min, 1e-30)) : 0.0;
    const double u_div_lim = std::max({100.0, 200.0 * u_scale, 50.0 * u_buoy, 50.0 * u_cap});

    std::vector<double> ux(ncs), uy(ncs), uz(ncs), rho(ncs), mu(ncs), rho_old(ncs), ux_old(ncs), uy_old(ncs), uz_old(ncs), alpha_old(ncs);
    std::vector<double> phi_old(nfs, 0.0), alpha_phi(nfs, 0.0), rho_phi(nfs, 0.0), dp_eq(nfs, 0.0), dp_prgh(nfs, 0.0), dp_imb(nfs, 0.0);
    std::vector<double> phi_hbya(nfs, 0.0), phi_star(nfs, 0.0), r_au(ncs, 1.0), a_p_vol(ncs, 1.0), a_diag(ncs, 1.0);
    std::vector<Vec3> grad_csf(ncs), grad_prgh(ncs), grad_imb(ncs), hbya(ncs);
    std::vector<uint8_t> has_kappa(ncs, exact_kappa_cell ? 1 : 0);
    std::vector<double> kappa(ncs, 0.0);
    if (exact_kappa_cell) kappa.assign(exact_kappa_cell, exact_kappa_cell + nc);

    double mass0 = 0.0, p_abs_sum = 0.0, u_abs_sum = 0.0;
    for (size_t i = 0; i < ncs; ++i) {
        alpha[i] = std::clamp(alpha[i], 0.0, 1.0);
        ux[i] = u_xyz[3 * i + 0]; uy[i] = u_xyz[3 * i + 1]; uz[i] = u_xyz[3 * i + 2];
        rho[i] = alpha[i] * cfg.rho_l + (1.0 - alpha[i]) * cfg.rho_g;
        mu[i] = alpha[i] * cfg.mu_l + (1.0 - alpha[i]) * cfg.mu_g;
        mass0 += alpha[i] * mesh.volume[i];
        p_abs_sum += std::abs(p_rgh[i]);
        u_abs_sum += std::abs(ux[i]) + std::abs(uy[i]) + std::abs(uz[i]);
    }

    double phi_abs_sum = 0.0;
    for (size_t f = 0; f < nfs; ++f) phi_abs_sum += std::abs(phi_orig[f]);
    if (phi_abs_sum == 0.0) {
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f), orig = static_cast<size_t>(mesh.faces.orig_face_id[sf]);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb >= 0) {
                const double b = mesh.faces.beta[sf];
                phi_orig[orig] = dot(Vec3{ux[pn], uy[pn], uz[pn]} * (1.0 - b) + Vec3{ux[nb], uy[nb], uz[nb]} * b, mesh.farea(f));
            } else {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi < 0) continue;
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL) phi_orig[orig] = dot({bc.u_val[0], bc.u_val[1], bc.u_val[2]}, mesh.farea(f));
                else if (bc.bc_type == BC_OUTLET_PRESSURE) phi_orig[orig] = dot({ux[pn], uy[pn], uz[pn]}, mesh.farea(f));
            }
        }
    }

    auto make_u_bc = [&](int comp) {
        return [&, comp](int64_t ff, double v, double& ov) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(ff)];
            if (pi < 0) { ov = v; return ops::ScalarBcKind::neumann_zero; }
            const auto& bc = pm.patches[static_cast<size_t>(pi)];
            if (bc.bc_type == BC_EMPTY) { ov = v; return ops::ScalarBcKind::empty; }
            if (bc.bc_type == BC_WALL_NOSLIP) { ov = 0.0; return ops::ScalarBcKind::dirichlet; }
            if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL) { ov = bc.u_val[comp]; return ops::ScalarBcKind::dirichlet; }
            if (bc.bc_type == BC_SYMMETRY) {
                const Vec3 nf_v = mesh.farea(ff) / std::max(mesh.faces.area_mag[static_cast<size_t>(ff)], 1e-30);
                const double nc_v = (comp == 0) ? nf_v.x : ((comp == 1) ? nf_v.y : nf_v.z);
                if (std::abs(nc_v) > 0.5) { ov = 0.0; return ops::ScalarBcKind::dirichlet; }
                ov = v; return ops::ScalarBcKind::symmetry;
            }
            ov = v; return ops::ScalarBcKind::neumann_zero;
        };
    };

    // Pre-balance p_rgh to hydrostatic + Laplace equilibrium when starting from rest with p_rgh == 0
    if (p_abs_sum == 0.0 && u_abs_sum == 0.0 && !has_fixed_p) {
        if (!exact_kappa_cell && cfg.enable_csf) kappa = compute_csf_curvature(mesh, alpha, hf_grid.valid ? &hf_grid : nullptr, &has_kappa);
        balanced_force_csf_prgh_projection(mesh, sp, alpha, kappa, cfg, p_rgh, nullptr, &has_kappa);
    }

    linear::CSR<double> umat = sp.create_zero_matrix(), pmat = sp.create_zero_matrix();
    std::vector<double> bx(ncs), by(ncs), bz(ncs), prhs(ncs), bx_base(ncs), by_base(ncs), bz_base(ncs), sym_dx(ncs), sym_dy(ncs), sym_dz(ncs);
    int total_lin_iters = 0, total_p_solves = 0;
    double final_co = 0.0, last_res_u = 0.0, last_res_p = 0.0, last_max_cont = 0.0;
    auto face_r_au = [&](size_t spn, size_t snb, double beta) noexcept {
        return 1.0 / std::max((1.0 - beta) * a_p_vol[spn] + beta * a_p_vol[snb], 1e-30);
    };

    for (int32_t step = 0; step < n_steps; ++step) {
        alpha_old = alpha; rho_old = rho; ux_old = ux; uy_old = uy; uz_old = uz; phi_old = phi_orig;
        for (int outer = 0; outer < n_outer; ++outer) {
            const std::vector<double> ux_prev = ux, uy_prev = uy, uz_prev = uz, p_prev = p_rgh;

            // 1. Sub-cycled VOF transport (maxAlphaCo <= 0.25) -> exact consistent rhoPhi
            alpha = alpha_old;
            const auto adv_st = advect_vof_thinc_mules_ex(
                mesh, phi_orig.data(), dt, thinc_beta, cfg.advection_mode, cfg.mules_iters, alpha,
                static_cast<int32_t>(pm.patches.size()), pm.patches.empty() ? nullptr : pm.patches.data(),
                patch_alpha_inlet, max_alpha_co, c_alpha, alpha_phi.data());
            final_co = adv_st.max_co;
            const double drho = cfg.rho_l - cfg.rho_g;
            for (int64_t f = 0; f < nf; ++f) {
                const size_t orig = static_cast<size_t>(mesh.faces.orig_face_id[static_cast<size_t>(f)]);
                rho_phi[orig] = alpha_phi[orig] * drho + phi_orig[orig] * cfg.rho_g;
            }
            for (size_t i = 0; i < ncs; ++i) {
                const double ac = std::clamp(alpha[i], 0.0, 1.0);
                rho[i] = ac * cfg.rho_l + (1.0 - ac) * cfg.rho_g;
                mu[i] = ac * cfg.mu_l + (1.0 - ac) * cfg.mu_g;
            }

            // 2. Curvature (2D Height-Function on slab meshes, 3D quartic/k_div fallback) & face dp_eq
            if (!exact_kappa_cell && cfg.enable_csf) kappa = compute_csf_curvature(mesh, alpha, hf_grid.valid ? &hf_grid : nullptr, &has_kappa);
            for (int64_t f = 0; f < nf; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb < 0) { dp_eq[sf] = dp_prgh[sf] = 0.0; continue; }
                const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                const double kap_f = face_interp_kappa(pn, nb, mesh.faces.beta[sf], alpha, kappa, &has_kappa);
                dp_eq[sf] = (cfg.enable_csf ? (cfg.sigma * kap_f * (alpha[snb] - alpha[spn])) : 0.0) - dot(grav, mesh.fcenter(f)) * (rho[snb] - rho[spn]);
                dp_prgh[sf] = p_rgh[snb] - p_rgh[spn];
            }
            recon.reconstruct(mesh, pm, dp_eq, grad_csf);
            recon.reconstruct(mesh, pm, dp_prgh, grad_prgh);

            // 3. Implicit viscous + convective momentum predictor (DILU-BiCGSTAB)
            const auto gux = ops::compute_gradients_wls(mesh, ux, make_u_bc(0));
            const auto guy = ops::compute_gradients_wls(mesh, uy, make_u_bc(1));
            const auto guz = ops::compute_gradients_wls(mesh, uz, make_u_bc(2));
            std::fill(umat.val.begin(), umat.val.end(), 0.0);
            for (int64_t i = 0; i < nc; ++i) {
                const size_t si = static_cast<size_t>(i);
                const double v_i = std::max(mesh.volume[si], 1e-30);
                double diag = rho[si] * v_i / dt;
                double rhx = (rho_old[si] * v_i / dt) * ux_old[si], rhy = (rho_old[si] * v_i / dt) * uy_old[si], rhz = (rho_old[si] * v_i / dt) * uz_old[si];
                double sdx = 0.0, sdy = 0.0, sdz = 0.0;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f), orig = static_cast<size_t>(mesh.faces.orig_face_id[sf]);
                    const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const Vec3 s_out = mesh.farea(f) * sgn;
                    if (((pn == i) ? nb : pn) >= 0) {
                        const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                        const double beta = mesh.faces.beta[sf], mu_f = harmonic_kappa(mu[spn], mu[snb], beta);
                        const double diff_f = mu_f * mesh.faces.alpha[sf], m_orig = rho_phi[orig], mf_out = sgn * m_orig;
                        diag += diff_f + std::max(mf_out, 0.0);
                        umat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -(diff_f + std::max(-mf_out, 0.0));
                        const Vec3 xfp = mesh.fcenter(f) - mesh.cell(pn), xfn = mesh.fcenter(f) - mesh.cell(nb);
                        rhx -= sgn * limited_lu_dc(m_orig, ux[spn], ux[snb], gux[spn], gux[snb], xfp, xfn);
                        rhy -= sgn * limited_lu_dc(m_orig, uy[spn], uy[snb], guy[spn], guy[snb], xfp, xfn);
                        rhz -= sgn * limited_lu_dc(m_orig, uz[spn], uz[snb], guz[spn], guz[snb], xfp, xfn);
                        const Vec3 gxf = gux[spn] * (1.0 - beta) + gux[snb] * beta, gyf = guy[spn] * (1.0 - beta) + guy[snb] * beta, gzf = guz[spn] * (1.0 - beta) + guz[snb] * beta;
                        rhx += mu_f * (gxf.x * s_out.x + gyf.x * s_out.y + gzf.x * s_out.z);
                        rhy += mu_f * (gxf.y * s_out.x + gyf.y * s_out.y + gzf.y * s_out.z);
                        rhz += mu_f * (gxf.z * s_out.x + gyf.z * s_out.y + gzf.z * s_out.z);
                    } else {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                        if (bt == BC_EMPTY) continue;
                        const double diff_f = mu[si] * mesh.faces.alpha[sf];
                        if (bt == BC_WALL_NOSLIP) diag += diff_f;
                        else if (bt == BC_MOVING_WALL) {
                            const auto& bc = pm.patches[static_cast<size_t>(pi)];
                            diag += diff_f; rhx += diff_f * bc.u_val[0]; rhy += diff_f * bc.u_val[1]; rhz += diff_f * bc.u_val[2];
                        } else if (bt == BC_INLET_VELOCITY) {
                            const auto& bc = pm.patches[static_cast<size_t>(pi)];
                            const double mf_out = sgn * rho_phi[orig], cin = diff_f + std::max(-mf_out, 0.0);
                            diag += diff_f + std::max(mf_out, 0.0); rhx += cin * bc.u_val[0]; rhy += cin * bc.u_val[1]; rhz += cin * bc.u_val[2];
                        } else if (bt == BC_OUTLET_PRESSURE) {
                            const double mf_out = sgn * rho_phi[orig], cback = std::max(-mf_out, 0.0);
                            diag += std::max(mf_out, 0.0); rhx += cback * ux[si]; rhy += cback * uy[si]; rhz += cback * uz[si];
                        } else if (bt == BC_SYMMETRY) {
                            ops::Vec3T<double> d_im{}, d_ex{};
                            ops::symmetry_vector_diffusion_split<double>(mu[si], ops::Vec3T<double>(s_out), ops::Vec3T<double>(mesh.fcenter(f) - mesh.cell(i)), ops::Vec3T<double>(ux[si], uy[si], uz[si]), d_im, d_ex);
                            sdx += d_im.x; sdy += d_im.y; sdz += d_im.z; rhx += d_ex.x; rhy += d_ex.y; rhz += d_ex.z;
                        }
                    }
                }
                a_diag[si] = std::max(diag, 1e-30); a_p_vol[si] = a_diag[si] / v_i; r_au[si] = v_i / a_diag[si];
                sym_dx[si] = sdx; sym_dy[si] = sdy; sym_dz[si] = sdz;
                umat.val[static_cast<size_t>(sp.diag_pos[si])] = a_diag[si];
                bx_base[si] = rhx; by_base[si] = rhy; bz_base[si] = rhz;
                bx[si] = rhx + (grad_csf[si].x - grad_prgh[si].x) * v_i;
                by[si] = rhy + (grad_csf[si].y - grad_prgh[si].y) * v_i;
                bz[si] = rhz + (grad_csf[si].z - grad_prgh[si].z) * v_i;
            }
            auto solve_comp = [&](const std::vector<double>& sd, const std::vector<double>& rhs, std::vector<double>& u_c) {
                for (size_t i = 0; i < ncs; ++i) umat.val[static_cast<size_t>(sp.diag_pos[i])] = a_diag[i] + sd[i];
                total_lin_iters += solve_bicgstab_dilu(umat, sp, rhs, u_c, 1e-10, 200).iterations;
                for (size_t i = 0; i < ncs; ++i) umat.val[static_cast<size_t>(sp.diag_pos[i])] = a_diag[i];
            };
            solve_comp(sym_dx, bx, ux); solve_comp(sym_dy, by, uy); solve_comp(sym_dz, bz, uz);

            // 4. PISO p_rgh Pressure-Correction Loop (consistent harmonic rAU_f + ddtCorr + flux-consistent U)
            for (int corr = 0; corr < n_corr; ++corr) {
                for (int64_t i = 0; i < nc; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    double hx = bx_base[si], hy = by_base[si], hz = bz_base[si];
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k), sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                        const int64_t other = (mesh.faces.owner[sf] == i) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                        if (other < 0) continue;
                        const double a_ij = umat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])];
                        const size_t so = static_cast<size_t>(other);
                        hx -= a_ij * ux[so]; hy -= a_ij * uy[so]; hz -= a_ij * uz[so];
                    }
                    hbya[si] = {hx / std::max(a_diag[si] + sym_dx[si], 1e-30), hy / std::max(a_diag[si] + sym_dy[si], 1e-30), hz / std::max(a_diag[si] + sym_dz[si], 1e-30)};
                }
                for (int64_t f = 0; f < nf; ++f) {
                    const size_t sf = static_cast<size_t>(f), orig = static_cast<size_t>(mesh.faces.orig_face_id[sf]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const Vec3 s_f = mesh.farea(f);
                    if (nb >= 0) {
                        const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                        const double beta = mesh.faces.beta[sf], r_au_f = face_r_au(spn, snb, beta);
                        const double rho_f = (1.0 - beta) * rho_old[spn] + beta * rho_old[snb];
                        const Vec3 hb_f = hbya[spn] * (1.0 - beta) + hbya[snb] * beta;
                        const Vec3 uo_f = Vec3{ux_old[spn], uy_old[spn], uz_old[spn]} * (1.0 - beta) + Vec3{ux_old[snb], uy_old[snb], uz_old[snb]} * beta;
                        phi_hbya[sf] = dot(hb_f, s_f) + r_au_f * (rho_f / dt) * (phi_old[orig] - dot(uo_f, s_f));
                        phi_star[sf] = phi_hbya[sf] + r_au_f * mesh.faces.alpha[sf] * dp_eq[sf];
                    } else {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                        if (bt == BC_INLET_VELOCITY || bt == BC_MOVING_WALL) {
                            const auto& bc = pm.patches[static_cast<size_t>(pi)];
                            phi_hbya[sf] = dot({bc.u_val[0], bc.u_val[1], bc.u_val[2]}, s_f);
                        } else if (bt == BC_OUTLET_PRESSURE) phi_hbya[sf] = dot(hbya[static_cast<size_t>(pn)], s_f);
                        else phi_hbya[sf] = 0.0;
                        phi_star[sf] = phi_hbya[sf];
                    }
                }
                std::fill(pmat.val.begin(), pmat.val.end(), 0.0);
                std::fill(prhs.begin(), prhs.end(), 0.0);
                for (int64_t i = 0; i < nc; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    double diag = 0.0, rhs_i = 0.0;
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k), sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        rhs_i -= sgn * phi_star[sf];
                        if (((pn == i) ? nb : pn) >= 0) {
                            const double coeff = face_r_au(static_cast<size_t>(pn), static_cast<size_t>(nb), mesh.faces.beta[sf]) * mesh.faces.alpha[sf];
                            diag += coeff; pmat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -coeff;
                        } else {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                                const double coeff = r_au[si] * mesh.faces.alpha[sf];
                                diag += coeff; rhs_i += coeff * pm.patches[static_cast<size_t>(pi)].p_val;
                            }
                        }
                    }
                    pmat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag, 1e-30);
                    prhs[si] = rhs_i;
                }
                if (!has_fixed_p) {
                    const size_t sa = static_cast<size_t>(p_anchor);
                    for (int k = pmat.row[sa]; k < pmat.row[sa + 1]; ++k) pmat.val[static_cast<size_t>(k)] = 0.0;
                    pmat.val[static_cast<size_t>(sp.diag_pos[sa])] = 1.0; prhs[sa] = cfg.p_ref;
                    for (int64_t i = 0; i < nc; ++i) {
                        if (i == p_anchor) continue;
                        for (int k = pmat.row[static_cast<size_t>(i)]; k < pmat.row[static_cast<size_t>(i + 1)]; ++k)
                            if (pmat.col[static_cast<size_t>(k)] == static_cast<int>(p_anchor)) { prhs[static_cast<size_t>(i)] -= pmat.val[static_cast<size_t>(k)] * cfg.p_ref; pmat.val[static_cast<size_t>(k)] = 0.0; }
                    }
                }
                auto prep = solve_pcg_dic(pmat, sp, prhs, p_rgh, 1e-12, 800);
                total_lin_iters += prep.iterations; ++total_p_solves;
                if (!prep.converged) {
                    auto arep = linear::solve_pressure_system(pmat, prhs, 0, 1e-12, 400);
                    total_lin_iters += arep.iterations;
                    if (is_all_finite(arep.x)) p_rgh = std::move(arep.x);
                }
                for (int64_t f = 0; f < nf; ++f) {
                    const size_t sf = static_cast<size_t>(f), orig = static_cast<size_t>(mesh.faces.orig_face_id[sf]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    if (nb >= 0) {
                        const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                        dp_prgh[sf] = p_rgh[snb] - p_rgh[spn];
                        phi_orig[orig] = phi_star[sf] - face_r_au(spn, snb, mesh.faces.beta[sf]) * mesh.faces.alpha[sf] * dp_prgh[sf];
                        dp_imb[sf] = ((phi_orig[orig] - phi_hbya[sf]) / std::max(mesh.faces.area_mag[sf], 1e-30)) * recon.d_pn_mag[sf];
                    } else {
                        dp_prgh[sf] = dp_imb[sf] = 0.0;
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE)
                            phi_orig[orig] = phi_star[sf] - r_au[static_cast<size_t>(pn)] * mesh.faces.alpha[sf] * (pm.patches[static_cast<size_t>(pi)].p_val - p_rgh[static_cast<size_t>(pn)]);
                        else phi_orig[orig] = phi_star[sf];
                    }
                }
                recon.reconstruct(mesh, pm, dp_imb, grad_imb);
                for (size_t i = 0; i < ncs; ++i) { ux[i] = hbya[i].x + grad_imb[i].x; uy[i] = hbya[i].y + grad_imb[i].y; uz[i] = hbya[i].z + grad_imb[i].z; }
            }

            double du2 = 0.0, u2 = 0.0, dp2 = 0.0, p2 = 0.0;
            bool bad = false;
            for (size_t i = 0; i < ncs; ++i) {
                if (!std::isfinite(alpha[i]) || !std::isfinite(ux[i]) || !std::isfinite(uy[i]) || !std::isfinite(uz[i]) || !std::isfinite(p_rgh[i]) ||
                    alpha[i] < -1e-5 || alpha[i] > 1.0 + 1e-5) { bad = true; break; }
                const double um = std::hypot(ux[i], std::hypot(uy[i], uz[i]));
                if (um > u_div_lim) { bad = true; break; }
                du2 += (ux[i] - ux_prev[i]) * (ux[i] - ux_prev[i]) + (uy[i] - uy_prev[i]) * (uy[i] - uy_prev[i]) + (uz[i] - uz_prev[i]) * (uz[i] - uz_prev[i]);
                u2 += um * um; dp2 += (p_rgh[i] - p_prev[i]) * (p_rgh[i] - p_prev[i]); p2 += p_rgh[i] * p_rgh[i];
            }
            if (bad) {
                report = SolverReportC{}; report.status = CFD_SOLVER_DIVERGED; report.iterations = step + 1;
                report.pressure_solves = total_p_solves; report.linear_iters_total = total_lin_iters; report.final_cfl = final_co;
                return CFD_SOLVER_DIVERGED;
            }
            last_res_u = std::sqrt(du2) / std::max(std::sqrt(u2), 1e-12);
            last_res_p = std::sqrt(dp2) / std::max(std::sqrt(p2), 1e-12);
        }
    }

    double mass1 = 0.0;
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        mass1 += alpha[si] * mesh.volume[si];
        double div_i = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            div_i += static_cast<double>(mesh.cell_faces.signs[sk]) * phi_orig[static_cast<size_t>(mesh.faces.orig_face_id[static_cast<size_t>(mesh.cell_faces.faces[sk])])];
        }
        last_max_cont = std::max(last_max_cont, std::abs(div_i));
    }
    for (size_t i = 0; i < ncs; ++i) { u_xyz[3 * i + 0] = ux[i]; u_xyz[3 * i + 1] = uy[i]; u_xyz[3 * i + 2] = uz[i]; }
    kappa_out = kappa;
    report = SolverReportC{};
    report.status = CFD_SOLVER_OK; report.iterations = n_steps; report.converged = 1;
    report.pressure_solves = total_p_solves; report.linear_iters_total = total_lin_iters;
    report.residual_u = last_res_u; report.residual_p = last_res_p;
    report.max_continuity_err = last_max_cont; report.mass_imbalance = std::abs(mass1 - mass0); report.final_cfl = final_co;
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver::vof
