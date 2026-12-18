#pragma once
#include "opt_brinkman_forward.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace cfd_solver::opt {

// Holomorphic C^inf utilities (safe for double and std::complex<double>).
template <typename S> inline S safe_pow(const S& x, double p) {
    if (p == 0.0) return S(1.0);
    if (p == 1.0) return x;
    if (p == 2.0) return x * x;
    if (p == 3.0) return x * x * x;
    if (p == 4.0) { const S x2 = x * x; return x2 * x2; }
    return (to_real(x) > 0.0) ? cs_exp(S(p) * cs_log(x)) : S(0.0);
}
inline double safe_pow_deriv(double x, double p) noexcept {
    if (p == 0.0) return 0.0;
    if (p == 1.0) return 1.0;
    if (p == 2.0) return 2.0 * x;
    if (p == 3.0) return 3.0 * x * x;
    if (p == 4.0) return 4.0 * x * x * x;
    return (x > 0.0) ? p * std::pow(x, p - 1.0) : 0.0;
}
template <typename S> inline S smooth_ext(const S& a, const S& b, double e, bool is_max) {
    const S d = a - b; const double dr = to_real(d);
    if (dr > 1e9 * e) return is_max ? a : b;
    if (dr < -1e9 * e) return is_max ? b : a;
    const S r = cs_sqrt(d * d + S(e * e)), corr = S(0.5 * e * e) / ((dr >= 0.0) ? (r + d) : (r - d));
    return is_max ? (((dr >= 0.0) ? a : b) + corr) : (((dr >= 0.0) ? b : a) - corr);
}
template <typename S> inline S smooth_max(const S& a, const S& b, double e) { return smooth_ext(a, b, e, true); }
template <typename S> inline S smooth_min(const S& a, const S& b, double e) { return smooth_ext(a, b, e, false); }
template <typename S> inline S safe_tanh(const S& x) {
    using std::tanh; const double r = to_real(x);
    return (r > 18.0) ? S(1.0) : ((r < -18.0) ? S(-1.0) : tanh(x));
}

// ============================================================================
// Part A: Virtual Connectivity Diffusion Field + Exact Discrete IFT Adjoint.
// ============================================================================
struct ConnectivityConfig {
    int32_t mode = 0, max_cg_iters = 4000;  // mode 0: solid island, 1: trapped fluid
    double d_min = 1e-5, d_max = 1.0, p_interp = 3.0, ks_rho = 20.0, phi_limit = 1.0, cg_tol = 1e-13;
};
struct ConnectivityReport {
    int32_t cg_iters = 0, converged = 0;
    double rel_res = 0.0, phi_max = 0.0, phi_ks = 0.0, g_conn = 0.0;
};

template <typename S> struct ConnSystem {
    int nc = 0;
    std::vector<uint8_t> is_dirichlet;
    std::vector<double> bnd_area_over_d;
    std::vector<S> chi, diff, q, val, diag;
    std::vector<int> row_ptr, col_idx;
    void spmv(const std::vector<S>& x, std::vector<S>& y) const {
        y.assign(nc, S(0));
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (nc > 4096)
        for (int i = 0; i < nc; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try { S s{0}; for (int p = row_ptr[i]; p < row_ptr[i + 1]; ++p) s += val[p] * x[col_idx[p]]; y[i] = s; }
            catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("conn_spmv OpenMP failure");
    }
};

template <typename S>
inline void build_conn_system(const OptMeshView<S>& mesh, const std::vector<S>& gamma_bar,
                              const ConnectivityConfig& cfg, ConnSystem<S>& sys) {
    const int nc = mesh.n_cells, nf = mesh.n_faces, nint = mesh.n_internal_faces;
    sys.nc = nc; sys.is_dirichlet.assign(nf, 0); sys.bnd_area_over_d.assign(nf, 0.0);
    bool any_anchor = false; int first_patch = -1;
    for (int f = nint; f < nf; ++f) {
        const int p = mesh.face_patch[f]; const int32_t bc = mesh.patches[p].bc_type;
        if (first_patch < 0 && bc != BC_EMPTY) first_patch = p;
        const bool hit = (cfg.mode == 0) ? (bc == BC_WALL_NOSLIP || bc == BC_MOVING_WALL)
                                         : (bc == BC_INLET_VELOCITY || bc == BC_OUTLET_PRESSURE);
        if (hit) { sys.is_dirichlet[f] = 1; any_anchor = true; }
    }
    if (!any_anchor && first_patch >= 0) {
        for (int f = nint; f < nf; ++f) if (mesh.face_patch[f] == first_patch) { sys.is_dirichlet[f] = 1; any_anchor = true; }
    }
    if (!any_anchor) throw std::invalid_argument("Connectivity diffusion has no anchor patch");
    sys.chi.resize(nc); sys.diff.resize(nc); sys.q.resize(nc);
    const S d_min(cfg.d_min), d_span(cfg.d_max - cfg.d_min);
    for (int c = 0; c < nc; ++c) {
        const S ch = (cfg.mode == 0) ? (S(1.0) - gamma_bar[c]) : gamma_bar[c];
        sys.chi[c] = ch; sys.diff[c] = d_min + d_span * safe_pow(ch, cfg.p_interp); sys.q[c] = mesh.cell_volume[c] * ch;
    }
    for (int f = nint; f < nf; ++f) if (sys.is_dirichlet[f]) {
        const auto d = mesh.face_centroid[f] - mesh.cell_centroid[mesh.face_owner[f]];
        const double rx = to_real(d.x), ry = to_real(d.y), rz = to_real(d.z);
        sys.bnd_area_over_d[f] = to_real(mesh.face_area[f]) / std::max(std::sqrt(rx * rx + ry * ry + rz * rz), 1e-15);
    }
    sys.row_ptr.assign(nc + 1, 0); sys.col_idx.clear(); sys.val.clear(); sys.diag.assign(nc, S(0));
    sys.col_idx.reserve(mesh.cell_face_csr.face_idx.size() + nc); sys.val.reserve(mesh.cell_face_csr.face_idx.size() + nc);
    for (int c = 0; c < nc; ++c) {
        S dsum{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k], nbr = mesh.cell_face_csr.nbr[k];
            if (nbr >= 0) {
                const S beta = mesh.face_beta[f], omb = S(1.0) - beta;
                const S D0 = sys.diff[mesh.face_owner[f]], D1 = sys.diff[mesh.face_nbr[f]];
                const S trans = ((D0 * D1) / (omb * D1 + beta * D0)) * mesh.face_e_over_d[f];
                sys.col_idx.push_back(nbr); sys.val.push_back(-trans); dsum += trans;
            } else if (sys.is_dirichlet[f]) dsum += sys.diff[c] * S(sys.bnd_area_over_d[f]);
        }
        if (to_real(dsum) <= 0.0) throw std::invalid_argument("Connectivity matrix has non-positive diagonal");
        sys.col_idx.push_back(c); sys.val.push_back(dsum); sys.diag[c] = dsum;
        sys.row_ptr[c + 1] = static_cast<int>(sys.col_idx.size());
    }
}

template <typename S>
inline int solve_conn_pcg(const ConnSystem<S>& sys, const std::vector<S>& rhs, std::vector<S>& x,
                          double tol, int max_iters, double& rel_res_out, bool& converged_out) {
    const int n = sys.nc; x.assign(n, S(0));
    const double br = real_l2_norm(rhs), bi = imag_l2_norm(rhs);
    if (br <= 1e-300 && bi <= 1e-300) { rel_res_out = 0.0; converged_out = true; return 0; }
    auto is_conv = [&](const std::vector<S>& rv) {
        const double rr = real_l2_norm(rv), ri = imag_l2_norm(rv);
        rel_res_out = (br > 0.0) ? (rr / br) : rr;
        if (rr > tol * std::max(br, 1e-300)) return false;
        if constexpr (kIsComplexV<S>) { if (ri > tol * std::max(bi, 1e-30 * br)) return false; }
        return true;
    };
    std::vector<S> r = rhs, z(n), p(n), q(n), ax(n);
    for (int i = 0; i < n; ++i) { z[i] = r[i] / sys.diag[i]; p[i] = z[i]; }
    S rz = bilinear_dot(r, z);
    const int cap = (max_iters > 0) ? max_iters : std::max(4000, 12 * n);
    converged_out = false; int it = 0;
    for (; it < cap; ++it) {
        sys.spmv(p, q); const S pq = bilinear_dot(p, q);
        if (std::abs(to_real(pq)) <= 1e-300) break;
        const S alpha = rz / pq;
        for (int i = 0; i < n; ++i) { x[i] += alpha * p[i]; r[i] -= alpha * q[i]; }
        if ((it + 1) % 50 == 0) { sys.spmv(x, ax); for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i]; }
        if (is_conv(r)) { ++it; converged_out = true; break; }
        for (int i = 0; i < n; ++i) z[i] = r[i] / sys.diag[i];
        const S rz_new = bilinear_dot(r, z);
        if (std::abs(to_real(rz)) <= 1e-300) break;
        const S beta = rz_new / rz;
        for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        rz = rz_new;
    }
    if (!converged_out) { sys.spmv(x, ax); for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i]; converged_out = is_conv(r); }
    return it;
}

template <typename S>
inline void eval_conn_ks(const OptMeshView<S>& mesh, const std::vector<S>& phi, const ConnectivityConfig& cfg,
                         double& phi_max_out, S& phi_ks_out, S& g_conn_out,
                         std::type_identity_t<std::vector<S>>* dg_dphi = nullptr) {
    const int nc = mesh.n_cells;
    double v_tot = 0.0, pmax = to_real(phi[0]);
    for (int c = 0; c < nc; ++c) { v_tot += to_real(mesh.cell_volume[c]); pmax = std::max(pmax, to_real(phi[c])); }
    const S rho(cfg.ks_rho), inv_lim(1.0 / std::max(cfg.phi_limit, 1e-30));
    std::vector<S> w_exp(nc); S sum_e{0};
    for (int c = 0; c < nc; ++c) {
        w_exp[c] = (mesh.cell_volume[c] / S(v_tot)) * cs_exp(rho * (phi[c] - S(pmax))); sum_e += w_exp[c];
    }
    phi_max_out = pmax; phi_ks_out = S(pmax) + cs_log(sum_e) / rho; g_conn_out = phi_ks_out * inv_lim - S(1.0);
    if (dg_dphi) { dg_dphi->resize(nc); const S sc = inv_lim / sum_e; for (int c = 0; c < nc; ++c) (*dg_dphi)[c] = sc * w_exp[c]; }
}

inline void eval_connectivity(const OptMeshView<double>& mesh, const std::vector<double>& gamma_bar,
                              const ConnectivityConfig& cfg, double* phi_out, double* dg_dgamma_out,
                              ConnectivityReport* rep_out) {
    const int nc = mesh.n_cells, nf = mesh.n_faces, nint = mesh.n_internal_faces;
    if (static_cast<int>(gamma_bar.size()) != nc) throw std::invalid_argument("gamma_bar size mismatch");
    ConnSystem<double> sys; build_conn_system(mesh, gamma_bar, cfg, sys);
    std::vector<double> phi, dg_dphi; double rel_res = 0.0; bool ok = false;
    const int iters = solve_conn_pcg(sys, sys.q, phi, cfg.cg_tol, cfg.max_cg_iters, rel_res, ok);
    double phi_max = 0.0, phi_ks = 0.0, g_conn = 0.0;
    eval_conn_ks(mesh, phi, cfg, phi_max, phi_ks, g_conn, dg_dgamma_out ? &dg_dphi : nullptr);
    if (phi_out) std::copy(phi.begin(), phi.end(), phi_out);
    auto mv_omp = [&](int count, auto&& fn) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (count > 1024)
        for (int idx = 0; idx < count; ++idx) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try { fn(idx); } catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("eval_connectivity OpenMP failure");
    };
    if (dg_dgamma_out) {
        std::vector<double> lam, fbar_d0(nf, 0.0), fbar_d1(nf, 0.0); double adj_res = 0.0; bool adj_ok = false;
        solve_conn_pcg(sys, dg_dphi, lam, cfg.cg_tol, cfg.max_cg_iters, adj_res, adj_ok); ok = ok && adj_ok;
        mv_omp(nf, [&](int f) {
            if (f < nint) {
                const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
                const double beta = mesh.face_beta[f], omb = 1.0 - beta, D0 = sys.diff[c0], D1 = sys.diff[c1];
                const double den = omb * D1 + beta * D0, inv2 = 1.0 / (den * den);
                const double bar_Df = -(lam[c0] - lam[c1]) * mesh.face_e_over_d[f] * (phi[c0] - phi[c1]);
                fbar_d0[f] = bar_Df * (omb * D1 * D1) * inv2; fbar_d1[f] = bar_Df * (beta * D0 * D0) * inv2;
            } else if (sys.is_dirichlet[f]) fbar_d0[f] = -lam[mesh.face_owner[f]] * sys.bnd_area_over_d[f] * phi[mesh.face_owner[f]];
        });
        const double s_chi = (cfg.mode == 0) ? -1.0 : 1.0, d_span = cfg.d_max - cfg.d_min;
        mv_omp(nc, [&](int c) {
            double bar_Dc = 0.0;
            for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k)
                bar_Dc += (mesh.cell_face_csr.sign[k] > 0) ? fbar_d0[mesh.cell_face_csr.face_idx[k]] : fbar_d1[mesh.cell_face_csr.face_idx[k]];
            dg_dgamma_out[c] = (bar_Dc * d_span * safe_pow_deriv(sys.chi[c], cfg.p_interp) + lam[c] * mesh.cell_volume[c]) * s_chi;
        });
    }
    if (rep_out) *rep_out = {iters, ok ? 1 : 0, rel_res, phi_max, phi_ks, g_conn};
}

inline double verify_connectivity_complex_step(const OptMeshView<double>& mesh,
                                               const std::vector<double>& gamma_bar, const ConnectivityConfig& cfg) {
    using C = std::complex<double>;
    const int nc = mesh.n_cells;
    ConnectivityConfig vcfg = cfg;
    vcfg.cg_tol = std::min(cfg.cg_tol, 1e-14);
    vcfg.max_cg_iters = std::max(cfg.max_cg_iters, std::max(8000, 16 * nc));
    std::vector<double> phi(nc), dg_adj(nc);
    eval_connectivity(mesh, gamma_bar, vcfg, phi.data(), dg_adj.data(), nullptr);
    const auto cmesh = mesh.cast_scalar<C>();
    constexpr double h = 1e-30;
    const int n_probes = std::min(nc, 128); double max_diff = 0.0;
    for (int pi = 0; pi < n_probes; ++pi) {
        const int idx = (n_probes == nc) ? pi : (pi * (nc - 1)) / std::max(1, n_probes - 1);
        std::vector<C> gc(nc), cphi;
        for (int c = 0; c < nc; ++c) gc[c] = C(gamma_bar[c], (c == idx) ? h : 0.0);
        ConnSystem<C> csys; build_conn_system(cmesh, gc, vcfg, csys);
        double cres = 0.0; bool cok = false;
        solve_conn_pcg(csys, csys.q, cphi, vcfg.cg_tol, vcfg.max_cg_iters, cres, cok);
        double pmax_c = 0.0; C pks_c{0}, g_c{0};
        eval_conn_ks(cmesh, cphi, vcfg, pmax_c, pks_c, g_c);
        max_diff = std::max(max_diff, std::abs(dg_adj[idx] - g_c.imag() / h));
    }
    return max_diff;
}

// ============================================================================
// Part B: Brinkman-Consistent k-omega SST + Exact Discrete IFT Adjoint.
// ============================================================================
struct BrinkmanSstConfig {
    int32_t max_newton_iters = 40, max_lin_iters = 200;
    double rho = 1.0, nu = 1e-3, alpha_turb_max = 1e4, q_turb = 0.1, omega_wall = 1e3;
    double k_inlet = 1e-2, omega_inlet = 10.0, y_wall_min = 1e-4;
    double tol_primal = 1e-12, tol_adjoint = 1e-12, w_k_obj = 1.0, w_nut_obj = 1.0;
};
struct BrinkmanSstReport {
    int32_t newton_iters = 0, primal_converged = 0, adjoint_converged = 0;
    double primal_res = 0.0, adjoint_res = 0.0, objective = 0.0;
    double k_solid_ratio = 0.0, omega_solid_ratio = 0.0, nut_solid_max = 0.0;  // gamma<0.05: max|k|/k_in, mean(w)/w_wall, max|nu_t|
};

namespace sst_detail {
constexpr double kBetaStar = 0.09, kA1 = 0.31, kSigK1 = 0.85, kSigK2 = 1.0;
constexpr double kSigW1 = 0.50, kSigW2 = 0.856, kBeta1 = 0.075, kBeta2 = 0.0828, kGamma1 = 5.0 / 9.0, kGamma2 = 0.44;

struct SstMeshCtx {
    int nc = 0, nf = 0, nint = 0; double eps_upw = 1e-6, v_tot = 1.0;
    std::vector<double> y_w, s_mag, mdot;
    std::vector<std::vector<int>> dep_u, dep_g, color_u_cells, color_g_cells;
    std::vector<int> row_ptr, col_idx, diag_ptr;
};

inline void build_cpr_coloring(const std::vector<std::vector<int>>& dep, std::vector<std::vector<int>>& out) {
    const int nc = static_cast<int>(dep.size());
    std::vector<int> col(nc, -1), mark(nc, -1); int n_col = 0;
    for (int c = 0; c < nc; ++c) {
        for (int r : dep[c]) for (int c2 : dep[r]) if (col[c2] >= 0) mark[col[c2]] = c;
        int ch = 0; while (ch < n_col && mark[ch] == c) ++ch;
        if (ch == n_col) ++n_col;
        col[c] = ch;
    }
    out.assign(n_col, {}); for (int c = 0; c < nc; ++c) out[col[c]].push_back(c);
}

inline SstMeshCtx build_sst_mesh_ctx(const OptMeshView<double>& mesh, const double* u_field, const BrinkmanSstConfig& cfg) {
    SstMeshCtx ctx; ctx.nc = mesh.n_cells; ctx.nf = mesh.n_faces; ctx.nint = mesh.n_internal_faces; ctx.v_tot = 0.0;
    for (int c = 0; c < ctx.nc; ++c) ctx.v_tot += mesh.cell_volume[c];
    std::vector<int> walls;
    for (int f = ctx.nint; f < ctx.nf; ++f) {
        const int32_t bc = mesh.patches[mesh.face_patch[f]].bc_type;
        if (bc == BC_WALL_NOSLIP || bc == BC_MOVING_WALL) walls.push_back(f);
    }
    ctx.y_w.resize(ctx.nc); const double y_fl = std::max(cfg.y_wall_min, 1e-8);
    for (int c = 0; c < ctx.nc; ++c) {
        if (walls.empty()) { ctx.y_w[c] = std::max(0.1, y_fl); continue; }
        double best2 = std::numeric_limits<double>::max();
        for (int f : walls) { const auto d = mesh.face_centroid[f] - mesh.cell_centroid[c]; best2 = std::min(best2, dot3(d, d)); }
        ctx.y_w[c] = std::max(std::sqrt(best2), y_fl);
    }
    std::vector<double> u(ctx.nc), v(ctx.nc), w(ctx.nc), bu(ctx.nf, 0.0), bv(ctx.nf, 0.0), bw(ctx.nf, 0.0);
    for (int c = 0; c < ctx.nc; ++c) { u[c] = u_field[3 * c]; v[c] = u_field[3 * c + 1]; w[c] = u_field[3 * c + 2]; }
    for (int f = ctx.nint; f < ctx.nf; ++f) {
        const int c0 = mesh.face_owner[f]; const auto& p = mesh.patches[mesh.face_patch[f]];
        if (p.bc_type == BC_INLET_VELOCITY || p.bc_type == BC_MOVING_WALL) { bu[f] = p.u_val[0]; bv[f] = p.u_val[1]; bw[f] = p.u_val[2]; }
        else if (p.bc_type == BC_OUTLET_PRESSURE || p.bc_type == BC_SYMMETRY || p.bc_type == BC_EMPTY) { bu[f] = u[c0]; bv[f] = v[c0]; bw[f] = w[c0]; }
    }
    std::vector<Vec3T<double>> gu, gv, gw;
    mesh.compute_wls_gradient(u, bu, gu); mesh.compute_wls_gradient(v, bv, gv); mesh.compute_wls_gradient(w, bw, gw);
    ctx.s_mag.resize(ctx.nc);
    for (int c = 0; c < ctx.nc; ++c) {
        const double sxy = 0.5 * (gu[c].y + gv[c].x), sxz = 0.5 * (gu[c].z + gw[c].x), syz = 0.5 * (gv[c].z + gw[c].y);
        ctx.s_mag[c] = std::sqrt(2.0 * (gu[c].x * gu[c].x + gv[c].y * gv[c].y + gw[c].z * gw[c].z + 2.0 * (sxy * sxy + sxz * sxz + syz * syz)) + 1e-24);
    }
    ctx.mdot.assign(ctx.nf, 0.0); double sum_m = 0.0;
    for (int f = 0; f < ctx.nint; ++f) {
        const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f]; const double b = mesh.face_beta[f], omb = 1.0 - b;
        ctx.mdot[f] = cfg.rho * dot3({b * u[c0] + omb * u[c1], b * v[c0] + omb * v[c1], b * w[c0] + omb * w[c1]}, mesh.face_area_vec[f]);
        sum_m += std::abs(ctx.mdot[f]);
    }
    for (int f = ctx.nint; f < ctx.nf; ++f) {
        const auto& p = mesh.patches[mesh.face_patch[f]];
        if (p.bc_type == BC_INLET_VELOCITY) ctx.mdot[f] = cfg.rho * dot3({p.u_val[0], p.u_val[1], p.u_val[2]}, mesh.face_area_vec[f]);
        else if (p.bc_type == BC_OUTLET_PRESSURE) { const int c0 = mesh.face_owner[f]; ctx.mdot[f] = cfg.rho * dot3({u[c0], v[c0], w[c0]}, mesh.face_area_vec[f]); }
    }
    ctx.eps_upw = 1e-6 * std::max(1e-3, (ctx.nint > 0) ? (sum_m / ctx.nint) : 1.0);
    // gamma is 1-hop; U is 2-hop (WLS grad feeds cd_kw/F1/F2/nu_t on neighbor cells).
    ctx.dep_g.resize(ctx.nc); ctx.dep_u.resize(ctx.nc);
    for (int c = 0; c < ctx.nc; ++c) {
        auto& d = ctx.dep_g[c]; d.push_back(c);
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k)
            if (mesh.cell_face_csr.nbr[k] >= 0) d.push_back(mesh.cell_face_csr.nbr[k]);
        std::sort(d.begin(), d.end()); d.erase(std::unique(d.begin(), d.end()), d.end());
    }
    for (int c = 0; c < ctx.nc; ++c) {
        auto& d = ctx.dep_u[c];
        for (int n1 : ctx.dep_g[c]) d.insert(d.end(), ctx.dep_g[n1].begin(), ctx.dep_g[n1].end());
        std::sort(d.begin(), d.end()); d.erase(std::unique(d.begin(), d.end()), d.end());
    }
    build_cpr_coloring(ctx.dep_g, ctx.color_g_cells); build_cpr_coloring(ctx.dep_u, ctx.color_u_cells);
    ctx.row_ptr.assign(ctx.nc + 1, 0); ctx.diag_ptr.assign(ctx.nc, -1);
    for (int c = 0; c < ctx.nc; ++c) {
        for (int col : ctx.dep_u[c]) { if (col == c) ctx.diag_ptr[c] = static_cast<int>(ctx.col_idx.size()); ctx.col_idx.push_back(col); }
        ctx.row_ptr[c + 1] = static_cast<int>(ctx.col_idx.size());
    }
    return ctx;
}

template <typename S> struct SstCellState {
    S k_pos{0}, w_pos{0}, f1{0}, f2{0}, sig_k{0}, sig_w{0}, beta_c{0}, gam_c{0}, cd_kw{0}, nu_t_unit{0}, nu_t{0}, mu_k{0}, mu_w{0};
};
template <typename S>
inline SstCellState<S> eval_sst_cell(const S& kc, const S& wc, const Vec3T<S>& gkc, const Vec3T<S>& gwc,
                                     const S& gc, double y_w, double s_mag, const BrinkmanSstConfig& cfg) {
    SstCellState<S> st;
    st.k_pos = smooth_max(kc, S(1e-12), 1e-12); st.w_pos = smooth_max(wc, S(1e-6), 1e-6);
    st.cd_kw = smooth_max(S(2.0 * cfg.rho * kSigW2) * dot3(gkc, gwc) / st.w_pos, S(1e-10), 1e-10);
    const S t1 = cs_sqrt(st.k_pos) / (S(kBetaStar * y_w) * st.w_pos);
    const S t2 = S(500.0 * cfg.nu / (y_w * y_w)) / st.w_pos;
    const S t3 = S(4.0 * cfg.rho * kSigW2 / (y_w * y_w)) * st.k_pos / st.cd_kw;
    const S arg1 = smooth_min(smooth_min(smooth_max(t1, t2, 1e-6), t3, 1e-3), S(10.0), 0.2), a1_2 = arg1 * arg1;
    st.f1 = safe_tanh(a1_2 * a1_2);
    const S arg2 = smooth_min(smooth_max(S(2.0) * t1, t2, 1e-6), S(10.0), 0.2);
    st.f2 = safe_tanh(arg2 * arg2);
    const S omf1 = S(1.0) - st.f1;
    st.sig_k = st.f1 * S(kSigK1) + omf1 * S(kSigK2); st.sig_w = st.f1 * S(kSigW1) + omf1 * S(kSigW2);
    st.beta_c = st.f1 * S(kBeta1) + omf1 * S(kBeta2); st.gam_c = st.f1 * S(kGamma1) + omf1 * S(kGamma2);
    st.nu_t_unit = (S(kA1) * st.k_pos) / smooth_max(S(kA1) * st.w_pos, S(s_mag) * st.f2, 1e-8);
    st.nu_t = gc * st.nu_t_unit;
    st.mu_k = S(cfg.rho) * (S(cfg.nu) + st.sig_k * st.nu_t); st.mu_w = S(cfg.rho) * (S(cfg.nu) + st.sig_w * st.nu_t);
    return st;
}

template <typename S>
inline void sst_unpack_and_grad(const OptMeshView<S>& mesh, const SstMeshCtx& ctx, const std::vector<S>& U,
                                const BrinkmanSstConfig& cfg, std::vector<S>& kc, std::vector<S>& wc,
                                std::vector<Vec3T<S>>& gk, std::vector<Vec3T<S>>& gw) {
    kc.resize(ctx.nc); wc.resize(ctx.nc); std::vector<S> bk(ctx.nf, S(0)), bw(ctx.nf, S(0));
    for (int c = 0; c < ctx.nc; ++c) { kc[c] = U[2 * c]; wc[c] = U[2 * c + 1]; }
    for (int f = ctx.nint; f < ctx.nf; ++f) {
        const int c0 = mesh.face_owner[f]; const int32_t bc = mesh.patches[mesh.face_patch[f]].bc_type;
        if (bc == BC_INLET_VELOCITY) { bk[f] = S(cfg.k_inlet); bw[f] = S(cfg.omega_inlet); }
        else if (bc == BC_OUTLET_PRESSURE || bc == BC_SYMMETRY || bc == BC_EMPTY) { bk[f] = kc[c0]; bw[f] = wc[c0]; }
        else { bk[f] = S(0); bw[f] = S(cfg.omega_wall); }
    }
    mesh.compute_wls_gradient(kc, bk, gk); mesh.compute_wls_gradient(wc, bw, gw);
}

template <typename S>
inline void eval_sst_residual(const OptMeshView<S>& mesh, const SstMeshCtx& ctx, const std::vector<S>& U,
                              const std::vector<S>& gamma_bar, const BrinkmanSstConfig& cfg,
                              std::vector<S>& R, std::type_identity_t<std::vector<S>>* nut_out = nullptr) {
    const int nc = ctx.nc, nf = ctx.nf, nint = ctx.nint; R.resize(2 * nc);
    std::vector<S> kc, wc, fk(nf, S(0)), fw(nf, S(0)); std::vector<Vec3T<S>> gk, gw;
    sst_unpack_and_grad(mesh, ctx, U, cfg, kc, wc, gk, gw);
    std::vector<SstCellState<S>> st(nc); if (nut_out) nut_out->resize(nc);
    auto par = [&](int count, int thresh, auto&& fn) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (count > thresh)
        for (int i = 0; i < count; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try { fn(i); } catch (...) { failed.store(true, std::memory_order_relaxed); }
        }
        if (failed.load()) throw std::runtime_error("eval_sst_residual OpenMP failure");
    };
    par(nc, 512, [&](int c) {
        st[c] = eval_sst_cell(kc[c], wc[c], gk[c], gw[c], gamma_bar[c], ctx.y_w[c], ctx.s_mag[c], cfg);
        if (nut_out) (*nut_out)[c] = st[c].nu_t;
    });
    par(nf, 1024, [&](int f) {
        const S mdot(ctx.mdot[f]), E_d = mesh.face_e_over_d[f]; const Vec3T<S>& T_f = mesh.face_T[f];
        if (f < nint) {
            const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f]; const S beta = mesh.face_beta[f], omb = S(1.0) - beta;
            const S mk0 = st[c0].mu_k, mk1 = st[c1].mu_k, mw0 = st[c0].mu_w, mw1 = st[c1].mu_w;
            const S mkf = (mk0 * mk1) / (omb * mk1 + beta * mk0), mwf = (mw0 * mw1) / (omb * mw1 + beta * mw0);
            const S am = cs_smooth_abs(mdot, ctx.eps_upw);
            fk[f] = S(0.5) * mdot * (kc[c0] + kc[c1]) - S(0.5) * am * (kc[c1] - kc[c0]) - mkf * (E_d * (kc[c1] - kc[c0]) + dot3(beta * gk[c0] + omb * gk[c1], T_f));
            fw[f] = S(0.5) * mdot * (wc[c0] + wc[c1]) - S(0.5) * am * (wc[c1] - wc[c0]) - mwf * (E_d * (wc[c1] - wc[c0]) + dot3(beta * gw[c0] + omb * gw[c1], T_f));
        } else {
            const int c0 = mesh.face_owner[f]; const int32_t bc = mesh.patches[mesh.face_patch[f]].bc_type;
            if (bc == BC_INLET_VELOCITY) {
                fk[f] = mdot * S(cfg.k_inlet) - st[c0].mu_k * (E_d * (S(cfg.k_inlet) - kc[c0]) + dot3(gk[c0], T_f));
                fw[f] = mdot * S(cfg.omega_inlet) - st[c0].mu_w * (E_d * (S(cfg.omega_inlet) - wc[c0]) + dot3(gw[c0], T_f));
            } else if (bc == BC_OUTLET_PRESSURE) { fk[f] = mdot * kc[c0]; fw[f] = mdot * wc[c0]; }
            else if (bc != BC_SYMMETRY && bc != BC_EMPTY) {
                fk[f] = -st[c0].mu_k * (E_d * (-kc[c0]) + dot3(gk[c0], T_f));
                fw[f] = -st[c0].mu_w * (E_d * (S(cfg.omega_wall) - wc[c0]) + dot3(gw[c0], T_f));
            }
        }
    });
    const S rho(cfg.rho), a_max(cfg.alpha_turb_max), q_t(cfg.q_turb), w_wall(cfg.omega_wall);
    par(nc, 512, [&](int c) {
        S rk{0}, rw{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k]; const S sgn(static_cast<double>(mesh.cell_face_csr.sign[k]));
            rk += sgn * fk[f]; rw += sgn * fw[f];
        }
        const S V = mesh.cell_volume[c], g = gamma_bar[c];
        const S alpha_t = a_max * (S(1.0) - g) / (S(1.0) + q_t * g), s2 = S(ctx.s_mag[c] * ctx.s_mag[c]);
        const S dk = S(kBetaStar) * st[c].k_pos * st[c].w_pos, pk = g * smooth_min(st[c].nu_t_unit * s2, S(10.0) * dk, 1e-12);
        const S den_w = smooth_max(S(kA1) * st[c].w_pos, S(ctx.s_mag[c]) * st[c].f2, 1e-8);
        const S pw = st[c].gam_c * g * smooth_min(s2, S(10.0 * kBetaStar / kA1) * st[c].w_pos * den_w, 1e-12);
        const S dw = st[c].beta_c * st[c].w_pos * st[c].w_pos, cd_src = g * (S(1.0) - st[c].f1) * st[c].cd_kw;
        R[2 * c + 0] = rk + V * (rho * (dk - pk) + alpha_t * kc[c]);
        R[2 * c + 1] = rw + V * (rho * (dw - pw) - cd_src + alpha_t * (wc[c] - w_wall));
    });
}

template <typename S>
inline S eval_sst_objective(const OptMeshView<S>& mesh, const SstMeshCtx& ctx, const std::vector<S>& U,
                            const std::vector<S>& gamma_bar, const BrinkmanSstConfig& cfg,
                            std::type_identity_t<std::vector<S>>* jc_out = nullptr) {
    std::vector<S> kc, wc; std::vector<Vec3T<S>> gk, gw;
    sst_unpack_and_grad(mesh, ctx, U, cfg, kc, wc, gk, gw);
    if (jc_out) jc_out->resize(ctx.nc);
    S total{0};
    for (int c = 0; c < ctx.nc; ++c) {
        const auto st = eval_sst_cell(kc[c], wc[c], gk[c], gw[c], gamma_bar[c], ctx.y_w[c], ctx.s_mag[c], cfg);
        const S V = mesh.cell_volume[c];
        const S jc = S(cfg.w_k_obj / ctx.v_tot) * V * kc[c] * kc[c] + S(cfg.w_nut_obj / ctx.v_tot) * V * st.nu_t * st.nu_t;
        if (jc_out) (*jc_out)[c] = jc;
        total += jc;
    }
    return total;
}

using M2 = std::array<double, 4>;
inline M2 inv2(const M2& a) noexcept {
    const double det = a[0] * a[3] - a[1] * a[2], sc = std::abs(a[0] * a[3]) + std::abs(a[1] * a[2]) + 1e-30;
    if (std::abs(det) > 1e-18 * sc) { const double iv = 1.0 / det; return {a[3] * iv, -a[1] * iv, -a[2] * iv, a[0] * iv}; }
    return {1.0 / (std::abs(a[0]) > 1e-30 ? a[0] : 1e-30), 0.0, 0.0, 1.0 / (std::abs(a[3]) > 1e-30 ? a[3] : 1e-30)};
}
inline M2 mul2(const M2& a, const M2& b) noexcept {
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}

struct Block2CSR {
    int nc = 0; const std::vector<int>* rp = nullptr; const std::vector<int>* ci = nullptr; const std::vector<int>* dp = nullptr;
    std::vector<M2> val, lu, dinv;
    void init(const SstMeshCtx& ctx) { nc = ctx.nc; rp = &ctx.row_ptr; ci = &ctx.col_idx; dp = &ctx.diag_ptr; val.assign(ci->size(), {}); }
    void spmv(const std::vector<double>& x, std::vector<double>& y, bool tr) const {
        y.assign(2 * nc, 0.0);
        for (int r = 0; r < nc; ++r) for (int p = (*rp)[r]; p < (*rp)[r + 1]; ++p) {
            const int c = (*ci)[p]; const auto& b = val[p];
            if (!tr) { y[2 * r] += b[0] * x[2 * c] + b[1] * x[2 * c + 1]; y[2 * r + 1] += b[2] * x[2 * c] + b[3] * x[2 * c + 1]; }
            else { y[2 * c] += b[0] * x[2 * r] + b[2] * x[2 * r + 1]; y[2 * c + 1] += b[1] * x[2 * r] + b[3] * x[2 * r + 1]; }
        }
    }
    void factorize_ilu0() {
        lu = val; dinv.resize(nc);
        for (int i = 0; i < nc; ++i) {
            for (int p = (*rp)[i]; p < (*dp)[i]; ++p) {
                const int k = (*ci)[p]; lu[p] = mul2(lu[p], dinv[k]);
                for (int q = (*dp)[k] + 1; q < (*rp)[k + 1]; ++q)
                    for (int s = p + 1; s < (*rp)[i + 1]; ++s) if ((*ci)[s] == (*ci)[q]) {
                        const M2 pr = mul2(lu[p], lu[q]); for (int m = 0; m < 4; ++m) lu[s][m] -= pr[m]; break;
                    }
            }
            dinv[i] = inv2(lu[(*dp)[i]]);
        }
    }
    void apply_ilu0(const std::vector<double>& b, std::vector<double>& x, bool tr) const {
        x = b;
        auto sub = [&](int row, int col, const M2& a) {
            x[2 * row] -= a[0] * x[2 * col] + (tr ? a[2] : a[1]) * x[2 * col + 1];
            x[2 * row + 1] -= (tr ? a[1] : a[2]) * x[2 * col] + a[3] * x[2 * col + 1];
        };
        auto inv_m = [&](int i) {
            const auto& d = dinv[i]; const double s0 = x[2 * i], s1 = x[2 * i + 1];
            x[2 * i] = d[0] * s0 + (tr ? d[2] : d[1]) * s1; x[2 * i + 1] = (tr ? d[1] : d[2]) * s0 + d[3] * s1;
        };
        if (!tr) {
            for (int i = 0; i < nc; ++i) for (int p = (*rp)[i]; p < (*dp)[i]; ++p) sub(i, (*ci)[p], lu[p]);
            for (int i = nc - 1; i >= 0; --i) { for (int p = (*dp)[i] + 1; p < (*rp)[i + 1]; ++p) sub(i, (*ci)[p], lu[p]); inv_m(i); }
        } else {
            for (int i = 0; i < nc; ++i) { inv_m(i); for (int p = (*dp)[i] + 1; p < (*rp)[i + 1]; ++p) sub((*ci)[p], i, lu[p]); }
            for (int i = nc - 1; i >= 0; --i) for (int p = (*rp)[i]; p < (*dp)[i]; ++p) sub((*ci)[p], i, lu[p]);
        }
    }
    bool solve_dense_lu(const std::vector<double>& rhs, std::vector<double>& x, bool tr) const {
        const int n = 2 * nc; std::vector<double> A(static_cast<size_t>(n) * n, 0.0), bv = rhs;
        for (int r = 0; r < nc; ++r) for (int p = (*rp)[r]; p < (*rp)[r + 1]; ++p) {
            const int c = (*ci)[p], rr = tr ? c : r, cc = tr ? r : c; const auto& b = val[p];
            A[(2 * rr) * n + 2 * cc] = b[0]; A[(2 * rr) * n + 2 * cc + 1] = tr ? b[2] : b[1];
            A[(2 * rr + 1) * n + 2 * cc] = tr ? b[1] : b[2]; A[(2 * rr + 1) * n + 2 * cc + 1] = b[3];
        }
        for (int k = 0; k < n; ++k) {
            int piv = k; double mx = std::abs(A[k * n + k]);
            for (int r = k + 1; r < n; ++r) if (std::abs(A[r * n + k]) > mx) { mx = std::abs(A[r * n + k]); piv = r; }
            if (mx <= 1e-300) return false;
            if (piv != k) { for (int c = k; c < n; ++c) std::swap(A[k * n + c], A[piv * n + c]); std::swap(bv[k], bv[piv]); }
            const double iv = 1.0 / A[k * n + k];
            for (int r = k + 1; r < n; ++r) {
                const double f = A[r * n + k] * iv;
                for (int c = k + 1; c < n; ++c) A[r * n + c] -= f * A[k * n + c];
                bv[r] -= f * bv[k];
            }
        }
        x.assign(n, 0.0);
        for (int i = n - 1; i >= 0; --i) {
            double s = bv[i]; for (int j = i + 1; j < n; ++j) s -= A[i * n + j] * x[j]; x[i] = s / A[i * n + i];
        }
        return true;
    }
    bool solve(const std::vector<double>& rhs, std::vector<double>& x, bool tr,
               double tol, int max_iters, double* rel_res_out = nullptr) const {
        const int n = 2 * nc; x.assign(n, 0.0); const double bn = real_l2_norm(rhs);
        if (bn <= 1e-300) { if (rel_res_out) *rel_res_out = 0.0; return true; }
        std::vector<double> rhs_u(n), xs(n, 0.0), ax, r(n);
        for (int i = 0; i < n; ++i) rhs_u[i] = rhs[i] / bn;
        auto mv = [&](const std::vector<double>& v, std::vector<double>& y) { spmv(v, y, tr); };
        auto pc = [&](const std::vector<double>& b, std::vector<double>& z) { apply_ilu0(b, z, tr); };
        gmres_solve(n, mv, pc, rhs_u, xs, tol, std::max(20, max_iters), std::min(60, std::max(10, max_iters)));
        for (int i = 0; i < n; ++i) x[i] = xs[i] * bn;
        spmv(x, ax, tr); for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
        double rel = real_l2_norm(r) / bn;
        if (rel > tol && nc <= 160 && solve_dense_lu(rhs, x, tr)) {
            spmv(x, ax, tr); for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i]; rel = real_l2_norm(r) / bn;
        }
        if (rel_res_out) *rel_res_out = rel;
        return rel <= tol;
    }
};

inline void assemble_sst_jacobian_cs(const OptMeshView<std::complex<double>>& cmesh, const SstMeshCtx& ctx,
                                     const std::vector<double>& U, const std::vector<double>& gamma_bar,
                                     const BrinkmanSstConfig& cfg, Block2CSR& J) {
    using C = std::complex<double>; constexpr double h = 1e-30; const int nc = ctx.nc; J.init(ctx);
    std::vector<C> gc(nc), Uc(2 * nc), Rc;
    for (int c = 0; c < nc; ++c) gc[c] = C(gamma_bar[c], 0.0);
    for (const auto& group : ctx.color_u_cells) for (int m = 0; m < 2; ++m) {
        for (int c = 0; c < nc; ++c) { Uc[2 * c] = C(U[2 * c], 0.0); Uc[2 * c + 1] = C(U[2 * c + 1], 0.0); }
        for (int c : group) Uc[2 * c + m] = C(U[2 * c + m], h);
        eval_sst_residual(cmesh, ctx, Uc, gc, cfg, Rc);
        for (int col : group) for (int r : ctx.dep_u[col])
            for (int p = ctx.row_ptr[r]; p < ctx.row_ptr[r + 1]; ++p) if (ctx.col_idx[p] == col) {
                J.val[p][m] = Rc[2 * r].imag() / h; J.val[p][2 + m] = Rc[2 * r + 1].imag() / h; break;
            }
    }
}

inline void eval_sst_dJ_partials_cs(const OptMeshView<std::complex<double>>& cmesh, const SstMeshCtx& ctx,
                                    const std::vector<double>& U, const std::vector<double>& gamma_bar,
                                    const BrinkmanSstConfig& cfg, std::vector<double>& dJ_dU,
                                    std::vector<double>& dJ_dg_exp) {
    using C = std::complex<double>; constexpr double h = 1e-30; const int nc = ctx.nc;
    dJ_dU.assign(2 * nc, 0.0); dJ_dg_exp.assign(nc, 0.0);
    std::vector<C> gc(nc), Uc(2 * nc), jc;
    for (int c = 0; c < nc; ++c) gc[c] = C(gamma_bar[c], 0.0);
    for (const auto& group : ctx.color_g_cells) for (int m = 0; m < 2; ++m) {
        for (int c = 0; c < nc; ++c) { Uc[2 * c] = C(U[2 * c], 0.0); Uc[2 * c + 1] = C(U[2 * c + 1], 0.0); }
        for (int c : group) Uc[2 * c + m] = C(U[2 * c + m], h);
        eval_sst_objective(cmesh, ctx, Uc, gc, cfg, &jc);
        for (int col : group) { double s = 0.0; for (int r : ctx.dep_g[col]) s += jc[r].imag() / h; dJ_dU[2 * col + m] = s; }
    }
    const auto dmesh = cmesh.cast_scalar<double>();
    std::vector<double> kc, wc; std::vector<Vec3T<double>> gk, gw;
    sst_unpack_and_grad(dmesh, ctx, U, cfg, kc, wc, gk, gw);
    for (int c = 0; c < nc; ++c) {
        const auto st = eval_sst_cell(kc[c], wc[c], gk[c], gw[c], gamma_bar[c], ctx.y_w[c], ctx.s_mag[c], cfg);
        dJ_dg_exp[c] = (2.0 * cfg.w_nut_obj / ctx.v_tot) * dmesh.cell_volume[c] * st.nu_t * st.nu_t_unit;
    }
}
}  // namespace sst_detail

inline void eval_brinkman_sst_adjoint(const OptMeshView<double>& mesh, const double* u_field,
                                      const std::vector<double>& gamma_bar, const BrinkmanSstConfig& cfg,
                                      double* k_io, double* omega_io, double* nut_out,
                                      double* dJ_dgamma_out, BrinkmanSstReport* rep_out) {
    using C = std::complex<double>; const int nc = mesh.n_cells;
    if (!u_field || static_cast<int>(gamma_bar.size()) != nc) throw std::invalid_argument("Invalid u_field or gamma_bar");
    const auto ctx = sst_detail::build_sst_mesh_ctx(mesh, u_field, cfg);
    const auto cmesh = mesh.cast_scalar<C>();
    std::vector<double> U(2 * nc), R, R_try, dU, U_try, nut, neg_r(2 * nc);
    for (int c = 0; c < nc; ++c) {
        U[2 * c] = (k_io && k_io[c] > 0.0) ? k_io[c] : std::max(cfg.k_inlet, 1e-6);
        U[2 * c + 1] = (omega_io && omega_io[c] > 0.0) ? omega_io[c] : std::max(cfg.omega_inlet, 1e-2);
    }
    sst_detail::eval_sst_residual(mesh, ctx, U, gamma_bar, cfg, R, &nut);
    const double r0 = std::max(real_l2_norm(R), 1e-30);
    double r_norm = real_l2_norm(R), rel_res = r_norm / r0;
    bool p_ok = (r_norm <= 1e-15) || (rel_res <= cfg.tol_primal && cfg.max_newton_iters == 0);
    sst_detail::Block2CSR J; int it = 0;
    for (; it < cfg.max_newton_iters && !p_ok; ++it) {
        sst_detail::assemble_sst_jacobian_cs(cmesh, ctx, U, gamma_bar, cfg, J); J.factorize_ilu0();
        for (int i = 0; i < 2 * nc; ++i) neg_r[i] = -R[i];
        J.solve(neg_r, dU, false, std::min(1e-12, cfg.tol_primal * 0.1), std::max(50, cfg.max_lin_iters));
        double step = 1.0; bool accepted = false; U_try.resize(2 * nc);
        for (int ls = 0; ls < 12; ++ls) {
            for (int i = 0; i < 2 * nc; ++i) U_try[i] = U[i] + step * dU[i];
            sst_detail::eval_sst_residual(mesh, ctx, U_try, gamma_bar, cfg, R_try);
            const double rn = real_l2_norm(R_try);
            if (std::isfinite(rn) && rn < r_norm) { U.swap(U_try); R.swap(R_try); r_norm = rn; accepted = true; break; }
            step *= 0.5;
        }
        if (!accepted) {
            for (int i = 0; i < 2 * nc; ++i) U[i] += step * dU[i];
            sst_detail::eval_sst_residual(mesh, ctx, U, gamma_bar, cfg, R); r_norm = real_l2_norm(R);
        }
        rel_res = r_norm / r0;
        if (rel_res <= cfg.tol_primal || r_norm <= 1e-15) { ++it; p_ok = true; break; }
    }
    sst_detail::eval_sst_residual(mesh, ctx, U, gamma_bar, cfg, R, &nut);
    const double obj = sst_detail::eval_sst_objective(mesh, ctx, U, gamma_bar, cfg);
    if (k_io) for (int c = 0; c < nc; ++c) k_io[c] = U[2 * c];
    if (omega_io) for (int c = 0; c < nc; ++c) omega_io[c] = U[2 * c + 1];
    if (nut_out) std::copy(nut.begin(), nut.end(), nut_out);
    bool a_ok = false; double adj_rel = 0.0;
    if (dJ_dgamma_out) {
        sst_detail::assemble_sst_jacobian_cs(cmesh, ctx, U, gamma_bar, cfg, J); J.factorize_ilu0();
        std::vector<double> dJ_dU, dJ_dg_exp, lam;
        sst_detail::eval_sst_dJ_partials_cs(cmesh, ctx, U, gamma_bar, cfg, dJ_dU, dJ_dg_exp);
        a_ok = J.solve(dJ_dU, lam, true, cfg.tol_adjoint, std::max(80, cfg.max_lin_iters), &adj_rel);
        constexpr double h = 1e-30; std::vector<C> Uc(2 * nc), gc(nc), Rc;
        for (int i = 0; i < 2 * nc; ++i) Uc[i] = C(U[i], 0.0);
        std::copy(dJ_dg_exp.begin(), dJ_dg_exp.end(), dJ_dgamma_out);
        for (const auto& group : ctx.color_g_cells) {
            for (int c = 0; c < nc; ++c) gc[c] = C(gamma_bar[c], 0.0);
            for (int c : group) gc[c] = C(gamma_bar[c], h);
            sst_detail::eval_sst_residual(cmesh, ctx, Uc, gc, cfg, Rc);
            for (int c : group) {
                double dot = 0.0;
                for (int r : ctx.dep_g[c]) dot += lam[2 * r] * (Rc[2 * r].imag() / h) + lam[2 * r + 1] * (Rc[2 * r + 1].imag() / h);
                dJ_dgamma_out[c] -= dot;
            }
        }
    }
    if (rep_out) {
        double k_sol = 0.0, w_num = 0.0, w_vol = 0.0, nut_sol = 0.0;
        for (int c = 0; c < nc; ++c) if (gamma_bar[c] < 0.05) {
            k_sol = std::max(k_sol, std::abs(U[2 * c])); w_num += mesh.cell_volume[c] * U[2 * c + 1];
            w_vol += mesh.cell_volume[c]; nut_sol = std::max(nut_sol, std::abs(nut[c]));
        }
        *rep_out = {it, p_ok ? 1 : 0, a_ok ? 1 : 0, rel_res, adj_rel, obj,
                    (w_vol > 0.0) ? (k_sol / std::max(cfg.k_inlet, 1e-12)) : 0.0,
                    (w_vol > 0.0) ? ((w_num / w_vol) / std::max(cfg.omega_wall, 1e-12)) : 0.0,
                    (w_vol > 0.0) ? nut_sol : 0.0};
    }
}

inline double verify_brinkman_sst_complex_step(const OptMeshView<double>& mesh, const double* u_field,
                                               const std::vector<double>& gamma_bar, const BrinkmanSstConfig& cfg) {
    using C = std::complex<double>; const int nc = mesh.n_cells;
    BrinkmanSstConfig vcfg = cfg;
    vcfg.tol_primal = std::min(cfg.tol_primal, 1e-13); vcfg.tol_adjoint = std::min(cfg.tol_adjoint, 1e-13);
    std::vector<double> k_f(nc, cfg.k_inlet), w_f(nc, cfg.omega_inlet), nut(nc), dJ_adj(nc), U0(2 * nc), rhs_im(2 * nc), du_im(2 * nc);
    eval_brinkman_sst_adjoint(mesh, u_field, gamma_bar, vcfg, k_f.data(), w_f.data(), nut.data(), dJ_adj.data(), nullptr);
    const auto ctx = sst_detail::build_sst_mesh_ctx(mesh, u_field, vcfg);
    const auto cmesh = mesh.cast_scalar<C>();
    for (int c = 0; c < nc; ++c) { U0[2 * c] = k_f[c]; U0[2 * c + 1] = w_f[c]; }
    sst_detail::Block2CSR J; sst_detail::assemble_sst_jacobian_cs(cmesh, ctx, U0, gamma_bar, vcfg, J); J.factorize_ilu0();
    constexpr double h = 1e-30; const int n_probes = std::min(nc, 64); double max_diff = 0.0;
    std::vector<C> gc(nc), Uc(2 * nc), Rc;
    for (int pi = 0; pi < n_probes; ++pi) {
        const int idx = (n_probes == nc) ? pi : (pi * (nc - 1)) / std::max(1, n_probes - 1);
        for (int c = 0; c < nc; ++c) gc[c] = C(gamma_bar[c], (c == idx) ? h : 0.0);
        for (int i = 0; i < 2 * nc; ++i) Uc[i] = C(U0[i], 0.0);
        double im_r0 = 0.0;
        for (int it = 0; it < 4; ++it) {
            sst_detail::eval_sst_residual(cmesh, ctx, Uc, gc, vcfg, Rc);
            for (int i = 0; i < 2 * nc; ++i) rhs_im[i] = -Rc[i].imag();
            const double im_rn = real_l2_norm(rhs_im);
            if (it == 0) im_r0 = std::max(im_rn, 1e-300);
            if (it > 0 && im_rn <= 1e-13 * im_r0) break;
            J.solve(rhs_im, du_im, false, 1e-14, std::max(100, vcfg.max_lin_iters));
            for (int i = 0; i < 2 * nc; ++i) Uc[i] += C(0.0, du_im[i]);
        }
        max_diff = std::max(max_diff, std::abs(dJ_adj[idx] - sst_detail::eval_sst_objective(cmesh, ctx, Uc, gc, vcfg).imag() / h));
    }
    return max_diff;
}

}  // namespace cfd_solver::opt
