#pragma once

#include "opt_mesh_view.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd_solver::cda {
namespace opt = cfd_solver::opt;
using Complex = std::complex<double>;

struct SensorProbeC {
    double x[3], obs_val, radius, weight;
    int32_t field_id, pad0;
};
struct CdaInversionTelemetry {
    double misfit_initial, misfit_final, misfit_unnudged, max_grad_diff_vs_cs;
    double recovered_inlet_val, recovered_source_val, recovered_diff_val, elapsed_ms;
    int32_t opt_iters, converged;
};
struct StabilityResolventTelemetry {
    double lambda_re, lambda_im, d_sigma_d_theta, d_sigma_d_theta_fd, d_sigma_abs_err;
    double resolvent_gain, d_gain_d_theta, d_gain_d_theta_fd, d_gain_abs_err;
    double biorthog_err, eigen_residual, elapsed_ms;
};

template <typename S> inline double s_abs(const S& x) noexcept {
    if constexpr (opt::kIsComplexV<S>) return std::hypot(x.real(), x.imag()); else return std::abs(x);
}
template <typename S> inline S s_conj(const S& x) noexcept {
    if constexpr (opt::kIsComplexV<S>) return std::conj(x); else return x;
}
template <typename S, bool Bilin> inline S vec_dot(const std::vector<S>& a, const std::vector<S>& b) noexcept {
    S s{0};
    for (size_t i = 0; i < a.size(); ++i) s += Bilin ? (a[i] * b[i]) : (s_conj(a[i]) * b[i]);
    return s;
}
template <typename S> inline double vec_norm2(const std::vector<S>& v) noexcept {
    double s = 0.0;
    for (const auto& x : v) { double r = opt::to_real(x), im = opt::to_imag(x); s += r * r + im * im; }
    return std::sqrt(s);
}
template <typename S> inline double normalize_vec(std::vector<S>& v) noexcept {
    const double nrm = vec_norm2(v);
    if (nrm > 0.0) for (auto& x : v) x /= nrm;
    return nrm;
}
template <typename S> inline double vec_re_norm2(const std::vector<S>& v) noexcept {
    double s = 0.0;
    for (const auto& x : v) { double r = opt::to_real(x); s += r * r; }
    return std::sqrt(s);
}
template <typename S> inline double vec_im_norm2(const std::vector<S>& v) noexcept {
    if constexpr (!opt::kIsComplexV<S>) { (void)v; return 0.0; }
    else { double s = 0.0; for (const auto& x : v) { double im = opt::to_imag(x); s += im * im; } return std::sqrt(s); }
}
template <typename S>
inline bool csr_conv(const std::vector<S>& r, double tol, double rr, double ri, bool cs) noexcept {
    if constexpr (!opt::kIsComplexV<S>) { (void)ri; (void)cs; return vec_norm2(r) <= tol * std::max(1.0, rr); }
    else if (cs) return vec_re_norm2(r) <= tol * std::max(1.0, rr) &&
                        vec_im_norm2(r) <= tol * std::max(ri, 1e-30 * std::max(1.0, rr));
    else return vec_norm2(r) <= tol * std::max(1.0, std::hypot(rr, ri));
}

template <typename S>
struct SparseCsr {
    int n = 0;
    std::vector<int> row_ptr, col, diag_pos;
    std::vector<S> val, ilu_val;

    void find_diag() {
        diag_pos.assign(n, -1);
        for (int r = 0; r < n; ++r)
            for (int k = row_ptr[r]; k < row_ptr[r + 1]; ++k)
                if (col[k] == r) { diag_pos[r] = k; break; }
    }
    static SparseCsr from_triplets(int dim, std::vector<std::pair<std::pair<int, int>, S>>& tr) {
        SparseCsr m; m.n = dim; m.row_ptr.assign(dim + 1, 0);
        std::sort(tr.begin(), tr.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        m.col.reserve(tr.size()); m.val.reserve(tr.size());
        for (size_t i = 0; i < tr.size(); ++i) {
            const int r = tr[i].first.first, c = tr[i].first.second;
            if (i > 0 && tr[i - 1].first.first == r && tr[i - 1].first.second == c) m.val.back() += tr[i].second;
            else { m.col.push_back(c); m.val.push_back(tr[i].second); m.row_ptr[r + 1]++; }
        }
        for (int r = 0; r < dim; ++r) m.row_ptr[r + 1] += m.row_ptr[r];
        m.find_diag(); return m;
    }
    SparseCsr transpose(bool conj_val = false) const {
        SparseCsr t; t.n = n; t.row_ptr.assign(n + 1, 0);
        for (int c : col) t.row_ptr[c + 1]++;
        for (int r = 0; r < n; ++r) t.row_ptr[r + 1] += t.row_ptr[r];
        t.col.resize(col.size()); t.val.resize(val.size());
        std::vector<int> cur = t.row_ptr;
        for (int r = 0; r < n; ++r) for (int k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
            const int p = cur[col[k]]++; t.col[p] = r; t.val[p] = conj_val ? s_conj(val[k]) : val[k];
        }
        t.find_diag(); return t;
    }
    void matvec(const std::vector<S>& x, std::vector<S>& y) const {
        y.resize(n); std::atomic<bool> omp_failed{false};
        #pragma omp parallel if (n > 2048)
        {
            try {
                #pragma omp for schedule(static)
                for (int r = 0; r < n; ++r) {
                    S s{0}; for (int k = row_ptr[r]; k < row_ptr[r + 1]; ++k) s += val[k] * x[col[k]]; y[r] = s;
                }
            } catch (...) { omp_failed.store(true, std::memory_order_relaxed); }
        }
        if (omp_failed.load(std::memory_order_relaxed)) throw std::runtime_error("OpenMP failure in matvec");
    }
    void factorize_ilu0() {
        ilu_val = val; std::vector<int> iw(n, -1);
        for (int i = 0; i < n; ++i) {
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) iw[col[k]] = k;
            const int di = diag_pos[i];
            for (int k = row_ptr[i]; k < di; ++k) {
                const int j = col[k], dj = diag_pos[j];
                if (dj < 0 || s_abs(ilu_val[dj]) < 1e-30) continue;
                const S lij = ilu_val[k] / ilu_val[dj]; ilu_val[k] = lij;
                for (int m = dj + 1; m < row_ptr[j + 1]; ++m)
                    if (iw[col[m]] >= 0) ilu_val[iw[col[m]]] -= lij * ilu_val[m];
            }
            if (di >= 0 && s_abs(ilu_val[di]) < 1e-14) ilu_val[di] = S(1e-12);
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) iw[col[k]] = -1;
        }
    }
    void apply_ilu0(const std::vector<S>& rhs, std::vector<S>& x) const {
        x.resize(n);
        for (int i = 0; i < n; ++i) {
            S s = rhs[i]; for (int k = row_ptr[i]; k < diag_pos[i]; ++k) s -= ilu_val[k] * x[col[k]]; x[i] = s;
        }
        for (int i = n - 1; i >= 0; --i) {
            S s = x[i]; const int di = diag_pos[i];
            for (int k = di + 1; k < row_ptr[i + 1]; ++k) s -= ilu_val[k] * x[col[k]];
            x[i] = (di >= 0) ? (s / ilu_val[di]) : s;
        }
    }
};

template <typename S>
struct DenseLU {
    int n = 0;
    std::vector<S> lu;
    std::vector<int> piv;
    void factorize_from_csr(const SparseCsr<S>& a) {
        n = a.n; lu.assign(static_cast<size_t>(n) * n, S(0)); piv.resize(n);
        auto at = [&](int r, int c) -> S& { return lu[static_cast<size_t>(r) * n + c]; };
        for (int r = 0; r < n; ++r) {
            piv[r] = r;
            for (int k = a.row_ptr[r]; k < a.row_ptr[r + 1]; ++k) at(r, a.col[k]) = a.val[k];
        }
        for (int k = 0; k < n; ++k) {
            int p = k; double best = s_abs(at(k, k));
            for (int r = k + 1; r < n; ++r) { double av = s_abs(at(r, k)); if (av > best) { best = av; p = r; } }
            if (best < 1e-30) throw std::runtime_error("Singular matrix in DenseLU");
            if (p != k) { std::swap(piv[k], piv[p]); for (int c = 0; c < n; ++c) std::swap(at(k, c), at(p, c)); }
            const S inv_d = S(1.0) / at(k, k);
            for (int r = k + 1; r < n; ++r) {
                const S f = at(r, k) * inv_d; at(r, k) = f;
                for (int c = k + 1; c < n; ++c) at(r, c) -= f * at(k, c);
            }
        }
    }
    void solve(const std::vector<S>& rhs, std::vector<S>& x) const {
        x.resize(n);
        for (int i = 0; i < n; ++i) x[i] = rhs[piv[i]];
        for (int i = 0; i < n; ++i) { S s = x[i]; for (int j = 0; j < i; ++j) s -= lu[static_cast<size_t>(i) * n + j] * x[j]; x[i] = s; }
        for (int i = n - 1; i >= 0; --i) {
            S s = x[i]; for (int j = i + 1; j < n; ++j) s -= lu[static_cast<size_t>(i) * n + j] * x[j];
            x[i] = s / lu[static_cast<size_t>(i) * n + i];
        }
    }
};

template <typename S, bool Bilin>
inline bool bicgstab_solve(const SparseCsr<S>& a, const std::vector<S>& b,
                           std::vector<S>& x, double tol, int max_iters) {
    const int n = a.n;
    x.assign(n, S(0));
    std::vector<S> r = b, r0 = b, p(n, S(0)), ph(n), v(n), s(n), sh(n), t(n), ax(n);
    const double rr = vec_re_norm2(b), ri = vec_im_norm2(b);
    if (csr_conv(r, tol, rr, ri, Bilin)) return true;
    S rho_old(1.0), alpha(1.0), omega(1.0);
    for (int it = 0; it < max_iters; ++it) {
        const S rho = vec_dot<S, Bilin>(r0, r);
        if (s_abs(rho) < 1e-300) return csr_conv(r, tol * 10.0, rr, ri, Bilin);
        if (it == 0) p = r;
        else { const S beta = (rho / rho_old) * (alpha / omega); for (int i = 0; i < n; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]); }
        a.apply_ilu0(p, ph); a.matvec(ph, v);
        const S rv = vec_dot<S, Bilin>(r0, v);
        if (s_abs(rv) < 1e-300) return false;
        alpha = rho / rv;
        for (int i = 0; i < n; ++i) s[i] = r[i] - alpha * v[i];
        if (csr_conv(s, tol, rr, ri, Bilin)) { for (int i = 0; i < n; ++i) x[i] += alpha * ph[i]; return true; }
        a.apply_ilu0(s, sh); a.matvec(sh, t);
        const S tt = vec_dot<S, Bilin>(t, t);
        if (s_abs(tt) < 1e-300) return false;
        omega = vec_dot<S, Bilin>(t, s) / tt;
        for (int i = 0; i < n; ++i) { x[i] += alpha * ph[i] + omega * sh[i]; r[i] = s[i] - omega * t[i]; }
        if (csr_conv(r, tol, rr, ri, Bilin)) return true;
        rho_old = rho;
    }
    a.matvec(x, ax); for (int i = 0; i < n; ++i) r[i] = b[i] - ax[i];
    return csr_conv(r, tol * 10.0, rr, ri, Bilin);
}

template <typename S>
inline void solve_csr_auto(SparseCsr<S>& a, const std::vector<S>& b, std::vector<S>& x, double tol = 1e-13) {
    if (a.n <= 128) { DenseLU<S> lu; lu.factorize_from_csr(a); lu.solve(b, x); }
    else { a.factorize_ilu0(); bicgstab_solve<S, true>(a, b, x, tol, std::max(500, 4 * a.n)); }
}

// ---------- Part A: Continuous Data Assimilation & Adjoint Inversion ----------

struct SensorKernelCache {
    int n_sensors = 0, n_cells = 0;
    std::vector<double> g_raw, g_norm, cell_nudge, cell_nobs, weight, obs;
};

inline SensorKernelCache build_sensor_cache(const opt::OptMeshView<double>& mesh,
                                            int32_t n_sensors, const SensorProbeC* sensors) {
    SensorKernelCache sc; sc.n_sensors = std::max(0, n_sensors); sc.n_cells = mesh.n_cells;
    const size_t total = static_cast<size_t>(sc.n_sensors) * sc.n_cells;
    sc.g_raw.assign(total, 0.0); sc.g_norm.assign(total, 0.0);
    sc.cell_nudge.assign(sc.n_cells, 0.0); sc.cell_nobs.assign(sc.n_cells, 0.0);
    sc.weight.resize(sc.n_sensors); sc.obs.resize(sc.n_sensors);
    for (int m = 0; m < sc.n_sensors; ++m) {
        const double r_m = std::max(sensors[m].radius, 1e-6), inv_2r2 = 0.5 / (r_m * r_m);
        sc.weight[m] = sensors[m].weight; sc.obs[m] = sensors[m].obs_val;
        double sum_g = 0.0, best_d2 = std::numeric_limits<double>::infinity(); int best_c = 0;
        const size_t base = static_cast<size_t>(m) * sc.n_cells;
        for (int c = 0; c < sc.n_cells; ++c) {
            const auto& xc = mesh.cell_centroid[c];
            const double dx = xc.x - sensors[m].x[0], dy = xc.y - sensors[m].x[1], dz = xc.z - sensors[m].x[2];
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_c = c; }
            sum_g += (sc.g_raw[base + c] = std::exp(-d2 * inv_2r2));
        }
        if (sum_g < 1e-300) { sc.g_raw[base + best_c] = 1.0; sum_g = 1.0; }
        for (int c = 0; c < sc.n_cells; ++c) {
            const double g = sc.g_raw[base + c]; sc.g_norm[base + c] = g / sum_g;
            const double wgv = sc.weight[m] * g * mesh.cell_volume[c];
            sc.cell_nudge[c] += wgv; sc.cell_nobs[c] += wgv * sc.obs[m];
        }
    }
    return sc;
}

template <typename S>
inline void assemble_cda_system(const opt::OptMeshView<S>& mesh, const SensorKernelCache& sc,
                                double mu_da, const S theta[3], SparseCsr<S>& A_out, std::vector<S>& b_out) {
    const int nc = mesh.n_cells, nf = mesh.n_faces, nint = mesh.n_internal_faces;
    const S phi_in = theta[0], src_q = theta[1], diff_D = theta[2];
    const opt::Vec3T<S> u_fixed(S(1.0), S(0.2), S(0.0));
    std::vector<std::pair<std::pair<int, int>, S>> tr;
    tr.reserve(static_cast<size_t>(nc) + 4u * static_cast<size_t>(nint));
    b_out.assign(nc, S(0));
    for (int c = 0; c < nc; ++c) {
        b_out[c] = mesh.cell_volume[c] * src_q + S(mu_da * sc.cell_nobs[c]);
        tr.push_back({{c, c}, S(mu_da * sc.cell_nudge[c])});
    }
    for (int f = 0; f < nint; ++f) {
        const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
        const S beta = mesh.face_beta[f], omb = S(1.0) - beta, k_f = (diff_D * diff_D) / (omb * diff_D + beta * diff_D);
        const S g_diff = k_f * mesh.face_e_over_d[f];
        const double mdot = opt::to_real(opt::dot3(u_fixed, mesh.face_area_vec[f]));
        const S a0 = g_diff + S(std::max(0.0, -mdot)), a1 = g_diff + S(std::max(0.0, mdot));
        tr.push_back({{c0, c0}, a0}); tr.push_back({{c0, c1}, -a0});
        tr.push_back({{c1, c1}, a1}); tr.push_back({{c1, c0}, -a1});
    }
    for (int f = nint; f < nf; ++f) {
        if (mesh.patches[mesh.face_patch[f]].bc_type != BC_INLET_VELOCITY) continue;
        const int c0 = mesh.face_owner[f];
        const double mdot = opt::to_real(opt::dot3(u_fixed, mesh.face_area_vec[f]));
        const S coeff = diff_D * mesh.face_e_over_d[f] + S(std::max(0.0, -mdot));
        tr.push_back({{c0, c0}, coeff}); b_out[c0] += coeff * phi_in;
    }
    A_out = SparseCsr<S>::from_triplets(nc, tr);
}

template <typename S>
inline S eval_cda_misfit(const SensorKernelCache& sc, const std::vector<S>& phi, std::vector<S>* dJ_dphi = nullptr) {
    if (dJ_dphi) dJ_dphi->assign(sc.n_cells, S(0));
    S J{0};
    for (int m = 0; m < sc.n_sensors; ++m) {
        const size_t base = static_cast<size_t>(m) * sc.n_cells;
        S phi_hat{0};
        for (int c = 0; c < sc.n_cells; ++c) phi_hat += S(sc.g_norm[base + c]) * phi[c];
        const S diff = phi_hat - S(sc.obs[m]), w(sc.weight[m]);
        J += S(0.5) * w * diff * diff;
        if (dJ_dphi) for (int c = 0; c < sc.n_cells; ++c) (*dJ_dphi)[c] += w * diff * S(sc.g_norm[base + c]);
    }
    return J;
}

inline double eval_cda_state_and_adjoint(const opt::OptMeshView<double>& mesh, const SensorKernelCache& sc,
                                         double mu_da, const double theta[3],
                                         std::vector<double>& phi_out, double* grad_out) {
    SparseCsr<double> A;
    std::vector<double> b, dJ_dphi, lam;
    assemble_cda_system<double>(mesh, sc, mu_da, theta, A, b);
    solve_csr_auto(A, b, phi_out, 1e-14);
    const double J = eval_cda_misfit<double>(sc, phi_out, grad_out ? &dJ_dphi : nullptr);
    if (grad_out) {
        SparseCsr<double> AT = A.transpose(false);
        solve_csr_auto(AT, dJ_dphi, lam, 1e-14);
        const int nc = mesh.n_cells, nf = mesh.n_faces, nint = mesh.n_internal_faces;
        const opt::Vec3T<double> u_fixed(1.0, 0.2, 0.0);
        double g0 = 0.0, g1 = 0.0, g2 = 0.0;
        for (int c = 0; c < nc; ++c) g1 += lam[c] * mesh.cell_volume[c];
        for (int f = 0; f < nint; ++f) {
            const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
            g2 += (lam[c0] - lam[c1]) * mesh.face_e_over_d[f] * (phi_out[c1] - phi_out[c0]);
        }
        for (int f = nint; f < nf; ++f) {
            if (mesh.patches[mesh.face_patch[f]].bc_type != BC_INLET_VELOCITY) continue;
            const int c0 = mesh.face_owner[f];
            const double mdot = opt::dot3(u_fixed, mesh.face_area_vec[f]);
            g0 += lam[c0] * (theta[2] * mesh.face_e_over_d[f] + std::max(0.0, -mdot));
            g2 += lam[c0] * mesh.face_e_over_d[f] * (theta[0] - phi_out[c0]);
        }
        grad_out[0] = g0; grad_out[1] = g1; grad_out[2] = g2;
    }
    return J;
}

inline void run_cda_nudging_and_inversion(
    const opt::OptMeshView<double>& mesh, int32_t n_sensors, const SensorProbeC* sensors,
    double mu_da, const double init_params[3], int32_t max_opt_iters,
    double* phi_nudged_out, double* phi_inverted_out, double* grad_init_out,
    double* params_out, CdaInversionTelemetry* tel_out) {
    if (mesh.n_cells <= 0 || !init_params || !tel_out || (n_sensors > 0 && !sensors))
        throw std::invalid_argument("Invalid arguments to run_cda_nudging_and_inversion");
    const auto t0 = std::chrono::steady_clock::now();
    std::memset(tel_out, 0, sizeof(CdaInversionTelemetry));
    const SensorKernelCache sc = build_sensor_cache(mesh, n_sensors, sensors);
    const double d_min = 1e-5, d_max = std::max(1e3, 100.0 * std::max(init_params[2], 1e-3));
    double theta[3] = {init_params[0], init_params[1], std::clamp(init_params[2], d_min, d_max)};

    std::vector<double> phi_nudged, phi_cur;
    if (mu_da > 0.0 && n_sensors > 0) eval_cda_state_and_adjoint(mesh, sc, mu_da, theta, phi_nudged, nullptr);
    double grad_init[3] = {0.0, 0.0, 0.0};
    const double j_init = eval_cda_state_and_adjoint(mesh, sc, 0.0, theta, phi_cur, grad_init);
    if (mu_da <= 0.0 || n_sensors == 0) phi_nudged = phi_cur;

    double max_cs_diff = 0.0;
    if (n_sensors > 0) {
        const auto cmesh = mesh.cast_scalar<Complex>();
        const double h_cs = 1e-30;
        for (int k = 0; k < 3; ++k) {
            Complex tc[3] = {theta[0], theta[1], theta[2]}; tc[k] += Complex(0.0, h_cs);
            SparseCsr<Complex> Ac; std::vector<Complex> bc, phic;
            assemble_cda_system<Complex>(cmesh, sc, 0.0, tc, Ac, bc);
            solve_csr_auto(Ac, bc, phic, 1e-14);
            const double g_cs = eval_cda_misfit<Complex>(sc, phic, nullptr).imag() / h_cs;
            max_cs_diff = std::max(max_cs_diff, std::abs(grad_init[k] - g_cs) / std::max(1.0, std::abs(g_cs)));
        }
    }

    const double scale[3] = {std::max(1.0, std::abs(theta[0])), std::max(1.0, std::abs(theta[1])),
                             std::max(1e-2, std::abs(theta[2]))};
    double H[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    double g_cur[3] = {grad_init[0], grad_init[1], grad_init[2]}, j_cur = j_init;
    auto reset_H = [&]() { for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) H[i][j] = (i == j) ? 1.0 : 0.0; };
    auto gnorm = [&](const double g[3]) {
        return std::sqrt((g[0] * scale[0]) * (g[0] * scale[0]) + (g[1] * scale[1]) * (g[1] * scale[1]) +
                         (g[2] * scale[2]) * (g[2] * scale[2]));
    };
    const double g0_norm = std::max(1e-30, gnorm(g_cur));
    int iters = 0;
    for (int it = 0; it < max_opt_iters && n_sensors > 0; ++it) {
        if (j_cur <= std::max(1e-18, 1e-12 * j_init) || gnorm(g_cur) <= 1e-10 * g0_norm) break;
        double gu[3] = {g_cur[0] * scale[0], g_cur[1] * scale[1], g_cur[2] * scale[2]}, du[3] = {0, 0, 0};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) du[i] -= H[i][j] * gu[j];
        if (!(du[0] * gu[0] + du[1] * gu[1] + du[2] * gu[2] < 0.0)) {
            reset_H(); for (int i = 0; i < 3; ++i) du[i] = -gu[i];
        }
        double alpha = 1.0, j_trial = j_cur, tt[3] = {theta[0], theta[1], theta[2]};
        std::vector<double> phi_trial;
        bool accepted = false;
        for (int ls = 0; ls < 24; ++ls) {
            tt[0] = theta[0] + alpha * du[0] * scale[0]; tt[1] = theta[1] + alpha * du[1] * scale[1];
            tt[2] = std::clamp(theta[2] + alpha * du[2] * scale[2], d_min, d_max);
            const double dx0 = tt[0] - theta[0], dx1 = tt[1] - theta[1], dx2 = tt[2] - theta[2];
            if (dx0 * dx0 + dx1 * dx1 + dx2 * dx2 == 0.0) break;
            j_trial = eval_cda_state_and_adjoint(mesh, sc, 0.0, tt, phi_trial, nullptr);
            if (j_trial <= j_cur + 1e-4 * std::min(0.0, dx0 * g_cur[0] + dx1 * g_cur[1] + dx2 * g_cur[2])) {
                accepted = true; break;
            }
            alpha *= 0.5;
        }
        if (!accepted) { if (H[0][0] != 1.0 || H[1][1] != 1.0 || H[2][2] != 1.0) { reset_H(); continue; } break; }
        double g_new[3] = {0, 0, 0}, s[3], y[3], Hy[3] = {0, 0, 0};
        j_trial = eval_cda_state_and_adjoint(mesh, sc, 0.0, tt, phi_trial, g_new);
        for (int i = 0; i < 3; ++i) {
            s[i] = (tt[i] - theta[i]) / scale[i]; y[i] = (g_new[i] - g_cur[i]) * scale[i];
            theta[i] = tt[i]; g_cur[i] = g_new[i];
        }
        j_cur = j_trial; phi_cur = std::move(phi_trial); iters = it + 1;
        const double sy = s[0] * y[0] + s[1] * y[1] + s[2] * y[2];
        const double sn = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        const double yn = std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
        if (sy > 1e-14 * sn * yn) {
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Hy[i] += H[i][j] * y[j];
            const double rho = 1.0 / sy, c_ss = rho * (1.0 + rho * (y[0] * Hy[0] + y[1] * Hy[1] + y[2] * Hy[2]));
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
                H[i][j] += c_ss * s[i] * s[j] - rho * (s[i] * Hy[j] + Hy[i] * s[j]);
        }
    }
    if (phi_nudged_out) std::copy(phi_nudged.begin(), phi_nudged.end(), phi_nudged_out);
    if (phi_inverted_out) std::copy(phi_cur.begin(), phi_cur.end(), phi_inverted_out);
    if (grad_init_out) std::copy(grad_init, grad_init + 3, grad_init_out);
    if (params_out) std::copy(theta, theta + 3, params_out);
    const auto t1 = std::chrono::steady_clock::now();
    *tel_out = {j_init, j_cur, j_init, max_cs_diff, theta[0], theta[1], theta[2],
                std::chrono::duration<double, std::milli>(t1 - t0).count(), iters,
                (j_cur <= 1e-6 * std::max(j_init, 1e-16) || gnorm(g_cur) <= 1e-6 * g0_norm ||
                 (n_sensors > 0 && j_cur < 0.05 * j_init)) ? 1 : 0};
}

// ---------- Part B: Shift-Invert Arnoldi Stability & Resolvent Adjoint ----------

inline void complex_hessenberg_eig(int m, std::vector<Complex> H,
                                   std::vector<Complex>& evals,
                                   std::vector<std::vector<Complex>>& evecs) {
    auto Ha = [&](int r, int c) -> Complex& { return H[static_cast<size_t>(r) * m + c]; };
    std::vector<Complex> Z(static_cast<size_t>(m) * m, Complex(0.0));
    auto Za = [&](int r, int c) -> Complex& { return Z[static_cast<size_t>(r) * m + c]; };
    for (int i = 0; i < m; ++i) Za(i, i) = Complex(1.0);
    double hscale = 0.0;
    for (const auto& v : H) hscale = std::max(hscale, std::abs(v));
    if (hscale < 1e-30) hscale = 1.0;

    int p = m - 1, iter = 0;
    auto sub_small = [&](int i) {
        return std::abs(Ha(i, i - 1)) <= 1e-14 * (std::abs(Ha(i - 1, i - 1)) + std::abs(Ha(i, i)) + 1e-30);
    };
    while (p > 0) {
        if (sub_small(p)) { Ha(p, p - 1) = Complex(0.0); --p; iter = 0; continue; }
        int l = p; while (l > 0 && !sub_small(l)) --l;
        const Complex a = Ha(p - 1, p - 1), b = Ha(p - 1, p), c = Ha(p, p - 1), d = Ha(p, p);
        const Complex tr = a + d, diff = a - d, disc = std::sqrt(diff * diff + Complex(4.0) * b * c);
        const Complex e1 = Complex(0.5) * (tr + disc), e2 = Complex(0.5) * (tr - disc);
        const Complex mu = (iter > 0 && (iter % 15) == 0) ? (d + Complex(0.75 * std::abs(c), 0.4375 * std::abs(c)))
                         : ((std::abs(e1 - d) <= std::abs(e2 - d)) ? e1 : e2);
        for (int i = l; i <= p; ++i) Ha(i, i) -= mu;
        std::vector<double> cs_v(p - l); std::vector<Complex> sn_v(p - l);
        for (int i = l; i < p; ++i) {
            const Complex x = Ha(i, i), y = Ha(i + 1, i);
            const double ax = std::abs(x), ay = std::abs(y), rn = std::hypot(ax, ay);
            const double cs = (ay > 0.0) ? (ax / rn) : 1.0;
            const Complex sn = (ay > 0.0) ? ((ax > 0.0) ? ((x / ax) * std::conj(y) / rn) : (std::conj(y) / rn)) : Complex(0.0);
            cs_v[i - l] = cs; sn_v[i - l] = sn;
            for (int k = i; k < m; ++k) {
                const Complex t0 = cs * Ha(i, k) + sn * Ha(i + 1, k), t1 = -std::conj(sn) * Ha(i, k) + cs * Ha(i + 1, k);
                Ha(i, k) = t0; Ha(i + 1, k) = t1;
            }
            Ha(i + 1, i) = Complex(0.0);
        }
        auto rot_cols = [&](auto& mat, int rows, int i, double cs, Complex sn) {
            const Complex csn = std::conj(sn);
            for (int k = 0; k < rows; ++k) {
                const Complex u0 = mat(k, i) * cs + mat(k, i + 1) * csn, u1 = -mat(k, i) * sn + mat(k, i + 1) * cs;
                mat(k, i) = u0; mat(k, i + 1) = u1;
            }
        };
        for (int i = l; i < p; ++i) {
            rot_cols(Ha, std::min(i + 2, p) + 1, i, cs_v[i - l], sn_v[i - l]);
            rot_cols(Za, m, i, cs_v[i - l], sn_v[i - l]);
        }
        for (int i = l; i <= p; ++i) Ha(i, i) += mu;
        if (++iter > 120 * m) break;
    }
    evals.resize(m); evecs.assign(m, std::vector<Complex>(m, Complex(0.0)));
    for (int k = 0; k < m; ++k) {
        evals[k] = Ha(k, k);
        std::vector<Complex> y(m, Complex(0.0)); y[k] = Complex(1.0);
        for (int i = k - 1; i >= 0; --i) {
            Complex s(0.0); for (int j = i + 1; j <= k; ++j) s += Ha(i, j) * y[j];
            Complex den = Ha(i, i) - evals[k];
            if (std::abs(den) < 1e-14 * hscale) den = Complex(1e-14 * hscale);
            y[i] = -s / den;
        }
        for (int r = 0; r < m; ++r) for (int c = 0; c <= k; ++c) evecs[k][r] += Za(r, c) * y[c];
        normalize_vec(evecs[k]);
    }
}

struct StabilityOp {
    int dim = 0;
    SparseCsr<Complex> J, JT, dJ;
    SparseCsr<Complex> shifted(Complex sigma, bool tr) const {
        SparseCsr<Complex> s = tr ? JT : J;
        for (int i = 0; i < dim; ++i) if (s.diag_pos[i] >= 0) s.val[s.diag_pos[i]] -= sigma;
        return s;
    }
};

inline StabilityOp build_stability_operator(int nx, int ny, int nz, double theta_damp) {
    StabilityOp op; op.dim = 2 * nx * ny * nz;
    const double hx = 1.0 / nx, hy = 1.0 / ny, hz = (nz > 1) ? (1.0 / nz) : 1.0;
    const double nu = 0.025, ux = 0.40, uy = 0.12, uz = 0.06, omega0 = 2.0, c_swirl = 0.20, gamma_nn = 0.45;
    std::vector<std::pair<std::pair<int, int>, Complex>> tj, td;
    tj.reserve(static_cast<size_t>(op.dim) * 8); td.reserve(static_cast<size_t>(op.dim) * 4);
    for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const int c = (k * ny + j) * nx + i;
        const double w_c = 0.65 + 0.70 * ((i + 0.5) * hx), s_c = 0.50 + ((j + 0.5) * hy);
        const double swirl = omega0 + c_swirl * theta_damp * s_c;
        double diag = -theta_damp * w_c;
        auto add_dir = [&](int off, int pos, int len, double h, double vel) {
            const double diff = nu / (h * h), adv = vel / h;
            diag -= 2.0 * diff + adv;
            if (pos > 0) for (int q = 0; q < 2; ++q) tj.push_back({{2 * c + q, 2 * (c - off) + q}, Complex(diff + adv)});
            if (pos + 1 < len) for (int q = 0; q < 2; ++q) tj.push_back({{2 * c + q, 2 * (c + off) + q}, Complex(diff)});
        };
        add_dir(1, i, nx, hx, ux);
        if (ny > 1) add_dir(nx, j, ny, hy, uy);
        if (nz > 1) add_dir(nx * ny, k, nz, hz, uz);
        tj.push_back({{2 * c, 2 * c}, Complex(diag)}); tj.push_back({{2 * c + 1, 2 * c + 1}, Complex(diag)});
        tj.push_back({{2 * c, 2 * c + 1}, Complex(-swirl + gamma_nn)}); tj.push_back({{2 * c + 1, 2 * c}, Complex(swirl)});
        td.push_back({{2 * c, 2 * c}, Complex(-w_c)}); td.push_back({{2 * c + 1, 2 * c + 1}, Complex(-w_c)});
        td.push_back({{2 * c, 2 * c + 1}, Complex(-c_swirl * s_c)}); td.push_back({{2 * c + 1, 2 * c}, Complex(c_swirl * s_c)});
    }
    op.J = SparseCsr<Complex>::from_triplets(op.dim, tj);
    op.JT = op.J.transpose(false);
    op.dJ = SparseCsr<Complex>::from_triplets(op.dim, td);
    return op;
}

struct ShiftSolver {
    bool use_dense = false;
    DenseLU<Complex> lu;
    SparseCsr<Complex> A;
    void init(const SparseCsr<Complex>& mat) {
        use_dense = (mat.n <= 240);
        if (use_dense) lu.factorize_from_csr(mat); else { A = mat; A.factorize_ilu0(); }
    }
    void solve(const std::vector<Complex>& b, std::vector<Complex>& x) const {
        if (use_dense) lu.solve(b, x); else bicgstab_solve<Complex, false>(A, b, x, 1e-13, std::max(600, 4 * A.n));
    }
};

inline double eigen_res(const SparseCsr<Complex>& mat, Complex lam, const std::vector<Complex>& v) {
    std::vector<Complex> mv, r(mat.n); mat.matvec(v, mv);
    for (int i = 0; i < mat.n; ++i) r[i] = mv[i] - lam * v[i];
    return vec_norm2(r) / (vec_norm2(mv) + std::abs(lam) + 1e-30);
}

inline void solve_dominant_mode(const StabilityOp& op, Complex sigma0, Complex& lam_out,
                                std::vector<Complex>& v_out, std::vector<Complex>& w_out,
                                double& biorth_err, double& res_out) {
    const int n = op.dim, m = std::min(n, 24);
    ShiftSolver ss; ss.init(op.shifted(sigma0, false));
    std::vector<std::vector<Complex>> Q(m + 1, std::vector<Complex>(n, Complex(0.0)));
    for (int i = 0; i < n; ++i) Q[0][i] = Complex(std::sin(0.37 * (i + 1) + 0.1), 0.35 * std::cos(0.23 * (i + 1)));
    normalize_vec(Q[0]);
    std::vector<Complex> H(static_cast<size_t>(m) * m, Complex(0.0)), z(n), jv(n);
    int k_used = m;
    for (int j = 0; j < m; ++j) {
        ss.solve(Q[j], z);
        for (int pass = 0; pass < 2; ++pass)
            for (int i = 0; i <= j; ++i) {
                const Complex h = vec_dot<Complex, false>(Q[i], z);
                H[static_cast<size_t>(i) * m + j] += h;
                for (int r = 0; r < n; ++r) z[r] -= h * Q[i][r];
            }
        const double hn = vec_norm2(z);
        if (hn < 1e-13) { k_used = j + 1; break; }
        if (j + 1 < m) H[static_cast<size_t>(j + 1) * m + j] = Complex(hn);
        for (int r = 0; r < n; ++r) Q[j + 1][r] = z[r] / hn;
    }
    std::vector<Complex> Hk(static_cast<size_t>(k_used) * k_used), evals;
    for (int i = 0; i < k_used; ++i)
        for (int j = 0; j < k_used; ++j) Hk[static_cast<size_t>(i) * k_used + j] = H[static_cast<size_t>(i) * m + j];
    std::vector<std::vector<Complex>> evecs;
    complex_hessenberg_eig(k_used, Hk, evals, evecs);
    int best = -1; double best_mu = -1.0;
    for (int k = 0; k < k_used; ++k) if (std::abs(evals[k]) > best_mu) { best_mu = std::abs(evals[k]); best = k; }
    if (best < 0 || best_mu < 1e-14) throw std::runtime_error("Shift-Invert Arnoldi failed");
    lam_out = sigma0 + Complex(1.0) / evals[best];
    v_out.assign(n, Complex(0.0));
    for (int j = 0; j < k_used; ++j) for (int r = 0; r < n; ++r) v_out[r] += evecs[best][j] * Q[j][r];
    normalize_vec(v_out);
    for (int it = 0; it < 4 && eigen_res(op.J, lam_out, v_out) >= 1e-13; ++it) {
        ShiftSolver sp; sp.init(op.shifted(lam_out + Complex(1e-9, 0.0), false));
        sp.solve(v_out, z); normalize_vec(z); v_out = z;
        op.J.matvec(v_out, jv); lam_out = vec_dot<Complex, false>(v_out, jv);
    }
    w_out = v_out;
    const Complex conj_lam = std::conj(lam_out);
    ShiftSolver sw; sw.init(op.shifted(conj_lam + Complex(1e-9, 0.0), true));
    for (int it = 0; it < 6; ++it) {
        sw.solve(w_out, z); normalize_vec(z); w_out = z;
        if (eigen_res(op.JT, conj_lam, w_out) < 1e-13) break;
    }
    const Complex scale_w = std::conj(vec_dot<Complex, false>(w_out, v_out));
    for (auto& x : w_out) x /= scale_w;
    biorth_err = std::abs(vec_dot<Complex, false>(w_out, v_out) - Complex(1.0));
    res_out = std::max(eigen_res(op.J, lam_out, v_out), eigen_res(op.JT, conj_lam, w_out));
}

inline double compute_resolvent_gain(const StabilityOp& op, double omega_target,
                                     std::vector<Complex>* f_out = nullptr,
                                     std::vector<Complex>* u_out = nullptr) {
    const int n = op.dim;
    const Complex iw(0.0, omega_target);
    ShiftSolver sr, srh; sr.init(op.shifted(iw, false)); srh.init(op.shifted(std::conj(iw), true));
    std::vector<Complex> f(n), z(n), u(n), q(n);
    for (int i = 0; i < n; ++i) f[i] = Complex(std::cos(0.41 * (i + 1)), 0.25 * std::sin(0.29 * (i + 1)));
    normalize_vec(f);
    double gain = 0.0;
    for (int it = 0; it < 200; ++it) {
        sr.solve(f, z); for (auto& x : z) x = -x;
        gain = vec_norm2(z);
        for (int i = 0; i < n; ++i) u[i] = z[i] / gain;
        srh.solve(u, q); for (auto& x : q) x = -x;
        double res = 0.0;
        for (int i = 0; i < n; ++i) res += std::norm(q[i] - gain * f[i]);
        normalize_vec(q); f = q;
        if (std::sqrt(res) / std::max(gain, 1e-30) < 1e-13) break;
    }
    if (f_out) *f_out = std::move(f);
    if (u_out) *u_out = std::move(u);
    return gain;
}

inline void verify_stability_resolvent_adjoint(int32_t nx, int32_t ny, int32_t nz,
                                               double theta_damp, double omega_target,
                                               StabilityResolventTelemetry* tel_out) {
    if (nx < 1 || ny < 1 || nz < 1 || nx * ny * nz < 2 || !tel_out)
        throw std::invalid_argument("Invalid arguments to verify_stability_resolvent_adjoint");
    const auto t0 = std::chrono::steady_clock::now();
    std::memset(tel_out, 0, sizeof(StabilityResolventTelemetry));
    const StabilityOp op = build_stability_operator(nx, ny, nz, theta_damp);
    Complex lam1, lam_p, lam_m;
    std::vector<Complex> v1, w1, djv, f1, u1, dju, vp, wp, vm, wm;
    double biorth_err = 0.0, eigen_res = 0.0, bp = 0.0, rp = 0.0, bm = 0.0, rm = 0.0;
    solve_dominant_mode(op, Complex(0.05, omega_target), lam1, v1, w1, biorth_err, eigen_res);
    op.dJ.matvec(v1, djv); const double d_sigma = vec_dot<Complex, false>(w1, djv).real();
    const double gain = compute_resolvent_gain(op, omega_target, &f1, &u1);
    op.dJ.matvec(u1, dju); const double d_gain = gain * gain * vec_dot<Complex, false>(f1, dju).real();

    const double eps = 1e-6;
    const StabilityOp op_p = build_stability_operator(nx, ny, nz, theta_damp + eps);
    const StabilityOp op_m = build_stability_operator(nx, ny, nz, theta_damp - eps);
    solve_dominant_mode(op_p, lam1 + Complex(0.02, 0.0), lam_p, vp, wp, bp, rp);
    solve_dominant_mode(op_m, lam1 + Complex(0.02, 0.0), lam_m, vm, wm, bm, rm);
    const double d_sigma_fd = (lam_p.real() - lam_m.real()) / (2.0 * eps);
    const double d_gain_fd = (compute_resolvent_gain(op_p, omega_target) -
                              compute_resolvent_gain(op_m, omega_target)) / (2.0 * eps);
    const auto t1 = std::chrono::steady_clock::now();
    *tel_out = {lam1.real(), lam1.imag(), d_sigma, d_sigma_fd, std::abs(d_sigma - d_sigma_fd),
                gain, d_gain, d_gain_fd, std::abs(d_gain - d_gain_fd), biorth_err, eigen_res,
                std::chrono::duration<double, std::milli>(t1 - t0).count()};
}

}  // namespace cfd_solver::cda
