#include "cfd_solver_abi.h"
#include "flow_ex_helpers.hpp"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"
#include "radiation_common.hpp"
#include "radiation_fvdom.hpp"
#include "radiation_p1.hpp"
#include "radiation_s2s.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

namespace {

inline bool check_temp_physical(const std::vector<double>& t) noexcept {
    for (double tv : t) if (!std::isfinite(tv) || tv < 1.0 || tv > 1e5) return false;
    return true;
}

inline bool check_all_finite_vec(const std::vector<double>& v) noexcept {
    for (double x : v) if (!std::isfinite(x)) return false;
    return true;
}

inline std::vector<int> build_csr_sym_pos(const linear::CSR<double>& a) {
    std::vector<int> sym(a.col.size(), -1);
    for (int i = 0; i < a.n; ++i) {
        const size_t si = static_cast<size_t>(i);
        for (int k = a.row[si]; k < a.row[si + 1]; ++k) {
            const int j = a.col[static_cast<size_t>(k)];
            if (j == i) { sym[static_cast<size_t>(k)] = k; continue; }
            const auto beg = a.col.begin() + a.row[static_cast<size_t>(j)], end = a.col.begin() + a.row[static_cast<size_t>(j) + 1];
            const auto it = std::lower_bound(beg, end, i);
            if (it != end && *it == i) sym[static_cast<size_t>(k)] = static_cast<int>(it - a.col.begin());
        }
    }
    return sym;
}

struct DiluPrecond {
    std::vector<double> d_inv; std::vector<int> diag_pos; bool valid = false;
    void build(const linear::CSR<double>& a, const std::vector<int>& diag_idx, const std::vector<int>& sym_pos) {
        const int n = a.n; diag_pos = diag_idx; d_inv.assign(static_cast<size_t>(n), 0.0); valid = false;
        if (n <= 0 || static_cast<int>(diag_pos.size()) != n) return;
        std::vector<double> d(static_cast<size_t>(n), 0.0), d_orig(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            const int dp = diag_pos[static_cast<size_t>(i)]; if (dp < 0) return;
            d[static_cast<size_t>(i)] = a.val[static_cast<size_t>(dp)]; d_orig[static_cast<size_t>(i)] = std::abs(d[static_cast<size_t>(i)]);
        }
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (!std::isfinite(d[si]) || std::abs(d[si]) < 1e-12 * (std::max)(1.0, d_orig[si])) return;
            const double inv_i = (d_inv[si] = 1.0 / d[si]);
            for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) {
                const int j = a.col[static_cast<size_t>(k)], tpos = sym_pos[static_cast<size_t>(k)];
                if (tpos >= 0 && j > i) d[static_cast<size_t>(j)] -= a.val[static_cast<size_t>(tpos)] * inv_i * a.val[static_cast<size_t>(k)];
            }
        }
        valid = true;
    }
    void apply(const linear::CSR<double>& a, const std::vector<double>& r, std::vector<double>& z) const {
        const int n = a.n; z.resize(static_cast<size_t>(n));
        if (!valid) {
            for (int i = 0; i < n; ++i) {
                const int dp = diag_pos[static_cast<size_t>(i)]; const double dv = (dp >= 0) ? a.val[static_cast<size_t>(dp)] : 1.0;
                z[static_cast<size_t>(i)] = (std::abs(dv) > 1e-30) ? (r[static_cast<size_t>(i)] / dv) : r[static_cast<size_t>(i)];
            }
            return;
        }
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i); double s = r[si];
            for (int k = a.row[si]; k < diag_pos[si]; ++k) s -= a.val[static_cast<size_t>(k)] * z[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            z[si] = s * d_inv[si];
        }
        for (int i = n - 1; i >= 0; --i) {
            const size_t si = static_cast<size_t>(i); double s = 0.0;
            for (int k = diag_pos[si] + 1; k < a.row[si + 1]; ++k) s += a.val[static_cast<size_t>(k)] * z[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            z[si] -= s * d_inv[si];
        }
    }
};

inline double calc_res_vec(const linear::CSR<double>& a, const std::vector<double>& b, const std::vector<double>& x, std::vector<double>& ax, std::vector<double>& r) {
    a.multiply_into(x, ax);
    for (size_t i = 0; i < x.size(); ++i) r[i] = b[i] - ax[i];
    return tree_norm(r);
}

inline linear::SolveReport solve_dilu_bicgstab(
    const linear::CSR<double>& a, const std::vector<double>& b, const DiluPrecond& pre,
    double tol, int max_iters, const std::vector<double>* x_init
) {
    const size_t nu = static_cast<size_t>(a.n);
    linear::SolveReport out; out.x = x_init ? *x_init : std::vector<double>(nu, 0.0);
    std::vector<double> ax(nu, 0.0), r(nu, 0.0);
    const double target = tol * (std::max)(tree_norm(b), 1e-30);
    const double r0n = calc_res_vec(a, b, out.x, ax, r);
    if (!std::isfinite(r0n)) { out.stagnated = true; return out; }
    if (r0n <= target) { out.converged = true; linear::assess_residual(a, b, out); return out; }
    std::vector<double> r0 = r, p(nu, 0.0), v(nu, 0.0), s(nu, 0.0), ph(nu, 0.0), sh(nu, 0.0), t(nu, 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    for (int it = 0; it < max_iters; ++it) {
        const double rho = tree_dot(r0, r);
        if (!std::isfinite(rho) || std::abs(rho) < 1e-300 || !std::isfinite(omega) || std::abs(omega) < 1e-300) { out.stagnated = true; break; }
        const double beta = (rho / rho_old) * (alpha / omega);
        for (size_t i = 0; i < nu; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        pre.apply(a, p, ph); a.multiply_into(ph, v);
        const double den = tree_dot(r0, v);
        if (!std::isfinite(den) || std::abs(den) < 1e-300) { out.stagnated = true; break; }
        alpha = rho / den;
        for (size_t i = 0; i < nu; ++i) s[i] = r[i] - alpha * v[i];
        const double snorm = tree_norm(s);
        if (!std::isfinite(snorm)) { out.stagnated = true; break; }
        if (snorm <= target) { for (size_t i = 0; i < nu; ++i) out.x[i] += alpha * ph[i]; ++out.iterations; out.converged = true; break; }
        pre.apply(a, s, sh); a.multiply_into(sh, t);
        const double tt = tree_dot(t, t);
        if (!std::isfinite(tt) || tt < 1e-300) { out.stagnated = true; break; }
        omega = tree_dot(t, s) / tt;
        if (!std::isfinite(omega)) { out.stagnated = true; break; }
        for (size_t i = 0; i < nu; ++i) { out.x[i] += alpha * ph[i] + omega * sh[i]; r[i] = s[i] - omega * t[i]; }
        rho_old = rho; ++out.iterations;
        const double rn = (it % 16 == 15) ? calc_res_vec(a, b, out.x, ax, r) : tree_norm(r);
        if (!std::isfinite(rn)) { out.stagnated = true; break; }
        if (rn <= target) { out.converged = true; break; }
    }
    if (check_all_finite_vec(out.x)) linear::assess_residual(a, b, out); else out.eta_round = std::numeric_limits<double>::infinity();
    return out;
}

inline linear::SolveReport solve_dilu_fgmres(
    const linear::CSR<double>& a, const std::vector<double>& b, const DiluPrecond& pre,
    double tol, int max_iters, int restart, const std::vector<double>* x_init
) {
    const size_t nu = static_cast<size_t>(a.n);
    linear::SolveReport out; out.x = x_init ? *x_init : std::vector<double>(nu, 0.0);
    const double target = tol * (std::max)(tree_norm(b), 1e-30);
    std::vector<double> ax(nu, 0.0), r(nu, 0.0), w(nu, 0.0);
    double rnorm = calc_res_vec(a, b, out.x, ax, r);
    if (!std::isfinite(rnorm)) { out.stagnated = true; return out; }
    if (rnorm <= target) { out.converged = true; linear::assess_residual(a, b, out); return out; }
    for (int total_its = 0; total_its < max_iters; ) {
        const int m = (std::min)(restart, max_iters - total_its);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(nu, 0.0)), Z(static_cast<size_t>(m), std::vector<double>(nu, 0.0)), H(static_cast<size_t>(m + 1), std::vector<double>(static_cast<size_t>(m), 0.0));
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0), cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);
        for (size_t i = 0; i < nu; ++i) V[0][i] = r[i] / rnorm;
        g[0] = rnorm; int k_done = 0;
        for (int k = 0; k < m; ++k) {
            const size_t sk = static_cast<size_t>(k);
            pre.apply(a, V[sk], Z[sk]); a.multiply_into(Z[sk], w);
            for (int j = 0; j <= k; ++j) {
                const double hij = (H[static_cast<size_t>(j)][sk] = tree_dot(w, V[static_cast<size_t>(j)]));
                for (size_t i = 0; i < nu; ++i) w[i] -= hij * V[static_cast<size_t>(j)][i];
            }
            const double hn = (H[sk + 1][sk] = tree_norm(w));
            if (std::isfinite(hn) && hn > 1e-300) for (size_t i = 0; i < nu; ++i) V[sk + 1][i] = w[i] / hn;
            for (int j = 0; j < k; ++j) {
                const size_t sj = static_cast<size_t>(j);
                const double tmp = cs[sj] * H[sj][sk] + sn[sj] * H[sj + 1][sk];
                H[sj + 1][sk] = -sn[sj] * H[sj][sk] + cs[sj] * H[sj + 1][sk]; H[sj][sk] = tmp;
            }
            const double den = std::hypot(H[sk][sk], H[sk + 1][sk]);
            if (!std::isfinite(den) || den < 1e-300) { out.stagnated = true; break; }
            cs[sk] = H[sk][sk] / den; sn[sk] = H[sk + 1][sk] / den; H[sk][sk] = den; H[sk + 1][sk] = 0.0;
            g[sk + 1] = -sn[sk] * g[sk]; g[sk] *= cs[sk]; k_done = k + 1; ++total_its;
            if (std::abs(g[sk + 1]) <= target) break;
        }
        if (k_done == 0) break;
        std::vector<double> y(static_cast<size_t>(k_done), 0.0);
        for (int i = k_done - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int j = i + 1; j < k_done; ++j) s -= H[static_cast<size_t>(i)][static_cast<size_t>(j)] * y[static_cast<size_t>(j)];
            y[static_cast<size_t>(i)] = s / H[static_cast<size_t>(i)][static_cast<size_t>(i)];
        }
        for (int j = 0; j < k_done; ++j) for (size_t i = 0; i < nu; ++i) out.x[i] += y[static_cast<size_t>(j)] * Z[static_cast<size_t>(j)][i];
        const double nr = calc_res_vec(a, b, out.x, ax, r); out.iterations = total_its;
        if (!std::isfinite(nr)) { out.stagnated = true; break; }
        if (nr <= target) { out.converged = true; break; }
        if (nr >= 0.9999 * rnorm) { out.stagnated = true; break; }
        rnorm = nr;
    }
    if (check_all_finite_vec(out.x)) linear::assess_residual(a, b, out); else out.eta_round = std::numeric_limits<double>::infinity();
    return out;
}

inline linear::SolveReport solve_energy_nonsym(
    const linear::CSR<double>& a, const std::vector<double>& b,
    const std::vector<int>& diag_pos, const std::vector<int>& sym_pos,
    const std::vector<double>* x_init, double tol, int max_iters
) {
    DiluPrecond pre;
    pre.build(a, diag_pos, sym_pos);
    auto rep = solve_dilu_bicgstab(a, b, pre, tol, max_iters, x_init);
    if (!rep.converged || !check_all_finite_vec(rep.x)) {
        const auto* seed = check_all_finite_vec(rep.x) ? &rep.x : x_init;
        auto rep_g = solve_dilu_fgmres(a, b, pre, tol, (std::max)(max_iters, 300), 30, seed);
        if (rep_g.converged || (check_all_finite_vec(rep_g.x) && (!check_all_finite_vec(rep.x) || rep_g.eta_round < rep.eta_round))) {
            rep_g.iterations += rep.iterations; return rep_g;
        }
    }
    return rep;
}

inline bool try_anderson_temp(
    const std::vector<double>& base_x, const std::vector<double>& r_cur,
    const std::vector<std::vector<double>>& dx_hist, const std::vector<std::vector<double>>& dr_hist,
    std::vector<double>& out_x
) {
    const size_t nc = base_x.size(); const int m = static_cast<int>(dr_hist.size());
    std::vector<double> Gm(static_cast<size_t>(m * m), 0.0), ra(static_cast<size_t>(m), 0.0); double ds = 0.0;
    for (int a = 0; a < m; ++a) {
        for (int b = a; b < m; ++b) {
            double s = 0.0; for (size_t i = 0; i < nc; ++i) s += dr_hist[static_cast<size_t>(a)][i] * dr_hist[static_cast<size_t>(b)][i];
            Gm[static_cast<size_t>(a * m + b)] = Gm[static_cast<size_t>(b * m + a)] = s;
        }
        ds = (std::max)(ds, Gm[static_cast<size_t>(a * m + a)]);
        double rv = 0.0; for (size_t i = 0; i < nc; ++i) rv += dr_hist[static_cast<size_t>(a)][i] * r_cur[i];
        ra[static_cast<size_t>(a)] = rv;
    }
    if (!(ds > 1e-300)) return false;
    for (int a = 0; a < m; ++a) Gm[static_cast<size_t>(a * m + a)] += 1e-14 * ds;
    if (!rad::solve_dense_lu_small(m, Gm, ra)) return false;
    std::vector<double> cand(nc);
    for (size_t i = 0; i < nc; ++i) {
        double v = base_x[i];
        for (int a = 0; a < m; ++a) v -= ra[static_cast<size_t>(a)] * (dx_hist[static_cast<size_t>(a)][i] + dr_hist[static_cast<size_t>(a)][i]);
        if (!std::isfinite(v) || v < 1.0 || v > 1e5) return false;
        cand[i] = v;
    }
    out_x.swap(cand); return true;
}

} // namespace

int32_t compute_s2s_viewfactors_impl(
    int32_t n_surfaces, const int32_t* vert_offsets, const double* verts_xyz,
    const double* inward_normals, const double* areas, const double* emissivities, const double* temperatures,
    int32_t enable_sinkhorn, double* vf_out, double* radiosity_out, double* q_net_out
) {
    return rad::compute_s2s_viewfactors_core(
        n_surfaces, vert_offsets, verts_xyz, inward_normals, areas,
        emissivities, temperatures, enable_sinkhorn, vf_out, radiosity_out, q_net_out
    );
}

int32_t run_radiation_cht_impl(
    int64_t n_cells, int64_t n_faces, const int64_t* owner, const int64_t* neighbour,
    const double* cell_centres, const double* cell_volumes, const double* face_centres, const double* face_areas,
    const double* cell_kappa_tensor, const double* cell_kappa, const int32_t* cell_region,
    const double* cell_q_vol, const double* face_mass_flux, int32_t n_patches, const SolverPatchBcC* patches_in,
    const double* patch_emissivity, const double* patch_specularity,
    const SolverConfigC& cfg, const SolverExecConfigC* exec_cfg,
    const SolverRadiationConfigC* rad_cfg_in, const SolverChtConfigC* cht_cfg_in,
    double* t_io, double* g_io, double* q_rad_wall_out, SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    if (!t_io) return CFD_SOLVER_INVALID_ARGUMENT;

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, pm.face_patch_orig.data()
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    const size_t nc = static_cast<size_t>(n_cells), nf = static_cast<size_t>(n_faces);
    const double k_def = (cfg.kappa > 0.0) ? cfg.kappa : 1.0;
    std::vector<int32_t> region(nc, 0);
    std::vector<rad::SymMat3> k_mat(nc, rad::SymMat3::isotropic(k_def));
    for (size_t i = 0; i < nc; ++i) {
        if (cell_region) region[i] = cell_region[i];
        if (cell_kappa_tensor) {
            k_mat[i] = {
                cell_kappa_tensor[6 * i + 0], cell_kappa_tensor[6 * i + 1], cell_kappa_tensor[6 * i + 2],
                cell_kappa_tensor[6 * i + 3], cell_kappa_tensor[6 * i + 4], cell_kappa_tensor[6 * i + 5],
            };
            if (!(k_mat[i].xx > 0.0 && k_mat[i].yy > 0.0 && k_mat[i].zz > 0.0)) {
                throw std::invalid_argument("non-positive diagonal in cell_kappa_tensor");
            }
        } else if (cell_kappa) {
            if (!(cell_kappa[i] > 0.0) || !std::isfinite(cell_kappa[i])) throw std::invalid_argument("invalid cell_kappa");
            k_mat[i] = rad::SymMat3::isotropic(cell_kappa[i]);
        }
    }

    SolverRadiationConfigC rcfg = rad_cfg_in ? *rad_cfg_in : SolverRadiationConfigC{};
    if (rcfg.max_rad_iters <= 0) rcfg.max_rad_iters = (rcfg.model == RAD_FVDOM) ? 240 : 120;
    const SolverChtConfigC ccfg = cht_cfg_in ? *cht_cfg_in : SolverChtConfigC{};
    std::vector<double> patch_eps(pm.patches.size(), -1.0), patch_spec(pm.patches.size(), -1.0);
    for (size_t i = 0; i < pm.patches.size(); ++i) {
        if (patch_emissivity) patch_eps[i] = patch_emissivity[i];
        if (patch_specularity) patch_spec[i] = patch_specularity[i];
    }

    std::vector<double> temp(t_io, t_io + nc), g_rad(nc, 0.0);
    if (g_io) std::copy(g_io, g_io + nc, g_rad.begin());
    std::vector<double> q_vol(nc, 0.0), mdot(nf, 0.0), cp_cell(nc, cfg.cp > 0.0 ? cfg.cp : 1005.0);
    if (cell_q_vol) std::copy(cell_q_vol, cell_q_vol + nc, q_vol.begin());
    if (face_mass_flux) {
        for (int64_t f = 0; f < n_faces; ++f) {
            mdot[static_cast<size_t>(f)] = face_mass_flux[mesh.faces.orig_face_id[static_cast<size_t>(f)]];
        }
    }

    std::vector<double> rad_diag(nc, 0.0), rad_rhs(nc, 0.0), q_rad_patch(pm.patches.size(), 0.0);
    int total_lin_iters = 0, outer_done = 0;
    bool converged = false;
    bool diverged = false;
    double final_res = 0.0;

    auto finish_report = [&](int32_t status_code) -> int32_t {
        std::copy(temp.begin(), temp.end(), t_io);
        if (g_io) std::copy(g_rad.begin(), g_rad.end(), g_io);
        if (q_rad_wall_out) {
            for (size_t i = 0; i < q_rad_patch.size(); ++i) q_rad_wall_out[i] = q_rad_patch[i];
        }
        const auto t1 = std::chrono::steady_clock::now();
        if (report_out) {
            *report_out = SolverReportC{};
            report_out->status = status_code;
            report_out->iterations = outer_done;
            report_out->converged = (status_code == CFD_SOLVER_OK && converged) ? 1 : 0;
            report_out->n_seg0_fast = mesh.n_seg0();
            report_out->n_seg1_corr = mesh.n_seg1();
            report_out->residual_t = final_res;
            report_out->linear_iters_total = total_lin_iters;
            report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
        return status_code;
    };

    if (!check_temp_physical(temp)) {
        final_res = std::numeric_limits<double>::quiet_NaN();
        return finish_report(CFD_SOLVER_DIVERGED);
    }

    auto update_radiation = [&]() -> bool {
        if (!check_temp_physical(temp)) {
            diverged = true;
            converged = false;
            return false;
        }
        if (rcfg.model == RAD_P1) {
            rad::solve_radiation_p1(mesh, sparsity, pm, region, cfg, exec_cfg, rcfg, patch_eps, temp,
                                    g_rad, rad_diag, rad_rhs, q_rad_patch, total_lin_iters);
        } else if (rcfg.model == RAD_FVDOM) {
            rad::solve_radiation_fvdom(mesh, pm, region, rcfg, patch_eps, patch_spec, temp,
                                       g_rad, rad_diag, rad_rhs, q_rad_patch, total_lin_iters);
        }
        if (!check_all_finite_vec(g_rad) || !check_all_finite_vec(q_rad_patch) ||
            !check_all_finite_vec(rad_diag) || !check_all_finite_vec(rad_rhs)) {
            diverged = true;
            converged = false;
            return false;
        }
        return true;
    };

    const double r_contact = (ccfg.r_contact > 0.0) ? ccfg.r_contact : 0.0;
    const bool rad_coupled = (ccfg.enable_radiation_coupling != 0) && (rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM);

    // Precompute interface face list & boundary face temperature estimates for accurate multi-region WLS gradients
    std::vector<double> iface_tf_p(nf, 300.0), iface_tf_n(nf, 300.0);
    auto compute_grad_t = [&](int32_t reg_filter) {
        auto bc_ev = [&](int64_t f, double v_i, double& ov) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::internal;
            const auto& pbc = pm.patches[static_cast<size_t>(pi)];
            if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (pbc.bc_type == BC_SYMMETRY || pbc.t_bc_type == TBC_ZERO_GRADIENT) return ops::ScalarBcKind::neumann_zero;
            if (pbc.t_bc_type == TBC_FIXED_VALUE) { ov = pbc.t_val; return ops::ScalarBcKind::dirichlet; }
            ov = v_i;
            return ops::ScalarBcKind::neumann_zero;
        };
        return ops::compute_gradients_wls(mesh, temp, bc_ev, region.data(), reg_filter);
    };

    auto same_reg_face_terms = [&](int64_t f, bool use_grad, const std::vector<Vec3>& gT,
                                   double& D_star, double& deferred, double& mf_p, double& mf_n) noexcept {
        const size_t sf = static_cast<size_t>(f);
        const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
        const Vec3 dPN = mesh.cell(N) - mesh.cell(P), Sf = mesh.farea(f);
        const double d2 = (std::max)(norm2(dPN), 1e-30);
        const double wN = mesh.faces.beta[sf], wP = 1.0 - wN;
        const rad::SymMat3 Kf = rad::harmonic_tensor_avg(k_mat[static_cast<size_t>(P)], k_mat[static_cast<size_t>(N)], wN, wP);
        const Vec3 Sf_star = Kf.mul(Sf);
        D_star = (std::max)(dot(Sf_star, dPN) / d2, 0.05 * (norm(Sf_star) / std::sqrt(d2)));
        const Vec3 Tf_star = Sf_star - D_star * dPN;
        deferred = use_grad ? (-dot(gT[static_cast<size_t>(P)] * wP + gT[static_cast<size_t>(N)] * wN, Tf_star)) : 0.0;
        const double mf = mdot[sf];
        const double cpf = wP * cp_cell[static_cast<size_t>(P)] + wN * cp_cell[static_cast<size_t>(N)];
        mf_p = (std::max)(0.0, mf) * cpf;
        mf_n = (std::min)(0.0, mf) * cpf;
    };

    auto interface_face_terms = [&](int64_t f, bool use_grad, const std::vector<Vec3>& gT,
                                    double& U_PN, double& corr_PN) noexcept {
        const size_t sf = static_cast<size_t>(f);
        const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
        const Vec3 xf = mesh.fcenter(f), Sf = mesh.farea(f);
        const double Af = (std::max)(mesh.faces.area_mag[sf], 1e-30);
        const Vec3 dPf = xf - mesh.cell(P), dNf = xf - mesh.cell(N);
        const double dp2 = (std::max)(norm2(dPf), 1e-30), dn2 = (std::max)(norm2(dNf), 1e-30);
        const Vec3 sP = k_mat[static_cast<size_t>(P)].mul(Sf), sN = k_mat[static_cast<size_t>(N)].mul(-Sf);
        const double G_P = (std::max)(dot(sP, dPf) / dp2, 0.05 * (norm(sP) / std::sqrt(dp2)));
        const double G_N = (std::max)(dot(sN, dNf) / dn2, 0.05 * (norm(sN) / std::sqrt(dn2)));
        const Vec3 ts_P = sP - G_P * dPf, ts_N = sN - G_N * dNf;
        U_PN = 1.0 / (1.0 / (std::max)(G_P, 1e-30) + r_contact / Af + 1.0 / (std::max)(G_N, 1e-30));
        const double cP = use_grad ? (dot(gT[static_cast<size_t>(P)], ts_P) / G_P) : 0.0;
        const double cN = use_grad ? (dot(gT[static_cast<size_t>(N)], ts_N) / G_N) : 0.0;
        corr_PN = cP + cN;
    };

    auto outer_bdy_terms = [&](int64_t f, bool use_grad, const std::vector<Vec3>& gT, double& d_add, double& r_add) noexcept {
        const size_t sf = static_cast<size_t>(f);
        const int32_t pi = mesh.faces.patch_idx[sf];
        d_add = 0.0; r_add = 0.0;
        if (pi < 0) return;
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        const int64_t P = mesh.faces.owner[sf];
        // Upwind convective boundary flux in non-conservative bounded form (div(phi,T) - Sp(div(phi),T)):
        // outflow contributes 0; inflow contributes (-mf)*cp*(T_P - T_in).
        if (pbc.bc_type != BC_EMPTY && pbc.bc_type != BC_SYMMETRY) {
            const double mf = mdot[sf];
            const double cp_p = cp_cell[static_cast<size_t>(P)];
            if (mf < 0.0) {
                const double t_in = (pbc.t_bc_type == TBC_FIXED_VALUE)
                                        ? pbc.t_val
                                        : ((cfg.t_ref > 1.0) ? cfg.t_ref : 300.0);
                d_add += (-mf) * cp_p;
                r_add += (-mf) * cp_p * t_in;
            }
        }
        if (pbc.bc_type == BC_EMPTY || pbc.bc_type == BC_SYMMETRY || pbc.t_bc_type == TBC_ZERO_GRADIENT) return;
        const double Af = mesh.faces.area_mag[sf];
        if (pbc.t_bc_type == TBC_FIXED_FLUX) { r_add += pbc.q_val * Af; return; }
        const Vec3 dPf = mesh.fcenter(f) - mesh.cell(P), Sf = mesh.farea(f);
        const double d2 = (std::max)(norm2(dPf), 1e-30);
        const Vec3 Sf_star = k_mat[static_cast<size_t>(P)].mul(Sf);
        const double Dw = (std::max)(dot(Sf_star, dPf) / d2, 0.05 * (norm(Sf_star) / std::sqrt(d2)));
        const double Cnon = use_grad ? (-dot(gT[static_cast<size_t>(P)], Sf_star - Dw * dPf)) : 0.0;
        if (pbc.t_bc_type == TBC_FIXED_VALUE) {
            d_add += Dw;
            r_add += Dw * pbc.t_val - Cnon;
        } else if (pbc.t_bc_type == TBC_ROBIN_CHT) {
            const double ha = (std::max)(pbc.q_val, 0.0) * Af;
            const double geff = (Dw * ha) / (std::max)(Dw + ha, 1e-30);
            d_add += geff;
            r_add += geff * pbc.t_val - (geff / (std::max)(Dw, 1e-30)) * Cnon;
        }
    };

    const int max_cht = (ccfg.max_cht_iters > 0) ? ccfg.max_cht_iters : 35;
    const double tol_cht = (ccfg.cht_tol > 0.0) ? ccfg.cht_tol : 1e-10;
    const double tol_lin = (cfg.linear_tol > 0.0) ? cfg.linear_tol : 1e-13;

    if (ccfg.coupling_mode == CHT_AITKEN_ROBIN_ROBIN) {
        std::map<int32_t, int32_t> reg_map;
        std::vector<int32_t> reg_ids, cell_ridx(nc, 0), g2l(nc, 0);
        std::vector<std::vector<int64_t>> reg_cells;
        for (size_t c = 0; c < nc; ++c) {
            const int32_t r = region[c];
            auto it = reg_map.find(r);
            if (it == reg_map.end()) {
                const int32_t idx = static_cast<int32_t>(reg_ids.size());
                reg_map[r] = idx;
                reg_ids.push_back(r);
                reg_cells.emplace_back();
            }
            const int32_t ridx = reg_map[r];
            cell_ridx[c] = ridx;
            g2l[c] = static_cast<int32_t>(reg_cells[static_cast<size_t>(ridx)].size());
            reg_cells[static_cast<size_t>(ridx)].push_back(static_cast<int64_t>(c));
        }

        const int32_t n_reg = static_cast<int32_t>(reg_ids.size());
        std::vector<linear::CSR<double>> reg_mats(static_cast<size_t>(n_reg));
        std::vector<std::vector<int>> reg_diag_pos(static_cast<size_t>(n_reg));
        std::vector<std::vector<int>> reg_sym_pos(static_cast<size_t>(n_reg));
        for (int32_t r = 0; r < n_reg; ++r) {
            const int32_t nr = static_cast<int32_t>(reg_cells[static_cast<size_t>(r)].size());
            std::vector<std::vector<int32_t>> adj(static_cast<size_t>(nr));
            for (int64_t f = 0; f < n_faces; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
                if (N < 0 || cell_ridx[static_cast<size_t>(P)] != r || cell_ridx[static_cast<size_t>(N)] != r) continue;
                const int32_t lP = g2l[static_cast<size_t>(P)], lN = g2l[static_cast<size_t>(N)];
                adj[static_cast<size_t>(lP)].push_back(lN);
                adj[static_cast<size_t>(lN)].push_back(lP);
            }
            linear::CSR<double>& rm = reg_mats[static_cast<size_t>(r)];
            rm.n = nr; rm.cols = nr; rm.row.assign(static_cast<size_t>(nr + 1), 0);
            reg_diag_pos[static_cast<size_t>(r)].assign(static_cast<size_t>(nr), 0);
            for (int32_t i = 0; i < nr; ++i) {
                auto& row_c = adj[static_cast<size_t>(i)];
                row_c.push_back(i);
                std::sort(row_c.begin(), row_c.end());
                row_c.erase(std::unique(row_c.begin(), row_c.end()), row_c.end());
                rm.row[static_cast<size_t>(i + 1)] = rm.row[static_cast<size_t>(i)] + static_cast<int>(row_c.size());
                for (int32_t c : row_c) {
                    if (c == i) reg_diag_pos[static_cast<size_t>(r)][static_cast<size_t>(i)] = static_cast<int>(rm.col.size());
                    rm.col.push_back(c);
                }
            }
            rm.val.assign(rm.col.size(), 0.0);
            reg_sym_pos[static_cast<size_t>(r)] = build_csr_sym_pos(rm);
        }

        auto add_entry = [&](int32_t r, int32_t lr, int32_t lc, double v) {
            linear::CSR<double>& rm = reg_mats[static_cast<size_t>(r)];
            for (int k = rm.row[static_cast<size_t>(lr)]; k < rm.row[static_cast<size_t>(lr + 1)]; ++k) {
                if (rm.col[static_cast<size_t>(k)] == lc) { rm.val[static_cast<size_t>(k)] += v; return; }
            }
        };

        std::vector<Vec3> gT_all(nc);
        auto refresh_region_grad = [&](int32_t ridx) {
            const auto gr = compute_grad_t(reg_ids[static_cast<size_t>(ridx)]);
            for (int64_t gc : reg_cells[static_cast<size_t>(ridx)]) {
                gT_all[static_cast<size_t>(gc)] = gr[static_cast<size_t>(gc)];
            }
        };

        auto solve_region_once = [&](int32_t ridx, int n_sub, bool force_grad) {
            const auto& cells = reg_cells[static_cast<size_t>(ridx)];
            const int32_t nr = static_cast<int32_t>(cells.size());
            linear::CSR<double>& Ar = reg_mats[static_cast<size_t>(ridx)];
            std::vector<double> rhs_r(static_cast<size_t>(nr)), x_r(static_cast<size_t>(nr));
            for (int sub = 0; sub < n_sub; ++sub) {
                const bool use_g = force_grad || (sub > 0);
                if (use_g) refresh_region_grad(ridx);
                const std::vector<Vec3>& gT = gT_all;
                std::fill(Ar.val.begin(), Ar.val.end(), 0.0);
                std::fill(rhs_r.begin(), rhs_r.end(), 0.0);
                for (int32_t li = 0; li < nr; ++li) {
                    const size_t gc = static_cast<size_t>(cells[static_cast<size_t>(li)]);
                    x_r[static_cast<size_t>(li)] = temp[gc];
                    rhs_r[static_cast<size_t>(li)] += q_vol[gc] * mesh.volume[gc];
                    if (rad_coupled || rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM) {
                        Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(li)])] += rad_diag[gc];
                        rhs_r[static_cast<size_t>(li)] += rad_rhs[gc];
                    }
                }
                for (int64_t f = 0; f < n_faces; ++f) {
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t P = mesh.faces.owner[sf], N = mesh.faces.neighbor[sf];
                    if (N < 0) {
                        if (cell_ridx[static_cast<size_t>(P)] != ridx) continue;
                        double d_add = 0.0, r_add = 0.0;
                        outer_bdy_terms(f, use_g, gT, d_add, r_add);
                        const int32_t lP = g2l[static_cast<size_t>(P)];
                        Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(lP)])] += d_add;
                        rhs_r[static_cast<size_t>(lP)] += r_add;
                    } else if (cell_ridx[static_cast<size_t>(P)] == ridx && cell_ridx[static_cast<size_t>(N)] == ridx) {
                        double Ds = 0.0, def = 0.0, mp = 0.0, mn = 0.0;
                        same_reg_face_terms(f, use_g, gT, Ds, def, mp, mn);
                        const int32_t lP = g2l[static_cast<size_t>(P)], lN = g2l[static_cast<size_t>(N)];
                        // Non-conservative bounded upwind form (div(phi,T) - Sp(div(phi),T)): zero row sum even if div(m) != 0.
                        Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(lP)])] += Ds - mn;
                        add_entry(ridx, lP, lN, -Ds + mn);
                        Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(lN)])] += Ds + mp;
                        add_entry(ridx, lN, lP, -Ds - mp);
                        rhs_r[static_cast<size_t>(lP)] -= def;
                        rhs_r[static_cast<size_t>(lN)] += def;
                    } else if (cell_ridx[static_cast<size_t>(P)] == ridx || cell_ridx[static_cast<size_t>(N)] == ridx) {
                        double U_pn = 0.0, c_pn = 0.0;
                        interface_face_terms(f, use_g, gT, U_pn, c_pn);
                        if (cell_ridx[static_cast<size_t>(P)] == ridx) {
                            const int32_t lP = g2l[static_cast<size_t>(P)];
                            Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(lP)])] += U_pn;
                            rhs_r[static_cast<size_t>(lP)] += U_pn * (temp[static_cast<size_t>(N)] + c_pn);
                        } else {
                            const int32_t lN = g2l[static_cast<size_t>(N)];
                            Ar.val[static_cast<size_t>(reg_diag_pos[static_cast<size_t>(ridx)][static_cast<size_t>(lN)])] += U_pn;
                            rhs_r[static_cast<size_t>(lN)] += U_pn * (temp[static_cast<size_t>(P)] - c_pn);
                        }
                    }
                }
                const auto rep = solve_energy_nonsym(
                    Ar, rhs_r, reg_diag_pos[static_cast<size_t>(ridx)],
                    reg_sym_pos[static_cast<size_t>(ridx)], &x_r, tol_lin, 500
                );
                total_lin_iters += rep.iterations;
                if (!check_temp_physical(rep.x)) {
                    for (int32_t li = 0; li < nr; ++li) temp[static_cast<size_t>(cells[static_cast<size_t>(li)])] = rep.x[static_cast<size_t>(li)];
                    diverged = true;
                    converged = false;
                    final_res = std::numeric_limits<double>::quiet_NaN();
                    break;
                }
                double diff = 0.0;
                for (int32_t li = 0; li < nr; ++li) {
                    const size_t gc = static_cast<size_t>(cells[static_cast<size_t>(li)]);
                    diff = (std::max)(diff, std::abs(rep.x[static_cast<size_t>(li)] - temp[gc]));
                    temp[gc] = rep.x[static_cast<size_t>(li)];
                    x_r[static_cast<size_t>(li)] = rep.x[static_cast<size_t>(li)];
                }
                if (diff < 1e-11 || (sub == 0 && !use_g && mesh.n_seg1() == 0 && n_reg == 1)) break;
            }
        };

        std::vector<double> x_cur = temp, x_prev(nc, 0.0), r_cur(nc, 0.0), r_prev(nc, 0.0);
        std::vector<std::vector<double>> dx_hist, dr_hist;
        double omega = (ccfg.aitken_omega_init > 0.0) ? ccfg.aitken_omega_init : 1.0;

        for (int outer = 1; outer <= max_cht; ++outer) {
            outer_done = outer;
            temp = x_cur;
            if ((rad_coupled || (outer == 1 && (rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM))) && !update_radiation()) break;
            if (outer > 1) {
                for (int32_t r = 0; r < n_reg; ++r) refresh_region_grad(r);
            }
            for (int32_t r = 0; r < n_reg && !diverged; ++r) solve_region_once(r, 8, outer > 1);
            for (int32_t r = n_reg - 2; r >= 0 && !diverged; --r) solve_region_once(r, 8, true);
            if (diverged) break;

            double max_r = 0.0;
            for (size_t i = 0; i < nc; ++i) {
                r_cur[i] = temp[i] - x_cur[i];
                max_r = (std::max)(max_r, std::abs(r_cur[i]));
            }
            final_res = max_r;
            if (max_r < tol_cht && outer >= 2) { converged = true; break; }

            if (outer == 1) {
                x_prev = x_cur; r_prev = r_cur;
                for (size_t i = 0; i < nc; ++i) x_cur[i] += omega * r_cur[i];
            } else {
                std::vector<double> dx(nc), dr(nc);
                double num = 0.0, den = 0.0;
                for (size_t i = 0; i < nc; ++i) {
                    dx[i] = x_cur[i] - x_prev[i];
                    dr[i] = r_cur[i] - r_prev[i];
                    num += r_prev[i] * dr[i];
                    den += dr[i] * dr[i];
                }
                if (den > 1e-30) omega = std::clamp(-omega * (num / den), 0.05, 2.5);
                if (dx_hist.size() >= 4) { dx_hist.erase(dx_hist.begin()); dr_hist.erase(dr_hist.begin()); }
                dx_hist.push_back(std::move(dx)); dr_hist.push_back(std::move(dr));
                x_prev = x_cur; r_prev = r_cur;
                std::vector<double> base_x(nc);
                for (size_t i = 0; i < nc; ++i) base_x[i] = x_cur[i] + r_cur[i];
                if (!try_anderson_temp(base_x, r_cur, dx_hist, dr_hist, x_cur)) {
                    for (size_t i = 0; i < nc; ++i) x_cur[i] += omega * r_cur[i];
                }
            }
            if (!check_temp_physical(x_cur)) {
                temp = x_cur;
                diverged = true;
                converged = false;
                break;
            }
            temp = x_cur;
        }
        // Final synchronized cleanup solve ALSO includes rad_diag and rad_rhs
        for (int32_t r = 0; r < n_reg && !diverged; ++r) solve_region_once(r, 1, true);
    } else {
        // Monolithic multi-region anisotropic tensor + radiation solver
        std::vector<double> t_prev = temp, x_prev(nc, 0.0), r_prev(nc, 0.0);
        std::vector<std::vector<double>> dx_hist, dr_hist;
        linear::CSR<double> mat = sparsity.create_zero_matrix();
        const std::vector<int> mat_sym_pos = build_csr_sym_pos(mat);
        std::vector<double> rhs(nc, 0.0);

        for (int outer = 1; outer <= max_cht; ++outer) {
            outer_done = outer;
            t_prev = temp;
            if ((rad_coupled || (outer == 1 && (rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM))) && !update_radiation()) break;

            const bool use_g = (outer > 1);
            std::vector<Vec3> gT(nc);
            if (use_g) {
                std::map<int32_t, std::vector<Vec3>> reg_grads;
                for (size_t i = 0; i < nc; ++i) {
                    if (reg_grads.find(region[i]) == reg_grads.end()) reg_grads[region[i]] = compute_grad_t(region[i]);
                }
                for (size_t i = 0; i < nc; ++i) gT[i] = reg_grads[region[i]][i];
            }

            std::fill(mat.val.begin(), mat.val.end(), 0.0);
            std::fill(rhs.begin(), rhs.end(), 0.0);
            for (size_t i = 0; i < nc; ++i) {
                rhs[i] += q_vol[i] * mesh.volume[i];
                if (rad_coupled || rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM) {
                    mat.val[static_cast<size_t>(sparsity.diag_pos[i])] += rad_diag[i];
                    rhs[i] += rad_rhs[i];
                }
            }

            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    if (nb < 0) {
                        double da = 0.0, ra = 0.0;
                        outer_bdy_terms(f, use_g, gT, da, ra);
                        mat.val[static_cast<size_t>(sparsity.diag_pos[si])] += da;
                        rhs[si] += ra;
                    } else if (pn == i) {
                        const size_t so = static_cast<size_t>(nb);
                        // Look up N->P CSR entry on owner pass
                        int n_to_p_pos = -1;
                        int64_t nr0 = 0, nr1 = 0;
                        mesh.cell_faces.row_bounds(nb, nr0, nr1);
                        for (int64_t nk = nr0; nk < nr1; ++nk) {
                            if (mesh.cell_faces.faces[static_cast<size_t>(nk)] == f) {
                                n_to_p_pos = sparsity.cell_face_csr_pos[static_cast<size_t>(nk)];
                                break;
                            }
                        }
                        if (region[si] == region[so]) {
                            double Ds = 0.0, def = 0.0, mp = 0.0, mn = 0.0;
                            same_reg_face_terms(f, use_g, gT, Ds, def, mp, mn);
                            // Non-conservative bounded upwind form (div(phi,T) - Sp(div(phi),T)).
                            mat.val[static_cast<size_t>(sparsity.diag_pos[si])] += Ds - mn;
                            mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] += (-Ds + mn);
                            mat.val[static_cast<size_t>(sparsity.diag_pos[so])] += Ds + mp;
                            if (n_to_p_pos >= 0) mat.val[static_cast<size_t>(n_to_p_pos)] += (-Ds - mp);
                            rhs[si] -= def;
                            rhs[so] += def;
                        } else {
                            double U_pn = 0.0, c_pn = 0.0;
                            interface_face_terms(f, use_g, gT, U_pn, c_pn);
                            mat.val[static_cast<size_t>(sparsity.diag_pos[si])] += U_pn;
                            mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] += (-U_pn);
                            mat.val[static_cast<size_t>(sparsity.diag_pos[so])] += U_pn;
                            if (n_to_p_pos >= 0) mat.val[static_cast<size_t>(n_to_p_pos)] += (-U_pn);
                            rhs[si] += U_pn * c_pn;
                            rhs[so] -= U_pn * c_pn;
                        }
                    }
                }
            }

            const bool use_gpu_dispatch = exec_cfg &&
                (exec_cfg->backend_mode == BACKEND_CUDA_FP32_AMG || exec_cfg->backend_mode == BACKEND_CUDA_FP64);
            const auto rep = use_gpu_dispatch
                ? dispatch_linear_solve(mesh, sparsity, mat, rhs, &temp, false, cfg, exec_cfg, tol_lin, 500)
                : solve_energy_nonsym(mat, rhs, sparsity.diag_pos, mat_sym_pos, &temp, tol_lin, 500);
            total_lin_iters += rep.iterations;
            temp = rep.x;
            if (!check_temp_physical(temp)) {
                diverged = true;
                converged = false;
                final_res = std::numeric_limits<double>::quiet_NaN();
                break;
            }

            double max_r = 0.0;
            std::vector<double> r_cur(nc);
            for (size_t i = 0; i < nc; ++i) {
                r_cur[i] = temp[i] - t_prev[i];
                max_r = (std::max)(max_r, std::abs(r_cur[i]));
            }
            final_res = max_r;
            if (max_r < tol_cht && outer >= 2) { converged = true; break; }

            if (outer == 1) {
                x_prev = t_prev; r_prev = r_cur;
            } else {
                std::vector<double> dx(nc), dr(nc);
                for (size_t i = 0; i < nc; ++i) { dx[i] = t_prev[i] - x_prev[i]; dr[i] = r_cur[i] - r_prev[i]; }
                if (dx_hist.size() >= 4) { dx_hist.erase(dx_hist.begin()); dr_hist.erase(dr_hist.begin()); }
                dx_hist.push_back(std::move(dx)); dr_hist.push_back(std::move(dr));
                x_prev = t_prev; r_prev = r_cur;
                try_anderson_temp(temp, r_cur, dx_hist, dr_hist, temp);
            }
        }
    }

    if (!diverged && (rcfg.model == RAD_P1 || rcfg.model == RAD_FVDOM)) {
        update_radiation();
    }
    return finish_report(diverged ? CFD_SOLVER_DIVERGED : CFD_SOLVER_OK);
}

} // namespace cfd_solver
