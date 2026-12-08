#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "linear_solvers.hpp"

namespace cfd_solver::cluster_c {

constexpr double kRgas = 8.31446261815324;
constexpr double kSigmaSB = 5.670374419e-8;
constexpr double kPi = 3.14159265358979323846;

// Adds symmetric conductance `af` for internal face `f` (owner p, neighbour n) into CSR `a`.
inline void AddInternalFaceConductance(
    const FvmMeshLayout& mesh, const linear::SparsityMap& sp,
    linear::CSR<double>& a, int64_t f, int64_t p, int64_t n, double af
) noexcept {
    a.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(p)])] += af;
    a.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(n)])] += af;
    const int64_t cells[2] = {p, n};
    for (int64_t c : cells) {
        int64_t b0 = 0, e0 = 0;
        mesh.cell_faces.row_bounds(c, b0, e0);
        for (int64_t k = b0; k < e0; ++k) {
            if (mesh.cell_faces.faces[static_cast<size_t>(k)] == f) {
                a.val[static_cast<size_t>(sp.cell_face_csr_pos[static_cast<size_t>(k)])] -= af;
                break;
            }
        }
    }
}

// FP64 Jacobi-preconditioned Conjugate Gradient solver for SPD systems.
inline int SolvePcgFp64(
    const linear::CSR<double>& a, const std::vector<double>& b,
    std::vector<double>& x, double tol = 1e-13, int max_iters = 4000
) {
    const int n = a.n;
    if (n <= 0) return 0;
    if (static_cast<int>(x.size()) != n) x.assign(static_cast<size_t>(n), 0.0);

    std::vector<double> inv_d(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        for (int k = a.row[static_cast<size_t>(i)]; k < a.row[static_cast<size_t>(i) + 1]; ++k) {
            if (a.col[static_cast<size_t>(k)] == i && std::abs(a.val[static_cast<size_t>(k)]) > 1e-30) {
                inv_d[static_cast<size_t>(i)] = 1.0 / a.val[static_cast<size_t>(k)];
                break;
            }
        }
    }

    std::vector<double> ax, r(static_cast<size_t>(n), 0.0), z(static_cast<size_t>(n), 0.0);
    a.multiply_into(x, ax);
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        r[si] = b[si] - ax[si];
        z[si] = r[si] * inv_d[si];
    }
    std::vector<double> p = z, ap(static_cast<size_t>(n), 0.0);
    const double target = tol * std::max(tree_norm(b), 1.0);
    double rz = tree_dot(r, z);
    int it = 0;
    for (; it < max_iters; ++it) {
        if (tree_norm(r) <= target) break;
        a.multiply_into(p, ap);
        const double pap = tree_dot(p, ap);
        if (!(pap > 1e-300)) break;
        const double alpha = rz / pap;
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            x[si] += alpha * p[si];
            r[si] -= alpha * ap[si];
            z[si] = r[si] * inv_d[si];
        }
        const double rz_next = tree_dot(r, z);
        if (std::abs(rz) < 1e-300) break;
        const double beta = rz_next / rz;
        for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = z[static_cast<size_t>(i)] + beta * p[static_cast<size_t>(i)];
        rz = rz_next;
    }
    return it;
}

inline Vec3 Solve3x3Small(std::array<std::array<double, 3>, 3> m, Vec3 rhs) noexcept {
    double b[3] = {rhs.x, rhs.y, rhs.z};
    for (int k = 0; k < 3; ++k) {
        int piv = k;
        for (int i = k + 1; i < 3; ++i) {
            if (std::abs(m[i][k]) > std::abs(m[piv][k])) piv = i;
        }
        if (std::abs(m[piv][k]) < 1e-24) { m[k][k] += 1e-18; continue; }
        if (piv != k) { std::swap(m[k], m[piv]); std::swap(b[k], b[piv]); }
        const double d = m[k][k];
        for (int j = k; j < 3; ++j) m[k][j] /= d;
        b[k] /= d;
        for (int i = 0; i < 3; ++i) {
            if (i == k) continue;
            const double f = m[i][k];
            for (int j = k; j < 3; ++j) m[i][j] -= f * m[k][j];
            b[i] -= f * b[k];
        }
    }
    return {b[0], b[1], b[2]};
}

// ============================================================================
// 1. Battery 2-RC Thevenin ECM + 4-Stage Hatchard-Spotnitz Thermal Runaway
// ============================================================================
struct BatteryTelemetry {
    double v_term = 0.0, v_ocv = 0.0, q_irr_w = 0.0, q_rev_w = 0.0, q_abuse_w = 0.0, t_max_k = 0.0;
};

struct AbuseStage { double a_pre, e_act, h_vol; };
constexpr std::array<AbuseStage, 4> kAbuseStages = {{
    {1.667e15, 1.3508e5, 2.57e5 * 610.4},   // SEI decomposition
    {2.500e13, 1.3508e5, 1.714e6 * 610.4},  // Anode-solvent + SEI tunneling
    {6.667e13, 1.3960e5, 3.14e5 * 1221.0},  // Cathode autocatalytic
    {5.140e25, 2.7400e5, 1.55e5 * 406.9},   // Electrolyte decomposition
}};
constexpr double kTSeiRef = 0.033;

inline double BatteryDuDt(double soc) noexcept {
    const double s = std::clamp(soc, 0.0, 1.0);
    return 1e-3 * (-0.28 + 0.52 * std::sin(2.0 * kPi * s - 0.4) - 0.15 * std::cos(4.0 * kPi * s));
}

inline double BatteryOcv(double soc, double temp_k) noexcept {
    const double s = std::clamp(soc, 0.001, 0.999);
    const double u_ref = 3.425 + 0.685 * s - 0.195 * s * s + 0.285 * s * s * s
                       - 0.042 * std::exp(-28.0 * s) + 0.035 * std::tanh(14.0 * (s - 0.88));
    return u_ref + BatteryDuDt(s) * (temp_k - 298.15);
}

struct EcmOut { double v_term = 0.0, v_ocv = 0.0, q_irr_w = 0.0, q_rev_w = 0.0; };

inline EcmOut Step2RcEcm(
    double& soc, double& v1, double& v2, double current_a, double temp_k, double dt, double capacity_ah
) noexcept {
    const double s = std::clamp(soc, 0.02, 0.98);
    const double tc = std::clamp(temp_k, 240.0, 1200.0);
    const double arr_r = std::exp(1800.0 * (1.0 / tc - 1.0 / 298.15));
    const double soc_fac = 1.0 + 0.25 * (1.0 - s);
    const double r0 = 0.014 * arr_r * soc_fac;
    const double r1 = 0.006 * arr_r * soc_fac, c1 = 2400.0 / arr_r;
    const double r2 = 0.012 * arr_r * soc_fac, c2 = 11000.0 / arr_r;
    const double e1 = std::exp(-dt / std::max(1e-9, r1 * c1));
    const double e2 = std::exp(-dt / std::max(1e-9, r2 * c2));
    v1 = v1 * e1 + current_a * r1 * (1.0 - e1);
    v2 = v2 * e2 + current_a * r2 * (1.0 - e2);

    const double u_ocv = BatteryOcv(soc, tc);
    const double v_term = u_ocv - current_a * r0 - v1 - v2;
    const double q_irr = std::max(0.0, current_a * (u_ocv - v_term));
    const double q_rev = current_a * tc * BatteryDuDt(soc);
    soc = std::clamp(soc - current_a * dt / (3600.0 * std::max(capacity_ah, 1e-6)), 0.0, 1.0);
    return {v_term, u_ocv, q_irr, q_rev};
}

struct PatankarAbuseOut { std::array<double, 4> c_new{}; double t_sei_new = kTSeiRef, released_j = 0.0; };

inline PatankarAbuseOut EvalPatankarAbuse(
    const std::array<double, 4>& c_old, double t_sei_old, double t_cand, double dt, double cell_vol
) noexcept {
    PatankarAbuseOut out;
    const double tc = std::max(t_cand, 1.0);
    const double t_sei_safe = std::max(t_sei_old, kTSeiRef);
    const double z0 = dt * kAbuseStages[0].a_pre * std::exp(-kAbuseStages[0].e_act / (kRgas * tc));
    const double z1 = dt * kAbuseStages[1].a_pre * std::exp(-kAbuseStages[1].e_act / (kRgas * tc)) *
                      std::exp(-t_sei_safe / kTSeiRef);
    const double z2 = dt * kAbuseStages[2].a_pre * std::exp(-kAbuseStages[2].e_act / (kRgas * tc));
    const double z3 = dt * kAbuseStages[3].a_pre * std::exp(-kAbuseStages[3].e_act / (kRgas * tc));

    out.c_new[0] = std::clamp(c_old[0] / (1.0 + z0), 0.0, 1.0);
    out.c_new[1] = std::clamp(c_old[1] / (1.0 + z1), 0.0, 1.0);
    out.t_sei_new = t_sei_safe + std::max(0.0, c_old[1] - out.c_new[1]);
    out.c_new[2] = (c_old[2] <= 0.0) ? 0.0
        : std::clamp(1.0 - (1.0 - c_old[2]) / (1.0 + z2 * c_old[2]), c_old[2], 1.0);
    out.c_new[3] = std::clamp(c_old[3] / (1.0 + z3), 0.0, 1.0);

    double rel_vol = 0.0;
    for (size_t k = 0; k < 4; ++k) rel_vol += std::abs(out.c_new[k] - c_old[k]) * kAbuseStages[k].h_vol;
    out.released_j = rel_vol * cell_vol;
    return out;
}

inline BatteryTelemetry step_battery_coupled(
    const FvmMeshLayout& mesh, double* t_io, double* soc_io, double* v1_io, double* v2_io,
    double* c_sei_io, double* c_ne_io, double* alpha_pe_io, double* c_e_io, double* t_sei_io,
    const SolverBatteryMhdConfigC& cfg, int& total_lin_iters
) {
    const int64_t nc = mesh.n_cells;
    const int substeps = std::max(1, cfg.substeps);
    const double dt_sub = cfg.dt / static_cast<double>(substeps);
    const double cap_ah = (cfg.capacity_ah > 0.0) ? cfg.capacity_ah : 5.0;
    const double rho_cp = (cfg.rho_cp > 0.0) ? cfg.rho_cp : 2.5e6;
    const double h_cool = std::max(0.0, cfg.h_coolant);
    const double t_cool = (cfg.t_coolant > 0.0) ? cfg.t_coolant : 298.15;
    const double tol = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-12;
    const int max_lin = (cfg.max_linear_iters > 0) ? cfg.max_linear_iters : 1000;
    constexpr double kTherm = 2.0;

    double v_total = 0.0;
    for (int64_t c = 0; c < nc; ++c) v_total += mesh.volume[static_cast<size_t>(c)];
    v_total = std::max(v_total, 1e-30);

    const linear::SparsityMap sp = linear::build_cell_sparsity(mesh);
    linear::CSR<double> a_mat = sp.create_zero_matrix();
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0), t_vec(t_io, t_io + nc);

    for (int64_t c = 0; c < nc; ++c) {
        const size_t sc = static_cast<size_t>(c);
        a_mat.val[static_cast<size_t>(sp.diag_pos[sc])] = rho_cp * mesh.volume[sc] / dt_sub;
    }
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
        if (n >= 0) {
            AddInternalFaceConductance(mesh, sp, a_mat, f, p, n, kTherm * mesh.faces.alpha[sf]);
        } else {
            a_mat.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(p)])] += h_cool * mesh.faces.area_mag[sf];
        }
    }

    BatteryTelemetry tel{};
    total_lin_iters = 0;
    for (int sub = 0; sub < substeps; ++sub) {
        double v_term_sum = 0.0, v_ocv_sum = 0.0, q_irr_tot = 0.0, q_rev_tot = 0.0, q_abuse_tot = 0.0;
        for (int64_t c = 0; c < nc; ++c) {
            const size_t sc = static_cast<size_t>(c);
            const double vc = mesh.volume[sc], w_vol = vc / v_total;
            const EcmOut ecm = Step2RcEcm(soc_io[c], v1_io[c], v2_io[c], cfg.current_a, t_vec[sc], dt_sub, cap_ah);
            v_term_sum += ecm.v_term * w_vol;
            v_ocv_sum += ecm.v_ocv * w_vol;
            const double q_irr_c = ecm.q_irr_w * w_vol, q_rev_c = ecm.q_rev_w * w_vol;
            q_irr_tot += q_irr_c;
            q_rev_tot += q_rev_c;

            const std::array<double, 4> c_old = {
                std::clamp(c_sei_io[c], 0.0, 1.0), std::clamp(c_ne_io[c], 0.0, 1.0),
                std::clamp(alpha_pe_io[c], 0.0, 1.0), std::clamp(c_e_io[c], 0.0, 1.0)
            };
            const double t_sei_old = std::max(t_sei_io[c], kTSeiRef), cap_c = rho_cp * vc;
            double max_budget_j = 0.0;
            for (size_t k = 0; k < 4; ++k) max_budget_j += ((k == 2) ? (1.0 - c_old[k]) : c_old[k]) * kAbuseStages[k].h_vol * vc;
            const double q_ext_w = q_irr_c + q_rev_c;
            double lo = std::max(1.0, t_vec[sc] + dt_sub * q_ext_w / cap_c);
            double hi = lo + max_budget_j / cap_c + 1.0;
            for (int it = 0; it < 80; ++it) {
                const double mid = 0.5 * (lo + hi);
                const auto trial = EvalPatankarAbuse(c_old, t_sei_old, mid, dt_sub, vc);
                if (cap_c * (mid - t_vec[sc]) - dt_sub * q_ext_w - trial.released_j > 0.0) hi = mid;
                else lo = mid;
            }
            const double t_next = 0.5 * (lo + hi);
            const auto upd = EvalPatankarAbuse(c_old, t_sei_old, t_next, dt_sub, vc);
            c_sei_io[c] = upd.c_new[0]; c_ne_io[c] = upd.c_new[1];
            alpha_pe_io[c] = upd.c_new[2]; c_e_io[c] = upd.c_new[3];
            t_sei_io[c] = upd.t_sei_new; t_vec[sc] = t_next;
            q_abuse_tot += upd.released_j / dt_sub;
        }
        for (int64_t c = 0; c < nc; ++c) rhs[static_cast<size_t>(c)] = (rho_cp * mesh.volume[static_cast<size_t>(c)] / dt_sub) * t_vec[static_cast<size_t>(c)];
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            if (mesh.faces.neighbor[sf] < 0) rhs[static_cast<size_t>(mesh.faces.owner[sf])] += h_cool * mesh.faces.area_mag[sf] * t_cool;
        }
        total_lin_iters += (nc == 1)
            ? (t_vec[0] = rhs[0] / std::max(a_mat.val[0], 1e-30), 1)
            : SolvePcgFp64(a_mat, rhs, t_vec, tol, max_lin);
        double t_max = *std::max_element(t_vec.begin(), t_vec.end());
        tel = {v_term_sum, v_ocv_sum, q_irr_tot, q_rev_tot, q_abuse_tot, t_max};
    }
    for (int64_t c = 0; c < nc; ++c) t_io[c] = t_vec[static_cast<size_t>(c)];
    return tel;
}

// ============================================================================
// 2. Ni et al. (2007) 4-Step Current-Conservative MHD on Unstructured 3D Mesh
// ============================================================================
struct MhdSolveStats { double max_div_j = 0.0; int linear_iters = 0, nonorth_iters = 0; };

inline std::vector<Vec3> ComputePhiWlsGrad(
    const FvmMeshLayout& mesh, const std::vector<double>& phi,
    const std::vector<int32_t>& bc_type, const std::vector<double>& bc_val,
    const std::vector<double>& sigma_f, const std::vector<double>& base_f
) {
    const int64_t nc = mesh.n_cells;
    std::vector<Vec3> grad(static_cast<size_t>(nc), {0.0, 0.0, 0.0});
    for (int64_t c = 0; c < nc; ++c) {
        std::array<std::array<double, 3>, 3> mat{};
        Vec3 rhs{}, xc = mesh.cell(c);
        int64_t b0 = 0, e0 = 0;
        mesh.cell_faces.row_bounds(c, b0, e0);
        for (int64_t k = b0; k < e0; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
            const int64_t other = (p == c) ? n : p;
            Vec3 d{};
            double dphi = 0.0;
            if (other >= 0) {
                d = mesh.cell(other) - xc;
                dphi = phi[static_cast<size_t>(other)] - phi[static_cast<size_t>(c)];
            } else if (bc_type[sf] == 1) {
                d = mesh.fcenter(f) - xc;
                dphi = bc_val[sf] - phi[static_cast<size_t>(c)];
            } else {
                const double amag = std::max(mesh.faces.area_mag[sf], 1e-30);
                const double len = std::max(norm(mesh.fcenter(f) - xc), 1e-12);
                d = mesh.farea(f) * (len / amag);
                dphi = base_f[sf] * len / std::max(sigma_f[sf] * amag, 1e-30);
            }
            const double w = 1.0 / std::max(norm2(d), 1e-30);
            const double dv[3] = {d.x, d.y, d.z};
            rhs += d * (w * dphi);
            for (int r = 0; r < 3; ++r)
                for (int q = 0; q < 3; ++q) mat[r][q] += w * dv[r] * dv[q];
        }
        grad[static_cast<size_t>(c)] = Solve3x3Small(mat, rhs);
    }
    return grad;
}

inline MhdSolveStats step_mhd_4step(
    const FvmMeshLayout& mesh, const double* u_cell, const double* b_cell,
    const double* sigma_cell, const int32_t* bc_type_orig, const double* bc_val_orig,
    double* phi_io, double* face_j_out_orig, double* j_cell_out,
    double* lorentz_out, double* joule_out, const SolverBatteryMhdConfigC& cfg
) {
    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    const double sigma_def = (cfg.sigma_elec > 0.0) ? cfg.sigma_elec : 1.0e6;
    const double tol = (cfg.tol_rel > 0.0) ? std::min(cfg.tol_rel, 1e-13) : 1e-13;
    const int max_lin = (cfg.max_linear_iters > 0) ? cfg.max_linear_iters : 2000;

    std::vector<double> sig(static_cast<size_t>(nc), sigma_def);
    if (sigma_cell) {
        for (int64_t c = 0; c < nc; ++c) {
            if (!(sigma_cell[c] > 0.0) || !std::isfinite(sigma_cell[c]))
                throw std::invalid_argument("sigma_cell must be finite and positive");
            sig[static_cast<size_t>(c)] = sigma_cell[c];
        }
    }
    std::vector<int32_t> bc_type(static_cast<size_t>(nf), 0);
    std::vector<double> bc_val(static_cast<size_t>(nf), 0.0);
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t orig_f = mesh.faces.orig_face_id[sf];
        if (bc_type_orig) bc_type[sf] = bc_type_orig[orig_f];
        if (bc_val_orig) bc_val[sf] = bc_val_orig[orig_f];
    }

    // Step 1: Face-interpolated motional EMF base_f = sigma_f * (u_f x B_f) . S_f
    std::vector<double> sigma_f(static_cast<size_t>(nf), 0.0), base_f(static_cast<size_t>(nf), 0.0);
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
        const Vec3 up{u_cell[3 * p], u_cell[3 * p + 1], u_cell[3 * p + 2]};
        const Vec3 bp{b_cell[3 * p], b_cell[3 * p + 1], b_cell[3 * p + 2]};
        if (n >= 0) {
            const Vec3 un{u_cell[3 * n], u_cell[3 * n + 1], u_cell[3 * n + 2]};
            const Vec3 bn{b_cell[3 * n], b_cell[3 * n + 1], b_cell[3 * n + 2]};
            const double beta = mesh.faces.beta[sf];
            const double sp_v = sig[static_cast<size_t>(p)], sn_v = sig[static_cast<size_t>(n)];
            sigma_f[sf] = (sp_v * sn_v) / std::max(beta * sn_v + (1.0 - beta) * sp_v, 1e-30);
            base_f[sf] = sigma_f[sf] * dot(cross_vec(up * (1.0 - beta) + un * beta,
                                                     bp * (1.0 - beta) + bn * beta), mesh.farea(f));
        } else {
            sigma_f[sf] = sig[static_cast<size_t>(p)];
            base_f[sf] = (bc_type[sf] == 1) ? (sigma_f[sf] * dot(cross_vec(up, bp), mesh.farea(f))) : 0.0;
        }
    }

    // Step 2: Assemble SPD electric potential Laplacian A * phi = rhs
    const linear::SparsityMap sp = linear::build_cell_sparsity(mesh);
    linear::CSR<double> a_mat = sp.create_zero_matrix();
    bool has_dirichlet = false;
    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
        const double af = sigma_f[sf] * mesh.faces.alpha[sf];
        if (n >= 0) {
            AddInternalFaceConductance(mesh, sp, a_mat, f, p, n, af);
        } else if (bc_type[sf] == 1) {
            a_mat.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(p)])] += af;
            has_dirichlet = true;
        }
    }
    const bool gauge = !has_dirichlet;
    if (gauge && nc > 0) {
        for (int k = a_mat.row[0]; k < a_mat.row[1]; ++k)
            a_mat.val[static_cast<size_t>(k)] = (a_mat.col[static_cast<size_t>(k)] == 0) ? 1.0 : 0.0;
        for (int i = 1; i < a_mat.n; ++i)
            for (int k = a_mat.row[static_cast<size_t>(i)]; k < a_mat.row[static_cast<size_t>(i) + 1]; ++k)
                if (a_mat.col[static_cast<size_t>(k)] == 0) a_mat.val[static_cast<size_t>(k)] = 0.0;
    }

    std::vector<double> phi(phi_io, phi_io + nc), rhs(static_cast<size_t>(nc), 0.0), face_j(static_cast<size_t>(nf), 0.0);
    if (gauge && nc > 0) phi[0] = 0.0;
    const bool has_nonorth = (mesh.n_seg1() + mesh.n_seg3() > 0);
    std::vector<Vec3> grad_phi;
    MhdSolveStats stats{};

    auto face_nonorth_corr = [&](int64_t f, int64_t p, int64_t n) -> double {
        if (!mesh.is_corrected(f)) return 0.0;
        const size_t sf = static_cast<size_t>(f), ci = static_cast<size_t>(mesh.correction_index(f));
        const Vec3 kc{mesh.corr.kx[ci], mesh.corr.ky[ci], mesh.corr.kz[ci]};
        const Vec3 gf = (n >= 0)
            ? (grad_phi[static_cast<size_t>(p)] * (1.0 - mesh.faces.beta[sf]) + grad_phi[static_cast<size_t>(n)] * mesh.faces.beta[sf])
            : grad_phi[static_cast<size_t>(p)];
        return sigma_f[sf] * dot(gf, kc);
    };

    for (int outer = 0; outer < (has_nonorth ? 30 : 1); ++outer) {
        if (has_nonorth) grad_phi = ComputePhiWlsGrad(mesh, phi, bc_type, bc_val, sigma_f, base_f);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
            if (n < 0 && bc_type[sf] == 0) continue;
            const double bf = base_f[sf] - face_nonorth_corr(f, p, n);
            rhs[static_cast<size_t>(p)] -= bf;
            if (n >= 0) rhs[static_cast<size_t>(n)] += bf;
            else rhs[static_cast<size_t>(p)] += sigma_f[sf] * mesh.faces.alpha[sf] * bc_val[sf];
        }
        if (gauge && nc > 0) rhs[0] = 0.0;
        if (nc > 16) {
            const auto rep = linear::solve_pressure_system(a_mat, rhs, 0, tol, max_lin);
            if (is_all_finite(rep.x)) phi = rep.x;
            stats.linear_iters += rep.iterations;
        }
        stats.linear_iters += SolvePcgFp64(a_mat, rhs, phi, tol, std::max(max_lin * 4, 4000));
        if (gauge && nc > 0) phi[0] = 0.0;

        // Step 3: Conservative face normal current flux J_f . S_f
        if (has_nonorth) grad_phi = ComputePhiWlsGrad(mesh, phi, bc_type, bc_val, sigma_f, base_f);
        std::vector<double> div_j(static_cast<size_t>(nc), 0.0);
        double flux_scale = 1.0;
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t p = mesh.faces.owner[sf], n = mesh.faces.neighbor[sf];
            double jf = 0.0;
            if (n >= 0 || bc_type[sf] == 1) {
                const double phi_nb = (n >= 0) ? phi[static_cast<size_t>(n)] : bc_val[sf];
                jf = base_f[sf] - sigma_f[sf] * mesh.faces.alpha[sf] * (phi_nb - phi[static_cast<size_t>(p)])
                   - face_nonorth_corr(f, p, n);
            }
            face_j[sf] = jf;
            div_j[static_cast<size_t>(p)] += jf;
            if (n >= 0) div_j[static_cast<size_t>(n)] -= jf;
            flux_scale = std::max(flux_scale, std::abs(jf));
        }
        double max_div = 0.0;
        for (int64_t c = 0; c < nc; ++c) max_div = std::max(max_div, std::abs(div_j[static_cast<size_t>(c)]));
        stats.max_div_j = max_div;
        stats.nonorth_iters = outer + 1;
        if (max_div <= 1e-12 * flux_scale) break;
    }

    for (int64_t c = 0; c < nc; ++c) phi_io[c] = phi[static_cast<size_t>(c)];
    for (int64_t f = 0; f < nf; ++f) face_j_out_orig[mesh.faces.orig_face_id[static_cast<size_t>(f)]] = face_j[static_cast<size_t>(f)];

    // Step 4: Face-moment cell current reconstruction, Lorentz force & Joule heating
    for (int64_t c = 0; c < nc; ++c) {
        Vec3 moment{}, xc = mesh.cell(c);
        int64_t b0 = 0, e0 = 0;
        mesh.cell_faces.row_bounds(c, b0, e0);
        for (int64_t k = b0; k < e0; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            moment += (mesh.fcenter(f) - xc) * (static_cast<double>(mesh.cell_faces.signs[sk]) * face_j[static_cast<size_t>(f)]);
        }
        const Vec3 jc = moment / mesh.volume[static_cast<size_t>(c)];
        const Vec3 fl = cross_vec(jc, {b_cell[3 * c], b_cell[3 * c + 1], b_cell[3 * c + 2]});
        j_cell_out[3 * c] = jc.x; j_cell_out[3 * c + 1] = jc.y; j_cell_out[3 * c + 2] = jc.z;
        lorentz_out[3 * c] = fl.x; lorentz_out[3 * c + 1] = fl.y; lorentz_out[3 * c + 2] = fl.z;
        joule_out[c] = norm2(jc) / sig[static_cast<size_t>(c)];
    }
    return stats;
}

// ============================================================================
// 3. Porous PICA TPS 3-Component Arrhenius Pyrolysis & Blowing Ablation
// ============================================================================
struct TpsTelemetry {
    double t_wall_k = 300.0, v_rec_m_s = 0.0, mdot_pyro_surf = 0.0;
    double mdot_char = 0.0, psi_blow = 1.0, q_rerad = 0.0;
};

inline TpsTelemetry step_tps_pica(
    int64_t n_cells, double* y_nodes_io, double* t_io, double* rho_k_io,
    double* beta_char_out, double* mdot_pyro_out, const SolverBatteryMhdConfigC& cfg
) {
    constexpr std::array<double, 3> kGamma{0.25, 0.25, 0.50}, kRhoV{320.0, 320.0, 220.0};
    constexpr std::array<double, 3> kRhoC{0.0, 110.0, 220.0}, kA{1.40e4, 4.48e9, 0.0};
    constexpr std::array<double, 3> kE{8.55e4, 2.04e5, 1.0e6}, kN{3.0, 3.0, 1.0};
    constexpr double kEpsW = 0.88, kTInf = 240.0, kKV = 0.38, kKC = 1.65;
    constexpr double kCpV = 1260.0, kCpC = 1950.0, kDhPyro = 1.15e6, kDhAbl = 2.45e7;

    const double rho_v_tot = kGamma[0] * kRhoV[0] + kGamma[1] * kRhoV[1] + kGamma[2] * kRhoV[2];
    const double rho_c_tot = kGamma[0] * kRhoC[0] + kGamma[1] * kRhoC[1] + kGamma[2] * kRhoC[2];
    const int substeps = std::max(1, cfg.substeps);
    const double dt_sub = cfg.dt / static_cast<double>(substeps);
    const double q_aero = std::max(0.0, cfg.q_aero_cold), p_stag = std::max(100.0, cfg.p_stag_pa);
    const size_t nc = static_cast<size_t>(n_cells);

    std::vector<double> rho_bulk(nc, rho_v_tot), y_old(nc + 1, 0.0), v_mesh(nc + 1, 0.0);
    std::vector<double> ta(nc, 0.0), tb(nc, 0.0), tc_d(nc, 0.0), td(nc, 0.0);

    auto eval_mchar = [&](double tw) noexcept -> double {
        const double m_ox = 0.018 * std::sqrt(p_stag / 101325.0) / (1.0 + std::exp(-(tw - 1050.0) / 140.0));
        return m_ox + 4.2e5 * std::exp(-42500.0 / std::max(300.0, tw));
    };
    auto eval_psi = [](double m_blow) noexcept -> double {
        const double phi = std::clamp(0.42 * m_blow / 0.12, 0.0, 8.0);
        return (phi < 1e-4) ? (1.0 - 0.5 * phi + (phi * phi) / 12.0) : (phi / std::expm1(phi));
    };

    TpsTelemetry tel{};
    for (int sub = 0; sub < substeps; ++sub) {
        double mdot_pyro_surf = 0.0;
        for (size_t c = 0; c < nc; ++c) {
            const double tc = std::clamp(t_io[c], 250.0, 4500.0);
            double d_rho_dt = 0.0;
            for (size_t k = 0; k < 3; ++k) {
                double rk = std::clamp(rho_k_io[3 * c + k], kRhoC[k], kRhoV[k]);
                if (k < 2 && kA[k] > 0.0) {
                    const double ex_old = std::max(0.0, rk - kRhoC[k]);
                    if (ex_old > 1e-12) {
                        const double k_arr = kA[k] * std::exp(-kE[k] / (kRgas * tc));
                        const double ex_new = ex_old / (1.0 + dt_sub * k_arr * std::pow(ex_old / kRhoV[k], kN[k] - 1.0));
                        rk = kRhoC[k] + ex_new;
                        d_rho_dt += kGamma[k] * (ex_old - ex_new) / dt_sub;
                    }
                }
                rho_k_io[3 * c + k] = rk;
            }
            const double rb = kGamma[0] * rho_k_io[3 * c] + kGamma[1] * rho_k_io[3 * c + 1] + kGamma[2] * rho_k_io[3 * c + 2];
            rho_bulk[c] = rb;
            beta_char_out[c] = std::clamp((rho_v_tot - rb) / std::max(rho_v_tot - rho_c_tot, 1e-9), 0.0, 1.0);
            mdot_pyro_out[c] = d_rho_dt;
            const double dy_c = y_nodes_io[c + 1] - y_nodes_io[c];
            if (!(dy_c > 0.0)) throw std::domain_error("non-positive TPS cell thickness");
            mdot_pyro_surf += d_rho_dt * dy_c;
        }

        // Damped Newton-Raphson surface energy balance
        const double dy0 = std::max(1e-6, y_nodes_io[1] - y_nodes_io[0]);
        const double k_wall = (1.0 - beta_char_out[0]) * kKV + beta_char_out[0] * kKC;
        const double t_c0 = t_io[0];
        auto surf_res = [&](double tw) noexcept -> double {
            const double mc = eval_mchar(tw), psi = eval_psi(mdot_pyro_surf + mc);
            return q_aero * psi - kEpsW * kSigmaSB * (std::pow(tw, 4.0) - std::pow(kTInf, 4.0))
                 - mc * kDhAbl - mdot_pyro_surf * 1450.0 * (tw - 300.0) - (2.0 * k_wall / dy0) * (tw - t_c0);
        };
        double tw = std::clamp(std::pow(std::max(q_aero, 1.0) / (kEpsW * kSigmaSB), 0.25), 320.0, 3600.0);
        for (int nr = 0; nr < 35; ++nr) {
            const double r0 = surf_res(tw);
            const double dr = (surf_res(tw + 0.25) - surf_res(tw - 0.25)) / 0.5;
            const double step_t = std::clamp(-r0 / std::min(dr, -1e-6), -250.0, 250.0);
            tw = std::clamp(tw + step_t, 250.0, 4500.0);
            if (std::abs(step_t) < 1e-6) break;
        }

        const double m_char = eval_mchar(tw), psi_blow = eval_psi(mdot_pyro_surf + m_char);
        const double q_rerad = kEpsW * kSigmaSB * (std::pow(tw, 4.0) - std::pow(kTInf, 4.0));
        const double v_rec = m_char / std::max(80.0, rho_bulk[0]);

        // ALE surface recession & node redistribution
        const double l_back = y_nodes_io[nc];
        const double y_surf_new = std::min(l_back - 1e-4, y_nodes_io[0] + v_rec * dt_sub);
        for (size_t i = 0; i <= nc; ++i) {
            y_old[i] = y_nodes_io[i];
            y_nodes_io[i] = y_surf_new + (static_cast<double>(i) / static_cast<double>(nc)) * (l_back - y_surf_new);
            v_mesh[i] = (y_nodes_io[i] - y_old[i]) / dt_sub;
        }

        // Implicit 1D tridiagonal conduction + ALE advection + pyrolysis sink
        for (size_t c = 0; c < nc; ++c) {
            const double dy_c = std::max(1e-6, y_nodes_io[c + 1] - y_nodes_io[c]);
            const double bc = beta_char_out[c];
            const double k_c = (1.0 - bc) * kKV + bc * kKC, cp_c = (1.0 - bc) * kCpV + bc * kCpC;
            const double cap = rho_bulk[c] * cp_c * dy_c / dt_sub;
            double g_l = (c == 0) ? (2.0 * k_c / dy_c) : 0.0, g_r = 0.0;
            if (c > 0) {
                const double k_l = (1.0 - beta_char_out[c - 1]) * kKV + beta_char_out[c - 1] * kKC;
                g_l = (2.0 * k_c * k_l / std::max(k_c + k_l, 1e-12)) / (0.5 * (dy_c + std::max(1e-6, y_nodes_io[c] - y_nodes_io[c - 1])));
            }
            if (c + 1 < nc) {
                const double k_r = (1.0 - beta_char_out[c + 1]) * kKV + beta_char_out[c + 1] * kKC;
                g_r = (2.0 * k_c * k_r / std::max(k_c + k_r, 1e-12)) / (0.5 * (dy_c + std::max(1e-6, y_nodes_io[c + 2] - y_nodes_io[c + 1])));
            }
            const double vm = 0.5 * (v_mesh[c] + v_mesh[c + 1]);
            const double adv_r = (vm > 0.0 && c + 1 < nc) ? (rho_bulk[c] * cp_c * vm) : 0.0;
            ta[c] = (c > 0) ? -g_l : 0.0;
            tc_d[c] = (c + 1 < nc) ? -(g_r + adv_r) : 0.0;
            tb[c] = cap + g_l + g_r + adv_r;
            td[c] = cap * t_io[c] + ((c == 0) ? (g_l * tw) : 0.0) - mdot_pyro_out[c] * kDhPyro * dy_c;
        }
        for (size_t c = 1; c < nc; ++c) {
            const double w = ta[c] / std::max(tb[c - 1], 1e-30);
            tb[c] -= w * tc_d[c - 1];
            td[c] -= w * td[c - 1];
        }
        t_io[nc - 1] = std::clamp(td[nc - 1] / std::max(tb[nc - 1], 1e-30), 200.0, 4500.0);
        for (size_t c = nc - 1; c-- > 0;)
            t_io[c] = std::clamp((td[c] - tc_d[c] * t_io[c + 1]) / std::max(tb[c], 1e-30), 200.0, 4500.0);
        tel = {tw, v_rec, mdot_pyro_surf, m_char, psi_blow, q_rerad};
    }
    return tel;
}

}  // namespace cfd_solver::cluster_c
