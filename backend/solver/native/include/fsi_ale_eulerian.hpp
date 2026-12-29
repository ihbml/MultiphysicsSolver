#pragma once
// Phase 3F.2 & 3F.3: Partitioned FSI (Dual-Conservative Wendland-C2 RBF,
// Exact 3D Simpson-BDF2-DGCL, Twice-MGS Thin-QR IQN-ILS / Aitken) and
// Monolithic Eulerian SPD Log-Conformation FSI (Fattal-Kupferman Psi = ln(B)).

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"
#include "solid_fvm.hpp"

namespace cfd_solver::solid_fsi {

inline double vec_dot_fp64(const std::vector<double>& a, const std::vector<double>& b) noexcept {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

inline double vec_norm_fp64(const std::vector<double>& a) noexcept {
    return std::sqrt(vec_dot_fp64(a, a));
}

// Partial-pivoting FP64 dense linear solve A * x = b (row-major n x n).
inline bool solve_dense_fp64(int n, std::vector<double> a, std::vector<double> b, std::vector<double>& x) {
    x.assign(static_cast<size_t>(n), 0.0);
    if (n <= 0) return true;
    const size_t sn = static_cast<size_t>(n);
    for (int k = 0; k < n; ++k) {
        const size_t sk = static_cast<size_t>(k);
        int piv = k;
        double max_v = std::abs(a[sk * sn + sk]);
        for (int i = k + 1; i < n; ++i) {
            const double v = std::abs(a[static_cast<size_t>(i) * sn + sk]);
            if (v > max_v) {
                max_v = v;
                piv = i;
            }
        }
        if (max_v < 1e-15) return false;
        if (piv != k) {
            const size_t sp = static_cast<size_t>(piv);
            for (size_t j = sk; j < sn; ++j) std::swap(a[sk * sn + j], a[sp * sn + j]);
            std::swap(b[sk], b[sp]);
        }
        const double diag = a[sk * sn + sk];
        for (int i = k + 1; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double factor = a[si * sn + sk] / diag;
            a[si * sn + sk] = 0.0;
            for (size_t j = sk + 1; j < sn; ++j) {
                a[si * sn + j] -= factor * a[sk * sn + j];
            }
            b[si] -= factor * b[sk];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        const size_t si = static_cast<size_t>(i);
        double s = b[si];
        for (size_t j = si + 1; j < sn; ++j) s -= a[si * sn + j] * x[j];
        x[si] = s / a[si * sn + si];
    }
    return true;
}

// Compactly supported C^2 Wendland radial basis function.
inline double wendland_c2(double r, double radius) noexcept {
    if (r >= radius || radius <= 0.0) return 0.0;
    const double q = r / radius;
    const double omq = 1.0 - q;
    return omq * omq * omq * omq * (4.0 * q + 1.0);
}

struct RbfTransferMetrics {
    double force_err = 0.0;
    double work_err = 0.0;
};

// Builds row-major dual-conservative Wendland-C2 RBF transfer matrix H [n_fluid_pts x n_solid_pts]
// with linear polynomial exactness [1, x, y, z] so u_fluid = H * u_solid and f_solid = H^T * f_fluid.
inline std::vector<double> build_dual_conservative_rbf_matrix(
    int32_t n_fluid_pts,
    int32_t n_solid_pts,
    const double* solid_pts,
    const double* fluid_pts,
    double radius
) {
    if (n_fluid_pts <= 0 || n_solid_pts <= 0) return {};
    if (!solid_pts || !fluid_pts) {
        throw std::invalid_argument("Null pointer in dual-conservative RBF matrix build");
    }

    const size_t ns = static_cast<size_t>(n_solid_pts);
    const size_t nf = static_cast<size_t>(n_fluid_pts);

    Vec3 xmin{solid_pts[0], solid_pts[1], solid_pts[2]};
    Vec3 xmax = xmin;
    for (size_t i = 1; i < ns; ++i) {
        xmin.x = std::min(xmin.x, solid_pts[3 * i + 0]);
        xmax.x = std::max(xmax.x, solid_pts[3 * i + 0]);
        xmin.y = std::min(xmin.y, solid_pts[3 * i + 1]);
        xmax.y = std::max(xmax.y, solid_pts[3 * i + 1]);
        xmin.z = std::min(xmin.z, solid_pts[3 * i + 2]);
        xmax.z = std::max(xmax.z, solid_pts[3 * i + 2]);
    }

    std::vector<int> active_axes;
    if (xmax.x - xmin.x > 1e-12) active_axes.push_back(0);
    if (xmax.y - xmin.y > 1e-12) active_axes.push_back(1);
    if (xmax.z - xmin.z > 1e-12) active_axes.push_back(2);

    const double span = norm(xmax - xmin);
    const double r_eff = (radius > 0.0) ? radius : std::max(2.0 * span, 1.0);
    const int n_poly = 1 + static_cast<int>(active_axes.size());
    const int dim = n_solid_pts + n_poly;
    const size_t sdim = static_cast<size_t>(dim);

    // Symmetric saddle-point matrix [M, P; P^T, 0].
    std::vector<double> a_mat(sdim * sdim, 0.0);
    for (size_t i = 0; i < ns; ++i) {
        const Vec3 xi{solid_pts[3 * i + 0], solid_pts[3 * i + 1], solid_pts[3 * i + 2]};
        for (size_t j = 0; j < ns; ++j) {
            const Vec3 xj{solid_pts[3 * j + 0], solid_pts[3 * j + 1], solid_pts[3 * j + 2]};
            a_mat[i * sdim + j] = wendland_c2(norm(xi - xj), r_eff);
        }
        a_mat[i * sdim + ns] = 1.0;
        a_mat[ns * sdim + i] = 1.0;
        for (size_t a = 0; a < active_axes.size(); ++a) {
            const double c_val = solid_pts[3 * i + static_cast<size_t>(active_axes[a])];
            a_mat[i * sdim + (ns + 1 + a)] = c_val;
            a_mat[(ns + 1 + a) * sdim + i] = c_val;
        }
    }

    std::vector<double> h_mat(nf * ns, 0.0);
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n_fluid_pts > 64)
    for (int32_t f = 0; f < n_fluid_pts; ++f) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const Vec3 xf{fluid_pts[3 * sf + 0], fluid_pts[3 * sf + 1], fluid_pts[3 * sf + 2]};
            std::vector<double> rhs(sdim, 0.0);
            std::vector<double> sol(sdim, 0.0);
            for (size_t j = 0; j < ns; ++j) {
                const Vec3 xj{solid_pts[3 * j + 0], solid_pts[3 * j + 1], solid_pts[3 * j + 2]};
                rhs[j] = wendland_c2(norm(xf - xj), r_eff);
            }
            rhs[ns] = 1.0;
            for (size_t a = 0; a < active_axes.size(); ++a) {
                rhs[ns + 1 + a] = fluid_pts[3 * sf + static_cast<size_t>(active_axes[a])];
            }
            if (!solve_dense_fp64(dim, a_mat, rhs, sol)) {
                failed.store(true, std::memory_order_relaxed);
                continue;
            }
            for (size_t j = 0; j < ns; ++j) {
                h_mat[sf * ns + j] = sol[j];
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("Singular Wendland-C2 RBF saddle-point matrix");
    }
    return h_mat;
}

// Dual-conservative Wendland-C2 RBF with linear polynomial exactness [1, x, y, z].
// Computes u_fluid = H * u_solid and f_solid = H^T * f_fluid.
inline RbfTransferMetrics eval_dual_conservative_rbf(
    int32_t n_fluid_pts,
    int32_t n_solid_pts,
    const double* solid_pts,
    const double* fluid_pts,
    const double* u_solid_in,
    const double* f_fluid_in,
    double radius,
    double* u_fluid_out,
    double* f_solid_out
) {
    RbfTransferMetrics metrics;
    if (n_fluid_pts <= 0 || n_solid_pts <= 0) return metrics;
    if (!solid_pts || !fluid_pts || !u_solid_in || !f_fluid_in || !u_fluid_out || !f_solid_out) {
        throw std::invalid_argument("Null pointer in dual-conservative RBF transfer");
    }
    const size_t ns = static_cast<size_t>(n_solid_pts);
    const size_t nf = static_cast<size_t>(n_fluid_pts);
    const std::vector<double> h_mat =
        build_dual_conservative_rbf_matrix(n_fluid_pts, n_solid_pts, solid_pts, fluid_pts, radius);

    // u_fluid = H * u_solid and f_solid = H^T * f_fluid
    for (size_t j = 0; j < 3 * ns; ++j) f_solid_out[j] = 0.0;
    for (size_t i = 0; i < nf; ++i) {
        double ux = 0.0, uy = 0.0, uz = 0.0;
        const double fx = f_fluid_in[3 * i + 0];
        const double fy = f_fluid_in[3 * i + 1];
        const double fz = f_fluid_in[3 * i + 2];
        for (size_t j = 0; j < ns; ++j) {
            const double hij = h_mat[i * ns + j];
            ux += hij * u_solid_in[3 * j + 0];
            uy += hij * u_solid_in[3 * j + 1];
            uz += hij * u_solid_in[3 * j + 2];
            f_solid_out[3 * j + 0] += hij * fx;
            f_solid_out[3 * j + 1] += hij * fy;
            f_solid_out[3 * j + 2] += hij * fz;
        }
        u_fluid_out[3 * i + 0] = ux;
        u_fluid_out[3 * i + 1] = uy;
        u_fluid_out[3 * i + 2] = uz;
    }

    Vec3 sum_ff{}, sum_fs{};
    double w_f = 0.0, w_s = 0.0;
    for (size_t i = 0; i < nf; ++i) {
        const Vec3 ff{f_fluid_in[3 * i + 0], f_fluid_in[3 * i + 1], f_fluid_in[3 * i + 2]};
        const Vec3 uf{u_fluid_out[3 * i + 0], u_fluid_out[3 * i + 1], u_fluid_out[3 * i + 2]};
        sum_ff += ff;
        w_f += dot(uf, ff);
    }
    for (size_t j = 0; j < ns; ++j) {
        const Vec3 fs{f_solid_out[3 * j + 0], f_solid_out[3 * j + 1], f_solid_out[3 * j + 2]};
        const Vec3 us{u_solid_in[3 * j + 0], u_solid_in[3 * j + 1], u_solid_in[3 * j + 2]};
        sum_fs += fs;
        w_s += dot(us, fs);
    }
    metrics.force_err = norm(sum_fs - sum_ff) / std::max(norm(sum_ff), 1e-30);
    metrics.work_err = std::abs(w_f - w_s) / std::max(std::abs(w_f), 1e-30);
    return metrics;
}

// Exact 3-point Simpson swept volume of a linearly moving 3D triangle (a0,b0,c0) -> (a1,b1,c1).
inline double triangle_swept_volume_simpson(
    const Vec3& a0, const Vec3& b0, const Vec3& c0,
    const Vec3& a1, const Vec3& b1, const Vec3& c1
) noexcept {
    const Vec3 da = a1 - a0;
    const Vec3 db = b1 - b0;
    const Vec3 dc = c1 - c0;
    auto integrand = [&](const Vec3& a, const Vec3& b, const Vec3& c) noexcept -> double {
        return (dot(da, cross3(b, c)) + dot(db, cross3(c, a)) + dot(dc, cross3(a, b))) / 6.0;
    };
    const Vec3 am = (a0 + a1) * 0.5;
    const Vec3 bm = (b0 + b1) * 0.5;
    const Vec3 cm = (c0 + c1) * 0.5;
    return (integrand(a0, b0, c0) + 4.0 * integrand(am, bm, cm) + integrand(a1, b1, c1)) / 6.0;
}

// Evaluates exact 3-pt Simpson swept volumes and BDF2-DGCL face volume rates.
inline double eval_simpson_bdf2_dgcl(
    int32_t n_tri_faces,
    const int32_t* tri_n0,
    const int32_t* tri_n1,
    const int32_t* tri_n2,
    const double* pts_old,
    const double* pts_new,
    const double* dV_prev,
    double dt,
    double* dV_curr_out,
    double* vdot_bdf2_out
) {
    if (n_tri_faces <= 0) return 0.0;
    if (!tri_n0 || !tri_n1 || !tri_n2 || !pts_old || !pts_new || !dV_curr_out || !vdot_bdf2_out) {
        throw std::invalid_argument("Null pointer in Simpson-BDF2-DGCL evaluation");
    }
    if (!(dt > 0.0)) {
        throw std::invalid_argument("Non-positive dt in Simpson-BDF2-DGCL evaluation");
    }
    double total_dv = 0.0;
    const double inv_2dt = 1.0 / (2.0 * dt);
    for (int32_t f = 0; f < n_tri_faces; ++f) {
        const size_t i0 = static_cast<size_t>(tri_n0[f]);
        const size_t i1 = static_cast<size_t>(tri_n1[f]);
        const size_t i2 = static_cast<size_t>(tri_n2[f]);
        const Vec3 a0{pts_old[3 * i0 + 0], pts_old[3 * i0 + 1], pts_old[3 * i0 + 2]};
        const Vec3 b0{pts_old[3 * i1 + 0], pts_old[3 * i1 + 1], pts_old[3 * i1 + 2]};
        const Vec3 c0{pts_old[3 * i2 + 0], pts_old[3 * i2 + 1], pts_old[3 * i2 + 2]};
        const Vec3 a1{pts_new[3 * i0 + 0], pts_new[3 * i0 + 1], pts_new[3 * i0 + 2]};
        const Vec3 b1{pts_new[3 * i1 + 0], pts_new[3 * i1 + 1], pts_new[3 * i1 + 2]};
        const Vec3 c1{pts_new[3 * i2 + 0], pts_new[3 * i2 + 1], pts_new[3 * i2 + 2]};
        const double dv = triangle_swept_volume_simpson(a0, b0, c0, a1, b1, c1);
        dV_curr_out[f] = dv;
        const double dv_p = dV_prev ? dV_prev[f] : 0.0;
        vdot_bdf2_out[f] = (3.0 * dv - dv_p) * inv_2dt;
        total_dv += dv;
    }
    return total_dv;
}

// Twice-iterated Modified Gram-Schmidt Thin-QR least squares for IQN-ILS:
// solves min_c || V_active * c - b ||_2 with column filtering (newest columns first).
inline int32_t thin_qr_least_squares_mgs2(
    const std::vector<std::vector<double>>& v_cols,
    const std::vector<double>& b,
    double filter_tol,
    std::vector<double>& c_full
) {
    const int m = static_cast<int>(v_cols.size());
    c_full.assign(static_cast<size_t>(m), 0.0);
    if (m == 0 || b.empty()) return 0;
    const size_t n = b.size();

    double max_col_norm = 0.0;
    for (int j = 0; j < m; ++j) {
        max_col_norm = std::max(max_col_norm, vec_norm_fp64(v_cols[static_cast<size_t>(j)]));
    }
    if (max_col_norm < 1e-30) return 0;

    std::vector<int> active_idx;
    std::vector<std::vector<double>> q_mat;
    std::vector<std::vector<double>> r_mat;

    for (int j = 0; j < m; ++j) {
        std::vector<double> v = v_cols[static_cast<size_t>(j)];
        const int k_act = static_cast<int>(q_mat.size());
        std::vector<double> r_col(static_cast<size_t>(k_act + 1), 0.0);

        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i < k_act; ++i) {
                const size_t si = static_cast<size_t>(i);
                const double hij = vec_dot_fp64(q_mat[si], v);
                r_col[si] += hij;
                for (size_t row = 0; row < n; ++row) v[row] -= hij * q_mat[si][row];
            }
        }
        const double v_norm = vec_norm_fp64(v);
        if (v_norm > filter_tol * max_col_norm && v_norm > 1e-14) {
            r_col[static_cast<size_t>(k_act)] = v_norm;
            const double inv_n = 1.0 / v_norm;
            for (size_t row = 0; row < n; ++row) v[row] *= inv_n;
            q_mat.push_back(std::move(v));
            r_mat.push_back(std::move(r_col));
            active_idx.push_back(j);
        }
    }

    const int k = static_cast<int>(q_mat.size());
    if (k == 0) return 0;

    std::vector<double> rhs_q(static_cast<size_t>(k), 0.0);
    for (int i = 0; i < k; ++i) rhs_q[static_cast<size_t>(i)] = vec_dot_fp64(q_mat[static_cast<size_t>(i)], b);

    std::vector<double> c_act(static_cast<size_t>(k), 0.0);
    for (int i = k - 1; i >= 0; --i) {
        const size_t si = static_cast<size_t>(i);
        double s = rhs_q[si];
        for (int j = i + 1; j < k; ++j) s -= r_mat[static_cast<size_t>(j)][si] * c_act[static_cast<size_t>(j)];
        c_act[si] = s / r_mat[si][si];
    }
    for (int i = 0; i < k; ++i) {
        c_full[static_cast<size_t>(active_idx[static_cast<size_t>(i)])] = c_act[static_cast<size_t>(i)];
    }
    return k;
}

// Performs one partitioned FSI interface update (IQN-ILS with Twice-MGS Thin-QR or Aitken fallback).
inline int32_t eval_iqn_ils_or_aitken_step(
    int32_t n_iqn_dof,
    const double* iqn_x_in,
    const double* iqn_r_in,
    int32_t n_iqn_hist,
    const double* iqn_v_hist,
    const double* iqn_w_hist,
    const SolverFsiConfigC& fsi_cfg,
    double* iqn_x_out
) {
    if (n_iqn_dof <= 0) return 0;
    if (!iqn_x_in || !iqn_r_in || !iqn_x_out) {
        throw std::invalid_argument("Null pointer in IQN-ILS / Aitken update");
    }
    const size_t ndof = static_cast<size_t>(n_iqn_dof);
    const double omega_init = (fsi_cfg.omega_init > 0.0) ? fsi_cfg.omega_init : 0.1;
    const double qr_tol = (fsi_cfg.qr_tol > 0.0) ? fsi_cfg.qr_tol : 1e-10;

    if (fsi_cfg.coupling_mode == FSI_COUP_IQN_ILS && n_iqn_hist > 0 && iqn_v_hist && iqn_w_hist) {
        const size_t nh = static_cast<size_t>(n_iqn_hist);
        std::vector<std::vector<double>> v_cols(nh, std::vector<double>(ndof));
        for (size_t j = 0; j < nh; ++j) {
            for (size_t i = 0; i < ndof; ++i) v_cols[j][i] = iqn_v_hist[j * ndof + i];
        }
        std::vector<double> neg_r(ndof);
        for (size_t i = 0; i < ndof; ++i) neg_r[i] = -iqn_r_in[i];

        std::vector<double> coeff;
        const int32_t rank = thin_qr_least_squares_mgs2(v_cols, neg_r, qr_tol, coeff);
        if (rank > 0) {
            for (size_t i = 0; i < ndof; ++i) iqn_x_out[i] = iqn_x_in[i] + iqn_r_in[i];
            for (size_t j = 0; j < nh; ++j) {
                const double cj = coeff[j];
                if (cj != 0.0) {
                    for (size_t i = 0; i < ndof; ++i) {
                        iqn_x_out[i] += cj * iqn_w_hist[j * ndof + i];
                    }
                }
            }
            return rank;
        }
    }

    // Kuttler-Wall Aitken-Delta^2 / under-relaxation fallback.
    double omega = omega_init;
    if (fsi_cfg.coupling_mode == FSI_COUP_AITKEN && n_iqn_hist > 0 && iqn_v_hist) {
        double dr2 = 0.0;
        double r_prev_dot_dr = 0.0;
        for (size_t i = 0; i < ndof; ++i) {
            const double dr = iqn_v_hist[i];
            const double r_prev = iqn_r_in[i] - dr;
            dr2 += dr * dr;
            r_prev_dot_dr += r_prev * dr;
        }
        if (dr2 > 1e-30) {
            omega = std::clamp(-omega_init * (r_prev_dot_dr / dr2), 1e-4, 1.5);
        }
    }
    for (size_t i = 0; i < ndof; ++i) {
        iqn_x_out[i] = iqn_x_in[i] + omega * iqn_r_in[i];
    }
    return 0;
}

// Exact Fattal-Kupferman SPD Log-Conformation source term:
// D(Psi)/Dt = Omega * Psi - Psi * Omega + 2 * B_sym (with exact degenerate-eigenvalue limit).
inline Mat3 compute_log_conformation_source(const Mat3& psi, const Mat3& vel_grad) noexcept {
    double s_evals[3];
    Mat3 q;
    sym_eigen_3x3(psi, s_evals, q);
    const double lam[3] = {std::exp(s_evals[0]), std::exp(s_evals[1]), std::exp(s_evals[2])};

    const Mat3 qt = q.transpose();
    const Mat3 lt = qt * vel_grad * q;

    Mat3 b_sym = Mat3::zero();
    Mat3 omega = Mat3::zero();
    for (int i = 0; i < 3; ++i) {
        b_sym(i, i) = lt(i, i);
        for (int j = i + 1; j < 3; ++j) {
            const double denom = lam[j] - lam[i];
            const double scale = std::max(lam[i], lam[j]);
            if (std::abs(denom) > 1e-11 * scale) {
                const double om_ij = (lam[j] * lt(i, j) + lam[i] * lt(j, i)) / denom;
                omega(i, j) = om_ij;
                omega(j, i) = -om_ij;
            } else {
                const double om_ij = 0.5 * (lt(i, j) - lt(j, i));
                const double bs_ij = 0.5 * (lt(i, j) + lt(j, i));
                omega(i, j) = om_ij;
                omega(j, i) = -om_ij;
                b_sym(i, j) = bs_ij;
                b_sym(j, i) = bs_ij;
            }
        }
    }

    Mat3 r_tilde = Mat3::zero();
    for (int i = 0; i < 3; ++i) {
        r_tilde(i, i) = 2.0 * b_sym(i, i);
        for (int j = i + 1; j < 3; ++j) {
            const double val = omega(i, j) * (s_evals[j] - s_evals[i]) + 2.0 * b_sym(i, j);
            r_tilde(i, j) = val;
            r_tilde(j, i) = val;
        }
    }
    return (q * r_tilde * qt).sym();
}

// Advances Eulerian log-conformation Psi = ln(B) via RK4 substepping with exact fluid reset.
inline double step_eulerian_logconf_cells(
    int64_t n_cells,
    const double* grad_u_cell,
    const int32_t* solid_mask,
    double* psi_io,
    double* b_out,
    double* tau_out,
    const SolverFsiConfigC& fsi_cfg
) {
    const double dt = fsi_cfg.dt;
    const double g_mod = fsi_cfg.shear_modulus;
    std::vector<double> cell_min_eig(static_cast<size_t>(n_cells), 1.0);
    std::atomic<bool> failed{false};

    #pragma omp parallel for schedule(static) if (n_cells > 1024)
    for (int64_t c = 0; c < n_cells; ++c) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sc = static_cast<size_t>(c);
            const size_t o6 = 6 * sc;
            if (solid_mask[sc] == 0) {
                psi_io[o6 + 0] = 0.0; psi_io[o6 + 1] = 0.0; psi_io[o6 + 2] = 0.0;
                psi_io[o6 + 3] = 0.0; psi_io[o6 + 4] = 0.0; psi_io[o6 + 5] = 0.0;
                b_out[o6 + 0] = 1.0; b_out[o6 + 1] = 1.0; b_out[o6 + 2] = 1.0;
                b_out[o6 + 3] = 0.0; b_out[o6 + 4] = 0.0; b_out[o6 + 5] = 0.0;
                tau_out[o6 + 0] = 0.0; tau_out[o6 + 1] = 0.0; tau_out[o6 + 2] = 0.0;
                tau_out[o6 + 3] = 0.0; tau_out[o6 + 4] = 0.0; tau_out[o6 + 5] = 0.0;
                cell_min_eig[sc] = 1.0;
                continue;
            }

            const size_t o9 = 9 * sc;
            const Mat3 l_mat(
                grad_u_cell[o9 + 0], grad_u_cell[o9 + 1], grad_u_cell[o9 + 2],
                grad_u_cell[o9 + 3], grad_u_cell[o9 + 4], grad_u_cell[o9 + 5],
                grad_u_cell[o9 + 6], grad_u_cell[o9 + 7], grad_u_cell[o9 + 8]
            );
            Mat3 psi(
                psi_io[o6 + 0], psi_io[o6 + 3], psi_io[o6 + 4],
                psi_io[o6 + 3], psi_io[o6 + 1], psi_io[o6 + 5],
                psi_io[o6 + 4], psi_io[o6 + 5], psi_io[o6 + 2]
            );

            const int n_sub = std::clamp(
                static_cast<int>(std::ceil(std::abs(dt) * l_mat.frob_norm() / 0.005)), 4, 1024);
            const double h = dt / static_cast<double>(n_sub);
            for (int s = 0; s < n_sub; ++s) {
                const Mat3 k1 = compute_log_conformation_source(psi, l_mat);
                const Mat3 k2 = compute_log_conformation_source((psi + k1 * (0.5 * h)).sym(), l_mat);
                const Mat3 k3 = compute_log_conformation_source((psi + k2 * (0.5 * h)).sym(), l_mat);
                const Mat3 k4 = compute_log_conformation_source((psi + k3 * h).sym(), l_mat);
                psi = (psi + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0)).sym();
            }

            const Mat3 b_mat = sym_exp_3x3(psi);
            const Mat3 tau = (b_mat - Mat3::identity()) * g_mod;

            psi_io[o6 + 0] = psi(0, 0); psi_io[o6 + 1] = psi(1, 1); psi_io[o6 + 2] = psi(2, 2);
            psi_io[o6 + 3] = psi(0, 1); psi_io[o6 + 4] = psi(0, 2); psi_io[o6 + 5] = psi(1, 2);

            b_out[o6 + 0] = b_mat(0, 0); b_out[o6 + 1] = b_mat(1, 1); b_out[o6 + 2] = b_mat(2, 2);
            b_out[o6 + 3] = b_mat(0, 1); b_out[o6 + 4] = b_mat(0, 2); b_out[o6 + 5] = b_mat(1, 2);

            tau_out[o6 + 0] = tau(0, 0); tau_out[o6 + 1] = tau(1, 1); tau_out[o6 + 2] = tau(2, 2);
            tau_out[o6 + 3] = tau(0, 1); tau_out[o6 + 4] = tau(0, 2); tau_out[o6 + 5] = tau(1, 2);

            cell_min_eig[sc] = sym_min_eigenvalue(b_mat);
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("Eulerian log-conformation step failed in OpenMP region");
    }

    double min_eig = std::numeric_limits<double>::infinity();
    for (double ev : cell_min_eig) min_eig = std::min(min_eig, ev);
    return min_eig;
}

// Distance-weighted SPD vertex-graph Harmonic Laplacian mesh smoother for large-displacement ALE-FSI.
// Edge conductance w_ij = 1 / ((d_mid^2 + h_min^2) * max(L_ij, 1e-12)) preserves near-flag BL quality.
class HarmonicLaplacianMeshSmoother {
    int64_t n_pts_ = 0;
    std::vector<int32_t> pt_bc_;
    std::vector<int> row_, col_;
    std::vector<double> val_, inv_diag_;

public:
    void build(
        int64_t n_pts,
        int64_t n_faces,
        const int64_t* face_pts_off,
        const int64_t* face_pts,
        const double* pts_ref,
        const int32_t* pt_bc_type,
        double ale_eps
    ) {
        n_pts_ = n_pts;
        const size_t np = static_cast<size_t>(n_pts);
        pt_bc_.assign(pt_bc_type, pt_bc_type + np);

        std::vector<int64_t> fsi_ids;
        Vec3 bb_min{pts_ref[0], pts_ref[1], pts_ref[2]};
        Vec3 bb_max = bb_min;
        for (int64_t p = 0; p < n_pts; ++p) {
            const Vec3 xp{pts_ref[3 * p + 0], pts_ref[3 * p + 1], pts_ref[3 * p + 2]};
            bb_min.x = std::min(bb_min.x, xp.x); bb_max.x = std::max(bb_max.x, xp.x);
            bb_min.y = std::min(bb_min.y, xp.y); bb_max.y = std::max(bb_max.y, xp.y);
            bb_min.z = std::min(bb_min.z, xp.z); bb_max.z = std::max(bb_max.z, xp.z);
            if (pt_bc_[static_cast<size_t>(p)] == 2) fsi_ids.push_back(p);
        }
        const double span = std::max(norm(bb_max - bb_min), 1e-6);
        const double h_min = (ale_eps > 0.0) ? ale_eps : (0.015 * span);

        std::vector<double> d_fsi(np, span);
        if (!fsi_ids.empty()) {
            std::atomic<bool> failed_d{false};
            #pragma omp parallel for schedule(static) if (n_pts > 1024)
            for (int64_t p = 0; p < n_pts; ++p) {
                if (failed_d.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t sp = static_cast<size_t>(p);
                    if (pt_bc_[sp] == 2) { d_fsi[sp] = 0.0; continue; }
                    const Vec3 xp{pts_ref[3 * p + 0], pts_ref[3 * p + 1], pts_ref[3 * p + 2]};
                    double d2_min = std::numeric_limits<double>::infinity();
                    for (int64_t q : fsi_ids) {
                        const Vec3 xq{pts_ref[3 * q + 0], pts_ref[3 * q + 1], pts_ref[3 * q + 2]};
                        d2_min = std::min(d2_min, norm2(xp - xq));
                    }
                    d_fsi[sp] = std::sqrt(d2_min);
                } catch (...) {
                    failed_d.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_d.load()) throw std::runtime_error("HarmonicLaplacianMeshSmoother distance pass failed");
        }

        std::vector<std::vector<int>> adj(np);
        for (int64_t f = 0; f < n_faces; ++f) {
            const int64_t beg = face_pts_off[f];
            const int64_t end = face_pts_off[f + 1];
            const int64_t k = end - beg;
            for (int64_t i = 0; i < k; ++i) {
                const int64_t u = face_pts[beg + i];
                const int64_t v = face_pts[beg + ((i + 1) % k)];
                if (u != v && u >= 0 && u < n_pts && v >= 0 && v < n_pts) {
                    adj[static_cast<size_t>(u)].push_back(static_cast<int>(v));
                    adj[static_cast<size_t>(v)].push_back(static_cast<int>(u));
                }
            }
        }
        row_.assign(np + 1, 0);
        for (size_t p = 0; p < np; ++p) {
            auto& nb = adj[p];
            std::sort(nb.begin(), nb.end());
            nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
            row_[p + 1] = row_[p] + static_cast<int>(nb.size()) + 1;
        }
        const int nnz = row_[np];
        col_.assign(static_cast<size_t>(nnz), 0);
        val_.assign(static_cast<size_t>(nnz), 0.0);
        inv_diag_.assign(np, 1.0);
        const double h2 = h_min * h_min;

        for (size_t p = 0; p < np; ++p) {
            const int r0 = row_[p];
            const auto& nb = adj[p];
            const bool is_dir = (pt_bc_[p] == 1 || pt_bc_[p] == 2);
            const Vec3 xp{pts_ref[3 * p + 0], pts_ref[3 * p + 1], pts_ref[3 * p + 2]};
            double diag = 0.0;
            int diag_slot = r0;
            int pos = r0;
            bool inserted_diag = false;
            for (int q : nb) {
                if (!inserted_diag && q > static_cast<int>(p)) {
                    diag_slot = pos++;
                    col_[static_cast<size_t>(diag_slot)] = static_cast<int>(p);
                    inserted_diag = true;
                }
                const size_t sq = static_cast<size_t>(q);
                const Vec3 xq{pts_ref[3 * sq + 0], pts_ref[3 * sq + 1], pts_ref[3 * sq + 2]};
                const double len = std::max(norm(xq - xp), 1e-12);
                const double dm = 0.5 * (d_fsi[p] + d_fsi[sq]);
                const double w = 1.0 / ((dm * dm + h2) * len);
                col_[static_cast<size_t>(pos)] = q;
                val_[static_cast<size_t>(pos)] = is_dir ? 0.0 : -w;
                if (!is_dir) diag += w;
                ++pos;
            }
            if (!inserted_diag) {
                diag_slot = pos++;
                col_[static_cast<size_t>(diag_slot)] = static_cast<int>(p);
            }
            const double d_final = is_dir ? 1.0 : std::max(diag, 1e-30);
            val_[static_cast<size_t>(diag_slot)] = d_final;
            inv_diag_[p] = 1.0 / d_final;
        }
    }

    void solve_component(const std::vector<double>& d_dir, std::vector<double>& x, bool zero_empty_plane) const {
        const int n = static_cast<int>(n_pts_);
        const size_t np = static_cast<size_t>(n_pts_);
        if (x.size() != np) x.assign(np, 0.0);
        if (zero_empty_plane) {
            bool any_dir = false;
            for (size_t p = 0; p < np; ++p) {
                if (pt_bc_[p] == 2 && std::abs(d_dir[p]) > 1e-15) { any_dir = true; break; }
            }
            if (!any_dir) {
                std::fill(x.begin(), x.end(), 0.0);
                return;
            }
        }
        std::vector<double> b(np, 0.0);
        for (size_t p = 0; p < np; ++p) {
            if (pt_bc_[p] == 2) {
                b[p] = d_dir[p];
                x[p] = d_dir[p];
            } else if (pt_bc_[p] == 1 || (zero_empty_plane && pt_bc_[p] == 3)) {
                b[p] = 0.0;
                x[p] = 0.0;
            }
        }
        // Symmetric elimination of Dirichlet columns to preserve SPD for PCG.
        std::vector<double> r(np, 0.0), z(np, 0.0), p_vec(np, 0.0), ap(np, 0.0);
        auto matvec = [&](const std::vector<double>& in, std::vector<double>& out) {
            std::atomic<bool> fail_mv{false};
            #pragma omp parallel for schedule(static) if (n > 2048)
            for (int i = 0; i < n; ++i) {
                if (fail_mv.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if (pt_bc_[si] == 1 || pt_bc_[si] == 2 || (zero_empty_plane && pt_bc_[si] == 3)) {
                        out[si] = in[si];
                        continue;
                    }
                    double s = 0.0;
                    for (int k = row_[si]; k < row_[si + 1]; ++k) {
                        const int j = col_[static_cast<size_t>(k)];
                        s += val_[static_cast<size_t>(k)] * in[static_cast<size_t>(j)];
                    }
                    out[si] = s;
                } catch (...) { fail_mv.store(true, std::memory_order_relaxed); }
            }
            if (fail_mv.load()) throw std::runtime_error("HarmonicLaplacian matvec failed");
        };
        matvec(x, ap);
        double rz = 0.0, b_norm2 = 0.0;
        for (size_t i = 0; i < np; ++i) {
            if (pt_bc_[i] == 1 || pt_bc_[i] == 2 || (zero_empty_plane && pt_bc_[i] == 3)) {
                r[i] = 0.0;
                z[i] = 0.0;
                p_vec[i] = 0.0;
                b_norm2 += b[i] * b[i];
            } else {
                r[i] = -ap[i];
                z[i] = r[i] * inv_diag_[i];
                p_vec[i] = z[i];
                rz += r[i] * z[i];
            }
        }
        const double rhs_scale = std::max(std::sqrt(b_norm2), 1e-12);
        auto r_norm = [&]() -> double {
            double s = 0.0;
            for (size_t i = 0; i < np; ++i) s += r[i] * r[i];
            return std::sqrt(s);
        };
        if (r_norm() <= 1e-12 * rhs_scale) return;

        for (int it = 0; it < 1500; ++it) {
            matvec(p_vec, ap);
            double pap = 0.0;
            for (size_t i = 0; i < np; ++i) pap += p_vec[i] * ap[i];
            if (!(pap > 1e-300)) break;
            const double alpha = rz / pap;
            double r2 = 0.0;
            for (size_t i = 0; i < np; ++i) {
                if (pt_bc_[i] == 1 || pt_bc_[i] == 2 || (zero_empty_plane && pt_bc_[i] == 3)) continue;
                x[i] += alpha * p_vec[i];
                r[i] -= alpha * ap[i];
                r2 += r[i] * r[i];
            }
            if (std::sqrt(r2) <= 1e-12 * rhs_scale) break;
            double rz_new = 0.0;
            for (size_t i = 0; i < np; ++i) {
                if (pt_bc_[i] == 1 || pt_bc_[i] == 2 || (zero_empty_plane && pt_bc_[i] == 3)) continue;
                z[i] = r[i] * inv_diag_[i];
                rz_new += r[i] * z[i];
            }
            const double beta = rz_new / std::max(rz, 1e-300);
            for (size_t i = 0; i < np; ++i) {
                if (pt_bc_[i] == 1 || pt_bc_[i] == 2 || (zero_empty_plane && pt_bc_[i] == 3)) continue;
                p_vec[i] = z[i] + beta * p_vec[i];
            }
            rz = rz_new;
        }
    }
};

}  // namespace cfd_solver::solid_fsi
