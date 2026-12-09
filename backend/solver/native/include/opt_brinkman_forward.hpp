#pragma once

#include "opt_mesh_view.hpp"

namespace cfd_solver::opt {

template <typename Scalar>
inline Scalar bilinear_dot(const std::vector<Scalar>& a, const std::vector<Scalar>& b) {
    Scalar s{0};
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

template <typename Scalar>
inline double real_l2_norm(const std::vector<Scalar>& v) {
    double s = 0.0;
    for (const auto& x : v) {
        const double r = to_real(x);
        s += r * r;
    }
    return std::sqrt(s);
}

template <typename Scalar>
inline double imag_l2_norm(const std::vector<Scalar>& v) {
    if constexpr (!kIsComplexV<Scalar>) {
        (void)v;
        return 0.0;
    } else {
        double s = 0.0;
        for (const auto& x : v) {
            const double im = to_imag(x);
            s += im * im;
        }
        return std::sqrt(s);
    }
}

template <typename Scalar>
inline bool is_converged_residual(const std::vector<Scalar>& r,
                                  double tol_real,
                                  double ref_real,
                                  double ref_imag) {
    if (real_l2_norm(r) > tol_real * std::max(1.0, ref_real)) return false;
    if constexpr (kIsComplexV<Scalar>) {
        const double scale_i = std::max(ref_imag, 1e-30 * std::max(1.0, ref_real));
        if (imag_l2_norm(r) > tol_real * scale_i) return false;
    }
    return true;
}

template <typename Scalar>
struct Block5SparseCSR {
    int n_cells = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<int> diag_ptr;
    std::vector<std::array<Scalar, 25>> val;
    std::vector<std::array<Scalar, 25>> lu;
    std::vector<std::array<Scalar, 25>> diag_inv;

    static void mat5_mul(const std::array<Scalar, 25>& A, const Scalar* x, Scalar* y) {
        for (int i = 0; i < 5; ++i) {
            Scalar s{0};
            for (int j = 0; j < 5; ++j) s += A[i * 5 + j] * x[j];
            y[i] = s;
        }
    }

    static void mat5_mul_T(const std::array<Scalar, 25>& A, const Scalar* x, Scalar* y) {
        for (int i = 0; i < 5; ++i) {
            Scalar s{0};
            for (int j = 0; j < 5; ++j) s += A[j * 5 + i] * x[j];
            y[i] = s;
        }
    }

    static void mat5_mat5(const std::array<Scalar, 25>& A,
                          const std::array<Scalar, 25>& B,
                          std::array<Scalar, 25>& C) {
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                Scalar s{0};
                for (int k = 0; k < 5; ++k) s += A[i * 5 + k] * B[k * 5 + j];
                C[i * 5 + j] = s;
            }
        }
    }

    static std::array<Scalar, 25> mat5_inv(std::array<Scalar, 25> A) {
        std::array<Scalar, 25> inv{};
        for (int i = 0; i < 5; ++i) inv[i * 5 + i] = Scalar(1.0);
        for (int p = 0; p < 5; ++p) {
            int piv = p;
            double max_v = std::abs(to_real(A[p * 5 + p]));
            for (int r = p + 1; r < 5; ++r) {
                const double v = std::abs(to_real(A[r * 5 + p]));
                if (v > max_v) {
                    max_v = v;
                    piv = r;
                }
            }
            if (piv != p) {
                for (int c = 0; c < 5; ++c) {
                    std::swap(A[p * 5 + c], A[piv * 5 + c]);
                    std::swap(inv[p * 5 + c], inv[piv * 5 + c]);
                }
            }
            Scalar d = A[p * 5 + p];
            if (std::abs(to_real(d)) < 1e-30) d = Scalar(1e-30);
            const Scalar inv_d = Scalar(1.0) / d;
            for (int c = 0; c < 5; ++c) {
                A[p * 5 + c] *= inv_d;
                inv[p * 5 + c] *= inv_d;
            }
            for (int r = 0; r < 5; ++r) {
                if (r == p) continue;
                const Scalar f = A[r * 5 + p];
                for (int c = 0; c < 5; ++c) {
                    A[r * 5 + c] -= f * A[p * 5 + c];
                    inv[r * 5 + c] -= f * inv[p * 5 + c];
                }
            }
        }
        return inv;
    }

    void init_pattern_from_mesh(const OptMeshView<Scalar>& mesh) {
        n_cells = mesh.n_cells;
        row_ptr.assign(n_cells + 1, 0);
        col_idx.clear();
        diag_ptr.resize(n_cells);
        for (int c = 0; c < n_cells; ++c) {
            std::vector<int> cols;
            cols.push_back(c);
            for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
                const int nbr = mesh.cell_face_csr.nbr[k];
                if (nbr >= 0) cols.push_back(nbr);
            }
            std::sort(cols.begin(), cols.end());
            cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
            for (int col : cols) {
                if (col == c) diag_ptr[c] = static_cast<int>(col_idx.size());
                col_idx.push_back(col);
            }
            row_ptr[c + 1] = static_cast<int>(col_idx.size());
        }
        val.assign(col_idx.size(), std::array<Scalar, 25>{});
    }

    int find_entry(int r, int c) const {
        for (int p = row_ptr[r]; p < row_ptr[r + 1]; ++p) {
            if (col_idx[p] == c) return p;
        }
        return -1;
    }

    void factorize_ilu0() {
        lu = val;
        diag_inv.resize(n_cells);
        for (int i = 0; i < n_cells; ++i) {
            for (int p = row_ptr[i]; p < diag_ptr[i]; ++p) {
                const int k = col_idx[p];
                std::array<Scalar, 25> l_ik;
                mat5_mat5(lu[p], diag_inv[k], l_ik);
                lu[p] = l_ik;
                for (int q = diag_ptr[k] + 1; q < row_ptr[k + 1]; ++q) {
                    const int j = col_idx[q];
                    const int r_ij = find_entry(i, j);
                    if (r_ij >= 0) {
                        std::array<Scalar, 25> prod;
                        mat5_mat5(l_ik, lu[q], prod);
                        for (int m = 0; m < 25; ++m) lu[r_ij][m] -= prod[m];
                    }
                }
            }
            diag_inv[i] = mat5_inv(lu[diag_ptr[i]]);
        }
    }

    void apply_ilu0(const std::vector<Scalar>& b, std::vector<Scalar>& x) const {
        x = b;
        Scalar tmp[5];
        for (int i = 0; i < n_cells; ++i) {
            for (int p = row_ptr[i]; p < diag_ptr[i]; ++p) {
                const int k = col_idx[p];
                mat5_mul(lu[p], &x[5 * k], tmp);
                for (int m = 0; m < 5; ++m) x[5 * i + m] -= tmp[m];
            }
        }
        for (int i = n_cells - 1; i >= 0; --i) {
            for (int p = diag_ptr[i] + 1; p < row_ptr[i + 1]; ++p) {
                const int j = col_idx[p];
                mat5_mul(lu[p], &x[5 * j], tmp);
                for (int m = 0; m < 5; ++m) x[5 * i + m] -= tmp[m];
            }
            Scalar rhs[5];
            for (int m = 0; m < 5; ++m) rhs[m] = x[5 * i + m];
            mat5_mul(diag_inv[i], rhs, &x[5 * i]);
        }
    }

    void apply_ilu0_T(const std::vector<Scalar>& b, std::vector<Scalar>& x) const {
        x = b;
        Scalar tmp[5];
        for (int i = 0; i < n_cells; ++i) {
            Scalar rhs[5];
            for (int m = 0; m < 5; ++m) rhs[m] = x[5 * i + m];
            mat5_mul_T(diag_inv[i], rhs, &x[5 * i]);
            for (int p = diag_ptr[i] + 1; p < row_ptr[i + 1]; ++p) {
                const int j = col_idx[p];
                mat5_mul_T(lu[p], &x[5 * i], tmp);
                for (int m = 0; m < 5; ++m) x[5 * j + m] -= tmp[m];
            }
        }
        for (int i = n_cells - 1; i >= 0; --i) {
            for (int p = row_ptr[i]; p < diag_ptr[i]; ++p) {
                const int k = col_idx[p];
                mat5_mul_T(lu[p], &x[5 * i], tmp);
                for (int m = 0; m < 5; ++m) x[5 * k + m] -= tmp[m];
            }
        }
    }
};

inline void compute_d2_coloring(const CellFaceCSR& csr,
                                int n_cells,
                                std::vector<int>& cell_color,
                                int& n_colors) {
    cell_color.assign(n_cells, -1);
    std::vector<int> used;
    n_colors = 0;
    for (int c = 0; c < n_cells; ++c) {
        used.clear();
        for (int k = csr.offsets[c]; k < csr.offsets[c + 1]; ++k) {
            const int nb = csr.nbr[k];
            if (nb < 0) continue;
            if (cell_color[nb] >= 0) used.push_back(cell_color[nb]);
            for (int k2 = csr.offsets[nb]; k2 < csr.offsets[nb + 1]; ++k2) {
                const int nb2 = csr.nbr[k2];
                if (nb2 >= 0 && nb2 != c && cell_color[nb2] >= 0) {
                    used.push_back(cell_color[nb2]);
                }
            }
        }
        int col = 0;
        while (std::find(used.begin(), used.end(), col) != used.end()) ++col;
        cell_color[c] = col;
        n_colors = std::max(n_colors, col + 1);
    }
}

template <typename Scalar>
inline void assemble_block_jacobian_d1(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    Block5SparseCSR<Scalar>& j_csr) {
    const int nc = mesh.n_cells;
    if (j_csr.n_cells != nc) j_csr.init_pattern_from_mesh(mesh);
    std::fill(j_csr.val.begin(), j_csr.val.end(), std::array<Scalar, 25>{});

    std::vector<int> color;
    int n_colors = 0;
    compute_d2_coloring(mesh.cell_face_csr, nc, color, n_colors);

    const auto dmesh = mesh.template lift_dual<Scalar>();
    std::vector<OptDual<Scalar>> dgamma(nc);
    for (int c = 0; c < nc; ++c) dgamma[c] = OptDual<Scalar>(gamma_bar[c]);
    std::vector<OptDual<Scalar>> dU(5 * nc), dR;

    for (int col = 0; col < n_colors; ++col) {
        for (int comp = 0; comp < 5; ++comp) {
            for (int c = 0; c < nc; ++c) {
                for (int m = 0; m < 5; ++m) {
                    const Scalar seed = (color[c] == col && m == comp) ? Scalar(1.0) : Scalar(0.0);
                    dU[5 * c + m] = OptDual<Scalar>(U[5 * c + m], seed);
                }
            }
            eval_coupled_residual(dmesh, dU, dgamma, cfg, dR);
            for (int r = 0; r < nc; ++r) {
                for (int p = j_csr.row_ptr[r]; p < j_csr.row_ptr[r + 1]; ++p) {
                    const int j = j_csr.col_idx[p];
                    if (color[j] == col) {
                        for (int rm = 0; rm < 5; ++rm) {
                            j_csr.val[p][rm * 5 + comp] = dR[5 * r + rm].d;
                        }
                    }
                }
            }
        }
    }
}

template <typename Scalar>
inline void eval_jvp_dual(
    const OptMeshView<OptDual<Scalar>>& dmesh,
    const std::vector<Scalar>& U,
    const std::vector<OptDual<Scalar>>& dgamma,
    const SolverOptBrinkmanConfigC& cfg,
    const std::vector<Scalar>& v,
    std::vector<Scalar>& jv) {
    const int ndof = static_cast<int>(U.size());
    std::vector<OptDual<Scalar>> dU(ndof), dR;
    for (int i = 0; i < ndof; ++i) dU[i] = OptDual<Scalar>(U[i], v[i]);
    eval_coupled_residual(dmesh, dU, dgamma, cfg, dR);
    jv.resize(ndof);
    for (int i = 0; i < ndof; ++i) jv[i] = dR[i].d;
}

template <typename Scalar, typename MatVecFn, typename PrecondFn>
inline bool gmres_solve(
    int n,
    MatVecFn&& matvec,
    PrecondFn&& apply_m_inv,
    const std::vector<Scalar>& rhs,
    std::vector<Scalar>& x,
    double rel_tol,
    int max_iters,
    int restart,
    int* iters_out = nullptr) {
    if (static_cast<int>(x.size()) != n) x.assign(n, Scalar(0));
    std::vector<Scalar> r(n), ax(n);
    const double rhs_r = real_l2_norm(rhs);
    const double rhs_i = imag_l2_norm(rhs);

    int total_iters = 0;
    while (total_iters < max_iters) {
        matvec(x, ax);
        for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
        if (is_converged_residual(r, rel_tol, rhs_r, rhs_i)) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
        const int m = std::min(restart, max_iters - total_iters);
        std::vector<std::vector<Scalar>> V(m + 1, std::vector<Scalar>(n, Scalar(0)));
        std::vector<std::vector<Scalar>> Z(m, std::vector<Scalar>(n, Scalar(0)));
        std::vector<Scalar> H((m + 1) * m, Scalar(0));
        std::vector<Scalar> cs(m, Scalar(0)), sn(m, Scalar(0));
        std::vector<Scalar> g(m + 1, Scalar(0));

        const Scalar beta = cs_sqrt(bilinear_dot(r, r));
        if (std::abs(to_real(beta)) < 1e-300) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
        const Scalar inv_beta = Scalar(1.0) / beta;
        for (int i = 0; i < n; ++i) V[0][i] = r[i] * inv_beta;
        g[0] = beta;

        int k_done = 0;
        for (int k = 0; k < m; ++k) {
            apply_m_inv(V[k], Z[k]);
            std::vector<Scalar> w(n);
            matvec(Z[k], w);
            for (int pass = 0; pass < 2; ++pass) {
                for (int j = 0; j <= k; ++j) {
                    const Scalar hij = bilinear_dot(w, V[j]);
                    H[j * m + k] += hij;
                    for (int i = 0; i < n; ++i) w[i] -= hij * V[j][i];
                }
            }
            const Scalar h_next = cs_sqrt(bilinear_dot(w, w));
            H[(k + 1) * m + k] = h_next;
            if (std::abs(to_real(h_next)) > 1e-300) {
                const Scalar inv_h = Scalar(1.0) / h_next;
                for (int i = 0; i < n; ++i) V[k + 1][i] = w[i] * inv_h;
            }
            for (int j = 0; j < k; ++j) {
                const Scalar t = cs[j] * H[j * m + k] + sn[j] * H[(j + 1) * m + k];
                H[(j + 1) * m + k] = -sn[j] * H[j * m + k] + cs[j] * H[(j + 1) * m + k];
                H[j * m + k] = t;
            }
            const Scalar hkk = H[k * m + k];
            const Scalar hk1k = H[(k + 1) * m + k];
            Scalar denom = cs_sqrt(hkk * hkk + hk1k * hk1k);
            if (std::abs(to_real(denom)) < 1e-300) denom = Scalar(1.0);
            cs[k] = hkk / denom;
            sn[k] = hk1k / denom;
            H[k * m + k] = cs[k] * hkk + sn[k] * hk1k;
            H[(k + 1) * m + k] = Scalar(0);
            g[k + 1] = -sn[k] * g[k];
            g[k] = cs[k] * g[k];

            ++total_iters;
            k_done = k + 1;
            const double est_r = std::abs(to_real(g[k + 1]));
            const double est_i = std::abs(to_imag(g[k + 1]));
            const double scale_i = std::max(rhs_i, 1e-30 * std::max(1.0, rhs_r));
            if (est_r <= rel_tol * std::max(1.0, rhs_r) &&
                (!kIsComplexV<Scalar> || est_i <= rel_tol * scale_i)) {
                break;
            }
        }

        std::vector<Scalar> y(k_done, Scalar(0));
        for (int i = k_done - 1; i >= 0; --i) {
            Scalar s = g[i];
            for (int j = i + 1; j < k_done; ++j) s -= H[i * m + j] * y[j];
            y[i] = s / H[i * m + i];
        }
        for (int k = 0; k < k_done; ++k) {
            for (int i = 0; i < n; ++i) x[i] += y[k] * Z[k][i];
        }
        matvec(x, ax);
        for (int i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
        if (is_converged_residual(r, rel_tol, rhs_r, rhs_i)) {
            if (iters_out) *iters_out = total_iters;
            return true;
        }
    }
    if (iters_out) *iters_out = total_iters;
    return false;
}

struct PrimalSolveStats {
    bool converged = false;
    int newton_iters = 0;
    int gmres_iters = 0;
    double rel_res = 0.0;
};

template <typename Scalar>
inline bool solve_coupled_primal_single(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<Scalar>& U,
    PrimalSolveStats& stats) {
    const int nc = mesh.n_cells;
    const int ndof = 5 * nc;
    const int max_newton = std::max(1, cfg.max_newton_iters);
    const int max_gmres = std::max(20, cfg.max_gmres_iters);
    const int restart = std::max(10, cfg.gmres_restart);
    const double tol = (cfg.tol_primal > 0.0) ? cfg.tol_primal : 1e-12;

    std::vector<Scalar> R(ndof), dU(ndof), rhs(ndof), U_try(ndof), R_try(ndof);
    Block5SparseCSR<Scalar> j_prec;
    const auto dmesh = mesh.template lift_dual<Scalar>();
    std::vector<OptDual<Scalar>> dgamma(nc);
    for (int c = 0; c < nc; ++c) dgamma[c] = OptDual<Scalar>(gamma_bar[c]);

    auto compute_scaled_norms = [&](const std::vector<Scalar>& vec,
                                    double& r_flow, double& r_therm,
                                    double& i_flow, double& i_therm) {
        double rf = 0.0, rt = 0.0, imf = 0.0, imt = 0.0;
        for (int c = 0; c < nc; ++c) {
            for (int m = 0; m < 4; ++m) {
                const double vr = to_real(vec[5 * c + m]);
                rf += vr * vr;
                if constexpr (kIsComplexV<Scalar>) {
                    const double vi = to_imag(vec[5 * c + m]);
                    imf += vi * vi;
                }
            }
            const double tr = to_real(vec[5 * c + 4]);
            rt += tr * tr;
            if constexpr (kIsComplexV<Scalar>) {
                const double ti = to_imag(vec[5 * c + 4]);
                imt += ti * ti;
            }
        }
        r_flow = std::sqrt(rf);
        r_therm = std::sqrt(rt);
        i_flow = std::sqrt(imf);
        i_therm = std::sqrt(imt);
    };

    eval_coupled_residual(mesh, U, gamma_bar, cfg, R);
    double r0_flow = 0.0, r0_therm = 0.0, i0_flow = 0.0, i0_therm = 0.0;
    compute_scaled_norms(R, r0_flow, r0_therm, i0_flow, i0_therm);
    const double flow_ref = std::max(1.0, r0_flow);
    const double therm_ref = std::max({1.0, r0_therm, std::abs(cfg.cp) * std::max(1.0, std::abs(cfg.t_ref))});

    for (int it = 0; it < max_newton; ++it) {
        eval_coupled_residual(mesh, U, gamma_bar, cfg, R);
        double r_flow = 0.0, r_therm = 0.0, i_flow = 0.0, i_therm = 0.0;
        compute_scaled_norms(R, r_flow, r_therm, i_flow, i_therm);
        const double r_norm = real_l2_norm(R);
        const double r_imag = imag_l2_norm(R);
        const double rel_max = std::max(r_flow / flow_ref, r_therm / therm_ref);

        bool done = (rel_max < tol);
        if constexpr (kIsComplexV<Scalar>) {
            const double irel_f = i_flow / std::max(i0_flow, 1e-30 * flow_ref);
            const double irel_t = i_therm / std::max(i0_therm, 1e-30 * therm_ref);
            if (std::max(irel_f, irel_t) > std::max(1e-12, tol * 10.0)) done = false;
        }
        if (done) {
            stats.converged = true;
            stats.newton_iters += it;
            stats.rel_res = rel_max;
            return true;
        }

        assemble_block_jacobian_d1(mesh, U, gamma_bar, cfg, j_prec);
        j_prec.factorize_ilu0();
        for (int i = 0; i < ndof; ++i) rhs[i] = -R[i];
        dU.assign(ndof, Scalar(0));

        auto matvec = [&](const std::vector<Scalar>& v, std::vector<Scalar>& y) {
            eval_jvp_dual(dmesh, U, dgamma, cfg, v, y);
        };
        auto prec = [&](const std::vector<Scalar>& b, std::vector<Scalar>& x) {
            j_prec.apply_ilu0(b, x);
        };

        int g_it = 0;
        const double lin_tol = (rel_max < 1e-4) ? 1e-14 : 1e-10;
        gmres_solve(ndof, matvec, prec, rhs, dU, lin_tol, max_gmres, restart, &g_it);
        stats.gmres_iters += g_it;

        double step = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 12; ++ls) {
            for (int i = 0; i < ndof; ++i) U_try[i] = U[i] + Scalar(step) * dU[i];
            eval_coupled_residual(mesh, U_try, gamma_bar, cfg, R_try);
            const double rn_try = real_l2_norm(R_try);
            const double ri_try = imag_l2_norm(R_try);
            if (std::isfinite(rn_try) &&
                (rn_try < (1.0 - 1e-4 * step) * r_norm ||
                 (kIsComplexV<Scalar> && rn_try <= r_norm * 1.0001 && ri_try < r_imag))) {
                U.swap(U_try);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            for (int i = 0; i < ndof; ++i) U[i] += Scalar(0.25) * dU[i];
        }
    }

    eval_coupled_residual(mesh, U, gamma_bar, cfg, R);
    double r_flow = 0.0, r_therm = 0.0, i_flow = 0.0, i_therm = 0.0;
    compute_scaled_norms(R, r_flow, r_therm, i_flow, i_therm);
    const double rel_final = std::max(r_flow / flow_ref, r_therm / therm_ref);
    stats.newton_iters += max_newton;
    stats.rel_res = rel_final;
    stats.converged = std::isfinite(rel_final) && (rel_final < std::max(tol * 10.0, 1e-10));
    return stats.converged;
}

template <typename Scalar>
inline bool solve_coupled_primal(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<Scalar>& U,
    PrimalSolveStats& stats) {
    stats = PrimalSolveStats{};
    if (solve_coupled_primal_single(mesh, gamma_bar, cfg, U, stats)) {
        return true;
    }
    // Automatic 2-stage alpha_max homotopy fallback for hard Brinkman cold starts (Da ~ 1e-5..1e-7).
    if constexpr (!kIsComplexV<Scalar>) {
        if (cfg.alpha_max > 1e4) {
            SolverOptBrinkmanConfigC stage_cfg = cfg;
            stage_cfg.alpha_max = std::sqrt(cfg.alpha_max);
            stage_cfg.tol_primal = std::max(cfg.tol_primal, 1e-8);
            std::vector<Scalar> u_hom(U.size(), Scalar(0));
            for (int c = 0; c < mesh.n_cells; ++c) u_hom[5 * c + 4] = Scalar(cfg.t_ref);
            PrimalSolveStats s1{};
            if (solve_coupled_primal_single(mesh, gamma_bar, stage_cfg, u_hom, s1)) {
                PrimalSolveStats s2{};
                s2.newton_iters = s1.newton_iters;
                s2.gmres_iters = s1.gmres_iters;
                const bool ok = solve_coupled_primal_single(mesh, gamma_bar, cfg, u_hom, s2);
                U.swap(u_hom);
                stats = s2;
                return ok;
            }
        }
    }
    return stats.converged;
}

}  // namespace cfd_solver::opt
