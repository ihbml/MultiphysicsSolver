#pragma once

#include "linear_solvers.hpp"
#include "opt_mesh_view.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::opt {

template <typename Scalar>
struct Block5SparseCSR {
    int n_cells = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<int> diag_ptr;
    std::vector<std::array<Scalar, 25>> val;
    std::vector<std::array<Scalar, 25>> lu;
    std::vector<std::array<Scalar, 25>> diag_inv;

    static void mat5_mul(const std::array<Scalar, 25>& A, const Scalar* x, Scalar* y) noexcept {
        for (int i = 0; i < 5; ++i) {
            Scalar s{0};
            for (int j = 0; j < 5; ++j) s += A[i * 5 + j] * x[j];
            y[i] = s;
        }
    }

    static void mat5_mul_T(const std::array<Scalar, 25>& A, const Scalar* x, Scalar* y) noexcept {
        for (int i = 0; i < 5; ++i) {
            Scalar s{0};
            for (int j = 0; j < 5; ++j) s += A[j * 5 + i] * x[j];
            y[i] = s;
        }
    }

    static void mat5_mat5(const std::array<Scalar, 25>& A,
                          const std::array<Scalar, 25>& B,
                          std::array<Scalar, 25>& C) noexcept {
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                Scalar s{0};
                for (int k = 0; k < 5; ++k) s += A[i * 5 + k] * B[k * 5 + j];
                C[i * 5 + j] = s;
            }
        }
    }

    static std::array<Scalar, 25> mat5_inv(std::array<Scalar, 25> A) noexcept {
        std::array<Scalar, 25> inv{};
        for (int i = 0; i < 5; ++i) inv[i * 5 + i] = Scalar(1.0);
        for (int p = 0; p < 5; ++p) {
            int piv = p;
            double max_v = std::abs(to_real(A[p * 5 + p]));
            for (int r = p + 1; r < 5; ++r) {
                const double v = std::abs(to_real(A[r * 5 + p]));
                if (v > max_v) { max_v = v; piv = r; }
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

    int find_entry(int r, int c) const noexcept {
        for (int p = row_ptr[r]; p < row_ptr[r + 1]; ++p) {
            if (col_idx[p] == c) return p;
        }
        return -1;
    }

    void multiply_into(const std::vector<Scalar>& x, std::vector<Scalar>& y) const {
        y.resize(static_cast<size_t>(5 * n_cells));
        #pragma omp parallel for schedule(static) if (n_cells > 512)
        for (int i = 0; i < n_cells; ++i) {
            Scalar acc[5]{};
            for (int p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                const int j = col_idx[p];
                Scalar tmp[5];
                mat5_mul(val[p], &x[5 * j], tmp);
                for (int m = 0; m < 5; ++m) acc[m] += tmp[m];
            }
            for (int m = 0; m < 5; ++m) y[5 * i + m] = acc[m];
        }
    }

    void multiply_T_into(const std::vector<Scalar>& x, std::vector<Scalar>& y) const {
        y.assign(static_cast<size_t>(5 * n_cells), Scalar(0));
        // Row-wise gather using symmetric CSR sparsity pattern (every (i,j) has (j,i))
        #pragma omp parallel for schedule(static) if (n_cells > 512)
        for (int i = 0; i < n_cells; ++i) {
            Scalar acc[5]{};
            for (int p = row_ptr[i]; p < row_ptr[i + 1]; ++p) {
                const int j = col_idx[p];
                const int q = find_entry(j, i);
                if (q >= 0) {
                    Scalar tmp[5];
                    mat5_mul_T(val[q], &x[5 * j], tmp);
                    for (int m = 0; m < 5; ++m) acc[m] += tmp[m];
                }
            }
            for (int m = 0; m < 5; ++m) y[5 * i + m] = acc[m];
        }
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

// Single-pass analytical D1 5x5 Block Jacobian assembly (replaces 5*n_colors dual evals).
template <typename Scalar>
inline void assemble_block_jacobian_d1_fast(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    Block5SparseCSR<Scalar>& j_csr) {
    const int nc = mesh.n_cells;
    if (j_csr.n_cells != nc) j_csr.init_pattern_from_mesh(mesh);
    std::fill(j_csr.val.begin(), j_csr.val.end(), std::array<Scalar, 25>{});

    const Scalar rho(cfg.rho), mu(cfg.mu), cp(cfg.cp);
    const Scalar k_fluid(cfg.k_fluid), k_solid(cfg.k_solid);
    const Scalar alpha_min(cfg.alpha_min), alpha_max(cfg.alpha_max);
    const Scalar q_alpha(cfg.q_alpha), q_k(cfg.q_k);

    std::vector<Scalar> alpha_c(nc), k_c(nc), d_c(nc);
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        const Scalar g = gamma_bar[c];
        alpha_c[c] = brinkman_ramp_alpha(g, alpha_min, alpha_max, q_alpha);
        k_c[c] = brinkman_ramp_k(g, k_fluid, k_solid, q_k);
        const Vec3T<Scalar> uc(U[5 * c + 0], U[5 * c + 1], U[5 * c + 2]);
        Scalar a_diff{0}, a_conv{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            if (mesh.face_nbr[f] < 0 && mesh.patches[mesh.face_patch[f]].bc_type == BC_EMPTY) continue;
            a_diff += mu * mesh.face_e_over_d[f];
            a_conv += Scalar(0.5) * rho * cs_smooth_abs(dot3(uc, mesh.face_area_vec[f]), cfg.eps_conv);
        }
        d_c[c] = mesh.cell_volume[c] / (a_diff + a_conv + mesh.cell_volume[c] * alpha_c[c]);
    }

    // Lock-free cell-row assembly over CellFaceCSR
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        auto& diag = j_csr.val[j_csr.diag_ptr[c]];
        const Scalar V = mesh.cell_volume[c];
        diag[0 * 5 + 0] += V * alpha_c[c];
        diag[1 * 5 + 1] += V * alpha_c[c];
        diag[2 * 5 + 2] += V * alpha_c[c];

        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            const int sgn_i = mesh.cell_face_csr.sign[k];
            const Scalar sgn(static_cast<double>(sgn_i));
            const int c0 = mesh.face_owner[f];
            const int c1 = mesh.face_nbr[f];
            const Vec3T<Scalar>& S_f = mesh.face_area_vec[f];
            const Scalar E_over_d = mesh.face_e_over_d[f];

            if (c1 >= 0) {
                const int other = (c == c0) ? c1 : c0;
                const int off_pos = j_csr.find_entry(c, other);
                auto& off = j_csr.val[off_pos];
                const Scalar beta = mesh.face_beta[f];
                const Scalar omb = Scalar(1.0) - beta;
                const Scalar w_self = (c == c0) ? beta : omb;
                const Scalar w_other = (c == c0) ? omb : beta;

                const Scalar d0 = d_c[c0], d1 = d_c[c1];
                const Scalar D_f = Scalar(1.0) / (omb / d0 + beta / d1);
                const Scalar k0 = k_c[c0], k1 = k_c[c1];
                const Scalar k_f = Scalar(1.0) / (omb / k0 + beta / k1);

                const Vec3T<Scalar> u_bar(beta * U[5 * c0 + 0] + omb * U[5 * c1 + 0],
                                          beta * U[5 * c0 + 1] + omb * U[5 * c1 + 1],
                                          beta * U[5 * c0 + 2] + omb * U[5 * c1 + 2]);
                const Scalar mdot = rho * (dot3(u_bar, S_f) - D_f * E_over_d * (U[5 * c1 + 3] - U[5 * c0 + 3]));
                const Scalar abs_mdot = cs_smooth_abs(mdot, cfg.eps_upw);
                const Scalar sgn_m = mdot / abs_mdot;
                const Scalar m_self = sgn * mdot;

                // Continuity (row 3) derivatives of sgn * mdot w.r.t. self and other
                const Scalar dm_du_self[3] = {sgn * rho * w_self * S_f.x, sgn * rho * w_self * S_f.y, sgn * rho * w_self * S_f.z};
                const Scalar dm_du_oth[3] = {sgn * rho * w_other * S_f.x, sgn * rho * w_other * S_f.y, sgn * rho * w_other * S_f.z};
                const Scalar rc_p = rho * D_f * E_over_d;
                diag[3 * 5 + 0] += dm_du_self[0]; diag[3 * 5 + 1] += dm_du_self[1]; diag[3 * 5 + 2] += dm_du_self[2];
                diag[3 * 5 + 3] += rc_p;
                off[3 * 5 + 0] += dm_du_oth[0]; off[3 * 5 + 1] += dm_du_oth[1]; off[3 * 5 + 2] += dm_du_oth[2];
                off[3 * 5 + 3] -= rc_p;

                // Upwind convection + diffusion for u, v, w (rows 0..2) and T (row 4)
                const Scalar c_upw_self = Scalar(0.5) * (m_self + abs_mdot);
                const Scalar c_upw_oth = Scalar(0.5) * (m_self - abs_mdot);
                const Scalar diff_u = mu * E_over_d;
                const Scalar diff_T = k_f * E_over_d;
                const Scalar Sf_arr[3] = {S_f.x, S_f.y, S_f.z};

                for (int m = 0; m < 3; ++m) {
                    const Scalar phi0 = U[5 * c0 + m], phi1 = U[5 * c1 + m];
                    const Scalar phi_upw = Scalar(0.5) * ((phi0 + phi1) - sgn_m * (phi1 - phi0));
                    diag[m * 5 + m] += c_upw_self + diff_u;
                    off[m * 5 + m] += c_upw_oth - diff_u;
                    for (int j = 0; j < 3; ++j) {
                        diag[m * 5 + j] += phi_upw * dm_du_self[j];
                        off[m * 5 + j] += phi_upw * dm_du_oth[j];
                    }
                    diag[m * 5 + 3] += sgn * w_self * Sf_arr[m] + phi_upw * rc_p;
                    off[m * 5 + 3] += sgn * w_other * Sf_arr[m] - phi_upw * rc_p;
                }
                const Scalar T0 = U[5 * c0 + 4], T1 = U[5 * c1 + 4];
                const Scalar T_upw = Scalar(0.5) * ((T0 + T1) - sgn_m * (T1 - T0));
                diag[4 * 5 + 4] += cp * c_upw_self + diff_T;
                off[4 * 5 + 4] += cp * c_upw_oth - diff_T;
                for (int j = 0; j < 3; ++j) {
                    diag[4 * 5 + j] += cp * T_upw * dm_du_self[j];
                    off[4 * 5 + j] += cp * T_upw * dm_du_oth[j];
                }
                diag[4 * 5 + 3] += cp * T_upw * rc_p;
                off[4 * 5 + 3] -= cp * T_upw * rc_p;
            } else {
                const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
                if (patch.bc_type == BC_EMPTY) continue;
                const Scalar Sf_arr[3] = {S_f.x, S_f.y, S_f.z};
                if (patch.bc_type == BC_INLET_VELOCITY) {
                    const Vec3T<Scalar> uin(Scalar(patch.u_val[0]), Scalar(patch.u_val[1]), Scalar(patch.u_val[2]));
                    const Scalar mdot = rho * dot3(uin, S_f);
                    for (int m = 0; m < 3; ++m) {
                        diag[m * 5 + m] += mu * E_over_d;
                        diag[m * 5 + 3] += Sf_arr[m];
                    }
                    if (patch.t_bc_type == TBC_FIXED_VALUE) diag[4 * 5 + 4] += k_c[c] * E_over_d;
                    else diag[4 * 5 + 4] += cp * mdot;
                } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
                    const Vec3T<Scalar> uc(U[5 * c + 0], U[5 * c + 1], U[5 * c + 2]);
                    const Scalar p_out(patch.p_val);
                    const Scalar mdot = rho * (dot3(uc, S_f) - d_c[c] * E_over_d * (p_out - U[5 * c + 3]));
                    const Scalar rc_p = rho * d_c[c] * E_over_d;
                    diag[3 * 5 + 0] += rho * S_f.x; diag[3 * 5 + 1] += rho * S_f.y; diag[3 * 5 + 2] += rho * S_f.z;
                    diag[3 * 5 + 3] += rc_p;
                    for (int m = 0; m < 3; ++m) {
                        diag[m * 5 + m] += mdot;
                        for (int j = 0; j < 3; ++j) diag[m * 5 + j] += U[5 * c + m] * rho * Sf_arr[j];
                        diag[m * 5 + 3] += U[5 * c + m] * rc_p;
                    }
                    diag[4 * 5 + 4] += cp * mdot;
                    for (int j = 0; j < 3; ++j) diag[4 * 5 + j] += cp * U[5 * c + 4] * rho * Sf_arr[j];
                    diag[4 * 5 + 3] += cp * U[5 * c + 4] * rc_p;
                } else if (patch.bc_type == BC_SYMMETRY) {
                    for (int m = 0; m < 3; ++m) diag[m * 5 + 3] += Sf_arr[m];
                } else {
                    for (int m = 0; m < 3; ++m) {
                        diag[m * 5 + m] += mu * E_over_d;
                        diag[m * 5 + 3] += Sf_arr[m];
                    }
                    if (patch.t_bc_type == TBC_FIXED_VALUE) diag[4 * 5 + 4] += k_c[c] * E_over_d;
                }
            }
        }
    }
}

// Cell-local Brinkman + theta + symmetry-preserving Ruiz + pow2 equilibration
// for Phase 4 coupled 5x5 systems in [u, v, w, p, T] layout (pressure index 3).
//   Primal:  (Dr * A * Dc) y  = Dr * (-R),      dU     = Dc * y
//   Adjoint: (Dc * A^T * Dr) mu = Dc * (-dJ/dU), lambda = Dr * mu
struct Block5Equilibration {
    int n_cells = 0;
    double theta = 1.0;
    std::vector<double> Dr;
    std::vector<double> Dc;

    static double round_pow2(double x) noexcept {
        if (!(x > 0.0) || !std::isfinite(x)) return 1.0;
        const double clamped = std::clamp(x, 1e-18, 1e18);
        return std::ldexp(1.0, static_cast<int>(std::lround(std::log2(clamped))));
    }

    template <typename Scalar>
    void build(const OptMeshView<Scalar>& mesh,
               const std::vector<Scalar>& U,
               const Block5SparseCSR<Scalar>& j_csr,
               const SolverOptBrinkmanConfigC& cfg) {
        n_cells = j_csr.n_cells;
        const int ndof = 5 * n_cells;
        Dr.assign(ndof, 1.0);
        Dc.assign(ndof, 1.0);

        const double rho = std::max(std::abs(cfg.rho), 1e-30);
        const double cp = std::abs(cfg.cp);
        const double t_ref = std::abs(cfg.t_ref);

        // Compute energy-to-momentum coupling scale theta from off-diagonal convection.
        double theta_max = 1.0;
        for (int c = 0; c < n_cells; ++c) {
            const auto& diag = j_csr.val[j_csr.diag_ptr[c]];
            const double aP = std::max(std::abs(to_real(diag[0 * 5 + 0])), 1e-30);
            const double aT = std::max(std::abs(to_real(diag[4 * 5 + 4])), 1e-30);
            const double inv_sqrt = 1.0 / std::sqrt(aP * aT);
            const double Tc = std::max(std::abs(to_real(U[5 * c + 4])), std::max(t_ref, 1.0));
            for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
                const int f = mesh.cell_face_csr.face_idx[k];
                const double sf = std::abs(to_real(mesh.face_area[f]));
                theta_max = std::max(theta_max, rho * cp * sf * Tc * inv_sqrt);
            }
        }
        theta = std::clamp(theta_max, 1.0, 1e12);

        // 1. Analytic cell-local Brinkman + thermal seed.
        for (int c = 0; c < n_cells; ++c) {
            const auto& diag = j_csr.val[j_csr.diag_ptr[c]];
            const double aP = std::max(std::abs(to_real(diag[0 * 5 + 0])), 1e-30);
            const double sP = std::max(std::abs(to_real(diag[3 * 5 + 3])), 1e-30);
            const double aT = std::max(std::abs(to_real(diag[4 * 5 + 4])), 1e-30);
            const double su = 1.0 / std::sqrt(aP);
            const double sp = 1.0 / std::sqrt(sP);
            const double sT = 1.0 / std::sqrt(aT);
            Dr[5 * c + 0] = Dc[5 * c + 0] = su;
            Dr[5 * c + 1] = Dc[5 * c + 1] = su;
            Dr[5 * c + 2] = Dc[5 * c + 2] = su;
            Dr[5 * c + 3] = sp / rho;
            Dc[5 * c + 3] = sp;
            Dr[5 * c + 4] = sT / theta;
            Dc[5 * c + 4] = sT * theta;
        }

        // 2. Three symmetry-preserving Ruiz max-norm sweeps on |Dr * A * Dc|.
        std::vector<double> r_max(ndof, 0.0), c_max(ndof, 0.0);
        for (int sweep = 0; sweep < 3; ++sweep) {
            std::fill(r_max.begin(), r_max.end(), 0.0);
            std::fill(c_max.begin(), c_max.end(), 0.0);
            for (int r = 0; r < n_cells; ++r) {
                for (int p = j_csr.row_ptr[r]; p < j_csr.row_ptr[r + 1]; ++p) {
                    const int col = j_csr.col_idx[p];
                    const auto& B = j_csr.val[p];
                    for (int i = 0; i < 5; ++i) {
                        const int gi = 5 * r + i;
                        const double dri = Dr[gi];
                        for (int j = 0; j < 5; ++j) {
                            const int gj = 5 * col + j;
                            const double v = dri * std::abs(to_real(B[i * 5 + j])) * Dc[gj];
                            if (v > r_max[gi]) r_max[gi] = v;
                            if (v > c_max[gj]) c_max[gj] = v;
                        }
                    }
                }
            }
            for (int i = 0; i < ndof; ++i) {
                double ri = r_max[i];
                double ki = c_max[i];
                if (i % 5 == 3 && ri > 1e-30 && ki > 1e-30) {
                    const double gm = std::sqrt(ri * ki);
                    ri = gm;
                    ki = gm;
                }
                if (ri > 1e-30) Dr[i] /= std::sqrt(ri);
                if (ki > 1e-30) Dc[i] /= std::sqrt(ki);
            }
        }

        // 3. Exact binary power-of-two rounding (zero mantissa perturbation).
        for (int i = 0; i < ndof; ++i) {
            Dr[i] = round_pow2(Dr[i]);
            Dc[i] = round_pow2(Dc[i]);
        }
    }

    template <typename Scalar>
    void apply_to_bsr(const Block5SparseCSR<Scalar>& j_csr,
                      Block5SparseCSR<Scalar>& j_eq) const {
        if (j_eq.n_cells != j_csr.n_cells || j_eq.col_idx.size() != j_csr.col_idx.size()) {
            j_eq.n_cells = j_csr.n_cells;
            j_eq.row_ptr = j_csr.row_ptr;
            j_eq.col_idx = j_csr.col_idx;
            j_eq.diag_ptr = j_csr.diag_ptr;
            j_eq.val.resize(j_csr.val.size());
        }
        const int nc = j_csr.n_cells;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (nc > 512)
        for (int r = 0; r < nc; ++r) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                for (int p = j_csr.row_ptr[r]; p < j_csr.row_ptr[r + 1]; ++p) {
                    const int col = j_csr.col_idx[p];
                    const auto& B = j_csr.val[p];
                    auto& E = j_eq.val[p];
                    for (int i = 0; i < 5; ++i) {
                        const double dri = Dr[5 * r + i];
                        for (int j = 0; j < 5; ++j) {
                            E[i * 5 + j] = scale_real(dri * Dc[5 * col + j], B[i * 5 + j]);
                        }
                    }
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("Block5Equilibration::apply_to_bsr failed");
    }
};

// Two-Stage CPR Preconditioner for Phase 4 coupled 5x5 Brinkman-CHT systems (double):
// Designed to wrap the equilibrated matrix j_eq = Dr * A * Dc so Stage-1 FP32-AMG
// always sees O(1) diagonal entries even at Da = 1e-7 (alpha_max = 1e9).
class OptCprPreconditioner {
    const Block5SparseCSR<double>* j_eq_ = nullptr;
    const Block5Equilibration* eq_ = nullptr;
    int nc_ = 0;
    linear::DiffFormAMG amg_p_;
    linear::AMG amg_t_;
    linear::AMG amg_tt_;
    bool has_t_transpose_ = false;
    std::vector<uint8_t> active_p_;
    mutable linear::DiffFormAMG::Workspace wk_p_;
    mutable linear::AMGWorkspace wk_t_;
    mutable std::vector<double> rp_, dp_, rt_, dt_, az1_, r_corr_, z2_;

    static linear::CSR<double> extract_scalar_block(const Block5SparseCSR<double>& j, int comp) {
        linear::CSR<double> a;
        a.n = j.n_cells;
        a.cols = j.n_cells;
        a.row = j.row_ptr;
        a.col = j.col_idx;
        a.val.resize(j.val.size());
        const int idx = comp * 5 + comp;
        double max_diag = 0.0;
        for (int i = 0; i < j.n_cells; ++i) {
            max_diag = std::max(max_diag, std::abs(j.val[j.diag_ptr[i]][idx]));
        }
        const double reg = std::max(1e-12 * max_diag, 1e-24);
        for (int i = 0; i < j.n_cells; ++i) {
            for (int p = j.row_ptr[i]; p < j.row_ptr[i + 1]; ++p) {
                a.val[p] = j.val[p][idx];
            }
            if (std::abs(a.val[j.diag_ptr[i]]) < reg) a.val[j.diag_ptr[i]] = reg;
        }
        return a;
    }

    static linear::DiffFormAMG build_pressure_diff_amg(const Block5SparseCSR<double>& j,
                                                       std::vector<uint8_t>& active_p) {
        const int n = j.n_cells;
        const int idx = 3 * 5 + 3;
        double max_diag = 0.0;
        for (int i = 0; i < n; ++i) {
            max_diag = std::max(max_diag, std::abs(j.val[j.diag_ptr[i]][idx]));
        }
        const double pin_cut = 1e-4 * max_diag;
        const double reg = std::max(1e-12 * max_diag, 1e-24);
        active_p.assign(static_cast<size_t>(n), 0);
        for (int i = 0; i < n; ++i) {
            if (j.val[j.diag_ptr[i]][idx] >= pin_cut) active_p[static_cast<size_t>(i)] = 1;
        }
        std::vector<int> ptr(static_cast<size_t>(n + 1), 0);
        std::vector<int> col;
        std::vector<double> g;
        std::vector<double> s(static_cast<size_t>(n), 0.0);
        col.reserve(j.col_idx.size());
        g.reserve(j.col_idx.size());
        for (int i = 0; i < n; ++i) {
            ptr[static_cast<size_t>(i)] = static_cast<int>(col.size());
            if (!active_p[static_cast<size_t>(i)]) {
                // Pin low-mobility solid cells out of FP32 AMG to avoid mantissa loss.
                s[static_cast<size_t>(i)] = std::max(max_diag, 1.0);
                continue;
            }
            const double a_ii = j.val[j.diag_ptr[i]][idx];
            double sum_g_all = 0.0;
            for (int p = j.row_ptr[i]; p < j.row_ptr[i + 1]; ++p) {
                const int nb = j.col_idx[p];
                if (nb == i) continue;
                const int q = j.find_entry(nb, i);
                const double a_ij = j.val[p][idx];
                const double a_ji = (q >= 0) ? j.val[q][idx] : a_ij;
                const double g_ij = std::max(0.0, -0.5 * (a_ij + a_ji));
                sum_g_all += g_ij;
                if (g_ij > 0.0 && active_p[static_cast<size_t>(nb)]) {
                    col.push_back(nb);
                    g.push_back(g_ij);
                }
            }
            double s_i = std::max(0.0, a_ii - sum_g_all);
            if (s_i == 0.0 && static_cast<int>(col.size()) == ptr[static_cast<size_t>(i)]) {
                s_i = reg;
            }
            s[static_cast<size_t>(i)] = s_i;
        }
        ptr[static_cast<size_t>(n)] = static_cast<int>(col.size());
        return linear::DiffFormAMG(n, std::move(ptr), std::move(col), std::move(g), std::move(s));
    }

public:
    OptCprPreconditioner() = default;

    explicit OptCprPreconditioner(const Block5SparseCSR<double>& j_raw,
                                  const Block5SparseCSR<double>& j_eq,
                                  const Block5Equilibration& eq,
                                  bool build_transpose = false)
        : j_eq_(&j_eq), eq_(&eq), nc_(j_eq.n_cells), has_t_transpose_(build_transpose) {
        amg_p_ = build_pressure_diff_amg(j_raw, active_p_);
        amg_p_.prepare_workspace(wk_p_);
        const auto at = extract_scalar_block(j_raw, 4);
        linear::AMGOptions t_opts;
        t_opts.sgs_smoother = true;
        t_opts.flex_cycle = false;
        t_opts.min_coarse = 48;
        if (build_transpose) {
            amg_tt_ = linear::AMG(linear::transpose_csr(at, nc_), t_opts);
        } else {
            amg_t_ = linear::AMG(at, t_opts);
        }
        rp_.resize(nc_); dp_.resize(nc_); rt_.resize(nc_); dt_.resize(nc_);
        az1_.resize(5 * nc_); r_corr_.resize(5 * nc_); z2_.resize(5 * nc_);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int ndof = 5 * nc_;
        // 1. Pre-smooth in equilibrated space to project momentum residuals onto continuity.
        j_eq_->apply_ilu0(r, z);
        // 2. Residual r_corr = r - J_eq * z
        j_eq_->multiply_into(z, az1_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) r_corr_[i] = r[i] - az1_[i];
        // 3. Unscale pressure & energy residuals to preserve M-matrix near-nullspace 1.
        for (int c = 0; c < nc_; ++c) {
            rp_[c] = active_p_[static_cast<size_t>(c)] ? (r_corr_[5 * c + 3] / eq_->Dr[5 * c + 3]) : 0.0;
            rt_[c] = r_corr_[5 * c + 4] / eq_->Dr[5 * c + 4];
        }
        // 4. Coarse unscaled AMG solves.
        amg_p_.apply_fp32_into(rp_, dp_, wk_p_);
        amg_t_.apply_fp32_into(rt_, dt_, wk_t_, 1);
        // 5. Rescale back to equilibrated space & accumulate.
        for (int c = 0; c < nc_; ++c) {
            if (active_p_[static_cast<size_t>(c)]) z[5 * c + 3] += dp_[c] / eq_->Dc[5 * c + 3];
            z[5 * c + 4] += dt_[c] / eq_->Dc[5 * c + 4];
        }
        // 6. Post-smooth.
        j_eq_->multiply_into(z, az1_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) r_corr_[i] = r[i] - az1_[i];
        j_eq_->apply_ilu0(r_corr_, z2_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) z[i] += z2_[i];
    }

    void apply_T(const std::vector<double>& r, std::vector<double>& z) const {
        const int ndof = 5 * nc_;
        // 1. Pre-smooth in equilibrated transpose space.
        j_eq_->apply_ilu0_T(r, z);
        // 2. Residual r_corr = r - J_eq^T * z
        j_eq_->multiply_T_into(z, az1_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) r_corr_[i] = r[i] - az1_[i];
        // 3. Unscale (Dr/Dc swapped for Dc * A^T * Dr).
        for (int c = 0; c < nc_; ++c) {
            rp_[c] = active_p_[static_cast<size_t>(c)] ? (r_corr_[5 * c + 3] / eq_->Dc[5 * c + 3]) : 0.0;
            rt_[c] = r_corr_[5 * c + 4] / eq_->Dc[5 * c + 4];
        }
        // 4. Coarse unscaled AMG^T solves.
        amg_p_.apply_fp32_into(rp_, dp_, wk_p_);
        (has_t_transpose_ ? amg_tt_ : amg_t_).apply_fp32_into(rt_, dt_, wk_t_, 1);
        // 5. Rescale & accumulate.
        for (int c = 0; c < nc_; ++c) {
            if (active_p_[static_cast<size_t>(c)]) z[5 * c + 3] += dp_[c] / eq_->Dr[5 * c + 3];
            z[5 * c + 4] += dt_[c] / eq_->Dr[5 * c + 4];
        }
        // 6. Post-smooth.
        j_eq_->multiply_T_into(z, az1_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) r_corr_[i] = r[i] - az1_[i];
        j_eq_->apply_ilu0_T(r_corr_, z2_);
        #pragma omp parallel for schedule(static) if (ndof > 4096)
        for (int i = 0; i < ndof; ++i) z[i] += z2_[i];
    }
};

}  // namespace cfd_solver::opt
