#pragma once

#include "block_matrix.hpp"
#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::linear {

// Two-Stage CPR (Constrained Pressure Residual, Snippet 30):
// Stage 1: Quasi-IMPES scalar pressure restriction + FP32-AMG V-cycle.
// Stage 2: Exact BSR defect update + damped cell-local B x B Block-Jacobi smoothing.
template <int B>
class TwoStageCPR {
    const BSR<B>* bsr_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    std::vector<double> wu_, wv_, ww_;
    AMG amg_p_;
    BlockJacobiSmoother<B> bj_;

public:
    TwoStageCPR() = default;

    TwoStageCPR(const BSR<B>& bsr, const std::vector<int32_t>& region)
        : bsr_(&bsr), region_(&region), n_(bsr.n), bj_(bsr) {
        const CSR<double> app = bsr.extract_quasi_impes_pressure_csr(wu_, wv_, ww_);
        amg_p_ = AMG(app);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int dof = n_ * B;
        z.assign(static_cast<size_t>(dof), 0.0);

        std::vector<double> rp(static_cast<size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i) {
            if ((*region_)[static_cast<size_t>(i)] != 0) continue;
            const size_t base = static_cast<size_t>(i) * B;
            const size_t si = static_cast<size_t>(i);
            rp[si] = r[base + 3] + wu_[si] * r[base + 0] + wv_[si] * r[base + 1] + ww_[si] * r[base + 2];
        }
        const std::vector<double> dp = amg_p_.apply_fp32(rp, 1);

        std::vector<double> zp(static_cast<size_t>(dof), 0.0);
        for (int i = 0; i < n_; ++i) {
            if ((*region_)[static_cast<size_t>(i)] != 0) continue;
            zp[static_cast<size_t>(i) * B + 3] = dp[static_cast<size_t>(i)];
        }
        std::vector<double> azp;
        bsr_->multiply_into(zp, azp);

        std::vector<double> r_corr(static_cast<size_t>(dof), 0.0);
        for (int i = 0; i < dof; ++i) {
            r_corr[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] - azp[static_cast<size_t>(i)];
        }
        std::vector<double> z_loc;
        bj_.apply_sweeps(*bsr_, r_corr, z_loc, 2, 0.85);
        for (int i = 0; i < dof; ++i) {
            z[static_cast<size_t>(i)] = zp[static_cast<size_t>(i)] + z_loc[static_cast<size_t>(i)];
        }
    }
};

// El Ouafa et al. (2023) Block-Triangular Pressure Convection-Diffusion (PCD)
// Schur Preconditioner (Snippet 22) with Backward Block Gauss-Seidel momentum solves.
template <int B>
class BlockTriangularPCD {
    const BSR<B>* bsr_ = nullptr;
    const FvmMeshLayout* mesh_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    double rho_ = 1.0;
    double mu_ = 1e-3;
    std::vector<double> dtau_;
    bool has_energy_ = (B == 5);

    AMG amg_ap_;
    AMG amg_fx_, amg_fy_, amg_fz_, amg_ft_;
    CSR<double> np_op_;
    std::vector<CSR<double>> block_col_p_; // A^{up} columns (r = 0..2, c = 3)
    std::vector<CSR<double>> block_col_t_; // A^{uT} columns (r = 0..2, c = 4) when B == 5
    CSR<double> coriolis_xy_, coriolis_xz_, coriolis_yz_;
    CSR<double> coriolis_yx_, coriolis_zx_, coriolis_zy_;
    bool has_coriolis_ = false;

public:
    BlockTriangularPCD() = default;

    BlockTriangularPCD(
        const BSR<B>& bsr,
        const FvmMeshLayout& mesh,
        const SparsityMap& sp,
        const std::vector<int32_t>& region,
        const std::vector<double>& face_mass,
        const std::vector<double>& dtau_cell,
        const PatchMap& pm,
        double rho,
        double mu,
        const PressureAnchorState& pa
    ) : bsr_(&bsr), mesh_(&mesh), region_(&region), n_(bsr.n), rho_(rho), mu_(mu), dtau_(dtau_cell) {
        amg_fx_ = AMG(bsr.extract_scalar_component(0, 0));
        amg_fy_ = AMG(bsr.extract_scalar_component(1, 1));
        amg_fz_ = AMG(bsr.extract_scalar_component(2, 2));
        if constexpr (B == 5) {
            amg_ft_ = AMG(bsr.extract_scalar_component(4, 4));
            block_col_t_.resize(3);
            for (int c = 0; c < 3; ++c) {
                block_col_t_[static_cast<size_t>(c)] = bsr.extract_scalar_component(c, 4);
            }
        }
        coriolis_xy_ = bsr.extract_scalar_component(0, 1);
        coriolis_xz_ = bsr.extract_scalar_component(0, 2);
        coriolis_yz_ = bsr.extract_scalar_component(1, 2);
        coriolis_yx_ = bsr.extract_scalar_component(1, 0);
        coriolis_zx_ = bsr.extract_scalar_component(2, 0);
        coriolis_zy_ = bsr.extract_scalar_component(2, 1);
        has_coriolis_ = (coriolis_xy_.infinity_norm() > 0.0 || coriolis_xz_.infinity_norm() > 0.0 ||
                         coriolis_yz_.infinity_norm() > 0.0);

        block_col_p_.resize(3);
        for (int c = 0; c < 3; ++c) {
            block_col_p_[static_cast<size_t>(c)] = bsr.extract_scalar_component(c, 3);
        }

        // Build scalar pressure Laplacian A_p^{(1/rho)} and scalar pressure convection N_p^{(1)}
        CSR<double> ap_lap = sp.create_zero_matrix();
        np_op_ = sp.create_zero_matrix();
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) {
                ap_lap.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                continue;
            }
            if (pa.any_anchor && pa.is_anchor[si] != 0) {
                ap_lap.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                continue;
            }
            double diag_ap = 0.0;
            double diag_np = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const double vdot = sign * face_mass[sf] / std::max(rho_, 1e-30);
                if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                    const double cond = (mesh.faces.alpha[sf] / std::max(rho_, 1e-30));
                    diag_ap += cond;
                    const size_t opos = static_cast<size_t>(sp.cell_face_csr_pos[sk]);
                    if (!(pa.any_anchor && pa.is_anchor[static_cast<size_t>(other)] != 0)) {
                        ap_lap.val[opos] -= cond;
                    }
                    diag_np += std::max(vdot, 0.0);
                    np_op_.val[opos] += std::min(vdot, 0.0);
                } else if (other < 0) {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                        diag_ap += (mesh.faces.alpha[sf] / std::max(rho_, 1e-30));
                    }
                    diag_np += std::max(vdot, 0.0);
                }
            }
            ap_lap.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag_ap, 1e-24);
            np_op_.val[static_cast<size_t>(sp.diag_pos[si])] = diag_np;
        }
        amg_ap_ = AMG(ap_lap);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int dof = n_ * B;
        z.assign(static_cast<size_t>(dof), 0.0);

        std::vector<double> rp_visc(static_cast<size_t>(n_), 0.0);
        std::vector<double> rp_mass(static_cast<size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0) continue;
            const double vol = std::max(mesh_->volume[si], 1e-30);
            const double zp_i = r[si * B + 3] / std::max(rho_, 1e-30);
            rp_visc[si] = (mu_ / vol) * zp_i;
            rp_mass[si] = zp_i / vol;
        }
        const std::vector<double> rp_conv_only = np_op_.multiply(rp_mass);
        std::vector<double> rp_inert_rhs(static_cast<size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0) continue;
            const double zp_i = r[si * B + 3] / std::max(rho_, 1e-30);
            const double inv_dtau = (dtau_[si] < 1e20) ? (1.0 / std::max(dtau_[si], 1e-30)) : 0.0;
            rp_inert_rhs[si] = rp_conv_only[si] + inv_dtau * zp_i;
        }
        const std::vector<double> dp_inert = amg_ap_.apply_fp32(rp_inert_rhs, 1);
        std::vector<double> dp(static_cast<size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            dp[si] = ((*region_)[si] == 0) ? -(dp_inert[si] + rp_visc[si]) : 0.0;
        }

        std::vector<double> ut;
        if constexpr (B == 5) {
            std::vector<double> rhs_t(static_cast<size_t>(n_), 0.0);
            for (int i = 0; i < n_; ++i) rhs_t[static_cast<size_t>(i)] = r[static_cast<size_t>(i) * B + 4];
            ut = amg_ft_.apply_fp32(rhs_t, 1);
        }

        // Backward Block Gauss-Seidel on [w -> v -> u] after subtracting B^T * dp (+ A^{uT} * ut for 5x5)
        std::vector<double> rhs_x(static_cast<size_t>(n_), 0.0);
        std::vector<double> rhs_y(static_cast<size_t>(n_), 0.0);
        std::vector<double> rhs_z(static_cast<size_t>(n_), 0.0);
        const std::vector<double> gpx = block_col_p_[0].multiply(dp);
        const std::vector<double> gpy = block_col_p_[1].multiply(dp);
        const std::vector<double> gpz = block_col_p_[2].multiply(dp);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            rhs_x[si] = r[si * B + 0] - gpx[si];
            rhs_y[si] = r[si * B + 1] - gpy[si];
            rhs_z[si] = r[si * B + 2] - gpz[si];
        }
        if constexpr (B == 5) {
            const std::vector<double> btx = block_col_t_[0].multiply(ut);
            const std::vector<double> bty = block_col_t_[1].multiply(ut);
            const std::vector<double> btz = block_col_t_[2].multiply(ut);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                rhs_x[si] -= btx[si];
                rhs_y[si] -= bty[si];
                rhs_z[si] -= btz[si];
            }
        }

        std::vector<double> uz = amg_fz_.apply_fp32(rhs_z, 1);
        std::vector<double> rhs_y1 = rhs_y;
        if (has_coriolis_) {
            const std::vector<double> c_yz = coriolis_yz_.multiply(uz);
            for (int i = 0; i < n_; ++i) rhs_y1[static_cast<size_t>(i)] -= c_yz[static_cast<size_t>(i)];
        }
        std::vector<double> uy = amg_fy_.apply_fp32(rhs_y1, 1);
        std::vector<double> rhs_x1 = rhs_x;
        if (has_coriolis_) {
            const std::vector<double> c_xy = coriolis_xy_.multiply(uy);
            const std::vector<double> c_xz = coriolis_xz_.multiply(uz);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                rhs_x1[si] -= (c_xy[si] + c_xz[si]);
            }
        }
        std::vector<double> ux = amg_fx_.apply_fp32(rhs_x1, 1);
        if (has_coriolis_) {
            // Symmetric forward pass for lower-triangular Coriolis coupling (yx, zx, zy)
            const std::vector<double> c_yx = coriolis_yx_.multiply(ux);
            const std::vector<double> c_yz = coriolis_yz_.multiply(uz);
            for (int i = 0; i < n_; ++i) rhs_y1[static_cast<size_t>(i)] = rhs_y[static_cast<size_t>(i)] - c_yx[static_cast<size_t>(i)] - c_yz[static_cast<size_t>(i)];
            uy = amg_fy_.apply_fp32(rhs_y1, 1);
            const std::vector<double> c_zx = coriolis_zx_.multiply(ux);
            const std::vector<double> c_zy = coriolis_zy_.multiply(uy);
            std::vector<double> rhs_z1(static_cast<size_t>(n_), 0.0);
            for (int i = 0; i < n_; ++i) rhs_z1[static_cast<size_t>(i)] = rhs_z[static_cast<size_t>(i)] - c_zx[static_cast<size_t>(i)] - c_zy[static_cast<size_t>(i)];
            uz = amg_fz_.apply_fp32(rhs_z1, 1);
        }

        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            z[si * B + 0] = ux[si];
            z[si * B + 1] = uy[si];
            z[si * B + 2] = uz[si];
            z[si * B + 3] = dp[si];
            if constexpr (B == 5) {
                z[si * B + 4] = ut[si];
            }
        }
    }
};

// Reuses the segregated 2.5A momentum + Rhie-Chow pressure AMG solve as a right
// preconditioner P_SIMPLE^{-1} inside outer Matrix-Free JFNK FGMRES.
class SimpleRightPreconditioner {
    const FvmMeshLayout* mesh_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    double rho_ = 1.0;
    PressureAnchorState pa_{};

    CSR<double> f_mat_;
    CSR<double> grad_p_x_, grad_p_y_, grad_p_z_;
    CSR<double> div_u_x_, div_u_y_, div_u_z_;
    AMG amg_u_;
    AMG amg_p_;
    std::vector<double> a_diag_;

public:
    SimpleRightPreconditioner() = default;

    SimpleRightPreconditioner(
        const BSR<4>& picard_bsr,
        const FvmMeshLayout& mesh,
        const SparsityMap& sp,
        const std::vector<int32_t>& region,
        const PatchMap& pm,
        double rho,
        const PressureAnchorState& pa
    ) : mesh_(&mesh), region_(&region), n_(picard_bsr.n), rho_(rho), pa_(pa) {
        f_mat_ = picard_bsr.extract_scalar_component(0, 0);
        amg_u_ = AMG(f_mat_);
        a_diag_.assign(static_cast<size_t>(n_), 1.0);
        for (int i = 0; i < n_; ++i) {
            const double d = f_mat_.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(i)])];
            a_diag_[static_cast<size_t>(i)] = (std::abs(d) > 1e-24) ? d : 1.0;
        }

        grad_p_x_ = picard_bsr.extract_scalar_component(0, 3);
        grad_p_y_ = picard_bsr.extract_scalar_component(1, 3);
        grad_p_z_ = picard_bsr.extract_scalar_component(2, 3);
        div_u_x_ = picard_bsr.extract_scalar_component(3, 0);
        div_u_y_ = picard_bsr.extract_scalar_component(3, 1);
        div_u_z_ = picard_bsr.extract_scalar_component(3, 2);

        // Scalar pressure correction matrix sum_f (rho * V_f / a_P) * alpha_f (+ BSR stabilization)
        CSR<double> ap_mat = sp.create_zero_matrix();
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa_.any_anchor && pa_.is_anchor[si] != 0)) {
                ap_mat.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                continue;
            }
            const double d_i = mesh.volume[si] / a_diag_[si];
            double diag_sum = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                    const double d_o = mesh.volume[static_cast<size_t>(other)] / a_diag_[static_cast<size_t>(other)];
                    const double beta = mesh.faces.beta[sf];
                    const double d_f = (pn == i) ? ((1.0 - beta) * d_i + beta * d_o) : ((1.0 - beta) * d_o + beta * d_i);
                    const double coeff = rho_ * d_f * mesh.faces.alpha[sf];
                    diag_sum += coeff;
                    if (!(pa_.any_anchor && pa_.is_anchor[static_cast<size_t>(other)] != 0)) {
                        ap_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] -= coeff;
                    }
                } else if (other < 0) {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                        diag_sum += rho_ * d_i * mesh.faces.alpha[sf];
                    }
                }
            }
            ap_mat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag_sum, 1e-24);
        }
        amg_p_ = AMG(ap_mat);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        z.assign(static_cast<size_t>(n_) * 4, 0.0);
        std::vector<double> rx(static_cast<size_t>(n_)), ry(static_cast<size_t>(n_)), rz(static_cast<size_t>(n_));
        std::vector<double> rp(static_cast<size_t>(n_));
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            rx[si] = r[si * 4 + 0];
            ry[si] = r[si * 4 + 1];
            rz[si] = r[si * 4 + 2];
            rp[si] = r[si * 4 + 3];
        }
        // Step 1: Momentum predictor u* = F^{-1} r_u
        std::vector<double> ux = amg_u_.apply_fp32(rx, 1);
        std::vector<double> uy = amg_u_.apply_fp32(ry, 1);
        std::vector<double> uz = amg_u_.apply_fp32(rz, 1);

        // Step 2: Pressure correction A_p * dp = A^{pu} * u* - r_p
        const std::vector<double> dx = div_u_x_.multiply(ux);
        const std::vector<double> dy = div_u_y_.multiply(uy);
        const std::vector<double> dz = div_u_z_.multiply(uz);
        std::vector<double> p_rhs(static_cast<size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0 || (pa_.any_anchor && pa_.is_anchor[si] != 0)) {
                p_rhs[si] = 0.0;
            } else {
                p_rhs[si] = (dx[si] + dy[si] + dz[si]) - rp[si];
            }
        }
        const std::vector<double> dp = amg_p_.apply_fp32(p_rhs, 1);

        // Step 3: Explicit velocity correction u = u* - D^{-1} A^{up} dp
        const std::vector<double> gpx = grad_p_x_.multiply(dp);
        const std::vector<double> gpy = grad_p_y_.multiply(dp);
        const std::vector<double> gpz = grad_p_z_.multiply(dp);
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0) continue;
            const double inv_a = 1.0 / a_diag_[si];
            z[si * 4 + 0] = ux[si] - inv_a * gpx[si];
            z[si * 4 + 1] = uy[si] - inv_a * gpy[si];
            z[si * 4 + 2] = uz[si] - inv_a * gpz[si];
            z[si * 4 + 3] = dp[si];
        }
    }
};

} // namespace cfd_solver::linear
