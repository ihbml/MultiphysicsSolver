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
// Stage 2: Exact BSR defect update + damped symmetric forward+backward Block-GS smoothing.
template <int B>
class TwoStageCPR {
    struct Workspace {
        AMGWorkspace amg_p;
        std::vector<double> rp;
        std::vector<double> dp;
        std::vector<double> zp;
        std::vector<double> azp;
        std::vector<double> r_corr;
        std::vector<double> z_loc;

        void ensure_size(int n, int dof) {
            const size_t sn = static_cast<size_t>(n);
            const size_t sd = static_cast<size_t>(dof);
            if (rp.size() != sn) rp.resize(sn);
            if (dp.size() != sn) dp.resize(sn);
            if (zp.size() != sd) zp.resize(sd);
            if (azp.size() != sd) azp.resize(sd);
            if (r_corr.size() != sd) r_corr.resize(sd);
            if (z_loc.size() != sd) z_loc.resize(sd);
        }
    };

    const BSR<B>* bsr_ = nullptr;
    const std::vector<int32_t>* region_ = nullptr;
    int n_ = 0;
    std::vector<double> wu_, wv_, ww_;
    AMG amg_p_;
    BlockGaussSeidelSmoother<B> bgs_;
    mutable Workspace wk_;

public:
    TwoStageCPR() = default;

    TwoStageCPR(const BSR<B>& bsr, const std::vector<int32_t>& region)
        : bsr_(&bsr), region_(&region), n_(bsr.n), bgs_(bsr) {
        const CSR<double> app = bsr.extract_quasi_impes_pressure_csr(wu_, wv_, ww_);
        amg_p_ = AMG(app);
        wk_.ensure_size(n_, n_ * B);
        amg_p_.prepare_workspace(wk_.amg_p);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int dof = n_ * B;
        const size_t sdof = static_cast<size_t>(dof);
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_, dof);

        std::atomic<bool> failed_r{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_r.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    wk_.rp[si] = 0.0;
                } else {
                    const size_t base = si * static_cast<size_t>(B);
                    wk_.rp[si] = r[base + 3] + wu_[si] * r[base + 0] + wv_[si] * r[base + 1] + ww_[si] * r[base + 2];
                }
            } catch (...) {
                failed_r.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_r.load()) {
            throw std::runtime_error("TwoStageCPR::apply restriction failed in OpenMP region");
        }

        amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.amg_p, 1);

        std::atomic<bool> failed_p{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_p.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                for (int c = 0; c < B; ++c) wk_.zp[base + static_cast<size_t>(c)] = 0.0;
                if ((*region_)[si] == 0) {
                    wk_.zp[base + 3] = wk_.dp[si];
                }
            } catch (...) {
                failed_p.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_p.load()) {
            throw std::runtime_error("TwoStageCPR::apply prolongation failed in OpenMP region");
        }

        bsr_->multiply_into(wk_.zp, wk_.azp);

        std::atomic<bool> failed_c{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_c.load(std::memory_order_relaxed)) continue;
            try {
                const size_t base = static_cast<size_t>(i) * static_cast<size_t>(B);
                for (int c = 0; c < B; ++c) {
                    const size_t idx = base + static_cast<size_t>(c);
                    wk_.r_corr[idx] = r[idx] - wk_.azp[idx];
                }
            } catch (...) {
                failed_c.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_c.load()) {
            throw std::runtime_error("TwoStageCPR::apply defect update failed in OpenMP region");
        }

        bgs_.apply_sweeps(*bsr_, wk_.r_corr, wk_.z_loc, 1, 0.9);

        std::atomic<bool> failed_u{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_u.load(std::memory_order_relaxed)) continue;
            try {
                const size_t base = static_cast<size_t>(i) * static_cast<size_t>(B);
                for (int c = 0; c < B; ++c) {
                    const size_t idx = base + static_cast<size_t>(c);
                    z[idx] = wk_.zp[idx] + wk_.z_loc[idx];
                }
            } catch (...) {
                failed_u.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_u.load()) {
            throw std::runtime_error("TwoStageCPR::apply combine failed in OpenMP region");
        }
    }
};

// El Ouafa et al. (2023) Block-Triangular Pressure Convection-Diffusion (PCD)
// Schur Preconditioner (Snippet 22) with Backward Block Gauss-Seidel momentum solves.
template <int B>
class BlockTriangularPCD {
    struct Workspace {
        AMGWorkspace amg_ap, amg_fx, amg_fy, amg_fz, amg_ft;
        std::vector<double> rp_visc, rp_mass, rp_conv_only, rp_inert_rhs, dp_inert, dp;
        std::vector<double> rhs_t, ut, btx, bty, btz;
        std::vector<double> rhs_x, rhs_y, rhs_z;
        std::vector<double> gpx, gpy, gpz;
        std::vector<double> ux, uy, uz;
        std::vector<double> rhs_y1, rhs_x1, rhs_z1;
        std::vector<double> c_yz, c_xy, c_xz, c_yx, c_zx, c_zy;

        void ensure_size(int n, bool has_coriolis) {
            const size_t sn = static_cast<size_t>(n);
            auto fit = [sn](std::vector<double>& v) {
                if (v.size() != sn) v.resize(sn);
            };
            fit(rp_visc); fit(rp_mass); fit(rp_conv_only); fit(rp_inert_rhs); fit(dp_inert); fit(dp);
            if constexpr (B == 5) {
                fit(rhs_t); fit(ut); fit(btx); fit(bty); fit(btz);
            }
            fit(rhs_x); fit(rhs_y); fit(rhs_z);
            fit(gpx); fit(gpy); fit(gpz);
            fit(ux); fit(uy); fit(uz);
            if (has_coriolis) {
                fit(rhs_y1); fit(rhs_x1); fit(rhs_z1);
                fit(c_yz); fit(c_xy); fit(c_xz); fit(c_yx); fit(c_zx); fit(c_zy);
            }
        }
    };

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
    mutable Workspace wk_;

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

        wk_.ensure_size(n_, has_coriolis_);
        amg_ap_.prepare_workspace(wk_.amg_ap);
        amg_fx_.prepare_workspace(wk_.amg_fx);
        amg_fy_.prepare_workspace(wk_.amg_fy);
        amg_fz_.prepare_workspace(wk_.amg_fz);
        if constexpr (B == 5) {
            amg_ft_.prepare_workspace(wk_.amg_ft);
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const size_t sdof = static_cast<size_t>(n_) * static_cast<size_t>(B);
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_, has_coriolis_);
        const double inv_rho = 1.0 / std::max(rho_, 1e-30);

        std::atomic<bool> failed_1{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_1.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    wk_.rp_visc[si] = 0.0;
                    wk_.rp_mass[si] = 0.0;
                } else {
                    const double vol = std::max(mesh_->volume[si], 1e-30);
                    const double zp_i = r[si * static_cast<size_t>(B) + 3] * inv_rho;
                    wk_.rp_visc[si] = (mu_ / vol) * zp_i;
                    wk_.rp_mass[si] = zp_i / vol;
                }
            } catch (...) {
                failed_1.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_1.load()) {
            throw std::runtime_error("BlockTriangularPCD::apply pressure prep failed in OpenMP region");
        }

        np_op_.multiply_into(wk_.rp_mass, wk_.rp_conv_only);

        std::atomic<bool> failed_2{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_2.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    wk_.rp_inert_rhs[si] = 0.0;
                } else {
                    const double zp_i = r[si * static_cast<size_t>(B) + 3] * inv_rho;
                    const double inv_dtau = (dtau_[si] < 1e20) ? (1.0 / std::max(dtau_[si], 1e-30)) : 0.0;
                    wk_.rp_inert_rhs[si] = wk_.rp_conv_only[si] + inv_dtau * zp_i;
                }
            } catch (...) {
                failed_2.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_2.load()) {
            throw std::runtime_error("BlockTriangularPCD::apply pressure rhs failed in OpenMP region");
        }

        amg_ap_.apply_fp32_into(wk_.rp_inert_rhs, wk_.dp_inert, wk_.amg_ap, 1);

        std::atomic<bool> failed_3{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_3.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                wk_.dp[si] = ((*region_)[si] == 0) ? -(wk_.dp_inert[si] + wk_.rp_visc[si]) : 0.0;
                if constexpr (B == 5) {
                    wk_.rhs_t[si] = r[si * static_cast<size_t>(B) + 4];
                }
            } catch (...) {
                failed_3.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_3.load()) {
            throw std::runtime_error("BlockTriangularPCD::apply pressure update failed in OpenMP region");
        }

        if constexpr (B == 5) {
            amg_ft_.apply_fp32_into(wk_.rhs_t, wk_.ut, wk_.amg_ft, 1);
        }

        // Backward Block Gauss-Seidel on [w -> v -> u] after subtracting B^T * dp (+ A^{uT} * ut for 5x5)
        block_col_p_[0].multiply_into(wk_.dp, wk_.gpx);
        block_col_p_[1].multiply_into(wk_.dp, wk_.gpy);
        block_col_p_[2].multiply_into(wk_.dp, wk_.gpz);
        if constexpr (B == 5) {
            block_col_t_[0].multiply_into(wk_.ut, wk_.btx);
            block_col_t_[1].multiply_into(wk_.ut, wk_.bty);
            block_col_t_[2].multiply_into(wk_.ut, wk_.btz);
        }

        std::atomic<bool> failed_4{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_4.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                double rx = r[base + 0] - wk_.gpx[si];
                double ry = r[base + 1] - wk_.gpy[si];
                double rz = r[base + 2] - wk_.gpz[si];
                if constexpr (B == 5) {
                    rx -= wk_.btx[si];
                    ry -= wk_.bty[si];
                    rz -= wk_.btz[si];
                }
                wk_.rhs_x[si] = rx;
                wk_.rhs_y[si] = ry;
                wk_.rhs_z[si] = rz;
            } catch (...) {
                failed_4.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_4.load()) {
            throw std::runtime_error("BlockTriangularPCD::apply momentum rhs failed in OpenMP region");
        }

        amg_fz_.apply_fp32_into(wk_.rhs_z, wk_.uz, wk_.amg_fz, 1);
        if (has_coriolis_) {
            coriolis_yz_.multiply_into(wk_.uz, wk_.c_yz);
            std::atomic<bool> failed_cy{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_cy.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_y1[si] = wk_.rhs_y[si] - wk_.c_yz[si];
                } catch (...) {
                    failed_cy.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_cy.load()) throw std::runtime_error("BlockTriangularPCD::apply coriolis yz failed");
            amg_fy_.apply_fp32_into(wk_.rhs_y1, wk_.uy, wk_.amg_fy, 1);

            coriolis_xy_.multiply_into(wk_.uy, wk_.c_xy);
            coriolis_xz_.multiply_into(wk_.uz, wk_.c_xz);
            std::atomic<bool> failed_cx{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_cx.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_x1[si] = wk_.rhs_x[si] - (wk_.c_xy[si] + wk_.c_xz[si]);
                } catch (...) {
                    failed_cx.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_cx.load()) throw std::runtime_error("BlockTriangularPCD::apply coriolis x failed");
            amg_fx_.apply_fp32_into(wk_.rhs_x1, wk_.ux, wk_.amg_fx, 1);

            // Symmetric forward pass for lower-triangular Coriolis coupling (yx, zx, zy)
            coriolis_yx_.multiply_into(wk_.ux, wk_.c_yx);
            coriolis_yz_.multiply_into(wk_.uz, wk_.c_yz);
            std::atomic<bool> failed_cy2{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_cy2.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_y1[si] = wk_.rhs_y[si] - wk_.c_yx[si] - wk_.c_yz[si];
                } catch (...) {
                    failed_cy2.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_cy2.load()) throw std::runtime_error("BlockTriangularPCD::apply coriolis fwd y failed");
            amg_fy_.apply_fp32_into(wk_.rhs_y1, wk_.uy, wk_.amg_fy, 1);

            coriolis_zx_.multiply_into(wk_.ux, wk_.c_zx);
            coriolis_zy_.multiply_into(wk_.uy, wk_.c_zy);
            std::atomic<bool> failed_cz2{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_cz2.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_z1[si] = wk_.rhs_z[si] - wk_.c_zx[si] - wk_.c_zy[si];
                } catch (...) {
                    failed_cz2.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_cz2.load()) throw std::runtime_error("BlockTriangularPCD::apply coriolis fwd z failed");
            amg_fz_.apply_fp32_into(wk_.rhs_z1, wk_.uz, wk_.amg_fz, 1);
        } else {
            amg_fy_.apply_fp32_into(wk_.rhs_y, wk_.uy, wk_.amg_fy, 1);
            amg_fx_.apply_fp32_into(wk_.rhs_x, wk_.ux, wk_.amg_fx, 1);
        }

        std::atomic<bool> failed_out{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_out.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const size_t base = si * static_cast<size_t>(B);
                z[base + 0] = wk_.ux[si];
                z[base + 1] = wk_.uy[si];
                z[base + 2] = wk_.uz[si];
                z[base + 3] = wk_.dp[si];
                if constexpr (B == 5) {
                    z[base + 4] = wk_.ut[si];
                }
            } catch (...) {
                failed_out.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_out.load()) {
            throw std::runtime_error("BlockTriangularPCD::apply scatter failed in OpenMP region");
        }
    }
};

// Reuses the segregated 2.5A momentum + Rhie-Chow pressure AMG solve as a right
// preconditioner P_SIMPLE^{-1} inside outer Matrix-Free JFNK FGMRES.
class SimpleRightPreconditioner {
    struct Workspace {
        AMGWorkspace amg_u, amg_p;
        std::vector<double> rx, ry, rz, rp;
        std::vector<double> ux, uy, uz;
        std::vector<double> dx, dy, dz;
        std::vector<double> p_rhs, dp;
        std::vector<double> gpx, gpy, gpz;

        void ensure_size(int n) {
            const size_t sn = static_cast<size_t>(n);
            auto fit = [sn](std::vector<double>& v) {
                if (v.size() != sn) v.resize(sn);
            };
            fit(rx); fit(ry); fit(rz); fit(rp);
            fit(ux); fit(uy); fit(uz);
            fit(dx); fit(dy); fit(dz);
            fit(p_rhs); fit(dp);
            fit(gpx); fit(gpy); fit(gpz);
        }
    };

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
    mutable Workspace wk_;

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

        wk_.ensure_size(n_);
        amg_u_.prepare_workspace(wk_.amg_u);
        amg_p_.prepare_workspace(wk_.amg_p);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const size_t sdof = static_cast<size_t>(n_) * 4;
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_);

        std::atomic<bool> failed_1{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_1.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                wk_.rx[si] = r[si * 4 + 0];
                wk_.ry[si] = r[si * 4 + 1];
                wk_.rz[si] = r[si * 4 + 2];
                wk_.rp[si] = r[si * 4 + 3];
            } catch (...) {
                failed_1.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_1.load()) {
            throw std::runtime_error("SimpleRightPreconditioner::apply unpack failed in OpenMP region");
        }

        // Step 1: Momentum predictor u* = F^{-1} r_u
        amg_u_.apply_fp32_into(wk_.rx, wk_.ux, wk_.amg_u, 1);
        amg_u_.apply_fp32_into(wk_.ry, wk_.uy, wk_.amg_u, 1);
        amg_u_.apply_fp32_into(wk_.rz, wk_.uz, wk_.amg_u, 1);

        // Step 2: Pressure correction A_p * dp = A^{pu} * u* - r_p
        div_u_x_.multiply_into(wk_.ux, wk_.dx);
        div_u_y_.multiply_into(wk_.uy, wk_.dy);
        div_u_z_.multiply_into(wk_.uz, wk_.dz);

        std::atomic<bool> failed_2{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_2.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0 || (pa_.any_anchor && pa_.is_anchor[si] != 0)) {
                    wk_.p_rhs[si] = 0.0;
                } else {
                    wk_.p_rhs[si] = (wk_.dx[si] + wk_.dy[si] + wk_.dz[si]) - wk_.rp[si];
                }
            } catch (...) {
                failed_2.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_2.load()) {
            throw std::runtime_error("SimpleRightPreconditioner::apply p_rhs failed in OpenMP region");
        }

        amg_p_.apply_fp32_into(wk_.p_rhs, wk_.dp, wk_.amg_p, 1);

        // Step 3: Explicit velocity correction u = u* - D^{-1} A^{up} dp
        grad_p_x_.multiply_into(wk_.dp, wk_.gpx);
        grad_p_y_.multiply_into(wk_.dp, wk_.gpy);
        grad_p_z_.multiply_into(wk_.dp, wk_.gpz);

        std::atomic<bool> failed_3{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed_3.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    z[si * 4 + 0] = 0.0;
                    z[si * 4 + 1] = 0.0;
                    z[si * 4 + 2] = 0.0;
                    z[si * 4 + 3] = 0.0;
                } else {
                    const double inv_a = 1.0 / a_diag_[si];
                    z[si * 4 + 0] = wk_.ux[si] - inv_a * wk_.gpx[si];
                    z[si * 4 + 1] = wk_.uy[si] - inv_a * wk_.gpy[si];
                    z[si * 4 + 2] = wk_.uz[si] - inv_a * wk_.gpz[si];
                    z[si * 4 + 3] = wk_.dp[si];
                }
            } catch (...) {
                failed_3.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_3.load()) {
            throw std::runtime_error("SimpleRightPreconditioner::apply scatter failed in OpenMP region");
        }
    }
};

} // namespace cfd_solver::linear
