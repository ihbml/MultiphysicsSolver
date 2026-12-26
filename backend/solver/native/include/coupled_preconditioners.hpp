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
        DiffFormAMG::Workspace diff_amg_p;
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
            if (dp.size() != sn) dp.resize(sd == 0 ? 0 : sn);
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
    DiffFormAMG diff_amg_p_;
    BlockGaussSeidelSmoother<B> bgs_;
    LineSmoother<B> line_sm_;
    BlockILU0Smoother<B> bilu0_;
    bool use_aniso_diff_amg_ = false;
    bool use_line_smoother_ = false;
    bool use_bilu0_smoother_ = false;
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

    // High-AR Two-Stage CPR (Anisotropic1Opus56High + Anisotropic2Fable52Max):
    // Stage 1: Difference-form FP32-AMG on symmetric M-matrix g_s_face (Napov-Notay + FCG(2)).
    // Stage 2: Zero-fill Block-ILU(0) (small/medium meshes) or contiguous LineSmoother<B>.
    TwoStageCPR(
        const BSR<B>& bsr,
        const std::vector<int32_t>& region,
        const FvmMeshLayout& mesh,
        const PatchMap& pm,
        const PressureAnchorState& pa,
        double rho,
        const std::vector<double>& g_s_face,
        const AnisotropicLines& lines,
        bool prefer_bilu0
    ) : bsr_(&bsr), region_(&region), n_(bsr.n), use_aniso_diff_amg_(true) {
        std::vector<int> ptr(static_cast<size_t>(n_) + 1, 0);
        std::vector<int> col;
        std::vector<double> g_off;
        std::vector<double> s_diag(static_cast<size_t>(n_), 0.0);
        col.reserve(bsr.col.size());
        g_off.reserve(bsr.col.size());

        double sum_diag = 0.0;
        int cnt_diag = 0;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            ptr[si] = static_cast<int>(col.size());
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                continue;
            }
            double d_tot = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf];
                const int64_t nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const double gs = rho * std::max(g_s_face[sf], 0.0);
                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    if (region[so] != 0 || (pa.any_anchor && pa.is_anchor[so] != 0)) {
                        if (pa.any_anchor && pa.is_anchor[so] != 0 && gs > 0.0) {
                            s_diag[si] += gs;
                            d_tot += gs;
                        }
                        continue;
                    }
                    if (gs > 0.0) {
                        col.push_back(static_cast<int>(other));
                        g_off.push_back(gs);
                        d_tot += gs;
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE && gs > 0.0) {
                        s_diag[si] += gs;
                        d_tot += gs;
                    }
                }
            }
            sum_diag += d_tot;
            ++cnt_diag;
        }
        ptr[static_cast<size_t>(n_)] = static_cast<int>(col.size());
        const double pin_s = (cnt_diag > 0 && sum_diag > 0.0) ? (sum_diag / cnt_diag) : 1.0;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                s_diag[si] = pin_s;
            } else if (s_diag[si] == 0.0 && ptr[si] == ptr[si + 1]) {
                s_diag[si] = pin_s;
            }
        }
        diff_amg_p_ = DiffFormAMG(n_, std::move(ptr), std::move(col), std::move(g_off), std::move(s_diag));
        if (prefer_bilu0) {
            bilu0_ = BlockILU0Smoother<B>(bsr);
            use_bilu0_smoother_ = true;
        } else if (lines.max_line_len >= 2) {
            line_sm_ = LineSmoother<B>(bsr, lines);
            use_line_smoother_ = true;
        } else {
            bgs_ = BlockGaussSeidelSmoother<B>(bsr);
        }
        wk_.ensure_size(n_, n_ * B);
        diff_amg_p_.prepare_workspace(wk_.diff_amg_p);
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        const int dof = n_ * B;
        const size_t sdof = static_cast<size_t>(dof);
        if (z.size() != sdof) z.resize(sdof);
        wk_.ensure_size(n_, dof);

        if (use_aniso_diff_amg_ && use_line_smoother_) {
            // Split-sweep CPR with contiguous LineSmoother + DiffFormAMG (Anisotropic1Opus56High#L825)
            std::fill(z.begin(), z.end(), 0.0);
            line_sm_.sweep(*bsr_, r, z, true, 1.0);
            std::atomic<bool> failed_lr{false};
            #pragma omp parallel for schedule(static) if (n_ > 4096)
            for (int i = 0; i < n_; ++i) {
                if (failed_lr.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0) {
                        wk_.rp[si] = 0.0;
                        continue;
                    }
                    double s = r[si * static_cast<size_t>(B) + 3];
                    for (int p = bsr_->row[si]; p < bsr_->row[si + 1]; ++p) {
                        const BlockMat<B>& blk = bsr_->val[static_cast<size_t>(p)];
                        const double* xj = &z[static_cast<size_t>(bsr_->col[static_cast<size_t>(p)]) * static_cast<size_t>(B)];
                        for (int c = 0; c < B; ++c) s -= blk.m[3][c] * xj[c];
                    }
                    wk_.rp[si] = s;
                } catch (...) {
                    failed_lr.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_lr.load()) throw std::runtime_error("TwoStageCPR::apply line restrict failed");
            diff_amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.diff_amg_p);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] == 0) z[si * static_cast<size_t>(B) + 3] += wk_.dp[si];
            }
            line_sm_.sweep(*bsr_, r, z, false, 1.0);
            return;
        }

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
                    wk_.rp[si] = use_aniso_diff_amg_
                        ? r[base + 3]
                        : (r[base + 3] + wu_[si] * r[base + 0] + wv_[si] * r[base + 1] + ww_[si] * r[base + 2]);
                }
            } catch (...) {
                failed_r.store(true, std::memory_order_relaxed);
            }
        }
        if (failed_r.load()) {
            throw std::runtime_error("TwoStageCPR::apply restriction failed in OpenMP region");
        }

        if (use_aniso_diff_amg_) {
            diff_amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.diff_amg_p);
        } else {
            amg_p_.apply_fp32_into(wk_.rp, wk_.dp, wk_.amg_p, 1);
        }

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

        if (use_bilu0_smoother_) {
            bilu0_.apply(wk_.r_corr, wk_.z_loc);
        } else {
            bgs_.apply_sweeps(*bsr_, wk_.r_corr, wk_.z_loc, 1, 0.9);
        }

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
        std::vector<double> rhs_t, ut, btx, bty, btz, atp_dp;
        std::vector<double> rhs_x, rhs_y, rhs_z;
        std::vector<double> gpx, gpy, gpz;
        std::vector<double> ux, uy, uz;
        std::vector<double> rhs_y1, rhs_x1, rhs_z1;
        std::vector<double> c_yz, c_xy, c_xz, c_yx, c_zx, c_zy;
        // buoyantLSC workspace
        AMGWorkspace amg_sk;
        std::vector<double> lsc_r, lsc_z, lsc_vx, lsc_vy, lsc_vz;
        std::vector<double> lsc_qx, lsc_qy, lsc_qz, lsc_fx, lsc_fy, lsc_fz;
        std::vector<double> lsc_ct, lsc_tmp, lsc_t, lsc_bt, lsc_jpp, lsc_dx, lsc_dy, lsc_dz, lsc_s;
        std::vector<double> ctu_x, ctu_y, ctu_z;

        void ensure_size(int n, bool has_coriolis, bool use_lsc) {
            const size_t sn = static_cast<size_t>(n);
            auto fit = [sn](std::vector<double>& v) {
                if (v.size() != sn) v.resize(sn);
            };
            fit(rp_visc); fit(rp_mass); fit(rp_conv_only); fit(rp_inert_rhs); fit(dp_inert); fit(dp);
            if constexpr (B == 5) {
                fit(rhs_t); fit(ut); fit(btx); fit(bty); fit(btz); fit(atp_dp);
            }
            fit(rhs_x); fit(rhs_y); fit(rhs_z);
            fit(gpx); fit(gpy); fit(gpz);
            fit(ux); fit(uy); fit(uz);
            if (has_coriolis || use_lsc) {
                fit(rhs_y1); fit(rhs_x1); fit(rhs_z1);
                fit(c_yz); fit(c_xy); fit(c_xz); fit(c_yx); fit(c_zx); fit(c_zy);
            }
            if (use_lsc) {
                fit(lsc_r); fit(lsc_z); fit(lsc_vx); fit(lsc_vy); fit(lsc_vz);
                fit(lsc_qx); fit(lsc_qy); fit(lsc_qz); fit(lsc_fx); fit(lsc_fy); fit(lsc_fz);
                fit(lsc_ct); fit(lsc_tmp); fit(lsc_t); fit(lsc_bt); fit(lsc_jpp);
                fit(lsc_dx); fit(lsc_dy); fit(lsc_dz); fit(lsc_s);
                fit(ctu_x); fit(ctu_y); fit(ctu_z);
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
    PressureAnchorState pa_{};
    bool has_energy_ = (B == 5);
    bool use_buoyant_lsc_ = false;
    Vec3 gravity_{};
    std::vector<double> k_iso_, k_sg_;

    AMG amg_ap_;
    AMG amg_sk_;
    AMG amg_fx_, amg_fy_, amg_fz_, amg_ft_;
    CSR<double> np_op_;
    std::vector<CSR<double>> block_col_p_; // A^{up} columns (r = 0..2, c = 3)
    std::vector<CSR<double>> block_col_t_; // A^{uT} columns (r = 0..2, c = 4) when B == 5
    std::vector<CSR<double>> block_row_d_; // A^{pu} rows (r = 3, c = 0..2) for buoyantLSC
    std::vector<CSR<double>> block_row_ct_; // A^{Tu} rows (r = 4, c = 0..2) for buoyantLSC
    CSR<double> f_diag_x_, f_diag_y_, f_diag_z_, j_pp_, a_tp_;
    CSR<double> coriolis_xy_, coriolis_xz_, coriolis_yz_;
    CSR<double> coriolis_yx_, coriolis_zx_, coriolis_zy_;
    bool has_coriolis_ = false;
    mutable Workspace wk_;

    void apply_buoyant_mobility_vec(
        const std::vector<double>& gx,
        const std::vector<double>& gy,
        const std::vector<double>& gz,
        std::vector<double>& vx,
        std::vector<double>& vy,
        std::vector<double>& vz
    ) const {
        const Vec3 g = gravity_;
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_ > 4096)
        for (int i = 0; i < n_; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                if ((*region_)[si] != 0) {
                    vx[si] = 0.0; vy[si] = 0.0; vz[si] = 0.0;
                    continue;
                }
                const double s = k_iso_[si] / std::max(mesh_->volume[si], 1e-30);
                const double gd = g.x * gx[si] + g.y * gy[si] + g.z * gz[si];
                const double c = k_sg_[si] * gd;
                vx[si] = s * (gx[si] + g.x * c);
                vy[si] = s * (gy[si] + g.y * c);
                vz[si] = s * (gz[si] + g.z * c);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) throw std::runtime_error("BlockTriangularPCD mobility failed");
    }

    void project_fluid_vol_mean(std::vector<double>& v) const noexcept {
        if (!pa_.any_anchor) return;
        double sum_wv = 0.0, sum_w = 0.0;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) continue;
            const double w = std::max(mesh_->volume[si], 1e-30);
            sum_wv += w * v[si];
            sum_w += w;
        }
        if (sum_w <= 0.0) return;
        const double mean = sum_wv / sum_w;
        for (int i = 0; i < n_; ++i) {
            const size_t si = static_cast<size_t>(i);
            if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) {
                v[si] = 0.0;
            } else {
                v[si] -= mean;
            }
        }
    }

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
        const PressureAnchorState& pa,
        const std::vector<Vec3>* grad_t = nullptr,
        double beta_thermal = 0.0,
        double cp = 0.0,
        Vec3 gravity = Vec3{}
    ) : bsr_(&bsr), mesh_(&mesh), region_(&region), n_(bsr.n), rho_(rho), mu_(mu),
        dtau_(dtau_cell), pa_(pa), gravity_(gravity) {
        f_diag_x_ = bsr.extract_scalar_component(0, 0);
        f_diag_y_ = bsr.extract_scalar_component(1, 1);
        f_diag_z_ = bsr.extract_scalar_component(2, 2);
        amg_fx_ = AMG(f_diag_x_);
        amg_fy_ = AMG(f_diag_y_);
        amg_fz_ = AMG(f_diag_z_);
        if constexpr (B == 5) {
            amg_ft_ = AMG(bsr.extract_scalar_component(4, 4));
            block_col_t_.resize(3);
            for (int c = 0; c < 3; ++c) {
                block_col_t_[static_cast<size_t>(c)] = bsr.extract_scalar_component(c, 4);
            }
            a_tp_ = bsr.extract_scalar_component(4, 3);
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

        if constexpr (B == 5) {
            if (std::abs(beta_thermal) > 0.0 && grad_t != nullptr &&
                static_cast<int>(grad_t->size()) == n_ && cp > 0.0) {
                use_buoyant_lsc_ = true;
            }
        }

        if (use_buoyant_lsc_) {
            block_row_d_.resize(3);
            block_row_ct_.resize(3);
            for (int c = 0; c < 3; ++c) {
                block_row_d_[static_cast<size_t>(c)] = bsr.extract_scalar_component(3, c);
                block_row_ct_[static_cast<size_t>(c)] = bsr.extract_scalar_component(4, c);
            }
            j_pp_ = bsr.extract_scalar_component(3, 3);

            // Anisotropic buoyancy mobility K_i = (V/au) * (I - r/((1+r)*|g|^2) * g (x) g)
            // and symmetric SPD M-matrix S_K = rho * div(K grad) (Boussinesq2Opus56High).
            const double g2 = dot(gravity_, gravity_);
            k_iso_.assign(static_cast<size_t>(n_), 0.0);
            k_sg_.assign(static_cast<size_t>(n_), 0.0);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0) continue;
                const auto& dblk = bsr.val[static_cast<size_t>(bsr.diag_pos[si])];
                const double vol = std::max(mesh.volume[si], 1e-30);
                const double au = std::max((std::abs(dblk.m[0][0]) + std::abs(dblk.m[1][1]) + std::abs(dblk.m[2][2])) / 3.0, 1e-30);
                const double aT = std::max(std::abs(dblk.m[4][4]), 1e-30);
                const double gT = dot(gravity_, (*grad_t)[si]);
                const double sigma = (rho_ * beta_thermal * vol) * (rho_ * cp * vol) / (au * aT);
                const double r_stab = std::max(0.0, -sigma * gT);
                k_iso_[si] = vol / au;
                k_sg_[si] = (g2 > 0.0) ? (-r_stab / ((1.0 + r_stab) * g2)) : 0.0;
            }

            CSR<double> sk_mat = sp.create_zero_matrix();
            double sum_fluid_sk = 0.0;
            int cnt_fluid_sk = 0;
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                    sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = 1.0;
                    continue;
                }
                double diag_sk = 0.0;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const int64_t other = (pn == i) ? nb : pn;
                    const Vec3 s_f = mesh.farea(f);
                    const double sg = dot(s_f, gravity_);
                    const double s2 = dot(s_f, s_f);
                    const double alpha_over_s2 = mesh.faces.alpha[sf] / std::max(s2, 1e-30);
                    auto nKn = [&](size_t ci) -> double {
                        return k_iso_[ci] * (s2 + k_sg_[ci] * sg * sg);
                    };
                    if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                        const size_t so = static_cast<size_t>(other);
                        const double beta_pn = mesh.faces.beta[sf];
                        const double w_self = (pn == i) ? (1.0 - beta_pn) : beta_pn;
                        const double w_other = 1.0 - w_self;
                        const double cond = rho_ * (w_self * nKn(si) + w_other * nKn(so)) * alpha_over_s2;
                        diag_sk += cond;
                        sk_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] -= cond;
                    } else if (other < 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                            diag_sk += rho_ * nKn(si) * alpha_over_s2;
                        }
                    }
                }
                const double d_final = std::max(diag_sk, 1e-24);
                sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = d_final;
                sum_fluid_sk += d_final;
                ++cnt_fluid_sk;
            }
            // Pin solid/anchor rows to the mean fluid diagonal so FP32-AMG keeps full mantissa precision.
            const double pin_diag = (cnt_fluid_sk > 0) ? (sum_fluid_sk / cnt_fluid_sk) : 1.0;
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                    sk_mat.val[static_cast<size_t>(sp.diag_pos[si])] = pin_diag;
                }
            }
            // Zero anchor columns cleanly so S_K stays strictly symmetric SPD with zero coupling to pinned rows
            if (pa.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0 || pa.is_anchor[si] != 0) continue;
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t other = (mesh.faces.owner[sf] == i) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                        if (other >= 0 && pa.is_anchor[static_cast<size_t>(other)] != 0) {
                            sk_mat.val[static_cast<size_t>(sp.cell_face_csr_pos[static_cast<size_t>(k)])] = 0.0;
                        }
                    }
                }
            }
            amg_sk_ = AMG(sk_mat);
        } else {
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

        wk_.ensure_size(n_, has_coriolis_, use_buoyant_lsc_);
        if (use_buoyant_lsc_) {
            amg_sk_.prepare_workspace(wk_.amg_sk);
        } else {
            amg_ap_.prepare_workspace(wk_.amg_ap);
        }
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
        wk_.ensure_size(n_, has_coriolis_, use_buoyant_lsc_);

        if (use_buoyant_lsc_) {
            // Stage 1: buoyantLSC Schur complement S^-1 = S_K^-1 [ J_pp - D K Fhat K G ] S_K^-1
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                wk_.lsc_r[si] = skip ? 0.0 : r[si * static_cast<size_t>(B) + 3];
            }
            amg_sk_.apply_fp32_into(wk_.lsc_r, wk_.lsc_z, wk_.amg_sk, 2);
            if (pa_.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) wk_.lsc_z[si] = 0.0;
                }
            }

            block_col_p_[0].multiply_into(wk_.lsc_z, wk_.gpx);
            block_col_p_[1].multiply_into(wk_.lsc_z, wk_.gpy);
            block_col_p_[2].multiply_into(wk_.lsc_z, wk_.gpz);
            apply_buoyant_mobility_vec(wk_.gpx, wk_.gpy, wk_.gpz, wk_.lsc_vx, wk_.lsc_vy, wk_.lsc_vz);

            f_diag_x_.multiply_into(wk_.lsc_vx, wk_.lsc_fx);
            f_diag_y_.multiply_into(wk_.lsc_vy, wk_.lsc_fy);
            f_diag_z_.multiply_into(wk_.lsc_vz, wk_.lsc_fz);
            if (has_coriolis_) {
                coriolis_xy_.multiply_into(wk_.lsc_vy, wk_.c_xy);
                coriolis_xz_.multiply_into(wk_.lsc_vz, wk_.c_xz);
                coriolis_yx_.multiply_into(wk_.lsc_vx, wk_.c_yx);
                coriolis_yz_.multiply_into(wk_.lsc_vz, wk_.c_yz);
                coriolis_zx_.multiply_into(wk_.lsc_vx, wk_.c_zx);
                coriolis_zy_.multiply_into(wk_.lsc_vy, wk_.c_zy);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_fx[si] += wk_.c_xy[si] + wk_.c_xz[si];
                    wk_.lsc_fy[si] += wk_.c_yx[si] + wk_.c_yz[si];
                    wk_.lsc_fz[si] += wk_.c_zx[si] + wk_.c_zy[si];
                }
            }
            if constexpr (B == 5) {
                block_row_ct_[0].multiply_into(wk_.lsc_vx, wk_.ctu_x);
                block_row_ct_[1].multiply_into(wk_.lsc_vy, wk_.ctu_y);
                block_row_ct_[2].multiply_into(wk_.lsc_vz, wk_.ctu_z);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_ct[si] = wk_.ctu_x[si] + wk_.ctu_y[si] + wk_.ctu_z[si];
                }
                amg_ft_.apply_fp32_into(wk_.lsc_ct, wk_.lsc_t, wk_.amg_ft, 1);
                block_col_t_[0].multiply_into(wk_.lsc_t, wk_.btx);
                block_col_t_[1].multiply_into(wk_.lsc_t, wk_.bty);
                block_col_t_[2].multiply_into(wk_.lsc_t, wk_.btz);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_fx[si] -= wk_.btx[si];
                    wk_.lsc_fy[si] -= wk_.bty[si];
                    wk_.lsc_fz[si] -= wk_.btz[si];
                }
            }
            apply_buoyant_mobility_vec(wk_.lsc_fx, wk_.lsc_fy, wk_.lsc_fz, wk_.lsc_qx, wk_.lsc_qy, wk_.lsc_qz);
            j_pp_.multiply_into(wk_.lsc_z, wk_.lsc_jpp);
            block_row_d_[0].multiply_into(wk_.lsc_qx, wk_.lsc_dx);
            block_row_d_[1].multiply_into(wk_.lsc_qy, wk_.lsc_dy);
            block_row_d_[2].multiply_into(wk_.lsc_qz, wk_.lsc_dz);
            for (int i = 0; i < n_; ++i) {
                const size_t si = static_cast<size_t>(i);
                const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                wk_.lsc_s[si] = skip
                    ? 0.0
                    : (wk_.lsc_jpp[si] - (wk_.lsc_dx[si] + wk_.lsc_dy[si] + wk_.lsc_dz[si]));
            }
            amg_sk_.apply_fp32_into(wk_.lsc_s, wk_.dp, wk_.amg_sk, 2);
            if (pa_.any_anchor) {
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if ((*region_)[si] != 0 || pa_.is_anchor[si] != 0) wk_.dp[si] = 0.0;
                }
            }

            if constexpr (B == 5) {
                a_tp_.multiply_into(wk_.dp, wk_.atp_dp);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.rhs_t[si] = r[si * static_cast<size_t>(B) + 4] - wk_.atp_dp[si];
                }
                amg_ft_.apply_fp32_into(wk_.rhs_t, wk_.ut, wk_.amg_ft, 1);
            }
        } else {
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
                    // Sign fix: S = C - D F^-1 G is positive definite for D=+rho*div, G=+grad, C=+rho*L_RC
                    const bool skip = ((*region_)[si] != 0) || (pa_.any_anchor && pa_.is_anchor[si] != 0);
                    wk_.dp[si] = skip ? 0.0 : (wk_.dp_inert[si] + wk_.rp_visc[si]);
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

        if (use_buoyant_lsc_) {
            if constexpr (B == 5) {
                // One coupled (u, T) defect correction so B_T and C_T stay consistent
                block_row_ct_[0].multiply_into(wk_.ux, wk_.ctu_x);
                block_row_ct_[1].multiply_into(wk_.uy, wk_.ctu_y);
                block_row_ct_[2].multiply_into(wk_.uz, wk_.ctu_z);
                for (int i = 0; i < n_; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    wk_.lsc_ct[si] = wk_.rhs_t[si] - (wk_.ctu_x[si] + wk_.ctu_y[si] + wk_.ctu_z[si]);
                }
                amg_ft_.apply_fp32_into(wk_.lsc_ct, wk_.ut, wk_.amg_ft, 1);
            }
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
                    // Sign fix: (C - D D_a^-1 G) dp = r_p - D u*
                    wk_.p_rhs[si] = wk_.rp[si] - (wk_.dx[si] + wk_.dy[si] + wk_.dz[si]);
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
