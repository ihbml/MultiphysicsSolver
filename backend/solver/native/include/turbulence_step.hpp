#pragma once

#include "continuum_models.hpp"
#include "flow_ex_helpers.hpp"
#include "turbulence_les_des.hpp"
#include "turbulence_rans.hpp"
#include "turbulence_transition_rsm.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace cfd_solver::turb {

inline bool is_k_epsilon_or_rsm(int32_t m) noexcept {
    return m == TURB_REALIZABLE_KE || m == TURB_STANDARD_KE || m == TURB_RNG_KE ||
           m == TURB_RSM_SSG || m == TURB_RSM_LRR;
}

inline bool is_rsm_model(int32_t m) noexcept {
    return m == TURB_RSM_SSG || m == TURB_RSM_LRR;
}

inline bool uses_aniso_stress(const SolverTurbulenceConfigC& tcfg) noexcept {
    return tcfg.enable_qcr_corner != 0 || tcfg.model == TURB_WJ_BSL_EARSM || is_rsm_model(tcfg.model);
}

inline bool is_omega_two_eq(int32_t m) noexcept {
    return m == TURB_K_OMEGA_SST || m == TURB_STANDARD_K_OMEGA || m == TURB_BSL_K_OMEGA ||
           m == TURB_GEKO || m == TURB_WJ_BSL_EARSM || m == TURB_SST_SAS || m == TURB_SST_SBES ||
           m == TURB_SST_DDES || m == TURB_SST_IDDES || m == TURB_TRANSITION_SST_4EQN;
}

struct TurbulenceExtraState {
    std::vector<double> kl, kl_old_n;
    std::vector<double> gamma_int, gamma_old_n, re_thetat, re_thetat_old_n;
    std::array<std::vector<double>, 6> rsm{}, rsm_old_n{};
    std::vector<SymTensor6> tau_aniso;
    std::vector<double> f_sdes;

    void init(size_t nc, const SolverTurbulenceConfigC& tcfg, double k_init, double re_tt_inlet = 500.0) {
        gamma_int.assign(nc, 1.0);
        if (tcfg.model == TURB_TRANSITION_KKL_OMEGA) {
            kl.assign(nc, std::max(0.5 * k_init, 1e-4));
            kl_old_n = kl;
        }
        if (tcfg.model == TURB_TRANSITION_SST_4EQN) {
            gamma_int.assign(nc, 1.0);
            gamma_old_n = gamma_int;
            re_thetat.assign(nc, re_tt_inlet);
            re_thetat_old_n = re_thetat;
        }
        if (is_rsm_model(tcfg.model)) {
            const double rdiag = std::max((2.0 / 3.0) * k_init, 1e-6);
            for (int c = 0; c < 6; ++c) {
                rsm[c].assign(nc, (c < 3) ? rdiag : 0.0);
                rsm_old_n[c] = rsm[c];
            }
        }
        if (uses_aniso_stress(tcfg)) {
            tau_aniso.assign(nc, SymTensor6{});
        }
        if (tcfg.model == TURB_SST_SBES) {
            f_sdes.assign(nc, 1.0);
        }
    }

    void advance_old_time(const SolverTurbulenceConfigC& tcfg) {
        if (tcfg.model == TURB_TRANSITION_KKL_OMEGA) kl_old_n = kl;
        if (tcfg.model == TURB_TRANSITION_SST_4EQN) {
            gamma_old_n = gamma_int;
            re_thetat_old_n = re_thetat;
        }
        if (is_rsm_model(tcfg.model)) {
            for (int c = 0; c < 6; ++c) rsm_old_n[c] = rsm[c];
        }
    }
};

struct TurbulenceStepBuffers {
    std::vector<double> wall_omega_val, wall_eps_val, wall_k_prod, wall_mu_t, wall_h_eff;
    std::vector<uint8_t> is_wall_cell;
    std::vector<double> tb1_diag, tb1_rhs, tb1_diff, tb2_diag, tb2_rhs, tb2_diff;
    std::vector<double> tb3_diag, tb3_rhs, tb3_diff, tb4_diag, tb4_rhs, tb4_diff;
    std::array<std::vector<double>, 6> rsm_diag{}, rsm_rhs{};
    std::vector<double> rsm_diff;
    std::vector<Vec3> aniso_mom_rhs;
};

inline double compute_laplacian_u_mag_cell(
    const FvmMeshLayout& mesh,
    int64_t cell_id,
    const std::vector<int32_t>& region,
    const std::vector<Vec3>& gux,
    const std::vector<Vec3>& guy,
    const std::vector<Vec3>& guz
) noexcept {
    Vec3 lap{};
    const size_t si = static_cast<size_t>(cell_id);
    int64_t r0 = 0, r1 = 0;
    mesh.cell_faces.row_bounds(cell_id, r0, r1);
    for (int64_t k = r0; k < r1; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const int64_t f = mesh.cell_faces.faces[sk];
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        if (nb < 0 || region[pn] != 0 || region[nb] != 0) continue;
        const double b = mesh.faces.beta[sf];
        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
        const Vec3 sf_v = mesh.farea(f) * sgn;
        lap.x += dot(gux[pn] * (1.0 - b) + gux[nb] * b, sf_v);
        lap.y += dot(guy[pn] * (1.0 - b) + guy[nb] * b, sf_v);
        lap.z += dot(guz[pn] * (1.0 - b) + guz[nb] * b, sf_v);
    }
    const double inv_v = 1.0 / std::max(mesh.volume[si], 1e-30);
    return norm(lap) * inv_v;
}

inline void evaluate_turbulence_step(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverTurbulenceConfigC& tcfg,
    const SolverContinuumConfigC& ccfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& temp,
    const std::vector<double>& rho_cell,
    std::vector<double>& mu_lam,
    const std::vector<double>& cp_cell,
    const std::vector<double>& kap_lam,
    const std::vector<double>& kap_base,
    const std::vector<double>& c_snd,
    const std::vector<double>& wall_dist,
    const std::vector<Vec3>& gux,
    const std::vector<Vec3>& guy,
    const std::vector<Vec3>& guz,
    std::vector<double>& turb1,
    std::vector<double>& turb2,
    TurbulenceExtraState& ts,
    std::vector<double>& mu_t,
    std::vector<double>& mu_eff,
    std::vector<double>& kap_eff,
    double w_init,
    TurbulenceStepBuffers& buf
) {
    const size_t nc = static_cast<size_t>(mesh.n_cells);
    buf.wall_omega_val.assign(nc, w_init);
    buf.wall_eps_val.assign(nc, std::max(0.09 * 1e-3 * w_init, 1e-4));
    buf.wall_k_prod.assign(nc, 0.0);
    buf.wall_mu_t.assign(nc, 0.0);
    buf.wall_h_eff.assign(nc, 0.0);
    buf.is_wall_cell.assign(nc, 0);

    if (tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS && tcfg.model != TURB_LAMINAR) {
        const bool is_sa = (tcfg.model == TURB_SA_NOFT2 || tcfg.model == TURB_SA_IDDES);
        const double c_mu_wall = (tcfg.model == TURB_RNG_KE) ? 0.0845 : 0.09;
        evaluate_wall_law_cells(
            mesh, pm, region, ux, uy, uz, temp, rho_cell, mu_lam, cp_cell, kap_base,
            tcfg.pr_t, buf.wall_omega_val, buf.wall_mu_t, buf.wall_h_eff, buf.is_wall_cell,
            &buf.wall_eps_val, is_sa ? nullptr : &turb1, c_mu_wall, &buf.wall_k_prod
        );
    }

    buf.tb1_diag.assign(nc, 0.0); buf.tb1_rhs.assign(nc, 0.0); buf.tb1_diff.assign(nc, 1e-5);
    buf.tb2_diag.assign(nc, 0.0); buf.tb2_rhs.assign(nc, 0.0); buf.tb2_diff.assign(nc, 1e-5);
    if (tcfg.model == TURB_TRANSITION_KKL_OMEGA || tcfg.model == TURB_TRANSITION_SST_4EQN) {
        buf.tb3_diag.assign(nc, 0.0); buf.tb3_rhs.assign(nc, 0.0); buf.tb3_diff.assign(nc, 1e-5);
    }
    if (tcfg.model == TURB_TRANSITION_SST_4EQN) {
        buf.tb4_diag.assign(nc, 0.0); buf.tb4_rhs.assign(nc, 0.0); buf.tb4_diff.assign(nc, 1e-5);
    }
    if (is_rsm_model(tcfg.model)) {
        for (int c = 0; c < 6; ++c) {
            buf.rsm_diag[c].assign(nc, 0.0);
            buf.rsm_rhs[c].assign(nc, 0.0);
        }
        buf.rsm_diff.assign(nc, 1e-5);
    }

    auto nzero_bc = [&](int64_t f, double v, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_EMPTY) {
            return ops::ScalarBcKind::empty;
        }
        ov = v;
        return ops::ScalarBcKind::neumann_zero;
    };
    std::vector<Vec3> gk, gw;
    if (is_omega_two_eq(tcfg.model) || tcfg.model == TURB_SA_NOFT2 || tcfg.model == TURB_SA_IDDES) {
        gk = ops::compute_gradients_wls(mesh, turb1, nzero_bc, region.data(), 0);
        gw = ops::compute_gradients_wls(mesh, turb2, nzero_bc, region.data(), 0);
    }

    std::vector<double> d_sqrt_kt, d_sqrt_kl;
    if (tcfg.model == TURB_TRANSITION_KKL_OMEGA) {
        std::vector<double> skt(nc), skl(nc);
        for (size_t i = 0; i < nc; ++i) {
            skt[i] = std::sqrt(std::max(turb1[i], 1e-12));
            skl[i] = std::sqrt(std::max(ts.kl[i], 1e-12));
        }
        const auto gskt = ops::compute_gradients_wls(mesh, skt, nzero_bc, region.data(), 0);
        const auto gskl = ops::compute_gradients_wls(mesh, skl, nzero_bc, region.data(), 0);
        d_sqrt_kt.resize(nc); d_sqrt_kl.resize(nc);
        for (size_t i = 0; i < nc; ++i) {
            d_sqrt_kt[i] = norm2(gskt[i]);
            d_sqrt_kl[i] = norm2(gskl[i]);
        }
    }

    const bool need_qcr = (tcfg.enable_qcr_corner != 0) && tcfg.model != TURB_LAMINAR && !is_rsm_model(tcfg.model);

    for (size_t i = 0; i < nc; ++i) {
        if (region[i] != 0) continue;
        const double gd = continuum::shear_rate_from_grad(gux[i], guy[i], guz[i]);
        const double mu_rh = continuum::eval_rheology_viscosity(ccfg, mu_lam[i], gd);
        mu_lam[i] = mu_rh;
        const double nus = std::max(mu_rh / std::max(rho_cell[i], 1e-12), 1e-15);

        const double wx = guz[i].y - guy[i].z;
        const double wy = gux[i].z - guz[i].x;
        const double wz = guy[i].x - gux[i].y;
        const double om_mag = std::sqrt(wx * wx + wy * wy + wz * wz);
        const double h_cell = std::cbrt(std::max(mesh.volume[i], 1e-30));

        if (tcfg.model == TURB_LAMINAR) {
            mu_t[i] = 0.0;
        } else if (tcfg.model == TURB_WALE_LES) {
            mu_t[i] = eval_wale_mu_sgs(rho_cell[i], gux[i], guy[i], guz[i], h_cell, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.325);
        } else if (tcfg.model == TURB_VREMAN_LES) {
            mu_t[i] = eval_vreman_mu_sgs(rho_cell[i], gux[i], guy[i], guz[i], h_cell, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.07);
        } else if (tcfg.model == TURB_SMAGORINSKY_LES) {
            mu_t[i] = eval_smagorinsky_mu_sgs(rho_cell[i], gd, wall_dist[i], h_cell, nus, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.17);
        } else if (tcfg.model == TURB_DYNAMIC_SMAGORINSKY_LES) {
            mu_t[i] = eval_dynamic_smagorinsky_cell(mesh, static_cast<int64_t>(i), rho_cell[i], ux, uy, uz, gux, guy, guz, h_cell);
        } else if (tcfg.model == TURB_SA_NOFT2 || tcfg.model == TURB_SA_IDDES) {
            const auto rs = (tcfg.model == TURB_SA_IDDES)
                ? eval_sa_iddes(tcfg, rho_cell[i], mu_rh, turb1[i], wall_dist[i], h_cell, gd, om_mag, gk[i], mesh.volume[i])
                : eval_sa_noft2(tcfg, rho_cell[i], mu_rh, turb1[i], wall_dist[i], gd, om_mag, gk[i], mesh.volume[i]);
            mu_t[i] = rs.mu_t;
            buf.tb1_rhs[i] = rs.rhs_1; buf.tb1_diag[i] = rs.diag_1; buf.tb1_diff[i] = rs.diff_1;
        } else if (tcfg.model == TURB_REALIZABLE_KE || tcfg.model == TURB_STANDARD_KE || tcfg.model == TURB_RNG_KE) {
            const bool use_ke_wf = (buf.is_wall_cell[i] && tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS);
            const double eps_eval = use_ke_wf ? buf.wall_eps_val[i] : turb2[i];
            const auto rs = eval_ke_family(tcfg, rho_cell[i], mu_rh, turb1[i], eps_eval, gd, om_mag, c_snd[i], mesh.volume[i]);
            mu_t[i] = rs.mu_t;
            buf.tb1_rhs[i] = use_ke_wf ? (buf.wall_k_prod[i] * mesh.volume[i]) : rs.rhs_1;
            buf.tb1_diag[i] = rs.diag_1; buf.tb1_diff[i] = rs.diff_1;
            buf.tb2_rhs[i] = rs.rhs_2; buf.tb2_diag[i] = rs.diag_2; buf.tb2_diff[i] = rs.diff_2;
        } else if (tcfg.model == TURB_TRANSITION_KKL_OMEGA) {
            const auto t3 = eval_transition_kkl_omega(rho_cell[i], mu_rh, turb1[i], ts.kl[i], turb2[i], wall_dist[i], gd, om_mag, d_sqrt_kt[i], d_sqrt_kl[i], mesh.volume[i]);
            mu_t[i] = t3.mu_t;
            buf.tb1_rhs[i] = t3.rhs_kt; buf.tb1_diag[i] = t3.diag_kt; buf.tb1_diff[i] = t3.diff_kt;
            buf.tb2_rhs[i] = t3.rhs_w;  buf.tb2_diag[i] = t3.diag_w;  buf.tb2_diff[i] = t3.diff_w;
            buf.tb3_rhs[i] = t3.rhs_kl; buf.tb3_diag[i] = t3.diag_kl; buf.tb3_diff[i] = t3.diff_kl;
        } else if (is_rsm_model(tcfg.model)) {
            const double eps_eval = (buf.is_wall_cell[i] && tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS)
                ? std::max(turb2[i], buf.wall_eps_val[i])
                : turb2[i];
            const double r_loc[6] = {ts.rsm[0][i], ts.rsm[1][i], ts.rsm[2][i], ts.rsm[3][i], ts.rsm[4][i], ts.rsm[5][i]};
            const auto rs = eval_rsm_ssg_lrr(tcfg.model == TURB_RSM_LRR, rho_cell[i], mu_rh, r_loc, eps_eval, gux[i], guy[i], guz[i], wall_dist[i], mesh.volume[i]);
            mu_t[i] = rs.mu_t;
            buf.rsm_diff[i] = rs.diff_r;
            for (int c = 0; c < 6; ++c) {
                buf.rsm_rhs[c][i] = rs.rhs_r[c];
                buf.rsm_diag[c][i] = rs.diag_r[c];
            }
            buf.tb2_rhs[i] = rs.rhs_eps; buf.tb2_diag[i] = rs.diag_eps; buf.tb2_diff[i] = rs.diff_eps;
            ts.tau_aniso[i] = rs.tau_aniso;
        } else {
            const bool use_omega_wf = (buf.is_wall_cell[i] && tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS);
            const double omega_eval = use_omega_wf ? buf.wall_omega_val[i] : turb2[i];
            RansCellSource rs{};
            if (tcfg.model == TURB_STANDARD_K_OMEGA) {
                rs = eval_standard_k_omega(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, gd, om_mag, c_snd[i], mesh.volume[i]);
            } else if (tcfg.model == TURB_GEKO) {
                rs = eval_geko(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], gd, om_mag, gk[i], gw[i], mesh.volume[i]);
            } else if (tcfg.model == TURB_WJ_BSL_EARSM) {
                rs = eval_wj_bsl_earsm(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], gd, om_mag, gk[i], gw[i], gux[i], guy[i], guz[i], c_snd[i], mesh.volume[i], &ts.tau_aniso[i]);
            } else if (tcfg.model == TURB_SST_IDDES) {
                rs = eval_sst_iddes(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], h_cell, gd, om_mag, gk[i], gw[i], c_snd[i], mesh.volume[i]);
            } else if (tcfg.model == TURB_SST_DDES) {
                rs = eval_sst_ddes(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], h_cell, gd, om_mag, gk[i], gw[i], c_snd[i], mesh.volume[i]);
            } else if (tcfg.model == TURB_SST_SAS) {
                const double lap_u = compute_laplacian_u_mag_cell(mesh, static_cast<int64_t>(i), region, gux, guy, guz);
                rs = eval_sst_sas(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], h_cell, gd, om_mag, gk[i], gw[i], lap_u, c_snd[i], mesh.volume[i]);
            } else if (tcfg.model == TURB_SST_SBES) {
                rs = eval_sst_sbes(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, wall_dist[i], h_cell, gd, om_mag, gk[i], gw[i], gux[i], guy[i], guz[i], c_snd[i], mesh.volume[i], &ts.f_sdes[i]);
            } else {
                const double g_in = (tcfg.model == TURB_TRANSITION_SST_4EQN) ? ts.gamma_int[i] : ts.gamma_int[i];
                rs = eval_k_omega_sst(tcfg, rho_cell[i], mu_rh, turb1[i], omega_eval, g_in, wall_dist[i], gd, om_mag, gk[i], gw[i], c_snd[i], mesh.volume[i], tcfg.model == TURB_BSL_K_OMEGA);
            }
            if (use_omega_wf && buf.wall_k_prod[i] > 0.0) {
                rs.rhs_1 = buf.wall_k_prod[i] * mesh.volume[i];
            }
            if (tcfg.model == TURB_TRANSITION_SST_4EQN) {
                const Vec3 u_i{ux[i], uy[i], uz[i]};
                const double umag = std::max(norm(u_i), 1e-6);
                const double duds = (u_i.x * dot(u_i, gux[i]) + u_i.y * dot(u_i, guy[i]) + u_i.z * dot(u_i, guz[i])) / (umag * umag);
                const auto t4 = eval_transition_sst_4eqn(rho_cell[i], mu_rh, rs.mu_t, turb1[i], turb2[i], ts.gamma_int[i], ts.re_thetat[i], umag, duds, wall_dist[i], gd, om_mag, mesh.volume[i]);
                rs.rhs_1 = t4.gamma_eff * rs.rhs_1;
                buf.tb3_rhs[i] = t4.rhs_g;  buf.tb3_diag[i] = t4.diag_g;  buf.tb3_diff[i] = t4.diff_g;
                buf.tb4_rhs[i] = t4.rhs_rt; buf.tb4_diag[i] = t4.diag_rt; buf.tb4_diff[i] = t4.diff_rt;
            } else {
                ts.gamma_int[i] = rs.gamma_int;
            }
            mu_t[i] = rs.mu_t;
            buf.tb1_rhs[i] = rs.rhs_1; buf.tb1_diag[i] = rs.diag_1; buf.tb1_diff[i] = rs.diff_1;
            buf.tb2_rhs[i] = rs.rhs_2; buf.tb2_diag[i] = rs.diag_2; buf.tb2_diff[i] = rs.diff_2;
        }

        mu_t[i] = std::min(std::max(mu_t[i], 0.0), 1.0e5 * mu_rh);
        mu_eff[i] = mu_rh + mu_t[i];
        if (need_qcr) {
            const SymTensor6 qcr = eval_qcr_aniso_stress(mu_t[i], tcfg.qcr_c_cr1, gux[i], guy[i], guz[i]);
            if (tcfg.model == TURB_WJ_BSL_EARSM) {
                ts.tau_aniso[i].xx += qcr.xx; ts.tau_aniso[i].yy += qcr.yy; ts.tau_aniso[i].zz += qcr.zz;
                ts.tau_aniso[i].xy += qcr.xy; ts.tau_aniso[i].xz += qcr.xz; ts.tau_aniso[i].yz += qcr.yz;
            } else {
                ts.tau_aniso[i] = qcr;
            }
        }
        const double pr_t = (tcfg.pr_t > 0.0) ? tcfg.pr_t : 0.85;
        kap_eff[i] = kap_lam[i] + cp_cell[i] * mu_t[i] / pr_t;
    }

    if (uses_aniso_stress(tcfg)) {
        buf.aniso_mom_rhs.assign(nc, Vec3{});
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb < 0 || region[pn] != 0 || region[nb] != 0) continue;
            const double b = mesh.faces.beta[sf];
            const SymTensor6& tP = ts.tau_aniso[pn], & tN = ts.tau_aniso[nb];
            const double txx = tP.xx*(1-b)+tN.xx*b, tyy = tP.yy*(1-b)+tN.yy*b, tzz = tP.zz*(1-b)+tN.zz*b;
            const double txy = tP.xy*(1-b)+tN.xy*b, txz = tP.xz*(1-b)+tN.xz*b, tyz = tP.yz*(1-b)+tN.yz*b;
            const Vec3 S_f = mesh.farea(f);
            const Vec3 flux{txx*S_f.x + txy*S_f.y + txz*S_f.z, txy*S_f.x + tyy*S_f.y + tyz*S_f.z, txz*S_f.x + tyz*S_f.y + tzz*S_f.z};
            buf.aniso_mom_rhs[pn] += flux;
            buf.aniso_mom_rhs[nb] -= flux;
        }
    } else {
        buf.aniso_mom_rhs.clear();
    }
}

inline void solve_turbulence_equations_step(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& face_mass,
    const TurbulenceStepBuffers& buf,
    const SolverTurbulenceConfigC& tcfg,
    double k_init,
    double w_init,
    double nu_init,
    double alpha_tb,
    double dt_safe,
    bool has_transient,
    const std::vector<double>& rho_cell,
    const std::vector<double>& tb1_old_n,
    const std::vector<double>& tb2_old_n,
    std::vector<double>& turb1,
    std::vector<double>& turb2,
    TurbulenceExtraState& ts,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    int& total_lin_iters,
    linear::CSR<double>* work_mat = nullptr
) {
    const int32_t m = tcfg.model;
    const bool wall_dir = (tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS);
    const std::vector<double> zero_w(static_cast<size_t>(mesh.n_cells), 0.0);

    if (m == TURB_SA_NOFT2 || m == TURB_SA_IDDES) {
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb1_diff, buf.tb1_diag, buf.tb1_rhs, zero_w, true, nu_init, alpha_tb, dt_safe, has_transient, rho_cell, tb1_old_n, turb1, cfg, exec_cfg, 0.0, total_lin_iters, false, nullptr, work_mat);
        return;
    }
    if (is_omega_two_eq(m)) {
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb1_diff, buf.tb1_diag, buf.tb1_rhs, buf.wall_omega_val, false, k_init, alpha_tb, dt_safe, has_transient, rho_cell, tb1_old_n, turb1, cfg, exec_cfg, 1e-12, total_lin_iters, false, nullptr, work_mat);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb2_diff, buf.tb2_diag, buf.tb2_rhs, buf.wall_omega_val, false, w_init, alpha_tb, dt_safe, has_transient, rho_cell, tb2_old_n, turb2, cfg, exec_cfg, 1e-6, total_lin_iters, wall_dir, &buf.is_wall_cell, work_mat);
        if (m == TURB_TRANSITION_SST_4EQN) {
            solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb3_diff, buf.tb3_diag, buf.tb3_rhs, zero_w, false, 1.0, alpha_tb, dt_safe, has_transient, rho_cell, ts.gamma_old_n, ts.gamma_int, cfg, exec_cfg, 0.0, total_lin_iters, false, nullptr, work_mat);
            for (double& g : ts.gamma_int) g = std::clamp(g, 0.0, 1.0);
            solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb4_diff, buf.tb4_diag, buf.tb4_rhs, zero_w, false, 500.0, alpha_tb, dt_safe, has_transient, rho_cell, ts.re_thetat_old_n, ts.re_thetat, cfg, exec_cfg, 20.0, total_lin_iters, false, nullptr, work_mat);
        }
        return;
    }
    if (m == TURB_TRANSITION_KKL_OMEGA) {
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb1_diff, buf.tb1_diag, buf.tb1_rhs, zero_w, false, k_init, alpha_tb, dt_safe, has_transient, rho_cell, tb1_old_n, turb1, cfg, exec_cfg, 1e-12, total_lin_iters, false, nullptr, work_mat);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb3_diff, buf.tb3_diag, buf.tb3_rhs, zero_w, false, 0.5 * k_init, alpha_tb, dt_safe, has_transient, rho_cell, ts.kl_old_n, ts.kl, cfg, exec_cfg, 1e-12, total_lin_iters, false, nullptr, work_mat);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb2_diff, buf.tb2_diag, buf.tb2_rhs, buf.wall_omega_val, false, w_init, alpha_tb, dt_safe, has_transient, rho_cell, tb2_old_n, turb2, cfg, exec_cfg, 1e-6, total_lin_iters, wall_dir, &buf.is_wall_cell, work_mat);
        return;
    }
    if (m == TURB_REALIZABLE_KE || m == TURB_STANDARD_KE || m == TURB_RNG_KE) {
        const double eps_in = std::max(0.09 * k_init * w_init, 1e-4);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb1_diff, buf.tb1_diag, buf.tb1_rhs, zero_w, false, k_init, alpha_tb, dt_safe, has_transient, rho_cell, tb1_old_n, turb1, cfg, exec_cfg, 1e-12, total_lin_iters, false, nullptr, work_mat);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb2_diff, buf.tb2_diag, buf.tb2_rhs, buf.wall_eps_val, false, eps_in, alpha_tb, dt_safe, has_transient, rho_cell, tb2_old_n, turb2, cfg, exec_cfg, 1e-8, total_lin_iters, wall_dir, &buf.is_wall_cell, work_mat);
        return;
    }
    if (is_rsm_model(m)) {
        const double rdiag_in = std::max((2.0 / 3.0) * k_init, 1e-6);
        const double eps_in = std::max(0.09 * k_init * w_init, 1e-4);
        solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.tb2_diff, buf.tb2_diag, buf.tb2_rhs, buf.wall_eps_val, false, eps_in, alpha_tb, dt_safe, has_transient, rho_cell, tb2_old_n, turb2, cfg, exec_cfg, 1e-8, total_lin_iters, wall_dir, &buf.is_wall_cell);
        for (int c = 0; c < 6; ++c) {
            solve_transport_scalar(mesh, sparsity, pm, region, face_mass, buf.rsm_diff, buf.rsm_diag[c], buf.rsm_rhs[c], zero_w, false, (c < 3) ? rdiag_in : 0.0, alpha_tb, dt_safe, has_transient, rho_cell, ts.rsm_old_n[c], ts.rsm[c], cfg, exec_cfg, (c < 3) ? 1e-12 : -1e30, total_lin_iters);
        }
        for (size_t i = 0; i < turb1.size(); ++i) {
            const double rx = std::max(ts.rsm[0][i], 1e-12), ry = std::max(ts.rsm[1][i], 1e-12), rz = std::max(ts.rsm[2][i], 1e-12);
            ts.rsm[0][i] = rx; ts.rsm[1][i] = ry; ts.rsm[2][i] = rz;
            ts.rsm[3][i] = std::clamp(ts.rsm[3][i], -0.99 * std::sqrt(rx * ry), 0.99 * std::sqrt(rx * ry));
            ts.rsm[4][i] = std::clamp(ts.rsm[4][i], -0.99 * std::sqrt(rx * rz), 0.99 * std::sqrt(rx * rz));
            ts.rsm[5][i] = std::clamp(ts.rsm[5][i], -0.99 * std::sqrt(ry * rz), 0.99 * std::sqrt(ry * rz));
            turb1[i] = 0.5 * (rx + ry + rz);
        }
    }
}

} // namespace cfd_solver::turb
