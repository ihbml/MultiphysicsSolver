#pragma once

#include "flow_ex_helpers.hpp"
#include "radiation_common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver::rad {

// P1 Spherical Harmonics Radiation Model (-div(Gamma_G * grad(G)) + a * G = 4 * a * n^2 * sigma * T^4)
// Supports fluid sub-region isolation (region == 0), Marshak walls & fluid-solid interfaces,
// optional WSGGM spectral blending, and Newton-Patankar energy source linearization.
inline void solve_radiation_p1(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverRadiationConfigC& rcfg,
    const std::vector<double>& patch_eps,
    const std::vector<double>& temp,
    std::vector<double>& g_out,
    std::vector<double>& rad_diag_out,
    std::vector<double>& rad_rhs_out,
    std::vector<double>& q_rad_patch_out,
    int& lin_iters_acc
) {
    const int64_t nc = mesh.n_cells;
    const size_t ncu = static_cast<size_t>(nc);
    const double n_ref = (rcfg.refractive_index > 0.0) ? rcfg.refractive_index : 1.0;
    const double n2_sb = n_ref * n_ref * kSigmaSB;
    const double a_gray = std::max(rcfg.absorption_coeff, 0.0);
    const double sig_s = std::max(rcfg.scattering_coeff, 0.0);
    const double aniso = std::clamp(rcfg.phase_anisotropy, -1.0, 1.0);
    const double eps_def = (rcfg.wall_emissivity > 0.0) ? std::clamp(rcfg.wall_emissivity, 0.0, 1.0) : 0.8;

    auto resolve_eps = [&](int32_t pi) noexcept -> double {
        if (pi < 0) return eps_def;
        const size_t sp = static_cast<size_t>(pi);
        const double e = (sp < patch_eps.size() && patch_eps[sp] >= 0.0) ? patch_eps[sp] : eps_def;
        return std::clamp(e, 0.0, 1.0);
    };

    std::vector<double> a_cell(ncu, a_gray), gamma_g(ncu, 1.0);
    for (size_t i = 0; i < ncu; ++i) {
        double a_loc = a_gray;
        if (rcfg.enable_wsggm > 0 && region[i] == 0) {
            const auto ws = eval_wsggm(rcfg.enable_wsggm, temp[i], rcfg.wsggm_p_pa > 0.0 ? rcfg.wsggm_p_pa : 101325.0,
                                       rcfg.wsggm_x_h2o, rcfg.wsggm_x_co2);
            double planck = 0.0;
            for (int b = 1; b < ws.n_active; ++b) planck += ws.w_k[b] * ws.a_k[b];
            a_loc = std::max(planck, 1e-6);
        }
        a_cell[i] = a_loc;
        const double denom = std::max(3.0 * (a_loc + sig_s) - aniso * sig_s, 1e-6);
        gamma_g[i] = 1.0 / denom;
    }

    linear::CSR<double> mat = sparsity.create_zero_matrix();
    std::vector<double> rhs(ncu, 0.0);

    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) {
            mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
            rhs[si] = 0.0;
            continue;
        }
        const double v_i = std::max(mesh.volume[si], 1e-30);
        const double t4 = std::pow(std::max(temp[si], 1.0), 4.0);
        double diag = a_cell[si] * v_i;
        double b_i = 4.0 * a_cell[si] * n2_sb * t4 * v_i;

        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const int64_t other = (pn == i) ? nb : pn;

            if (other >= 0) {
                const size_t so = static_cast<size_t>(other);
                if (region[so] == 0) {
                    const double gf = harmonic_kappa(gamma_g[pn], gamma_g[nb], mesh.faces.beta[sf]);
                    const double df = gf * mesh.faces.alpha[sf];
                    diag += df;
                    mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -df;
                } else {
                    // Marshak Robin coupling at fluid-solid interface using solid interface cell T
                    const double h_m = eps_def / std::max(2.0 * (2.0 - eps_def), 1e-12);
                    const double g_diff = gamma_g[si] * mesh.faces.alpha[sf];
                    const double g_m = h_m * mesh.faces.area_mag[sf];
                    const double cond = (g_diff * g_m) / std::max(g_diff + g_m, 1e-30);
                    const double tw4 = std::pow(std::max(0.5 * (temp[si] + temp[so]), 1.0), 4.0);
                    diag += cond;
                    b_i += cond * 4.0 * n2_sb * tw4;
                }
            } else {
                const int32_t pi = mesh.faces.patch_idx[sf];
                const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                if (bt == BC_EMPTY || bt == BC_SYMMETRY) continue;
                const double eps_w = resolve_eps(pi);
                if (eps_w <= 0.0) continue;
                const double h_m = eps_w / std::max(2.0 * (2.0 - eps_w), 1e-12);
                const double g_diff = gamma_g[si] * mesh.faces.alpha[sf];
                const double g_m = h_m * mesh.faces.area_mag[sf];
                const double cond = (g_diff * g_m) / std::max(g_diff + g_m, 1e-30);
                const double tw = (pi >= 0 && (bt == BC_WALL_NOSLIP || bt == BC_MOVING_WALL || bt == BC_INLET_VELOCITY) &&
                                   pm.patches[static_cast<size_t>(pi)].t_bc_type == TBC_FIXED_VALUE)
                    ? pm.patches[static_cast<size_t>(pi)].t_val
                    : temp[si];
                diag += cond;
                b_i += cond * 4.0 * n2_sb * std::pow(std::max(tw, 1.0), 4.0);
            }
        }
        mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = std::max(diag, 1e-30);
        rhs[si] = b_i;
    }

    const double tol = (rcfg.rad_tol > 0.0) ? rcfg.rad_tol : 1e-11;
    const auto rep = dispatch_linear_solve(mesh, sparsity, mat, rhs, &g_out, true, cfg, exec_cfg, tol, 120);
    lin_iters_acc += rep.iterations;
    for (size_t i = 0; i < ncu; ++i) {
        if (region[i] != 0) {
            g_out[i] = 0.0;
        } else if (!std::isfinite(rep.x[i])) {
            g_out[i] = rep.x[i];
        } else {
            g_out[i] = (std::max)(rep.x[i], 0.0);
        }
    }

    rad_diag_out.assign(ncu, 0.0);
    rad_rhs_out.assign(ncu, 0.0);
    for (size_t i = 0; i < ncu; ++i) {
        if (region[i] != 0) continue;
        const double v_i = std::max(mesh.volume[i], 1e-30);
        const double ts = std::max(temp[i], 1.0);
        const double eb4 = 4.0 * n2_sb * std::pow(ts, 4.0);
        // Newton-Patankar: d/dT [a*(4*n^2*sigma*T^4 - G)] * V = 16*a*n^2*sigma*T^3*V
        rad_diag_out[i] = 16.0 * a_cell[i] * n2_sb * (ts * ts * ts) * v_i;
        rad_rhs_out[i] = a_cell[i] * (g_out[i] + 3.0 * eb4) * v_i;
    }

    q_rad_patch_out.assign(pm.patches.size(), 0.0);
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi < 0 || static_cast<size_t>(pi) >= pm.patches.size()) continue;
        const size_t sp = static_cast<size_t>(mesh.faces.owner[sf]);
        if (region[sp] != 0) continue;
        const auto bt = pm.patches[static_cast<size_t>(pi)].bc_type;
        if (bt == BC_EMPTY || bt == BC_SYMMETRY) continue;
        const double eps_w = resolve_eps(pi);
        const double h_m = eps_w / std::max(2.0 * (2.0 - eps_w), 1e-12);
        const double g_diff = gamma_g[sp] * mesh.faces.alpha[sf];
        const double g_m = h_m * mesh.faces.area_mag[sf];
        const double cond = (g_diff * g_m) / std::max(g_diff + g_m, 1e-30);
        const double tw = (pm.patches[static_cast<size_t>(pi)].t_bc_type == TBC_FIXED_VALUE)
            ? pm.patches[static_cast<size_t>(pi)].t_val : temp[sp];
        const double eb_w = 4.0 * n2_sb * std::pow(std::max(tw, 1.0), 4.0);
        q_rad_patch_out[static_cast<size_t>(pi)] += cond * (eb_w - g_out[sp]);
    }
}

} // namespace cfd_solver::rad
