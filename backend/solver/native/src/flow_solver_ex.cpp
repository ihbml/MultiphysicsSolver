#include "cfd_solver_abi.h"
#include "continuum_models.hpp"
#include "flow_ex_helpers.hpp"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "gpu_linear_solver.hpp"
#include "krylov_advanced.hpp"
#include "linear_solvers.hpp"
#include "thermo_eos.hpp"
#include "turbulence_les_des.hpp"
#include "turbulence_rans.hpp"
#include "turbulence_step.hpp"
#include "turbulence_transition_rsm.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

int32_t run_flow_ex_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    const double* wall_dist_in,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg,
    const SolverContinuumConfigC* cont_cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* turb_io,
    double* rho_io,
    double* face_mass_out,
    SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    if (!(cfg.rho > 0.0) || !(cfg.mu > 0.0) || !u_io || !p_io || !report_out) {
        throw std::invalid_argument("invalid argument in run_flow_ex_impl");
    }
    validate_finite_inputs(n_cells, u_io, p_io, t_io, cfg.enable_energy != 0);

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, pm.face_patch_orig.data()
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    std::vector<int32_t> region;
    std::vector<double> kappa_base;
    bool has_fluid_cells = false;
    validate_region_and_kappa(n_cells, cell_region, cell_kappa, cfg.kappa, region, kappa_base, has_fluid_cells);

    const PressureAnchorState pa = find_pressure_anchor_components(
        n_cells, n_faces, mesh, pm, region, has_fluid_cells,
        cfg.enable_mrf != 0,
        Vec3{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]},
        Vec3{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]}
    );
    const std::vector<double> wall_dist = compute_wall_distance(mesh, pm, wall_dist_in);

    thermo::EosParams eos{};
    eos.rho_const = cfg.rho;
    eos.mu_const = cfg.mu;
    eos.cp_const = cfg.cp;
    eos.kappa_const = cfg.kappa;
    eos.t_ref = (cfg.t_ref > 0.0) ? cfg.t_ref : 300.0;
    if (thermo_cfg) {
        eos.eos = static_cast<thermo::EosKind>(thermo_cfg->eos_mode);
        eos.transport = static_cast<thermo::TransportKind>(thermo_cfg->transport_mode);
        eos.p_ref = thermo_cfg->p_ref;
        eos.r_specific = (thermo_cfg->r_specific > 0.0) ? thermo_cfg->r_specific : 287.058;
        eos.gamma = (thermo_cfg->gamma > 1.0) ? thermo_cfg->gamma : 1.4;
        eos.p_inf = thermo_cfg->p_inf;
        eos.t_crit = (thermo_cfg->t_crit > 0.0) ? thermo_cfg->t_crit : 304.13;
        eos.p_crit = (thermo_cfg->p_crit > 0.0) ? thermo_cfg->p_crit : 7.3773e6;
        eos.omega_ac = thermo_cfg->omega_ac;
        eos.suth_c1 = (thermo_cfg->suth_c1 > 0.0) ? thermo_cfg->suth_c1 : 1.458e-6;
        eos.suth_s = (thermo_cfg->suth_s > 0.0) ? thermo_cfg->suth_s : 110.4;
        eos.prandtl = (thermo_cfg->prandtl > 0.0) ? thermo_cfg->prandtl : 0.71;
    }

    const SolverTurbulenceConfigC tcfg = turb_cfg ? *turb_cfg : SolverTurbulenceConfigC{};
    const SolverContinuumConfigC ccfg = cont_cfg ? *cont_cfg : SolverContinuumConfigC{};
    const bool enable_visc_trans = exec_cfg ? (exec_cfg->enable_visc_transpose != 0) : true;
    const bool implicit_wls = exec_cfg ? (exec_cfg->enable_implicit_wls != 0) : false;

    const size_t nc = static_cast<size_t>(n_cells);
    const size_t nf = static_cast<size_t>(n_faces);

    std::vector<double> ux(nc, 0.0), uy(nc, 0.0), uz(nc, 0.0), p(nc, 0.0);
    std::vector<double> temp(nc, eos.t_ref);
    std::vector<double> rho_cell(nc, cfg.rho), psi_cell(nc, 0.0), cp_cell(nc, cfg.cp);
    std::vector<double> mu_lam(nc, cfg.mu), mu_t(nc, 0.0), mu_eff(nc, cfg.mu), kap_lam(nc, cfg.kappa), kap_eff(nc, cfg.kappa), c_snd(nc, 1e6);

    const double k_init = (tcfg.k_inlet > 0.0) ? tcfg.k_inlet : 1e-3;
    const double w_init = (tcfg.omega_inlet > 0.0) ? tcfg.omega_inlet : 1.0;
    const double nu_init = (tcfg.nu_t_inlet > 0.0) ? tcfg.nu_t_inlet : 1e-5;
    std::vector<double> turb1(nc, (tcfg.model == TURB_SA_NOFT2 || tcfg.model == TURB_SA_IDDES) ? nu_init : k_init);
    std::vector<double> turb2(nc, turb::is_k_epsilon_or_rsm(tcfg.model) ? std::max(0.09 * k_init * w_init, 1e-4) : w_init);
    turb::TurbulenceExtraState turb_extra;
    turb_extra.init(nc, tcfg, k_init);
    turb::TurbulenceStepBuffers tbuf;

    for (size_t i = 0; i < nc; ++i) {
        if (region[i] == 0) {
            ux[i] = u_io[3 * i + 0];
            uy[i] = u_io[3 * i + 1];
            uz[i] = u_io[3 * i + 2];
            p[i] = p_io[i];
            if (turb_io) {
                turb1[i] = std::max(turb_io[2 * i + 0], 1e-12);
                turb2[i] = std::max(turb_io[2 * i + 1], 1e-8);
            }
        }
        if (t_io) temp[i] = t_io[i];
        kap_lam[i] = kappa_base[i];
        if (region[i] != 0) kap_eff[i] = kappa_base[i];
    }

    auto refresh_thermo_cells = [&]() {
        for (size_t i = 0; i < nc; ++i) {
            if (region[i] != 0) continue;
            const thermo::ThermoState st = thermo::eval_from_pT(eos, p[i], temp[i]);
            rho_cell[i] = st.rho;
            psi_cell[i] = st.psi;
            cp_cell[i] = st.cp;
            mu_lam[i] = st.mu;
            if (eos.transport != thermo::TransportKind::Constant) kap_lam[i] = st.kappa;
            c_snd[i] = std::sqrt(std::max(st.c2, 1.0));
        }
    };
    refresh_thermo_cells();

    std::vector<Vec3> d_u(nc), a_p_unrel(nc, Vec3{1.0, 1.0, 1.0});
    std::vector<double> face_mass(nf, 0.0);
    std::vector<Vec3> u_face_prev(nf), u_bar_prev(nf), u_face_old_n(nf), u_bar_old_n(nf);

    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        Vec3 uf{};
        double rf = rho_cell[static_cast<size_t>(pn)];
        if (nb >= 0) {
            if (region[pn] == 0 && region[nb] == 0) {
                const double beta = mesh.faces.beta[sf];
                uf = Vec3{ux[pn], uy[pn], uz[pn]} * (1.0 - beta) + Vec3{ux[nb], uy[nb], uz[nb]} * beta;
                rf = rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta;
            }
        } else if (region[pn] == 0) {
            const int32_t pi = mesh.faces.patch_idx[sf];
            const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
            if (bt == BC_INLET_VELOCITY || bt == BC_MOVING_WALL) {
                const auto& uv = pm.patches[static_cast<size_t>(pi)].u_val;
                uf = {uv[0], uv[1], uv[2]};
            } else if (bt == BC_OUTLET_PRESSURE) {
                uf = {ux[pn], uy[pn], uz[pn]};
            }
        }
        face_mass[sf] = rf * dot(uf, mesh.farea(f));
    }

    const int max_iters = std::max(1, cfg.max_iters);
    const bool has_transient = (cfg.dt > 0.0) && (cfg.coupling_mode == SOLVER_MODE_PISO || cfg.coupling_mode == SOLVER_MODE_PIMPLE);
    const double dt_safe = (cfg.dt > 0.0) ? cfg.dt : 1e30;
    const double pseudo_dt = has_transient ? dt_safe : 1e30;
    const int n_piso = (cfg.coupling_mode == SOLVER_MODE_SIMPLE) ? 1 : std::max(1, cfg.piso_correctors);
    double alpha_u = std::clamp(cfg.alpha_u > 0.0 ? cfg.alpha_u : 0.7, 0.05, 1.0);
    double alpha_p = std::clamp(cfg.alpha_p > 0.0 ? cfg.alpha_p : 0.3, 0.05, 1.0);
    const double alpha_t = std::clamp(cfg.alpha_t > 0.0 ? cfg.alpha_t : 0.9, 0.05, 1.0);
    const double alpha_tb = std::clamp(tcfg.turb_alpha > 0.0 ? tcfg.turb_alpha : 0.7, 0.05, 1.0);
    const double tol_rel = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-6;
    const double lin_tol = (cfg.linear_tol > 0.0) ? cfg.linear_tol : 1e-10;
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const Vec3 mrf_omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};
    const double g_vec[3]{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};

    FlowExDivergenceState div_guard(pm, cfg.rho, u_io, n_cells);

    linear::AndersonAccelerator anderson(cfg.anderson_m > 0 ? cfg.anderson_m : 0, 1.0);

    int outer_done = 0, pressure_solves = 0, total_lin_iters = 0;
    bool converged = false;
    double res_u = 0.0, res_p = 0.0, res_t = 0.0, max_cont_err = 0.0, mass_imb = 0.0;

    std::vector<double> ux_old_n = ux, uy_old_n = uy, uz_old_n = uz, p_old_n = p, t_old_n = temp;
    std::vector<double> tb1_old_n = turb1, tb2_old_n = turb2;

    const bool is_simple = (cfg.coupling_mode == SOLVER_MODE_SIMPLE);
    FastSimpleCtrl fs_ctrl(is_simple && (n_cells >= 512));
    double nonorth_lim = 0.5;
    linear::CSR<double> mom_mat = sparsity.create_zero_matrix();
    std::vector<double> mom_rhs(nc, 0.0);
    linear::CSR<double> pmat = sparsity.create_zero_matrix();
    std::vector<double> prhs(nc, 0.0);
    linear::CSR<double> turb_mat = sparsity.create_zero_matrix();
    std::vector<Vec3> u_bar_curr(nf);
    std::unique_ptr<linear::AMG> cached_p_amg;

    const bool use_wls = (cfg.use_wls_grad != 0);
    auto make_u_bc = [&](int comp) {
        return [&, comp](int64_t f, double v_i, double& ov) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::internal;
            const auto& pbc = pm.patches[static_cast<size_t>(pi)];
            if (pbc.bc_type == BC_WALL_NOSLIP || pbc.bc_type == BC_INLET_VELOCITY || pbc.bc_type == BC_MOVING_WALL) {
                ov = (pbc.bc_type == BC_WALL_NOSLIP) ? 0.0 : pbc.u_val[comp];
                return ops::ScalarBcKind::dirichlet;
            }
            if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (pbc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
            ov = v_i;
            return ops::ScalarBcKind::neumann_zero;
        };
    };
    auto p_bc = [&](int64_t f, double v_i, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        if (pbc.bc_type == BC_OUTLET_PRESSURE) {
            ov = pbc.p_val;
            return ops::ScalarBcKind::dirichlet;
        }
        if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (pbc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        ov = v_i;
        return ops::ScalarBcKind::neumann_zero;
    };
    auto pcorr_bc = [&](int64_t f, double v_i, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& pbc = pm.patches[static_cast<size_t>(pi)];
        if (pbc.bc_type == BC_OUTLET_PRESSURE) {
            ov = 0.0;
            return ops::ScalarBcKind::dirichlet;
        }
        if (pbc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (pbc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        ov = v_i;
        return ops::ScalarBcKind::neumann_zero;
    };
    ops::WlsStencilCache wls_u[3];
    ops::WlsStencilCache wls_p;
    ops::WlsStencilCache wls_pcorr;
    if (use_wls) {
        for (int comp = 0; comp < 3; ++comp) {
            wls_u[comp] = ops::build_wls_stencil_cache(
                mesh, make_u_bc(comp), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0
            );
        }
        wls_p = ops::build_wls_stencil_cache(
            mesh, p_bc, region.data(), 0, ops::ScalarBcKind::neumann_zero
        );
        wls_pcorr = ops::build_wls_stencil_cache(
            mesh, pcorr_bc, region.data(), 0, ops::ScalarBcKind::neumann_zero
        );
    }
    std::vector<Vec3> gux(nc), guy(nc), guz(nc), gp(nc), gp_pass(nc), gpc(nc);

    bool step_diverged = false;
    for (int outer = 0; outer < max_iters && !step_diverged; ++outer) {
        const int n_sub = has_transient ? std::clamp(static_cast<int>(std::ceil(compute_max_courant(mesh, region, rho_cell, face_mass, dt_safe) / 0.9)), 1, 8) : 1;
        const double dt_step = has_transient ? (dt_safe / static_cast<double>(n_sub)) : dt_safe;
        for (int sub = 0; sub < n_sub; ++sub) {
        const std::vector<double> ux_prev = ux, uy_prev = uy, uz_prev = uz, p_prev = p, t_prev = temp;
        refresh_thermo_cells();

        auto fill_u_grad = [&](const std::vector<double>& fld, int comp, std::vector<Vec3>& out) {
            if (use_wls) {
                ops::compute_gradients_wls_cached(wls_u[comp], fld, out);
            } else {
                auto bc = make_u_bc(comp);
                auto gg_bc = [&](int64_t f, double v_i) -> double {
                    double ov = v_i;
                    (void)bc(f, v_i, ov);
                    return ov;
                };
                out = ops::compute_gradients_gg(mesh, fld, gg_bc, region.data(), 0);
            }
        };
        auto fill_p_grad = [&](const std::vector<double>& pf, bool is_pcorr, std::vector<Vec3>& out) {
            if (use_wls) {
                ops::compute_gradients_wls_cached(is_pcorr ? wls_pcorr : wls_p, pf, out);
            } else {
                auto gg_bc = [&](int64_t f, double v_i) -> double {
                    double ov = v_i;
                    (void)(is_pcorr ? pcorr_bc(f, v_i, ov) : p_bc(f, v_i, ov));
                    return ov;
                };
                out = ops::compute_gradients_gg(mesh, pf, gg_bc, region.data(), 0);
            }
        };

        fill_u_grad(ux, 0, gux);
        fill_u_grad(uy, 1, guy);
        fill_u_grad(uz, 2, guz);
        fill_p_grad(p, false, gp);

        // 1. Evaluate cell-local non-Newtonian rheology + all 23 turbulence models & QCR/EARSM/RSM stress
        turb::evaluate_turbulence_step(
            mesh, pm, region, tcfg, ccfg, ux, uy, uz, temp, rho_cell, mu_lam, cp_cell,
            kap_lam, kappa_base, c_snd, wall_dist, gux, guy, guz,
            turb1, turb2, turb_extra, mu_t, mu_eff, kap_eff, w_init, tbuf
        );

        // 2. Segregated Momentum Equations (including viscous transpose + divergence + porous rank-1 Jacobian)
        std::vector<std::vector<double>> vel_comps(3);
        const std::vector<double>* vel_prev_ptrs[3]{&ux_prev, &uy_prev, &uz_prev};
        const std::vector<double>* vel_old_ptrs[3]{&ux_old_n, &uy_old_n, &uz_old_n};

        for (int comp = 0; comp < 3; ++comp) {
            std::fill(mom_mat.val.begin(), mom_mat.val.end(), 0.0);
            std::fill(mom_rhs.begin(), mom_rhs.end(), 0.0);
            auto& mat = mom_mat;
            auto& rhs = mom_rhs;

            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n_cells > 1024)
            for (int64_t i = 0; i < n_cells; ++i) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0) {
                        mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                        continue;
                    }
                    const double v_i = std::max(mesh.volume[si], 1e-30);
                    double div_m_i = 0.0;
                    {
                        int64_t r0d = 0, r1d = 0;
                        mesh.cell_faces.row_bounds(i, r0d, r1d);
                        for (int64_t kd = r0d; kd < r1d; ++kd) {
                            const size_t skd = static_cast<size_t>(kd);
                            div_m_i += static_cast<double>(mesh.cell_faces.signs[skd]) * face_mass[static_cast<size_t>(mesh.cell_faces.faces[skd])];
                        }
                    }
                    double diag_unrel = (has_transient ? (rho_cell[si] * v_i / dt_step) : 0.0) + std::max(-div_m_i, 0.0);
                    double b_i = has_transient ? ((rho_cell[si] * v_i / dt_step) * (*vel_old_ptrs[comp])[si]) : 0.0;
                    const double gp_c = (comp == 0) ? gp[si].x : (comp == 1 ? gp[si].y : gp[si].z);
                    b_i -= gp_c * v_i;

                    if (cfg.beta_thermal != 0.0) {
                        b_i -= rho_cell[si] * cfg.beta_thermal * (temp[si] - cfg.t_ref) * g_vec[comp] * v_i;
                    } else if (eos.eos != thermo::EosKind::Incompressible) {
                        b_i += rho_cell[si] * g_vec[comp] * v_i;
                    }

                    if (enable_mrf) {
                        const double uo = uy_prev[si], wo = uz_prev[si], u0 = ux_prev[si];
                        const Vec3 u_rel{u0, uo, wo};
                        const Vec3 cor = cross_vec(mrf_omega, u_rel);
                        const Vec3 cen = cross_vec(mrf_omega, cross_vec(mrf_omega, mesh.cell(i) - mrf_orig));
                        const double cor_c = (comp == 0) ? cor.x : (comp == 1 ? cor.y : cor.z);
                        const double cen_c = (comp == 0) ? cen.x : (comp == 1 ? cen.y : cen.z);
                        b_i -= rho_cell[si] * (2.0 * cor_c + cen_c) * v_i;
                    }

                    // Anisotropic Darcy-Forchheimer Porous Zone with Exact Analytical Rank-1 Frechet Jacobian
                    if (ccfg.enable_porous != 0 && (!cell_region || cell_region[i] == ccfg.porous_region_id)) {
                        const Vec3 u_i{ux_prev[si], uy_prev[si], uz_prev[si]};
                        const auto por = continuum::eval_darcy_forchheimer(ccfg, u_i, mu_eff[si], rho_cell[si]);
                        const double sink_c = (comp == 0) ? por.sink.x : (comp == 1 ? por.sink.y : por.sink.z);
                        const double jac_cc = por.jac[comp][comp];
                        diag_unrel += jac_cc * v_i;
                        b_i += (jac_cc * (*vel_prev_ptrs[comp])[si] - sink_c) * v_i;
                    }
                    if (!tbuf.aniso_mom_rhs.empty()) {
                        const Vec3& ar = tbuf.aniso_mom_rhs[si];
                        b_i += (comp == 0) ? ar.x : (comp == 1 ? ar.y : ar.z);
                    }

                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk];
                        const size_t sf = static_cast<size_t>(f);
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        const int64_t other = (pn == i) ? nb : pn;
                        const Vec3 s_f = mesh.farea(f);
                        const double af_eff = effective_alpha(mesh, f, implicit_wls);

                        if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                            const double beta = mesh.faces.beta[sf];
                            const double mu_f = mu_eff[pn] * (1.0 - beta) + mu_eff[nb] * beta;
                            const double diff = mu_f * af_eff;
                            const double mf = sgn * face_mass[sf];
                            diag_unrel += diff + std::max(mf, 0.0);
                            mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -(diff + std::max(-mf, 0.0));

                            // Keep 1st-order bounded upwind on steady SIMPLE (FAIR-01/FAIR-03 parity; no conv_scheme ABI field yet).
                            // Use bounded 2nd-order linearUpwind deferred correction on transient PISO/PIMPLE.
                            const bool use_ho_vt = (outer >= 5);
                            const auto& g_vec_f = (comp == 0) ? gux : (comp == 1 ? guy : guz);
                            if (has_transient) {
                                const auto& uc_prev = *vel_prev_ptrs[comp];
                                const double rho_f_dc = rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta;
                                const double co_f = std::abs(face_mass[sf]) * dt_step / std::max(rho_f_dc * std::min(mesh.volume[pn], mesh.volume[nb]), 1e-30);
                                const double dc_w = (co_f <= 1.0) ? 1.0 : (1.0 / co_f);
                                b_i -= sgn * bounded_linear_upwind_dc(
                                    face_mass[sf], uc_prev[static_cast<size_t>(pn)], uc_prev[static_cast<size_t>(nb)],
                                    g_vec_f[pn], g_vec_f[nb], mesh.fcenter(f) - mesh.cell(pn), mesh.fcenter(f) - mesh.cell(nb), dc_w
                                );
                            }

                            // OpenFOAM "limited corrected" non-orthogonal cross-diffusion correction (tightened on high skew/non-orth)
                            const Vec3 kc_f = face_k_corr(mesh, f);
                            const double k_rat = norm(kc_f) / std::max(mesh.faces.area_mag[sf], 1e-30);
                            const Vec3 gf = g_vec_f[pn] * (1.0 - beta) + g_vec_f[nb] * beta;
                            const double dphi_pn = (*vel_prev_ptrs[comp])[static_cast<size_t>(nb)] -
                                                   (*vel_prev_ptrs[comp])[static_cast<size_t>(pn)];
                            b_i += sgn * limited_nonorth_flux(mu_f, af_eff, dphi_pn, gf, kc_f, (k_rat > 0.7) ? std::min(nonorth_lim, 0.33) : nonorth_lim);
                            if (implicit_wls && af_eff > mesh.faces.alpha[sf]) {
                                const double du_edge = (*vel_prev_ptrs[comp])[other] - (*vel_prev_ptrs[comp])[si];
                                b_i += mu_f * (af_eff - mesh.faces.alpha[sf]) * du_edge;
                            }

                            // Viscous Transpose + Divergence Trace Deferred Flux (damped on severely skewed/non-orth faces)
                            if (enable_visc_trans && use_ho_vt) {
                                const Vec3 gx_f = gux[pn] * (1.0 - beta) + gux[nb] * beta;
                                const Vec3 gy_f = guy[pn] * (1.0 - beta) + guy[nb] * beta;
                                const Vec3 gz_f = guz[pn] * (1.0 - beta) + guz[nb] * beta;
                                const double div_f = gx_f.x + gy_f.y + gz_f.z;
                                const double ft = (comp == 0)
                                    ? (gx_f.x * s_f.x + gy_f.x * s_f.y + gz_f.x * s_f.z - (2.0 / 3.0) * div_f * s_f.x)
                                    : (comp == 1)
                                        ? (gx_f.y * s_f.x + gy_f.y * s_f.y + gz_f.y * s_f.z - (2.0 / 3.0) * div_f * s_f.y)
                                        : (gx_f.z * s_f.x + gy_f.z * s_f.y + gz_f.z * s_f.z - (2.0 / 3.0) * div_f * s_f.z);
                                const double vt_w = (k_rat > 0.35) ? (1.0 / (1.0 + 0.5 * k_rat * k_rat)) : 1.0;
                                b_i += sgn * mu_f * vt_w * ft;
                            }
                        } else if (other >= 0) {
                            diag_unrel += mu_eff[si] * fluid_solid_wall_alpha(mesh, f, i, sgn);
                        } else {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                            const double mf = sgn * face_mass[sf];
                            const bool use_wf_face = (bt == BC_WALL_NOSLIP || bt == BC_MOVING_WALL) &&
                                                     tbuf.is_wall_cell[si] &&
                                                     (tcfg.wall_law == WALL_LAW_SPALDING_ALL_YPLUS) &&
                                                     (tcfg.model != TURB_LAMINAR);
                            const double mu_bnd = use_wf_face ? (mu_lam[si] + tbuf.wall_mu_t[si]) : mu_eff[si];
                            const double diff = mu_bnd * mesh.faces.alpha[sf];
                            if (bt == BC_INLET_VELOCITY) {
                                const double ubc = pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                diag_unrel += diff;
                                b_i += (diff - mf) * ubc;
                            } else if (bt == BC_WALL_NOSLIP || bt == BC_MOVING_WALL) {
                                const double ubc = (bt == BC_WALL_NOSLIP) ? 0.0 : pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                diag_unrel += diff;
                                b_i += diff * ubc;
                            } else if (bt == BC_OUTLET_PRESSURE) {
                                diag_unrel += std::max(mf, 0.0);
                                b_i -= std::min(mf, 0.0) * (*vel_prev_ptrs[comp])[si];
                            } else if (bt == BC_SYMMETRY) {
                                const double smag2 = std::max(norm2(s_f), 1e-30);
                                const double n_c = (comp == 0) ? s_f.x : (comp == 1 ? s_f.y : s_f.z);
                                const double coeff = mu_eff[si] * mesh.faces.alpha[sf] * (n_c * n_c / smag2);
                                diag_unrel += coeff;
                            }
                        }
                    }

                    const double diag_tot = std::max(diag_unrel, 1e-30);
                    const double diag_rel = diag_tot / alpha_u;
                    b_i += (diag_rel - diag_tot) * (*vel_prev_ptrs[comp])[si];
                    mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
                    rhs[si] = b_i;
                    if (comp == 0) { a_p_unrel[si].x = diag_tot; d_u[si].x = v_i / diag_rel; }
                    else if (comp == 1) { a_p_unrel[si].y = diag_tot; d_u[si].y = v_i / diag_rel; }
                    else { a_p_unrel[si].z = diag_tot; d_u[si].z = v_i / diag_rel; }
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) throw std::runtime_error("OpenMP failure in momentum assembly");

            const auto srep = dispatch_linear_solve(
                mesh, sparsity, mat, rhs, vel_prev_ptrs[comp], false, cfg, exec_cfg,
                std::min(lin_tol, 1e-8), fs_ctrl.mom_max_it, nullptr, fs_ctrl.mom_rel_drop
            );
            total_lin_iters += srep.iterations;
            vel_comps[comp] = srep.x;
        }
        ux = std::move(vel_comps[0]);
        uy = std::move(vel_comps[1]);
        uz = std::move(vel_comps[2]);

        // 3. PISO/SIMPLE All-Mach MPV Pressure-Correction Loop (Casulli-Zanolli psi term when psi > 0)
        for (int pass = 0; pass < n_piso; ++pass) {
            if (pass > 0) fill_p_grad(p, false, gp_pass);
            const std::vector<Vec3>& gp_now = (pass == 0) ? gp : gp_pass;

            std::atomic<bool> rc_failed{false};
            #pragma omp parallel for schedule(static) if (n_faces > 2048)
            for (int64_t f = 0; f < n_faces; ++f) {
                if (rc_failed.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const Vec3 s_f = mesh.farea(f);
                    if (nb >= 0) {
                        if (region[pn] != 0 || region[nb] != 0) { face_mass[sf] = 0.0; continue; }
                        const double beta = mesh.faces.beta[sf];
                        const Vec3 up{ux[pn], uy[pn], uz[pn]}, un{ux[nb], uy[nb], uz[nb]};
                        const Vec3 u_bar = up * (1.0 - beta) + un * beta;
                        const Vec3 gp_bar = gp_now[pn] * (1.0 - beta) + gp_now[nb] * beta;
                        const Vec3 d_bar_v = d_u[pn] * (1.0 - beta) + d_u[nb] * beta;
                        const Vec3 ap_bar_v = a_p_unrel[pn] * (1.0 - beta) + a_p_unrel[nb] * beta;
                        const double rho_f = rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta;
                        const double v_f = (1.0 - beta) * mesh.volume[pn] + beta * mesh.volume[nb];
                        const auto uf_t = ops::consistent_rhie_chow_face_velocity<double>(
                            ops::Vec3T<double>(u_bar), ops::Vec3T<double>(u_face_prev[sf]),
                            ops::Vec3T<double>(u_bar_prev[sf]), ops::Vec3T<double>(u_face_old_n[sf]),
                            ops::Vec3T<double>(u_bar_old_n[sf]),
                            directional_mobility(d_bar_v, s_f), mesh.faces.alpha[sf],
                            ops::Vec3T<double>(s_f), ops::Vec3T<double>(mesh.fdelta(f)),
                            p[nb] - p[pn], ops::Vec3T<double>(gp_bar), alpha_u, rho_f, v_f, dt_step,
                            directional_mobility(ap_bar_v, s_f) / alpha_u, has_transient
                        );
                        u_bar_curr[sf] = u_bar;
                        face_mass[sf] = rho_f * dot(Vec3{uf_t.x, uf_t.y, uf_t.z}, s_f);
                    } else if (region[pn] == 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        const auto bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                        if (bt == BC_INLET_VELOCITY) {
                            const auto& uv = pm.patches[static_cast<size_t>(pi)].u_val;
                            const Vec3 uin{uv[0], uv[1], uv[2]};
                            u_bar_curr[sf] = uin;
                            face_mass[sf] = rho_cell[pn] * dot(uin, s_f);
                        } else if (bt == BC_OUTLET_PRESSURE) {
                            const double pb = pm.patches[static_cast<size_t>(pi)].p_val;
                            const Vec3 up{ux[pn], uy[pn], uz[pn]};
                            const double d_dir = directional_mobility(d_u[pn], s_f);
                            const double dp_diss = d_dir * mesh.faces.alpha[sf] * ((pb - p[pn]) - dot(gp_now[pn], mesh.fdelta(f)));
                            u_bar_curr[sf] = up;
                            face_mass[sf] = rho_cell[pn] * (dot(up, s_f) - dp_diss);
                        } else {
                            face_mass[sf] = 0.0;
                        }
                    }
                } catch (...) {
                    rc_failed.store(true, std::memory_order_relaxed);
                }
            }
            if (rc_failed.load()) throw std::runtime_error("OpenMP failure in Rhie-Chow flux");

            std::fill(pmat.val.begin(), pmat.val.end(), 0.0);
            std::fill(prhs.begin(), prhs.end(), 0.0);
            std::atomic<bool> pmat_failed{false};
            #pragma omp parallel for schedule(static) if (n_cells > 1024)
            for (int64_t i = 0; i < n_cells; ++i) {
                if (pmat_failed.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                        pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                        continue;
                    }
                    double pdiag = (psi_cell[si] > 0.0) ? (mesh.volume[si] * psi_cell[si] / std::min(pseudo_dt, 1.0)) : 0.0;
                    double div_m = 0.0;
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk];
                        const size_t sf = static_cast<size_t>(f);
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        const int64_t other = (pn == i) ? nb : pn;
                        const Vec3 s_f = mesh.farea(f);
                        div_m += sgn * face_mass[sf];
                        if (other >= 0 && region[other] == 0) {
                            const double beta = mesh.faces.beta[sf];
                            const Vec3 d_bar_v = d_u[pn] * (1.0 - beta) + d_u[nb] * beta;
                            const double rho_f = rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta;
                            const double coeff = rho_f * directional_mobility(d_bar_v, s_f) * mesh.faces.alpha[sf];
                            pdiag += coeff;
                            if (!(pa.any_anchor && pa.is_anchor[static_cast<size_t>(other)] != 0)) {
                                pmat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -coeff;
                            }
                        } else if (other < 0) {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                                pdiag += rho_cell[si] * directional_mobility(d_u[si], s_f) * mesh.faces.alpha[sf];
                            }
                        }
                    }
                    pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = std::max(pdiag, 1e-30);
                    double time_drho = 0.0;
                    if (has_transient && psi_cell[si] > 0.0) {
                        time_drho = mesh.volume[si] * psi_cell[si] * (p[si] - p_old_n[si]) / dt_step;
                    }
                    prhs[si] = -(div_m + time_drho);
                } catch (...) {
                    pmat_failed.store(true, std::memory_order_relaxed);
                }
            }
            if (pmat_failed.load()) throw std::runtime_error("OpenMP failure in pmat assembly");

            if (!cached_p_amg || (pass == 0 && (outer == 5 || outer == 20 || (outer > 0 && outer % 50 == 0)))) {
                cached_p_amg = std::make_unique<linear::AMG>(pmat);
            }
            const auto prep = dispatch_linear_solve(
                mesh, sparsity, pmat, prhs, nullptr, true, cfg, exec_cfg,
                std::min(lin_tol, 1e-10), fs_ctrl.p_max_it, cached_p_amg.get(), fs_ctrl.p_rel_drop
            );
            ++pressure_solves;
            total_lin_iters += prep.iterations;
            std::vector<double> pcorr = prep.x;
            if (pa.any_anchor) project_component_zero_mean(pcorr, mesh.volume, pa);
            fill_p_grad(pcorr, true, gpc);

            #pragma omp parallel for schedule(static) if (n_cells > 2048)
            for (int64_t ii = 0; ii < n_cells; ++ii) {
                const size_t i = static_cast<size_t>(ii);
                if (region[i] != 0) continue;
                p[i] += alpha_p * pcorr[i];
                ux[i] -= d_u[i].x * gpc[i].x;
                uy[i] -= d_u[i].y * gpc[i].y;
                uz[i] -= d_u[i].z * gpc[i].z;
            }
            #pragma omp parallel for schedule(static) if (n_faces > 2048)
            for (int64_t f = 0; f < n_faces; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const Vec3 s_f = mesh.farea(f);
                if (nb >= 0 && region[pn] == 0 && region[nb] == 0) {
                    const double beta = mesh.faces.beta[sf];
                    const Vec3 d_bar_v = d_u[pn] * (1.0 - beta) + d_u[nb] * beta;
                    const double rho_f = rho_cell[pn] * (1.0 - beta) + rho_cell[nb] * beta;
                    const double coeff = rho_f * directional_mobility(d_bar_v, s_f) * mesh.faces.alpha[sf];
                    face_mass[sf] -= coeff * (pcorr[nb] - pcorr[pn]);
                } else if (nb < 0 && region[pn] == 0) {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                        const double coeff = rho_cell[pn] * directional_mobility(d_u[pn], s_f) * mesh.faces.alpha[sf];
                        face_mass[sf] += coeff * pcorr[pn];
                    }
                }
                if (pass == n_piso - 1) {
                    // Use corrected face velocity everywhere: prevents exponential non-orth checkerboard growth (BS-12)
                    // while preserving steady mass balance (FAIR-01) and transient old-time Rhie-Chow consistency (BS-04).
                    snapshot_corrected_face_vel(mesh, pm, region, ux, uy, uz, rho_cell, face_mass, u_bar_curr, u_face_prev, u_bar_prev, f);
                }
            }
        }

        // 4. Solve Turbulence Transport Equations (1-, 2-, 3-, 4-, or 7-Equation Models)
        turb::solve_turbulence_equations_step(
            mesh, sparsity, pm, region, face_mass, tbuf, tcfg,
            k_init, w_init, nu_init, alpha_tb, dt_step, has_transient, rho_cell,
            tb1_old_n, tb2_old_n, turb1, turb2, turb_extra, cfg, exec_cfg, total_lin_iters, &turb_mat
        );

        // 5. Optional Energy Equation (including Dp/Dt + tau : grad(u) + Jayatilleke thermal wall law)
        if (cfg.enable_energy != 0 && t_io) {
            fill_p_grad(p, false, gp_pass);
            solve_energy_equation(
                mesh, sparsity, pm, region, ux, uy, uz, p, p_old_n, t_old_n,
                face_mass, rho_cell, cp_cell, kap_eff, mu_eff, gux, guy, guz, gp_pass,
                tbuf.is_wall_cell, tbuf.wall_h_eff, has_transient, dt_step, alpha_t,
                cfg, exec_cfg, thermo_cfg, temp, total_lin_iters
            );
        }

        // 6. Optional Anderson Acceleration with Block-Scaled (U, p[, T]) Vector
        const bool energy_active = (cfg.enable_energy != 0 && t_io != nullptr);
        if (cfg.anderson_m > 0) {
            apply_flow_ex_anderson(anderson, region, cfg.rho, energy_active, ux_prev, uy_prev, uz_prev, p_prev, t_prev, ux, uy, uz, p, temp);
        }

        const OuterResidualStats stats = compute_outer_residuals(
            mesh, region, has_fluid_cells, cfg.rho, tol_rel,
            ux, uy, uz, p, temp, ux_prev, uy_prev, uz_prev, p_prev, t_prev, face_mass, cfg.enable_energy != 0
        );
        res_u = stats.res_u; res_p = stats.res_p; res_t = stats.res_t;
        if (sub == n_sub - 1) outer_done = outer + 1;
        if (div_guard.is_diverged(outer, region, stats.all_finite, res_u, ux, uy, uz, p, temp, energy_active, has_transient)) {
            if (!has_transient && div_guard.rollback_count < 2 && div_guard.has_valid_prev) {
                div_guard.restore(ux, uy, uz, p, temp, turb1, turb2, rho_cell, face_mass, &u_face_prev, &u_bar_prev);
                anderson.reset(); cached_p_amg.reset();
                alpha_u = std::max(0.1, 0.5 * alpha_u); alpha_p = std::max(0.05, 0.5 * alpha_p); nonorth_lim = std::min(nonorth_lim, 0.25);
                ++div_guard.rollback_count;
                break;
            }
            outer_done = outer + 1;
            div_guard.restore(ux, uy, uz, p, temp, turb1, turb2, rho_cell, face_mass, nullptr, nullptr);
            write_flow_ex_outputs(mesh, ux, uy, uz, p, temp, turb1, turb2, rho_cell, face_mass, u_io, p_io, t_io, turb_io, rho_io, face_mass_out);
            const auto t_div = std::chrono::steady_clock::now();
            *report_out = SolverReportC{};
            report_out->status = CFD_SOLVER_DIVERGED; report_out->iterations = outer_done; report_out->converged = 0;
            report_out->pressure_solves = pressure_solves; report_out->n_seg0_fast = mesh.n_seg0(); report_out->n_seg1_corr = mesh.n_seg1();
            report_out->residual_u = res_u; report_out->residual_p = res_p; report_out->residual_t = res_t;
            report_out->linear_iters_total = total_lin_iters; report_out->aa_steps_accepted = anderson.accepted_steps;
            report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t_div - t0).count();
            return CFD_SOLVER_DIVERGED;
        }
        div_guard.snapshot(ux, uy, uz, p, temp, turb1, turb2, rho_cell, face_mass, u_face_prev, u_bar_prev);
        fs_ctrl.update(outer, res_u, res_p, tol_rel);
        const bool step_conv = std::isfinite(res_u) && std::isfinite(res_p) &&
            res_u < tol_rel && res_p < tol_rel && (!cfg.enable_energy || (std::isfinite(res_t) && res_t < tol_rel));
        if (!has_transient && outer >= 2 && step_conv) { converged = true; step_diverged = true; break; }
        if (has_transient) {
            converged = step_conv;
            ux_old_n = ux; uy_old_n = uy; uz_old_n = uz; p_old_n = p; t_old_n = temp;
            tb1_old_n = turb1; tb2_old_n = turb2; turb_extra.advance_old_time(tcfg);
            u_face_old_n = u_face_prev; u_bar_old_n = u_bar_prev;
        }
        } // sub-step loop
    }

    max_cont_err = 0.0;
    mass_imb = 0.0;
    for (int64_t i = 0; i < n_cells; ++i) {
        if (region[static_cast<size_t>(i)] != 0) continue;
        double div_m = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            div_m += static_cast<double>(mesh.cell_faces.signs[sk]) * face_mass[static_cast<size_t>(mesh.cell_faces.faces[sk])];
        }
        max_cont_err = std::max(max_cont_err, std::abs(div_m));
        mass_imb += div_m;
    }

    write_flow_ex_outputs(mesh, ux, uy, uz, p, temp, turb1, turb2, rho_cell, face_mass, u_io, p_io, t_io, turb_io, rho_io, face_mass_out);

    const auto t1 = std::chrono::steady_clock::now();
    *report_out = SolverReportC{};
    report_out->status = CFD_SOLVER_OK;
    report_out->iterations = outer_done;
    report_out->converged = converged ? 1 : 0;
    report_out->pressure_solves = pressure_solves;
    report_out->n_seg0_fast = mesh.n_seg0();
    report_out->n_seg1_corr = mesh.n_seg1();
    report_out->residual_u = res_u;
    report_out->residual_p = res_p;
    report_out->residual_t = res_t;
    report_out->max_continuity_err = max_cont_err;
    report_out->mass_imbalance = std::abs(mass_imb);
    report_out->linear_iters_total = total_lin_iters;
    report_out->aa_steps_accepted = anderson.accepted_steps;
    report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
