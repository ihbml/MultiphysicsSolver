#include "cfd_solver_abi.h"
#include "opt_helmholtz_gcmma.hpp"
#include "opt_shape_adjoint.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

double compute_peclet_leakage_ratio(
    const cfd_solver::opt::OptMeshView<double>& mesh,
    const std::vector<double>& U,
    const std::vector<double>& gamma_bar) {
    double u_in_max = 0.0;
    for (const auto& p : mesh.patches) {
        if (p.bc_type == BC_INLET_VELOCITY) {
            const double umag = std::sqrt(p.u_val[0] * p.u_val[0] +
                                          p.u_val[1] * p.u_val[1] +
                                          p.u_val[2] * p.u_val[2]);
            u_in_max = std::max(u_in_max, umag);
        }
    }
    if (u_in_max <= 1e-12) u_in_max = 1.0;

    double u_solid_max = 0.0;
    for (int c = 0; c < mesh.n_cells; ++c) {
        if (gamma_bar[c] < 0.05) {
            const double ux = U[5 * c + 0];
            const double uy = U[5 * c + 1];
            const double uz = U[5 * c + 2];
            const double umag = std::sqrt(ux * ux + uy * uy + uz * uz);
            u_solid_max = std::max(u_solid_max, umag);
        }
    }
    return u_solid_max / u_in_max;
}

}  // namespace

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_opt_brinkman_eval(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,
    const SolverOptBrinkmanConfigC* cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* dJ_dgamma_bar_out,
    SolverOptReportC* report_out) {
    try {
        if (!gamma_bar || !cfg || !u_io || !p_io || !t_io || !report_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        std::memset(report_out, 0, sizeof(SolverOptReportC));
        const auto t0 = std::chrono::steady_clock::now();

        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        const int nc = mesh.n_cells;

        std::vector<double> gb(gamma_bar, gamma_bar + nc);
        std::vector<double> U(5 * nc);
        for (int c = 0; c < nc; ++c) {
            U[5 * c + 0] = u_io[3 * c + 0];
            U[5 * c + 1] = u_io[3 * c + 1];
            U[5 * c + 2] = u_io[3 * c + 2];
            U[5 * c + 3] = p_io[c];
            U[5 * c + 4] = t_io[c];
        }

        cfd_solver::opt::PrimalSolveStats p_stats{};
        const bool p_ok = cfd_solver::opt::solve_coupled_primal(mesh, gb, *cfg, U, p_stats);

        for (int c = 0; c < nc; ++c) {
            u_io[3 * c + 0] = U[5 * c + 0];
            u_io[3 * c + 1] = U[5 * c + 1];
            u_io[3 * c + 2] = U[5 * c + 2];
            p_io[c] = U[5 * c + 3];
            t_io[c] = U[5 * c + 4];
        }

        cfd_solver::opt::ObjectiveEval<double> obj;
        cfd_solver::opt::eval_objective_and_partials(mesh, U, *cfg, obj);

        report_out->status = CFD_SOLVER_OK;
        report_out->primal_converged = p_ok ? 1 : 0;
        report_out->newton_iters = p_stats.newton_iters;
        report_out->gmres_iters_total = p_stats.gmres_iters;
        report_out->primal_res_rel = p_stats.rel_res;
        report_out->objective = obj.value;
        report_out->pressure_drop_pa = obj.dp_pa;
        report_out->t_mean_k = obj.t_mean_k;
        report_out->t_ks_k = obj.t_ks_k;
        report_out->max_solid_vel_ratio = compute_peclet_leakage_ratio(mesh, U, gb);

        if (cfg->solve_adjoint != 0 && dJ_dgamma_bar_out) {
            std::vector<double> grad;
            cfd_solver::opt::AdjointSolveStats a_stats{};
            const bool a_ok = cfd_solver::opt::solve_coupled_discrete_adjoint(
                mesh, U, gb, *cfg, obj, grad, a_stats);
            for (int c = 0; c < nc; ++c) dJ_dgamma_bar_out[c] = grad[c];
            report_out->adjoint_converged = a_ok ? 1 : 0;
            report_out->adjoint_res_rel = a_stats.rel_res;
            report_out->gmres_iters_total += a_stats.gmres_iters;
        }

        const auto t1 = std::chrono::steady_clock::now();
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_helmholtz_forward(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* x_in,
    const int32_t* non_design_mask,
    const SolverOptHelmholtzConfigC* cfg,
    double* gamma_tilde_out,
    double* gamma_bar_out,
    int32_t* cg_iters_out) {
    try {
        if (!x_in || !cfg || !gamma_tilde_out || !gamma_bar_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, 0, nullptr);
        cfd_solver::opt::FvmHelmholtzOperator op;
        op.build(mesh, cfg->r_filter);

        std::vector<double> xv(x_in, x_in + mesh.n_cells);
        std::vector<double> gt, gb;
        int iters = 0;
        cfd_solver::opt::apply_helmholtz_heaviside_forward(
            op, xv, non_design_mask, *cfg, gt, gb, &iters);
        std::copy(gt.begin(), gt.end(), gamma_tilde_out);
        std::copy(gb.begin(), gb.end(), gamma_bar_out);
        if (cg_iters_out) *cg_iters_out = iters;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_helmholtz_adjoint(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* gamma_tilde_in,
    const double* v_gamma_bar_in,
    const int32_t* non_design_mask,
    const SolverOptHelmholtzConfigC* cfg,
    double* dJ_dx_out,
    int32_t* cg_iters_out) {
    try {
        if (!gamma_tilde_in || !v_gamma_bar_in || !cfg || !dJ_dx_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, 0, nullptr);
        cfd_solver::opt::FvmHelmholtzOperator op;
        op.build(mesh, cfg->r_filter);

        std::vector<double> gt(gamma_tilde_in, gamma_tilde_in + mesh.n_cells);
        std::vector<double> vb(v_gamma_bar_in, v_gamma_bar_in + mesh.n_cells);
        std::vector<double> dx;
        int iters = 0;
        cfd_solver::opt::apply_helmholtz_heaviside_adjoint(
            op, gt, vb, non_design_mask, *cfg, dx, &iters);
        std::copy(dx.begin(), dx.end(), dJ_dx_out);
        if (cg_iters_out) *cg_iters_out = iters;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_gcmma_subsolve(
    int32_t n,
    int32_t m,
    const double* xval,
    const double* xmin,
    const double* xmax,
    const double* low,
    const double* upp,
    const double* alfa,
    const double* beta,
    double f0val,
    const double* df0dx,
    const double* fval,
    const double* dfdx,
    double raa0,
    const double* raa,
    double a0,
    const double* a,
    const double* c,
    const double* d,
    double epsimin,
    double* x_new_out,
    double* f0_approx_out,
    double* fi_approx_out,
    double* w_factor_out,
    int32_t* newton_iters_out) {
    try {
        if (n <= 0 || m < 0 || !xval || !xmin || !xmax || !low || !upp || !alfa || !beta ||
            !df0dx || !x_new_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (m > 0 && (!fval || !dfdx || !raa || !a || !c || !d)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        const int nit = cfd_solver::opt::gcmma_subsolve_impl(
            n, m, xval, xmin, xmax, low, upp, alfa, beta,
            f0val, df0dx, fval, dfdx, raa0, raa, a0, a, c, d,
            (epsimin > 0.0) ? epsimin : 1e-7,
            x_new_out, f0_approx_out, fi_approx_out, w_factor_out);
        if (newton_iters_out) *newton_iters_out = nit;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_verify_complex_step(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* x_in,
    const int32_t* non_design_mask,
    const SolverOptHelmholtzConfigC* helm_cfg,
    const SolverOptBrinkmanConfigC* brink_cfg,
    int32_t n_probes,
    const int32_t* probe_cells,
    double* grad_adj_out,
    double* grad_cs_out,
    double* max_rel_err_out,
    double* max_abs_err_out) {
    try {
        if (!x_in || !helm_cfg || !brink_cfg || n_probes <= 0 || !probe_cells ||
            !max_rel_err_out || !max_abs_err_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        using Cplx = std::complex<double>;
        constexpr double kHcs = 1e-30;

        const auto mesh = cfd_solver::opt::build_opt_mesh_view(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, n_patches, patches);
        const int nc = mesh.n_cells;
        cfd_solver::opt::FvmHelmholtzOperator helm_op;
        helm_op.build(mesh, helm_cfg->r_filter);

        // 1. Real forward chain + exact discrete adjoint + exact pullback.
        std::vector<double> xv(x_in, x_in + nc);
        std::vector<double> gt, gb;
        cfd_solver::opt::apply_helmholtz_heaviside_forward(
            helm_op, xv, non_design_mask, *helm_cfg, gt, gb);

        std::vector<double> U_real(5 * nc, 0.0);
        for (int c = 0; c < nc; ++c) U_real[5 * c + 4] = brink_cfg->t_ref;
        cfd_solver::opt::PrimalSolveStats p_stats{};
        if (!cfd_solver::opt::solve_coupled_primal(mesh, gb, *brink_cfg, U_real, p_stats)) {
            return CFD_SOLVER_INVARIANT_VIOLATED;
        }

        cfd_solver::opt::ObjectiveEval<double> obj_real;
        cfd_solver::opt::eval_objective_and_partials(mesh, U_real, *brink_cfg, obj_real);
        std::vector<double> dJ_dgb;
        cfd_solver::opt::AdjointSolveStats a_stats{};
        if (!cfd_solver::opt::solve_coupled_discrete_adjoint(
                mesh, U_real, gb, *brink_cfg, obj_real, dJ_dgb, a_stats)) {
            return CFD_SOLVER_INVARIANT_VIOLATED;
        }
        std::vector<double> dJ_dx;
        cfd_solver::opt::apply_helmholtz_heaviside_adjoint(
            helm_op, gt, dJ_dgb, non_design_mask, *helm_cfg, dJ_dx);

        // 2. Complex-step full chain per probe cell.
        const auto cmesh = mesh.cast_scalar<Cplx>();
        const bool use_h = (helm_cfg->use_heaviside != 0) && (helm_cfg->beta > 0.0);
        const double cg_tol = (helm_cfg->cg_tol > 0.0) ? helm_cfg->cg_tol : 1e-14;

        double max_rel = 0.0;
        double max_abs = 0.0;
        for (int p = 0; p < n_probes; ++p) {
            const int cell = probe_cells[p];
            if (cell < 0 || cell >= nc) {
                throw std::invalid_argument("probe cell index out of range");
            }
            std::vector<Cplx> xc(nc);
            for (int i = 0; i < nc; ++i) {
                double base = xv[i];
                if (non_design_mask && non_design_mask[i] == 1) base = 1.0;
                else if (non_design_mask && non_design_mask[i] == 2) base = 0.0;
                const double im = (i == cell && (!non_design_mask || non_design_mask[i] == 0))
                                      ? kHcs
                                      : 0.0;
                xc[i] = Cplx(base, im);
            }
            std::vector<Cplx> gtc, gbc(nc);
            if (helm_cfg->r_filter > 0.0) {
                helm_op.forward_complex(xc, gtc, cg_tol, helm_cfg->max_cg_iters);
            } else {
                gtc = xc;
            }
            for (int i = 0; i < nc; ++i) {
                if (non_design_mask && non_design_mask[i] == 1) {
                    gbc[i] = Cplx(1.0, 0.0);
                } else if (non_design_mask && non_design_mask[i] == 2) {
                    gbc[i] = Cplx(0.0, 0.0);
                } else {
                    gbc[i] = use_h ? cfd_solver::opt::heaviside_project(gtc[i], helm_cfg->beta, helm_cfg->eta)
                                   : gtc[i];
                }
            }
            std::vector<Cplx> Uc(5 * nc);
            for (int i = 0; i < 5 * nc; ++i) Uc[i] = Cplx(U_real[i], 0.0);
            cfd_solver::opt::PrimalSolveStats c_stats{};
            cfd_solver::opt::solve_coupled_primal(cmesh, gbc, *brink_cfg, Uc, c_stats);

            cfd_solver::opt::ObjectiveEval<Cplx> obj_c;
            cfd_solver::opt::eval_objective_and_partials(cmesh, Uc, *brink_cfg, obj_c);

            const double g_cs = obj_c.value.imag() / kHcs;
            const double g_adj = dJ_dx[cell];
            const double abs_err = std::abs(g_adj - g_cs);
            const double rel_err = abs_err / std::max({std::abs(g_cs), std::abs(g_adj), 1e-12});
            if (grad_adj_out) grad_adj_out[p] = g_adj;
            if (grad_cs_out) grad_cs_out[p] = g_cs;
            max_abs = std::max(max_abs, abs_err);
            max_rel = std::max(max_rel, rel_err);
        }
        *max_rel_err_out = max_rel;
        *max_abs_err_out = max_abs;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_shape_eval(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* face_offsets,
    const int64_t* face_nodes,
    const int64_t* owner,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,
    const SolverOptBrinkmanConfigC* cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* dJ_dverts_out,
    double* min_cell_vol_out,
    SolverOptReportC* report_out) {
    try {
        if (!verts_xyz || !face_offsets || !face_nodes || !owner || !neighbour ||
            !cfg || !u_io || !p_io || !t_io || !report_out || n_verts <= 0 || n_cells <= 0) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        std::memset(report_out, 0, sizeof(SolverOptReportC));
        const auto t0 = std::chrono::steady_clock::now();

        std::vector<double> xv(verts_xyz, verts_xyz + 3 * n_verts);
        double min_vol = 0.0;
        cfd_solver::opt::OptMeshView<double> mesh;
        try {
            mesh = cfd_solver::opt::build_opt_mesh_from_vertices<double>(
                n_verts, xv, n_cells, n_faces, face_offsets, face_nodes,
                owner, neighbour, n_patches, patches, &min_vol);
        } catch (const std::domain_error&) {
            if (min_cell_vol_out) *min_cell_vol_out = min_vol;
            report_out->status = CFD_SOLVER_OK;
            report_out->primal_converged = 0;
            report_out->adjoint_converged = 0;
            report_out->elapsed_ms =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            return CFD_SOLVER_OK;
        }
        if (min_cell_vol_out) *min_cell_vol_out = min_vol;

        const int nc = mesh.n_cells;
        std::vector<double> gb(nc, 1.0);
        if (gamma_bar) std::copy(gamma_bar, gamma_bar + nc, gb.begin());

        std::vector<double> U(5 * nc);
        for (int c = 0; c < nc; ++c) {
            U[5 * c + 0] = u_io[3 * c + 0];
            U[5 * c + 1] = u_io[3 * c + 1];
            U[5 * c + 2] = u_io[3 * c + 2];
            U[5 * c + 3] = p_io[c];
            U[5 * c + 4] = t_io[c];
        }

        cfd_solver::opt::PrimalSolveStats p_stats{};
        const bool p_ok = cfd_solver::opt::solve_coupled_primal(mesh, gb, *cfg, U, p_stats);

        for (int c = 0; c < nc; ++c) {
            u_io[3 * c + 0] = U[5 * c + 0];
            u_io[3 * c + 1] = U[5 * c + 1];
            u_io[3 * c + 2] = U[5 * c + 2];
            p_io[c] = U[5 * c + 3];
            t_io[c] = U[5 * c + 4];
        }

        cfd_solver::opt::ObjectiveEval<double> obj;
        cfd_solver::opt::eval_objective_and_partials(mesh, U, *cfg, obj);

        report_out->status = CFD_SOLVER_OK;
        report_out->primal_converged = p_ok ? 1 : 0;
        report_out->newton_iters = p_stats.newton_iters;
        report_out->gmres_iters_total = p_stats.gmres_iters;
        report_out->primal_res_rel = p_stats.rel_res;
        report_out->objective = obj.value;
        report_out->pressure_drop_pa = obj.dp_pa;
        report_out->t_mean_k = obj.t_mean_k;
        report_out->t_ks_k = obj.t_ks_k;
        report_out->max_solid_vel_ratio = compute_peclet_leakage_ratio(mesh, U, gb);

        if (p_ok && cfg->solve_adjoint != 0 && dJ_dverts_out) {
            std::vector<double> dJ_dgb, psi;
            cfd_solver::opt::AdjointSolveStats a_stats{};
            const bool a_ok = cfd_solver::opt::solve_coupled_discrete_adjoint(
                mesh, U, gb, *cfg, obj, dJ_dgb, a_stats, &psi);
            report_out->adjoint_converged = a_ok ? 1 : 0;
            report_out->adjoint_res_rel = a_stats.rel_res;
            report_out->gmres_iters_total += a_stats.gmres_iters;
            if (a_ok) {
                std::vector<double> dJ_dX;
                cfd_solver::opt::compute_shape_gradient_spad(
                    n_verts, verts_xyz, n_cells, n_faces, face_offsets, face_nodes,
                    owner, neighbour, n_patches, patches, U, psi, gb, *cfg, dJ_dX);
                std::copy(dJ_dX.begin(), dJ_dX.end(), dJ_dverts_out);
            }
        }

        report_out->elapsed_ms =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_opt_shape_verify_complex_step(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* face_offsets,
    const int64_t* face_nodes,
    const int64_t* owner,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,
    const SolverOptBrinkmanConfigC* cfg,
    int32_t n_probes,
    const int32_t* probe_dofs,
    double* grad_adj_out,
    double* grad_cs_out,
    double* max_rel_err_out,
    double* max_abs_err_out) {
    try {
        if (!verts_xyz || !face_offsets || !face_nodes || !owner || !neighbour || !cfg ||
            n_probes <= 0 || !probe_dofs || !max_rel_err_out || !max_abs_err_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        using Cplx = std::complex<double>;
        constexpr double kHcs = 1e-30;

        const int64_t nv3 = 3 * n_verts;
        std::vector<double> xv(verts_xyz, verts_xyz + nv3);
        const auto mesh = cfd_solver::opt::build_opt_mesh_from_vertices<double>(
            n_verts, xv, n_cells, n_faces, face_offsets, face_nodes,
            owner, neighbour, n_patches, patches);
        const int nc = mesh.n_cells;
        std::vector<double> gb(nc, 1.0);
        if (gamma_bar) std::copy(gamma_bar, gamma_bar + nc, gb.begin());

        std::vector<double> U_real(5 * nc, 0.0);
        for (int c = 0; c < nc; ++c) U_real[5 * c + 4] = cfg->t_ref;
        cfd_solver::opt::PrimalSolveStats p_stats{};
        if (!cfd_solver::opt::solve_coupled_primal(mesh, gb, *cfg, U_real, p_stats)) {
            return CFD_SOLVER_INVARIANT_VIOLATED;
        }

        cfd_solver::opt::ObjectiveEval<double> obj_real;
        cfd_solver::opt::eval_objective_and_partials(mesh, U_real, *cfg, obj_real);
        std::vector<double> dJ_dgb, psi;
        cfd_solver::opt::AdjointSolveStats a_stats{};
        if (!cfd_solver::opt::solve_coupled_discrete_adjoint(
                mesh, U_real, gb, *cfg, obj_real, dJ_dgb, a_stats, &psi)) {
            return CFD_SOLVER_INVARIANT_VIOLATED;
        }
        std::vector<double> dJ_dX;
        cfd_solver::opt::compute_shape_gradient_spad(
            n_verts, verts_xyz, n_cells, n_faces, face_offsets, face_nodes,
            owner, neighbour, n_patches, patches, U_real, psi, gb, *cfg, dJ_dX);

        std::vector<Cplx> gbc(nc);
        for (int c = 0; c < nc; ++c) gbc[c] = Cplx(gb[c], 0.0);

        double max_rel = 0.0, max_abs = 0.0;
        for (int p = 0; p < n_probes; ++p) {
            const int dof = probe_dofs[p];
            if (dof < 0 || dof >= nv3) throw std::invalid_argument("probe_dof out of range");
            std::vector<Cplx> xc(static_cast<size_t>(nv3));
            for (int64_t i = 0; i < nv3; ++i) {
                xc[static_cast<size_t>(i)] = Cplx(verts_xyz[i], (i == dof) ? kHcs : 0.0);
            }
            const auto cmesh = cfd_solver::opt::build_opt_mesh_from_vertices<Cplx>(
                n_verts, xc, n_cells, n_faces, face_offsets, face_nodes,
                owner, neighbour, n_patches, patches);
            std::vector<Cplx> Uc(5 * nc);
            for (int i = 0; i < 5 * nc; ++i) Uc[i] = Cplx(U_real[i], 0.0);
            cfd_solver::opt::PrimalSolveStats c_stats{};
            cfd_solver::opt::solve_coupled_primal(cmesh, gbc, *cfg, Uc, c_stats);

            cfd_solver::opt::ObjectiveEval<Cplx> obj_c;
            cfd_solver::opt::eval_objective_and_partials(cmesh, Uc, *cfg, obj_c);

            const double g_cs = obj_c.value.imag() / kHcs;
            const double g_adj = dJ_dX[static_cast<size_t>(dof)];
            const double abs_err = std::abs(g_adj - g_cs);
            const double rel_err = abs_err / std::max({std::abs(g_cs), std::abs(g_adj), 1e-12});
            if (grad_adj_out) grad_adj_out[p] = g_adj;
            if (grad_cs_out) grad_cs_out[p] = g_cs;
            max_abs = std::max(max_abs, abs_err);
            max_rel = std::max(max_rel, rel_err);
        }
        *max_rel_err_out = max_rel;
        *max_abs_err_out = max_abs;
        return CFD_SOLVER_OK;
    } catch (const std::invalid_argument&) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    } catch (const std::exception&) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

}  // extern "C"
