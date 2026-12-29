#include "coupled_assembly.hpp"
#include "coupled_preconditioners.hpp"
#include "krylov_advanced.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

namespace {

// Potential-flow Hybrid Laplace Initialization: solve lap(Phi) = 0 with
// Neumann inflow flux u_in . n and Dirichlet outlet Phi = 0, then set u^(0) = grad(Phi).
// Only invoked for exact zero cold-start open-duct domains; falls back silently to zero.
inline void try_hybrid_laplace_init(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const PressureAnchorState& pa,
    const ops::WlsStencilCache& wls_p,
    std::vector<Vec3>& gp_buf,
    std::vector<double>& ux,
    std::vector<double>& uy,
    std::vector<double>& uz
) {
    bool has_inlet_vel = false;
    bool has_outlet_p = false;
    bool all_outlets_zero_p = true;
    double u_in_max = 0.0;
    for (const auto& bc : pm.patches) {
        if (bc.num_faces <= 0) continue;
        if (bc.bc_type == BC_INLET_VELOCITY) {
            const double um = norm(Vec3{bc.u_val[0], bc.u_val[1], bc.u_val[2]});
            if (um > 0.0 && std::isfinite(um)) {
                has_inlet_vel = true;
                u_in_max = std::max(u_in_max, um);
            }
        } else if (bc.bc_type == BC_OUTLET_PRESSURE) {
            has_outlet_p = true;
            if (bc.p_val != 0.0) all_outlets_zero_p = false;
        }
    }
    if (!has_inlet_vel || !has_outlet_p || !(u_in_max > 0.0)) return;

    try {
        const int64_t n_cells = mesh.n_cells;
        linear::CSR<double> a_lap = sparsity.create_zero_matrix();
        std::vector<double> b_lap(static_cast<size_t>(n_cells), 0.0);

        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            const int dpos = sparsity.diag_pos[si];
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                a_lap.val[static_cast<size_t>(dpos)] = 1.0;
                continue;
            }
            double diag = 0.0;
            double rhs = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const double alpha_f = mesh.faces.alpha[sf];
                if (other >= 0) {
                    if (region[static_cast<size_t>(other)] != 0) continue;
                    diag += alpha_f;
                    a_lap.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] -= alpha_f;
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi < 0) continue;
                    const auto& bc = pm.patches[static_cast<size_t>(pi)];
                    if (bc.bc_type == BC_OUTLET_PRESSURE) {
                        diag += alpha_f;
                    } else if (bc.bc_type == BC_INLET_VELOCITY) {
                        const Vec3 u_in{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                        const Vec3 s_out = mesh.farea(f) * sign;
                        // div(grad(Phi)) = 0 => sum_{int/out} alpha_f (Phi_i - Phi_n) = sum_{in} u_in . s_out
                        rhs += dot(u_in, s_out);
                    }
                }
            }
            if (diag <= 1e-30) {
                a_lap.val[static_cast<size_t>(dpos)] = 1.0;
                b_lap[si] = 0.0;
            } else {
                a_lap.val[static_cast<size_t>(dpos)] = diag;
                b_lap[si] = rhs;
            }
        }

        const linear::AMG amg_lap(a_lap);
        const auto rep = linear::solve_fgmres_amg(a_lap, b_lap, amg_lap, 1e-4, 30, 15, 0.0);
        if (!rep.converged || !is_all_finite(rep.x)) return;

        if (all_outlets_zero_p) {
            ops::compute_gradients_wls_cached(wls_p, rep.x, gp_buf);
        } else {
            gp_buf = ops::compute_gradients_wls(mesh, rep.x, [&](int64_t f, double pv, double& ov) {
                const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
                if (pi < 0) return ops::ScalarBcKind::internal;
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_OUTLET_PRESSURE) {
                    ov = 0.0;
                    return ops::ScalarBcKind::dirichlet;
                }
                if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
                if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
                ov = pv;
                return ops::ScalarBcKind::neumann_zero;
            }, region.data(), 0, ops::ScalarBcKind::neumann_zero);
        }

        const double max_allowed = 50.0 * u_in_max;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) continue;
            const Vec3 g = gp_buf[si];
            if (!std::isfinite(g.x) || !std::isfinite(g.y) || !std::isfinite(g.z) || norm(g) > max_allowed) {
                return;
            }
        }
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) continue;
            ux[si] = gp_buf[si].x;
            uy[si] = gp_buf[si].y;
            uz[si] = gp_buf[si].z;
        }
    } catch (...) {
        // Silent fallback to zero initialization
    }
}

// One-shot well-balanced hydrostatic pressure Poisson initializer:
//   div(grad p) = div(b)  <=>  sum_f alpha_f (p_nb - p_pn) = sum_f alpha_f B_ij
// Eliminates spurious startup shocks on cold-start stratified buoyancy cavities.
template <int B>
inline void try_hydrostatic_pressure_init(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const PressureAnchorState& pa,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& temp,
    std::vector<double>& p,
    CoupledAssemblyWorkspace<B>& ws
) {
    if constexpr (B != 5) return;
    if (cfg.beta_thermal == 0.0) return;
    for (const auto& bc : pm.patches) {
        if (bc.num_faces <= 0) continue;
        if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_OUTLET_PRESSURE) return;
    }
    try {
        ops::compute_gradients_wls_cached(ws.wls_t, temp, ws.gt);
        compute_wb_driving_state<B>(
            mesh, pm, region, cfg, ws.wls_p_wb, p, temp, &ws.gt,
            ux, uy, uz, ws.b_work_f, ws.phi_f, ws.gstar
        );
        const int64_t n_cells = mesh.n_cells;
        linear::CSR<double> a_hyd = sparsity.create_zero_matrix();
        std::vector<double> b_hyd(static_cast<size_t>(n_cells), 0.0);
        double sum_diag = 0.0;
        int cnt_diag = 0;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) continue;
            double diag = 0.0;
            double rhs = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const int64_t other = (pn == i) ? nb : pn;
                if (region[static_cast<size_t>(other)] != 0) continue;
                const double alpha_f = mesh.faces.alpha[sf];
                diag += alpha_f;
                if (!(pa.any_anchor && pa.is_anchor[static_cast<size_t>(other)] != 0)) {
                    a_hyd.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] -= alpha_f;
                }
                const double b_out = (pn == i) ? ws.b_work_f[sf] : -ws.b_work_f[sf];
                rhs -= alpha_f * b_out;
            }
            const double d_final = std::max(diag, 1e-30);
            a_hyd.val[static_cast<size_t>(sparsity.diag_pos[si])] = d_final;
            b_hyd[si] = rhs;
            sum_diag += d_final;
            ++cnt_diag;
        }
        if (cnt_diag == 0) return;
        const double pin_diag = sum_diag / cnt_diag;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                a_hyd.val[static_cast<size_t>(sparsity.diag_pos[si])] = pin_diag;
                b_hyd[si] = 0.0;
            }
        }
        if (tree_max_abs(b_hyd) <= 1e-30) return;
        const linear::AMG amg_hyd(a_hyd);
        const auto rep = linear::solve_fgmres_amg(a_hyd, b_hyd, amg_hyd, 1e-13, 80, 20, 0.0);
        if (!rep.converged || !is_all_finite(rep.x)) return;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            p[si] = (region[si] == 0) ? rep.x[si] : 0.0;
        }
        if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);
    } catch (...) {
        // Silent fallback to zero pressure initialization
    }
}

template <int B>
int32_t run_coupled_impl_b(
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
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg_in,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    SolverConfigC cfg = cfg_in;
    if constexpr (B == 5) {
        cfg.enable_energy = 1;
    }

    if (!(cfg.rho > 0.0) || !(cfg.mu > 0.0) || !std::isfinite(cfg.rho) || !std::isfinite(cfg.mu)) {
        throw std::invalid_argument("rho and mu must be positive finite");
    }
    if constexpr (B == 5) {
        if (!(cfg.cp > 0.0) || !(cfg.kappa > 0.0) || !t_io) {
            throw std::invalid_argument("COUPLED_5X5 requires positive cp/kappa and non-null t_io");
        }
    }
    validate_finite_inputs(n_cells, u_io, p_io, t_io, B == 5);

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, pm.face_patch_orig.data()
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    std::vector<int32_t> region;
    std::vector<double> kappa_cell;
    bool has_fluid_cells = false;
    validate_region_and_kappa(n_cells, cell_region, cell_kappa, cfg.kappa, region, kappa_cell, has_fluid_cells);

    const PressureAnchorState pa = find_pressure_anchor_components(
        n_cells, n_faces, mesh, pm, region, has_fluid_cells,
        cfg.enable_mrf != 0,
        Vec3{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]},
        Vec3{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]}
    );

    const size_t nc = static_cast<size_t>(n_cells);
    std::vector<double> ux(nc, 0.0);
    std::vector<double> uy(nc, 0.0);
    std::vector<double> uz(nc, 0.0);
    std::vector<double> p(nc, 0.0);
    std::vector<double> temp(nc, cfg.t_ref);
    double max_abs_u_io = 0.0;
    double max_abs_p_io = 0.0;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        const bool fl = (region[si] == 0);
        ux[si] = fl ? u_io[3 * i + 0] : 0.0;
        uy[si] = fl ? u_io[3 * i + 1] : 0.0;
        uz[si] = fl ? u_io[3 * i + 2] : 0.0;
        if (fl) {
            max_abs_u_io = std::max({max_abs_u_io, std::abs(ux[si]), std::abs(uy[si]), std::abs(uz[si])});
            max_abs_p_io = std::max(max_abs_p_io, std::abs(p_io[i]));
        }
        p[si] = fl ? p_io[i] : 0.0;
        if constexpr (B == 5) {
            if (t_io) temp[si] = t_io[i];
        }
    }
    if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);

    // Build reusable assembly workspace & cached WLS stencils once per solve
    CoupledAssemblyWorkspace<B> ws;
    init_coupled_workspace<B>(mesh, sparsity, pm, region, cfg, ws);

    // Hybrid Laplace potential-flow initialization for zero cold-start open-duct flows only
    if (has_fluid_cells && max_abs_u_io == 0.0) {
        try_hybrid_laplace_init(mesh, sparsity, pm, region, pa, ws.wls_p, ws.gp, ux, uy, uz);
    }
    // Well-balanced hydrostatic pressure initializer for quiescent cold-start buoyancy cavities
    if constexpr (B == 5) {
        if (has_fluid_cells && max_abs_u_io == 0.0 && max_abs_p_io == 0.0 && cfg.beta_thermal != 0.0) {
            try_hydrostatic_pressure_init<B>(mesh, sparsity, pm, region, pa, cfg, ux, uy, uz, temp, p, ws);
        }
    }

    // Initial momentum diagonal mobility estimate for consistent Rhie-Chow startup
    std::vector<double> d_mob(nc, 0.0);
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (region[si] != 0) continue;
        double a_est = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            a_est += cfg.mu * mesh.faces.alpha[static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)])];
        }
        d_mob[si] = mesh.volume[si] / std::max(a_est, 1e-12);
    }
    std::vector<double> face_mass(static_cast<size_t>(n_faces), 0.0);
    if (ws.has_aniso_faces) {
        update_aniso_mobility<B>(mesh, pm, region, cfg, face_mass, ws, 0.1, 8);
    }
    update_coupled_face_mass_wb<B>(
        mesh, pm, region, cfg, ux, uy, uz, p, temp, d_mob, face_mass, ws
    );

    const int max_iters = std::max(1, cfg.max_iters);
    const double tol_rel = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-6;
    const double lin_tol = (cfg.linear_tol > 0.0) ? std::min(cfg.linear_tol, 1e-5) : 1e-5;
    // Honor explicit positive pseudo_cfl; only fall back to 1e4 when omitted (<= 0).
    double cfl_pseudo = (cfg.pseudo_cfl > 0.0) ? std::max(cfg.pseudo_cfl, 2.0) : 1e4;
    double u_scale_ref = 1.0;
    for (const auto& bc : pm.patches) {
        if (bc.num_faces > 0 && (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL)) {
            u_scale_ref = std::max(u_scale_ref, std::hypot(bc.u_val[0], std::hypot(bc.u_val[1], bc.u_val[2])));
        }
    }
    u_scale_ref = std::max(u_scale_ref, max_abs_u_io);

    linear::GcroDrState gcro_state;
    int outer_done = 0;
    int total_linear_iters = 0;
    bool converged = false;
    double res_u = 0.0, res_p = 0.0, res_t = 0.0, max_cont_err = 0.0, mass_imb = 0.0;
    double res0_norm = -1.0, res_prev = 0.0;
    bool rolled_back_once = false;
    bool has_ho_good = false;
    const bool need_gu_nonorth = (cfg.enable_nonorth_corr != 0) && (mesh.n_seg1() > 0 || mesh.n_seg3() > 0);
    bool grads_ready = true;
    bool gu_ready = need_gu_nonorth;
    // Exact 2nd-order HO Newton momentum Jacobian + safeguarded Anderson Acceleration on 4x4 flow.
    // On 5x5 coupled energy/CHT/buoyancy, keep Picard momentum LHS (exact energy Jacobian dRT_dm stays active).
    double newton_mom_w = (B == 4) ? 1.0 : 0.0;
    int rollback_count = 0;
    bool coupled_diverged = false;
    constexpr int reuse_max = 8;
    constexpr int aa_m = 5;
    constexpr double ew_max = 0.05;
    linear::AndersonAccelerator outer_aa(aa_m, 1.0);
    std::vector<double> aa_x, aa_g;
    if constexpr (aa_m > 0) {
        aa_x.assign(nc * B, 0.0);
        aa_g.assign(nc * B, 0.0);
    }
    double aa_scale_u = 1.0, aa_scale_p = 1.0, aa_scale_t = 1.0;
    bool aa_scales_set = false;
    double aa_last_cfl = cfl_pseudo;
    double eta_prev = ew_max;
    const double cfl_max = 1e6;

    // Persistent preconditioners for reuse across outer steps when operator drift is small
    linear::BlockJacobiSmoother<B> bj_cache;
    linear::BlockTriangularPCD<B> pcd_cache;
    linear::TwoStageCPR<B> cpr_cache;
    bool precond_valid = false;
    int precond_age = 0;
    double precond_cfl = 0.0;
    int precond_kit_ref = 0;
    int last_kit = 0;

    // Pre-allocate all outer-loop scratch/snapshot buffers once (zero per-iter heap realloc)
    std::vector<double> ux_prev(nc), uy_prev(nc), uz_prev(nc), p_prev(nc), t_prev(nc);
    std::vector<double> ux_good = ux, uy_good = uy, uz_good = uz, p_good = p, t_good = temp;
    std::vector<double> fm_good = face_mass, d_mob_good = d_mob;
    std::vector<double> ho_good(nc * 3, 0.0);
    std::vector<double> ux_t(nc), uy_t(nc), uz_t(nc), p_t(nc), t_t(nc);
    std::vector<double> dx(nc * B, 0.0);

    for (int outer = 0; outer < max_iters; ++outer) {
        std::copy(ux.begin(), ux.end(), ux_prev.begin());
        std::copy(uy.begin(), uy.end(), uy_prev.begin());
        std::copy(uz.begin(), uz.end(), uz_prev.begin());
        std::copy(p.begin(), p.end(), p_prev.begin());
        std::copy(temp.begin(), temp.end(), t_prev.begin());

        if (ws.has_aniso_faces) {
            const int mob_sweeps = (outer >= 2 && precond_valid && precond_age < reuse_max) ? 3 : 8;
            update_aniso_mobility<B>(mesh, pm, region, cfg, face_mass, ws, 0.1, mob_sweeps);
        }
        assemble_coupled_defect_system<B>(
            mesh, sparsity, pm, region, kappa_cell, cfg,
            ux, uy, uz, p, temp, face_mass, d_mob, cfl_pseudo, pa, ws, outer,
            rolled_back_once,
            grads_ready, gu_ready,
            rolled_back_once ? 0.0 : newton_mom_w
        );
        std::copy(ws.d_mob.begin(), ws.d_mob.end(), d_mob.begin());

        if (res0_norm < 0.0) {
            if (!std::isfinite(ws.steady_res_norm)) {
                throw std::domain_error("Non-finite initial steady residual in COUPLED solver");
            }
            res0_norm = std::max(ws.steady_res_norm, 1e-30);
            res_prev = res0_norm;
        } else if (!rolled_back_once && outer >= 1 && (!std::isfinite(ws.steady_res_norm) || ws.steady_res_norm > 2.5 * res_prev)) {
            // Real state rollback: restore last accepted state, damp pseudo-CFL, disable Newton mom for recovery step
            std::copy(ux_good.begin(), ux_good.end(), ux.begin());
            std::copy(uy_good.begin(), uy_good.end(), uy.begin());
            std::copy(uz_good.begin(), uz_good.end(), uz.begin());
            std::copy(p_good.begin(), p_good.end(), p.begin());
            std::copy(t_good.begin(), t_good.end(), temp.begin());
            std::copy(fm_good.begin(), fm_good.end(), face_mass.begin());
            std::copy(d_mob_good.begin(), d_mob_good.end(), d_mob.begin());
            std::copy(ho_good.begin(), ho_good.end(), ws.ho_corr_prev.begin());
            ws.has_ho_prev = has_ho_good;
            cfl_pseudo = std::max(0.5, cfl_pseudo * 0.25);
            grads_ready = false;
            gu_ready = false;
            precond_valid = false;
            outer_aa.reset();
            aa_scales_set = false;
            aa_last_cfl = cfl_pseudo;
            rolled_back_once = true;
            ++rollback_count;
            if constexpr (B == 4) {
                if (newton_mom_w > 0.0) newton_mom_w = 0.0;
            }
            if (rollback_count >= 6 && cfl_pseudo <= 0.5) {
                coupled_diverged = true;
                outer_done = outer + 1;
                break;
            }
            --outer;
            continue;
        }
        rolled_back_once = false;
        std::copy(ux.begin(), ux.end(), ux_good.begin());
        std::copy(uy.begin(), uy.end(), uy_good.begin());
        std::copy(uz.begin(), uz.end(), uz_good.begin());
        std::copy(p.begin(), p.end(), p_good.begin());
        std::copy(temp.begin(), temp.end(), t_good.begin());
        std::copy(face_mass.begin(), face_mass.end(), fm_good.begin());
        std::copy(d_mob.begin(), d_mob.end(), d_mob_good.begin());
        std::copy(ws.ho_corr_prev.begin(), ws.ho_corr_prev.end(), ho_good.begin());
        has_ho_good = ws.has_ho_prev;

        // Row-equilibrate energy row (B == 5) so Krylov stopping norm balances momentum, continuity, and energy equally.
        double eng_row_scale = 1.0;
        if constexpr (B == 5) {
            double dm_sum = 0.0, de_sum = 0.0;
            int64_t f_cnt = 0;
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0) continue;
                const auto& db = ws.bsr.val[static_cast<size_t>(ws.bsr.diag_pos[si])];
                dm_sum += std::abs(db.m[0][0]) + std::abs(db.m[1][1]) + std::abs(db.m[2][2]);
                de_sum += std::abs(db.m[4][4]);
                ++f_cnt;
            }
            if (f_cnt > 0 && de_sum > 0.0 && dm_sum > 0.0) {
                const double ratio_em = (de_sum / static_cast<double>(f_cnt)) / (dm_sum / (3.0 * static_cast<double>(f_cnt)));
                if (ratio_em > 10.0 || ratio_em < 0.1) {
                    eng_row_scale = 1.0 / ratio_em;
                    for (int64_t i = 0; i < n_cells; ++i) {
                        const size_t si = static_cast<size_t>(i);
                        ws.rhs_defect[si * 5 + 4] *= eng_row_scale;
                        for (int bk = ws.bsr.row[si]; bk < ws.bsr.row[si + 1]; ++bk) {
                            auto& bm = ws.bsr.val[static_cast<size_t>(bk)];
                            for (int c = 0; c < 5; ++c) bm.m[4][c] *= eng_row_scale;
                        }
                    }
                    precond_valid = false; // ensure preconditioner matches scaled energy row
                }
            }
        }
        // Eisenstat-Walker Choice 2 adaptive Krylov forcing term (eliminates machine-precision oversolve cliff)
        const double rel_steady = ws.steady_res_norm / std::max(res0_norm, 1e-30);
        double lin_tol_k = lin_tol;
        if (outer == 0) {
            lin_tol_k = std::max(lin_tol, ew_max);
        } else {
            const double ratio_r = ws.steady_res_norm / std::max(res_prev, 1e-30);
            double eta = 0.9 * ratio_r * ratio_r;
            const double eta_safe = 0.9 * eta_prev * eta_prev;
            if (eta_safe > 0.1) eta = std::max(eta, eta_safe);
            const double eta_cap = std::clamp(0.1 * rel_steady, lin_tol, ew_max);
            eta = std::min(eta, ew_max);
            eta = std::max({eta, eta_cap * 0.25, lin_tol});
            lin_tol_k = std::min(eta, ew_max);
        }
        eta_prev = lin_tol_k;

        // Choose & selectively reuse block preconditioner
        const bool cfl_shifted = (!precond_valid) || (cfl_pseudo > 4.0 * precond_cfl) || (cfl_pseudo < 0.5 * precond_cfl);
        const bool kit_grew = (precond_kit_ref > 0 && last_kit > std::max(precond_kit_ref + 8, (3 * precond_kit_ref) / 2));
        const bool rebuild_prec = !precond_valid || precond_age >= reuse_max || cfl_shifted || kit_grew;
        std::fill(dx.begin(), dx.end(), 0.0);
        auto matvec = [&](const std::vector<double>& v, std::vector<double>& av) {
            ws.bsr.multiply_into(v, av);
        };

        int k_it = 0;
        auto run_krylov = [&](auto&& pre_fn) {
            if (cfg.linear_solver == LINEAR_GCRO_DR) {
                const int k_rec = std::clamp(cfg.gcro_dr_k > 0 ? cfg.gcro_dr_k : 8, 1, 16);
                const auto rep = linear::solve_gcro_dr(
                    static_cast<int>(n_cells) * B, ws.rhs_defect, dx, matvec, pre_fn,
                    gcro_state, k_rec, lin_tol_k, 150, 30
                );
                total_linear_iters += rep.iterations;
                k_it = rep.iterations;
            } else {
                const auto rep = linear::solve_fgmres_generic(
                    static_cast<int>(n_cells) * B, ws.rhs_defect, dx, matvec, pre_fn,
                    lin_tol_k, 150, 30
                );
                total_linear_iters += rep.iterations;
                k_it = rep.iterations;
            }
        };

        if (cfg.preconditioner_mode == PRECOND_BLOCK_JACOBI) {
            if (rebuild_prec) {
                bj_cache = linear::BlockJacobiSmoother<B>(ws.bsr);
                precond_valid = true; precond_age = 0; precond_cfl = cfl_pseudo;
            }
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { bj_cache.apply_sweeps(ws.bsr, r, z, 2, 0.85); });
        } else if (cfg.preconditioner_mode == PRECOND_PCD_SCHUR || cfg.linear_solver == LINEAR_BLOCK_PCD_FGMRES) {
            if (rebuild_prec) {
                const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};
                pcd_cache = linear::BlockTriangularPCD<B>(
                    ws.bsr, mesh, sparsity, region, face_mass, ws.dtau_cell, pm,
                    cfg.rho, cfg.mu, pa,
                    (B == 5) ? &ws.gt : nullptr, cfg.beta_thermal, cfg.cp, grav
                );
                precond_valid = true; precond_age = 0; precond_cfl = cfl_pseudo;
            }
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { pcd_cache.apply(r, z); });
        } else {
            if (rebuild_prec) {
                if (ws.has_aniso_faces) {
                    const bool prefer_bilu0 = (n_cells <= 20000);
                    cpr_cache = linear::TwoStageCPR<B>(
                        ws.bsr, region, mesh, pm, pa, cfg.rho, ws.g_s_face, ws.aniso_lines, prefer_bilu0
                    );
                } else {
                    cpr_cache = linear::TwoStageCPR<B>(ws.bsr, region);
                }
                precond_valid = true; precond_age = 0; precond_cfl = cfl_pseudo;
            }
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { cpr_cache.apply(r, z); });
        }
        if (precond_age == 0) precond_kit_ref = k_it;
        last_kit = k_it;
        ++precond_age;
        if constexpr (B == 4) {
            if (newton_mom_w > 0.0 && k_it >= 120) {
                // Adaptive Picard fallback when non-M-matrix Newton momentum Jacobian stalls Krylov
                newton_mom_w = 0.0;
                precond_valid = false;
            }
        }

        // Apply update with damped backtracking against non-finite, unphysical T, or excessive velocity jumps
        double relax = 1.0;
        bool step_applied = false;
        for (int ls = 0; ls < 5; ++ls) {
            bool all_ok = true;
            double u_cand_max = 0.0;
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                const size_t b0 = si * B;
                if (region[si] == 0) {
                    ux_t[si] = ux[si] + relax * dx[b0 + 0];
                    uy_t[si] = uy[si] + relax * dx[b0 + 1];
                    uz_t[si] = uz[si] + relax * dx[b0 + 2];
                    p_t[si] = p[si] + relax * dx[b0 + 3];
                    u_cand_max = std::max(u_cand_max, std::hypot(ux_t[si], std::hypot(uy_t[si], uz_t[si])));
                } else {
                    ux_t[si] = 0.0;
                    uy_t[si] = 0.0;
                    uz_t[si] = 0.0;
                    p_t[si] = 0.0;
                }
                if constexpr (B == 5) {
                    t_t[si] = temp[si] + relax * dx[b0 + 4];
                    if (t_t[si] < 1.0 || t_t[si] > 1e5) { all_ok = false; break; }
                } else {
                    t_t[si] = temp[si];
                }
                if (!std::isfinite(ux_t[si]) || !std::isfinite(uy_t[si]) || !std::isfinite(uz_t[si]) ||
                    !std::isfinite(p_t[si]) || !std::isfinite(t_t[si])) {
                    all_ok = false;
                    break;
                }
            }
            if (all_ok && (B != 5 || u_cand_max <= 25.0 * u_scale_ref || ls == 4)) {
                if constexpr (B == 5) {
                    if (u_cand_max > 25.0 * u_scale_ref) {
                        coupled_diverged = true;
                        break;
                    }
                }
                if constexpr (aa_m > 0) {
                    if (relax == 1.0) {
                        if (!aa_scales_set) {
                            double u2 = 0.0, p2 = 0.0, t2 = 0.0;
                            int64_t nf_c = 0;
                            for (int64_t i = 0; i < n_cells; ++i) {
                                const size_t si = static_cast<size_t>(i);
                                if (region[si] == 0) {
                                    u2 += ux_t[si] * ux_t[si] + uy_t[si] * uy_t[si] + uz_t[si] * uz_t[si];
                                    p2 += p_t[si] * p_t[si];
                                    ++nf_c;
                                }
                                if constexpr (B == 5) {
                                    const double dt = t_t[si] - cfg.t_ref;
                                    t2 += dt * dt;
                                }
                            }
                            const double inv_nf = 1.0 / std::max<double>(static_cast<double>(nf_c), 1.0);
                            aa_scale_u = std::max(std::sqrt(u2 * inv_nf), 1e-3);
                            aa_scale_p = std::max(std::sqrt(p2 * inv_nf), cfg.rho * aa_scale_u * aa_scale_u);
                            aa_scale_p = std::max(aa_scale_p, 1e-3);
                            aa_scale_t = std::max(std::sqrt(t2 / std::max<double>(static_cast<double>(n_cells), 1.0)), 1.0);
                            aa_scales_set = true;
                        }
                        const double inv_su = 1.0 / aa_scale_u;
                        const double inv_sp = 1.0 / aa_scale_p;
                        const double inv_st = 1.0 / aa_scale_t;
                        for (int64_t i = 0; i < n_cells; ++i) {
                            const size_t si = static_cast<size_t>(i);
                            const size_t b0 = si * B;
                            aa_x[b0 + 0] = ux[si] * inv_su;
                            aa_x[b0 + 1] = uy[si] * inv_su;
                            aa_x[b0 + 2] = uz[si] * inv_su;
                            aa_x[b0 + 3] = p[si] * inv_sp;
                            aa_g[b0 + 0] = ux_t[si] * inv_su;
                            aa_g[b0 + 1] = uy_t[si] * inv_su;
                            aa_g[b0 + 2] = uz_t[si] * inv_su;
                            aa_g[b0 + 3] = p_t[si] * inv_sp;
                            if constexpr (B == 5) {
                                aa_x[b0 + 4] = (temp[si] - cfg.t_ref) * inv_st;
                                aa_g[b0 + 4] = (t_t[si] - cfg.t_ref) * inv_st;
                            }
                        }
                        const std::vector<double> x_aa = outer_aa.step(aa_x, aa_g);
                        if (x_aa.size() == aa_g.size()) {
                            bool aa_ok = true;
                            for (int64_t i = 0; i < n_cells; ++i) {
                                const size_t si = static_cast<size_t>(i);
                                const size_t b0 = si * B;
                                const bool fl = (region[si] == 0);
                                const double nx = fl ? (x_aa[b0 + 0] * aa_scale_u) : 0.0;
                                const double ny = fl ? (x_aa[b0 + 1] * aa_scale_u) : 0.0;
                                const double nz = fl ? (x_aa[b0 + 2] * aa_scale_u) : 0.0;
                                const double np = fl ? (x_aa[b0 + 3] * aa_scale_p) : 0.0;
                                const double nt = (B == 5) ? (cfg.t_ref + x_aa[b0 + 4] * aa_scale_t) : temp[si];
                                if (!std::isfinite(nx) || !std::isfinite(ny) || !std::isfinite(nz) ||
                                    !std::isfinite(np) || !std::isfinite(nt) ||
                                    (B == 5 && (nt < 1.0 || nt > 1e5 || std::hypot(nx, std::hypot(ny, nz)) > 25.0 * u_scale_ref))) {
                                    aa_ok = false;
                                    break;
                                }
                                ux_t[si] = nx; uy_t[si] = ny; uz_t[si] = nz; p_t[si] = np; t_t[si] = nt;
                            }
                            if (!aa_ok) outer_aa.reset();
                        }
                    }
                }
                ux.swap(ux_t);
                uy.swap(uy_t);
                uz.swap(uz_t);
                p.swap(p_t);
                temp.swap(t_t);
                step_applied = true;
                break;
            }
            relax *= 0.5;
            cfl_pseudo = std::max(5.0, cfl_pseudo * 0.5);
        }
        if (coupled_diverged || !step_applied) {
            coupled_diverged = true;
            std::copy(ux_good.begin(), ux_good.end(), ux.begin());
            std::copy(uy_good.begin(), uy_good.end(), uy.begin());
            std::copy(uz_good.begin(), uz_good.end(), uz.begin());
            std::copy(p_good.begin(), p_good.end(), p.begin());
            std::copy(t_good.begin(), t_good.end(), temp.begin());
            std::copy(fm_good.begin(), fm_good.end(), face_mass.begin());
            outer_done = outer + 1;
            break;
        }

        if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);
        update_coupled_face_mass_wb<B>(
            mesh, pm, region, cfg, ux, uy, uz, p, temp, d_mob, face_mass, ws
        );
        grads_ready = true;
        gu_ready = need_gu_nonorth;

        // SER pseudo-CFL evolution
        if (std::isfinite(ws.steady_res_norm) && ws.steady_res_norm < 0.9 * res_prev) {
            const double ratio = res_prev / std::max(ws.steady_res_norm, 1e-30);
            cfl_pseudo = std::clamp(cfl_pseudo * std::min(ratio, 4.0), 1.0, cfl_max);
        } else if (!std::isfinite(ws.steady_res_norm) || ws.steady_res_norm > 1.25 * res_prev) {
            cfl_pseudo = std::max(1.0, cfl_pseudo * 0.5);
            if constexpr (B == 5) {
                outer_aa.reset();
                aa_last_cfl = cfl_pseudo;
            }
        }
        if (cfl_pseudo > 4.0 * aa_last_cfl || cfl_pseudo < 0.25 * aa_last_cfl) {
            outer_aa.reset();
            aa_last_cfl = cfl_pseudo;
        }
        res_prev = ws.steady_res_norm;

        const OuterResidualStats stats = compute_outer_residuals(
            mesh, region, has_fluid_cells, cfg.rho, tol_rel,
            ux, uy, uz, p, temp, ux_prev, uy_prev, uz_prev, p_prev, t_prev, face_mass, B == 5
        );
        if (!stats.all_finite) {
            throw std::domain_error("Non-finite field encountered in COUPLED solver");
        }
        res_u = stats.res_u;
        res_p = stats.res_p;
        res_t = stats.res_t;
        max_cont_err = stats.max_cont_err;
        mass_imb = stats.mass_imb;
        outer_done = outer + 1;

        const bool flow_ok = !has_fluid_cells ||
            (std::isfinite(res_u) && std::isfinite(res_p) && std::isfinite(max_cont_err) &&
             res_u <= tol_rel && res_p <= tol_rel && max_cont_err <= stats.cont_tol);
        const bool temp_ok = (B != 5) || (std::isfinite(res_t) && res_t <= tol_rel);
        if (flow_ok && temp_ok && outer >= 1) {
            converged = true;
            break;
        }
    }

    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        u_io[3 * i + 0] = ux[si];
        u_io[3 * i + 1] = uy[si];
        u_io[3 * i + 2] = uz[si];
        p_io[i] = p[si];
        if constexpr (B == 5) {
            if (t_io) t_io[i] = temp[si];
        }
    }
    if (face_mass_out) {
        for (int64_t f = 0; f < n_faces; ++f) {
            const int64_t orig = mesh.faces.orig_face_id[static_cast<size_t>(f)];
            face_mass_out[orig] = face_mass[static_cast<size_t>(f)];
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (report_out) {
        report_out->status = coupled_diverged ? CFD_SOLVER_DIVERGED : CFD_SOLVER_OK;
        report_out->iterations = outer_done;
        report_out->converged = (!coupled_diverged && converged) ? 1 : 0;
        report_out->pressure_solves = outer_done;
        report_out->n_seg0_fast = mesh.n_seg0();
        report_out->n_seg1_corr = mesh.n_seg1();
        report_out->n_seg2_halo_fast = mesh.n_seg2();
        report_out->n_seg3_halo_corr = mesh.n_seg3();
        report_out->residual_u = res_u;
        report_out->residual_p = res_p;
        report_out->residual_t = res_t;
        report_out->max_continuity_err = max_cont_err;
        report_out->elapsed_ms = ms;
        report_out->mass_imbalance = mass_imb;
        report_out->linear_iters_total = total_linear_iters;
        report_out->aa_steps_accepted = outer_aa.accepted_steps;
        report_out->final_cfl = cfl_pseudo;
    }
    return coupled_diverged ? CFD_SOLVER_DIVERGED : CFD_SOLVER_OK;
}

} // namespace

int32_t run_coupled_flow_impl(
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
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
) {
    if (cfg.coupling_mode == SOLVER_MODE_COUPLED_5X5) {
        return run_coupled_impl_b<5>(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, cell_kappa, cell_region, n_patches, patches_in,
            cfg, u_io, p_io, t_io, face_mass_out, report_out
        );
    }
    return run_coupled_impl_b<4>(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, cell_kappa, cell_region, n_patches, patches_in,
        cfg, u_io, p_io, t_io, face_mass_out, report_out
    );
}

} // namespace cfd_solver
