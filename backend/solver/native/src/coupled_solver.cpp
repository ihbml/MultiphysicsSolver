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

    std::vector<double> ux(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uy(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uz(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> p(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> temp(static_cast<size_t>(n_cells), cfg.t_ref);
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        const bool fl = (region[si] == 0);
        ux[si] = fl ? u_io[3 * i + 0] : 0.0;
        uy[si] = fl ? u_io[3 * i + 1] : 0.0;
        uz[si] = fl ? u_io[3 * i + 2] : 0.0;
        p[si] = fl ? p_io[i] : 0.0;
        if constexpr (B == 5) {
            if (t_io) temp[si] = t_io[i];
        }
    }
    if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);

    // Initial momentum diagonal mobility estimate for consistent Rhie-Chow startup
    std::vector<double> d_mob(static_cast<size_t>(n_cells), 0.0);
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
    update_coupled_face_mass(mesh, pm, region, cfg, ux, uy, uz, p, d_mob, face_mass);

    const int max_iters = std::max(1, cfg.max_iters);
    const double tol_rel = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-6;
    const double lin_tol = (cfg.linear_tol > 0.0) ? std::min(cfg.linear_tol, 1e-5) : 1e-5;
    double cfl_pseudo = std::max(cfg.pseudo_cfl, 2.0);
    if (B == 5 && cfg.beta_thermal != 0.0) {
        cfl_pseudo = std::min(cfl_pseudo, 5.0);
    } else if (cfl_pseudo <= 50.0) {
        cfl_pseudo = 1e4; // Near-Newton step default when caller omits pseudo_cfl boost
    }

    linear::GcroDrState gcro_state;
    int outer_done = 0;
    int total_linear_iters = 0;
    bool converged = false;
    double res_u = 0.0, res_p = 0.0, res_t = 0.0, max_cont_err = 0.0, mass_imb = 0.0;
    double res0_norm = -1.0, res_prev = 0.0;
    bool rolled_back_once = false;
    std::vector<double> ux_good = ux, uy_good = uy, uz_good = uz, p_good = p, t_good = temp, fm_good = face_mass;
    const double cfl_max = 1e6;

    for (int outer = 0; outer < max_iters; ++outer) {
        const std::vector<double> ux_prev = ux, uy_prev = uy, uz_prev = uz, p_prev = p, t_prev = temp;

        CoupledAssemblyResult<B> sys;
        assemble_coupled_defect_system<B>(
            mesh, sparsity, pm, region, kappa_cell, cfg,
            ux, uy, uz, p, temp, face_mass, d_mob, cfl_pseudo, pa, sys
        );
        d_mob = sys.d_mob;
        if (res0_norm < 0.0) {
            if (!std::isfinite(sys.steady_res_norm)) {
                throw std::domain_error("Non-finite initial steady residual in COUPLED solver");
            }
            res0_norm = std::max(sys.steady_res_norm, 1e-30);
            res_prev = res0_norm;
        } else if (!rolled_back_once && outer >= 1 && (!std::isfinite(sys.steady_res_norm) || sys.steady_res_norm > 2.5 * res_prev)) {
            // Real state rollback: restore last accepted state, damp pseudo-CFL, and re-assemble
            ux = ux_good;
            uy = uy_good;
            uz = uz_good;
            p = p_good;
            temp = t_good;
            face_mass = fm_good;
            cfl_pseudo = std::max(0.5, cfl_pseudo * 0.25);
            rolled_back_once = true;
            --outer;
            continue;
        }
        rolled_back_once = false;
        ux_good = ux;
        uy_good = uy;
        uz_good = uz;
        p_good = p;
        t_good = temp;
        fm_good = face_mass;

        // Choose block preconditioner
        std::vector<double> dx(static_cast<size_t>(n_cells) * B, 0.0);
        auto matvec = [&](const std::vector<double>& v, std::vector<double>& av) {
            sys.bsr.multiply_into(v, av);
        };

        auto run_krylov = [&](auto&& pre_fn) {
            if (cfg.linear_solver == LINEAR_GCRO_DR) {
                const int k_rec = std::clamp(cfg.gcro_dr_k > 0 ? cfg.gcro_dr_k : 8, 1, 16);
                const auto rep = linear::solve_gcro_dr(
                    static_cast<int>(n_cells) * B, sys.rhs_defect, dx, matvec, pre_fn,
                    gcro_state, k_rec, lin_tol, 150, 30
                );
                total_linear_iters += rep.iterations;
            } else {
                const auto rep = linear::solve_fgmres_generic(
                    static_cast<int>(n_cells) * B, sys.rhs_defect, dx, matvec, pre_fn,
                    lin_tol, 150, 30
                );
                total_linear_iters += rep.iterations;
            }
        };

        if (cfg.preconditioner_mode == PRECOND_BLOCK_JACOBI) {
            const linear::BlockJacobiSmoother<B> bj(sys.bsr);
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { bj.apply_sweeps(sys.bsr, r, z, 2, 0.85); });
        } else if (cfg.preconditioner_mode == PRECOND_PCD_SCHUR || cfg.linear_solver == LINEAR_BLOCK_PCD_FGMRES) {
            const linear::BlockTriangularPCD<B> pcd(
                sys.bsr, mesh, sparsity, region, face_mass, sys.dtau_cell, pm,
                cfg.rho, cfg.mu, pa
            );
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { pcd.apply(r, z); });
        } else {
            const linear::TwoStageCPR<B> cpr(sys.bsr, region);
            run_krylov([&](const std::vector<double>& r, std::vector<double>& z) { cpr.apply(r, z); });
        }

        // Apply update with simple damped check against divergence
        double relax = 1.0;
        for (int ls = 0; ls < 3; ++ls) {
            std::vector<double> ux_t(static_cast<size_t>(n_cells));
            std::vector<double> uy_t(static_cast<size_t>(n_cells));
            std::vector<double> uz_t(static_cast<size_t>(n_cells));
            std::vector<double> p_t(static_cast<size_t>(n_cells));
            std::vector<double> t_t(static_cast<size_t>(n_cells));
            bool all_finite = true;
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                const size_t b0 = si * B;
                if (region[si] == 0) {
                    ux_t[si] = ux[si] + relax * dx[b0 + 0];
                    uy_t[si] = uy[si] + relax * dx[b0 + 1];
                    uz_t[si] = uz[si] + relax * dx[b0 + 2];
                    p_t[si] = p[si] + relax * dx[b0 + 3];
                } else {
                    ux_t[si] = 0.0;
                    uy_t[si] = 0.0;
                    uz_t[si] = 0.0;
                    p_t[si] = 0.0;
                }
                if constexpr (B == 5) {
                    t_t[si] = temp[si] + relax * dx[b0 + 4];
                } else {
                    t_t[si] = temp[si];
                }
                if (!std::isfinite(ux_t[si]) || !std::isfinite(p_t[si]) || !std::isfinite(t_t[si])) {
                    all_finite = false;
                    break;
                }
            }
            if (all_finite) {
                ux = std::move(ux_t);
                uy = std::move(uy_t);
                uz = std::move(uz_t);
                p = std::move(p_t);
                temp = std::move(t_t);
                break;
            }
            relax *= 0.5;
            cfl_pseudo = std::max(5.0, cfl_pseudo * 0.5);
        }

        if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);
        update_coupled_face_mass(mesh, pm, region, cfg, ux, uy, uz, p, d_mob, face_mass);

        // SER pseudo-CFL evolution
        if (std::isfinite(sys.steady_res_norm) && sys.steady_res_norm < 0.9 * res_prev) {
            const double ratio = res_prev / std::max(sys.steady_res_norm, 1e-30);
            cfl_pseudo = std::clamp(cfl_pseudo * std::min(ratio, 4.0), 1.0, cfl_max);
        } else if (!std::isfinite(sys.steady_res_norm) || sys.steady_res_norm > 1.25 * res_prev) {
            cfl_pseudo = std::max(1.0, cfl_pseudo * 0.5);
        }
        res_prev = sys.steady_res_norm;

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
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = outer_done;
        report_out->converged = converged ? 1 : 0;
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
        report_out->aa_steps_accepted = 0;
        report_out->final_cfl = cfl_pseudo;
    }
    return CFD_SOLVER_OK;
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
