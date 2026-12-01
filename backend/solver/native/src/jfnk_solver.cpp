#include "coupled_assembly.hpp"
#include "coupled_preconditioners.hpp"
#include "jfnk_residual.hpp"
#include "krylov_advanced.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

int32_t verify_jfnk_jvp_complex_step_impl(double* max_err_out) {
    // 2x2x2 skewed hex mesh with mixed inlet/outlet/wall BCs to verify full-mesh Dual vs Complex-Step JVP
    std::vector<Vec3> pts;
    for (int k = 0; k <= 2; ++k) {
        for (int j = 0; j <= 2; ++j) {
            for (int i = 0; i <= 2; ++i) {
                const double x = 0.5 * i + 0.04 * j * k;
                const double y = 0.5 * j - 0.03 * i * k;
                const double z = 0.5 * k + 0.02 * i * j;
                pts.push_back({x, y, z});
            }
        }
    }
    auto pid = [](int i, int j, int k) -> int64_t { return k * 9 + j * 3 + i; };
    std::vector<int64_t> owner, neighbour;
    std::vector<double> cell_centres(8 * 3, 0.0), cell_volumes(8, 0.125), face_centres, face_areas;
    std::vector<SolverPatchBcC> patches;
    std::vector<int32_t> face_patch;

    // 8 cells indexed (i,j,k) in [0,1]^3; compute internal + boundary faces explicitly
    auto cid = [](int i, int j, int k) -> int64_t { return k * 4 + j * 2 + i; };
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < 2; ++j) {
            for (int i = 0; i < 2; ++i) {
                const Vec3 cc = (pts[pid(i, j, k)] + pts[pid(i + 1, j, k)] + pts[pid(i + 1, j + 1, k)] +
                                 pts[pid(i, j + 1, k)] + pts[pid(i, j, k + 1)] + pts[pid(i + 1, j, k + 1)] +
                                 pts[pid(i + 1, j + 1, k + 1)] + pts[pid(i, j + 1, k + 1)]) * 0.125;
                const int64_t c = cid(i, j, k);
                cell_centres[3 * c + 0] = cc.x;
                cell_centres[3 * c + 1] = cc.y;
                cell_centres[3 * c + 2] = cc.z;
            }
        }
    }
    auto add_quad = [&](int64_t own, int64_t nb, int32_t patch, int64_t a, int64_t b, int64_t c, int64_t d) {
        const Vec3 fc = (pts[a] + pts[b] + pts[c] + pts[d]) * 0.25;
        const Vec3 sf = (cross_vec(pts[b] - pts[a], pts[c] - pts[a]) + cross_vec(pts[c] - pts[a], pts[d] - pts[a])) * 0.5;
        owner.push_back(own);
        neighbour.push_back(nb);
        face_centres.push_back(fc.x); face_centres.push_back(fc.y); face_centres.push_back(fc.z);
        face_areas.push_back(sf.x); face_areas.push_back(sf.y); face_areas.push_back(sf.z);
        face_patch.push_back(patch);
    };
    // Internal faces
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j)
        add_quad(cid(0, j, k), cid(1, j, k), -1, pid(1, j, k), pid(1, j + 1, k), pid(1, j + 1, k + 1), pid(1, j, k + 1));
    for (int k = 0; k < 2; ++k) for (int i = 0; i < 2; ++i)
        add_quad(cid(i, 0, k), cid(i, 1, k), -1, pid(i, 1, k), pid(i, 1, k + 1), pid(i + 1, 1, k + 1), pid(i + 1, 1, k));
    for (int j = 0; j < 2; ++j) for (int i = 0; i < 2; ++i)
        add_quad(cid(i, j, 0), cid(i, j, 1), -1, pid(i, j, 1), pid(i + 1, j, 1), pid(i + 1, j + 1, 1), pid(i, j + 1, 1));
    // Boundary patches: 0=inlet (x=0), 1=outlet (x=1), 2=walls (rest)
    const int64_t s0 = static_cast<int64_t>(owner.size());
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j)
        add_quad(cid(0, j, k), -1, 0, pid(0, j, k), pid(0, j, k + 1), pid(0, j + 1, k + 1), pid(0, j + 1, k));
    const int64_t s1 = static_cast<int64_t>(owner.size());
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j)
        add_quad(cid(1, j, k), -1, 1, pid(2, j, k), pid(2, j + 1, k), pid(2, j + 1, k + 1), pid(2, j, k + 1));
    const int64_t s2 = static_cast<int64_t>(owner.size());
    for (int k = 0; k < 2; ++k) for (int i = 0; i < 2; ++i) {
        add_quad(cid(i, 0, k), -1, 2, pid(i, 0, k), pid(i + 1, 0, k), pid(i + 1, 0, k + 1), pid(i, 0, k + 1));
        add_quad(cid(i, 1, k), -1, 2, pid(i, 2, k), pid(i, 2, k + 1), pid(i + 1, 2, k + 1), pid(i + 1, 2, k));
    }
    for (int j = 0; j < 2; ++j) for (int i = 0; i < 2; ++i) {
        add_quad(cid(i, j, 0), -1, 2, pid(i, j, 0), pid(i, j + 1, 0), pid(i + 1, j + 1, 0), pid(i + 1, j, 0));
        add_quad(cid(i, j, 1), -1, 2, pid(i, j, 2), pid(i + 1, j, 2), pid(i + 1, j + 1, 2), pid(i, j + 1, 2));
    }

    SolverPatchBcC p_in{}, p_out{}, p_wall{};
    p_in.start_face = s0; p_in.num_faces = s1 - s0; p_in.bc_type = BC_INLET_VELOCITY; p_in.u_val[0] = 0.8;
    p_out.start_face = s1; p_out.num_faces = s2 - s1; p_out.bc_type = BC_OUTLET_PRESSURE; p_out.p_val = 0.0;
    p_wall.start_face = s2; p_wall.num_faces = static_cast<int64_t>(owner.size()) - s2; p_wall.bc_type = BC_WALL_NOSLIP;
    patches = {p_in, p_out, p_wall};

    const PatchMap pm = build_patch_map(static_cast<int64_t>(owner.size()), neighbour.data(), 3, patches.data());
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        8, static_cast<int64_t>(owner.size()), owner.data(), neighbour.data(),
        cell_centres.data(), cell_volumes.data(), face_centres.data(), face_areas.data(),
        pm.face_patch_orig.data()
    );
    const std::vector<int32_t> region(8, 0);
    SolverConfigC cfg{};
    cfg.rho = 1.2; cfg.mu = 0.015; cfg.enable_nonorth_corr = 1; cfg.enable_mrf = 1;
    cfg.mrf_omega[2] = 0.5;
    const bool body_force_active = (cfg.enable_mrf != 0) || (cfg.beta_thermal != 0.0);
    const WlsCellPrecomp wls = build_wls_precomp(mesh, pm, region, body_force_active);
    const std::vector<double> d_mob(8, 0.02);

    std::vector<ops::Dual<double>> x_d(32), f_d;
    std::vector<std::complex<double>> x_c(32), f_c;
    constexpr double h_cs = 1e-30;
    for (int i = 0; i < 32; ++i) {
        const double xv = 0.35 + 0.07 * std::sin(i * 1.1 + 0.2);
        const double vv = 0.25 * std::cos(i * 0.7 - 0.3);
        x_d[static_cast<size_t>(i)] = ops::Dual<double>(xv, vv);
        x_c[static_cast<size_t>(i)] = std::complex<double>(xv, vv * h_cs);
    }
    evaluate_coupled_residual_t<ops::Dual<double>>(mesh, pm, wls, region, cfg, x_d, d_mob, -1, false, f_d);
    evaluate_coupled_residual_t<std::complex<double>>(mesh, pm, wls, region, cfg, x_c, d_mob, -1, false, f_c);

    double max_err = 0.0;
    for (size_t i = 0; i < 32; ++i) {
        const double cs_deriv = f_c[i].imag() / h_cs;
        max_err = std::max(max_err, std::abs(f_d[i].dot - cs_deriv));
    }
    *max_err_out = max_err;
    return CFD_SOLVER_OK;
}

int32_t run_jfnk_flow_impl(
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
    (void)t_io;
    const auto t0 = std::chrono::steady_clock::now();
    if (!(cfg.rho > 0.0) || !(cfg.mu > 0.0) || !std::isfinite(cfg.rho) || !std::isfinite(cfg.mu)) {
        throw std::invalid_argument("rho and mu must be positive finite");
    }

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

    bool need_anchor = false;
    const int64_t anchor_cell = find_pressure_anchor_state(
        n_cells, n_faces, mesh, pm, region, has_fluid_cells, need_anchor
    );
    const bool body_force_active = (cfg.enable_mrf != 0) || (cfg.beta_thermal != 0.0);
    const WlsCellPrecomp wls = build_wls_precomp(mesh, pm, region, body_force_active);

    std::vector<double> x(static_cast<size_t>(n_cells) * 4, 0.0);
    std::vector<double> ux(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uy(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uz(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> pv(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> t_dummy(static_cast<size_t>(n_cells), cfg.t_ref);

    const double p_shift = (need_anchor && anchor_cell >= 0) ? p_io[anchor_cell] : 0.0;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        const bool fl = (region[si] == 0);
        ux[si] = fl ? u_io[3 * i + 0] : 0.0;
        uy[si] = fl ? u_io[3 * i + 1] : 0.0;
        uz[si] = fl ? u_io[3 * i + 2] : 0.0;
        pv[si] = fl ? (p_io[i] - p_shift) : 0.0;
        x[si * 4 + 0] = ux[si];
        x[si * 4 + 1] = uy[si];
        x[si * 4 + 2] = uz[si];
        x[si * 4 + 3] = pv[si];
    }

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
    update_coupled_face_mass(mesh, pm, region, cfg, ux, uy, uz, pv, d_mob, face_mass);

    const int max_iters = std::max(1, cfg.max_iters);
    const double tol_rel = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-6;
    double res0 = -1.0, res_prev = 1.0;
    int outer_done = 0, total_lin_iters = 0;
    bool converged = false;
    double res_u = 0.0, res_p = 0.0, max_cont_err = 0.0, mass_imb = 0.0;
    linear::GcroDrState gcro_state;

    for (int outer = 0; outer < max_iters; ++outer) {
        const std::vector<double> ux_prev = ux, uy_prev = uy, uz_prev = uz, p_prev = pv;

        // Refresh frozen Picard momentum mobility & preconditioner matrix at current iterate
        CoupledAssemblyResult<4> picard;
        assemble_coupled_defect_system<4>(
            mesh, sparsity, pm, region, kappa_cell, cfg,
            ux, uy, uz, pv, t_dummy, face_mass, d_mob, 1e4, anchor_cell, need_anchor, picard
        );
        d_mob = picard.d_mob;

        std::vector<double> f_curr;
        evaluate_coupled_residual_t<double>(mesh, pm, wls, region, cfg, x, d_mob, anchor_cell, need_anchor, f_curr);
        const double fn_curr = tree_norm(f_curr);
        if (res0 < 0.0) res0 = std::max(fn_curr, 1e-30);
        if (fn_curr / res0 <= tol_rel && outer >= 1) {
            converged = true;
            outer_done = outer;
            break;
        }

        // RHS = -F(x_k)
        std::vector<double> neg_f(f_curr.size());
        for (size_t i = 0; i < f_curr.size(); ++i) neg_f[i] = -f_curr[i];

        // Eisenstat-Walker forcing term
        double eta = 1e-3;
        if (outer > 0 && res_prev > 1e-30) {
            eta = std::clamp(0.5 * (fn_curr / res_prev), 1e-5, 0.05);
        }
        eta = std::min(eta, std::max(cfg.linear_tol, 1e-4));

        // Exact Matrix-Free Dual<double> Jacobian-Vector Product J(x_k) * v
        auto jvp_matvec = [&](const std::vector<double>& v, std::vector<double>& jv) {
            std::vector<ops::Dual<double>> xd(x.size()), fd;
            for (size_t i = 0; i < x.size(); ++i) xd[i] = ops::Dual<double>(x[i], v[i]);
            evaluate_coupled_residual_t<ops::Dual<double>>(mesh, pm, wls, region, cfg, xd, d_mob, anchor_cell, need_anchor, fd);
            jv.resize(fd.size());
            for (size_t i = 0; i < fd.size(); ++i) jv[i] = fd[i].dot;
        };

        std::vector<double> dx(x.size(), 0.0);
        auto solve_with_pre = [&](auto&& pre_fn) {
            if (cfg.linear_solver == LINEAR_GCRO_DR) {
                const int k_rec = std::clamp(cfg.gcro_dr_k > 0 ? cfg.gcro_dr_k : 8, 1, 16);
                const auto rep = linear::solve_gcro_dr(
                    static_cast<int>(x.size()), neg_f, dx, jvp_matvec, pre_fn,
                    gcro_state, k_rec, eta, 120, 24
                );
                total_lin_iters += rep.iterations;
            } else {
                const auto rep = linear::solve_fgmres_generic(
                    static_cast<int>(x.size()), neg_f, dx, jvp_matvec, pre_fn, eta, 150, 30
                );
                total_lin_iters += rep.iterations;
            }
        };

        if (cfg.preconditioner_mode == PRECOND_SIMPLE_RIGHT) {
            const linear::SimpleRightPreconditioner p_simple(
                picard.bsr, mesh, sparsity, region, pm, cfg.rho, anchor_cell, need_anchor
            );
            solve_with_pre([&](const std::vector<double>& r, std::vector<double>& z) { p_simple.apply(r, z); });
        } else if (cfg.preconditioner_mode == PRECOND_PCD_SCHUR) {
            const linear::BlockTriangularPCD<4> pcd(
                picard.bsr, mesh, sparsity, region, face_mass, picard.dtau_cell, pm,
                cfg.rho, cfg.mu, anchor_cell, need_anchor
            );
            solve_with_pre([&](const std::vector<double>& r, std::vector<double>& z) { pcd.apply(r, z); });
        } else {
            const linear::TwoStageCPR<4> cpr(picard.bsr, region);
            solve_with_pre([&](const std::vector<double>& r, std::vector<double>& z) { cpr.apply(r, z); });
        }

        // Armijo backtracking line search
        double step_alpha = 1.0;
        std::vector<double> x_trial(x.size());
        std::vector<double> f_trial;
        for (int ls = 0; ls < 8; ++ls) {
            bool ok_finite = true;
            for (size_t i = 0; i < x.size(); ++i) {
                x_trial[i] = x[i] + step_alpha * dx[i];
                if (!std::isfinite(x_trial[i])) {
                    ok_finite = false;
                    break;
                }
            }
            if (ok_finite) {
                evaluate_coupled_residual_t<double>(mesh, pm, wls, region, cfg, x_trial, d_mob, anchor_cell, need_anchor, f_trial);
                const double fn_trial = tree_norm(f_trial);
                if (std::isfinite(fn_trial) && (fn_trial <= (1.0 - 1e-4 * step_alpha) * fn_curr || fn_trial <= fn_curr + 1e-13)) {
                    break;
                }
            }
            step_alpha *= 0.5;
        }
        x = std::move(x_trial);
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            ux[si] = x[si * 4 + 0];
            uy[si] = x[si * 4 + 1];
            uz[si] = x[si * 4 + 2];
            pv[si] = x[si * 4 + 3];
        }
        update_coupled_face_mass(mesh, pm, region, cfg, ux, uy, uz, pv, d_mob, face_mass);

        evaluate_coupled_residual_t<double>(mesh, pm, wls, region, cfg, x, d_mob, anchor_cell, need_anchor, f_curr);
        const double fn_after = tree_norm(f_curr);
        res_prev = fn_curr;

        double max_div = 0.0, sum_div = 0.0;
        if (has_fluid_cells) {
            const auto div = ops::gather_cell_divergence(mesh, face_mass);
            for (int64_t i = 0; i < n_cells; ++i) {
                if (region[static_cast<size_t>(i)] == 0) {
                    max_div = std::max(max_div, std::abs(div[static_cast<size_t>(i)]));
                    sum_div += div[static_cast<size_t>(i)];
                }
            }
        }
        max_cont_err = max_div;
        mass_imb = sum_div;

        double du2 = 0.0, u2 = 0.0, dp2 = 0.0, p2 = 0.0;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double dux = ux[si] - ux_prev[si], duy = uy[si] - uy_prev[si], duz = uz[si] - uz_prev[si];
            du2 += dux * dux + duy * duy + duz * duz;
            u2 += ux[si] * ux[si] + uy[si] * uy[si] + uz[si] * uz[si];
            const double dpv = pv[si] - p_prev[si];
            dp2 += dpv * dpv;
            p2 += pv[si] * pv[si];
        }
        res_u = std::sqrt(du2) / std::max(std::sqrt(u2), 1e-30);
        res_p = std::sqrt(dp2) / std::max(std::sqrt(p2), 1e-30);
        outer_done = outer + 1;

        if ((fn_after / res0 <= tol_rel || (res_u <= tol_rel && res_p <= tol_rel)) &&
            max_cont_err <= std::max(tol_rel * cfg.rho, 1e-7) && outer >= 1) {
            converged = true;
            break;
        }
    }

    if (need_anchor) {
        linear::project_volume_weighted_zero_mean(pv, mesh.volume, region, 0);
    }
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        u_io[3 * i + 0] = ux[si];
        u_io[3 * i + 1] = uy[si];
        u_io[3 * i + 2] = uz[si];
        p_io[i] = pv[si];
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
        report_out->residual_t = 0.0;
        report_out->max_continuity_err = max_cont_err;
        report_out->elapsed_ms = ms;
        report_out->mass_imbalance = mass_imb;
        report_out->linear_iters_total = total_lin_iters;
        report_out->aa_steps_accepted = 0;
        report_out->final_cfl = 0.0;
    }
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
