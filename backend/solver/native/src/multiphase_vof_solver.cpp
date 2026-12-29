#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "linear_solvers.hpp"
#include "multiphase_cavitation_dpm.hpp"
#include "multiphase_vof.hpp"
#include "multiphase_vof_pimple.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>

extern "C" {

CFD_SOLVER_API int32_t cfd_solver_step_vof_multiphase(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* face_vol_flux,
    const double* p_cell,
    const double* exact_kappa_cell,
    const SolverVofConfigC* vof_cfg,
    double* alpha_io,
    double* p_rgh_io,
    double* u_io,
    double* kappa_out,
    double* mdot_cav_out,
    double* dmdot_dp_out,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !vof_cfg || !alpha_io || !report_out) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (!(vof_cfg->rho_l > 0.0) || !(vof_cfg->rho_g > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        std::vector<int32_t> dummy_patch(static_cast<size_t>(n_faces), -1);
        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, dummy_patch.data()
        );
        const cfd_solver::linear::SparsityMap sp = cfd_solver::linear::build_cell_sparsity(mesh);

        std::vector<double> alpha(alpha_io, alpha_io + n_cells);
        double mass_before = 0.0;
        for (int64_t i = 0; i < n_cells; ++i) mass_before += alpha[static_cast<size_t>(i)] * mesh.volume[static_cast<size_t>(i)];

        // 1. VOF Advection (THINC/QQ + Multi-Pass MULES with maxAlphaCo <= 0.25 sub-cycling)
        cfd_solver::vof::VofAdvectStats adv_st;
        if (face_vol_flux && vof_cfg->dt > 0.0) {
            const double beta = (vof_cfg->thinc_beta > 0.0) ? vof_cfg->thinc_beta : 1.5;
            adv_st = cfd_solver::vof::advect_vof_thinc_mules_ex(
                mesh, face_vol_flux, vof_cfg->dt, beta, vof_cfg->advection_mode, vof_cfg->mules_iters, alpha
            );
        }

        // 2. Curvature (2D Height-Function on structured slabs / 3D 7-term quartic paraboloid / exact override)
        std::vector<double> kappa;
        std::vector<uint8_t> has_kappa;
        if (exact_kappa_cell) {
            kappa.assign(exact_kappa_cell, exact_kappa_cell + n_cells);
            has_kappa.assign(static_cast<size_t>(n_cells), 1);
        } else if (vof_cfg->enable_csf || kappa_out) {
            kappa = cfd_solver::vof::compute_csf_curvature(mesh, alpha, nullptr, &has_kappa);
        } else {
            kappa.assign(static_cast<size_t>(n_cells), 0.0);
            has_kappa.assign(static_cast<size_t>(n_cells), 0);
        }
        if (kappa_out) {
            for (int64_t i = 0; i < n_cells; ++i) kappa_out[i] = kappa[static_cast<size_t>(i)];
        }

        // 3. Balanced-Force CSF + Hydrostatic p_rgh projection
        if (p_rgh_io) {
            std::vector<double> p_rgh(p_rgh_io, p_rgh_io + n_cells);
            std::vector<double> u_vec;
            if (u_io) u_vec.assign(u_io, u_io + 3 * n_cells);
            cfd_solver::vof::balanced_force_csf_prgh_projection(
                mesh, sp, alpha, kappa, *vof_cfg, p_rgh, u_io ? &u_vec : nullptr, &has_kappa
            );
            for (int64_t i = 0; i < n_cells; ++i) p_rgh_io[i] = p_rgh[static_cast<size_t>(i)];
            if (u_io) {
                for (int64_t i = 0; i < 3 * n_cells; ++i) u_io[i] = u_vec[static_cast<size_t>(i)];
            }
        }

        // 4. Optional Mass-Exact 2-Stage Patankar Cavitation
        if (vof_cfg->cavitation_model != CAV_MODEL_NONE && p_cell) {
            cfd_solver::vof::step_patankar_cavitation(
                *vof_cfg, vof_cfg->dt, p_cell, alpha, mdot_cav_out, dmdot_dp_out
            );
        }

        double mass_after = 0.0;
        for (int64_t i = 0; i < n_cells; ++i) {
            alpha_io[i] = alpha[static_cast<size_t>(i)];
            mass_after += alpha[static_cast<size_t>(i)] * mesh.volume[static_cast<size_t>(i)];
        }

        const auto t1 = std::chrono::steady_clock::now();
        *report_out = SolverReportC{};
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = 1;
        report_out->converged = 1;
        report_out->mass_imbalance = std::abs(mass_after - mass_before);
        report_out->final_cfl = adv_st.max_co;
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_run_vof_pimple(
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
    const SolverVofConfigC* vof_cfg,
    const double* patch_alpha_inlet,
    const double* exact_kappa_cell,
    int32_t n_steps,
    int32_t n_outer,
    int32_t n_corr,
    double max_alpha_co,
    double c_alpha,
    double* alpha_io,
    double* u_io,
    double* p_rgh_io,
    double* face_vol_flux_io,
    double* kappa_out,
    SolverReportC* report_out
) {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !vof_cfg ||
            !alpha_io || !u_io || !p_rgh_io || !report_out || n_patches < 0 || n_steps <= 0) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (n_patches > 0 && !patches) return CFD_SOLVER_INVALID_ARGUMENT;
        if (!(vof_cfg->rho_l > 0.0) || !(vof_cfg->rho_g > 0.0) ||
            !(vof_cfg->mu_l >= 0.0) || !(vof_cfg->mu_g >= 0.0) || !(vof_cfg->dt > 0.0)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }

        const cfd_solver::PatchMap pm = cfd_solver::build_patch_map(n_faces, neighbour, n_patches, patches);
        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, pm.face_patch_orig.data()
        );

        std::vector<double> alpha(alpha_io, alpha_io + n_cells);
        std::vector<double> u_vec(u_io, u_io + 3 * n_cells);
        std::vector<double> p_rgh(p_rgh_io, p_rgh_io + n_cells);
        std::vector<double> phi_orig = face_vol_flux_io
            ? std::vector<double>(face_vol_flux_io, face_vol_flux_io + n_faces)
            : std::vector<double>(static_cast<size_t>(n_faces), 0.0);
        std::vector<double> kappa(static_cast<size_t>(n_cells), 0.0);

        const int32_t rc = cfd_solver::vof::run_vof_pimple_solver(
            mesh, pm, *vof_cfg, patch_alpha_inlet, exact_kappa_cell,
            n_steps, n_outer, n_corr, max_alpha_co, c_alpha,
            alpha, u_vec, p_rgh, phi_orig, kappa, *report_out
        );
        const auto t1 = std::chrono::steady_clock::now();
        report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        if (rc == CFD_SOLVER_OK) {
            for (int64_t i = 0; i < n_cells; ++i) {
                alpha_io[i] = alpha[static_cast<size_t>(i)];
                p_rgh_io[i] = p_rgh[static_cast<size_t>(i)];
            }
            for (int64_t i = 0; i < 3 * n_cells; ++i) u_io[i] = u_vec[static_cast<size_t>(i)];
            if (face_vol_flux_io) {
                for (int64_t f = 0; f < n_faces; ++f) face_vol_flux_io[f] = phi_orig[static_cast<size_t>(f)];
            }
            if (kappa_out) {
                for (int64_t i = 0; i < n_cells; ++i) kappa_out[i] = kappa[static_cast<size_t>(i)];
            }
        }
        return rc;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_step_dpm_wallfilm_ex(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* face_patch_ids,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_gas_cell,
    const double* t_gas_cell,
    const SolverVofConfigC* vof_cfg,
    int32_t n_particles,
    double* part_pos_io,
    double* part_vel_io,
    double* part_diam_io,
    int64_t* part_cell_io,
    int32_t* part_state_io,
    int32_t* total_hops_out,
    double* mass_summary_out,
    double* mass_escaped_out
) {
    try {
        if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
            !cell_volumes || !face_centres || !face_areas || !u_gas_cell || !vof_cfg ||
            n_particles < 0 || n_patches < 0) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (n_patches > 0 && !patches) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        if (n_particles > 0 && (!part_pos_io || !part_vel_io || !part_diam_io || !part_cell_io || !part_state_io)) {
            return CFD_SOLVER_INVALID_ARGUMENT;
        }
        std::vector<int32_t> fpatch;
        if (face_patch_ids) {
            fpatch.assign(face_patch_ids, face_patch_ids + n_faces);
            for (int64_t f = 0; f < n_faces; ++f) {
                if (neighbour[f] < 0) {
                    const int32_t pid = fpatch[static_cast<size_t>(f)];
                    if (pid < -1 || (n_patches > 0 && pid >= n_patches)) {
                        return CFD_SOLVER_INVALID_ARGUMENT;
                    }
                }
            }
        } else if (n_patches > 0 && patches) {
            const cfd_solver::PatchMap pm = cfd_solver::build_patch_map(n_faces, neighbour, n_patches, patches);
            fpatch = pm.face_patch_orig;
        } else {
            fpatch.assign(static_cast<size_t>(n_faces), -1);
        }
        const cfd_solver::FvmMeshLayout mesh = cfd_solver::build_fvm_mesh_layout(
            n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
            face_centres, face_areas, fpatch.data()
        );
        cfd_solver::vof::step_dpm_particles_csr(
            mesh, u_gas_cell, t_gas_cell, *vof_cfg, n_particles,
            part_pos_io, part_vel_io, part_diam_io, part_cell_io, part_state_io,
            total_hops_out, mass_summary_out, n_patches, patches, mass_escaped_out
        );
        return CFD_SOLVER_OK;
    } catch (...) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
}

CFD_SOLVER_API int32_t cfd_solver_step_dpm_wallfilm(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* u_gas_cell,
    const double* t_gas_cell,
    const SolverVofConfigC* vof_cfg,
    int32_t n_particles,
    double* part_pos_io,
    double* part_vel_io,
    double* part_diam_io,
    int64_t* part_cell_io,
    int32_t* part_state_io,
    int32_t* total_hops_out,
    double* mass_summary_out
) {
    return cfd_solver_step_dpm_wallfilm_ex(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, nullptr, 0, nullptr,
        u_gas_cell, t_gas_cell, vof_cfg, n_particles,
        part_pos_io, part_vel_io, part_diam_io, part_cell_io, part_state_io,
        total_hops_out, mass_summary_out, nullptr
    );
}

} // extern "C"
