#pragma once

#include "cfd_solver_abi.h"

#include <cstdint>

namespace cfd_solver {

int32_t compute_insitu_fields_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const double* u_cell,
    double rho,
    double mu,
    double* q_out,
    double* lambda2_out,
    double* wss_out,
    double* yplus_out
);

int32_t trace_streamlines_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const double* u_cell,
    int32_t n_seeds,
    const double* seed_xyz,
    const int64_t* seed_cells,
    double dt_step,
    int32_t max_steps,
    double* points_out,
    int32_t* counts_out
);

int32_t compute_boundary_forces_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const double* u_cell,
    const double* p_cell,
    const double* t_cell,
    const double* mu_eff_cell,
    const double* kappa_eff_cell,
    SolverForcesReportC* forces_out
);

int32_t slice_mesh_plane_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* face_centres,
    const double* u_cell,
    const double* p_cell,
    const double* t_cell,
    const double* plane_origin,
    const double* plane_normal,
    int32_t max_points,
    double* points_out,
    int32_t* count_out
);

} // namespace cfd_solver
