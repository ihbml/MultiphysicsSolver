#pragma once

/* Phase 5I:
 *   1. GLOBE Karras-Morton Barnes-Hut E(3)-equivariant pre-mesh aero preview
 *      (AI_Surrogate_GLOBE_2511.15856v4.pdf).
 *   2. Continuous Data Assimilation (CDA) sensor nudging + discrete adjoint
 *      parameter inversion & Shift-Invert Arnoldi / Resolvent adjoint
 *      (arXiv:2605.04884).
 *   3. TopOpt Virtual Connectivity Diffusion Field (anti-floating-solid-island /
 *      anti-trapped-fluid-pocket) & Brinkman-consistent k-omega SST turbulence
 *      penalization with exact discrete IFT adjoint.
 */

#include <stdint.h>

typedef struct CdaSensorProbeC {
    double x[3];
    double obs_val;
    double radius;
    double weight;
    int32_t field_id;
    int32_t pad0;
} CdaSensorProbeC;

/* 1. GLOBE Karras-Morton Barnes-Hut pre-mesh aerodynamic preview.
 * telemetry_out[8]:
 *   [0] tree_build_ms   [1] surf_eval_ms    [2] query_eval_ms  [3] avg_tree_visits
 *   [4] cl_est          [5] cd_p_est        [6] cd_f_est       [7] reynolds_num
 */
CFD_SOLVER_API int32_t cfd_solver_globe_preview(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_faces,
    const int32_t* faces,
    const double* u_inf,
    double rho,
    double nu,
    double p_inf,
    int64_t n_query,
    const double* query_xyz,
    double theta_mac,
    double* cp_surf_out,
    double* tau_w_surf_out,
    double* u_query_out,
    double* cp_query_out,
    double* telemetry_out
);

/* 2a. CDA implicit Gaussian-RBF sensor nudging + exact discrete adjoint inversion.
 * telemetry_out[10]:
 *   [0] misfit_initial      [1] misfit_final         [2] misfit_unnudged
 *   [3] max_grad_diff_vs_cs [4] recovered_inlet_val  [5] recovered_source_val
 *   [6] recovered_diff_val  [7] elapsed_ms           [8] opt_iters  [9] converged
 */
CFD_SOLVER_API int32_t cfd_solver_cda_nudging_and_inversion(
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
    int32_t n_sensors,
    const CdaSensorProbeC* sensors,
    double mu_da,
    const double* init_params,
    int32_t max_opt_iters,
    double* phi_nudged_out,
    double* phi_inverted_out,
    double* grad_init_out,
    double* params_out,
    double* telemetry_out
);

/* 2b. Matrix-free Shift-Invert Arnoldi stability & Resolvent gain adjoint.
 * telemetry_out[12]:
 *   [0] lambda_re       [1] lambda_im        [2] d_sigma_d_theta
 *   [3] d_sigma_d_t_fd  [4] d_sigma_abs_err  [5] resolvent_gain
 *   [6] d_gain_d_theta  [7] d_gain_d_t_fd    [8] d_gain_abs_err
 *   [9] biorthog_err   [10] eigen_residual  [11] elapsed_ms
 */
CFD_SOLVER_API int32_t cfd_solver_verify_stability_resolvent(
    int32_t nx,
    int32_t ny,
    int32_t nz,
    double theta_damp,
    double omega_target,
    double* telemetry_out
);

/* 3a. TopOpt Virtual Connectivity Diffusion Field + exact discrete IFT adjoint.
 * tel_out[6]: [0] cg_iters [1] converged [2] rel_res [3] phi_max [4] phi_ks [5] g_conn
 */
CFD_SOLVER_API int32_t cfd_solver_opt_connectivity_eval(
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
    int32_t mode,
    int32_t max_cg_iters,
    double d_min,
    double d_max,
    double p_interp,
    double ks_rho,
    double phi_limit,
    double cg_tol,
    double* phi_out,
    double* dg_dgamma_out,
    double* tel_out
);

CFD_SOLVER_API int32_t cfd_solver_opt_connectivity_verify_cs(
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
    int32_t mode,
    double d_min,
    double d_max,
    double p_interp,
    double ks_rho,
    double phi_limit,
    double* max_diff_out
);

/* 3b. Brinkman-consistent k-omega SST turbulence penalization + exact discrete IFT adjoint.
 * cfg_doubles[12]:
 *   [rho, nu, alpha_turb_max, q_turb, omega_wall, k_inlet, omega_inlet,
 *    y_wall_min, tol_primal, tol_adjoint, w_k_obj, w_nut_obj]
 * cfg_ints[2]: [max_newton_iters, max_lin_iters]
 * tel_out[9]:
 *   [newton_iters, primal_converged, adjoint_converged, primal_res, adjoint_res,
 *    objective, k_solid_ratio, omega_solid_ratio, nut_solid_max]
 */
CFD_SOLVER_API int32_t cfd_solver_opt_brinkman_sst_eval(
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
    const double* u_field,
    const double* gamma_bar,
    const double* cfg_doubles,
    const int32_t* cfg_ints,
    double* k_io,
    double* omega_io,
    double* nut_out,
    double* dJ_dgamma_out,
    double* tel_out
);

CFD_SOLVER_API int32_t cfd_solver_opt_brinkman_sst_verify_cs(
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
    const double* u_field,
    const double* gamma_bar,
    const double* cfg_doubles,
    const int32_t* cfg_ints,
    double* max_diff_out
);
