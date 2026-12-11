#pragma once

/* Phase 4 Stage 1: Coupled Thermo-Fluid Topology Optimization C-ABI.
 *
 * All structs use explicit 8-byte alignment and are layout-verified against
 * `abi/cfd_abi.toml` at build and load time via `cfd_solver_abi_layout_json()`.
 */

#include <stdint.h>

typedef struct SolverOptBrinkmanConfigC {
    int32_t max_newton_iters;
    int32_t max_gmres_iters;
    int32_t gmres_restart;
    int32_t include_rhie_chow_d_gamma;
    int32_t solve_adjoint;
    int32_t pad0;
    double rho;
    double mu;
    double cp;
    double k_fluid;
    double k_solid;
    double alpha_min;
    double alpha_max;
    double q_alpha;
    double q_k;
    double q_vol_fluid;
    double q_vol_solid;
    double tol_primal;
    double tol_adjoint;
    double w_dp;
    double w_t_mean;
    double w_t_comp;
    double w_ks;
    double ks_rho;
    double t_ref;
    double eps_upw;
    double eps_conv;
} SolverOptBrinkmanConfigC;

typedef struct SolverOptHelmholtzConfigC {
    int32_t max_cg_iters;
    int32_t use_heaviside;
    double r_filter;
    double beta;
    double eta;
    double cg_tol;
    double pad0;
} SolverOptHelmholtzConfigC;

typedef struct SolverOptReportC {
    int32_t status;
    int32_t primal_converged;
    int32_t adjoint_converged;
    int32_t newton_iters;
    int32_t gmres_iters_total;
    int32_t pad0;
    double objective;
    double primal_res_rel;
    double adjoint_res_rel;
    double pressure_drop_pa;
    double t_mean_k;
    double t_ks_k;
    double max_solid_vel_ratio;
    double elapsed_ms;
    double pad1;
} SolverOptReportC;

/* Coupled (u, p, T) Brinkman-Darcy forward + optional matrix-free IFT adjoint. */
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
    const double* gamma_bar,          /* [n_cells] physical density in [0, 1] */
    const SolverOptBrinkmanConfigC* cfg,
    double* u_io,                     /* [3 * n_cells] warm-start / output velocity [m/s] */
    double* p_io,                     /* [n_cells] warm-start / output pressure [Pa] */
    double* t_io,                     /* [n_cells] warm-start / output temperature [K] */
    double* dJ_dgamma_bar_out,        /* optional [n_cells] exact discrete IFT gradient */
    SolverOptReportC* report_out
);

/* Volume-weighted FVM Helmholtz PDE filter + Wang-Guest Heaviside + non-design mask.
 * non_design_mask (optional [n_cells]): 0 = design, 1 = frozen_fluid (1.0), 2 = frozen_solid (0.0).
 */
CFD_SOLVER_API int32_t cfd_solver_opt_helmholtz_forward(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* x_in,               /* [n_cells] raw design variables */
    const int32_t* non_design_mask,   /* optional [n_cells] */
    const SolverOptHelmholtzConfigC* cfg,
    double* gamma_tilde_out,          /* [n_cells] filtered density */
    double* gamma_bar_out,            /* [n_cells] projected physical density */
    int32_t* cg_iters_out             /* optional scalar */
);

/* Exact transposed pullback: (M + r^2 K^T) lambda = dJ/dgamma_tilde; dJ/dx = M * lambda. */
CFD_SOLVER_API int32_t cfd_solver_opt_helmholtz_adjoint(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* gamma_tilde_in,     /* [n_cells] cached filtered density from forward */
    const double* v_gamma_bar_in,     /* [n_cells] cotangent dJ/dgamma_bar */
    const int32_t* non_design_mask,   /* optional [n_cells] */
    const SolverOptHelmholtzConfigC* cfg,
    double* dJ_dx_out,                /* [n_cells] exact pulled-back sensitivity dJ/dx */
    int32_t* cg_iters_out             /* optional scalar */
);

/* Svanberg (2002) GCMMA primal-dual interior-point subproblem solver. */
CFD_SOLVER_API int32_t cfd_solver_opt_gcmma_subsolve(
    int32_t n,
    int32_t m,
    const double* xval,               /* [n] current design point */
    const double* xmin,               /* [n] lower bounds */
    const double* xmax,               /* [n] upper bounds */
    const double* low,                /* [n] lower moving asymptotes */
    const double* upp,                /* [n] upper moving asymptotes */
    const double* alfa,               /* [n] subproblem lower box bounds */
    const double* beta,               /* [n] subproblem upper box bounds */
    double f0val,                     /* objective value at xval */
    const double* df0dx,              /* [n] objective gradient at xval */
    const double* fval,               /* [m] constraint values g_i(xval) <= 0 */
    const double* dfdx,               /* [m * n] row-major constraint Jacobian */
    double raa0,                      /* GCMMA objective conservativity parameter > 0 */
    const double* raa,                /* [m] GCMMA constraint conservativity parameters > 0 */
    double a0,                        /* MMA scalar a0 (default 1.0) */
    const double* a,                  /* [m] MMA vector a_i */
    const double* c,                  /* [m] MMA penalty vector c_i */
    const double* d,                  /* [m] MMA quadratic vector d_i */
    double epsimin,                   /* interior-point barrier tolerance (default 1e-7) */
    double* x_new_out,                /* [n] subproblem minimizer */
    double* f0_approx_out,            /* scalar: convex surrogate f0_tilde(x_new) */
    double* fi_approx_out,            /* [m] convex surrogates fi_tilde(x_new) */
    double* w_factor_out,             /* scalar: Svanberg (2002) w(x_new) update denominator */
    int32_t* newton_iters_out         /* optional scalar */
);

/* End-to-end complex-step (h_cs = 1e-30) verification over the full optimization chain:
 * x -> mask -> Helmholtz -> Heaviside -> mask -> Brinkman/RAMP + harmonic k_f -> (u,p,T) -> J.
 */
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
    const double* x_in,               /* [n_cells] raw design variables */
    const int32_t* non_design_mask,   /* optional [n_cells] */
    const SolverOptHelmholtzConfigC* helm_cfg,
    const SolverOptBrinkmanConfigC* brink_cfg,
    int32_t n_probes,
    const int32_t* probe_cells,       /* [n_probes] cell indices to perturb */
    double* grad_adj_out,             /* optional [n_probes] analytic adjoint gradient */
    double* grad_cs_out,              /* optional [n_probes] complex-step gradient */
    double* max_rel_err_out,          /* scalar max relative error */
    double* max_abs_err_out           /* scalar max absolute error */
);

/* Phase 4 Stage 2: Polyhedral Shape Evaluation + Exact Discrete Geometry Adjoint (dJ/dX_verts).
 * Computes watertight polyhedral FVM metrics from `verts_xyz`, solves coupled (u,p,T),
 * solves discrete IFT adjoint, and contracts exact vertex sensitivities `dJ/dX + psi^T dR/dX`.
 * Inverted cell/face geometry sets `report_out->primal_converged = 0` and `*min_cell_vol_out <= 0`.
 */
CFD_SOLVER_API int32_t cfd_solver_opt_shape_eval(
    int64_t n_verts,
    const double* verts_xyz,          /* [3 * n_verts] vertex coordinates [m] */
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* face_offsets,      /* [n_faces + 1] CSR offsets into face_nodes */
    const int64_t* face_nodes,        /* [face_offsets[n_faces]] ordered face vertex indices */
    const int64_t* owner,             /* [n_faces] owner cell indices */
    const int64_t* neighbour,         /* [n_faces] neighbour cell indices (-1 for boundary) */
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* gamma_bar,          /* optional [n_cells]; NULL defaults to all 1.0 (fluid) */
    const SolverOptBrinkmanConfigC* cfg,
    double* u_io,                     /* [3 * n_cells] warm-start / output velocity [m/s] */
    double* p_io,                     /* [n_cells] warm-start / output pressure [Pa] */
    double* t_io,                     /* [n_cells] warm-start / output temperature [K] */
    double* dJ_dverts_out,            /* optional [3 * n_verts] exact shape gradient dJ/dX */
    double* min_cell_vol_out,         /* optional scalar minimum cell volume [m^3] */
    SolverOptReportC* report_out
);

/* Phase 4 Stage 2: End-to-end complex-step (h_cs = 1e-30) verification of vertex shape adjoint. */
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
    const double* gamma_bar,          /* optional [n_cells]; NULL defaults to all 1.0 */
    const SolverOptBrinkmanConfigC* cfg,
    int32_t n_probes,
    const int32_t* probe_dofs,        /* [n_probes] flat vertex DOF indices in [0, 3*n_verts) */
    double* grad_adj_out,             /* optional [n_probes] analytic adjoint gradient */
    double* grad_cs_out,              /* optional [n_probes] complex-step gradient */
    double* max_rel_err_out,          /* scalar max relative error */
    double* max_abs_err_out           /* scalar max absolute error */
);
