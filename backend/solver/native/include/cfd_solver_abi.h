#pragma once

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32)
  #if defined(CFD_SOLVER_EXPORTS)
    #define CFD_SOLVER_API __declspec(dllexport)
  #else
    #define CFD_SOLVER_API __declspec(dllexport)
  #endif
#else
  #define CFD_SOLVER_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum CfdSolverStatus {
    CFD_SOLVER_OK = 0,
    CFD_SOLVER_INVALID_ARGUMENT = -1,
    CFD_SOLVER_EXCEPTION_OR_OOM = -2,
    CFD_SOLVER_INVARIANT_VIOLATED = -20,
    CFD_SOLVER_ABI_MISMATCH = -30
};

enum SolverCouplingMode {
    SOLVER_MODE_SIMPLE = 0,
    SOLVER_MODE_PISO = 1,
    SOLVER_MODE_PIMPLE = 2,
    SOLVER_MODE_COUPLED_4X4 = 3,
    SOLVER_MODE_COUPLED_5X5 = 4,
    SOLVER_MODE_JFNK_COUPLED = 5
};

enum SolverLinearMode {
    LINEAR_AMG_IR_FGMRES = 0,
    LINEAR_AMG_BICGSTAB = 1,
    LINEAR_AMG_PCG = 2,
    LINEAR_GCRO_DR = 3,
    LINEAR_BLOCK_PCD_FGMRES = 4,
    LINEAR_CPR_FGMRES = 5
};

enum SolverPreconditionerMode {
    PRECOND_AUTO = 0,
    PRECOND_BLOCK_JACOBI = 1,
    PRECOND_PCD_SCHUR = 2,
    PRECOND_CPR_2STAGE = 3,
    PRECOND_SIMPLE_RIGHT = 4
};

enum SolverPatchBcType {
    BC_WALL_NOSLIP = 0,
    BC_INLET_VELOCITY = 1,
    BC_OUTLET_PRESSURE = 2,
    BC_SYMMETRY = 3,
    BC_EMPTY = 4,
    BC_MOVING_WALL = 5,
    BC_MAPPED_CHT = 6
};

enum SolverThermalBcType {
    TBC_ZERO_GRADIENT = 0,
    TBC_FIXED_VALUE = 1,
    TBC_FIXED_FLUX = 2,
    TBC_ROBIN_CHT = 3
};

typedef struct {
    int32_t coupling_mode;
    int32_t max_iters;
    int32_t piso_correctors;
    int32_t nonorth_correctors;
    int32_t enable_energy;
    int32_t use_wls_grad;
    int32_t linear_solver;
    int32_t enable_nonorth_corr;
    double dt;
    double alpha_u;
    double alpha_p;
    double alpha_t;
    double rho;
    double mu;
    double cp;
    double kappa;
    double tol_rel;
    double linear_tol;
    int32_t anderson_m;
    int32_t gcro_dr_k;
    int32_t preconditioner_mode;
    int32_t enable_mrf;
    double mrf_omega[3];
    double mrf_origin[3];
    double pseudo_cfl;
    double beta_thermal;
    double gravity[3];
    double t_ref;
} SolverConfigC;

typedef struct {
    int64_t start_face;
    int64_t num_faces;
    int32_t bc_type;
    int32_t t_bc_type;
    double u_val[3];
    double p_val;
    double t_val;
    double q_val;
    int32_t region_id;
    int32_t patch_id;
    char name[32];
} SolverPatchBcC;

typedef struct {
    int32_t status;
    int32_t iterations;
    int32_t converged;
    int32_t pressure_solves;
    int64_t n_seg0_fast;
    int64_t n_seg1_corr;
    int64_t n_seg2_halo_fast;
    int64_t n_seg3_halo_corr;
    double residual_u;
    double residual_p;
    double residual_t;
    double max_continuity_err;
    double elapsed_ms;
    double mass_imbalance;
    int32_t linear_iters_total;
    int32_t aa_steps_accepted;
    double final_cfl;
} SolverReportC;

CFD_SOLVER_API const char* cfd_solver_abi_layout_json(void);
CFD_SOLVER_API const char* cfd_solver_last_error(void);
CFD_SOLVER_API int32_t cfd_solver_verify_ad_complex_step(double* max_err_out);
CFD_SOLVER_API int32_t cfd_solver_verify_jfnk_jvp_complex_step(double* max_err_out);

CFD_SOLVER_API int32_t cfd_solver_run_scalar_mms(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double gamma,
    const double* u_const,
    const double* source_cell,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    const SolverConfigC* cfg,
    double* phi_out,
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_run_flow(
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
    const SolverPatchBcC* patches,
    const SolverConfigC* cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_compute_insitu(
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
    const double* u_cell,
    double rho,
    double mu,
    double* q_out,
    double* lambda2_out,
    double* wss_out,
    double* yplus_out
);

CFD_SOLVER_API int32_t cfd_solver_trace_streamlines(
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
    const double* u_cell,
    int32_t n_seeds,
    const double* seed_xyz,
    const int64_t* seed_cells,
    double dt_step,
    int32_t max_steps,
    double* points_out,
    int32_t* counts_out
);

CFD_SOLVER_API const char* cfd_solver_cuda_info_json(void);

CFD_SOLVER_API int32_t cfd_solver_cuda_verify_parity(
    int32_t n_cells,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
);

#ifdef __cplusplus
}
#endif
