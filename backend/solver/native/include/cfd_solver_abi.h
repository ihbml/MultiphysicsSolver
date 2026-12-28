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
    CFD_SOLVER_DIVERGED = -25,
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

enum CfdEosMode : int32_t {
    EOS_INCOMPRESSIBLE = 0,
    EOS_IDEAL_GAS = 1,
    EOS_PENG_ROBINSON = 2,
    EOS_STIFFENED_GAS = 3,
};

enum CfdTransportMode : int32_t {
    TRANSPORT_CONST = 0,
    TRANSPORT_SUTHERLAND = 1,
    TRANSPORT_POWER_LAW = 2,
};

enum CfdTurbulenceModel : int32_t {
    TURB_LAMINAR = 0,
    TURB_K_OMEGA_SST = 1,
    TURB_SA_NOFT2 = 2,
    TURB_REALIZABLE_KE = 3,
    TURB_WALE_LES = 4,
    TURB_VREMAN_LES = 5,
    TURB_SST_IDDES = 6,
    TURB_SA_IDDES = 7,
    TURB_STANDARD_KE = 8,
    TURB_RNG_KE = 9,
    TURB_STANDARD_K_OMEGA = 10,
    TURB_BSL_K_OMEGA = 11,
    TURB_GEKO = 12,
    TURB_WJ_BSL_EARSM = 13,
    TURB_SST_SAS = 14,
    TURB_SST_SBES = 15,
    TURB_SST_DDES = 16,
    TURB_SMAGORINSKY_LES = 17,
    TURB_DYNAMIC_SMAGORINSKY_LES = 18,
    TURB_TRANSITION_KKL_OMEGA = 19,
    TURB_TRANSITION_SST_4EQN = 20,
    TURB_RSM_SSG = 21,
    TURB_RSM_LRR = 22,
};

enum CfdWallLawMode : int32_t {
    WALL_LAW_NONE = 0,
    WALL_LAW_SPALDING_ALL_YPLUS = 1,
};

enum CfdRheologyMode : int32_t {
    RHEOLOGY_NEWTONIAN = 0,
    RHEOLOGY_POWER_LAW = 1,
    RHEOLOGY_CARREAU_YASUDA = 2,
    RHEOLOGY_HERSCHEL_BULKLEY = 3,
    RHEOLOGY_CASSON = 4,
};

enum CfdBackendMode : int32_t {
    BACKEND_AUTO = 0,
    BACKEND_CPU_OPENMP = 1,
    BACKEND_CUDA_FP32_AMG = 2,
    BACKEND_CUDA_FP64 = 3,
};

enum CfdGpuPrecondMode : int32_t {
    GPU_PRECOND_JACOBI = 0,
    GPU_PRECOND_Q6_NEWTON = 1,
    GPU_PRECOND_ISAI0 = 2,
    GPU_PRECOND_X_MCGS = 3,
};

enum CfdCompressFluxMode : int32_t {
    COMPRESS_FLUX_ECKEP_HES = 0,
    COMPRESS_FLUX_ALLMACH_HLLC = 1,
};

typedef struct SolverThermoConfigC {
    int32_t eos_mode;
    int32_t transport_mode;
    int32_t enable_viscous_heating;
    int32_t enable_pressure_work;
    double p_ref;
    double r_specific;
    double gamma;
    double p_inf;
    double t_crit;
    double p_crit;
    double omega_ac;
    double suth_c1;
    double suth_s;
    double prandtl;
} SolverThermoConfigC;

typedef struct SolverTurbulenceConfigC {
    int32_t model;
    int32_t wall_law;
    int32_t enable_curvature_corr;
    int32_t enable_gamma_transition;
    int32_t enable_compressibility_corr;
    int32_t enable_low_re_corr;
    double pr_t;
    double c_sgs;
    double k_inlet;
    double omega_inlet;
    double nu_t_inlet;
    double turb_alpha;
    int32_t enable_kato_launder;
    int32_t enable_qcr_corner;
    int32_t enable_prod_limiter;
    int32_t enable_wall_dist_free;
    int32_t sbes_les_submodel;
    int32_t pad1;
    double prod_clip_factor;
    double sc_t;
    double a1_sst;
    double beta_star;
    double geko_c_sep;
    double geko_c_nw;
    double geko_c_mix;
    double geko_c_jet;
    double geko_c_bf_tur;
    double geko_c_bf_lam;
    double qcr_c_cr1;
} SolverTurbulenceConfigC;

typedef struct SolverContinuumConfigC {
    int32_t rheology_mode;
    int32_t enable_porous;
    int32_t porous_region_id;
    int32_t pad0;
    double mu_0;
    double mu_inf;
    double k_cons;
    double n_index;
    double lambda_cy;
    double a_cy;
    double tau_y;
    double m_papanastasiou;
    double darcy_inv_k[3];
    double forchheimer_c2[3];
} SolverContinuumConfigC;

typedef struct SolverExecConfigC {
    int32_t backend_mode;
    int32_t gpu_precond_mode;
    int32_t enable_implicit_wls;
    int32_t enable_thomas_lines;
    int32_t enable_visc_transpose;
    int32_t compress_flux_mode;
    int32_t enable_emood;
    int32_t pad0;
    double emood_beta;
} SolverExecConfigC;

typedef struct SolverHarmonicConfigC {
    int32_t n_harmonics;
    int32_t max_hb_iters;
    int32_t forcing_patch_id;
    int32_t pad0;
    double omega_rad_s;
    double pseudo_cfl_hb;
    double tol_hb;
    double forcing_amp_u[3];
    double forcing_amp_p;
} SolverHarmonicConfigC;

typedef struct SolverForcesReportC {
    double fp[3];
    double fv[3];
    double ftotal[3];
    double q_wall;
    double area_total;
    double p_mean;
} SolverForcesReportC;

enum CfdRadiationModel : int32_t {
    RAD_NONE = 0,
    RAD_P1 = 1,
    RAD_FVDOM = 2,
    RAD_S2S = 3,
};

enum CfdChtCouplingMode : int32_t {
    CHT_MONOLITHIC_TENSOR = 0,
    CHT_AITKEN_ROBIN_ROBIN = 1,
};

typedef struct SolverRadiationConfigC {
    int32_t model;
    int32_t sn_order;
    int32_t enable_wsggm;
    int32_t enable_overhang_pixelation;
    int32_t enable_specular_sinkhorn;
    int32_t max_rad_iters;
    int32_t aa_depth;
    int32_t exact_isotherm_bc;
    double absorption_coeff;
    double scattering_coeff;
    double phase_anisotropy;
    double refractive_index;
    double wall_emissivity;
    double wall_specularity;
    double wsggm_x_h2o;
    double wsggm_x_co2;
    double wsggm_p_pa;
    double rad_tol;
} SolverRadiationConfigC;

typedef struct SolverChtConfigC {
    int32_t coupling_mode;
    int32_t max_cht_iters;
    int32_t enable_radiation_coupling;
    int32_t pad0;
    double r_contact;
    double aitken_omega_init;
    double cht_tol;
    double h_robin;
} SolverChtConfigC;

CFD_SOLVER_API int32_t cfd_solver_run_flow_ex(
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
    const SolverPatchBcC* patches,
    const SolverConfigC* cfg,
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
);

CFD_SOLVER_API int32_t cfd_solver_run_compressible(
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
    const SolverConfigC* cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    double* rho_io,
    double* u_io,
    double* p_io,
    double* t_io,
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_run_harmonic_balance(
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
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg,
    const SolverHarmonicConfigC* hb_cfg,
    double* u_slices_io,
    double* p_slices_io,
    double* t_slices_io,
    double* turb_slices_io,
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_compute_boundary_forces(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* u_cell,
    const double* p_cell,
    const double* t_cell,
    const double* mu_eff_cell,
    const double* kappa_eff_cell,
    SolverForcesReportC* forces_out
);

CFD_SOLVER_API int32_t cfd_solver_slice_plane(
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

CFD_SOLVER_API int32_t cfd_solver_verify_gpu_precond_parity(
    int32_t n_cells,
    int32_t precond_mode,
    int32_t backend_mode,
    double* max_err_out,
    int32_t* iters_out,
    double* gpu_ms_out
);

CFD_SOLVER_API const char* cfd_solver_cuda_info_json(void);

CFD_SOLVER_API int32_t cfd_solver_cuda_verify_parity(
    int32_t n_cells,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
);

CFD_SOLVER_API int32_t cfd_solver_run_radiation_cht(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa_tensor,
    const double* cell_kappa,
    const int32_t* cell_region,
    const double* cell_q_vol,
    const double* face_mass_flux,
    int32_t n_patches,
    const SolverPatchBcC* patches,
    const double* patch_emissivity,
    const double* patch_specularity,
    const SolverConfigC* cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverRadiationConfigC* rad_cfg,
    const SolverChtConfigC* cht_cfg,
    double* t_io,
    double* g_io,
    double* q_rad_wall_out,
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_compute_s2s_viewfactors(
    int32_t n_surfaces,
    const int32_t* vert_offsets,
    const double* verts_xyz,
    const double* inward_normals,
    const double* areas,
    const double* emissivities,
    const double* temperatures,
    int32_t enable_sinkhorn,
    double* vf_out,
    double* radiosity_out,
    double* q_net_out
);

CFD_SOLVER_API int32_t cfd_solver_verify_gpu_radiation_parity(
    int32_t mode,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
);

#include "cfd_solver_phase3_abi.h"
#include "cfd_solver_phase4_abi.h"
#include "cfd_solver_phase5a_abi.h"
#include "cfd_solver_phase5c_abi.h"
#include "cfd_solver_phase5d_abi.h"
#include "cfd_solver_phase5e_abi.h"
#include "cfd_solver_phase5h_abi.h"
#include "cfd_solver_phase5i_abi.h"

#ifdef __cplusplus
}
#endif
