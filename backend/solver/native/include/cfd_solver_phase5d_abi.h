#pragma once

/* Phase 5D: 4-Regime Messinger/Myers Icing (faMesh), All-Knudsen AP-DUGKS
 * + Charring-Pyrolysis Ablation, Anisotropic LTNE/3D-Biot Poroelasticity,
 * Monolithic Complex Solid-FVM <-> Helmholtz-PML Vibroacoustics & 4 Gather-Only
 * FP64 CUDA Kernels C-ABI.
 *
 * All structs use explicit 8-byte alignment and are layout-verified against
 * `abi/cfd_abi.toml` at build and load time via `cfd_solver_abi_layout_json()`.
 */

#include <stdint.h>

typedef enum SolverPhase5dIcingRegimeC {
    PHASE5D_ICING_DRY = 0,
    PHASE5D_ICING_RIME = 1,
    PHASE5D_ICING_GLAZE = 2,
    PHASE5D_ICING_RUNNING_WET = 3
} SolverPhase5dIcingRegimeC;

typedef enum SolverPhase5dDugksModeC {
    PHASE5D_DUGKS_POISEUILLE = 0,
    PHASE5D_DUGKS_HYBRID_SWITCH = 1,
    PHASE5D_DUGKS_CHARRING_ABLATION = 2
} SolverPhase5dDugksModeC;

typedef enum SolverPhase5dBiotVibroModeC {
    PHASE5D_BV_LTNE_HEX = 0,
    PHASE5D_BV_BIOT_POROELASTIC = 1,
    PHASE5D_BV_VIBROACOUSTIC_FSI = 2
} SolverPhase5dBiotVibroModeC;

typedef struct SolverPhase5dIcingConfigC {
    int32_t n_sweeps;
    int32_t enable_runback;
    int32_t n_substeps;
    int32_t pad0;
    double dt_accretion;
    double t_inf_k;
    double t_sub_k;
    double p_inf_pa;
    double v_inf_m_s;
    double lwc_kg_m3;
    double rh_inf;
    double h_sub;
    double r_rec;
    double rho_ice;
    double k_ice;
    double l_f;
    double mvd_um;
    double chord_m;
} SolverPhase5dIcingConfigC;

typedef struct SolverPhase5dDugksAblationConfigC {
    int32_t mode;
    int32_t nx_gh;
    int32_t ny_half;
    int32_t n_steps;
    double dt;
    double knudsen;
    double t_wall_k;
    double a_x_drive;
    double prandtl;
    double kn_switch_hi;
    double kn_switch_lo;
    double rho_virgin;
    double rho_char;
    double c_h0;
    double lambda_blow;
    double h_recovery;
    double slab_length_m;
    double emissivity;
    double k_virgin;
    double k_char;
} SolverPhase5dDugksAblationConfigC;

typedef struct SolverPhase5dBiotVibroConfigC {
    int32_t mode;
    int32_t n_cells_solid;
    int32_t n_cells_fluid;
    int32_t n_steps;
    double dt;
    double young_modulus;
    double poisson_ratio;
    double alpha_biot;
    double m_biot;
    double k_perm;
    double mu_fluid;
    double biot_stab_tau;
    double rho_solid;
    double eta_loss;
    double rho_fluid;
    double c_fluid;
    double omega_rad_s;
    double pml_length_m;
    double pml_sigma_max;
    double pml_3d_weight;
} SolverPhase5dBiotVibroConfigC;

/* 4-Regime Messinger/Myers Icing + Gather-Only Upstream Runback CSR Sweep.
 *  telemetry_out (optional [8]):
 *    [0] max_mass_rel_err, [1] max_enthalpy_rel_err, [2] total_ice_mass_kg,
 *    [3] total_runback_out_kg_s, [4] max_b_ice_m, [5] langmuir_k_inertia,
 *    [6] langmuir_beta_stag, [7] n_glaze_faces
 */
CFD_SOLVER_API int32_t cfd_solver_phase5d_icing_eval(
    int32_t n_faces,
    const double* area_in,            /* [n_faces] m^2 */
    const double* h_c_in,             /* [n_faces] W/(m^2*K) */
    const double* beta_in,            /* [n_faces] collection efficiency */
    const double* q_anti_in,          /* optional [n_faces] W/m^2 */
    const int32_t* up_row_ptr,        /* optional [n_faces + 1] */
    const int32_t* up_col_idx,        /* optional [nnz] */
    const double* up_frac,            /* optional [nnz] */
    const SolverPhase5dIcingConfigC* cfg,
    double* b_ice_io,                 /* [n_faces] ice thickness [m] */
    double* t_surf_out,               /* [n_faces] surface temperature [K] */
    double* f_freeze_out,             /* [n_faces] freezing fraction in [0, 1] */
    double* m_ice_out,                /* [n_faces] freezing flux [kg/(m^2*s)] */
    double* m_evap_out,               /* [n_faces] evaporation flux [kg/(m^2*s)] */
    double* m_rb_out,                 /* [n_faces] runback outflow [kg/(m^2*s)] */
    int32_t* regime_out,              /* [n_faces] SolverPhase5dIcingRegimeC */
    double* telemetry_out,            /* optional [8] */
    SolverReportC* report_out
);

/* All-Knudsen AP-DUGKS Poiseuille & Hybrid Kn_GLL V-DUGKS Switcher.
 *  telemetry_out (optional [8]):
 *    [0] mass_flow_Q, [1] kn_input, [2] max_gram_mass_err,
 *    [3] max_gram_energy_err, [4] hybrid_active_frac,
 *    [5] hybrid_ram_savings_pct, [6] hybrid_flux_continuity_err,
 *    [7] n_dvs_total
 */
CFD_SOLVER_API int32_t cfd_solver_phase5d_vdugks_eval(
    int32_t ny_cells,
    const SolverPhase5dDugksAblationConfigC* cfg,
    double* ux_out,                   /* [ny_cells] */
    double* qx_out,                   /* optional [ny_cells] */
    double* kn_gll_out,               /* optional [ny_cells] */
    int32_t* active_dvs_out,          /* optional [ny_cells] */
    double* telemetry_out,            /* optional [8] */
    SolverReportC* report_out
);

/* 1D Charring-Pyrolysis Ablation + Mickley Blowing + Nonlinear SEB.
 *  telemetry_out (optional [8]):
 *    [0] s_dot_m_s, [1] s_dot_analytical_m_s, [2] t_surface_k,
 *    [3] mass_conservation_err, [4] seb_residual_rel, [5] blowing_ratio_phi,
 *    [6] total_recession_m, [7] char_fraction_mean
 */
CFD_SOLVER_API int32_t cfd_solver_phase5d_ablation_eval(
    int32_t n_cells,
    const SolverPhase5dDugksAblationConfigC* cfg,
    double* t_out,                    /* [n_cells] temperature [K] */
    double* rho_out,                  /* optional [n_cells] solid density [kg/m^3] */
    double* mdot_g_out,               /* optional [n_cells] pyrolysis gas flux [kg/(m^2*s)] */
    double* telemetry_out,            /* optional [8] */
    SolverReportC* report_out
);

/* Anisotropic LTNE/HEX, Monolithic 1D/3D Terzaghi-Biot Poroelasticity,
 * and Monolithic Complex Solid-FVM <-> Helmholtz-PML Vibroacoustics.
 *  Mode 0 (LTNE_HEX):
 *    field_a_out[n_cells]=T_f, field_b_out[n_cells]=T_s, field_c_out[n_cells]=q_vol
 *    telemetry_out[8]: [0] energy_balance_rel_err, [1] hex_effectiveness,
 *      [2] max_tf_k, [3] max_ts_k, [4] darcy_dp_pa, [5..7]=0
 *  Mode 1 (BIOT_POROELASTIC):
 *    field_a_out[n_cells]=u_z, field_b_out[n_cells]=p, field_c_out[n_cells]=p_exact
 *    telemetry_out[8]: [0] consolidation_l2_rel_err, [1] undrained_p0_ratio,
 *      [2] max_checkerboard_osc, [3] max_disp_m, [4] dirac_power_rel_err,
 *      [5] final_time_s, [6..7]=0
 *  Mode 2 (VIBROACOUSTIC_FSI):
 *    field_a_out[n_solid]=|u_s|, field_b_out[n_fluid]=|p_f|, field_c_out[n_fluid]=Re(p_f)
 *    telemetry_out[8]: [0] active_power_rel_err, [1] dry_res_freq_hz,
 *      [2] wet_res_freq_hz, [3] added_mass_shift_pct, [4] pml_reflection_ratio,
 *      [5] dirac_power_in_w, [6] dirac_power_out_w, [7] fsi_interface_residual
 */
CFD_SOLVER_API int32_t cfd_solver_phase5d_biot_vibro_eval(
    int32_t n_cells,
    const SolverPhase5dBiotVibroConfigC* cfg,
    double* field_a_out,
    double* field_b_out,
    double* field_c_out,
    double* telemetry_out,            /* optional [8] */
    SolverReportC* report_out
);

/* Verify all 4 zero-atomic Gather-Only FP64 Phase 5D kernels (CPU vs CUDA GPU):
 *   [0]=Messinger Icing, [1]=V-DUGKS Face Flux,
 *   [2]=3D Biot+LTNE Residual, [3]=Complex Vibroacoustic SpMV.
 */
CFD_SOLVER_API int32_t cfd_solver_phase5d_verify_cuda_parity(
    int32_t n_items,
    double* max_err_out,              /* [4] */
    double* cpu_ms_out,               /* [4] */
    double* gpu_ms_out,               /* [4] */
    int32_t* gpu_used_out             /* optional scalar */
);
