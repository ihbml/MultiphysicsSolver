#pragma once

#include <stdint.h>

/* =========================================================================
 * Phase 3C (Acoustics), Phase 3D (Species & Stiff Chemistry), and
 * Phase 3E (Multiphase VOF, CSF, Cavitation, DPM & 2D Wall-Film) C-ABI
 * Included inside `extern "C"` by `cfd_solver_abi.h`.
 * ========================================================================= */

typedef enum SolverAcousticsModelC {
    ACOUSTICS_HELMHOLTZ_PML = 0,
    ACOUSTICS_FWH_1A = 1,
    ACOUSTICS_PROUDMAN_RANS = 2
} SolverAcousticsModelC;

typedef enum SolverAcousticsPrecondC {
    ACOUSTICS_PRECOND_JACOBI = 0,
    ACOUSTICS_PRECOND_CSL_ILU0 = 1,
    ACOUSTICS_PRECOND_CSL_ISAI0 = 2
} SolverAcousticsPrecondC;

typedef enum SolverChemistryMechanismC {
    CHEM_MECH_H2_O2_AR_9S = 0,
    CHEM_MECH_CH4_AIR_5S = 1,
    CHEM_MECH_SYNGAS_CH4_CO_H2_AIR_7S = 2
} SolverChemistryMechanismC;

typedef enum SolverChemistryIntegratorC {
    CHEM_INT_ROS3P = 0,
    CHEM_INT_MPRK22 = 1
} SolverChemistryIntegratorC;

typedef enum SolverChemistryReactorC {
    CHEM_REACTOR_CONST_P = 0,
    CHEM_REACTOR_CONST_V = 1
} SolverChemistryReactorC;

typedef enum SolverChemistryTciC {
    CHEM_TCI_LAMINAR = 0,
    CHEM_TCI_EDC = 1,
    CHEM_TCI_PASR = 2
} SolverChemistryTciC;

typedef enum SolverVofAdvectionC {
    VOF_ADV_THINC_QQ_MULES = 0,
    VOF_ADV_MULES_ONLY = 1
} SolverVofAdvectionC;

typedef enum SolverCavitationModelC {
    CAV_MODEL_NONE = 0,
    CAV_MODEL_SCHNERR_SAUER = 1,
    CAV_MODEL_KUNZ = 2,
    CAV_MODEL_ZGB = 3,
    CAV_MODEL_LEE = 4
} SolverCavitationModelC;

typedef struct SolverAcousticsConfigC {
    int32_t model;
    int32_t precond_mode;
    int32_t max_iters;
    int32_t restart_m;
    double omega_rad_s;
    double rho0;
    double c0;
    double csl_beta;
    double pml_thickness;
    double pml_sigma_max;
    double tol_rel;
    double particle_radius;
    double rho_particle;
    double c_particle;
    double p_ref;
    double pad0;
} SolverAcousticsConfigC;

typedef struct SolverChemistryConfigC {
    int32_t mechanism_id;
    int32_t integrator_mode;
    int32_t reactor_mode;
    int32_t tci_mode;
    int32_t enable_soret;
    int32_t enable_wall_catalysis;
    int32_t max_substeps;
    int32_t pad0;
    double dt;
    double rtol;
    double atol;
    double pressure_pa;
    double mprk_alpha;
    double wall_washcoat_thickness;
    double wall_tortuosity;
} SolverChemistryConfigC;

typedef struct SolverVofConfigC {
    int32_t advection_mode;
    int32_t mules_iters;
    int32_t cavitation_model;
    int32_t enable_csf;
    double rho_l;
    double rho_g;
    double mu_l;
    double mu_g;
    double sigma;
    double p_vap;
    double thinc_beta;
    double c_evap;
    double c_cond;
    double bubble_n0;
    double dt;
    double gravity[3];
    double p_ref;
    double alpha_nuc;
} SolverVofConfigC;

/* Phase 3C: Acoustics (Helmholtz-PML BSR2 + CSL + Gor'kov + Proudman, and Farassat 1A FWH + Welch PSD) */
CFD_SOLVER_API int32_t cfd_solver_run_acoustics_helmholtz(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* rho_cell,
    const double* c_cell,
    const double* src_re,
    const double* src_im,
    const int32_t* patch_bc_type,     /* per boundary face or nullptr: 0=Neumann, 1=Dirichlet, 2=Sommerfeld/Robin */
    const double* patch_bc_re,
    const double* patch_bc_im,
    const double* pml_box_inner,      /* [xmin, ymin, zmin, xmax, ymax, zmax] interior box, or nullptr for no PML */
    const double* k_turb_cell,        /* optional for Proudman RANS noise */
    const double* eps_turb_cell,      /* optional for Proudman RANS noise */
    const SolverAcousticsConfigC* ac_cfg,
    double* p_re_out,
    double* p_im_out,
    double* gorkov_u_out,             /* optional [n_cells] */
    double* f_rad_out,                /* optional [3*n_cells] */
    double* proudman_pa_out,          /* optional [n_cells] */
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_eval_fwh_farassat1a(
    int32_t n_patches,
    int32_t n_times,
    int32_t n_observers,
    const double* times,              /* [n_times] monotonically increasing */
    const double* patch_pos,          /* [n_times * n_patches * 3] */
    const double* patch_normal,       /* [n_times * n_patches * 3] */
    const double* patch_area,         /* [n_times * n_patches] */
    const double* patch_vel_surf,     /* [n_times * n_patches * 3] or nullptr */
    const double* patch_vel_fluid,    /* [n_times * n_patches * 3] or nullptr */
    const double* patch_rho,          /* [n_times * n_patches] or nullptr */
    const double* patch_p,            /* [n_times * n_patches] */
    int32_t permeable,
    const double* observer_pos,       /* [n_observers * 3] */
    int32_t n_obs_times,
    const double* obs_times,          /* [n_obs_times] */
    const SolverAcousticsConfigC* ac_cfg,
    double* p_thickness_out,          /* [n_observers * n_obs_times] */
    double* p_loading_out,            /* [n_observers * n_obs_times] */
    double* oaspl_db_out,             /* optional [n_observers] */
    int32_t n_third_oct,              /* optional number of 1/3-octave bands (e.g. 24) */
    const double* third_oct_fc,       /* optional [n_third_oct] center frequencies [Hz] */
    double* third_oct_spl_out         /* optional [n_observers * n_third_oct] */
);

/* Phase 3D: Species & Stiff Chemistry (ROS3P / MPRK22, Analytic Troe/SRI Jacobian, EDC/PaSR, Transport & Catalysis) */
CFD_SOLVER_API int32_t cfd_solver_step_stiff_chemistry(
    int64_t n_cells,
    int32_t n_species,
    const SolverChemistryConfigC* chem_cfg,
    const double* k_turb_cell,        /* optional [n_cells] for EDC/PaSR */
    const double* eps_turb_cell,      /* optional [n_cells] for EDC/PaSR */
    const double* nu_lam_cell,        /* optional [n_cells] for EDC/PaSR */
    double* y_io,                     /* [n_cells * n_species] */
    double* t_io,                     /* [n_cells] */
    double* rho_io,                   /* [n_cells] */
    double* jacobian_fd_err_out,      /* optional scalar: max analytic vs FD Jacobian error on cell 0 */
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_eval_species_transport_catalysis(
    int64_t n_cells,
    int32_t n_species,
    const SolverChemistryConfigC* chem_cfg,
    const double* y_cell,             /* [n_cells * n_species] */
    const double* grad_y_cell,        /* optional [n_cells * n_species * 3] */
    const double* grad_t_cell,        /* optional [n_cells * 3] */
    const double* t_cell,             /* [n_cells] */
    const double* p_cell,             /* [n_cells] */
    const double* wall_dn_cell,       /* optional [n_cells] wall distance for Robin catalysis */
    double* mu_mix_out,               /* [n_cells] Wilke viscosity */
    double* d_km_out,                 /* [n_cells * n_species] Hirschfelder-Curtiss D_{k,m} */
    double* j_diff_out,               /* optional [n_cells * n_species * 3] mass-conserving flux J_k */
    double* y_wall_out,               /* optional [n_cells * n_species] catalytic wall mass fractions */
    double* eta_thiele_out            /* optional [n_cells * n_species] Thiele effectiveness factor */
);

/* Phase 3E: Multiphase VOF (THINC/QQ + Multi-Pass MULES + 7-Term Quartic CSF + Patankar Cavitation + O(1) DPM/EWF) */
CFD_SOLVER_API int32_t cfd_solver_step_vof_multiphase(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* face_vol_flux,      /* [n_faces] volumetric flux U_f . S_f */
    const double* p_cell,             /* optional [n_cells] pressure for cavitation */
    const double* exact_kappa_cell,   /* optional [n_cells] exact curvature override for balanced-force check */
    const SolverVofConfigC* vof_cfg,
    double* alpha_io,                 /* [n_cells] liquid volume fraction in [0, 1] */
    double* p_rgh_io,                 /* optional [n_cells] dynamic pressure p_rgh */
    double* u_io,                     /* optional [3 * n_cells] velocity for balanced-force CSF / hydrostatics */
    double* kappa_out,                /* optional [n_cells] 7-term quartic paraboloid curvature */
    double* mdot_cav_out,             /* optional [n_cells] Patankar cavitation rate [kg/(m^3 s)] */
    double* dmdot_dp_out,             /* optional [n_cells] C^1 derivative dm_dot/dp <= 0 */
    SolverReportC* report_out
);

CFD_SOLVER_API int32_t cfd_solver_step_dpm_wallfilm(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* u_gas_cell,         /* [3 * n_cells] */
    const double* t_gas_cell,         /* [n_cells] */
    const SolverVofConfigC* vof_cfg,
    int32_t n_particles,
    double* part_pos_io,              /* [3 * n_particles] */
    double* part_vel_io,              /* [3 * n_particles] */
    double* part_diam_io,             /* [n_particles] */
    int64_t* part_cell_io,            /* [n_particles] O(1) CellFaceCSR host cell */
    int32_t* part_state_io,           /* [n_particles] 0=active, 1=deposited, 2=evaporated */
    int32_t* total_hops_out,          /* optional scalar: total CellFaceCSR hops */
    double* mass_summary_out          /* optional [4]: [m_part_after, m_film_added, m_evap_added, m_balance_err] */
);

CFD_SOLVER_API int32_t cfd_solver_step_dpm_wallfilm_ex(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* face_patch_ids,    /* optional [n_faces]; if null and patches given, built from patches */
    int32_t n_patches,                /* number of entries in patches (0 for legacy all-wall fallback) */
    const SolverPatchBcC* patches,    /* optional [n_patches] BC descriptors */
    const double* u_gas_cell,         /* [3 * n_cells] */
    const double* t_gas_cell,         /* [n_cells] */
    const SolverVofConfigC* vof_cfg,
    int32_t n_particles,
    double* part_pos_io,              /* [3 * n_particles] */
    double* part_vel_io,              /* [3 * n_particles] */
    double* part_diam_io,             /* [n_particles] */
    int64_t* part_cell_io,            /* [n_particles] O(1) CellFaceCSR host cell */
    int32_t* part_state_io,           /* [n_particles] 0=active, 1=deposited, 2=evaporated, 3=escaped */
    int32_t* total_hops_out,          /* optional scalar: total CellFaceCSR hops */
    double* mass_summary_out,         /* optional [4]: [m_part_after, m_film_added, m_evap_added, m_balance_err] */
    double* mass_escaped_out          /* optional scalar: mass escaped through open flow boundaries */
);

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
    const double* patch_alpha_inlet,  /* optional [n_patches] fixed inlet alpha in [0, 1]; nullptr -> 1.0 */
    const double* exact_kappa_cell,   /* optional [n_cells] exact curvature override */
    int32_t n_steps,                  /* number of macro time steps of size vof_cfg->dt */
    int32_t n_outer,                  /* PIMPLE outer correctors per step (<= 0 -> 2) */
    int32_t n_corr,                   /* PISO pressure correctors per outer iter (<= 0 -> 2) */
    double max_alpha_co,              /* target max alpha Courant number (<= 0 -> 0.25) */
    double c_alpha,                   /* MULES interface compression factor (< 0 -> 0.0) */
    double* alpha_io,                 /* [n_cells] liquid volume fraction in [0, 1] */
    double* u_io,                     /* [3 * n_cells] mixture velocity [m/s] */
    double* p_rgh_io,                 /* [n_cells] dynamic pressure p_rgh = p - rho (g.x) [Pa] */
    double* face_vol_flux_io,         /* optional [n_faces] volumetric flux U_f . S_f [m^3/s] */
    double* kappa_out,                /* optional [n_cells] final interface curvature [m^-1] */
    SolverReportC* report_out
);

#include "cfd_solver_phase3f_abi.h"
