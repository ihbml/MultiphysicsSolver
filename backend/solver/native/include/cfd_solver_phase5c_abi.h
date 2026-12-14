#pragma once

/* Phase 5C: LPBF Melting/Solidification + Multi-Bounce Complex Fresnel
 * Raytracing, Entropy-Compatible High-Wi Bernoulli-Frechet Log-Conformation
 * Viscoelasticity, 4-Way GPU CFD-DEM & Adaptive Wheeler QMOM/EQMOM C-ABI.
 *
 * All structs use explicit 8-byte alignment and are layout-verified against
 * `abi/cfd_abi.toml` at build and load time via `cfd_solver_abi_layout_json()`.
 */

#include <stdint.h>

typedef enum SolverPhase5cInterfaceSchemeC {
    PHASE5C_IFACE_PLIC = 0,
    PHASE5C_IFACE_THINC = 1
} SolverPhase5cInterfaceSchemeC;

typedef enum SolverPhase5cElasticModelC {
    PHASE5C_ELASTIC_OLDROYD_B = 0,
    PHASE5C_ELASTIC_GIESEKUS = 1,
    PHASE5C_ELASTIC_LINEAR_PTT = 2,
    PHASE5C_ELASTIC_EXPONENTIAL_PTT = 3
} SolverPhase5cElasticModelC;

typedef enum SolverPhase5cViscosityModelC {
    PHASE5C_VISC_NEWTONIAN = 0,
    PHASE5C_VISC_CARREAU_YASUDA = 1,
    PHASE5C_VISC_HERSCHEL_BULKLEY = 2
} SolverPhase5cViscosityModelC;

typedef enum SolverPhase5cDragModelC {
    PHASE5C_DRAG_CREEPING = 0,
    PHASE5C_DRAG_GIDASPOW = 1,
    PHASE5C_DRAG_PLATELET_2026 = 2
} SolverPhase5cDragModelC;

typedef struct SolverPhase5cLpbfConfigC {
    int32_t interface_scheme;
    int32_t max_ray_bounces;
    int32_t n_rays;
    int32_t n_steps;
    double dt;
    double rho_metal;
    double cp_metal;
    double k_metal;
    double mu_metal;
    double latent_heat;
    double t_solidus;
    double t_liquidus;
    double mush_coeff;
    double sigma0;
    double dsigma_dt;
    double t_boil;
    double recoil_factor;
    double opt_n;
    double opt_k;
    double laser_power_w;
    double laser_radius_m;
    double wall_t_k;
} SolverPhase5cLpbfConfigC;

typedef struct SolverPhase5cViscoConfigC {
    int32_t elastic_model;
    int32_t viscosity_model;
    int32_t high_order_entropy;
    int32_t n_steps;
    double dt;
    double rho;
    double lambda_relax;
    double eta_polymer;
    double mobility_alpha;
    double extensibility_eps;
    double mu_solvent;
    double mu_inf;
    double yield_stress;
    double power_index;
    double devss_gamma;
    double grad_p;
} SolverPhase5cViscoConfigC;

typedef struct SolverPhase5cDemQmomConfigC {
    int32_t drag_model;
    int32_t n_steps;
    int32_t qmom_nodes;
    int32_t enable_eqmom;
    double dt;
    double young_eff;
    double shear_eff;
    double restitution;
    double friction;
    double rolling_angle;
    double rho_gas;
    double mu_gas;
    double gravity_z;
    double coalescence_rate;
    double breakup_rate;
    double daughter_vol_frac;
    double log_variance;
} SolverPhase5cDemQmomConfigC;

/* LPBF Melting/Solidification evaluator:
 *  - Runs 1D exact-enthalpy-plateau Stefan diffusion with Kahan compensation
 *    (n_cells cells of width dx_stefan, initial enthalpy E_io[n_cells], output T_out[n_cells], f_liq_out[n_cells])
 *  - Evaluates Birikh thermocapillary Marangoni layer (u_birikh_out[n_cells])
 *  - Runs 3D multi-bounce complex Fresnel raytracing on a keyhole cone
 *  telemetry_out (optional [10]):
 *    [0] stefan_energy_rel_err, [1] melt_front_m, [2] birikh_net_flux,
 *    [3] ray_incident_w, [4] ray_absorbed_w, [5] ray_escaped_w,
 *    [6] ray_unresolved_w, [7] ray_single_bounce_absorbed_w,
 *    [8] peak_recoil_pa, [9] ray_total_hits
 */
CFD_SOLVER_API int32_t cfd_solver_phase5c_lpbf_eval(
    int32_t n_cells,
    double dx_stefan,
    double keyhole_depth_m,
    double keyhole_radius_m,
    const SolverPhase5cLpbfConfigC* cfg,
    double* e_io,                     /* [n_cells] volumetric enthalpy [J/m^3] */
    double* t_out,                    /* [n_cells] temperature [K] */
    double* f_liq_out,                /* [n_cells] liquid fraction in [0, 1] */
    double* u_birikh_out,             /* optional [n_cells] Birikh velocity [m/s] */
    double* telemetry_out,            /* optional [10] */
    SolverReportC* report_out
);

/* Entropy-compatible High-Wi Bernoulli-Frechet Log-Conformation advance
 * across n_cells (with optional 1D steady channel profile when cfg->grad_p > 0).
 *  psi_io: [9 * n_cells] row-major 3x3 symmetric log-conformation tensors
 *  grad_u_in: [9 * n_cells] row-major 3x3 velocity gradient tensors G
 *  telemetry_out (optional [6]):
 *    [0] min_eig_b, [1] max_entropy_excess, [2] total_elastic_energy,
 *    [3] total_dissipation, [4] channel_max_n1, [5] channel_max_u
 */
CFD_SOLVER_API int32_t cfd_solver_phase5c_visco_step(
    int32_t n_cells,
    const SolverPhase5cViscoConfigC* cfg,
    double* psi_io,                   /* [9 * n_cells] */
    const double* grad_u_in,          /* [9 * n_cells] */
    double* b_out,                    /* optional [9 * n_cells] conformation B = exp(Psi) */
    double* tau_out,                  /* optional [9 * n_cells] polymeric stress tau */
    double* energy_out,               /* optional [n_cells] */
    double* dissipation_out,          /* optional [n_cells] */
    double* min_eig_out,              /* optional [n_cells] */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* 3D DEM + 21-bit Morton Spatial Hash + 32-band MDR Cattaneo-Mindlin-Deresiewicz
 * + Perrin/Jeffery spheroid & Platelet2026 hydrodynamics + Poinsot precession
 * + optional 4-way coupled fluid momentum exchange.
 *  pos_io: [3 * n_particles], vel_io: [3 * n_particles],
 *  omega_io: [3 * n_particles], axis_io: [3 * n_particles],
 *  radius_in: [n_particles], mass_in: [n_particles], aspect_in: [n_particles]
 *  u_fluid_io: optional [3] mean cell fluid velocity [m/s] (4-way updated if non-NULL)
 *  telemetry_out (optional [6]):
 *    [0] total_momentum_x, [1] total_momentum_y, [2] total_momentum_z,
 *    [3] total_kinetic_energy, [4] total_contacts, [5] hash_candidates
 */
CFD_SOLVER_API int32_t cfd_solver_phase5c_dem_step(
    int32_t n_particles,
    const SolverPhase5cDemQmomConfigC* cfg,
    double* pos_io,
    double* vel_io,
    double* omega_io,
    double* axis_io,
    const double* radius_in,
    const double* mass_in,
    const double* aspect_in,
    double* u_fluid_io,               /* optional [3] fluid velocity */
    double fluid_vol_m3,              /* > 0 enables 4-way reaction onto u_fluid_io */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* Adaptive Wheeler QMOM / Lognormal EQMOM + Death-Rate-CFL Realizable PBE
 * across n_cells, each holding 6 moments [m0..m5] (N = 3 quadrature nodes).
 *  telemetry_out (optional [6]):
 *    [0] all_realizable (1/0), [1] max_m3_rel_err, [2] max_wheeler_rel_err,
 *    [3] min_m0, [4] max_m0, [5] eqmom_fitted_var
 */
CFD_SOLVER_API int32_t cfd_solver_phase5c_qmom_step(
    int32_t n_cells,
    const SolverPhase5cDemQmomConfigC* cfg,
    double* moments_io,               /* [6 * n_cells] */
    double* quad_x_out,               /* optional [3 * n_cells] */
    double* quad_w_out,               /* optional [3 * n_cells] */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* Verify all 4 zero-atomic Gather-Only FP64 Phase 5C kernels (CPU vs CUDA GPU):
 *   [0]=LPBF gatherHeat, [1]=Log-Conformation gatherLog,
 *   [2]=DEM Morton gatherContact, [3]=QMOM gatherPopulation.
 */
CFD_SOLVER_API int32_t cfd_solver_phase5c_verify_cuda_parity(
    int32_t n_items,
    double* max_err_out,              /* [4] */
    double* cpu_ms_out,               /* [4] */
    double* gpu_ms_out,               /* [4] */
    int32_t* gpu_used_out             /* optional scalar */
);
