#pragma once

/* Phase 5A: Electromagnetics (Low-Rm A-phi, FreeMHD Spherical DtN, All-Mach
 * IMEX-MHD), Koopman-TDFN Battery + ROS2 Thermal Runaway, and Green H2
 * PEMWE/PEMFC Electrolyzer C-ABI.
 *
 * All structs use explicit 8-byte alignment and are layout-verified against
 * `abi/cfd_abi.toml` at build and load time via `cfd_solver_abi_layout_json()`.
 */

#include <stdint.h>

typedef enum SolverPhase5aMhdModeC {
    PHASE5A_MHD_FREE_DTN = 0,
    PHASE5A_MHD_IMEX = 1,
    PHASE5A_MHD_LOW_RM_APHI_HODGE = 2
} SolverPhase5aMhdModeC;

typedef enum SolverPhase5aEosTypeC {
    PHASE5A_EOS_IDEAL_GAS = 0,
    PHASE5A_EOS_STIFFENED_GAS = 1,
    PHASE5A_EOS_NOBLE_ABEL = 2,
    PHASE5A_EOS_VAN_DER_WAALS = 3
} SolverPhase5aEosTypeC;

typedef enum SolverPhase5aBatteryModeC {
    PHASE5A_BATT_KOOPMAN_TDFN = 0,
    PHASE5A_BATT_SDIRK2_400CV_TDFN = 1,
    PHASE5A_BATT_ROS2_RUNAWAY = 2,
    PHASE5A_BATT_COUPLED_TDFN_RUNAWAY = 3
} SolverPhase5aBatteryModeC;

typedef enum SolverPhase5aElectrolyzerModeC {
    PHASE5A_ELEC_PEM_ELECTROLYZER = 0,
    PHASE5A_ELEC_PEM_FUEL_CELL = 1
} SolverPhase5aElectrolyzerModeC;

typedef struct SolverPhase5aMhdConfigC {
    int32_t mode;
    int32_t eos_type;
    int32_t dtn_l_max;
    int32_t max_linear_iters;
    int32_t n_steps;
    int32_t enable_supersonic_adv;
    double dt;
    double mu0;
    double sigma_elec;
    double theta_imex;
    double gamma_eos;
    double p_inf;
    double b_cov;
    double a_vdw;
    double tol_rel;
} SolverPhase5aMhdConfigC;

typedef struct SolverPhase5aBatteryConfigC {
    int32_t mode;
    int32_t n_koopman_modes;
    int32_t n_radial_cv;
    int32_t n_steps;
    double dt;
    double c_rate;
    double t_init_k;
    double t_ambient_k;
    double h_conv;
    double q_ext_w_m3;
    double t_runaway_onset_k;
    double soc_init;
    double rtol_ros2;
} SolverPhase5aBatteryConfigC;

typedef struct SolverPhase5aElectrolyzerConfigC {
    int32_t cell_mode;
    int32_t enable_bubble_blockage;
    int32_t n_gdl_cv;
    int32_t max_gdl_iters;
    double temperature_k;
    double p_anode_pa;
    double p_cathode_pa;
    double active_area_m2;
    double membrane_thickness_m;
    double theta_contact_deg;
    double s_channel;
    double gdl_thickness_m;
    double gdl_porosity;
    double gdl_permeability_m2;
} SolverPhase5aElectrolyzerConfigC;

/* 3D unstructured polyhedral FreeMHD Spherical Harmonic DtN (L_max <= 12,
 * SPD Woodbury-Cholesky) and Low-Rm A-phi + 2-pass Hodge div(B)=0 solver.
 *
 * face_bc_tag[n_faces]:
 *   0 = internal, 1 = insulating wall, 2 = conducting wall (phi=0 / A=0),
 *   3 = spherical outer DtN boundary, 4 = zero-gradient / symmetry.
 *
 * telemetry_out (optional [6]):
 *   [0] max_div_b, [1] total_joule_w, [2] max_b_mag, [3] max_lorentz_mag,
 *   [4] dtn_r_eff, [5] linear_iters_total
 */
CFD_SOLVER_API int32_t cfd_solver_phase5a_mhd_free_dtn(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* face_bc_tag,       /* optional [n_faces] */
    const double* j_ext_cell,         /* optional [3 * n_cells] external current density [A/m^2] */
    const double* u_cell,             /* optional [3 * n_cells] velocity [m/s] */
    const double* b_ext_cell,         /* optional [3 * n_cells] applied magnetic field [T] */
    const SolverPhase5aMhdConfigC* cfg,
    double* a_vec_out,                /* optional [3 * n_cells] vector potential A [T*m] */
    double* b_cell_out,               /* optional [3 * n_cells] divergence-free B [T] */
    double* phi_b_face_out,           /* optional [n_faces] magnetic face flux [Wb] */
    double* phi_e_out,                /* optional [n_cells] electric potential phi [V] */
    double* j_cell_out,               /* optional [3 * n_cells] current density J [A/m^2] */
    double* lorentz_out,              /* optional [3 * n_cells] Lorentz force J x B [N/m^3] */
    double* q_joule_out,              /* optional [n_cells] Joule heating |J|^2/sigma [W/m^3] */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* 3D All-Mach / All-Alfven semi-implicit Crank-Nicolson IMEX-MHD stepper
 * with 4 real-gas EOS models, positivity preservation, optional supersonic
 * advective pressure flux, and 2-pass Hodge div(B)=0 projection.
 *
 * telemetry_out (optional [6]):
 *   [0] max_div_b, [1] min_pressure, [2] min_density,
 *   [3] total_magnetic_energy, [4] total_kinetic_energy, [5] max_cfl_acoustic
 */
CFD_SOLVER_API int32_t cfd_solver_phase5a_mhd_imex_step(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* face_bc_tag,       /* optional [n_faces] */
    const SolverPhase5aMhdConfigC* cfg,
    double* rho_io,                   /* [n_cells] density [kg/m^3] */
    double* u_io,                     /* [3 * n_cells] velocity [m/s] */
    double* p_io,                     /* [n_cells] pressure [Pa] */
    double* b_io,                     /* [3 * n_cells] magnetic field [T] */
    double* phi_b_face_io,            /* optional [n_faces] magnetic face flux [Wb] */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* P2D-TDFN Battery (Koopman Spectral ROM M <= 12 or 400-CV SDIRK2 reference)
 * and 4-stage Hatchard-Spotnitz ROS2 Thermal Runaway (+ coupled TDFN->ROS2).
 *
 * state_io (optional [6]): [c_sei, c_ne, alpha_p, c_el, t_sei, T_K] for ROS2
 *   or coupled handoff (initialized to standard fresh-cell defaults if NULL).
 * v_term_out / t_cell_out / soc_out / q_total_out: optional [n_steps] histories.
 * telemetry_out (optional [8]):
 *   [0] final_v_term_v, [1] final_t_k, [2] final_soc, [3] max_t_k,
 *   [4] solid_diff_ms, [5] runaway_energy_rel_err, [6] runaway_triggered (0/1),
 *   [7] ros2_steps_taken
 */
CFD_SOLVER_API int32_t cfd_solver_phase5a_battery_step(
    const SolverPhase5aBatteryConfigC* cfg,
    double* state_io,                 /* optional [6] runaway state */
    double* v_term_out,               /* optional [n_steps] terminal voltage [V] */
    double* t_cell_out,               /* optional [n_steps] cell temperature [K] */
    double* soc_out,                  /* optional [n_steps] state of charge [-] */
    double* q_total_out,              /* optional [n_steps] volumetric heat [W/m^3] */
    double* telemetry_out,            /* optional [8] */
    SolverReportC* report_out
);

/* PEM Water Electrolyzer (PEMWE) & PEM Fuel Cell (PEMFC) MEA polarization
 * sweep with bubble-blockage A_EC = A_0*(1 - Theta_gas), exact Faraday H2/O2
 * stoichiometry, and 32-CV nonlinear Leverett-J porous GDL/PTL saturation FVM.
 *
 * telemetry_out (optional [6]):
 *   [0] max_faraday_stoich_err, [1] max_theta_gas, [2] min_s_l_cl,
 *   [3] max_s_l_cl, [4] mean_efficiency, [5] max_gdl_residual
 */
CFD_SOLVER_API int32_t cfd_solver_phase5a_electrolyzer_eval(
    int32_t n_points,
    const double* j_app_in,           /* [n_points] current density [A/m^2] */
    const SolverPhase5aElectrolyzerConfigC* cfg,
    double* v_cell_out,               /* [n_points] cell voltage [V] */
    double* e_rev_out,                /* optional [n_points] Nernst potential [V] */
    double* eta_act_out,              /* optional [n_points] activation overpotential [V] */
    double* eta_ohm_out,              /* optional [n_points] ohmic overpotential [V] */
    double* eta_conc_out,             /* optional [n_points] concentration overpotential [V] */
    double* theta_gas_out,            /* optional [n_points] gas bubble coverage [-] */
    double* s_l_cl_out,               /* optional [n_points] liquid saturation at CL [-] */
    double* n_dot_h2_out,             /* optional [n_points] H2 molar flux [mol/s] */
    double* n_dot_o2_out,             /* optional [n_points] O2 molar flux [mol/s] */
    double* q_heat_w_out,             /* optional [n_points] waste heat rate [W] */
    double* efficiency_out,           /* optional [n_points] HHV/LHV efficiency [-] */
    double* telemetry_out,            /* optional [6] */
    SolverReportC* report_out
);

/* Verify all 4 zero-atomic Gather-Only FP64 Phase 5A kernels (CPU vs CUDA GPU
 * when CFD_ENABLE_CUDA=1 and device available; CPU gather vs reference otherwise).
 * Arrays have length 4: [0]=Lorentz/Joule/Hodge, [1]=IMEX SpMV,
 * [2]=Koopman+BV+ROS2, [3]=Electrolyzer Bubble/Leverett-J.
 */
CFD_SOLVER_API int32_t cfd_solver_phase5a_verify_cuda_parity(
    int32_t n_cells,
    double* max_err_out,              /* [4] */
    double* cpu_ms_out,               /* [4] */
    double* gpu_ms_out,               /* [4] */
    int32_t* gpu_used_out             /* optional scalar (1 if GPU ran, else 0) */
);
