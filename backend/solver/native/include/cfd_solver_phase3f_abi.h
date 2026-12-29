#pragma once

#include <stdint.h>

/* =========================================================================
 * Phase 3F (3D Solid-FVM, Partitioned IQN-ILS/RBF-ALE/DGCL, Monolithic
 * Eulerian Log-Conformation FSI & Turbomachinery AMI/HB) and
 * Phase 3G / Cluster C (Battery 2-RC/Hatchard-Spotnitz, 4-Step MHD,
 * PICA TPS Pyrolysis/Ablation & OPMIS SPH-FVM MLS) C-ABI.
 * Included inside `extern "C"` by `cfd_solver_phase3_abi.h`.
 * ========================================================================= */

typedef enum SolverSolidMaterialC {
    SOLID_MAT_LINEAR_ELASTIC = 0,
    SOLID_MAT_SVK = 1,
    SOLID_MAT_NEO_HOOKEAN = 2
} SolverSolidMaterialC;

typedef enum SolverSolidTransientC {
    SOLID_TRANSIENT_STEADY = 0,
    SOLID_TRANSIENT_NEWMARK_BETA = 1
} SolverSolidTransientC;

typedef enum SolverFsiCouplingC {
    FSI_COUP_AITKEN = 0,
    FSI_COUP_IQN_ILS = 1,
    FSI_COUP_EULERIAN_LOGCONF = 2
} SolverFsiCouplingC;

typedef enum SolverClusterCModeC {
    CLUSTERC_BATTERY_ECM_ABUSE = 0,
    CLUSTERC_MHD_4STEP = 1,
    CLUSTERC_TPS_PICA = 2,
    CLUSTERC_OPMIS_SPH = 3
} SolverClusterCModeC;

typedef struct SolverSolidConfigC {
    int32_t material_model;
    int32_t transient_mode;
    int32_t max_newton_iters;
    int32_t max_linear_iters;
    double young_modulus;
    double poisson_ratio;
    double rho_solid;
    double alpha_thermal;
    double t_ref;
    double rhie_chow_alpha;
    double dt;
    double tol_rel;
} SolverSolidConfigC;

typedef struct SolverFsiConfigC {
    int32_t coupling_mode;
    int32_t max_fsi_iters;
    int32_t q_reuse;
    int32_t pad0;
    double omega_init;
    double qr_tol;
    double rbf_radius;
    double ale_eps;
    double dt;
    double shear_modulus;
    double tol_rel;
    double pad1;
} SolverFsiConfigC;

typedef struct SolverBatteryMhdConfigC {
    int32_t module_mode;
    int32_t substeps;
    int32_t max_linear_iters;
    int32_t dim;
    double dt;
    double current_a;
    double capacity_ah;
    double rho_cp;
    double h_coolant;
    double t_coolant;
    double sigma_elec;
    double q_aero_cold;
    double p_stag_pa;
    double sph_support_h;
    double tol_rel;
    double pad0;
} SolverBatteryMhdConfigC;

/* Phase 3F.1: 3D Cell-Centered Solid-FVM (Thermo-Elasticity + SVK / Neo-Hookean PK1 + Householder Symmetry + Newmark-Beta) */
CFD_SOLVER_API int32_t cfd_solver_run_solid_fvm(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* bc_type_face,     /* per face: 0=TRACTION/FREE, 1=DIRICHLET_DISP, 2=HOUSEHOLDER_SYMMETRY, 3=PRESSURE_NORMAL */
    const double* bc_val_face,       /* [3 * n_faces] displacement/traction, or bc_val_face[3*f] = normal pressure for type 3 */
    const double* t_cell,            /* optional [n_cells] temperature [K] for thermal expansion */
    double* u_io,                    /* [3 * n_cells] displacement [m] */
    double* v_io,                    /* optional [3 * n_cells] velocity [m/s] (Newmark-beta) */
    double* a_io,                    /* optional [3 * n_cells] acceleration [m/s^2] (Newmark-beta) */
    double* sigma_out,               /* optional [6 * n_cells] stress tensor (xx, yy, zz, xy, xz, yz) [Pa] */
    const SolverSolidConfigC* solid_cfg,
    SolverReportC* report_out
);

/* Phase 3F.2: Partitioned FSI (Dual-Conservative Wendland-C2 RBF, 3D Simpson-BDF2-DGCL, Twice-MGS IQN-ILS / Aitken) */
CFD_SOLVER_API int32_t cfd_solver_run_fsi_ale_step(
    int32_t n_fluid_pts,
    int32_t n_solid_pts,
    const double* solid_pts,         /* [3 * n_solid_pts] */
    const double* fluid_pts,         /* [3 * n_fluid_pts] */
    const double* u_solid_in,        /* [3 * n_solid_pts] */
    const double* f_fluid_in,        /* [3 * n_fluid_pts] */
    double* u_fluid_out,             /* [3 * n_fluid_pts] */
    double* f_solid_out,             /* [3 * n_solid_pts] */
    int32_t n_tri_faces,
    const int32_t* tri_n0,           /* [n_tri_faces] */
    const int32_t* tri_n1,           /* [n_tri_faces] */
    const int32_t* tri_n2,           /* [n_tri_faces] */
    const double* pts_old,           /* [3 * n_mesh_pts] */
    const double* pts_new,           /* [3 * n_mesh_pts] */
    const double* dV_prev,           /* [n_tri_faces] previous step swept volumes (or nullptr -> 0) */
    double* dV_curr_out,             /* [n_tri_faces] current step exact 3-pt Simpson swept volumes */
    double* vdot_bdf2_out,           /* [n_tri_faces] BDF2-DGCL swept volume rate [m^3/s] */
    int32_t n_iqn_dof,
    const double* iqn_x_in,          /* [n_iqn_dof] current interface iterate */
    const double* iqn_r_in,          /* [n_iqn_dof] current FSI residual r = x_tilde - x */
    int32_t n_iqn_hist,
    const double* iqn_v_hist,        /* [n_iqn_hist * n_iqn_dof] delta-r columns (row-major, newest first) */
    const double* iqn_w_hist,        /* [n_iqn_hist * n_iqn_dof] delta-x_tilde columns (row-major, newest first) */
    double* iqn_x_out,               /* [n_iqn_dof] next interface iterate */
    const SolverFsiConfigC* fsi_cfg,
    double* metrics_out              /* optional [4]: [rbf_force_err, rbf_work_err, total_dV_curr, iqn_rank] */
);

/* Phase 3F.3: Monolithic Eulerian FSI (Fattal-Kupferman SPD Log-Conformation Psi = ln(B) + Exact Fluid Reset B = I) */
CFD_SOLVER_API int32_t cfd_solver_step_eulerian_fsi_logconf(
    int64_t n_cells,
    const double* grad_u_cell,       /* [9 * n_cells] row-major velocity gradient L = grad(u) */
    const int32_t* solid_mask,       /* [n_cells] 1 = solid, 0 = fluid (exact B = I reset) */
    double* psi_io,                  /* [6 * n_cells] symmetric log-conformation Psi (xx, yy, zz, xy, xz, yz) */
    double* b_out,                   /* [6 * n_cells] SPD left Cauchy-Green B = exp(Psi) */
    double* tau_out,                 /* [6 * n_cells] Neo-Hookean elastic stress G*(B - I) */
    const SolverFsiConfigC* fsi_cfg,
    double* min_eig_b_out            /* optional scalar: minimum eigenvalue of B across all cells */
);

/* Phase 3F.4: Turbomachinery 4x4 Rodrigues Rotation, 2pi-Periodic AMI Weights & Skew-Symmetric HB Operator E */
CFD_SOLVER_API int32_t cfd_solver_eval_turbomachinery_ami_hb(
    const double* omega_axis,        /* [3] rotation axis (normalized internally) */
    double theta_rad,                /* rotation angle [rad] */
    double* t_nb_4x4_out,            /* optional [16] row-major 4x4 Rodrigues matrix [R, 0; 0, 1] */
    int32_t n_rotor,
    const double* rotor_theta0,      /* [n_rotor] angular interval start [rad] */
    const double* rotor_theta1,      /* [n_rotor] angular interval end [rad] */
    int32_t n_stator,
    const double* stator_theta0,     /* [n_stator] angular interval start [rad] */
    const double* stator_theta1,     /* [n_stator] angular interval end [rad] */
    double* ami_weights_out,         /* optional [n_rotor * n_stator] row-normalized AMI overlap weights */
    int32_t n_harmonics,             /* N_H -> N_T = 2*N_H + 1 */
    double hb_omega,                 /* angular frequency [rad/s] */
    double* hb_e_mat_out             /* optional [N_T * N_T] skew-symmetric HB differentiation matrix E */
);

/* Phase 3F.5: Coupled Native 2-Way ALE-FSI Step (Harmonic/RBF Mesh Smoothing, Exact Simpson-BDF2-DGCL,
 * Relative-Flux ALE NS w/ DILU-BiCGSTAB + AMG-PCG, Conservative RBF Traction Transfer, Nonlinear
 * Solid-FVM & Dynamic Aitken Under-Relaxation). Returns CFD_SOLVER_DIVERGED (-25) on cell inversion/blowup. */
CFD_SOLVER_API int32_t cfd_solver_run_fsi_2way_step(
    int64_t n_f_cells,
    int64_t n_f_faces,
    int64_t n_f_pts,
    const int64_t* f_owner,
    const int64_t* f_neighbour,
    const int64_t* f_face_pts_off,   /* [n_f_faces + 1] polygon vertex CSR offsets */
    const int64_t* f_face_pts,       /* [f_face_pts_off[n_f_faces]] vertex indices */
    const double* f_pts_ref,         /* [3 * n_f_pts] undeformed reference coordinates [m] */
    const double* f_pts_prev,        /* optional [3 * n_f_pts] x^{n-1} (n_s_cells>0) or x^n (n_s_cells==0) */
    double* f_pts_curr_io,           /* [3 * n_f_pts] x^n->x^{n+1} (n_s_cells>0) or prescribed x^{n+1} (n_s_cells==0) */
    const int32_t* f_face_patch,     /* [n_f_faces] patch index per face (-1 internal) */
    int32_t n_f_patches,
    const SolverPatchBcC* f_patches, /* [n_f_patches] BC descriptors (BC_MOVING_WALL for FSI Gamma) */
    const int32_t* f_pt_bc_type,     /* [n_f_pts] 0=free, 1=fixed, 2=fsi moving Gamma, 3=empty 2D slide (dz=0) */
    const double* f_u_old,           /* optional [3 * n_f_cells] u^{n-1} (null on step 0) */
    const double* f_vol_old,         /* optional [n_f_cells] V^{n-1} (null on step 0) */
    const double* f_dV_prev,         /* optional [n_f_faces] swept face vol dV^n (null on step 0) */
    double* f_u_io,                  /* [3 * n_f_cells] u^n -> u^{n+1} [m/s] */
    double* f_p_io,                  /* [n_f_cells] p^n -> p^{n+1} [Pa] */
    double* f_vol_curr_out,          /* optional [n_f_cells] V^{n+1} [m^3] */
    double* f_dV_curr_out,           /* optional [n_f_faces] swept face vol dV^{n+1} [m^3] */
    double* f_phi_fluid_io,          /* optional [n_f_faces] fluid flux u_f.S_f [m^3/s] */
    double* f_phi_mesh_out,          /* optional [n_f_faces] DGCL swept mesh flux [m^3/s] */
    int64_t n_s_cells,               /* 0 for fluid-only ALE step */
    int64_t n_s_faces,
    const int64_t* s_owner,
    const int64_t* s_neighbour,
    const double* s_cell_centres,    /* [3 * n_s_cells] reference centroids [m] */
    const double* s_cell_volumes,    /* [n_s_cells] reference volumes [m^3] */
    const double* s_face_centres,    /* [3 * n_s_faces] reference face centres [m] */
    const double* s_face_areas,      /* [3 * n_s_faces] reference face area vectors [m^2] */
    const int32_t* s_bc_type_face,   /* [n_s_faces] 0=trac, 1=dir, 2=sym, 3=press, 4=empty */
    const double* s_bc_val_face,     /* [3 * n_s_faces] reference BC values */
    int32_t n_s_fsi_faces,
    const int64_t* s_fsi_face_ids,   /* [n_s_fsi_faces] solid face indices on FSI Gamma */
    double* s_u_io,                  /* [3 * n_s_cells] solid displacement u^n -> u^{n+1} [m] */
    double* s_v_io,                  /* optional [3 * n_s_cells] solid velocity (Newmark-beta) [m/s] */
    double* s_a_io,                  /* optional [3 * n_s_cells] solid accel (Newmark-beta) [m/s^2] */
    double* s_sigma_out,             /* optional [6 * n_s_cells] Cauchy stress [Pa] */
    int32_t step_index,              /* 0 -> BDF1, >=1 -> BDF2 */
    int32_t fsi_patch_id,            /* >=0 selects specific patch_id as Gamma; <0 uses all BC_MOVING_WALL */
    const SolverConfigC* flow_cfg,
    const SolverSolidConfigC* solid_cfg,
    const SolverFsiConfigC* fsi_cfg,
    double* metrics_out,             /* optional [10]: [dgcl_err, min_vol, fsi_rel_r, omega, fd_g, fl_g, rbf_f, rbf_w, u_max, div_max] */
    SolverReportC* report_out
);

/* Phase 3G.1: Battery 2-RC Thevenin ECM + 4-Stage Hatchard-Spotnitz Thermal Runaway with Dynamic SEI Tunneling */
CFD_SOLVER_API int32_t cfd_solver_step_battery_thermal_runaway(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double* t_io,                    /* [n_cells] temperature [K] */
    double* soc_io,                  /* [n_cells] state of charge in [0, 1] */
    double* v1_io,                   /* [n_cells] RC1 polarization voltage [V] */
    double* v2_io,                   /* [n_cells] RC2 polarization voltage [V] */
    double* c_sei_io,                /* [n_cells] SEI concentration in [0, 1] */
    double* c_ne_io,                 /* [n_cells] anode intercalated Li in [0, 1] */
    double* alpha_pe_io,             /* [n_cells] cathode conversion in [0, 1] */
    double* c_e_io,                  /* [n_cells] electrolyte concentration in [0, 1] */
    double* t_sei_io,                /* [n_cells] dimensionless SEI barrier thickness >= t_sei_0 */
    const SolverBatteryMhdConfigC* cfg,
    double* telemetry_out,           /* optional [6]: [v_term, v_ocv, q_irr_W, q_rev_W, q_abuse_W, t_max_K] */
    SolverReportC* report_out
);

/* Phase 3G.2: Ni et al. 4-Step Current-Conservative MHD Electric Potential & Lorentz Force */
CFD_SOLVER_API int32_t cfd_solver_step_mhd_electric_potential(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* u_cell,            /* [3 * n_cells] velocity [m/s] */
    const double* b_cell,            /* [3 * n_cells] magnetic flux density [T] */
    const double* sigma_cell,        /* [n_cells] electrical conductivity [S/m] */
    const int32_t* bc_type_face,     /* per face: 0=INSULATING (J.n=0), 1=DIRICHLET_PHI */
    const double* bc_val_face,       /* [n_faces] Dirichlet electric potential [V] */
    double* phi_io,                  /* [n_cells] electric potential [V] */
    double* face_j_out,              /* [n_faces] conservative face current flux J_f . S_f [A] */
    double* j_cell_out,              /* [3 * n_cells] reconstructed cell current density J [A/m^2] */
    double* lorentz_out,             /* [3 * n_cells] Lorentz force J x B [N/m^3] */
    double* joule_out,               /* [n_cells] Joule heating |J|^2 / sigma [W/m^3] */
    const SolverBatteryMhdConfigC* cfg,
    SolverReportC* report_out
);

/* Phase 3G.3: Porous PICA TPS 3-Component Arrhenius Pyrolysis & Transpiration-Blowing Ablation */
CFD_SOLVER_API int32_t cfd_solver_step_tps_pica_ablation(
    int64_t n_cells,
    double* y_nodes_io,              /* [n_cells + 1] 1D in-depth node coordinates [m] (recedes at y_nodes[0]) */
    double* t_io,                    /* [n_cells] in-depth temperature [K] */
    double* rho_k_io,                /* [3 * n_cells] 3-component resin/char densities [kg/m^3] */
    double* beta_char_out,           /* [n_cells] char degree in [0, 1] */
    double* mdot_pyro_out,           /* [n_cells] volumetric pyrolysis gas rate [kg/(m^3 s)] */
    const SolverBatteryMhdConfigC* cfg,
    double* telemetry_out            /* optional [6]: [T_wall_K, v_rec_m_s, mdot_pyro_surf, mdot_char, psi_blow, q_rerad] */
);

/* Phase 3G.4: Hybrid OPMIS SPH-FVM Wendland-C2 MLS Renormalization & Ghost-Wall Boundary Completion */
CFD_SOLVER_API int32_t cfd_solver_eval_opmis_sph_mls(
    int32_t n_src,
    const double* src_pos,           /* [3 * n_src] source particle/cell coordinates [m] */
    const double* src_vol,           /* [n_src] source volumes [m^3] */
    const double* src_fields,        /* [n_src * n_fields] row-major field values */
    int32_t n_fields,
    int32_t n_tgt,
    const double* tgt_pos,           /* [3 * n_tgt] target evaluation coordinates [m] */
    const int32_t* tgt_anchor_idx,   /* [n_tgt] anchor index in [0, n_src) */
    const SolverBatteryMhdConfigC* cfg,
    double* tgt_fields_out,          /* [n_tgt * n_fields] affine-exact MLS transferred fields */
    double* ghost_area_out,          /* optional [3 * n_tgt] zeroth-order ghost completion A_ghost = -sum V_j grad W */
    int32_t* full_rank_out           /* optional [n_tgt] 1 if MLS moment matrix was full rank, 0 otherwise */
);
