#pragma once

#include "cfd_solver_abi.h"
#include <cstddef>

static_assert(sizeof(SolverAcousticsConfigC) == 112, "SolverAcousticsConfigC size mismatch");
static_assert(offsetof(SolverAcousticsConfigC, omega_rad_s) == 16, "SolverAcousticsConfigC.omega_rad_s offset");
static_assert(offsetof(SolverAcousticsConfigC, csl_beta) == 40, "SolverAcousticsConfigC.csl_beta offset");
static_assert(offsetof(SolverAcousticsConfigC, p_ref) == 96, "SolverAcousticsConfigC.p_ref offset");

static_assert(sizeof(SolverChemistryConfigC) == 88, "SolverChemistryConfigC size mismatch");
static_assert(offsetof(SolverChemistryConfigC, enable_soret) == 16, "SolverChemistryConfigC.enable_soret offset");
static_assert(offsetof(SolverChemistryConfigC, dt) == 32, "SolverChemistryConfigC.dt offset");
static_assert(offsetof(SolverChemistryConfigC, wall_tortuosity) == 80, "SolverChemistryConfigC.wall_tortuosity offset");

static_assert(sizeof(SolverVofConfigC) == 144, "SolverVofConfigC size mismatch");
static_assert(offsetof(SolverVofConfigC, rho_l) == 16, "SolverVofConfigC.rho_l offset");
static_assert(offsetof(SolverVofConfigC, gravity) == 104, "SolverVofConfigC.gravity offset");
static_assert(offsetof(SolverVofConfigC, alpha_nuc) == 136, "SolverVofConfigC.alpha_nuc offset");

static_assert(sizeof(SolverSolidConfigC) == 80, "SolverSolidConfigC size mismatch");
static_assert(offsetof(SolverSolidConfigC, young_modulus) == 16, "SolverSolidConfigC.young_modulus offset");
static_assert(offsetof(SolverSolidConfigC, tol_rel) == 72, "SolverSolidConfigC.tol_rel offset");

static_assert(sizeof(SolverFsiConfigC) == 80, "SolverFsiConfigC size mismatch");
static_assert(offsetof(SolverFsiConfigC, omega_init) == 16, "SolverFsiConfigC.omega_init offset");
static_assert(offsetof(SolverFsiConfigC, pad1) == 72, "SolverFsiConfigC.pad1 offset");

static_assert(sizeof(SolverBatteryMhdConfigC) == 112, "SolverBatteryMhdConfigC size mismatch");
static_assert(offsetof(SolverBatteryMhdConfigC, dt) == 16, "SolverBatteryMhdConfigC.dt offset");
static_assert(offsetof(SolverBatteryMhdConfigC, pad0) == 104, "SolverBatteryMhdConfigC.pad0 offset");

#define CFD_SOLVER_PHASE3_ABI_LAYOUT_JSON \
    ",\"SolverAcousticsConfigC\":{\"size\":112,\"offsets\":{" \
    "\"model\":0,\"precond_mode\":4,\"max_iters\":8,\"restart_m\":12," \
    "\"omega_rad_s\":16,\"rho0\":24,\"c0\":32,\"csl_beta\":40," \
    "\"pml_thickness\":48,\"pml_sigma_max\":56,\"tol_rel\":64,\"particle_radius\":72," \
    "\"rho_particle\":80,\"c_particle\":88,\"p_ref\":96,\"pad0\":104}}," \
    "\"SolverChemistryConfigC\":{\"size\":88,\"offsets\":{" \
    "\"mechanism_id\":0,\"integrator_mode\":4,\"reactor_mode\":8,\"tci_mode\":12," \
    "\"enable_soret\":16,\"enable_wall_catalysis\":20,\"max_substeps\":24,\"pad0\":28," \
    "\"dt\":32,\"rtol\":40,\"atol\":48,\"pressure_pa\":56," \
    "\"mprk_alpha\":64,\"wall_washcoat_thickness\":72,\"wall_tortuosity\":80}}," \
    "\"SolverVofConfigC\":{\"size\":144,\"offsets\":{" \
    "\"advection_mode\":0,\"mules_iters\":4,\"cavitation_model\":8,\"enable_csf\":12," \
    "\"rho_l\":16,\"rho_g\":24,\"mu_l\":32,\"mu_g\":40,\"sigma\":48,\"p_vap\":56," \
    "\"thinc_beta\":64,\"c_evap\":72,\"c_cond\":80,\"bubble_n0\":88,\"dt\":96," \
    "\"gravity\":104,\"p_ref\":128,\"alpha_nuc\":136}}," \
    "\"SolverSolidConfigC\":{\"size\":80,\"offsets\":{" \
    "\"material_model\":0,\"transient_mode\":4,\"max_newton_iters\":8,\"max_linear_iters\":12," \
    "\"young_modulus\":16,\"poisson_ratio\":24,\"rho_solid\":32,\"alpha_thermal\":40," \
    "\"t_ref\":48,\"rhie_chow_alpha\":56,\"dt\":64,\"tol_rel\":72}}," \
    "\"SolverFsiConfigC\":{\"size\":80,\"offsets\":{" \
    "\"coupling_mode\":0,\"max_fsi_iters\":4,\"q_reuse\":8,\"pad0\":12," \
    "\"omega_init\":16,\"qr_tol\":24,\"rbf_radius\":32,\"ale_eps\":40," \
    "\"dt\":48,\"shear_modulus\":56,\"tol_rel\":64,\"pad1\":72}}," \
    "\"SolverBatteryMhdConfigC\":{\"size\":112,\"offsets\":{" \
    "\"module_mode\":0,\"substeps\":4,\"max_linear_iters\":8,\"dim\":12," \
    "\"dt\":16,\"current_a\":24,\"capacity_ah\":32,\"rho_cp\":40," \
    "\"h_coolant\":48,\"t_coolant\":56,\"sigma_elec\":64,\"q_aero_cold\":72," \
    "\"p_stag_pa\":80,\"sph_support_h\":88,\"tol_rel\":96,\"pad0\":104}}"
