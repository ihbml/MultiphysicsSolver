#pragma once

#include "cfd_solver_abi.h"

#include <cstddef>

static_assert(sizeof(SolverPhase5dIcingConfigC) == 128,
              "SolverPhase5dIcingConfigC size mismatch");
static_assert(offsetof(SolverPhase5dIcingConfigC, dt_accretion) == 16,
              "SolverPhase5dIcingConfigC.dt_accretion offset mismatch");
static_assert(offsetof(SolverPhase5dIcingConfigC, chord_m) == 120,
              "SolverPhase5dIcingConfigC.chord_m offset mismatch");

static_assert(sizeof(SolverPhase5dDugksAblationConfigC) == 144,
              "SolverPhase5dDugksAblationConfigC size mismatch");
static_assert(offsetof(SolverPhase5dDugksAblationConfigC, dt) == 16,
              "SolverPhase5dDugksAblationConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5dDugksAblationConfigC, k_char) == 136,
              "SolverPhase5dDugksAblationConfigC.k_char offset mismatch");

static_assert(sizeof(SolverPhase5dBiotVibroConfigC) == 144,
              "SolverPhase5dBiotVibroConfigC size mismatch");
static_assert(offsetof(SolverPhase5dBiotVibroConfigC, dt) == 16,
              "SolverPhase5dBiotVibroConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5dBiotVibroConfigC, pml_3d_weight) == 136,
              "SolverPhase5dBiotVibroConfigC.pml_3d_weight offset mismatch");

#define CFD_SOLVER_PHASE5D_ABI_LAYOUT_JSON \
    ",\"SolverPhase5dIcingConfigC\":{\"size\":128,\"offsets\":{" \
    "\"n_sweeps\":0,\"enable_runback\":4,\"n_substeps\":8,\"pad0\":12," \
    "\"dt_accretion\":16,\"t_inf_k\":24,\"t_sub_k\":32,\"p_inf_pa\":40," \
    "\"v_inf_m_s\":48,\"lwc_kg_m3\":56,\"rh_inf\":64,\"h_sub\":72," \
    "\"r_rec\":80,\"rho_ice\":88,\"k_ice\":96,\"l_f\":104," \
    "\"mvd_um\":112,\"chord_m\":120}}," \
    "\"SolverPhase5dDugksAblationConfigC\":{\"size\":144,\"offsets\":{" \
    "\"mode\":0,\"nx_gh\":4,\"ny_half\":8,\"n_steps\":12," \
    "\"dt\":16,\"knudsen\":24,\"t_wall_k\":32,\"a_x_drive\":40," \
    "\"prandtl\":48,\"kn_switch_hi\":56,\"kn_switch_lo\":64," \
    "\"rho_virgin\":72,\"rho_char\":80,\"c_h0\":88,\"lambda_blow\":96," \
    "\"h_recovery\":104,\"slab_length_m\":112,\"emissivity\":120," \
    "\"k_virgin\":128,\"k_char\":136}}," \
    "\"SolverPhase5dBiotVibroConfigC\":{\"size\":144,\"offsets\":{" \
    "\"mode\":0,\"n_cells_solid\":4,\"n_cells_fluid\":8,\"n_steps\":12," \
    "\"dt\":16,\"young_modulus\":24,\"poisson_ratio\":32,\"alpha_biot\":40," \
    "\"m_biot\":48,\"k_perm\":56,\"mu_fluid\":64,\"biot_stab_tau\":72," \
    "\"rho_solid\":80,\"eta_loss\":88,\"rho_fluid\":96,\"c_fluid\":104," \
    "\"omega_rad_s\":112,\"pml_length_m\":120,\"pml_sigma_max\":128," \
    "\"pml_3d_weight\":136}}"
