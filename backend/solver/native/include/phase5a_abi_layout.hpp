#pragma once

#include "cfd_solver_abi.h"

#include <cstddef>

static_assert(sizeof(SolverPhase5aMhdConfigC) == 96,
              "SolverPhase5aMhdConfigC size mismatch");
static_assert(offsetof(SolverPhase5aMhdConfigC, dt) == 24,
              "SolverPhase5aMhdConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5aMhdConfigC, tol_rel) == 88,
              "SolverPhase5aMhdConfigC.tol_rel offset mismatch");

static_assert(sizeof(SolverPhase5aBatteryConfigC) == 88,
              "SolverPhase5aBatteryConfigC size mismatch");
static_assert(offsetof(SolverPhase5aBatteryConfigC, dt) == 16,
              "SolverPhase5aBatteryConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5aBatteryConfigC, rtol_ros2) == 80,
              "SolverPhase5aBatteryConfigC.rtol_ros2 offset mismatch");

static_assert(sizeof(SolverPhase5aElectrolyzerConfigC) == 96,
              "SolverPhase5aElectrolyzerConfigC size mismatch");
static_assert(offsetof(SolverPhase5aElectrolyzerConfigC, temperature_k) == 16,
              "SolverPhase5aElectrolyzerConfigC.temperature_k offset mismatch");
static_assert(offsetof(SolverPhase5aElectrolyzerConfigC, gdl_permeability_m2) == 88,
              "SolverPhase5aElectrolyzerConfigC.gdl_permeability_m2 offset mismatch");

#define CFD_SOLVER_PHASE5A_ABI_LAYOUT_JSON \
    ",\"SolverPhase5aMhdConfigC\":{\"size\":96,\"offsets\":{" \
    "\"mode\":0,\"eos_type\":4,\"dtn_l_max\":8,\"max_linear_iters\":12," \
    "\"n_steps\":16,\"enable_supersonic_adv\":20,\"dt\":24,\"mu0\":32," \
    "\"sigma_elec\":40,\"theta_imex\":48,\"gamma_eos\":56,\"p_inf\":64," \
    "\"b_cov\":72,\"a_vdw\":80,\"tol_rel\":88}}," \
    "\"SolverPhase5aBatteryConfigC\":{\"size\":88,\"offsets\":{" \
    "\"mode\":0,\"n_koopman_modes\":4,\"n_radial_cv\":8,\"n_steps\":12," \
    "\"dt\":16,\"c_rate\":24,\"t_init_k\":32,\"t_ambient_k\":40," \
    "\"h_conv\":48,\"q_ext_w_m3\":56,\"t_runaway_onset_k\":64," \
    "\"soc_init\":72,\"rtol_ros2\":80}}," \
    "\"SolverPhase5aElectrolyzerConfigC\":{\"size\":96,\"offsets\":{" \
    "\"cell_mode\":0,\"enable_bubble_blockage\":4,\"n_gdl_cv\":8," \
    "\"max_gdl_iters\":12,\"temperature_k\":16,\"p_anode_pa\":24," \
    "\"p_cathode_pa\":32,\"active_area_m2\":40,\"membrane_thickness_m\":48," \
    "\"theta_contact_deg\":56,\"s_channel\":64,\"gdl_thickness_m\":72," \
    "\"gdl_porosity\":80,\"gdl_permeability_m2\":88}}"
