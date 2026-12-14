#pragma once

#include "cfd_solver_abi.h"

#include <cstddef>

static_assert(sizeof(SolverPhase5cLpbfConfigC) == 160,
              "SolverPhase5cLpbfConfigC size mismatch");
static_assert(offsetof(SolverPhase5cLpbfConfigC, dt) == 16,
              "SolverPhase5cLpbfConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5cLpbfConfigC, wall_t_k) == 152,
              "SolverPhase5cLpbfConfigC.wall_t_k offset mismatch");

static_assert(sizeof(SolverPhase5cViscoConfigC) == 112,
              "SolverPhase5cViscoConfigC size mismatch");
static_assert(offsetof(SolverPhase5cViscoConfigC, dt) == 16,
              "SolverPhase5cViscoConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5cViscoConfigC, grad_p) == 104,
              "SolverPhase5cViscoConfigC.grad_p offset mismatch");

static_assert(sizeof(SolverPhase5cDemQmomConfigC) == 120,
              "SolverPhase5cDemQmomConfigC size mismatch");
static_assert(offsetof(SolverPhase5cDemQmomConfigC, dt) == 16,
              "SolverPhase5cDemQmomConfigC.dt offset mismatch");
static_assert(offsetof(SolverPhase5cDemQmomConfigC, log_variance) == 112,
              "SolverPhase5cDemQmomConfigC.log_variance offset mismatch");

#define CFD_SOLVER_PHASE5C_ABI_LAYOUT_JSON \
    ",\"SolverPhase5cLpbfConfigC\":{\"size\":160,\"offsets\":{" \
    "\"interface_scheme\":0,\"max_ray_bounces\":4,\"n_rays\":8,\"n_steps\":12," \
    "\"dt\":16,\"rho_metal\":24,\"cp_metal\":32,\"k_metal\":40,\"mu_metal\":48," \
    "\"latent_heat\":56,\"t_solidus\":64,\"t_liquidus\":72,\"mush_coeff\":80," \
    "\"sigma0\":88,\"dsigma_dt\":96,\"t_boil\":104,\"recoil_factor\":112," \
    "\"opt_n\":120,\"opt_k\":128,\"laser_power_w\":136,\"laser_radius_m\":144," \
    "\"wall_t_k\":152}}," \
    "\"SolverPhase5cViscoConfigC\":{\"size\":112,\"offsets\":{" \
    "\"elastic_model\":0,\"viscosity_model\":4,\"high_order_entropy\":8," \
    "\"n_steps\":12,\"dt\":16,\"rho\":24,\"lambda_relax\":32,\"eta_polymer\":40," \
    "\"mobility_alpha\":48,\"extensibility_eps\":56,\"mu_solvent\":64," \
    "\"mu_inf\":72,\"yield_stress\":80,\"power_index\":88,\"devss_gamma\":96," \
    "\"grad_p\":104}}," \
    "\"SolverPhase5cDemQmomConfigC\":{\"size\":120,\"offsets\":{" \
    "\"drag_model\":0,\"n_steps\":4,\"qmom_nodes\":8,\"enable_eqmom\":12," \
    "\"dt\":16,\"young_eff\":24,\"shear_eff\":32,\"restitution\":40," \
    "\"friction\":48,\"rolling_angle\":56,\"rho_gas\":64,\"mu_gas\":72," \
    "\"gravity_z\":80,\"coalescence_rate\":88,\"breakup_rate\":96," \
    "\"daughter_vol_frac\":104,\"log_variance\":112}}"
