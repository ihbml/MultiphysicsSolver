#pragma once

#include "cfd_solver_abi.h"

#include <cstddef>

static_assert(sizeof(SolverOptBrinkmanConfigC) == 192,
              "SolverOptBrinkmanConfigC size mismatch");
static_assert(offsetof(SolverOptBrinkmanConfigC, rho) == 24,
              "SolverOptBrinkmanConfigC.rho offset mismatch");
static_assert(offsetof(SolverOptBrinkmanConfigC, alpha_max) == 72,
              "SolverOptBrinkmanConfigC.alpha_max offset mismatch");
static_assert(offsetof(SolverOptBrinkmanConfigC, w_dp) == 128,
              "SolverOptBrinkmanConfigC.w_dp offset mismatch");
static_assert(offsetof(SolverOptBrinkmanConfigC, eps_conv) == 184,
              "SolverOptBrinkmanConfigC.eps_conv offset mismatch");

static_assert(sizeof(SolverOptHelmholtzConfigC) == 48,
              "SolverOptHelmholtzConfigC size mismatch");
static_assert(offsetof(SolverOptHelmholtzConfigC, r_filter) == 8,
              "SolverOptHelmholtzConfigC.r_filter offset mismatch");
static_assert(offsetof(SolverOptHelmholtzConfigC, pad0) == 40,
              "SolverOptHelmholtzConfigC.pad0 offset mismatch");

static_assert(sizeof(SolverOptReportC) == 96,
              "SolverOptReportC size mismatch");
static_assert(offsetof(SolverOptReportC, objective) == 24,
              "SolverOptReportC.objective offset mismatch");
static_assert(offsetof(SolverOptReportC, max_solid_vel_ratio) == 72,
              "SolverOptReportC.max_solid_vel_ratio offset mismatch");
static_assert(offsetof(SolverOptReportC, pad1) == 88,
              "SolverOptReportC.pad1 offset mismatch");

#define CFD_SOLVER_PHASE4_ABI_LAYOUT_JSON \
    ",\"SolverOptBrinkmanConfigC\":{\"size\":192,\"offsets\":{" \
    "\"max_newton_iters\":0,\"max_gmres_iters\":4,\"gmres_restart\":8," \
    "\"include_rhie_chow_d_gamma\":12,\"solve_adjoint\":16,\"pad0\":20," \
    "\"rho\":24,\"mu\":32,\"cp\":40,\"k_fluid\":48,\"k_solid\":56," \
    "\"alpha_min\":64,\"alpha_max\":72,\"q_alpha\":80,\"q_k\":88," \
    "\"q_vol_fluid\":96,\"q_vol_solid\":104,\"tol_primal\":112," \
    "\"tol_adjoint\":120,\"w_dp\":128,\"w_t_mean\":136,\"w_t_comp\":144," \
    "\"w_ks\":152,\"ks_rho\":160,\"t_ref\":168,\"eps_upw\":176,\"eps_conv\":184}}," \
    "\"SolverOptHelmholtzConfigC\":{\"size\":48,\"offsets\":{" \
    "\"max_cg_iters\":0,\"use_heaviside\":4,\"r_filter\":8,\"beta\":16," \
    "\"eta\":24,\"cg_tol\":32,\"pad0\":40}}," \
    "\"SolverOptReportC\":{\"size\":96,\"offsets\":{" \
    "\"status\":0,\"primal_converged\":4,\"adjoint_converged\":8," \
    "\"newton_iters\":12,\"gmres_iters_total\":16,\"pad0\":20," \
    "\"objective\":24,\"primal_res_rel\":32,\"adjoint_res_rel\":40," \
    "\"pressure_drop_pa\":48,\"t_mean_k\":56,\"t_ks_k\":64," \
    "\"max_solid_vel_ratio\":72,\"elapsed_ms\":80,\"pad1\":88}}"
