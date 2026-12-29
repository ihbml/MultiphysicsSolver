#pragma once

#include "block_matrix.hpp"
#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

// Cell-level body force b_i matching momentum LHS:
//   A_u u + V grad(p) = -rho * beta * g * V * (T - T_ref) - rho * V * omega x (omega x r)
inline Vec3 cell_body_force(
    const SolverConfigC& cfg,
    const Vec3& x_pos,
    double t_val,
    bool has_temp
) noexcept {
    Vec3 bf{};
    if (has_temp && cfg.beta_thermal != 0.0) {
        const double s = -cfg.rho * cfg.beta_thermal * (t_val - cfg.t_ref);
        bf.x += s * cfg.gravity[0];
        bf.y += s * cfg.gravity[1];
        bf.z += s * cfg.gravity[2];
    }
    if (cfg.enable_mrf != 0) {
        const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
        const Vec3 orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};
        const Vec3 cent = cross_vec(omega, cross_vec(omega, x_pos - orig));
        bf -= cent * cfg.rho;
    }
    return bf;
}

template <int B>
struct CoupledAssemblyResult {
    linear::BSR<B> bsr;
    std::vector<double> rhs_defect;
    std::vector<double> a_diag_steady;
    std::vector<double> d_mob;
    std::vector<double> dtau_cell;
    double steady_res_norm = 0.0;
};

template <int B>
struct CoupledAssemblyWorkspace {
    int64_t n_cells = 0;
    bool initialized = false;
    bool has_ho_prev = false;
    linear::BSR<B> bsr;
    std::vector<double> rhs_steady;
    std::vector<double> rhs_defect;
    std::vector<double> x_vec;
    std::vector<double> ax_steady;
    std::vector<double> a_diag_steady;
    std::vector<double> d_mob;
    std::vector<double> dtau_cell;
    std::vector<Vec3> gp;
    std::vector<Vec3> gux;
    std::vector<Vec3> guy;
    std::vector<Vec3> guz;
    std::vector<Vec3> gt;
    std::vector<double> ho_curr;       // 3 * n_cells
    std::vector<double> ho_corr_prev;  // 3 * n_cells
    std::vector<double> b_work_f;      // n_faces (well-balanced work integral B_ij / B_iw)
    std::vector<double> phi_f;         // n_faces (well-balanced driving diff (p_j - p_i) - B_ij)
    std::vector<Vec3> gstar;           // n_cells (well-balanced net-force gradient grad(p) - b)
    // High-AR anisotropic column mobility & lines (Anisotropic1Opus56High)
    bool has_aniso_faces = false;
    std::vector<double> face_omega;    // n_faces
    std::vector<double> face_chi;      // n_faces in [0, 1] (0 for AR <= 2)
    std::vector<double> d_iso_mob;     // n_cells
    std::vector<double> d_tilde_mob;   // n_cells
    std::vector<double> mob_diag;      // n_cells
    std::vector<double> mob_cp;        // n_cells
    std::vector<double> mob_dp;        // n_cells
    std::vector<double> d_eff_rc;      // n_faces (effective mobility multiplying omega_f/alpha_f)
    std::vector<double> g_s_face;      // n_faces (Stage-1 Schur transmissibility omega_f * d_S)
    linear::AnisotropicLines aniso_lines;
    ops::WlsStencilCache wls_p;
    ops::WlsStencilCache wls_p_wb;     // interior + outlet-only stencil for well-balanced g*
    std::array<ops::WlsStencilCache, 3> wls_u;
    ops::WlsStencilCache wls_t;
    double steady_res_norm = 0.0;
};

// Spatial-only M-matrix column mobility d_tilde solving:
//   a_i * d_tilde_i - sum_j (1 - chi_ij) * m_ij * d_tilde_j = V_i
// Monotone from below (d_tilde >= d_iso); theta_rc=0.1 for discretization, theta_s=1.0 for Stage-1 AMG.
template <int B>
inline void update_aniso_mobility(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<double>& face_mass,
    CoupledAssemblyWorkspace<B>& ws,
    double theta_rc = 0.1,
    int sweeps = 8
) {
    if (!ws.has_aniso_faces) return;
    const int64_t n_cells = mesh.n_cells;
    const int64_t n_faces = mesh.n_faces;
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};

    std::atomic<bool> failed_d{false};
    #pragma omp parallel for schedule(static) if (n_cells > 2048)
    for (int64_t i = 0; i < n_cells; ++i) {
        if (failed_d.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) {
                ws.mob_diag[si] = 0.0;
                ws.d_iso_mob[si] = 0.0;
                ws.d_tilde_mob[si] = 0.0;
                continue;
            }
            double a_i = 0.0;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const size_t sf = static_cast<size_t>(f);
                const double sign = static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(k)]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                if (other >= 0) {
                    if (region[static_cast<size_t>(other)] != 0) {
                        a_i += cfg.mu * fluid_solid_wall_alpha(mesh, f, i, sign);
                    } else {
                        double mf = sign * face_mass[sf];
                        if (enable_mrf) mf -= cfg.rho * dot(cross_vec(omega, mesh.fcenter(f) - mrf_orig), mesh.farea(f) * sign);
                        a_i += cfg.mu * mesh.faces.alpha[sf] + std::max(-mf, 0.0);
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi < 0) {
                        a_i += cfg.mu * mesh.faces.alpha[sf];
                    } else {
                        const auto& bc = pm.patches[static_cast<size_t>(pi)];
                        if (bc.bc_type == BC_WALL_NOSLIP || bc.bc_type == BC_MOVING_WALL) {
                            a_i += cfg.mu * mesh.faces.alpha[sf];
                        } else if (bc.bc_type == BC_INLET_VELOCITY) {
                            double mf = cfg.rho * dot(Vec3{bc.u_val[0], bc.u_val[1], bc.u_val[2]}, mesh.farea(f) * sign);
                            a_i += cfg.mu * mesh.faces.alpha[sf] + std::max(-mf, 0.0);
                        } else if (bc.bc_type == BC_OUTLET_PRESSURE) {
                            double mf = sign * face_mass[sf];
                            a_i += std::max(-mf, 0.0);
                        }
                    }
                }
            }
            const double vol_i = std::max(mesh.volume[si], 1e-30);
            ws.mob_diag[si] = a_i;
            const double d0 = (a_i > 0.0) ? (vol_i / a_i) : 0.0;
            ws.d_iso_mob[si] = d0;
            ws.d_tilde_mob[si] = d0;
        } catch (...) {
            failed_d.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_d.load()) throw std::runtime_error("update_aniso_mobility diag failed");

    const auto& L = ws.aniso_lines;
    const int n_colors = L.n_colors();
    for (int sw = 0; sw < sweeps; ++sw) {
        for (int c = 0; c < n_colors; ++c) {
            const int c0 = L.color_ptr[static_cast<size_t>(c)];
            const int c1 = L.color_ptr[static_cast<size_t>(c) + 1];
            std::atomic<bool> failed_s{false};
            #pragma omp parallel for schedule(static) if ((c1 - c0) > 64)
            for (int t = c0; t < c1; ++t) {
                if (failed_s.load(std::memory_order_relaxed)) continue;
                try {
                    const int lid = L.color_line[static_cast<size_t>(t)];
                    const int b = L.line_ptr[static_cast<size_t>(lid)];
                    const int e = L.line_ptr[static_cast<size_t>(lid) + 1];
                    for (int k = b; k < e; ++k) {
                        const int i = L.cell[static_cast<size_t>(k)];
                        const size_t si = static_cast<size_t>(i);
                        const double a_i = ws.mob_diag[si];
                        if (!(a_i > 0.0) || region[si] != 0) {
                            ws.mob_cp[static_cast<size_t>(k)] = 0.0;
                            ws.mob_dp[static_cast<size_t>(k)] = 0.0;
                            continue;
                        }
                        const int prev = (k > b) ? L.cell[static_cast<size_t>(k - 1)] : -1;
                        const int next = (k + 1 < e) ? L.cell[static_cast<size_t>(k + 1)] : -1;
                        double rhs = std::max(mesh.volume[si], 1e-30);
                        double lo = 0.0, up = 0.0;
                        int64_t r0 = 0, r1 = 0;
                        mesh.cell_faces.row_bounds(i, r0, r1);
                        for (int64_t s = r0; s < r1; ++s) {
                            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(s)];
                            const size_t sf = static_cast<size_t>(f);
                            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                            if (nb < 0) continue;
                            const int j = static_cast<int>((pn == i) ? nb : pn);
                            if (region[static_cast<size_t>(j)] != 0) continue;
                            const double sign = static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(s)]);
                            double mf = sign * face_mass[sf];
                            if (enable_mrf) mf -= cfg.rho * dot(cross_vec(omega, mesh.fcenter(f) - mrf_orig), mesh.farea(f) * sign);
                            const double m = (1.0 - ws.face_chi[sf]) * (cfg.mu * mesh.faces.alpha[sf] + std::max(-mf, 0.0));
                            if (j == prev) lo = m;
                            else if (j == next) up = m;
                            else rhs += m * ws.d_tilde_mob[static_cast<size_t>(j)];
                        }
                        double den = a_i, num = rhs;
                        if (k > b) {
                            den -= lo * ws.mob_cp[static_cast<size_t>(k - 1)];
                            num += lo * ws.mob_dp[static_cast<size_t>(k - 1)];
                        }
                        den = std::max(den, 1e-12 * a_i);
                        ws.mob_cp[static_cast<size_t>(k)] = up / den;
                        ws.mob_dp[static_cast<size_t>(k)] = num / den;
                    }
                    for (int k = e - 1; k >= b; --k) {
                        const int i = L.cell[static_cast<size_t>(k)];
                        const size_t si = static_cast<size_t>(i);
                        const double v = ws.mob_dp[static_cast<size_t>(k)]
                            + ((k + 1 < e) ? (ws.mob_cp[static_cast<size_t>(k)] * ws.d_tilde_mob[static_cast<size_t>(L.cell[static_cast<size_t>(k + 1)])]) : 0.0);
                        ws.d_tilde_mob[si] = std::max(v, ws.d_iso_mob[si]);
                    }
                } catch (...) {
                    failed_s.store(true, std::memory_order_relaxed);
                }
            }
            if (failed_s.load()) throw std::runtime_error("update_aniso_mobility sweep failed");
        }
    }

    std::atomic<bool> failed_f{false};
    #pragma omp parallel for schedule(static) if (n_faces > 2048)
    for (int64_t f = 0; f < n_faces; ++f) {
        if (failed_f.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb >= 0) {
                const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                if (region[spn] != 0 || region[snb] != 0) {
                    ws.d_eff_rc[sf] = 0.0;
                    ws.g_s_face[sf] = 0.0;
                    continue;
                }
                const double beta_pn = mesh.faces.beta[sf];
                const double lam = 1.0 - beta_pn;
                const double d_f = lam * ws.d_iso_mob[spn] + beta_pn * ws.d_iso_mob[snb];
                const double dt_f = lam * ws.d_tilde_mob[spn] + beta_pn * ws.d_tilde_mob[snb];
                const double d_rc = d_f + ws.face_chi[sf] * std::max(0.0, theta_rc * dt_f - d_f);
                const double d_s = d_f + ws.face_chi[sf] * std::max(0.0, dt_f - d_f);
                ws.d_eff_rc[sf] = d_rc;
                ws.g_s_face[sf] = ws.face_omega[sf] * d_s;
            } else if (region[static_cast<size_t>(pn)] == 0) {
                const size_t spn = static_cast<size_t>(pn);
                ws.d_eff_rc[sf] = ws.d_iso_mob[spn];
                ws.g_s_face[sf] = ws.face_omega[sf] * ws.d_tilde_mob[spn];
            } else {
                ws.d_eff_rc[sf] = 0.0;
                ws.g_s_face[sf] = 0.0;
            }
        } catch (...) {
            failed_f.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_f.load()) throw std::runtime_error("update_aniso_mobility face split failed");
}

template <int B>
inline void compute_wb_driving_state(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const ops::WlsStencilCache& wls_p_wb,
    const std::vector<double>& p,
    const std::vector<double>& temp,
    const std::vector<Vec3>* gt,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    std::vector<double>& b_work_f,
    std::vector<double>& phi_f,
    std::vector<Vec3>& gstar
) {
    const int64_t n_faces = mesh.n_faces;
    const int64_t n_cells = mesh.n_cells;
    if (static_cast<int64_t>(b_work_f.size()) != n_faces) b_work_f.resize(static_cast<size_t>(n_faces));
    if (static_cast<int64_t>(phi_f.size()) != n_faces) phi_f.resize(static_cast<size_t>(n_faces));
    if (static_cast<int64_t>(gstar.size()) != n_cells) gstar.resize(static_cast<size_t>(n_cells));

    const bool has_buoy = (B == 5 && cfg.beta_thermal != 0.0 && gt != nullptr && !gt->empty());
    const bool has_mrf = (cfg.enable_mrf != 0);
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};

    std::atomic<bool> failed_f{false};
    #pragma omp parallel for schedule(static) if (n_faces > 2048)
    for (int64_t f = 0; f < n_faces; ++f) {
        if (failed_f.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf];
            const int64_t nb = mesh.faces.neighbor[sf];
            if (nb >= 0) {
                const size_t spn = static_cast<size_t>(pn);
                const size_t snb = static_cast<size_t>(nb);
                if (region[spn] != 0 || region[snb] != 0) {
                    b_work_f[sf] = 0.0;
                    phi_f[sf] = 0.0;
                    continue;
                }
                const Vec3 d_pn = mesh.fdelta(f);
                double bij = 0.0;
                if (has_buoy) {
                    // Hermite-corrected trapezoid: exact for T up to cubic along d_pn (Boussinesq1Opus56High)
                    const double t_avg = 0.5 * (temp[spn] + temp[snb]) - cfg.t_ref;
                    const double herm = dot((*gt)[snb] - (*gt)[spn], d_pn) / 12.0;
                    bij += -cfg.rho * cfg.beta_thermal * dot(grav, d_pn) * (t_avg - herm);
                }
                if (has_mrf) {
                    // Absolute-velocity MRF Coriolis work integral (Boussinesq2Opus56High)
                    const Vec3 u_pn{ux[spn], uy[spn], uz[spn]};
                    const Vec3 u_nb{ux[snb], uy[snb], uz[snb]};
                    bij += 0.5 * (dot(cross_vec(omega, u_pn), d_pn) * (-cfg.rho)
                                + dot(cross_vec(omega, u_nb), d_pn) * (-cfg.rho));
                }
                b_work_f[sf] = bij;
                phi_f[sf] = (p[snb] - p[spn]) - bij;
            } else if (region[static_cast<size_t>(pn)] == 0) {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                    const size_t spn = static_cast<size_t>(pn);
                    const Vec3 r_iw = mesh.fcenter(f) - mesh.cell(pn);
                    double biw = 0.0;
                    if (has_buoy) {
                        const double t_mid = (temp[spn] - cfg.t_ref) + 0.5 * dot((*gt)[spn], r_iw);
                        biw += -cfg.rho * cfg.beta_thermal * dot(grav, r_iw) * t_mid;
                    }
                    if (has_mrf) {
                        const Vec3 u_pn{ux[spn], uy[spn], uz[spn]};
                        biw += -cfg.rho * dot(cross_vec(omega, u_pn), r_iw);
                    }
                    b_work_f[sf] = biw;
                    phi_f[sf] = (pm.patches[static_cast<size_t>(pi)].p_val - p[spn]) - biw;
                } else {
                    b_work_f[sf] = 0.0;
                    phi_f[sf] = 0.0;
                }
            } else {
                b_work_f[sf] = 0.0;
                phi_f[sf] = 0.0;
            }
        } catch (...) {
            failed_f.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_f.load()) {
        throw std::runtime_error("compute_wb_driving_state (faces) failed in OpenMP region");
    }

    std::atomic<bool> failed_g{false};
    #pragma omp parallel for schedule(static) if (n_cells > 2048)
    for (int64_t i = 0; i < n_cells; ++i) {
        if (failed_g.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            if (!wls_p_wb.cell_active[si]) {
                gstar[si] = Vec3{};
                continue;
            }
            double gx = 0.0, gy = 0.0, gz = 0.0;
            const int64_t r0 = wls_p_wb.row_offsets[si];
            const int64_t r1 = wls_p_wb.row_offsets[si + 1];
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = wls_p_wb.face_id[sk];
                const size_t sf = static_cast<size_t>(f);
                const double dv = (wls_p_wb.nbr_cell[sk] < 0 || mesh.faces.owner[sf] == i)
                    ? phi_f[sf]
                    : -phi_f[sf];
                gx += wls_p_wb.wx[sk] * dv;
                gy += wls_p_wb.wy[sk] * dv;
                gz += wls_p_wb.wz[sk] * dv;
            }
            gstar[si] = Vec3{gx, gy, gz};
        } catch (...) {
            failed_g.store(true, std::memory_order_relaxed);
        }
    }
    if (failed_g.load()) {
        throw std::runtime_error("compute_wb_driving_state (wls) failed in OpenMP region");
    }
}

template <int B>
inline void init_coupled_workspace(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    CoupledAssemblyWorkspace<B>& ws
) {
    const int64_t n_cells = mesh.n_cells;
    const size_t nc = static_cast<size_t>(n_cells);
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};

    auto p_bc_eval = [&](int64_t f, double p_i, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_OUTLET_PRESSURE) {
            ov = bc.p_val;
            return ops::ScalarBcKind::dirichlet;
        }
        if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        if (enable_mrf || cfg.beta_thermal != 0.0) {
            // One-sided interior WLS preserves non-zero wall pressure gradient under centrifugal/buoyancy forces
            return ops::ScalarBcKind::empty;
        }
        ov = p_i;
        return ops::ScalarBcKind::neumann_zero;
    };
    auto make_u_bc_eval = [&](int comp) {
        return [&, comp](int64_t f, double u_i, double& ov) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::internal;
            const auto& bc = pm.patches[static_cast<size_t>(pi)];
            if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL || bc.bc_type == BC_WALL_NOSLIP) {
                double uw = (bc.bc_type == BC_WALL_NOSLIP) ? 0.0 : bc.u_val[comp];
                if (enable_mrf && bc.bc_type == BC_MOVING_WALL) {
                    const Vec3 u_rot = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                    uw += (comp == 0) ? u_rot.x : (comp == 1 ? u_rot.y : u_rot.z);
                }
                ov = uw;
                return ops::ScalarBcKind::dirichlet;
            }
            if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
            ov = u_i;
            return ops::ScalarBcKind::neumann_zero;
        };
    };
    auto t_bc_eval = [&](int64_t f, double t_i, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        if (bc.t_bc_type == TBC_FIXED_VALUE) {
            ov = bc.t_val;
            return ops::ScalarBcKind::dirichlet;
        }
        ov = t_i;
        return ops::ScalarBcKind::neumann_zero;
    };

    const ops::ScalarBcKind p_iface_bc = (enable_mrf || cfg.beta_thermal != 0.0)
        ? ops::ScalarBcKind::empty
        : ops::ScalarBcKind::neumann_zero;
    ws.wls_p = ops::build_wls_stencil_cache(mesh, p_bc_eval, region.data(), 0, p_iface_bc);
    auto p_wb_bc_eval = [&](int64_t f, double, double& ov) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::empty;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_OUTLET_PRESSURE) {
            ov = bc.p_val;
            return ops::ScalarBcKind::dirichlet;
        }
        return ops::ScalarBcKind::empty;
    };
    ws.wls_p_wb = ops::build_wls_stencil_cache(mesh, p_wb_bc_eval, region.data(), 0, ops::ScalarBcKind::empty);
    for (int c = 0; c < 3; ++c) {
        ws.wls_u[static_cast<size_t>(c)] = ops::build_wls_stencil_cache(
            mesh, make_u_bc_eval(c), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0
        );
    }
    if constexpr (B == 5) {
        ws.wls_t = ops::build_wls_stencil_cache(mesh, t_bc_eval, region.data(), -2, ops::ScalarBcKind::empty);
    }

    ws.bsr = linear::BSR<B>::from_sparsity(sparsity);
    ws.rhs_steady.assign(nc * B, 0.0);
    ws.rhs_defect.assign(nc * B, 0.0);
    ws.x_vec.assign(nc * B, 0.0);
    ws.ax_steady.assign(nc * B, 0.0);
    ws.a_diag_steady.assign(nc, 1.0);
    ws.d_mob.assign(nc, 0.0);
    ws.dtau_cell.assign(nc, 1e30);
    ws.gp.assign(nc, Vec3{});
    ws.gux.assign(nc, Vec3{});
    ws.guy.assign(nc, Vec3{});
    ws.guz.assign(nc, Vec3{});
    if constexpr (B == 5) {
        ws.gt.assign(nc, Vec3{});
    }
    ws.ho_curr.assign(nc * 3, 0.0);
    ws.ho_corr_prev.assign(nc * 3, 0.0);
    ws.b_work_f.assign(static_cast<size_t>(mesh.n_faces), 0.0);
    ws.phi_f.assign(static_cast<size_t>(mesh.n_faces), 0.0);
    ws.gstar.assign(nc, Vec3{});

    // Geometry-only anisotropy detection (chi_f = 0 identically for AR <= 2)
    const size_t nf = static_cast<size_t>(mesh.n_faces);
    ws.face_omega.assign(nf, 0.0);
    ws.face_chi.assign(nf, 0.0);
    ws.d_iso_mob.assign(nc, 0.0);
    ws.d_tilde_mob.assign(nc, 0.0);
    ws.mob_diag.assign(nc, 0.0);
    ws.mob_cp.assign(nc, 0.0);
    ws.mob_dp.assign(nc, 0.0);
    ws.d_eff_rc.assign(nf, 0.0);
    ws.g_s_face.assign(nf, 0.0);
    std::vector<double> w_cell(nc, 0.0);
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const Vec3 s_f = mesh.farea(f);
        const double s_mag = norm(s_f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        if (nb >= 0) {
            const Vec3 d_f = mesh.fdelta(f);
            const double d_mag = norm(d_f);
            const double sd = std::max(dot(s_f, d_f), 0.1 * s_mag * d_mag);
            const double om = (sd > 0.0) ? ((s_mag * s_mag) / sd) : 0.0;
            ws.face_omega[sf] = om;
            if (region[static_cast<size_t>(pn)] == 0 && region[static_cast<size_t>(nb)] == 0) {
                w_cell[static_cast<size_t>(pn)] = std::max(w_cell[static_cast<size_t>(pn)], om);
                w_cell[static_cast<size_t>(nb)] = std::max(w_cell[static_cast<size_t>(nb)], om);
            }
        } else {
            ws.face_omega[sf] = mesh.faces.alpha[sf];
        }
    }
    bool any_aniso = false;
    double min_rf = 1.0;
    for (int64_t f = 0; f < mesh.n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
        if (nb < 0) continue;
        const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
        if (region[spn] != 0 || region[snb] != 0) continue;
        const double wp = w_cell[spn], wn = w_cell[snb];
        if (wp > 0.0 && wn > 0.0) {
            const double r_f = std::max(ws.face_omega[sf] / wp, ws.face_omega[sf] / wn);
            min_rf = std::min(min_rf, r_f);
            const double chi = std::clamp((0.25 - r_f) / 0.20, 0.0, 1.0);
            ws.face_chi[sf] = chi;
        }
    }
    // Activate high-AR column mobility + DiffFormAMG + BlockILU0/Line path only for extreme AR (AR >= 20).
    // Moderate AR (e.g. cylinder O-grids AR ~ 10-15) converges 4x-13x faster on exact Schur-AMG CPR.
    any_aniso = (min_rf <= 0.0025);
    if (!any_aniso) {
        std::fill(ws.face_chi.begin(), ws.face_chi.end(), 0.0);
    }
    ws.has_aniso_faces = any_aniso;
    if (any_aniso) {
        ws.aniso_lines = linear::build_anisotropic_lines(mesh, region, ws.face_omega);
    }
    ws.n_cells = n_cells;
    ws.has_ho_prev = false;
    ws.initialized = true;
    ws.steady_res_norm = 0.0;
}

template <int B>
inline void assemble_coupled_defect_system(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& kappa_cell,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& temp,
    const std::vector<double>& face_mass,
    const std::vector<double>& d_mob_prev,
    double cfl_pseudo,
    const PressureAnchorState& pa,
    CoupledAssemblyWorkspace<B>& ws,
    int outer_iter = 0,
    bool enable_hotr = true,
    bool reuse_grads = false,
    bool gu_already_valid = false,
    double newton_mom_weight = 0.0
) {
    const int64_t n_cells = mesh.n_cells;
    if (!ws.initialized || ws.n_cells != n_cells) {
        init_coupled_workspace<B>(mesh, sparsity, pm, region, cfg, ws);
        reuse_grads = false;
        gu_already_valid = false;
    }

    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    const bool need_nonorth_grads = use_nonorth && (mesh.n_seg1() > 0 || mesh.n_seg3() > 0);
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const bool use_body_force = (enable_mrf || (B == 5 && cfg.beta_thermal != 0.0));
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};

    if (!reuse_grads) {
        if (cfg.use_wls_grad) {
            ops::compute_gradients_wls_cached(ws.wls_p, p, ws.gp);
        } else {
            auto p_gg_bc = [&](int64_t f, double pv) -> double {
                const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
                if (pi < 0) return pv;
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_OUTLET_PRESSURE) return bc.p_val;
                return pv;
            };
            ws.gp = ops::compute_gradients_gg(mesh, p, p_gg_bc, region.data(), 0);
        }
        if constexpr (B == 5) {
            if (use_body_force || need_nonorth_grads) {
                ops::compute_gradients_wls_cached(ws.wls_t, temp, ws.gt);
            }
        }
        if (use_body_force) {
            compute_wb_driving_state<B>(
                mesh, pm, region, cfg, ws.wls_p_wb, p, temp, (B == 5) ? &ws.gt : nullptr,
                ux, uy, uz, ws.b_work_f, ws.phi_f, ws.gstar
            );
        }
    } else if (!cfg.use_wls_grad) {
        auto p_gg_bc = [&](int64_t f, double pv) -> double {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return pv;
            const auto& bc = pm.patches[static_cast<size_t>(pi)];
            if (bc.bc_type == BC_OUTLET_PRESSURE) return bc.p_val;
            return pv;
        };
        ws.gp = ops::compute_gradients_gg(mesh, p, p_gg_bc, region.data(), 0);
    }
    if (need_nonorth_grads && (!reuse_grads || !gu_already_valid)) {
        ops::compute_gradients_wls_cached(ws.wls_u[0], ux, ws.gux);
        ops::compute_gradients_wls_cached(ws.wls_u[1], uy, ws.guy);
        ops::compute_gradients_wls_cached(ws.wls_u[2], uz, ws.guz);
    }
    if constexpr (B == 5) {
        if (reuse_grads && need_nonorth_grads && !use_body_force) {
            ops::compute_gradients_wls_cached(ws.wls_t, temp, ws.gt);
        }
    }

    ws.bsr.set_zero_values();
    std::atomic<bool> failed{false};
    const bool use_ho_prev = (enable_hotr && outer_iter >= 1 && ws.has_ho_prev);
    const bool use_newton_mom = (newton_mom_weight > 0.0);
    const bool has_anchors = pa.any_anchor;
    const Vec3* gu_arr_base[3]{ws.gux.data(), ws.guy.data(), ws.guz.data()};
    const double* u_ptrs[3]{ux.data(), uy.data(), uz.data()};

    #pragma omp parallel for schedule(static) if (n_cells > 1024)
    for (int64_t i = 0; i < n_cells; ++i) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t si = static_cast<size_t>(i);
            const bool is_fluid = (region[si] == 0);
            const double vol_i = std::max(mesh.volume[si], 1e-30);
            auto& dblk = ws.bsr.val[static_cast<size_t>(ws.bsr.diag_pos[si])];
            double b_loc[B]{};
            double ho_loc[3]{};
            double wb_cd[3]{};
            double wb_force[3]{};
            double wb_cont = 0.0;

            if (!is_fluid) {
                for (int c = 0; c < 4; ++c) dblk.m[c][c] = 1.0;
            }
            if (is_fluid && enable_mrf) {
                const double ox = cfg.rho * vol_i * omega.x;
                const double oy = cfg.rho * vol_i * omega.y;
                const double oz = cfg.rho * vol_i * omega.z;
                dblk.m[0][1] -= oz;
                dblk.m[0][2] += oy;
                dblk.m[1][0] += oz;
                dblk.m[1][2] -= ox;
                dblk.m[2][0] -= oy;
                dblk.m[2][1] += ox;
            }
            if constexpr (B == 5) {
                if (is_fluid && cfg.beta_thermal != 0.0) {
                    const double coef = cfg.rho * cfg.beta_thermal * vol_i;
                    dblk.m[0][4] += coef * grav.x;
                    dblk.m[1][4] += coef * grav.y;
                    dblk.m[2][4] += coef * grav.z;
                    b_loc[0] += coef * grav.x * cfg.t_ref;
                    b_loc[1] += coef * grav.y * cfg.t_ref;
                    b_loc[2] += coef * grav.z * cfg.t_ref;
                }
            }

            double sum_pos_diag = 0.0;

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                const Vec3 s_out = mesh.farea(f) * sign;
                const double alpha_f = mesh.faces.alpha[sf];
                const double s_arr[3]{s_out.x, s_out.y, s_out.z};

                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    const size_t spn = static_cast<size_t>(pn);
                    const size_t snb = static_cast<size_t>(nb);
                    auto& nblk = ws.bsr.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])];
                    const bool other_fluid = (region[so] == 0);
                    const double beta_pn = mesh.faces.beta[sf];
                    const double lam = 1.0 - beta_pn;
                    const double w_other = (pn == i) ? beta_pn : lam;
                    const double w_self = 1.0 - w_other;

                    if (is_fluid && other_fluid) {
                        double mf = sign * face_mass[sf];
                        if (enable_mrf) {
                            const Vec3 u_frame = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                            mf -= cfg.rho * dot(u_frame, s_out);
                        }
                        const double m_pos = std::max(mf, 0.0);
                        const double diff = cfg.mu * alpha_f;
                        const double conv_diff_self = std::max(-mf, 0.0) + diff;
                        sum_pos_diag += m_pos + diff;

                        const double d_f = ws.has_aniso_faces
                            ? ws.d_eff_rc[sf]
                            : (lam * d_mob_prev[spn] + beta_pn * d_mob_prev[snb]);
                        const double rc_cond = cfg.rho * d_f * (ws.has_aniso_faces ? ws.face_omega[sf] : alpha_f);

                        // Continuity row 3 & Rhie-Chow stabilization
                        dblk.m[3][3] += rc_cond;
                        nblk.m[3][3] -= rc_cond;
                        const Vec3 d_vec = mesh.fdelta(f) * sign;
                        const Vec3 gp_rc = ws.gp[spn] * lam + ws.gp[snb] * beta_pn;
                        b_loc[3] -= rc_cond * dot(gp_rc, d_vec);

                        // Velocity-pressure coupling + momentum convection/diffusion
                        const bool face_corr = need_nonorth_grads && mesh.is_corrected(f);
                        Vec3 skew_out{};
                        Vec3 kcorr_out{};
                        if (face_corr) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            skew_out = Vec3{mesh.corr.skew_x[cidx], mesh.corr.skew_y[cidx], mesh.corr.skew_z[cidx]};
                            kcorr_out = Vec3{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]} * sign;
                        }
                        if (use_body_force) {
                            const double skew_term = face_corr
                                ? (lam * dot(ws.gstar[spn], skew_out) + beta_pn * dot(ws.gstar[snb], skew_out))
                                : 0.0;
                            // Port fix for well_balanced.hpp#L85: lam on owner (pn), beta_pn on nbr (nb)
                            const double net_c = (pn == i) ? (beta_pn * ws.phi_f[sf] + skew_term) : (-lam * ws.phi_f[sf] + skew_term);
                            for (int c = 0; c < 3; ++c) wb_force[c] += net_c * s_arr[c];
                            const Vec3 d_pn = mesh.fdelta(f);
                            const double wide = lam * dot(ws.gstar[spn], d_pn) + beta_pn * dot(ws.gstar[snb], d_pn);
                            Vec3 u_bar_wb{
                                lam * ux[spn] + beta_pn * ux[snb],
                                lam * uy[spn] + beta_pn * uy[snb],
                                lam * uz[spn] + beta_pn * uz[snb]
                            };
                            if (face_corr) {
                                for (int c = 0; c < 3; ++c) {
                                    const Vec3 gf = gu_arr_base[c][spn] * lam + gu_arr_base[c][snb] * beta_pn;
                                    const double ds = dot(gf, skew_out);
                                    if (c == 0) u_bar_wb.x += ds;
                                    else if (c == 1) u_bar_wb.y += ds;
                                    else u_bar_wb.z += ds;
                                }
                            }
                            wb_cont += cfg.rho * (dot(u_bar_wb, s_out) - sign * d_f * alpha_f * (ws.phi_f[sf] - wide));
                        }
                        for (int c = 0; c < 3; ++c) {
                            dblk.m[c][c] += conv_diff_self;
                            nblk.m[c][c] += -conv_diff_self;
                            dblk.m[c][3] += w_self * s_arr[c];
                            nblk.m[c][3] += w_other * s_arr[c];
                            dblk.m[3][c] += cfg.rho * w_self * s_arr[c];
                            nblk.m[3][c] += cfg.rho * w_other * s_arr[c];

                            const double u_self = u_ptrs[c][si];
                            const double u_oth = u_ptrs[c][so];
                            const double u_upw = (mf >= 0.0) ? u_self : u_oth;
                            double u_ho = w_self * u_self + w_other * u_oth;
                            double nonorth_f = 0.0;
                            if (face_corr) {
                                const Vec3 gf = gu_arr_base[c][spn] * lam + gu_arr_base[c][snb] * beta_pn;
                                u_ho += dot(gf, skew_out);
                                const double raw_no = cfg.mu * dot(gf, kcorr_out);
                                const double k_rat = norm(kcorr_out) / std::max(mesh.faces.area_mag[sf], 1e-30);
                                if (k_rat > 0.7 && raw_no != 0.0) {
                                    const double mag_lim = std::abs(cfg.mu * alpha_f * (u_oth - u_self));
                                    nonorth_f = std::clamp(raw_no, -mag_lim, mag_lim);
                                } else {
                                    nonorth_f = raw_no;
                                }
                                b_loc[3] -= cfg.rho * dot(gf, skew_out) * s_arr[c];
                            }
                            const double ho_f = mf * (u_ho - u_upw);
                            ho_loc[c] += ho_f;
                            b_loc[c] -= ho_f - nonorth_f;
                            if (use_body_force) {
                                wb_cd[c] -= conv_diff_self * (u_self - u_oth) + ho_f - nonorth_f;
                            }
                        }
                    } else if (is_fluid && !other_fluid) {
                        // Fluid-Solid CHT interface acts as isotropic stationary wall for momentum
                        const double diff = cfg.mu * fluid_solid_wall_alpha(mesh, f, i, sign);
                        const Vec3 dfb = mesh.fcenter(f) - mesh.cell(i);
                        const double u_self_arr[3]{ux[si], uy[si], uz[si]};
                        sum_pos_diag += diff;
                        for (int c = 0; c < 3; ++c) {
                            dblk.m[c][c] += diff;
                            dblk.m[c][3] += s_arr[c];
                            if (use_body_force) {
                                wb_cd[c] -= diff * u_self_arr[c];
                                wb_force[c] += dot(ws.gstar[si], dfb) * s_arr[c];
                            }
                        }
                    }

                    if constexpr (B == 5) {
                        const double kf = harmonic_kappa(kappa_cell[spn], kappa_cell[snb], beta_pn);
                        const double t_diff = kf * alpha_f;
                        const double mf_cp = (is_fluid && other_fluid) ? (sign * face_mass[sf] * cfg.cp) : 0.0;
                        const double inflow = std::max(-mf_cp, 0.0);
                        dblk.m[4][4] += t_diff + inflow;
                        nblk.m[4][4] += (-t_diff - inflow);
                        if (need_nonorth_grads && mesh.is_corrected(f)) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const Vec3 gf = ws.gt[spn] * lam + ws.gt[snb] * beta_pn;
                            const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                            b_loc[4] += sign * kf * dot(gf, kcorr);
                        }
                    }
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    const auto& bc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)] : SolverPatchBcC{};
                    if (pi >= 0 && bc.bc_type == BC_EMPTY) continue;

                    if (is_fluid) {
                        const double diff = cfg.mu * alpha_f;
                        const Vec3 dfb = mesh.fcenter(f) - mesh.cell(i);
                        const double u_self_arr[3]{ux[si], uy[si], uz[si]};
                        if (pi >= 0 && bc.bc_type == BC_INLET_VELOCITY) {
                            Vec3 u_b{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                            double mf = cfg.rho * dot(u_b, s_out);
                            if (enable_mrf) {
                                const Vec3 u_frame = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                                mf -= cfg.rho * dot(u_frame, s_out);
                            }
                            const double ub_arr[3]{u_b.x, u_b.y, u_b.z};
                            const double inflow = std::max(-mf, 0.0);
                            sum_pos_diag += diff + std::max(mf, 0.0);
                            for (int c = 0; c < 3; ++c) {
                                dblk.m[c][c] += diff + inflow;
                                dblk.m[c][3] += s_arr[c];
                                b_loc[c] += (diff + inflow) * ub_arr[c];
                                if (use_body_force) {
                                    wb_cd[c] += (diff + inflow) * (ub_arr[c] - u_self_arr[c]);
                                    wb_force[c] += dot(ws.gstar[si], dfb) * s_arr[c];
                                }
                            }
                            b_loc[3] -= cfg.rho * dot(u_b, s_out);
                            if (use_body_force) wb_cont += cfg.rho * dot(u_b, s_out);
                        } else if (pi < 0 || bc.bc_type == BC_WALL_NOSLIP || bc.bc_type == BC_MOVING_WALL) {
                            Vec3 uw{0.0, 0.0, 0.0};
                            if (pi >= 0 && bc.bc_type == BC_MOVING_WALL) {
                                uw = Vec3{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                                if (enable_mrf) {
                                    uw += cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                                }
                            }
                            const double uw_arr[3]{uw.x, uw.y, uw.z};
                            sum_pos_diag += diff;
                            for (int c = 0; c < 3; ++c) {
                                dblk.m[c][c] += diff;
                                dblk.m[c][3] += s_arr[c];
                                b_loc[c] += diff * uw_arr[c];
                                if (use_body_force) {
                                    wb_cd[c] += diff * (uw_arr[c] - u_self_arr[c]);
                                    wb_force[c] += dot(ws.gstar[si], dfb) * s_arr[c];
                                }
                            }
                            b_loc[3] -= cfg.rho * dot(uw, s_out);
                            if (use_body_force) wb_cont += cfg.rho * dot(uw, s_out);
                        } else if (bc.bc_type == BC_OUTLET_PRESSURE) {
                            double mf = sign * face_mass[sf];
                            if (enable_mrf) {
                                const Vec3 u_frame = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                                mf -= cfg.rho * dot(u_frame, s_out);
                            }
                            const double rc_cond = cfg.rho * d_mob_prev[si] * alpha_f;
                            const double inflow = std::max(-mf, 0.0);
                            sum_pos_diag += std::max(mf, 0.0);
                            for (int c = 0; c < 3; ++c) {
                                dblk.m[c][c] += inflow;
                                b_loc[c] -= bc.p_val * s_arr[c];
                                dblk.m[3][c] += cfg.rho * s_arr[c];
                                if (use_body_force) {
                                    wb_cd[c] -= inflow * u_self_arr[c];
                                    wb_force[c] += ws.phi_f[sf] * s_arr[c];
                                }
                            }
                            dblk.m[3][3] += rc_cond;
                            b_loc[3] += rc_cond * (bc.p_val - dot(ws.gp[si], dfb));
                            if (use_body_force) {
                                const Vec3 up{ux[si], uy[si], uz[si]};
                                wb_cont += cfg.rho * (dot(up, s_out) - d_mob_prev[si] * alpha_f * (ws.phi_f[sf] - dot(ws.gstar[si], dfb)));
                            }
                        } else if (bc.bc_type == BC_SYMMETRY) {
                            ops::Vec3T<double> dim_d{}, dex_r{};
                            ops::symmetry_vector_diffusion_split<double>(
                                cfg.mu, ops::Vec3T<double>(s_out), ops::Vec3T<double>(dfb),
                                ops::Vec3T<double>(Vec3{ux[si], uy[si], uz[si]}), dim_d, dex_r
                            );
                            dblk.m[0][0] += dim_d.x;
                            dblk.m[1][1] += dim_d.y;
                            dblk.m[2][2] += dim_d.z;
                            b_loc[0] += dex_r.x;
                            b_loc[1] += dex_r.y;
                            b_loc[2] += dex_r.z;
                            for (int c = 0; c < 3; ++c) {
                                dblk.m[c][3] += s_arr[c];
                            }
                            if (use_body_force) {
                                wb_cd[0] += dex_r.x - dim_d.x * ux[si];
                                wb_cd[1] += dex_r.y - dim_d.y * uy[si];
                                wb_cd[2] += dex_r.z - dim_d.z * uz[si];
                                for (int c = 0; c < 3; ++c) wb_force[c] += dot(ws.gstar[si], dfb) * s_arr[c];
                            }
                            sum_pos_diag += (dim_d.x + dim_d.y + dim_d.z) / 3.0;
                        }
                    }

                    if constexpr (B == 5) {
                        const double t_diff = kappa_cell[si] * alpha_f;
                        const double mf_cp = is_fluid ? (sign * face_mass[sf] * cfg.cp) : 0.0;
                        if (pi >= 0 && bc.t_bc_type == TBC_FIXED_VALUE) {
                            const double inflow = std::max(-mf_cp, 0.0);
                            dblk.m[4][4] += t_diff + inflow;
                            b_loc[4] += (t_diff + inflow) * bc.t_val;
                        } else if (pi >= 0 && bc.t_bc_type == TBC_FIXED_FLUX) {
                            b_loc[4] += bc.q_val * mesh.faces.area_mag[sf];
                        } else if (pi >= 0 && bc.t_bc_type == TBC_ROBIN_CHT) {
                            const double h_eff = 1.0 / (1.0 / std::max(bc.q_val, 1e-12)
                                                        + 1.0 / std::max(t_diff / mesh.faces.area_mag[sf], 1e-12));
                            const double g_rob = h_eff * mesh.faces.area_mag[sf];
                            dblk.m[4][4] += g_rob;
                            b_loc[4] += g_rob * bc.t_val;
                        }
                    }
                }
            }

            double dtau_i = 1e30;
            if (is_fluid) {
                const double a_p = std::max(sum_pos_diag, 1e-15);
                ws.a_diag_steady[si] = a_p;
                ws.d_mob[si] = vol_i / a_p;
                double rate_scale = sum_pos_diag / std::max(cfg.rho * vol_i, 1e-30);
                if (enable_mrf) {
                    rate_scale = std::max(rate_scale, 2.0 * norm(omega));
                }
                if constexpr (B == 5) {
                    if (cfg.beta_thermal != 0.0) {
                        const double h_i = std::cbrt(vol_i);
                        const double dT_loc = std::max(std::abs(temp[si] - cfg.t_ref), 1.0);
                        const double rate_buoy = std::sqrt(std::abs(cfg.beta_thermal) * norm(grav) * dT_loc / std::max(h_i, 1e-12));
                        rate_scale = std::max(rate_scale, rate_buoy);
                    }
                }
                rate_scale = std::max(rate_scale, 1e-12);
                dtau_i = cfl_pseudo / rate_scale;
                ws.dtau_cell[si] = dtau_i;
                for (int c = 0; c < 3; ++c) {
                    ws.ho_curr[si * 3 + c] = ho_loc[c];
                }
            } else {
                ws.a_diag_steady[si] = 1.0;
                ws.d_mob[si] = 0.0;
                if constexpr (B == 5) {
                    const double l_s = std::cbrt(vol_i);
                    const double k_s = std::max(kappa_cell[si], 1e-12);
                    const double alpha_s = k_s / std::max(cfg.rho * cfg.cp, 1e-30);
                    const double cfl_solid = std::max(cfl_pseudo * 100.0, 1e3);
                    dtau_i = std::clamp(cfl_solid * (l_s * l_s) / std::max(alpha_s, 1e-30), 1e-12, 1e30);
                }
                ws.dtau_cell[si] = dtau_i;
                for (int c = 0; c < 3; ++c) {
                    ws.ho_curr[si * 3 + c] = 0.0;
                }
            }
            if constexpr (B == 5) {
                dblk.m[4][4] = std::max(dblk.m[4][4], 1e-20);
            }

            // Fused L1-hot steady defect evaluation: r_steady = b_steady - A_steady * x_curr
            // (strictly independent of PTC dtau, Newton flux derivatives, and HOTR).
            const size_t base = si * B;
            const bool is_anc = has_anchors && (pa.is_anchor[si] != 0);
            if (is_fluid && use_body_force) {
                for (int c = 0; c < 3; ++c) {
                    ws.rhs_defect[base + c] = wb_cd[c] - wb_force[c];
                }
                ws.rhs_defect[base + 3] = is_anc ? 0.0 : (-wb_cont);
                if constexpr (B == 5) {
                    double ax4 = 0.0;
                    const int br0 = ws.bsr.row[si], br1 = ws.bsr.row[si + 1];
                    for (int bk = br0; bk < br1; ++bk) {
                        const size_t sj = static_cast<size_t>(ws.bsr.col[static_cast<size_t>(bk)]);
                        const auto& blk = ws.bsr.val[static_cast<size_t>(bk)];
                        ax4 += blk.m[4][0] * ux[sj] + blk.m[4][1] * uy[sj] + blk.m[4][2] * uz[sj]
                             + blk.m[4][3] * p[sj] + blk.m[4][4] * temp[sj];
                    }
                    ws.rhs_defect[base + 4] = b_loc[4] - ax4;
                }
            } else {
                double ax_loc[B]{};
                const int br0 = ws.bsr.row[si], br1 = ws.bsr.row[si + 1];
                for (int bk = br0; bk < br1; ++bk) {
                    const size_t sj = static_cast<size_t>(ws.bsr.col[static_cast<size_t>(bk)]);
                    const auto& blk = ws.bsr.val[static_cast<size_t>(bk)];
                    const double xj0 = ux[sj], xj1 = uy[sj], xj2 = uz[sj], xj3 = p[sj];
                    if constexpr (B == 5) {
                        const double xj4 = temp[sj];
                        for (int r = 0; r < 5; ++r) {
                            ax_loc[r] += blk.m[r][0] * xj0 + blk.m[r][1] * xj1 + blk.m[r][2] * xj2
                                       + blk.m[r][3] * xj3 + blk.m[r][4] * xj4;
                        }
                    } else {
                        for (int r = 0; r < 4; ++r) {
                            ax_loc[r] += blk.m[r][0] * xj0 + blk.m[r][1] * xj1 + blk.m[r][2] * xj2
                                       + blk.m[r][3] * xj3;
                        }
                    }
                }
                for (int d = 0; d < B; ++d) {
                    ws.rhs_defect[base + d] = b_loc[d] - ax_loc[d];
                }
                if (is_anc) {
                    ws.rhs_defect[base + 3] = 0.0;
                }
            }

            // Fused LHS-only terms (PTC diagonal, Newton momentum/energy flux derivatives, anchor row).
            if (is_fluid) {
                if (dtau_i < 1e20) {
                    const double ptc_u = cfg.rho * vol_i / std::max(dtau_i, 1e-30);
                    dblk.m[0][0] += ptc_u;
                    dblk.m[1][1] += ptc_u;
                    dblk.m[2][2] += ptc_u;
                    if constexpr (B == 5) {
                        dblk.m[4][4] += cfg.rho * cfg.cp * vol_i / std::max(dtau_i, 1e-30);
                    }
                }
                if (use_newton_mom || B == 5) {
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk];
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        const int64_t other = (pn == i) ? nb : pn;
                        if (other < 0) continue;
                        const size_t so = static_cast<size_t>(other);
                        if (region[so] != 0) continue;
                        const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const double mf = sign * face_mass[sf];
                        const double mf_rel = enable_mrf
                            ? (mf - cfg.rho * dot(cross_vec(omega, mesh.fcenter(f) - mrf_orig), mesh.farea(f) * sign))
                            : mf;
                        const bool need_mom_j = use_newton_mom;
                        const bool need_t_j = (B == 5) && (mf <= 0.0);
                        if (!need_mom_j && !need_t_j) continue;

                        const Vec3 s_out = mesh.farea(f) * sign;
                        const double s_arr[3]{s_out.x, s_out.y, s_out.z};
                        const double beta_pn = mesh.faces.beta[sf];
                        const double w_other = (pn == i) ? beta_pn : (1.0 - beta_pn);
                        const double w_self = 1.0 - w_other;
                        const double d_f = ws.has_aniso_faces
                            ? ws.d_eff_rc[sf]
                            : ((1.0 - beta_pn) * d_mob_prev[static_cast<size_t>(pn)]
                               + beta_pn * d_mob_prev[static_cast<size_t>(nb)]);
                        const double rc_cond = cfg.rho * d_f * (ws.has_aniso_faces ? ws.face_omega[sf] : mesh.faces.alpha[sf]);
                        auto& nblk = ws.bsr.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])];
                        if (need_mom_j) {
                            // Exact Jacobian of 2nd-order central convection mf * w_other * (u_other - u_i):
                            // (1) deferred-correction delta replacing upwind LHS with central LHS,
                            // (2) exact flux derivative d(mf)/d(u, p) * w_other * (u_other - u_i).
                            const double delta_ho = newton_mom_weight * (
                                (mf_rel >= 0.0) ? (-mf_rel * w_other) : (mf_rel * w_self)
                            );
                            for (int r = 0; r < 3; ++r) {
                                dblk.m[r][r] += delta_ho;
                                nblk.m[r][r] -= delta_ho;
                                const double dRm_dm = newton_mom_weight * w_other * (u_ptrs[r][so] - u_ptrs[r][si]);
                                if (dRm_dm != 0.0) {
                                    for (int c = 0; c < 3; ++c) {
                                        dblk.m[r][c] += dRm_dm * cfg.rho * w_self * s_arr[c];
                                        nblk.m[r][c] += dRm_dm * cfg.rho * w_other * s_arr[c];
                                    }
                                    dblk.m[r][3] += dRm_dm * rc_cond;
                                    nblk.m[r][3] -= dRm_dm * rc_cond;
                                }
                            }
                        }
                        if constexpr (B == 5) {
                            if (need_t_j) {
                                const double dRT_dm = (mf < 0.0)
                                    ? (cfg.cp * (temp[so] - temp[si]))
                                    : (0.5 * cfg.cp * (temp[so] - temp[si]));
                                if (dRT_dm != 0.0) {
                                    for (int c = 0; c < 3; ++c) {
                                        dblk.m[4][c] += dRT_dm * cfg.rho * w_self * s_arr[c];
                                        nblk.m[4][c] += dRT_dm * cfg.rho * w_other * s_arr[c];
                                    }
                                    dblk.m[4][3] += dRT_dm * rc_cond;
                                    nblk.m[4][3] -= dRT_dm * rc_cond;
                                }
                            }
                        }
                    }
                }
            } else if constexpr (B == 5) {
                if (dtau_i < 1e20) {
                    dblk.m[4][4] += cfg.rho * cfg.cp * vol_i / std::max(dtau_i, 1e-30);
                }
            }
            if (is_anc) {
                const int br0 = ws.bsr.row[si], br1 = ws.bsr.row[si + 1];
                for (int bk = br0; bk < br1; ++bk) {
                    for (int col_b = 0; col_b < B; ++col_b) {
                        ws.bsr.val[static_cast<size_t>(bk)].m[3][col_b] = 0.0;
                    }
                }
                dblk.m[3][3] = 1.0;
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("assemble_coupled_defect_system failed in OpenMP region");
    }

    ws.steady_res_norm = tree_norm(ws.rhs_defect);

    // High-Order Term Relaxation (HOTR): blend deferred convection correction on linear-step RHS
    // while keeping steady_res_norm exact so the converged fixed point is exact 2nd-order DC.
    if (use_ho_prev) {
        constexpr double alpha_hotr = 0.75;
        constexpr double one_minus = 1.0 - alpha_hotr;
        for (int64_t i = 0; i < n_cells; ++i) {
            const size_t si = static_cast<size_t>(i);
            if (region[si] != 0) continue;
            for (int c = 0; c < 3; ++c) {
                ws.rhs_defect[si * B + c] += one_minus * (ws.ho_curr[si * 3 + c] - ws.ho_corr_prev[si * 3 + c]);
            }
        }
    }
    std::copy(ws.ho_curr.begin(), ws.ho_curr.end(), ws.ho_corr_prev.begin());
    ws.has_ho_prev = true;
}

// Backward-compatible overload returning CoupledAssemblyResult<B> (used by JFNK_COUPLED).
template <int B>
inline void assemble_coupled_defect_system(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sparsity,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const std::vector<double>& kappa_cell,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& temp,
    const std::vector<double>& face_mass,
    const std::vector<double>& d_mob_prev,
    double cfl_pseudo,
    const PressureAnchorState& pa,
    CoupledAssemblyResult<B>& out
) {
    CoupledAssemblyWorkspace<B> ws;
    assemble_coupled_defect_system<B>(
        mesh, sparsity, pm, region, kappa_cell, cfg,
        ux, uy, uz, p, temp, face_mass, d_mob_prev, cfl_pseudo, pa, ws, 0, false
    );
    out.bsr = std::move(ws.bsr);
    out.rhs_defect = std::move(ws.rhs_defect);
    out.a_diag_steady = std::move(ws.a_diag_steady);
    out.d_mob = std::move(ws.d_mob);
    out.dtau_cell = std::move(ws.dtau_cell);
    out.steady_res_norm = ws.steady_res_norm;
}

inline void update_coupled_face_mass_from_grads(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& d_mob,
    const std::vector<Vec3>& gp,
    const std::vector<Vec3>* gux,
    const std::vector<Vec3>* guy,
    const std::vector<Vec3>* guz,
    const std::vector<double>* temp,
    std::vector<double>& face_mass,
    const std::vector<double>* phi_f_wb = nullptr,
    const std::vector<Vec3>* gstar_wb = nullptr,
    const std::vector<double>* d_eff_rc_in = nullptr,
    const std::vector<double>* face_omega_in = nullptr
) {
    const int64_t n_faces = mesh.n_faces;
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const bool has_temp = (temp != nullptr);
    const bool use_wb = (phi_f_wb != nullptr && gstar_wb != nullptr && !phi_f_wb->empty() && !gstar_wb->empty());
    const bool use_body_force = (enable_mrf || (has_temp && cfg.beta_thermal != 0.0));
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    const bool has_gu = (gux && guy && guz && !gux->empty());

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (n_faces > 2048)
    for (int64_t f = 0; f < n_faces; ++f) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const Vec3 s_f = mesh.farea(f);
            if (nb >= 0) {
                const size_t spn = static_cast<size_t>(pn);
                const size_t snb = static_cast<size_t>(nb);
                if (region[spn] != 0 || region[snb] != 0) {
                    face_mass[sf] = 0.0;
                    continue;
                }
                const double beta = mesh.faces.beta[sf];
                const double lam = 1.0 - beta;
                const Vec3 up{ux[spn], uy[spn], uz[spn]};
                const Vec3 un{ux[snb], uy[snb], uz[snb]};
                Vec3 u_bar = up * lam + un * beta;
                if (use_nonorth && mesh.is_corrected(f) && has_gu) {
                    const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                    const Vec3 skew_v{mesh.corr.skew_x[cidx], mesh.corr.skew_y[cidx], mesh.corr.skew_z[cidx]};
                    const Vec3 gx_f = (*gux)[spn] * lam + (*gux)[snb] * beta;
                    const Vec3 gy_f = (*guy)[spn] * lam + (*guy)[snb] * beta;
                    const Vec3 gz_f = (*guz)[spn] * lam + (*guz)[snb] * beta;
                    u_bar.x += dot(gx_f, skew_v);
                    u_bar.y += dot(gy_f, skew_v);
                    u_bar.z += dot(gz_f, skew_v);
                }
                const double d_f = (d_eff_rc_in && !d_eff_rc_in->empty())
                    ? (*d_eff_rc_in)[sf]
                    : (lam * d_mob[spn] + beta * d_mob[snb]);
                const double geo_f = (face_omega_in && !face_omega_in->empty())
                    ? (*face_omega_in)[sf]
                    : mesh.faces.alpha[sf];
                double dp_diss = 0.0;
                if (use_wb) {
                    const Vec3 d_pn = mesh.fdelta(f);
                    const double wide = lam * dot((*gstar_wb)[spn], d_pn) + beta * dot((*gstar_wb)[snb], d_pn);
                    dp_diss = d_f * geo_f * ((*phi_f_wb)[sf] - wide);
                } else {
                    Vec3 gp_rc = gp[spn] * lam + gp[snb] * beta;
                    if (use_body_force) {
                        const Vec3 bf_pn = cell_body_force(cfg, mesh.cell(pn), has_temp ? (*temp)[spn] : cfg.t_ref, has_temp);
                        const Vec3 bf_nb = cell_body_force(cfg, mesh.cell(nb), has_temp ? (*temp)[snb] : cfg.t_ref, has_temp);
                        gp_rc = (gp[spn] - bf_pn) * lam + (gp[snb] - bf_nb) * beta + (bf_pn + bf_nb) * 0.5;
                    }
                    dp_diss = d_f * geo_f * ((p[snb] - p[spn]) - dot(gp_rc, mesh.fdelta(f)));
                }
                face_mass[sf] = cfg.rho * (dot(u_bar, s_f) - dp_diss);
            } else if (region[static_cast<size_t>(pn)] == 0) {
                const size_t spn = static_cast<size_t>(pn);
                const int32_t pi = mesh.faces.patch_idx[sf];
                const auto& bc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)] : SolverPatchBcC{};
                if (pi >= 0 && bc.bc_type == BC_INLET_VELOCITY) {
                    face_mass[sf] = cfg.rho * dot(Vec3{bc.u_val[0], bc.u_val[1], bc.u_val[2]}, s_f);
                } else if (pi >= 0 && bc.bc_type == BC_MOVING_WALL) {
                    Vec3 uw{bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                    if (enable_mrf) uw += cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                    face_mass[sf] = cfg.rho * dot(uw, s_f);
                } else if (pi >= 0 && bc.bc_type == BC_OUTLET_PRESSURE) {
                    const Vec3 up{ux[spn], uy[spn], uz[spn]};
                    const Vec3 dfb = mesh.fcenter(f) - mesh.cell(pn);
                    double dp_diss = 0.0;
                    if (use_wb) {
                        dp_diss = d_mob[spn] * mesh.faces.alpha[sf] * ((*phi_f_wb)[sf] - dot((*gstar_wb)[spn], dfb));
                    } else {
                        Vec3 gp_b = gp[spn];
                        if (use_body_force) {
                            const double t_cell = has_temp ? (*temp)[spn] : cfg.t_ref;
                            const double t_face = has_temp
                                ? ((bc.t_bc_type == TBC_FIXED_VALUE) ? bc.t_val : t_cell)
                                : cfg.t_ref;
                            const Vec3 bf_pn = cell_body_force(cfg, mesh.cell(pn), t_cell, has_temp);
                            const Vec3 bf_f = cell_body_force(cfg, mesh.fcenter(f), t_face, has_temp);
                            gp_b = gp[spn] + (bf_f - bf_pn) * 0.5;
                        }
                        dp_diss = d_mob[spn] * mesh.faces.alpha[sf] * ((bc.p_val - p[spn]) - dot(gp_b, dfb));
                    }
                    face_mass[sf] = cfg.rho * (dot(up, s_f) - dp_diss);
                } else {
                    face_mass[sf] = 0.0;
                }
            } else {
                face_mass[sf] = 0.0;
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("update_coupled_face_mass failed in OpenMP region");
    }
}

// Well-balanced cached overload (used by coupled_solver.cpp).
template <int B>
inline void update_coupled_face_mass_wb(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& temp,
    const std::vector<double>& d_mob,
    std::vector<double>& face_mass,
    CoupledAssemblyWorkspace<B>& ws
) {
    ops::compute_gradients_wls_cached(ws.wls_p, p, ws.gp);
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    const bool need_gu = use_nonorth && (mesh.n_seg1() > 0 || mesh.n_seg3() > 0);
    if (need_gu) {
        ops::compute_gradients_wls_cached(ws.wls_u[0], ux, ws.gux);
        ops::compute_gradients_wls_cached(ws.wls_u[1], uy, ws.guy);
        ops::compute_gradients_wls_cached(ws.wls_u[2], uz, ws.guz);
    }
    const bool use_body_force = (cfg.enable_mrf != 0 || (B == 5 && cfg.beta_thermal != 0.0));
    if (use_body_force) {
        if constexpr (B == 5) {
            ops::compute_gradients_wls_cached(ws.wls_t, temp, ws.gt);
        }
        compute_wb_driving_state<B>(
            mesh, pm, region, cfg, ws.wls_p_wb, p, temp, (B == 5) ? &ws.gt : nullptr,
            ux, uy, uz, ws.b_work_f, ws.phi_f, ws.gstar
        );
    }
    update_coupled_face_mass_from_grads(
        mesh, pm, region, cfg, ux, uy, uz, p, d_mob, ws.gp,
        need_gu ? &ws.gux : nullptr,
        need_gu ? &ws.guy : nullptr,
        need_gu ? &ws.guz : nullptr,
        (B == 5) ? &temp : nullptr,
        face_mass,
        use_body_force ? &ws.phi_f : nullptr,
        use_body_force ? &ws.gstar : nullptr,
        ws.has_aniso_faces ? &ws.d_eff_rc : nullptr,
        ws.has_aniso_faces ? &ws.face_omega : nullptr
    );
}

// Cached, zero-allocation, OpenMP-parallel overload using precomputed WlsStencilCache & buffers.
inline void update_coupled_face_mass(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& d_mob,
    std::vector<double>& face_mass,
    const ops::WlsStencilCache& wls_p,
    std::vector<Vec3>& gp_buf,
    const std::array<ops::WlsStencilCache, 3>* wls_u = nullptr,
    std::vector<Vec3>* gux_buf = nullptr,
    std::vector<Vec3>* guy_buf = nullptr,
    std::vector<Vec3>* guz_buf = nullptr,
    const std::vector<double>* temp = nullptr
) {
    ops::compute_gradients_wls_cached(wls_p, p, gp_buf);
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    const bool need_gu = use_nonorth && (mesh.n_seg1() > 0 || mesh.n_seg3() > 0) && wls_u && gux_buf && guy_buf && guz_buf;
    if (need_gu) {
        ops::compute_gradients_wls_cached((*wls_u)[0], ux, *gux_buf);
        ops::compute_gradients_wls_cached((*wls_u)[1], uy, *guy_buf);
        ops::compute_gradients_wls_cached((*wls_u)[2], uz, *guz_buf);
    }
    update_coupled_face_mass_from_grads(
        mesh, pm, region, cfg, ux, uy, uz, p, d_mob, gp_buf,
        need_gu ? gux_buf : nullptr,
        need_gu ? guy_buf : nullptr,
        need_gu ? guz_buf : nullptr,
        temp, face_mass
    );
}

// Backward-compatible overload (optional trailing temp pointer for buoyancy Rhie-Chow).
inline void update_coupled_face_mass(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    const SolverConfigC& cfg,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<double>& p,
    const std::vector<double>& d_mob,
    std::vector<double>& face_mass,
    const std::vector<double>* temp = nullptr
) {
    const bool enable_mrf = (cfg.enable_mrf != 0);
    const Vec3 omega{cfg.mrf_omega[0], cfg.mrf_omega[1], cfg.mrf_omega[2]};
    const Vec3 mrf_orig{cfg.mrf_origin[0], cfg.mrf_origin[1], cfg.mrf_origin[2]};
    const bool body_force = (enable_mrf || cfg.beta_thermal != 0.0);
    const std::vector<Vec3> gp = ops::compute_gradients_wls(mesh, p, [&](int64_t f, double p_i, double& ov) {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_OUTLET_PRESSURE) {
            ov = bc.p_val;
            return ops::ScalarBcKind::dirichlet;
        }
        if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        if (body_force) return ops::ScalarBcKind::empty;
        ov = p_i;
        return ops::ScalarBcKind::neumann_zero;
    }, region.data(), 0, body_force ? ops::ScalarBcKind::empty : ops::ScalarBcKind::neumann_zero);

    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);
    std::vector<Vec3> gux, guy, guz;
    const bool need_gu = use_nonorth && (mesh.n_seg1() > 0 || mesh.n_seg3() > 0);
    if (need_gu) {
        auto u_bc_eval = [&](int comp) {
            return [&, comp](int64_t f, double u_i, double& ov) -> ops::ScalarBcKind {
                const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
                if (pi < 0) return ops::ScalarBcKind::internal;
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL || bc.bc_type == BC_WALL_NOSLIP) {
                    double uw = (bc.bc_type == BC_WALL_NOSLIP) ? 0.0 : bc.u_val[comp];
                    if (enable_mrf && bc.bc_type == BC_MOVING_WALL) {
                        const Vec3 u_rot = cross_vec(omega, mesh.fcenter(f) - mrf_orig);
                        uw += (comp == 0) ? u_rot.x : (comp == 1 ? u_rot.y : u_rot.z);
                    }
                    ov = uw;
                    return ops::ScalarBcKind::dirichlet;
                }
                if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
                if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
                ov = u_i;
                return ops::ScalarBcKind::neumann_zero;
            };
        };
        gux = ops::compute_gradients_wls(mesh, ux, u_bc_eval(0), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
        guy = ops::compute_gradients_wls(mesh, uy, u_bc_eval(1), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
        guz = ops::compute_gradients_wls(mesh, uz, u_bc_eval(2), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
    }

    update_coupled_face_mass_from_grads(
        mesh, pm, region, cfg, ux, uy, uz, p, d_mob, gp,
        need_gu ? &gux : nullptr,
        need_gu ? &guy : nullptr,
        need_gu ? &guz : nullptr,
        temp, face_mass
    );
}

} // namespace cfd_solver
