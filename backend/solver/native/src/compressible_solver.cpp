#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "thermo_eos.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {
namespace {

struct Cons5 {
    double rho = 0.0, mx = 0.0, my = 0.0, mz = 0.0, E = 0.0;
    Cons5 operator+(const Cons5& b) const noexcept { return {rho + b.rho, mx + b.mx, my + b.my, mz + b.mz, E + b.E}; }
    Cons5 operator-(const Cons5& b) const noexcept { return {rho - b.rho, mx - b.mx, my - b.my, mz - b.mz, E - b.E}; }
    Cons5 operator*(double s) const noexcept { return {rho * s, mx * s, my * s, mz * s, E * s}; }
};

struct Prim5 {
    double rho = 1.0;
    Vec3 u{};
    double p_abs = 101325.0;
    double E_tot = 0.0;   // volumetric rho * E
    double c = 340.0;
    double T = 300.0;
    double gamma = 1.4;
};

inline thermo::EosParams to_eos_params(const SolverConfigC& cfg, const SolverThermoConfigC* tc) noexcept {
    thermo::EosParams ep{};
    ep.rho_const = cfg.rho;
    ep.mu_const = cfg.mu;
    ep.cp_const = cfg.cp;
    ep.kappa_const = cfg.kappa;
    ep.t_ref = (cfg.t_ref > 0.0) ? cfg.t_ref : 300.0;
    if (tc) {
        ep.eos = static_cast<thermo::EosKind>(tc->eos_mode);
        ep.transport = static_cast<thermo::TransportKind>(tc->transport_mode);
        ep.p_ref = tc->p_ref;
        ep.r_specific = (tc->r_specific > 0.0) ? tc->r_specific : 287.058;
        ep.gamma = (tc->gamma > 1.0) ? tc->gamma : 1.4;
        ep.p_inf = tc->p_inf;
        ep.t_crit = (tc->t_crit > 0.0) ? tc->t_crit : 304.13;
        ep.p_crit = (tc->p_crit > 0.0) ? tc->p_crit : 7.3773e6;
        ep.omega_ac = tc->omega_ac;
        ep.suth_c1 = (tc->suth_c1 > 0.0) ? tc->suth_c1 : 1.458e-6;
        ep.suth_s = (tc->suth_s > 0.0) ? tc->suth_s : 110.4;
        ep.prandtl = (tc->prandtl > 0.0) ? tc->prandtl : 0.71;
    } else {
        ep.eos = thermo::EosKind::IdealGas;
    }
    if (ep.eos == thermo::EosKind::Incompressible) {
        ep.eos = thermo::EosKind::IdealGas;
    }
    return ep;
}

inline Prim5 cons_to_prim(const Cons5& u, const thermo::EosParams& ep) noexcept {
    const double rho = std::max(u.rho, 1e-12);
    const Vec3 vel{u.mx / rho, u.my / rho, u.mz / rho};
    const double ke = 0.5 * norm2(vel);
    const double e_int = std::max(u.E / rho - ke, 1.0);
    const thermo::ThermoState st = thermo::eval_from_rho_e(ep, rho, e_int);
    Prim5 pr{};
    pr.rho = rho;
    pr.u = vel;
    pr.p_abs = std::max(st.p_abs, 1.0);
    pr.E_tot = u.E;
    pr.c = std::sqrt(std::max(st.c2, 1.0));
    pr.T = std::max(st.T, 1.0);
    pr.gamma = std::max(ep.gamma, 1.001);
    return pr;
}

inline Cons5 prim_to_cons(double rho, const Vec3& u, double p_abs, const thermo::EosParams& ep) noexcept {
    const double rhos = std::max(rho, 1e-12);
    const thermo::ThermoState st = thermo::eval_from_rho_p(ep, rhos, std::max(p_abs, 1.0));
    const double E_tot = rhos * (st.e + 0.5 * norm2(u));
    return {rhos, rhos * u.x, rhos * u.y, rhos * u.z, E_tot};
}

// 1. 3D ECKEP + HES flux (Bahuguna et al. 2025) with exact entropy-variable projection
inline Cons5 eckep_hes_flux(
    const Prim5& L,
    const Prim5& R,
    const Vec3& n_hat,
    double gamma,
    bool add_rusanov_shock
) noexcept {
    const double sL = std::log(std::max(L.p_abs, 1.0)) - gamma * std::log(std::max(L.rho, 1e-12));
    const double sR = std::log(std::max(R.p_abs, 1.0)) - gamma * std::log(std::max(R.rho, 1e-12));
    const double V1_d = ((gamma - sR) / (gamma - 1.0) - 0.5 * R.rho * norm2(R.u) / R.p_abs) -
                        ((gamma - sL) / (gamma - 1.0) - 0.5 * L.rho * norm2(L.u) / L.p_abs);
    const Vec3 Vm_d = R.u * (R.rho / R.p_abs) - L.u * (L.rho / L.p_abs);
    const double VE_d = (-R.rho / R.p_abs) - (-L.rho / L.p_abs);

    const double unL = dot(L.u, n_hat), unR = dot(R.u, n_hat);
    const double f_mass = 0.5 * (L.rho * unL + R.rho * unR);
    const Vec3 u_avg = (L.u + R.u) * 0.5;
    const double p_avg = 0.5 * (L.p_abs + R.p_abs);
    const Vec3 f_mom = u_avg * f_mass + n_hat * p_avg;
    const double f_e_avg = 0.5 * ((L.E_tot + L.p_abs) * unL + (R.E_tot + R.p_abs) * unR);
    const double d_psi = R.rho * unR - L.rho * unL;

    const double mismatch = f_mass * V1_d + dot(f_mom, Vm_d) + f_e_avg * VE_d - d_psi;
    const double dV_norm2 = V1_d * V1_d + norm2(Vm_d) + VE_d * VE_d + 1e-30;

    Cons5 out{};
    if (VE_d * VE_d >= 1e-12 * dV_norm2) {
        const double half_a3 = mismatch / (VE_d * VE_d + 1e-30);
        out = {f_mass, f_mom.x, f_mom.y, f_mom.z, f_e_avg - half_a3 * VE_d};
    } else {
        const double half_a1 = mismatch / dV_norm2;
        const Vec3 fm = f_mom - Vm_d * half_a1;
        out = {f_mass - half_a1 * V1_d, fm.x, fm.y, fm.z, f_e_avg - half_a1 * VE_d};
    }

    // Light shock-capturing Rusanov stabilization controlled by pressure jump ratio
    if (add_rusanov_shock) {
        const double dp_rel = std::abs(R.p_abs - L.p_abs) / std::max(L.p_abs + R.p_abs, 1.0);
        const double diss_weight = std::clamp(2.0 * dp_rel, 0.0, 1.0);
        if (diss_weight > 1e-4) {
            const double smax = std::max(std::abs(unL) + L.c, std::abs(unR) + R.c);
            const Cons5 UL{L.rho, L.rho * L.u.x, L.rho * L.u.y, L.rho * L.u.z, L.E_tot};
            const Cons5 UR{R.rho, R.rho * R.u.x, R.rho * R.u.y, R.rho * R.u.z, R.E_tot};
            const Cons5 diff = UR - UL;
            out = out - diff * (0.5 * diss_weight * smax);
        }
    }
    return out;
}

// 2. All-Mach HLLC Riemann solver for Ideal, Peng-Robinson Real Gas, and Stiffened Gas
inline Cons5 allmach_hllc_flux(const Prim5& L, const Prim5& R, const Vec3& n_hat) noexcept {
    const double unL = dot(L.u, n_hat);
    const double unR = dot(R.u, n_hat);
    const double c_avg = std::max(0.5 * (L.c + R.c), 1e-6);
    // Low-Mach preconditioned acoustic scaling factor f(M) -> avoids 1/M pressure diffusion blowup
    const double m_loc = std::min(1.0, std::max(std::abs(unL), std::abs(unR)) / c_avg + 1e-4);
    const double SL = std::min(unL - L.c, unR - R.c);
    const double SR = std::max(unL + L.c, unR + R.c);

    auto euler_flux = [&](const Prim5& S, double un) -> Cons5 {
        return {
            S.rho * un,
            S.rho * S.u.x * un + S.p_abs * n_hat.x,
            S.rho * S.u.y * un + S.p_abs * n_hat.y,
            S.rho * S.u.z * un + S.p_abs * n_hat.z,
            (S.E_tot + S.p_abs) * un,
        };
    };

    if (SL >= 0.0) return euler_flux(L, unL);
    if (SR <= 0.0) return euler_flux(R, unR);

    const double p_diff_scaled = m_loc * (R.p_abs - L.p_abs);
    const double num_s = p_diff_scaled + L.rho * unL * (SL - unL) - R.rho * unR * (SR - unR);
    const double den_s = L.rho * (SL - unL) - R.rho * (SR - unR);
    const double S_star = (std::abs(den_s) > 1e-30) ? (num_s / den_s) : 0.5 * (unL + unR);

    auto hllc_star = [&](const Prim5& S, double un, double wave) -> Cons5 {
        const double wms = wave - S_star;
        const double safe_wms = (std::abs(wms) > 1e-15) ? wms : (wms < 0.0 ? -1e-15 : 1e-15);
        const double rdu = S.rho * (wave - un);
        const double safe_rdu = (std::abs(rdu) > 1e-15) ? rdu : (rdu < 0.0 ? -1e-15 : 1e-15);
        const double coef = rdu / safe_wms;
        const Vec3 u_star = S.u + n_hat * (S_star - un);
        const double E_star = S.E_tot / S.rho + (S_star - un) * (S_star + S.p_abs / safe_rdu);
        const Cons5 U{S.rho, S.rho * S.u.x, S.rho * S.u.y, S.rho * S.u.z, S.E_tot};
        const Cons5 U_star{coef, coef * u_star.x, coef * u_star.y, coef * u_star.z, coef * E_star};
        const Cons5 FL = euler_flux(S, un);
        return FL + (U_star - U) * wave;
    };

    if (S_star >= 0.0) return hllc_star(L, unL, SL);
    return hllc_star(R, unR, SR);
}

inline Prim5 eval_boundary_prim(
    const Prim5& pi,
    const SolverPatchBcC& pbc,
    const Vec3& n_hat,
    const thermo::EosParams& ep
) noexcept {
    Prim5 pr = pi;
    if (pbc.bc_type == BC_WALL_NOSLIP || pbc.bc_type == BC_MOVING_WALL || pbc.bc_type == BC_SYMMETRY) {
        // Mirror normal velocity for slip/symmetry, no-slip velocity otherwise
        const double un = dot(pi.u, n_hat);
        pr.u = (pbc.bc_type == BC_SYMMETRY) ? (pi.u - n_hat * (2.0 * un)) : Vec3{-pi.u.x, -pi.u.y, -pi.u.z};
        if (pbc.bc_type == BC_MOVING_WALL) {
            pr.u = Vec3{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]};
        }
        pr.E_tot = pi.E_tot;
        return pr;
    }
    if (pbc.bc_type == BC_INLET_VELOCITY) {
        const Vec3 u_in{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]};
        const double t_in = (pbc.t_bc_type == TBC_FIXED_VALUE && pbc.t_val > 1.0) ? pbc.t_val : pi.T;
        const double p_in = (pbc.p_val > 1.0) ? (ep.p_ref + pbc.p_val) : pi.p_abs;
        const thermo::ThermoState st = thermo::eval_from_pT(ep, p_in - ep.p_ref, t_in);
        pr.rho = st.rho;
        pr.u = u_in;
        pr.p_abs = st.p_abs;
        pr.E_tot = st.rho * (st.e + 0.5 * norm2(u_in));
        pr.c = std::sqrt(std::max(st.c2, 1.0));
        pr.T = st.T;
        return pr;
    }
    if (pbc.bc_type == BC_OUTLET_PRESSURE) {
        const double p_out = std::max(ep.p_ref + pbc.p_val, 1.0);
        const thermo::ThermoState st = thermo::eval_from_rho_p(ep, pi.rho, p_out);
        pr.rho = pi.rho;
        pr.u = pi.u;
        pr.p_abs = st.p_abs;
        pr.E_tot = pi.rho * (st.e + 0.5 * norm2(pi.u));
        pr.c = std::sqrt(std::max(st.c2, 1.0));
        pr.T = st.T;
        return pr;
    }
    return pr;
}

} // namespace

int32_t run_compressible_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    double* rho_io,
    double* u_io,
    double* p_io,
    double* t_io,
    SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    if (!rho_io || !u_io || !p_io || !t_io || !report_out) {
        throw std::invalid_argument("null I/O buffer in run_compressible_impl");
    }

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, pm.face_patch_orig.data()
    );
    const thermo::EosParams ep = to_eos_params(cfg, thermo_cfg);
    const int flux_mode = exec_cfg ? exec_cfg->compress_flux_mode : COMPRESS_FLUX_ECKEP_HES;
    const bool use_emood = exec_cfg ? (exec_cfg->enable_emood != 0) : true;
    const double emood_beta = (exec_cfg && exec_cfg->emood_beta > 0.0) ? exec_cfg->emood_beta : 0.08;

    const size_t nc = static_cast<size_t>(n_cells);
    const size_t nf = static_cast<size_t>(n_faces);
    std::vector<Cons5> U(nc), U0(nc), U1(nc), rhs(nc);
    std::vector<double> h_bar(nc, 1.0);
    std::vector<uint8_t> troubled(nc, 0);

    for (size_t i = 0; i < nc; ++i) {
        const Vec3 vel{u_io[3 * i + 0], u_io[3 * i + 1], u_io[3 * i + 2]};
        const double T_i = (t_io[i] > 1.0) ? t_io[i] : ep.t_ref;
        const double p_abs_i = ep.p_ref + p_io[i];
        const thermo::ThermoState st = thermo::eval_from_pT(ep, p_io[i], T_i);
        const double rho_init = (rho_io[i] > 1e-12) ? rho_io[i] : st.rho;
        U[i] = prim_to_cons(rho_init, vel, p_abs_i, ep);
        double max_sf = 1e-30;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(static_cast<int64_t>(i), r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            max_sf = std::max(max_sf, mesh.faces.area_mag[static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)])]);
        }
        // True minimum directional width V / A_max guarantees CFL <= target even on stretched 1D tubes!
        h_bar[i] = std::max(mesh.volume[i] / max_sf, 1e-12);
    }

    const int max_steps = std::max(1, cfg.max_iters);
    const double cfl_target = (cfg.pseudo_cfl > 0.0 && cfg.pseudo_cfl < 1.0) ? cfg.pseudo_cfl : 0.45;
    double final_res = 0.0;
    double final_cfl = cfl_target;

    auto compute_rhs = [&](const std::vector<Cons5>& state, double dt_stage, std::vector<Cons5>& rhs_out) {
        std::vector<Prim5> P(nc);
        std::vector<double> p_vec(nc), rho_vec(nc), ux_vec(nc), uy_vec(nc), uz_vec(nc);
        for (size_t i = 0; i < nc; ++i) {
            P[i] = cons_to_prim(state[i], ep);
            rho_vec[i] = P[i].rho;
            p_vec[i] = P[i].p_abs;
            ux_vec[i] = P[i].u.x;
            uy_vec[i] = P[i].u.y;
            uz_vec[i] = P[i].u.z;
        }
        auto nzero_bc = [&](int64_t, double v, double& ov) -> ops::ScalarBcKind {
            ov = v;
            return ops::ScalarBcKind::neumann_zero;
        };
        const auto grho = ops::compute_gradients_wls(mesh, rho_vec, nzero_bc);
        const auto gp = ops::compute_gradients_wls(mesh, p_vec, nzero_bc);
        const auto gux = ops::compute_gradients_wls(mesh, ux_vec, nzero_bc);
        const auto guy = ops::compute_gradients_wls(mesh, uy_vec, nzero_bc);
        const auto guz = ops::compute_gradients_wls(mesh, uz_vec, nzero_bc);

        // Venkatakrishnan/Barth scalar slope limiter factors per cell for 2nd order pass
        std::vector<double> lim_r(nc, 1.0), lim_p(nc, 1.0), lim_u(nc, 1.0);
        for (size_t i = 0; i < nc; ++i) {
            double r_min = P[i].rho, r_max = P[i].rho;
            double p_min = P[i].p_abs, p_max = P[i].p_abs;
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(static_cast<int64_t>(i), r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const int64_t o = mesh.faces.owner[static_cast<size_t>(f)];
                const int64_t nb = mesh.faces.neighbor[static_cast<size_t>(f)];
                const int64_t other = (o == static_cast<int64_t>(i)) ? nb : o;
                if (other >= 0) {
                    const size_t so = static_cast<size_t>(other);
                    r_min = std::min(r_min, P[so].rho); r_max = std::max(r_max, P[so].rho);
                    p_min = std::min(p_min, P[so].p_abs); p_max = std::max(p_max, P[so].p_abs);
                }
            }
            const Vec3 xi = mesh.cell(static_cast<int64_t>(i));
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const Vec3 dx = mesh.fcenter(f) - xi;
                const double dr = dot(grho[i], dx);
                if (dr > 1e-20) lim_r[i] = std::min(lim_r[i], (r_max - P[i].rho) / dr);
                else if (dr < -1e-20) lim_r[i] = std::min(lim_r[i], (r_min - P[i].rho) / dr);
                const double dp = dot(gp[i], dx);
                if (dp > 1e-20) lim_p[i] = std::min(lim_p[i], (p_max - P[i].p_abs) / dp);
                else if (dp < -1e-20) lim_p[i] = std::min(lim_p[i], (p_min - P[i].p_abs) / dp);
            }
            lim_r[i] = std::clamp(lim_r[i], 0.0, 1.0);
            lim_p[i] = std::clamp(lim_p[i], 0.0, 1.0);
            lim_u[i] = std::min(lim_r[i], lim_p[i]);
        }

        auto eval_face_fluxes = [&](bool force_1st_order_on_troubled, std::vector<Cons5>& fflux) {
            fflux.assign(nf, Cons5{});
            std::atomic<bool> failed{false};
            #pragma omp parallel for schedule(static) if (n_faces > 2048)
            for (int64_t f = 0; f < n_faces; ++f) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t p_id = mesh.faces.owner[sf];
                    const int64_t n_id = mesh.faces.neighbor[sf];
                    const size_t sp = static_cast<size_t>(p_id);
                    const double smag = mesh.faces.area_mag[sf];
                    if (smag <= 1e-30) continue;
                    const Vec3 n_hat = mesh.farea(f) / smag;

                    const bool fallback = force_1st_order_on_troubled &&
                        (troubled[sp] || (n_id >= 0 && troubled[static_cast<size_t>(n_id)]));

                    Prim5 PL = P[sp];
                    if (!fallback && n_id >= 0) {
                        const Vec3 dxL = mesh.fcenter(f) - mesh.cell(p_id);
                        const double rL = std::max(PL.rho + lim_r[sp] * dot(grho[sp], dxL), 1e-12);
                        const double pL = std::max(PL.p_abs + lim_p[sp] * dot(gp[sp], dxL), 1.0);
                        const Vec3 uL{
                            PL.u.x + lim_u[sp] * dot(gux[sp], dxL),
                            PL.u.y + lim_u[sp] * dot(guy[sp], dxL),
                            PL.u.z + lim_u[sp] * dot(guz[sp], dxL),
                        };
                        const thermo::ThermoState stL = thermo::eval_from_rho_p(ep, rL, pL);
                        PL.rho = rL; PL.u = uL; PL.p_abs = pL;
                        PL.E_tot = rL * (stL.e + 0.5 * norm2(uL));
                        PL.c = std::sqrt(std::max(stL.c2, 1.0));
                        PL.T = stL.T;
                    }

                    Prim5 PR{};
                    if (n_id >= 0) {
                        const size_t sn = static_cast<size_t>(n_id);
                        PR = P[sn];
                        if (!fallback) {
                            const Vec3 dxR = mesh.fcenter(f) - mesh.cell(n_id);
                            const double rR = std::max(PR.rho + lim_r[sn] * dot(grho[sn], dxR), 1e-12);
                            const double pR = std::max(PR.p_abs + lim_p[sn] * dot(gp[sn], dxR), 1.0);
                            const Vec3 uR{
                                PR.u.x + lim_u[sn] * dot(gux[sn], dxR),
                                PR.u.y + lim_u[sn] * dot(guy[sn], dxR),
                                PR.u.z + lim_u[sn] * dot(guz[sn], dxR),
                            };
                            const thermo::ThermoState stR = thermo::eval_from_rho_p(ep, rR, pR);
                            PR.rho = rR; PR.u = uR; PR.p_abs = pR;
                            PR.E_tot = rR * (stR.e + 0.5 * norm2(uR));
                            PR.c = std::sqrt(std::max(stR.c2, 1.0));
                            PR.T = stR.T;
                        }
                    } else {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_EMPTY) {
                            continue;
                        }
                        const SolverPatchBcC pbc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)] : SolverPatchBcC{};
                        PR = eval_boundary_prim(P[sp], pbc, n_hat, ep);
                    }

                    Cons5 fl{};
                    if (ep.eos == thermo::EosKind::IdealGas && flux_mode == COMPRESS_FLUX_ECKEP_HES && !fallback) {
                        fl = eckep_hes_flux(PL, PR, n_hat, ep.gamma, true);
                    } else {
                        fl = allmach_hllc_flux(PL, PR, n_hat);
                    }
                    fflux[sf] = fl * smag;
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                }
            }
            if (failed.load()) throw std::runtime_error("OpenMP failure in compressible flux eval");
        };

        auto assemble_div = [&](const std::vector<Cons5>& fflux, std::vector<Cons5>& div_out) {
            div_out.assign(nc, Cons5{});
            for (size_t i = 0; i < nc; ++i) {
                const double inv_v = 1.0 / std::max(mesh.volume[i], 1e-30);
                Cons5 acc{};
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(static_cast<int64_t>(i), r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                    acc = acc - fflux[static_cast<size_t>(mesh.cell_faces.faces[sk])] * (sgn * inv_v);
                }
                div_out[i] = acc;
            }
        };

        std::vector<Cons5> fflux;
        std::fill(troubled.begin(), troubled.end(), 0);
        eval_face_fluxes(false, fflux);
        assemble_div(fflux, rhs_out);

        // 2-Pass Cut-Cell-Safe eMOOD detector: zero division by |V_i|!
        if (use_emood && dt_stage > 0.0) {
            bool any_troubled = false;
            for (size_t i = 0; i < nc; ++i) {
                const Cons5 u_cand = state[i] + rhs_out[i] * dt_stage;
                if (!(u_cand.rho > 1e-12) || !std::isfinite(u_cand.E)) {
                    troubled[i] = 1;
                    any_troubled = true;
                    continue;
                }
                const Prim5 pc = cons_to_prim(u_cand, ep);
                if (!(pc.p_abs > 1.0) || !(pc.T > 1.0) || !(pc.c > 0.0)) {
                    troubled[i] = 1;
                    any_troubled = true;
                    continue;
                }
                // Cell-size-weighted smoothness sensor |S(U*) - S(U^n)| * h_bar > beta * S(U^n)
                const double s_old = P[i].p_abs / std::pow(P[i].rho, ep.gamma);
                const double s_new = pc.p_abs / std::pow(pc.rho, ep.gamma);
                const double rel_jump = std::abs(s_new - s_old) * std::min(h_bar[i], 1.0) / std::max(s_old, 1e-12);
                if (rel_jump > emood_beta) {
                    troubled[i] = 1;
                    any_troubled = true;
                }
            }
            if (any_troubled) {
                eval_face_fluxes(true, fflux);
                assemble_div(fflux, rhs_out);
            }
        }
    };

    for (int step = 0; step < max_steps; ++step) {
        // Compute global CFL-limited time step
        double dt_cfl = 1e30;
        for (size_t i = 0; i < nc; ++i) {
            const Prim5 pi = cons_to_prim(U[i], ep);
            const double wavespd = norm(pi.u) + pi.c;
            dt_cfl = std::min(dt_cfl, cfl_target * h_bar[i] / std::max(wavespd, 1e-12));
        }
        const double dt_step = (cfg.dt > 0.0) ? std::min(cfg.dt, dt_cfl) : dt_cfl;
        final_cfl = cfl_target;

        // 3-Stage SSP-RK3
        U0 = U;
        compute_rhs(U0, dt_step, rhs);
        for (size_t i = 0; i < nc; ++i) U1[i] = U0[i] + rhs[i] * dt_step;

        compute_rhs(U1, 0.25 * dt_step, rhs);
        for (size_t i = 0; i < nc; ++i) U1[i] = U0[i] * 0.75 + (U1[i] + rhs[i] * dt_step) * 0.25;

        compute_rhs(U1, (2.0 / 3.0) * dt_step, rhs);
        double res2 = 0.0, norm2_u = 1e-30;
        for (size_t i = 0; i < nc; ++i) {
            const Cons5 unext = U0[i] * (1.0 / 3.0) + (U1[i] + rhs[i] * dt_step) * (2.0 / 3.0);
            const double dr = unext.rho - U[i].rho;
            res2 += dr * dr;
            norm2_u += U[i].rho * U[i].rho;
            U[i] = unext;
        }
        final_res = std::sqrt(res2 / norm2_u);
        if (final_res < (cfg.tol_rel > 0.0 ? cfg.tol_rel : 1e-8) && step >= 2) {
            break;
        }
    }

    for (size_t i = 0; i < nc; ++i) {
        const Prim5 pi = cons_to_prim(U[i], ep);
        rho_io[i] = pi.rho;
        u_io[3 * i + 0] = pi.u.x;
        u_io[3 * i + 1] = pi.u.y;
        u_io[3 * i + 2] = pi.u.z;
        p_io[i] = pi.p_abs - ep.p_ref;
        t_io[i] = pi.T;
    }

    const auto t1 = std::chrono::steady_clock::now();
    *report_out = SolverReportC{};
    report_out->status = CFD_SOLVER_OK;
    report_out->iterations = max_steps;
    report_out->converged = (final_res <= (cfg.tol_rel > 0.0 ? cfg.tol_rel : 1e-6)) ? 1 : 0;
    report_out->n_seg0_fast = mesh.n_seg0();
    report_out->n_seg1_corr = mesh.n_seg1();
    report_out->residual_u = final_res;
    report_out->residual_p = final_res;
    report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    report_out->final_cfl = final_cfl;
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
