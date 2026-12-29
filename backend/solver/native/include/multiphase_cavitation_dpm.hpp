#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver::vof {

struct CavitationEval {
    double kv = 0.0;        // vaporization linear coeff [kg/(m^3 s)] (>= 0)
    double kc = 0.0;        // condensation linear coeff [kg/(m^3 s)] (>= 0)
    double mdot = 0.0;      // net mass transfer rate liquid->vapor [kg/(m^3 s)] (>0 evap, <0 cond)
    double dmdot_dp = 0.0;  // exact C^1 derivative dm_dot / dp <= 0
};

// C^1-smooth regularized square root of max(x, 0): s(x) = sqrt(0.5*(x + sqrt(x^2 + eps^2)))
inline void smooth_pos_sqrt(double x, double eps, double& val, double& dval_dx) noexcept {
    const double r = std::sqrt(x * x + eps * eps);
    const double xp = 0.5 * (x + r);
    const double s = std::sqrt(std::max(xp, 1e-300));
    val = s;
    dval_dx = (0.5 * (1.0 + x / r)) / (2.0 * s);
}

// All 4 cavitation models (Schnerr-Sauer, Kunz, ZGB, Lee) with exact C^1 dm_dot/dp <= 0
inline CavitationEval eval_cavitation_model(
    int32_t model,
    double alpha_l,
    double p,
    const SolverVofConfigC& cfg
) noexcept {
    CavitationEval out{};
    if (model == CAV_MODEL_NONE) return out;
    constexpr double kPi = 3.14159265358979323846;
    const double al = std::clamp(alpha_l, 0.0, 1.0);
    const double av = 1.0 - al;
    const double rho_l = std::max(cfg.rho_l, 1e-6);
    const double rho_v = std::max(cfg.rho_g, 1e-6);
    const double rho_m = al * rho_l + av * rho_v;
    const double dp = cfg.p_vap - p; // > 0 when p < p_vap (vaporization)
    const double eps_p = std::max(1e-3 * std::abs(cfg.p_vap), 1.0);

    double sp_v = 0.0, dsp_v = 0.0; // smooth sqrt(max(p_vap - p, 0))
    double sp_c = 0.0, dsp_c = 0.0; // smooth sqrt(max(p - p_vap, 0))
    smooth_pos_sqrt(dp, eps_p, sp_v, dsp_v);
    smooth_pos_sqrt(-dp, eps_p, sp_c, dsp_c);

    if (model == CAV_MODEL_SCHNERR_SAUER) {
        const double n0 = (cfg.bubble_n0 > 0.0) ? cfg.bubble_n0 : 1e13;
        const double av_eff = std::max(av, 1e-6);
        const double rb = std::cbrt((3.0 * av_eff) / (4.0 * kPi * n0 * std::max(al, 1e-6)));
        const double pre = (rho_v * rho_l / std::max(rho_m, 1e-12)) * (3.0 / std::max(rb, 1e-9)) * std::sqrt(2.0 / (3.0 * rho_l));
        const double ce = (cfg.c_evap > 0.0) ? cfg.c_evap : 1.0;
        const double cc = (cfg.c_cond > 0.0) ? cfg.c_cond : 1.0;
        out.kv = ce * pre * sp_v;
        out.kc = cc * pre * sp_c;
        out.mdot = out.kv * al * av - out.kc * al * av;
        out.dmdot_dp = -(ce * pre * dsp_v + cc * pre * dsp_c) * al * av;
    } else if (model == CAV_MODEL_KUNZ) {
        const double ce = (cfg.c_evap > 0.0) ? cfg.c_evap : 100.0;
        const double cc = (cfg.c_cond > 0.0) ? cfg.c_cond : 100.0;
        const double t_inf = 1e-3;
        const double p_scale = 0.5 * rho_l * 100.0; // 0.5 * rho_l * U_inf^2
        const double r = std::sqrt(dp * dp + eps_p * eps_p);
        const double pos_dp = 0.5 * (dp + r);
        const double neg_dp = 0.5 * (-dp + r);
        const double dpos_ddp = 0.5 * (1.0 + dp / r);
        const double dneg_ddp = 0.5 * (1.0 - dp / r);
        out.kv = (ce * rho_v / (p_scale * t_inf)) * pos_dp;
        out.kc = (cc * rho_v / (p_scale * t_inf)) * (al * al) * neg_dp;
        out.mdot = out.kv * al - out.kc * av;
        out.dmdot_dp = -(ce * rho_v / (p_scale * t_inf)) * dpos_ddp * al
                       -(cc * rho_v / (p_scale * t_inf)) * (al * al) * dneg_ddp * av;
    } else if (model == CAV_MODEL_ZGB) {
        const double ce = (cfg.c_evap > 0.0) ? cfg.c_evap : 50.0;
        const double cc = (cfg.c_cond > 0.0) ? cfg.c_cond : 0.01;
        const double a_nuc = (cfg.alpha_nuc > 0.0) ? cfg.alpha_nuc : 5e-4;
        const double rb = 1e-6;
        const double pre = (3.0 * rho_v / rb) * std::sqrt(2.0 / (3.0 * rho_l));
        out.kv = ce * a_nuc * pre * sp_v;
        out.kc = cc * pre * sp_c;
        out.mdot = out.kv * al - out.kc * av;
        out.dmdot_dp = -(ce * a_nuc * pre * dsp_v * al + cc * pre * dsp_c * av);
    } else { // CAV_MODEL_LEE (pressure-driven saturation relaxation)
        const double ce = (cfg.c_evap > 0.0) ? cfg.c_evap : 0.1;
        const double cc = (cfg.c_cond > 0.0) ? cfg.c_cond : 0.1;
        const double p_s = std::max(std::abs(cfg.p_vap), 1.0);
        const double r = std::sqrt(dp * dp + eps_p * eps_p);
        const double pos_dp = 0.5 * (dp + r);
        const double neg_dp = 0.5 * (-dp + r);
        const double dpos = 0.5 * (1.0 + dp / r);
        const double dneg = 0.5 * (1.0 - dp / r);
        out.kv = ce * rho_l * (pos_dp / p_s);
        out.kc = cc * rho_v * (neg_dp / p_s);
        out.mdot = out.kv * al - out.kc * av;
        out.dmdot_dp = -(ce * rho_l * (dpos / p_s) * al + cc * rho_v * (dneg / p_s) * av);
    }
    return out;
}

// Mass-exact 2-stage Patankar cavitation assemble/finalize (VOF2Fable52Max Snippet 40)
inline void step_patankar_cavitation(
    const SolverVofConfigC& cfg,
    double dt,
    const double* p_cell,
    std::vector<double>& alpha,
    double* mdot_out,
    double* dmdot_dp_out
) {
    if (cfg.cavitation_model == CAV_MODEL_NONE || !p_cell || dt <= 0.0) return;
    const size_t nc = alpha.size();
    const double rho_l = std::max(cfg.rho_l, 1e-6);
    const double rho_v = std::max(cfg.rho_g, 1e-6);

    for (size_t i = 0; i < nc; ++i) {
        const double a = std::clamp(alpha[i], 0.0, 1.0);
        const auto mt = eval_cavitation_model(cfg.cavitation_model, a, p_cell[i], cfg);
        const double cc = (1.0 - a) / rho_l + a / rho_v;
        const double den = 1.0 + dt * cc * (mt.kv + mt.kc);
        const double da = (a + dt * cc * mt.kc) / den - a; // strictly keeps a + da in [0, 1]!
        const double mdot_eff = -da / std::max(dt * cc, 1e-30);
        alpha[i] = std::clamp(a + da, 0.0, 1.0);
        if (mdot_out) mdot_out[i] = mdot_eff;
        if (dmdot_dp_out) dmdot_dp_out[i] = mt.dmdot_dp / den;
    }
}

// Folded 3D-edge wall-film tangential momentum rotation (VOF2Fable52Max Snippet 40)
inline Vec3 rotate_film_velocity_across_edge(const Vec3& uu, const Vec3& m_up, const Vec3& m_dn) noexcept {
    const double along = dot(uu, m_up);
    return uu - m_up * along - m_dn * along;
}

// O(1) CellFaceCSR particle tracking + Ranz-Marshall d^2 evaporation + Bai-Gosman wall impingement
inline void step_dpm_particles_csr(
    const FvmMeshLayout& mesh,
    const double* u_gas_cell,
    const double* t_gas_cell,
    const SolverVofConfigC& cfg,
    int32_t n_particles,
    double* part_pos_io,
    double* part_vel_io,
    double* part_diam_io,
    int64_t* part_cell_io,
    int32_t* part_state_io,
    int32_t* total_hops_out,
    double* mass_summary_out,
    int32_t n_patches = 0,
    const SolverPatchBcC* patches = nullptr,
    double* mass_escaped_out = nullptr
) {
    constexpr double kPi = 3.14159265358979323846;
    const double dt = std::max(cfg.dt, 0.0);
    const double rho_p = std::max(cfg.rho_l, 1.0);
    const double rho_g = std::max(cfg.rho_g, 1e-4);
    const double mu_g = std::max(cfg.mu_g, 1e-7);
    const double sigma = std::max(cfg.sigma, 1e-4);
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};

    auto drop_mass = [&](double d) -> double {
        return (kPi / 6.0) * rho_p * d * d * d;
    };

    double m_init = 0.0, m_after = 0.0, m_film = 0.0, m_evap = 0.0, m_esc = 0.0;
    int32_t hops = 0;

    for (int32_t p = 0; p < n_particles; ++p) {
        const double d0 = std::max(part_diam_io[p], 0.0);
        const double mp0 = drop_mass(d0);
        if (part_state_io[p] == 0) m_init += mp0;
        if (part_state_io[p] != 0 || d0 <= 0.0) continue;

        int64_t cid = part_cell_io[p];
        if (cid < 0 || cid >= mesh.n_cells) continue;

        Vec3 xp{part_pos_io[3 * p + 0], part_pos_io[3 * p + 1], part_pos_io[3 * p + 2]};
        Vec3 vp{part_vel_io[3 * p + 0], part_vel_io[3 * p + 1], part_vel_io[3 * p + 2]};
        double t_rem = dt;
        double d_cur = d0;
        double m_cur = mp0;
        double m_film_p = 0.0;
        double m_evap_p = 0.0;
        double m_esc_p = 0.0;
        int32_t state = 0;

        // Coupled per-cell-transit drag + Ranz-Marshall d^2 evaporation + Bai-Gosman wall impact.
        // Substeps are capped by the evaporation lifetime so hot-gas droplets still traverse cells
        // and update local (u_gas, T_gas) up to their true evaporation location.
        for (int sub = 0; sub < 64 && t_rem > 1e-15 && state == 0; ++sub) {
            const Vec3 ug{u_gas_cell[3 * cid + 0], u_gas_cell[3 * cid + 1], u_gas_cell[3 * cid + 2]};
            const double tg = t_gas_cell ? t_gas_cell[cid] : 300.0;

            // Schiller-Naumann drag relaxation timescale in current host cell
            const double u_rel = norm(ug - vp);
            const double re_p = rho_g * u_rel * d_cur / mu_g;
            const double f_drag = 1.0 + 0.15 * std::pow(re_p, 0.687);
            const double tau_p = (rho_p * d_cur * d_cur) / (18.0 * mu_g * f_drag);
            const double tau_eff = std::max(tau_p, 1e-12);

            // Ranz-Marshall d^2 evaporation rate & lifetime cap (active when T_gas > 320 K)
            double k_evap = 0.0;
            double dt_step = t_rem;
            if (tg > 320.0) {
                const double sh = 2.0 + 0.6 * std::sqrt(re_p) * std::cbrt(0.71);
                k_evap = 1e-7 * sh * (tg - 320.0) / 100.0; // m^2 / s
                if (k_evap > 0.0) {
                    dt_step = std::min(t_rem, (d_cur * d_cur) / k_evap);
                }
            }
            if (dt_step <= 0.0) break;

            // Exact exponential drag integration over predictor interval dt_step
            const double one_minus_e = -std::expm1(-dt_step / tau_eff);
            const Vec3 v_eq = ug + grav * tau_eff;
            const Vec3 dv = vp - v_eq;
            const Vec3 vp_end = vp - dv * one_minus_e;
            const Vec3 disp = v_eq * dt_step + dv * (tau_eff * one_minus_e);

            // O(1) CellFaceCSR ray-face traversal along exact displacement disp
            double s_hit = 1.0 + 1e-12;
            int64_t hit_face = -1;
            int64_t hit_other = -1;
            Vec3 hit_n_out{};

            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(cid, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                const Vec3 s_out = mesh.farea(f) * sgn;
                const double denom = dot(disp, s_out);
                if (denom <= 1e-30) continue; // moving inward or parallel
                const double numer = dot(mesh.fcenter(f) - xp, s_out);
                const double s_param = numer / denom;
                if (s_param >= -1e-9 && s_param < s_hit) {
                    s_hit = std::max(0.0, s_param);
                    hit_face = f;
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    hit_other = (pn == cid) ? nb : pn;
                    hit_n_out = s_out / std::max(norm(s_out), 1e-30);
                }
            }

            const bool hit = (hit_face >= 0 && s_hit < 1.0);
            const double dt_sub = hit ? (s_hit * dt_step) : dt_step;
            if (hit) {
                xp += disp * s_hit;
                const double e_sub = -std::expm1(-dt_sub / tau_eff);
                vp = vp - dv * e_sub;
            } else {
                xp += disp;
                vp = vp_end;
            }

            if (k_evap > 0.0 && dt_sub > 0.0) {
                const double d2_new = std::max(0.0, d_cur * d_cur - k_evap * dt_sub);
                const double d_next = std::sqrt(d2_new);
                const bool evap_done = (d_next <= 1e-12) || (!hit && dt_step < t_rem);
                const double d_final = evap_done ? 0.0 : d_next;
                const double m_next = evap_done ? 0.0 : drop_mass(d_final);
                m_evap_p += (m_cur - m_next);
                m_cur = m_next;
                d_cur = d_final;
                if (evap_done) {
                    state = 2; // evaporated
                    t_rem = 0.0;
                    break;
                }
            }

            t_rem -= dt_sub;
            if (!hit) {
                break;
            }
            if (hit_other >= 0) {
                cid = hit_other;
                ++hops;
            } else {
                // Dispatch boundary interaction by patch BC type when metadata is provided.
                const int32_t pid = mesh.faces.patch_idx[static_cast<size_t>(hit_face)];
                int32_t bc_type = BC_WALL_NOSLIP;
                if (patches && pid >= 0 && pid < n_patches) {
                    bc_type = patches[static_cast<size_t>(pid)].bc_type;
                }
                if (bc_type == BC_OUTLET_PRESSURE || bc_type == BC_INLET_VELOCITY) {
                    // Open flow boundary: particle escapes the domain (state = 3).
                    m_esc_p += m_cur;
                    m_cur = 0.0;
                    d_cur = 0.0;
                    state = 3; // escaped
                    t_rem = 0.0;
                    break;
                }
                if (bc_type == BC_EMPTY || bc_type == BC_SYMMETRY) {
                    // 2D empty / symmetry plane: specular reflection, zero deposition, keep active.
                    const double vn_signed = dot(vp, hit_n_out);
                    if (vn_signed > 0.0) {
                        vp = vp - hit_n_out * (2.0 * vn_signed);
                    }
                    const double eps_nudge = 1e-12 * std::max(1.0, norm(mesh.fcenter(hit_face) - mesh.cell(cid)));
                    xp = xp - hit_n_out * eps_nudge;
                    continue;
                }
                // Wall / unknown patch (legacy fallback) -> Bai-Gosman Weber-number deposition vs rebound/splash
                const double vn = std::abs(dot(vp, hit_n_out));
                const double we = rho_p * vn * vn * d_cur / sigma;
                if (we < 1320.0) {
                    // Stick / spread onto 2D wall film
                    m_film_p += m_cur;
                    m_cur = 0.0;
                    d_cur = 0.0;
                    state = 1; // deposited
                    t_rem = 0.0;
                    break;
                } else {
                    // Splash: 50% mass deposited to film, 50% rebounded with tangential rotation
                    const double d_next = d_cur * std::cbrt(0.5);
                    const double m_next = drop_mass(d_next);
                    m_film_p += (m_cur - m_next);
                    m_cur = m_next;
                    d_cur = d_next;
                    vp = vp - hit_n_out * (1.5 * dot(vp, hit_n_out));
                }
            }
        }

        part_pos_io[3 * p + 0] = xp.x;
        part_pos_io[3 * p + 1] = xp.y;
        part_pos_io[3 * p + 2] = xp.z;
        part_vel_io[3 * p + 0] = vp.x;
        part_vel_io[3 * p + 1] = vp.y;
        part_vel_io[3 * p + 2] = vp.z;
        part_diam_io[p] = d_cur;
        part_cell_io[p] = cid;
        part_state_io[p] = state;
        m_film += m_film_p;
        m_evap += m_evap_p;
        m_esc += m_esc_p;
        if (state == 0) m_after += drop_mass(d_cur);
    }

    if (total_hops_out) *total_hops_out = hops;
    if (mass_escaped_out) *mass_escaped_out = m_esc;
    if (mass_summary_out) {
        mass_summary_out[0] = m_after;
        mass_summary_out[1] = m_film;
        mass_summary_out[2] = m_evap;
        mass_summary_out[3] = std::abs((m_after + m_film + m_evap + m_esc) - m_init);
    }
}

} // namespace cfd_solver::vof
