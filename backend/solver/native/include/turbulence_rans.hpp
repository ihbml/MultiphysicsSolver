#pragma once

#include "cfd_solver_abi.h"
#include "fvm_operators.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace cfd_solver::turb {

constexpr double kTurbSmall = 1e-20;

struct AllYplusWallState {
    double utau = 0.0;
    double yplus = 0.0;
    double tau_w = 0.0;
    double mu_t_wall = 0.0;
    double omega_wall = 1.0;
    double k_prod_wall = 0.0;
    double eps_wall = 0.0;
    double t_plus = 0.0;
    double q_wall = 0.0;
};

// Kader blended u+ and Spalding damped Newton / safeguarded solver for u_tau
inline double reichardt_u_plus(double yp, double kappa = 0.41) noexcept {
    const double y = std::max(yp, 0.0);
    if (y < 1e-5) return y;
    const double vis_log = std::log1p(kappa * y) / kappa;
    const double damp = 7.8 * (1.0 - std::exp(-y / 11.0) - (y / 11.0) * std::exp(-y / 3.0));
    return std::max(vis_log + damp, 0.0);
}

inline double spalding_u_plus_newton_inv(double yp, double kappa = 0.41, double E = 9.8) noexcept {
    // Evaluates Kader/Spalding continuous velocity profile consistently with damped Newton for u_tau
    const double y = std::max(yp, 0.0);
    const double gamma = 0.01 * std::pow(y, 4.0) / (1.0 + 5.0 * y);
    const double log_term = (gamma > 1e-12) ? (std::log1p(E * y) / kappa) * std::exp(-1.0 / gamma) : 0.0;
    return y * std::exp(-gamma) + log_term;
}

inline double jayatilleke_P(double pr, double pr_t) noexcept {
    const double r = std::max(pr, 1e-8) / std::max(pr_t, 1e-8);
    return 9.24 * (std::pow(r, 0.75) - 1.0) * (1.0 + 0.28 * std::exp(-0.007 * r));
}

inline double kader_T_plus(double yp, double pr, double pr_t = 0.85, double kappa = 0.41, double E = 9.8) noexcept {
    const double y = std::max(yp, 0.0);
    const double pr_s = std::max(pr, 1e-8);
    const double gamma = 0.01 * std::pow(pr_s * y, 4.0) / std::max(1.0 + 5.0 * std::pow(pr_s, 3.0) * y, kTurbSmall);
    const double p_j = jayatilleke_P(pr_s, pr_t);
    const double log_w = (gamma > 1e-12) ? std::exp(-1.0 / gamma) : 0.0;
    const double t_log = (pr_t / kappa) * std::log1p(E * y) + p_j;
    return std::max(pr_s * y * std::exp(-gamma) + std::max(t_log, 0.0) * log_w, kTurbSmall);
}

inline double solve_utau_spalding(double u_tan, double y, double nu) noexcept {
    const double u = std::max(u_tan, 0.0);
    if (u <= 1e-16) return 0.0;
    const double ys = std::max(y, 1e-10);
    const double nus = std::max(nu, 1e-15);
    // Exact Spalding equation: y+ = u+ + (1/E)*(exp(kappa*u+) - 1 - kappa*u+ - 0.5*(kappa*u+)^2 - (kappa*u+)^3/6)
    constexpr double kappa = 0.41;
    constexpr double invE = 1.0 / 9.8;

    double ut = std::max(std::sqrt(u * nus / ys), 1e-6);
    for (int it = 0; it < 20; ++it) {
        const double up = u / std::max(ut, 1e-15);
        const double ku = std::min(kappa * up, 30.0);
        const double e_ku = std::exp(ku);
        const double f_sp = up + invE * (e_ku - 1.0 - ku - 0.5 * ku * ku - (ku * ku * ku) / 6.0) - (ys * ut / nus);
        const double dup_dut = -u / std::max(ut * ut, 1e-30);
        const double df_dup = 1.0 + invE * kappa * (e_ku - 1.0 - ku - 0.5 * ku * ku);
        const double df_dut = df_dup * dup_dut - (ys / nus);
        if (std::abs(df_dut) < 1e-30) break;
        const double delta = std::clamp(f_sp / df_dut, -0.5 * ut, 0.5 * ut);
        ut = std::max(ut - delta, 1e-12);
        if (std::abs(delta) <= 1e-12 * ut) break;
    }
    return ut;
}

inline AllYplusWallState eval_all_yplus_wall(
    double rho,
    double mu,
    double cp,
    double pr,
    double pr_t,
    double u_tan,
    double y_p,
    double T_p,
    double T_w,
    double k_p = 0.0,
    double c_mu = 0.09
) noexcept {
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double y = std::max(std::abs(y_p), 1e-9);
    const double ut = solve_utau_spalding(u_tan, y, nus);
    const double yp = ut * y / nus;
    const double tau_w = rhos * ut * ut;

    const double cmu_s = (c_mu > 0.0) ? c_mu : 0.09;
    constexpr double kappa = 0.41;
    constexpr double E_wall = 9.8;
    constexpr double y_plus_lam = 11.06;
    // Match OpenFOAM omegaWallFunction: in the log layer, omega_log depends on k_p
    // (sqrt(k) / (Cmu^0.25 * kappa * y)), not max(u_tau, Cmu^0.25 * sqrt(k)).
    // Using u_tau inflates omega_wall in accelerating throats where k lags behind shear,
    // suppressing k and eddy viscosity downstream.
    const double ut_eff = (k_p > 0.0)
        ? (std::pow(cmu_s, 0.25) * std::sqrt(std::max(k_p, 1e-12)))
        : ut;
    const double omega_vis = 6.0 * nus / (0.075 * y * y);
    const double omega_log = ut_eff / (std::sqrt(cmu_s) * kappa * y);
    const double omega_w = std::min(std::hypot(omega_vis, omega_log), 1.0e12);

    double mu_t_w = 0.0;
    double eps_w = 0.0;
    double k_prod = 0.0;
    if (k_p > 0.0) {
        // Standard Launder-Spalding / OpenFOAM nutkWallFunction + epsilonWallFunction
        const double k_s = std::max(k_p, 1e-12);
        const double cmu25 = std::pow(cmu_s, 0.25);
        const double cmu75 = std::pow(cmu_s, 0.75);
        const double y_star = cmu25 * std::sqrt(k_s) * y / nus;
        eps_w = cmu75 * std::pow(k_s, 1.5) / (kappa * y);
        if (y_star > y_plus_lam) {
            const double nut_w = nus * std::max(y_star * kappa / std::log(E_wall * y_star) - 1.0, 0.0);
            mu_t_w = rhos * nut_w;
            k_prod = rhos * (nut_w + nus) * (std::max(u_tan, 0.0) / y) * cmu25 * std::sqrt(k_s) / (kappa * y);
        } else {
            mu_t_w = 0.0;
            k_prod = 0.0;
        }
    } else {
        const double nut_log = std::max(tau_w * y / (rhos * std::max(u_tan, 1e-15)) - nus, 0.0);
        const double blend_vis = std::exp(-yp / 11.0);
        mu_t_w = rhos * nut_log * (1.0 - blend_vis);
        const double k_wall = std::max(ut * ut / std::sqrt(cmu_s), 1e-12);
        const double eps_vis = 2.0 * k_wall * nus / (y * y);
        const double eps_log = std::pow(cmu_s, 0.75) * std::pow(k_wall, 1.5) / (kappa * y);
        eps_w = std::hypot(eps_vis, eps_log);
        k_prod = tau_w * ut / (rhos * kappa * std::max(yp * nus / std::max(ut, 1e-12), y));
    }
    const double t_plus = kader_T_plus(yp, pr, pr_t);
    const double q_w = (t_plus > 0.0) ? (rhos * cp * ut * (T_p - T_w) / t_plus) : 0.0;

    return {ut, yp, tau_w, mu_t_w, omega_w, k_prod, eps_w, t_plus, q_w};
}

// Spalart-Shur (1997) / Menter Rotation-Curvature correction f_r1 (scalar proxy via S vs Omega)
inline double eval_rotation_curvature_fr1(double S, double Omega, double conv_accel_norm = 0.0) noexcept {
    const double s2 = S * S;
    const double w2 = Omega * Omega;
    const double r_star = S / std::max(Omega, 1e-12);
    const double r_tilde = 2.0 * (w2 - s2) / std::max(w2 + s2 + conv_accel_norm * conv_accel_norm, 1e-12);
    const double cr1 = 1.0, cr2 = 2.0, cr3 = 1.0;
    const double f_rot = (1.0 + cr1) * (2.0 * r_star / (1.0 + r_star)) *
                         (1.0 - cr3 * std::atan(cr2 * r_tilde)) - cr1;
    return std::clamp(f_rot, 0.0, 1.25);
}

struct SymTensor6 {
    double xx = 0.0, yy = 0.0, zz = 0.0, xy = 0.0, xz = 0.0, yz = 0.0;
};

inline double eval_pk_base(
    const SolverTurbulenceConfigC& tcfg,
    double mu_t,
    double S,
    double Omega,
    double rho,
    double k,
    double rate_eps_or_omega,
    bool is_eps,
    double default_clip = 10.0
) noexcept {
    double pk = (tcfg.enable_kato_launder != 0) ? (mu_t * S * Omega) : (mu_t * S * S);
    if (tcfg.enable_prod_limiter >= 0) {
        const double clip = (tcfg.prod_clip_factor > 0.0) ? tcfg.prod_clip_factor : default_clip;
        const double bstar = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
        const double eps_eff = is_eps ? (rho * rate_eps_or_omega) : (bstar * rho * k * rate_eps_or_omega);
        pk = std::min(pk, clip * std::max(eps_eff, 0.0));
    }
    if (tcfg.enable_curvature_corr != 0) {
        pk *= eval_rotation_curvature_fr1(S, Omega);
    }
    return pk;
}

inline SymTensor6 eval_qcr_aniso_stress(
    double mu_t,
    double c_cr1,
    const Vec3& gux,
    const Vec3& guy,
    const Vec3& guz
) noexcept {
    if (mu_t <= 0.0) return {};
    const double g[3][3] = {
        {gux.x, gux.y, gux.z},
        {guy.x, guy.y, guy.z},
        {guz.x, guz.y, guz.z},
    };
    const double tr = (g[0][0] + g[1][1] + g[2][2]) / 3.0;
    double gn2 = 0.0;
    double S[3][3]{}, O[3][3]{}, tauL[3][3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            gn2 += g[i][j] * g[i][j];
            S[i][j] = 0.5 * (g[i][j] + g[j][i]) - ((i == j) ? tr : 0.0);
            O[i][j] = g[i][j] - g[j][i]; // 2 * Omega_ij = du_i/dx_j - du_j/dx_i
            tauL[i][j] = 2.0 * mu_t * S[i][j];
        }
    }
    const double inv_gn = 1.0 / std::max(std::sqrt(gn2), 1e-12);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) O[i][j] *= inv_gn;
    }
    const double c = (c_cr1 > 0.0) ? c_cr1 : 0.3;
    double ex[3][3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int k = 0; k < 3; ++k) {
                s += O[i][k] * tauL[j][k] + O[j][k] * tauL[i][k];
            }
            ex[i][j] = -c * s;
        }
    }
    return {ex[0][0], ex[1][1], ex[2][2], ex[0][1], ex[0][2], ex[1][2]};
}

struct RansCellSource {
    double mu_t = 0.0;
    double sigma_1 = 0.85;
    double sigma_2 = 0.5;
    double diff_1 = 0.0;
    double diff_2 = 0.0;
    double rhs_1 = 0.0;
    double diag_1 = 0.0;
    double rhs_2 = 0.0;
    double diag_2 = 0.0;
    double gamma_int = 1.0; // LCTM intermittency
};

// Menter (2003) k-omega SST (+ optional f_r1, Low-Re alpha*, Sarkar, LCTM gamma, BSL toggle)
inline RansCellSource eval_k_omega_sst(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double k_in,
    double omega_in,
    double gamma_in,
    double y_wall,
    double S,
    double Omega,
    const Vec3& grad_k,
    const Vec3& grad_omega,
    double c_sound,
    double volume,
    bool bsl_no_limiter = false
) noexcept {
    const double beta_star = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    const double a1 = (tcfg.a1_sst > 0.0) ? tcfg.a1_sst : 0.31;
    const double beta1 = 0.075, beta2 = 0.0828;
    const double sigma_k1 = bsl_no_limiter ? 0.5 : 0.85, sigma_k2 = 1.0;
    const double sigma_w1 = 0.5, sigma_w2 = 0.856;
    constexpr double kappa = 0.41;
    const double alpha1 = bsl_no_limiter ? (beta1 / beta_star - sigma_w1 * kappa * kappa / std::sqrt(beta_star)) : (5.0 / 9.0);
    const double alpha2 = bsl_no_limiter ? (beta2 / beta_star - sigma_w2 * kappa * kappa / std::sqrt(beta_star)) : 0.44;

    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double omega = std::max(omega_in, 1e-6);
    const double y = std::max(std::abs(y_wall), 1e-8);
    const double vol = std::max(volume, 0.0);

    double alpha_star = 1.0;
    double beta_star_lr = beta_star;
    if (tcfg.enable_low_re_corr != 0) {
        const double ret = k / std::max(nus * omega, 1e-20);
        alpha_star = (0.024 + ret / 6.0) / (1.0 + ret / 6.0);
        const double rt_b = std::pow(ret / 8.0, 4.0);
        beta_star_lr = beta_star * ((4.0 / 15.0 + rt_b) / (1.0 + rt_b));
    }

    const double dkdw = dot(grad_k, grad_omega);
    const double cd = std::max(2.0 * rhos * sigma_w2 / omega * dkdw, 1e-10);
    const double arg1_a = std::sqrt(k) / (beta_star * omega * y);
    const double arg1_b = 500.0 * nus / (y * y * omega);
    const double arg1_c = 4.0 * rhos * sigma_w2 * k / (cd * y * y);
    const double arg1 = std::min(std::max(arg1_a, arg1_b), arg1_c);
    const double arg2 = std::max(2.0 * arg1_a, arg1_b);
    const double f1 = std::tanh(std::pow(std::max(arg1, 0.0), 4.0));
    const double f2 = std::tanh(std::pow(std::max(arg2, 0.0), 2.0));

    const double nu_t = bsl_no_limiter
        ? (alpha_star * k / omega)
        : (alpha_star * a1 * k / std::max(a1 * omega, alpha_star * S * f2 + 1e-12));
    const double mu_t = rhos * nu_t;

    const double beta = f1 * beta1 + (1.0 - f1) * beta2;
    const double alpha = f1 * alpha1 + (1.0 - f1) * alpha2;
    const double sig_k = f1 * sigma_k1 + (1.0 - f1) * sigma_k2;
    const double sig_w = f1 * sigma_w1 + (1.0 - f1) * sigma_w2;

    const double pk = eval_pk_base(tcfg, mu_t, S, Omega, rhos, k, omega, false, 10.0);

    double g_int = std::clamp(gamma_in, 0.02, 1.0);
    if (tcfg.enable_gamma_transition != 0 && tcfg.model != TURB_TRANSITION_SST_4EQN) {
        const double re_v = rhos * y * y * S / std::max(2.193 * mu, 1e-20);
        const double f_onset = std::clamp((re_v / 100.0) - 1.0, 0.0, 2.0);
        const double g_alg = std::clamp(0.02 + 0.98 * std::tanh(f_onset * f_onset), 0.02, 1.0);
        g_int = 0.5 * (g_int + g_alg);
    } else if (tcfg.model != TURB_TRANSITION_SST_4EQN) {
        g_int = 1.0;
    }

    double beta_star_eff = beta_star_lr;
    if (tcfg.enable_compressibility_corr != 0 && c_sound > 1.0) {
        const double mt = std::sqrt(2.0 * k) / c_sound;
        const double f_mt = (mt > 0.25) ? (mt * mt - 0.0625) : 0.0;
        beta_star_eff *= (1.0 + 1.5 * f_mt);
    }

    RansCellSource out{};
    out.mu_t = mu_t;
    out.sigma_1 = sig_k;
    out.sigma_2 = sig_w;
    out.diff_1 = mu + sig_k * mu_t;
    out.diff_2 = mu + sig_w * mu_t;
    out.gamma_int = g_int;

    out.rhs_1 = g_int * pk * vol;
    out.diag_1 = beta_star_eff * rhos * omega * vol;

    const double pw = (mu_t > 1e-20)
        ? (alpha * rhos * pk / mu_t)
        : (alpha * rhos * std::min(S * S, 10.0 * beta_star_eff * omega * omega));
    out.rhs_2 = pw * vol;
    if (dkdw > 0.0) {
        out.rhs_2 += 2.0 * (1.0 - f1) * rhos * sigma_w2 / omega * dkdw * vol;
    } else if (dkdw < 0.0) {
        out.diag_2 += -2.0 * (1.0 - f1) * rhos * sigma_w2 / (omega * omega) * dkdw * vol;
    }
    out.diag_2 += beta * rhos * omega * vol;
    return out;
}

// Wilcox (1998) Standard k-omega with optional Low-Re damping
inline RansCellSource eval_standard_k_omega(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double k_in,
    double omega_in,
    double S,
    double Omega,
    double c_sound,
    double volume
) noexcept {
    const double beta_star_0 = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    constexpr double beta0 = 0.072, sigma_k = 0.5, sigma_w = 0.5;
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double omega = std::max(omega_in, 1e-6);
    const double vol = std::max(volume, 0.0);

    double alpha_star = 1.0, alpha = 0.52, beta_star = beta_star_0;
    if (tcfg.enable_low_re_corr != 0) {
        const double ret = k / std::max(nus * omega, 1e-20);
        alpha_star = (0.024 + ret / 6.0) / (1.0 + ret / 6.0);
        alpha = (0.52 / alpha_star) * ((1.0 / 9.0 + ret / 2.95) / (1.0 + ret / 2.95));
        const double rt_b = std::pow(ret / 8.0, 4.0);
        beta_star = beta_star_0 * ((4.0 / 15.0 + rt_b) / (1.0 + rt_b));
    }

    const double mu_t = rhos * alpha_star * k / omega;
    const double pk = eval_pk_base(tcfg, mu_t, S, Omega, rhos, k, omega, false, 10.0);
    double bstar_eff = beta_star;
    if (tcfg.enable_compressibility_corr != 0 && c_sound > 1.0) {
        const double mt = std::sqrt(2.0 * k) / c_sound;
        if (mt > 0.25) bstar_eff *= (1.0 + 1.5 * (mt * mt - 0.0625));
    }

    RansCellSource out{};
    out.mu_t = mu_t;
    out.sigma_1 = sigma_k;
    out.sigma_2 = sigma_w;
    out.diff_1 = mu + sigma_k * mu_t;
    out.diff_2 = mu + sigma_w * mu_t;
    out.rhs_1 = pk * vol;
    out.diag_1 = bstar_eff * rhos * omega * vol;
    out.rhs_2 = alpha * (omega / k) * pk * vol;
    out.diag_2 = beta0 * rhos * omega * vol;
    return out;
}

// Menter (2018-2025) GEKO (OpenFOAM_base GEKO.C + Fluent 2025 R1 formulation)
inline RansCellSource eval_geko(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double k_in,
    double omega_in,
    double y_wall,
    double S,
    double Omega,
    const Vec3& grad_k,
    const Vec3& grad_omega,
    double volume
) noexcept {
    const double c_mu = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    const double has_user_geko = (tcfg.geko_c_sep > 0.0);
    const double c_sep = has_user_geko ? std::clamp(tcfg.geko_c_sep, 0.7, 2.5) : 1.75;
    const double c_nw = has_user_geko ? std::clamp(tcfg.geko_c_nw, -2.0, 2.0) : 0.5;
    const double c_mix_cor = 0.35 * ((c_sep >= 1.0) ? 1.0 : -1.0) * std::sqrt(std::abs(c_sep - 1.0));
    const double c_mix = (std::abs(tcfg.geko_c_mix) <= 10.0) ? std::clamp(tcfg.geko_c_mix, -0.5, 1.0) : c_mix_cor;
    const double c_jet = (has_user_geko && tcfg.geko_c_jet >= 0.0) ? std::clamp(tcfg.geko_c_jet, 0.0, 1.0) : 0.9;
    const double c_fb_tur = (tcfg.geko_c_bf_tur > 0.0) ? tcfg.geko_c_bf_tur : 2.0;
    const double c_fb_lam = (tcfg.geko_c_bf_lam > 0.0) ? tcfg.geko_c_bf_lam : 25.0;

    constexpr double c_omega2 = 0.083, sigma_k_tilde = 1.0, sigma_w_tilde = 1.17;
    constexpr double c_real = 0.5773502691896258; // 1 / sqrt(3)
    constexpr double kappa = 0.41, a_plus = 15.0, cc1 = 1.7, cc2 = 1.4;

    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double omega = std::max(omega_in, 1e-6);
    const double y = std::max(std::abs(y_wall), 1e-8);
    const double vol = std::max(volume, 0.0);

    const double nut = k / std::max(omega, S / c_real); // (4-131) realizability limiter
    const double mu_t = rhos * nut;

    double f_blend = 1.0;
    if (tcfg.enable_wall_dist_free == 0) {
        const double k_tilde = std::max(k, c_fb_lam * nus * omega);
        const double l_t = std::sqrt(k_tilde) / (c_mu * omega);
        f_blend = std::tanh(std::pow(c_fb_tur * l_t / y, 4.0));
    }

    const double sig_k = std::max(sigma_k_tilde * (1.0 + (c_sep - 1.0) * 0.25 * f_blend), 1e-6);
    const double sig_w = std::max(sigma_w_tilde * (1.0 + (c_sep - 1.0) * f_blend), 1e-6);
    const double c_omega1 = (c_omega2 - kappa * kappa * std::sqrt(c_mu) / sig_w) / c_mu;

    const double y_tilde_plus = (k / omega) / (kappa * nus);
    const double f_d = 1.0 / (1.0 + y_tilde_plus * y_tilde_plus / (a_plus * a_plus));
    const double c_psi = 0.2454 * std::pow(c_sep, -0.803);
    const double f_sep = 1.0 + f_d * c_psi * (c_sep - 1.0) * f_blend;

    const double soo = std::min(std::min(S, Omega), omega) / (0.3 * omega);
    const double x_jet = 4.0 * ((soo - 0.9) / 0.15 - 0.5);
    const double f_jet = 0.5 * (1.0 + std::tanh(x_jet));
    const double f_mix = f_sep + (c_mix + 0.13 * c_jet * (f_jet - 1.0)) * (1.0 - f_blend);

    const double f_mix_pos = std::max(f_mix, 0.05);
    const double cd = rhos * (2.0 / sig_w) * dot(grad_k, grad_omega) / omega;
    const double destr = std::max(c_omega2 * f_mix_pos * rhos * omega * omega, 1e-30);
    const double f_lim = destr / std::max(destr, 2.0 * std::abs(cd));
    const double f_nw = (cd > 0.0) ? 1.0 : ((c_nw - (cc1 + cc2 * c_nw) * f_d) * f_lim);

    const double pk = eval_pk_base(tcfg, mu_t, S, Omega, rhos, k, omega, false, 10.0);
    const double p_omega_m = pk / std::max(mu_t + 0.001 * mu, 1e-30);

    RansCellSource out{};
    out.mu_t = mu_t;
    out.sigma_1 = 1.0 / sig_k;
    out.sigma_2 = 1.0 / sig_w;
    out.diff_1 = mu + mu_t / sig_k;
    out.diff_2 = mu + mu_t / sig_w;
    out.rhs_1 = pk * vol;
    out.diag_1 = c_mu * rhos * omega * vol;

    out.rhs_2 = c_omega1 * rhos * p_omega_m * vol;
    double cd_term = f_nw * cd;
    if (cd_term >= 0.0) {
        out.rhs_2 += cd_term * vol;
    } else {
        // Bound negative cross-diffusion to <= 50% of omega destruction to prevent O(1/omega^2) collapse
        cd_term = std::max(cd_term, -0.5 * destr);
        out.diag_2 += (-cd_term / omega) * vol;
    }
    out.diag_2 += c_omega2 * f_mix_pos * rhos * omega * vol;
    return out;
}

// Spalart-Allmaras (SA-noft2)
inline RansCellSource eval_sa_noft2(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double nu_tilde_in,
    double y_wall,
    double S,
    double Omega,
    const Vec3& grad_nu,
    double volume
) noexcept {
    constexpr double cb1 = 0.1355, cb2 = 0.622, sigma = 2.0 / 3.0;
    constexpr double cv1 = 7.1, cw2 = 0.3, kappa = 0.41;
    constexpr double cw1 = cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;

    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double nut = std::max(nu_tilde_in, 0.0);
    const double y = std::max(std::abs(y_wall), 1e-8);
    const double vol = std::max(volume, 0.0);

    const double chi = nut / nus;
    const double chi3 = chi * chi * chi;
    const double fv1 = chi3 / (chi3 + cv1 * cv1 * cv1);
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double om = std::max(std::abs(Omega), 1e-12);
    const double s_tilde = std::max(om + nut * fv2 / (kappa * kappa * y * y), 0.3 * om);
    const double r = std::min(nut / std::max(s_tilde * kappa * kappa * y * y, 1e-30), 10.0);
    const double g = r + cw2 * (std::pow(r, 6.0) - r);
    const double fw = g * std::pow(65.0 / std::max(std::pow(g, 6.0) + 64.0, 1e-30), 1.0 / 6.0);
    const double fr1 = (tcfg.enable_curvature_corr != 0) ? eval_rotation_curvature_fr1(S, om) : 1.0;

    RansCellSource out{};
    out.mu_t = rhos * nut * fv1;
    out.sigma_1 = 1.0 / sigma;
    out.diff_1 = mu + rhos * nut / sigma;
    out.rhs_1 = rhos * (fr1 * cb1 * s_tilde * nut + (cb2 / sigma) * dot(grad_nu, grad_nu)) * vol;
    out.diag_1 = rhos * cw1 * fw * (nut / (y * y)) * vol;
    return out;
}

// Standard (Launder-Spalding), RNG (Yakhot-Orszag), and Realizable (Shih) k-epsilon
inline RansCellSource eval_ke_family(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double k_in,
    double eps_in,
    double S,
    double Omega,
    double c_sound,
    double volume
) noexcept {
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double eps = std::max(eps_in, 1e-12);
    const double vol = std::max(volume, 0.0);

    double mt_factor = 1.0;
    if (tcfg.enable_compressibility_corr != 0 && c_sound > 1.0) {
        const double mt2 = 2.0 * k / (c_sound * c_sound);
        mt_factor = 1.0 + 2.0 * std::max(mt2 - 0.0625, 0.0);
    }

    RansCellSource out{};
    if (tcfg.model == TURB_REALIZABLE_KE) {
        const double u_star = std::sqrt(0.5 * S * S + 0.5 * Omega * Omega);
        const double c_mu = 1.0 / std::max(4.04 + 1.22474487139 * (k / eps) * u_star, 1.0);
        const double mu_t = rhos * c_mu * (k * k) / eps;
        const double pk = eval_pk_base(tcfg, mu_t, S, Omega, rhos, k, eps, true, 20.0);
        const double eta = (S * k) / eps;
        const double c1 = std::max(0.43, eta / (eta + 5.0));
        out.mu_t = mu_t;
        out.sigma_1 = 1.0; out.sigma_2 = 1.2;
        out.diff_1 = mu + mu_t / 1.0; out.diff_2 = mu + mu_t / 1.2;
        out.rhs_1 = pk * vol; out.diag_1 = rhos * mt_factor * (eps / k) * vol;
        out.rhs_2 = rhos * c1 * S * eps * vol;
        out.diag_2 = rhos * 1.9 * (eps / std::max(k + std::sqrt(nus * eps), 1e-20)) * vol;
        return out;
    }

    const bool is_rng = (tcfg.model == TURB_RNG_KE);
    const double c_mu = is_rng ? 0.0845 : 0.09;
    const double c1e = is_rng ? 1.42 : 1.44;
    const double c2e = is_rng ? 1.68 : 1.92;
    const double sig_k = is_rng ? 0.719424 : 1.0;
    const double sig_e = is_rng ? 0.719424 : 1.3;
    const double mu_t = rhos * c_mu * (k * k) / eps;
    const double pk = eval_pk_base(tcfg, mu_t, S, Omega, rhos, k, eps, true, 20.0);

    out.mu_t = mu_t;
    out.sigma_1 = sig_k; out.sigma_2 = sig_e;
    out.diff_1 = mu + mu_t / sig_k; out.diff_2 = mu + mu_t / sig_e;
    out.rhs_1 = pk * vol;
    out.diag_1 = rhos * mt_factor * (eps / k) * vol;
    double c1_eff = c1e;
    if (is_rng) {
        const double eta = (S * k) / eps;
        const double eta3 = eta * eta * eta;
        const double r_rng = (eta * (1.0 - eta / 4.38)) / (1.0 + 0.012 * eta3);
        c1_eff = c1e - r_rng;
    }
    if (c1_eff >= 0.0) {
        out.rhs_2 = c1_eff * (eps / k) * pk * vol;
    } else {
        out.rhs_2 = 0.0;
        out.diag_2 += (-c1_eff) * (pk / k) * vol;
    }
    out.diag_2 += rhos * c2e * (eps / k) * vol;
    return out;
}

inline RansCellSource eval_realizable_ke(
    const SolverTurbulenceConfigC& tcfg, double rho, double mu, double k_in, double eps_in,
    double S, double Omega, double c_sound, double volume
) noexcept {
    SolverTurbulenceConfigC copy = tcfg;
    copy.model = TURB_REALIZABLE_KE;
    return eval_ke_family(copy, rho, mu, k_in, eps_in, S, Omega, c_sound, volume);
}

} // namespace cfd_solver::turb
