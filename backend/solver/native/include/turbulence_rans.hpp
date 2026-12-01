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
    double T_w
) noexcept {
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double y = std::max(std::abs(y_p), 1e-9);
    const double ut = solve_utau_spalding(u_tan, y, nus);
    const double yp = ut * y / nus;
    const double tau_w = rhos * ut * ut;
    const double nut_log = std::max(tau_w * y / (rhos * std::max(u_tan, 1e-15)) - nus, 0.0);
    const double blend_vis = std::exp(-yp / 11.0);
    const double mu_t_w = rhos * nut_log * (1.0 - blend_vis);

    const double omega_vis = 6.0 * nus / (0.075 * y * y);
    const double omega_log = ut / (std::sqrt(0.09) * 0.41 * y);
    const double omega_w = std::hypot(omega_vis, omega_log);
    const double eps_w = std::pow(0.09, 0.75) * std::pow(std::max(ut * ut / std::sqrt(0.09), 1e-12), 1.5) / (0.41 * y);
    const double k_prod = tau_w * ut / (rhos * 0.41 * std::max(yp * nus / std::max(ut, 1e-12), y));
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

struct RansCellSource {
    double mu_t = 0.0;
    double sigma_1 = 0.85;
    double sigma_2 = 0.5;
    double rhs_1 = 0.0;
    double diag_1 = 0.0;
    double rhs_2 = 0.0;
    double diag_2 = 0.0;
    double gamma_int = 1.0; // LCTM intermittency
};

// Menter (2003) k-omega SST + optional f_r1 + Sarkar compressibility + Menter 2015 LCTM gamma transition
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
    double volume
) noexcept {
    constexpr double beta_star = 0.09, a1 = 0.31;
    constexpr double beta1 = 0.075, beta2 = 0.0828;
    constexpr double alpha1 = 5.0 / 9.0, alpha2 = 0.44;
    constexpr double sigma_k1 = 0.85, sigma_k2 = 1.0;
    constexpr double sigma_w1 = 0.5, sigma_w2 = 0.856;

    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double omega = std::max(omega_in, 1e-6);
    const double y = std::max(std::abs(y_wall), 1e-8);
    const double vol = std::max(volume, 0.0);

    const double dkdw = dot(grad_k, grad_omega);
    const double cd = std::max(2.0 * rhos * sigma_w2 / omega * dkdw, 1e-10);
    const double arg1_a = std::sqrt(k) / (beta_star * omega * y);
    const double arg1_b = 500.0 * nus / (y * y * omega);
    const double arg1_c = 4.0 * rhos * sigma_w2 * k / (cd * y * y); // exact * k / y^2 check!
    const double arg1 = std::min(std::max(arg1_a, arg1_b), arg1_c);
    const double arg2 = std::max(2.0 * arg1_a, arg1_b);
    const double f1 = std::tanh(std::pow(std::max(arg1, 0.0), 4.0));
    const double f2 = std::tanh(std::pow(std::max(arg2, 0.0), 2.0));

    const double nu_t = a1 * k / std::max(a1 * omega, S * f2 + 1e-12);
    const double mu_t = rhos * nu_t;

    const double beta = f1 * beta1 + (1.0 - f1) * beta2;
    const double alpha = f1 * alpha1 + (1.0 - f1) * alpha2;
    const double sig_k = f1 * sigma_k1 + (1.0 - f1) * sigma_k2;
    const double sig_w = f1 * sigma_w1 + (1.0 - f1) * sigma_w2;

    double pk = std::min(mu_t * S * S, 10.0 * beta_star * rhos * k * omega);
    if (tcfg.enable_curvature_corr != 0) {
        pk *= eval_rotation_curvature_fr1(S, Omega);
    }

    // Menter 2015 algebraic / 1-eq LCTM intermittency factor
    double g_int = std::clamp(gamma_in, 0.02, 1.0);
    if (tcfg.enable_gamma_transition != 0) {
        const double re_v = rhos * y * y * S / std::max(2.193 * mu, 1e-20);
        const double re_theta_c = 100.0;
        const double f_onset = std::clamp((re_v / re_theta_c) - 1.0, 0.0, 2.0);
        const double g_alg = std::clamp(0.02 + 0.98 * std::tanh(f_onset * f_onset), 0.02, 1.0);
        g_int = 0.5 * (g_int + g_alg);
    } else {
        g_int = 1.0;
    }

    // Sarkar dilatation compressibility correction (Mt^2 = 2 k / c^2)
    double beta_star_eff = beta_star;
    if (tcfg.enable_compressibility_corr != 0 && c_sound > 1.0) {
        const double mt = std::sqrt(2.0 * k) / c_sound;
        const double mt0 = 0.25;
        const double f_mt = (mt > mt0) ? (mt * mt - mt0 * mt0) : 0.0;
        beta_star_eff *= (1.0 + 1.5 * f_mt);
    }

    RansCellSource out{};
    out.mu_t = mu_t;
    out.sigma_1 = sig_k;
    out.sigma_2 = sig_w;
    out.gamma_int = g_int;

    out.rhs_1 = g_int * pk * vol;
    out.diag_1 = beta_star_eff * rhos * omega * vol;

    const double pw = alpha * rhos * S * S;
    out.rhs_2 = pw * vol;
    if (dkdw > 0.0) {
        out.rhs_2 += 2.0 * (1.0 - f1) * rhos * sigma_w2 / omega * dkdw * vol;
    } else if (dkdw < 0.0) {
        out.diag_2 += -2.0 * (1.0 - f1) * rhos * sigma_w2 / (omega * omega) * dkdw * vol;
    }
    // Patankar positive omega sink: (beta* + 2 beta) rho omega V on diag + (beta* + beta) rho omega^2 V on RHS
    out.diag_2 += (beta_star + 2.0 * beta) * rhos * omega * vol;
    out.rhs_2 += (beta_star + beta) * rhos * omega * omega * vol;
    return out;
}

// Spalart-Allmaras (SA-noft2) with 0.3*Omega clip & optional Spalart-Shur curvature correction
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
    constexpr double cw3_6 = 64.0;
    const double fw = g * std::pow((1.0 + cw3_6) / std::max(std::pow(g, 6.0) + cw3_6, 1e-30), 1.0 / 6.0);

    double fr1 = 1.0;
    if (tcfg.enable_curvature_corr != 0) {
        fr1 = eval_rotation_curvature_fr1(S, om);
    }

    RansCellSource out{};
    out.mu_t = rhos * nut * fv1;
    out.sigma_1 = 1.0 / sigma;
    out.rhs_1 = rhos * (fr1 * cb1 * s_tilde * nut + (cb2 / sigma) * dot(grad_nu, grad_nu)) * vol;
    out.diag_1 = rhos * cw1 * fw * (nut / (y * y)) * vol;
    return out;
}

// Shih et al. (1995) Realizable k-epsilon (dynamic C_mu(S, Omega), no stagnation anomaly)
inline RansCellSource eval_realizable_ke(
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
    constexpr double c2 = 1.9, sigma_k = 1.0, sigma_eps = 1.2;
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double eps = std::max(eps_in, 1e-12);
    const double vol = std::max(volume, 0.0);

    const double u_star = std::sqrt(0.5 * S * S + 0.5 * Omega * Omega);
    const double s_ratio = (S * k) / std::max(eps, 1e-20);
    // Approximate W invariant smoothly as 0.0 (symmetric shear) unless 3D tensor W provided -> As >= sqrt(6)*cos(phi) in [sqrt(6)*-1, sqrt(6)]
    const double a0 = 4.04;
    const double a_s = 1.22474487139; // sqrt(6)/2 baseline
    const double c_mu = 1.0 / std::max(a0 + a_s * (k / eps) * u_star, 1.0);
    const double mu_t = rhos * c_mu * (k * k) / eps;

    double pk = std::min(mu_t * S * S, 20.0 * rhos * eps);
    if (tcfg.enable_curvature_corr != 0) {
        pk *= eval_rotation_curvature_fr1(S, Omega);
    }

    double mt_factor = 1.0;
    if (tcfg.enable_compressibility_corr != 0 && c_sound > 1.0) {
        const double mt2 = 2.0 * k / (c_sound * c_sound);
        mt_factor = 1.0 + 2.0 * std::max(mt2 - 0.0625, 0.0);
    }

    const double eta = s_ratio;
    const double c1 = std::max(0.43, eta / (eta + 5.0));

    RansCellSource out{};
    out.mu_t = mu_t;
    out.sigma_1 = sigma_k;
    out.sigma_2 = sigma_eps;
    out.rhs_1 = pk * vol;
    out.diag_1 = rhos * mt_factor * (eps / k) * vol;

    out.rhs_2 = rhos * c1 * S * eps * vol;
    const double den = std::max(k + std::sqrt(nus * eps), 1e-20);
    out.diag_2 = rhos * c2 * (eps / den) * vol;
    return out;
}

} // namespace cfd_solver::turb
