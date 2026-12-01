#pragma once

#include "cfd_solver_abi.h"
#include "fvm_operators.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace cfd_solver::continuum {

struct PorousEval {
    Vec3 sink{};          // per unit volume: R(u) = mu*D*u + 0.5*rho*|u|*F*u
    double jac[3][3]{};   // exact analytical rank-1 Frechet Jacobian dR/du
};

// Compute shear rate gamma_dot = sqrt(2 S:S) from velocity gradient rows (du/dx, dv/dx, dw/dx)
inline double shear_rate_from_grad(const Vec3& gux, const Vec3& guy, const Vec3& guz) noexcept {
    const double sxx = gux.x, syy = guy.y, szz = guz.z;
    const double sxy = 0.5 * (gux.y + guy.x);
    const double sxz = 0.5 * (gux.z + guz.x);
    const double syz = 0.5 * (guy.z + guz.y);
    const double s2 = sxx * sxx + syy * syy + szz * szz + 2.0 * (sxy * sxy + sxz * sxz + syz * syz);
    return std::sqrt(std::max(2.0 * s2, 0.0));
}

// Compute viscous dissipation tau : grad(u) for All-Mach energy equation
inline double viscous_heating_rate(
    double mu_eff,
    const Vec3& gux,
    const Vec3& guy,
    const Vec3& guz
) noexcept {
    const double div_u = gux.x + guy.y + guz.z;
    const double gd = shear_rate_from_grad(gux, guy, guz);
    const double dissipation = mu_eff * (gd * gd - (2.0 / 3.0) * div_u * div_u);
    return std::max(dissipation, 0.0);
}

// 5 Non-Newtonian rheology models:
// Newtonian, Power-Law, Carreau-Yasuda, Papanastasiou Herschel-Bulkley, and regularized Casson.
inline double eval_rheology_viscosity(
    const SolverContinuumConfigC& cfg,
    double mu_base,
    double gamma_dot
) noexcept {
    const double gd = std::max(gamma_dot, 1e-6);
    const double mu_low = std::max(cfg.mu_inf > 0.0 ? cfg.mu_inf : 1e-9, 1e-12);
    const double mu_high = std::max(cfg.mu_0 > 0.0 ? cfg.mu_0 : 1e3 * mu_base, mu_low);

    switch (cfg.rheology_mode) {
    case RHEOLOGY_POWER_LAW: {
        const double k = std::max(cfg.k_cons > 0.0 ? cfg.k_cons : mu_base, 1e-12);
        const double n = (cfg.n_index > 0.0) ? cfg.n_index : 1.0;
        const double mu = k * std::pow(gd, n - 1.0);
        return std::clamp(mu, mu_low, mu_high);
    }
    case RHEOLOGY_CARREAU_YASUDA: {
        const double mu0 = std::max(cfg.mu_0 > 0.0 ? cfg.mu_0 : mu_base, 1e-12);
        const double mu_inf = std::max(cfg.mu_inf, 0.0);
        const double lam = std::max(cfg.lambda_cy, 0.0);
        const double a = std::max(cfg.a_cy > 0.0 ? cfg.a_cy : 2.0, 0.1);
        const double n = (cfg.n_index > 0.0) ? cfg.n_index : 1.0;
        const double base = 1.0 + std::pow(lam * gd, a);
        return mu_inf + (mu0 - mu_inf) * std::pow(base, (n - 1.0) / a);
    }
    case RHEOLOGY_HERSCHEL_BULKLEY: {
        // Papanastasiou smooth exponential regularization (differentiable everywhere for JFNK/AD)
        const double k = std::max(cfg.k_cons > 0.0 ? cfg.k_cons : mu_base, 1e-12);
        const double n = (cfg.n_index > 0.0) ? cfg.n_index : 1.0;
        const double tau_y = std::max(cfg.tau_y, 0.0);
        const double m = std::max(cfg.m_papanastasiou > 0.0 ? cfg.m_papanastasiou : 100.0, 1.0);
        const double yield_term = (tau_y / gd) * (1.0 - std::exp(-m * gd));
        const double mu = yield_term + k * std::pow(gd, n - 1.0);
        return std::clamp(mu, mu_low, mu_high);
    }
    case RHEOLOGY_CASSON: {
        // Smooth Papanastasiou-style regularized Casson: sqrt(mu) = sqrt(k) + sqrt(tau_y/gd)*(1 - exp(-m*gd))
        const double k = std::max(cfg.k_cons > 0.0 ? cfg.k_cons : mu_base, 1e-12);
        const double tau_y = std::max(cfg.tau_y, 0.0);
        const double m = std::max(cfg.m_papanastasiou > 0.0 ? cfg.m_papanastasiou : 100.0, 1.0);
        const double reg = 1.0 - std::exp(-m * gd);
        const double rt_mu = std::sqrt(k) + std::sqrt(tau_y / gd) * reg;
        return std::clamp(rt_mu * rt_mu, mu_low, mu_high);
    }
    case RHEOLOGY_NEWTONIAN:
    default:
        return mu_base;
    }
}

// Anisotropic diagonal Darcy-Forchheimer resistance and exact analytical rank-1 Frechet Jacobian.
// R(u)_i = mu * D_i * u_i + 0.5 * rho * |u| * F_i * u_i
// J(u)_{ij} = mu * D_i * delta_{ij} + 0.5 * rho * (|u| * F_i * delta_{ij} + (F_i u_i) * u_j / |u|)
inline PorousEval eval_darcy_forchheimer(
    const SolverContinuumConfigC& cfg,
    const Vec3& u,
    double mu,
    double rho
) noexcept {
    PorousEval out{};
    const double u_arr[3]{u.x, u.y, u.z};
    const double speed = std::sqrt(u.x * u.x + u.y * u.y + u.z * u.z);
    const double mus = std::max(mu, 0.0);
    const double rhos = std::max(rho, 0.0);

    double fu[3]{};
    double sink[3]{};
    for (int i = 0; i < 3; ++i) {
        const double d_i = std::max(cfg.darcy_inv_k[i], 0.0);
        const double f_i = std::max(cfg.forchheimer_c2[i], 0.0);
        fu[i] = f_i * u_arr[i];
        sink[i] = mus * d_i * u_arr[i] + 0.5 * rhos * speed * fu[i];
    }
    out.sink = {sink[0], sink[1], sink[2]};

    for (int i = 0; i < 3; ++i) {
        const double d_i = std::max(cfg.darcy_inv_k[i], 0.0);
        const double f_i = std::max(cfg.forchheimer_c2[i], 0.0);
        for (int j = 0; j < 3; ++j) {
            const double delta_ij = (i == j) ? 1.0 : 0.0;
            const double rank1 = (speed > 1e-18) ? (fu[i] * u_arr[j] / speed) : 0.0;
            out.jac[i][j] = mus * d_i * delta_ij + 0.5 * rhos * (speed * f_i * delta_ij + rank1);
        }
    }
    return out;
}

} // namespace cfd_solver::continuum
