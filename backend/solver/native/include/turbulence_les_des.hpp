#pragma once

#include "turbulence_rans.hpp"

#include <algorithm>
#include <cmath>

namespace cfd_solver::turb {

// Exact Nicoud & Ducros (1999) WALE SGS using tr(g^2) / 3 (NOT tr(g)^2 / 3!).
inline double eval_wale_mu_sgs(
    double rho,
    const Vec3& gux,
    const Vec3& guy,
    const Vec3& guz,
    double delta,
    double c_w = 0.325
) noexcept {
    const double g[3][3]{
        {gux.x, gux.y, gux.z},
        {guy.x, guy.y, guy.z},
        {guz.x, guz.y, guz.z},
    };
    double g2[3][3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int k = 0; k < 3; ++k) s += g[i][k] * g[k][j];
            g2[i][j] = s;
        }
    }
    const double tr_g2 = g2[0][0] + g2[1][1] + g2[2][2];

    double ss = 0.0;
    double sd2 = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double s_ij = 0.5 * (g[i][j] + g[j][i]);
            double sd_ij = 0.5 * (g2[i][j] + g2[j][i]);
            if (i == j) sd_ij -= tr_g2 / 3.0;
            ss += s_ij * s_ij;
            sd2 += sd_ij * sd_ij;
        }
    }
    const double num = std::pow(std::max(sd2, 0.0), 1.5);
    const double den = std::pow(std::max(ss, 0.0), 2.5) + std::pow(std::max(sd2, 0.0), 1.25);
    if (den < 1e-30) return 0.0;
    const double ls = c_w * std::max(delta, 0.0);
    return std::max(rho, 0.0) * (ls * ls) * (num / den);
}

// Vreman (2004) wall-damping-free eddy viscosity SGS model
inline double eval_vreman_mu_sgs(
    double rho,
    const Vec3& gux,
    const Vec3& guy,
    const Vec3& guz,
    double delta,
    double c_v = 0.07
) noexcept {
    // alpha_{ij} = d u_j / d x_i (note g[row=vel_comp][col=coord] => alpha[i][j] = g[j][i])
    const double a[3][3]{
        {gux.x, guy.x, guz.x},
        {gux.y, guy.y, guz.y},
        {gux.z, guy.z, guz.z},
    };
    const double d2 = std::max(delta, 0.0) * std::max(delta, 0.0);
    double alpha2 = 0.0;
    double b_mat[3][3]{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            alpha2 += a[i][j] * a[i][j];
            double s = 0.0;
            for (int m = 0; m < 3; ++m) s += d2 * a[m][i] * a[m][j];
            b_mat[i][j] = s;
        }
    }
    if (alpha2 < 1e-30) return 0.0;
    const double B_beta =
        b_mat[0][0] * b_mat[1][1] - b_mat[0][1] * b_mat[0][1] +
        b_mat[0][0] * b_mat[2][2] - b_mat[0][2] * b_mat[0][2] +
        b_mat[1][1] * b_mat[2][2] - b_mat[1][2] * b_mat[1][2];
    if (B_beta <= 0.0) return 0.0;
    return std::max(rho, 0.0) * c_v * std::sqrt(B_beta / alpha2);
}

// Shur et al. (2008) IDDES length scale blending factor for SST-IDDES and SA-IDDES.
inline double eval_iddes_length_scale(
    double l_rans,
    double y_wall,
    double h_max,
    double nu_t,
    double nu,
    double S,
    double Omega
) noexcept {
    constexpr double kappa = 0.41, C_des = 0.78, C_w = 0.15;
    const double d_w = std::max(std::abs(y_wall), 1e-8);
    const double h = std::max(h_max, 1e-8);
    const double delta_iddes = std::min(std::max(C_w * d_w, C_w * h), h);
    const double l_les = C_des * delta_iddes;

    const double u_grad = std::max(std::hypot(S, Omega), 1e-12);
    const double r_dl = nu / (u_grad * kappa * kappa * d_w * d_w);
    const double r_dt = nu_t / (u_grad * kappa * kappa * d_w * d_w);
    const double f_dt = 1.0 - std::tanh(std::pow(8.0 * r_dt, 3.0));
    const double alpha_w = 0.25 - d_w / h;
    const double f_b = std::min(2.0 * std::exp(-9.0 * alpha_w * alpha_w), 1.0);

    const double f_e1 = (alpha_w >= 0.0) ? (2.0 * std::exp(-11.09 * alpha_w * alpha_w))
                                         : (2.0 * std::exp(-9.0 * alpha_w * alpha_w));
    const double f_e2 = 1.0 - std::max(std::tanh(std::pow(1.63 * r_dt, 6.0)),
                                       std::tanh(std::pow(12.0 * r_dl, 12.0)));
    const double f_e = std::max(f_e1 - 1.0, 0.0) * 1.0 * f_e2;
    const double f_tilde = std::max(1.0 - f_dt, f_b);

    return f_tilde * (1.0 + f_e) * l_rans + (1.0 - f_tilde) * l_les;
}

// SST-IDDES cell source: swaps dissipative length scale l_RANS -> l_IDDES on k equation
inline RansCellSource eval_sst_iddes(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double k_in,
    double omega_in,
    double y_wall,
    double h_cell,
    double S,
    double Omega,
    const Vec3& grad_k,
    const Vec3& grad_omega,
    double c_sound,
    double volume
) noexcept {
    RansCellSource out = eval_k_omega_sst(
        tcfg, rho, mu, k_in, omega_in, 1.0, y_wall, S, Omega, grad_k, grad_omega, c_sound, volume
    );
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12);
    const double omega = std::max(omega_in, 1e-6);
    const double l_rans = std::sqrt(k) / (0.09 * omega);
    const double l_iddes = std::max(
        eval_iddes_length_scale(l_rans, y_wall, h_cell, out.mu_t / rhos, nus, S, Omega),
        1e-12
    );
    const double vol = std::max(volume, 0.0);
    // Replace k destruction rho * k^(3/2) / l_IDDES in Patankar form -> diag = rho * sqrt(k) / l_IDDES * V
    out.diag_1 = rhos * (std::sqrt(k) / l_iddes) * vol;
    return out;
}

// SA-IDDES cell source: swaps wall destruction length d_w -> l_IDDES
inline RansCellSource eval_sa_iddes(
    const SolverTurbulenceConfigC& tcfg,
    double rho,
    double mu,
    double nu_tilde_in,
    double y_wall,
    double h_cell,
    double S,
    double Omega,
    const Vec3& grad_nu,
    double volume
) noexcept {
    const double rhos = std::max(rho, 1e-12);
    const double nus = std::max(mu / rhos, 1e-15);
    const double nut = std::max(nu_tilde_in, 0.0);
    const double chi = nut / nus;
    const double fv1 = (chi * chi * chi) / (chi * chi * chi + 7.1 * 7.1 * 7.1);
    const double l_iddes = eval_iddes_length_scale(std::abs(y_wall), y_wall, h_cell, nut * fv1, nus, S, Omega);
    return eval_sa_noft2(tcfg, rho, mu, nu_tilde_in, l_iddes, S, Omega, grad_nu, volume);
}

} // namespace cfd_solver::turb
