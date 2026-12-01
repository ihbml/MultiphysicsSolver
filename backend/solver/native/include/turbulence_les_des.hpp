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

// Smagorinsky-Lilly SGS with van Driest wall damping
inline double eval_smagorinsky_mu_sgs(
    double rho,
    double S,
    double y_wall,
    double delta,
    double nu,
    double c_s = 0.17
) noexcept {
    const double cs = (c_s > 0.0) ? c_s : 0.17;
    const double d_s = std::max(delta, 0.0);
    const double nus = std::max(nu, 1e-15);
    const double u_tau_est = std::sqrt((nus + cs * cs * d_s * d_s * S) * std::max(S, 0.0));
    const double y_plus = std::abs(y_wall) * u_tau_est / nus;
    const double damp = 1.0 - std::exp(-y_plus / 25.0);
    const double l_s = cs * d_s * damp;
    return std::max(rho, 0.0) * l_s * l_s * std::max(S, 0.0);
}

// Germano-Lilly Dynamic Smagorinsky SGS via 1-ring cell-neighbor box test filter (Delta_hat = 2 * Delta)
inline double eval_dynamic_smagorinsky_cell(
    const FvmMeshLayout& mesh,
    int64_t cell_id,
    double rho,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& uz,
    const std::vector<Vec3>& gux,
    const std::vector<Vec3>& guy,
    const std::vector<Vec3>& guz,
    double delta
) noexcept {
    const size_t si = static_cast<size_t>(cell_id);
    auto strain_from_g = [](const Vec3& gx, const Vec3& gy, const Vec3& gz, double Smat[6], double& Smag) {
        Smat[0] = gx.x; Smat[1] = gy.y; Smat[2] = gz.z;
        Smat[3] = 0.5 * (gx.y + gy.x); Smat[4] = 0.5 * (gx.z + gz.x); Smat[5] = 0.5 * (gy.z + gz.y);
        const double ss = Smat[0]*Smat[0] + Smat[1]*Smat[1] + Smat[2]*Smat[2] +
                          2.0 * (Smat[3]*Smat[3] + Smat[4]*Smat[4] + Smat[5]*Smat[5]);
        Smag = std::sqrt(2.0 * std::max(ss, 0.0));
    };

    double sum_w = mesh.volume[si];
    Vec3 hu{ux[si] * sum_w, uy[si] * sum_w, uz[si] * sum_w};
    double huu[6] = {
        ux[si]*ux[si]*sum_w, uy[si]*uy[si]*sum_w, uz[si]*uz[si]*sum_w,
        ux[si]*uy[si]*sum_w, ux[si]*uz[si]*sum_w, uy[si]*uz[si]*sum_w
    };
    Vec3 hgx = gux[si] * sum_w, hgy = guy[si] * sum_w, hgz = guz[si] * sum_w;
    double s0[6]{}, sm0 = 0.0;
    strain_from_g(gux[si], guy[si], guz[si], s0, sm0);
    double hSS[6]{};
    for (int m = 0; m < 6; ++m) hSS[m] = sm0 * s0[m] * sum_w;

    int64_t r0 = 0, r1 = 0;
    mesh.cell_faces.row_bounds(cell_id, r0, r1);
    for (int64_t k = r0; k < r1; ++k) {
        const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
        const int8_t sgn = mesh.cell_faces.signs[static_cast<size_t>(k)];
        const int64_t nb = (sgn > 0) ? mesh.faces.neighbor[static_cast<size_t>(f)] : mesh.faces.owner[static_cast<size_t>(f)];
        if (nb < 0) continue;
        const size_t sn = static_cast<size_t>(nb);
        const double w = mesh.volume[sn];
        sum_w += w;
        hu += Vec3{ux[sn], uy[sn], uz[sn]} * w;
        huu[0] += ux[sn]*ux[sn]*w; huu[1] += uy[sn]*uy[sn]*w; huu[2] += uz[sn]*uz[sn]*w;
        huu[3] += ux[sn]*uy[sn]*w; huu[4] += ux[sn]*uz[sn]*w; huu[5] += uy[sn]*uz[sn]*w;
        hgx += gux[sn] * w; hgy += guy[sn] * w; hgz += guz[sn] * w;
        double sn_mat[6]{}, smn = 0.0;
        strain_from_g(gux[sn], guy[sn], guz[sn], sn_mat, smn);
        for (int m = 0; m < 6; ++m) hSS[m] += smn * sn_mat[m] * w;
    }

    const double inv_w = 1.0 / std::max(sum_w, 1e-30);
    hu = hu * inv_w; hgx = hgx * inv_w; hgy = hgy * inv_w; hgz = hgz * inv_w;
    for (int m = 0; m < 6; ++m) { huu[m] *= inv_w; hSS[m] *= inv_w; }

    double hS[6]{}, hSmag = 0.0;
    strain_from_g(hgx, hgy, hgz, hS, hSmag);
    const double d2 = std::max(delta, 1e-8) * std::max(delta, 1e-8);
    const double L[6] = {
        huu[0] - hu.x*hu.x, huu[1] - hu.y*hu.y, huu[2] - hu.z*hu.z,
        huu[3] - hu.x*hu.y, huu[4] - hu.x*hu.z, huu[5] - hu.y*hu.z
    };
    const double Ltr = (L[0] + L[1] + L[2]) / 3.0;
    const double Ld[6] = {L[0] - Ltr, L[1] - Ltr, L[2] - Ltr, L[3], L[4], L[5]};
    double M[6]{};
    for (int m = 0; m < 6; ++m) M[m] = 2.0 * d2 * (4.0 * hSmag * hS[m] - hSS[m]);
    const double wmul[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
    double lm = 0.0, mm = 0.0;
    for (int m = 0; m < 6; ++m) { lm += wmul[m] * Ld[m] * M[m]; mm += wmul[m] * M[m] * M[m]; }
    const double cs2 = (mm > 1e-30) ? std::clamp(-lm / mm, 0.0, 0.04) : 0.0;
    return std::max(rho, 0.0) * cs2 * d2 * sm0;
}

// Gritskevich / Spalart SST-DDES
inline RansCellSource eval_sst_ddes(
    const SolverTurbulenceConfigC& tcfg,
    double rho, double mu, double k_in, double omega_in,
    double y_wall, double h_cell, double S, double Omega,
    const Vec3& grad_k, const Vec3& grad_omega, double c_sound, double volume
) noexcept {
    RansCellSource out = eval_k_omega_sst(tcfg, rho, mu, k_in, omega_in, 1.0, y_wall, S, Omega, grad_k, grad_omega, c_sound, volume);
    const double rhos = std::max(rho, 1e-12), nus = std::max(mu / rhos, 1e-15);
    const double k = std::max(k_in, 1e-12), omega = std::max(omega_in, 1e-6);
    const double bstar = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    const double dw = std::max(std::abs(y_wall), 1e-8);
    const double nu_t = out.mu_t / rhos;
    const double r_d = (nu_t + nus) / std::max(std::hypot(S, Omega) * 0.41 * 0.41 * dw * dw, 1e-30);
    const double f_d = 1.0 - std::tanh(std::pow(20.0 * r_d, 3.0));
    const double l_rans = std::sqrt(k) / (bstar * omega);
    const double l_les = 0.61 * std::max(h_cell, 1e-8);
    const double l_ddes = std::max(l_rans - f_d * std::max(l_rans - l_les, 0.0), 1e-12);
    out.diag_1 = rhos * (std::sqrt(k) / l_ddes) * std::max(volume, 0.0);
    return out;
}

// Menter & Egorov SST-SAS (matching OpenFOAM kOmegaSSTSAS.C)
inline RansCellSource eval_sst_sas(
    const SolverTurbulenceConfigC& tcfg,
    double rho, double mu, double k_in, double omega_in,
    double y_wall, double h_cell, double S, double Omega,
    const Vec3& grad_k, const Vec3& grad_omega, double lap_u_mag,
    double c_sound, double volume
) noexcept {
    RansCellSource out = eval_k_omega_sst(tcfg, rho, mu, k_in, omega_in, 1.0, y_wall, S, Omega, grad_k, grad_omega, c_sound, volume);
    constexpr double Cs_sas = 0.11, kappa = 0.41, zeta2 = 3.51, sigma_phi = 2.0 / 3.0, C_sas = 2.0;
    const double bstar = (tcfg.beta_star > 0.0) ? tcfg.beta_star : 0.09;
    const double rhos = std::max(rho, 1e-12), k = std::max(k_in, 1e-12), omega = std::max(omega_in, 1e-6);
    const double L = std::sqrt(k) / (std::pow(bstar, 0.25) * omega);
    const double lvk_raw = kappa * S / std::max(lap_u_mag, 1e-12);
    const double lvk_lim = Cs_sas * std::sqrt(kappa * zeta2 / 0.28) * std::max(h_cell, 1e-8);
    const double Lvk = std::max(lvk_raw, lvk_lim);
    const double g_ratio = std::max(norm2(grad_omega) / (omega * omega), norm2(grad_k) / (k * k));
    const double q_sas = rhos * std::max(zeta2 * kappa * S * S * (L / Lvk) * (L / Lvk) - (2.0 * C_sas / sigma_phi) * k * g_ratio, 0.0);
    out.rhs_2 += std::min(q_sas, 10.0 * bstar * rhos * omega * omega) * std::max(volume, 0.0);
    return out;
}

// Ansys Fluent SBES: Eq. (4-297) nu_t^SBES = f_SDES * nu_t^RANS + (1 - f_SDES) * nu_t^LES
inline RansCellSource eval_sst_sbes(
    const SolverTurbulenceConfigC& tcfg,
    double rho, double mu, double k_in, double omega_in,
    double y_wall, double h_cell, double S, double Omega,
    const Vec3& grad_k, const Vec3& grad_omega,
    const Vec3& gux, const Vec3& guy, const Vec3& guz,
    double c_sound, double volume, double* f_sdes_out = nullptr
) noexcept {
    RansCellSource out = eval_k_omega_sst(tcfg, rho, mu, k_in, omega_in, 1.0, y_wall, S, Omega, grad_k, grad_omega, c_sound, volume);
    const double rhos = std::max(rho, 1e-12), nus = std::max(mu / rhos, 1e-15);
    const double dw = std::max(std::abs(y_wall), 1e-8);
    const double r_dt = (out.mu_t / rhos) / std::max(std::hypot(S, Omega) * 0.41 * 0.41 * dw * dw, 1e-30);
    const double f_d = 1.0 - std::tanh(std::pow(20.0 * r_dt, 3.0));
    const double f_sdes = std::clamp(1.0 - f_d, 0.0, 1.0);
    if (f_sdes_out) *f_sdes_out = f_sdes;

    double mu_les = 0.0;
    if (tcfg.sbes_les_submodel == 1) {
        mu_les = eval_vreman_mu_sgs(rhos, gux, guy, guz, h_cell, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.07);
    } else if (tcfg.sbes_les_submodel == 2) {
        mu_les = eval_smagorinsky_mu_sgs(rhos, S, y_wall, h_cell, nus, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.17);
    } else {
        mu_les = eval_wale_mu_sgs(rhos, gux, guy, guz, h_cell, tcfg.c_sgs > 0.0 ? tcfg.c_sgs : 0.325);
    }
    out.mu_t = f_sdes * out.mu_t + (1.0 - f_sdes) * mu_les;
    out.diff_1 = mu + out.sigma_1 * out.mu_t;
    out.diff_2 = mu + out.sigma_2 * out.mu_t;
    return out;
}

} // namespace cfd_solver::turb
