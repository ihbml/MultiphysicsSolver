#pragma once

#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver::vof {

// Overflow-free ln(cosh(a)) - ln(cosh(b)) for THINC/QQ swept-prism integration
inline double log_cosh_diff_stable(double a, double b) noexcept {
    const double aa = std::abs(a);
    const double ab = std::abs(b);
    return (aa - ab) + std::log1p(std::exp(-2.0 * aa)) - std::log1p(std::exp(-2.0 * ab));
}

// 1D/3D THINC face reconstruction along donor cell normal with safeguarded Newton offset
inline double thinc_donor_face_alpha(
    double alpha_d,
    double beta,
    const Vec3& n_hat,
    const Vec3& dx_face,
    double h_cell,
    double un_dt_over_h
) noexcept {
    if (alpha_d <= 1e-10) return 0.0;
    if (alpha_d >= 1.0 - 1e-10) return 1.0;

    // Exact 1D THINC offset d such that integral_{-0.5}^{0.5} 0.5*(1 + tanh(beta*(s + d))) ds = alpha_d
    // Analytical closed form: B = exp(beta*(2*alpha_d - 1)), d = (1/(2*beta)) * ln(sinh(beta*alpha_d)/sinh(beta*(1-alpha_d)))
    const double ba = beta * alpha_d;
    const double b1a = beta * (1.0 - alpha_d);
    const double sinh_a = std::sinh(ba);
    const double sinh_1a = std::sinh(b1a);
    const double d_off = (sinh_a > 1e-30 && sinh_1a > 1e-30) ? (0.5 / beta) * std::log(sinh_a / sinh_1a) : 0.0;

    // Local signed coordinate of face center along interface normal, normalized by h_cell
    const double xi_f = std::clamp(dot(dx_face, n_hat) / std::max(h_cell, 1e-30), -0.5, 0.5);
    const double ds = -un_dt_over_h;
    if (std::abs(ds) < 1e-12) {
        return std::clamp(0.5 * (1.0 + std::tanh(beta * (xi_f + d_off))), 0.0, 1.0);
    }
    const double a = beta * (xi_f + d_off);
    const double b = beta * (xi_f + ds + d_off);
    return std::clamp(0.5 + 0.5 * log_cosh_diff_stable(a, b) / (beta * (-ds)), 0.0, 1.0);
}

// True iterative residual-flux Multi-Pass MULES (strictly bounded in [0, 1] and machine-exact mass conservation)
inline void advect_vof_thinc_mules(
    const FvmMeshLayout& mesh,
    const double* face_vol_flux,
    double dt,
    double thinc_beta,
    int32_t adv_mode,
    int32_t mules_iters,
    std::vector<double>& alpha
) {
    const int64_t nc = mesh.n_cells;
    const int64_t nf = mesh.n_faces;
    if (dt <= 0.0) return;

    auto neumann_bc = [](int64_t, double v, double& ov) -> ops::ScalarBcKind {
        ov = v;
        return ops::ScalarBcKind::empty;
    };
    const std::vector<Vec3> grad_a = ops::compute_gradients_wls(mesh, alpha, neumann_bc);

    std::vector<Vec3> n_cell(static_cast<size_t>(nc), Vec3{1.0, 0.0, 0.0});
    std::vector<double> h_cell(static_cast<size_t>(nc), 1.0);
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double gn = norm(grad_a[si]);
        // n_cell points from gas (0) to liquid (1) so 0.5*(1 + tanh(beta*(xi + d))) increases with xi
        if (gn > 1e-14) n_cell[si] = grad_a[si] * (1.0 / gn);
        h_cell[si] = std::cbrt(std::max(mesh.volume[si], 1e-30));
    }

    // Step 1: First-order upwind low-order update (with OpenFOAM/Rusche divergence compensation) + anti-diffusive fluxes
    std::vector<double> alpha_low = alpha;
    std::vector<double> div_phi(static_cast<size_t>(nc), 0.0);
    std::vector<double> anti_flux(static_cast<size_t>(nf), 0.0);
    std::vector<double> lambda_f(static_cast<size_t>(nf), 1.0);

    for (int64_t f = 0; f < nf; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf];
        const int64_t nb = mesh.faces.neighbor[sf];
        const int64_t orig_f = mesh.faces.orig_face_id[sf];
        const double phi = face_vol_flux ? face_vol_flux[orig_f] : 0.0;
        if (nb < 0) continue; // closed / zero-flux boundary unless inflow specified

        div_phi[static_cast<size_t>(pn)] += phi;
        div_phi[static_cast<size_t>(nb)] -= phi;
        const double a_upw = (phi >= 0.0) ? alpha[static_cast<size_t>(pn)] : alpha[static_cast<size_t>(nb)];
        const double fl_low = phi * a_upw;
        alpha_low[static_cast<size_t>(pn)] -= (dt * fl_low) / std::max(mesh.volume[static_cast<size_t>(pn)], 1e-30);
        alpha_low[static_cast<size_t>(nb)] += (dt * fl_low) / std::max(mesh.volume[static_cast<size_t>(nb)], 1e-30);

        double a_high = a_upw;
        if (adv_mode == VOF_ADV_THINC_QQ_MULES) {
            const int64_t donor = (phi >= 0.0) ? pn : nb;
            const size_t sd = static_cast<size_t>(donor);
            const Vec3 dx_f = mesh.fcenter(f) - mesh.cell(donor);
            const double area = std::max(mesh.faces.area_mag[sf], 1e-30);
            const double un_dt_h = (std::abs(phi) / area) * dt / std::max(h_cell[sd], 1e-30);
            const Vec3 n_out = (phi >= 0.0) ? (mesh.farea(f) / area) : (mesh.farea(f) * (-1.0 / area));
            const double align = dot(n_out, n_cell[sd]);
            a_high = thinc_donor_face_alpha(alpha[sd], thinc_beta, n_cell[sd], dx_f, h_cell[sd], un_dt_h * align);
        } else {
            const double beta = mesh.faces.beta[sf];
            a_high = (1.0 - beta) * alpha[static_cast<size_t>(pn)] + beta * alpha[static_cast<size_t>(nb)];
        }
        anti_flux[sf] = phi * (a_high - a_upw);
    }

    // Divergence compensation: identically zero for divergence-free flows, preserves [0,1] bounds under unconverged flow
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        alpha_low[si] = std::clamp(
            alpha_low[si] + (dt * alpha[si] * div_phi[si]) / std::max(mesh.volume[si], 1e-30),
            0.0, 1.0
        );
    }

    alpha = alpha_low;
    const int n_passes = std::clamp(mules_iters > 0 ? mules_iters : 3, 1, 10);
    std::vector<double> p_plus(static_cast<size_t>(nc)), p_minus(static_cast<size_t>(nc));
    std::vector<double> r_plus(static_cast<size_t>(nc)), r_minus(static_cast<size_t>(nc));

    for (int pass = 0; pass < n_passes; ++pass) {
        std::fill(p_plus.begin(), p_plus.end(), 0.0);
        std::fill(p_minus.begin(), p_minus.end(), 0.0);
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb < 0) continue;
            const double rem = lambda_f[sf] * anti_flux[sf];
            if (rem > 0.0) {
                p_minus[static_cast<size_t>(pn)] += rem;
                p_plus[static_cast<size_t>(nb)] += rem;
            } else if (rem < 0.0) {
                p_plus[static_cast<size_t>(pn)] += (-rem);
                p_minus[static_cast<size_t>(nb)] += (-rem);
            }
        }
        for (int64_t i = 0; i < nc; ++i) {
            const size_t si = static_cast<size_t>(i);
            const double q_plus = std::max(0.0, (1.0 - alpha[si]) * mesh.volume[si] / dt);
            const double q_minus = std::max(0.0, alpha[si] * mesh.volume[si] / dt);
            r_plus[si] = (p_plus[si] > 1e-30) ? std::min(1.0, q_plus / p_plus[si]) : 1.0;
            r_minus[si] = (p_minus[si] > 1e-30) ? std::min(1.0, q_minus / p_minus[si]) : 1.0;
        }
        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb < 0) continue;
            const double rem = lambda_f[sf] * anti_flux[sf];
            if (std::abs(rem) < 1e-30) continue;
            const double frac = (rem > 0.0)
                ? std::min(r_minus[static_cast<size_t>(pn)], r_plus[static_cast<size_t>(nb)])
                : std::min(r_plus[static_cast<size_t>(pn)], r_minus[static_cast<size_t>(nb)]);
            const double dvol = dt * frac * rem;
            alpha[static_cast<size_t>(pn)] -= dvol / std::max(mesh.volume[static_cast<size_t>(pn)], 1e-30);
            alpha[static_cast<size_t>(nb)] += dvol / std::max(mesh.volume[static_cast<size_t>(nb)], 1e-30);
            // Residual-flux update: only unused portion enters next MULES pass!
            lambda_f[sf] *= (1.0 - frac);
        }
    }
}

// Small dense symmetric/regularized 7x7 Gaussian elimination for quartic paraboloid fit
inline bool solve_7x7_reg(double A[7][7], double b[7], double x[7], int dim) noexcept {
    double tr = 0.0;
    for (int i = 0; i < dim; ++i) tr += std::abs(A[i][i]);
    const double reg = 1e-12 * std::max(tr / std::max(dim, 1), 1e-30);
    for (int i = 0; i < dim; ++i) A[i][i] += reg;

    for (int k = 0; k < dim; ++k) {
        int piv = k;
        for (int r = k + 1; r < dim; ++r) {
            if (std::abs(A[r][k]) > std::abs(A[piv][k])) piv = r;
        }
        if (std::abs(A[piv][k]) < 1e-28) return false;
        if (piv != k) {
            for (int c = k; c < dim; ++c) std::swap(A[k][c], A[piv][c]);
            std::swap(b[k], b[piv]);
        }
        const double inv = 1.0 / A[k][k];
        for (int r = k + 1; r < dim; ++r) {
            const double f = A[r][k] * inv;
            for (int c = k + 1; c < dim; ++c) A[r][c] -= f * A[k][c];
            b[r] -= f * b[k];
        }
    }
    for (int i = dim - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < dim; ++c) s -= A[i][c] * x[c];
        x[i] = s / A[i][i];
    }
    return true;
}

// 7-Term Quartic-Paraboloid Curvature {1, x, y, x^2, x*y, y^2, r^4} on interface anchors
inline std::vector<double> compute_quartic_paraboloid_curvature(
    const FvmMeshLayout& mesh,
    const std::vector<double>& alpha
) {
    const int64_t nc = mesh.n_cells;
    auto neumann_bc = [](int64_t, double v, double& ov) -> ops::ScalarBcKind {
        ov = v;
        return ops::ScalarBcKind::empty;
    };
    // 2-pass smoothed alpha for clean normal orientation
    std::vector<double> a_sm = alpha;
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<double> next(static_cast<size_t>(nc), 0.0);
        for (int64_t i = 0; i < nc; ++i) {
            double num = 2.0 * a_sm[static_cast<size_t>(i)] * mesh.volume[static_cast<size_t>(i)];
            double den = 2.0 * mesh.volume[static_cast<size_t>(i)];
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const int64_t pn = mesh.faces.owner[static_cast<size_t>(f)];
                const int64_t nb = mesh.faces.neighbor[static_cast<size_t>(f)];
                const int64_t other = (pn == i) ? nb : pn;
                if (other >= 0) {
                    num += a_sm[static_cast<size_t>(other)] * mesh.volume[static_cast<size_t>(other)];
                    den += mesh.volume[static_cast<size_t>(other)];
                }
            }
            next[static_cast<size_t>(i)] = num / std::max(den, 1e-30);
        }
        a_sm.swap(next);
    }

    const std::vector<Vec3> grad_s = ops::compute_gradients_wls(mesh, a_sm, neumann_bc);
    std::vector<Vec3> n_hat(static_cast<size_t>(nc));
    std::vector<uint8_t> has_n(static_cast<size_t>(nc), 0);
    std::vector<Vec3> anchor(static_cast<size_t>(nc));
    std::vector<uint8_t> is_iface(static_cast<size_t>(nc), 0);
    std::vector<uint8_t> is_core(static_cast<size_t>(nc), 0);

    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double gn = norm(grad_s[si]);
        if (gn > 1e-12) {
            has_n[si] = 1;
            // Outward normal from liquid (a_sm=1) to gas (a_sm=0): n = -grad(a_sm)/|grad(a_sm)|
            n_hat[si] = grad_s[si] * (-1.0 / gn);
            if (a_sm[si] > 0.05 && a_sm[si] < 0.95) {
                is_iface[si] = 1;
                if (a_sm[si] > 0.30 && a_sm[si] < 0.70) {
                    is_core[si] = 1;
                    const double h_i = std::cbrt(std::max(mesh.volume[si], 1e-30));
                    const double ds = std::clamp((a_sm[si] - 0.5) / gn, -0.5 * h_i, 0.5 * h_i);
                    anchor[si] = mesh.cell(i) + n_hat[si] * ds;
                }
            }
        }
    }

    // Conservative Gauss divergence curvature k_div = (1/V_i) * sum_f (n_f . S_f_out)
    // Exact sign: +1/R in 2D, +2/R in 3D for outward normal n_hat = r_hat
    std::vector<double> kappa(static_cast<size_t>(nc), 0.0);
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (!is_iface[si]) continue;
        double div_n = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const Vec3 s_out = mesh.farea(f) * static_cast<double>(mesh.cell_faces.signs[sk]);
            Vec3 nf_vec = n_hat[si];
            if (nb >= 0 && has_n[static_cast<size_t>(pn)] && has_n[static_cast<size_t>(nb)]) {
                const double beta = mesh.faces.beta[sf];
                nf_vec = n_hat[static_cast<size_t>(pn)] * (1.0 - beta) + n_hat[static_cast<size_t>(nb)] * beta;
                const double nmag = norm(nf_vec);
                if (nmag > 1e-12) nf_vec = nf_vec / nmag;
            }
            div_n += dot(nf_vec, s_out);
        }
        const double k_div = div_n / std::max(mesh.volume[si], 1e-30);
        kappa[si] = k_div;

        if (!is_core[si]) continue;

        // Collect 2-ring strictly core interface anchors for 3D 7-term quartic paraboloid refinement
        std::vector<int64_t> stencil;
        stencil.push_back(i);
        for (int64_t k = r0; k < r1; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const int64_t nb = (mesh.faces.owner[static_cast<size_t>(f)] == i)
                ? mesh.faces.neighbor[static_cast<size_t>(f)]
                : mesh.faces.owner[static_cast<size_t>(f)];
            if (nb < 0) continue;
            if (is_core[static_cast<size_t>(nb)]) stencil.push_back(nb);
            int64_t nr0 = 0, nr1 = 0;
            mesh.cell_faces.row_bounds(nb, nr0, nr1);
            for (int64_t nk = nr0; nk < nr1; ++nk) {
                const int64_t nf2 = mesh.cell_faces.faces[static_cast<size_t>(nk)];
                const int64_t nb2 = (mesh.faces.owner[static_cast<size_t>(nf2)] == nb)
                    ? mesh.faces.neighbor[static_cast<size_t>(nf2)]
                    : mesh.faces.owner[static_cast<size_t>(nf2)];
                if (nb2 >= 0 && nb2 != i && is_core[static_cast<size_t>(nb2)]) {
                    stencil.push_back(nb2);
                }
            }
        }
        std::sort(stencil.begin(), stencil.end());
        stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());
        if (stencil.size() < 10) continue;

        const Vec3 n = n_hat[si];
        const Vec3 ref_ax = (std::abs(n.z) < 0.9) ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
        const Vec3 t1_raw = cross_vec(n, ref_ax);
        Vec3 t1 = t1_raw / std::max(norm(t1_raw), 1e-30);
        Vec3 t2 = cross_vec(n, t1);
        const double h_ref = std::cbrt(std::max(mesh.volume[si], 1e-30));

        double var_x = 0.0, var_y = 0.0;
        for (int64_t j : stencil) {
            const Vec3 d = (anchor[static_cast<size_t>(j)] - anchor[si]) / h_ref;
            var_x += dot(d, t1) * dot(d, t1);
            var_y += dot(d, t2) * dot(d, t2);
        }
        if (var_x < var_y) {
            std::swap(t1, t2);
            std::swap(var_x, var_y);
        }
        // Only apply 3D 7-term quartic paraboloid when genuine 3D surface variation exists
        if (var_y < 1e-3 * std::max(var_x, 1e-12)) continue;

        double ATA[7][7]{};
        double ATb[7]{};
        for (int64_t j : stencil) {
            const Vec3 d = (anchor[static_cast<size_t>(j)] - anchor[si]) / h_ref;
            const double x = dot(d, t1);
            const double y = dot(d, t2);
            const double z = dot(d, n);
            const double r2 = x * x + y * y;
            const double w = 1.0 / (1.0 + r2);
            const double row[7]{1.0, x, y, x * x, x * y, y * y, r2 * r2};
            for (int r = 0; r < 7; ++r) {
                ATb[r] += w * row[r] * z;
                for (int c = 0; c < 7; ++c) ATA[r][c] += w * row[r] * row[c];
            }
        }
        double coeff[7]{};
        if (solve_7x7_reg(ATA, ATb, coeff, 7)) {
            const double ax = coeff[1], ay = coeff[2];
            const double bxx = 2.0 * coeff[3] / h_ref;
            const double bxy = coeff[4] / h_ref;
            const double byy = 2.0 * coeff[5] / h_ref;
            const double k_val = -((1.0 + ay * ay) * bxx - 2.0 * ax * ay * bxy + (1.0 + ax * ax) * byy)
                                 / std::pow(1.0 + ax * ax + ay * ay, 1.5);
            if (std::isfinite(k_val) && std::abs(k_val - k_div) <= std::abs(k_div) + 1e-6) {
                kappa[si] = k_val;
            }
        }
    }
    return kappa;
}

// Balanced-Force CSF + Hydrostatic p_rgh projection (exact discrete force balance on every face)
inline void balanced_force_csf_prgh_projection(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sp,
    const std::vector<double>& alpha,
    const std::vector<double>& kappa,
    const SolverVofConfigC& cfg,
    std::vector<double>& p_rgh,
    std::vector<double>* u_xyz
) {
    const int64_t nc = mesh.n_cells;
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};
    std::vector<double> rho(static_cast<size_t>(nc));
    for (int64_t i = 0; i < nc; ++i) {
        const double a = std::clamp(alpha[static_cast<size_t>(i)], 0.0, 1.0);
        rho[static_cast<size_t>(i)] = a * cfg.rho_l + (1.0 - a) * cfg.rho_g;
    }

    // Assemble symmetric positive semi-definite pressure Poisson for p_rgh:
    // sum_f (alpha_f / rho_f) * (p_rgh_P - p_rgh_N) = sum_f (alpha_f / rho_f) * (-(sigma*kappa_f*(a_N - a_P)) + (g.x_f)*(rho_N - rho_P))
    // Note: in equilibrium, grad(p_rgh) = sigma*kappa*grad(alpha) - (g.x)*grad(rho)
    // => (p_rgh_N - p_rgh_P) == sigma*kappa_f*(a_N - a_P) - (g.x_f)*(rho_N - rho_P)
    linear::CSR<double> pmat = sp.create_zero_matrix();
    std::vector<double> prhs(static_cast<size_t>(nc), 0.0);

    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        double diag = 0.0;
        double rhs_i = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const int64_t other = (pn == i) ? nb : pn;
            if (other < 0) continue;

            const size_t so = static_cast<size_t>(other);
            const double beta = mesh.faces.beta[sf];
            const double rho_f = (1.0 - beta) * rho[static_cast<size_t>(pn)] + beta * rho[static_cast<size_t>(nb)];
            const double coeff = mesh.faces.alpha[sf] / std::max(rho_f, 1e-30);
            const double kap_f = (1.0 - beta) * kappa[static_cast<size_t>(pn)] + beta * kappa[static_cast<size_t>(nb)];
            const double gx_f = dot(grav, mesh.fcenter(f));

            // Discrete balanced face force jump delta_p_eq = p_other - p_i
            const double dp_eq = (cfg.enable_csf ? (cfg.sigma * kap_f * (alpha[so] - alpha[si])) : 0.0)
                               - gx_f * (rho[so] - rho[si]);
            diag += coeff;
            pmat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -coeff;
            rhs_i -= coeff * dp_eq;
        }
        pmat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag, 1e-30);
        prhs[si] = rhs_i;
    }

    // Anchor p_ref at the cell with maximum diagonal (lightest phase -> eliminates 1000:1 gauge ill-conditioning)
    int64_t anchor = 0;
    double max_diag = -1.0;
    for (int64_t i = 0; i < nc; ++i) {
        const double d = pmat.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(i)])];
        if (d > max_diag) {
            max_diag = d;
            anchor = i;
        }
    }
    const int r0 = pmat.row[static_cast<size_t>(anchor)];
    const int r1 = pmat.row[static_cast<size_t>(anchor + 1)];
    for (int k = r0; k < r1; ++k) pmat.val[static_cast<size_t>(k)] = 0.0;
    pmat.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(anchor)])] = 1.0;
    prhs[static_cast<size_t>(anchor)] = cfg.p_ref;
    for (int64_t i = 0; i < nc; ++i) {
        if (i == anchor) continue;
        const int ir0 = pmat.row[static_cast<size_t>(i)];
        const int ir1 = pmat.row[static_cast<size_t>(i + 1)];
        for (int k = ir0; k < ir1; ++k) {
            if (pmat.col[static_cast<size_t>(k)] == static_cast<int>(anchor)) {
                prhs[static_cast<size_t>(i)] -= pmat.val[static_cast<size_t>(k)] * cfg.p_ref;
                pmat.val[static_cast<size_t>(k)] = 0.0;
            }
        }
    }

    const auto sol = linear::solve_pressure_system(pmat, prhs, 0, 1e-15, 600);
    p_rgh = sol.x;

    // Pure-FP64 face-difference defect-correction Jacobi-PCG polish (eliminates A_diag*p cancellation on 1000:1 rho jumps)
    {
        const size_t n = static_cast<size_t>(nc);
        std::vector<double> inv_d(n, 1.0);
        for (size_t i = 0; i < n; ++i) {
            const double d = pmat.val[static_cast<size_t>(sp.diag_pos[i])];
            inv_d[i] = (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0;
        }
        std::vector<double> r(n), z(n), p_dir(n), ap(n);
        auto compute_face_residual = [&](const std::vector<double>& p_cur, std::vector<double>& r_out) {
            std::fill(r_out.begin(), r_out.end(), 0.0);
            for (int64_t f = 0; f < mesh.n_faces; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                const double beta = mesh.faces.beta[sf];
                const double rho_f = (1.0 - beta) * rho[spn] + beta * rho[snb];
                const double coeff = mesh.faces.alpha[sf] / std::max(rho_f, 1e-30);
                const double kap_f = (1.0 - beta) * kappa[spn] + beta * kappa[snb];
                const double gx_f = dot(grav, mesh.fcenter(f));
                const double dp_eq = (cfg.enable_csf ? (cfg.sigma * kap_f * (alpha[snb] - alpha[spn])) : 0.0)
                                   - gx_f * (rho[snb] - rho[spn]);
                const double flux = coeff * ((p_cur[snb] - p_cur[spn]) - dp_eq);
                if (pn != anchor) r_out[spn] += flux;
                if (nb != anchor) r_out[snb] -= flux;
            }
            r_out[static_cast<size_t>(anchor)] = cfg.p_ref - p_cur[static_cast<size_t>(anchor)];
        };

        const double z_tol = 1e-14;
        for (int outer = 0; outer < 3; ++outer) {
            compute_face_residual(p_rgh, r);
            double rz = 0.0, z2 = 0.0;
            for (size_t i = 0; i < n; ++i) {
                z[i] = inv_d[i] * r[i];
                p_dir[i] = z[i];
                rz += r[i] * z[i];
                z2 += z[i] * z[i];
            }
            if (std::sqrt(z2) <= z_tol || rz <= 1e-300) break;
            for (int it = 0; it < 600 && rz > 1e-300; ++it) {
                pmat.multiply_into(p_dir, ap);
                double pap = 0.0;
                for (size_t i = 0; i < n; ++i) pap += p_dir[i] * ap[i];
                if (pap <= 1e-300) break;
                const double alpha_cg = rz / pap;
                double rz_new = 0.0, z2_new = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    p_rgh[i] += alpha_cg * p_dir[i];
                    r[i] -= alpha_cg * ap[i];
                    z[i] = inv_d[i] * r[i];
                    rz_new += r[i] * z[i];
                    z2_new += z[i] * z[i];
                }
                if (std::sqrt(z2_new) <= z_tol) break;
                const double beta_cg = rz_new / rz;
                for (size_t i = 0; i < n; ++i) p_dir[i] = z[i] + beta_cg * p_dir[i];
                rz = rz_new;
            }
        }
    }

    // Optional balanced-force velocity update (residual face imbalance -> parasitic velocity check!)
    if (u_xyz && cfg.dt > 0.0) {
        for (int64_t i = 0; i < nc; ++i) {
            const size_t si = static_cast<size_t>(i);
            Vec3 net_f{};
            int64_t cr0 = 0, cr1 = 0;
            mesh.cell_faces.row_bounds(i, cr0, cr1);
            for (int64_t k = cr0; k < cr1; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const int64_t f = mesh.cell_faces.faces[sk];
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const int64_t other = (pn == i) ? nb : pn;
                if (other < 0) continue;

                const size_t so = static_cast<size_t>(other);
                const double beta = mesh.faces.beta[sf];
                const double kap_f = (1.0 - beta) * kappa[static_cast<size_t>(pn)] + beta * kappa[static_cast<size_t>(nb)];
                const double gx_f = dot(grav, mesh.fcenter(f));
                const double dp_eq = (cfg.enable_csf ? (cfg.sigma * kap_f * (alpha[so] - alpha[si])) : 0.0)
                                   - gx_f * (rho[so] - rho[si]);
                const double dp_imb = (p_rgh[so] - p_rgh[si]) - dp_eq;
                const double d_len = std::max(norm(mesh.cell(other) - mesh.cell(i)), 1e-30);
                const Vec3 s_out = mesh.farea(f) * static_cast<double>(mesh.cell_faces.signs[sk]);
                net_f -= s_out * (dp_imb / d_len);
            }
            const double fac = cfg.dt / std::max(rho[si] * mesh.volume[si], 1e-30);
            (*u_xyz)[3 * si + 0] += fac * net_f.x;
            (*u_xyz)[3 * si + 1] += fac * net_f.y;
            (*u_xyz)[3 * si + 2] += fac * net_f.z;
        }
    }
}

} // namespace cfd_solver::vof
