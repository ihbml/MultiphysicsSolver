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

inline double log_cosh_diff_stable(double a, double b) noexcept {
    const double aa = std::abs(a), ab = std::abs(b);
    return (aa - ab) + std::log1p(std::exp(-2.0 * aa)) - std::log1p(std::exp(-2.0 * ab));
}

// 1D/3D THINC face reconstruction along donor cell normal with safeguarded analytical offset
inline double thinc_donor_face_alpha(
    double alpha_d, double beta, const Vec3& n_hat, const Vec3& dx_face, double h_cell, double un_dt_over_h
) noexcept {
    if (alpha_d <= 1e-10) return 0.0;
    if (alpha_d >= 1.0 - 1e-10) return 1.0;
    const double sinh_a = std::sinh(beta * alpha_d), sinh_1a = std::sinh(beta * (1.0 - alpha_d));
    const double d_off = (sinh_a > 1e-30 && sinh_1a > 1e-30) ? (0.5 / beta) * std::log(sinh_a / sinh_1a) : 0.0;
    const double xi_f = std::clamp(dot(dx_face, n_hat) / std::max(h_cell, 1e-30), -0.5, 0.5);
    const double ds = -un_dt_over_h;
    if (std::abs(ds) < 1e-12) return std::clamp(0.5 * (1.0 + std::tanh(beta * (xi_f + d_off))), 0.0, 1.0);
    return std::clamp(0.5 + 0.5 * log_cosh_diff_stable(beta * (xi_f + d_off), beta * (xi_f + ds + d_off)) / (beta * (-ds)), 0.0, 1.0);
}

inline double compute_max_alpha_courant(
    const FvmMeshLayout& mesh, const double* face_vol_flux, double dt, int32_t n_patches, const SolverPatchBcC* patches
) noexcept {
    if (!face_vol_flux || dt <= 0.0) return 0.0;
    double co_max = 0.0;
    for (int64_t i = 0; i < mesh.n_cells; ++i) {
        double out_flux = 0.0, abs_flux = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k), sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
            if (mesh.faces.neighbor[sf] < 0) {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi < 0 || !patches || pi >= n_patches) continue;
                const auto bt = patches[pi].bc_type;
                if (bt != BC_INLET_VELOCITY && bt != BC_OUTLET_PRESSURE) continue;
            }
            const double mf = static_cast<double>(mesh.cell_faces.signs[sk]) * face_vol_flux[mesh.faces.orig_face_id[sf]];
            abs_flux += std::abs(mf);
            if (mf > 0.0) out_flux += mf;
        }
        co_max = std::max(co_max, dt * std::max(out_flux, 0.5 * abs_flux) / std::max(mesh.volume[static_cast<size_t>(i)], 1e-30));
    }
    return co_max;
}

struct VofAdvectStats {
    double max_co = 0.0;
    int32_t n_subcycles = 1;
};

// Extended THINC/QQ + Multi-Pass MULES: boundary BCs, cAlpha compression, maxAlphaCo sub-cycling, exact alpha_phi_out
inline VofAdvectStats advect_vof_thinc_mules_ex(
    const FvmMeshLayout& mesh, const double* face_vol_flux, double dt, double thinc_beta,
    int32_t adv_mode, int32_t mules_iters, std::vector<double>& alpha,
    int32_t n_patches = 0, const SolverPatchBcC* patches = nullptr,
    const double* patch_alpha_inlet = nullptr, double max_alpha_co = 0.25,
    double c_alpha = 0.0, double* alpha_phi_out = nullptr
) {
    VofAdvectStats stats;
    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    if (alpha_phi_out) std::fill(alpha_phi_out, alpha_phi_out + nf, 0.0);
    if (dt <= 0.0 || !face_vol_flux) return stats;

    const double target_co = (max_alpha_co > 0.0) ? max_alpha_co : 0.25;
    const double co_max = compute_max_alpha_courant(mesh, face_vol_flux, dt, n_patches, patches);
    const int n_sub = (co_max > target_co) ? std::clamp(static_cast<int>(std::ceil(co_max / target_co)), 1, 64) : 1;
    const double dt_sub = dt / static_cast<double>(n_sub), sub_w = 1.0 / static_cast<double>(n_sub);
    stats = {co_max, n_sub};

    auto neumann_bc = [](int64_t, double v, double& ov) -> ops::ScalarBcKind { ov = v; return ops::ScalarBcKind::empty; };
    const int n_passes = std::clamp(mules_iters > 0 ? mules_iters : 3, 1, 10);
    const size_t ncs = static_cast<size_t>(nc), nfs = static_cast<size_t>(nf);
    std::vector<Vec3> n_cell(ncs, Vec3{1.0, 0.0, 0.0});
    std::vector<double> h_cell(ncs, 1.0), alpha_low(ncs), div_phi(ncs), p_plus(ncs), p_minus(ncs), r_plus(ncs), r_minus(ncs);
    std::vector<double> anti_flux(nfs), lambda_f(nfs);
    double h_avg = 0.0;
    for (size_t i = 0; i < ncs; ++i) { h_cell[i] = std::cbrt(std::max(mesh.volume[i], 1e-30)); h_avg += h_cell[i]; }
    const double grad_eps = 1e-8 / std::max(h_avg / static_cast<double>(std::max<int64_t>(nc, 1)), 1e-30);

    for (int sub = 0; sub < n_sub; ++sub) {
        const std::vector<Vec3> grad_a = ops::compute_gradients_wls(mesh, alpha, neumann_bc);
        for (size_t i = 0; i < ncs; ++i) {
            const double gn = norm(grad_a[i]);
            n_cell[i] = (gn > 1e-14) ? (grad_a[i] * (1.0 / gn)) : Vec3{1.0, 0.0, 0.0};
        }
        alpha_low = alpha;
        std::fill(div_phi.begin(), div_phi.end(), 0.0);
        std::fill(anti_flux.begin(), anti_flux.end(), 0.0);
        std::fill(lambda_f.begin(), lambda_f.end(), 1.0);

        for (int64_t f = 0; f < nf; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const int64_t orig_f = mesh.faces.orig_face_id[sf];
            const double phi = face_vol_flux[orig_f];
            const size_t spn = static_cast<size_t>(pn);
            if (nb < 0) {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi < 0 || !patches || pi >= n_patches) continue;
                const auto bt = patches[pi].bc_type;
                if (bt != BC_INLET_VELOCITY && bt != BC_OUTLET_PRESSURE) continue;
                double a_bc = alpha[spn];
                if (bt == BC_INLET_VELOCITY) a_bc = patch_alpha_inlet ? std::clamp(patch_alpha_inlet[pi], 0.0, 1.0) : 1.0;
                else if (patch_alpha_inlet && phi < 0.0) a_bc = std::clamp(patch_alpha_inlet[pi], 0.0, 1.0);
                const double fl_low = phi * ((phi >= 0.0) ? alpha[spn] : a_bc);
                div_phi[spn] += phi;
                alpha_low[spn] -= (dt_sub * fl_low) / std::max(mesh.volume[spn], 1e-30);
                if (alpha_phi_out) alpha_phi_out[orig_f] += fl_low * sub_w;
                continue;
            }
            const size_t snb = static_cast<size_t>(nb);
            div_phi[spn] += phi; div_phi[snb] -= phi;
            const double a_upw = (phi >= 0.0) ? alpha[spn] : alpha[snb];
            const double fl_low = phi * a_upw;
            alpha_low[spn] -= (dt_sub * fl_low) / std::max(mesh.volume[spn], 1e-30);
            alpha_low[snb] += (dt_sub * fl_low) / std::max(mesh.volume[snb], 1e-30);
            if (alpha_phi_out) alpha_phi_out[orig_f] += fl_low * sub_w;

            const double beta = mesh.faces.beta[sf];
            double a_high = a_upw;
            if (adv_mode == VOF_ADV_THINC_QQ_MULES) {
                const int64_t donor = (phi >= 0.0) ? pn : nb;
                const size_t sd = static_cast<size_t>(donor);
                const double area = std::max(mesh.faces.area_mag[sf], 1e-30);
                const double un_dt_h = (std::abs(phi) / area) * dt_sub / std::max(h_cell[sd], 1e-30);
                const Vec3 n_out = (phi >= 0.0) ? (mesh.farea(f) / area) : (mesh.farea(f) * (-1.0 / area));
                a_high = thinc_donor_face_alpha(alpha[sd], thinc_beta, n_cell[sd], mesh.fcenter(f) - mesh.cell(donor), h_cell[sd], un_dt_h * dot(n_out, n_cell[sd]));
            } else {
                a_high = (1.0 - beta) * alpha[spn] + beta * alpha[snb];
            }
            double af_val = phi * (a_high - a_upw);
            if (c_alpha > 0.0) {
                const double area = std::max(mesh.faces.area_mag[sf], 1e-30);
                const Vec3 gf = grad_a[spn] * (1.0 - beta) + grad_a[snb] * beta;
                const double phi_r = c_alpha * (std::abs(phi) / area) * dot(gf / (norm(gf) + grad_eps), mesh.farea(f));
                const double a_f = std::clamp((1.0 - beta) * alpha[spn] + beta * alpha[snb], 0.0, 1.0);
                af_val += phi_r * a_f * (1.0 - a_f);
            }
            anti_flux[sf] = af_val;
        }
        for (size_t i = 0; i < ncs; ++i) {
            alpha_low[i] = std::clamp(alpha_low[i] + (dt_sub * alpha[i] * div_phi[i]) / std::max(mesh.volume[i], 1e-30), 0.0, 1.0);
        }
        alpha = alpha_low;
        for (int pass = 0; pass < n_passes; ++pass) {
            std::fill(p_plus.begin(), p_plus.end(), 0.0);
            std::fill(p_minus.begin(), p_minus.end(), 0.0);
            for (int64_t f = 0; f < nf; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const double rem = lambda_f[sf] * anti_flux[sf];
                if (rem > 0.0) { p_minus[static_cast<size_t>(pn)] += rem; p_plus[static_cast<size_t>(nb)] += rem; }
                else if (rem < 0.0) { p_plus[static_cast<size_t>(pn)] -= rem; p_minus[static_cast<size_t>(nb)] -= rem; }
            }
            for (size_t i = 0; i < ncs; ++i) {
                const double vp = mesh.volume[i] / dt_sub;
                r_plus[i] = (p_plus[i] > 1e-30) ? std::min(1.0, std::max(0.0, (1.0 - alpha[i]) * vp) / p_plus[i]) : 1.0;
                r_minus[i] = (p_minus[i] > 1e-30) ? std::min(1.0, std::max(0.0, alpha[i] * vp) / p_minus[i]) : 1.0;
            }
            for (int64_t f = 0; f < nf; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                if (nb < 0) continue;
                const double rem = lambda_f[sf] * anti_flux[sf];
                if (std::abs(rem) < 1e-30) continue;
                const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
                const double frac = (rem > 0.0) ? std::min(r_minus[spn], r_plus[snb]) : std::min(r_plus[spn], r_minus[snb]);
                const double fl_corr = frac * rem, dvol = dt_sub * fl_corr;
                alpha[spn] -= dvol / std::max(mesh.volume[spn], 1e-30);
                alpha[snb] += dvol / std::max(mesh.volume[snb], 1e-30);
                if (alpha_phi_out) alpha_phi_out[mesh.faces.orig_face_id[sf]] += fl_corr * sub_w;
                lambda_f[sf] *= (1.0 - frac);
            }
        }
    }
    return stats;
}

inline void advect_vof_thinc_mules(
    const FvmMeshLayout& mesh, const double* face_vol_flux, double dt,
    double thinc_beta, int32_t adv_mode, int32_t mules_iters, std::vector<double>& alpha
) {
    (void)advect_vof_thinc_mules_ex(mesh, face_vol_flux, dt, thinc_beta, adv_mode, mules_iters, alpha);
}

// Consistent face curvature interpolation (avoids averaging valid interface kappa with pure-phase 0)
inline double face_interp_kappa(
    int64_t pn, int64_t nb, double beta, const std::vector<double>& alpha,
    const std::vector<double>& kappa, const std::vector<uint8_t>* has_kappa = nullptr
) noexcept {
    const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
    const bool hp = has_kappa ? ((*has_kappa)[spn] != 0) : (kappa[spn] != 0.0);
    const bool hn = has_kappa ? ((*has_kappa)[snb] != 0) : (kappa[snb] != 0.0);
    if (hp && !hn) return kappa[spn];
    if (!hp && hn) return kappa[snb];
    if (!hp && !hn) return 0.0;
    const double ap = std::clamp(alpha[spn], 0.0, 1.0), an = std::clamp(alpha[snb], 0.0, 1.0);
    const double wp = (1.0 - beta) * std::max(ap * (1.0 - ap), 1e-6), wn = beta * std::max(an * (1.0 - an), 1e-6);
    return (wp * kappa[spn] + wn * kappa[snb]) / (wp + wn);
}

// Structured 2D rectilinear slab detector for Height-Function (3x7 / 3x9) curvature
struct HFGrid2D {
    bool valid = false;
    int ax_u = 0, ax_v = 1, nx = 0, ny = 0;
    std::vector<double> u_c, v_c, du, dv;
    std::vector<int64_t> ij_to_cell;
    std::vector<int> cell_i, cell_j;
    static double comp(const Vec3& p, int ax) noexcept { return (ax == 0) ? p.x : ((ax == 1) ? p.y : p.z); }
};

inline HFGrid2D build_hf_grid_2d(const FvmMeshLayout& mesh) {
    HFGrid2D g;
    const int64_t nc = mesh.n_cells;
    if (nc < 25) return g;
    auto extract_unique = [&](int ax, std::vector<double>& uniq) {
        uniq.resize(static_cast<size_t>(nc));
        for (int64_t i = 0; i < nc; ++i) uniq[static_cast<size_t>(i)] = HFGrid2D::comp(mesh.cell(i), ax);
        std::sort(uniq.begin(), uniq.end());
        const double tol = 1e-6 * std::max(uniq.back() - uniq.front(), 1e-6);
        size_t w = 1;
        for (size_t r = 1; r < uniq.size(); ++r) if (uniq[r] - uniq[w - 1] > tol) uniq[w++] = uniq[r];
        uniq.resize(w);
    };
    std::vector<double> ux, uy, uz;
    extract_unique(0, ux); extract_unique(1, uy); extract_unique(2, uz);
    if ((ux.size() == 1 ? 1 : 0) + (uy.size() == 1 ? 1 : 0) + (uz.size() == 1 ? 1 : 0) != 1) return g;
    if (uz.size() == 1) { g.ax_u = 0; g.ax_v = 1; g.u_c = std::move(ux); g.v_c = std::move(uy); }
    else if (uy.size() == 1) { g.ax_u = 0; g.ax_v = 2; g.u_c = std::move(ux); g.v_c = std::move(uz); }
    else { g.ax_u = 1; g.ax_v = 2; g.u_c = std::move(uy); g.v_c = std::move(uz); }

    g.nx = static_cast<int>(g.u_c.size()); g.ny = static_cast<int>(g.v_c.size());
    if (g.nx < 5 || g.ny < 5 || static_cast<int64_t>(g.nx) * g.ny != nc) return g;
    const size_t ncs = static_cast<size_t>(nc);
    g.ij_to_cell.assign(ncs, -1); g.cell_i.assign(ncs, -1); g.cell_j.assign(ncs, -1);
    g.du.assign(static_cast<size_t>(g.nx), 0.0); g.dv.assign(static_cast<size_t>(g.ny), 0.0);

    for (int64_t c = 0; c < nc; ++c) {
        const Vec3 p = mesh.cell(c);
        const double cu = HFGrid2D::comp(p, g.ax_u), cv = HFGrid2D::comp(p, g.ax_v);
        int ii = std::min(g.nx - 1, static_cast<int>(std::lower_bound(g.u_c.begin(), g.u_c.end(), cu) - g.u_c.begin()));
        int jj = std::min(g.ny - 1, static_cast<int>(std::lower_bound(g.v_c.begin(), g.v_c.end(), cv) - g.v_c.begin()));
        if (ii > 0 && std::abs(cu - g.u_c[static_cast<size_t>(ii - 1)]) < std::abs(cu - g.u_c[static_cast<size_t>(ii)])) --ii;
        if (jj > 0 && std::abs(cv - g.v_c[static_cast<size_t>(jj - 1)]) < std::abs(cv - g.v_c[static_cast<size_t>(jj)])) --jj;
        const size_t slot = static_cast<size_t>(jj) * g.nx + ii;
        if (g.ij_to_cell[slot] >= 0) return g;
        g.ij_to_cell[slot] = c; g.cell_i[static_cast<size_t>(c)] = ii; g.cell_j[static_cast<size_t>(c)] = jj;

        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(c, r0, r1);
        double umin = 1e30, umax = -1e30, vmin = 1e30, vmax = -1e30;
        for (int64_t k = r0; k < r1; ++k) {
            const Vec3 fc = mesh.fcenter(mesh.cell_faces.faces[static_cast<size_t>(k)]);
            const double fu = HFGrid2D::comp(fc, g.ax_u), fv = HFGrid2D::comp(fc, g.ax_v);
            umin = std::min(umin, fu); umax = std::max(umax, fu); vmin = std::min(vmin, fv); vmax = std::max(vmax, fv);
        }
        if (!(umax - umin > 1e-12) || !(vmax - vmin > 1e-12)) return g;
        if (g.du[static_cast<size_t>(ii)] == 0.0) g.du[static_cast<size_t>(ii)] = umax - umin;
        if (g.dv[static_cast<size_t>(jj)] == 0.0) g.dv[static_cast<size_t>(jj)] = vmax - vmin;
    }
    for (int i = 0; i < g.nx; ++i) {
        if (g.du[static_cast<size_t>(i)] <= 1e-12) return g;
        if (i > 0) {
            const double exp = 0.5 * (g.du[static_cast<size_t>(i - 1)] + g.du[static_cast<size_t>(i)]);
            if (std::abs((g.u_c[static_cast<size_t>(i)] - g.u_c[static_cast<size_t>(i - 1)]) - exp) > 1e-3 * exp) return g;
        }
    }
    for (int j = 0; j < g.ny; ++j) {
        if (g.dv[static_cast<size_t>(j)] <= 1e-12) return g;
        if (j > 0) {
            const double exp = 0.5 * (g.dv[static_cast<size_t>(j - 1)] + g.dv[static_cast<size_t>(j)]);
            if (std::abs((g.v_c[static_cast<size_t>(j)] - g.v_c[static_cast<size_t>(j - 1)]) - exp) > 1e-3 * exp) return g;
        }
    }
    g.valid = true;
    return g;
}

inline bool eval_hf_column_2d(
    const HFGrid2D& g, const std::vector<double>& alpha, int i0, int j0, bool along_v, int half_h, double& kappa_out
) noexcept {
    const int nt = along_v ? g.nx : g.ny, nn = along_v ? g.ny : g.nx;
    const int t0 = along_v ? i0 : j0, n0 = along_v ? j0 : i0;
    const auto &tc_arr = along_v ? g.u_c : g.v_c, &dt_arr = along_v ? g.du : g.dv, &dn_arr = along_v ? g.dv : g.du;
    auto sample_a = [&](int t, int n) -> double {
        const int tt = std::clamp(t, 0, nt - 1), nc_c = std::clamp(n, 0, nn - 1);
        const int64_t cid = along_v ? g.ij_to_cell[static_cast<size_t>(nc_c) * g.nx + tt]
                                    : g.ij_to_cell[static_cast<size_t>(tt) * g.nx + nc_c];
        return std::clamp(alpha[static_cast<size_t>(cid)], 0.0, 1.0);
    };
    double H[3]{0.0, 0.0, 0.0};
    int dir_ref = 0;
    for (int col = -1; col <= 1; ++col) {
        const int t = t0 + col;
        const double a_lo = sample_a(t, n0 - half_h), a_hi = sample_a(t, n0 + half_h);
        const int dir = (a_lo < 0.05 && a_hi > 0.95) ? 1 : ((a_lo > 0.95 && a_hi < 0.05) ? -1 : 0);
        if (dir == 0 || (col > -1 && dir != dir_ref)) return false;
        dir_ref = dir;
        double prev = a_lo, hsum = 0.0;
        for (int r = -half_h; r <= half_h; ++r) {
            const double av = sample_a(t, n0 + r);
            if (r > -half_h && dir * (av - prev) < -0.05) return false;
            prev = av;
            hsum += av * dn_arr[static_cast<size_t>(std::clamp(n0 + r, 0, nn - 1))];
        }
        H[col + 1] = hsum;
    }
    const double hL = (t0 - 1 >= 0) ? (tc_arr[static_cast<size_t>(t0 - 1)] - tc_arr[static_cast<size_t>(t0)]) : -dt_arr[static_cast<size_t>(t0)];
    const double hR = (t0 + 1 < nt) ? (tc_arr[static_cast<size_t>(t0 + 1)] - tc_arr[static_cast<size_t>(t0)]) : dt_arr[static_cast<size_t>(t0)];
    const double denom_lr = hL * hR;
    if (std::abs(denom_lr) < 1e-30 || std::abs(hL - hR) < 1e-30) return false;
    const double Hp = H[0] * (-hR / (hL * (hL - hR))) + H[1] * (-(hL + hR) / denom_lr) + H[2] * (-hL / (hR * (hR - hL)));
    const double Hpp = 2.0 * (H[0] / (hL * (hL - hR)) + H[1] / denom_lr + H[2] / (hR * (hR - hL)));
    const double k_hf = -Hpp / std::pow(1.0 + Hp * Hp, 1.5);
    if (!std::isfinite(k_hf)) return false;
    const double k_max = 2.0 / std::max(std::min(dt_arr[static_cast<size_t>(t0)], dn_arr[static_cast<size_t>(n0)]), 1e-12);
    kappa_out = std::clamp(k_hf, -k_max, k_max);
    return true;
}

inline bool solve_7x7_reg(double A[7][7], double b[7], double x[7], int dim) noexcept {
    double tr = 0.0;
    for (int i = 0; i < dim; ++i) tr += std::abs(A[i][i]);
    const double reg = 1e-12 * std::max(tr / std::max(dim, 1), 1e-30);
    for (int i = 0; i < dim; ++i) A[i][i] += reg;
    for (int k = 0; k < dim; ++k) {
        int piv = k;
        for (int r = k + 1; r < dim; ++r) if (std::abs(A[r][k]) > std::abs(A[piv][k])) piv = r;
        if (std::abs(A[piv][k]) < 1e-28) return false;
        if (piv != k) { for (int c = k; c < dim; ++c) std::swap(A[k][c], A[piv][c]); std::swap(b[k], b[piv]); }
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

// Unified 2D Height-Function (3x7 / 3x9) + 3D 7-Term Quartic-Paraboloid + smoothed k_div fallback
inline std::vector<double> compute_csf_curvature(
    const FvmMeshLayout& mesh, const std::vector<double>& alpha,
    const HFGrid2D* cached_grid = nullptr, std::vector<uint8_t>* has_kappa_out = nullptr
) {
    const int64_t nc = mesh.n_cells;
    const size_t ncs = static_cast<size_t>(nc);
    auto neumann_bc = [](int64_t, double v, double& ov) -> ops::ScalarBcKind { ov = v; return ops::ScalarBcKind::empty; };
    std::vector<double> a_sm = alpha;
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<double> next(ncs, 0.0);
        for (int64_t i = 0; i < nc; ++i) {
            const size_t si = static_cast<size_t>(i);
            double num = 2.0 * a_sm[si] * mesh.volume[si], den = 2.0 * mesh.volume[si];
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                const int64_t other = (mesh.faces.owner[sf] == i) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                if (other >= 0) { num += a_sm[static_cast<size_t>(other)] * mesh.volume[static_cast<size_t>(other)]; den += mesh.volume[static_cast<size_t>(other)]; }
            }
            next[si] = num / std::max(den, 1e-30);
        }
        a_sm.swap(next);
    }
    const std::vector<Vec3> grad_s = ops::compute_gradients_wls(mesh, a_sm, neumann_bc);
    std::vector<Vec3> n_hat(ncs), anchor(ncs);
    std::vector<uint8_t> has_n(ncs, 0), is_iface(ncs, 0), is_core(ncs, 0), has_k(ncs, 0);
    std::vector<double> kappa(ncs, 0.0);
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double gn = norm(grad_s[si]);
        if (gn <= 1e-12) continue;
        has_n[si] = 1;
        n_hat[si] = grad_s[si] * (-1.0 / gn);
        if (alpha[si] > 1e-4 && alpha[si] < 1.0 - 1e-4) is_iface[si] = 1;
        if (a_sm[si] > 0.05 && a_sm[si] < 0.95) {
            is_iface[si] = 1;
            if (a_sm[si] > 0.30 && a_sm[si] < 0.70) {
                is_core[si] = 1;
                const double h_i = std::cbrt(std::max(mesh.volume[si], 1e-30));
                anchor[si] = mesh.cell(i) + n_hat[si] * std::clamp((a_sm[si] - 0.5) / gn, -0.5 * h_i, 0.5 * h_i);
            }
        }
    }

    HFGrid2D local_grid;
    const HFGrid2D* gptr = cached_grid ? cached_grid : &(local_grid = build_hf_grid_2d(mesh));
    if (gptr->valid) {
        const HFGrid2D& g = *gptr;
        std::vector<uint8_t> has_hf(ncs, 0);
        std::vector<double> k_hf(ncs, 0.0);
        for (size_t sc = 0; sc < ncs; ++sc) {
            if (!is_iface[sc]) continue;
            const int ii = g.cell_i[sc], jj = g.cell_j[sc];
            const bool pv = std::abs(HFGrid2D::comp(n_hat[sc], g.ax_v)) >= std::abs(HFGrid2D::comp(n_hat[sc], g.ax_u));
            double kv = 0.0;
            bool ok = eval_hf_column_2d(g, alpha, ii, jj, pv, 3, kv) || eval_hf_column_2d(g, alpha, ii, jj, pv, 4, kv)
                   || eval_hf_column_2d(g, alpha, ii, jj, !pv, 3, kv) || eval_hf_column_2d(g, alpha, ii, jj, !pv, 4, kv);
            if (ok) { has_hf[sc] = 1; k_hf[sc] = kv; kappa[sc] = kv; has_k[sc] = 1; }
        }
        for (int64_t c = 0; c < nc; ++c) {
            const size_t sc = static_cast<size_t>(c);
            if (has_hf[sc]) continue;
            bool near_jump = is_iface[sc] != 0;
            if (!near_jump) {
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(c, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
                    const int64_t o = (mesh.faces.owner[sf] == c) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
                    if (o >= 0 && std::abs(alpha[static_cast<size_t>(o)] - alpha[sc]) > 1e-4) { near_jump = true; break; }
                }
            }
            if (!near_jump) continue;
            double wsum = 0.0, kwsum = 0.0;
            const int ii = g.cell_i[sc], jj = g.cell_j[sc];
            for (int dj = -2; dj <= 2; ++dj) {
                const int nj = jj + dj;
                if (nj < 0 || nj >= g.ny) continue;
                for (int di = -2; di <= 2; ++di) {
                    const int ni = ii + di;
                    if (ni < 0 || ni >= g.nx || (di == 0 && dj == 0)) continue;
                    const size_t snc = static_cast<size_t>(g.ij_to_cell[static_cast<size_t>(nj) * g.nx + ni]);
                    if (!has_hf[snc]) continue;
                    const double an = std::clamp(alpha[snc], 0.0, 1.0);
                    const double w = std::max(an * (1.0 - an), 1e-4) / static_cast<double>(di * di + dj * dj);
                    wsum += w; kwsum += w * k_hf[snc];
                }
            }
            if (wsum > 0.0) { kappa[sc] = kwsum / wsum; has_k[sc] = 1; }
        }
    }

    // Fallback: smoothed Gauss divergence (+ 3D 7-term quartic paraboloid for genuine 3D surfaces)
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (!is_iface[si] || has_k[si]) continue;
        double div_n = 0.0;
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            Vec3 nf_vec = n_hat[si];
            if (nb >= 0 && has_n[static_cast<size_t>(pn)] && has_n[static_cast<size_t>(nb)]) {
                const double beta = mesh.faces.beta[sf];
                nf_vec = n_hat[static_cast<size_t>(pn)] * (1.0 - beta) + n_hat[static_cast<size_t>(nb)] * beta;
                const double nmag = norm(nf_vec);
                if (nmag > 1e-12) nf_vec = nf_vec / nmag;
            }
            div_n += dot(nf_vec, mesh.farea(f) * static_cast<double>(mesh.cell_faces.signs[sk]));
        }
        const double h_i = std::cbrt(std::max(mesh.volume[si], 1e-30)), k_cap = 2.0 / std::max(h_i, 1e-12);
        const double k_div = std::clamp(div_n / std::max(mesh.volume[si], 1e-30), -k_cap, k_cap);
        kappa[si] = k_div; has_k[si] = 1;
        if (!is_core[si] || gptr->valid) continue;

        std::vector<int64_t> stencil{i};
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(k)]);
            const int64_t nb = (mesh.faces.owner[sf] == i) ? mesh.faces.neighbor[sf] : mesh.faces.owner[sf];
            if (nb < 0) continue;
            if (is_core[static_cast<size_t>(nb)]) stencil.push_back(nb);
            int64_t nr0 = 0, nr1 = 0;
            mesh.cell_faces.row_bounds(nb, nr0, nr1);
            for (int64_t nk = nr0; nk < nr1; ++nk) {
                const size_t nf2 = static_cast<size_t>(mesh.cell_faces.faces[static_cast<size_t>(nk)]);
                const int64_t nb2 = (mesh.faces.owner[nf2] == nb) ? mesh.faces.neighbor[nf2] : mesh.faces.owner[nf2];
                if (nb2 >= 0 && nb2 != i && is_core[static_cast<size_t>(nb2)]) stencil.push_back(nb2);
            }
        }
        std::sort(stencil.begin(), stencil.end());
        stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());
        if (stencil.size() < 10) continue;
        const Vec3 n = n_hat[si], ref_ax = (std::abs(n.z) < 0.9) ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
        Vec3 t1 = cross_vec(n, ref_ax); t1 = t1 / std::max(norm(t1), 1e-30);
        Vec3 t2 = cross_vec(n, t1);
        double vx = 0.0, vy = 0.0;
        for (int64_t j : stencil) { const Vec3 d = (anchor[static_cast<size_t>(j)] - anchor[si]) / h_i; vx += dot(d, t1) * dot(d, t1); vy += dot(d, t2) * dot(d, t2); }
        if (vx < vy) { std::swap(t1, t2); std::swap(vx, vy); }
        if (vy < 1e-3 * std::max(vx, 1e-12)) continue;
        double ATA[7][7]{}, ATb[7]{}, coeff[7]{};
        for (int64_t j : stencil) {
            const Vec3 d = (anchor[static_cast<size_t>(j)] - anchor[si]) / h_i;
            const double x = dot(d, t1), y = dot(d, t2), z = dot(d, n), r2 = x * x + y * y, w = 1.0 / (1.0 + r2);
            const double row[7]{1.0, x, y, x * x, x * y, y * y, r2 * r2};
            for (int r = 0; r < 7; ++r) { ATb[r] += w * row[r] * z; for (int c = 0; c < 7; ++c) ATA[r][c] += w * row[r] * row[c]; }
        }
        if (solve_7x7_reg(ATA, ATb, coeff, 7)) {
            const double ax = coeff[1], ay = coeff[2], bxx = 2.0 * coeff[3] / h_i, bxy = coeff[4] / h_i, byy = 2.0 * coeff[5] / h_i;
            const double kv = -((1.0 + ay * ay) * bxx - 2.0 * ax * ay * bxy + (1.0 + ax * ax) * byy) / std::pow(1.0 + ax * ax + ay * ay, 1.5);
            if (std::isfinite(kv) && std::abs(kv - k_div) <= std::abs(k_div) + 1e-6) kappa[si] = std::clamp(kv, -k_cap, k_cap);
        }
    }
    if (has_kappa_out) *has_kappa_out = has_k;
    return kappa;
}

inline std::vector<double> compute_quartic_paraboloid_curvature(const FvmMeshLayout& mesh, const std::vector<double>& alpha) {
    return compute_csf_curvature(mesh, alpha);
}

// Balanced-Force CSF + Hydrostatic p_rgh projection (exact discrete force balance on every face)
inline void balanced_force_csf_prgh_projection(
    const FvmMeshLayout& mesh, const linear::SparsityMap& sp, const std::vector<double>& alpha,
    const std::vector<double>& kappa, const SolverVofConfigC& cfg, std::vector<double>& p_rgh,
    std::vector<double>* u_xyz, const std::vector<uint8_t>* has_kappa = nullptr
) {
    const int64_t nc = mesh.n_cells;
    const size_t ncs = static_cast<size_t>(nc);
    const Vec3 grav{cfg.gravity[0], cfg.gravity[1], cfg.gravity[2]};
    std::vector<double> rho(ncs);
    for (size_t i = 0; i < ncs; ++i) { const double a = std::clamp(alpha[i], 0.0, 1.0); rho[i] = a * cfg.rho_l + (1.0 - a) * cfg.rho_g; }

    linear::CSR<double> pmat = sp.create_zero_matrix();
    std::vector<double> prhs(ncs, 0.0);
    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        double diag = 0.0, rhs_i = 0.0;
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
            const double kap_f = face_interp_kappa(pn, nb, beta, alpha, kappa, has_kappa);
            const double dp_eq = (cfg.enable_csf ? (cfg.sigma * kap_f * (alpha[so] - alpha[si])) : 0.0)
                               - dot(grav, mesh.fcenter(f)) * (rho[so] - rho[si]);
            diag += coeff;
            pmat.val[static_cast<size_t>(sp.cell_face_csr_pos[sk])] = -coeff;
            rhs_i -= coeff * dp_eq;
        }
        pmat.val[static_cast<size_t>(sp.diag_pos[si])] = std::max(diag, 1e-30);
        prhs[si] = rhs_i;
    }
    int64_t anchor = 0;
    double max_diag = -1.0;
    for (int64_t i = 0; i < nc; ++i) {
        const double d = pmat.val[static_cast<size_t>(sp.diag_pos[static_cast<size_t>(i)])];
        if (d > max_diag) { max_diag = d; anchor = i; }
    }
    const size_t sa = static_cast<size_t>(anchor);
    for (int k = pmat.row[sa]; k < pmat.row[sa + 1]; ++k) pmat.val[static_cast<size_t>(k)] = 0.0;
    pmat.val[static_cast<size_t>(sp.diag_pos[sa])] = 1.0;
    prhs[sa] = cfg.p_ref;
    for (int64_t i = 0; i < nc; ++i) {
        if (i == anchor) continue;
        for (int k = pmat.row[static_cast<size_t>(i)]; k < pmat.row[static_cast<size_t>(i + 1)]; ++k) {
            if (pmat.col[static_cast<size_t>(k)] == static_cast<int>(anchor)) { prhs[static_cast<size_t>(i)] -= pmat.val[static_cast<size_t>(k)] * cfg.p_ref; pmat.val[static_cast<size_t>(k)] = 0.0; }
        }
    }
    p_rgh = linear::solve_pressure_system(pmat, prhs, 0, 1e-15, 600).x;

    // Pure-FP64 face-difference defect-correction Jacobi-PCG polish (1000:1 cancellation elimination)
    std::vector<double> inv_d(ncs, 1.0), r(ncs), z(ncs), p_dir(ncs), ap(ncs);
    for (size_t i = 0; i < ncs; ++i) { const double d = pmat.val[static_cast<size_t>(sp.diag_pos[i])]; inv_d[i] = (std::abs(d) > 1e-30) ? (1.0 / d) : 1.0; }
    for (int outer = 0; outer < 3; ++outer) {
        std::fill(r.begin(), r.end(), 0.0);
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            if (nb < 0) continue;
            const size_t spn = static_cast<size_t>(pn), snb = static_cast<size_t>(nb);
            const double beta = mesh.faces.beta[sf];
            const double coeff = mesh.faces.alpha[sf] / std::max((1.0 - beta) * rho[spn] + beta * rho[snb], 1e-30);
            const double dp_eq = (cfg.enable_csf ? (cfg.sigma * face_interp_kappa(pn, nb, beta, alpha, kappa, has_kappa) * (alpha[snb] - alpha[spn])) : 0.0)
                               - dot(grav, mesh.fcenter(f)) * (rho[snb] - rho[spn]);
            const double flux = coeff * ((p_rgh[snb] - p_rgh[spn]) - dp_eq);
            if (pn != anchor) r[spn] += flux;
            if (nb != anchor) r[snb] -= flux;
        }
        r[sa] = cfg.p_ref - p_rgh[sa];
        double rz = 0.0, z2 = 0.0;
        for (size_t i = 0; i < ncs; ++i) { z[i] = inv_d[i] * r[i]; p_dir[i] = z[i]; rz += r[i] * z[i]; z2 += z[i] * z[i]; }
        if (std::sqrt(z2) <= 1e-14 || rz <= 1e-300) break;
        for (int it = 0; it < 600 && rz > 1e-300; ++it) {
            pmat.multiply_into(p_dir, ap);
            double pap = 0.0;
            for (size_t i = 0; i < ncs; ++i) pap += p_dir[i] * ap[i];
            if (pap <= 1e-300) break;
            const double acg = rz / pap;
            double rz_n = 0.0, z2_n = 0.0;
            for (size_t i = 0; i < ncs; ++i) { p_rgh[i] += acg * p_dir[i]; r[i] -= acg * ap[i]; z[i] = inv_d[i] * r[i]; rz_n += r[i] * z[i]; z2_n += z[i] * z[i]; }
            if (std::sqrt(z2_n) <= 1e-14) break;
            const double bcg = rz_n / rz;
            for (size_t i = 0; i < ncs; ++i) p_dir[i] = z[i] + bcg * p_dir[i];
            rz = rz_n;
        }
    }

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
                const double dp_eq = (cfg.enable_csf ? (cfg.sigma * face_interp_kappa(pn, nb, beta, alpha, kappa, has_kappa) * (alpha[so] - alpha[si])) : 0.0)
                                   - dot(grav, mesh.fcenter(f)) * (rho[so] - rho[si]);
                const double d_len = std::max(norm(mesh.cell(other) - mesh.cell(i)), 1e-30);
                net_f -= (mesh.farea(f) * static_cast<double>(mesh.cell_faces.signs[sk])) * (((p_rgh[so] - p_rgh[si]) - dp_eq) / d_len);
            }
            const double fac = cfg.dt / std::max(rho[si] * mesh.volume[si], 1e-30);
            (*u_xyz)[3 * si + 0] += fac * net_f.x;
            (*u_xyz)[3 * si + 1] += fac * net_f.y;
            (*u_xyz)[3 * si + 2] += fac * net_f.z;
        }
    }
}

} // namespace cfd_solver::vof
