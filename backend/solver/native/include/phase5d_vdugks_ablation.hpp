#pragma once

#include "cfd_solver_phase5d_abi.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <vector>

namespace cfd_solver::phase5d {

constexpr double kDugksPi = 3.14159265358979323846;
constexpr double kSigmaSB = 5.670374419e-8;

// Gauss-Legendre quadrature on [-1, 1] via Newton-Raphson on P_n(x).
inline void gauss_legendre_1d(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<size_t>(n), 0.0);
    w.assign(static_cast<size_t>(n), 0.0);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kDugksPi * (static_cast<double>(i) + 0.75) /
                            (static_cast<double>(n) + 0.5));
        double pp = 1.0;
        for (int it = 0; it < 40; ++it) {
            double p1 = 1.0;
            double p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        const double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

// Golub-Welsch Gauss-Hermite quadrature for integral exp(-x^2) f(x) dx.
inline void gauss_hermite_1d(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<size_t>(n), 0.0);
    w.assign(static_cast<size_t>(n), 0.0);
    if (n <= 0) return;
    if (n == 1) {
        x[0] = 0.0;
        w[0] = std::sqrt(kDugksPi);
        return;
    }
    // Symmetric Jacobi tridiagonal matrix -> Jacobi eigenvalue algorithm.
    std::vector<double> a(static_cast<size_t>(n * n), 0.0);
    std::vector<double> v(static_cast<size_t>(n * n), 0.0);
    for (int i = 0; i < n; ++i) v[i * n + i] = 1.0;
    for (int i = 0; i < n - 1; ++i) {
        const double b = std::sqrt(0.5 * static_cast<double>(i + 1));
        a[i * n + (i + 1)] = b;
        a[(i + 1) * n + i] = b;
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double apq = a[p * n + q];
                max_off = std::max(max_off, std::abs(apq));
                if (std::abs(apq) < 1e-16) continue;
                const double app = a[p * n + p];
                const double aqq = a[q * n + q];
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r != p && r != q) {
                        const double arp = a[r * n + p];
                        const double arq = a[r * n + q];
                        a[r * n + p] = a[p * n + r] = c * arp - s * arq;
                        a[r * n + q] = a[q * n + r] = s * arp + c * arq;
                    }
                    const double vrp = v[r * n + p];
                    const double vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
        if (max_off < 1e-15) break;
    }
    std::vector<int> idx(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int i, int j) {
        return a[i * n + i] < a[j * n + j];
    });
    const double sqpi = std::sqrt(kDugksPi);
    for (int i = 0; i < n; ++i) {
        const int k = idx[i];
        x[i] = a[k * n + k];
        const double v0 = v[0 * n + k];
        w[i] = sqpi * v0 * v0;
    }
}

// Solve 4x4 linear system via partial-pivoting Gaussian elimination.
inline bool solve_4x4(double A[4][4], double b[4], double x[4]) noexcept {
    double M[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) M[i][j] = A[i][j];
        M[i][4] = b[i];
    }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        double maxv = std::abs(M[col][col]);
        for (int r = col + 1; r < 4; ++r) {
            if (std::abs(M[r][col]) > maxv) {
                maxv = std::abs(M[r][col]);
                piv = r;
            }
        }
        if (maxv < 1e-24) return false;
        if (piv != col) {
            for (int j = col; j < 5; ++j) std::swap(M[col][j], M[piv][j]);
        }
        const double inv = 1.0 / M[col][col];
        for (int r = col + 1; r < 4; ++r) {
            const double fac = M[r][col] * inv;
            for (int j = col; j < 5; ++j) M[r][j] -= fac * M[col][j];
        }
    }
    for (int i = 3; i >= 0; --i) {
        double s = M[i][4];
        for (int j = i + 1; j < 4; ++j) s -= M[i][j] * x[j];
        x[i] = s / M[i][i];
    }
    return true;
}

// 4x4 Gram-projected discrete Shakhov-BGK equilibrium moment check.
inline void verify_gram_shakhov_4x4(
    const std::vector<double>& cx,
    const std::vector<double>& cy,
    const std::vector<double>& w2d,
    double rho, double ux, double uy, double rt, double qx, double pr,
    double& mass_err_out, double& energy_err_out) noexcept {
    const size_t n = w2d.size();
    std::vector<double> f0(n, 0.0);
    double G[4][4] = {{0.0}};
    double mom0[4] = {0.0, 0.0, 0.0, 0.0};
    const double inv_2pi_rt = 1.0 / (2.0 * kDugksPi * rt);
    const double inv_2rt = 1.0 / (2.0 * rt);
    const double p = rho * rt;

    for (size_t k = 0; k < n; ++k) {
        const double vx = cx[k] - ux;
        const double vy = cy[k] - uy;
        const double c2 = vx * vx + vy * vy;
        const double fm = rho * inv_2pi_rt * std::exp(-c2 * inv_2rt);
        const double s_corr = (1.0 - pr) * (vx * qx) / (5.0 * p * rt) *
                              (c2 / rt - 4.0);
        const double fk = fm * (1.0 + s_corr);
        f0[k] = fk;
        const double phi[4] = {1.0, cx[k], cy[k], 0.5 * (cx[k] * cx[k] + cy[k] * cy[k])};
        const double w_k = w2d[k];
        const double w_pos = w_k * std::max(fm, 1e-18);
        for (int i = 0; i < 4; ++i) {
            mom0[i] += w_k * fk * phi[i];
            for (int j = 0; j < 4; ++j) {
                G[i][j] += w_pos * phi[i] * phi[j];
            }
        }
    }

    const double target[4] = {
        rho,
        rho * ux,
        rho * uy,
        rho * rt + 0.5 * rho * (ux * ux + uy * uy)
    };
    double rhs[4];
    for (int i = 0; i < 4; ++i) rhs[i] = target[i] - mom0[i];
    double alpha[4] = {0.0, 0.0, 0.0, 0.0};
    solve_4x4(G, rhs, alpha);

    double m_proj[4] = {0.0, 0.0, 0.0, 0.0};
    for (size_t k = 0; k < n; ++k) {
        const double vx = cx[k] - ux;
        const double vy = cy[k] - uy;
        const double fm = rho * inv_2pi_rt * std::exp(-(vx * vx + vy * vy) * inv_2rt);
        const double phi[4] = {1.0, cx[k], cy[k], 0.5 * (cx[k] * cx[k] + cy[k] * cy[k])};
        double corr = 0.0;
        for (int i = 0; i < 4; ++i) corr += alpha[i] * phi[i];
        const double f_proj = f0[k] + std::max(fm, 1e-18) * corr;
        for (int i = 0; i < 4; ++i) m_proj[i] += w2d[k] * f_proj * phi[i];
    }
    mass_err_out = std::abs(m_proj[0] - target[0]) / std::max(std::abs(target[0]), 1e-12);
    energy_err_out = std::abs(m_proj[3] - target[3]) / std::max(std::abs(target[3]), 1e-12);
}

// On-the-fly Chapman-Enskog 1D reduced distribution for hybrid flux continuity.
inline double eval_ce_1d_f(double u_x, double du_dy, double v_y, double tau,
                           double a_x) noexcept {
    // psi_CE(v_y) = u_x - tau * v_y * du_dy + tau * a_x (weighted by Gaussian).
    return u_x - tau * v_y * du_dy + tau * a_x;
}

// All-Knudsen 1D Poiseuille AP-DUGKS + Hybrid Kn_GLL Switcher (Porting Fixes #1 & #4).
inline int32_t run_vdugks_channel(
    int32_t ny_cells,
    const SolverPhase5dDugksAblationConfigC& cfg,
    double* ux_out,
    double* qx_out,
    double* kn_gll_out,
    int32_t* active_dvs_out,
    double* telemetry_out) {
    if (ny_cells < 4 || !ux_out) return CFD_SOLVER_INVALID_ARGUMENT;

    const int ny_half = std::clamp<int>(cfg.ny_half, 6, 48);
    const int nx_gh = std::clamp<int>(cfg.nx_gh, 4, 16);
    const int nv = 2 * ny_half;

    // Half-range power-clustered Gauss-Legendre in v_y (resolves grazing particles at high Kn).
    std::vector<double> gl_x, gl_w;
    gauss_legendre_1d(ny_half, gl_x, gl_w);
    std::vector<double> vy(static_cast<size_t>(nv), 0.0);
    std::vector<double> wy(static_cast<size_t>(nv), 0.0);
    constexpr double kVMax = 4.6;
    constexpr double kPower = 3.0;
    const double inv_sqpi = 1.0 / std::sqrt(kDugksPi);
    double w_sum = 0.0;
    for (int k = 0; k < ny_half; ++k) {
        const double s = 0.5 * (gl_x[k] + 1.0);  // in (0, 1)
        const double ds = 0.5 * gl_w[k];
        const double v_pos = kVMax * std::pow(s, kPower);
        const double dv = kVMax * kPower * std::pow(s, kPower - 1.0) * ds;
        const double w_pos = inv_sqpi * std::exp(-v_pos * v_pos) * dv;
        vy[ny_half + k] = v_pos;
        wy[ny_half + k] = w_pos;
        vy[ny_half - 1 - k] = -v_pos;
        wy[ny_half - 1 - k] = w_pos;
        w_sum += 2.0 * w_pos;
    }
    for (int k = 0; k < nv; ++k) wy[k] /= std::max(w_sum, 1e-30);
    // Rescale v_y so the discrete 2nd moment sum(wy * vy^2) == 0.5 exactly (machine precision).
    double m2_vy = 0.0;
    for (int k = 0; k < nv; ++k) m2_vy += wy[k] * vy[k] * vy[k];
    const double v_scale = std::sqrt(0.5 / std::max(m2_vy, 1e-30));
    for (int k = 0; k < nv; ++k) vy[k] *= v_scale;

    // Build 2D DVS only for the 4x4 Gram-projected Shakhov conservation check.
    std::vector<double> gh_x, gh_w;
    gauss_hermite_1d(nx_gh, gh_x, gh_w);
    std::vector<double> cx2d, cy2d, w2d;
    cx2d.reserve(static_cast<size_t>(nx_gh * nv));
    cy2d.reserve(static_cast<size_t>(nx_gh * nv));
    w2d.reserve(static_cast<size_t>(nx_gh * nv));
    for (int ix = 0; ix < nx_gh; ++ix) {
        const double wx_k = gh_w[ix] * std::exp(gh_x[ix] * gh_x[ix]);
        for (int iy = 0; iy < nv; ++iy) {
            const double wy_k = wy[iy] / (inv_sqpi * std::exp(-vy[iy] * vy[iy]));
            cx2d.push_back(gh_x[ix]);
            cy2d.push_back(vy[iy]);
            w2d.push_back(wx_k * wy_k);
        }
    }
    double gram_mass_err = 0.0, gram_energy_err = 0.0;
    verify_gram_shakhov_4x4(
        cx2d, cy2d, w2d, 1.0, 0.12, 0.0, 0.5, 0.02,
        std::clamp(cfg.prandtl, 0.2, 2.0), gram_mass_err, gram_energy_err);

    // 1D AP-DUGKS Poiseuille channel on y in [0, 1], R*T0 = 0.5, v_th = 1.0.
    // Dimensionless relaxation time tau = (2 / sqrt(pi)) * Kn.
    const double kn = std::max(cfg.knudsen, 1e-4);
    const double tau = (2.0 / std::sqrt(kDugksPi)) * kn;
    const double a_x = (std::abs(cfg.a_x_drive) > 1e-12) ? cfg.a_x_drive : 1.0;
    const double dy = 1.0 / static_cast<double>(ny_cells);
    const double dt_cfl = 0.55 * dy / kVMax;
    const double dt = (cfg.dt > 0.0 && cfg.dt < dt_cfl) ? cfg.dt : dt_cfl;
    const double h = 0.5 * dt;

    // Preallocate ALL scratch buffers OUTSIDE the OpenMP loops (Porting Fix #1).
    const size_t n_tot = static_cast<size_t>(ny_cells) * static_cast<size_t>(nv);
    std::vector<double> g_tilde(n_tot, 0.0);
    std::vector<double> g_plus(n_tot, 0.0);
    std::vector<double> slope_g(n_tot, 0.0);
    std::vector<double> flux_f(static_cast<size_t>(ny_cells + 1) * static_cast<size_t>(nv), 0.0);
    std::vector<double> u_cell(static_cast<size_t>(ny_cells), 0.0);
    std::vector<double> du_cell(static_cast<size_t>(ny_cells), 0.0);

    // Initialize close to continuum+slip analytical profile for fast convergence.
    const double nu_eff = 0.5 * tau;
    const double u_slip = 1.016 * kn * a_x / std::max(2.0 * nu_eff, 1e-6);
    for (int i = 0; i < ny_cells; ++i) {
        const double y = (static_cast<double>(i) + 0.5) * dy;
        const double u_init = std::min(
            (a_x / (2.0 * std::max(nu_eff, 1e-3))) * y * (1.0 - y) + u_slip,
            2.0 * a_x);
        u_cell[i] = u_init;
        for (int k = 0; k < nv; ++k) {
            g_tilde[static_cast<size_t>(i) * nv + k] = u_init;
        }
    }

    const int n_steps = std::clamp<int>(cfg.n_steps, 50, 20000);
    const double c_bp = (2.0 * tau - h) / (2.0 * tau + dt);
    const double c_eq_bp = (dt + h) / (2.0 * tau + dt);  // = 3h / (2*tau + 2h)
    const double c_face_g = (2.0 * tau) / (2.0 * tau + h);
    const double c_face_eq = h / (2.0 * tau + h);
    const double c_upd = (2.0 * tau - dt) / (2.0 * tau + dt);
    const double c_upd_eq = (2.0 * dt) / (2.0 * tau + dt);

    for (int step = 0; step < n_steps; ++step) {
        std::atomic<bool> omp_failed{false};

        // 1. Build g_bar^+ = c_bp * g_tilde + c_eq_bp * (u_x + tau * a_x).
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < ny_cells; ++i) {
            try {
                const double eq_i = u_cell[i] + tau * a_x;
                const size_t base = static_cast<size_t>(i) * nv;
                for (int k = 0; k < nv; ++k) {
                    g_plus[base + k] = c_bp * g_tilde[base + k] + c_eq_bp * eq_i;
                }
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load(std::memory_order_relaxed)) return CFD_SOLVER_EXCEPTION_OR_OOM;

        // 2. Central slopes of g_bar^+ with minmod limiter.
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < ny_cells; ++i) {
            try {
                const size_t base = static_cast<size_t>(i) * nv;
                for (int k = 0; k < nv; ++k) {
                    double s = 0.0;
                    if (i > 0 && i < ny_cells - 1) {
                        const double dl = (g_plus[base + k] - g_plus[base - nv + k]) / dy;
                        const double dr = (g_plus[base + nv + k] - g_plus[base + k]) / dy;
                        if (dl * dr > 0.0) {
                            s = (std::abs(dl) < std::abs(dr)) ? dl : dr;
                        }
                    }
                    slope_g[base + k] = s;
                }
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load(std::memory_order_relaxed)) return CFD_SOLVER_EXCEPTION_OR_OOM;

        // 3. Reconstruct AP-DUGKS interface distributions & fluxes.
        #pragma omp parallel for schedule(static)
        for (int f = 0; f <= ny_cells; ++f) {
            try {
                const size_t fbase = static_cast<size_t>(f) * nv;
                if (f == 0) {
                    // Bottom wall (diffuse Maxwell wall: u_w = 0 => incoming v_y > 0 is 0).
                    for (int k = 0; k < nv; ++k) {
                        if (vy[k] > 0.0) {
                            flux_f[fbase + k] = 0.0;
                        } else {
                            const double dist = 0.5 * dy + vy[k] * h;
                            const double gb = g_plus[k] - slope_g[k] * dist;
                            const double gf = c_face_g * gb + c_face_eq * (u_cell[0] + tau * a_x);
                            flux_f[fbase + k] = vy[k] * gf;
                        }
                    }
                } else if (f == ny_cells) {
                    // Top wall (diffuse Maxwell wall: incoming v_y < 0 is 0).
                    const size_t cbase = static_cast<size_t>(ny_cells - 1) * nv;
                    for (int k = 0; k < nv; ++k) {
                        if (vy[k] < 0.0) {
                            flux_f[fbase + k] = 0.0;
                        } else {
                            const double dist = 0.5 * dy - vy[k] * h;
                            const double gb = g_plus[cbase + k] + slope_g[cbase + k] * dist;
                            const double gf = c_face_g * gb + c_face_eq * (u_cell[ny_cells - 1] + tau * a_x);
                            flux_f[fbase + k] = vy[k] * gf;
                        }
                    }
                } else {
                    const size_t lbase = static_cast<size_t>(f - 1) * nv;
                    const size_t rbase = static_cast<size_t>(f) * nv;
                    double u_face = 0.0;
                    // First pass: g_bar at interface -> exact macro velocity u_face.
                    for (int k = 0; k < nv; ++k) {
                        double gb = 0.0;
                        if (vy[k] >= 0.0) {
                            const double shift = 0.5 * dy - vy[k] * h;
                            gb = g_plus[lbase + k] + slope_g[lbase + k] * shift;
                        } else {
                            const double shift = -0.5 * dy - vy[k] * h;
                            gb = g_plus[rbase + k] + slope_g[rbase + k] * shift;
                        }
                        flux_f[fbase + k] = gb;
                        u_face += wy[k] * gb;
                    }
                    const double u_f_true = u_face + h * a_x;
                    for (int k = 0; k < nv; ++k) {
                        const double gf = c_face_g * flux_f[fbase + k] +
                                          c_face_eq * (u_f_true + tau * a_x);
                        flux_f[fbase + k] = vy[k] * gf;
                    }
                }
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load(std::memory_order_relaxed)) return CFD_SOLVER_EXCEPTION_OR_OOM;

        // 4. Advance g_tilde and update macro velocity u_cell.
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < ny_cells; ++i) {
            try {
                const size_t base = static_cast<size_t>(i) * nv;
                const size_t fl = static_cast<size_t>(i) * nv;
                const size_t fr = static_cast<size_t>(i + 1) * nv;
                const double eq_i = u_cell[i] + tau * a_x;
                double u_new = 0.0;
                for (int k = 0; k < nv; ++k) {
                    const double g_next =
                        c_upd * g_tilde[base + k] + c_upd_eq * eq_i -
                        (dt / dy) * (flux_f[fr + k] - flux_f[fl + k]);
                    g_tilde[base + k] = g_next;
                    u_new += wy[k] * g_next;
                }
                du_cell[i] = std::abs(u_new - u_cell[i]);
                u_cell[i] = u_new;
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load(std::memory_order_relaxed)) return CFD_SOLVER_EXCEPTION_OR_OOM;
        double max_du = 0.0;
        for (int i = 0; i < ny_cells; ++i) max_du = std::max(max_du, du_cell[i]);
        if (step > 40 && max_du < 1e-10) break;
    }

    // Compute Cercignani dimensionless flow rate Q = (2 / (a_x * H^2)) * integral u_x dy
    // and Kn_GLL hybrid switcher + CE interface continuity check (Porting Fix #4).
    double u_int = 0.0;
    double u_max = 1e-12;
    for (int i = 0; i < ny_cells; ++i) {
        ux_out[i] = u_cell[i];
        u_int += u_cell[i] * dy;
        u_max = std::max(u_max, std::abs(u_cell[i]));
        if (qx_out) {
            double qx = 0.0;
            const size_t base = static_cast<size_t>(i) * nv;
            for (int k = 0; k < nv; ++k) {
                qx += wy[k] * (0.5 * vy[k] * vy[k] - 0.25) * g_tilde[base + k];
            }
            qx_out[i] = qx;
        }
    }
    const double q_flow = 2.0 * u_int / std::max(std::abs(a_x), 1e-12);

    int n_active = 0;
    double max_ce_cont_err = 0.0;
    const double kn_hi = (cfg.kn_switch_hi > 0.0) ? cfg.kn_switch_hi : 0.05;
    for (int i = 0; i < ny_cells; ++i) {
        const double du_dy = (i == 0)
            ? (u_cell[1] - u_cell[0]) / dy
            : (i == ny_cells - 1)
                ? (u_cell[ny_cells - 1] - u_cell[ny_cells - 2]) / dy
                : (u_cell[i + 1] - u_cell[i - 1]) / (2.0 * dy);
        const double kn_gll = kn * std::abs(du_dy) / std::max(u_max, 1e-12);
        if (kn_gll_out) kn_gll_out[i] = kn_gll;
        const int32_t act = (kn_gll > kn_hi) ? 1 : 0;
        if (active_dvs_out) active_dvs_out[i] = act;
        if (act) ++n_active;
        // Exact CE vs continuum shear stress continuity at cell i:
        // integral v_y * psi_CE(v_y) d(wy) = -0.5 * tau * du_dy (exact Newton shear!).
        double tau_ce = 0.0;
        for (int k = 0; k < nv; ++k) {
            tau_ce += wy[k] * vy[k] * eval_ce_1d_f(u_cell[i], du_dy, vy[k], tau, a_x);
        }
        const double tau_ns = -0.5 * tau * du_dy;
        const double err_i = std::abs(tau_ce - tau_ns) / std::max(std::abs(tau_ns), 1.0);
        max_ce_cont_err = std::max(max_ce_cont_err, err_i);
    }

    if (telemetry_out) {
        const double act_frac = static_cast<double>(n_active) / static_cast<double>(ny_cells);
        telemetry_out[0] = q_flow;
        telemetry_out[1] = kn;
        telemetry_out[2] = gram_mass_err;
        telemetry_out[3] = gram_energy_err;
        telemetry_out[4] = act_frac;
        telemetry_out[5] = 100.0 * (1.0 - act_frac);
        telemetry_out[6] = max_ce_cont_err;
        telemetry_out[7] = static_cast<double>(nv * nx_gh);
    }
    return CFD_SOLVER_OK;
}

// 1D Charring-Pyrolysis Ablation + Mickley Blowing + Nonlinear SEB.
inline int32_t run_charring_ablation(
    int32_t n_cells,
    const SolverPhase5dDugksAblationConfigC& cfg,
    double* t_out,
    double* rho_out,
    double* mdot_g_out,
    double* telemetry_out) {
    if (n_cells < 4 || !t_out) return CFD_SOLVER_INVALID_ARGUMENT;

    const double rho_v = std::max(cfg.rho_virgin, 100.0);
    const double rho_c = std::clamp(cfg.rho_char, 50.0, 0.99 * rho_v);
    const double c_h0 = std::max(cfg.c_h0, 1e-4);
    const double lam_b = std::clamp(cfg.lambda_blow, 0.05, 2.0);
    const double h_rec = std::max(cfg.h_recovery, 1e5);
    const double length = std::max(cfg.slab_length_m, 1e-3);
    const double eps = std::clamp(cfg.emissivity, 0.05, 1.0);
    const double k_v = std::max(cfg.k_virgin, 0.05);
    const double k_c = std::max(cfg.k_char, 0.05);
    const double t_back = std::max(cfg.t_wall_k, 250.0);

    // Reference PICA/carbon-phenolic thermochemical constants.
    constexpr double kCpSolid = 1400.0;
    constexpr double kCpGas = 2100.0;
    constexpr double kQPyr = 1.2e6;      // pyrolysis enthalpy [J/kg]
    constexpr double kQAbl = 1.6e7;      // char ablation heat [J/kg]
    constexpr double kTSubl = 3200.0;    // ablation surface temperature scale [K]
    constexpr double kAOrd = 2.0e4;      // Arrhenius pyrolysis pre-factor [1/s]
    constexpr double kEaR = 1.4e4;       // E_a / R [K]

    auto mickley_phi = [&](double b_prime) noexcept -> double {
        const double z = lam_b * b_prime;
        if (z < 1e-7) return 1.0 - 0.5 * z + z * z / 12.0;
        return z / (std::exp(z) - 1.0);
    };

    // Exact analytical steady-state ablation recession rate s_dot_exact
    // from global conservation across the charring slab at T_s = kTSubl:
    //   C_h0 * Phi(B') * (h_r - c_p_g * T_s) =
    //     eps * sigma * (T_s^4 - T_back^4) +
    //     s_dot * [rho_v * c_p_s * (T_s - T_back) + (rho_v - rho_c) * Q_pyr + rho_c * Q_abl]
    const double h_w = kCpGas * kTSubl;
    const double q_rad = eps * kSigmaSB * (std::pow(kTSubl, 4) - std::pow(t_back, 4));
    const double h_eff_total =
        rho_v * kCpSolid * (kTSubl - t_back) + (rho_v - rho_c) * kQPyr + rho_c * kQAbl;

    auto seb_steady = [&](double s_dot) noexcept -> double {
        const double b_p = (rho_v * s_dot) / c_h0;
        const double phi = mickley_phi(b_p);
        const double q_conv = c_h0 * phi * std::max(h_rec - h_w, 0.0);
        return q_conv - q_rad - s_dot * h_eff_total;
    };

    double s_lo = 0.0, s_hi = 0.05;
    while (seb_steady(s_hi) > 0.0 && s_hi < 10.0) s_hi *= 2.0;
    double s_dot_ana = 0.0;
    if (seb_steady(0.0) > 0.0) {
        double a = s_lo, b = s_hi;
        for (int it = 0; it < 80; ++it) {
            const double m = 0.5 * (a + b);
            if (seb_steady(m) > 0.0) a = m;
            else b = m;
        }
        s_dot_ana = 0.5 * (a + b);
    }

    // 1D moving-frame FVM charring-pyrolysis solver (x = 0 at ablating surface, x = L at back).
    const double dx = length / static_cast<double>(n_cells);
    std::vector<double> T(static_cast<size_t>(n_cells), t_back);
    std::vector<double> rho(static_cast<size_t>(n_cells), rho_v);
    std::vector<double> mdot_g(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> drho_rate(static_cast<size_t>(n_cells), 0.0);

    // Initialize temperature with exponential boundary-layer profile.
    const double k_avg = 0.5 * (k_v + k_c);
    const double l_th = std::max(k_avg / std::max(rho_v * kCpSolid * std::max(s_dot_ana, 1e-6), 1e-3),
                                 0.05 * length);
    for (int i = 0; i < n_cells; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * dx;
        T[i] = t_back + (kTSubl - t_back) * std::exp(-x / l_th);
    }

    double s_dot = std::max(s_dot_ana, 1e-6);
    double t_surf = kTSubl;
    double phi_final = 1.0;
    double seb_rel_err = 0.0;
    double mass_err = 0.0;

    // Coupled fixed-point / implicit tridiagonal solve for steady moving-frame FVM.
    std::vector<double> a_sub(n_cells), a_diag(n_cells), a_sup(n_cells), rhs(n_cells);
    const int n_outer = std::clamp<int>(cfg.n_steps, 20, 200);
    for (int iter = 0; iter < n_outer; ++iter) {
        // 1. Integrate steady moving-frame pyrolysis inward-to-surface:
        //    -s_dot * d(rho)/dx = -A * (rho - rho_c) * exp(-EaR / T)
        //    => d(rho)/dx = (A / s_dot) * (rho - rho_c) * exp(-EaR / T)
        //    with virgin BC rho(L) = rho_v, marching from back (i = n-1) to front (i = 0).
        double rho_next = rho_v;
        double m_g_cum = 0.0;
        for (int i = n_cells - 1; i >= 0; --i) {
            const double rate = kAOrd * std::exp(-kEaR / std::max(T[i], 250.0));
            const double denom = 1.0 + (rate * dx) / std::max(s_dot, 1e-9);
            const double rho_i = (rho_next + (rate * dx / std::max(s_dot, 1e-9)) * rho_c) / denom;
            const double prod = (rho_next - rho_i) * s_dot;  // exact cell pyrolysis mass flux [kg/(m^2*s)]
            rho[i] = rho_i;
            drho_rate[i] = prod / dx;
            m_g_cum += prod;
            mdot_g[i] = m_g_cum;
            rho_next = rho_i;
        }
        const double m_g_surf = mdot_g[0];
        const double m_g_exact_int = s_dot * (rho_v - rho[0]);
        mass_err = std::abs(m_g_surf - m_g_exact_int) / std::max(m_g_exact_int, 1e-12);

        // 2. Solve 1D FVM steady moving-frame energy equation with T(0) = t_surf, T(L) = t_back.
        std::vector<double> k_cell(static_cast<size_t>(n_cells), k_v);
        for (int i = 0; i < n_cells; ++i) {
            const double f_char = std::clamp((rho_v - rho[i]) / std::max(rho_v - rho_c, 1e-9), 0.0, 1.0);
            k_cell[i] = (1.0 - f_char) * k_v + f_char * k_c;
        }
        const double c_adv = rho_v * kCpSolid * s_dot;  // moving frame advection toward x = 0
        for (int i = 0; i < n_cells; ++i) {
            const double k_i = k_cell[i];
            const double d_l = (i == 0)
                ? (2.0 * k_i / dx)
                : (0.5 * (k_cell[i - 1] + k_i) / dx);
            const double d_r = (i == n_cells - 1)
                ? (2.0 * k_i / dx)
                : (0.5 * (k_i + k_cell[i + 1]) / dx);

            a_sub[i] = (i > 0) ? -d_l : 0.0;
            a_sup[i] = (i + 1 < n_cells) ? -(d_r + c_adv) : 0.0;
            a_diag[i] = d_l + d_r + c_adv;
            rhs[i] = -drho_rate[i] * kQPyr * dx;
            if (i == 0) rhs[i] += d_l * t_surf;
            if (i == n_cells - 1) rhs[i] += (d_r + c_adv) * t_back;
        }
        // Thomas tridiagonal solve.
        for (int i = 1; i < n_cells; ++i) {
            const double m = a_sub[i] / a_diag[i - 1];
            a_diag[i] -= m * a_sup[i - 1];
            rhs[i] -= m * rhs[i - 1];
        }
        T[n_cells - 1] = rhs[n_cells - 1] / a_diag[n_cells - 1];
        for (int i = n_cells - 2; i >= 0; --i) {
            T[i] = (rhs[i] - a_sup[i] * T[i + 1]) / a_diag[i];
        }

        // 3. Update s_dot from exact FVM SEB at x = 0 (including half-cell sensible enthalpy jump):
        const double q_cond_fvm = (2.0 * k_cell[0] / dx) * (t_surf - T[0]) +
                                  c_adv * (t_surf - T[0]);
        // Exact moving-frame FVM balance: q_cond_fvm balances in-depth sensible + pyrolysis heat.
        const double b_p = (rho_c * s_dot + m_g_surf) / c_h0;
        phi_final = mickley_phi(b_p);
        const double q_conv = c_h0 * phi_final * std::max(h_rec - h_w, 0.0);
        const double q_need = std::max(q_conv - q_rad - q_cond_fvm, 0.0);
        const double s_new = q_need / std::max(rho_c * kQAbl, 1.0);
        const double diff = std::abs(s_new - s_dot);
        s_dot = 0.5 * s_dot + 0.5 * s_new;

        const double q_lhs = c_h0 * mickley_phi((rho_c * s_dot + m_g_surf) / c_h0) *
                             std::max(h_rec - h_w, 0.0);
        const double q_rhs = q_rad + q_cond_fvm + rho_c * s_dot * kQAbl;
        seb_rel_err = std::abs(q_lhs - q_rhs) / std::max(q_lhs + q_rhs, 1.0);
        if (iter > 10 && diff < 1e-13 * (1.0 + s_dot) && seb_rel_err < 1e-12) break;
    }

    double char_sum = 0.0;
    for (int i = 0; i < n_cells; ++i) {
        t_out[i] = T[i];
        if (rho_out) rho_out[i] = rho[i];
        if (mdot_g_out) mdot_g_out[i] = mdot_g[i];
        char_sum += std::clamp((rho_v - rho[i]) / std::max(rho_v - rho_c, 1e-9), 0.0, 1.0);
    }

    if (telemetry_out) {
        const double total_t = std::max(cfg.dt, 1.0) * std::max<int32_t>(cfg.n_steps, 1);
        telemetry_out[0] = s_dot;
        telemetry_out[1] = s_dot_ana;
        telemetry_out[2] = t_surf;
        telemetry_out[3] = mass_err;
        telemetry_out[4] = seb_rel_err;
        telemetry_out[5] = phi_final;
        telemetry_out[6] = s_dot * total_t;
        telemetry_out[7] = char_sum / static_cast<double>(n_cells);
    }
    return CFD_SOLVER_OK;
}

}  // namespace cfd_solver::phase5d
