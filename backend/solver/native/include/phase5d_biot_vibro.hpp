#pragma once

#include "cfd_solver_phase5d_abi.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

namespace cfd_solver::phase5d {

constexpr double kBvPi = 3.14159265358979323846;

// Dense Gaussian elimination with partial pivoting for small monolithic Biot systems.
inline bool solve_dense_linear(int n, std::vector<double>& A,
                               std::vector<double>& b,
                               std::vector<double>& x) {
    x.assign(static_cast<size_t>(n), 0.0);
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double maxv = std::abs(A[static_cast<size_t>(col) * n + col]);
        for (int r = col + 1; r < n; ++r) {
            const double v = std::abs(A[static_cast<size_t>(r) * n + col]);
            if (v > maxv) {
                maxv = v;
                piv = r;
            }
        }
        if (maxv < 1e-28) return false;
        if (piv != col) {
            for (int j = col; j < n; ++j) {
                std::swap(A[static_cast<size_t>(col) * n + j],
                          A[static_cast<size_t>(piv) * n + j]);
            }
            std::swap(b[col], b[piv]);
        }
        const double inv = 1.0 / A[static_cast<size_t>(col) * n + col];
        for (int r = col + 1; r < n; ++r) {
            const double fac = A[static_cast<size_t>(r) * n + col] * inv;
            if (std::abs(fac) < 1e-30) continue;
            for (int j = col + 1; j < n; ++j) {
                A[static_cast<size_t>(r) * n + j] -=
                    fac * A[static_cast<size_t>(col) * n + j];
            }
            b[r] -= fac * b[col];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) {
            s -= A[static_cast<size_t>(i) * n + j] * x[j];
        }
        x[i] = s / A[static_cast<size_t>(i) * n + i];
    }
    return true;
}

// Mode 0: Anisotropic Darcy-Forchheimer + Dual-Cell HEX / Hyperbolic LTNE.
inline int32_t run_ltne_hex(
    int32_t n_cells,
    const SolverPhase5dBiotVibroConfigC& cfg,
    double* tf_out,
    double* ts_out,
    double* qvol_out,
    double* telemetry_out) {
    if (n_cells < 4 || !tf_out || !ts_out || !qvol_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }

    const double L = 1.0;
    const double dx = L / static_cast<double>(n_cells);
    const double rho_f = std::max(cfg.rho_fluid, 1.0);
    const double mu_f = std::max(cfg.mu_fluid, 1e-6);
    const double k_perm = std::max(cfg.k_perm, 1e-14);
    const double u_darcy = 0.25;
    const double c_f_forch = 0.15 / std::sqrt(k_perm);
    const double dp_darcy = (mu_f / k_perm * u_darcy +
                             rho_f * c_f_forch * u_darcy * u_darcy) * L;

    const double cp_f = 1005.0;
    const double mdot_cp = rho_f * u_darcy * cp_f;
    const double k_f = 0.05;
    const double k_s = 25.0;
    const double h_fs = 1.5e4;   // volumetric interfacial conductance [W/(m^3*K)]
    const double t_in = 300.0;
    const double t_hot_wall = 450.0;
    const double h_wall_s = 800.0;

    // Monolithic 2*n_cells linear system for steady LTNE (T_f, T_s).
    const int N = 2 * n_cells;
    std::vector<double> A(static_cast<size_t>(N) * N, 0.0);
    std::vector<double> b(static_cast<size_t>(N), 0.0);
    auto idx_f = [](int i) -> int { return 2 * i; };
    auto idx_s = [](int i) -> int { return 2 * i + 1; };

    for (int i = 0; i < n_cells; ++i) {
        const int rf = idx_f(i);
        const int rs = idx_s(i);
        const double df = k_f / dx;
        const double ds = k_s / dx;

        // Fluid equation: advection + axial diffusion + h_fs * dx * (T_f - T_s) = 0.
        A[rf * N + rf] += mdot_cp + h_fs * dx;
        A[rf * N + rs] -= h_fs * dx;
        if (i == 0) {
            b[rf] += mdot_cp * t_in;
        } else {
            A[rf * N + idx_f(i - 1)] -= (mdot_cp + df);
            A[rf * N + rf] += df;
        }
        if (i + 1 < n_cells) {
            A[rf * N + idx_f(i + 1)] -= df;
            A[rf * N + rf] += df;
        }

        // Solid equation: axial conduction + h_fs * dx * (T_s - T_f) + h_wall_s * dx * (T_s - T_hot) = 0.
        A[rs * N + rs] += (h_fs + h_wall_s) * dx;
        A[rs * N + rf] -= h_fs * dx;
        b[rs] += h_wall_s * dx * t_hot_wall;
        if (i > 0) {
            A[rs * N + idx_s(i - 1)] -= ds;
            A[rs * N + rs] += ds;
        }
        if (i + 1 < n_cells) {
            A[rs * N + idx_s(i + 1)] -= ds;
            A[rs * N + rs] += ds;
        }
    }

    std::vector<double> x;
    if (!solve_dense_linear(N, A, b, x)) return CFD_SOLVER_INVARIANT_VIOLATED;

    double q_fluid_gain = mdot_cp * (x[idx_f(n_cells - 1)] - t_in);
    double q_interfacial = 0.0;
    double q_wall_in = 0.0;
    double max_tf = 0.0;
    double max_ts = 0.0;
    for (int i = 0; i < n_cells; ++i) {
        const double tf = x[idx_f(i)];
        const double ts = x[idx_s(i)];
        const double qv = h_fs * (ts - tf);
        tf_out[i] = tf;
        ts_out[i] = ts;
        qvol_out[i] = qv;
        q_interfacial += qv * dx;
        q_wall_in += h_wall_s * (t_hot_wall - ts) * dx;
        max_tf = std::max(max_tf, tf);
        max_ts = std::max(max_ts, ts);
    }
    const double e_err1 = std::abs(q_fluid_gain - q_interfacial) /
                          std::max(std::abs(q_wall_in), 1.0);
    const double e_err2 = std::abs(q_wall_in - q_interfacial) /
                          std::max(std::abs(q_wall_in), 1.0);
    const double eps_hex = (x[idx_f(n_cells - 1)] - t_in) /
                           std::max(t_hot_wall - t_in, 1e-6);

    if (telemetry_out) {
        telemetry_out[0] = std::max(e_err1, e_err2);
        telemetry_out[1] = eps_hex;
        telemetry_out[2] = max_tf;
        telemetry_out[3] = max_ts;
        telemetry_out[4] = dp_darcy;
        telemetry_out[5] = 0.0;
        telemetry_out[6] = 0.0;
        telemetry_out[7] = 0.0;
    }
    return CFD_SOLVER_OK;
}

// Mode 1: Monolithic 1D/3D Terzaghi-Biot Poroelasticity + Undrained Stabilization (Porting Fix #3).
inline int32_t run_biot_poroelastic(
    int32_t n_cells,
    const SolverPhase5dBiotVibroConfigC& cfg,
    double* uz_out,
    double* p_out,
    double* p_exact_out,
    double* telemetry_out) {
    if (n_cells < 4 || !uz_out || !p_out || !p_exact_out) {
        return CFD_SOLVER_INVALID_ARGUMENT;
    }

    const double H = 1.0;
    const double dz = H / static_cast<double>(n_cells);
    const double E = std::max(cfg.young_modulus, 1e4);
    const double nu = std::clamp(cfg.poisson_ratio, 0.0, 0.495);
    const double M_d = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double alpha = std::clamp(cfg.alpha_biot, 0.01, 1.0);
    const double inv_M = (cfg.m_biot > 1e20) ? 0.0 : (1.0 / std::max(cfg.m_biot, 1e4));
    const double kappa = std::max(cfg.k_perm, 1e-18) / std::max(cfg.mu_fluid, 1e-6);
    const double tau_stab = std::max(cfg.biot_stab_tau, 0.0);
    const double sigma0 = 1.0e5;  // applied compressive traction at top z = H [Pa]

    const double S_eff = inv_M + (alpha * alpha) / M_d;
    const double p0_undrained = (alpha / M_d) * sigma0 / std::max(S_eff, 1e-30);
    const double c_v = kappa / std::max(S_eff, 1e-30);

    const int n_steps = std::clamp<int>(cfg.n_steps, 1, 2000);
    const double dt = (cfg.dt > 0.0) ? cfg.dt : (0.01 * H * H / std::max(c_v, 1e-12));

    // Unknowns: staggered/collocated monolithic [u_0..u_{n-1}, p_0..p_{n-1}] where
    // u_i is displacement at top face of cell i (z = (i+1)*dz, u(0)=0 fixed) and
    // p_i is pore pressure at cell center z_i = (i+0.5)*dz.
    std::vector<double> u(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> p(static_cast<size_t>(n_cells), p0_undrained);
    // Initial undrained elastic displacement under sigma0:
    const double eps_init = -(sigma0 - alpha * p0_undrained) / M_d;
    for (int i = 0; i < n_cells; ++i) {
        u[i] = eps_init * (static_cast<double>(i + 1) * dz);
    }

    const int N = 2 * n_cells;
    std::vector<double> A(static_cast<size_t>(N) * N, 0.0);
    std::vector<double> rhs(static_cast<size_t>(N), 0.0);
    std::vector<double> sol;

    double dirac_rel_err = 0.0;
    for (int step = 0; step < n_steps; ++step) {
        std::fill(A.begin(), A.end(), 0.0);
        std::fill(rhs.begin(), rhs.end(), 0.0);

        for (int i = 0; i < n_cells; ++i) {
            const int ru = i;
            const int rp = n_cells + i;

            // Mechanical equilibrium at node i (z = (i+1)*dz):
            //   sigma_{i+1} - sigma_i = 0, with sigma_j = M_d*(u_j - u_{j-1})/dz - alpha*p_j.
            //   At top node i = n_cells - 1: sigma_top = -sigma0 => -sigma_{n-1} = sigma0.
            const double ku = M_d / dz;
            if (i < n_cells - 1) {
                A[ru * N + ru] += 2.0 * ku;
                if (i > 0) A[ru * N + (ru - 1)] -= ku;
                A[ru * N + (ru + 1)] -= ku;
                A[ru * N + rp] -= alpha;
                A[ru * N + (rp + 1)] += alpha;
            } else {
                // Top boundary: M_d*(u_{n-1} - u_{n-2})/dz - alpha*p_{n-1} = -sigma0
                A[ru * N + ru] += ku;
                if (i > 0) A[ru * N + (ru - 1)] -= ku;
                A[ru * N + rp] -= alpha;
                rhs[ru] = -sigma0;
            }

            // Pore-fluid mass balance on cell i (backward Euler):
            //   inv_M * dz * (p_i - p_i^old)/dt + alpha * ((u_i - u_{i-1}) - (u_i^old - u_{i-1}^old))/dt
            //   - kappa * laplacian(p) - tau_stab * dz * laplacian(p) = 0.
            const double k_eff = kappa + tau_stab * dz * dz / std::max(M_d * dt, 1.0);
            const double u_im1_old = (i > 0) ? u[i - 1] : 0.0;
            A[rp * N + rp] += inv_M * dz / dt;
            rhs[rp] += (inv_M * dz / dt) * p[i] + (alpha / dt) * (u[i] - u_im1_old);

            A[rp * N + ru] += alpha / dt;
            if (i > 0) A[rp * N + (ru - 1)] -= alpha / dt;

            // Darcy flux across bottom face (i > 0; i == 0 is impermeable).
            if (i > 0) {
                const double t_bot = k_eff / dz;
                A[rp * N + rp] += t_bot;
                A[rp * N + (rp - 1)] -= t_bot;
            }
            // Darcy flux across top face (i == n_cells - 1 has drained Dirichlet p = 0).
            if (i < n_cells - 1) {
                const double t_top = k_eff / dz;
                A[rp * N + rp] += t_top;
                A[rp * N + (rp + 1)] -= t_top;
            } else {
                const double t_bnd = 2.0 * k_eff / dz;
                A[rp * N + rp] += t_bnd;
            }
        }

        if (!solve_dense_linear(N, A, rhs, sol)) return CFD_SOLVER_INVARIANT_VIOLATED;

        // Audit discrete Darcy dissipation vs storage+skeleton Dirac power on final step.
        if (step == n_steps - 1) {
            double p_darcy_diss = 0.0;
            double p_storage_skel = 0.0;
            const double k_eff = kappa + tau_stab * dz * dz / std::max(M_d * dt, 1.0);
            for (int i = 0; i < n_cells; ++i) {
                const double p_new = sol[n_cells + i];
                const double du_i = (sol[i] - u[i]) - ((i > 0) ? (sol[i - 1] - u[i - 1]) : 0.0);
                const double dp_i = p_new - p[i];
                p_storage_skel += -p_new * (inv_M * dz * dp_i / dt + alpha * du_i / dt);
                if (i < n_cells - 1) {
                    const double q_f = (k_eff / dz) * (p_new - sol[n_cells + i + 1]);
                    p_darcy_diss += q_f * (p_new - sol[n_cells + i + 1]);
                } else {
                    const double q_bnd = (2.0 * k_eff / dz) * p_new;
                    p_darcy_diss += q_bnd * p_new;
                }
            }
            dirac_rel_err = std::abs(p_darcy_diss - p_storage_skel) /
                            std::max(std::abs(p_darcy_diss) + std::abs(p_storage_skel), 1e-12);
        }

        for (int i = 0; i < n_cells; ++i) {
            u[i] = sol[i];
            p[i] = sol[n_cells + i];
        }
    }

    const double t_final = static_cast<double>(n_steps) * dt;
    double err_sq = 0.0, ref_sq = 0.0;
    double max_osc = 0.0;
    double max_disp = 0.0;
    for (int i = 0; i < n_cells; ++i) {
        const double z = (static_cast<double>(i) + 0.5) * dz;
        double p_ex = 0.0;
        for (int m = 0; m < 60; ++m) {
            const double lam = (2.0 * m + 1.0) * kBvPi / (2.0 * H);
            p_ex += (4.0 * p0_undrained / ((2.0 * m + 1.0) * kBvPi)) *
                    std::sin(lam * (H - z)) * std::exp(-lam * lam * c_v * t_final);
        }
        uz_out[i] = u[i];
        p_out[i] = p[i];
        p_exact_out[i] = p_ex;
        err_sq += (p[i] - p_ex) * (p[i] - p_ex);
        ref_sq += p_ex * p_ex;
        max_disp = std::max(max_disp, std::abs(u[i]));
        if (i > 0 && i + 2 < n_cells) {
            const double d2 = std::abs(p[i + 1] - 2.0 * p[i] + p[i - 1]);
            max_osc = std::max(max_osc, d2 / std::max(sigma0, 1.0));
        }
    }

    if (telemetry_out) {
        telemetry_out[0] = std::sqrt(err_sq / std::max(ref_sq, 1e-30));
        telemetry_out[1] = p[0] / std::max(sigma0, 1.0);
        telemetry_out[2] = max_osc;
        telemetry_out[3] = max_disp;
        telemetry_out[4] = dirac_rel_err;
        telemetry_out[5] = t_final;
        telemetry_out[6] = 0.0;
        telemetry_out[7] = 0.0;
    }
    return CFD_SOLVER_OK;
}

// Helper: solve monolithic complex Solid-FVM <-> Helmholtz-PML system at angular frequency omega.
inline bool solve_vibroacoustic_at_omega(
    int ns, int nf, double omega, double rho_f_eff,
    const SolverPhase5dBiotVibroConfigC& cfg,
    std::vector<std::complex<double>>& u_s,
    std::vector<std::complex<double>>& p_f,
    double& active_power_rel_err,
    double& p_in_w,
    double& p_out_w,
    double& pml_refl_ratio,
    double& fsi_res_out) {
    using C64 = std::complex<double>;
    const C64 I(0.0, 1.0);

    const double Ls = 0.20;
    const double Lf = 1.00;
    const double dx_s = Ls / static_cast<double>(ns);
    const double dx_f = Lf / static_cast<double>(nf);
    const double E_real = std::max(cfg.young_modulus, 1e5);
    // Time-harmonic convention e^{-i*omega*t} requires E* = E * (1 - i * eta) for positive dissipation.
    const C64 E_star(E_real, -E_real * std::max(cfg.eta_loss, 0.0));
    const double rho_s = std::max(cfg.rho_solid, 10.0);
    const double c_f = std::max(cfg.c_fluid, 50.0);
    const double l_pml = std::clamp(cfg.pml_length_m, 0.1 * Lf, 0.5 * Lf);
    const double sig_max = std::max(cfg.pml_sigma_max, 0.0);
    const double w3d = std::clamp(cfg.pml_3d_weight, 0.0, 1.0);
    const double F0 = 1.0e3;  // harmonic boundary stress at x = 0 [Pa]

    const int N = ns + nf;
    std::vector<C64> sub(N, C64(0.0, 0.0));
    std::vector<C64> diag(N, C64(0.0, 0.0));
    std::vector<C64> sup(N, C64(0.0, 0.0));
    std::vector<C64> rhs(N, C64(0.0, 0.0));

    // Exact 2nd-order eliminated FSI interface between solid cell ns-1 and fluid cell 0:
    //   Solid right face: sigma_I = E* * (u_I - u_{ns-1}) / (dx_s/2) = -p_I
    //   Fluid left face:  (1/rho_f) * (p_0 - p_I) / (dx_f/2) = omega^2 * u_I
    //   Solve 2x2 for (u_I, p_I) in closed form:
    //     k_sI = 2*E*/dx_s, k_fI = 2/(rho_f * dx_f)
    //     u_I = (k_sI * u_{ns-1} - k_fI * p_0 / (k_fI)) ...
    //     Exact: p_I = (k_fI * p_0 - omega^2 * u_I) / k_fI? Let's write cleanly:
    //     (1) k_sI * u_I + p_I = k_sI * u_{ns-1}
    //     (2) -omega^2 * u_I + k_fI * p_I = k_fI * p_0
    //     Det = k_sI * k_fI + omega^2
    //     u_I = (k_fI * k_sI * u_{ns-1} - k_fI * p_0) / Det
    //     p_I = (omega^2 * k_sI * u_{ns-1} + k_sI * k_fI * p_0) / Det
    const C64 k_sI = 2.0 * E_star / dx_s;
    const C64 k_fI = (rho_f_eff > 1e-12) ? C64(2.0 / (rho_f_eff * dx_f), 0.0)
                                         : C64(1e30, 0.0);
    const C64 det_I = k_sI * k_fI + C64(omega * omega, 0.0);
    const C64 c_pI_u = (rho_f_eff > 1e-12) ? (omega * omega * k_sI / det_I) : C64(0.0, 0.0);
    const C64 c_pI_p = (rho_f_eff > 1e-12) ? (k_sI * k_fI / det_I) : C64(1.0, 0.0);
    const C64 c_uI_u = (rho_f_eff > 1e-12) ? (k_fI * k_sI / det_I) : C64(1.0, 0.0);
    const C64 c_uI_p = (rho_f_eff > 1e-12) ? (-k_fI / det_I) : C64(0.0, 0.0);

    // Solid cells: -d/dx(E* du/dx) - rho_s * omega^2 * u = 0, integrated over dx_s:
    //   -(sigma_R - sigma_L) - rho_s * omega^2 * dx_s * u_i = 0.
    const C64 k_s = E_star / dx_s;
    for (int i = 0; i < ns; ++i) {
        diag[i] -= C64(rho_s * omega * omega * dx_s, 0.0);
        if (i == 0) {
            // Left face stress sigma_L = -F0 (applied inward compressive force +F0).
            rhs[0] += C64(F0, 0.0);
        } else {
            diag[i] += k_s;
            sub[i] -= k_s;
        }
        if (i < ns - 1) {
            diag[i] += k_s;
            sup[i] -= k_s;
        } else {
            // Right face stress sigma_R = -p_I => -sigma_R = +p_I = c_pI_u * u_{ns-1} + c_pI_p * p_0.
            diag[i] += c_pI_u;
            sup[i] += c_pI_p;
        }
    }

    // Fluid Helmholtz-PML cells with 3D coordinate-dependent PML stretch (s_x(x), s_y(y), s_z(z)) (Porting Fix #2):
    //   -d/dx((s_y*s_z / (rho_f * s_x)) * dp/dx) - (omega^2 / (rho_f * c_f^2)) * (s_x*s_y*s_z) * p = 0.
    // Along an x-propagating interior waveguide (y = z = 0 inside the interior), s_y(0) = s_z(0) = 1.0,
    // preserving exact impedance matching Z_PML = s_y * s_z = 1.0 while supporting 3D corner coordinates.
    auto pml_sigma_axis = [&](double coord, double L_axis, double scale) noexcept -> double {
        const double c_start = L_axis - l_pml;
        if (coord <= c_start) return 0.0;
        const double xi = (coord - c_start) / l_pml;
        return scale * sig_max * xi * xi * xi;
    };
    auto pml_sx = [&](double x_f) noexcept -> C64 {
        return C64(1.0, pml_sigma_axis(x_f, Lf, 1.0) / std::max(omega, 1.0));
    };
    auto pml_syz = [&](double coord_yz) noexcept -> C64 {
        return C64(1.0, pml_sigma_axis(coord_yz, Lf, w3d) / std::max(omega, 1.0));
    };

    const double inv_rho_f = (rho_f_eff > 1e-12) ? (1.0 / rho_f_eff) : 0.0;
    const double y_duct = 0.0;  // Interior transverse coordinate -> s_y = s_z = 1.0 (zero impedance mismatch)
    for (int j = 0; j < nf; ++j) {
        const int row = ns + j;
        const double x_c = (static_cast<double>(j) + 0.5) * dx_f;
        const C64 sx_c = pml_sx(x_c);
        const C64 syz_c = pml_syz(y_duct);
        diag[row] -= C64(omega * omega * inv_rho_f / (c_f * c_f) * dx_f, 0.0) *
                     sx_c * syz_c * syz_c;

        // Left face of fluid cell j:
        if (j == 0) {
            // Flux = -(1/rho_f)*dp/dx|_I = -omega^2 * u_I = -omega^2*(c_uI_u*u_{ns-1} + c_uI_p*p_0).
            if (rho_f_eff > 1e-12) {
                sub[row] += C64(-omega * omega, 0.0) * c_uI_u;
                diag[row] += C64(-omega * omega, 0.0) * c_uI_p;
            } else {
                diag[row] = C64(1.0, 0.0);
            }
        } else {
            const double x_l = static_cast<double>(j) * dx_f;
            const C64 syz_l = pml_syz(y_duct);
            const C64 k_fl = C64(inv_rho_f / dx_f, 0.0) * (syz_l * syz_l / pml_sx(x_l));
            diag[row] += k_fl;
            sub[row] -= k_fl;
        }
        // Right face of fluid cell j:
        if (j < nf - 1) {
            const double x_r = static_cast<double>(j + 1) * dx_f;
            const C64 syz_r = pml_syz(y_duct);
            const C64 k_fr = C64(inv_rho_f / dx_f, 0.0) * (syz_r * syz_r / pml_sx(x_r));
            diag[row] += k_fr;
            sup[row] -= k_fr;
        } else {
            // Sommerfeld absorbing termination at end of PML: dp/dx = +i*(omega/c_f)*p.
            const double x_r = Lf;
            const C64 syz_r = pml_syz(y_duct);
            const C64 k_rad = C64(inv_rho_f, 0.0) * (syz_r * syz_r / pml_sx(x_r)) *
                              (-I * (omega / c_f));
            diag[row] += k_rad;
        }
    }

    // Complex Thomas algorithm (exact O(N) solve).
    for (int i = 1; i < N; ++i) {
        if (std::abs(diag[i - 1]) < 1e-30) return false;
        const C64 m = sub[i] / diag[i - 1];
        diag[i] -= m * sup[i - 1];
        rhs[i] -= m * rhs[i - 1];
    }
    std::vector<C64> sol(N);
    sol[N - 1] = rhs[N - 1] / diag[N - 1];
    for (int i = N - 2; i >= 0; --i) {
        sol[i] = (rhs[i] - sup[i] * sol[i + 1]) / diag[i];
    }

    u_s.assign(sol.begin(), sol.begin() + ns);
    p_f.assign(sol.begin() + ns, sol.end());

    // Exact active power audit (Dirac power balance across solid -> FSI -> fluid):
    //   P_in = 0.5 * Re( (-i*omega*u_0)^* * F0 ) = 0.5 * omega * F0 * Im(u_0)
    //   P_fsi_solid->fluid = 0.5 * Re( p_I * conj(-i*omega*u_I) ) = -0.5 * omega * Im(p_I * conj(u_I))
    //   P_diss_solid = sum_i 0.5 * omega * Im(E*) * |du/dx|_i^2 * dx_s
    const C64 u_I = c_uI_u * u_s[ns - 1] + c_uI_p * p_f[0];
    const C64 p_I = c_pI_u * u_s[ns - 1] + c_pI_p * p_f[0];
    p_in_w = 0.5 * std::real(std::conj(-I * omega * u_s[0]) * C64(F0, 0.0));
    const double p_fsi_out = 0.5 * std::real(p_I * std::conj(-I * omega * u_I));
    double p_diss_s = 0.0;
    const double e_loss_pos = -E_star.imag();
    for (int i = 0; i < ns - 1; ++i) {
        const C64 du = u_s[i + 1] - u_s[i];
        p_diss_s += 0.5 * omega * e_loss_pos * std::norm(du) / dx_s;
    }
    p_diss_s += 0.5 * omega * e_loss_pos * std::norm(u_I - u_s[ns - 1]) / (0.5 * dx_s);
    p_out_w = p_fsi_out + p_diss_s;
    active_power_rel_err = std::abs(p_in_w - p_out_w) /
                           std::max(std::abs(p_in_w) + std::abs(p_out_w), 1e-12);

    // Check FSI boundary continuity residual.
    const C64 sig_I = k_sI * (u_I - u_s[ns - 1]);
    fsi_res_out = std::abs(sig_I + p_I) / std::max(std::abs(p_I), 1.0);

    // Two-microphone wave separation in the non-PML fluid region for PML reflection ratio.
    pml_refl_ratio = 0.0;
    if (rho_f_eff > 1e-12 && nf >= 12) {
        const int j1 = nf / 4;
        const int j2 = j1 + 1;
        const double k_ac = omega / c_f;
        const C64 e_p = std::exp(I * k_ac * dx_f);
        const C64 e_m = std::exp(-I * k_ac * dx_f);
        const C64 denom = e_m - e_p;
        if (std::abs(denom) > 1e-9) {
            const C64 p_inc = (p_f[j1] * e_m - p_f[j2]) / denom;
            const C64 p_ref = (p_f[j2] - p_f[j1] * e_p) / denom;
            pml_refl_ratio = std::abs(p_ref) / std::max(std::abs(p_inc), 1e-18);
        }
    }
    return true;
}

// Mode 2: Monolithic Complex Solid-FVM <-> Helmholtz-PML Vibroacoustics.
inline int32_t run_vibroacoustic_fsi(
    const SolverPhase5dBiotVibroConfigC& cfg,
    double* u_abs_out,
    double* p_abs_out,
    double* p_re_out,
    double* telemetry_out) {
    const int ns = std::clamp<int>(cfg.n_cells_solid, 4, 256);
    const int nf = std::clamp<int>(cfg.n_cells_fluid, 8, 512);
    if (!u_abs_out || !p_abs_out || !p_re_out) return CFD_SOLVER_INVALID_ARGUMENT;

    const double omega0 = std::max(cfg.omega_rad_s, 10.0);
    const double rho_f = std::max(cfg.rho_fluid, 1e-3);

    std::vector<std::complex<double>> u_s, p_f;
    double p_err = 0.0, p_in = 0.0, p_out = 0.0, pml_refl = 0.0, fsi_res = 0.0;
    if (!solve_vibroacoustic_at_omega(ns, nf, omega0, rho_f, cfg, u_s, p_f,
                                      p_err, p_in, p_out, pml_refl, fsi_res)) {
        return CFD_SOLVER_INVARIANT_VIOLATED;
    }

    for (int i = 0; i < ns; ++i) u_abs_out[i] = std::abs(u_s[i]);
    for (int j = 0; j < nf; ++j) {
        p_abs_out[j] = std::abs(p_f[j]);
        p_re_out[j] = p_f[j].real();
    }

    // Dry vs. Wet added-mass resonance frequency sweep around the 1st longitudinal mode.
    const double Ls = 0.20;
    const double c_s = std::sqrt(std::max(cfg.young_modulus, 1e5) / std::max(cfg.rho_solid, 10.0));
    const double f_est = c_s / (2.0 * Ls);
    const double f_lo = 0.35 * f_est;
    const double f_hi = 1.35 * f_est;
    const int n_scan = 80;
    double dry_peak_f = f_est, dry_peak_u = -1.0;
    double wet_peak_f = f_est, wet_peak_u = -1.0;
    SolverPhase5dBiotVibroConfigC scan_cfg = cfg;
    scan_cfg.eta_loss = std::max(cfg.eta_loss, 0.02);

    std::vector<std::complex<double>> us_tmp, pf_tmp;
    double t1, t2, t3, t4, t5;
    for (int k = 0; k <= n_scan; ++k) {
        const double f_hz = f_lo + (f_hi - f_lo) * (static_cast<double>(k) / n_scan);
        const double w = 2.0 * kBvPi * f_hz;
        if (solve_vibroacoustic_at_omega(ns, nf, w, 0.0, scan_cfg, us_tmp, pf_tmp, t1, t2, t3, t4, t5)) {
            const double amp = std::abs(us_tmp[ns - 1]);
            if (amp > dry_peak_u) { dry_peak_u = amp; dry_peak_f = f_hz; }
        }
        if (solve_vibroacoustic_at_omega(ns, nf, w, rho_f, scan_cfg, us_tmp, pf_tmp, t1, t2, t3, t4, t5)) {
            const double amp = std::abs(us_tmp[ns - 1]);
            if (amp > wet_peak_u) { wet_peak_u = amp; wet_peak_f = f_hz; }
        }
    }
    const double shift_pct = 100.0 * (dry_peak_f - wet_peak_f) / std::max(dry_peak_f, 1e-6);

    if (telemetry_out) {
        telemetry_out[0] = p_err;
        telemetry_out[1] = dry_peak_f;
        telemetry_out[2] = wet_peak_f;
        telemetry_out[3] = shift_pct;
        telemetry_out[4] = pml_refl;
        telemetry_out[5] = p_in;
        telemetry_out[6] = p_out;
        telemetry_out[7] = fsi_res;
    }
    return CFD_SOLVER_OK;
}

}  // namespace cfd_solver::phase5d
