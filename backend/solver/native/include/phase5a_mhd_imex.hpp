#pragma once

#include "phase5a_mhd_dtn.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver::phase5a {

enum class EosType : int {
    IdealGas = 0,
    StiffenedGas = 1,
    NobleAbel = 2,
    VanDerWaals = 3
};

struct GenericEOS {
    EosType type = EosType::IdealGas;
    double gamma = 5.0 / 3.0;
    double p_inf = 0.0;
    double b_cov = 0.0;
    double a_vdw = 0.0;

    double pressure(double rho, double e) const noexcept {
        const double gm1 = gamma - 1.0;
        switch (type) {
            case EosType::IdealGas:
                return gm1 * rho * e;
            case EosType::StiffenedGas:
                return gm1 * rho * e - gamma * p_inf;
            case EosType::NobleAbel:
                return (gm1 * rho * e) / std::max(1.0 - b_cov * rho, 1e-6);
            case EosType::VanDerWaals:
                return (gm1 * rho * (e + a_vdw * rho)) / std::max(1.0 - b_cov * rho, 1e-6)
                       - a_vdw * rho * rho;
        }
        return gm1 * rho * e;
    }

    double internal_energy(double rho, double p) const noexcept {
        const double gm1 = gamma - 1.0;
        const double r = std::max(rho, 1e-30);
        switch (type) {
            case EosType::IdealGas:
                return p / (gm1 * r);
            case EosType::StiffenedGas:
                return (p + gamma * p_inf) / (gm1 * r);
            case EosType::NobleAbel:
                return p * std::max(1.0 - b_cov * r, 1e-6) / (gm1 * r);
            case EosType::VanDerWaals:
                return (p + a_vdw * r * r) * std::max(1.0 - b_cov * r, 1e-6) / (gm1 * r) - a_vdw * r;
        }
        return p / (gm1 * r);
    }

    double dp_de(double rho) const noexcept {
        const double gm1 = gamma - 1.0;
        switch (type) {
            case EosType::IdealGas:
            case EosType::StiffenedGas:
                return gm1 * rho;
            case EosType::NobleAbel:
            case EosType::VanDerWaals:
                return (gm1 * rho) / std::max(1.0 - b_cov * rho, 1e-6);
        }
        return gm1 * rho;
    }

    double sound_speed_sq(double rho, double p) const noexcept {
        const double r = std::max(rho, 1e-30);
        double cs2 = 0.0;
        switch (type) {
            case EosType::IdealGas:
                cs2 = gamma * p / r;
                break;
            case EosType::StiffenedGas:
                cs2 = gamma * (p + p_inf) / r;
                break;
            case EosType::NobleAbel:
                cs2 = gamma * p / (r * std::max(1.0 - b_cov * r, 1e-6));
                break;
            case EosType::VanDerWaals:
                cs2 = gamma * (p + a_vdw * r * r) / (r * std::max(1.0 - b_cov * r, 1e-6)) - 2.0 * a_vdw * r;
                break;
        }
        return std::max(cs2, 1e-12);
    }
};

struct ImexMhdState {
    std::vector<double> rho;
    std::vector<Vec3> u;
    std::vector<double> p;
    std::vector<Vec3> b;
    std::vector<double> phi_b_face;
};

struct ImexMhdTelemetry {
    double max_div_b = 0.0;
    double min_pressure = 0.0;
    double min_density = 0.0;
    double total_mag_energy = 0.0;
    double total_kin_energy = 0.0;
    double max_cfl_acoustic = 0.0;
    int linear_iters_total = 0;
};

struct ImexMhdSolver {
    const Phase5aMesh* mesh = nullptr;
    GenericEOS eos;
    double mu0 = 1.0;
    double theta = 0.5;
    double p_floor = 1e-10;
    double rho_floor = 1e-10;
    bool enable_supersonic_adv = true;
    HodgeProjector hodge;
    SparseCSR last_pressure_mat;
    SparseCSR last_magnetic_mat;

    void init(
        const Phase5aMesh& m,
        const GenericEOS& eos_in,
        double mu0_in = 1.0,
        double theta_in = 0.5,
        bool supersonic_adv = true
    ) {
        mesh = &m;
        eos = eos_in;
        mu0 = mu0_in;
        theta = theta_in;
        enable_supersonic_adv = supersonic_adv;
        hodge.init(m);
    }

    void apply_v_db(
        const std::vector<double>& phi_b,
        const std::vector<double>& x,
        std::vector<double>& y
    ) const {
        const CellFaceCSR& csr = mesh->csr;
        const int nc = csr.n_cells;
        y.resize(nc);
        #pragma omp parallel for schedule(static) if (nc > 1024)
        for (int c = 0; c < nc; ++c) {
            double s = 0.0;
            for (int k = csr.row_ptr[c]; k < csr.row_ptr[c + 1]; ++k) {
                const int nbr = csr.nbr_cell[k];
                if (nbr >= 0) {
                    s += (csr.sign[k] * phi_b[csr.face_id[k]]) * (0.5 * x[nbr]);
                }
            }
            y[c] = s;
        }
    }

    void build_elliptic_matrices(
        const std::vector<double>& rho_new,
        const std::vector<double>& p_cur,
        const std::vector<Vec3>& b_cur,
        double dt
    ) {
        const Phase5aMesh& m = *mesh;
        const int nc = m.num_cells();
        const int nf = m.num_faces();
        const double inv_dt2 = 1.0 / (dt * dt);
        SparseTripletBuilder tb_p(nc), tb_m(nc);

        for (int c = 0; c < nc; ++c) {
            const double vol = m.cells[c].volume;
            const double cs2 = eos.sound_speed_sq(rho_new[c], p_cur[c]);
            tb_p.add(c, c, vol * inv_dt2 / (rho_new[c] * cs2));
            tb_m.add(c, c, rho_new[c] * vol / dt);
        }
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor < 0) continue;
            const int o = f.owner;
            const int n = f.neighbor;
            const double rho_f = std::max(f.owner_weight * rho_new[o] + (1.0 - f.owner_weight) * rho_new[n], rho_floor);
            const double cp = f.orth_coeff / rho_f;
            tb_p.add(o, o, +cp); tb_p.add(o, n, -cp);
            tb_p.add(n, n, +cp); tb_p.add(n, o, -cp);

            const Vec3 bf = f.owner_weight * b_cur[o] + (1.0 - f.owner_weight) * b_cur[n];
            const double bn = dot(bf, f.normal);
            const double cm = (theta * theta * dt / mu0) * (bn * bn) * f.orth_coeff;
            tb_m.add(o, o, +cm); tb_m.add(o, n, -cm);
            tb_m.add(n, n, +cm); tb_m.add(n, o, -cm);
        }
        last_pressure_mat = tb_p.build();
        last_magnetic_mat = tb_m.build();
    }

    ImexMhdTelemetry step(ImexMhdState& s, double dt, double tol = 1e-13, int max_iters = 1500) {
        const Phase5aMesh& m = *mesh;
        const int nc = m.num_cells();
        const int nf = m.num_faces();
        ImexMhdTelemetry tel;

        // Ensure phi_b_face initialized and divergence-free
        if (static_cast<int>(s.phi_b_face.size()) != nf) {
            s.phi_b_face.resize(nf);
            for (int fi = 0; fi < nf; ++fi) {
                const Face& f = m.faces[fi];
                if (f.neighbor >= 0) {
                    const Vec3 bf = f.owner_weight * s.b[f.owner] + (1.0 - f.owner_weight) * s.b[f.neighbor];
                    s.phi_b_face[fi] = dot(bf, f.area_vec);
                } else {
                    s.phi_b_face[fi] = dot(s.b[f.owner], f.area_vec);
                }
            }
            hodge.project(s.phi_b_face, s.b, nullptr, max_iters);
        }

        // Step 1: Explicit material-velocity advection (zero acoustic dissipation)
        std::vector<double> rho_new(nc), rho_e_star(nc), pmag(nc);
        std::vector<Vec3> mom_star(nc), b_adv(nc);
        for (int c = 0; c < nc; ++c) {
            const double vol = m.cells[c].volume;
            rho_new[c] = s.rho[c] * vol;
            mom_star[c] = (s.rho[c] * vol) * s.u[c];
            b_adv[c] = vol * s.b[c];
            rho_e_star[c] = (s.rho[c] * eos.internal_energy(s.rho[c], s.p[c])) * vol;
            pmag[c] = 0.5 * norm2(s.b[c]) / mu0;
        }

        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor < 0) {
                // Impermeable wall (u.n = 0): zero convective flux, exact hydrostatic + magnetic wall pressure
                const int o = f.owner;
                mom_star[o] -= dt * (s.p[o] + pmag[o]) * f.area_vec;
                continue;
            }
            const int o = f.owner;
            const int n = f.neighbor;
            const double wo = f.owner_weight;
            const double wn = 1.0 - wo;

            const Vec3 uf = wo * s.u[o] + wn * s.u[n];
            const double un_s = dot(uf, f.area_vec);
            const double un_abs_s = std::max(std::fabs(dot(s.u[o], f.area_vec)),
                                             std::fabs(dot(s.u[n], f.area_vec)));

            const double f_rho = 0.5 * (s.rho[o] * dot(s.u[o], f.area_vec) + s.rho[n] * dot(s.u[n], f.area_vec))
                               - 0.5 * un_abs_s * (s.rho[n] - s.rho[o]);
            rho_new[o] -= dt * f_rho;
            rho_new[n] += dt * f_rho;

            const double p_tot_f = wo * (s.p[o] + pmag[o]) + wn * (s.p[n] + pmag[n]);
            const Vec3 f_mom = 0.5 * (s.rho[o] * dot(s.u[o], f.area_vec) * s.u[o] +
                                      s.rho[n] * dot(s.u[n], f.area_vec) * s.u[n])
                             - 0.5 * un_abs_s * (s.rho[n] * s.u[n] - s.rho[o] * s.u[o])
                             + p_tot_f * f.area_vec;
            mom_star[o] -= dt * f_mom;
            mom_star[n] += dt * f_mom;

            const Vec3 bf = wo * s.b[o] + wn * s.b[n];
            const Vec3 f_b = un_s * bf - 0.5 * un_abs_s * (s.b[n] - s.b[o]);
            b_adv[o] -= dt * f_b;
            b_adv[n] += dt * f_b;

            const double re_o = s.rho[o] * eos.internal_energy(s.rho[o], s.p[o]);
            const double re_n = s.rho[n] * eos.internal_energy(s.rho[n], s.p[n]);
            const double f_re = 0.5 * (re_o * dot(s.u[o], f.area_vec) + re_n * dot(s.u[n], f.area_vec))
                              - 0.5 * un_abs_s * (re_n - re_o);
            rho_e_star[o] -= dt * f_re;
            rho_e_star[n] += dt * f_re;
        }

        std::vector<Vec3> u_star(nc), b_tilde(nc);
        for (int c = 0; c < nc; ++c) {
            const double vol = m.cells[c].volume;
            rho_new[c] = std::max(rho_new[c] / vol, rho_floor);
            u_star[c] = mom_star[c] / (rho_new[c] * vol);
            b_tilde[c] = b_adv[c] / vol;
            rho_e_star[c] /= vol;
        }

        // Step 2: Implicit All-Alfven Crank-Nicolson SPD Schur complement
        const double coef_a = (theta * theta * dt) / mu0;
        std::vector<double> tmp(nc), tmp2(nc), inv_diag_a(nc);
        for (int c = 0; c < nc; ++c) {
            const double vol = m.cells[c].volume;
            const double h = std::cbrt(vol);
            const double d_est = (rho_new[c] * vol / dt) + coef_a * (norm2(s.b[c]) * vol / (h * h));
            inv_diag_a[c] = 1.0 / std::max(d_est, 1e-30);
        }
        auto alfven_mv = [&](const std::vector<double>& x, std::vector<double>& y) {
            apply_v_db(s.phi_b_face, x, tmp);
            for (int c = 0; c < nc; ++c) tmp[c] /= m.cells[c].volume;
            apply_v_db(s.phi_b_face, tmp, tmp2);
            y.resize(nc);
            for (int c = 0; c < nc; ++c) {
                y[c] = (rho_new[c] * m.cells[c].volume / dt) * x[c] - coef_a * tmp2[c];
            }
        };
        auto alfven_pc = [&](const std::vector<double>& r, std::vector<double>& z) {
            z.resize(nc);
            for (int c = 0; c < nc; ++c) z[c] = inv_diag_a[c] * r[c];
        };

        std::vector<Vec3> u_ss(nc), b_new(nc);
        std::vector<double> un_c(nc), us_c(nc), b_base(nc), rhs_c(nc), sol_c(nc), db_u(nc);
        for (int comp = 0; comp < 3; ++comp) {
            for (int c = 0; c < nc; ++c) { un_c[c] = s.u[c][comp]; us_c[c] = u_star[c][comp]; }
            apply_v_db(s.phi_b_face, un_c, db_u);
            for (int c = 0; c < nc; ++c) {
                const double b_pred = b_tilde[c][comp] + (1.0 - theta) * dt * (db_u[c] / m.cells[c].volume);
                b_base[c] = theta * b_pred + (1.0 - theta) * s.b[c][comp];
            }
            apply_v_db(s.phi_b_face, b_base, tmp);
            for (int c = 0; c < nc; ++c) {
                rhs_c[c] = (rho_new[c] * m.cells[c].volume / dt) * us_c[c] + (1.0 / mu0) * tmp[c];
            }
            sol_c = us_c;
            const auto st_a = solve_pcg_op(nc, alfven_mv, alfven_pc, rhs_c, sol_c, tol, max_iters, false);
            tel.linear_iters_total += st_a.iters;

            for (int c = 0; c < nc; ++c) {
                u_ss[c][comp] = sol_c[c];
                tmp[c] = theta * sol_c[c] + (1.0 - theta) * un_c[c];
            }
            apply_v_db(s.phi_b_face, tmp, db_u);
            for (int c = 0; c < nc; ++c) {
                b_new[c][comp] = b_tilde[c][comp] + dt * (db_u[c] / m.cells[c].volume);
            }
        }

        // Step 3: Implicit All-Mach Elliptic Pressure Helmholtz + Porting Fix 2 (supersonic advective pressure)
        build_elliptic_matrices(rho_new, s.p, b_new, dt);
        std::vector<double> rhs_p(nc, 0.0);
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor < 0) continue;
            const int o = f.owner;
            const int n = f.neighbor;
            const Vec3 uf = f.owner_weight * u_ss[o] + (1.0 - f.owner_weight) * u_ss[n];
            const double qf = dot(uf, f.area_vec);
            const double flx = qf / dt;
            rhs_p[o] -= flx;
            rhs_p[n] += flx;

            if (enable_supersonic_adv) {
                // Advective pressure transport term: -(1 / (rho * c_s^2 * dt)) * (u . grad p)
                // Activated smoothly when local Mach > 0.3 so low-Mach Ma=1e-3 stays exact.
                const double cs_o = std::sqrt(eos.sound_speed_sq(rho_new[o], s.p[o]));
                const double cs_n = std::sqrt(eos.sound_speed_sq(rho_new[n], s.p[n]));
                const double ma_f = 0.5 * (norm(u_ss[o]) / cs_o + norm(u_ss[n]) / cs_n);
                if (ma_f > 0.3) {
                    const double blend = std::min(1.0, (ma_f - 0.3) / 0.5);
                    const double un_abs = std::max(std::fabs(dot(u_ss[o], f.area_vec)),
                                                   std::fabs(dot(u_ss[n], f.area_vec)));
                    const double dp_upw = 0.5 * qf * (s.p[o] + s.p[n]) - 0.5 * un_abs * (s.p[n] - s.p[o]);
                    const double rc_o = rho_new[o] * cs_o * cs_o;
                    const double rc_n = rho_new[n] * cs_n * cs_n;
                    rhs_p[o] -= blend * (dp_upw - qf * s.p[o]) / (rc_o * dt);
                    rhs_p[n] += blend * (dp_upw - qf * s.p[n]) / (rc_n * dt);
                }
            }
        }
        std::vector<double> dp(nc, 0.0);
        const auto st_p = solve_pcg_ilu0(last_pressure_mat, rhs_p, dp, tol, max_iters, false);
        tel.linear_iters_total += st_p.iters;

        std::vector<Vec3> gdp(nc);
        compute_wls_gradient(m, dp, gdp, [](int, int32_t, double phi_p) noexcept { return phi_p; });
        std::vector<Vec3> u_new(nc);
        for (int c = 0; c < nc; ++c) u_new[c] = u_ss[c] - (dt / rho_new[c]) * gdp[c];

        std::vector<double> div_u(nc, 0.0);
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor < 0) continue;
            const int o = f.owner;
            const int n = f.neighbor;
            const double rho_f = std::max(f.owner_weight * rho_new[o] + (1.0 - f.owner_weight) * rho_new[n], rho_floor);
            const Vec3 uf = f.owner_weight * u_ss[o] + (1.0 - f.owner_weight) * u_ss[n];
            const double qf = dot(uf, f.area_vec) - (dt / rho_f) * f.orth_coeff * (dp[n] - dp[o]);
            div_u[o] += qf / m.cells[o].volume;
            div_u[n] -= qf / m.cells[n].volume;
        }

        // Step 4: Positivity-preserving EOS pressure update
        std::vector<double> p_new(nc);
        for (int c = 0; c < nc; ++c) {
            double p_cand = s.p[c] + dp[c];
            if (p_cand <= p_floor || !std::isfinite(p_cand)) {
                const double e_min = eos.internal_energy(rho_new[c], p_floor);
                const double re_pos = std::max(rho_e_star[c], rho_new[c] * e_min);
                const double exp_rate = std::max(div_u[c], 0.0);
                double pk = std::max(s.p[c], p_floor);
                for (int it = 0; it < 12; ++it) {
                    const double ek = eos.internal_energy(rho_new[c], pk);
                    const double g = rho_new[c] * ek + dt * exp_rate * pk - re_pos;
                    const double dg = (rho_new[c] / eos.dp_de(rho_new[c])) + dt * exp_rate;
                    pk = std::max(pk - g / dg, p_floor);
                }
                p_cand = pk;
            }
            p_new[c] = p_cand;
        }

        // Step 5: Exact 2-Pass Hodge projection
        std::vector<double> phi_b_new(nf);
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor >= 0) {
                const Vec3 bf = f.owner_weight * b_new[f.owner] + (1.0 - f.owner_weight) * b_new[f.neighbor];
                phi_b_new[fi] = dot(bf, f.area_vec);
            } else {
                phi_b_new[fi] = s.phi_b_face[fi];
            }
        }
        tel.max_div_b = hodge.project(phi_b_new, b_new, nullptr, max_iters);

        s.rho = std::move(rho_new);
        s.u = std::move(u_new);
        s.p = std::move(p_new);
        s.b = std::move(b_new);
        s.phi_b_face = std::move(phi_b_new);

        tel.min_pressure = s.p[0];
        tel.min_density = s.rho[0];
        for (int c = 0; c < nc; ++c) {
            const double vol = m.cells[c].volume;
            const double h = std::cbrt(vol);
            const double cs = std::sqrt(eos.sound_speed_sq(s.rho[c], s.p[c]));
            tel.min_pressure = std::min(tel.min_pressure, s.p[c]);
            tel.min_density = std::min(tel.min_density, s.rho[c]);
            tel.total_mag_energy += 0.5 * norm2(s.b[c]) * vol / mu0;
            tel.total_kin_energy += 0.5 * s.rho[c] * norm2(s.u[c]) * vol;
            tel.max_cfl_acoustic = std::max(tel.max_cfl_acoustic, (norm(s.u[c]) + cs) * dt / std::max(h, 1e-12));
        }
        return tel;
    }
};

}  // namespace cfd_solver::phase5a
