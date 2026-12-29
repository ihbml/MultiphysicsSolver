#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "krylov_advanced.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

namespace {

// Diagonal Incomplete LU (DILU) preconditioned BiCGSTAB for sorted CSR rows.
// Falls back cleanly to Jacobi-preconditioned linear::solve_bicgstab on singular or non-finite factors.
linear::SolveReport solve_bicgstab_dilu(
    const linear::CSR<double>& a,
    const std::vector<double>& b,
    const std::vector<int>& diag_pos,
    double tol,
    int max_steps,
    const std::vector<double>* x_init = nullptr,
    double rel_drop = 0.0
) {
    const int n = a.n;
    if (n <= 0 || static_cast<int>(diag_pos.size()) != n) {
        return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
    }
    std::vector<double> d_work(static_cast<size_t>(n), 0.0);
    std::vector<double> inv_d(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        const int dp = diag_pos[si];
        if (dp < a.row[si] || dp >= a.row[si + 1]) {
            return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
        }
        d_work[si] = a.val[static_cast<size_t>(dp)];
    }
    for (int i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double di = d_work[si];
        const double aii = a.val[static_cast<size_t>(diag_pos[si])];
        if (!std::isfinite(di) || std::abs(di) < 1e-30 || (aii > 0.0 && di <= 0.0)) {
            return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
        }
        const double id = 1.0 / di;
        inv_d[si] = id;
        const int r_end = a.row[si + 1];
        for (int k = diag_pos[si] + 1; k < r_end; ++k) {
            const int j = a.col[static_cast<size_t>(k)];
            if (j <= i) continue;
            const int jb = a.row[static_cast<size_t>(j)];
            const int je = diag_pos[static_cast<size_t>(j)];
            auto it = std::lower_bound(a.col.begin() + jb, a.col.begin() + je, i);
            if (it != a.col.begin() + je && *it == i) {
                const size_t pos_ji = static_cast<size_t>(it - a.col.begin());
                d_work[static_cast<size_t>(j)] -= a.val[pos_ji] * id * a.val[static_cast<size_t>(k)];
            }
        }
    }
    if (!is_all_finite(inv_d)) {
        return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
    }
    auto apply_dilu = [&](const std::vector<double>& vin, std::vector<double>& zout) {
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            double s = vin[si];
            const int dp = diag_pos[si];
            for (int k = a.row[si]; k < dp; ++k) {
                s -= a.val[static_cast<size_t>(k)] * zout[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            }
            zout[si] = s * inv_d[si];
        }
        for (int i = n - 1; i >= 0; --i) {
            const size_t si = static_cast<size_t>(i);
            const int dp = diag_pos[si];
            const int re = a.row[si + 1];
            double s = 0.0;
            for (int k = dp + 1; k < re; ++k) {
                s += a.val[static_cast<size_t>(k)] * zout[static_cast<size_t>(a.col[static_cast<size_t>(k)])];
            }
            zout[si] -= s * inv_d[si];
        }
    };

    linear::SolveReport out;
    out.x = x_init ? *x_init : std::vector<double>(static_cast<size_t>(n), 0.0);
    std::vector<double> ax(static_cast<size_t>(n), 0.0), r(static_cast<size_t>(n));
    a.multiply_into(out.x, ax);
    #pragma omp parallel for schedule(static) if (n > 4096)
    for (int i = 0; i < n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
    const double b_norm = std::max(tree_norm(b), 1e-30);
    const double r0_norm = tree_norm(r);
    const double target = std::max(tol * b_norm, (rel_drop > 0.0) ? (rel_drop * r0_norm) : 0.0);
    if (r0_norm <= tol * b_norm) {
        out.converged = true;
        linear::assess_residual(a, b, out);
        return out;
    }

    std::vector<double> r0 = r, pv(static_cast<size_t>(n), 0.0), v(static_cast<size_t>(n), 0.0);
    std::vector<double> s(static_cast<size_t>(n), 0.0), ph(static_cast<size_t>(n), 0.0);
    std::vector<double> sh(static_cast<size_t>(n), 0.0), t(static_cast<size_t>(n), 0.0);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;

    for (int it = 0; it < max_steps; ++it) {
        const double rn = tree_norm(r);
        if (!std::isfinite(rn)) return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
        if (it > 0 && rn <= target) { out.converged = true; break; }
        const double rho = tree_dot(r0, r);
        if (!std::isfinite(rho) || std::abs(rho) < 1e-300 || std::abs(omega) < 1e-300) { out.stagnated = true; break; }
        const double beta = (rho / rho_old) * (alpha / omega);
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            pv[si] = r[si] + beta * (pv[si] - omega * v[si]);
        }
        apply_dilu(pv, ph);
        a.multiply_into(ph, v);
        const double den = tree_dot(r0, v);
        if (!std::isfinite(den) || std::abs(den) < 1e-300) { out.stagnated = true; break; }
        alpha = rho / den;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) s[static_cast<size_t>(i)] = r[static_cast<size_t>(i)] - alpha * v[static_cast<size_t>(i)];
        if (tree_norm(s) <= target) {
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) out.x[static_cast<size_t>(i)] += alpha * ph[static_cast<size_t>(i)];
            ++out.iterations;
            out.converged = true;
            break;
        }
        apply_dilu(s, sh);
        a.multiply_into(sh, t);
        const double tt = tree_dot(t, t);
        if (!std::isfinite(tt) || tt < 1e-300) { out.stagnated = true; break; }
        omega = tree_dot(t, s) / tt;
        #pragma omp parallel for schedule(static) if (n > 4096)
        for (int i = 0; i < n; ++i) {
            const size_t si = static_cast<size_t>(i);
            out.x[si] += alpha * ph[si] + omega * sh[si];
            r[si] = s[si] - omega * t[si];
        }
        rho_old = rho;
        ++out.iterations;
        if (it % 8 == 7) {
            a.multiply_into(out.x, ax);
            #pragma omp parallel for schedule(static) if (n > 4096)
            for (int i = 0; i < n; ++i) r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - ax[static_cast<size_t>(i)];
        }
    }
    if (!is_all_finite(out.x)) return linear::solve_bicgstab(a, b, nullptr, tol, max_steps, x_init, rel_drop);
    if (rel_drop <= 0.0) linear::assess_residual(a, b, out);
    return out;
}

struct SimpleDivGuard {
    double u_scale_ref = 1.0, u_div_limit = 1e6, p_div_limit = 1e12;
    bool has_valid_prev = false;
    std::vector<double> ux_g, uy_g, uz_g, p_g, t_g, fm_g;

    SimpleDivGuard(const PatchMap& pm, double rho, const std::vector<double>& ux0, const std::vector<double>& uy0, const std::vector<double>& uz0) {
        double p_bc_ref = 0.0;
        for (const auto& pbc : pm.patches) {
            if (pbc.bc_type == BC_INLET_VELOCITY || pbc.bc_type == BC_MOVING_WALL) {
                u_scale_ref = std::max(u_scale_ref, std::hypot(pbc.u_val[0], std::hypot(pbc.u_val[1], pbc.u_val[2])));
            }
            if (pbc.bc_type == BC_OUTLET_PRESSURE) p_bc_ref = std::max(p_bc_ref, std::abs(pbc.p_val));
        }
        for (size_t i = 0; i < ux0.size(); ++i) {
            u_scale_ref = std::max(u_scale_ref, std::hypot(ux0[i], std::hypot(uy0[i], uz0[i])));
        }
        const double p_scale_ref = std::max({1e5, std::abs(rho) * u_scale_ref * u_scale_ref, p_bc_ref});
        u_div_limit = std::max(1e6, 1e4 * u_scale_ref);
        p_div_limit = std::max(1e12, 1e6 * p_scale_ref);
    }

    bool is_diverged(
        int outer, bool has_transient, const std::vector<int32_t>& region, bool stats_finite, double res_u,
        const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
        const std::vector<double>& p, const std::vector<double>& temp, bool check_t
    ) const noexcept {
        if (!stats_finite) return true;
        double u_max = 0.0, p_abs_max = 0.0;
        for (size_t i = 0; i < ux.size(); ++i) {
            if (region[i] != 0) continue;
            const double um = std::hypot(ux[i], std::hypot(uy[i], uz[i]));
            const double pa = std::abs(p[i]);
            if (!std::isfinite(um) || !std::isfinite(pa) || (check_t && !std::isfinite(temp[i]))) return true;
            u_max = std::max(u_max, um);
            p_abs_max = std::max(p_abs_max, pa);
        }
        if (u_max > u_div_limit || p_abs_max > p_div_limit) return true;
        if (has_transient && u_max > 1e3 * u_scale_ref && std::isfinite(res_u) && res_u > 1e2) return true;
        return (outer >= 5 && std::isfinite(res_u) && res_u > 1e4 && u_max > 1e3 * u_scale_ref);
    }

    void snapshot(const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
                  const std::vector<double>& p, const std::vector<double>& t, const std::vector<double>& fm) {
        has_valid_prev = true; ux_g = ux; uy_g = uy; uz_g = uz; p_g = p; t_g = t; fm_g = fm;
    }
    void restore(std::vector<double>& ux, std::vector<double>& uy, std::vector<double>& uz,
                 std::vector<double>& p, std::vector<double>& t, std::vector<double>& fm) const {
        if (!has_valid_prev) return;
        ux = ux_g; uy = uy_g; uz = uz_g; p = p_g; t = t_g; fm = fm_g;
    }
};

} // namespace

int32_t run_flow_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const double* cell_kappa,
    const int32_t* cell_region,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverConfigC& cfg,
    double* u_io,
    double* p_io,
    double* t_io,
    double* face_mass_out,
    SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();

    if (cfg.coupling_mode < SOLVER_MODE_SIMPLE || cfg.coupling_mode > SOLVER_MODE_PIMPLE) {
        throw std::invalid_argument("Invalid coupling_mode");
    }
    if ((cfg.coupling_mode == SOLVER_MODE_PISO || cfg.coupling_mode == SOLVER_MODE_PIMPLE) &&
        (!(cfg.dt > 0.0) || !std::isfinite(cfg.dt))) {
        throw std::invalid_argument("PISO/PIMPLE requires strictly positive finite dt > 0");
    }
    if (cfg.enable_mrf != 0) {
        throw std::invalid_argument("SIMPLE/PISO/PIMPLE does not support enable_mrf; use COUPLED_4X4, COUPLED_5X5, JFNK_COUPLED, or ExtendedFVMSolver");
    }
    if (cfg.beta_thermal != 0.0) {
        throw std::invalid_argument("SIMPLE/PISO/PIMPLE does not support beta_thermal buoyancy; use COUPLED_5X5 or ExtendedFVMSolver");
    }
    if (!(cfg.rho > 0.0) || !(cfg.mu > 0.0) || !std::isfinite(cfg.rho) || !std::isfinite(cfg.mu)) {
        throw std::invalid_argument("rho and mu must be positive finite");
    }
    if (cfg.enable_energy && (!(cfg.cp > 0.0) || !(cfg.kappa > 0.0) || !t_io)) {
        throw std::invalid_argument("energy enabled requires positive cp/kappa and non-null t_io");
    }
    validate_finite_inputs(n_cells, u_io, p_io, t_io, cfg.enable_energy != 0);

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, pm.face_patch_orig.data()
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    std::vector<int32_t> region;
    std::vector<double> kappa_cell;
    bool has_fluid_cells = false;
    validate_region_and_kappa(n_cells, cell_region, cell_kappa, cfg.kappa, region, kappa_cell, has_fluid_cells);

    std::vector<double> ux(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uy(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> uz(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> p(static_cast<size_t>(n_cells), 0.0);
    std::vector<double> temp(static_cast<size_t>(n_cells), 300.0);
    for (int64_t i = 0; i < n_cells; ++i) {
        ux[static_cast<size_t>(i)] = (region[static_cast<size_t>(i)] == 0) ? u_io[3 * i + 0] : 0.0;
        uy[static_cast<size_t>(i)] = (region[static_cast<size_t>(i)] == 0) ? u_io[3 * i + 1] : 0.0;
        uz[static_cast<size_t>(i)] = (region[static_cast<size_t>(i)] == 0) ? u_io[3 * i + 2] : 0.0;
        p[static_cast<size_t>(i)] = (region[static_cast<size_t>(i)] == 0) ? p_io[i] : 0.0;
        if (cfg.enable_energy && t_io) temp[static_cast<size_t>(i)] = t_io[i];
    }

    const PressureAnchorState pa = find_pressure_anchor_components(
        n_cells, n_faces, mesh, pm, region, has_fluid_cells
    );

    std::vector<Vec3> d_u(static_cast<size_t>(n_cells));
    std::vector<Vec3> a_p_unrel(static_cast<size_t>(n_cells), Vec3{1.0, 1.0, 1.0});
    std::vector<double> face_mass(static_cast<size_t>(n_faces), 0.0);
    std::vector<Vec3> u_face_prev(static_cast<size_t>(n_faces));
    std::vector<Vec3> u_bar_prev(static_cast<size_t>(n_faces));
    std::vector<Vec3> u_face_old_n(static_cast<size_t>(n_faces));
    std::vector<Vec3> u_bar_old_n(static_cast<size_t>(n_faces));

    // Initialize face_mass from initial velocity + BCs
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t pn = mesh.faces.owner[sf];
        const int64_t nb = mesh.faces.neighbor[sf];
        Vec3 uf{};
        if (nb >= 0) {
            if (region[static_cast<size_t>(pn)] == 0 && region[static_cast<size_t>(nb)] == 0) {
                const double beta = mesh.faces.beta[sf];
                const Vec3 up{ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]};
                const Vec3 un{ux[static_cast<size_t>(nb)], uy[static_cast<size_t>(nb)], uz[static_cast<size_t>(nb)]};
                uf = up * (1.0 - beta) + un * beta;
            }
        } else {
            const int32_t pi = mesh.faces.patch_idx[sf];
            if (pi >= 0 && region[static_cast<size_t>(pn)] == 0) {
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_INLET_VELOCITY) {
                    uf = {bc.u_val[0], bc.u_val[1], bc.u_val[2]};
                } else if (bc.bc_type == BC_OUTLET_PRESSURE) {
                    uf = {ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]};
                }
            }
        }
        face_mass[sf] = cfg.rho * dot(uf, mesh.farea(f));
        u_face_prev[sf] = uf;
        u_bar_prev[sf] = uf;
        u_face_old_n[sf] = uf;
        u_bar_old_n[sf] = uf;
    }

    auto p_bc_eval = [&](int64_t f, double p_i, double& out_val) -> ops::ScalarBcKind {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi < 0) return ops::ScalarBcKind::internal;
        const auto& bc = pm.patches[static_cast<size_t>(pi)];
        if (bc.bc_type == BC_OUTLET_PRESSURE) {
            out_val = bc.p_val;
            return ops::ScalarBcKind::dirichlet;
        }
        if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
        if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
        out_val = p_i;
        return ops::ScalarBcKind::neumann_zero;
    };

    auto p_bc_face_val = [&](int64_t f, double p_i) -> double {
        const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
            return pm.patches[static_cast<size_t>(pi)].p_val;
        }
        return p_i;
    };

    auto compute_p_grad = [&](const std::vector<double>& p_field) -> std::vector<Vec3> {
        return cfg.use_wls_grad
            ? ops::compute_gradients_wls(mesh, p_field, p_bc_eval, region.data(), 0, ops::ScalarBcKind::neumann_zero)
            : ops::compute_gradients_gg(mesh, p_field, p_bc_face_val, region.data(), 0);
    };

    auto u_comp_bc_eval = [&](int comp) {
        return [&, comp](int64_t f, double u_i, double& out_val) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::internal;
            const auto& bc = pm.patches[static_cast<size_t>(pi)];
            if (bc.bc_type == BC_INLET_VELOCITY || bc.bc_type == BC_MOVING_WALL || bc.bc_type == BC_WALL_NOSLIP) {
                out_val = (bc.bc_type == BC_WALL_NOSLIP) ? 0.0 : bc.u_val[comp];
                return ops::ScalarBcKind::dirichlet;
            }
            if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
            if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
            out_val = u_i;
            return ops::ScalarBcKind::neumann_zero;
        };
    };

    const bool is_simple = (cfg.coupling_mode == SOLVER_MODE_SIMPLE);
    const bool is_piso = (cfg.coupling_mode == SOLVER_MODE_PISO);
    const bool is_pimple = (cfg.coupling_mode == SOLVER_MODE_PIMPLE);
    const bool has_transient = !is_simple && (cfg.dt > 0.0);
    SimpleDivGuard div_guard(pm, cfg.rho, ux, uy, uz);
    const double dt_safe = (cfg.dt > 0.0) ? cfg.dt : 1e30;
    const double alpha_u = is_simple ? std::clamp(cfg.alpha_u > 0.0 ? cfg.alpha_u : 0.7, 0.05, 1.0) : 1.0;
    const double alpha_p = is_simple ? std::clamp(cfg.alpha_p > 0.0 ? cfg.alpha_p : 0.3, 0.05, 1.0) : 1.0;
    const double alpha_t = std::clamp(cfg.alpha_t > 0.0 ? cfg.alpha_t : 0.85, 0.05, 1.0);
    const int n_outer = std::max(1, cfg.max_iters);
    const int n_piso = is_simple ? 1 : std::max(2, cfg.piso_correctors);
    const int n_nonorth = std::max(1, cfg.nonorth_correctors);
    const double tol_rel = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-6;
    const double lin_tol = (cfg.linear_tol > 0.0) ? cfg.linear_tol : 1e-10;
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);

    int outer_done = 0;
    int total_p_solves = 0;
    int total_linear_iters = 0;
    bool converged = false;
    double res_u = 0.0, res_p = 0.0, res_t = 0.0, max_cont_err = 0.0, mass_imb = 0.0;
    const bool use_aa = is_simple && (cfg.anderson_m > 0);
    linear::AndersonAccelerator aa(use_aa ? cfg.anderson_m : 0, 1.0);
    auto pack_aa_state = [&](
        const std::vector<double>& vx,
        const std::vector<double>& vy,
        const std::vector<double>& vz,
        const std::vector<double>& vp,
        const std::vector<double>& vfm,
        const std::vector<double>& vt
    ) -> std::vector<double> {
        const size_t n4 = static_cast<size_t>(n_cells);
        const size_t nf_sz = static_cast<size_t>(n_faces);
        std::vector<double> out(4 * n4 + nf_sz + (cfg.enable_energy ? n4 : 0), 0.0);
        for (size_t i = 0; i < n4; ++i) {
            out[i] = vx[i];
            out[n4 + i] = vy[i];
            out[2 * n4 + i] = vz[i];
            out[3 * n4 + i] = vp[i];
        }
        for (size_t f = 0; f < nf_sz; ++f) out[4 * n4 + f] = vfm[f];
        if (cfg.enable_energy) {
            for (size_t i = 0; i < n4; ++i) out[4 * n4 + nf_sz + i] = vt[i];
        }
        return out;
    };

    std::vector<double> ux_old_t = ux, uy_old_t = uy, uz_old_t = uz, t_old_t = temp;
    std::vector<double> ux_old2_t = ux, uy_old2_t = uy, uz_old2_t = uz, t_old2_t = temp;
    std::vector<Vec3> u_face_old2_n = u_face_prev, u_bar_old2_n = u_bar_prev;
    bool has_old2 = false;
    std::unique_ptr<linear::AMG> cached_p_amg;

    for (int outer = 0; outer < n_outer; ++outer) {
        const std::vector<double> ux_prev = ux;
        const std::vector<double> uy_prev = uy;
        const std::vector<double> uz_prev = uz;
        const std::vector<double> p_prev = p;
        const std::vector<double> fm_prev = face_mass;
        const std::vector<double> t_prev = temp;

        if (is_piso || is_pimple) {
            if (outer >= 1) {
                ux_old2_t = ux_old_t; uy_old2_t = uy_old_t; uz_old2_t = uz_old_t; t_old2_t = t_old_t;
                u_face_old2_n = u_face_old_n; u_bar_old2_n = u_bar_old_n;
                has_old2 = true;
            }
            ux_old_t = ux;
            uy_old_t = uy;
            uz_old_t = uz;
            t_old_t = temp;
            u_face_old_n = u_face_prev;
            u_bar_old_n = u_bar_prev;
        }

        if (has_fluid_cells) {
            const std::vector<Vec3> gradp = compute_p_grad(p);
            const std::vector<Vec3> grad_ux = ops::compute_gradients_wls(mesh, ux, u_comp_bc_eval(0), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
            const std::vector<Vec3> grad_uy = ops::compute_gradients_wls(mesh, uy, u_comp_bc_eval(1), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
            const std::vector<Vec3> grad_uz = ops::compute_gradients_wls(mesh, uz, u_comp_bc_eval(2), region.data(), 0, ops::ScalarBcKind::dirichlet, 0.0);
            const std::vector<double> div_m = ops::gather_cell_divergence(mesh, face_mass);

            // Solve momentum component-by-component with shared M-matrix + per-component wall shear diagonal
            std::vector<double> vel_comps[3]{ux, uy, uz};
            const std::vector<double>* vel_prev_ptrs[3]{&ux_prev, &uy_prev, &uz_prev};
            const std::vector<double>* vel_old_t_ptrs[3]{&ux_old_t, &uy_old_t, &uz_old_t};
            const std::vector<double>* vel_old2_t_ptrs[3]{&ux_old2_t, &uy_old2_t, &uz_old2_t};
            const std::vector<Vec3>* grad_u_ptrs[3]{&grad_ux, &grad_uy, &grad_uz};

            for (int comp = 0; comp < 3; ++comp) {
                linear::CSR<double> mat = sparsity.create_zero_matrix();
                std::vector<double> rhs(static_cast<size_t>(n_cells), 0.0);
                std::atomic<bool> failed{false};

                #pragma omp parallel for schedule(static) if (n_cells > 2048)
                for (int64_t i = 0; i < n_cells; ++i) {
                    if (failed.load(std::memory_order_relaxed)) continue;
                    try {
                        const size_t si = static_cast<size_t>(i);
                        if (region[si] != 0) {
                            mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                            rhs[si] = 0.0;
                            continue;
                        }
                        const double v_i = mesh.volume[si];
                        const double a_dt = has_transient ? (cfg.rho * v_i / dt_safe) : 0.0;
                        const double transient_diag = has_old2 ? (1.5 * a_dt) : a_dt;
                        double diag_unrel = transient_diag + std::max(-div_m[si], 0.0);
                        const double gp_comp = (comp == 0) ? gradp[si].x : (comp == 1 ? gradp[si].y : gradp[si].z);
                        const double rhs_time = has_transient
                            ? (a_dt * (has_old2
                                ? (2.0 * (*vel_old_t_ptrs[comp])[si] - 0.5 * (*vel_old2_t_ptrs[comp])[si])
                                : (*vel_old_t_ptrs[comp])[si]))
                            : 0.0;
                        double rhs_i = rhs_time - v_i * gp_comp;

                        int64_t r0 = 0, r1 = 0;
                        mesh.cell_faces.row_bounds(i, r0, r1);
                        for (int64_t k = r0; k < r1; ++k) {
                            const size_t sk = static_cast<size_t>(k);
                            const int64_t f = mesh.cell_faces.faces[sk];
                            const size_t sf = static_cast<size_t>(f);
                            const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                            const int64_t pn = mesh.faces.owner[sf];
                            const int64_t nb = mesh.faces.neighbor[sf];
                            const int64_t other = (pn == i) ? nb : pn;
                            const double mf = sign * face_mass[sf];
                            const double alpha = mesh.faces.alpha[sf];
                            const double diff = cfg.mu * alpha;

                            if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                                const double m_out = std::max(mf, 0.0);
                                const double m_in = std::min(mf, 0.0);
                                diag_unrel += diff + m_out;
                                mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] += (-diff + m_in);

                                const double m_orig = face_mass[sf];
                                const double beta = mesh.faces.beta[sf];
                                const auto& uc_prev = *vel_prev_ptrs[comp];
                                const double u_upw = (m_orig >= 0.0) ? uc_prev[static_cast<size_t>(pn)] : uc_prev[static_cast<size_t>(nb)];
                                double u_ho = (1.0 - beta) * uc_prev[static_cast<size_t>(pn)] + beta * uc_prev[static_cast<size_t>(nb)];
                                double nonorth_flux = 0.0;
                                if (use_nonorth && mesh.is_corrected(f)) {
                                    const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                                    const auto& g_u = *grad_u_ptrs[comp];
                                    const Vec3 gf = g_u[static_cast<size_t>(pn)] * (1.0 - beta) + g_u[static_cast<size_t>(nb)] * beta;
                                    const Vec3 skew{mesh.corr.skew_x[cidx], mesh.corr.skew_y[cidx], mesh.corr.skew_z[cidx]};
                                    const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                                    u_ho += dot(gf, skew);
                                    nonorth_flux = cfg.mu * dot(gf, kcorr);
                                }
                                // Keep M-matrix deferred correction damped slightly at very high Peclet on startup
                                rhs_i -= sign * (m_orig * (u_ho - u_upw) - nonorth_flux);
                            } else if (other >= 0) {
                                // Fluid-solid CHT interface acts as isotropic no-slip stationary wall for fluid
                                diag_unrel += cfg.mu * fluid_solid_wall_alpha(mesh, f, i, sign);
                            } else {
                                const int32_t pi = mesh.faces.patch_idx[sf];
                                const int32_t bc_type = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                                if (bc_type == BC_INLET_VELOCITY) {
                                    const double u_b = pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                    diag_unrel += diff;
                                    rhs_i += (diff - mf) * u_b;
                                } else if (bc_type == BC_WALL_NOSLIP) {
                                    diag_unrel += diff;
                                } else if (bc_type == BC_MOVING_WALL) {
                                    const double u_w = pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                    diag_unrel += diff;
                                    rhs_i += diff * u_w;
                                } else if (bc_type == BC_SYMMETRY) {
                                    ops::Vec3T<double> dim_d{}, dex_r{};
                                    ops::symmetry_vector_diffusion_split<double>(
                                        cfg.mu, ops::Vec3T<double>(mesh.farea(f)), ops::Vec3T<double>(mesh.fdelta(f)),
                                        ops::Vec3T<double>(Vec3{ux_prev[si], uy_prev[si], uz_prev[si]}), dim_d, dex_r
                                    );
                                    const double d_im = (comp == 0) ? dim_d.x : (comp == 1 ? dim_d.y : dim_d.z);
                                    const double d_ex = (comp == 0) ? dex_r.x : (comp == 1 ? dex_r.y : dex_r.z);
                                    diag_unrel += d_im;
                                    rhs_i += d_ex;
                                } else if (bc_type == BC_OUTLET_PRESSURE) {
                                    diag_unrel += std::max(mf, 0.0);
                                    rhs_i -= std::min(mf, 0.0) * (*vel_prev_ptrs[comp])[si];
                                }
                                // BC_EMPTY -> zero contribution
                            }
                        }

                        // Clamp minimum diagonal safely for empty-slab/isolated edge cases
                        diag_unrel = std::max(diag_unrel, 1e-15);
                        const double diag_rel = diag_unrel / alpha_u;
                        rhs_i += ((1.0 - alpha_u) / alpha_u) * diag_unrel * (*vel_prev_ptrs[comp])[si];
                        mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
                        rhs[si] = rhs_i;
                        if (comp == 0) {
                            a_p_unrel[si].x = diag_unrel;
                            d_u[si].x = v_i / diag_rel;
                        } else if (comp == 1) {
                            a_p_unrel[si].y = diag_unrel;
                            d_u[si].y = v_i / diag_rel;
                        } else {
                            a_p_unrel[si].z = diag_unrel;
                            d_u[si].z = v_i / diag_rel;
                        }
                    } catch (...) {
                        failed.store(true, std::memory_order_relaxed);
                    }
                }
                if (failed.load()) {
                    throw std::runtime_error("momentum assembly failed in OpenMP region");
                }
                const auto srep = solve_bicgstab_dilu(
                    mat, rhs, sparsity.diag_pos, std::min(lin_tol, 1e-8),
                    is_simple ? 35 : 400, vel_prev_ptrs[comp], is_simple ? 0.05 : 0.0
                );
                total_linear_iters += srep.iterations;
                vel_comps[comp] = srep.x;
            }
            ux = std::move(vel_comps[0]);
            uy = std::move(vel_comps[1]);
            uz = std::move(vel_comps[2]);

            // PISO / SIMPLE pressure-correction loop
            for (int pass = 0; pass < n_piso; ++pass) {
                const std::vector<Vec3> gp_now = compute_p_grad(p);
                // Recompute consistent Rhie-Chow face mass flux from updated (u, p)
                std::vector<Vec3> u_bar_curr(static_cast<size_t>(n_faces));
                std::atomic<bool> rc_failed{false};
                #pragma omp parallel for schedule(static) if (n_faces > 4096)
                for (int64_t f = 0; f < n_faces; ++f) {
                    if (rc_failed.load(std::memory_order_relaxed)) continue;
                    try {
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t pn = mesh.faces.owner[sf];
                        const int64_t nb = mesh.faces.neighbor[sf];
                        if (nb >= 0) {
                            if (region[static_cast<size_t>(pn)] != 0 || region[static_cast<size_t>(nb)] != 0) {
                                face_mass[sf] = 0.0;
                                continue;
                            }
                            const double beta = mesh.faces.beta[sf];
                            const Vec3 up{ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]};
                            const Vec3 un{ux[static_cast<size_t>(nb)], uy[static_cast<size_t>(nb)], uz[static_cast<size_t>(nb)]};
                            const Vec3 u_bar = up * (1.0 - beta) + un * beta;
                            const Vec3 gp_bar = gp_now[static_cast<size_t>(pn)] * (1.0 - beta) + gp_now[static_cast<size_t>(nb)] * beta;
                            const Vec3 s_f = mesh.farea(f);
                            const Vec3 d_bar_v = d_u[static_cast<size_t>(pn)] * (1.0 - beta) + d_u[static_cast<size_t>(nb)] * beta;
                            const Vec3 ap_bar_v = a_p_unrel[static_cast<size_t>(pn)] * (1.0 - beta) + a_p_unrel[static_cast<size_t>(nb)] * beta;
                            const double d_bar = directional_mobility(d_bar_v, s_f);
                            const double ap_bar = directional_mobility(ap_bar_v, s_f);
                            const double v_f = (1.0 - beta) * mesh.volume[static_cast<size_t>(pn)] + beta * mesh.volume[static_cast<size_t>(nb)];
                            const Vec3 uf_old_eff = has_old2 ? (u_face_old_n[sf] * 2.0 - u_face_old2_n[sf] * 0.5) : u_face_old_n[sf];
                            const Vec3 ub_old_eff = has_old2 ? (u_bar_old_n[sf] * 2.0 - u_bar_old2_n[sf] * 0.5) : u_bar_old_n[sf];
                            const auto uf_t = ops::consistent_rhie_chow_face_velocity<double>(
                                ops::Vec3T<double>(u_bar), ops::Vec3T<double>(u_face_prev[sf]),
                                ops::Vec3T<double>(u_bar_prev[sf]), ops::Vec3T<double>(uf_old_eff),
                                ops::Vec3T<double>(ub_old_eff),
                                d_bar, mesh.faces.alpha[sf], ops::Vec3T<double>(s_f), ops::Vec3T<double>(mesh.fdelta(f)),
                                p[static_cast<size_t>(nb)] - p[static_cast<size_t>(pn)], ops::Vec3T<double>(gp_bar),
                                alpha_u, cfg.rho, v_f, dt_safe, ap_bar, has_transient
                            );
                            const Vec3 uf{uf_t.x, uf_t.y, uf_t.z};
                            u_bar_curr[sf] = u_bar;
                            face_mass[sf] = cfg.rho * dot(uf, s_f);
                        } else {
                            if (region[static_cast<size_t>(pn)] != 0) {
                                face_mass[sf] = 0.0;
                                continue;
                            }
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            const int32_t bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                            if (bt == BC_INLET_VELOCITY) {
                                const auto& uv = pm.patches[static_cast<size_t>(pi)].u_val;
                                const Vec3 uin{uv[0], uv[1], uv[2]};
                                u_bar_curr[sf] = uin;
                                face_mass[sf] = cfg.rho * dot(uin, mesh.farea(f));
                            } else if (bt == BC_OUTLET_PRESSURE) {
                                const Vec3 up{ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]};
                                const double pb = pm.patches[static_cast<size_t>(pi)].p_val;
                                const Vec3 s_f = mesh.farea(f);
                                const double d_dir = directional_mobility(d_u[static_cast<size_t>(pn)], s_f);
                                const double ap_dir = directional_mobility(a_p_unrel[static_cast<size_t>(pn)], s_f);
                                const Vec3 uf_old_eff = has_old2 ? (u_face_old_n[sf] * 2.0 - u_face_old2_n[sf] * 0.5) : u_face_old_n[sf];
                                const Vec3 ub_old_eff = has_old2 ? (u_bar_old_n[sf] * 2.0 - u_bar_old2_n[sf] * 0.5) : u_bar_old_n[sf];
                                const auto uf_t = ops::consistent_rhie_chow_face_velocity<double>(
                                    ops::Vec3T<double>(up), ops::Vec3T<double>(u_face_prev[sf]),
                                    ops::Vec3T<double>(u_bar_prev[sf]), ops::Vec3T<double>(uf_old_eff),
                                    ops::Vec3T<double>(ub_old_eff),
                                    d_dir, mesh.faces.alpha[sf], ops::Vec3T<double>(s_f), ops::Vec3T<double>(mesh.fdelta(f)),
                                    pb - p[static_cast<size_t>(pn)], ops::Vec3T<double>(gp_now[static_cast<size_t>(pn)]),
                                    alpha_u, cfg.rho, mesh.volume[static_cast<size_t>(pn)], dt_safe,
                                    ap_dir, has_transient
                                );
                                const Vec3 uf{uf_t.x, uf_t.y, uf_t.z};
                                u_bar_curr[sf] = up;
                                face_mass[sf] = cfg.rho * dot(uf, s_f);
                            } else {
                                u_bar_curr[sf] = {};
                                face_mass[sf] = 0.0;
                            }
                        }
                    } catch (...) {
                        rc_failed.store(true, std::memory_order_relaxed);
                    }
                }
                if (rc_failed.load()) {
                    throw std::runtime_error("rhie_chow computation failed in OpenMP region");
                }

                // Assemble SPD pressure-correction Laplacian A_p
                linear::CSR<double> pmat = sparsity.create_zero_matrix();
                for (int64_t i = 0; i < n_cells; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0 || (pa.any_anchor && pa.is_anchor[si] != 0)) {
                        pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                        continue;
                    }
                    double diag = 0.0;
                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk];
                        const size_t sf = static_cast<size_t>(f);
                        const int64_t pn = mesh.faces.owner[sf];
                        const int64_t nb = mesh.faces.neighbor[sf];
                        const int64_t other = (pn == i) ? nb : pn;
                        if (other >= 0 && region[static_cast<size_t>(other)] == 0) {
                            const double beta = mesh.faces.beta[sf];
                            const Vec3 d_bar_v = d_u[static_cast<size_t>(pn)] * (1.0 - beta) + d_u[static_cast<size_t>(nb)] * beta;
                            const double d_f = directional_mobility(d_bar_v, mesh.farea(f));
                            const double gf = cfg.rho * d_f * mesh.faces.alpha[sf];
                            diag += gf;
                            if (!(pa.any_anchor && pa.is_anchor[static_cast<size_t>(other)] != 0)) {
                                pmat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] -= gf;
                            }
                        } else if (other < 0) {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                                diag += cfg.rho * directional_mobility(d_u[si], mesh.farea(f)) * mesh.faces.alpha[sf];
                            }
                        }
                    }
                    pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = std::max(diag, 1e-20);
                }

                const std::vector<double> div_star = ops::gather_cell_divergence(mesh, face_mass);
                std::vector<double> pc(static_cast<size_t>(n_cells), 0.0);
                std::vector<double> prhs(static_cast<size_t>(n_cells), 0.0);
                for (int nonorth = 0; nonorth < n_nonorth; ++nonorth) {
                    for (int64_t i = 0; i < n_cells; ++i) {
                        const size_t si = static_cast<size_t>(i);
                        prhs[si] = (region[si] == 0 && !(pa.any_anchor && pa.is_anchor[si] != 0)) ? -div_star[si] : 0.0;
                    }
                    if (nonorth > 0 && use_nonorth) {
                        const auto gpc = ops::compute_gradients_wls(mesh, pc, p_bc_eval, region.data(), 0);
                        std::vector<double> exp_flux(static_cast<size_t>(n_faces), 0.0);
                        for (int64_t f = mesh.split[1]; f < mesh.split[2]; ++f) {
                            const size_t sf = static_cast<size_t>(f);
                            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                            if (region[static_cast<size_t>(pn)] != 0 || region[static_cast<size_t>(nb)] != 0) continue;
                            const double beta = mesh.faces.beta[sf];
                            const Vec3 d_bar_v = d_u[static_cast<size_t>(pn)] * (1.0 - beta) + d_u[static_cast<size_t>(nb)] * beta;
                            const double d_f = directional_mobility(d_bar_v, mesh.farea(f));
                            const Vec3 gf = gpc[static_cast<size_t>(pn)] * (1.0 - beta) + gpc[static_cast<size_t>(nb)] * beta;
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                            exp_flux[sf] = cfg.rho * d_f * dot(kcorr, gf);
                        }
                        const auto src_no = ops::gather_cell_divergence(mesh, exp_flux);
                        for (int64_t i = 0; i < n_cells; ++i) {
                            if (region[static_cast<size_t>(i)] == 0 && !(pa.any_anchor && pa.is_anchor[static_cast<size_t>(i)] != 0)) {
                                prhs[static_cast<size_t>(i)] += src_no[static_cast<size_t>(i)];
                            }
                        }
                    }
                    if (!cached_p_amg || (pass == 0 && nonorth == 0 && (outer % 5 == 0))) {
                        cached_p_amg = std::make_unique<linear::AMG>(pmat);
                    }
                    const auto ps = linear::solve_pressure_system(
                        pmat, prhs, cfg.linear_solver, std::min(lin_tol, 1e-10),
                        is_simple ? 50 : 250, cached_p_amg.get(), is_simple ? 0.02 : 0.0
                    );
                    total_linear_iters += ps.iterations;
                    pc = ps.x;
                }
                ++total_p_solves;

                const auto gradpc = ops::compute_gradients_wls(mesh, pc, [&](int64_t f, double v, double& ov) {
                    const auto k = p_bc_eval(f, v, ov);
                    if (k == ops::ScalarBcKind::dirichlet) ov = 0.0;
                    return k;
                }, region.data(), 0, ops::ScalarBcKind::neumann_zero);

                // Update face_mass, pressure, and cell velocity
                for (int64_t f = 0; f < n_faces; ++f) {
                    const size_t sf = static_cast<size_t>(f);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    if (nb >= 0) {
                        if (region[static_cast<size_t>(pn)] != 0 || region[static_cast<size_t>(nb)] != 0) continue;
                        const double beta = mesh.faces.beta[sf];
                        const Vec3 d_bar_v = d_u[static_cast<size_t>(pn)] * (1.0 - beta) + d_u[static_cast<size_t>(nb)] * beta;
                        const double d_f = directional_mobility(d_bar_v, mesh.farea(f));
                        double corr = cfg.rho * d_f * mesh.faces.alpha[sf] * (pc[static_cast<size_t>(pn)] - pc[static_cast<size_t>(nb)]);
                        if (use_nonorth && mesh.is_corrected(f)) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const Vec3 gf = gradpc[static_cast<size_t>(pn)] * (1.0 - beta) + gradpc[static_cast<size_t>(nb)] * beta;
                            const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                            corr -= cfg.rho * d_f * dot(kcorr, gf);
                        }
                        face_mass[sf] += corr;
                    } else if (region[static_cast<size_t>(pn)] == 0) {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                            const double d_dir = directional_mobility(d_u[static_cast<size_t>(pn)], mesh.farea(f));
                            face_mass[sf] += cfg.rho * d_dir * mesh.faces.alpha[sf] * pc[static_cast<size_t>(pn)];
                        }
                    }
                }

                if (pa.any_anchor) {
                    project_component_zero_mean(pc, mesh.volume, pa);
                }
                for (int64_t i = 0; i < n_cells; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0) continue;
                    p[si] += alpha_p * pc[si];
                    ux[si] -= d_u[si].x * gradpc[si].x;
                    uy[si] -= d_u[si].y * gradpc[si].y;
                    uz[si] -= d_u[si].z * gradpc[si].z;
                }
                if (pa.any_anchor) {
                    project_component_zero_mean(p, mesh.volume, pa);
                }

                // Snapshot corrected face velocity history for consistent Rhie-Chow
                for (int64_t f = 0; f < n_faces; ++f) {
                    const size_t sf = static_cast<size_t>(f);
                    const double smag2 = norm2(mesh.farea(f));
                    if (smag2 > 1e-30) {
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        Vec3 ub_corr = u_bar_curr[sf];
                        if (nb >= 0 && region[static_cast<size_t>(pn)] == 0 && region[static_cast<size_t>(nb)] == 0) {
                            const double beta = mesh.faces.beta[sf];
                            ub_corr = Vec3{ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]} * (1.0 - beta) +
                                      Vec3{ux[static_cast<size_t>(nb)], uy[static_cast<size_t>(nb)], uz[static_cast<size_t>(nb)]} * beta;
                        } else if (nb < 0 && region[static_cast<size_t>(pn)] == 0) {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            const int32_t bt = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                            if (bt == BC_OUTLET_PRESSURE) {
                                ub_corr = Vec3{ux[static_cast<size_t>(pn)], uy[static_cast<size_t>(pn)], uz[static_cast<size_t>(pn)]};
                            }
                        }
                        const Vec3 sf_vec = mesh.farea(f);
                        const double smag = std::sqrt(smag2);
                        const double u_n = face_mass[sf] / (cfg.rho * smag);
                        const Vec3 n_unit = sf_vec / smag;
                        const Vec3 tang = ub_corr - n_unit * dot(ub_corr, n_unit);
                        u_face_prev[sf] = tang + n_unit * u_n;
                        u_bar_prev[sf] = ub_corr;
                    }
                }
            }
        }

        // Monolithic fluid + solid Energy / CHT solve if enabled
        if (cfg.enable_energy) {
            auto t_bc_eval = [&](int64_t f, double t_i, double& out_val) -> ops::ScalarBcKind {
                const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
                if (pi < 0) return ops::ScalarBcKind::internal;
                const auto& bc = pm.patches[static_cast<size_t>(pi)];
                if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
                if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
                if (bc.t_bc_type == TBC_FIXED_VALUE) {
                    out_val = bc.t_val;
                    return ops::ScalarBcKind::dirichlet;
                }
                out_val = t_i;
                return ops::ScalarBcKind::neumann_zero;
            };
            const std::vector<Vec3> grad_t = ops::compute_gradients_wls(mesh, temp, t_bc_eval, region.data(), -2, ops::ScalarBcKind::empty);
            linear::CSR<double> tmat = sparsity.create_zero_matrix();
            std::vector<double> trhs(static_cast<size_t>(n_cells), 0.0);

            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                const double v_i = mesh.volume[si];
                const double a_dt_t = has_transient ? (cfg.rho * cfg.cp * v_i / dt_safe) : 0.0;
                const double stor = has_old2 ? (1.5 * a_dt_t) : a_dt_t;
                double diag_unrel = stor;
                double rhs_i = has_transient ? (a_dt_t * (has_old2 ? (2.0 * t_old_t[si] - 0.5 * t_old2_t[si]) : t_old_t[si])) : 0.0;

                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const int64_t other = (pn == i) ? nb : pn;
                    const double mf_cp = sign * face_mass[sf] * cfg.cp;

                    if (other >= 0) {
                        const double kf = harmonic_kappa(
                            kappa_cell[static_cast<size_t>(pn)],
                            kappa_cell[static_cast<size_t>(nb)],
                            mesh.faces.beta[sf]
                        );
                        const double diff = kf * mesh.faces.alpha[sf];
                        diag_unrel += diff + std::max(mf_cp, 0.0);
                        tmat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] += (-diff + std::min(mf_cp, 0.0));

                        if (use_nonorth && mesh.is_corrected(f)) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const double beta = mesh.faces.beta[sf];
                            const Vec3 gf = grad_t[static_cast<size_t>(pn)] * (1.0 - beta) + grad_t[static_cast<size_t>(nb)] * beta;
                            const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                            rhs_i += sign * kf * dot(gf, kcorr);
                        }
                    } else {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        const auto& bc = (pi >= 0) ? pm.patches[static_cast<size_t>(pi)] : SolverPatchBcC{};
                        if (pi >= 0 && (bc.bc_type == BC_EMPTY || bc.bc_type == BC_SYMMETRY)) continue;
                        const double diff = kappa_cell[si] * mesh.faces.alpha[sf];
                        if (pi >= 0 && bc.t_bc_type == TBC_FIXED_VALUE) {
                            diag_unrel += diff + std::max(mf_cp, 0.0);
                            rhs_i += (diff + std::max(-mf_cp, 0.0)) * bc.t_val;
                        } else if (pi >= 0 && bc.t_bc_type == TBC_FIXED_FLUX) {
                            rhs_i += bc.q_val * mesh.faces.area_mag[sf];
                            diag_unrel += std::max(mf_cp, 0.0);
                            rhs_i -= std::min(mf_cp, 0.0) * t_prev[si];
                        } else if (pi >= 0 && bc.t_bc_type == TBC_ROBIN_CHT) {
                            const double h_eff = 1.0 / (1.0 / std::max(bc.q_val, 1e-12) + 1.0 / std::max(diff / mesh.faces.area_mag[sf], 1e-12));
                            const double g_rob = h_eff * mesh.faces.area_mag[sf];
                            diag_unrel += g_rob;
                            rhs_i += g_rob * bc.t_val;
                        } else {
                            diag_unrel += std::max(mf_cp, 0.0);
                            rhs_i -= std::min(mf_cp, 0.0) * t_prev[si];
                        }
                    }
                }
                diag_unrel = std::max(diag_unrel, 1e-20);
                const double diag_rel = is_simple ? (diag_unrel / alpha_t) : diag_unrel;
                if (is_simple) {
                    rhs_i += ((1.0 - alpha_t) / alpha_t) * diag_unrel * t_prev[si];
                }
                tmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
                trhs[si] = rhs_i;
            }
            const auto ts = solve_bicgstab_dilu(tmat, trhs, sparsity.diag_pos, std::min(lin_tol, 1e-10), 600, &temp);
            total_linear_iters += ts.iterations;
            temp = ts.x;
        }

        if (use_aa) {
            const auto x_in = pack_aa_state(ux_prev, uy_prev, uz_prev, p_prev, fm_prev, t_prev);
            const auto g_out = pack_aa_state(ux, uy, uz, p, face_mass, temp);
            const auto inv_sc = build_aa_block_inv_scale(mesh, ux, uy, uz, p, face_mass, temp, cfg.rho, cfg.enable_energy != 0);
            const auto x_acc = aa.step_scaled(x_in, g_out, inv_sc.data());
            const size_t n4 = static_cast<size_t>(n_cells);
            const size_t nf_sz = static_cast<size_t>(n_faces);
            for (size_t i = 0; i < n4; ++i) {
                ux[i] = x_acc[i]; uy[i] = x_acc[n4 + i]; uz[i] = x_acc[2 * n4 + i]; p[i] = x_acc[3 * n4 + i];
            }
            for (size_t f = 0; f < nf_sz; ++f) face_mass[f] = x_acc[4 * n4 + f];
            if (cfg.enable_energy) {
                for (size_t i = 0; i < n4; ++i) temp[i] = x_acc[4 * n4 + nf_sz + i];
            }
            if (pa.any_anchor) project_component_zero_mean(p, mesh.volume, pa);
            rebuild_face_velocity_history(mesh, region, ux, uy, uz, face_mass, cfg.rho, u_face_prev, u_bar_prev);
        }

        const OuterResidualStats stats = compute_outer_residuals(
            mesh, region, has_fluid_cells, cfg.rho, tol_rel,
            ux, uy, uz, p, temp, ux_prev, uy_prev, uz_prev, p_prev, t_prev, face_mass, cfg.enable_energy != 0
        );
        res_u = stats.res_u;
        res_p = stats.res_p;
        res_t = stats.res_t;
        max_cont_err = stats.max_cont_err;
        mass_imb = stats.mass_imb;
        outer_done = outer + 1;
        if (div_guard.is_diverged(outer, has_transient, region, stats.all_finite, res_u, ux, uy, uz, p, temp, cfg.enable_energy != 0)) {
            div_guard.restore(ux, uy, uz, p, temp, face_mass);
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                u_io[3 * i + 0] = ux[si]; u_io[3 * i + 1] = uy[si]; u_io[3 * i + 2] = uz[si];
                p_io[i] = p[si];
                if (cfg.enable_energy && t_io) t_io[i] = temp[si];
            }
            if (face_mass_out) {
                for (int64_t f = 0; f < n_faces; ++f) {
                    face_mass_out[mesh.faces.orig_face_id[static_cast<size_t>(f)]] = face_mass[static_cast<size_t>(f)];
                }
            }
            const auto t_div = std::chrono::steady_clock::now();
            if (report_out) {
                *report_out = SolverReportC{};
                report_out->status = CFD_SOLVER_DIVERGED;
                report_out->iterations = outer_done;
                report_out->converged = 0;
                report_out->pressure_solves = total_p_solves;
                report_out->n_seg0_fast = mesh.n_seg0();
                report_out->n_seg1_corr = mesh.n_seg1();
                report_out->residual_u = res_u;
                report_out->residual_p = res_p;
                report_out->residual_t = res_t;
                report_out->max_continuity_err = max_cont_err;
                report_out->mass_imbalance = mass_imb;
                report_out->linear_iters_total = total_linear_iters;
                report_out->aa_steps_accepted = aa.accepted_steps;
                report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t_div - t0).count();
            }
            return CFD_SOLVER_DIVERGED;
        }
        div_guard.snapshot(ux, uy, uz, p, temp, face_mass);

        const bool flow_ok = !has_fluid_cells ||
            (std::isfinite(res_u) && std::isfinite(res_p) && std::isfinite(max_cont_err) &&
             res_u <= tol_rel && res_p <= tol_rel && max_cont_err <= stats.cont_tol);
        const bool temp_ok = !cfg.enable_energy || (std::isfinite(res_t) && res_t <= tol_rel);
        if ((is_simple && flow_ok && temp_ok && outer >= 2) || (!is_simple && flow_ok && temp_ok)) {
            converged = true;
            if (is_simple) break;
        }
    }

    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        u_io[3 * i + 0] = ux[si];
        u_io[3 * i + 1] = uy[si];
        u_io[3 * i + 2] = uz[si];
        p_io[i] = p[si];
        if (cfg.enable_energy && t_io) t_io[i] = temp[si];
    }
    if (face_mass_out) {
        for (int64_t f = 0; f < n_faces; ++f) {
            const int64_t orig = mesh.faces.orig_face_id[static_cast<size_t>(f)];
            face_mass_out[orig] = face_mass[static_cast<size_t>(f)];
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (report_out) {
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = outer_done;
        report_out->converged = converged ? 1 : 0;
        report_out->pressure_solves = total_p_solves;
        report_out->n_seg0_fast = mesh.n_seg0();
        report_out->n_seg1_corr = mesh.n_seg1();
        report_out->n_seg2_halo_fast = mesh.n_seg2();
        report_out->n_seg3_halo_corr = mesh.n_seg3();
        report_out->residual_u = res_u;
        report_out->residual_p = res_p;
        report_out->residual_t = res_t;
        report_out->max_continuity_err = max_cont_err;
        report_out->elapsed_ms = ms;
        report_out->mass_imbalance = mass_imb;
        report_out->linear_iters_total = total_linear_iters;
        report_out->aa_steps_accepted = aa.accepted_steps;
        report_out->final_cfl = 0.0;
    }
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
