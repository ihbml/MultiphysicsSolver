#include "cfd_solver_abi.h"
#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"
#include "thermo_eos.hpp"
#include "turbulence_rans.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {
namespace {

constexpr double kPi = 3.14159265358979323846;

inline double harmonic_balance_E(int n, int m, int n_harmonics) noexcept {
    if (n == m) return 0.0;
    const int n_t = 2 * n_harmonics + 1;
    const double sgn = ((std::abs(n - m) & 1) != 0) ? -0.5 : 0.5;
    return sgn / std::sin(kPi * static_cast<double>(n - m) / static_cast<double>(n_t));
}

inline double hb_local_pseudo_dt(double cfl, double nu_conv_cell, double omega, int n_harmonics) noexcept {
    return cfl / std::max(nu_conv_cell + std::abs(omega) * static_cast<double>(n_harmonics), 1e-12);
}

inline PatchMap build_slice_patch_map(
    int64_t n_faces,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const SolverHarmonicConfigC& hb_cfg,
    int slice_idx,
    int n_t
) {
    PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const double phase = 2.0 * kPi * static_cast<double>(slice_idx) / static_cast<double>(n_t);
    const double c_mod = std::cos(phase);
    if (hb_cfg.forcing_patch_id >= 0 && hb_cfg.forcing_patch_id < n_patches) {
        auto& fp = pm.patches[static_cast<size_t>(hb_cfg.forcing_patch_id)];
        fp.u_val[0] += hb_cfg.forcing_amp_u[0] * c_mod;
        fp.u_val[1] += hb_cfg.forcing_amp_u[1] * c_mod;
        fp.u_val[2] += hb_cfg.forcing_amp_u[2] * c_mod;
        fp.p_val += hb_cfg.forcing_amp_p * c_mod;
    }
    return pm;
}

} // namespace

int32_t run_harmonic_balance_impl(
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
    const SolverExecConfigC* exec_cfg,
    const SolverThermoConfigC* thermo_cfg,
    const SolverTurbulenceConfigC* turb_cfg,
    const SolverHarmonicConfigC* hb_cfg_in,
    double* u_slices_io,
    double* p_slices_io,
    double* t_slices_io,
    double* turb_slices_io,
    SolverReportC* report_out
) {
    (void)exec_cfg;
    const auto t0 = std::chrono::steady_clock::now();
    if (!hb_cfg_in || !u_slices_io || !p_slices_io || !report_out) {
        throw std::invalid_argument("null argument in run_harmonic_balance_impl");
    }
    if (!(cfg.rho > 0.0) || !(cfg.mu > 0.0)) {
        throw std::invalid_argument("rho and mu must be positive in Harmonic Balance");
    }

    const SolverHarmonicConfigC hb_cfg = *hb_cfg_in;
    const int n_h = std::clamp(hb_cfg.n_harmonics, 1, 3);
    const int n_t = 2 * n_h + 1;
    const double omega = hb_cfg.omega_rad_s;
    const double cfl_hb = (hb_cfg.pseudo_cfl_hb > 0.0) ? hb_cfg.pseudo_cfl_hb : 0.8;
    const int max_hb_iters = std::max(1, hb_cfg.max_hb_iters > 0 ? hb_cfg.max_hb_iters : cfg.max_iters);
    const double tol_hb = (hb_cfg.tol_hb > 0.0) ? hb_cfg.tol_hb : (cfg.tol_rel > 0.0 ? cfg.tol_rel : 1e-6);

    const PatchMap base_pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes,
        face_centres, face_areas, base_pm.face_patch_orig.data()
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    std::vector<int32_t> region;
    std::vector<double> kappa_cell;
    bool has_fluid = false;
    validate_region_and_kappa(n_cells, cell_region, cell_kappa, cfg.kappa, region, kappa_cell, has_fluid);

    bool need_anchor = false;
    const int64_t anchor_cell = find_pressure_anchor_state(
        n_cells, n_faces, mesh, base_pm, region, has_fluid, need_anchor
    );

    thermo::EosParams eos{};
    eos.rho_const = cfg.rho;
    eos.mu_const = cfg.mu;
    eos.cp_const = cfg.cp;
    eos.kappa_const = cfg.kappa;
    eos.t_ref = cfg.t_ref;
    if (thermo_cfg) {
        eos.eos = static_cast<thermo::EosKind>(thermo_cfg->eos_mode);
        eos.p_ref = thermo_cfg->p_ref;
        eos.r_specific = (thermo_cfg->r_specific > 0.0) ? thermo_cfg->r_specific : 287.058;
        eos.gamma = (thermo_cfg->gamma > 1.0) ? thermo_cfg->gamma : 1.4;
    }

    const bool has_energy = (cfg.enable_energy != 0) && (t_slices_io != nullptr);
    const bool has_turb = (turb_cfg != nullptr) && (turb_cfg->model != TURB_LAMINAR) && (turb_slices_io != nullptr);

    const size_t nc = static_cast<size_t>(n_cells);
    const size_t nf = static_cast<size_t>(n_faces);

    // Per-slice full field storage [N_T][n_cells]
    struct SliceState {
        PatchMap pm;
        std::vector<double> ux, uy, uz, p, temp, k_turb, w_turb, rho;
        std::vector<double> face_mass;
        std::vector<Vec3> d_u;
    };
    std::vector<SliceState> slices(static_cast<size_t>(n_t));
    for (int s = 0; s < n_t; ++s) {
        auto& st = slices[static_cast<size_t>(s)];
        st.pm = build_slice_patch_map(n_faces, neighbour, n_patches, patches_in, hb_cfg, s, n_t);
        st.ux.resize(nc, 0.0);
        st.uy.resize(nc, 0.0);
        st.uz.resize(nc, 0.0);
        st.p.resize(nc, 0.0);
        st.temp.resize(nc, cfg.t_ref);
        st.k_turb.resize(nc, turb_cfg ? std::max(turb_cfg->k_inlet, 1e-8) : 1e-8);
        st.w_turb.resize(nc, turb_cfg ? std::max(turb_cfg->omega_inlet, 1e-4) : 1.0);
        st.rho.resize(nc, cfg.rho);
        st.face_mass.assign(nf, 0.0);
        st.d_u.assign(nc, Vec3{});

        for (size_t i = 0; i < nc; ++i) {
            if (region[i] == 0) {
                const size_t base_i = static_cast<size_t>(s) * nc + i;
                st.ux[i] = u_slices_io[3 * base_i + 0];
                st.uy[i] = u_slices_io[3 * base_i + 1];
                st.uz[i] = u_slices_io[3 * base_i + 2];
                st.p[i] = p_slices_io[base_i];
                if (has_energy) st.temp[i] = t_slices_io[base_i];
                if (has_turb) {
                    st.k_turb[i] = std::max(turb_slices_io[2 * base_i + 0], 1e-10);
                    st.w_turb[i] = std::max(turb_slices_io[2 * base_i + 1], 1e-6);
                }
                const thermo::ThermoState ts = thermo::eval_from_pT(eos, st.p[i], st.temp[i]);
                st.rho[i] = ts.rho;
            }
        }
        // Seed initial face_mass
        for (int64_t f = 0; f < n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            Vec3 uf{};
            double rf = st.rho[static_cast<size_t>(pn)];
            if (nb >= 0) {
                const double beta = mesh.faces.beta[sf];
                uf = Vec3{st.ux[pn], st.uy[pn], st.uz[pn]} * (1.0 - beta) +
                     Vec3{st.ux[nb], st.uy[nb], st.uz[nb]} * beta;
                rf = st.rho[pn] * (1.0 - beta) + st.rho[nb] * beta;
            } else {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi >= 0) {
                    const auto& pbc = st.pm.patches[static_cast<size_t>(pi)];
                    if (pbc.bc_type == BC_INLET_VELOCITY || pbc.bc_type == BC_MOVING_WALL) {
                        uf = {pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]};
                    } else if (pbc.bc_type == BC_OUTLET_PRESSURE) {
                        uf = {st.ux[pn], st.uy[pn], st.uz[pn]};
                    }
                }
            }
            st.face_mass[sf] = rf * dot(uf, mesh.farea(f));
        }
    }

    const double alpha_u = std::clamp(cfg.alpha_u > 0.0 ? cfg.alpha_u : 0.7, 0.05, 1.0);
    const double alpha_p = std::clamp(cfg.alpha_p > 0.0 ? cfg.alpha_p : 0.3, 0.05, 1.0);
    const double lin_tol = (cfg.linear_tol > 0.0) ? cfg.linear_tol : 1e-10;

    int iters_done = 0;
    int total_lin_iters = 0;
    bool converged = false;
    double last_res_u = 1.0, last_res_p = 1.0;

    // Harmonic Balance driver couples all N_T slices via omega * V_i * sum_{m} E_{nm} W_{i,m}
    for (int outer = 0; outer < max_hb_iters; ++outer) {
        double max_du_rel = 0.0;
        double max_dp_rel = 0.0;
        double u_ref_norm = 0.0;

        // Snapshot previous slice states so all N_T slices couple symmetrically within Jacobi/block pass
        std::vector<std::vector<double>> ux_snap(n_t), uy_snap(n_t), uz_snap(n_t), rho_snap(n_t), t_snap(n_t), k_snap(n_t), w_snap(n_t);
        for (int s = 0; s < n_t; ++s) {
            ux_snap[s] = slices[s].ux;
            uy_snap[s] = slices[s].uy;
            uz_snap[s] = slices[s].uz;
            rho_snap[s] = slices[s].rho;
            t_snap[s] = slices[s].temp;
            k_snap[s] = slices[s].k_turb;
            w_snap[s] = slices[s].w_turb;
        }

        for (int s = 0; s < n_t; ++s) {
            auto& st = slices[static_cast<size_t>(s)];
            const std::vector<double> ux_old = st.ux, uy_old = st.uy, uz_old = st.uz, p_old = st.p;

            auto compute_p_grad = [&](const std::vector<double>& pf) {
                return ops::compute_gradients_wls(mesh, pf, [&](int64_t f, double p_i, double& ov) -> ops::ScalarBcKind {
                    const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
                    if (pi < 0) return ops::ScalarBcKind::internal;
                    const auto& bc = st.pm.patches[static_cast<size_t>(pi)];
                    if (bc.bc_type == BC_OUTLET_PRESSURE) {
                        ov = bc.p_val;
                        return ops::ScalarBcKind::dirichlet;
                    }
                    if (bc.bc_type == BC_EMPTY) return ops::ScalarBcKind::empty;
                    if (bc.bc_type == BC_SYMMETRY) return ops::ScalarBcKind::symmetry;
                    ov = p_i;
                    return ops::ScalarBcKind::neumann_zero;
                });
            };
            const auto gp = compute_p_grad(st.p);

            for (int comp = 0; comp < 3; ++comp) {
                const auto& u_snap_c = (comp == 0) ? ux_snap : (comp == 1 ? uy_snap : uz_snap);
                const std::vector<double>& u_prev = (comp == 0) ? ux_old : (comp == 1 ? uy_old : uz_old);
                linear::CSR<double> mat = sparsity.create_zero_matrix();
                std::vector<double> rhs(nc, 0.0);

                for (int64_t i = 0; i < n_cells; ++i) {
                    const size_t si = static_cast<size_t>(i);
                    if (region[si] != 0) {
                        mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                        continue;
                    }
                    const double v_i = std::max(mesh.volume[si], 1e-30);
                    double diag_raw = 0.0;
                    double conv_visc_sum = 0.0;
                    double b_i = -((comp == 0) ? gp[si].x : (comp == 1 ? gp[si].y : gp[si].z)) * v_i;

                    int64_t r0 = 0, r1 = 0;
                    mesh.cell_faces.row_bounds(i, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const size_t sk = static_cast<size_t>(k);
                        const int64_t f = mesh.cell_faces.faces[sk];
                        const size_t sf = static_cast<size_t>(f);
                        const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                        const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                        const int64_t other = (pn == i) ? nb : pn;
                        const double af = cfg.mu * mesh.faces.alpha[sf];

                        if (other >= 0) {
                            const double mf = sgn * st.face_mass[sf];
                            const double a_nb = -(af + std::max(-mf, 0.0));
                            diag_raw += af + std::max(mf, 0.0);
                            conv_visc_sum += af + std::abs(mf);
                            mat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = a_nb;
                        } else {
                            const int32_t pi = mesh.faces.patch_idx[sf];
                            const auto bt = (pi >= 0) ? st.pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                            if (bt == BC_EMPTY || bt == BC_SYMMETRY || bt == BC_OUTLET_PRESSURE) {
                                // zero diffusive flux (or symmetry tangentially)
                            } else {
                                const double ubc = (bt == BC_WALL_NOSLIP) ? 0.0 : st.pm.patches[static_cast<size_t>(pi)].u_val[comp];
                                diag_raw += af;
                                b_i += af * ubc;
                            }
                        }
                    }

                    // HB pseudo-time stabilization + spectral coupling across ALL conserved slices W = rho * u
                    const double nu_conv = conv_visc_sum / std::max(st.rho[si] * v_i, 1e-30);
                    const double dtau = hb_local_pseudo_dt(cfl_hb, nu_conv, omega, n_h);
                    const double a_dtau = (st.rho[si] * v_i) / std::max(dtau, 1e-30);
                    double spectral_src = 0.0;
                    for (int m = 0; m < n_t; ++m) {
                        if (m == s) continue;
                        spectral_src += harmonic_balance_E(s, m, n_h) * (rho_snap[m][si] * u_snap_c[m][si]);
                    }
                    b_i += a_dtau * u_prev[si] - omega * v_i * spectral_src;
                    const double diag_tot = std::max(diag_raw + a_dtau, 1e-30);
                    const double diag_rel = diag_tot / alpha_u;
                    b_i += (diag_rel - diag_tot) * u_prev[si];
                    mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag_rel;
                    rhs[si] = b_i;
                    if (comp == 0) st.d_u[si].x = v_i / diag_rel;
                    else if (comp == 1) st.d_u[si].y = v_i / diag_rel;
                    else st.d_u[si].z = v_i / diag_rel;
                }
                const auto srep = linear::solve_bicgstab(mat, rhs, nullptr, std::min(lin_tol, 1e-9), 300, &u_prev);
                total_lin_iters += srep.iterations;
                if (comp == 0) st.ux = srep.x;
                else if (comp == 1) st.uy = srep.x;
                else st.uz = srep.x;
            }

            // Rhie-Chow & pressure correction for slice s
            const auto gp2 = compute_p_grad(st.p);
            for (int64_t f = 0; f < n_faces; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const Vec3 s_f = mesh.farea(f);
                if (nb >= 0) {
                    const double beta = mesh.faces.beta[sf];
                    const Vec3 up{st.ux[pn], st.uy[pn], st.uz[pn]};
                    const Vec3 un{st.ux[nb], st.uy[nb], st.uz[nb]};
                    const Vec3 u_bar = up * (1.0 - beta) + un * beta;
                    const Vec3 gp_bar = gp2[pn] * (1.0 - beta) + gp2[nb] * beta;
                    const Vec3 d_bar_v = st.d_u[pn] * (1.0 - beta) + st.d_u[nb] * beta;
                    const double d_bar = directional_mobility(d_bar_v, s_f);
                    const double rho_f = st.rho[pn] * (1.0 - beta) + st.rho[nb] * beta;
                    const double dp_diss = d_bar * (mesh.faces.alpha[sf] * (st.p[nb] - st.p[pn]) - dot(gp_bar, s_f));
                    st.face_mass[sf] = rho_f * (dot(u_bar, s_f) - dp_diss);
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    const auto bt = (pi >= 0) ? st.pm.patches[static_cast<size_t>(pi)].bc_type : BC_WALL_NOSLIP;
                    if (bt == BC_INLET_VELOCITY) {
                        const auto& uv = st.pm.patches[static_cast<size_t>(pi)].u_val;
                        st.face_mass[sf] = st.rho[pn] * dot(Vec3{uv[0], uv[1], uv[2]}, s_f);
                    } else if (bt == BC_OUTLET_PRESSURE) {
                        const double pb = st.pm.patches[static_cast<size_t>(pi)].p_val;
                        const double d_dir = directional_mobility(st.d_u[pn], s_f);
                        const double dp_diss = d_dir * (mesh.faces.alpha[sf] * (pb - st.p[pn]) - dot(gp2[pn], s_f));
                        st.face_mass[sf] = st.rho[pn] * (dot(Vec3{st.ux[pn], st.uy[pn], st.uz[pn]}, s_f) - dp_diss);
                    } else {
                        st.face_mass[sf] = 0.0;
                    }
                }
            }

            linear::CSR<double> pmat = sparsity.create_zero_matrix();
            std::vector<double> prhs(nc, 0.0);
            for (int64_t i = 0; i < n_cells; ++i) {
                const size_t si = static_cast<size_t>(i);
                if (region[si] != 0 || (need_anchor && i == anchor_cell)) {
                    pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = 1.0;
                    continue;
                }
                double pdiag = 0.0;
                double div_m = 0.0;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const double sgn = static_cast<double>(mesh.cell_faces.signs[sk]);
                    const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                    const int64_t other = (pn == i) ? nb : pn;
                    div_m += sgn * st.face_mass[sf];
                    const Vec3 s_f = mesh.farea(f);
                    if (other >= 0) {
                        const double beta = mesh.faces.beta[sf];
                        const Vec3 d_bar_v = st.d_u[pn] * (1.0 - beta) + st.d_u[nb] * beta;
                        const double coeff = (0.5 * (st.rho[pn] + st.rho[nb])) * directional_mobility(d_bar_v, s_f) * mesh.faces.alpha[sf];
                        pdiag += coeff;
                        pmat.val[static_cast<size_t>(sparsity.cell_face_csr_pos[sk])] = -coeff;
                    } else {
                        const int32_t pi = mesh.faces.patch_idx[sf];
                        if (pi >= 0 && st.pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                            pdiag += st.rho[si] * directional_mobility(st.d_u[si], s_f) * mesh.faces.alpha[sf];
                        }
                    }
                }
                // Spectral density derivative term in continuity for compressible HB
                double drho_dt_hb = 0.0;
                for (int m = 0; m < n_t; ++m) {
                    if (m != s) drho_dt_hb += harmonic_balance_E(s, m, n_h) * rho_snap[m][si];
                }
                pmat.val[static_cast<size_t>(sparsity.diag_pos[si])] = std::max(pdiag, 1e-30);
                prhs[si] = -(div_m + omega * mesh.volume[si] * drho_dt_hb);
            }

            const auto prep = linear::solve_pressure_system(pmat, prhs, cfg.linear_solver, std::min(lin_tol, 1e-10), 250);
            total_lin_iters += prep.iterations;
            std::vector<double> pcorr = prep.x;
            if (need_anchor) linear::project_volume_weighted_zero_mean(pcorr, mesh.volume, region, 0);
            const auto gpc = compute_p_grad(pcorr);

            for (size_t i = 0; i < nc; ++i) {
                if (region[i] != 0) continue;
                st.p[i] += alpha_p * pcorr[i];
                st.ux[i] -= st.d_u[i].x * gpc[i].x;
                st.uy[i] -= st.d_u[i].y * gpc[i].y;
                st.uz[i] -= st.d_u[i].z * gpc[i].z;
                if (has_energy || eos.eos != thermo::EosKind::Incompressible) {
                    const thermo::ThermoState ts = thermo::eval_from_pT(eos, st.p[i], st.temp[i]);
                    st.rho[i] = ts.rho;
                }
            }
            for (int64_t f = 0; f < n_faces; ++f) {
                const size_t sf = static_cast<size_t>(f);
                const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
                const Vec3 s_f = mesh.farea(f);
                if (nb >= 0) {
                    const double beta = mesh.faces.beta[sf];
                    const Vec3 d_bar_v = st.d_u[pn] * (1.0 - beta) + st.d_u[nb] * beta;
                    const double coeff = (0.5 * (st.rho[pn] + st.rho[nb])) * directional_mobility(d_bar_v, s_f) * mesh.faces.alpha[sf];
                    st.face_mass[sf] -= coeff * (pcorr[nb] - pcorr[pn]);
                } else {
                    const int32_t pi = mesh.faces.patch_idx[sf];
                    if (pi >= 0 && st.pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE) {
                        const double coeff = st.rho[pn] * directional_mobility(st.d_u[pn], s_f) * mesh.faces.alpha[sf];
                        st.face_mass[sf] += coeff * pcorr[pn];
                    }
                }
            }

            // Track convergence norm across all slices
            for (size_t i = 0; i < nc; ++i) {
                if (region[i] != 0) continue;
                const double du = std::hypot(st.ux[i] - ux_old[i], std::hypot(st.uy[i] - uy_old[i], st.uz[i] - uz_old[i]));
                max_du_rel = std::max(max_du_rel, du);
                max_dp_rel = std::max(max_dp_rel, std::abs(st.p[i] - p_old[i]));
                u_ref_norm = std::max(u_ref_norm, std::hypot(st.ux[i], std::hypot(st.uy[i], st.uz[i])));
            }
        }

        iters_done = outer + 1;
        last_res_u = max_du_rel / std::max(u_ref_norm, 1.0);
        last_res_p = max_dp_rel / std::max(cfg.rho * std::max(u_ref_norm * u_ref_norm, 1.0), 1.0);
        if (outer >= 3 && last_res_u < tol_hb && last_res_p < tol_hb) {
            converged = true;
            break;
        }
    }

    for (int s = 0; s < n_t; ++s) {
        const auto& st = slices[static_cast<size_t>(s)];
        for (size_t i = 0; i < nc; ++i) {
            const size_t base_i = static_cast<size_t>(s) * nc + i;
            u_slices_io[3 * base_i + 0] = st.ux[i];
            u_slices_io[3 * base_i + 1] = st.uy[i];
            u_slices_io[3 * base_i + 2] = st.uz[i];
            p_slices_io[base_i] = st.p[i];
            if (has_energy) t_slices_io[base_i] = st.temp[i];
            if (has_turb) {
                turb_slices_io[2 * base_i + 0] = st.k_turb[i];
                turb_slices_io[2 * base_i + 1] = st.w_turb[i];
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    *report_out = SolverReportC{};
    report_out->status = CFD_SOLVER_OK;
    report_out->iterations = iters_done;
    report_out->converged = converged ? 1 : 0;
    report_out->pressure_solves = iters_done * n_t;
    report_out->n_seg0_fast = mesh.n_seg0();
    report_out->n_seg1_corr = mesh.n_seg1();
    report_out->residual_u = last_res_u;
    report_out->residual_p = last_res_p;
    report_out->linear_iters_total = total_lin_iters;
    report_out->elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
