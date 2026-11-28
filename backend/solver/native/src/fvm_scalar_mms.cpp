#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

int32_t run_scalar_mms_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    double gamma,
    const double* u_const,
    const double* source_cell,
    const int32_t* bc_type_face,
    const double* bc_val_face,
    const SolverConfigC& cfg,
    double* phi_out,
    SolverReportC* report_out
) {
    const auto t0 = std::chrono::steady_clock::now();
    if (!(gamma > 0.0) || !std::isfinite(gamma)) {
        throw std::invalid_argument("scalar diffusivity gamma must be positive finite");
    }
    const Vec3 u_adv = u_const ? Vec3{u_const[0], u_const[1], u_const[2]} : Vec3{0.0, 0.0, 0.0};
    if (!std::isfinite(u_adv.x) || !std::isfinite(u_adv.y) || !std::isfinite(u_adv.z)) {
        throw std::invalid_argument("non-finite advection velocity");
    }
    for (int64_t i = 0; i < n_cells; ++i) {
        if (!std::isfinite(source_cell[i])) {
            throw std::invalid_argument("non-finite source_cell value");
        }
    }
    for (int64_t f = 0; f < n_faces; ++f) {
        if (neighbour[f] < 0 && bc_type_face[f] == 1 && !std::isfinite(bc_val_face[f])) {
            throw std::invalid_argument("non-finite boundary Dirichlet value");
        }
    }

    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas, nullptr
    );
    const linear::SparsityMap sparsity = linear::build_cell_sparsity(mesh);

    // Precompute face mass flux m_dot = u_adv . S_f on sorted faces
    std::vector<double> face_mdot(static_cast<size_t>(n_faces), 0.0);
    std::vector<int32_t> sorted_bc_type(static_cast<size_t>(n_faces), 0);
    std::vector<double> sorted_bc_val(static_cast<size_t>(n_faces), 0.0);
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t orig = mesh.faces.orig_face_id[sf];
        face_mdot[sf] = dot(u_adv, mesh.farea(f));
        sorted_bc_type[sf] = bc_type_face[orig];
        sorted_bc_val[sf] = bc_val_face[orig];
    }

    auto bc_eval = [&](int64_t f, double phi_i, double& out_val) -> ops::ScalarBcKind {
        const int32_t bt = sorted_bc_type[static_cast<size_t>(f)];
        if (bt == 1) {
            out_val = sorted_bc_val[static_cast<size_t>(f)];
            return ops::ScalarBcKind::dirichlet;
        }
        if (bt == 3) return ops::ScalarBcKind::empty;
        out_val = phi_i;
        return ops::ScalarBcKind::neumann_zero;
    };

    auto bc_face_val = [&](int64_t f, double phi_i) -> double {
        const int32_t bt = sorted_bc_type[static_cast<size_t>(f)];
        return (bt == 1) ? sorted_bc_val[static_cast<size_t>(f)] : phi_i;
    };

    std::vector<double> phi(static_cast<size_t>(n_cells), 0.0);
    const int max_picard = std::max(1, cfg.max_iters);
    const double picard_tol = (cfg.tol_rel > 0.0) ? cfg.tol_rel : 1e-11;
    const double lin_tol = (cfg.linear_tol > 0.0) ? std::min(cfg.linear_tol, 1e-11) : 1e-12;
    const bool use_nonorth = (cfg.enable_nonorth_corr != 0);

    double last_rel_change = 1.0;
    int iters_done = 0;
    bool converged = false;

    for (int it = 0; it < max_picard; ++it) {
        const std::vector<Vec3> grad = cfg.use_wls_grad
            ? ops::compute_gradients_wls(mesh, phi, bc_eval)
            : ops::compute_gradients_gg(mesh, phi, bc_face_val);

        linear::CSR<double> mat = sparsity.create_zero_matrix();
        std::vector<double> rhs(static_cast<size_t>(n_cells), 0.0);

        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_cells > 2048)
        for (int64_t i = 0; i < n_cells; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                double diag = 0.0;
                double rhs_i = source_cell[si] * mesh.volume[si];

                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(i, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const size_t sk = static_cast<size_t>(k);
                    const int64_t f = mesh.cell_faces.faces[sk];
                    const size_t sf = static_cast<size_t>(f);
                    const double sign = static_cast<double>(mesh.cell_faces.signs[sk]);
                    const int64_t p = mesh.faces.owner[sf];
                    const int64_t n = mesh.faces.neighbor[sf];
                    const int64_t other = (p == i) ? n : p;
                    const double mf = sign * face_mdot[sf]; // Outward from cell i
                    const double alpha = mesh.faces.alpha[sf];
                    const double diff = gamma * alpha;

                    if (other >= 0) {
                        const double m_out = std::max(mf, 0.0);
                        const double m_in = std::min(mf, 0.0); // <= 0
                        diag += diff + m_out;
                        const int off_pos = sparsity.cell_face_csr_pos[sk];
                        mat.val[static_cast<size_t>(off_pos)] += (-diff + m_in);

                        // Deferred correction from owner -> neighbor orientation (multiplied by sign = +-1)
                        const double m_orig = face_mdot[sf];
                        const double beta = mesh.faces.beta[sf];
                        const double phi_upw = (m_orig >= 0.0) ? phi[static_cast<size_t>(p)] : phi[static_cast<size_t>(n)];
                        double phi_ho = (1.0 - beta) * phi[static_cast<size_t>(p)] + beta * phi[static_cast<size_t>(n)];
                        double nonorth_flux = 0.0;
                        if (use_nonorth && mesh.is_corrected(f)) {
                            const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                            const Vec3 grad_f = grad[static_cast<size_t>(p)] * (1.0 - beta) +
                                                grad[static_cast<size_t>(n)] * beta;
                            const Vec3 skew{mesh.corr.skew_x[cidx], mesh.corr.skew_y[cidx], mesh.corr.skew_z[cidx]};
                            const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                            phi_ho += dot(grad_f, skew);
                            nonorth_flux = gamma * dot(grad_f, kcorr);
                        }
                        const double deferred = m_orig * (phi_ho - phi_upw) - nonorth_flux;
                        rhs_i -= sign * deferred;
                    } else {
                        const int32_t bt = sorted_bc_type[sf];
                        if (bt == 1) {
                            const double phi_b = sorted_bc_val[sf];
                            diag += diff;
                            rhs_i += (diff - mf) * phi_b;
                            if (use_nonorth && mesh.is_corrected(f)) {
                                const size_t cidx = static_cast<size_t>(mesh.correction_index(f));
                                const Vec3 kcorr{mesh.corr.kx[cidx], mesh.corr.ky[cidx], mesh.corr.kz[cidx]};
                                rhs_i += gamma * dot(grad[si], kcorr);
                            }
                        } else if (bt == 2) {
                            // Zero-gradient outflow/inflow: dphi/dn = 0 -> phi_f = phi_i
                            diag += mf;
                        }
                        // bt == 3 (empty): zero flux
                    }
                }
                mat.val[static_cast<size_t>(sparsity.diag_pos[si])] = diag;
                rhs[si] = rhs_i;
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("MMS matrix assembly failed in OpenMP region");
        }

        linear::SolveReport srep = linear::solve_bicgstab(mat, rhs, nullptr, lin_tol, 1000, &phi);
        if (!srep.converged) {
            linear::AMG amg(mat);
            auto srep2 = linear::solve_bicgstab(mat, rhs, &amg, lin_tol, 600, &srep.x);
            if (srep2.converged || srep2.eta_round < srep.eta_round) {
                srep = std::move(srep2);
            }
        }

        std::vector<double> diff_vec(static_cast<size_t>(n_cells));
        for (int64_t i = 0; i < n_cells; ++i) {
            diff_vec[static_cast<size_t>(i)] = srep.x[static_cast<size_t>(i)] - phi[static_cast<size_t>(i)];
            phi[static_cast<size_t>(i)] = srep.x[static_cast<size_t>(i)];
        }
        const double dnorm = tree_norm(diff_vec);
        const double pnorm = std::max(tree_norm(phi), 1e-30);
        last_rel_change = dnorm / pnorm;
        iters_done = it + 1;
        if (last_rel_change <= picard_tol && srep.converged) {
            converged = true;
            break;
        }
        if (last_rel_change <= picard_tol) {
            converged = true;
            break;
        }
    }

    for (int64_t i = 0; i < n_cells; ++i) {
        phi_out[i] = phi[static_cast<size_t>(i)];
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (report_out) {
        report_out->status = CFD_SOLVER_OK;
        report_out->iterations = iters_done;
        report_out->converged = converged ? 1 : 0;
        report_out->pressure_solves = 0;
        report_out->n_seg0_fast = mesh.n_seg0();
        report_out->n_seg1_corr = mesh.n_seg1();
        report_out->n_seg2_halo_fast = mesh.n_seg2();
        report_out->n_seg3_halo_corr = mesh.n_seg3();
        report_out->residual_u = last_rel_change;
        report_out->residual_p = 0.0;
        report_out->residual_t = last_rel_change;
        report_out->max_continuity_err = 0.0;
        report_out->elapsed_ms = ms;
        report_out->mass_imbalance = 0.0;
    }
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
