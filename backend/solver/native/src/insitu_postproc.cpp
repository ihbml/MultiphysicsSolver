#include "insitu_postproc.hpp"

#include "fvm_bc_common.hpp"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver {
namespace {

constexpr double kPi = 3.14159265358979323846;

inline double symmetric_3x3_lambda2_cardano(const double m[3][3]) noexcept {
    // Symmetric tensor M = S^2 + Omega^2; compute middle eigenvalue via trigonometric Cardano formula.
    const double q = (m[0][0] + m[1][1] + m[2][2]) / 3.0;
    double b[3][3]{
        {m[0][0] - q, m[0][1], m[0][2]},
        {m[1][0], m[1][1] - q, m[1][2]},
        {m[2][0], m[2][1], m[2][2] - q},
    };
    const double p2 =
        b[0][0] * b[0][0] + b[1][1] * b[1][1] + b[2][2] * b[2][2] +
        2.0 * (b[0][1] * b[0][1] + b[0][2] * b[0][2] + b[1][2] * b[1][2]);
    const double p = std::sqrt(std::max(0.0, p2 / 6.0));
    if (p <= 1e-15 * std::max(1.0, std::abs(q))) {
        return q;
    }

    const double inv_p = 1.0 / p;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            b[r][c] *= inv_p;
        }
    }
    const double det_b =
        b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1]) -
        b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0]) +
        b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0]);
    const double r = std::clamp(0.5 * det_b, -1.0, 1.0);
    const double phi = std::acos(r) / 3.0;

    std::array<double, 3> eig{};
    eig[0] = q + 2.0 * p * std::cos(phi);
    eig[2] = q + 2.0 * p * std::cos(phi + (2.0 * kPi / 3.0));
    eig[1] = 3.0 * q - eig[0] - eig[2];
    std::sort(eig.begin(), eig.end());
    return eig[1];
}

struct VelGradients {
    std::vector<double> ux, uy, uz;
    std::vector<Vec3> gx, gy, gz;
};

inline VelGradients compute_velocity_gradients(
    int64_t n_cells,
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const double* u_cell
) {
    VelGradients vg;
    const size_t nc = static_cast<size_t>(n_cells);
    vg.ux.resize(nc);
    vg.uy.resize(nc);
    vg.uz.resize(nc);
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        vg.ux[si] = u_cell[3 * i + 0];
        vg.uy[si] = u_cell[3 * i + 1];
        vg.uz[si] = u_cell[3 * i + 2];
    }

    auto compute_comp = [&](const std::vector<double>& field, int comp) {
        return ops::compute_gradients_wls(mesh, field, [&](int64_t f, double, double& bc_val) -> ops::ScalarBcKind {
            const int32_t pi = mesh.faces.patch_idx[static_cast<size_t>(f)];
            if (pi < 0) return ops::ScalarBcKind::neumann_zero;
            const SolverPatchBcC& p = pm.patches[static_cast<size_t>(pi)];
            if (p.bc_type == BC_WALL_NOSLIP) {
                bc_val = 0.0;
                return ops::ScalarBcKind::dirichlet;
            }
            if (p.bc_type == BC_INLET_VELOCITY || p.bc_type == BC_MOVING_WALL) {
                bc_val = p.u_val[comp];
                return ops::ScalarBcKind::dirichlet;
            }
            if (p.bc_type == BC_EMPTY) {
                return ops::ScalarBcKind::empty;
            }
            if (p.bc_type == BC_SYMMETRY) {
                return ops::ScalarBcKind::symmetry;
            }
            return ops::ScalarBcKind::neumann_zero;
        });
    };

    vg.gx = compute_comp(vg.ux, 0);
    vg.gy = compute_comp(vg.uy, 1);
    vg.gz = compute_comp(vg.uz, 2);
    return vg;
}

inline int64_t walk_cell_for_point(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    int64_t start_cell,
    const Vec3& pos,
    bool& exited_domain
) noexcept {
    exited_domain = false;
    int64_t curr = start_cell;
    if (curr < 0 || curr >= mesh.n_cells) return -1;

    for (int hop = 0; hop < 32; ++hop) {
        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(curr, r0, r1);
        double max_out = 0.0;
        int64_t exit_face = -1;
        int64_t next_cell = -1;

        for (int64_t k = r0; k < r1; ++k) {
            const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
            const size_t sf = static_cast<size_t>(f);
            const double sign = static_cast<double>(mesh.cell_faces.signs[static_cast<size_t>(k)]);
            const int64_t p = mesh.faces.owner[sf];
            const int64_t n = mesh.faces.neighbor[sf];

            if (n < 0) {
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_EMPTY) {
                    continue;
                }
            }

            const Vec3 sf_out = mesh.farea(f) * sign;
            const double area_mag = std::max(mesh.faces.area_mag[sf], 1e-30);
            const double signed_dist = dot(pos - mesh.fcenter(f), sf_out) / area_mag;
            if (signed_dist > 1e-11 && signed_dist > max_out) {
                max_out = signed_dist;
                exit_face = f;
                next_cell = (p == curr) ? n : p;
            }
        }

        if (exit_face < 0) {
            return curr;
        }
        if (next_cell < 0) {
            exited_domain = true;
            return curr;
        }
        curr = next_cell;
    }
    return curr;
}

inline int64_t find_initial_seed_cell(
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const Vec3& pos
) noexcept {
    int64_t best_c = 0;
    double best_d2 = norm2(pos - mesh.cell(0));
    for (int64_t c = 1; c < mesh.n_cells; ++c) {
        const double d2 = norm2(pos - mesh.cell(c));
        if (d2 < best_d2) {
            best_d2 = d2;
            best_c = c;
        }
    }
    bool exited = false;
    const int64_t walked = walk_cell_for_point(mesh, pm, best_c, pos, exited);
    return (walked >= 0) ? walked : best_c;
}

inline Vec3 eval_velocity_in_cell(const FvmMeshLayout& mesh, const VelGradients& vg, int64_t c, const Vec3& x) noexcept {
    const size_t sc = static_cast<size_t>(c);
    const Vec3 dr = x - mesh.cell(c);
    return {
        vg.ux[sc] + dot(vg.gx[sc], dr),
        vg.uy[sc] + dot(vg.gy[sc], dr),
        vg.uz[sc] + dot(vg.gz[sc], dr),
    };
}

} // namespace

int32_t compute_insitu_fields_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const double* u_cell,
    double rho,
    double mu,
    double* q_out,
    double* lambda2_out,
    double* wss_out,
    double* yplus_out
) {
    if (n_cells <= 0 || n_faces <= 0 || !(rho > 0.0) || !(mu >= 0.0) ||
        !owner || !neighbour || !cell_centres || !cell_volumes || !face_centres || !face_areas || !u_cell) {
        throw std::invalid_argument("invalid argument passed to compute_insitu_fields_impl");
    }

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour,
        cell_centres, cell_volumes, face_centres, face_areas,
        pm.face_patch_orig.data()
    );
    const VelGradients vg = compute_velocity_gradients(n_cells, mesh, pm, u_cell);

    if (q_out || lambda2_out) {
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_cells > 2048)
        for (int64_t i = 0; i < n_cells; ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t si = static_cast<size_t>(i);
                const double g[3][3]{
                    {vg.gx[si].x, vg.gx[si].y, vg.gx[si].z},
                    {vg.gy[si].x, vg.gy[si].y, vg.gy[si].z},
                    {vg.gz[si].x, vg.gz[si].y, vg.gz[si].z},
                };
                double s[3][3]{};
                double w[3][3]{};
                double s2_norm = 0.0;
                double w2_norm = 0.0;
                for (int r = 0; r < 3; ++r) {
                    for (int c = 0; c < 3; ++c) {
                        const double sij = 0.5 * (g[r][c] + g[c][r]);
                        const double wij = 0.5 * (g[r][c] - g[c][r]);
                        s[r][c] = sij;
                        w[r][c] = wij;
                        s2_norm += sij * sij;
                        w2_norm += wij * wij;
                    }
                }
                if (q_out) {
                    q_out[i] = 0.5 * (w2_norm - s2_norm);
                }
                if (lambda2_out) {
                    double m[3][3]{};
                    for (int r = 0; r < 3; ++r) {
                        for (int c = 0; c < 3; ++c) {
                            double acc = 0.0;
                            for (int k = 0; k < 3; ++k) {
                                acc += s[r][k] * s[k][c] + w[r][k] * w[k][c];
                            }
                            m[r][c] = acc;
                        }
                    }
                    lambda2_out[i] = symmetric_3x3_lambda2_cardano(m);
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("OpenMP failure in compute_insitu_fields_impl (Q/lambda2)");
        }
    }

    if (wss_out || yplus_out) {
        if (wss_out) std::fill(wss_out, wss_out + 3 * n_faces, 0.0);
        if (yplus_out) std::fill(yplus_out, yplus_out + n_faces, 0.0);

        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) if (n_faces > 4096)
        for (int64_t f = 0; f < n_faces; ++f) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                const size_t sf = static_cast<size_t>(f);
                if (mesh.faces.neighbor[sf] >= 0) continue;
                const int32_t pi = mesh.faces.patch_idx[sf];
                if (pi < 0) continue;
                const SolverPatchBcC& pbc = pm.patches[static_cast<size_t>(pi)];
                if (pbc.bc_type != BC_WALL_NOSLIP && pbc.bc_type != BC_MOVING_WALL) continue;

                const int64_t p = mesh.faces.owner[sf];
                const size_t sp = static_cast<size_t>(p);
                const Vec3 s_vec = mesh.farea(f);
                const double s_mag = std::max(mesh.faces.area_mag[sf], 1e-30);
                const Vec3 n_out = s_vec / s_mag;
                const Vec3 n_in = -n_out;
                const Vec3 xf = mesh.fcenter(f);
                const Vec3 xp = mesh.cell(p);
                const double xi1 = std::max(dot(xp - xf, n_in), 1e-12);

                const Vec3 uw = (pbc.bc_type == BC_MOVING_WALL)
                    ? Vec3{pbc.u_val[0], pbc.u_val[1], pbc.u_val[2]}
                    : Vec3{0.0, 0.0, 0.0};
                const Vec3 up{vg.ux[sp] - uw.x, vg.uy[sp] - uw.y, vg.uz[sp] - uw.z};
                const Vec3 ut1 = up - n_out * dot(up, n_out);

                // Look for an interior neighbor aligned with inward normal for 2nd-order quadratic wall derivative.
                int64_t best_n = -1;
                double best_xi2 = 0.0;
                double best_align = 0.85;
                int64_t r0 = 0, r1 = 0;
                mesh.cell_faces.row_bounds(p, r0, r1);
                for (int64_t k = r0; k < r1; ++k) {
                    const int64_t fk = mesh.cell_faces.faces[static_cast<size_t>(k)];
                    const int64_t o = mesh.faces.owner[static_cast<size_t>(fk)];
                    const int64_t nb = mesh.faces.neighbor[static_cast<size_t>(fk)];
                    if (nb < 0) continue;
                    const int64_t cand = (o == p) ? nb : o;
                    const Vec3 dc = mesh.cell(cand) - xp;
                    const double dc_norm = norm(dc);
                    if (dc_norm <= 1e-15) continue;
                    const double align = dot(dc, n_in) / dc_norm;
                    const double xi2 = dot(mesh.cell(cand) - xf, n_in);
                    if (align > best_align && xi2 > 1.05 * xi1) {
                        best_align = align;
                        best_n = cand;
                        best_xi2 = xi2;
                    }
                }

                Vec3 dudn = ut1 / xi1;
                if (best_n >= 0) {
                    const size_t sn = static_cast<size_t>(best_n);
                    const Vec3 un{vg.ux[sn] - uw.x, vg.uy[sn] - uw.y, vg.uz[sn] - uw.z};
                    const Vec3 ut2 = un - n_out * dot(un, n_out);
                    const double denom = xi1 * best_xi2 * (best_xi2 - xi1);
                    if (denom > 1e-30) {
                        dudn = (ut1 * (best_xi2 * best_xi2) - ut2 * (xi1 * xi1)) / denom;
                    }
                }

                const Vec3 tau = dudn * mu;
                const int64_t orig_f = mesh.faces.orig_face_id[sf];
                if (wss_out) {
                    wss_out[3 * orig_f + 0] = tau.x;
                    wss_out[3 * orig_f + 1] = tau.y;
                    wss_out[3 * orig_f + 2] = tau.z;
                }
                if (yplus_out) {
                    const double tau_mag = norm(tau);
                    const double u_tau = std::sqrt(tau_mag / rho);
                    yplus_out[orig_f] = (mu > 0.0) ? (rho * xi1 * u_tau / mu) : 0.0;
                }
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        }
        if (failed.load()) {
            throw std::runtime_error("OpenMP failure in compute_insitu_fields_impl (WSS)");
        }
    }

    return CFD_SOLVER_OK;
}

int32_t trace_streamlines_impl(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const double* u_cell,
    int32_t n_seeds,
    const double* seed_xyz,
    const int64_t* seed_cells,
    double dt_step,
    int32_t max_steps,
    double* points_out,
    int32_t* counts_out
) {
    if (n_cells <= 0 || n_faces <= 0 || n_seeds <= 0 || max_steps <= 0 || !(dt_step > 0.0) ||
        !owner || !neighbour || !cell_centres || !cell_volumes || !face_centres || !face_areas ||
        !u_cell || !seed_xyz || !points_out || !counts_out) {
        throw std::invalid_argument("invalid argument passed to trace_streamlines_impl");
    }

    const PatchMap pm = build_patch_map(n_faces, neighbour, n_patches, patches_in);
    const FvmMeshLayout mesh = build_fvm_mesh_layout(
        n_cells, n_faces, owner, neighbour,
        cell_centres, cell_volumes, face_centres, face_areas,
        pm.face_patch_orig.data()
    );
    const VelGradients vg = compute_velocity_gradients(n_cells, mesh, pm, u_cell);

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(dynamic, 4) if (n_seeds > 16)
    for (int32_t s = 0; s < n_seeds; ++s) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            Vec3 pos{seed_xyz[3 * s + 0], seed_xyz[3 * s + 1], seed_xyz[3 * s + 2]};
            int64_t cell = (seed_cells && seed_cells[s] >= 0 && seed_cells[s] < n_cells)
                ? seed_cells[s]
                : find_initial_seed_cell(mesh, pm, pos);

            int32_t count = 0;
            const int64_t base_off = static_cast<int64_t>(s) * static_cast<int64_t>(max_steps);
            points_out[3 * (base_off + 0) + 0] = pos.x;
            points_out[3 * (base_off + 0) + 1] = pos.y;
            points_out[3 * (base_off + 0) + 2] = pos.z;
            count = 1;

            for (int32_t step = 1; step < max_steps; ++step) {
                const Vec3 k1 = eval_velocity_in_cell(mesh, vg, cell, pos);
                if (norm(k1) < 1e-12) break;

                bool ex = false;
                const Vec3 x2 = pos + k1 * (0.5 * dt_step);
                const int64_t c2 = walk_cell_for_point(mesh, pm, cell, x2, ex);
                const Vec3 k2 = eval_velocity_in_cell(mesh, vg, c2 >= 0 ? c2 : cell, x2);

                const Vec3 x3 = pos + k2 * (0.5 * dt_step);
                const int64_t c3 = walk_cell_for_point(mesh, pm, c2 >= 0 ? c2 : cell, x3, ex);
                const Vec3 k3 = eval_velocity_in_cell(mesh, vg, c3 >= 0 ? c3 : cell, x3);

                const Vec3 x4 = pos + k3 * dt_step;
                const int64_t c4 = walk_cell_for_point(mesh, pm, c3 >= 0 ? c3 : cell, x4, ex);
                const Vec3 k4 = eval_velocity_in_cell(mesh, vg, c4 >= 0 ? c4 : cell, x4);

                const Vec3 next_pos = pos + (k1 + 2.0 * k2 + 2.0 * k3 + k4) * (dt_step / 6.0);
                bool exited_domain = false;
                const int64_t next_cell = walk_cell_for_point(mesh, pm, cell, next_pos, exited_domain);
                if (exited_domain || next_cell < 0) {
                    break;
                }
                pos = next_pos;
                cell = next_cell;
                points_out[3 * (base_off + count) + 0] = pos.x;
                points_out[3 * (base_off + count) + 1] = pos.y;
                points_out[3 * (base_off + count) + 2] = pos.z;
                ++count;
            }
            counts_out[s] = count;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("OpenMP failure in trace_streamlines_impl");
    }
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
