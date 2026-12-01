#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cfd_solver {

#if defined(CFD_ENABLE_CUDA) || defined(__CUDACC__)

int32_t solve_scalar_linear_gpu_impl(
    const FvmMeshLayout& mesh,
    const double* diag64, const double* a_on64, const double* a_no64,
    const double* rhs64, double* x64_io,
    int32_t precond_mode, int32_t backend_mode, bool enable_thomas_lines,
    double tol_rel, int32_t max_iters,
    int32_t* iters_out = nullptr, double* final_res_out = nullptr, double* gpu_ms_out = nullptr
);

int32_t verify_gpu_precond_parity_impl(
    int32_t n_cells, int32_t precond_mode, int32_t backend_mode,
    double* max_err_out, int32_t* iters_out, double* gpu_ms_out
);

#else

// Inline CPU BiCGSTAB fallback when compiled without CUDA enabled.
inline int32_t solve_scalar_linear_gpu_impl(
    const FvmMeshLayout& mesh,
    const double* diag64, const double* a_on64, const double* a_no64,
    const double* rhs64, double* x64_io,
    int32_t /*precond_mode*/, int32_t /*backend_mode*/, bool /*enable_thomas_lines*/,
    double tol_rel, int32_t max_iters,
    int32_t* iters_out = nullptr, double* final_res_out = nullptr, double* gpu_ms_out = nullptr
) {
    if (!diag64 || !a_on64 || !rhs64 || !x64_io || mesh.n_cells <= 0) return CFD_SOLVER_INVALID_ARGUMENT;
    const int64_t nc = mesh.n_cells;
    const double* a_no = a_no64 ? a_no64 : a_on64;
    auto matvec = [&](const std::vector<double>& x, std::vector<double>& y) {
        y.resize(static_cast<size_t>(nc));
        for (int64_t i = 0; i < nc; ++i) {
            double s = diag64[i] * x[static_cast<size_t>(i)];
            int64_t r0 = 0, r1 = 0;
            mesh.cell_faces.row_bounds(i, r0, r1);
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const int8_t sgn = mesh.cell_faces.signs[static_cast<size_t>(k)];
                const int64_t other = (sgn > 0) ? mesh.faces.neighbor[static_cast<size_t>(f)]
                                                : mesh.faces.owner[static_cast<size_t>(f)];
                if (other >= 0) s += ((sgn > 0) ? a_on64[f] : a_no[f]) * x[static_cast<size_t>(other)];
            }
            y[static_cast<size_t>(i)] = s;
        }
    };
    std::vector<double> x(x64_io, x64_io + nc), r(static_cast<size_t>(nc));
    std::vector<double> p(static_cast<size_t>(nc), 0.0), v(static_cast<size_t>(nc), 0.0);
    std::vector<double> s(static_cast<size_t>(nc)), t(static_cast<size_t>(nc));
    matvec(x, v);
    for (int64_t i = 0; i < nc; ++i) r[static_cast<size_t>(i)] = rhs64[i] - v[static_cast<size_t>(i)];
    double r_norm = tree_norm(r), rho_prev = 1.0, alpha = 1.0, omega = 1.0;
    const double tol_abs = (std::max)(1e-15, tol_rel * r_norm);
    std::vector<double> rhat = r;
    std::fill(v.begin(), v.end(), 0.0);
    int32_t it_used = 0;
    for (int32_t it = 1; it <= max_iters && r_norm > tol_abs; ++it) {
        const double rho = tree_dot(rhat, r);
        if (std::abs(rho) <= 1e-30) break;
        const double beta = (rho / rho_prev) * (alpha / omega);
        for (int64_t i = 0; i < nc; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        matvec(p, v);
        const double rtv = tree_dot(rhat, v);
        if (std::abs(rtv) <= 1e-30) break;
        alpha = rho / rtv;
        for (int64_t i = 0; i < nc; ++i) s[i] = r[i] - alpha * v[i];
        matvec(s, t);
        const double tt = tree_dot(t, t);
        omega = (tt > 1e-30) ? (tree_dot(t, s) / tt) : 0.0;
        for (int64_t i = 0; i < nc; ++i) {
            x[i] += alpha * p[i] + omega * s[i];
            r[i] = s[i] - omega * t[i];
        }
        r_norm = tree_norm(r);
        rho_prev = rho;
        it_used = it;
        if (std::abs(omega) <= 1e-30) break;
    }
    std::copy(x.begin(), x.end(), x64_io);
    if (iters_out) *iters_out = it_used;
    if (final_res_out) *final_res_out = r_norm;
    if (gpu_ms_out) *gpu_ms_out = 0.0;
    return CFD_SOLVER_OK;
}

inline int32_t verify_gpu_precond_parity_impl(
    int32_t /*n_cells*/, int32_t /*precond_mode*/, int32_t /*backend_mode*/,
    double* /*max_err_out*/, int32_t* /*iters_out*/, double* /*gpu_ms_out*/
) {
    return CFD_SOLVER_INVALID_ARGUMENT;
}

#endif

} // namespace cfd_solver
