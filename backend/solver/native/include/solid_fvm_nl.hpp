#pragma once
// Nonlinear PK1 Neumann-boundary elimination (exact cell-local 9x9 Newton & consistent
// Jacobian inverse) plus adaptive secant-predictor load stepping for Solid-FVM.
// Included inside namespace cfd_solver::solid_fsi from solid_fvm.hpp.

namespace nl_detail {

inline bool invert_9x9(
    double a[9][9],
    double inv[9][9],
    double piv_tol = 1e-10,
    double* frob_norm_out = nullptr
) noexcept {
    for (int r = 0; r < 9; ++r) {
        for (int j = 0; j < 9; ++j) inv[r][j] = (r == j) ? 1.0 : 0.0;
    }
    for (int cl = 0; cl < 9; ++cl) {
        int piv = cl;
        double best = std::abs(a[cl][cl]);
        for (int r = cl + 1; r < 9; ++r) {
            const double av = std::abs(a[r][cl]);
            if (av > best) {
                best = av;
                piv = r;
            }
        }
        if (!(best > piv_tol) || !std::isfinite(best)) return false;
        if (piv != cl) {
            for (int j = 0; j < 9; ++j) {
                std::swap(a[cl][j], a[piv][j]);
                std::swap(inv[cl][j], inv[piv][j]);
            }
        }
        const double ip = 1.0 / a[cl][cl];
        for (int j = 0; j < 9; ++j) {
            a[cl][j] *= ip;
            inv[cl][j] *= ip;
        }
        for (int r = 0; r < 9; ++r) {
            if (r == cl) continue;
            const double fac = a[r][cl];
            for (int j = 0; j < 9; ++j) {
                a[r][j] -= fac * a[cl][j];
                inv[r][j] -= fac * inv[cl][j];
            }
        }
    }
    if (frob_norm_out) {
        double an2 = 0.0;
        for (int r = 0; r < 9; ++r) {
            for (int j = 0; j < 9; ++j) an2 += inv[r][j] * inv[r][j];
        }
        *frob_norm_out = std::sqrt(an2);
    }
    return true;
}

inline bool solve_9x9(
    double a[9][9],
    const double rhs[9],
    double sol[9],
    double piv_tol = 1e-12
) noexcept {
    double b[9];
    for (int r = 0; r < 9; ++r) b[r] = rhs[r];
    for (int cl = 0; cl < 9; ++cl) {
        int piv = cl;
        double best = std::abs(a[cl][cl]);
        for (int r = cl + 1; r < 9; ++r) {
            const double av = std::abs(a[r][cl]);
            if (av > best) {
                best = av;
                piv = r;
            }
        }
        if (!(best > piv_tol) || !std::isfinite(best)) return false;
        if (piv != cl) {
            for (int j = cl; j < 9; ++j) std::swap(a[cl][j], a[piv][j]);
            std::swap(b[cl], b[piv]);
        }
        const double ip = 1.0 / a[cl][cl];
        for (int r = cl + 1; r < 9; ++r) {
            const double fac = a[r][cl] * ip;
            for (int j = cl + 1; j < 9; ++j) a[r][j] -= fac * a[cl][j];
            b[r] -= fac * b[cl];
        }
    }
    for (int r = 8; r >= 0; --r) {
        double s = b[r];
        for (int j = r + 1; j < 9; ++j) s -= a[r][j] * sol[j];
        sol[r] = s / a[r][r];
        if (!std::isfinite(sol[r])) return false;
    }
    return true;
}

// Consistent PK1 directional derivative dP/dF[F, dT](dF) with base state recomputed from F.
inline Mat3 pk1_tangent_from_f(
    const Mat3& F,
    const Mat3& dF,
    const SolidMaterial& mat,
    int32_t material_model,
    double dT = 0.0
) noexcept {
    Mat3 s_svk{};
    Mat3 g_inv_t{};
    double ln_j = 0.0;
    if (material_model == SOLID_MAT_SVK) {
        const Mat3 e_gl = 0.5 * (F.transpose() * F - Mat3::identity());
        const double th = (dT != 0.0 && mat.alpha_T != 0.0) ? (mat.beta_T() * dT) : 0.0;
        s_svk = (2.0 * mat.mu()) * e_gl + Mat3::identity() * (mat.lambda() * e_gl.trace() - th);
    } else if (material_model == SOLID_MAT_NEO_HOOKEAN) {
        const double s_th = thermal_stretch(mat, dT);
        const Mat3 Fe = (s_th == 1.0) ? F : (F * (1.0 / s_th));
        const double j_det = Fe.det();
        ln_j = std::log((j_det > 1e-12) ? j_det : 1e-12);
        g_inv_t = Fe.inv_transpose();
    }
    return compute_pk1_tangent(F, g_inv_t, ln_j, s_svk, dF, mat, material_model, dT);
}

inline Vec3 neumann_kinv(const Vec3& n_u, double mub, double ke, const Vec3& v) noexcept {
    const double vn = dot(n_u, v);
    return (v - n_u * vn) * (1.0 / mub) + n_u * (vn / ke);
}

inline Mat3 mat3_from_vec9(const double v[9]) noexcept {
    return Mat3(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]);
}

inline void mat3_to_vec9(const Mat3& m, double v[9]) noexcept {
    v[0] = m(0, 0); v[1] = m(0, 1); v[2] = m(0, 2);
    v[3] = m(1, 0); v[4] = m(1, 1); v[5] = m(1, 2);
    v[6] = m(2, 0); v[7] = m(2, 1); v[8] = m(2, 2);
}

// Assemble exact 9x9 cell-local Neumann elimination Jacobian J_c(F_c) for cell c:
//   Phi_c(G_c) = G_c - G_b - sum_{f in N_c} [ (G_c n_f - K_p^{-1} P(I + G_c) n_f) d_n ] (x) w_f = 0
//   J_c(F_c)[E] = E - sum_{f in N_c} [ (E n_f - K_p^{-1} (dP/dF[F_c])[E] n_f) d_n ] (x) w_f.
inline void assemble_cell_neumann_jacobian_nl(
    int64_t c,
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<double>& face_mub,
    const SolidMaterial& mat,
    int32_t material_model,
    const Mat3& F_c,
    double jac[9][9],
    double dT_c = 0.0
) noexcept {
    for (int r = 0; r < 9; ++r) {
        for (int j = 0; j < 9; ++j) jac[r][j] = (r == j) ? 1.0 : 0.0;
    }
    const double mu = mat.mu();
    const double lam = mat.lambda();
    const double ke = mat.ke();
    Mat3 s_svk{};
    Mat3 g_inv_t{};
    double ln_j = 0.0;
    if (material_model == SOLID_MAT_SVK) {
        const Mat3 e_gl = 0.5 * (F_c.transpose() * F_c - Mat3::identity());
        const double th = (dT_c != 0.0 && mat.alpha_T != 0.0) ? (mat.beta_T() * dT_c) : 0.0;
        s_svk = (2.0 * mu) * e_gl + Mat3::identity() * (lam * e_gl.trace() - th);
    } else if (material_model == SOLID_MAT_NEO_HOOKEAN) {
        const double s_th = thermal_stretch(mat, dT_c);
        const Mat3 Fe = (s_th == 1.0) ? F_c : (F_c * (1.0 / s_th));
        const double j_det = Fe.det();
        const double j_safe = (j_det > 1e-12) ? j_det : 1e-12;
        ln_j = std::log(j_safe);
        g_inv_t = Fe.inv_transpose();
    }

    int64_t b = 0, e = 0;
    mesh.cell_faces.row_bounds(c, b, e);
    for (int r = 0; r < 3; ++r) {
        for (int q = 0; q < 3; ++q) {
            Mat3 E = Mat3::zero();
            E(r, q) = 1.0;
            const Mat3 dP = compute_pk1_tangent(F_c, g_inv_t, ln_j, s_svk, E, mat, material_model, dT_c);
            const int col_idx = 3 * r + q;
            for (int64_t k = b; k < e; ++k) {
                const size_t sk = static_cast<size_t>(k);
                const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
                if (mesh.faces.neighbor[sf] >= 0) continue;
                const int32_t bct = cache.face_bc_type[sf];
                if (bct != 0 && bct != 3) continue;
                const Vec3& nfu = cache.face_normal[sf];
                const Vec3& wv = cache.w_vec[sk];
                const double dn = cache.face_dn_eff[sf];
                const Vec3 du = (E * nfu - neumann_kinv(nfu, face_mub[sf], ke, dP * nfu)) * dn;
                const double dv[3] = {du.x, du.y, du.z};
                const double w3[3] = {wv.x, wv.y, wv.z};
                for (int rr = 0; rr < 3; ++rr) {
                    for (int cc = 0; cc < 3; ++cc) {
                        jac[3 * rr + cc][col_idx] -= dv[rr] * w3[cc];
                    }
                }
            }
        }
    }
}

// Evaluate cell-local nonlinear Neumann residual Phi_c(G_c; G_b).
inline Mat3 eval_cell_neumann_phi(
    int64_t c,
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<double>& face_mub,
    const SolidMaterial& mat,
    int32_t material_model,
    const Mat3& gb,
    const Mat3& gc,
    double dT_c = 0.0
) noexcept {
    const double ke = mat.ke();
    const Mat3 p_cur = compute_pk1_stress(Mat3::identity() + gc, mat, material_model, dT_c);
    Mat3 phi = gc - gb;
    int64_t b = 0, e = 0;
    mesh.cell_faces.row_bounds(c, b, e);
    for (int64_t k = b; k < e; ++k) {
        const size_t sk = static_cast<size_t>(k);
        const size_t sf = static_cast<size_t>(mesh.cell_faces.faces[sk]);
        if (mesh.faces.neighbor[sf] >= 0) continue;
        const int32_t bct = cache.face_bc_type[sf];
        if (bct != 0 && bct != 3) continue;
        const Vec3& nfu = cache.face_normal[sf];
        const Vec3 du = (gc * nfu - neumann_kinv(nfu, face_mub[sf], ke, p_cur * nfu)) * cache.face_dn_eff[sf];
        phi += Mat3::outer(du * (-1.0), cache.w_vec[sk]);
    }
    return phi;
}

// Exact cell-local damped 9x9 Newton solve for Phi_c(G_c; G_b) = 0.
// Matches assemble_cell_neumann_jacobian_nl to full FP64 machine precision so global Newton
// achieves exact quadratic convergence for SVK and Neo-Hookean finite-strain bending.
inline bool solve_cell_neumann_nl(
    int64_t c,
    const FvmMeshLayout& mesh,
    const SolidWlsCache& cache,
    const std::vector<double>& face_mub,
    const SolidMaterial& mat,
    int32_t material_model,
    const Mat3& gb,
    Mat3& gc_io,
    double dT_c = 0.0
) noexcept {
    const double gb_norm = gb.frob_norm();
    const double scale = std::max({gb_norm, (dT_c != 0.0) ? std::abs(mat.alpha_T * dT_c) : 0.0, 1.0});
    const double tol_phi = 1e-13 * scale;
    const double j_floor = (material_model == SOLID_MAT_NEO_HOOKEAN) ? 1e-8 : 1e-4;

    if (!std::isfinite(gc_io.frob_norm()) || (Mat3::identity() + gc_io).det() <= j_floor) {
        gc_io = Mat3::zero();
    }

    Mat3 phi = eval_cell_neumann_phi(c, mesh, cache, face_mub, mat, material_model, gb, gc_io, dT_c);
    double r_phi = phi.frob_norm();
    if (!std::isfinite(r_phi)) return false;
    if (r_phi <= tol_phi) return true;

    double jac[9][9];
    double rhs[9];
    double dvec[9];
    for (int it = 0; it < 16; ++it) {
        const Mat3 F_c = Mat3::identity() + gc_io;
        assemble_cell_neumann_jacobian_nl(c, mesh, cache, face_mub, mat, material_model, F_c, jac, dT_c);
        mat3_to_vec9(phi * (-1.0), rhs);
        if (!solve_9x9(jac, rhs, dvec, 1e-12)) return false;
        const Mat3 dg = mat3_from_vec9(dvec);

        double step = 1.0;
        bool accepted = false;
        Mat3 gc_cand = gc_io;
        Mat3 phi_cand = phi;
        double r_cand = r_phi;
        for (int ls = 0; ls < 12; ++ls) {
            gc_cand = gc_io + dg * step;
            const double j_cand = (Mat3::identity() + gc_cand).det();
            if (std::isfinite(j_cand) && j_cand > j_floor) {
                phi_cand = eval_cell_neumann_phi(c, mesh, cache, face_mub, mat, material_model, gb, gc_cand, dT_c);
                r_cand = phi_cand.frob_norm();
                if (std::isfinite(r_cand) && (r_cand < r_phi || r_cand <= tol_phi)) {
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if (!accepted) {
            return r_phi <= 1e-10 * scale;
        }
        gc_io = gc_cand;
        phi = phi_cand;
        r_phi = r_cand;
        if (r_phi <= tol_phi || dg.frob_norm() * step <= 1e-13 * std::max(gc_io.frob_norm(), 1.0)) {
            return true;
        }
    }
    return r_phi <= 1e-10 * scale;
}

}  // namespace nl_detail
