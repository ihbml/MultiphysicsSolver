#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"
#include "fvm_operators.hpp"
#include "linear_solvers.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver::acoustics {

using Cplx = std::complex<double>;

// Compact 2-double BSR2 block: [a, b; -b, a] <-> complex (a - i*b)
struct Bsr2Block {
    double a = 0.0; // +Re(K)
    double b = 0.0; // -Im(K)

    static inline Bsr2Block from_cplx(const Cplx& z) noexcept { return {z.real(), -z.imag()}; }
    inline Cplx to_cplx() const noexcept { return Cplx(a, -b); }
};

struct Bsr2Matrix {
    int64_t n = 0;
    std::vector<int64_t> row_ptr;
    std::vector<int64_t> col_idx;
    std::vector<int64_t> diag_pos;
    std::vector<Bsr2Block> val;

    static Bsr2Matrix from_sparsity(const linear::SparsityMap& sp) {
        Bsr2Matrix m;
        m.n = sp.n;
        m.row_ptr.assign(sp.row.begin(), sp.row.end());
        m.col_idx.assign(sp.col.begin(), sp.col.end());
        m.diag_pos.assign(sp.diag_pos.begin(), sp.diag_pos.end());
        m.val.assign(m.col_idx.size(), Bsr2Block{});
        return m;
    }

    inline void add_cplx(int64_t pos, const Cplx& z) noexcept {
        val[static_cast<size_t>(pos)].a += z.real();
        val[static_cast<size_t>(pos)].b -= z.imag();
    }

    void spmv(const std::vector<double>& x, std::vector<double>& y) const {
        y.assign(static_cast<size_t>(2 * n), 0.0);
        #pragma omp parallel for schedule(static) if (n > 2048)
        for (int64_t i = 0; i < n; ++i) {
            double yr = 0.0, yi = 0.0;
            const int64_t r0 = row_ptr[static_cast<size_t>(i)];
            const int64_t r1 = row_ptr[static_cast<size_t>(i + 1)];
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t j = col_idx[static_cast<size_t>(k)];
                const Bsr2Block& blk = val[static_cast<size_t>(k)];
                const double xr = x[static_cast<size_t>(2 * j + 0)];
                const double xi = x[static_cast<size_t>(2 * j + 1)];
                yr += blk.a * xr + blk.b * xi;
                yi += -blk.b * xr + blk.a * xi;
            }
            y[static_cast<size_t>(2 * i + 0)] = yr;
            y[static_cast<size_t>(2 * i + 1)] = yi;
        }
    }
};

struct PmlStretch {
    Cplx lam[3]{Cplx(1.0, 0.0), Cplx(1.0, 0.0), Cplx(1.0, 0.0)};
    Cplx jac{1.0, 0.0};
};

// Complex coordinate stretching under exp(-i*omega*t): s_d = 1 + i*gamma_d, gamma_d >= 0
inline PmlStretch eval_pml_stretch(
    const Vec3& x,
    const double* pml_box_inner,
    double pml_thickness,
    double pml_sigma_max,
    double omega
) noexcept {
    PmlStretch out;
    if (!pml_box_inner || pml_thickness <= 0.0 || pml_sigma_max <= 0.0 || omega <= 0.0) {
        return out;
    }
    const double coords[3]{x.x, x.y, x.z};
    Cplx s[3];
    for (int d = 0; d < 3; ++d) {
        double dist = 0.0;
        if (coords[d] < pml_box_inner[d]) {
            dist = pml_box_inner[d] - coords[d];
        } else if (coords[d] > pml_box_inner[d + 3]) {
            dist = coords[d] - pml_box_inner[d + 3];
        }
        const double xi = std::clamp(dist / pml_thickness, 0.0, 1.0);
        const double gamma = (pml_sigma_max / omega) * (xi * xi);
        s[d] = Cplx(1.0, gamma);
    }
    out.jac = s[0] * s[1] * s[2];
    for (int d = 0; d < 3; ++d) {
        out.lam[d] = out.jac / (s[d] * s[d]);
    }
    return out;
}

inline void assemble_helmholtz_bsr2(
    const FvmMeshLayout& mesh,
    const linear::SparsityMap& sp,
    const double* rho_cell,
    const double* c_cell,
    const double* src_re,
    const double* src_im,
    const int32_t* patch_bc_type,
    const double* patch_bc_re,
    const double* patch_bc_im,
    const double* pml_box_inner,
    const SolverAcousticsConfigC& cfg,
    double beta_csl,
    Bsr2Matrix& mat,
    std::vector<double>* rhs_out
) {
    const int64_t nc = mesh.n_cells;
    const double omega = cfg.omega_rad_s;
    const Cplx csl_shift(1.0, beta_csl); // +i*beta_csl under exp(-i*omega*t) reinforces PML Im!

    std::vector<PmlStretch> pml(static_cast<size_t>(nc));
    for (int64_t i = 0; i < nc; ++i) {
        pml[static_cast<size_t>(i)] = eval_pml_stretch(
            mesh.cell(i), pml_box_inner, cfg.pml_thickness, cfg.pml_sigma_max, omega
        );
    }

    mat = Bsr2Matrix::from_sparsity(sp);
    if (rhs_out) rhs_out->assign(static_cast<size_t>(2 * nc), 0.0);

    for (int64_t i = 0; i < nc; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double rho_i = rho_cell ? rho_cell[si] : cfg.rho0;
        const double c_i = c_cell ? c_cell[si] : cfg.c0;
        const double vol_i = std::max(mesh.volume[si], 1e-30);
        const Cplx k_mass = -(omega * omega / (rho_i * c_i * c_i)) * csl_shift * pml[si].jac * vol_i;
        mat.add_cplx(mat.diag_pos[si], k_mass);

        if (rhs_out && (src_re || src_im)) {
            (*rhs_out)[2 * si + 0] += (src_re ? src_re[si] : 0.0) * vol_i;
            (*rhs_out)[2 * si + 1] += (src_im ? src_im[si] : 0.0) * vol_i;
        }

        int64_t r0 = 0, r1 = 0;
        mesh.cell_faces.row_bounds(i, r0, r1);
        for (int64_t k = r0; k < r1; ++k) {
            const size_t sk = static_cast<size_t>(k);
            const int64_t f = mesh.cell_faces.faces[sk];
            const size_t sf = static_cast<size_t>(f);
            const int64_t pn = mesh.faces.owner[sf], nb = mesh.faces.neighbor[sf];
            const int64_t other = (pn == i) ? nb : pn;
            const Vec3 s_vec = mesh.farea(f);
            const double alpha_f = mesh.faces.alpha[sf];

            if (other >= 0) {
                const size_t spn = static_cast<size_t>(pn);
                const size_t snb = static_cast<size_t>(nb);
                const double beta = mesh.faces.beta[sf];
                const double rho_p = rho_cell ? rho_cell[spn] : cfg.rho0;
                const double rho_n = rho_cell ? rho_cell[snb] : cfg.rho0;
                // Harmonic mean of a = 1/rho equals 1 / ((1-beta)*rho_p + beta*rho_n)
                const double a_f = 1.0 / std::max((1.0 - beta) * rho_p + beta * rho_n, 1e-30);
                const double s2 = std::max(norm2(s_vec), 1e-30);
                Cplx lam_nn(0.0, 0.0);
                const double s_arr[3]{s_vec.x, s_vec.y, s_vec.z};
                for (int d = 0; d < 3; ++d) {
                    const Cplx lam_d = (1.0 - beta) * pml[spn].lam[d] + beta * pml[snb].lam[d];
                    lam_nn += lam_d * (s_arr[d] * s_arr[d] / s2);
                }
                const Cplx g_f = a_f * alpha_f * lam_nn;
                mat.add_cplx(mat.diag_pos[si], g_f);
                mat.add_cplx(sp.cell_face_csr_pos[sk], -g_f);
            } else {
                const int64_t orig_f = mesh.faces.orig_face_id[sf];
                const int32_t btype = patch_bc_type ? patch_bc_type[orig_f] : 0;
                if (btype == 0) continue; // Homogeneous Neumann
                const double area = mesh.faces.area_mag[sf];
                const double s2 = std::max(norm2(s_vec), 1e-30);
                const double s_arr[3]{s_vec.x, s_vec.y, s_vec.z};
                Cplx lam_nn(0.0, 0.0);
                for (int d = 0; d < 3; ++d) {
                    lam_nn += pml[si].lam[d] * (s_arr[d] * s_arr[d] / s2);
                }
                if (btype == 1) {
                    // Dirichlet P = bc_val
                    const Cplx g_b = (1.0 / std::max(rho_i, 1e-30)) * alpha_f * lam_nn;
                    mat.add_cplx(mat.diag_pos[si], g_b);
                    if (rhs_out) {
                        const Cplx pb(patch_bc_re ? patch_bc_re[orig_f] : 0.0,
                                      patch_bc_im ? patch_bc_im[orig_f] : 0.0);
                        const Cplx contrib = g_b * pb;
                        (*rhs_out)[2 * si + 0] += contrib.real();
                        (*rhs_out)[2 * si + 1] += contrib.imag();
                    }
                } else if (btype == 2) {
                    // First-order Sommerfeld radiation BC under exp(-i*omega*t): dP/dn - i*k*P = 0
                    const Cplx rob = Cplx(0.0, -(omega / (rho_i * c_i)) * area);
                    mat.add_cplx(mat.diag_pos[si], rob);
                    if (rhs_out && (patch_bc_re || patch_bc_im)) {
                        // Optional incoming wave source: dP/dn - i*k*P = g_inc
                        const Cplx ginc(patch_bc_re ? patch_bc_re[orig_f] : 0.0,
                                        patch_bc_im ? patch_bc_im[orig_f] : 0.0);
                        const Cplx contrib = (area / std::max(rho_i, 1e-30)) * ginc;
                        (*rhs_out)[2 * si + 0] += contrib.real();
                        (*rhs_out)[2 * si + 1] += contrib.imag();
                    }
                }
            }
        }
    }
}

struct Bsr2Precond {
    int32_t mode = ACOUSTICS_PRECOND_JACOBI;
    int64_t n = 0;
    std::vector<Cplx> inv_diag;
    // ILU0 factors in CSR
    Bsr2Matrix lu;
    // Two-factor triangular ISAI(0) approximate inverses M_L ~ L^{-1}, M_U ~ U^{-1} (Dargaville & Pain 2026)
    Bsr2Matrix m_l;
    Bsr2Matrix m_u;

    // Multi-level Complex Aggregation AMG V-cycle (up to 5 levels) for 2D/3D CSL Helmholtz
    struct CplxAmgLevel {
        Bsr2Matrix a;
        std::vector<int64_t> agg;
        int64_t n_coarse = 0;
        std::vector<Cplx> inv_diag;
    };
    std::vector<CplxAmgLevel> amg_levels;
    bool use_csl_amg = false;
    std::vector<Cplx> coarse_lu_mat;
    int coarse_n = 0;

    static void factorize_ilu0(const Bsr2Matrix& src, Bsr2Matrix& out_lu) {
        out_lu = src;
        const int64_t m = out_lu.n;
        for (int64_t i = 0; i < m; ++i) {
            const int64_t r0 = out_lu.row_ptr[static_cast<size_t>(i)];
            const int64_t r1 = out_lu.row_ptr[static_cast<size_t>(i + 1)];
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t j = out_lu.col_idx[static_cast<size_t>(k)];
                if (j >= i) break;
                const Cplx d_jj = out_lu.val[static_cast<size_t>(out_lu.diag_pos[static_cast<size_t>(j)])].to_cplx();
                if (std::abs(d_jj) < 1e-30) continue;
                const Cplx lik = out_lu.val[static_cast<size_t>(k)].to_cplx() / d_jj;
                out_lu.val[static_cast<size_t>(k)] = Bsr2Block::from_cplx(lik);
                const int64_t jr0 = out_lu.diag_pos[static_cast<size_t>(j)] + 1;
                const int64_t jr1 = out_lu.row_ptr[static_cast<size_t>(j + 1)];
                int64_t p_i = k + 1;
                for (int64_t p_j = jr0; p_j < jr1; ++p_j) {
                    const int64_t cj = out_lu.col_idx[static_cast<size_t>(p_j)];
                    while (p_i < r1 && out_lu.col_idx[static_cast<size_t>(p_i)] < cj) ++p_i;
                    if (p_i < r1 && out_lu.col_idx[static_cast<size_t>(p_i)] == cj) {
                        const Cplx upd = out_lu.val[static_cast<size_t>(p_i)].to_cplx()
                                       - lik * out_lu.val[static_cast<size_t>(p_j)].to_cplx();
                        out_lu.val[static_cast<size_t>(p_i)] = Bsr2Block::from_cplx(upd);
                    }
                }
            }
        }
    }

    static void apply_ilu0_inplace(const Bsr2Matrix& f_lu, const std::vector<Cplx>& r, std::vector<Cplx>& z) {
        const int64_t m = f_lu.n;
        z.resize(static_cast<size_t>(m));
        for (int64_t i = 0; i < m; ++i) {
            Cplx s = r[static_cast<size_t>(i)];
            const int64_t r0 = f_lu.row_ptr[static_cast<size_t>(i)];
            const int64_t dp = f_lu.diag_pos[static_cast<size_t>(i)];
            for (int64_t k = r0; k < dp; ++k) {
                s -= f_lu.val[static_cast<size_t>(k)].to_cplx() * z[static_cast<size_t>(f_lu.col_idx[static_cast<size_t>(k)])];
            }
            z[static_cast<size_t>(i)] = s;
        }
        for (int64_t i = m - 1; i >= 0; --i) {
            Cplx s = z[static_cast<size_t>(i)];
            const int64_t dp = f_lu.diag_pos[static_cast<size_t>(i)];
            const int64_t r1 = f_lu.row_ptr[static_cast<size_t>(i + 1)];
            for (int64_t k = dp + 1; k < r1; ++k) {
                s -= f_lu.val[static_cast<size_t>(k)].to_cplx() * z[static_cast<size_t>(f_lu.col_idx[static_cast<size_t>(k)])];
            }
            const Cplx d = f_lu.val[static_cast<size_t>(dp)].to_cplx();
            z[static_cast<size_t>(i)] = (std::abs(d) > 1e-30) ? (s / d) : s;
        }
    }

    static void smooth_sgs(const Bsr2Matrix& a, const std::vector<Cplx>& inv_d, const std::vector<Cplx>& rhs, std::vector<Cplx>& x, double omega, int sweeps) {
        const int64_t m = a.n;
        for (int sw = 0; sw < sweeps; ++sw) {
            for (int64_t i = 0; i < m; ++i) {
                Cplx s = rhs[static_cast<size_t>(i)];
                const int64_t r0 = a.row_ptr[static_cast<size_t>(i)];
                const int64_t dp = a.diag_pos[static_cast<size_t>(i)];
                const int64_t r1 = a.row_ptr[static_cast<size_t>(i + 1)];
                for (int64_t k = r0; k < r1; ++k) {
                    if (k == dp) continue;
                    s -= a.val[static_cast<size_t>(k)].to_cplx() * x[static_cast<size_t>(a.col_idx[static_cast<size_t>(k)])];
                }
                const Cplx xi_new = s * inv_d[static_cast<size_t>(i)];
                x[static_cast<size_t>(i)] = (1.0 - omega) * x[static_cast<size_t>(i)] + omega * xi_new;
            }
            for (int64_t i = m - 1; i >= 0; --i) {
                Cplx s = rhs[static_cast<size_t>(i)];
                const int64_t r0 = a.row_ptr[static_cast<size_t>(i)];
                const int64_t dp = a.diag_pos[static_cast<size_t>(i)];
                const int64_t r1 = a.row_ptr[static_cast<size_t>(i + 1)];
                for (int64_t k = r0; k < r1; ++k) {
                    if (k == dp) continue;
                    s -= a.val[static_cast<size_t>(k)].to_cplx() * x[static_cast<size_t>(a.col_idx[static_cast<size_t>(k)])];
                }
                const Cplx xi_new = s * inv_d[static_cast<size_t>(i)];
                x[static_cast<size_t>(i)] = (1.0 - omega) * x[static_cast<size_t>(i)] + omega * xi_new;
            }
        }
    }

    static Bsr2Matrix build_galerkin_coarse(const Bsr2Matrix& fine, const std::vector<int64_t>& agg, int64_t nc) {
        struct Trip { int64_t r, c; Cplx v; };
        std::vector<Trip> trips;
        trips.reserve(fine.col_idx.size());
        for (int64_t i = 0; i < fine.n; ++i) {
            const int64_t ri = agg[static_cast<size_t>(i)];
            const int64_t r0 = fine.row_ptr[static_cast<size_t>(i)];
            const int64_t r1 = fine.row_ptr[static_cast<size_t>(i + 1)];
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t cj = agg[static_cast<size_t>(fine.col_idx[static_cast<size_t>(k)])];
                trips.push_back({ri, cj, fine.val[static_cast<size_t>(k)].to_cplx()});
            }
        }
        std::sort(trips.begin(), trips.end(), [](const Trip& a, const Trip& b) {
            return (a.r != b.r) ? (a.r < b.r) : (a.c < b.c);
        });
        Bsr2Matrix coarse;
        coarse.n = nc;
        coarse.row_ptr.assign(static_cast<size_t>(nc + 1), 0);
        coarse.diag_pos.assign(static_cast<size_t>(nc), 0);
        for (size_t idx = 0; idx < trips.size(); ) {
            const int64_t r = trips[idx].r;
            const int64_t c = trips[idx].c;
            Cplx sum = trips[idx].v;
            ++idx;
            while (idx < trips.size() && trips[idx].r == r && trips[idx].c == c) {
                sum += trips[idx].v;
                ++idx;
            }
            const int64_t pos = static_cast<int64_t>(coarse.col_idx.size());
            if (r == c) coarse.diag_pos[static_cast<size_t>(r)] = pos;
            coarse.col_idx.push_back(c);
            coarse.val.push_back(Bsr2Block::from_cplx(sum));
            coarse.row_ptr[static_cast<size_t>(r + 1)] += 1;
        }
        for (int64_t r = 0; r < nc; ++r) {
            coarse.row_ptr[static_cast<size_t>(r + 1)] += coarse.row_ptr[static_cast<size_t>(r)];
        }
        return coarse;
    }

    static bool factor_dense_cplx_lu(int m, const Bsr2Matrix& a, std::vector<Cplx>& lu_out) {
        lu_out.assign(static_cast<size_t>(m * m), Cplx(0.0, 0.0));
        for (int i = 0; i < m; ++i) {
            for (int64_t k = a.row_ptr[static_cast<size_t>(i)]; k < a.row_ptr[static_cast<size_t>(i + 1)]; ++k) {
                lu_out[static_cast<size_t>(i * m + a.col_idx[static_cast<size_t>(k)])] = a.val[static_cast<size_t>(k)].to_cplx();
            }
        }
        return m > 0;
    }

    void amg_vcycle(size_t lvl, const std::vector<Cplx>& rhs, std::vector<Cplx>& x) const {
        const auto& lev = amg_levels[lvl];
        const int64_t m = lev.a.n;
        if (lvl + 1 == amg_levels.size()) {
            if (coarse_n > 0 && coarse_n <= 64 && !coarse_lu_mat.empty()) {
                std::vector<Cplx> loc = coarse_lu_mat;
                std::vector<Cplx> b_copy = rhs;
                if (solve_small_cplx(coarse_n, loc, b_copy)) {
                    x = std::move(b_copy);
                    return;
                }
            }
            x.assign(static_cast<size_t>(m), Cplx(0.0, 0.0));
            smooth_sgs(lev.a, lev.inv_diag, rhs, x, 0.7, 4);
            return;
        }
        // Pre-smooth (exact complex ILU(0) sweep on fine level, 2x damped SGS on coarser levels)
        if (lvl == 0) {
            apply_ilu0_inplace(lu, rhs, x);
        } else {
            x.assign(static_cast<size_t>(m), Cplx(0.0, 0.0));
            smooth_sgs(lev.a, lev.inv_diag, rhs, x, 0.7, 2);
        }
        // Restrict residual r_c = P^T (rhs - A x)
        std::vector<Cplx> rc(static_cast<size_t>(lev.n_coarse), Cplx(0.0, 0.0));
        for (int64_t i = 0; i < m; ++i) {
            Cplx ax_i(0.0, 0.0);
            const int64_t r0 = lev.a.row_ptr[static_cast<size_t>(i)];
            const int64_t r1 = lev.a.row_ptr[static_cast<size_t>(i + 1)];
            for (int64_t k = r0; k < r1; ++k) {
                ax_i += lev.a.val[static_cast<size_t>(k)].to_cplx() * x[static_cast<size_t>(lev.a.col_idx[static_cast<size_t>(k)])];
            }
            rc[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])] += rhs[static_cast<size_t>(i)] - ax_i;
        }
        std::vector<Cplx> ec(static_cast<size_t>(lev.n_coarse), Cplx(0.0, 0.0));
        amg_vcycle(lvl + 1, rc, ec);
        // Prolongate correction x += P ec
        for (int64_t i = 0; i < m; ++i) {
            x[static_cast<size_t>(i)] += ec[static_cast<size_t>(lev.agg[static_cast<size_t>(i)])];
        }
        // Post-smooth
        if (lvl == 0) {
            std::vector<Cplx> res_c(static_cast<size_t>(m), Cplx(0.0, 0.0)), corr;
            for (int64_t i = 0; i < m; ++i) {
                Cplx ax_i(0.0, 0.0);
                const int64_t r0 = lev.a.row_ptr[static_cast<size_t>(i)];
                const int64_t r1 = lev.a.row_ptr[static_cast<size_t>(i + 1)];
                for (int64_t k = r0; k < r1; ++k) {
                    ax_i += lev.a.val[static_cast<size_t>(k)].to_cplx() * x[static_cast<size_t>(lev.a.col_idx[static_cast<size_t>(k)])];
                }
                res_c[static_cast<size_t>(i)] = rhs[static_cast<size_t>(i)] - ax_i;
            }
            apply_ilu0_inplace(lu, res_c, corr);
            for (int64_t i = 0; i < m; ++i) x[static_cast<size_t>(i)] += corr[static_cast<size_t>(i)];
        } else {
            smooth_sgs(lev.a, lev.inv_diag, rhs, x, 0.7, 2);
        }
    }

    static bool solve_small_cplx(int m, std::vector<Cplx>& loc, std::vector<Cplx>& rhs) {
        for (int k = 0; k < m; ++k) {
            int piv = k;
            for (int r = k + 1; r < m; ++r) {
                if (std::abs(loc[static_cast<size_t>(r * m + k)]) >
                    std::abs(loc[static_cast<size_t>(piv * m + k)])) piv = r;
            }
            if (std::abs(loc[static_cast<size_t>(piv * m + k)]) < 1e-28) return false;
            if (piv != k) {
                for (int c = k; c < m; ++c)
                    std::swap(loc[static_cast<size_t>(k * m + c)], loc[static_cast<size_t>(piv * m + c)]);
                std::swap(rhs[static_cast<size_t>(k)], rhs[static_cast<size_t>(piv)]);
            }
            const Cplx diag = loc[static_cast<size_t>(k * m + k)];
            for (int r = k + 1; r < m; ++r) {
                const Cplx f = loc[static_cast<size_t>(r * m + k)] / diag;
                for (int c = k + 1; c < m; ++c)
                    loc[static_cast<size_t>(r * m + c)] -= f * loc[static_cast<size_t>(k * m + c)];
                rhs[static_cast<size_t>(r)] -= f * rhs[static_cast<size_t>(k)];
            }
        }
        for (int k = m - 1; k >= 0; --k) {
            Cplx s = rhs[static_cast<size_t>(k)];
            for (int c = k + 1; c < m; ++c) s -= loc[static_cast<size_t>(k * m + c)] * rhs[static_cast<size_t>(c)];
            rhs[static_cast<size_t>(k)] = s / loc[static_cast<size_t>(k * m + k)];
        }
        return true;
    }

    void build(const Bsr2Matrix& csl_mat, int32_t pmode) {
        mode = pmode;
        n = csl_mat.n;
        amg_levels.clear();
        use_csl_amg = false;
        coarse_lu_mat.clear();
        coarse_n = 0;
        inv_diag.resize(static_cast<size_t>(n));
        for (int64_t i = 0; i < n; ++i) {
            const Cplx d = csl_mat.val[static_cast<size_t>(csl_mat.diag_pos[static_cast<size_t>(i)])].to_cplx();
            inv_diag[static_cast<size_t>(i)] = (std::abs(d) > 1e-30) ? (Cplx(1.0, 0.0) / d) : Cplx(1.0, 0.0);
        }
        if (mode == ACOUSTICS_PRECOND_CSL_ILU0 || mode == ACOUSTICS_PRECOND_CSL_ISAI0) {
            factorize_ilu0(csl_mat, lu);
        }
        if (mode == ACOUSTICS_PRECOND_CSL_ILU0 && n > 96) {
            const double avg_off = static_cast<double>(csl_mat.col_idx.size() - static_cast<size_t>(n)) / static_cast<double>(n);
            if (avg_off > 2.2) {
                // Build up to 5-level complex aggregation AMG hierarchy on CSL operator
                CplxAmgLevel lev0;
                lev0.a = csl_mat;
                lev0.inv_diag = inv_diag;
                amg_levels.push_back(std::move(lev0));
                for (int lv = 0; lv < 4; ++lv) {
                    auto& cur = amg_levels.back();
                    const int64_t mc = cur.a.n;
                    if (mc <= 64) break;
                    cur.agg.assign(static_cast<size_t>(mc), -1);
                    int64_t nc_next = 0;
                    for (int64_t i = 0; i < mc; ++i) {
                        if (cur.agg[static_cast<size_t>(i)] >= 0) continue;
                        int64_t best = -1;
                        double best_w = 0.0;
                        const int64_t r0 = cur.a.row_ptr[static_cast<size_t>(i)];
                        const int64_t r1 = cur.a.row_ptr[static_cast<size_t>(i + 1)];
                        for (int64_t k = r0; k < r1; ++k) {
                            const int64_t j = cur.a.col_idx[static_cast<size_t>(k)];
                            if (j == i || cur.agg[static_cast<size_t>(j)] >= 0) continue;
                            const double w = std::abs(cur.a.val[static_cast<size_t>(k)].to_cplx());
                            if (w > best_w) { best_w = w; best = j; }
                        }
                        if (best >= 0) {
                            cur.agg[static_cast<size_t>(i)] = nc_next;
                            cur.agg[static_cast<size_t>(best)] = nc_next;
                            ++nc_next;
                        } else {
                            // Attach isolated node to strongest already-aggregated neighbor if present
                            int64_t best_a = -1;
                            double best_aw = 0.0;
                            for (int64_t k = r0; k < r1; ++k) {
                                const int64_t j = cur.a.col_idx[static_cast<size_t>(k)];
                                if (j == i || cur.agg[static_cast<size_t>(j)] < 0) continue;
                                const double w = std::abs(cur.a.val[static_cast<size_t>(k)].to_cplx());
                                if (w > best_aw) { best_aw = w; best_a = cur.agg[static_cast<size_t>(j)]; }
                            }
                            if (best_a >= 0) cur.agg[static_cast<size_t>(i)] = best_a;
                            else cur.agg[static_cast<size_t>(i)] = nc_next++;
                        }
                    }
                    if (nc_next >= (3 * mc) / 4 || nc_next <= 0) {
                        cur.agg.clear();
                        cur.n_coarse = 0;
                        break;
                    }
                    cur.n_coarse = nc_next;
                    CplxAmgLevel nxt;
                    nxt.a = build_galerkin_coarse(cur.a, cur.agg, nc_next);
                    nxt.inv_diag.resize(static_cast<size_t>(nc_next));
                    for (int64_t i = 0; i < nc_next; ++i) {
                        const Cplx d = nxt.a.val[static_cast<size_t>(nxt.a.diag_pos[static_cast<size_t>(i)])].to_cplx();
                        nxt.inv_diag[static_cast<size_t>(i)] = (std::abs(d) > 1e-30) ? (Cplx(1.0, 0.0) / d) : Cplx(1.0, 0.0);
                    }
                    amg_levels.push_back(std::move(nxt));
                }
                if (amg_levels.size() >= 2) {
                    use_csl_amg = true;
                    const auto& last = amg_levels.back();
                    if (last.a.n <= 64) {
                        coarse_n = static_cast<int>(last.a.n);
                        factor_dense_cplx_lu(coarse_n, last.a, coarse_lu_mat);
                    }
                } else {
                    amg_levels.clear();
                }
            }
        }
        if (mode == ACOUSTICS_PRECOND_CSL_ISAI0) {
            m_l = lu;
            m_u = lu;
            std::fill(m_l.val.begin(), m_l.val.end(), Bsr2Block{});
            std::fill(m_u.val.begin(), m_u.val.end(), Bsr2Block{});
            #pragma omp parallel for schedule(static) if (n > 512)
            for (int64_t i = 0; i < n; ++i) {
                const int64_t r0 = lu.row_ptr[static_cast<size_t>(i)];
                const int64_t dp = lu.diag_pos[static_cast<size_t>(i)];
                const int64_t r1 = lu.row_ptr[static_cast<size_t>(i + 1)];
                // 1) Row-independent ISAI(0) for unit lower L: M_L(i, J_L) * L(J_L, J_L) = e_i^T
                const int ml = static_cast<int>(dp - r0 + 1);
                if (ml > 0 && ml <= 32) {
                    std::vector<Cplx> loc(static_cast<size_t>(ml * ml), Cplx(0.0, 0.0));
                    std::vector<Cplx> rhs(static_cast<size_t>(ml), Cplx(0.0, 0.0));
                    for (int a = 0; a < ml; ++a) {
                        const int64_t rj = lu.col_idx[static_cast<size_t>(r0 + a)];
                        if (rj == i) rhs[static_cast<size_t>(a)] = Cplx(1.0, 0.0);
                        const int64_t jr0 = lu.row_ptr[static_cast<size_t>(rj)];
                        const int64_t jdp = lu.diag_pos[static_cast<size_t>(rj)];
                        for (int b = 0; b < ml; ++b) {
                            const int64_t ck = lu.col_idx[static_cast<size_t>(r0 + b)];
                            if (ck == rj) {
                                loc[static_cast<size_t>(b * ml + a)] = Cplx(1.0, 0.0);
                            } else if (ck < rj) {
                                for (int64_t p = jr0; p < jdp; ++p) {
                                    if (lu.col_idx[static_cast<size_t>(p)] == ck) {
                                        loc[static_cast<size_t>(b * ml + a)] = lu.val[static_cast<size_t>(p)].to_cplx();
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    if (solve_small_cplx(ml, loc, rhs)) {
                        for (int a = 0; a < ml; ++a)
                            m_l.val[static_cast<size_t>(r0 + a)] = Bsr2Block::from_cplx(rhs[static_cast<size_t>(a)]);
                    } else {
                        m_l.val[static_cast<size_t>(dp)] = Bsr2Block::from_cplx(Cplx(1.0, 0.0));
                    }
                } else {
                    m_l.val[static_cast<size_t>(dp)] = Bsr2Block::from_cplx(Cplx(1.0, 0.0));
                }

                // 2) Row-independent ISAI(0) for upper U: M_U(i, J_U) * U(J_U, J_U) = e_i^T
                const int mu = static_cast<int>(r1 - dp);
                if (mu > 0 && mu <= 32) {
                    std::vector<Cplx> loc(static_cast<size_t>(mu * mu), Cplx(0.0, 0.0));
                    std::vector<Cplx> rhs(static_cast<size_t>(mu), Cplx(0.0, 0.0));
                    for (int a = 0; a < mu; ++a) {
                        const int64_t rj = lu.col_idx[static_cast<size_t>(dp + a)];
                        if (rj == i) rhs[static_cast<size_t>(a)] = Cplx(1.0, 0.0);
                        const int64_t jdp = lu.diag_pos[static_cast<size_t>(rj)];
                        const int64_t jr1 = lu.row_ptr[static_cast<size_t>(rj + 1)];
                        for (int b = 0; b < mu; ++b) {
                            const int64_t ck = lu.col_idx[static_cast<size_t>(dp + b)];
                            if (ck >= rj) {
                                for (int64_t p = jdp; p < jr1; ++p) {
                                    if (lu.col_idx[static_cast<size_t>(p)] == ck) {
                                        loc[static_cast<size_t>(b * mu + a)] = lu.val[static_cast<size_t>(p)].to_cplx();
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    if (solve_small_cplx(mu, loc, rhs)) {
                        for (int a = 0; a < mu; ++a)
                            m_u.val[static_cast<size_t>(dp + a)] = Bsr2Block::from_cplx(rhs[static_cast<size_t>(a)]);
                    } else {
                        m_u.val[static_cast<size_t>(dp)] = Bsr2Block::from_cplx(inv_diag[static_cast<size_t>(i)]);
                    }
                } else {
                    m_u.val[static_cast<size_t>(dp)] = Bsr2Block::from_cplx(inv_diag[static_cast<size_t>(i)]);
                }
            }
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        z.assign(static_cast<size_t>(2 * n), 0.0);
        if (mode == ACOUSTICS_PRECOND_CSL_ILU0) {
            std::vector<Cplx> r_c(static_cast<size_t>(n)), y;
            for (int64_t i = 0; i < n; ++i) {
                r_c[static_cast<size_t>(i)] = Cplx(r[static_cast<size_t>(2 * i)], r[static_cast<size_t>(2 * i + 1)]);
            }
            if (use_csl_amg) {
                amg_vcycle(0, r_c, y);
            } else {
                apply_ilu0_inplace(lu, r_c, y);
            }
            for (int64_t i = 0; i < n; ++i) {
                z[static_cast<size_t>(2 * i + 0)] = y[static_cast<size_t>(i)].real();
                z[static_cast<size_t>(2 * i + 1)] = y[static_cast<size_t>(i)].imag();
            }
        } else if (mode == ACOUSTICS_PRECOND_CSL_ISAI0) {
            std::vector<double> tmp;
            m_l.spmv(r, tmp);
            m_u.spmv(tmp, z);
        } else {
            for (int64_t i = 0; i < n; ++i) {
                const Cplx v = inv_diag[static_cast<size_t>(i)] *
                    Cplx(r[static_cast<size_t>(2 * i)], r[static_cast<size_t>(2 * i + 1)]);
                z[static_cast<size_t>(2 * i + 0)] = v.real();
                z[static_cast<size_t>(2 * i + 1)] = v.imag();
            }
        }
    }
};

struct HelmholtzSolveStats {
    int32_t iterations = 0;
    bool converged = false;
    double rel_res = 0.0;
};

inline HelmholtzSolveStats solve_bsr2_fgmres(
    const Bsr2Matrix& mat,
    const Bsr2Precond& precond,
    const std::vector<double>& b,
    std::vector<double>& x,
    int32_t max_iters,
    int32_t restart_m,
    double tol_rel
) {
    const size_t n2 = b.size();
    x.assign(n2, 0.0);
    auto dot_r = [](const std::vector<double>& a, const std::vector<double>& c) -> double {
        double s = 0.0;
        for (size_t i = 0; i < a.size(); ++i) s += a[i] * c[i];
        return s;
    };
    const double b_norm = std::sqrt(dot_r(b, b));
    if (b_norm <= 1e-30) return {0, true, 0.0};

    const int m = std::clamp(restart_m > 0 ? restart_m : 30, 5, 200);
    const int max_it = std::max(1, max_iters);
    std::vector<double> r(n2), ax(n2), w(n2);
    std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(n2));
    std::vector<std::vector<double>> Z(static_cast<size_t>(m), std::vector<double>(n2));
    std::vector<double> H(static_cast<size_t>((m + 1) * m), 0.0);
    std::vector<double> cs(static_cast<size_t>(m), 0.0), sn(static_cast<size_t>(m), 0.0);
    std::vector<double> g(static_cast<size_t>(m + 1), 0.0);

    int total_it = 0;
    double rel_res = 1.0;

    while (total_it < max_it) {
        mat.spmv(x, ax);
        for (size_t i = 0; i < n2; ++i) r[i] = b[i] - ax[i];
        const double beta = std::sqrt(dot_r(r, r));
        rel_res = beta / b_norm;
        if (rel_res <= tol_rel) return {total_it, true, rel_res};

        for (size_t i = 0; i < n2; ++i) V[0][i] = r[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        std::fill(H.begin(), H.end(), 0.0);

        int j_used = 0;
        for (int j = 0; j < m && total_it < max_it; ++j) {
            precond.apply(V[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
            mat.spmv(Z[static_cast<size_t>(j)], w);
            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    const double hij = dot_r(w, V[static_cast<size_t>(i)]);
                    H[static_cast<size_t>(i * m + j)] += hij;
                    for (size_t q = 0; q < n2; ++q) w[q] -= hij * V[static_cast<size_t>(i)][q];
                }
            }
            const double hnext = std::sqrt(dot_r(w, w));
            H[static_cast<size_t>((j + 1) * m + j)] = hnext;
            if (hnext > 1e-30) {
                for (size_t q = 0; q < n2; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] / hnext;
            }
            for (int i = 0; i < j; ++i) {
                const double t1 = H[static_cast<size_t>(i * m + j)];
                const double t2 = H[static_cast<size_t>((i + 1) * m + j)];
                H[static_cast<size_t>(i * m + j)] = cs[static_cast<size_t>(i)] * t1 + sn[static_cast<size_t>(i)] * t2;
                H[static_cast<size_t>((i + 1) * m + j)] = -sn[static_cast<size_t>(i)] * t1 + cs[static_cast<size_t>(i)] * t2;
            }
            const double hjj = H[static_cast<size_t>(j * m + j)];
            const double hj1 = H[static_cast<size_t>((j + 1) * m + j)];
            const double denom = std::hypot(hjj, hj1);
            cs[static_cast<size_t>(j)] = (denom > 1e-30) ? (hjj / denom) : 1.0;
            sn[static_cast<size_t>(j)] = (denom > 1e-30) ? (hj1 / denom) : 0.0;
            H[static_cast<size_t>(j * m + j)] = cs[static_cast<size_t>(j)] * hjj + sn[static_cast<size_t>(j)] * hj1;
            H[static_cast<size_t>((j + 1) * m + j)] = 0.0;

            const double gj = g[static_cast<size_t>(j)];
            g[static_cast<size_t>(j)] = cs[static_cast<size_t>(j)] * gj;
            g[static_cast<size_t>(j + 1)] = -sn[static_cast<size_t>(j)] * gj;

            ++total_it;
            j_used = j + 1;
            rel_res = std::abs(g[static_cast<size_t>(j + 1)]) / b_norm;
            if (rel_res <= tol_rel) break;
        }
        std::vector<double> y(static_cast<size_t>(j_used), 0.0);
        for (int i = j_used - 1; i >= 0; --i) {
            double s = g[static_cast<size_t>(i)];
            for (int c = i + 1; c < j_used; ++c) s -= H[static_cast<size_t>(i * m + c)] * y[static_cast<size_t>(c)];
            const double d = H[static_cast<size_t>(i * m + i)];
            y[static_cast<size_t>(i)] = (std::abs(d) > 1e-30) ? (s / d) : 0.0;
        }
        for (int j = 0; j < j_used; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            for (size_t q = 0; q < n2; ++q) x[q] += yj * Z[static_cast<size_t>(j)][q];
        }
        if (rel_res <= tol_rel) return {total_it, true, rel_res};
    }
    return {total_it, rel_res <= tol_rel, rel_res};
}

// Exact time-averaged 3D Gor'kov potential U(x) with King/Yosioka-Kawasima dipole factor f2
inline double gorkov_potential_phasor(
    double a_rad,
    double rho0,
    double c0,
    double rho_p,
    double c_p,
    double p_abs2,
    double v_abs2
) noexcept {
    constexpr double kPi = 3.14159265358979323846;
    const double kappa0 = 1.0 / (rho0 * c0 * c0);
    const double kappap = 1.0 / (rho_p * c_p * c_p);
    const double f1 = 1.0 - kappap / kappa0;
    const double f2 = 2.0 * (rho_p - rho0) / (2.0 * rho_p + rho0);
    const double vol_p = (4.0 / 3.0) * kPi * a_rad * a_rad * a_rad;
    return vol_p * (f1 * (p_abs2 / (4.0 * rho0 * c0 * c0)) - f2 * (3.0 * rho0 / 8.0) * v_abs2);
}

// Proudman isotropic RANS broadband acoustic power per unit volume [W/m^3]
inline double proudman_acoustic_power(double rho0, double c0, double k_turb, double eps_turb) noexcept {
    if (k_turb <= 0.0 || eps_turb <= 0.0 || c0 <= 0.0) return 0.0;
    constexpr double alpha_eps = 2.0; // Sarkar & Hussaini (1993) / Lilley constant
    const double mt = std::sqrt(2.0 * k_turb) / c0;
    const double mt2 = mt * mt;
    return alpha_eps * rho0 * eps_turb * (mt2 * mt2 * mt);
}

} // namespace cfd_solver::acoustics
