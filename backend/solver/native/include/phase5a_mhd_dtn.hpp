#pragma once

#include "phase5a_poly_csr.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd_solver::phase5a {

// ----------------------------------------------------------------------------
// 1. Exact 2-Pass Discrete Hodge Projection (max |div(B)| < 1e-14)
// ----------------------------------------------------------------------------
struct HodgeProjector {
    const Phase5aMesh* mesh = nullptr;
    SparseCSR neg_lap;
    ILU0 ilu;
    std::vector<double> psi;
    std::vector<Vec3> grad_psi;

    void init(const Phase5aMesh& m) {
        mesh = &m;
        const int nc = m.num_cells();
        const int nf = m.num_faces();
        SparseTripletBuilder tb(nc);
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = m.faces[fi];
            if (f.neighbor < 0) continue;
            const double c = f.orth_coeff;
            tb.add(f.owner, f.owner, +c);
            tb.add(f.owner, f.neighbor, -c);
            tb.add(f.neighbor, f.neighbor, +c);
            tb.add(f.neighbor, f.owner, -c);
        }
        neg_lap = tb.build();
        ilu.factor(neg_lap, 1e-4);
        psi.assign(nc, 0.0);
        grad_psi.assign(nc, Vec3{0.0, 0.0, 0.0});
    }

    static double compute_max_div_b(
        const Phase5aMesh& m,
        const std::vector<double>& phi_b_face,
        std::vector<double>* div_b_out = nullptr
    ) {
        const CellFaceCSR& csr = m.csr;
        const int nc = csr.n_cells;
        if (div_b_out) div_b_out->resize(nc);
        double max_abs = 0.0;
        for (int c = 0; c < nc; ++c) {
            double s = 0.0;
            for (int k = csr.row_ptr[c]; k < csr.row_ptr[c + 1]; ++k) {
                s += csr.sign[k] * phi_b_face[csr.face_id[k]];
            }
            const double d = s / csr.vol[c];
            if (div_b_out) (*div_b_out)[c] = d;
            max_abs = std::max(max_abs, std::fabs(d));
        }
        return max_abs;
    }

    double project(
        std::vector<double>& phi_b_face,
        std::vector<Vec3>& b_cell,
        std::vector<double>* div_b_out = nullptr,
        int max_iters = 2500
    ) {
        if (!mesh) throw std::runtime_error("HodgeProjector not initialized.");
        const Phase5aMesh& m = *mesh;
        const CellFaceCSR& csr = m.csr;
        const int nc = csr.n_cells;
        const int nf = m.num_faces();

        std::vector<double> rhs(nc, 0.0);
        std::vector<double> dpsi(nc, 0.0);
        std::fill(psi.begin(), psi.end(), 0.0);

        auto mv = [this](const std::vector<double>& v, std::vector<double>& w) { neg_lap.spmv(v, w); };
        auto pc = [this](const std::vector<double>& r, std::vector<double>& z) { ilu.apply(r, z); };

        for (int pass = 0; pass < 2; ++pass) {
            double rhs_sum = 0.0;
            for (int c = 0; c < nc; ++c) {
                double s = 0.0;
                for (int k = csr.row_ptr[c]; k < csr.row_ptr[c + 1]; ++k) {
                    s += csr.sign[k] * phi_b_face[csr.face_id[k]];
                }
                rhs[c] = -s;
                rhs_sum += rhs[c];
            }
            const double mean = rhs_sum / static_cast<double>(nc);
            for (int c = 0; c < nc; ++c) rhs[c] -= mean;

            std::fill(dpsi.begin(), dpsi.end(), 0.0);
            solve_pcg_op(nc, mv, pc, rhs, dpsi, 1e-15, max_iters, true);

            for (int c = 0; c < nc; ++c) psi[c] += dpsi[c];
            for (int fi = 0; fi < nf; ++fi) {
                const Face& f = m.faces[fi];
                if (f.neighbor < 0) continue;
                phi_b_face[fi] -= f.orth_coeff * (dpsi[f.neighbor] - dpsi[f.owner]);
            }
            if (compute_max_div_b(m, phi_b_face, nullptr) < 1e-14) break;
        }

        compute_wls_gradient(
            m, psi, grad_psi,
            [](int, int32_t, double phi_p) noexcept { return phi_p; }
        );
        for (int c = 0; c < nc; ++c) b_cell[c] -= grad_psi[c];
        return compute_max_div_b(m, phi_b_face, div_b_out);
    }
};

// ----------------------------------------------------------------------------
// 2. Real Spherical Harmonics & FreeMHD Spherical DtN Operator (Woodbury SPD)
// ----------------------------------------------------------------------------
inline void eval_real_spherical_harmonics(const Vec3& unit_dir, int l_max, std::vector<double>& y_out) {
    const int nh = (l_max + 1) * (l_max + 1);
    y_out.assign(nh, 0.0);
    const double x = unit_dir.x;
    const double y = unit_dir.y;
    const double z = std::max(-1.0, std::min(1.0, unit_dir.z));
    const double r_xy = std::sqrt(std::max(0.0, 1.0 - z * z));

    std::vector<double> cosm(l_max + 1, 1.0), sinm(l_max + 1, 0.0);
    if (l_max >= 1 && r_xy > 1e-15) {
        const double cp = x / r_xy;
        const double sp = y / r_xy;
        cosm[1] = cp;
        sinm[1] = sp;
        for (int m = 2; m <= l_max; ++m) {
            cosm[m] = cosm[m - 1] * cp - sinm[m - 1] * sp;
            sinm[m] = sinm[m - 1] * cp + cosm[m - 1] * sp;
        }
    } else {
        for (int m = 1; m <= l_max; ++m) { cosm[m] = 0.0; sinm[m] = 0.0; }
    }

    const double sqrt2 = std::sqrt(2.0);
    double pmm = 1.0 / std::sqrt(kFourPi);
    for (int m = 0; m <= l_max; ++m) {
        if (m > 0) pmm *= -std::sqrt((2.0 * m + 1.0) / (2.0 * m)) * r_xy;
        if (m == 0) {
            y_out[0] = pmm;
        } else {
            y_out[m * m + (m + m)] = sqrt2 * pmm * cosm[m];
            y_out[m * m + (m - m)] = sqrt2 * pmm * sinm[m];
        }
        if (m + 1 <= l_max) {
            const double pmmp1 = z * std::sqrt(2.0 * m + 3.0) * pmm;
            const int l1 = m + 1;
            if (m == 0) {
                y_out[l1 * l1 + l1] = pmmp1;
            } else {
                y_out[l1 * l1 + (l1 + m)] = sqrt2 * pmmp1 * cosm[m];
                y_out[l1 * l1 + (l1 - m)] = sqrt2 * pmmp1 * sinm[m];
            }
            double p_prev2 = pmm;
            double p_prev1 = pmmp1;
            for (int l = m + 2; l <= l_max; ++l) {
                const double a = std::sqrt(((2.0 * l + 1.0) * (2.0 * l - 1.0)) /
                                           static_cast<double>(l * l - m * m));
                const double b = std::sqrt(((2.0 * l + 1.0) * static_cast<double>((l - 1) * (l - 1) - m * m)) /
                                           ((2.0 * l - 3.0) * static_cast<double>(l * l - m * m)));
                const double plm = a * z * p_prev1 - b * p_prev2;
                if (m == 0) {
                    y_out[l * l + l] = plm;
                } else {
                    y_out[l * l + (l + m)] = sqrt2 * plm * cosm[m];
                    y_out[l * l + (l - m)] = sqrt2 * plm * sinm[m];
                }
                p_prev2 = p_prev1;
                p_prev1 = plm;
            }
        }
    }
}

struct SphericalDtNOperator {
    int l_max = 6;
    int nh = 0;
    double r_eff = 1.0;
    std::vector<int> bnd_faces;
    std::vector<int> bnd_cells;
    std::vector<double> bnd_area;
    std::vector<double> bnd_df;
    std::vector<int> mode_l;
    std::vector<double> y_mat;
    std::vector<double> l_chol;

    bool init(const Phase5aMesh& mesh, int l_max_in) {
        l_max = std::max(0, std::min(12, l_max_in));
        nh = (l_max + 1) * (l_max + 1);
        mode_l.resize(nh);
        for (int l = 0; l <= l_max; ++l) {
            for (int m = -l; m <= l; ++m) mode_l[l * l + (m + l)] = l;
        }
        bnd_faces.clear();
        bnd_cells.clear();
        bnd_area.clear();
        bnd_df.clear();
        double total_area = 0.0;
        for (int fi = 0; fi < mesh.num_faces(); ++fi) {
            const Face& f = mesh.faces[fi];
            if (f.neighbor < 0 && f.bc_tag == kBcSphereOuterDtN) {
                bnd_faces.push_back(fi);
                bnd_cells.push_back(f.owner);
                bnd_area.push_back(f.area);
                bnd_df.push_back(f.area / std::max(f.orth_coeff, 1e-30));
                total_area += f.area;
            }
        }
        if (bnd_faces.empty() || !(total_area > 0.0)) return false;
        r_eff = std::sqrt(total_area / kFourPi);

        const int nb = static_cast<int>(bnd_faces.size());
        y_mat.assign(static_cast<std::size_t>(nb) * nh, 0.0);
        std::vector<double> ytmp;
        for (int i = 0; i < nb; ++i) {
            eval_real_spherical_harmonics(normalize(mesh.faces[bnd_faces[i]].centroid), l_max, ytmp);
            for (int j = 0; j < nh; ++j) y_mat[static_cast<std::size_t>(i) * nh + j] = ytmp[j];
        }

        std::vector<double> mat_m(static_cast<std::size_t>(nh) * nh, 0.0);
        for (int j = 0; j < nh; ++j) {
            mat_m[static_cast<std::size_t>(j) * nh + j] = r_eff / static_cast<double>(mode_l[j] + 1);
        }
        const double inv_r2 = 1.0 / (r_eff * r_eff);
        for (int i = 0; i < nb; ++i) {
            const double wd = (bnd_area[i] * inv_r2) * bnd_df[i];
            const double* yi = &y_mat[static_cast<std::size_t>(i) * nh];
            for (int j = 0; j < nh; ++j) {
                const double wdj = wd * yi[j];
                for (int k = 0; k <= j; ++k) {
                    mat_m[static_cast<std::size_t>(j) * nh + k] += wdj * yi[k];
                }
            }
        }
        for (int j = 0; j < nh; ++j) {
            for (int k = j + 1; k < nh; ++k) {
                mat_m[static_cast<std::size_t>(j) * nh + k] = mat_m[static_cast<std::size_t>(k) * nh + j];
            }
        }

        l_chol.assign(static_cast<std::size_t>(nh) * nh, 0.0);
        for (int i = 0; i < nh; ++i) {
            for (int j = 0; j <= i; ++j) {
                double s = mat_m[static_cast<std::size_t>(i) * nh + j];
                for (int k = 0; k < j; ++k) {
                    s -= l_chol[static_cast<std::size_t>(i) * nh + k] *
                         l_chol[static_cast<std::size_t>(j) * nh + k];
                }
                if (i == j) {
                    if (!(s > 0.0)) throw std::runtime_error("SphericalDtNOperator matrix not SPD.");
                    l_chol[static_cast<std::size_t>(i) * nh + j] = std::sqrt(s);
                } else {
                    l_chol[static_cast<std::size_t>(i) * nh + j] = s / l_chol[static_cast<std::size_t>(j) * nh + j];
                }
            }
        }
        return true;
    }

    void solve_m(const std::vector<double>& rhs, std::vector<double>& g) const {
        g.resize(nh);
        for (int i = 0; i < nh; ++i) {
            double s = rhs[i];
            for (int k = 0; k < i; ++k) s -= l_chol[static_cast<std::size_t>(i) * nh + k] * g[k];
            g[i] = s / l_chol[static_cast<std::size_t>(i) * nh + i];
        }
        for (int i = nh - 1; i >= 0; --i) {
            double s = g[i];
            for (int k = i + 1; k < nh; ++k) s -= l_chol[static_cast<std::size_t>(k) * nh + i] * g[k];
            g[i] = s / l_chol[static_cast<std::size_t>(i) * nh + i];
        }
    }

    void add_matvec(const std::vector<double>& u, std::vector<double>& y) const {
        const int nb = static_cast<int>(bnd_faces.size());
        const double inv_r2 = 1.0 / (r_eff * r_eff);
        std::vector<double> btu(nh, 0.0);
        for (int i = 0; i < nb; ++i) {
            const double wu = (bnd_area[i] * inv_r2) * u[bnd_cells[i]];
            const double* yi = &y_mat[static_cast<std::size_t>(i) * nh];
            for (int j = 0; j < nh; ++j) btu[j] += wu * yi[j];
        }
        std::vector<double> g;
        solve_m(btu, g);
        for (int i = 0; i < nb; ++i) {
            const double* yi = &y_mat[static_cast<std::size_t>(i) * nh];
            double s = 0.0;
            for (int j = 0; j < nh; ++j) s += yi[j] * g[j];
            y[bnd_cells[i]] += bnd_area[i] * s;
        }
    }

    void extract_face_vals(
        const std::vector<double>& u,
        int n_faces,
        std::vector<double>& face_vals
    ) const {
        const int nb = static_cast<int>(bnd_faces.size());
        const double inv_r2 = 1.0 / (r_eff * r_eff);
        std::vector<double> btu(nh, 0.0);
        for (int i = 0; i < nb; ++i) {
            const double wu = (bnd_area[i] * inv_r2) * u[bnd_cells[i]];
            const double* yi = &y_mat[static_cast<std::size_t>(i) * nh];
            for (int j = 0; j < nh; ++j) btu[j] += wu * yi[j];
        }
        std::vector<double> g;
        solve_m(btu, g);
        face_vals.assign(n_faces, 0.0);
        for (int i = 0; i < nb; ++i) {
            const double* yi = &y_mat[static_cast<std::size_t>(i) * nh];
            double s = 0.0;
            for (int j = 0; j < nh; ++j) s += yi[j] * g[j];
            face_vals[bnd_faces[i]] = u[bnd_cells[i]] - bnd_df[i] * s;
        }
    }
};

// ----------------------------------------------------------------------------
// 3. Low-Rm Electric Potential (Porting Fix 1: T_vec non-orthogonal correction)
// ----------------------------------------------------------------------------
inline SolverStats solve_electric_potential_phi(
    const Phase5aMesh& mesh,
    double sigma_val,
    const std::vector<Vec3>& u,
    const std::vector<Vec3>& b,
    std::vector<double>& phi,
    double tol = 1e-13,
    int max_iters = 2000,
    int n_non_orth = 4
) {
    const int nc = mesh.num_cells();
    const int nf = mesh.num_faces();
    SparseTripletBuilder tb(nc);
    bool has_dirichlet = false;
    for (int fi = 0; fi < nf; ++fi) {
        const Face& f = mesh.faces[fi];
        const double c = sigma_val * f.orth_coeff;
        if (f.neighbor >= 0) {
            tb.add(f.owner, f.owner, +c);
            tb.add(f.owner, f.neighbor, -c);
            tb.add(f.neighbor, f.neighbor, +c);
            tb.add(f.neighbor, f.owner, -c);
        } else if (f.bc_tag == kBcWallConducting) {
            tb.add(f.owner, f.owner, +c);
            has_dirichlet = true;
        }
    }
    const SparseCSR a_mat = tb.build();
    ILU0 ilu;
    ilu.factor(a_mat, has_dirichlet ? 0.0 : 1e-4);
    auto mv = [&a_mat](const std::vector<double>& v, std::vector<double>& w) { a_mat.spmv(v, w); };
    auto pc = [&ilu](const std::vector<double>& r, std::vector<double>& z) { ilu.apply(r, z); };

    std::vector<double> base_rhs(nc, 0.0);
    for (int fi = 0; fi < nf; ++fi) {
        const Face& f = mesh.faces[fi];
        if (f.neighbor < 0) continue;
        const Vec3 emf_f = f.owner_weight * cross(u[f.owner], b[f.owner])
                         + (1.0 - f.owner_weight) * cross(u[f.neighbor], b[f.neighbor]);
        const double flux = sigma_val * dot(emf_f, f.area_vec);
        base_rhs[f.owner] -= flux;
        base_rhs[f.neighbor] += flux;
    }

    phi.assign(nc, 0.0);
    std::vector<double> rhs(nc, 0.0);
    std::vector<Vec3> gphi(nc);
    SolverStats st;
    for (int pass = 0; pass < n_non_orth; ++pass) {
        rhs = base_rhs;
        if (pass > 0) {
            // Porting Fix 1: deferred non-orthogonal T_vec correction on internal & conducting walls
            compute_wls_gradient(
                mesh, phi, gphi,
                [](int, int32_t tag, double phi_p) noexcept {
                    return (tag == kBcWallConducting) ? 0.0 : phi_p;
                }
            );
            for (int fi = 0; fi < nf; ++fi) {
                const Face& f = mesh.faces[fi];
                if (f.neighbor >= 0) {
                    const Vec3 gf = f.owner_weight * gphi[f.owner]
                                  + (1.0 - f.owner_weight) * gphi[f.neighbor];
                    const double tflux = sigma_val * dot(gf, f.t_vec);
                    rhs[f.owner] += tflux;
                    rhs[f.neighbor] -= tflux;
                } else if (f.bc_tag == kBcWallConducting) {
                    rhs[f.owner] += sigma_val * dot(gphi[f.owner], f.t_vec);
                }
            }
        }
        if (!has_dirichlet) {
            double mean = 0.0;
            for (double v : rhs) mean += v;
            mean /= static_cast<double>(nc);
            for (double& v : rhs) v -= mean;
        }
        st = solve_pcg_op(nc, mv, pc, rhs, phi, tol, max_iters, !has_dirichlet);
    }
    return st;
}

// ----------------------------------------------------------------------------
// 4. Unified FreeMHD-DtN & Low-Rm A-phi + 2-Pass Hodge Solver
// ----------------------------------------------------------------------------
struct FreeMhdResult {
    std::vector<Vec3> a_vec;
    std::vector<Vec3> b_cell;
    std::vector<double> phi_b_face;
    std::vector<double> phi_e;
    std::vector<Vec3> j_cell;
    std::vector<Vec3> lorentz;
    std::vector<double> q_joule;
    double max_div_b = 0.0;
    double total_joule_w = 0.0;
    double max_b_mag = 0.0;
    double max_lorentz_mag = 0.0;
    double dtn_r_eff = 0.0;
    int linear_iters_total = 0;
};

inline FreeMhdResult solve_free_mhd_dtn(
    const Phase5aMesh& mesh,
    const std::vector<Vec3>& j_ext,
    const std::vector<Vec3>& u_cell,
    const std::vector<Vec3>& b_ext,
    int l_max,
    bool use_dtn,
    double mu0,
    double sigma_elec,
    double tol,
    int max_iters
) {
    const int nc = mesh.num_cells();
    const int nf = mesh.num_faces();
    FreeMhdResult res;

    SphericalDtNOperator dtn;
    const bool dtn_active = use_dtn && dtn.init(mesh, l_max);
    res.dtn_r_eff = dtn_active ? dtn.r_eff : 0.0;

    // 1. Solve vector potential -div((1/mu0) grad A_alpha) = J_ext_alpha (if J_ext non-zero)
    double j_ext_max = 0.0;
    for (int c = 0; c < nc; ++c) j_ext_max = std::max(j_ext_max, norm(j_ext[c]));

    res.a_vec.assign(nc, Vec3{0.0, 0.0, 0.0});
    res.b_cell = b_ext;

    if (j_ext_max > 0.0) {
        SparseTripletBuilder tb(nc), tb_pc(nc);
        bool has_dirichlet = false;
        for (int fi = 0; fi < nf; ++fi) {
            const Face& f = mesh.faces[fi];
            const double c = f.orth_coeff;
            if (f.neighbor >= 0) {
                tb.add(f.owner, f.owner, +c);
                tb.add(f.owner, f.neighbor, -c);
                tb.add(f.neighbor, f.neighbor, +c);
                tb.add(f.neighbor, f.owner, -c);
                tb_pc.add(f.owner, f.owner, +c);
                tb_pc.add(f.owner, f.neighbor, -c);
                tb_pc.add(f.neighbor, f.neighbor, +c);
                tb_pc.add(f.neighbor, f.owner, -c);
            } else if (dtn_active && f.bc_tag == kBcSphereOuterDtN) {
                tb_pc.add(f.owner, f.owner, f.area * (2.0 / dtn.r_eff));
            } else if (f.bc_tag == kBcWallConducting || f.bc_tag == kBcSphereOuterDtN) {
                tb.add(f.owner, f.owner, +c);
                tb_pc.add(f.owner, f.owner, +c);
                has_dirichlet = true;
            }
        }
        const SparseCSR l_int = tb.build();
        const SparseCSR l_pc = tb_pc.build();
        const bool singular = (!dtn_active && !has_dirichlet);
        ILU0 ilu;
        ilu.factor(l_pc, singular ? 1e-4 : 0.0);

        auto mv = [&](const std::vector<double>& v, std::vector<double>& w) {
            l_int.spmv(v, w);
            if (dtn_active) dtn.add_matvec(v, w);
        };
        auto pc = [&](const std::vector<double>& r, std::vector<double>& z) { ilu.apply(r, z); };

        std::array<std::vector<double>, 3> face_bc;
        for (int comp = 0; comp < 3; ++comp) face_bc[comp].assign(nf, 0.0);
        std::vector<double> sol(nc), rhs(nc);
        std::vector<Vec3> gsol(nc);

        for (int comp = 0; comp < 3; ++comp) {
            std::fill(sol.begin(), sol.end(), 0.0);
            for (int pass = 0; pass < 5; ++pass) {
                for (int c = 0; c < nc; ++c) rhs[c] = mu0 * j_ext[c][comp] * mesh.cells[c].volume;
                if (pass > 0) {
                    if (dtn_active) dtn.extract_face_vals(sol, nf, face_bc[comp]);
                    compute_wls_gradient(
                        mesh, sol, gsol,
                        [&](int fi, int32_t tag, double phi_p) noexcept {
                            if (dtn_active && tag == kBcSphereOuterDtN) return face_bc[comp][fi];
                            if (tag == kBcWallConducting || tag == kBcSphereOuterDtN) return 0.0;
                            return phi_p;
                        }
                    );
                    for (int fi = 0; fi < nf; ++fi) {
                        const Face& f = mesh.faces[fi];
                        if (f.neighbor >= 0) {
                            const Vec3 gf = f.owner_weight * gsol[f.owner]
                                          + (1.0 - f.owner_weight) * gsol[f.neighbor];
                            const double tf = dot(gf, f.t_vec);
                            rhs[f.owner] += tf;
                            rhs[f.neighbor] -= tf;
                        } else if (dtn_active || f.bc_tag == kBcWallConducting || f.bc_tag == kBcSphereOuterDtN) {
                            rhs[f.owner] += dot(gsol[f.owner], f.t_vec);
                        }
                    }
                }
                if (singular) {
                    double mean = 0.0;
                    for (double v : rhs) mean += v;
                    mean /= static_cast<double>(nc);
                    for (double& v : rhs) v -= mean;
                }
                const auto st = solve_pcg_op(nc, mv, pc, rhs, sol, tol, max_iters, singular);
                res.linear_iters_total += st.iters;
            }
            if (dtn_active) dtn.extract_face_vals(sol, nf, face_bc[comp]);
            for (int c = 0; c < nc; ++c) res.a_vec[c][comp] = sol[c];
        }

        // B_induced = curl(A)
        std::vector<double> ax(nc), ay(nc), az(nc);
        for (int c = 0; c < nc; ++c) { ax[c] = res.a_vec[c].x; ay[c] = res.a_vec[c].y; az[c] = res.a_vec[c].z; }
        std::vector<Vec3> gax, gay, gaz;
        auto bc_a = [&](int comp) {
            return [&, comp](int fi, int32_t tag, double phi_p) noexcept {
                if (dtn_active && tag == kBcSphereOuterDtN) return face_bc[comp][fi];
                if (tag == kBcWallConducting || tag == kBcSphereOuterDtN) return 0.0;
                return phi_p;
            };
        };
        compute_wls_gradient(mesh, ax, gax, bc_a(0));
        compute_wls_gradient(mesh, ay, gay, bc_a(1));
        compute_wls_gradient(mesh, az, gaz, bc_a(2));
        for (int c = 0; c < nc; ++c) {
            res.b_cell[c] += Vec3{gaz[c].y - gay[c].z, gax[c].z - gaz[c].x, gay[c].x - gax[c].y};
        }
    }

    // 2. Construct face magnetic fluxes and run 2-Pass Hodge projection (div B = 0)
    res.phi_b_face.resize(nf);
    for (int fi = 0; fi < nf; ++fi) {
        const Face& f = mesh.faces[fi];
        if (f.neighbor >= 0) {
            const Vec3 bf = f.owner_weight * res.b_cell[f.owner]
                          + (1.0 - f.owner_weight) * res.b_cell[f.neighbor];
            res.phi_b_face[fi] = dot(bf, f.area_vec);
        } else {
            res.phi_b_face[fi] = dot(res.b_cell[f.owner], f.area_vec);
        }
    }
    HodgeProjector hodge;
    hodge.init(mesh);
    res.max_div_b = hodge.project(res.phi_b_face, res.b_cell, nullptr, max_iters);

    // 3. Low-Rm electric potential phi, current J = sigma(-grad phi + u x B), Lorentz J x B, Joule |J|^2/sigma
    const auto st_phi = solve_electric_potential_phi(mesh, sigma_elec, u_cell, res.b_cell, res.phi_e, tol, max_iters);
    res.linear_iters_total += st_phi.iters;

    std::vector<Vec3> gphi;
    compute_wls_gradient(
        mesh, res.phi_e, gphi,
        [](int, int32_t tag, double phi_p) noexcept {
            return (tag == kBcWallConducting) ? 0.0 : phi_p;
        }
    );

    res.j_cell.resize(nc);
    res.lorentz.resize(nc);
    res.q_joule.resize(nc);
    for (int c = 0; c < nc; ++c) {
        const Vec3 j_ind = sigma_elec * (-gphi[c] + cross(u_cell[c], res.b_cell[c]));
        res.j_cell[c] = j_ind + j_ext[c];
        res.lorentz[c] = cross(res.j_cell[c], res.b_cell[c]);
        res.q_joule[c] = (sigma_elec > 1e-30) ? (norm2(res.j_cell[c]) / sigma_elec) : 0.0;
        res.total_joule_w += res.q_joule[c] * mesh.cells[c].volume;
        res.max_b_mag = std::max(res.max_b_mag, norm(res.b_cell[c]));
        res.max_lorentz_mag = std::max(res.max_lorentz_mag, norm(res.lorentz[c]));
    }
    return res;
}

}  // namespace cfd_solver::phase5a
