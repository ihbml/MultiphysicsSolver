#pragma once

#include "opt_discrete_adjoint.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd_solver::opt {

// Sparse forward-mode AD scalar for exact polyhedral mesh geometry -> residual -> objective
// vertex sensitivities (zero manual geometry-adjoint approximations; matches h_cs = 1e-30 to ~1e-14).
struct OptSpAD {
    using PairVec = std::vector<std::pair<int, double>>;
    double v = 0.0;
    PairVec d;  // sorted (dof_index, derivative)

    OptSpAD() = default;
    explicit OptSpAD(double val) : v(val) {}

    static OptSpAD seed(double val, int idx) {
        OptSpAD r(val);
        r.d.emplace_back(idx, 1.0);
        return r;
    }

    static void axpby(double a, const PairVec& x, double b, const PairVec& y, PairVec& out) {
        if (x.empty() && y.empty()) return;
        out.reserve(x.size() + y.size());
        size_t i = 0, j = 0;
        while (i < x.size() && j < y.size()) {
            if (x[i].first < y[j].first) {
                const double val = a * x[i].second;
                if (val != 0.0) out.emplace_back(x[i].first, val);
                ++i;
            } else if (y[j].first < x[i].first) {
                const double val = b * y[j].second;
                if (val != 0.0) out.emplace_back(y[j].first, val);
                ++j;
            } else {
                const double val = a * x[i].second + b * y[j].second;
                if (val != 0.0) out.emplace_back(x[i].first, val);
                ++i;
                ++j;
            }
        }
        for (; i < x.size(); ++i) {
            const double val = a * x[i].second;
            if (val != 0.0) out.emplace_back(x[i].first, val);
        }
        for (; j < y.size(); ++j) {
            const double val = b * y[j].second;
            if (val != 0.0) out.emplace_back(y[j].first, val);
        }
    }

    static OptSpAD chain(const OptSpAD& x, double f, double df) {
        OptSpAD r(f);
        if (df != 0.0 && !x.d.empty()) {
            r.d.reserve(x.d.size());
            for (const auto& e : x.d) r.d.emplace_back(e.first, df * e.second);
        }
        return r;
    }

    OptSpAD operator+() const { return *this; }
    OptSpAD operator-() const { return chain(*this, -v, -1.0); }

    friend OptSpAD operator+(const OptSpAD& x, const OptSpAD& y) {
        OptSpAD r(x.v + y.v);
        axpby(1.0, x.d, 1.0, y.d, r.d);
        return r;
    }
    friend OptSpAD operator-(const OptSpAD& x, const OptSpAD& y) {
        OptSpAD r(x.v - y.v);
        axpby(1.0, x.d, -1.0, y.d, r.d);
        return r;
    }
    friend OptSpAD operator*(const OptSpAD& x, const OptSpAD& y) {
        OptSpAD r(x.v * y.v);
        axpby(y.v, x.d, x.v, y.d, r.d);
        return r;
    }
    friend OptSpAD operator/(const OptSpAD& x, const OptSpAD& y) {
        const double inv = 1.0 / y.v;
        const double q = x.v * inv;
        OptSpAD r(q);
        axpby(inv, x.d, -q * inv, y.d, r.d);
        return r;
    }

    OptSpAD& operator+=(const OptSpAD& o) { *this = *this + o; return *this; }
    OptSpAD& operator-=(const OptSpAD& o) { *this = *this - o; return *this; }
    OptSpAD& operator*=(const OptSpAD& o) { *this = *this * o; return *this; }
    OptSpAD& operator/=(const OptSpAD& o) { *this = *this / o; return *this; }
};

inline double to_real(const OptSpAD& x) noexcept { return x.v; }
inline double to_imag(const OptSpAD&) noexcept { return 0.0; }

inline OptSpAD cs_sqrt(const OptSpAD& x) {
    const double s = std::sqrt(x.v);
    return OptSpAD::chain(x, s, 0.5 / s);
}
inline OptSpAD cs_exp(const OptSpAD& x) {
    const double e = std::exp(x.v);
    return OptSpAD::chain(x, e, e);
}
inline OptSpAD cs_log(const OptSpAD& x) {
    return OptSpAD::chain(x, std::log(x.v), 1.0 / x.v);
}

template <typename Scalar>
inline Vec3T<Scalar> cross3(const Vec3T<Scalar>& a, const Vec3T<Scalar>& b) {
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

// Templated watertight polyhedral FVM mesh builder directly from vertex coordinates X.
// Supports double, std::complex<double> (complex-step), and OptSpAD (exact sparse vertex AD).
template <typename Scalar>
inline OptMeshView<Scalar> build_opt_mesh_from_vertices(
    int64_t n_verts,
    const std::vector<Scalar>& verts_xyz,
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* face_offsets,
    const int64_t* face_nodes,
    const int64_t* owner,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    double* min_cell_vol_out = nullptr) {
    if (n_verts <= 0 || n_cells <= 0 || n_faces <= 0 || !face_offsets || !face_nodes ||
        !owner || !neighbour || static_cast<int64_t>(verts_xyz.size()) != 3 * n_verts) {
        throw std::invalid_argument("Invalid mesh vertex/topology arrays in build_opt_mesh_from_vertices");
    }

    OptMeshView<Scalar> mesh;
    mesh.n_cells = static_cast<int>(n_cells);
    mesh.n_faces = static_cast<int>(n_faces);

    // Build patch table (append fallback adiabatic wall at the end).
    mesh.patches.resize(static_cast<size_t>(std::max(0, n_patches)) + 1);
    std::vector<int> orig_face_patch(static_cast<size_t>(n_faces), std::max(0, n_patches));
    for (int p = 0; p < n_patches; ++p) {
        OptPatchSpec spec;
        spec.bc_type = patches_in[p].bc_type;
        spec.t_bc_type = patches_in[p].t_bc_type;
        spec.u_val[0] = patches_in[p].u_val[0];
        spec.u_val[1] = patches_in[p].u_val[1];
        spec.u_val[2] = patches_in[p].u_val[2];
        spec.p_val = patches_in[p].p_val;
        spec.t_val = patches_in[p].t_val;
        spec.q_val = patches_in[p].q_val;
        mesh.patches[static_cast<size_t>(p)] = spec;
        const int64_t start = patches_in[p].start_face;
        const int64_t end = start + patches_in[p].num_faces;
        for (int64_t f = std::max<int64_t>(0, start); f < std::min(n_faces, end); ++f) {
            orig_face_patch[static_cast<size_t>(f)] = p;
        }
    }

    // Order internal faces first, then boundary faces.
    std::vector<int> order;
    order.reserve(static_cast<size_t>(n_faces));
    for (int f = 0; f < mesh.n_faces; ++f) {
        if (neighbour[f] >= 0) order.push_back(f);
    }
    mesh.n_internal_faces = static_cast<int>(order.size());
    for (int f = 0; f < mesh.n_faces; ++f) {
        if (neighbour[f] < 0) order.push_back(f);
    }

    mesh.face_owner.resize(mesh.n_faces);
    mesh.face_nbr.resize(mesh.n_faces);
    mesh.face_patch.resize(mesh.n_faces);
    mesh.face_area_vec.resize(mesh.n_faces);
    mesh.face_area.resize(mesh.n_faces);
    mesh.face_centroid.resize(mesh.n_faces);
    std::vector<Vec3T<Scalar>> face_apex(mesh.n_faces);

    // 1. Exact fan-triangulated face area vectors and centroids.
    for (int nf = 0; nf < mesh.n_faces; ++nf) {
        const int of = order[nf];
        const int c0 = static_cast<int>(owner[of]);
        const int c1 = (neighbour[of] >= 0) ? static_cast<int>(neighbour[of]) : -1;
        if (c0 < 0 || c0 >= mesh.n_cells || c1 >= mesh.n_cells) {
            throw std::invalid_argument("Face owner/neighbour out of range");
        }
        mesh.face_owner[nf] = c0;
        mesh.face_nbr[nf] = c1;
        mesh.face_patch[nf] = (c1 >= 0) ? -1 : orig_face_patch[of];

        const int64_t fb = face_offsets[of];
        const int64_t fe = face_offsets[of + 1];
        const int nv = static_cast<int>(fe - fb);
        if (nv < 3) throw std::invalid_argument("Face has fewer than 3 vertices");

        Vec3T<Scalar> apex{};
        for (int64_t q = fb; q < fe; ++q) {
            const int64_t vid = face_nodes[q];
            if (vid < 0 || vid >= n_verts) throw std::invalid_argument("Face vertex id out of range");
            apex.x += verts_xyz[3 * vid + 0];
            apex.y += verts_xyz[3 * vid + 1];
            apex.z += verts_xyz[3 * vid + 2];
        }
        const Scalar inv_nv(1.0 / static_cast<double>(nv));
        apex = apex * inv_nv;
        face_apex[nf] = apex;

        Vec3T<Scalar> s_sum{};
        Vec3T<Scalar> c_sum{};
        Scalar w_sum{0};
        for (int q = 0; q < nv; ++q) {
            const int64_t v0 = face_nodes[fb + q];
            const int64_t v1 = face_nodes[fb + ((q + 1) % nv)];
            const Vec3T<Scalar> x0(verts_xyz[3 * v0 + 0], verts_xyz[3 * v0 + 1], verts_xyz[3 * v0 + 2]);
            const Vec3T<Scalar> x1(verts_xyz[3 * v1 + 0], verts_xyz[3 * v1 + 1], verts_xyz[3 * v1 + 2]);
            const Vec3T<Scalar> st = cross3(x0 - apex, x1 - apex) * Scalar(0.5);
            const Scalar at = cs_sqrt(dot3(st, st));
            if (!(to_real(at) > 0.0)) throw std::domain_error("Degenerate face triangle");
            s_sum += st;
            c_sum += (apex + x0 + x1) * at;
            w_sum += at;
        }
        const Scalar s2 = dot3(s_sum, s_sum);
        if (!(to_real(s2) > 0.0)) throw std::domain_error("Zero-area face");
        mesh.face_area_vec[nf] = s_sum;
        mesh.face_area[nf] = cs_sqrt(s2);
        mesh.face_centroid[nf] = c_sum / (Scalar(3.0) * w_sum);
    }

    // 2. Build CellFaceCSR and CellWlsCSR.
    std::vector<int> counts(mesh.n_cells, 0), wls_counts(mesh.n_cells, 0);
    for (int f = 0; f < mesh.n_faces; ++f) {
        const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
        counts[c0]++;
        if (c1 >= 0) {
            counts[c1]++; wls_counts[c0]++; wls_counts[c1]++;
        } else if (mesh.patches[mesh.face_patch[f]].bc_type != BC_EMPTY) {
            wls_counts[c0]++;
        }
    }
    mesh.cell_face_csr.offsets.assign(mesh.n_cells + 1, 0);
    mesh.cell_wls_csr.offsets.assign(mesh.n_cells + 1, 0);
    for (int c = 0; c < mesh.n_cells; ++c) {
        mesh.cell_face_csr.offsets[c + 1] = mesh.cell_face_csr.offsets[c] + counts[c];
        mesh.cell_wls_csr.offsets[c + 1] = mesh.cell_wls_csr.offsets[c] + wls_counts[c];
    }
    const int nnz = mesh.cell_face_csr.offsets[mesh.n_cells];
    mesh.cell_face_csr.face_idx.resize(nnz);
    mesh.cell_face_csr.sign.resize(nnz);
    mesh.cell_face_csr.nbr.resize(nnz);
    std::vector<int> cur = mesh.cell_face_csr.offsets;
    for (int f = 0; f < mesh.n_faces; ++f) {
        const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
        const int p0 = cur[c0]++;
        mesh.cell_face_csr.face_idx[p0] = f;
        mesh.cell_face_csr.sign[p0] = 1;
        mesh.cell_face_csr.nbr[p0] = c1;
        if (c1 >= 0) {
            const int p1 = cur[c1]++;
            mesh.cell_face_csr.face_idx[p1] = f;
            mesh.cell_face_csr.sign[p1] = -1;
            mesh.cell_face_csr.nbr[p1] = c0;
        }
    }

    const int wnnz = mesh.cell_wls_csr.offsets[mesh.n_cells];
    mesh.cell_wls_csr.nbr_id.resize(wnnz);
    mesh.cell_wls_csr.is_bface.resize(wnnz);
    mesh.cell_wls_csr.rev_idx.assign(wnnz, -1);
    std::vector<int> wcur = mesh.cell_wls_csr.offsets;
    for (int f = 0; f < mesh.n_faces; ++f) {
        const int c0 = mesh.face_owner[f], c1 = mesh.face_nbr[f];
        if (c1 >= 0) {
            const int p0 = wcur[c0]++, p1 = wcur[c1]++;
            mesh.cell_wls_csr.nbr_id[p0] = c1; mesh.cell_wls_csr.is_bface[p0] = 0; mesh.cell_wls_csr.rev_idx[p0] = p1;
            mesh.cell_wls_csr.nbr_id[p1] = c0; mesh.cell_wls_csr.is_bface[p1] = 0; mesh.cell_wls_csr.rev_idx[p1] = p0;
        } else if (mesh.patches[mesh.face_patch[f]].bc_type != BC_EMPTY) {
            const int p0 = wcur[c0]++;
            mesh.cell_wls_csr.nbr_id[p0] = f; mesh.cell_wls_csr.is_bface[p0] = 1; mesh.cell_wls_csr.rev_idx[p0] = -1;
        }
    }

    // 3. Exact pyramid cell volumes and centroids.
    mesh.cell_volume.resize(mesh.n_cells);
    mesh.cell_centroid.resize(mesh.n_cells);
    double min_vol = std::numeric_limits<double>::infinity();
    for (int c = 0; c < mesh.n_cells; ++c) {
        const int b = mesh.cell_face_csr.offsets[c], e = mesh.cell_face_csr.offsets[c + 1];
        Vec3T<Scalar> xe{};
        for (int k = b; k < e; ++k) xe += mesh.face_centroid[mesh.cell_face_csr.face_idx[k]];
        xe = xe * Scalar(1.0 / static_cast<double>(e - b));

        Scalar vol{0};
        Vec3T<Scalar> cx{};
        for (int k = b; k < e; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            const Scalar sgn(static_cast<double>(mesh.cell_face_csr.sign[k]));
            const Scalar pv = (sgn * Scalar(1.0 / 3.0)) * dot3(face_apex[f] - xe, mesh.face_area_vec[f]);
            vol += pv;
            cx += (mesh.face_centroid[f] * Scalar(0.75) + xe * Scalar(0.25)) * pv;
        }
        min_vol = std::min(min_vol, to_real(vol));
        if (!(to_real(vol) > 0.0)) {
            if (min_cell_vol_out) *min_cell_vol_out = min_vol;
            throw std::domain_error("Inverted or zero-volume cell");
        }
        mesh.cell_volume[c] = vol;
        mesh.cell_centroid[c] = cx / vol;
    }
    if (min_cell_vol_out) *min_cell_vol_out = min_vol;

    // 4. Face interpolation weights, over-relaxed E/d, and non-orthogonal T_f.
    mesh.face_beta.resize(mesh.n_faces);
    mesh.face_e_over_d.resize(mesh.n_faces);
    mesh.face_T.resize(mesh.n_faces);
    for (int nf = 0; nf < mesh.n_faces; ++nf) {
        const int c0 = mesh.face_owner[nf], c1 = mesh.face_nbr[nf];
        const Vec3T<Scalar>& sf = mesh.face_area_vec[nf];
        const Vec3T<Scalar>& xf = mesh.face_centroid[nf];
        const Vec3T<Scalar>& x0 = mesh.cell_centroid[c0];
        const Vec3T<Scalar> df = (c1 >= 0) ? (mesh.cell_centroid[c1] - x0) : (xf - x0);
        const Scalar s2 = dot3(sf, sf);
        const Scalar ds = dot3(df, sf);
        if (!(to_real(ds) > 0.0)) {
            if (min_cell_vol_out) *min_cell_vol_out = -1.0;
            throw std::domain_error("Inverted face orientation (d . S <= 0)");
        }
        const Scalar e_over_d = s2 / ds;
        mesh.face_e_over_d[nf] = e_over_d;
        mesh.face_T[nf] = sf - e_over_d * df;
        if (c1 >= 0) {
            Scalar bval = Scalar(1.0) - dot3(xf - x0, sf) / ds;
            if (to_real(bval) < 0.05) bval = Scalar(0.05);
            else if (to_real(bval) > 0.95) bval = Scalar(0.95);
            mesh.face_beta[nf] = bval;
        } else {
            mesh.face_beta[nf] = Scalar(1.0);
        }
    }

    // 5. Templated WLS weights L_{c,k} = G_c^{-1} (w_k * dx_k) carrying exact vertex derivatives.
    mesh.wls_weights.resize(wnnz);
    for (int c = 0; c < mesh.n_cells; ++c) {
        Mat3T<Scalar> G = Mat3T<Scalar>::zero();
        const Vec3T<Scalar>& xc = mesh.cell_centroid[c];
        const int k0 = mesh.cell_wls_csr.offsets[c], k1 = mesh.cell_wls_csr.offsets[c + 1];
        for (int k = k0; k < k1; ++k) {
            const int id = mesh.cell_wls_csr.nbr_id[k];
            const Vec3T<Scalar>& xk = (mesh.cell_wls_csr.is_bface[k] != 0)
                                          ? mesh.face_centroid[id]
                                          : mesh.cell_centroid[id];
            const Vec3T<Scalar> dx = xk - xc;
            const Scalar w = Scalar(1.0) / dot3(dx, dx);
            G.m[0][0] += w * dx.x * dx.x; G.m[0][1] += w * dx.x * dx.y; G.m[0][2] += w * dx.x * dx.z;
            G.m[1][0] += w * dx.y * dx.x; G.m[1][1] += w * dx.y * dx.y; G.m[1][2] += w * dx.y * dx.z;
            G.m[2][0] += w * dx.z * dx.x; G.m[2][1] += w * dx.z * dx.y; G.m[2][2] += w * dx.z * dx.z;
        }
        G.m[0][0] += Scalar(kWlsReg); G.m[1][1] += Scalar(kWlsReg); G.m[2][2] += Scalar(kWlsReg);
        const Vec3T<Scalar> col0 = G.solve({Scalar(1.0), Scalar(0.0), Scalar(0.0)});
        const Vec3T<Scalar> col1 = G.solve({Scalar(0.0), Scalar(1.0), Scalar(0.0)});
        const Vec3T<Scalar> col2 = G.solve({Scalar(0.0), Scalar(0.0), Scalar(1.0)});
        for (int k = k0; k < k1; ++k) {
            const int id = mesh.cell_wls_csr.nbr_id[k];
            const Vec3T<Scalar>& xk = (mesh.cell_wls_csr.is_bface[k] != 0)
                                          ? mesh.face_centroid[id]
                                          : mesh.cell_centroid[id];
            const Vec3T<Scalar> dx = xk - xc;
            const Scalar w = Scalar(1.0) / dot3(dx, dx);
            const Vec3T<Scalar> rhs = dx * w;
            mesh.wls_weights[k] = {
                col0.x * rhs.x + col1.x * rhs.y + col2.x * rhs.z,
                col0.y * rhs.x + col1.y * rhs.y + col2.y * rhs.z,
                col0.z * rhs.x + col1.z * rhs.y + col2.z * rhs.z,
            };
        }
    }
    return mesh;
}

// Computes exact total shape sensitivity dJ/dX = (dJ/dX)_U + psi^T (dR/dX)_U via OptSpAD.
inline void compute_shape_gradient_spad(
    int64_t n_verts,
    const double* verts_xyz,
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* face_offsets,
    const int64_t* face_nodes,
    const int64_t* owner,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches_in,
    const std::vector<double>& U_real,
    const std::vector<double>& psi_real,
    const std::vector<double>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<double>& dJ_dverts_out) {
    const int64_t nv3 = 3 * n_verts;
    std::vector<OptSpAD> x_ad(static_cast<size_t>(nv3));
    for (int64_t i = 0; i < nv3; ++i) x_ad[static_cast<size_t>(i)] = OptSpAD::seed(verts_xyz[i], static_cast<int>(i));

    const auto mesh_ad = build_opt_mesh_from_vertices<OptSpAD>(
        n_verts, x_ad, n_cells, n_faces, face_offsets, face_nodes,
        owner, neighbour, n_patches, patches_in);

    std::vector<OptSpAD> U_ad(U_real.size()), gb_ad(gamma_bar.size());
    for (size_t i = 0; i < U_real.size(); ++i) U_ad[i] = OptSpAD(U_real[i]);
    for (size_t i = 0; i < gamma_bar.size(); ++i) gb_ad[i] = OptSpAD(gamma_bar[i]);

    OptResidualWorkspace<OptSpAD> wk_ad;
    std::vector<OptSpAD> R_ad;
    eval_coupled_residual_ws(mesh_ad, U_ad, gb_ad, cfg, wk_ad, R_ad);

    ObjectiveEval<OptSpAD> obj_ad;
    eval_objective_and_partials(mesh_ad, U_ad, cfg, obj_ad);

    dJ_dverts_out.assign(static_cast<size_t>(nv3), 0.0);
    for (const auto& e : obj_ad.value.d) {
        dJ_dverts_out[static_cast<size_t>(e.first)] += e.second;
    }
    for (size_t i = 0; i < R_ad.size(); ++i) {
        const double p = psi_real[i];
        if (p == 0.0) continue;
        for (const auto& e : R_ad[i].d) {
            dJ_dverts_out[static_cast<size_t>(e.first)] += p * e.second;
        }
    }
}

}  // namespace cfd_solver::opt
