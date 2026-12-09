#pragma once

#include "cfd_solver_abi.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace cfd_solver::opt {

// Holomorphic scalar utilities supporting double, std::complex<double>, and OptDual.
template <typename T>
struct IsComplex : std::false_type {};

template <typename T>
struct IsComplex<std::complex<T>> : std::true_type {};

template <typename T>
inline constexpr bool kIsComplexV = IsComplex<T>::value;

inline double to_real(double x) noexcept { return x; }
inline double to_imag(double) noexcept { return 0.0; }
inline double to_real(const std::complex<double>& x) noexcept { return x.real(); }
inline double to_imag(const std::complex<double>& x) noexcept { return x.imag(); }

template <typename BaseScalar>
struct OptDual {
    BaseScalar v{0};
    BaseScalar d{0};

    OptDual() = default;
    OptDual(double x) requires (!std::is_same_v<BaseScalar, double>)
        : v(BaseScalar(x)), d(BaseScalar(0)) {}
    OptDual(const BaseScalar& val) : v(val), d(BaseScalar(0)) {}
    OptDual(const BaseScalar& val, const BaseScalar& dot) : v(val), d(dot) {}

    OptDual operator+() const noexcept { return *this; }
    OptDual operator-() const noexcept { return {-v, -d}; }
    OptDual operator+(const OptDual& o) const noexcept { return {v + o.v, d + o.d}; }
    OptDual operator-(const OptDual& o) const noexcept { return {v - o.v, d - o.d}; }
    OptDual operator*(const OptDual& o) const noexcept {
        return {v * o.v, v * o.d + d * o.v};
    }
    OptDual operator/(const OptDual& o) const noexcept {
        const BaseScalar inv = BaseScalar(1.0) / o.v;
        return {v * inv, (d * o.v - v * o.d) * inv * inv};
    }
    OptDual& operator+=(const OptDual& o) noexcept {
        v += o.v;
        d += o.d;
        return *this;
    }
    OptDual& operator-=(const OptDual& o) noexcept {
        v -= o.v;
        d -= o.d;
        return *this;
    }
    OptDual& operator*=(const OptDual& o) noexcept {
        *this = *this * o;
        return *this;
    }
    OptDual& operator/=(const OptDual& o) noexcept {
        *this = *this / o;
        return *this;
    }
};

template <typename B>
inline double to_real(const OptDual<B>& x) noexcept {
    return to_real(x.v);
}

template <typename B>
inline double to_imag(const OptDual<B>& x) noexcept {
    return to_imag(x.v);
}

template <typename Scalar>
inline Scalar cs_sqrt(const Scalar& x) {
    using std::sqrt;
    return sqrt(x);
}

template <typename B>
inline OptDual<B> cs_sqrt(const OptDual<B>& x) {
    const B s = cs_sqrt(x.v);
    return {s, x.d / (B(2.0) * s)};
}

template <typename Scalar>
inline Scalar cs_exp(const Scalar& x) {
    using std::exp;
    return exp(x);
}

template <typename B>
inline OptDual<B> cs_exp(const OptDual<B>& x) {
    const B e = cs_exp(x.v);
    return {e, e * x.d};
}

template <typename Scalar>
inline Scalar cs_log(const Scalar& x) {
    using std::log;
    return log(x);
}

template <typename B>
inline OptDual<B> cs_log(const OptDual<B>& x) {
    return {cs_log(x.v), x.d / x.v};
}

template <typename Scalar>
inline Scalar cs_smooth_abs(const Scalar& x, double eps) {
    return cs_sqrt(x * x + Scalar(eps * eps));
}

template <typename Scalar>
struct Vec3T {
    Scalar x{0};
    Scalar y{0};
    Scalar z{0};

    Vec3T() = default;
    Vec3T(const Scalar& vx, const Scalar& vy, const Scalar& vz)
        : x(vx), y(vy), z(vz) {}

    Vec3T operator+(const Vec3T& o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
    Vec3T operator-(const Vec3T& o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
    Vec3T operator-() const noexcept { return {-x, -y, -z}; }
    Vec3T operator*(const Scalar& s) const noexcept { return {x * s, y * s, z * s}; }
    Vec3T operator/(const Scalar& s) const noexcept {
        const Scalar inv = Scalar(1.0) / s;
        return {x * inv, y * inv, z * inv};
    }
    Vec3T& operator+=(const Vec3T& o) noexcept {
        x += o.x;
        y += o.y;
        z += o.z;
        return *this;
    }
    Vec3T& operator-=(const Vec3T& o) noexcept {
        x -= o.x;
        y -= o.y;
        z -= o.z;
        return *this;
    }
};

template <typename Scalar>
inline Vec3T<Scalar> operator*(const Scalar& s, const Vec3T<Scalar>& v) noexcept {
    return {s * v.x, s * v.y, s * v.z};
}

template <typename Scalar>
inline Scalar dot3(const Vec3T<Scalar>& a, const Vec3T<Scalar>& b) noexcept {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

template <typename Scalar>
struct Mat3T {
    Scalar m[3][3]{};

    static Mat3T zero() noexcept { return Mat3T{}; }

    Vec3T<Scalar> solve(const Vec3T<Scalar>& b) const {
        Scalar a[3][3];
        Scalar rhs[3] = {b.x, b.y, b.z};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) a[i][j] = m[i][j];
        }
        for (int k = 0; k < 3; ++k) {
            int piv = k;
            double max_v = std::abs(to_real(a[k][k]));
            for (int r = k + 1; r < 3; ++r) {
                const double v = std::abs(to_real(a[r][k]));
                if (v > max_v) {
                    max_v = v;
                    piv = r;
                }
            }
            if (piv != k) {
                for (int c = k; c < 3; ++c) std::swap(a[k][c], a[piv][c]);
                std::swap(rhs[k], rhs[piv]);
            }
            const Scalar diag = a[k][k];
            const Scalar inv_d = Scalar(1.0) / diag;
            for (int r = k + 1; r < 3; ++r) {
                const Scalar f = a[r][k] * inv_d;
                for (int c = k + 1; c < 3; ++c) a[r][c] -= f * a[k][c];
                rhs[r] -= f * rhs[k];
            }
        }
        Scalar x[3]{};
        for (int i = 2; i >= 0; --i) {
            Scalar s = rhs[i];
            for (int j = i + 1; j < 3; ++j) s -= a[i][j] * x[j];
            x[i] = s / a[i][i];
        }
        return {x[0], x[1], x[2]};
    }
};

struct CellFaceCSR {
    std::vector<int> offsets;
    std::vector<int> face_idx;
    std::vector<int8_t> sign;  // +1 for owner, -1 for neighbor
    std::vector<int> nbr;      // neighbor cell or -1 for boundary
};

struct CellWlsCSR {
    std::vector<int> offsets;
    std::vector<int> nbr_id;     // cell id if is_bface==0, else boundary face id
    std::vector<uint8_t> is_bface;
};

struct OptPatchSpec {
    int32_t bc_type = BC_WALL_NOSLIP;
    int32_t t_bc_type = TBC_ZERO_GRADIENT;
    double u_val[3] = {0.0, 0.0, 0.0};
    double p_val = 0.0;
    double t_val = 300.0;
    double q_val = 0.0;
};

inline constexpr double kWlsReg = 1e-13;

template <typename Scalar>
struct OptMeshView {
    int n_cells = 0;
    int n_faces = 0;
    int n_internal_faces = 0;

    std::vector<int> face_owner;
    std::vector<int> face_nbr;
    std::vector<int> face_patch;  // -1 for internal, else index into patches
    std::vector<OptPatchSpec> patches;

    CellFaceCSR cell_face_csr;
    CellWlsCSR cell_wls_csr;

    std::vector<Vec3T<Scalar>> face_area_vec;
    std::vector<Scalar> face_area;
    std::vector<Vec3T<Scalar>> face_centroid;
    std::vector<Scalar> face_beta;       // interpolation weight on owner c0
    std::vector<Scalar> face_e_over_d;   // |S_f|^2 / (d_f . S_f)
    std::vector<Vec3T<Scalar>> face_T;   // non-orthogonal part S_f - E_over_d * d_f
    std::vector<Scalar> cell_volume;
    std::vector<Vec3T<Scalar>> cell_centroid;

    template <typename OtherScalar>
    OptMeshView<OtherScalar> cast_scalar() const {
        OptMeshView<OtherScalar> out;
        out.n_cells = n_cells;
        out.n_faces = n_faces;
        out.n_internal_faces = n_internal_faces;
        out.face_owner = face_owner;
        out.face_nbr = face_nbr;
        out.face_patch = face_patch;
        out.patches = patches;
        out.cell_face_csr = cell_face_csr;
        out.cell_wls_csr = cell_wls_csr;
        auto lift_s = [](const std::vector<Scalar>& src) {
            std::vector<OtherScalar> dst(src.size());
            for (size_t i = 0; i < src.size(); ++i) dst[i] = OtherScalar(to_real(src[i]));
            return dst;
        };
        auto lift_v = [](const std::vector<Vec3T<Scalar>>& src) {
            std::vector<Vec3T<OtherScalar>> dst(src.size());
            for (size_t i = 0; i < src.size(); ++i) {
                dst[i] = Vec3T<OtherScalar>(OtherScalar(to_real(src[i].x)),
                                            OtherScalar(to_real(src[i].y)),
                                            OtherScalar(to_real(src[i].z)));
            }
            return dst;
        };
        out.face_area_vec = lift_v(face_area_vec);
        out.face_area = lift_s(face_area);
        out.face_centroid = lift_v(face_centroid);
        out.face_beta = lift_s(face_beta);
        out.face_e_over_d = lift_s(face_e_over_d);
        out.face_T = lift_v(face_T);
        out.cell_volume = lift_s(cell_volume);
        out.cell_centroid = lift_v(cell_centroid);
        return out;
    }

    template <typename OtherScalar>
    OptMeshView<OptDual<OtherScalar>> lift_dual() const requires std::is_same_v<Scalar, OtherScalar> {
        OptMeshView<OptDual<OtherScalar>> out;
        out.n_cells = n_cells;
        out.n_faces = n_faces;
        out.n_internal_faces = n_internal_faces;
        out.face_owner = face_owner;
        out.face_nbr = face_nbr;
        out.face_patch = face_patch;
        out.patches = patches;
        out.cell_face_csr = cell_face_csr;
        out.cell_wls_csr = cell_wls_csr;
        auto lift_s = [](const std::vector<Scalar>& src) {
            std::vector<OptDual<OtherScalar>> dst(src.size());
            for (size_t i = 0; i < src.size(); ++i) dst[i] = OptDual<OtherScalar>(src[i]);
            return dst;
        };
        auto lift_v = [](const std::vector<Vec3T<Scalar>>& src) {
            std::vector<Vec3T<OptDual<OtherScalar>>> dst(src.size());
            for (size_t i = 0; i < src.size(); ++i) {
                dst[i] = Vec3T<OptDual<OtherScalar>>(OptDual<OtherScalar>(src[i].x),
                                                     OptDual<OtherScalar>(src[i].y),
                                                     OptDual<OtherScalar>(src[i].z));
            }
            return dst;
        };
        out.face_area_vec = lift_v(face_area_vec);
        out.face_area = lift_s(face_area);
        out.face_centroid = lift_v(face_centroid);
        out.face_beta = lift_s(face_beta);
        out.face_e_over_d = lift_s(face_e_over_d);
        out.face_T = lift_v(face_T);
        out.cell_volume = lift_s(cell_volume);
        out.cell_centroid = lift_v(cell_centroid);
        return out;
    }

    void compute_wls_gradient(const std::vector<Scalar>& phi,
                              const std::vector<Scalar>& b_phi,
                              std::vector<Vec3T<Scalar>>& grad_out) const {
        grad_out.resize(n_cells);
        for (int c = 0; c < n_cells; ++c) {
            Mat3T<Scalar> G = Mat3T<Scalar>::zero();
            Vec3T<Scalar> b{};
            const Vec3T<Scalar> xc = cell_centroid[c];
            const Scalar pc = phi[c];
            for (int k = cell_wls_csr.offsets[c]; k < cell_wls_csr.offsets[c + 1]; ++k) {
                const int id = cell_wls_csr.nbr_id[k];
                const bool is_bf = (cell_wls_csr.is_bface[k] != 0);
                const Vec3T<Scalar> xk = is_bf ? face_centroid[id] : cell_centroid[id];
                const Scalar pk = is_bf ? b_phi[id] : phi[id];
                const Vec3T<Scalar> dx = xk - xc;
                const Scalar w = Scalar(1.0) / dot3(dx, dx);
                const Scalar dp = pk - pc;
                G.m[0][0] += w * dx.x * dx.x;
                G.m[0][1] += w * dx.x * dx.y;
                G.m[0][2] += w * dx.x * dx.z;
                G.m[1][0] += w * dx.y * dx.x;
                G.m[1][1] += w * dx.y * dx.y;
                G.m[1][2] += w * dx.y * dx.z;
                G.m[2][0] += w * dx.z * dx.x;
                G.m[2][1] += w * dx.z * dx.y;
                G.m[2][2] += w * dx.z * dx.z;
                b += (w * dp) * dx;
            }
            G.m[0][0] += Scalar(kWlsReg);
            G.m[1][1] += Scalar(kWlsReg);
            G.m[2][2] += Scalar(kWlsReg);
            grad_out[c] = G.solve(b);
        }
    }
};

inline OptMeshView<double> build_opt_mesh_view(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    int32_t n_patches,
    const SolverPatchBcC* patches_in) {
    if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
        !cell_volumes || !face_centres || !face_areas) {
        throw std::invalid_argument("Invalid mesh pointers or extents in build_opt_mesh_view");
    }

    OptMeshView<double> mesh;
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

    mesh.cell_volume.resize(mesh.n_cells);
    mesh.cell_centroid.resize(mesh.n_cells);
    for (int c = 0; c < mesh.n_cells; ++c) {
        if (!(cell_volumes[c] > 0.0)) {
            throw std::invalid_argument("Non-positive cell volume");
        }
        mesh.cell_volume[c] = cell_volumes[c];
        mesh.cell_centroid[c] = {cell_centres[3 * c + 0],
                                 cell_centres[3 * c + 1],
                                 cell_centres[3 * c + 2]};
    }

    mesh.face_owner.resize(mesh.n_faces);
    mesh.face_nbr.resize(mesh.n_faces);
    mesh.face_patch.resize(mesh.n_faces);
    mesh.face_area_vec.resize(mesh.n_faces);
    mesh.face_area.resize(mesh.n_faces);
    mesh.face_centroid.resize(mesh.n_faces);
    mesh.face_beta.resize(mesh.n_faces);
    mesh.face_e_over_d.resize(mesh.n_faces);
    mesh.face_T.resize(mesh.n_faces);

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

        const Vec3T<double> sf{face_areas[3 * of + 0],
                               face_areas[3 * of + 1],
                               face_areas[3 * of + 2]};
        const Vec3T<double> xf{face_centres[3 * of + 0],
                               face_centres[3 * of + 1],
                               face_centres[3 * of + 2]};
        const double s2 = dot3(sf, sf);
        const double area = std::sqrt(s2);
        const Vec3T<double> x0 = mesh.cell_centroid[c0];
        const Vec3T<double> df = (c1 >= 0) ? (mesh.cell_centroid[c1] - x0) : (xf - x0);
        const double ds = dot3(df, sf);
        if (!(s2 > 0.0 && ds > 0.0)) {
            throw std::invalid_argument("Degenerate or inverted face geometry");
        }
        const double e_over_d = s2 / ds;
        mesh.face_area_vec[nf] = sf;
        mesh.face_area[nf] = area;
        mesh.face_centroid[nf] = xf;
        mesh.face_e_over_d[nf] = e_over_d;
        mesh.face_T[nf] = sf - e_over_d * df;
        if (c1 >= 0) {
            const double frac = dot3(xf - x0, sf) / ds;
            mesh.face_beta[nf] = std::clamp(1.0 - frac, 0.05, 0.95);
        } else {
            mesh.face_beta[nf] = 1.0;
        }
    }

    // Build CellFaceCSR and CellWlsCSR (excluding BC_EMPTY faces from WLS stencil).
    std::vector<int> counts(mesh.n_cells, 0);
    std::vector<int> wls_counts(mesh.n_cells, 0);
    for (int f = 0; f < mesh.n_faces; ++f) {
        const int c0 = mesh.face_owner[f];
        const int c1 = mesh.face_nbr[f];
        counts[c0]++;
        if (c1 >= 0) {
            counts[c1]++;
            wls_counts[c0]++;
            wls_counts[c1]++;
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
        const int c0 = mesh.face_owner[f];
        const int c1 = mesh.face_nbr[f];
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
    std::vector<int> wcur = mesh.cell_wls_csr.offsets;
    for (int f = 0; f < mesh.n_faces; ++f) {
        const int c0 = mesh.face_owner[f];
        const int c1 = mesh.face_nbr[f];
        if (c1 >= 0) {
            const int p0 = wcur[c0]++;
            mesh.cell_wls_csr.nbr_id[p0] = c1;
            mesh.cell_wls_csr.is_bface[p0] = 0;
            const int p1 = wcur[c1]++;
            mesh.cell_wls_csr.nbr_id[p1] = c0;
            mesh.cell_wls_csr.is_bface[p1] = 0;
        } else if (mesh.patches[mesh.face_patch[f]].bc_type != BC_EMPTY) {
            const int p0 = wcur[c0]++;
            mesh.cell_wls_csr.nbr_id[p0] = f;
            mesh.cell_wls_csr.is_bface[p0] = 1;
        }
    }
    return mesh;
}

template <typename Scalar>
inline void eval_coupled_residual(
    const OptMeshView<Scalar>& mesh,
    const std::vector<Scalar>& U,
    const std::vector<Scalar>& gamma_bar,
    const SolverOptBrinkmanConfigC& cfg,
    std::vector<Scalar>& R) {
    const int nc = mesh.n_cells;
    const int nf = mesh.n_faces;
    const int nint = mesh.n_internal_faces;
    R.assign(5 * nc, Scalar(0));

    const Scalar rho(cfg.rho);
    const Scalar mu(cfg.mu);
    const Scalar cp(cfg.cp);
    const Scalar k_fluid(cfg.k_fluid);
    const Scalar k_solid(cfg.k_solid);
    const Scalar alpha_min(cfg.alpha_min);
    const Scalar alpha_max(cfg.alpha_max);
    const Scalar q_alpha(cfg.q_alpha);
    const Scalar q_k(cfg.q_k);
    const Scalar qv_fluid(cfg.q_vol_fluid);
    const Scalar qv_solid(cfg.q_vol_solid);

    std::vector<Scalar> u_c(nc), v_c(nc), w_c(nc), p_c(nc), T_c(nc);
    std::vector<Scalar> alpha_c(nc), k_c(nc), qv_c(nc), d_c(nc);
    for (int c = 0; c < nc; ++c) {
        u_c[c] = U[5 * c + 0];
        v_c[c] = U[5 * c + 1];
        w_c[c] = U[5 * c + 2];
        p_c[c] = U[5 * c + 3];
        T_c[c] = U[5 * c + 4];
        const Scalar g = gamma_bar[c];
        alpha_c[c] = alpha_min + (alpha_max - alpha_min) * (q_alpha * (Scalar(1.0) - g) / (q_alpha + g));
        k_c[c] = k_solid + (k_fluid - k_solid) * (g * (Scalar(1.0) + q_k) / (q_k + g));
        qv_c[c] = qv_solid + (qv_fluid - qv_solid) * g;
    }

    for (int c = 0; c < nc; ++c) {
        const Vec3T<Scalar> uc(u_c[c], v_c[c], w_c[c]);
        Scalar a_diff{0};
        Scalar a_conv{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            if (mesh.face_nbr[f] < 0 && mesh.patches[mesh.face_patch[f]].bc_type == BC_EMPTY) {
                continue;
            }
            a_diff += mu * mesh.face_e_over_d[f];
            const Scalar us = dot3(uc, mesh.face_area_vec[f]);
            a_conv += Scalar(0.5) * rho * cs_smooth_abs(us, cfg.eps_conv);
        }
        const Scalar a_P = a_diff + a_conv + mesh.cell_volume[c] * alpha_c[c];
        d_c[c] = mesh.cell_volume[c] / a_P;
    }

    std::vector<Scalar> bu(nf, Scalar(0)), bv(nf, Scalar(0)), bw(nf, Scalar(0));
    std::vector<Scalar> bp(nf, Scalar(0)), bT(nf, Scalar(0));
    for (int f = nint; f < nf; ++f) {
        const int c0 = mesh.face_owner[f];
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_INLET_VELOCITY) {
            bu[f] = Scalar(patch.u_val[0]);
            bv[f] = Scalar(patch.u_val[1]);
            bw[f] = Scalar(patch.u_val[2]);
            bp[f] = p_c[c0];
            bT[f] = (patch.t_bc_type == TBC_FIXED_VALUE) ? Scalar(patch.t_val) : T_c[c0];
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            bu[f] = u_c[c0];
            bv[f] = v_c[c0];
            bw[f] = w_c[c0];
            bp[f] = Scalar(patch.p_val);
            bT[f] = T_c[c0];
        } else if (patch.bc_type == BC_SYMMETRY || patch.bc_type == BC_EMPTY) {
            bu[f] = u_c[c0];
            bv[f] = v_c[c0];
            bw[f] = w_c[c0];
            bp[f] = p_c[c0];
            bT[f] = T_c[c0];
        } else {
            bu[f] = Scalar(0);
            bv[f] = Scalar(0);
            bw[f] = Scalar(0);
            bp[f] = p_c[c0];
            bT[f] = (patch.t_bc_type == TBC_FIXED_VALUE) ? Scalar(patch.t_val) : T_c[c0];
        }
    }

    std::vector<Vec3T<Scalar>> gu, gv, gw, gp, gT;
    mesh.compute_wls_gradient(u_c, bu, gu);
    mesh.compute_wls_gradient(v_c, bv, gv);
    mesh.compute_wls_gradient(w_c, bw, gw);
    mesh.compute_wls_gradient(p_c, bp, gp);
    mesh.compute_wls_gradient(T_c, bT, gT);

    std::vector<Scalar> f_u(nf, Scalar(0)), f_v(nf, Scalar(0)), f_w(nf, Scalar(0));
    std::vector<Scalar> f_p(nf, Scalar(0)), f_T(nf, Scalar(0));

    for (int f = 0; f < nint; ++f) {
        const int c0 = mesh.face_owner[f];
        const int c1 = mesh.face_nbr[f];
        const Scalar beta = mesh.face_beta[f];
        const Scalar omb = Scalar(1.0) - beta;
        const Vec3T<Scalar>& S_f = mesh.face_area_vec[f];
        const Vec3T<Scalar>& T_f = mesh.face_T[f];
        const Scalar E_over_d = mesh.face_e_over_d[f];

        const Scalar d0 = d_c[c0];
        const Scalar d1 = d_c[c1];
        const Scalar D_f = (d0 * d1) / (beta * d1 + omb * d0);
        const Scalar k0 = k_c[c0];
        const Scalar k1 = k_c[c1];
        const Scalar k_f = (k0 * k1) / (beta * k1 + omb * k0);

        const Vec3T<Scalar> u_bar(beta * u_c[c0] + omb * u_c[c1],
                                  beta * v_c[c0] + omb * v_c[c1],
                                  beta * w_c[c0] + omb * w_c[c1]);
        const Vec3T<Scalar> gp_bar = beta * gp[c0] + omb * gp[c1];
        const Scalar u_n_rc = dot3(u_bar, S_f) -
                              D_f * (E_over_d * (p_c[c1] - p_c[c0]) + dot3(gp_bar, T_f) - dot3(gp_bar, S_f));
        const Scalar mdot = rho * u_n_rc;
        const Scalar abs_mdot = cs_smooth_abs(mdot, cfg.eps_upw);
        const Scalar p_f = beta * p_c[c0] + omb * p_c[c1];
        const Vec3T<Scalar> gu_bar = beta * gu[c0] + omb * gu[c1];
        const Vec3T<Scalar> gv_bar = beta * gv[c0] + omb * gv[c1];
        const Vec3T<Scalar> gw_bar = beta * gw[c0] + omb * gw[c1];
        const Vec3T<Scalar> gT_bar = beta * gT[c0] + omb * gT[c1];

        auto conv_upw = [&](const Scalar& phi0, const Scalar& phi1) {
            return Scalar(0.5) * mdot * (phi0 + phi1) - Scalar(0.5) * abs_mdot * (phi1 - phi0);
        };
        f_u[f] = conv_upw(u_c[c0], u_c[c1]) + p_f * S_f.x -
                 mu * (E_over_d * (u_c[c1] - u_c[c0]) + dot3(gu_bar, T_f));
        f_v[f] = conv_upw(v_c[c0], v_c[c1]) + p_f * S_f.y -
                 mu * (E_over_d * (v_c[c1] - v_c[c0]) + dot3(gv_bar, T_f));
        f_w[f] = conv_upw(w_c[c0], w_c[c1]) + p_f * S_f.z -
                 mu * (E_over_d * (w_c[c1] - w_c[c0]) + dot3(gw_bar, T_f));
        f_p[f] = mdot;
        f_T[f] = cp * conv_upw(T_c[c0], T_c[c1]) -
                 k_f * (E_over_d * (T_c[c1] - T_c[c0]) + dot3(gT_bar, T_f));
    }

    for (int f = nint; f < nf; ++f) {
        const int c0 = mesh.face_owner[f];
        const OptPatchSpec& patch = mesh.patches[mesh.face_patch[f]];
        if (patch.bc_type == BC_EMPTY) continue;
        const Vec3T<Scalar>& S_f = mesh.face_area_vec[f];
        const Vec3T<Scalar>& T_f = mesh.face_T[f];
        const Scalar E_over_d = mesh.face_e_over_d[f];

        if (patch.bc_type == BC_INLET_VELOCITY) {
            const Vec3T<Scalar> uin(Scalar(patch.u_val[0]), Scalar(patch.u_val[1]), Scalar(patch.u_val[2]));
            const Scalar mdot = rho * dot3(uin, S_f);
            const Scalar p_f = p_c[c0];
            f_u[f] = mdot * uin.x + p_f * S_f.x - mu * (E_over_d * (uin.x - u_c[c0]) + dot3(gu[c0], T_f));
            f_v[f] = mdot * uin.y + p_f * S_f.y - mu * (E_over_d * (uin.y - v_c[c0]) + dot3(gv[c0], T_f));
            f_w[f] = mdot * uin.z + p_f * S_f.z - mu * (E_over_d * (uin.z - w_c[c0]) + dot3(gw[c0], T_f));
            f_p[f] = mdot;
            if (patch.t_bc_type == TBC_FIXED_VALUE) {
                const Scalar tin(patch.t_val);
                f_T[f] = cp * mdot * tin - k_c[c0] * (E_over_d * (tin - T_c[c0]) + dot3(gT[c0], T_f));
            } else {
                f_T[f] = cp * mdot * T_c[c0];
            }
        } else if (patch.bc_type == BC_OUTLET_PRESSURE) {
            const Vec3T<Scalar> uc(u_c[c0], v_c[c0], w_c[c0]);
            const Scalar p_out(patch.p_val);
            const Scalar u_n_rc = dot3(uc, S_f) -
                                  d_c[c0] * (E_over_d * (p_out - p_c[c0]) + dot3(gp[c0], T_f) - dot3(gp[c0], S_f));
            const Scalar mdot = rho * u_n_rc;
            f_u[f] = mdot * u_c[c0] + p_out * S_f.x;
            f_v[f] = mdot * v_c[c0] + p_out * S_f.y;
            f_w[f] = mdot * w_c[c0] + p_out * S_f.z;
            f_p[f] = mdot;
            f_T[f] = cp * mdot * T_c[c0];
        } else if (patch.bc_type == BC_SYMMETRY) {
            f_u[f] = p_c[c0] * S_f.x;
            f_v[f] = p_c[c0] * S_f.y;
            f_w[f] = p_c[c0] * S_f.z;
            f_p[f] = Scalar(0);
            f_T[f] = Scalar(0);
        } else {
            f_u[f] = p_c[c0] * S_f.x - mu * (E_over_d * (-u_c[c0]) + dot3(gu[c0], T_f));
            f_v[f] = p_c[c0] * S_f.y - mu * (E_over_d * (-v_c[c0]) + dot3(gv[c0], T_f));
            f_w[f] = p_c[c0] * S_f.z - mu * (E_over_d * (-w_c[c0]) + dot3(gw[c0], T_f));
            f_p[f] = Scalar(0);
            if (patch.t_bc_type == TBC_FIXED_FLUX) {
                f_T[f] = -Scalar(patch.q_val) * mesh.face_area[f];
            } else if (patch.t_bc_type == TBC_FIXED_VALUE) {
                const Scalar tw(patch.t_val);
                f_T[f] = -k_c[c0] * (E_over_d * (tw - T_c[c0]) + dot3(gT[c0], T_f));
            } else {
                f_T[f] = Scalar(0);
            }
        }
    }

    for (int c = 0; c < nc; ++c) {
        Scalar ru{0}, rv{0}, rw{0}, rp{0}, rT{0};
        for (int k = mesh.cell_face_csr.offsets[c]; k < mesh.cell_face_csr.offsets[c + 1]; ++k) {
            const int f = mesh.cell_face_csr.face_idx[k];
            const Scalar sgn(static_cast<double>(mesh.cell_face_csr.sign[k]));
            ru += sgn * f_u[f];
            rv += sgn * f_v[f];
            rw += sgn * f_w[f];
            rp += sgn * f_p[f];
            rT += sgn * f_T[f];
        }
        const Scalar V = mesh.cell_volume[c];
        R[5 * c + 0] = ru + V * alpha_c[c] * u_c[c];
        R[5 * c + 1] = rv + V * alpha_c[c] * v_c[c];
        R[5 * c + 2] = rw + V * alpha_c[c] * w_c[c];
        R[5 * c + 3] = rp;
        R[5 * c + 4] = rT - V * qv_c[c];
    }
}

}  // namespace cfd_solver::opt
