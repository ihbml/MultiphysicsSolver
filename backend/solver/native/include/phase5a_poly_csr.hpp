#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd_solver::phase5a {

inline constexpr double kPi = 3.141592653589793238462643383279502884;
inline constexpr double kTwoPi = 2.0 * kPi;
inline constexpr double kFourPi = 4.0 * kPi;

inline constexpr int32_t kBcInternal = 0;
inline constexpr int32_t kBcWallInsulating = 1;
inline constexpr int32_t kBcWallConducting = 2;
inline constexpr int32_t kBcSphereOuterDtN = 3;
inline constexpr int32_t kBcZeroGrad = 4;

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    double& operator[](int i) noexcept { return (i == 0) ? x : ((i == 1) ? y : z); }
    double operator[](int i) const noexcept { return (i == 0) ? x : ((i == 1) ? y : z); }

    Vec3 operator+(const Vec3& o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const noexcept { return {-x, -y, -z}; }
    Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
    Vec3 operator/(double s) const noexcept { return {x / s, y / s, z / s}; }
    Vec3& operator+=(const Vec3& o) noexcept { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) noexcept { x -= o.x; y -= o.y; z -= o.z; return *this; }
};

inline Vec3 operator*(double s, const Vec3& v) noexcept { return {s * v.x, s * v.y, s * v.z}; }
inline double dot(const Vec3& a, const Vec3& b) noexcept {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline Vec3 cross(const Vec3& a, const Vec3& b) noexcept {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2(const Vec3& a) noexcept { return dot(a, a); }
inline double norm(const Vec3& a) noexcept { return std::sqrt(norm2(a)); }
inline Vec3 normalize(const Vec3& a) noexcept {
    const double n = norm(a);
    return (n > 1e-30) ? (a / n) : Vec3{0.0, 0.0, 0.0};
}

struct Face {
    int owner = -1;
    int neighbor = -1;
    int32_t bc_tag = kBcInternal;
    Vec3 centroid{};
    Vec3 area_vec{};
    Vec3 normal{};
    double area = 0.0;
    double orth_coeff = 0.0;
    Vec3 t_vec{};
    double owner_weight = 0.5;
    double d_on_norm = 0.0;
};

struct Cell {
    Vec3 centroid{};
    double volume = 0.0;
};

struct CellFaceCSR {
    int n_cells = 0;
    std::vector<int> row_ptr;
    std::vector<int> nbr_cell;
    std::vector<int> face_id;
    std::vector<double> sign;
    std::vector<double> orth_coeff;
    std::vector<double> wls_wx;
    std::vector<double> wls_wy;
    std::vector<double> wls_wz;
    std::vector<double> vol;
};

struct Phase5aMesh {
    std::vector<Cell> cells;
    std::vector<Face> faces;
    CellFaceCSR csr;

    int num_cells() const noexcept { return static_cast<int>(cells.size()); }
    int num_faces() const noexcept { return static_cast<int>(faces.size()); }
};

inline bool solve_3x3_sym(const double g[3][3], const double rhs[3], double x[3]) noexcept {
    double a[3][4] = {
        {g[0][0], g[0][1], g[0][2], rhs[0]},
        {g[1][0], g[1][1], g[1][2], rhs[1]},
        {g[2][0], g[2][1], g[2][2], rhs[2]}
    };
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        double mx = std::fabs(a[col][col]);
        for (int r = col + 1; r < 3; ++r) {
            if (std::fabs(a[r][col]) > mx) { mx = std::fabs(a[r][col]); piv = r; }
        }
        if (mx < 1e-30) return false;
        if (piv != col) {
            for (int j = col; j < 4; ++j) std::swap(a[col][j], a[piv][j]);
        }
        const double inv_p = 1.0 / a[col][col];
        for (int r = col + 1; r < 3; ++r) {
            const double fac = a[r][col] * inv_p;
            for (int j = col; j < 4; ++j) a[r][j] -= fac * a[col][j];
        }
    }
    for (int i = 2; i >= 0; --i) {
        double s = a[i][3];
        for (int j = i + 1; j < 3; ++j) s -= a[i][j] * x[j];
        x[i] = s / a[i][i];
    }
    return true;
}

inline Phase5aMesh build_phase5a_mesh(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* face_bc_tag
) {
    if (n_cells <= 0 || n_faces <= 0) {
        throw std::invalid_argument("Phase5aMesh requires positive cell and face counts.");
    }
    const int nc = static_cast<int>(n_cells);
    const int nf = static_cast<int>(n_faces);

    Phase5aMesh m;
    m.cells.resize(nc);
    m.faces.resize(nf);
    m.csr.n_cells = nc;
    m.csr.vol.resize(nc);

    for (int c = 0; c < nc; ++c) {
        const double v = cell_volumes[c];
        if (!(v > 0.0) || !std::isfinite(v)) {
            throw std::domain_error("Non-positive or non-finite cell volume.");
        }
        m.cells[c].centroid = {cell_centres[3 * c], cell_centres[3 * c + 1], cell_centres[3 * c + 2]};
        m.cells[c].volume = v;
        m.csr.vol[c] = v;
    }

    std::vector<int> deg(nc, 0);
    for (int fi = 0; fi < nf; ++fi) {
        const int o = static_cast<int>(owner[fi]);
        const int n = static_cast<int>(neighbour[fi]);
        if (o < 0 || o >= nc || n >= nc) {
            throw std::invalid_argument("Face owner/neighbour index out of range.");
        }
        Face& f = m.faces[fi];
        f.owner = o;
        f.neighbor = n;
        f.centroid = {face_centres[3 * fi], face_centres[3 * fi + 1], face_centres[3 * fi + 2]};
        f.area_vec = {face_areas[3 * fi], face_areas[3 * fi + 1], face_areas[3 * fi + 2]};
        f.area = norm(f.area_vec);
        f.normal = (f.area > 1e-30) ? (f.area_vec / f.area) : Vec3{0.0, 0.0, 0.0};
        if (n >= 0) {
            f.bc_tag = kBcInternal;
            const Vec3 d = m.cells[n].centroid - m.cells[o].centroid;
            const double dn = std::max(dot(d, f.area_vec), 1e-30);
            f.orth_coeff = norm2(f.area_vec) / dn;
            f.t_vec = f.area_vec - f.orth_coeff * d;
            f.d_on_norm = std::max(norm(d), 1e-30);
            const double d_o = std::fabs(dot(f.centroid - m.cells[o].centroid, f.normal));
            const double d_n = std::fabs(dot(m.cells[n].centroid - f.centroid, f.normal));
            f.owner_weight = (d_o + d_n > 1e-30) ? (d_n / (d_o + d_n)) : 0.5;
            ++deg[o];
            ++deg[n];
        } else {
            f.bc_tag = face_bc_tag ? face_bc_tag[fi] : kBcWallInsulating;
            const Vec3 d = f.centroid - m.cells[o].centroid;
            const double dn = std::max(dot(d, f.area_vec), 1e-30);
            f.orth_coeff = norm2(f.area_vec) / dn;
            f.t_vec = f.area_vec - f.orth_coeff * d;
            f.d_on_norm = std::max(norm(d), 1e-30);
            f.owner_weight = 1.0;
            ++deg[o];
        }
    }

    m.csr.row_ptr.assign(nc + 1, 0);
    for (int c = 0; c < nc; ++c) m.csr.row_ptr[c + 1] = m.csr.row_ptr[c] + deg[c];
    const int nnz = m.csr.row_ptr[nc];
    m.csr.nbr_cell.resize(nnz);
    m.csr.face_id.resize(nnz);
    m.csr.sign.resize(nnz);
    m.csr.orth_coeff.resize(nnz);
    m.csr.wls_wx.assign(nnz, 0.0);
    m.csr.wls_wy.assign(nnz, 0.0);
    m.csr.wls_wz.assign(nnz, 0.0);

    std::vector<int> cur = m.csr.row_ptr;
    for (int fi = 0; fi < nf; ++fi) {
        const Face& f = m.faces[fi];
        const int pos_o = cur[f.owner]++;
        m.csr.nbr_cell[pos_o] = f.neighbor;
        m.csr.face_id[pos_o] = fi;
        m.csr.sign[pos_o] = +1.0;
        m.csr.orth_coeff[pos_o] = f.orth_coeff;
        if (f.neighbor >= 0) {
            const int pos_n = cur[f.neighbor]++;
            m.csr.nbr_cell[pos_n] = f.owner;
            m.csr.face_id[pos_n] = fi;
            m.csr.sign[pos_n] = -1.0;
            m.csr.orth_coeff[pos_n] = f.orth_coeff;
        }
    }

    // Precompute WLS gradient weights L_{c,k} = G_c^{-1} (w_k * dx_k) per cell
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const int beg = m.csr.row_ptr[c];
            const int end = m.csr.row_ptr[c + 1];
            double g[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
            for (int k = beg; k < end; ++k) {
                const int nbr = m.csr.nbr_cell[k];
                const Vec3 xk = (nbr >= 0) ? m.cells[nbr].centroid : m.faces[m.csr.face_id[k]].centroid;
                const Vec3 dx = xk - m.cells[c].centroid;
                const double w = 1.0 / std::max(norm2(dx), 1e-30);
                g[0][0] += w * dx.x * dx.x; g[0][1] += w * dx.x * dx.y; g[0][2] += w * dx.x * dx.z;
                g[1][1] += w * dx.y * dx.y; g[1][2] += w * dx.y * dx.z;
                g[2][2] += w * dx.z * dx.z;
            }
            g[1][0] = g[0][1]; g[2][0] = g[0][2]; g[2][1] = g[1][2];
            const double tr = (g[0][0] + g[1][1] + g[2][2]) / 3.0;
            const double reg = 1e-12 * std::max(tr, 1.0);
            g[0][0] += reg; g[1][1] += reg; g[2][2] += reg;

            double inv_g[3][3];
            for (int e = 0; e < 3; ++e) {
                double rhs[3] = {0.0, 0.0, 0.0};
                rhs[e] = 1.0;
                double col[3] = {0.0, 0.0, 0.0};
                if (!solve_3x3_sym(g, rhs, col)) {
                    col[e] = 1.0 / std::max(g[e][e], 1e-30);
                }
                inv_g[0][e] = col[0]; inv_g[1][e] = col[1]; inv_g[2][e] = col[2];
            }
            for (int k = beg; k < end; ++k) {
                const int nbr = m.csr.nbr_cell[k];
                const Vec3 xk = (nbr >= 0) ? m.cells[nbr].centroid : m.faces[m.csr.face_id[k]].centroid;
                const Vec3 dx = xk - m.cells[c].centroid;
                const double w = 1.0 / std::max(norm2(dx), 1e-30);
                const Vec3 wdx = w * dx;
                m.csr.wls_wx[k] = inv_g[0][0] * wdx.x + inv_g[0][1] * wdx.y + inv_g[0][2] * wdx.z;
                m.csr.wls_wy[k] = inv_g[1][0] * wdx.x + inv_g[1][1] * wdx.y + inv_g[1][2] * wdx.z;
                m.csr.wls_wz[k] = inv_g[2][0] * wdx.x + inv_g[2][1] * wdx.y + inv_g[2][2] * wdx.z;
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("WLS weight precomputation failed.");
    return m;
}

template <typename BcFn>
inline void compute_wls_gradient(
    const Phase5aMesh& m,
    const std::vector<double>& phi,
    std::vector<Vec3>& grad_out,
    BcFn&& bc_val_fn
) {
    const int nc = m.csr.n_cells;
    grad_out.resize(nc);
    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (nc > 512)
    for (int c = 0; c < nc; ++c) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const double pc = phi[c];
            double gx = 0.0, gy = 0.0, gz = 0.0;
            for (int k = m.csr.row_ptr[c]; k < m.csr.row_ptr[c + 1]; ++k) {
                const int nbr = m.csr.nbr_cell[k];
                const int fi = m.csr.face_id[k];
                const double pk = (nbr >= 0) ? phi[nbr] : bc_val_fn(fi, m.faces[fi].bc_tag, pc);
                const double dp = pk - pc;
                gx += m.csr.wls_wx[k] * dp;
                gy += m.csr.wls_wy[k] * dp;
                gz += m.csr.wls_wz[k] * dp;
            }
            grad_out[c] = {gx, gy, gz};
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) throw std::runtime_error("compute_wls_gradient failed.");
}

struct SparseCSR {
    int n = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> val;
    std::vector<int> diag_pos;

    void spmv(const std::vector<double>& x, std::vector<double>& y) const {
        y.resize(n);
        #pragma omp parallel for schedule(static) if (n > 1024)
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) s += val[k] * x[col_idx[k]];
            y[i] = s;
        }
    }
};

struct SparseTripletBuilder {
    int n = 0;
    std::vector<std::vector<std::pair<int, double>>> rows;

    explicit SparseTripletBuilder(int n_in) : n(n_in), rows(n_in) {}
    void add(int r, int c, double v) { rows[r].emplace_back(c, v); }

    SparseCSR build() const {
        SparseCSR a;
        a.n = n;
        a.row_ptr.assign(n + 1, 0);
        a.diag_pos.assign(n, -1);
        for (int i = 0; i < n; ++i) {
            auto r = rows[i];
            std::sort(r.begin(), r.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
            for (std::size_t k = 0; k < r.size(); ++k) {
                if (k == 0 || r[k].first != a.col_idx.back()) {
                    if (r[k].first == i) a.diag_pos[i] = static_cast<int>(a.col_idx.size());
                    a.col_idx.push_back(r[k].first);
                    a.val.push_back(r[k].second);
                } else {
                    a.val.back() += r[k].second;
                }
            }
            a.row_ptr[i + 1] = static_cast<int>(a.col_idx.size());
        }
        return a;
    }
};

struct ILU0 {
    int n = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<int> diag_pos;
    std::vector<double> lu;

    void factor(const SparseCSR& a, double diag_shift = 0.0) {
        n = a.n;
        row_ptr = a.row_ptr;
        col_idx = a.col_idx;
        diag_pos = a.diag_pos;
        lu = a.val;
        if (diag_shift > 0.0) {
            for (int i = 0; i < n; ++i) {
                if (diag_pos[i] >= 0) lu[diag_pos[i]] *= (1.0 + diag_shift);
            }
        }
        std::vector<int> col_map(n, -1);
        for (int i = 0; i < n; ++i) {
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) col_map[col_idx[k]] = k;
            for (int k = row_ptr[i]; k < diag_pos[i]; ++k) {
                const int j = col_idx[k];
                const double dj = lu[diag_pos[j]];
                if (std::fabs(dj) < 1e-30) continue;
                const double lij = lu[k] / dj;
                lu[k] = lij;
                for (int m = diag_pos[j] + 1; m < row_ptr[j + 1]; ++m) {
                    const int pos = col_map[col_idx[m]];
                    if (pos >= 0) lu[pos] -= lij * lu[m];
                }
            }
            for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k) col_map[col_idx[k]] = -1;
            if (diag_pos[i] >= 0 && std::fabs(lu[diag_pos[i]]) < 1e-30) lu[diag_pos[i]] = 1e-30;
        }
    }

    void apply(const std::vector<double>& r, std::vector<double>& z) const {
        z.resize(n);
        for (int i = 0; i < n; ++i) {
            double s = r[i];
            for (int k = row_ptr[i]; k < diag_pos[i]; ++k) s -= lu[k] * z[col_idx[k]];
            z[i] = s;
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = z[i];
            for (int k = diag_pos[i] + 1; k < row_ptr[i + 1]; ++k) s -= lu[k] * z[col_idx[k]];
            z[i] = s / lu[diag_pos[i]];
        }
    }
};

struct SolverStats {
    int iters = 0;
    double rel_res = 0.0;
    bool converged = false;
};

template <typename MatVec, typename Precond>
inline SolverStats solve_pcg_op(
    int n,
    MatVec&& mv,
    Precond&& pc,
    const std::vector<double>& b,
    std::vector<double>& x,
    double tol = 1e-13,
    int max_iters = 2000,
    bool project_zero_mean = false
) {
    if (static_cast<int>(x.size()) != n) x.assign(n, 0.0);
    std::vector<double> r(n), z(n), p(n), ap(n);
    mv(x, ap);
    double bnorm2 = 0.0, rnorm2 = 0.0;
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - ap[i];
        bnorm2 += b[i] * b[i];
        rnorm2 += r[i] * r[i];
    }
    const double bnorm = std::sqrt(std::max(bnorm2, 1e-30));
    SolverStats st;
    st.rel_res = std::sqrt(rnorm2) / bnorm;
    if (st.rel_res <= tol) { st.converged = true; return st; }

    pc(r, z);
    if (project_zero_mean) {
        double m = 0.0;
        for (double v : z) m += v;
        m /= static_cast<double>(n);
        for (double& v : z) v -= m;
    }
    p = z;
    double rz = 0.0;
    for (int i = 0; i < n; ++i) rz += r[i] * z[i];

    for (int it = 1; it <= max_iters; ++it) {
        mv(p, ap);
        double pap = 0.0;
        for (int i = 0; i < n; ++i) pap += p[i] * ap[i];
        if (std::fabs(pap) < 1e-30) break;
        const double alpha = rz / pap;
        rnorm2 = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
            rnorm2 += r[i] * r[i];
        }
        st.iters = it;
        st.rel_res = std::sqrt(rnorm2) / bnorm;
        if (st.rel_res <= tol) { st.converged = true; break; }
        pc(r, z);
        if (project_zero_mean) {
            double m = 0.0;
            for (double v : z) m += v;
            m /= static_cast<double>(n);
            for (double& v : z) v -= m;
        }
        double rz_new = 0.0;
        for (int i = 0; i < n; ++i) rz_new += r[i] * z[i];
        if (std::fabs(rz) < 1e-30) break;
        const double beta = rz_new / rz;
        for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        rz = rz_new;
    }
    if (project_zero_mean) {
        double m = 0.0;
        for (double v : x) m += v;
        m /= static_cast<double>(n);
        for (double& v : x) v -= m;
    }
    return st;
}

inline SolverStats solve_pcg_ilu0(
    const SparseCSR& a,
    const std::vector<double>& b,
    std::vector<double>& x,
    double tol = 1e-13,
    int max_iters = 2000,
    bool project_zero_mean = false
) {
    ILU0 ilu;
    ilu.factor(a, project_zero_mean ? 1e-4 : 0.0);
    auto mv = [&a](const std::vector<double>& v, std::vector<double>& w) { a.spmv(v, w); };
    auto pc = [&ilu](const std::vector<double>& r, std::vector<double>& z) { ilu.apply(r, z); };
    return solve_pcg_op(a.n, mv, pc, b, x, tol, max_iters, project_zero_mean);
}

}  // namespace cfd_solver::phase5a
