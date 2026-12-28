#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

namespace cfd_solver {

template <typename T>
struct AlignedAllocator64 {
    using value_type = T;
    using size_type = size_t;
    using difference_type = ptrdiff_t;

    template <typename U>
    struct rebind {
        using other = AlignedAllocator64<U>;
    };

    AlignedAllocator64() noexcept = default;
    template <typename U>
    AlignedAllocator64(const AlignedAllocator64<U>&) noexcept {}

    [[nodiscard]] T* allocate(size_t n) const {
        if (n == 0) return nullptr;
        if (n > (std::numeric_limits<size_t>::max)() / sizeof(T)) throw std::bad_alloc();
        size_t bytes = n * sizeof(T);
        constexpr size_t kAlign = 64;
        if (bytes % kAlign != 0) bytes += kAlign - (bytes % kAlign);
#if defined(_WIN32)
        void* ptr = _aligned_malloc(bytes, kAlign);
#else
        void* ptr = std::aligned_alloc(kAlign, bytes);
#endif
        if (!ptr) throw std::bad_alloc();
        return static_cast<T*>(ptr);
    }

    void deallocate(T* ptr, size_t) const noexcept {
#if defined(_WIN32)
        _aligned_free(ptr);
#else
        std::free(ptr);
#endif
    }

    template <typename U>
    bool operator==(const AlignedAllocator64<U>&) const noexcept { return true; }
    template <typename U>
    bool operator!=(const AlignedAllocator64<U>&) const noexcept { return false; }
};

using AlignedDoubleVec = std::vector<double, AlignedAllocator64<double>>;

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    Vec3 operator+(const Vec3& b) const noexcept { return {x + b.x, y + b.y, z + b.z}; }
    Vec3 operator-(const Vec3& b) const noexcept { return {x - b.x, y - b.y, z - b.z}; }
    Vec3 operator-() const noexcept { return {-x, -y, -z}; }
    Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
    Vec3 operator/(double s) const noexcept { return {x / s, y / s, z / s}; }
    Vec3& operator+=(const Vec3& b) noexcept {
        x += b.x;
        y += b.y;
        z += b.z;
        return *this;
    }
    Vec3& operator-=(const Vec3& b) noexcept {
        x -= b.x;
        y -= b.y;
        z -= b.z;
        return *this;
    }
};

inline Vec3 operator*(double s, const Vec3& v) noexcept { return {s * v.x, s * v.y, s * v.z}; }
inline double dot(const Vec3& a, const Vec3& b) noexcept {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline double norm2(const Vec3& a) noexcept { return dot(a, a); }
inline double norm(const Vec3& a) noexcept { return std::sqrt(norm2(a)); }

// Deterministic pairwise tree reduction across fixed blocks for thread-count independence.
template <typename Fn>
inline double deterministic_tree_reduce(int64_t n, Fn&& fn) {
    if (n <= 0) return 0.0;
    constexpr int64_t kBlock = 256;
    const int64_t num_blocks = (n + kBlock - 1) / kBlock;
    std::vector<double> partials(static_cast<size_t>(num_blocks), 0.0);

    std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(static) if (num_blocks > 32)
    for (int64_t b = 0; b < num_blocks; ++b) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            const int64_t start = b * kBlock;
            const int64_t end = std::min(n, start + kBlock);
            double acc = 0.0;
            for (int64_t i = start; i < end; ++i) {
                acc += fn(i);
            }
            partials[static_cast<size_t>(b)] = acc;
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
        }
    }
    if (failed.load()) {
        throw std::runtime_error("deterministic_tree_reduce failed in OpenMP region");
    }

    size_t len = partials.size();
    while (len > 1) {
        const size_t next_len = (len + 1) / 2;
        for (size_t i = 0; i < next_len; ++i) {
            const size_t i0 = 2 * i;
            const size_t i1 = i0 + 1;
            partials[i] = (i1 < len) ? (partials[i0] + partials[i1]) : partials[i0];
        }
        len = next_len;
    }
    return partials[0];
}

inline double tree_dot(const std::vector<double>& a, const std::vector<double>& b, int64_t n = -1) {
    const int64_t count = (n >= 0) ? n : static_cast<int64_t>(a.size());
    return deterministic_tree_reduce(count, [&](int64_t i) -> double {
        return a[static_cast<size_t>(i)] * b[static_cast<size_t>(i)];
    });
}

inline double tree_norm(const std::vector<double>& a, int64_t n = -1) {
    const double d = tree_dot(a, a, n);
    if (!std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(std::max(0.0, d));
}

inline double tree_max_abs(const std::vector<double>& a, int64_t n = -1) {
    const int64_t count = (n >= 0) ? n : static_cast<int64_t>(a.size());
    double m = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        m = std::max(m, std::abs(a[static_cast<size_t>(i)]));
    }
    return m;
}

enum class FaceClass : uint8_t {
    fast = 0,
    corrected = 1,
    invalid = 2
};

struct FaceBaseSoA {
    AlignedDoubleVec fx, fy, fz;
    AlignedDoubleVec sx, sy, sz;
    AlignedDoubleVec dx, dy, dz;
    AlignedDoubleVec beta;
    AlignedDoubleVec alpha;
    AlignedDoubleVec area_mag;
    std::vector<int64_t> owner;
    std::vector<int64_t> neighbor;
    std::vector<int64_t> orig_face_id;
    std::vector<int64_t> orig_to_sorted;
    std::vector<int32_t> patch_idx; // -1 for internal faces
};

struct MeshCorrectionSoA {
    // Compact storage covering ONLY Seg 1 (inner_corrected) and Seg 3 (halo_corrected)
    AlignedDoubleVec skew_x, skew_y, skew_z;
    AlignedDoubleVec kx, ky, kz;
    AlignedDoubleVec omega;
};

struct CellFaceCSR {
    std::vector<int64_t> offsets;
    std::vector<int64_t> faces;
    std::vector<int8_t> signs; // +1 for owner, -1 for neighbor

    void row_bounds(int64_t cell, int64_t& begin, int64_t& end) const noexcept {
        begin = offsets[static_cast<size_t>(cell)];
        end = offsets[static_cast<size_t>(cell) + 1];
    }
};

struct FvmMeshLayout {
    int64_t n_cells = 0;
    int64_t n_faces = 0;
    // [0, seg0_end, seg1_end, seg2_end, seg3_end]
    std::array<int64_t, 5> split{0, 0, 0, 0, 0};
    int64_t seg0_regular_end = 0; // Axis-aligned uniform hexcore RegularFace sub-range inside Seg 0
    int64_t seg1_corr_offset = 0;
    int64_t seg3_corr_offset = 0;

    AlignedDoubleVec cx, cy, cz, volume;
    FaceBaseSoA faces;
    MeshCorrectionSoA corr;
    CellFaceCSR cell_faces;

    Vec3 cell(int64_t c) const noexcept {
        const size_t idx = static_cast<size_t>(c);
        return {cx[idx], cy[idx], cz[idx]};
    }
    Vec3 fcenter(int64_t f) const noexcept {
        const size_t idx = static_cast<size_t>(f);
        return {faces.fx[idx], faces.fy[idx], faces.fz[idx]};
    }
    Vec3 farea(int64_t f) const noexcept {
        const size_t idx = static_cast<size_t>(f);
        return {faces.sx[idx], faces.sy[idx], faces.sz[idx]};
    }
    Vec3 fdelta(int64_t f) const noexcept {
        const size_t idx = static_cast<size_t>(f);
        return {faces.dx[idx], faces.dy[idx], faces.dz[idx]};
    }
    bool is_corrected(int64_t f) const noexcept {
        return (f >= split[1] && f < split[2]) || (f >= split[3] && f < split[4]);
    }
    int64_t correction_index(int64_t f) const noexcept {
        if (f < split[2]) {
            return f - seg1_corr_offset;
        }
        return f - seg3_corr_offset;
    }
    int64_t n_seg0() const noexcept { return split[1] - split[0]; }
    int64_t n_seg1() const noexcept { return split[2] - split[1]; }
    int64_t n_seg2() const noexcept { return split[3] - split[2]; }
    int64_t n_seg3() const noexcept { return split[4] - split[3]; }
};

struct RawFaceGeo {
    Vec3 d, skew, k_corr;
    double beta = 1.0;
    double alpha = 0.0;
    double area_mag = 0.0;
    FaceClass kind = FaceClass::invalid;
    bool clamped = false;
};

inline RawFaceGeo evaluate_face_geometry(
    const Vec3& xp,
    const Vec3& xn_or_xf,
    bool has_neighbor,
    const Vec3& xf,
    const Vec3& area,
    double h_ref,
    double skew_tol = 1e-12,
    double non_ortho_tol = 1e-12
) noexcept {
    RawFaceGeo g;
    const Vec3 d = xn_or_xf - xp;
    const double ds = dot(d, area);
    const double d2 = norm2(d);
    const double s2 = norm2(area);
    if (!(d2 > 0.0 && s2 > 0.0 && h_ref > 0.0)) {
        return g;
    }
    const double d_mag = std::sqrt(d2);
    const double s_mag = std::sqrt(s2);
    const double cosine = ds / (d_mag * s_mag);
    if (!std::isfinite(cosine)) {
        return g;
    }
    // Keep strict rejection on genuinely inverted internal faces (e.g., flipped winding).
    if (has_neighbor && cosine <= -0.5) {
        return g;
    }
    // OpenFOAM-equivalent nonOrthDeltaCoeffs stabilization for concave cut-cell sliver faces.
    if (cosine <= 0.05) {
        const double ds_eff = std::max(ds, 0.05 * d_mag * s_mag);
        g.d = d;
        g.area_mag = s_mag;
        g.alpha = s2 / ds_eff;
        g.beta = has_neighbor ? std::clamp(dot(xf - xp, area) / ds_eff, 0.05, 0.95) : 1.0;
        g.skew = {0.0, 0.0, 0.0};
        g.k_corr = {0.0, 0.0, 0.0};
        g.kind = FaceClass::corrected;
        g.clamped = true;
        return g;
    }
    g.d = d;
    g.area_mag = s_mag;
    g.alpha = s2 / ds;
    if (has_neighbor) {
        const double raw_beta = dot(xf - xp, area) / ds;
        if (std::isfinite(raw_beta) && raw_beta >= 0.0 && raw_beta <= 1.0) {
            g.beta = raw_beta;
        } else {
            // OpenFOAM-style positive distance-weighted interpolation for non-convex skewed faces
            // (keeps linear interpolation convex: rho_f, mu_f, d_bar, pmat coefficients strictly > 0).
            const double d_pf = std::abs(dot(xf - xp, area));
            const double d_nf = std::abs(dot(xn_or_xf - xf, area));
            const double sum_d = d_pf + d_nf;
            g.beta = (sum_d > 1e-30) ? std::clamp(d_pf / sum_d, 0.05, 0.95) : 0.5;
        }
        g.skew = xf - (xp + d * g.beta);
    } else {
        g.beta = 1.0;
        g.skew = {0.0, 0.0, 0.0};
    }
    g.k_corr = area - d * g.alpha;
    const double rel_skew = norm(g.skew) / h_ref;
    const double non_ortho = norm(g.k_corr) / g.area_mag;
    g.kind = (rel_skew <= skew_tol && non_ortho <= non_ortho_tol) ? FaceClass::fast : FaceClass::corrected;
    return g;
}

inline FvmMeshLayout build_fvm_mesh_layout(
    int64_t n_cells,
    int64_t n_faces,
    const int64_t* owner,
    const int64_t* neighbour,
    const double* cell_centres,
    const double* cell_volumes,
    const double* face_centres,
    const double* face_areas,
    const int32_t* patch_idx_orig,
    double skew_tol = 1e-12,
    double non_ortho_tol = 1e-12
) {
    if (n_cells <= 0 || n_faces <= 0 || !owner || !neighbour || !cell_centres ||
        !cell_volumes || !face_centres || !face_areas) {
        throw std::invalid_argument("null or non-positive mesh extents");
    }
    if (n_cells > 400000000LL) {
        throw std::invalid_argument("n_cells exceeds 32-bit solver index limit");
    }

    FvmMeshLayout mesh;
    mesh.n_cells = n_cells;
    mesh.n_faces = n_faces;
    mesh.cx.resize(static_cast<size_t>(n_cells));
    mesh.cy.resize(static_cast<size_t>(n_cells));
    mesh.cz.resize(static_cast<size_t>(n_cells));
    mesh.volume.resize(static_cast<size_t>(n_cells));

    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double x = cell_centres[3 * i + 0];
        const double y = cell_centres[3 * i + 1];
        const double z = cell_centres[3 * i + 2];
        const double v = cell_volumes[i];
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || !std::isfinite(v) || !(v > 0.0)) {
            throw std::domain_error("invalid non-finite cell centre or non-positive cell volume");
        }
        mesh.cx[si] = x;
        mesh.cy[si] = y;
        mesh.cz[si] = z;
        mesh.volume[si] = v;
    }

    std::vector<RawFaceGeo> raw_geo(static_cast<size_t>(n_faces));
    std::vector<uint8_t> face_seg(static_cast<size_t>(n_faces), 0);
    std::vector<uint8_t> face_is_regular(static_cast<size_t>(n_faces), 0);
    std::array<int64_t, 4> counts{0, 0, 0, 0};
    int64_t regular_count = 0;

    std::atomic<bool> invalid_face{false};
    std::atomic<int64_t> clamped_count{0};
    #pragma omp parallel for schedule(static) if (n_faces > 4096)
    for (int64_t f = 0; f < n_faces; ++f) {
        if (invalid_face.load(std::memory_order_relaxed)) continue;
        const int64_t p = owner[f];
        const int64_t n = neighbour[f];
        if (p < 0 || p >= n_cells || n < -1 || n >= n_cells || n == p) {
            invalid_face.store(true, std::memory_order_relaxed);
            continue;
        }
        const Vec3 xf{face_centres[3 * f + 0], face_centres[3 * f + 1], face_centres[3 * f + 2]};
        const Vec3 sf{face_areas[3 * f + 0], face_areas[3 * f + 1], face_areas[3 * f + 2]};
        if (!std::isfinite(xf.x) || !std::isfinite(xf.y) || !std::isfinite(xf.z) ||
            !std::isfinite(sf.x) || !std::isfinite(sf.y) || !std::isfinite(sf.z)) {
            invalid_face.store(true, std::memory_order_relaxed);
            continue;
        }
        const Vec3 xp = mesh.cell(p);
        const bool has_n = (n >= 0);
        const Vec3 xn_or_xf = has_n ? mesh.cell(n) : xf;
        double h_ref = std::cbrt(mesh.volume[static_cast<size_t>(p)]);
        if (has_n) {
            h_ref = 0.5 * (h_ref + std::cbrt(mesh.volume[static_cast<size_t>(n)]));
        }
        const RawFaceGeo g = evaluate_face_geometry(xp, xn_or_xf, has_n, xf, sf, h_ref, skew_tol, non_ortho_tol);
        if (g.kind == FaceClass::invalid) {
            invalid_face.store(true, std::memory_order_relaxed);
            continue;
        }
        if (g.clamped) {
            clamped_count.fetch_add(1, std::memory_order_relaxed);
        }
        raw_geo[static_cast<size_t>(f)] = g;
        const uint8_t seg = has_n ? (g.kind == FaceClass::fast ? 0 : 1)
                                  : (g.kind == FaceClass::fast ? 2 : 3);
        face_seg[static_cast<size_t>(f)] = seg;
        if (seg == 0 && std::abs(g.beta - 0.5) <= 1e-12 && g.area_mag > 0.0) {
            const double max_axis = std::max({std::abs(sf.x), std::abs(sf.y), std::abs(sf.z)}) / g.area_mag;
            if (max_axis >= 1.0 - 1e-12) {
                face_is_regular[static_cast<size_t>(f)] = 1;
            }
        }
    }

    if (invalid_face.load() || clamped_count.load() > std::max<int64_t>(8, n_faces / 20)) {
        throw std::domain_error("FaceClass::invalid encountered (non-positive d.S or invalid owner/neighbor)");
    }

    for (int64_t f = 0; f < n_faces; ++f) {
        ++counts[face_seg[static_cast<size_t>(f)]];
        if (face_is_regular[static_cast<size_t>(f)]) ++regular_count;
    }

    mesh.split[0] = 0;
    mesh.split[1] = counts[0];
    mesh.split[2] = mesh.split[1] + counts[1];
    mesh.split[3] = mesh.split[2] + counts[2];
    mesh.split[4] = mesh.split[3] + counts[3];
    mesh.seg0_regular_end = regular_count;

    mesh.seg1_corr_offset = mesh.split[1];
    mesh.seg3_corr_offset = mesh.split[3] - counts[1];

    const size_t nf = static_cast<size_t>(n_faces);
    mesh.faces.fx.resize(nf);
    mesh.faces.fy.resize(nf);
    mesh.faces.fz.resize(nf);
    mesh.faces.sx.resize(nf);
    mesh.faces.sy.resize(nf);
    mesh.faces.sz.resize(nf);
    mesh.faces.dx.resize(nf);
    mesh.faces.dy.resize(nf);
    mesh.faces.dz.resize(nf);
    mesh.faces.beta.resize(nf);
    mesh.faces.alpha.resize(nf);
    mesh.faces.area_mag.resize(nf);
    mesh.faces.owner.resize(nf);
    mesh.faces.neighbor.resize(nf);
    mesh.faces.orig_face_id.resize(nf);
    mesh.faces.orig_to_sorted.resize(nf);
    mesh.faces.patch_idx.resize(nf, -1);

    const size_t n_corr = static_cast<size_t>(counts[1] + counts[3]);
    mesh.corr.skew_x.resize(n_corr);
    mesh.corr.skew_y.resize(n_corr);
    mesh.corr.skew_z.resize(n_corr);
    mesh.corr.kx.resize(n_corr);
    mesh.corr.ky.resize(n_corr);
    mesh.corr.kz.resize(n_corr);
    mesh.corr.omega.resize(n_corr, 1.0);

    int64_t reg_cursor = mesh.split[0];
    int64_t fast_other_cursor = mesh.seg0_regular_end;
    std::array<int64_t, 4> write_cursor{mesh.split[0], mesh.split[1], mesh.split[2], mesh.split[3]};
    for (int64_t f_orig = 0; f_orig < n_faces; ++f_orig) {
        const uint8_t seg = face_seg[static_cast<size_t>(f_orig)];
        const int64_t f_new = (seg == 0)
            ? (face_is_regular[static_cast<size_t>(f_orig)] ? reg_cursor++ : fast_other_cursor++)
            : write_cursor[seg]++;
        const size_t dst = static_cast<size_t>(f_new);
        const RawFaceGeo& g = raw_geo[static_cast<size_t>(f_orig)];

        mesh.faces.fx[dst] = face_centres[3 * f_orig + 0];
        mesh.faces.fy[dst] = face_centres[3 * f_orig + 1];
        mesh.faces.fz[dst] = face_centres[3 * f_orig + 2];
        mesh.faces.sx[dst] = face_areas[3 * f_orig + 0];
        mesh.faces.sy[dst] = face_areas[3 * f_orig + 1];
        mesh.faces.sz[dst] = face_areas[3 * f_orig + 2];
        mesh.faces.dx[dst] = g.d.x;
        mesh.faces.dy[dst] = g.d.y;
        mesh.faces.dz[dst] = g.d.z;
        mesh.faces.beta[dst] = g.beta;
        mesh.faces.alpha[dst] = g.alpha;
        mesh.faces.area_mag[dst] = g.area_mag;
        mesh.faces.owner[dst] = owner[f_orig];
        mesh.faces.neighbor[dst] = neighbour[f_orig];
        mesh.faces.orig_face_id[dst] = f_orig;
        mesh.faces.orig_to_sorted[static_cast<size_t>(f_orig)] = f_new;
        mesh.faces.patch_idx[dst] = patch_idx_orig ? patch_idx_orig[f_orig] : -1;

        if (seg == 1 || seg == 3) {
            const size_t c_idx = static_cast<size_t>(mesh.correction_index(f_new));
            mesh.corr.skew_x[c_idx] = g.skew.x;
            mesh.corr.skew_y[c_idx] = g.skew.y;
            mesh.corr.skew_z[c_idx] = g.skew.z;
            mesh.corr.kx[c_idx] = g.k_corr.x;
            mesh.corr.ky[c_idx] = g.k_corr.y;
            mesh.corr.kz[c_idx] = g.k_corr.z;
            mesh.corr.omega[c_idx] = 1.0;
        }
    }

    // Build atomic-free CellFaceCSR in deterministic face order
    std::vector<int64_t> degree(static_cast<size_t>(n_cells), 0);
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        ++degree[static_cast<size_t>(mesh.faces.owner[sf])];
        const int64_t nb = mesh.faces.neighbor[sf];
        if (nb >= 0) {
            ++degree[static_cast<size_t>(nb)];
        }
    }
    mesh.cell_faces.offsets.resize(static_cast<size_t>(n_cells) + 1, 0);
    for (int64_t c = 0; c < n_cells; ++c) {
        mesh.cell_faces.offsets[static_cast<size_t>(c) + 1] =
            mesh.cell_faces.offsets[static_cast<size_t>(c)] + degree[static_cast<size_t>(c)];
    }
    const int64_t nnz_inc = mesh.cell_faces.offsets[static_cast<size_t>(n_cells)];
    mesh.cell_faces.faces.resize(static_cast<size_t>(nnz_inc));
    mesh.cell_faces.signs.resize(static_cast<size_t>(nnz_inc));

    std::vector<int64_t> cell_cursor = mesh.cell_faces.offsets;
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int64_t p = mesh.faces.owner[sf];
        const int64_t n = mesh.faces.neighbor[sf];
        const int64_t pos_p = cell_cursor[static_cast<size_t>(p)]++;
        mesh.cell_faces.faces[static_cast<size_t>(pos_p)] = f;
        mesh.cell_faces.signs[static_cast<size_t>(pos_p)] = 1;
        if (n >= 0) {
            const int64_t pos_n = cell_cursor[static_cast<size_t>(n)]++;
            mesh.cell_faces.faces[static_cast<size_t>(pos_n)] = f;
            mesh.cell_faces.signs[static_cast<size_t>(pos_n)] = -1;
        }
    }

    return mesh;
}

} // namespace cfd_solver
