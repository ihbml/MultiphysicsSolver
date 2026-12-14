#pragma once

#include "phase5c_math_types.hpp"

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace cfd_solver::phase5c {

// ----------------------------------------------------------------------------
// 1. DEM Particles, 32-Band MDR Cattaneo-Mindlin-Deresiewicz & Morton Hash
// ----------------------------------------------------------------------------
struct Particle {
    Vec x{}, v{}, omega{}, axis{0.0, 0.0, 1.0};
    double radius = 0.01;
    double mass = 1.0;
    double aspect = 1.0;
    P5C_HD P5C_INLINE double volume() const { return (4.0 / 3.0) * kPi * cube(radius); }
};

struct Wrench {
    Vec force{}, torque{};
    P5C_HD P5C_INLINE void add(const Wrench& w) { force += w.force; torque += w.torque; }
};

struct ContactLaw {
    double young = 2e5;
    double shear = 8e4;
    double restitution = 0.8;
    double friction = 0.35;
    double criticalAngle = 0.03;
};

struct ContactHistory {
    static constexpr int kBands = 32;
    Vec spring[kBands]{};
    Vec normal{};
    Vec rolling{};
    double radius = 0.0;
};

P5C_HD P5C_INLINE Vec transport_tangent(const Vec& v, const Vec& old_n, const Vec& n) {
    if (dot(old_n, old_n) < 0.5) return tangent(v, n);
    const double c = dot(old_n, n);
    if (c < -1.0 + 1e-10) return tangent(v, n);
    const Vec a = cross(old_n, n);
    return tangent(v + cross(a, v) + cross(a, cross(a, v)) / (1.0 + c), n);
}

P5C_HD P5C_INLINE Vec mindlin_mdr(
    const ContactHistory& h, ContactHistory& next, const ContactLaw& law,
    const Vec& n, const Vec& du, double R, double overlap, double span
) {
    const double a = ::sqrt(R * overlap);
    double left = 0.0;
    next.radius = a;
    next.normal = n;
    Vec shear{};
    for (int k = 0; k < ContactHistory::kBands && left < a; ++k) {
        const double right = smaller(a, span * cube(static_cast<double>(k + 1) / ContactHistory::kBands));
        const double dx = right - left;
        if (dx <= 0.0) break;
        const double retained = clamp((h.radius - left) / dx, 0.0, 1.0);
        const Vec stretch = transport_tangent(h.spring[k], h.normal, n) * retained + du;
        const double normal = 2.0 * law.young * dx * (overlap - (sq(left) + left * right + sq(right)) / (3.0 * R));
        const double kt = 8.0 * law.shear * dx;
        next.spring[k] = limited(stretch, law.friction * larger(0.0, normal) / kt);
        shear -= next.spring[k] * kt;
        left = right;
    }
    return shear;
}

P5C_HD P5C_INLINE Wrench eval_contact(
    const Particle& a, const Particle& b, int i, int j,
    const ContactLaw& law, double dt, const ContactHistory& h, ContactHistory& next
) {
    next = ContactHistory{};
    const Vec delta = a.x - b.x;
    const double distance = norm(delta);
    const double diameter = a.radius + b.radius;
    const double overlap = diameter - distance;
    if (overlap <= 0.0) return {};
    const Vec n = (distance > 0.0) ? (delta / distance) : Vec{(i < j) ? -1.0 : 1.0, 0.0, 0.0};
    const double R = a.radius * b.radius / diameter;
    const double mass = a.mass * b.mass / (a.mass + b.mass);
    const Vec ra = -n * (distance * a.radius / diameter);
    const Vec rb = n * (distance * b.radius / diameter);
    const Vec rel = (a.v + cross(a.omega, ra)) - (b.v + cross(b.omega, rb));
    const double normal_speed = dot(rel, n);
    const Vec slip = tangent(rel, n);
    const double rad = ::sqrt(R * overlap);
    const double stiffness = 2.0 * law.young * rad;
    const double elastic = (2.0 / 3.0) * stiffness * overlap;
    const double loge = ::log(law.restitution);
    const double beta = -loge / ::sqrt(kPi * kPi + loge * loge);
    const double damping = 2.0 * beta * ::sqrt((5.0 / 6.0) * stiffness * mass);
    const double normal = elastic - damping * normal_speed;
    Vec t = mindlin_mdr(h, next, law, n, slip * dt, R, overlap, ::sqrt(R * diameter));
    const double dash = 2.0 * beta * ::sqrt((5.0 / 6.0) * 8.0 * law.shear * rad * mass);
    t = limited(t - slip * dash, law.friction * elastic);

    const Vec spin = tangent(a.omega - b.omega, n);
    Vec rolling{};
    if (law.criticalAngle > 0.0) {
        const double lever = 2.0 * R * ::tan(law.criticalAngle);
        const double kr = lever * lever * stiffness;
        const double cr = lever * lever * damping;
        const double lim = 0.5 * lever * larger(0.0, normal);
        const Vec theta = transport_tangent(h.rolling, h.normal, n) + spin * dt;
        next.rolling = limited(theta, lim / kr);
        rolling = limited(-next.rolling * kr - spin * cr, lim);
    }
    return {n * normal + t, cross(ra, t) + rolling};
}

struct Bin {
    int x = 0, y = 0, z = 0;
    P5C_HD P5C_INLINE bool operator==(const Bin& b) const { return x == b.x && y == b.y && z == b.z; }
};

P5C_HD P5C_INLINE std::uint64_t dilate21(std::uint32_t a) {
    std::uint64_t x = a & 0x1fffffu;
    x = (x | (x << 32)) & 0x001f00000000ffffULL;
    x = (x | (x << 16)) & 0x001f0000ff0000ffULL;
    x = (x | (x << 8)) & 0x100f00f00f00f00fULL;
    x = (x | (x << 4)) & 0x10c30c30c30c30c3ULL;
    return (x | (x << 2)) & 0x1249249249249249ULL;
}

P5C_HD P5C_INLINE int morton_bucket(Bin k, int mask) {
    std::uint64_t v = dilate21(static_cast<std::uint32_t>(k.x))
                    | (dilate21(static_cast<std::uint32_t>(k.y)) << 1)
                    | (dilate21(static_cast<std::uint32_t>(k.z)) << 2);
    v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
    v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
    return static_cast<int>((v ^ (v >> 31)) & static_cast<std::uint64_t>(mask));
}

struct HashView {
    const int* head = nullptr;
    const int* link = nullptr;
    const Bin* key = nullptr;
    int mask = 0;
};

struct BinCursor {
    int slot = 0, particle = -1;
    Bin wanted{};
    P5C_HD P5C_INLINE int next(HashView grid, int i) {
        const Bin c = grid.key[i];
        for (;;) {
            while (particle >= 0) {
                const int j = particle;
                particle = grid.link[j];
                if (j != i && grid.key[j] == wanted) return j;
            }
            if (slot == 27) return -1;
            wanted = {c.x + slot % 3 - 1, c.y + (slot / 3) % 3 - 1, c.z + slot / 9 - 1};
            particle = grid.head[morton_bucket(wanted, grid.mask)];
            ++slot;
        }
    }
};

struct SpatialHash {
    std::vector<int> head, link;
    std::vector<Bin> key;
    HashView view() const { return {head.data(), link.data(), key.data(), static_cast<int>(head.size()) - 1}; }
    void build(const std::vector<Particle>& p, double width) {
        const int n = static_cast<int>(p.size());
        int slots = 1;
        while (slots < 2 * n) slots *= 2;
        head.assign(slots, -1);
        link.resize(n);
        key.resize(n);
        for (int i = n - 1; i >= 0; --i) {
            const Vec r = p[i].x / width;
            key[i] = {static_cast<int>(std::floor(r.x)), static_cast<int>(std::floor(r.y)), static_cast<int>(std::floor(r.z))};
            const int h = morton_bucket(key[i], slots - 1);
            link[i] = head[h];
            head[h] = i;
        }
    }
};

struct ContactGraph {
    std::vector<int> row{0}, neighbor;
    std::vector<ContactHistory> history;
    SpatialHash bins;
    std::size_t candidates = 0;

    static std::uint64_t edge_id(int i, int j) noexcept {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(i)) << 32) | static_cast<std::uint32_t>(j);
    }

    void rebuild(const std::vector<Particle>& p) {
        const int n = static_cast<int>(p.size());
        double width = 1e-12;
        for (const auto& a : p) width = larger(width, 2.0 * a.radius);
        bins.build(p, width);
        const HashView grid = bins.view();
        std::unordered_map<std::uint64_t, int> prev;
        prev.reserve(history.size());
        for (int i = 0; i + 1 < static_cast<int>(row.size()); ++i)
            for (int e = row[i]; e < row[i + 1]; ++e) prev.emplace(edge_id(i, neighbor[e]), e);

        std::vector<int> off{0}, idx;
        std::vector<ContactHistory> cur;
        cur.reserve(history.size());
        candidates = 0;
        for (int i = 0; i < n; ++i) {
            BinCursor cursor{};
            for (int j = cursor.next(grid, i); j >= 0; j = cursor.next(grid, i)) {
                ++candidates;
                const Vec r = p[i].x - p[j].x;
                if (dot(r, r) >= sq(p[i].radius + p[j].radius)) continue;
                idx.push_back(j);
                const auto it = prev.find(edge_id(i, j));
                if (it == prev.end()) cur.emplace_back();
                else cur.push_back(history[it->second]);
            }
            off.push_back(static_cast<int>(idx.size()));
        }
        row.swap(off);
        neighbor.swap(idx);
        history.swap(cur);
    }
};

// Perrin/Jeffery spheroid & Platelet2026 hydrodynamic loads + Poinsot precession
enum class DragModel : int { Creeping = 0, Gidaspow = 1, Platelet2026 = 2 };

struct GasPhase {
    double rho = 1.2, mu = 1.8e-5;
    DragModel model = DragModel::Gidaspow;
    Vec gravity{0.0, 0.0, -9.81};
};

struct SpheroidResistance { double parallel, perpendicular, spin, tumble; };

inline SpheroidResistance spheroid_resistance(double r, double aspect, double mu) {
    const double a = r / std::cbrt(aspect);
    const double b = a * aspect;
    const double d = b * b - a * a;
    double chi = 0.0, ip = 0.0;
    if (std::fabs(d) < 1e-4 * b * b) {
        double term = 1.0;
        for (int j = 0; j < 6; ++j) {
            chi += 2.0 * term / ((2 * j + 1) * b);
            ip += 2.0 * term / ((2 * j + 3) * cube(b));
            term *= d / (b * b);
        }
    } else {
        const double s = std::sqrt(std::fabs(d));
        chi = (d > 0.0 ? 2.0 * std::asinh(s / a) : 2.0 * std::atan(s / b)) / s;
        ip = (chi - 2.0 / b) / d;
    }
    const double it = 1.0 / (a * a * b) - 0.5 * ip;
    const double k = 16.0 * kPi * mu;
    return {k / (chi + b * b * ip), k / (chi + a * a * it), k / (3.0 * it), k * (a * a + b * b) / (3.0 * (a * a * it + b * b * ip))};
}

inline Wrench eval_hydro_wrench(const Particle& a, const Vec& u, double alpha, const GasPhase& gas) {
    const Vec e = unit(a.axis);
    const Vec slip = u - a.v;
    const double speed = norm(slip);
    const double d = 2.0 * a.radius;
    const double phi = 1.0 - alpha;
    auto K = spheroid_resistance(a.radius, a.aspect, gas.mu);
    const double Re = gas.rho * d * speed / gas.mu;
    double pitch = 0.0, viscous = 1.0;
    if (gas.model == DragModel::Gidaspow) {
        double factor = 1.0;
        if (alpha <= 0.8) {
            factor = a.volume() * (150.0 * gas.mu * phi / (alpha * d * d) + 1.75 * gas.rho * speed / d) / (3.0 * kPi * gas.mu * d);
        } else {
            const double z = alpha * Re;
            factor = ((z < 1000.0) ? (1.0 + 0.15 * std::pow(z, 0.687)) : (0.44 * z / 24.0)) * std::pow(alpha, -2.65);
        }
        K.parallel *= factor;
        K.perpendicular *= factor;
    } else if (gas.model == DragModel::Platelet2026) {
        const double pc = clamp(phi, 0.002, 0.15);
        const double rc = clamp(Re, 0.1, 1.0);
        const double t = std::sqrt(pc), l = pc * std::log(pc);
        K.parallel *= 1.0 + 6.226 * t + 10.65 * l + 31.80 * pc;
        K.perpendicular *= 1.0 + 3.910 * t + 5.324 * l + 19.68 * pc;
        viscous = 1.0 + 5.45 * pc + 19.6 * pc * pc;
        pitch = (1.0 + 2.95 * pc) * 1.049 * (1.0 - 0.157 * rc) * gas.rho * cube(d);
    }
    const Vec f = slip * K.perpendicular + e * ((K.parallel - K.perpendicular) * dot(e, slip));
    const Vec spin = -a.omega;
    const Vec moment = spin * K.tumble + e * ((K.spin - K.tumble) * dot(spin, e));
    return {f, moment * viscous + cross(e, slip) * (pitch * dot(e, slip))};
}

inline void kick_drift_poinsot(Particle& p, const Wrench& w, double dt) noexcept {
    p.v += w.force * (dt / p.mass);
    p.x += p.v * dt;
    const double a = p.radius / std::cbrt(p.aspect), b = a * p.aspect;
    const double iz = 0.4 * p.mass * a * a, ix = 0.2 * p.mass * (a * a + b * b);
    const Vec axis = unit(p.axis);
    const Vec L = p.omega * ix + axis * ((iz - ix) * dot(axis, p.omega)) + w.torque * dt;
    const double lnorm = norm(L);
    if (lnorm > 1e-30) {
        const Vec k = L / lnorm;
        const double t = dt * lnorm / ix;
        p.axis = unit(axis * std::cos(t) + cross(k, axis) * std::sin(t) + k * ((1.0 - std::cos(t)) * dot(k, axis)));
    }
    p.omega = L / ix + p.axis * ((1.0 / iz - 1.0 / ix) * dot(p.axis, L));
}

// ----------------------------------------------------------------------------
// 2. Adaptive Wheeler QMOM, Lognormal EQMOM & Death-Rate-CFL Realizable PBE
// ----------------------------------------------------------------------------
template <int N>
struct Moments {
    double m[2 * N]{};
    P5C_HD P5C_INLINE double& operator[](int k) { return m[k]; }
    P5C_HD P5C_INLINE double operator[](int k) const { return m[k]; }
    P5C_HD P5C_INLINE Moments& operator+=(const Moments& b) {
        for (int k = 0; k < 2 * N; ++k) m[k] += b.m[k];
        return *this;
    }
};

template <int N> P5C_HD P5C_INLINE Moments<N> operator+(Moments<N> a, const Moments<N>& b) { return a += b; }
template <int N> P5C_HD P5C_INLINE Moments<N> operator*(Moments<N> a, double s) {
    for (int k = 0; k < 2 * N; ++k) a[k] *= s;
    return a;
}

template <int N>
struct QuadRule {
    double x[N]{}, w[N]{};
    int count = 0;
    bool ok = false;
};

template <int N, int K>
P5C_HD P5C_INLINE Moments<N> rebuild_moments(const QuadRule<K>& q) {
    Moments<N> m{};
    for (int j = 0; j < q.count; ++j) {
        double v = q.w[j];
        for (int k = 0; k < 2 * N; ++k) { m[k] += v; v *= q.x[j]; }
    }
    return m;
}

template <int N>
P5C_HD P5C_INLINE bool hankel_psd(const double* m, int shift, double tol = 2e-12) {
    double a[N][N]{};
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            const double x = m[2 * i + shift], y = m[2 * j + shift], z = m[i + j + shift];
            if (!(x >= 0.0 && y >= 0.0 && z >= 0.0 && good(x) && good(y) && good(z))) return false;
            if (x == 0.0 || y == 0.0) { if (z != 0.0) return false; }
            else a[i][j] = (z / ::sqrt(x)) / ::sqrt(y);
        }
    }
    const auto eig = symmetricEigen(a);
    return eig.ok && eig.d[0] >= -tol;
}

template <int N>
P5C_HD P5C_INLINE QuadRule<N> wheeler_invert(const Moments<N>& m) {
    QuadRule<N> res{};
    for (int k = 0; k < 2 * N; ++k) if (!(m[k] >= 0.0 && good(m[k]))) return res;
    if (m[0] == 0.0 || m[1] == 0.0) {
        for (int k = 1; k < 2 * N; ++k) if (m[k] != 0.0) return res;
        res.count = (m[0] > 0.0) ? 1 : 0;
        res.w[0] = m[0];
        res.ok = true;
        return res;
    }
    const double u = m[1] / m[0];
    if (!(u > 0.0 && good(u))) return res;
    double s[N][2 * N]{}, a[N]{}, b[N]{}, J[N][N]{};
    for (int k = 0; k < 2 * N; ++k) {
        double v = m[k] / m[0];
        for (int j = 0; j < k; ++j) v /= u;
        if (!good(v)) return res;
        s[0][k] = v;
    }
    int rank = 1;
    J[0][0] = a[0] = s[0][1];
    for (int i = 1; i < N; ++i) {
        for (int k = i; k < 2 * N - i; ++k) {
            s[i][k] = s[i - 1][k + 1] - a[i - 1] * s[i - 1][k];
            if (i > 1) s[i][k] -= b[i - 1] * s[i - 2][k];
        }
        const double piv = s[i][i];
        const double rnd = 128.0 * kEps64 * larger(1.0, ::fabs(s[0][2 * i]));
        if (!good(piv) || piv < -rnd) return res;
        if (piv <= rnd) break;
        b[i] = piv / s[i - 1][i - 1];
        a[i] = s[i][i + 1] / piv - s[i - 1][i] / s[i - 1][i - 1];
        J[i][i] = a[i];
        J[i][i - 1] = J[i - 1][i] = ::sqrt(b[i]);
        ++rank;
    }
    const auto eig = symmetricEigen(J, rank);
    if (!eig.ok) return res;
    KahanSum tot;
    for (int j = 0; j < rank; ++j) {
        if (eig.d[j] < -256.0 * kEps64 * larger(1.0, eig.d[rank - 1])) return QuadRule<N>{};
        res.x[j] = u * larger(0.0, eig.d[j]);
        res.w[j] = sq(eig.v[0][j]);
        if (!(good(res.x[j]) && res.w[j] > 0.0)) return QuadRule<N>{};
        tot.add(res.w[j]);
    }
    res.count = rank;
    for (int j = 0; j < rank; ++j) res.w[j] *= m[0] / tot.total();
    const auto reb = rebuild_moments<N>(res);
    for (int k = 0; k < 2 * N; ++k) {
        if (!good(reb[k]) || ::fabs(reb[k] - m[k]) > 2e-9 * larger(1e-300, m[k])) return QuadRule<N>{};
    }
    res.ok = true;
    return res;
}

template <int N>
P5C_HD P5C_INLINE bool is_realizable(const Moments<N>& m) {
    return hankel_psd<N>(m.m, 0) && hankel_psd<N>(m.m, 1) && wheeler_invert(m).ok;
}

template <int N>
struct EqmomExtended {
    QuadRule<N> centers{};
    double variance = 0.0;
    bool ok = false;
};

P5C_HD P5C_INLINE double ln_factor(int k, double var) { return ::exp(0.5 * k * (k - 1) * var); }

template <int N>
P5C_HD P5C_INLINE EqmomExtended<N> eqmom_invert(const Moments<N>& m, double variance) {
    EqmomExtended<N> e{};
    if (!(variance >= 0.0 && good(variance))) return e;
    Moments<N> raw{};
    for (int k = 0; k < 2 * N; ++k) {
        const double f = ln_factor(k, variance);
        if (!good(f)) return e;
        raw[k] = m[k] / f;
    }
    e.centers = wheeler_invert(raw);
    e.variance = variance;
    e.ok = e.centers.ok;
    return e;
}

template <int N>
P5C_HD P5C_INLINE QuadRule<N * N> eqmom_secondary_rule(const EqmomExtended<N>& e) {
    QuadRule<N * N> r{};
    if (!e.ok) return r;
    Moments<N> unit_m{};
    for (int k = 0; k < 2 * N; ++k) unit_m[k] = ln_factor(k, e.variance);
    const auto ker = wheeler_invert(unit_m);
    if (!ker.ok) return r;
    for (int i = 0; i < e.centers.count; ++i) {
        for (int j = 0; j < ker.count; ++j) {
            const int k = r.count++;
            r.x[k] = e.centers.x[i] * ker.x[j];
            r.w[k] = e.centers.w[i] * ker.w[j];
            if (!good(r.x[k]) || !good(r.w[k])) return QuadRule<N * N>{};
        }
    }
    r.ok = true;
    return r;
}

struct PopulationLaw {
    double coalescence = 0.1;
    double breakup = 0.05;
    double daughterVolume = 0.5;
    double logVariance = 0.0;
    P5C_HD P5C_INLINE double kernel(double x, double y) const { return coalescence * sq(x + y); }
    P5C_HD P5C_INLINE double frequency(double x) const { return breakup * x; }
};

template <int N>
struct PopulationResult {
    QuadRule<N> rule{};
    Moments<N> source{};
    double maxLoss = 0.0;
    bool ok = false;
};

template <int N, int K>
P5C_HD P5C_INLINE void eval_population_rates(
    const QuadRule<K>& q, const PopulationLaw& a, PopulationResult<N>& r
) {
    if (!q.ok || a.coalescence < 0.0 || a.breakup < 0.0 || !(a.daughterVolume > 0.0 && a.daughterVolume < 1.0)) return;
    KahanSum sum[2 * N]{};
    for (int i = 0; i < q.count; ++i) {
        const double x = q.x[i], w = q.w[i], freq = a.frequency(x);
        double loss = freq;
        const double d1 = x * ::cbrt(a.daughterVolume), d2 = x * ::cbrt(1.0 - a.daughterVolume);
        double b1 = 1.0, b2 = 1.0, m = 1.0;
        for (int k = 0; k < 2 * N; ++k) { sum[k].add(w * freq * (b1 + b2 - m)); b1 *= d1; b2 *= d2; m *= x; }
        for (int j = 0; j < q.count; ++j) {
            const double y = q.x[j], rate = q.w[j] * a.kernel(x, y);
            loss += rate;
            if (j < i || rate == 0.0) continue;
            const double merged = ::cbrt(cube(x) + cube(y));
            const double coll = w * rate * ((i == j) ? 0.5 : 1.0);
            double u = 1.0, v = 1.0, z = 1.0;
            for (int k = 0; k < 2 * N; ++k) { sum[k].add(coll * (z - u - v)); u *= x; v *= y; z *= merged; }
        }
        if (!good(loss)) return;
        r.maxLoss = larger(r.maxLoss, loss);
    }
    for (int k = 0; k < 2 * N; ++k) {
        const double val = sum[k].total();
        if (!good(val)) return;
        r.source[k] = val;
    }
    r.ok = true;
}

template <int N>
P5C_HD P5C_INLINE PopulationResult<N> eval_population(const Moments<N>& m, const PopulationLaw& a) {
    PopulationResult<N> r{};
    if (!hankel_psd<N>(m.m, 0) || !hankel_psd<N>(m.m, 1)) return r;
    if (a.logVariance == 0.0) {
        r.rule = wheeler_invert(m);
        eval_population_rates(r.rule, a, r);
    } else {
        const auto e = eqmom_invert(m, a.logVariance);
        r.rule = e.centers;
        eval_population_rates(eqmom_secondary_rule(e), a, r);
    }
    return r;
}

template <int N>
inline Moments<N> react_pbe_realizable(Moments<N> m, const PopulationLaw& law, double dt) {
    if (!(dt >= 0.0 && good(dt) && is_realizable(m))) throw std::invalid_argument("Invalid incoming QMOM moments.");
    double rem = dt;
    for (int step = 0; rem > 0.0; ++step) {
        if (step >= 100000) throw std::runtime_error("QMOM subcycle limit reached.");
        const auto r = eval_population(m, law);
        if (!r.ok) throw std::domain_error("QMOM/EQMOM inversion failed.");
        const double h = (r.maxLoss > 0.0) ? smaller(rem, 0.9 / r.maxLoss) : rem;
        const auto next = m + r.source * h;
        if (!is_realizable(next)) throw std::domain_error("QMOM Hankel realizability lost.");
        m = next;
        rem -= h;
    }
    return m;
}

}  // namespace cfd_solver::phase5c
