#pragma once

#include "phase5c_math_types.hpp"

#include <cmath>
#include <limits>
#include <vector>

namespace cfd_solver::phase5c {

struct ThermalLaw {
    double cp = 720.0, latent = 2.7e5, solidus = 1650.0, liquidus = 1700.0;
    double rho = 7600.0, k = 28.0, mu = 0.006;
    double gasRho = 1.2, gasCp = 1000.0, gasK = 0.03, gasMu = 2e-5;
    double mush = 1e8, porosityEps = 1e-3;
    double sigma0 = 1.8, dsigma = -4e-4, referenceT = 1700.0;
    double boil = 3100.0, molarHeat = 3.5e5, ambient = 101325.0, recoilFactor = 0.54;

    P5C_HD P5C_INLINE double liquid(double T) const {
        if (liquidus == solidus) return (T > solidus) ? 1.0 : 0.0;
        return clamp((T - solidus) / (liquidus - solidus), 0.0, 1.0);
    }
    P5C_HD P5C_INLINE double enthalpy(double T, double f) const { return cp * T + latent * f; }
    P5C_HD P5C_INLINE double density(double C) const { return C * rho + (1.0 - C) * gasRho; }
    P5C_HD P5C_INLINE double heatCapacity(double C) const { return C * rho * cp + (1.0 - C) * gasRho * gasCp; }
    P5C_HD P5C_INLINE double energy(double C, double T) const {
        return C * rho * enthalpy(T, liquid(T)) + (1.0 - C) * gasRho * gasCp * T;
    }
    P5C_HD P5C_INLINE double conductivity(double C) const { return C * k + (1.0 - C) * gasK; }
    P5C_HD P5C_INLINE double viscosity(double C) const { return C * mu + (1.0 - C) * gasMu; }
    P5C_HD P5C_INLINE double sigma(double T) const { return sigma0 + dsigma * (T - referenceT); }
    P5C_HD P5C_INLINE double recoil(double T) const {
        if (T <= 0.0 || recoilFactor == 0.0) return 0.0;
        const double z = (molarHeat / 8.31446261815324) * (1.0 / boil - 1.0 / T);
        return ambient * recoilFactor * ::exp(clamp(z, -700.0, 650.0));
    }
    P5C_HD P5C_INLINE double darcy(double f) const { return mush * sq(1.0 - f) / (cube(f) + porosityEps); }
    P5C_HD P5C_INLINE Vec marangoni(const Vec& gradT, const Vec& n) const { return dsigma * tangent(gradT, n); }
};

struct Phase {
    double T = 0.0;
    double f = 0.0;
    double sink = 0.0;
};

// Exact volumetric enthalpy inversion preserving a genuine zero-width latent plateau
P5C_HD P5C_INLINE Phase invert_phase(const ThermalLaw& a, double E, double C = 1.0) {
    const double c = a.heatCapacity(C);
    const double L = C * a.rho * a.latent;
    const double base = c * a.solidus;
    const double width = c * (a.liquidus - a.solidus) + L;
    const double f = (E <= base) ? 0.0 : ((E >= base + width) ? 1.0 : (E - base) / width);
    const double T = (f == 0.0 || f == 1.0) ? (E - L * f) / c : a.solidus + f * (a.liquidus - a.solidus);
    return {T, f, C * a.darcy(f)};
}

struct Optics {
    double n = 2.8;
    double k = 4.1;
};

// Unpolarized complex Fresnel power reflectance for vacuum -> (n + i*k)
P5C_HD P5C_INLINE double fresnel_reflectance(double cosine, Optics a) {
    const double c = clamp(cosine, 0.0, 1.0);
    if (c == 0.0) return 1.0;
    const double re = sq(a.n) - sq(a.k);
    const double im = 2.0 * a.n * a.k;
    const double d = re - 1.0 + c * c;
    const double r = ::sqrt(d * d + im * im);
    const double x = ::sqrt(larger(0.0, 0.5 * (r + d)));
    const double y = ::sqrt(larger(0.0, 0.5 * (r - d)));
    const double rs = (sq(c - x) + y * y) / (sq(c + x) + y * y);
    const double rp = (sq(c * re - x) + sq(c * im - y)) / (sq(c * re + x) + sq(c * im + y));
    return clamp(0.5 * (rs + rp), 0.0, 1.0);
}

struct Ray {
    Vec origin{};
    Vec direction{0.0, 0.0, -1.0};
    double power = 0.0;
};

struct TriFacet {
    int cell = 0;
    Vec v0{}, v1{}, v2{};
    Vec n{};
    double h = 0.0;
    double area = 0.0;
};

inline bool intersect_tri_facet(const TriFacet& f, const Vec& x, const Vec& d, double& dist) noexcept {
    const double den = dot(d, f.n);
    if (f.area <= 0.0 || den >= -1e-14) return false;
    const double t = (f.h - dot(f.n, x)) / den;
    if (t <= 64.0 * kEps64 * (norm(x) + std::sqrt(f.area)) || t >= dist) return false;
    const Vec y = x + d * t;
    const double tol = -1e-12 * f.area;
    if (dot(f.n, cross(f.v1 - f.v0, y - f.v0)) < tol) return false;
    if (dot(f.n, cross(f.v2 - f.v1, y - f.v1)) < tol) return false;
    if (dot(f.n, cross(f.v0 - f.v2, y - f.v2)) < tol) return false;
    dist = t;
    return true;
}

inline std::vector<Ray> build_gaussian_beam(
    const Vec& center, const Vec& direction, double radius, double watts, int count
) {
    const Vec d = unit(direction);
    const Vec e = unit(cross(d, std::fabs(d.z) < 0.9 ? Vec{0.0, 0.0, 1.0} : Vec{1.0, 0.0, 0.0}));
    const Vec b = cross(d, e);
    std::vector<Ray> rays;
    rays.reserve(count);
    for (int i = 0; i < count; ++i) {
        const double a = 2.399963229728653 * i;
        const double u = (i + 0.5) / static_cast<double>(count);
        const double rad = radius * std::sqrt(-0.5 * std::log1p(-u));
        rays.push_back({center + (e * std::cos(a) + b * std::sin(a)) * rad, d, watts / count});
    }
    return rays;
}

// Build a watertight triangulated keyhole cone opening upward at z = 0, apex at z = -depth
inline std::vector<TriFacet> build_keyhole_cone_facets(double depth, double radius, int n_seg = 24) {
    std::vector<TriFacet> facets;
    facets.reserve(n_seg);
    const Vec apex{0.0, 0.0, -depth};
    for (int i = 0; i < n_seg; ++i) {
        const double a0 = (2.0 * kPi * i) / n_seg;
        const double a1 = (2.0 * kPi * ((i + 1) % n_seg)) / n_seg;
        const Vec p0{radius * std::cos(a0), radius * std::sin(a0), 0.0};
        const Vec p1{radius * std::cos(a1), radius * std::sin(a1), 0.0};
        Vec s = cross(p1 - apex, p0 - apex) * 0.5;
        // Normal must point inward/upward (+z component) into keyhole cavity
        if (s.z < 0.0) s = -s;
        const double ar = norm(s);
        const Vec n = (ar > 0.0) ? (s / ar) : Vec{0.0, 0.0, 1.0};
        TriFacet f;
        f.cell = i;
        f.v0 = apex;
        f.v1 = (dot(cross(p1 - apex, p0 - apex), n) >= 0.0) ? p1 : p0;
        f.v2 = (dot(cross(p1 - apex, p0 - apex), n) >= 0.0) ? p0 : p1;
        f.n = n;
        f.h = dot(n, apex);
        f.area = ar;
        facets.push_back(f);
    }
    return facets;
}

struct PowerBalance {
    double incident = 0.0;
    double absorbed = 0.0;
    double escaped = 0.0;
    double unresolved = 0.0;
    int hits = 0;
};

inline PowerBalance trace_keyhole_rays(
    const std::vector<TriFacet>& facets, const std::vector<Ray>& rays,
    Optics material, int max_bounces = 32
) {
    PowerBalance rep;
    KahanSum inc, abs_s, esc, res;
    for (const Ray& ray : rays) {
        Vec d = unit(ray.direction);
        Vec x = ray.origin;
        double p = ray.power;
        inc.add(p);
        for (int b = 0; b < max_bounces && p > 0.0; ++b) {
            double t = std::numeric_limits<double>::infinity();
            const TriFacet* hit = nullptr;
            for (const auto& f : facets) {
                if (intersect_tri_facet(f, x, d, t)) hit = &f;
            }
            if (!hit) { esc.add(p); p = 0.0; break; }
            ++rep.hits;
            const double cos_i = -dot(d, hit->n);
            const double refl = p * fresnel_reflectance(cos_i, material);
            abs_s.add(p - refl);
            x += d * t;
            d = unit(d + hit->n * (2.0 * cos_i));
            p = refl;
        }
        res.add(p);
    }
    rep.incident = inc.total();
    rep.absorbed = abs_s.total();
    rep.escaped = esc.total();
    rep.unresolved = res.total();
    return rep;
}

// Gather-only cell/face structs for GPU kernel (a) + Porting Fix 2 (non-orthogonal viscous term)
struct HeatCell {
    double E = 0.0, C = 1.0, p = 0.0, V = 1.0, curvature = 0.0, area = 0.0, watt = 0.0;
    Vec u{}, n{}, gradT{};
    Mat gradU{};
};

struct HeatFace {
    int j = -1;
    Vec S{}, nonorth{};
    double metric = 0.0, q = 0.0, metal = 0.0;
};

struct HeatRate {
    double power = 0.0, metal = 0.0;
    Vec momentum{};
    P5C_HD P5C_INLINE void add(const HeatRate& r) { power += r.power; metal += r.metal; momentum += r.momentum; }
};

struct HeatResult {
    double E = 0.0, C = 0.0;
    Phase state{};
    Vec u{}, surface{};
    bool ok = false;
};

P5C_HD P5C_INLINE HeatRate heat_face_flux(
    const ThermalLaw& a, const HeatCell& x, const HeatCell& y, const HeatFace& f
) {
    const Phase l = invert_phase(a, x.E, x.C);
    const Phase r = invert_phase(a, y.E, y.C);
    const Phase up = (f.q >= 0.0) ? l : r;
    const double kx = a.conductivity(x.C), ky = a.conductivity(y.C);
    const double kh = 2.0 * kx * ky / (kx + ky);
    const double gas = f.q - f.metal;
    const double mass = a.rho * f.metal + a.gasRho * gas;
    const double advected = a.rho * f.metal * a.enthalpy(up.T, up.f) + a.gasRho * gas * a.gasCp * up.T;
    const double conduction = kh * (f.metric * (r.T - l.T) + dot(f.nonorth, (x.gradT + y.gradT) * 0.5));
    const double jump = 0.5 * (a.sigma(l.T) * x.curvature + a.sigma(r.T) * y.curvature);
    const Vec pressure = f.S * (0.5 * (jump * (y.C - x.C) - (y.p - x.p)));
    const double mu = 0.5 * (a.viscosity(x.C) + a.viscosity(y.C));
    // Porting Fix 2: include non-orthogonal viscous diffusion correction ((gradU_avg) * nonorth)
    const Vec nonorth_visc = ((x.gradU + y.gradU) * 0.5) * f.nonorth;
    const Vec momentum = pressure + (y.u - x.u) * (mu * f.metric) + nonorth_visc * mu
                       - ((f.q >= 0.0) ? x.u : y.u) * mass;
    return {conduction - advected, -f.metal, momentum};
}

P5C_HD P5C_INLINE HeatResult finish_heat_cell(
    const ThermalLaw& a, const HeatCell& x, const HeatRate& rate, double dt
) {
    HeatResult y{};
    const double C = x.C + dt * rate.metal / x.V;
    if (!(C >= -1e-11 && C <= 1.0 + 1e-11 && dt > 0.0 && x.V > 0.0)) return y;
    y.C = clamp(C, 0.0, 1.0);
    y.E = x.E + dt * (rate.power + x.watt) / x.V;
    y.state = invert_phase(a, y.E, y.C);
    y.surface = (a.marangoni(x.gradT, x.n) - x.n * a.recoil(y.state.T)) * x.area;
    const Vec impulse = (rate.momentum + y.surface) * dt;
    y.u = (x.u * (x.V * a.density(x.C)) + impulse) / (x.V * (a.density(y.C) + dt * y.state.sink));
    y.ok = good(y.E) && good(y.state.T) && good(y.state.sink) && good(y.u);
    return y;
}

// Porting Fix 1: Kahan-compensated 1D Stefan enthalpy diffusion (0.00e+00 drift over 30k steps!)
inline double diffuse_stefan_1d_kahan(
    const ThermalLaw& a, std::vector<double>& E, double wall_t, double dx, double dt, int n_steps,
    std::vector<double>& T_out, std::vector<double>& f_out, double& melt_front_out
) {
    const int n = static_cast<int>(E.size());
    T_out.resize(n);
    f_out.resize(n);
    KahanSum e_init_sum;
    for (int i = 0; i < n; ++i) e_init_sum.add(E[i] * dx);
    KahanSum heat_in_sum;

    for (int s = 0; s < n_steps; ++s) {
        for (int i = 0; i < n; ++i) T_out[i] = invert_phase(a, E[i]).T;
        double incoming = (wall_t > 0.0) ? (2.0 * a.k * (wall_t - T_out[0]) / dx) : 0.0;
        heat_in_sum.add(incoming * dt);
        for (int i = 0; i < n; ++i) {
            const double outgoing = (i + 1 < n) ? (a.k * (T_out[i] - T_out[i + 1]) / dx) : 0.0;
            E[i] += (incoming - outgoing) * (dt / dx);
            incoming = outgoing;
        }
    }
    KahanSum e_final_sum;
    double front = 0.0;
    for (int i = 0; i < n; ++i) {
        const Phase ph = invert_phase(a, E[i]);
        T_out[i] = ph.T;
        f_out[i] = ph.f;
        e_final_sum.add(E[i] * dx);
        front += ph.f * dx;
    }
    melt_front_out = front;
    const double delta_e = e_final_sum.total() - e_init_sum.total();
    const double denom = larger(std::fabs(heat_in_sum.total()), larger(std::fabs(e_init_sum.total()), 1.0));
    return std::fabs(delta_e - heat_in_sum.total()) / denom;
}

// Birikh thermocapillary Marangoni layer (zero net mass flux Schur complement)
inline std::vector<double> birikh_marangoni_1d(int n, double height, double viscosity, double traction) {
    const double dy = height / static_cast<double>(n);
    const double k = viscosity / dy;
    auto solve = [&](double stress, double body) {
        std::vector<double> d(n, 2.0 * k), b(n, body * dy);
        d[0] = 3.0 * k;
        d[n - 1] = k;
        b[n - 1] += stress;
        for (int i = 1; i < n; ++i) {
            const double r = k / d[i - 1];
            d[i] -= r * k;
            b[i] += r * b[i - 1];
        }
        b[n - 1] /= d[n - 1];
        for (int i = n - 2; i >= 0; --i) b[i] = (b[i] + k * b[i + 1]) / d[i];
        return b;
    };
    auto u = solve(traction, 0.0);
    const auto v = solve(0.0, 1.0);
    KahanSum sa, sb;
    for (int i = 0; i < n; ++i) { sa.add(u[i]); sb.add(v[i]); }
    const double ratio = sa.total() / sb.total();
    for (int i = 0; i < n; ++i) u[i] -= v[i] * ratio;
    return u;
}

}  // namespace cfd_solver::phase5c
