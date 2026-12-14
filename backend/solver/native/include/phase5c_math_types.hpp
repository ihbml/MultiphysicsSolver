#pragma once

#include <math.h>
#include <cstddef>
#include <cstdint>

#ifdef __CUDACC__
  #define P5C_HD __host__ __device__
  #define P5C_GLOBAL __global__
  #define P5C_INLINE __forceinline__
#else
  #define P5C_HD
  #define P5C_GLOBAL
  #define P5C_INLINE inline
#endif

namespace cfd_solver::phase5c {

inline constexpr double kPi = 3.141592653589793238462643383279502884;
inline constexpr double kEps64 = 2.2204460492503130808e-16;

P5C_HD P5C_INLINE bool good(double x) { return ::isfinite(x) != 0; }
P5C_HD P5C_INLINE double sq(double x) { return x * x; }
P5C_HD P5C_INLINE double cube(double x) { return x * x * x; }
P5C_HD P5C_INLINE double smaller(double a, double b) { return (a < b) ? a : b; }
P5C_HD P5C_INLINE double larger(double a, double b) { return (a > b) ? a : b; }
P5C_HD P5C_INLINE double clamp(double x, double lo, double hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

struct KahanSum {
    double value = 0.0;
    double comp = 0.0;
    P5C_HD P5C_INLINE void add(double x) {
        const double t = value + x;
        if (::fabs(value) >= ::fabs(x)) {
            comp += (value - t) + x;
        } else {
            comp += (x - t) + value;
        }
        value = t;
    }
    P5C_HD P5C_INLINE double total() const { return value + comp; }
};

struct Vec {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    P5C_HD P5C_INLINE double& operator[](int i) { return (i == 0) ? x : ((i == 1) ? y : z); }
    P5C_HD P5C_INLINE double operator[](int i) const { return (i == 0) ? x : ((i == 1) ? y : z); }
    P5C_HD P5C_INLINE Vec operator+(const Vec& b) const { return {x + b.x, y + b.y, z + b.z}; }
    P5C_HD P5C_INLINE Vec operator-(const Vec& b) const { return {x - b.x, y - b.y, z - b.z}; }
    P5C_HD P5C_INLINE Vec operator-() const { return {-x, -y, -z}; }
    P5C_HD P5C_INLINE Vec operator*(double s) const { return {x * s, y * s, z * s}; }
    P5C_HD P5C_INLINE Vec operator/(double s) const { return {x / s, y / s, z / s}; }
    P5C_HD P5C_INLINE Vec& operator+=(const Vec& b) { x += b.x; y += b.y; z += b.z; return *this; }
    P5C_HD P5C_INLINE Vec& operator-=(const Vec& b) { x -= b.x; y -= b.y; z -= b.z; return *this; }
};

P5C_HD P5C_INLINE Vec operator*(double s, const Vec& v) { return {s * v.x, s * v.y, s * v.z}; }
P5C_HD P5C_INLINE double dot(const Vec& a, const Vec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
P5C_HD P5C_INLINE Vec cross(const Vec& a, const Vec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
P5C_HD P5C_INLINE double norm(const Vec& a) { return ::sqrt(dot(a, a)); }
P5C_HD P5C_INLINE Vec unit(const Vec& a) {
    const double n = norm(a);
    return (n > 0.0) ? (a / n) : Vec{};
}
P5C_HD P5C_INLINE bool good(const Vec& v) { return good(v.x) && good(v.y) && good(v.z); }
P5C_HD P5C_INLINE Vec tangent(const Vec& v, const Vec& n) { return v - n * dot(v, n); }
P5C_HD P5C_INLINE Vec limited(const Vec& v, double cap) {
    if (cap <= 0.0) return {};
    const double n = norm(v);
    return (n > cap) ? (v * (cap / n)) : v;
}

struct Mat {
    double a[3][3]{};

    P5C_HD P5C_INLINE double& operator()(int r, int c) { return a[r][c]; }
    P5C_HD P5C_INLINE double operator()(int r, int c) const { return a[r][c]; }
    P5C_HD P5C_INLINE Vec col(int c) const { return {a[0][c], a[1][c], a[2][c]}; }
    P5C_HD P5C_INLINE Mat& operator+=(const Mat& b) {
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) a[i][j] += b.a[i][j];
        return *this;
    }
    P5C_HD P5C_INLINE Mat operator+(const Mat& b) const { Mat r = *this; r += b; return r; }
    P5C_HD P5C_INLINE Mat operator-(const Mat& b) const {
        Mat r{};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.a[i][j] = a[i][j] - b.a[i][j];
        return r;
    }
    P5C_HD P5C_INLINE Mat operator*(double s) const {
        Mat r{};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.a[i][j] = a[i][j] * s;
        return r;
    }
    P5C_HD P5C_INLINE Mat operator*(const Mat& b) const {
        Mat r{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                r.a[i][j] = a[i][0] * b.a[0][j] + a[i][1] * b.a[1][j] + a[i][2] * b.a[2][j];
        return r;
    }
    P5C_HD P5C_INLINE Vec operator*(const Vec& v) const {
        return {
            a[0][0] * v.x + a[0][1] * v.y + a[0][2] * v.z,
            a[1][0] * v.x + a[1][1] * v.y + a[1][2] * v.z,
            a[2][0] * v.x + a[2][1] * v.y + a[2][2] * v.z
        };
    }
};

P5C_HD P5C_INLINE Mat operator*(double s, const Mat& m) { return m * s; }
P5C_HD P5C_INLINE Mat trans(const Mat& m) {
    Mat r{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.a[i][j] = m.a[j][i];
    return r;
}
P5C_HD P5C_INLINE Mat sym(const Mat& m) {
    Mat r{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.a[i][j] = 0.5 * (m.a[i][j] + m.a[j][i]);
    return r;
}
P5C_HD P5C_INLINE Mat outer(const Vec& u, const Vec& v) {
    Mat r{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.a[i][j] = u[i] * v[j];
    return r;
}
P5C_HD P5C_INLINE double inner(const Mat& a, const Mat& b) {
    double s = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) s += a.a[i][j] * b.a[i][j];
    return s;
}
P5C_HD P5C_INLINE double norm(const Mat& a) { return ::sqrt(inner(a, a)); }
P5C_HD P5C_INLINE bool good(const Mat& m) {
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) if (!good(m.a[i][j])) return false;
    return true;
}

template <int N>
struct Eigen {
    double d[N]{};
    double v[N][N]{};
    bool ok = false;
};

template <int N>
P5C_HD P5C_INLINE Eigen<N> symmetricEigen(const double (&input)[N][N], int n = N) {
    Eigen<N> r{};
    if (n < 1 || n > N) return r;
    double a[N][N]{};
    for (int i = 0; i < n; ++i) {
        r.v[i][i] = 1.0;
        for (int j = 0; j < n; ++j) {
            if (!good(input[i][j])) return r;
            a[i][j] = input[i][j];
        }
    }
    for (int sweep = 0; sweep < 64; ++sweep) {
        bool changed = false;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double b = a[p][q];
                if (::fabs(b) <= kEps64 * (::fabs(a[p][p]) + ::fabs(a[q][q])) + 1e-300) continue;
                changed = true;
                const double z = (a[q][q] - a[p][p]) / (2.0 * b);
                const double t = ((z < 0.0) ? -1.0 : 1.0) / (::fabs(z) + ::sqrt(1.0 + z * z));
                const double c = 1.0 / ::sqrt(1.0 + t * t);
                const double s = t * c;
                a[p][p] -= t * b;
                a[q][q] += t * b;
                a[p][q] = a[q][p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    if (k != p && k != q) {
                        const double x = a[k][p], y = a[k][q];
                        a[p][k] = a[k][p] = c * x - s * y;
                        a[q][k] = a[k][q] = s * x + c * y;
                    }
                    const double x = r.v[k][p], y = r.v[k][q];
                    r.v[k][p] = c * x - s * y;
                    r.v[k][q] = s * x + c * y;
                }
            }
        }
        if (!changed) { r.ok = true; break; }
    }
    for (int j = 0; j < n; ++j) {
        r.d[j] = a[j][j];
        if (!good(r.d[j])) r.ok = false;
        for (int k = j; k > 0 && r.d[k] < r.d[k - 1]; --k) {
            const double td = r.d[k]; r.d[k] = r.d[k - 1]; r.d[k - 1] = td;
            for (int i = 0; i < n; ++i) {
                const double tv = r.v[i][k]; r.v[i][k] = r.v[i][k - 1]; r.v[i][k - 1] = tv;
            }
        }
    }
    return r;
}

P5C_HD P5C_INLINE Mat basis(const Eigen<3>& e) {
    Mat m{};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m(i, j) = e.v[i][j];
    return m;
}

}  // namespace cfd_solver::phase5c
