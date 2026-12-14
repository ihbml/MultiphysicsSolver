#include "phase5c_cuda_kernels.cuh"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>

namespace cfd_solver::phase5c {
namespace {

template <typename T>
struct DevBuf {
    T* ptr = nullptr;
    ~DevBuf() { if (ptr) cudaFree(ptr); }
    bool alloc(size_t n, const T* src = nullptr) {
        if (n == 0) return true;
        if (cudaMalloc(&ptr, n * sizeof(T)) != cudaSuccess) return false;
        if (src) return cudaMemcpy(ptr, src, n * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
        return cudaMemset(ptr, 0, n * sizeof(T)) == cudaSuccess;
    }
    bool read(T* dst, size_t n) const {
        if (n == 0) return true;
        return cudaMemcpy(dst, ptr, n * sizeof(T), cudaMemcpyDeviceToHost) == cudaSuccess;
    }
};

}  // namespace

int run_phase5c_cuda_parity_gpu(
    int n_items, double max_err_out[4], double cpu_ms_out[4], double gpu_ms_out[4]
) {
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) return 0;
    const int n = std::max(8, n_items);

    // 1. Kernel (a): LPBF gather_heat
    {
        ThermalLaw law;
        std::vector<HeatCell> in(n);
        std::vector<int> row(n + 1, 0);
        std::vector<HeatFace> links;
        for (int i = 0; i < n; ++i) {
            in[i].E = law.energy(1.0, 1600.0 + 150.0 * (static_cast<double>(i) / n));
            in[i].C = 1.0; in[i].V = 1e-12; in[i].u = {0.1, 0.0, 0.0};
            if (i + 1 < n) links.push_back({i + 1, {1e-8, 0, 0}, {1e-10, 0, 0}, 1e-4, 0.0, 0.0});
            row[i + 1] = static_cast<int>(links.size());
        }
        std::vector<HeatResult> c_out(n), g_out(n);
        HeatView hv{n, in.data(), row.data(), links.data(), law, 1e-8, c_out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_heat(hv, i);
        cpu_ms_out[0] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevBuf<HeatCell> d_in; DevBuf<int> d_row; DevBuf<HeatFace> d_links; DevBuf<HeatResult> d_out;
        if (!d_in.alloc(n, in.data()) || !d_row.alloc(n + 1, row.data()) ||
            !d_links.alloc(links.size(), links.data()) || !d_out.alloc(n)) return 0;
        HeatView dv{n, d_in.ptr, d_row.ptr, d_links.ptr, law, 1e-8, d_out.ptr};
        const auto g0 = std::chrono::steady_clock::now();
        phase5c_heat_kernel<<<(n + 127) / 128, 128>>>(dv);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[0] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        d_out.read(g_out.data(), n);
        double err = 0.0;
        for (int i = 0; i < n; ++i) {
            err = std::max(err, std::fabs(c_out[i].E - g_out[i].E) / std::max(std::fabs(c_out[i].E), 1.0));
        }
        max_err_out[0] = err;
    }

    // 2. Kernel (b): High-Wi Log-Conformation gather_log
    {
        PolymerLaw law; law.model = ElasticModel::Giesekus; law.lambda = 2.5; law.eta = 0.5; law.mobility = 0.2;
        std::vector<LogCell> in(n);
        for (int i = 0; i < n; ++i) {
            in[i].G(0, 1) = 10.0;
            in[i].psi(0, 0) = 0.1 * (static_cast<double>(i) / n);
        }
        std::vector<LogState> c_out(n), g_out(n);
        LogView lv{n, in.data(), law, 1e-3, c_out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_log(lv, i);
        cpu_ms_out[1] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevBuf<LogCell> d_in; DevBuf<LogState> d_out;
        if (!d_in.alloc(n, in.data()) || !d_out.alloc(n)) return 0;
        LogView dv{n, d_in.ptr, law, 1e-3, d_out.ptr};
        const auto g0 = std::chrono::steady_clock::now();
        phase5c_log_kernel<<<(n + 63) / 64, 64>>>(dv);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[1] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        d_out.read(g_out.data(), n);
        double err = 0.0;
        for (int i = 0; i < n; ++i) {
            err = std::max(err, std::fabs(c_out[i].energy - g_out[i].energy) / std::max(std::fabs(c_out[i].energy), 1.0));
        }
        max_err_out[1] = err;
    }

    // 3. Kernel (c): DEM Morton Contact gather_contact
    {
        std::vector<Particle> pts(n);
        for (int i = 0; i < n; ++i) {
            pts[i].x = {0.019 * i, 0.0, 0.0};
            pts[i].v = {(i % 2 == 0) ? 0.1 : -0.1, 0.05, 0.0};
            pts[i].radius = 0.01; pts[i].mass = 0.005;
        }
        ContactGraph g; g.rebuild(pts);
        const size_t edges = g.history.size();
        std::vector<Wrench> c_out(n), g_out(n);
        std::vector<ContactHistory> c_next(edges);
        ContactLaw law;
        ContactView cv{n, pts.data(), g.row.data(), g.neighbor.data(), g.history.data(), law, 1e-5, c_out.data(), c_next.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_contact(cv, i);
        cpu_ms_out[2] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevBuf<Particle> d_pts; DevBuf<int> d_row, d_nbr; DevBuf<ContactHistory> d_old, d_next; DevBuf<Wrench> d_out;
        if (!d_pts.alloc(n, pts.data()) || !d_row.alloc(n + 1, g.row.data()) ||
            !d_nbr.alloc(edges, g.neighbor.data()) || !d_old.alloc(edges, g.history.data()) ||
            !d_next.alloc(edges) || !d_out.alloc(n)) return 0;
        ContactView dv{n, d_pts.ptr, d_row.ptr, d_nbr.ptr, d_old.ptr, law, 1e-5, d_out.ptr, d_next.ptr};
        const auto g0 = std::chrono::steady_clock::now();
        phase5c_contact_kernel<<<(n + 63) / 64, 64>>>(dv);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[2] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        d_out.read(g_out.data(), n);
        double err = 0.0;
        for (int i = 0; i < n; ++i) {
            err = std::max(err, norm(c_out[i].force - g_out[i].force) / std::max(norm(c_out[i].force), 1.0));
        }
        max_err_out[2] = err;
    }

    // 4. Kernel (d): QMOM gather_population<3>
    {
        PopulationLaw law;
        std::vector<Moments<3>> in(n);
        for (int i = 0; i < n; ++i) {
            QuadRule<3> q{}; q.count = 2; q.x[0] = 0.5; q.w[0] = 0.6; q.x[1] = 1.8; q.w[1] = 0.4; q.ok = true;
            in[i] = rebuild_moments<3>(q);
        }
        std::vector<PopulationResult<3>> c_out(n), g_out(n);
        PopulationView<3> pv{n, in.data(), law, c_out.data()};
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; i < n; ++i) gather_population<3>(pv, i);
        cpu_ms_out[3] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

        DevBuf<Moments<3>> d_in; DevBuf<PopulationResult<3>> d_out;
        if (!d_in.alloc(n, in.data()) || !d_out.alloc(n)) return 0;
        PopulationView<3> dv{n, d_in.ptr, law, d_out.ptr};
        const auto g0 = std::chrono::steady_clock::now();
        phase5c_population_kernel<3><<<(n + 63) / 64, 64>>>(dv);
        if (cudaDeviceSynchronize() != cudaSuccess) return 0;
        gpu_ms_out[3] = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - g0).count();
        d_out.read(g_out.data(), n);
        double err = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < 6; ++k) {
                err = std::max(err, std::fabs(c_out[i].source[k] - g_out[i].source[k]) / std::max(std::fabs(c_out[i].source[k]), 1.0));
            }
        }
        max_err_out[3] = err;
    }

    return 1;
}

}  // namespace cfd_solver::phase5c
