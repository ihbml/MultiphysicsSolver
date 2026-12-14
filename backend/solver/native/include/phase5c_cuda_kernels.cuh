#pragma once

#include "phase5c_dem_qmom.hpp"
#include "phase5c_lpbf.hpp"
#include "phase5c_viscoelastic.hpp"

namespace cfd_solver::phase5c {

struct HeatView {
    int count;
    const HeatCell* input;
    const int* row;
    const HeatFace* links;
    ThermalLaw law;
    double dt;
    HeatResult* output;
};

struct LogView {
    int count;
    const LogCell* input;
    PolymerLaw law;
    double dt;
    LogState* output;
};

struct ContactView {
    int count;
    const Particle* particles;
    const int* row;
    const int* neighbor;
    const ContactHistory* previous;
    ContactLaw law;
    double dt;
    Wrench* output;
    ContactHistory* next;
};

template <int N>
struct PopulationView {
    int count;
    const Moments<N>* input;
    PopulationLaw law;
    PopulationResult<N>* output;
};

P5C_HD P5C_INLINE void gather_heat(const HeatView& v, int i) {
    if (i < 0 || i >= v.count) return;
    HeatRate rate{};
    const HeatCell& x = v.input[i];
    for (int e = v.row[i]; e < v.row[i + 1]; ++e) {
        const HeatFace& f = v.links[e];
        rate.add(heat_face_flux(v.law, x, v.input[f.j], f));
    }
    v.output[i] = finish_heat_cell(v.law, x, rate, v.dt);
}

P5C_HD P5C_INLINE void gather_log(const LogView& v, int i) {
    if (i < 0 || i >= v.count) return;
    v.output[i] = advance_log_implicit(v.law, v.input[i], v.dt);
}

P5C_HD P5C_INLINE void gather_contact(const ContactView& v, int i) {
    if (i < 0 || i >= v.count) return;
    Wrench total{};
    for (int e = v.row[i]; e < v.row[i + 1]; ++e) {
        const int j = v.neighbor[e];
        total.add(eval_contact(v.particles[i], v.particles[j], i, j, v.law, v.dt, v.previous[e], v.next[e]));
    }
    v.output[i] = total;
}

template <int N>
P5C_HD P5C_INLINE void gather_population(const PopulationView<N>& v, int i) {
    if (i < 0 || i >= v.count) return;
    v.output[i] = eval_population(v.input[i], v.law);
}

#ifdef __CUDACC__
static __global__ void phase5c_heat_kernel(HeatView v) {
    gather_heat(v, static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x));
}
static __global__ void phase5c_log_kernel(LogView v) {
    gather_log(v, static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x));
}
static __global__ void phase5c_contact_kernel(ContactView v) {
    gather_contact(v, static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x));
}
template <int N>
__global__ void phase5c_population_kernel(PopulationView<N> v) {
    gather_population<N>(v, static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x));
}
#endif

int run_phase5c_cuda_parity_gpu(
    int n_items, double max_err_out[4], double cpu_ms_out[4], double gpu_ms_out[4]
);

}  // namespace cfd_solver::phase5c
