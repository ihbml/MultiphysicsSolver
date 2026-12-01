#pragma once

#include "fvm_mesh_layout.hpp"

#include <cstdint>
#include <string>

namespace cfd_solver {

enum class BackendKind : int32_t {
    CpuOpenMP = 0,
    CudaFp64 = 1,
    CudaMixedFp32Amg = 2,
};

struct CudaDeviceInfo {
    int device_id = -1;
    std::string name;
    int major = 0;
    int minor = 0;
    int sm_count = 0;
    uint64_t total_vram_bytes = 0;
    bool fp64_throttled = false;
    bool has_native_fp64_atomic = false;
};

// Extension seams for future Sprint 2.5C+/3 plugins (ISAI(0), X-MCGS, Harmonic Balance, CDA)
// without refactoring solver drivers or C-ABI boundary structs.
struct PreconditionerHook {
    const char* name = "default";
    void* user_ctx = nullptr;
    int32_t (*apply_fn)(void* ctx, int64_t n_dof, const double* rhs, double* x_out) = nullptr;
};

struct CellSourceHook {
    const char* name = "none";
    void* user_ctx = nullptr;
    int32_t (*accumulate_fn)(
        void* ctx,
        int64_t n_cells,
        const double* u_cell,
        const double* p_cell,
        const double* t_cell,
        double* rhs_u,
        double* diag_u,
        double* rhs_t
    ) = nullptr;
};

const char* cuda_info_json_impl();

int32_t cuda_verify_parity_impl(
    int32_t n_cells,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
);

} // namespace cfd_solver
