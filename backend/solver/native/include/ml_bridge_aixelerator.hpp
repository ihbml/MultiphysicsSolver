#pragma once

#include "fvm_mesh_layout.hpp"
#include "mpi_comm_backend.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#if defined(CFD_HAS_ORT_HEADER)
#include "onnxruntime_c_api.h"
#endif

namespace cfd_solver::ml_bridge {

using AlignedFloatVec = std::vector<float, AlignedAllocator64<float>>;

struct MlRuntimeProbe {
    bool has_ort_header = false;
    bool ort_dll_loaded = false;
    int32_t ort_api_version = 0;
    bool cuda_ep_available = false;
};

struct MlInferTelemetry {
    double infer_ms = 0.0;
    double total_ms = 0.0;
    bool zero_copy_in = false;
    bool zero_copy_out = false;
    int64_t input_bytes = 0;
    int64_t output_bytes = 0;
    bool cuda_ep_active = false;
    int64_t n_rows = 0;
};

struct SpmdMlTelemetry {
    double max_abs_diff_vs_1rank = 0.0;
    double comm_ms = 0.0;
    double infer_ms = 0.0;
    double total_ms = 0.0;
    int64_t fp32_traffic_bytes = 0;
    int64_t fp64_baseline_bytes = 0;
    double bandwidth_saving_ratio = 0.0;
    int32_t workgroups = 0;
    bool zero_copy_verified = false;
    int64_t n_cells_total = 0;
    int32_t n_ranks = 0;
    int32_t ort_api_version = 0;
};

struct PoissonPrecondTelemetry {
    double final_rel_res = 0.0;
    int32_t iters_ai_precond = 0;
    int32_t iters_jacobi_only = 0;
    double ort_infer_total_ms = 0.0;
    double total_solve_ms = 0.0;
    double max_sol_err_vs_ref = 0.0;
    int32_t zero_copy_calls = 0;
    int32_t n_cells = 0;
};

inline double elapsed_ms_since(const std::chrono::steady_clock::time_point& t0) noexcept {
    return std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
}

#if defined(_WIN32)
inline std::wstring utf8_to_wide(const std::string& s) {
    if (s.empty()) return {};
    const int n = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, nullptr, 0);
    if (n <= 0) return {};
    std::wstring out(static_cast<size_t>(n - 1), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, out.data(), n);
    return out;
}
#endif

inline std::vector<std::string> build_ort_search_candidates(const char* explicit_path) {
    std::vector<std::string> candidates;
    if (explicit_path && explicit_path[0] != '\0') {
        candidates.emplace_back(explicit_path);
    }
    if (const char* env_p = std::getenv("ORT_LIB_PATH"); env_p && env_p[0] != '\0') {
        candidates.emplace_back(env_p);
    }
    if (const char* env_root = std::getenv("ONNXRUNTIME_ROOT"); env_root && env_root[0] != '\0') {
        std::filesystem::path root(env_root);
#if defined(_WIN32)
        candidates.push_back((root / "lib" / "onnxruntime.dll").string());
#else
        candidates.push_back((root / "lib" / "libonnxruntime.so").string());
#endif
    }

#if defined(_WIN32)
    // Locate <repo>/.cache/onnxruntime/lib/onnxruntime.dll relative to this DLL
    HMODULE self_mod = nullptr;
    if (GetModuleHandleExA(
            GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
            reinterpret_cast<LPCSTR>(&build_ort_search_candidates),
            &self_mod)) {
        char buf[MAX_PATH] = {};
        const DWORD len = GetModuleFileNameA(self_mod, buf, MAX_PATH);
        if (len > 0 && len < MAX_PATH) {
            std::filesystem::path dll_dir = std::filesystem::path(buf).parent_path();
            // backend/solver/cfd_solver_native.dll -> repo root is ../../
            std::filesystem::path repo_root = dll_dir.parent_path().parent_path();
            candidates.push_back(
                (repo_root / ".cache" / "onnxruntime" / "lib" / "onnxruntime.dll").string());
            candidates.push_back(
                (repo_root / ".venv" / "Lib" / "site-packages" / "onnxruntime" / "capi" /
                 "onnxruntime.dll").string());
        }
    }
    candidates.emplace_back(".cache/onnxruntime/lib/onnxruntime.dll");
    candidates.emplace_back("onnxruntime.dll");
#else
    candidates.emplace_back(".cache/onnxruntime/lib/libonnxruntime.so");
    candidates.emplace_back("libonnxruntime.so");
#endif
    return candidates;
}

#if defined(CFD_HAS_ORT_HEADER)

class OrtDynamicRuntime {
public:
    static OrtDynamicRuntime& instance() {
        static OrtDynamicRuntime inst;
        return inst;
    }

    bool ensure_loaded(const char* explicit_path = nullptr) {
        std::lock_guard<std::mutex> lock(mu_);
        if (api_ != nullptr) return true;

        const auto candidates = build_ort_search_candidates(explicit_path);
        for (const auto& cand : candidates) {
            if (try_load_library(cand)) {
                return true;
            }
        }
        return false;
    }

    const OrtApi* api() const noexcept { return api_; }
    OrtEnv* env() const noexcept { return env_; }
    int32_t api_version() const noexcept { return api_version_; }
    bool cuda_ep_available() const noexcept { return cuda_ep_available_; }

    void check_status(OrtStatus* st, const char* context) const {
        if (!st) return;
        std::string msg = api_ ? api_->GetErrorMessage(st) : "unknown ORT error";
        if (api_) api_->ReleaseStatus(st);
        throw std::runtime_error(std::string("ONNX Runtime error in ") + context + ": " + msg);
    }

private:
    OrtDynamicRuntime() = default;
    ~OrtDynamicRuntime() {
        if (api_ && env_) {
            api_->ReleaseEnv(env_);
            env_ = nullptr;
        }
        // Intentionally keep shared library mapped until process exit to avoid
        // MSVC static-destructor ordering issues with ORT thread pools.
    }

    bool try_load_library(const std::string& path) {
#if defined(_WIN32)
        HMODULE mod = LoadLibraryA(path.c_str());
        if (!mod) return false;
        using GetBaseFn = const OrtApiBase* (ORT_API_CALL*)();
        auto fn = reinterpret_cast<GetBaseFn>(GetProcAddress(mod, "OrtGetApiBase"));
        if (!fn) {
            FreeLibrary(mod);
            return false;
        }
#else
        void* mod = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!mod) return false;
        using GetBaseFn = const OrtApiBase* (*)();
        auto fn = reinterpret_cast<GetBaseFn>(dlsym(mod, "OrtGetApiBase"));
        if (!fn) {
            dlclose(mod);
            return false;
        }
#endif
        const OrtApiBase* base = fn();
        if (!base) return false;

        // Request exact compile-time ORT_API_VERSION so struct layout matches header 1:1.
        const OrtApi* loaded_api = base->GetApi(ORT_API_VERSION);
        if (!loaded_api) return false;

        OrtEnv* created_env = nullptr;
        OrtStatus* st = loaded_api->CreateEnv(ORT_LOGGING_LEVEL_WARNING, "CFDSolverAIx", &created_env);
        if (st) {
            loaded_api->ReleaseStatus(st);
            return false;
        }

        // Probe whether CUDA EP provider factory is present in this ORT build.
        bool has_cuda_ep = false;
        char** providers = nullptr;
        int num_providers = 0;
        if (OrtStatus* pst = loaded_api->GetAvailableProviders(&providers, &num_providers); !pst) {
            for (int i = 0; i < num_providers; ++i) {
                if (providers[i] && std::strcmp(providers[i], "CUDAExecutionProvider") == 0) {
                    has_cuda_ep = true;
                }
            }
            loaded_api->ReleaseAvailableProviders(providers, num_providers);
        } else {
            loaded_api->ReleaseStatus(pst);
        }

        lib_handle_ = mod;
        api_ = loaded_api;
        env_ = created_env;
        api_version_ = ORT_API_VERSION;
        cuda_ep_available_ = has_cuda_ep;
        return true;
    }

    std::mutex mu_;
#if defined(_WIN32)
    HMODULE lib_handle_ = nullptr;
#else
    void* lib_handle_ = nullptr;
#endif
    const OrtApi* api_ = nullptr;
    OrtEnv* env_ = nullptr;
    int32_t api_version_ = 0;
    bool cuda_ep_available_ = false;
};

class OrtZeroCopySession {
public:
    OrtZeroCopySession(
        const std::string& model_path,
        const char* ort_lib_path,
        int32_t intra_threads,
        bool request_cuda) {
        auto& rt = OrtDynamicRuntime::instance();
        if (!rt.ensure_loaded(ort_lib_path)) {
            throw std::runtime_error("Failed to load onnxruntime shared library");
        }
        api_ = rt.api();

        OrtSessionOptions* opts = nullptr;
        rt.check_status(api_->CreateSessionOptions(&opts), "CreateSessionOptions");
        std::unique_ptr<OrtSessionOptions, void (*)(OrtSessionOptions*)> opts_guard(
            opts, [](OrtSessionOptions* p) {
                if (p) OrtDynamicRuntime::instance().api()->ReleaseSessionOptions(p);
            });

        const int32_t threads = (intra_threads > 0) ? intra_threads : 1;
        rt.check_status(api_->SetIntraOpNumThreads(opts, threads), "SetIntraOpNumThreads");
        rt.check_status(
            api_->SetSessionGraphOptimizationLevel(opts, ORT_ENABLE_ALL),
            "SetSessionGraphOptimizationLevel");

        if (request_cuda && rt.cuda_ep_available()) {
            OrtCUDAProviderOptions cuda_opts{};
            cuda_opts.device_id = 0;
            OrtStatus* cst = api_->SessionOptionsAppendExecutionProvider_CUDA(opts, &cuda_opts);
            if (cst) {
                api_->ReleaseStatus(cst);
                cuda_ep_active_ = false;
            } else {
                cuda_ep_active_ = true;
            }
        }

#if defined(_WIN32)
        const std::wstring wpath = utf8_to_wide(model_path);
        rt.check_status(
            api_->CreateSession(rt.env(), wpath.c_str(), opts, &session_),
            "CreateSession");
#else
        rt.check_status(
            api_->CreateSession(rt.env(), model_path.c_str(), opts, &session_),
            "CreateSession");
#endif

        rt.check_status(
            api_->CreateCpuMemoryInfo(OrtArenaAllocator, OrtMemTypeDefault, &cpu_mem_info_),
            "CreateCpuMemoryInfo");

        OrtAllocator* allocator = nullptr;
        rt.check_status(api_->GetAllocatorWithDefaultOptions(&allocator), "GetAllocator");

        size_t n_in = 0;
        size_t n_out = 0;
        rt.check_status(api_->SessionGetInputCount(session_, &n_in), "SessionGetInputCount");
        rt.check_status(api_->SessionGetOutputCount(session_, &n_out), "SessionGetOutputCount");
        if (n_in < 1 || n_out < 1) {
            throw std::runtime_error("ONNX model must have at least 1 input and 1 output");
        }

        char* in_name_raw = nullptr;
        char* out_name_raw = nullptr;
        rt.check_status(
            api_->SessionGetInputName(session_, 0, allocator, &in_name_raw),
            "SessionGetInputName");
        input_name_ = in_name_raw ? in_name_raw : "";
        if (in_name_raw) allocator->Free(allocator, in_name_raw);

        rt.check_status(
            api_->SessionGetOutputName(session_, 0, allocator, &out_name_raw),
            "SessionGetOutputName");
        output_name_ = out_name_raw ? out_name_raw : "";
        if (out_name_raw) allocator->Free(allocator, out_name_raw);
    }

    ~OrtZeroCopySession() {
        if (api_) {
            if (cpu_mem_info_) api_->ReleaseMemoryInfo(cpu_mem_info_);
            if (session_) api_->ReleaseSession(session_);
        }
    }

    OrtZeroCopySession(const OrtZeroCopySession&) = delete;
    OrtZeroCopySession& operator=(const OrtZeroCopySession&) = delete;

    MlInferTelemetry run_f32_zero_copy(
        const float* input_ptr,
        int64_t n_rows,
        int64_t n_in_cols,
        float* output_ptr,
        int64_t n_out_cols) {
        if (!input_ptr || !output_ptr || n_rows <= 0 || n_in_cols <= 0 || n_out_cols <= 0) {
            throw std::invalid_argument("Invalid tensor dimensions or null buffer");
        }
        const auto t_total0 = std::chrono::steady_clock::now();
        auto& rt = OrtDynamicRuntime::instance();

        const std::array<int64_t, 2> in_shape{n_rows, n_in_cols};
        const std::array<int64_t, 2> out_shape{n_rows, n_out_cols};
        const size_t in_bytes = static_cast<size_t>(n_rows * n_in_cols) * sizeof(float);
        const size_t out_bytes = static_cast<size_t>(n_rows * n_out_cols) * sizeof(float);

        OrtValue* in_tensor = nullptr;
        OrtValue* out_tensor = nullptr;
        rt.check_status(
            api_->CreateTensorWithDataAsOrtValue(
                cpu_mem_info_,
                const_cast<float*>(input_ptr),
                in_bytes,
                in_shape.data(),
                in_shape.size(),
                ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
                &in_tensor),
            "CreateTensorWithDataAsOrtValue(input)");

        std::unique_ptr<OrtValue, void (*)(OrtValue*)> in_guard(
            in_tensor, [](OrtValue* v) {
                if (v) OrtDynamicRuntime::instance().api()->ReleaseValue(v);
            });

        rt.check_status(
            api_->CreateTensorWithDataAsOrtValue(
                cpu_mem_info_,
                output_ptr,
                out_bytes,
                out_shape.data(),
                out_shape.size(),
                ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
                &out_tensor),
            "CreateTensorWithDataAsOrtValue(output)");

        std::unique_ptr<OrtValue, void (*)(OrtValue*)> out_guard(
            out_tensor, [](OrtValue* v) {
                if (v) OrtDynamicRuntime::instance().api()->ReleaseValue(v);
            });

        const char* in_names[1] = {input_name_.c_str()};
        const char* out_names[1] = {output_name_.c_str()};
        const OrtValue* in_vals[1] = {in_tensor};
        OrtValue* out_vals[1] = {out_tensor};

        const auto t_inf0 = std::chrono::steady_clock::now();
        rt.check_status(
            api_->Run(session_, nullptr, in_names, in_vals, 1, out_names, 1, out_vals),
            "OrtApi::Run");
        const double infer_ms = elapsed_ms_since(t_inf0);

        // Verify ORT wrote directly into our pre-allocated output_ptr (true zero-copy).
        float* actual_out_ptr = nullptr;
        rt.check_status(
            api_->GetTensorMutableData(out_vals[0], reinterpret_cast<void**>(&actual_out_ptr)),
            "GetTensorMutableData");
        const bool zc_out = (actual_out_ptr == output_ptr);

        MlInferTelemetry tel;
        tel.infer_ms = infer_ms;
        tel.total_ms = elapsed_ms_since(t_total0);
        tel.zero_copy_in = true;
        tel.zero_copy_out = zc_out;
        tel.input_bytes = static_cast<int64_t>(in_bytes);
        tel.output_bytes = static_cast<int64_t>(out_bytes);
        tel.cuda_ep_active = cuda_ep_active_;
        tel.n_rows = n_rows;
        return tel;
    }

    MlInferTelemetry run_f64_bridged(
        const double* input_ptr,
        int64_t n_rows,
        int64_t n_in_cols,
        double* output_ptr,
        int64_t n_out_cols) {
        if (!input_ptr || !output_ptr || n_rows <= 0 || n_in_cols <= 0 || n_out_cols <= 0) {
            throw std::invalid_argument("Invalid FP64 tensor dimensions or null buffer");
        }
        const auto t0 = std::chrono::steady_clock::now();
        const int64_t n_in_total = n_rows * n_in_cols;
        const int64_t n_out_total = n_rows * n_out_cols;

        if (static_cast<int64_t>(in_f32_ws_.size()) < n_in_total) {
            in_f32_ws_.resize(static_cast<size_t>(n_in_total));
        }
        if (static_cast<int64_t>(out_f32_ws_.size()) < n_out_total) {
            out_f32_ws_.resize(static_cast<size_t>(n_out_total));
        }

        std::atomic<bool> omp_failed{false};
        #pragma omp parallel for schedule(static) if (n_in_total > 4096)
        for (int64_t i = 0; i < n_in_total; ++i) {
            if (omp_failed.load(std::memory_order_relaxed)) continue;
            try {
                in_f32_ws_[static_cast<size_t>(i)] = static_cast<float>(input_ptr[i]);
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load()) {
            throw std::runtime_error("FP64->FP32 conversion failed in OpenMP region");
        }

        MlInferTelemetry tel = run_f32_zero_copy(
            in_f32_ws_.data(), n_rows, n_in_cols, out_f32_ws_.data(), n_out_cols);

        #pragma omp parallel for schedule(static) if (n_out_total > 4096)
        for (int64_t i = 0; i < n_out_total; ++i) {
            if (omp_failed.load(std::memory_order_relaxed)) continue;
            try {
                output_ptr[i] = static_cast<double>(out_f32_ws_[static_cast<size_t>(i)]);
            } catch (...) {
                omp_failed.store(true, std::memory_order_relaxed);
            }
        }
        if (omp_failed.load()) {
            throw std::runtime_error("FP32->FP64 conversion failed in OpenMP region");
        }
        tel.total_ms = elapsed_ms_since(t0);
        return tel;
    }

    bool cuda_ep_active() const noexcept { return cuda_ep_active_; }

private:
    const OrtApi* api_ = nullptr;
    OrtSession* session_ = nullptr;
    OrtMemoryInfo* cpu_mem_info_ = nullptr;
    std::string input_name_;
    std::string output_name_;
    bool cuda_ep_active_ = false;
    AlignedFloatVec in_f32_ws_;
    AlignedFloatVec out_f32_ws_;
};

inline MlRuntimeProbe probe_runtime(const char* ort_lib_path) {
    MlRuntimeProbe p;
    p.has_ort_header = true;
    auto& rt = OrtDynamicRuntime::instance();
    p.ort_dll_loaded = rt.ensure_loaded(ort_lib_path);
    p.ort_api_version = rt.api_version();
    p.cuda_ep_available = rt.cuda_ep_available();
    return p;
}

/* SPMD AIxeleratorService verification:
 * Partitions n_cells_total across n_ranks, maps ranks round-robin to n_workers
 * workgroups, gathers FP32 slices to each workgroup's server rank via LocalRankComm,
 * runs ONE batched zero-copy OrtSession::Run per workgroup, scatters FP32 results
 * back, and verifies exact numerical parity against 1-rank zero-copy reference.
 */
inline SpmdMlTelemetry verify_spmd_aixelerator_service(
    const std::string& model_path,
    const char* ort_lib_path,
    int64_t n_cells_total,
    int64_t n_in_cols,
    int64_t n_out_cols,
    int32_t n_ranks,
    int32_t n_workers) {
    if (n_cells_total <= 0 || n_in_cols <= 0 || n_out_cols <= 0 || n_ranks < 1 || n_workers < 1) {
        throw std::invalid_argument("Invalid SPMD AIxeleratorService arguments");
    }
    const int32_t eff_workers = std::min(n_ranks, n_workers);
    OrtZeroCopySession session(model_path, ort_lib_path, 1, false);

    // Deterministic synthetic FVM feature tensor [n_cells_total, n_in_cols]
    AlignedFloatVec global_in(static_cast<size_t>(n_cells_total * n_in_cols));
    for (int64_t i = 0; i < n_cells_total; ++i) {
        for (int64_t c = 0; c < n_in_cols; ++c) {
            const double x = static_cast<double>(i + 1) / static_cast<double>(n_cells_total + 1);
            global_in[static_cast<size_t>(i * n_in_cols + c)] =
                static_cast<float>(std::sin(3.14159265 * x * static_cast<double>(c + 1)) * 0.5 + 0.25);
        }
    }

    // 1-rank baseline reference
    AlignedFloatVec ref_out(static_cast<size_t>(n_cells_total * n_out_cols), 0.0f);
    session.run_f32_zero_copy(global_in.data(), n_cells_total, n_in_cols, ref_out.data(), n_out_cols);

    // Partition cells across n_ranks
    std::vector<int64_t> r_start(static_cast<size_t>(n_ranks), 0);
    std::vector<int64_t> r_count(static_cast<size_t>(n_ranks), 0);
    for (int32_t r = 0; r < n_ranks; ++r) {
        r_start[static_cast<size_t>(r)] = (n_cells_total * r) / n_ranks;
        const int64_t r_end = (n_cells_total * (r + 1)) / n_ranks;
        r_count[static_cast<size_t>(r)] = r_end - r_start[static_cast<size_t>(r)];
    }

    // RoundRobinDistribution: workgroup id = rank % eff_workers; server = workgroup id
    const auto t_total0 = std::chrono::steady_clock::now();
    mpi_hpc::LocalRankComm comm(n_ranks);

    // Stage 1: FP32 Gather to workgroup server ranks
    const auto t_comm0 = std::chrono::steady_clock::now();
    std::vector<std::vector<std::vector<float>>> gather_send(
        static_cast<size_t>(n_ranks),
        std::vector<std::vector<float>>(static_cast<size_t>(n_ranks)));
    for (int32_t r = 0; r < n_ranks; ++r) {
        const int32_t server = r % eff_workers;
        const int64_t off = r_start[static_cast<size_t>(r)] * n_in_cols;
        const int64_t len = r_count[static_cast<size_t>(r)] * n_in_cols;
        gather_send[static_cast<size_t>(r)][static_cast<size_t>(server)].assign(
            global_in.begin() + off, global_in.begin() + off + len);
    }
    const auto gather_recv = comm.alltoallv_buckets(gather_send);
    double comm_ms = elapsed_ms_since(t_comm0);

    // Stage 2: Batched Zero-Copy ORT inference on each workgroup server rank
    std::vector<std::vector<std::vector<float>>> scatter_send(
        static_cast<size_t>(n_ranks),
        std::vector<std::vector<float>>(static_cast<size_t>(n_ranks)));
    double infer_ms_sum = 0.0;
    bool all_zc = true;

    for (int32_t w = 0; w < eff_workers; ++w) {
        // Pack workgroup batch contiguously
        std::vector<int32_t> members;
        int64_t wg_rows = 0;
        for (int32_t r = w; r < n_ranks; r += eff_workers) {
            members.push_back(r);
            wg_rows += r_count[static_cast<size_t>(r)];
        }
        if (wg_rows <= 0) continue;

        const auto& wg_flat_in = gather_recv[static_cast<size_t>(w)];
        AlignedFloatVec wg_out(static_cast<size_t>(wg_rows * n_out_cols), 0.0f);

        const auto tel_w = session.run_f32_zero_copy(
            wg_flat_in.data(), wg_rows, n_in_cols, wg_out.data(), n_out_cols);
        infer_ms_sum += tel_w.infer_ms;
        all_zc = all_zc && tel_w.zero_copy_in && tel_w.zero_copy_out;

        int64_t out_cursor = 0;
        for (int32_t r : members) {
            const int64_t len = r_count[static_cast<size_t>(r)] * n_out_cols;
            scatter_send[static_cast<size_t>(w)][static_cast<size_t>(r)].assign(
                wg_out.begin() + out_cursor, wg_out.begin() + out_cursor + len);
            out_cursor += len;
        }
    }

    // Stage 3: FP32 Scatter back to all ranks
    const auto t_comm1 = std::chrono::steady_clock::now();
    const auto scatter_recv = comm.alltoallv_buckets(scatter_send);
    comm_ms += elapsed_ms_since(t_comm1);
    const double total_ms = elapsed_ms_since(t_total0);

    // Compare distributed predictions against 1-rank reference
    double max_diff = 0.0;
    for (int32_t r = 0; r < n_ranks; ++r) {
        const auto& pred = scatter_recv[static_cast<size_t>(r)];
        const int64_t off = r_start[static_cast<size_t>(r)] * n_out_cols;
        for (size_t k = 0; k < pred.size(); ++k) {
            const double d = std::abs(
                static_cast<double>(pred[k]) -
                static_cast<double>(ref_out[static_cast<size_t>(off) + k]));
            if (d > max_diff) max_diff = d;
        }
    }

    const int64_t fp32_bytes = static_cast<int64_t>(comm.collective_bytes());
    const int64_t fp64_bytes = fp32_bytes * 2;

    SpmdMlTelemetry out;
    out.max_abs_diff_vs_1rank = max_diff;
    out.comm_ms = comm_ms;
    out.infer_ms = infer_ms_sum;
    out.total_ms = total_ms;
    out.fp32_traffic_bytes = fp32_bytes;
    out.fp64_baseline_bytes = fp64_bytes;
    out.bandwidth_saving_ratio = (fp64_bytes > 0) ? 0.5 : 0.0;
    out.workgroups = eff_workers;
    out.zero_copy_verified = all_zc;
    out.n_cells_total = n_cells_total;
    out.n_ranks = n_ranks;
    out.ort_api_version = OrtDynamicRuntime::instance().api_version();
    return out;
}

#else  // !CFD_HAS_ORT_HEADER

class OrtZeroCopySession {
public:
    OrtZeroCopySession(const std::string&, const char*, int32_t, bool) {
        throw std::runtime_error(
            "ONNX Runtime header not available at compile time; run tools/fetch_onnxruntime.py and rebuild");
    }
    MlInferTelemetry run_f32_zero_copy(const float*, int64_t, int64_t, float*, int64_t) { return {}; }
    MlInferTelemetry run_f64_bridged(const double*, int64_t, int64_t, double*, int64_t) { return {}; }
};

inline MlRuntimeProbe probe_runtime(const char*) { return {}; }

inline SpmdMlTelemetry verify_spmd_aixelerator_service(
    const std::string&, const char*, int64_t, int64_t, int64_t, int32_t, int32_t) {
    throw std::runtime_error("ONNX Runtime header not available at compile time");
}

#endif  // CFD_HAS_ORT_HEADER

}  // namespace cfd_solver::ml_bridge
