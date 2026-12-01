#pragma once

#include "fvm_mesh_layout.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <cstdint>
#include <mutex>
#include <string>
#include <type_traits>
#include <vector>

namespace cfd_solver {

inline bool cuda_check_err(cudaError_t err, const char* what, std::string* err_msg = nullptr) {
    if (err == cudaSuccess) return true;
    if (err_msg) {
        *err_msg = std::string(what) + ": " + cudaGetErrorString(err);
    }
    return false;
}

inline bool cuda_check_last(const char* what, std::string* err_msg = nullptr) {
    return cuda_check_err(cudaGetLastError(), what, err_msg);
}

struct DeviceMeshLayout {
    // Topology dimensions & invalidation signature
    int64_t n_cells = 0;
    int64_t n_faces = 0;
    int64_t seg0_regular_end = 0;
    int64_t nnz_inc = 0;
    uint64_t topo_checksum = 0;
    int32_t num_colors = 0;

    // Persistent mesh topology on device
    int64_t* owner = nullptr;
    int64_t* neighbor = nullptr;
    int64_t* csr_off = nullptr;
    int64_t* csr_faces = nullptr;
    int8_t* csr_signs = nullptr;
    double* cell_volumes = nullptr;
    double* cell_centres = nullptr; // Packed [3 * n_cells]: (x, y, z) per cell

    // X-MCGS eligibility mask & greedy graph coloring
    uint8_t* xmcgs_eligible = nullptr;
    int32_t* cell_color = nullptr;
    int64_t* color_cells = nullptr;
    std::vector<int64_t> color_offsets;

    // Meng et al. lagged 8-slot buffer recycling pool (cell-sized)
    double* work_f64[8] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
    float* work_f32[8] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};

    // Cell-local SoA physics fields (sized n_cells)
    double* rho_cell = nullptr;
    double* psi_cell = nullptr;
    double* mu_eff = nullptr;
    double* kappa_eff = nullptr;
    double* cp_cell = nullptr;

    DeviceMeshLayout() = default;
    DeviceMeshLayout(const DeviceMeshLayout&) = delete;
    DeviceMeshLayout& operator=(const DeviceMeshLayout&) = delete;

    ~DeviceMeshLayout() {
        release();
    }

    void release() noexcept {
        auto free_ptr = [](auto*& p) noexcept {
            if (p) {
                cudaFree(p);
                p = nullptr;
            }
        };
        free_ptr(owner);
        free_ptr(neighbor);
        free_ptr(csr_off);
        free_ptr(csr_faces);
        free_ptr(csr_signs);
        free_ptr(cell_volumes);
        free_ptr(cell_centres);
        free_ptr(xmcgs_eligible);
        free_ptr(cell_color);
        free_ptr(color_cells);
        for (int s = 0; s < 8; ++s) {
            free_ptr(work_f64[s]);
            free_ptr(work_f32[s]);
        }
        free_ptr(rho_cell);
        free_ptr(psi_cell);
        free_ptr(mu_eff);
        free_ptr(kappa_eff);
        free_ptr(cp_cell);

        n_cells = 0;
        n_faces = 0;
        seg0_regular_end = 0;
        nnz_inc = 0;
        topo_checksum = 0;
        num_colors = 0;
        color_offsets.clear();
    }

    static uint64_t compute_topo_checksum(const FvmMeshLayout& mesh) noexcept {
        auto mix64 = [](uint64_t h, uint64_t v) noexcept -> uint64_t {
            v += 0x9e3779b97f4a7c15ULL;
            v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL;
            v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL;
            v = v ^ (v >> 31);
            return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
        };
        uint64_t h = 0xcbf29ce484222325ULL;
        h = mix64(h, static_cast<uint64_t>(mesh.n_cells));
        h = mix64(h, static_cast<uint64_t>(mesh.n_faces));
        h = mix64(h, static_cast<uint64_t>(mesh.seg0_regular_end));
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            const size_t sf = static_cast<size_t>(f);
            h = mix64(h, static_cast<uint64_t>(mesh.faces.owner[sf]));
            h = mix64(h, static_cast<uint64_t>(mesh.faces.neighbor[sf]));
        }
        for (int64_t c = 0; c <= mesh.n_cells; ++c) {
            h = mix64(h, static_cast<uint64_t>(mesh.cell_faces.offsets[static_cast<size_t>(c)]));
        }
        return h;
    }

    bool matches(const FvmMeshLayout& mesh, uint64_t cs) const noexcept {
        return owner != nullptr &&
               n_cells == mesh.n_cells &&
               n_faces == mesh.n_faces &&
               seg0_regular_end == mesh.seg0_regular_end &&
               topo_checksum == cs;
    }

    bool upload(const FvmMeshLayout& mesh, std::string* err_msg = nullptr) {
        if (mesh.n_cells <= 0 || mesh.n_faces <= 0) {
            if (err_msg) *err_msg = "DeviceMeshLayout::upload invalid mesh dimensions";
            return false;
        }
        const uint64_t cs = compute_topo_checksum(mesh);
        if (matches(mesh, cs)) {
            return true;
        }

        release();

        const int64_t nc = mesh.n_cells;
        const int64_t nf = mesh.n_faces;
        const int64_t nnz = static_cast<int64_t>(mesh.cell_faces.faces.size());

        // Strict X-MCGS eligibility: exactly 6 incident faces, all in [0, seg0_regular_end) and internal.
        std::vector<uint8_t> h_elig(static_cast<size_t>(nc), 0);
        for (int64_t i = 0; i < nc; ++i) {
            const int64_t r0 = mesh.cell_faces.offsets[static_cast<size_t>(i)];
            const int64_t r1 = mesh.cell_faces.offsets[static_cast<size_t>(i) + 1];
            uint8_t elig = ((r1 - r0) == 6) ? 1 : 0;
            if (elig) {
                for (int64_t k = r0; k < r1; ++k) {
                    const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                    if (f < 0 || f >= mesh.seg0_regular_end ||
                        mesh.faces.neighbor[static_cast<size_t>(f)] < 0) {
                        elig = 0;
                        break;
                    }
                }
            }
            h_elig[static_cast<size_t>(i)] = elig;
        }

        // Greedy graph coloring over internal neighbors (zero data races in parallel GS).
        std::vector<int32_t> h_color(static_cast<size_t>(nc), -1);
        std::vector<int64_t> used_mark(64, -1);
        int32_t max_c = 0;
        for (int64_t i = 0; i < nc; ++i) {
            const int64_t r0 = mesh.cell_faces.offsets[static_cast<size_t>(i)];
            const int64_t r1 = mesh.cell_faces.offsets[static_cast<size_t>(i) + 1];
            for (int64_t k = r0; k < r1; ++k) {
                const int64_t f = mesh.cell_faces.faces[static_cast<size_t>(k)];
                const int8_t sgn = mesh.cell_faces.signs[static_cast<size_t>(k)];
                const int64_t other = (sgn > 0) ? mesh.faces.neighbor[static_cast<size_t>(f)]
                                                : mesh.faces.owner[static_cast<size_t>(f)];
                if (other >= 0) {
                    const int32_t oc = h_color[static_cast<size_t>(other)];
                    if (oc >= 0) {
                        if (static_cast<size_t>(oc) >= used_mark.size()) {
                            used_mark.resize(static_cast<size_t>(oc) + 32, -1);
                        }
                        used_mark[static_cast<size_t>(oc)] = i;
                    }
                }
            }
            int32_t c = 0;
            while (static_cast<size_t>(c) < used_mark.size() && used_mark[static_cast<size_t>(c)] == i) {
                ++c;
            }
            h_color[static_cast<size_t>(i)] = c;
            if (c > max_c) max_c = c;
        }

        const int32_t n_colors = max_c + 1;
        std::vector<int64_t> counts(static_cast<size_t>(n_colors), 0);
        for (int64_t i = 0; i < nc; ++i) {
            ++counts[static_cast<size_t>(h_color[static_cast<size_t>(i)])];
        }
        color_offsets.assign(static_cast<size_t>(n_colors) + 1, 0);
        for (int32_t c = 0; c < n_colors; ++c) {
            color_offsets[static_cast<size_t>(c) + 1] =
                color_offsets[static_cast<size_t>(c)] + counts[static_cast<size_t>(c)];
        }
        std::vector<int64_t> cursor = color_offsets;
        std::vector<int64_t> h_color_cells(static_cast<size_t>(nc), 0);
        for (int64_t i = 0; i < nc; ++i) {
            const int32_t c = h_color[static_cast<size_t>(i)];
            h_color_cells[static_cast<size_t>(cursor[static_cast<size_t>(c)]++)] = i;
        }

        std::vector<double> h_centres(static_cast<size_t>(3 * nc));
        for (int64_t i = 0; i < nc; ++i) {
            const size_t si = static_cast<size_t>(i);
            h_centres[3 * si + 0] = mesh.cx[si];
            h_centres[3 * si + 1] = mesh.cy[si];
            h_centres[3 * si + 2] = mesh.cz[si];
        }

        auto alloc_copy = [&](auto** d_ptr, const auto* h_ptr, size_t count, const char* tag) -> bool {
            using Elem = std::remove_cv_t<std::remove_reference_t<decltype(**d_ptr)>>;
            static_assert(!std::is_pointer_v<Elem>, "alloc_copy Elem must not be pointer");
            if (count == 0) return true;
            if (!cuda_check_err(cudaMalloc(d_ptr, count * sizeof(Elem)), tag, err_msg)) return false;
            if (h_ptr != nullptr) {
                if (!cuda_check_err(cudaMemcpy(*d_ptr, h_ptr, count * sizeof(Elem), cudaMemcpyHostToDevice), tag, err_msg)) {
                    return false;
                }
            }
            return true;
        };

        const size_t unc = static_cast<size_t>(nc);
        const size_t unf = static_cast<size_t>(nf);
        const size_t unnz = static_cast<size_t>(nnz);

        bool ok =
            alloc_copy(&owner, mesh.faces.owner.data(), unf, "cuda owner") &&
            alloc_copy(&neighbor, mesh.faces.neighbor.data(), unf, "cuda neighbor") &&
            alloc_copy(&csr_off, mesh.cell_faces.offsets.data(), unc + 1, "cuda csr_off") &&
            alloc_copy(&csr_faces, mesh.cell_faces.faces.data(), unnz, "cuda csr_faces") &&
            alloc_copy(&csr_signs, mesh.cell_faces.signs.data(), unnz, "cuda csr_signs") &&
            alloc_copy(&cell_volumes, mesh.volume.data(), unc, "cuda cell_volumes") &&
            alloc_copy(&cell_centres, h_centres.data(), 3 * unc, "cuda cell_centres") &&
            alloc_copy(&xmcgs_eligible, h_elig.data(), unc, "cuda xmcgs_eligible") &&
            alloc_copy(&cell_color, h_color.data(), unc, "cuda cell_color") &&
            alloc_copy(&color_cells, h_color_cells.data(), unc, "cuda color_cells") &&
            alloc_copy(&rho_cell, static_cast<const double*>(nullptr), unc, "cuda rho_cell") &&
            alloc_copy(&psi_cell, static_cast<const double*>(nullptr), unc, "cuda psi_cell") &&
            alloc_copy(&mu_eff, static_cast<const double*>(nullptr), unc, "cuda mu_eff") &&
            alloc_copy(&kappa_eff, static_cast<const double*>(nullptr), unc, "cuda kappa_eff") &&
            alloc_copy(&cp_cell, static_cast<const double*>(nullptr), unc, "cuda cp_cell");

        for (int s = 0; s < 8 && ok; ++s) {
            ok = alloc_copy(&work_f64[s], static_cast<const double*>(nullptr), unc, "cuda work_f64") &&
                 alloc_copy(&work_f32[s], static_cast<const float*>(nullptr), unc, "cuda work_f32");
        }

        if (!ok) {
            release();
            return false;
        }

        n_cells = nc;
        n_faces = nf;
        seg0_regular_end = mesh.seg0_regular_end;
        nnz_inc = nnz;
        topo_checksum = cs;
        num_colors = n_colors;
        return true;
    }
};

inline std::mutex& device_mesh_mutex() {
    static std::mutex mtx;
    return mtx;
}

inline DeviceMeshLayout& device_mesh_singleton() {
    static DeviceMeshLayout instance;
    return instance;
}

} // namespace cfd_solver
