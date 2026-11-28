#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cfd_solver {

inline double harmonic_kappa(double kp, double kn, double beta) noexcept {
    const double den = beta * kp + (1.0 - beta) * kn;
    return (den > 1e-30) ? (kp * kn / den) : 0.0;
}

inline double directional_mobility(const Vec3& dv, const Vec3& sf) noexcept {
    const double s_mag2 = std::max(norm2(sf), 1e-30);
    return (dv.x * sf.x * sf.x + dv.y * sf.y * sf.y + dv.z * sf.z * sf.z) / s_mag2;
}

inline Vec3 cross_vec(const Vec3& a, const Vec3& b) noexcept {
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    };
}

struct PatchMap {
    std::vector<SolverPatchBcC> patches;
    std::vector<int32_t> face_patch_orig;
};

inline PatchMap build_patch_map(
    int64_t n_faces,
    const int64_t* neighbour,
    int32_t n_patches,
    const SolverPatchBcC* patches_in
) {
    PatchMap pm;
    pm.face_patch_orig.assign(static_cast<size_t>(n_faces), -1);
    if (n_patches > 0 && patches_in) {
        pm.patches.assign(patches_in, patches_in + n_patches);
        for (int32_t pi = 0; pi < n_patches; ++pi) {
            const int64_t s = pm.patches[static_cast<size_t>(pi)].start_face;
            const int64_t k = pm.patches[static_cast<size_t>(pi)].num_faces;
            if (s < 0 || k < 0 || s + k > n_faces) {
                throw std::invalid_argument("SolverPatchBcC start_face/num_faces out of bounds");
            }
            for (int64_t f = s; f < s + k; ++f) {
                if (neighbour[f] >= 0) {
                    throw std::invalid_argument("SolverPatchBcC covers an internal face");
                }
                pm.face_patch_orig[static_cast<size_t>(f)] = pi;
            }
        }
    }
    return pm;
}

inline void validate_region_and_kappa(
    int64_t n_cells,
    const int32_t* cell_region,
    const double* cell_kappa,
    double default_kappa,
    std::vector<int32_t>& region_out,
    std::vector<double>& kappa_out,
    bool& has_fluid_cells
) {
    region_out.assign(static_cast<size_t>(n_cells), 0);
    kappa_out.assign(static_cast<size_t>(n_cells), default_kappa);
    has_fluid_cells = false;
    for (int64_t i = 0; i < n_cells; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (cell_region) region_out[si] = (cell_region[i] == 0 ? 0 : 1);
        if (region_out[si] == 0) has_fluid_cells = true;
        if (cell_kappa) {
            if (!(cell_kappa[i] > 0.0) || !std::isfinite(cell_kappa[i])) {
                throw std::invalid_argument("non-positive or non-finite cell_kappa");
            }
            kappa_out[si] = cell_kappa[i];
        }
    }
}

inline int64_t find_pressure_anchor_state(
    int64_t n_cells,
    int64_t n_faces,
    const FvmMeshLayout& mesh,
    const PatchMap& pm,
    const std::vector<int32_t>& region,
    bool has_fluid_cells,
    bool& need_anchor_out
) {
    int64_t anchor_cell = -1;
    for (int64_t i = 0; i < n_cells; ++i) {
        if (region[static_cast<size_t>(i)] == 0) {
            anchor_cell = i;
            break;
        }
    }
    bool has_fixed_p = false;
    for (int64_t f = 0; f < n_faces; ++f) {
        const size_t sf = static_cast<size_t>(f);
        const int32_t pi = mesh.faces.patch_idx[sf];
        if (pi >= 0 && pm.patches[static_cast<size_t>(pi)].bc_type == BC_OUTLET_PRESSURE &&
            region[static_cast<size_t>(mesh.faces.owner[sf])] == 0) {
            has_fixed_p = true;
            break;
        }
    }
    need_anchor_out = has_fluid_cells && !has_fixed_p && anchor_cell >= 0;
    return anchor_cell;
}

} // namespace cfd_solver
