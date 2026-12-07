#pragma once

#include "cfd_solver_abi.h"
#include "fvm_mesh_layout.hpp"

#include <cstdint>

namespace cfd_solver {

struct GpuBvhNode {
    double bmin[3];
    double bmax[3];
    int32_t left;
    int32_t right;
    int32_t start;
    int32_t count;
};

struct GpuBvhTriangle {
    double v0[3];
    double v1[3];
    double v2[3];
    int32_t surf_id;
    int32_t pad0;
};

struct GpuQuadPt {
    double x;
    double y;
    double z;
    double w;
};

#if defined(CFD_ENABLE_CUDA) || defined(__CUDACC__)

int32_t gpu_s2s_exchange_bvh_impl(
    int32_t n_surfaces,
    int32_t n_nodes,
    const GpuBvhNode* nodes,
    int32_t n_tris,
    const GpuBvhTriangle* tris,
    const int32_t* tri_idx,
    const int32_t* qpt_offsets,
    int32_t n_qpts,
    const GpuQuadPt* qpts,
    const double* surf_normals_xyz,
    double* g_exch_out
);

int32_t gpu_fvdom_wavefront_band_impl(
    const FvmMeshLayout& mesh,
    int32_t n_dir,
    const double* dir_xyz,
    const double* dir_w,
    const int32_t* level_ptr_all,
    const int32_t* level_offsets,
    const int32_t* level_cells_all,
    const int32_t* face_to_bdy,
    int32_t n_bdy,
    const double* d_out_bdy,
    const double* d_in_bdy,
    const double* i_wall,
    const double* a_band,
    double sig_s,
    const double* i_b,
    const double* g_band,
    double* i_fld_out
);

int32_t gpu_p1_newton_patankar_impl(
    int32_t n_cells,
    const int32_t* region,
    const double* cell_volumes,
    const double* a_cell,
    const double* g_cell,
    const double* t_cell,
    double n_refractive,
    double* rad_diag_out,
    double* rad_rhs_out
);

int32_t gpu_cht_interface_flux_impl(
    int32_t n_pairs,
    const double* cell_cx, const double* cell_cy, const double* cell_cz,
    const double* face_cx, const double* face_cy, const double* face_cz,
    const int32_t* pair_cA, const int32_t* pair_cB,
    const int32_t* pair_fa, const int32_t* pair_fb,
    const double* pair_area, const double* pair_r_contact,
    const double* pair_nx, const double* pair_ny, const double* pair_nz,
    const double* k_xx, const double* k_xy, const double* k_xz,
    const double* k_yy, const double* k_yz, const double* k_zz,
    const double* t_cell,
    const double* gt_x, const double* gt_y, const double* gt_z,
    double* q_ab_out,
    double* tf_a_out,
    double* tf_b_out
);

int32_t verify_gpu_radiation_parity_impl(
    int32_t mode,
    double* max_err_out,
    double* cpu_ms_out,
    double* gpu_ms_out
);

#else

inline int32_t verify_gpu_radiation_parity_impl(
    int32_t /*mode*/,
    double* /*max_err_out*/,
    double* /*cpu_ms_out*/,
    double* /*gpu_ms_out*/
) {
    return CFD_SOLVER_INVALID_ARGUMENT;
}

#endif

} // namespace cfd_solver
