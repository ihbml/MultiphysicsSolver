#include "gpu_radiation.hpp"
#include "device_mesh.cuh"
#include "radiation_common.hpp"
#include "radiation_s2s.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace cfd_solver {
namespace {

constexpr int kRadBlock = 256;
constexpr double kInvPi = 0.31830988618379067154;
constexpr double kInvFourPi = 0.07957747154594766788;
constexpr double kSigmaSB = 5.670374419e-8;

template <typename T>
struct DevBuf {
    T* ptr = nullptr;
    ~DevBuf() { if (ptr) cudaFree(ptr); }
    bool alloc_copy(const T* src, size_t count, const char* tag, std::string* err) {
        if (count == 0) return true;
        if (!cuda_check_err(cudaMalloc(&ptr, count * sizeof(T)), tag, err)) return false;
        if (src) {
            return cuda_check_err(cudaMemcpy(ptr, src, count * sizeof(T), cudaMemcpyHostToDevice), tag, err);
        }
        return cuda_check_err(cudaMemset(ptr, 0, count * sizeof(T)), tag, err);
    }
};

// -----------------------------------------------------------------------------
// 1. Stack-BVH Ray Occlusion + Quadrature S2S Exchange Matrix Kernel
// -----------------------------------------------------------------------------
__device__ __forceinline__ bool dev_bvh_occluded(
    const GpuBvhNode* __restrict__ nodes,
    int32_t n_nodes,
    const GpuBvhTriangle* __restrict__ tris,
    const int32_t* __restrict__ tri_idx,
    double ox, double oy, double oz,
    double tx, double ty, double tz,
    int32_t surf_i, int32_t surf_j
) {
    if (n_nodes <= 0) return false;
    const double dx = tx - ox, dy = ty - oy, dz = tz - oz;
    const double dist = sqrt(dx * dx + dy * dy + dz * dz);
    if (dist <= 1e-12) return false;
    const double inv_dist = 1.0 / dist;
    const double dir[3] = {dx * inv_dist, dy * inv_dist, dz * inv_dist};
    const double inv_d[3] = {
        fabs(dir[0]) > 1e-18 ? 1.0 / dir[0] : 1e18,
        fabs(dir[1]) > 1e-18 ? 1.0 / dir[1] : 1e18,
        fabs(dir[2]) > 1e-18 ? 1.0 / dir[2] : 1e18
    };
    const double orig[3] = {ox, oy, oz};

    int32_t stack[64];
    int sp = 0;
    stack[sp++] = 0;

    while (sp > 0) {
        const GpuBvhNode nd = nodes[stack[--sp]];
        double tmin = 0.0, tmax = dist;
        for (int a = 0; a < 3; ++a) {
            double t1 = (nd.bmin[a] - orig[a]) * inv_d[a];
            double t2 = (nd.bmax[a] - orig[a]) * inv_d[a];
            if (t1 > t2) { double tmp = t1; t1 = t2; t2 = tmp; }
            tmin = fmax(tmin, t1);
            tmax = fmin(tmax, t2);
        }
        if (tmin > tmax) continue;

        if (nd.count > 0) {
            for (int32_t k = 0; k < nd.count; ++k) {
                const GpuBvhTriangle tr = tris[tri_idx[nd.start + k]];
                if (tr.surf_id == surf_i || tr.surf_id == surf_j) continue;
                const double e1[3] = {tr.v1[0] - tr.v0[0], tr.v1[1] - tr.v0[1], tr.v1[2] - tr.v0[2]};
                const double e2[3] = {tr.v2[0] - tr.v0[0], tr.v2[1] - tr.v0[1], tr.v2[2] - tr.v0[2]};
                const double pv[3] = {
                    dir[1] * e2[2] - dir[2] * e2[1],
                    dir[2] * e2[0] - dir[0] * e2[2],
                    dir[0] * e2[1] - dir[1] * e2[0]
                };
                const double det = e1[0] * pv[0] + e1[1] * pv[1] + e1[2] * pv[2];
                if (fabs(det) < 1e-18) continue;
                const double inv_det = 1.0 / det;
                const double tv[3] = {ox - tr.v0[0], oy - tr.v0[1], oz - tr.v0[2]};
                const double u = (tv[0] * pv[0] + tv[1] * pv[1] + tv[2] * pv[2]) * inv_det;
                if (u < -1e-7 || u > 1.0 + 1e-7) continue;
                const double qv[3] = {
                    tv[1] * e1[2] - tv[2] * e1[1],
                    tv[2] * e1[0] - tv[0] * e1[2],
                    tv[0] * e1[1] - tv[1] * e1[0]
                };
                const double v = (dir[0] * qv[0] + dir[1] * qv[1] + dir[2] * qv[2]) * inv_det;
                if (v < -1e-7 || u + v > 1.0 + 1e-7) continue;
                const double t = (e2[0] * qv[0] + e2[1] * qv[1] + e2[2] * qv[2]) * inv_det;
                if (t > 1e-7 && t < dist - 1e-7) return true;
            }
        } else {
            if (nd.left >= 0 && sp < 63) stack[sp++] = nd.left;
            if (nd.right >= 0 && sp < 63) stack[sp++] = nd.right;
        }
    }
    return false;
}

__global__ void k_s2s_bvh_quadrature_vf(
    int32_t M,
    int32_t n_nodes,
    const GpuBvhNode* __restrict__ nodes,
    const GpuBvhTriangle* __restrict__ tris,
    const int32_t* __restrict__ tri_idx,
    const int32_t* __restrict__ qpt_off,
    const GpuQuadPt* __restrict__ qpts,
    const double* __restrict__ n_xyz,
    double* __restrict__ g_exch
) {
    const int32_t i = static_cast<int32_t>(blockIdx.y * blockDim.y + threadIdx.y);
    const int32_t j = static_cast<int32_t>(blockIdx.x * blockDim.x + threadIdx.x);
    if (i >= M || j >= M || i >= j) return;

    const double nix = n_xyz[3 * i + 0], niy = n_xyz[3 * i + 1], niz = n_xyz[3 * i + 2];
    const double njx = n_xyz[3 * j + 0], njy = n_xyz[3 * j + 1], njz = n_xyz[3 * j + 2];
    const int32_t q0i = qpt_off[i], q1i = qpt_off[i + 1];
    const int32_t q0j = qpt_off[j], q1j = qpt_off[j + 1];

    double acc = 0.0;
    for (int32_t a = q0i; a < q1i; ++a) {
        const GpuQuadPt pa = qpts[a];
        for (int32_t b = q0j; b < q1j; ++b) {
            const GpuQuadPt pb = qpts[b];
            const double dx = pb.x - pa.x, dy = pb.y - pa.y, dz = pb.z - pa.z;
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < 1e-24) continue;
            const double inv_r = rsqrt(r2);
            const double ci = (nix * dx + niy * dy + niz * dz) * inv_r;
            const double cj = -(njx * dx + njy * dy + njz * dz) * inv_r;
            if (ci <= 1e-12 || cj <= 1e-12) continue;
            if (!dev_bvh_occluded(nodes, n_nodes, tris, tri_idx, pa.x, pa.y, pa.z, pb.x, pb.y, pb.z, i, j)) {
                acc += pa.w * pb.w * (ci * cj) * kInvPi / r2;
            }
        }
    }
    g_exch[i * M + j] = acc;
    g_exch[j * M + i] = acc;
}

// -----------------------------------------------------------------------------
// 2. Wavefront Level-Set fvDOM Sweep Kernel
// -----------------------------------------------------------------------------
__global__ void k_fvdom_levelset_sweep(
    const int32_t* __restrict__ level_cells,
    int32_t level_size,
    int32_t ordinate_l,
    int32_t n_dir,
    double ox, double oy, double oz, double wl,
    const int64_t* __restrict__ owner,
    const int64_t* __restrict__ neighbor,
    const int64_t* __restrict__ csr_off,
    const int64_t* __restrict__ csr_faces,
    const int8_t*  __restrict__ csr_signs,
    const double*  __restrict__ cell_vol,
    const double*  __restrict__ face_sx,
    const double*  __restrict__ face_sy,
    const double*  __restrict__ face_sz,
    const double*  __restrict__ face_amag,
    const int32_t* __restrict__ face_to_bdy,
    const double*  __restrict__ d_out_bdy,
    const double*  __restrict__ d_in_bdy,
    const double*  __restrict__ i_wall,
    const double*  __restrict__ a_band,
    double sig_s,
    const double*  __restrict__ i_b,
    const double*  __restrict__ g_band,
    double* __restrict__ i_l
) {
    const int32_t tid = static_cast<int32_t>(blockIdx.x * blockDim.x + threadIdx.x);
    if (tid >= level_size) return;

    const int32_t c = level_cells[tid];
    const double V = fmax(cell_vol[c], 1e-30);
    const double a = a_band[c];
    const double in_scat = sig_s * g_band[c] * kInvFourPi;
    double diag = (a + sig_s) * V;
    double rhs = (a * i_b[c] + in_scat) * V;

    const int64_t r0 = csr_off[c], r1 = csr_off[c + 1];
    for (int64_t k = r0; k < r1; ++k) {
        const int64_t f = csr_faces[k];
        const double sgn = static_cast<double>(csr_signs[k]);
        const int64_t other = (owner[f] == c) ? neighbor[f] : owner[f];
        const int32_t bi = face_to_bdy[f];
        if (bi >= 0) {
            const double Aw = face_amag[f];
            const int32_t b_idx = bi * n_dir + ordinate_l;
            diag += Aw * (d_out_bdy[b_idx] / wl);
            rhs += Aw * ((-d_in_bdy[b_idx]) / wl) * i_wall[b_idx];
        } else if (other >= 0) {
            const double flux = sgn * (ox * face_sx[f] + oy * face_sy[f] + oz * face_sz[f]);
            if (flux >= 0.0) diag += flux;
            else rhs += (-flux) * i_l[other];
        }
    }
    i_l[c] = (diag > 1e-30) ? (rhs / diag) : 0.0;
}

// -----------------------------------------------------------------------------
// 3. P1 Newton-Patankar T^4 Source Linearization Kernel
// -----------------------------------------------------------------------------
__global__ void k_p1_newton_patankar(
    int32_t n_cells,
    const int32_t* __restrict__ region,
    const double* __restrict__ cell_vol,
    const double* __restrict__ a_cell,
    const double* __restrict__ g_cell,
    const double* __restrict__ t_cell,
    double n2_sig,
    double* __restrict__ rad_diag,
    double* __restrict__ rad_rhs
) {
    const int32_t c = static_cast<int32_t>(blockIdx.x * blockDim.x + threadIdx.x);
    if (c >= n_cells) return;
    if (region && region[c] != 0) { rad_diag[c] = 0.0; rad_rhs[c] = 0.0; return; }
    const double a = a_cell[c];
    if (a <= 0.0) { rad_diag[c] = 0.0; rad_rhs[c] = 0.0; return; }
    const double V = fmax(cell_vol[c], 1e-30);
    const double T = fmax(1.0, t_cell[c]);
    const double T3 = T * T * T;
    const double T4 = T3 * T;
    rad_diag[c] = 16.0 * a * n2_sig * T3 * V;
    rad_rhs[c] = a * (g_cell[c] + 12.0 * n2_sig * T4) * V;
}

// -----------------------------------------------------------------------------
// 4. Anisotropic 3x3 SPD Tensor CHT + Contact Resistance Interface Flux Kernel
// -----------------------------------------------------------------------------
__global__ void k_cht_anisotropic_interface_flux(
    int32_t n_pairs,
    const double* __restrict__ cell_cx, const double* __restrict__ cell_cy, const double* __restrict__ cell_cz,
    const double* __restrict__ face_cx, const double* __restrict__ face_cy, const double* __restrict__ face_cz,
    const int32_t* __restrict__ pair_cA, const int32_t* __restrict__ pair_cB,
    const int32_t* __restrict__ pair_fa, const int32_t* __restrict__ pair_fb,
    const double*  __restrict__ pair_area, const double* __restrict__ pair_Rc,
    const double*  __restrict__ pair_nx, const double* __restrict__ pair_ny, const double* __restrict__ pair_nz,
    const double*  __restrict__ K_xx, const double* __restrict__ K_xy, const double* __restrict__ K_xz,
    const double*  __restrict__ K_yy, const double* __restrict__ K_yz, const double* __restrict__ K_zz,
    const double*  __restrict__ T_cell,
    const double*  __restrict__ gT_x, const double* __restrict__ gT_y, const double* __restrict__ gT_z,
    double* __restrict__ out_Q_AB, double* __restrict__ out_Tf_A, double* __restrict__ out_Tf_B
) {
    const int32_t p = static_cast<int32_t>(blockIdx.x * blockDim.x + threadIdx.x);
    if (p >= n_pairs) return;
    const int32_t cA = pair_cA[p], cB = pair_cB[p];
    const int32_t fa = pair_fa[p], fb = pair_fb[p];
    const double A_ov = pair_area[p], Rc = pair_Rc[p];
    const double nx = pair_nx[p], ny = pair_ny[p], nz = pair_nz[p];

    const double dAx = face_cx[fa] - cell_cx[cA], dAy = face_cy[fa] - cell_cy[cA], dAz = face_cz[fa] - cell_cz[cA];
    const double dA2 = fmax(dAx * dAx + dAy * dAy + dAz * dAz, 1e-30);
    const double dBx = face_cx[fb] - cell_cx[cB], dBy = face_cy[fb] - cell_cy[cB], dBz = face_cz[fb] - cell_cz[cB];
    const double dB2 = fmax(dBx * dBx + dBy * dBy + dBz * dBz, 1e-30);

    const double sxA = A_ov * (K_xx[cA] * nx + K_xy[cA] * ny + K_xz[cA] * nz);
    const double syA = A_ov * (K_xy[cA] * nx + K_yy[cA] * ny + K_yz[cA] * nz);
    const double szA = A_ov * (K_xz[cA] * nx + K_yz[cA] * ny + K_zz[cA] * nz);
    const double DA = fmax((sxA * dAx + syA * dAy + szA * dAz) / dA2, 1e-30);

    const double sxB = -A_ov * (K_xx[cB] * nx + K_xy[cB] * ny + K_xz[cB] * nz);
    const double syB = -A_ov * (K_xy[cB] * nx + K_yy[cB] * ny + K_yz[cB] * nz);
    const double szB = -A_ov * (K_xz[cB] * nx + K_yz[cB] * ny + K_zz[cB] * nz);
    const double DB = fmax((sxB * dBx + syB * dBy + szB * dBz) / dB2, 1e-30);

    const double nonA = gT_x[cA] * (sxA - DA * dAx) + gT_y[cA] * (syA - DA * dAy) + gT_z[cA] * (szA - DA * dAz);
    const double nonB = gT_x[cB] * (sxB - DB * dBx) + gT_y[cB] * (syB - DB * dBy) + gT_z[cB] * (szB - DB * dBz);

    const double U_AB = 1.0 / (Rc / fmax(A_ov, 1e-30) + 1.0 / DA + 1.0 / DB);
    const double Q_AB = U_AB * (T_cell[cA] - T_cell[cB] - nonA / DA + nonB / DB);
    out_Q_AB[p] = Q_AB;
    out_Tf_A[p] = T_cell[cA] - (Q_AB + nonA) / DA;
    out_Tf_B[p] = T_cell[cB] + (Q_AB - nonB) / DB;
}

} // namespace

int32_t gpu_s2s_exchange_bvh_impl(
    int32_t M, int32_t n_nodes, const GpuBvhNode* nodes, int32_t n_tris, const GpuBvhTriangle* tris,
    const int32_t* tri_idx, const int32_t* qpt_offsets, int32_t n_qpts, const GpuQuadPt* qpts,
    const double* surf_normals_xyz, double* g_exch_out
) {
    if (M <= 0 || !qpt_offsets || !qpts || !surf_normals_xyz || !g_exch_out) return CFD_SOLVER_INVALID_ARGUMENT;
    std::string err;
    DevBuf<GpuBvhNode> d_nodes; DevBuf<GpuBvhTriangle> d_tris; DevBuf<int32_t> d_tidx, d_qoff;
    DevBuf<GpuQuadPt> d_qpts; DevBuf<double> d_nxyz, d_g;
    if (!d_nodes.alloc_copy(nodes, static_cast<size_t>(n_nodes), "bvh_nodes", &err) ||
        !d_tris.alloc_copy(tris, static_cast<size_t>(n_tris), "bvh_tris", &err) ||
        !d_tidx.alloc_copy(tri_idx, static_cast<size_t>(n_tris), "bvh_tidx", &err) ||
        !d_qoff.alloc_copy(qpt_offsets, static_cast<size_t>(M + 1), "qoff", &err) ||
        !d_qpts.alloc_copy(qpts, static_cast<size_t>(n_qpts), "qpts", &err) ||
        !d_nxyz.alloc_copy(surf_normals_xyz, static_cast<size_t>(3 * M), "nxyz", &err) ||
        !d_g.alloc_copy(nullptr, static_cast<size_t>(M) * static_cast<size_t>(M), "g_exch", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    const dim3 block(16, 16), grid((M + 15) / 16, (M + 15) / 16);
    k_s2s_bvh_quadrature_vf<<<grid, block>>>(M, n_nodes, d_nodes.ptr, d_tris.ptr, d_tidx.ptr, d_qoff.ptr, d_qpts.ptr, d_nxyz.ptr, d_g.ptr);
    if (!cuda_check_last("k_s2s_bvh_quadrature_vf", &err) ||
        !cuda_check_err(cudaMemcpy(g_exch_out, d_g.ptr, static_cast<size_t>(M) * static_cast<size_t>(M) * sizeof(double), cudaMemcpyDeviceToHost), "copy g", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    return CFD_SOLVER_OK;
}

int32_t gpu_fvdom_wavefront_band_impl(
    const FvmMeshLayout& mesh, int32_t n_dir, const double* dir_xyz, const double* dir_w,
    const int32_t* level_ptr_all, const int32_t* level_offsets, const int32_t* level_cells_all,
    const int32_t* face_to_bdy, int32_t n_bdy, const double* d_out_bdy, const double* d_in_bdy,
    const double* i_wall, const double* a_band, double sig_s, const double* i_b, const double* g_band,
    double* i_fld_out
) {
    const int64_t nc = mesh.n_cells, nf = mesh.n_faces;
    if (nc <= 0 || nf <= 0 || n_dir <= 0 || !i_fld_out) return CFD_SOLVER_INVALID_ARGUMENT;
    std::string err;
    const size_t unc = static_cast<size_t>(nc), unf = static_cast<size_t>(nf);
    const size_t total_lvl_cells = static_cast<size_t>(n_dir) * unc;
    DevBuf<int64_t> d_ow, d_nb, d_coff, d_cfaces;
    DevBuf<int8_t> d_csgn;
    DevBuf<int32_t> d_lcells, d_f2b;
    DevBuf<double> d_vol, d_sx, d_sy, d_sz, d_amag, d_dout, d_din, d_iw, d_a, d_ib, d_gb, d_ifld;
    if (!d_ow.alloc_copy(mesh.faces.owner.data(), unf, "ow", &err) ||
        !d_nb.alloc_copy(mesh.faces.neighbor.data(), unf, "nb", &err) ||
        !d_coff.alloc_copy(mesh.cell_faces.offsets.data(), unc + 1, "coff", &err) ||
        !d_cfaces.alloc_copy(mesh.cell_faces.faces.data(), mesh.cell_faces.faces.size(), "cf", &err) ||
        !d_csgn.alloc_copy(mesh.cell_faces.signs.data(), mesh.cell_faces.signs.size(), "cs", &err) ||
        !d_vol.alloc_copy(mesh.volume.data(), unc, "vol", &err) ||
        !d_sx.alloc_copy(mesh.faces.sx.data(), unf, "sx", &err) ||
        !d_sy.alloc_copy(mesh.faces.sy.data(), unf, "sy", &err) ||
        !d_sz.alloc_copy(mesh.faces.sz.data(), unf, "sz", &err) ||
        !d_amag.alloc_copy(mesh.faces.area_mag.data(), unf, "amag", &err) ||
        !d_f2b.alloc_copy(face_to_bdy, unf, "f2b", &err) ||
        !d_lcells.alloc_copy(level_cells_all, total_lvl_cells, "lcells", &err) ||
        !d_dout.alloc_copy(d_out_bdy, static_cast<size_t>(n_bdy) * static_cast<size_t>(n_dir), "dout", &err) ||
        !d_din.alloc_copy(d_in_bdy, static_cast<size_t>(n_bdy) * static_cast<size_t>(n_dir), "din", &err) ||
        !d_iw.alloc_copy(i_wall, static_cast<size_t>(n_bdy) * static_cast<size_t>(n_dir), "iw", &err) ||
        !d_a.alloc_copy(a_band, unc, "ab", &err) ||
        !d_ib.alloc_copy(i_b, unc, "ib", &err) ||
        !d_gb.alloc_copy(g_band, unc, "gb", &err) ||
        !d_ifld.alloc_copy(i_fld_out, static_cast<size_t>(n_dir) * unc, "ifld", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }

    for (int32_t l = 0; l < n_dir; ++l) {
        const int32_t lp0 = level_offsets[l], lp1 = level_offsets[l + 1];
        const int32_t n_lvls = lp1 - lp0 - 1;
        const int32_t* lcells_base = d_lcells.ptr + static_cast<size_t>(l) * unc;
        double* il_ptr = d_ifld.ptr + static_cast<size_t>(l) * unc;
        for (int32_t lv = 0; lv < n_lvls; ++lv) {
            const int32_t c0 = level_ptr_all[lp0 + lv], c1 = level_ptr_all[lp0 + lv + 1];
            const int32_t lsz = c1 - c0;
            if (lsz <= 0) continue;
            const int grid = (lsz + kRadBlock - 1) / kRadBlock;
            k_fvdom_levelset_sweep<<<grid, kRadBlock>>>(
                lcells_base + c0, lsz, l, n_dir,
                dir_xyz[3 * l + 0], dir_xyz[3 * l + 1], dir_xyz[3 * l + 2], dir_w[l],
                d_ow.ptr, d_nb.ptr, d_coff.ptr, d_cfaces.ptr, d_csgn.ptr,
                d_vol.ptr, d_sx.ptr, d_sy.ptr, d_sz.ptr, d_amag.ptr,
                d_f2b.ptr, d_dout.ptr, d_din.ptr, d_iw.ptr,
                d_a.ptr, sig_s, d_ib.ptr, d_gb.ptr, il_ptr
            );
        }
    }
    if (!cuda_check_last("k_fvdom_levelset_sweep", &err) ||
        !cuda_check_err(cudaMemcpy(i_fld_out, d_ifld.ptr, static_cast<size_t>(n_dir) * unc * sizeof(double), cudaMemcpyDeviceToHost), "copy ifld", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    return CFD_SOLVER_OK;
}

int32_t gpu_p1_newton_patankar_impl(
    int32_t n_cells, const int32_t* region, const double* cell_volumes, const double* a_cell,
    const double* g_cell, const double* t_cell, double n_refractive, double* rad_diag_out, double* rad_rhs_out
) {
    if (n_cells <= 0 || !cell_volumes || !a_cell || !g_cell || !t_cell || !rad_diag_out || !rad_rhs_out) return CFD_SOLVER_INVALID_ARGUMENT;
    std::string err;
    const size_t unc = static_cast<size_t>(n_cells);
    DevBuf<int32_t> d_reg; DevBuf<double> d_vol, d_a, d_g, d_t, d_rd, d_rr;
    if ((region && !d_reg.alloc_copy(region, unc, "reg", &err)) ||
        !d_vol.alloc_copy(cell_volumes, unc, "vol", &err) || !d_a.alloc_copy(a_cell, unc, "a", &err) ||
        !d_g.alloc_copy(g_cell, unc, "g", &err) || !d_t.alloc_copy(t_cell, unc, "t", &err) ||
        !d_rd.alloc_copy(nullptr, unc, "rd", &err) || !d_rr.alloc_copy(nullptr, unc, "rr", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    const double n2_sig = n_refractive * n_refractive * kSigmaSB;
    k_p1_newton_patankar<<<(n_cells + kRadBlock - 1) / kRadBlock, kRadBlock>>>(
        n_cells, region ? d_reg.ptr : nullptr, d_vol.ptr, d_a.ptr, d_g.ptr, d_t.ptr, n2_sig, d_rd.ptr, d_rr.ptr
    );
    if (!cuda_check_last("k_p1_newton_patankar", &err) ||
        !cuda_check_err(cudaMemcpy(rad_diag_out, d_rd.ptr, unc * sizeof(double), cudaMemcpyDeviceToHost), "copy rd", &err) ||
        !cuda_check_err(cudaMemcpy(rad_rhs_out, d_rr.ptr, unc * sizeof(double), cudaMemcpyDeviceToHost), "copy rr", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    return CFD_SOLVER_OK;
}

int32_t gpu_cht_interface_flux_impl(
    int32_t n_pairs, const double* cell_cx, const double* cell_cy, const double* cell_cz,
    const double* face_cx, const double* face_cy, const double* face_cz,
    const int32_t* pair_cA, const int32_t* pair_cB, const int32_t* pair_fa, const int32_t* pair_fb,
    const double* pair_area, const double* pair_r_contact,
    const double* pair_nx, const double* pair_ny, const double* pair_nz,
    const double* k_xx, const double* k_xy, const double* k_xz,
    const double* k_yy, const double* k_yz, const double* k_zz,
    const double* t_cell, const double* gt_x, const double* gt_y, const double* gt_z,
    double* q_ab_out, double* tf_a_out, double* tf_b_out
) {
    if (n_pairs <= 0 || !q_ab_out || !tf_a_out || !tf_b_out) return CFD_SOLVER_INVALID_ARGUMENT;
    int32_t max_c = 0, max_f = 0;
    for (int32_t p = 0; p < n_pairs; ++p) {
        max_c = (std::max)(max_c, (std::max)(pair_cA[p], pair_cB[p]));
        max_f = (std::max)(max_f, (std::max)(pair_fa[p], pair_fb[p]));
    }
    const size_t nc = static_cast<size_t>(max_c + 1), nf = static_cast<size_t>(max_f + 1), np = static_cast<size_t>(n_pairs);
    std::string err;
    DevBuf<double> d_ccx, d_ccy, d_ccz, d_fcx, d_fcy, d_fcz, d_pa, d_prc, d_pnx, d_pny, d_pnz;
    DevBuf<double> d_kxx, d_kxy, d_kxz, d_kyy, d_kyz, d_kzz, d_t, d_gtx, d_gty, d_gtz, d_q, d_ta, d_tb;
    DevBuf<int32_t> d_cA, d_cB, d_fa, d_fb;
    if (!d_ccx.alloc_copy(cell_cx, nc, "ccx", &err) || !d_ccy.alloc_copy(cell_cy, nc, "ccy", &err) || !d_ccz.alloc_copy(cell_cz, nc, "ccz", &err) ||
        !d_fcx.alloc_copy(face_cx, nf, "fcx", &err) || !d_fcy.alloc_copy(face_cy, nf, "fcy", &err) || !d_fcz.alloc_copy(face_cz, nf, "fcz", &err) ||
        !d_cA.alloc_copy(pair_cA, np, "cA", &err) || !d_cB.alloc_copy(pair_cB, np, "cB", &err) ||
        !d_fa.alloc_copy(pair_fa, np, "fa", &err) || !d_fb.alloc_copy(pair_fb, np, "fb", &err) ||
        !d_pa.alloc_copy(pair_area, np, "pa", &err) || !d_prc.alloc_copy(pair_r_contact, np, "rc", &err) ||
        !d_pnx.alloc_copy(pair_nx, np, "nx", &err) || !d_pny.alloc_copy(pair_ny, np, "ny", &err) || !d_pnz.alloc_copy(pair_nz, np, "nz", &err) ||
        !d_kxx.alloc_copy(k_xx, nc, "kxx", &err) || !d_kxy.alloc_copy(k_xy, nc, "kxy", &err) || !d_kxz.alloc_copy(k_xz, nc, "kxz", &err) ||
        !d_kyy.alloc_copy(k_yy, nc, "kyy", &err) || !d_kyz.alloc_copy(k_yz, nc, "kyz", &err) || !d_kzz.alloc_copy(k_zz, nc, "kzz", &err) ||
        !d_t.alloc_copy(t_cell, nc, "t", &err) || !d_gtx.alloc_copy(gt_x, nc, "gtx", &err) || !d_gty.alloc_copy(gt_y, nc, "gty", &err) || !d_gtz.alloc_copy(gt_z, nc, "gtz", &err) ||
        !d_q.alloc_copy(nullptr, np, "q", &err) || !d_ta.alloc_copy(nullptr, np, "ta", &err) || !d_tb.alloc_copy(nullptr, np, "tb", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    k_cht_anisotropic_interface_flux<<<(n_pairs + kRadBlock - 1) / kRadBlock, kRadBlock>>>(
        n_pairs, d_ccx.ptr, d_ccy.ptr, d_ccz.ptr, d_fcx.ptr, d_fcy.ptr, d_fcz.ptr,
        d_cA.ptr, d_cB.ptr, d_fa.ptr, d_fb.ptr, d_pa.ptr, d_prc.ptr, d_pnx.ptr, d_pny.ptr, d_pnz.ptr,
        d_kxx.ptr, d_kxy.ptr, d_kxz.ptr, d_kyy.ptr, d_kyz.ptr, d_kzz.ptr,
        d_t.ptr, d_gtx.ptr, d_gty.ptr, d_gtz.ptr, d_q.ptr, d_ta.ptr, d_tb.ptr
    );
    if (!cuda_check_last("k_cht_anisotropic_interface_flux", &err) ||
        !cuda_check_err(cudaMemcpy(q_ab_out, d_q.ptr, np * sizeof(double), cudaMemcpyDeviceToHost), "cp q", &err) ||
        !cuda_check_err(cudaMemcpy(tf_a_out, d_ta.ptr, np * sizeof(double), cudaMemcpyDeviceToHost), "cp ta", &err) ||
        !cuda_check_err(cudaMemcpy(tf_b_out, d_tb.ptr, np * sizeof(double), cudaMemcpyDeviceToHost), "cp tb", &err)) {
        return CFD_SOLVER_EXCEPTION_OR_OOM;
    }
    return CFD_SOLVER_OK;
}

int32_t verify_gpu_radiation_parity_impl(int32_t mode, double* max_err_out, double* cpu_ms_out, double* gpu_ms_out) {
    if (!max_err_out) return CFD_SOLVER_INVALID_ARGUMENT;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count <= 0) return CFD_SOLVER_EXCEPTION_OR_OOM;

    double worst_err = 0.0, tot_cpu_ms = 0.0, tot_gpu_ms = 0.0;

    // Mode 0: S2S Stack-BVH Raytracing on 3D unit cube + interior occluder baffle (7 quad surfaces)
    if (mode < 0 || mode == 0) {
        const double qverts[7][12] = {
            {0,0,0, 1,0,0, 1,1,0, 0,1,0}, {0,0,1, 0,1,1, 1,1,1, 1,0,1},
            {0,0,0, 0,0,1, 1,0,1, 1,0,0}, {0,1,0, 1,1,0, 1,1,1, 0,1,1},
            {0,0,0, 0,1,0, 0,1,1, 0,0,1}, {1,0,0, 1,0,1, 1,1,1, 1,1,0},
            {0.25,0.25,0.5, 0.75,0.25,0.5, 0.75,0.75,0.5, 0.25,0.75,0.5}
        };
        const double norms[7][3] = {{0,0,1},{0,0,-1},{0,1,0},{0,-1,0},{1,0,0},{-1,0,0},{0,0,1}};
        constexpr int32_t M = 7;
        std::vector<rad::S2STriangle> cpu_tris;
        std::vector<std::vector<rad::TriQPt>> surf_q(M);
        for (int32_t s = 0; s < M; ++s) {
            Vec3 v0{qverts[s][0], qverts[s][1], qverts[s][2]}, v1{qverts[s][3], qverts[s][4], qverts[s][5]};
            Vec3 v2{qverts[s][6], qverts[s][7], qverts[s][8]}, v3{qverts[s][9], qverts[s][10], qverts[s][11]};
            Vec3 n{norms[s][0], norms[s][1], norms[s][2]};
            for (int t = 0; t < 2; ++t) {
                Vec3 a = v0, b = (t == 0) ? v1 : v2, c = (t == 0) ? v2 : v3;
                rad::S2STriangle tr{a, b, c, n, (a + b + c) / 3.0, 0.5 * norm(cross_vec(b - a, c - a)), s};
                cpu_tris.push_back(tr);
                std::vector<rad::TriQPt> qtmp;
                rad::generate_tri_quad_pts(tr, 2, qtmp);
                surf_q[s].insert(surf_q[s].end(), qtmp.begin(), qtmp.end());
            }
        }
        rad::S2SBvh bvh;
        bvh.build(cpu_tris);
        auto tc0 = std::chrono::steady_clock::now();
        std::vector<double> g_cpu(M * M, 0.0);
        for (int32_t i = 0; i < M; ++i) {
            Vec3 ni{norms[i][0], norms[i][1], norms[i][2]};
            for (int32_t j = i + 1; j < M; ++j) {
                Vec3 nj{norms[j][0], norms[j][1], norms[j][2]};
                double acc = 0.0;
                for (const auto& pa : surf_q[i]) {
                    for (const auto& pb : surf_q[j]) {
                        Vec3 d = pb.pos - pa.pos; double r2 = norm2(d);
                        if (r2 < 1e-24) continue;
                        double r = std::sqrt(r2), ci = dot(ni, d) / r, cj = -dot(nj, d) / r;
                        if (ci <= 1e-12 || cj <= 1e-12) continue;
                        if (!bvh.occluded(pa.pos, pb.pos, i, j)) acc += pa.w * pb.w * (ci * cj) * kInvPi / r2;
                    }
                }
                g_cpu[i * M + j] = g_cpu[j * M + i] = acc;
            }
        }
        tot_cpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();

        std::vector<GpuBvhTriangle> gtris(cpu_tris.size());
        std::vector<int32_t> gtidx(cpu_tris.size());
        GpuBvhNode root{{0,0,0},{1,1,1},-1,-1,0,static_cast<int32_t>(cpu_tris.size())};
        for (size_t k = 0; k < cpu_tris.size(); ++k) {
            gtris[k] = {{cpu_tris[k].v0.x,cpu_tris[k].v0.y,cpu_tris[k].v0.z},
                        {cpu_tris[k].v1.x,cpu_tris[k].v1.y,cpu_tris[k].v1.z},
                        {cpu_tris[k].v2.x,cpu_tris[k].v2.y,cpu_tris[k].v2.z}, cpu_tris[k].surf_id, 0};
            gtidx[k] = static_cast<int32_t>(k);
        }
        std::vector<int32_t> qoff(M + 1, 0);
        std::vector<GpuQuadPt> gqpts;
        std::vector<double> nxyz(3 * M);
        for (int32_t s = 0; s < M; ++s) {
            nxyz[3 * s + 0] = norms[s][0]; nxyz[3 * s + 1] = norms[s][1]; nxyz[3 * s + 2] = norms[s][2];
            for (const auto& q : surf_q[s]) gqpts.push_back({q.pos.x, q.pos.y, q.pos.z, q.w});
            qoff[s + 1] = static_cast<int32_t>(gqpts.size());
        }
        std::vector<double> g_gpu(M * M, 0.0);
        auto tg0 = std::chrono::steady_clock::now();
        const int32_t rc = gpu_s2s_exchange_bvh_impl(M, 1, &root, static_cast<int32_t>(gtris.size()), gtris.data(),
                                                     gtidx.data(), qoff.data(), static_cast<int32_t>(gqpts.size()),
                                                     gqpts.data(), nxyz.data(), g_gpu.data());
        tot_gpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tg0).count();
        if (rc != CFD_SOLVER_OK) return rc;
        for (size_t k = 0; k < g_cpu.size(); ++k) worst_err = (std::max)(worst_err, std::abs(g_gpu[k] - g_cpu[k]));
    }

    // Mode 1: Wavefront-fvDOM S4 sweep parity on 6x6x6 3D hex mesh
    if (mode < 0 || mode == 1) {
        const int64_t n = 6, nc = n * n * n;
        const double h = 1.0 / n;
        auto cid = [&](int64_t i, int64_t j, int64_t k) { return (k * n + j) * n + i; };
        std::vector<double> cc(3 * nc), cv(nc, h * h * h), fc, fa;
        std::vector<int64_t> ow, nb; std::vector<int32_t> pidx;
        auto addf = [&](int64_t p, int64_t q, double x, double y, double z, double sx, double sy, double sz, int32_t pid) {
            ow.push_back(p); nb.push_back(q); fc.insert(fc.end(), {x,y,z}); fa.insert(fa.end(), {sx,sy,sz}); pidx.push_back(pid);
        };
        for (int64_t k = 0; k < n; ++k) for (int64_t j = 0; j < n; ++j) for (int64_t i = 0; i < n; ++i) {
            const int64_t p = cid(i, j, k); const double x = (i + 0.5) * h, y = (j + 0.5) * h, z = (k + 0.5) * h;
            cc[3 * p] = x; cc[3 * p + 1] = y; cc[3 * p + 2] = z;
            if (i + 1 < n) addf(p, cid(i+1,j,k), (i+1)*h, y, z, h*h,0,0,-1); else addf(p,-1, 1,y,z, h*h,0,0,0);
            if (i == 0) addf(p,-1, 0,y,z, -h*h,0,0,0);
            if (j + 1 < n) addf(p, cid(i,j+1,k), x, (j+1)*h, z, 0,h*h,0,-1); else addf(p,-1, x,1,z, 0,h*h,0,0);
            if (j == 0) addf(p,-1, x,0,z, 0,-h*h,0,0);
            if (k + 1 < n) addf(p, cid(i,j,k+1), x, y, (k+1)*h, 0,0,h*h,-1); else addf(p,-1, x,y,1, 0,0,h*h,0);
            if (k == 0) addf(p,-1, x,y,0, 0,0,-h*h,0);
        }
        const FvmMeshLayout mesh = build_fvm_mesh_layout(nc, static_cast<int64_t>(ow.size()), ow.data(), nb.data(),
                                                         cc.data(), cv.data(), fc.data(), fa.data(), pidx.data());
        const auto dirs = rad::build_sn_quadrature(4);
        const int32_t n_dir = static_cast<int32_t>(dirs.size());
        std::vector<double> dxyz(3 * n_dir), dw(n_dir);
        for (int32_t l = 0; l < n_dir; ++l) {
            dxyz[3*l] = dirs[l].dir.x; dxyz[3*l+1] = dirs[l].dir.y; dxyz[3*l+2] = dirs[l].dir.z; dw[l] = dirs[l].weight;
        }
        std::vector<int32_t> f2b(mesh.n_faces, -1);
        int32_t nbdy = 0;
        for (int64_t f = 0; f < mesh.n_faces; ++f) if (mesh.faces.neighbor[f] < 0) f2b[f] = nbdy++;
        std::vector<double> dout(nbdy * n_dir, 0.0), din(nbdy * n_dir, 0.0), iwall(nbdy * n_dir, 100.0);
        for (int64_t f = 0; f < mesh.n_faces; ++f) {
            if (f2b[f] < 0) continue;
            const Vec3 nf = mesh.farea(f) / (std::max)(mesh.faces.area_mag[f], 1e-30);
            for (int32_t l = 0; l < n_dir; ++l) {
                const double mu = dot(dirs[l].dir, nf);
                dout[f2b[f] * n_dir + l] = (mu > 0.0) ? dirs[l].weight * mu : 0.0;
                din[f2b[f] * n_dir + l] = (mu < 0.0) ? dirs[l].weight * mu : 0.0;
            }
        }
        std::vector<int32_t> lptr_all, loff(n_dir + 1, 0), lcells_all(n_dir * nc);
        for (int32_t l = 0; l < n_dir; ++l) {
            std::vector<int32_t> indeg(nc, 0), cur;
            for (int64_t f = 0; f < mesh.n_faces; ++f) {
                if (mesh.faces.neighbor[f] < 0) continue;
                const double fl = dot(dirs[l].dir, mesh.farea(f));
                if (fl > 0.0) ++indeg[mesh.faces.neighbor[f]]; else if (fl < 0.0) ++indeg[mesh.faces.owner[f]];
            }
            for (int64_t c = 0; c < nc; ++c) if (indeg[c] == 0) cur.push_back(static_cast<int32_t>(c));
            int32_t pos = 0;
            lptr_all.push_back(0);
            while (!cur.empty()) {
                std::vector<int32_t> nxt;
                for (int32_t c : cur) {
                    lcells_all[l * nc + pos++] = c;
                    int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(c, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const int64_t f = mesh.cell_faces.faces[k];
                        if (mesh.faces.neighbor[f] < 0) continue;
                        const double fl = static_cast<double>(mesh.cell_faces.signs[k]) * dot(dirs[l].dir, mesh.farea(f));
                        if (fl > 0.0) {
                            const int64_t oth = (mesh.faces.owner[f] == c) ? mesh.faces.neighbor[f] : mesh.faces.owner[f];
                            if (--indeg[oth] == 0) nxt.push_back(static_cast<int32_t>(oth));
                        }
                    }
                }
                lptr_all.push_back(pos);
                cur = std::move(nxt);
            }
            loff[l + 1] = static_cast<int32_t>(lptr_all.size());
        }
        std::vector<double> ab(nc, 0.8), ib(nc, 250.0), gb(nc, 900.0);
        const double sig_s = 0.2;
        std::vector<double> i_cpu(n_dir * nc, 0.0), i_gpu(n_dir * nc, 0.0);
        auto tc0 = std::chrono::steady_clock::now();
        for (int32_t l = 0; l < n_dir; ++l) {
            const int32_t lp0 = loff[l], n_lv = loff[l + 1] - lp0 - 1;
            double* il = i_cpu.data() + l * nc;
            for (int32_t lv = 0; lv < n_lv; ++lv) {
                for (int32_t idx = lptr_all[lp0 + lv]; idx < lptr_all[lp0 + lv + 1]; ++idx) {
                    const int32_t c = lcells_all[l * nc + idx];
                    const double V = mesh.volume[c];
                    double diag = (ab[c] + sig_s) * V, rhs = (ab[c] * ib[c] + sig_s * gb[c] * kInvFourPi) * V;
                    int64_t r0 = 0, r1 = 0; mesh.cell_faces.row_bounds(c, r0, r1);
                    for (int64_t k = r0; k < r1; ++k) {
                        const int64_t f = mesh.cell_faces.faces[k];
                        const int32_t bi = f2b[f];
                        if (bi >= 0) {
                            diag += mesh.faces.area_mag[f] * (dout[bi * n_dir + l] / dw[l]);
                            rhs += mesh.faces.area_mag[f] * ((-din[bi * n_dir + l]) / dw[l]) * iwall[bi * n_dir + l];
                        } else {
                            const int64_t oth = (mesh.faces.owner[f] == c) ? mesh.faces.neighbor[f] : mesh.faces.owner[f];
                            const double fl = static_cast<double>(mesh.cell_faces.signs[k]) * dot(dirs[l].dir, mesh.farea(f));
                            if (fl >= 0.0) diag += fl; else rhs += (-fl) * il[oth];
                        }
                    }
                    il[c] = rhs / diag;
                }
            }
        }
        tot_cpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();
        auto tg0 = std::chrono::steady_clock::now();
        const int32_t rc = gpu_fvdom_wavefront_band_impl(mesh, n_dir, dxyz.data(), dw.data(), lptr_all.data(),
            loff.data(), lcells_all.data(), f2b.data(), nbdy, dout.data(), din.data(), iwall.data(),
            ab.data(), sig_s, ib.data(), gb.data(), i_gpu.data());
        tot_gpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tg0).count();
        if (rc != CFD_SOLVER_OK) return rc;
        for (size_t k = 0; k < i_cpu.size(); ++k) {
            worst_err = (std::max)(worst_err, std::abs(i_gpu[k] - i_cpu[k]) / (std::max)(1.0, std::abs(i_cpu[k])));
        }
    }

    // Mode 2: P1 Newton-Patankar T^4 parity on 1024 cells
    if (mode < 0 || mode == 2) {
        constexpr int32_t N = 1024;
        std::vector<int32_t> reg(N, 0);
        std::vector<double> vol(N, 1e-4), a(N, 1.2), g(N, 5e4), t(N);
        for (int32_t i = 0; i < N; ++i) t[i] = 400.0 + 0.5 * i;
        std::vector<double> rd_cpu(N), rr_cpu(N), rd_gpu(N), rr_gpu(N);
        auto tc0 = std::chrono::steady_clock::now();
        for (int32_t i = 0; i < N; ++i) {
            const double T3 = t[i] * t[i] * t[i];
            rd_cpu[i] = 16.0 * a[i] * kSigmaSB * T3 * vol[i];
            rr_cpu[i] = a[i] * (g[i] + 12.0 * kSigmaSB * T3 * t[i]) * vol[i];
        }
        tot_cpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();
        auto tg0 = std::chrono::steady_clock::now();
        const int32_t rc = gpu_p1_newton_patankar_impl(N, reg.data(), vol.data(), a.data(), g.data(), t.data(), 1.0, rd_gpu.data(), rr_gpu.data());
        tot_gpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tg0).count();
        if (rc != CFD_SOLVER_OK) return rc;
        for (int32_t i = 0; i < N; ++i) {
            worst_err = (std::max)(worst_err, std::abs(rd_gpu[i] - rd_cpu[i]) / (std::max)(1.0, std::abs(rd_cpu[i])));
            worst_err = (std::max)(worst_err, std::abs(rr_gpu[i] - rr_cpu[i]) / (std::max)(1.0, std::abs(rr_cpu[i])));
        }
    }

    // Mode 3: Anisotropic 3x3 SPD tensor CHT + R_contact parity on 128 pairs
    if (mode < 0 || mode == 3) {
        constexpr int32_t NP = 128;
        std::vector<double> ccx(2*NP), ccy(2*NP, 0.0), ccz(2*NP, 0.0), fcx(NP, 0.0), fcy(NP, 0.0), fcz(NP, 0.0);
        std::vector<int32_t> cA(NP), cB(NP), fa(NP), fb(NP);
        std::vector<double> pa(NP, 0.02), rc_v(NP, 1e-3), nx(NP, 1.0), ny(NP, 0.0), nz(NP, 0.0);
        std::vector<double> kxx(2*NP, 12.0), kxy(2*NP, 3.5), kxz(2*NP, 0.0), kyy(2*NP, 8.0), kyz(2*NP, 0.0), kzz(2*NP, 5.0);
        std::vector<double> tc(2*NP), gtx(2*NP, 25.0), gty(2*NP, -14.0), gtz(2*NP, 0.0);
        for (int32_t p = 0; p < NP; ++p) {
            cA[p] = 2*p; cB[p] = 2*p + 1; fa[p] = p; fb[p] = p;
            ccx[2*p] = -0.05; ccx[2*p+1] = 0.05; tc[2*p] = 450.0 + p; tc[2*p+1] = 320.0 + 0.5 * p;
        }
        std::vector<double> q_c(NP), ta_c(NP), tb_c(NP), q_g(NP), ta_g(NP), tb_g(NP);
        auto tc0 = std::chrono::steady_clock::now();
        for (int32_t p = 0; p < NP; ++p) {
            const int32_t a = cA[p], b = cB[p];
            const double dAx = fcx[p] - ccx[a], dBx = fcx[p] - ccx[b];
            const double sxA = pa[p] * kxx[a], syA = pa[p] * kxy[a], DA = (sxA * dAx) / (dAx * dAx);
            const double sxB = -pa[p] * kxx[b], syB = -pa[p] * kxy[b], DB = (sxB * dBx) / (dBx * dBx);
            const double nonA = gty[a] * syA, nonB = gty[b] * syB;
            const double U = 1.0 / (rc_v[p] / pa[p] + 1.0 / DA + 1.0 / DB);
            q_c[p] = U * (tc[a] - tc[b] - nonA / DA + nonB / DB);
            ta_c[p] = tc[a] - (q_c[p] + nonA) / DA;
            tb_c[p] = tc[b] + (q_c[p] - nonB) / DB;
        }
        tot_cpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();
        auto tg0 = std::chrono::steady_clock::now();
        const int32_t rc = gpu_cht_interface_flux_impl(NP, ccx.data(), ccy.data(), ccz.data(), fcx.data(), fcy.data(), fcz.data(),
            cA.data(), cB.data(), fa.data(), fb.data(), pa.data(), rc_v.data(), nx.data(), ny.data(), nz.data(),
            kxx.data(), kxy.data(), kxz.data(), kyy.data(), kyz.data(), kzz.data(), tc.data(), gtx.data(), gty.data(), gtz.data(),
            q_g.data(), ta_g.data(), tb_g.data());
        tot_gpu_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tg0).count();
        if (rc != CFD_SOLVER_OK) return rc;
        for (int32_t p = 0; p < NP; ++p) {
            worst_err = (std::max)(worst_err, std::abs(q_g[p] - q_c[p]) / (std::max)(1.0, std::abs(q_c[p])));
            worst_err = (std::max)(worst_err, std::abs(ta_g[p] - ta_c[p]) / (std::max)(1.0, std::abs(ta_c[p])));
            worst_err = (std::max)(worst_err, std::abs(tb_g[p] - tb_c[p]) / (std::max)(1.0, std::abs(tb_c[p])));
        }
    }

    *max_err_out = worst_err;
    if (cpu_ms_out) *cpu_ms_out = tot_cpu_ms;
    if (gpu_ms_out) *gpu_ms_out = tot_gpu_ms;
    return CFD_SOLVER_OK;
}

} // namespace cfd_solver
