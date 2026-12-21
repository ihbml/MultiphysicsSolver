#include "hexcore_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd::hexcore {

int32_t passComputeGeometryAndSplitWarped(HexcoreState& st) {
  const int64_t n_active_cells = st.n_active_cells;
  const int64_t orig_n_faces = st.faces.size();

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t f = 0; f < orig_n_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const int64_t* fnodes = st.faces.face_nodes(fs);
    const size_t nv = st.faces.face_nv(fs);
    auto [normal, centre] = computePolygonNormalAndCentroid(fnodes, nv, st.node_coords);
    st.faces.normal_owner[fs] = normal;
    st.faces.centre[fs] = centre;
    if (isFaceFolded(fnodes, nv, st.node_coords, normal)) {
      st.faces.flags[fs] |= kFlagFolded;
    } else {
      st.faces.flags[fs] &= static_cast<uint8_t>(~kFlagFolded);
    }
  }

  // Compute pre-split cell centroids for quality-aware diagonal selection
  st.cell_cents.assign(static_cast<size_t>(n_active_cells), Vec3(0, 0, 0));
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t c = 0; c < n_active_cells; ++c) {
    const int64_t f_beg = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t f_end = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    if (f_end <= f_beg) continue;
    Vec3 c_approx(0, 0, 0);
    for (int64_t ci = f_beg; ci < f_end; ++ci) {
      c_approx += st.faces.centre[static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)])];
    }
    c_approx /= static_cast<double>(f_end - f_beg);
    double v_sum = 0.0;
    Vec3 m_sum(0, 0, 0);
    for (int64_t ci = f_beg; ci < f_end; ++ci) {
      const size_t f_idx = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
      const double sign = (st.faces.owner[f_idx] == c) ? 1.0 : -1.0;
      const Vec3& fc = st.faces.centre[f_idx];
      const double pv = dot(fc - c_approx, st.faces.normal_owner[f_idx] * sign) / 3.0;
      v_sum += pv;
      m_sum += (fc * 0.75 + c_approx * 0.25) * pv;
    }
    st.cell_cents[static_cast<size_t>(c)] = (std::abs(v_sum) > 1e-30) ? (m_sum / v_sum) : c_approx;
  }

  // Split non-planar / warped or folded polygonal faces (nv >= 4) into strictly planar triangles
  bool any_split = false;
  std::vector<std::array<int64_t, 3>> ear_tris;
  for (int64_t f = 0; f < orig_n_faces; ++f) {
    const size_t fs = static_cast<size_t>(f);
    const size_t nv = st.faces.face_nv(fs);
    if (nv < 4) continue;
    const Vec3 fn = st.faces.normal_owner[fs];
    const Vec3 fc = st.faces.centre[fs];
    const double area = fn.norm();
    if (area <= 1e-30) continue;
    const Vec3 unit_n = fn / area;
    const int64_t* fnodes = st.faces.face_nodes(fs);
    double max_dev = 0.0;
    for (size_t k = 0; k < nv; ++k) {
      max_dev = std::max(max_dev, std::abs(dot(st.node_coords[static_cast<size_t>(fnodes[k])] - fc, unit_n)));
    }
    const bool is_folded = (st.faces.flags[fs] & kFlagFolded) != 0;
    if (!is_folded && max_dev <= 1e-11 * std::sqrt(area)) {
      continue;
    }

    any_split = true;
    const int64_t orig_owner = st.faces.owner[fs];
    const int64_t orig_neighbour = st.faces.neighbour[fs];
    const PatchId orig_pid = st.faces.patch_id[fs];
    const uint8_t orig_fl = static_cast<uint8_t>(st.faces.flags[fs] & ~kFlagFolded);

    // Copy original face nodes before append_face potentially reallocates st.faces.node_ids
    std::array<int64_t, 16> stack_nodes;
    std::vector<int64_t> heap_nodes;
    const int64_t* orig_nodes_ptr = nullptr;
    if (nv <= stack_nodes.size()) {
      for (size_t k = 0; k < nv; ++k) stack_nodes[k] = fnodes[k];
      orig_nodes_ptr = stack_nodes.data();
    } else {
      heap_nodes.assign(fnodes, fnodes + nv);
      orig_nodes_ptr = heap_nodes.data();
    }

    // Mark original warped face dead; append strictly planar triangles
    st.faces.owner[fs] = -1;
    st.faces.neighbour[fs] = -1;

    auto append_tri = [&](int64_t a, int64_t b, int64_t c) {
      const Vec3& pa = st.node_coords[static_cast<size_t>(a)];
      const Vec3& pb = st.node_coords[static_cast<size_t>(b)];
      const Vec3& pc = st.node_coords[static_cast<size_t>(c)];
      const Vec3 tri_n = cross(pb - pa, pc - pa) * 0.5;
      const Vec3 tri_c = (pa + pb + pc) / 3.0;
      const int64_t tri[3] = {a, b, c};
      st.faces.append_face(tri, 3, orig_owner, orig_neighbour, orig_pid, orig_fl, tri_n, tri_c);
    };

    const bool has_o = (orig_owner >= 0 && orig_owner < n_active_cells);
    const bool has_nb = (orig_neighbour >= 0 && orig_neighbour < n_active_cells);
    const Vec3 c_o = has_o ? st.cell_cents[static_cast<size_t>(orig_owner)] : Vec3(0, 0, 0);
    const Vec3 c_nb = has_nb ? st.cell_cents[static_cast<size_t>(orig_neighbour)] : Vec3(0, 0, 0);

    if (nv == 4) {
      const int64_t n0 = orig_nodes_ptr[0];
      const int64_t n1 = orig_nodes_ptr[1];
      const int64_t n2 = orig_nodes_ptr[2];
      const int64_t n3 = orig_nodes_ptr[3];
      const QuadSplitChoice choice = chooseBestQuadDiagonal(
          st.node_coords[static_cast<size_t>(n0)],
          st.node_coords[static_cast<size_t>(n1)],
          st.node_coords[static_cast<size_t>(n2)],
          st.node_coords[static_cast<size_t>(n3)],
          unit_n, has_o, c_o, has_nb, c_nb);
      if (choice.split_13) {
        append_tri(n1, n2, n3);
        append_tri(n1, n3, n0);
      } else {
        append_tri(n0, n1, n2);
        append_tri(n0, n2, n3);
      }
    } else {
      bool fan_ok = true;
      double fan_min_q = 1.0;
      double fan_min_oq = 1.0;
      for (size_t i = 0; i < nv; ++i) {
        const Vec3& pa = st.node_coords[static_cast<size_t>(orig_nodes_ptr[i])];
        const Vec3& pb = st.node_coords[static_cast<size_t>(orig_nodes_ptr[(i + 1) % nv])];
        const Vec3 tn = cross(pb - pa, fc - pa) * 0.5;
        if (dot(tn, unit_n) <= 1e-14 * area) {
          fan_ok = false;
          break;
        }
        const double ak = tn.norm();
        fan_min_q = std::min(fan_min_q, triMeanRatioQuality(pa, pb, fc));
        if (ak > 1e-30) {
          const Vec3 nk = tn / ak;
          const Vec3 tc = (pa + pb + fc) / 3.0;
          if (has_o) {
            const Vec3 eo = tc - c_o;
            const double el = eo.norm();
            if (el > 1e-30) fan_min_oq = std::min(fan_min_oq, dot(nk, eo) / el);
          }
          if (has_nb) {
            const Vec3 en = tc - c_nb;
            const double el = en.norm();
            if (el > 1e-30) fan_min_oq = std::min(fan_min_oq, dot(-nk, en) / el);
          }
        }
      }

      bool use_ear = false;
      if (!fan_ok || nv <= 6) {
        if (earClipPolygonProjected(orig_nodes_ptr, nv, st.node_coords, unit_n, ear_tris)) {
          if (!fan_ok) {
            use_ear = true;
          } else {
            double ear_min_q = 1.0;
            double ear_min_oq = 1.0;
            for (const auto& t : ear_tris) {
              const Vec3& pa = st.node_coords[static_cast<size_t>(t[0])];
              const Vec3& pb = st.node_coords[static_cast<size_t>(t[1])];
              const Vec3& pc = st.node_coords[static_cast<size_t>(t[2])];
              ear_min_q = std::min(ear_min_q, triMeanRatioQuality(pa, pb, pc));
              const Vec3 tn = cross(pb - pa, pc - pa) * 0.5;
              const double ak = tn.norm();
              if (ak > 1e-30) {
                const Vec3 nk = tn / ak;
                const Vec3 tc = (pa + pb + pc) / 3.0;
                if (has_o) {
                  const Vec3 eo = tc - c_o;
                  const double el = eo.norm();
                  if (el > 1e-30) ear_min_oq = std::min(ear_min_oq, dot(nk, eo) / el);
                }
                if (has_nb) {
                  const Vec3 en = tc - c_nb;
                  const double el = en.norm();
                  if (el > 1e-30) ear_min_oq = std::min(ear_min_oq, dot(-nk, en) / el);
                }
              }
            }
            use_ear = (ear_min_oq + 0.15 * ear_min_q) >= (fan_min_oq + 0.15 * fan_min_q) - 1e-8;
          }
        }
      }

      if (use_ear) {
        for (const auto& t : ear_tris) {
          append_tri(t[0], t[1], t[2]);
        }
      } else {
        const int64_t c_vid = static_cast<int64_t>(st.node_coords.size());
        st.node_coords.push_back(fc);
        for (size_t i = 0; i < nv; ++i) {
          append_tri(orig_nodes_ptr[i], orig_nodes_ptr[(i + 1) % nv], c_vid);
        }
      }
    }

    if (orig_owner >= 0) st.cell_types[static_cast<size_t>(orig_owner)] = CellType::POLYHEDRON;
    if (orig_neighbour >= 0) st.cell_types[static_cast<size_t>(orig_neighbour)] = CellType::POLYHEDRON;
  }

  if (any_split) {
    rebuildCellToFacesCSR(st);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t c = 0; c < n_active_cells; ++c) {
    const int64_t f_beg = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t f_end = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    if (f_end > f_beg) {
      Vec3 c_approx(0, 0, 0);
      for (int64_t ci = f_beg; ci < f_end; ++ci) {
        const size_t f_idx = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
        c_approx += st.faces.centre[f_idx];
      }
      st.cell_approx_center[static_cast<size_t>(c)] = c_approx / static_cast<double>(f_end - f_beg);
    }
  }

  st.cell_vols.assign(static_cast<size_t>(n_active_cells), 0.0);
  st.cell_cents.assign(static_cast<size_t>(n_active_cells), Vec3(0, 0, 0));

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int64_t c = 0; c < n_active_cells; ++c) {
    const Vec3 c_approx = st.cell_approx_center[static_cast<size_t>(c)];
    double vol_sum = 0.0;
    Vec3 cent_sum(0, 0, 0);

    const int64_t f_beg = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t f_end = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    for (int64_t ci = f_beg; ci < f_end; ++ci) {
      const size_t f_idx = static_cast<size_t>(st.cell_face_ids[static_cast<size_t>(ci)]);
      const double sign = (st.faces.owner[f_idx] == c) ? 1.0 : -1.0;
      const int64_t* fnodes = st.faces.face_nodes(f_idx);
      const size_t nv = st.faces.face_nv(f_idx);
      if (nv >= 3) {
        Vec3 c_avg(0, 0, 0);
        for (size_t k = 0; k < nv; ++k) {
          c_avg += st.node_coords[static_cast<size_t>(fnodes[k])];
        }
        c_avg /= static_cast<double>(nv);
        for (size_t k = 0; k < nv; ++k) {
          const Vec3& p_a = st.node_coords[static_cast<size_t>(fnodes[k])];
          const Vec3& p_b = st.node_coords[static_cast<size_t>(fnodes[(k + 1) % nv])];
          const Vec3 tri_s = cross(p_a - c_avg, p_b - c_avg) * (0.5 * sign);
          const Vec3 tri_c = (c_avg + p_a + p_b) / 3.0;
          const double pyr_vol = dot(tri_c - c_approx, tri_s) / 3.0;
          vol_sum += pyr_vol;
          const Vec3 pyr_c = tri_c * 0.75 + c_approx * 0.25;
          cent_sum += pyr_c * pyr_vol;
        }
      } else {
        const Vec3 sf_out = st.faces.normal_owner[f_idx] * sign;
        const Vec3& fc = st.faces.centre[f_idx];
        const double pyr_vol = dot(fc - c_approx, sf_out) / 3.0;
        vol_sum += pyr_vol;
        const Vec3 pyr_c = fc * 0.75 + c_approx * 0.25;
        cent_sum += pyr_c * pyr_vol;
      }
    }

    st.cell_vols[static_cast<size_t>(c)] = vol_sum;
    if (std::abs(vol_sum) > 1e-30) {
      st.cell_cents[static_cast<size_t>(c)] = cent_sum / vol_sum;
    } else {
      st.cell_cents[static_cast<size_t>(c)] = c_approx;
      st.cell_vols[static_cast<size_t>(c)] = 0.0;
    }
  }

  return 0;
}

}  // namespace cfd::hexcore
