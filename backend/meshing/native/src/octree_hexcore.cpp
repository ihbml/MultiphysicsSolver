#include "hexcore_state.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#endif

namespace cfd {

namespace hexcore {

namespace {

bool readProfileEnv() noexcept {
#ifdef _MSC_VER
  char* val = nullptr;
  size_t len = 0;
  if (_dupenv_s(&val, &len, "CFD_MESHER_PROFILE") == 0 && val != nullptr) {
    const bool on = (val[0] == '1' && val[1] == '\0');
    std::free(val);
    return on;
  }
  return false;
#else
  const char* val = std::getenv("CFD_MESHER_PROFILE");
  return (val != nullptr && val[0] == '1' && val[1] == '\0');
#endif
}

double currentRssMb() noexcept {
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS pmc{};
  pmc.cb = sizeof(pmc);
  if (K32GetProcessMemoryInfo(GetCurrentProcess(), &pmc, pmc.cb)) {
    return static_cast<double>(pmc.WorkingSetSize) / (1024.0 * 1024.0);
  }
#endif
  return 0.0;
}

double peakRssMb() noexcept {
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS pmc{};
  pmc.cb = sizeof(pmc);
  if (K32GetProcessMemoryInfo(GetCurrentProcess(), &pmc, pmc.cb)) {
    return static_cast<double>(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
  }
#endif
  return 0.0;
}

}  // namespace

void rebuildCellToFacesCSR(HexcoreState& st) {
  const int64_t n_cells = st.n_active_cells;
  const int64_t n_faces = st.faces.size();
  st.cell_face_offsets.assign(static_cast<size_t>(n_cells) + 1, 0);
  if (n_cells <= 0 || n_faces <= 0) {
    st.cell_face_ids.clear();
    return;
  }

#ifdef _OPENMP
  const bool use_parallel = (n_faces >= 32768 && omp_get_max_threads() > 1);
#else
  const bool use_parallel = false;
#endif

  if (!use_parallel) {
    for (int64_t f = 0; f < n_faces; ++f) {
      const size_t fs = static_cast<size_t>(f);
      const int64_t o = st.faces.owner[fs];
      const int64_t nb = st.faces.neighbour[fs];
      if (o >= 0 && o < n_cells) ++st.cell_face_offsets[static_cast<size_t>(o) + 1];
      if (nb >= 0 && nb < n_cells) ++st.cell_face_offsets[static_cast<size_t>(nb) + 1];
    }
    for (int64_t c = 0; c < n_cells; ++c) {
      st.cell_face_offsets[static_cast<size_t>(c + 1)] += st.cell_face_offsets[static_cast<size_t>(c)];
    }
    st.cell_face_ids.resize(static_cast<size_t>(st.cell_face_offsets[static_cast<size_t>(n_cells)]));
    std::vector<int64_t> cursor(
        st.cell_face_offsets.begin(),
        st.cell_face_offsets.begin() + static_cast<size_t>(n_cells));
    for (int64_t f = 0; f < n_faces; ++f) {
      const size_t fs = static_cast<size_t>(f);
      const int64_t o = st.faces.owner[fs];
      const int64_t nb = st.faces.neighbour[fs];
      if (o >= 0 && o < n_cells) st.cell_face_ids[static_cast<size_t>(cursor[static_cast<size_t>(o)]++)] = f;
      if (nb >= 0 && nb < n_cells) st.cell_face_ids[static_cast<size_t>(cursor[static_cast<size_t>(nb)]++)] = f;
    }
    return;
  }

#ifdef _OPENMP
  std::atomic<bool> omp_failed{false};
#pragma omp parallel
  {
    try {
#pragma omp for schedule(static)
      for (int64_t f = 0; f < n_faces; ++f) {
        const size_t fs = static_cast<size_t>(f);
        const int64_t o = st.faces.owner[fs];
        const int64_t nb = st.faces.neighbour[fs];
        if (o >= 0 && o < n_cells) {
          std::atomic_ref<int64_t>(st.cell_face_offsets[static_cast<size_t>(o) + 1]).fetch_add(1, std::memory_order_relaxed);
        }
        if (nb >= 0 && nb < n_cells) {
          std::atomic_ref<int64_t>(st.cell_face_offsets[static_cast<size_t>(nb) + 1]).fetch_add(1, std::memory_order_relaxed);
        }
      }
    } catch (...) {
      omp_failed.store(true, std::memory_order_relaxed);
    }
  }
  if (omp_failed.load(std::memory_order_relaxed)) {
    throw std::runtime_error("rebuildCellToFacesCSR count failed");
  }
  for (int64_t c = 0; c < n_cells; ++c) {
    st.cell_face_offsets[static_cast<size_t>(c + 1)] += st.cell_face_offsets[static_cast<size_t>(c)];
  }
  st.cell_face_ids.resize(static_cast<size_t>(st.cell_face_offsets[static_cast<size_t>(n_cells)]));
  std::vector<int64_t> cursor(
      st.cell_face_offsets.begin(),
      st.cell_face_offsets.begin() + static_cast<size_t>(n_cells));

#pragma omp parallel
  {
    try {
#pragma omp for schedule(static)
      for (int64_t f = 0; f < n_faces; ++f) {
        const size_t fs = static_cast<size_t>(f);
        const int64_t o = st.faces.owner[fs];
        const int64_t nb = st.faces.neighbour[fs];
        if (o >= 0 && o < n_cells) {
          const int64_t pos = std::atomic_ref<int64_t>(cursor[static_cast<size_t>(o)]).fetch_add(1, std::memory_order_relaxed);
          st.cell_face_ids[static_cast<size_t>(pos)] = f;
        }
        if (nb >= 0 && nb < n_cells) {
          const int64_t pos = std::atomic_ref<int64_t>(cursor[static_cast<size_t>(nb)]).fetch_add(1, std::memory_order_relaxed);
          st.cell_face_ids[static_cast<size_t>(pos)] = f;
        }
      }
    } catch (...) {
      omp_failed.store(true, std::memory_order_relaxed);
    }
  }
  std::vector<int64_t>().swap(cursor);

#pragma omp parallel for schedule(static)
  for (int64_t c = 0; c < n_cells; ++c) {
    const int64_t beg = st.cell_face_offsets[static_cast<size_t>(c)];
    const int64_t end = st.cell_face_offsets[static_cast<size_t>(c) + 1];
    if (end - beg > 1) {
      std::sort(st.cell_face_ids.begin() + beg, st.cell_face_ids.begin() + end);
    }
  }
#endif
}

}  // namespace hexcore

int32_t OctreeHexcore::generate(
    NativeMeshData& mesh,
    const double* surf_points,
    int64_t n_points,
    const int32_t* surf_faces,
    int64_t n_faces,
    const double* farfield_bbox,
    const OctreeOptions& options
) {
  if (!surf_points || !surf_faces || n_points <= 0 || n_faces <= 0 || options.h0 <= 0.0) {
    return -1;
  }

  mesh.clear();

  const bool profile = hexcore::readProfileEnv();
  const auto t_total = profile ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
  auto run_pass = [&](const char* name, auto&& fn) -> int32_t {
    if (!profile) return fn();
    const auto t0 = std::chrono::steady_clock::now();
    const int32_t rc = fn();
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr, "[mesher-profile] %-28s %8.2f ms | rss=%7.1f MB | peak=%7.1f MB | rc=%d\n",
                 name, ms, hexcore::currentRssMb(), hexcore::peakRssMb(), rc);
    return rc;
  };

  hexcore::HexcoreState st;
  st.options = options;

  int32_t rc = run_pass("1_setup_and_root_grid", [&] {
    return hexcore::passSetupAndRootGrid(st, surf_points, n_points, surf_faces, n_faces, farfield_bbox);
  });
  if (rc != 0) return rc;

  rc = run_pass("2_refine_and_balance", [&] { return hexcore::passRefineAndBalance(st); });
  if (rc != 0) return rc;

  rc = run_pass("3_classify_leaves", [&] {
    return hexcore::passClassifyLeaves(st, surf_points, n_points, surf_faces, n_faces);
  });
  if (rc != 0) return rc;

  rc = run_pass("4_faces_and_vertices", [&] { return hexcore::passExtractFacesAndVertices(st); });
  if (rc != 0) return rc;

  rc = run_pass("5_snap_wall_vertices", [&] { return hexcore::passSnapWallVertices(st); });
  if (rc != 0) return rc;

  rc = run_pass("6_geometry_and_split", [&] { return hexcore::passComputeGeometryAndSplitWarped(st); });
  if (rc != 0) return rc;

  rc = run_pass("7_merge_small_cells", [&] { return hexcore::passMergeSmallCells(st); });
  if (rc != 0) return rc;

  rc = run_pass("8_dedup_and_rcm", [&] { return hexcore::passDeduplicateAndRcm(st); });
  if (rc != 0) return rc;

  rc = run_pass("9_assemble_output", [&] { return hexcore::passAssembleOutput(st, mesh); });
  if (rc != 0) return rc;

  if (profile) {
    const double total_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_total).count();
    std::fprintf(stderr, "[mesher-profile] %-28s %8.2f ms | cells=%lld | faces=%lld | pts=%lld | peak=%7.1f MB\n",
                 "TOTAL", total_ms, static_cast<long long>(st.final_n_cells),
                 static_cast<long long>(st.total_faces),
                 static_cast<long long>(mesh.points.size() / 3), hexcore::peakRssMb());
  }

  return 0;
}

}  // namespace cfd
