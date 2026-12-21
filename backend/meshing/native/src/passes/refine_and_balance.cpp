#include "hexcore_state.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd::hexcore {

int32_t passRefineAndBalance(HexcoreState& st) {
  std::vector<int64_t> frontier(st.n_root);
  for (size_t i = 0; i < st.n_root; ++i) frontier[i] = static_cast<int64_t>(i);

  const double band_factor =
      0.75 + 0.15 * std::clamp(0.25 - st.options.alpha_curv, 0.0, 0.25)
           + 0.15 * std::clamp(0.25 - st.options.beta_prox, 0.0, 0.25);

  for (int32_t pass = 0; pass < st.effective_max_depth; ++pass) {
    const size_t n_eval = frontier.size();
    if (n_eval == 0) break;

    std::vector<uint8_t> should_split(n_eval, 0);
    std::atomic<bool> omp_failed{false};

#ifdef _OPENMP
#pragma omp parallel
    {
      try {
        int32_t prev_facet = -1;
#pragma omp for schedule(dynamic, 128)
        for (int64_t k = 0; k < static_cast<int64_t>(n_eval); ++k) {
          if (omp_failed.load(std::memory_order_relaxed)) continue;
          const OctreeNode& node = st.nodes[static_cast<size_t>(frontier[static_cast<size_t>(k)])];
          const Vec3 nsz = node.size();
          const double max_edge = std::max({nsz.x, nsz.y, nsz.z});
          if (st.options.h_min > 0.0 && max_edge * 0.5 < 0.48 * st.options.h_min) {
            continue;
          }
          const double cap = band_factor * nsz.norm();
          if (st.sdf->evaluate_point_unsigned_capped(node.center(), cap, prev_facet) <= cap) {
            should_split[static_cast<size_t>(k)] = 1;
          }
        }
      } catch (...) {
        omp_failed.store(true, std::memory_order_relaxed);
      }
    }
#else
    int32_t prev_facet = -1;
    for (size_t k = 0; k < n_eval; ++k) {
      const OctreeNode& node = st.nodes[static_cast<size_t>(frontier[k])];
      const Vec3 nsz = node.size();
      const double max_edge = std::max({nsz.x, nsz.y, nsz.z});
      if (st.options.h_min > 0.0 && max_edge * 0.5 < 0.48 * st.options.h_min) {
        continue;
      }
      const double cap = band_factor * nsz.norm();
      if (st.sdf->evaluate_point_unsigned_capped(node.center(), cap, prev_facet) <= cap) {
        should_split[k] = 1;
      }
    }
#endif
    if (omp_failed.load(std::memory_order_relaxed)) {
      return -12;
    }

    size_t n_split = 0;
    for (size_t k = 0; k < n_eval; ++k) n_split += should_split[k];
    std::vector<int64_t> split_ids;
    split_ids.reserve(n_split);
    for (size_t k = 0; k < n_eval; ++k) {
      if (should_split[k]) split_ids.push_back(frontier[k]);
    }
    std::vector<uint8_t>().swap(should_split);

    std::vector<int64_t> next_frontier;
    if (!st.subdivideBatch(split_ids, next_frontier)) {
      return -12;
    }
    frontier.swap(next_frontier);
  }
  std::vector<int64_t>().swap(frontier);

  int max_threads = 1;
#ifdef _OPENMP
  max_threads = std::max(1, omp_get_max_threads());
#endif
  st.max_threads = max_threads;

  // Only leaves with level >= 2 can violate 2:1 balance (lev_a - lev_nb > 1 requires lev_a >= 2).
  // After iteration 1, only newly created children can introduce new violations.
  std::vector<int64_t> check_frontier;
  {
    const size_t n_nodes = st.nodes.size();
    size_t n_deep = 0;
    for (size_t i = 0; i < n_nodes; ++i) {
      if (st.nodes[i].is_leaf && st.nodes[i].level >= 2) ++n_deep;
    }
    check_frontier.reserve(n_deep);
    for (size_t i = 0; i < n_nodes; ++i) {
      if (st.nodes[i].is_leaf && st.nodes[i].level >= 2) check_frontier.push_back(static_cast<int64_t>(i));
    }
  }

  int balance_iterations = 0;
  bool converged = false;
  while (balance_iterations < 32) {
    ++balance_iterations;
    if (check_frontier.empty()) {
      converged = true;
      break;
    }

    std::vector<std::vector<int64_t>> thread_splits(static_cast<size_t>(max_threads));
    std::atomic<bool> omp_failed{false};

#ifdef _OPENMP
#pragma omp parallel
    {
      try {
        const int tid = omp_get_thread_num();
        auto& local_splits = thread_splits[static_cast<size_t>(tid)];
#pragma omp for schedule(dynamic, 64)
        for (int64_t li = 0; li < static_cast<int64_t>(check_frontier.size()); ++li) {
          if (omp_failed.load(std::memory_order_relaxed)) continue;
          const int64_t node_i = check_frontier[static_cast<size_t>(li)];
          const OctreeNode& node = st.nodes[static_cast<size_t>(node_i)];
          if (!node.is_leaf || node.level <= 1) continue;
          const int32_t lev_a = node.level;
          const Vec3 c = node.center();
          const Vec3 h = node.size() * 0.5;
          for (int di = -1; di <= 1; ++di) {
            for (int dj = -1; dj <= 1; ++dj) {
              for (int dk = -1; dk <= 1; ++dk) {
                if (di == 0 && dj == 0 && dk == 0) continue;
                const Vec3 p_probe(
                    c.x + di * (h.x + st.eps_probe),
                    c.y + dj * (h.y + st.eps_probe),
                    c.z + dk * (h.z + st.eps_probe));
                const int64_t nb = st.findLeafAtPoint(p_probe);
                if (nb >= 0 && st.nodes[static_cast<size_t>(nb)].is_leaf &&
                    lev_a - st.nodes[static_cast<size_t>(nb)].level > 1) {
                  local_splits.push_back(nb);
                }
              }
            }
          }
        }
      } catch (...) {
        omp_failed.store(true, std::memory_order_relaxed);
      }
    }
#else
    {
      auto& local_splits = thread_splits[0];
      for (int64_t node_i : check_frontier) {
        const OctreeNode& node = st.nodes[static_cast<size_t>(node_i)];
        if (!node.is_leaf || node.level <= 1) continue;
        const int32_t lev_a = node.level;
        const Vec3 c = node.center();
        const Vec3 h = node.size() * 0.5;
        for (int di = -1; di <= 1; ++di) {
          for (int dj = -1; dj <= 1; ++dj) {
            for (int dk = -1; dk <= 1; ++dk) {
              if (di == 0 && dj == 0 && dk == 0) continue;
              const Vec3 p_probe(
                  c.x + di * (h.x + st.eps_probe),
                  c.y + dj * (h.y + st.eps_probe),
                  c.z + dk * (h.z + st.eps_probe));
              const int64_t nb = st.findLeafAtPoint(p_probe);
              if (nb >= 0 && st.nodes[static_cast<size_t>(nb)].is_leaf &&
                  lev_a - st.nodes[static_cast<size_t>(nb)].level > 1) {
                local_splits.push_back(nb);
              }
            }
          }
        }
      }
    }
#endif
    if (omp_failed.load(std::memory_order_relaxed)) {
      return -12;
    }

    size_t total_raw = 0;
    for (const auto& ts : thread_splits) total_raw += ts.size();
    if (total_raw == 0) {
      converged = true;
      break;
    }

    std::vector<int64_t> to_split;
    to_split.reserve(total_raw);
    for (auto& ts : thread_splits) {
      to_split.insert(to_split.end(), ts.begin(), ts.end());
      std::vector<int64_t>().swap(ts);
    }
    std::vector<std::vector<int64_t>>().swap(thread_splits);

    std::sort(to_split.begin(), to_split.end());
    to_split.erase(std::unique(to_split.begin(), to_split.end()), to_split.end());

    std::vector<int64_t> split_ids;
    split_ids.reserve(to_split.size());
    for (int64_t nb : to_split) {
      if (st.nodes[static_cast<size_t>(nb)].is_leaf) split_ids.push_back(nb);
    }
    std::vector<int64_t>().swap(to_split);

    std::vector<int64_t> new_children;
    if (!st.subdivideBatch(split_ids, new_children)) {
      return -12;
    }

    check_frontier.clear();
    size_t next_cnt = 0;
    for (int64_t ch : new_children) {
      if (st.nodes[static_cast<size_t>(ch)].level >= 2) ++next_cnt;
    }
    check_frontier.reserve(next_cnt);
    for (int64_t ch : new_children) {
      if (st.nodes[static_cast<size_t>(ch)].level >= 2) check_frontier.push_back(ch);
    }
  }
  if (!converged) {
    return -13;
  }

  return 0;
}

}  // namespace cfd::hexcore
