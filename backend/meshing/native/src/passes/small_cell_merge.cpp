#include "hexcore_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace cfd::hexcore {

namespace {

struct ExtraFaceNode {
  int64_t face_id;
  int64_t next;
};

struct MergeEval {
  bool valid = false;
  double min_oq = -1.0;
  double max_skew = 10.0;
  double score = -1e30;
};

}  // namespace

int32_t passMergeSmallCells(HexcoreState& st) {
  const int64_t n_active_cells = st.n_active_cells;

  if (st.options.merge_small_cells) {
    // Intrusive per-cell linked list for faces reassigned to neighbor cells during merges
    std::vector<int64_t> extra_head(static_cast<size_t>(n_active_cells), -1);
    std::vector<ExtraFaceNode> extra_pool;

    auto for_each_cell_face = [&](int64_t cell, auto&& fn) {
      const int64_t f_beg = st.cell_face_offsets[static_cast<size_t>(cell)];
      const int64_t f_end = st.cell_face_offsets[static_cast<size_t>(cell) + 1];
      for (int64_t ci = f_beg; ci < f_end; ++ci) {
        fn(st.cell_face_ids[static_cast<size_t>(ci)]);
      }
      int64_t link = extra_head[static_cast<size_t>(cell)];
      while (link >= 0) {
        const ExtraFaceNode& node = extra_pool[static_cast<size_t>(link)];
        fn(node.face_id);
        link = node.next;
      }
    };

    auto add_extra_face = [&](int64_t cell, int64_t f_idx) {
      const int64_t link_idx = static_cast<int64_t>(extra_pool.size());
      extra_pool.push_back(ExtraFaceNode{f_idx, extra_head[static_cast<size_t>(cell)]});
      extra_head[static_cast<size_t>(cell)] = link_idx;
    };

    auto eval_merged_candidate = [&](int64_t c, int64_t nb_cand, const Vec3& grad) -> MergeEval {
      MergeEval ev;
      const double vc = st.cell_vols[static_cast<size_t>(c)];
      const double vn = st.cell_vols[static_cast<size_t>(nb_cand)];
      const double vm = vc + vn;
      if (vm <= 1e-30) return ev;

      const Vec3 cc = st.cell_cents[static_cast<size_t>(c)];
      const Vec3 cn = st.cell_cents[static_cast<size_t>(nb_cand)];
      const Vec3 cm = (cn * vn + cc * vc) / vm;
      const Vec3 dir_nb = (cn - cc).normalized();
      const double grad_align = dot(dir_nb, grad);

      bool positive_pyrs = true;
      double min_oq = 1.0;
      double max_skew = 0.0;
      int64_t ext_face_count = 0;

      auto inspect_face = [&](int64_t f_idx, int64_t self_cell, int64_t partner_cell) {
        if (!positive_pyrs) return;
        const size_t fs = static_cast<size_t>(f_idx);
        const int64_t o = st.faces.owner[fs];
        const int64_t nb = st.faces.neighbour[fs];
        if (o != self_cell && nb != self_cell) return;
        const int64_t other = (o == self_cell) ? nb : o;
        if (other == partner_cell) return;  // Shared interface cancels on merge

        const double sgn = (o == self_cell) ? 1.0 : -1.0;
        const Vec3 sf_out = st.faces.normal_owner[fs] * sgn;
        const Vec3& cf = st.faces.centre[fs];
        const double area = sf_out.norm();
        if (area <= 1e-30) return;
        const Vec3 nf_out = sf_out / area;
        const Vec3 e_vec = cf - cm;
        const double pv = dot(e_vec, sf_out) / 3.0;
        if (pv <= 0.0) {
          positive_pyrs = false;
          return;
        }
        ++ext_face_count;
        const double e_len = e_vec.norm();
        min_oq = std::min(min_oq, (e_len > 1e-30) ? (dot(nf_out, e_vec) / e_len) : -1.0);
        if (other >= 0 && other < n_active_cells && st.cell_vols[static_cast<size_t>(other)] > 1e-30) {
          const Vec3 d = st.cell_cents[static_cast<size_t>(other)] - cm;
          const double dl = d.norm();
          if (dl > 1e-30) {
            const double d_dot_n = dot(d, nf_out);
            min_oq = std::min(min_oq, d_dot_n / dl);
            if (std::abs(d_dot_n) > 1e-30) {
              const double t = dot(cf - cm, nf_out) / d_dot_n;
              const Vec3 x_int = cm + d * t;
              max_skew = std::max(max_skew, (cf - x_int).norm() / dl);
            }
          }
        }
      };

      for_each_cell_face(c, [&](int64_t f_idx) { inspect_face(f_idx, c, nb_cand); });
      for_each_cell_face(nb_cand, [&](int64_t f_idx) { inspect_face(f_idx, nb_cand, c); });

      if (!positive_pyrs || ext_face_count < 4) {
        return ev;
      }
      ev.valid = true;
      ev.min_oq = min_oq;
      ev.max_skew = max_skew;
      const double vol_bonus = (vn >= vc) ? 0.02 : -0.05;
      ev.score = min_oq - 0.35 * std::max(0.0, max_skew - 0.50) + 0.05 * grad_align + vol_bonus;
      return ev;
    };

    auto eval_single_cell_min_oq = [&](int64_t cell) -> double {
      const Vec3 cc = st.cell_cents[static_cast<size_t>(cell)];
      double min_oq = 1.0;
      for_each_cell_face(cell, [&](int64_t f_idx) {
        const size_t fs = static_cast<size_t>(f_idx);
        const int64_t o = st.faces.owner[fs];
        const int64_t nb = st.faces.neighbour[fs];
        if (o != cell && nb != cell) return;
        const int64_t other = (o == cell) ? nb : o;
        const double sgn = (o == cell) ? 1.0 : -1.0;
        const Vec3 sf_out = st.faces.normal_owner[fs] * sgn;
        const double area = sf_out.norm();
        if (area <= 1e-30) return;
        const Vec3 nf_out = sf_out / area;
        const Vec3& cf = st.faces.centre[fs];
        const Vec3 e_vec = cf - cc;
        const double el = e_vec.norm();
        min_oq = std::min(min_oq, (el > 1e-30) ? (dot(nf_out, e_vec) / el) : -1.0);
        if (other >= 0 && other < n_active_cells && st.cell_vols[static_cast<size_t>(other)] > 1e-30) {
          const Vec3 d = st.cell_cents[static_cast<size_t>(other)] - cc;
          const double dl = d.norm();
          if (dl > 1e-30) min_oq = std::min(min_oq, dot(d, nf_out) / dl);
        }
      });
      return min_oq;
    };

    std::array<int64_t, 32> cand_stack{};
    std::vector<int64_t> cand_heap;

    for (int64_t c = 0; c < n_active_cells; ++c) {
      const double v_bg = st.cell_v_bg[static_cast<size_t>(c)];
      const double alpha = st.cell_vols[static_cast<size_t>(c)] / (v_bg + 1e-30);

      if (alpha < st.options.small_cell_ratio && alpha > 0.0) {
        const Vec3 grad = st.active_grad_c[static_cast<size_t>(c)];
        size_t n_cand = 0;
        cand_heap.clear();
        auto push_cand = [&](int64_t other) {
          if (other < 0 || other == c || other >= n_active_cells) return;
          if (st.cell_vols[static_cast<size_t>(other)] <= 1e-15) return;
          if (cand_heap.empty() && n_cand < cand_stack.size()) {
            for (size_t i = 0; i < n_cand; ++i) {
              if (cand_stack[i] == other) return;
            }
            cand_stack[n_cand++] = other;
          } else {
            if (cand_heap.empty()) {
              cand_heap.assign(cand_stack.begin(), cand_stack.begin() + static_cast<ptrdiff_t>(n_cand));
            }
            if (std::find(cand_heap.begin(), cand_heap.end(), other) == cand_heap.end()) {
              cand_heap.push_back(other);
            }
          }
        };

        for_each_cell_face(c, [&](int64_t f_idx) {
          const size_t fs = static_cast<size_t>(f_idx);
          const int64_t o = st.faces.owner[fs];
          const int64_t nb = st.faces.neighbour[fs];
          if (o < 0 && nb < 0) return;
          if (o != c && nb != c) return;
          push_cand((o == c) ? nb : o);
        });

        const int64_t* cand_ptr = cand_heap.empty() ? cand_stack.data() : cand_heap.data();
        const size_t cand_cnt = cand_heap.empty() ? n_cand : cand_heap.size();

        int64_t best_nb = -1;
        MergeEval best_ev;
        for (size_t i = 0; i < cand_cnt; ++i) {
          const int64_t other = cand_ptr[i];
          const MergeEval ev = eval_merged_candidate(c, other, grad);
          if (!ev.valid) continue;
          if (!best_ev.valid || ev.score > best_ev.score + 1e-12 ||
              (std::abs(ev.score - best_ev.score) <= 1e-12 && other < best_nb)) {
            best_ev = ev;
            best_nb = other;
          }
        }

        if (best_nb >= 0) {
          const double cur_oq = eval_single_cell_min_oq(c);
          if (best_ev.min_oq < 0.0 && cur_oq >= 0.0) {
            continue;
          }
          const double orig_nb_vol = st.cell_vols[static_cast<size_t>(best_nb)];
          st.cell_vols[static_cast<size_t>(best_nb)] += st.cell_vols[static_cast<size_t>(c)];
          st.cell_cents[static_cast<size_t>(best_nb)] =
              (st.cell_cents[static_cast<size_t>(best_nb)] * orig_nb_vol +
               st.cell_cents[static_cast<size_t>(c)] * st.cell_vols[static_cast<size_t>(c)]) /
              (st.cell_vols[static_cast<size_t>(best_nb)] + 1e-30);
          st.cell_types[static_cast<size_t>(best_nb)] = CellType::POLYHEDRON;

          for_each_cell_face(c, [&](int64_t f_idx) {
            const size_t fs = static_cast<size_t>(f_idx);
            const int64_t o = st.faces.owner[fs];
            const int64_t nb = st.faces.neighbour[fs];
            if ((o == c && nb == best_nb) || (o == best_nb && nb == c)) {
              st.faces.owner[fs] = -1;
              st.faces.neighbour[fs] = -1;
            } else if (o == c) {
              st.faces.owner[fs] = best_nb;
              add_extra_face(best_nb, f_idx);
            } else if (nb == c) {
              st.faces.neighbour[fs] = best_nb;
              add_extra_face(best_nb, f_idx);
            }
          });

          st.cell_vols[static_cast<size_t>(c)] = 0.0;
        }
      }
    }
  }

  st.old_to_new_cell.assign(static_cast<size_t>(n_active_cells), -1);
  st.new_to_old_active.clear();
  st.new_to_old_active.reserve(static_cast<size_t>(n_active_cells));
  st.final_n_cells = 0;
  for (int64_t c = 0; c < n_active_cells; ++c) {
    if (st.cell_vols[static_cast<size_t>(c)] > 1e-15) {
      st.old_to_new_cell[static_cast<size_t>(c)] = st.final_n_cells++;
      st.new_to_old_active.push_back(c);
    }
  }

  // Free transient per-cell CSR & approximation arrays no longer needed downstream
  std::vector<int64_t>().swap(st.cell_face_offsets);
  std::vector<int64_t>().swap(st.cell_face_ids);
  std::vector<Vec3>().swap(st.cell_approx_center);
  std::vector<Vec3>().swap(st.active_grad_c);

  if (st.final_n_cells == 0) {
    return -1;
  }

  return 0;
}

}  // namespace cfd::hexcore
