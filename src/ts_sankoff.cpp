#include "ts_sankoff.h"
#include <algorithm>

namespace ts {

// =========================================================================
// Factored step matrices
// =========================================================================

bool SankoffChar::find_factors() {
  factored = false;
  n_levels.clear();
  const size_t ns = n_states;
  if (ns < 2 || cost_matrix.size() != ns * ns) return false;
  const size_t n_combo = ns - 1;
  // Cost between combinations i and j, numbered from zero
  const auto between = [&](size_t i, size_t j) {
    return cost_matrix[(i + 1) * ns + j + 1];
  };
  const auto whole = [](double x) {
    return x >= 0.0 && x <= 1e9 && x == std::floor(x);
  };

  gain = cost_matrix[1];
  loss = cost_matrix[ns];
  change = n_combo > 1 ? between(0, 1) : 0.0;
  if (!whole(gain) || !whole(loss) || !whole(change)) return false;
  if (cost_matrix[0] != 0.0 || between(0, 0) != 0.0) return false;
  for (size_t s = 1; s < ns; ++s) {
    if (cost_matrix[s] != gain || cost_matrix[s * ns] != loss) return false;
  }

  // `done` combinations differ only in the secondaries identified so far.
  // Combinations 0, done, 2 * done... then differ only in the next secondary,
  // until its states are used up.
  size_t done = 1;
  while (done < n_combo) {
    size_t levels = 2;
    while (levels * done < n_combo
           && between(done, levels * done) == change) ++levels;
    const size_t next = levels * done;
    if (next > n_combo) return false;
    for (size_t i = 0; i < next; ++i) {
      for (size_t j = i < done ? done : 0; j < next; ++j) {
        const double expected = between(i % done, j % done)
            + (i / done == j / done ? 0.0 : change);
        if (between(i, j) != expected) return false;
      }
    }
    n_levels.push_back(static_cast<int>(levels));
    done = next;
  }
  return factored = true;
}

// Pass costs along an edge: given the cost `in` of each state at the near end,
// find the least cost `out` for each state at the far end.
// `from_absent` is the cost of absence at the near end and presence at the far
// end; `from_present`, the reverse.
static void pass_factored(const SankoffChar& sc,
                          double from_absent, double from_present,
                          const double* in, double* out) {
  const int n_combo = sc.n_states - 1;
  const double absent = in[0] + from_absent;
  const double* from = in + 1;
  double* to = out + 1;

  double present = from[0];
  for (int i = 0; i < n_combo; ++i) {
    present = from[i] < present ? from[i] : present;
    to[i] = from[i] < absent ? from[i] : absent;
  }
  present += from_present;
  out[0] = in[0] < present ? in[0] : present;

  // Allow each secondary in turn to change
  const double change = sc.change;
  int stride = 1;
  for (const int levels : sc.n_levels) {
    const int span = stride * levels;
    if (stride == 1) {
      for (double* run = to; run != to + n_combo; run += levels) {
        double best = run[0];
        for (int l = 1; l < levels; ++l) best = run[l] < best ? run[l] : best;
        best += change;
        for (int l = 0; l < levels; ++l) run[l] = run[l] < best ? run[l] : best;
      }
    } else if (levels == 2) {
      for (int start = 0; start < n_combo; start += span) {
        double* a = to + start;
        double* b = a + stride;
        for (int i = 0; i < stride; ++i) {
          const double x = a[i], y = b[i];
          const double best = (x < y ? x : y) + change;
          a[i] = x < best ? x : best;
          b[i] = y < best ? y : best;
        }
      }
    } else {
      for (int start = 0; start < n_combo; start += span) {
        for (int i = start; i < start + stride; ++i) {
          double best = to[i];
          for (int at = i + stride; at < start + span; at += stride) {
            best = to[at] < best ? to[at] : best;
          }
          best += change;
          for (int at = i; at < start + span; at += stride) {
            to[at] = to[at] < best ? to[at] : best;
          }
        }
      }
    }
    stride = span;
  }
}

// =========================================================================
// Single-character downpass scoring
// =========================================================================

double sankoff_score_char(
    const int* left, const int* right,
    const int* postorder, int n_internal,
    int n_tip,
    const SankoffChar& sc,
    const double* tip_costs_ch,
    int tip_stride,
    double* node_costs_out)
{
  const int ns = sc.n_states;
  const int n_node = n_tip + n_internal;
  const double INF = std::numeric_limits<double>::infinity();

  // No internal nodes (degenerate 1-tip "tree"): there is no root to read from
  // postorder, so `postorder[n_internal - 1]` below would index element -1.
  // A single node always admits some state, so the score is 0.
  if (n_internal <= 0) return 0.0;

  // Costs of a child's states, as seen from its parent
  std::vector<double> from_child(sc.factored ? 2 * static_cast<size_t>(ns) : 0);

  // Allocate per-node cost array (n_node * ns).
  // Use caller's buffer if provided, otherwise allocate locally.
  std::vector<double> local_buf;
  double* costs;
  if (node_costs_out) {
    costs = node_costs_out;
  } else {
    local_buf.resize(static_cast<size_t>(n_node) * ns, INF);
    costs = local_buf.data();
  }

  // Initialize tip costs
  for (int t = 0; t < n_tip; ++t) {
    double* dst = costs + static_cast<size_t>(t) * ns;
    const double* src = tip_costs_ch + static_cast<size_t>(t) * tip_stride;
    for (int s = 0; s < ns; ++s) {
      dst[s] = src[s];
    }
  }

  // Postorder traversal: compute costs at each internal node
  for (int i = 0; i < n_internal; ++i) {
    int node = postorder[i];
    int ni = node - n_tip;
    int c1 = left[ni];
    int c2 = right[ni];

    double* nc = costs + static_cast<size_t>(node) * ns;
    const double* cc1 = costs + static_cast<size_t>(c1) * ns;
    const double* cc2 = costs + static_cast<size_t>(c2) * ns;

    if (sc.factored) {
      double* from_c1 = from_child.data();
      double* from_c2 = from_c1 + ns;
      pass_factored(sc, sc.loss, sc.gain, cc1, from_c1);
      pass_factored(sc, sc.loss, sc.gain, cc2, from_c2);
      for (int s = 0; s < ns; ++s) nc[s] = from_c1[s] + from_c2[s];
      continue;
    }

    for (int s = 0; s < ns; ++s) {
      // min_t(cost_matrix[s][t] + cost[child][t]) for each child
      double best_c1 = INF;
      double best_c2 = INF;
      const double* cm_row = sc.cost_matrix.data() + static_cast<size_t>(s) * ns;

      for (int t = 0; t < ns; ++t) {
        double val1 = cm_row[t] + cc1[t];
        if (val1 < best_c1) best_c1 = val1;

        double val2 = cm_row[t] + cc2[t];
        if (val2 < best_c2) best_c2 = val2;
      }

      nc[s] = best_c1 + best_c2;
    }
  }

  // Root score
  int root = postorder[n_internal - 1];
  const double* root_costs = costs + static_cast<size_t>(root) * ns;

  if (sc.forced_root_state >= 0 && sc.forced_root_state < ns) {
    return root_costs[sc.forced_root_state];
  }

  double best = INF;
  for (int s = 0; s < ns; ++s) {
    if (root_costs[s] < best) best = root_costs[s];
  }
  return best;
}

// =========================================================================
// Multi-character scoring
// =========================================================================

double sankoff_score(
    const int* left, const int* right,
    const int* postorder, int n_internal,
    int n_tip,
    const SankoffData& sd)
{
  double total = 0.0;
  const int stride = sd.stride();

  for (int ch = 0; ch < sd.n_chars; ++ch) {
    // Pointer to this character's tip costs with appropriate stride
    // tip_costs layout: tip_costs[tip * stride + ch * max_states + state]
    // We pass a pointer offset to the first tip's data for this char,
    // with tip_stride = stride so the function skips correctly between tips.
    const double* ch_tip = sd.tip_costs.data() + ch * sd.max_states;

    total += sankoff_score_char(
        left, right, postorder, n_internal, n_tip,
        sd.chars[ch], ch_tip, stride);
  }

  return total;
}

// =========================================================================
// Uppass: optimal state reconstruction
// =========================================================================

void sankoff_uppass(
    const int* left, const int* right,
    const int* postorder, int n_internal,
    int n_tip,
    const SankoffChar& sc,
    const double* node_costs,
    int* optimal_states)
{
  const int ns = sc.n_states;

  // Mirror the sankoff_score_char guard: with no internal nodes there is no
  // root entry in `postorder` to read (postorder[-1] would be out of bounds).
  if (n_internal <= 0) return;

  // --- Root assignment ---
  int root = postorder[n_internal - 1];
  const double* root_c = node_costs + static_cast<size_t>(root) * ns;

  if (sc.forced_root_state >= 0 && sc.forced_root_state < ns) {
    optimal_states[root] = sc.forced_root_state;
  } else {
    int best_s = 0;
    double best_v = root_c[0];
    for (int s = 1; s < ns; ++s) {
      if (root_c[s] < best_v) {
        best_v = root_c[s];
        best_s = s;
      }
    }
    optimal_states[root] = best_s;
  }

  // --- Preorder traversal (reverse postorder) ---
  for (int i = n_internal - 1; i >= 0; --i) {
    int node = postorder[i];
    int ni = node - n_tip;
    int c1 = left[ni];
    int c2 = right[ni];
    int parent_state = optimal_states[node];

    // Assign optimal state to each child
    const int children[2] = {c1, c2};
    for (int ci = 0; ci < 2; ++ci) {
      int child = children[ci];
      const double* child_c = node_costs + static_cast<size_t>(child) * ns;
      const double* cm_row =
          sc.cost_matrix.data() + static_cast<size_t>(parent_state) * ns;

      int best_s = 0;
      double best_v = cm_row[0] + child_c[0];
      for (int s = 1; s < ns; ++s) {
        double val = cm_row[s] + child_c[s];
        if (val < best_v) {
          best_v = val;
          best_s = s;
        }
      }
      optimal_states[child] = best_s;
    }
  }
}

// =========================================================================
// Neighbourhood scoring
// =========================================================================

SankoffTerm::SankoffTerm(const SankoffData& data, int i_char)
    : ns_(data.chars[i_char].n_states),
      char_(data.chars[i_char]) {
  const size_t ns = ns_;
  if (!char_.factored) {
    cost_t_.resize(ns * ns);
    for (size_t s = 0; s < ns; ++s) {
      for (size_t t = 0; t < ns; ++t) {
        cost_t_[t * ns + s] = char_.cost_matrix[s * ns + t];
      }
    }
  }
  tips_.resize(ns * data.n_tips);
  for (int tip = 0; tip < data.n_tips; ++tip) {
    const double* src = data.tip_costs.data() + tip * data.stride() +
        static_cast<size_t>(i_char) * data.max_states;
    std::copy(src, src + ns, tips_.data() + tip * ns);
  }
  node_.resize(ns);
}

SankoffTerm::Message SankoffTerm::tip(int t) {
  const double* src = tips_.data() + static_cast<size_t>(t) * ns_;
  std::copy(src, src + ns_, node_.data());
  return pass_node(true);
}

SankoffTerm::Message SankoffTerm::root() {
  const int forced_root = char_.forced_root_state;
  const bool forced = forced_root >= 0 && forced_root < ns_;
  const Message out = costs_.size();
  costs_.resize(out + ns_,
                forced ? std::numeric_limits<double>::infinity() : 0.0);
  if (forced) costs_[out + forced_root] = 0.0;
  return out;
}

SankoffTerm::Message SankoffTerm::pass(bool to_parent, Message a, Message b) {
  for (int s = 0; s < ns_; ++s) node_[s] = costs_[a + s] + costs_[b + s];
  return pass_node(to_parent);
}

SankoffTerm::Message SankoffTerm::pass_node(bool to_parent) {
  const double INF = std::numeric_limits<double>::infinity();
  const Message at = costs_.size();
  costs_.resize(at + ns_, INF);
  double* out = costs_.data() + at;
  if (char_.factored) {
    pass_factored(char_, to_parent ? char_.loss : char_.gain,
                  to_parent ? char_.gain : char_.loss, node_.data(), out);
    return at;
  }
  // rows[i * ns_ + j]: cost of state i at the near end with j at the far end
  const std::vector<double>& rows = to_parent ? cost_t_ : char_.cost_matrix;
  for (int i = 0; i < ns_; ++i) {
    const double base = node_[i];
    if (base == INF) continue;
    const double* row = rows.data() + static_cast<size_t>(i) * ns_;
    for (int j = 0; j < ns_; ++j) {
      const double val = row[j] + base;
      out[j] = val < out[j] ? val : out[j];
    }
  }
  return at;
}

double SankoffTerm::close(Message a, Message b, Message c) const {
  double best = std::numeric_limits<double>::infinity();
  for (int s = 0; s < ns_; ++s) {
    best = std::min(best, costs_[a + s] + costs_[b + s] + costs_[c + s]);
  }
  return best;
}

} // namespace ts
