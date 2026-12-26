#include "ts_sankoff.h"
#include "ts_data.h"
#include <algorithm>
#include <cstring>

namespace ts {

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
// DataSet bridge
// =========================================================================

SankoffData sankoff_data(const DataSet& ds) {
  SankoffData sd;
  sd.n_tips = ds.n_tips;
  sd.n_chars = ds.sankoff_n_chars;
  sd.max_states = ds.sankoff_max_states;
  sd.chars.resize(sd.n_chars);
  const int ms = ds.sankoff_max_states;       // source block row-stride
  for (int ch = 0; ch < sd.n_chars; ++ch) {
    const int ns = ds.sankoff_n_states[ch];   // per-character state count
    sd.chars[ch].n_states = ns;
    sd.chars[ch].forced_root_state = ds.sankoff_forced_root[ch];
    // sankoff_score_char reads cost_matrix at the per-character stride,
    // cost_matrix[s * ns + t]; the source block in ds.sankoff_cost_matrices
    // is laid out at the max_states stride (unpack_xform writes
    // dst[r * max_states + c]). Compact the top-left ns x ns block down to
    // the ns stride here, exactly as ts_sankoff_test does. Copying the whole
    // max_states^2 block verbatim left a stride mismatch whenever
    // ns < max_states (two recoded Sankoff chars of differing state counts):
    // rows s > 0 were then read from the zero-padded gap, silently treating
    // transition (loss) costs as 0 and undercounting the tree's score.
    sd.chars[ch].cost_matrix.resize(static_cast<size_t>(ns) * ns);
    const double* src = ds.sankoff_cost_matrices.data() +
        static_cast<size_t>(ch) * ms * ms;
    for (int r = 0; r < ns; ++r) {
      for (int c = 0; c < ns; ++c) {
        sd.chars[ch].cost_matrix[static_cast<size_t>(r) * ns + c] =
            src[static_cast<size_t>(r) * ms + c];
      }
    }
  }
  sd.tip_costs = ds.sankoff_tip_costs;
  return sd;
}

// =========================================================================
// Neighbourhood scoring
// =========================================================================

SankoffTerm::SankoffTerm(const SankoffData& data, int i_char)
    : ns_(data.chars[i_char].n_states),
      forced_root_(data.chars[i_char].forced_root_state),
      cost_(data.chars[i_char].cost_matrix) {
  const size_t ns = ns_;
  cost_t_.resize(ns * ns);
  for (size_t s = 0; s < ns; ++s) {
    for (size_t t = 0; t < ns; ++t) cost_t_[t * ns + s] = cost_[s * ns + t];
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
  return pass_node(cost_t_);
}

SankoffTerm::Message SankoffTerm::root() {
  const bool forced = forced_root_ >= 0 && forced_root_ < ns_;
  const Message out = costs_.size();
  costs_.resize(out + ns_,
                forced ? std::numeric_limits<double>::infinity() : 0.0);
  if (forced) costs_[out + forced_root_] = 0.0;
  return out;
}

SankoffTerm::Message SankoffTerm::pass(const std::vector<double>& rows,
                                       Message a, Message b) {
  for (int s = 0; s < ns_; ++s) node_[s] = costs_[a + s] + costs_[b + s];
  return pass_node(rows);
}

SankoffTerm::Message SankoffTerm::pass_node(const std::vector<double>& rows) {
  const double INF = std::numeric_limits<double>::infinity();
  const Message at = costs_.size();
  costs_.resize(at + ns_, INF);
  double* out = costs_.data() + at;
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
