#include "ts_hsj.h"
#include "ts_fitch.h"
#include <algorithm>
#include <limits>

namespace ts {

std::vector<int> partition_weights(
    const int* index_r, int n_orig_chars,
    const int* weight_r, int n_patterns,
    const std::vector<int>& hierarchy_chars)
{
  std::vector<int> adjusted(weight_r, weight_r + n_patterns);

  for (int c : hierarchy_chars) {
    if (c < 0 || c >= n_orig_chars) continue;
    int pat = index_r[c];
    if (pat >= 0 && pat < n_patterns && adjusted[pat] > 0) {
      --adjusted[pat];
    }
  }

  return adjusted;
}

// Score one hierarchy block: the exact minimum, over every labelling of the
// internal nodes, of the summed HSJ dissimilarity along the branches.
//
// Branch cost(parent, child):
//   absent  -> absent :  0
//   absent <-> present:  1
//   present -> present:  alpha * d / m, d = number of secondaries that differ
//
// Once we fix which nodes are PRESENT, the secondaries are independent unit-cost
// characters on the present region, so each obeys Fitch's rule: for a node n,
// the cheapest cost of the subtree given state s_j on the far side of the branch
// above n is `cost + (alpha / m) * [s_j not in set_j]`.  A labelling of the
// subtree's primary therefore matters to the rest of the tree only through its
// `cost` and its vector of Fitch sets.  Different primary labellings give
// different (cost, sets) pairs, and which is best can depend on what lies
// outside the subtree; so we keep every pair that could yet prove best, rather
// than committing to one secondary labelling before the primary is resolved.
//
// Pair A makes pair B redundant when, whatever the state above,
//   cost(A) + (alpha / m) * #{j : set_j(B) is not a subset of set_j(A)}
//     <= cost(B).
// As alpha <= 1, a pair costing alpha more than the cheapest is always
// redundant, so in practice one or two pairs survive at each node.
//
// "Node n absent" is held as one more pair, for use when n's parent is present:
// its cost includes the loss, and its sets are all-ones (no constraint).
//
// The result is a property of the unrooted tree and the data alone: branch
// costs are symmetric, and no tie is ever broken by tip or state order.  So a
// message can summarize whatever lies on either side of a branch: "subtree"
// above may equally be read as "the rest of the tree".

namespace {

const uint32_t ANY = ~static_cast<uint32_t>(0);
// Tolerance when comparing costs: far below 1/m, far above rounding error.
const double COST_EPS = 1e-9;

} // namespace

// Labels are TOKEN (contrast-row) indices, whereas block.absent_state and
// inapp_state are STATE (levels) indices; token_states translates a token
// into the set of states that it denotes (T-375, T-376).
// The structure is absent where the primary is "0", or is itself
// inapplicable, as in a nested hierarchy.  "?" may be absent or present.
// A negative absent_state means that no state in the dataset denotes absence.
HsjTerm::HsjTerm(const HierarchyBlock& block, double alpha,
                 const std::vector<int>& tip_labels, int n_orig_chars,
                 int inapp_state, const std::vector<uint32_t>& token_states)
    : block_(block),
      alpha_(alpha),
      unit_(block.n_secondaries > 0 ? alpha / block.n_secondaries : 0.0),
      tip_labels_(&tip_labels),
      n_orig_chars_(n_orig_chars),
      inapp_bit_(inapp_state >= 0 ? (1u << inapp_state) : 0u),
      absent_bits_((block.absent_state >= 0 ? (1u << block.absent_state) : 0u) |
                   inapp_bit_),
      token_states_(&token_states) {}

void HsjTerm::reserve(size_t n_message) {
  pairs_.reserve(n_message * 2);
  sets_.reserve(n_message * 2 * block_.n_secondaries);
}

void HsjTerm::rewind(const Mark& m) {
  pairs_.erase(pairs_.begin() + m.pairs, pairs_.end());
  sets_.resize(m.sets);
}

void HsjTerm::add_absent_pair(const Cost& c) {
  cand_.push_back({{c.changes + 1, c.mismatches},
                   static_cast<int>(cand_sets_.size())});
  cand_sets_.insert(cand_sets_.end(), block_.n_secondaries, ANY);
}

void HsjTerm::keep_useful(Message& out) {
  const int m = block_.n_secondaries;
  // Only a pair that is no dearer can make another redundant.
  std::stable_sort(cand_.begin(), cand_.end(),
                   [&](const Pair& x, const Pair& y) {
                     return value(x.cost) < value(y.cost);
                   });
  out.first = static_cast<int>(pairs_.size());
  for (const Pair& b : cand_) {
    const uint32_t* b_sets = cand_sets_.data() + b.sets;
    bool redundant = false;
    for (size_t i = out.first; i < pairs_.size() && !redundant; ++i) {
      const double slack = value(b.cost) - value(pairs_[i].cost) + COST_EPS;
      if (alpha_ <= slack) {
        redundant = true;
        break;
      }
      const uint32_t* a_sets = sets_.data() + pairs_[i].sets;
      int exceed = 0;
      for (int j = 0; j < m && unit_ * exceed <= slack; ++j) {
        if (b_sets[j] & ~a_sets[j]) ++exceed;
      }
      redundant = unit_ * exceed <= slack;
    }
    if (!redundant) {
      pairs_.push_back({b.cost, static_cast<int>(sets_.size())});
      sets_.insert(sets_.end(), b_sets, b_sets + m);
    }
  }
  out.count = static_cast<int>(pairs_.size()) - out.first;
}

HsjTerm::Message HsjTerm::tip(int t) {
  const int* labels =
      tip_labels_->data() + static_cast<size_t>(t) * n_orig_chars_;
  const std::vector<uint32_t>& token_states = *token_states_;
  const uint32_t primary = token_states[labels[block_.primary_char]];
  Message out = {{0, 0}, {0, 0}, false, false, 0, 0};
  // If no state in the dataset denotes absence, then a primary with several
  // possible states is "?", which may still be absent; "1" may not.
  out.can_absent = absent_bits_ ? (primary & absent_bits_) != 0
                                : (primary & (primary - 1)) != 0;
  // A secondary constrains nothing where its primary cannot be present.
  // It does count where the primary is "?": observing it is evidence that
  // the structure exists (T-374).
  out.can_present = (primary & ~absent_bits_) != 0;

  cand_.clear();
  cand_sets_.clear();
  if (out.can_present) {
    cand_.push_back({{0, 0}, 0});
    for (int j = 0; j < block_.n_secondaries; ++j) {
      // "-" is not a state that a secondary takes: where the structure is
      // present, it says nothing about which state occurs.  So drop it from
      // a polymorphism, and read a lone "-" as "?".  Hopkins & St John's own
      // code likewise never counts "-" as a mismatch.
      const uint32_t states =
        token_states[labels[block_.secondary_chars[j]]] & ~inapp_bit_;
      cand_sets_.push_back(states ? states : ANY);
    }
  }
  if (out.can_absent) add_absent_pair({0, 0});
  keep_useful(out);
  return out;
}

HsjTerm::Message HsjTerm::root() {
  // Any state, at no cost
  Message out = {{0, 0}, {0, 0}, true, true, 0, 0};
  cand_.assign(1, {{0, 0}, 0});
  cand_sets_.assign(block_.n_secondaries, ANY);
  keep_useful(out);
  return out;
}

HsjTerm::Cost HsjTerm::if_absent(const Message& x) const {
  const double INF = std::numeric_limits<double>::infinity();
  const bool gain = (x.can_present ? value(x.present) : INF) + 1 <
      (x.can_absent ? value(x.absent) : INF);
  return gain ? Cost{x.present.changes + 1, x.present.mismatches} : x.absent;
}

HsjTerm::Message HsjTerm::join(const Message& a, const Message& b) {
  const int m = block_.n_secondaries;
  Message out = {{0, 0}, {0, 0}, true, false, 0, 0};

  // Node absent: each neighbour is absent, or gains the structure.
  const Cost from_a = if_absent(a);
  const Cost from_b = if_absent(b);
  out.absent = {from_a.changes + from_b.changes,
                from_a.mismatches + from_b.mismatches};

  // Node present: Fitch downpass on each secondary, for each combination of
  // the neighbours' pairs.
  cand_.clear();
  cand_sets_.clear();
  for (int i = a.first; i < a.first + a.count; ++i) {
    for (int k = b.first; k < b.first + b.count; ++k) {
      const uint32_t* x = sets_.data() + pairs_[i].sets;
      const uint32_t* y = sets_.data() + pairs_[k].sets;
      Cost c = {pairs_[i].cost.changes + pairs_[k].cost.changes,
                pairs_[i].cost.mismatches + pairs_[k].cost.mismatches};
      const int at = static_cast<int>(cand_sets_.size());
      for (int j = 0; j < m; ++j) {
        uint32_t both = x[j] & y[j];
        if (!both) {
          both = x[j] | y[j];
          ++c.mismatches;
        }
        cand_sets_.push_back(both);
      }
      if (!out.can_present || value(c) < value(out.present)) {
        out.present = c;
        out.can_present = true;
      }
      cand_.push_back({c, at});
    }
  }
  add_absent_pair(out.absent);
  keep_useful(out);
  return out;
}

double HsjTerm::close(const Message& a, const Message& b,
                      const Message& c) const {
  const int m = block_.n_secondaries;
  const Cost from_a = if_absent(a);
  const Cost from_b = if_absent(b);
  const Cost from_c = if_absent(c);
  double best = value({from_a.changes + from_b.changes + from_c.changes,
                       from_a.mismatches + from_b.mismatches +
                           from_c.mismatches});

  for (int i = a.first; i < a.first + a.count; ++i) {
    const uint32_t* x = sets_.data() + pairs_[i].sets;
    for (int k = b.first; k < b.first + b.count; ++k) {
      const uint32_t* y = sets_.data() + pairs_[k].sets;
      for (int l = c.first; l < c.first + c.count; ++l) {
        const uint32_t* z = sets_.data() + pairs_[l].sets;
        Cost sum = {
          pairs_[i].cost.changes + pairs_[k].cost.changes +
              pairs_[l].cost.changes,
          pairs_[i].cost.mismatches + pairs_[k].cost.mismatches +
              pairs_[l].cost.mismatches
        };
        for (int j = 0; j < m; ++j) {
          uint32_t both = x[j] & y[j];
          if (!both) {
            both = x[j] | y[j];
            ++sum.mismatches;
          }
          if (!(both & z[j])) ++sum.mismatches;
        }
        best = std::min(best, value(sum));
      }
    }
  }
  return block_.weight * best;
}

// Weighted score of one hierarchy block
static double score_hierarchy_block(const TreeState& tree, HsjTerm&& term) {
  std::vector<HsjTerm::Message> below(tree.n_node);
  term.reserve(tree.n_node + 1);
  for (int t = 0; t < tree.n_tip; ++t) below[t] = term.tip(t);
  const int root = tree.postorder.back();
  for (int node : tree.postorder) {
    const HsjTerm::Message& l = below[tree.left[node - tree.n_tip]];
    const HsjTerm::Message& r = below[tree.right[node - tree.n_tip]];
    if (node == root) return term.close(l, r, term.root());
    below[node] = term.up(l, r);
  }
  return 0.0;
}

double hsj_score(
    TreeState& tree,
    const DataSet& ds,
    const std::vector<HierarchyBlock>& hierarchy_blocks,
    double alpha,
    const std::vector<int>& tip_labels,
    int n_orig_chars)
{
  // Score non-hierarchy characters via standard Fitch.
  // Use fitch_score_ew() directly to avoid infinite recursion when
  // score_tree() dispatches to hsj_score() for HSJ mode.
  double fitch_total = fitch_score_ew(tree, ds);

  // Score each hierarchy block via HSJ DP
  double hsj_total = 0.0;
  for (const auto& block : hierarchy_blocks) {
    hsj_total += score_hierarchy_block(
        tree, HsjTerm(block, alpha, tip_labels, n_orig_chars, ds.inapp_state,
                      ds.token_states));
  }

  return fitch_total + hsj_total;
}

double hsj_score(TreeState& tree, const DataSet& ds)
{
  return hsj_score(tree, ds, ds.hierarchy_blocks, ds.hsj_alpha,
                   ds.tip_labels, ds.n_orig_chars);
}

} // namespace ts
