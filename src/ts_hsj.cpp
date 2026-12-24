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
// costs are symmetric, and no tie is ever broken by tip or state order.
static double score_hierarchy_block(
    const TreeState& tree,
    const HierarchyBlock& block,
    double alpha,
    const std::vector<int>& tip_labels,
    int n_orig_chars,
    int inapp_state,
    const std::vector<uint32_t>& token_states)
{
  const int n_tip = tree.n_tip;
  const int n_node = tree.n_node;
  const int m = block.n_secondaries;
  const double INF = std::numeric_limits<double>::infinity();
  const double unit = m > 0 ? alpha / m : 0.0;
  // Tolerance when comparing costs: far below 1/m, far above rounding error.
  const double eps = 1e-9;
  const uint32_t ANY = ~static_cast<uint32_t>(0);

  // `label` is a TOKEN (contrast-row) index, whereas block.absent_state and
  // inapp_state are STATE (levels) indices; token_states translates a token
  // into the set of states that it denotes (T-375, T-376).
  // The structure is absent where the primary is "0", or is itself
  // inapplicable, as in a nested hierarchy.  "?" may be absent or present.
  const uint32_t inapp_bit = (inapp_state >= 0) ? (1u << inapp_state) : 0u;
  // A negative absent_state means that no state in the dataset denotes absence.
  const uint32_t zero_bit =
    (block.absent_state >= 0) ? (1u << block.absent_state) : 0u;
  const uint32_t absent_bits = zero_bit | inapp_bit;

  // Costs are held as whole counts of primary changes and secondary mismatches,
  // so that sums are exact and a score does not depend on addition order.
  struct Cost {
    int changes;
    int mismatches;
  };
  struct Pair {
    Cost cost;
    int sets;  // offset into the pool of Fitch sets
  };
  auto value = [&](const Cost& c) { return c.changes + unit * c.mismatches; };

  std::vector<Cost> absent(n_node, Cost{0, 0});
  std::vector<Cost> present(n_node, Cost{0, 0});
  std::vector<char> can_absent(n_node, 0);
  std::vector<char> can_present(n_node, 0);

  std::vector<Pair> pairs;              // surviving pairs, node by node
  std::vector<uint32_t> pool;           // their Fitch sets, m apiece
  std::vector<int> first(n_node, 0);    // node's pairs: [first, first + count)
  std::vector<int> count(n_node, 0);
  pairs.reserve(static_cast<size_t>(n_node) * 2);
  pool.reserve(static_cast<size_t>(n_node) * 2 * m);

  std::vector<Pair> cand;
  std::vector<uint32_t> cand_pool;

  auto add_absent_pair = [&](const Cost& c) {
    cand.push_back({{c.changes + 1, c.mismatches},
                    static_cast<int>(cand_pool.size())});
    cand_pool.insert(cand_pool.end(), m, ANY);
  };

  // Retain at `node` the candidates that no other candidate makes redundant.
  auto keep_useful = [&](int node) {
    // Only a pair that is no dearer can make another redundant.
    std::stable_sort(cand.begin(), cand.end(),
                     [&](const Pair& x, const Pair& y) {
                       return value(x.cost) < value(y.cost);
                     });
    first[node] = static_cast<int>(pairs.size());
    for (const Pair& b : cand) {
      const uint32_t* b_sets = cand_pool.data() + b.sets;
      bool redundant = false;
      for (size_t i = first[node]; i < pairs.size() && !redundant; ++i) {
        const double slack = value(b.cost) - value(pairs[i].cost) + eps;
        if (alpha <= slack) {
          redundant = true;
          break;
        }
        const uint32_t* a_sets = pool.data() + pairs[i].sets;
        int exceed = 0;
        for (int j = 0; j < m && unit * exceed <= slack; ++j) {
          if (b_sets[j] & ~a_sets[j]) ++exceed;
        }
        redundant = unit * exceed <= slack;
      }
      if (!redundant) {
        pairs.push_back({b.cost, static_cast<int>(pool.size())});
        pool.insert(pool.end(), b_sets, b_sets + m);
      }
    }
    count[node] = static_cast<int>(pairs.size()) - first[node];
  };

  for (int t = 0; t < n_tip; ++t) {
    const int* labels = &tip_labels[static_cast<size_t>(t) * n_orig_chars];
    const uint32_t primary = token_states[labels[block.primary_char]];
    can_absent[t] = (primary & absent_bits) != 0;
    // A secondary constrains nothing where its primary cannot be present.
    // It does count where the primary is "?": observing it is evidence that
    // the structure exists (T-374).
    can_present[t] = (primary & ~absent_bits) != 0;

    cand.clear();
    cand_pool.clear();
    if (can_present[t]) {
      cand.push_back({{0, 0}, 0});
      for (int j = 0; j < m; ++j) {
        // "-" is not a state that a secondary takes: where the structure is
        // present, it says nothing about which state occurs.  So drop it from
        // a polymorphism, and read a lone "-" as "?".  Hopkins & St John's own
        // code likewise never counts "-" as a mismatch.
        const uint32_t states =
          token_states[labels[block.secondary_chars[j]]] & ~inapp_bit;
        cand_pool.push_back(states ? states : ANY);
      }
    }
    if (can_absent[t]) add_absent_pair({0, 0});
    keep_useful(t);
  }

  auto absent_value = [&](int n) {
    return can_absent[n] ? value(absent[n]) : INF;
  };
  auto present_value = [&](int n) {
    return can_present[n] ? value(present[n]) : INF;
  };

  for (int node : tree.postorder) {
    const int ni = node - n_tip;
    const int kids[2] = {tree.left[ni], tree.right[ni]};

    // Node absent: each child is absent, or gains the structure.
    can_absent[node] = 1;
    for (int kid : kids) {
      const bool gain = present_value(kid) + 1 < absent_value(kid);
      const Cost& c = gain ? present[kid] : absent[kid];
      absent[node].changes += c.changes + (gain ? 1 : 0);
      absent[node].mismatches += c.mismatches;
    }

    // Node present: Fitch downpass on each secondary, for each combination of
    // the children's pairs.
    cand.clear();
    cand_pool.clear();
    for (int i = first[kids[0]]; i < first[kids[0]] + count[kids[0]]; ++i) {
      for (int k = first[kids[1]]; k < first[kids[1]] + count[kids[1]]; ++k) {
        const uint32_t* x = pool.data() + pairs[i].sets;
        const uint32_t* y = pool.data() + pairs[k].sets;
        Cost c = {pairs[i].cost.changes + pairs[k].cost.changes,
                  pairs[i].cost.mismatches + pairs[k].cost.mismatches};
        const int at = static_cast<int>(cand_pool.size());
        for (int j = 0; j < m; ++j) {
          uint32_t both = x[j] & y[j];
          if (!both) {
            both = x[j] | y[j];
            ++c.mismatches;
          }
          cand_pool.push_back(both);
        }
        if (!can_present[node] || value(c) < value(present[node])) {
          present[node] = c;
          can_present[node] = 1;
        }
        cand.push_back({c, at});
      }
    }
    add_absent_pair(absent[node]);
    keep_useful(node);
  }

  const int root = tree.postorder.back();
  return std::min(absent_value(root), present_value(root));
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
    hsj_total += block.weight * score_hierarchy_block(
        tree, block, alpha, tip_labels, n_orig_chars, ds.inapp_state,
        ds.token_states);
  }

  return fitch_total + hsj_total;
}

double hsj_score(TreeState& tree, const DataSet& ds)
{
  return hsj_score(tree, ds, ds.hierarchy_blocks, ds.hsj_alpha,
                   ds.tip_labels, ds.n_orig_chars);
}

} // namespace ts
