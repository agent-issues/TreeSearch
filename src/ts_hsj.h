#ifndef TS_HSJ_H
#define TS_HSJ_H

// Hopkins & St. John (2021) scoring for hierarchical characters.
//
// Each hierarchy block consists of a controlling primary character
// (absent/present) and m secondary characters that are applicable only
// when the primary is present. The contribution of each block to the
// tree score is the minimum, over every labelling of the internal nodes, of
// the HSJ dissimilarity summed over branches.  This is the paper's definition
// of the score.  It is not always what the paper's Algorithm 1 returns, as
// that fixes the secondary labels before it resolves the primary; see
// score_hierarchy_block() for how the two are resolved together.
//
// Non-hierarchy characters are scored via standard Fitch.

#include "ts_data.h"
#include "ts_tree.h"
#include <vector>

namespace ts {

// Compute adjusted pattern weights that exclude hierarchy characters.
//
// Given a hierarchy specification and the phyDat index (mapping original
// characters to pattern indices), returns a copy of weight_r with hierarchy
// characters' contributions subtracted.  Patterns that only appear in
// hierarchy characters will have weight 0 and be dropped by build_dataset().
//
// index_r:    n_orig_chars vector; index_r[c] = pattern index (0-based) for
//             original character c.
// weight_r:   n_patterns vector; pattern frequencies (original weights).
// hierarchy_chars: vector of original character indices (0-based) belonging
//                  to any hierarchy block.
// n_patterns: number of unique patterns.
//
// Returns: adjusted weight vector of length n_patterns.
std::vector<int> partition_weights(
    const int* index_r, int n_orig_chars,
    const int* weight_r, int n_patterns,
    const std::vector<int>& hierarchy_chars);

// Score a tree under the HSJ dissimilarity-metric criterion.
//
// Characters referenced by hierarchy_blocks are scored via the HSJ
// algorithm; all other characters are scored via standard Fitch.
//
// tree: must be in valid postorder; states will be modified.
// ds: dataset (used for non-hierarchy characters AND hierarchy data)
// hierarchy_blocks: hierarchy specification
// alpha: HSJ scaling parameter in [0, 1]
// tip_labels: per-tip, per-original-char labels (0-based TOKEN/allLevels
//   index -- NOT a state index; translate via ds.token_states before
//   comparing to a HierarchyBlock's absent_state or to ds.inapp_state, both
//   of which are state indices; see T-375/T-376 and DataSet::token_states).
//   Layout: tip_labels[tip * n_orig_chars + char]. This is the full
//   (uncompressed) original matrix needed for secondary character matching.
// n_orig_chars: number of original characters (before compression)
//
// Returns total tree score (Fitch for non-hierarchy + HSJ for hierarchy).
double hsj_score(
    TreeState& tree,
    const DataSet& ds,
    const std::vector<HierarchyBlock>& hierarchy_blocks,
    double alpha,
    const std::vector<int>& tip_labels,
    int n_orig_chars);

// One hierarchy block, for use with TermNeighbours (ts_neighbours.h) and by
// hsj_score().  See ts_hsj.cpp for what a message holds, and why it suffices.
// Branch costs are symmetric, so messages pass up and down in the same way.
class HsjTerm {
public:
  // Costs are held as whole counts of primary changes and secondary mismatches,
  // so that sums are exact and a score does not depend on addition order.
  struct Cost {
    int changes;
    int mismatches;
  };
  struct Message {
    Cost absent;        // cheapest cost with the near node absent
    Cost present;       // ... and present
    bool can_absent;
    bool can_present;
    int first;          // surviving pairs: [first, first + count)
    int count;
  };
  struct Mark {
    size_t pairs;
    size_t sets;
  };

  // `tip_labels` and `token_states` must outlive the object.
  HsjTerm(const HierarchyBlock& block, double alpha,
          const std::vector<int>& tip_labels, int n_orig_chars,
          int inapp_state, const std::vector<uint32_t>& token_states);

  Message tip(int t);
  Message root();
  Message up(const Message& a, const Message& b) { return join(a, b); }
  Message down(const Message& a, const Message& b) { return join(a, b); }
  // Score multiplied by the weight of the block
  double close(const Message& a, const Message& b, const Message& c) const;
  Mark mark() const { return {pairs_.size(), sets_.size()}; }
  void rewind(const Mark& m);
  void reserve(size_t n_message);

private:
  struct Pair {
    Cost cost;
    int sets;  // offset into the pool of Fitch sets
  };

  double value(const Cost& c) const { return c.changes + unit_ * c.mismatches; }
  // Cheapest cost, given that the far end of the edge is absent
  Cost if_absent(const Message& x) const;
  Message join(const Message& a, const Message& b);
  void add_absent_pair(const Cost& c);
  // Retain in `out` the candidates that no other candidate makes redundant
  void keep_useful(Message& out);

  const HierarchyBlock block_;
  const double alpha_;
  const double unit_;
  const std::vector<int>* tip_labels_;
  const int n_orig_chars_;
  const uint32_t inapp_bit_;
  const uint32_t absent_bits_;
  const std::vector<uint32_t>* token_states_;

  std::vector<Pair> pairs_;       // surviving pairs, message by message
  std::vector<uint32_t> sets_;    // their Fitch sets, one per secondary
  std::vector<Pair> cand_;
  std::vector<uint32_t> cand_sets_;
};

// Convenience overload using hierarchy data stored in DataSet.
// Requires ds.scoring_mode == HSJ with hierarchy fields populated.
double hsj_score(TreeState& tree, const DataSet& ds);

} // namespace ts

#endif // TS_HSJ_H
