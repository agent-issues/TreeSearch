#ifndef TS_NA_NEIGHBOURS_H
#define TS_NA_NEIGHBOURS_H

// Exact scores of the TBR neighbours of a tree with inapplicable characters.
//
// The three-pass score (Brazeau et al. 2019; ts_fitch_na.h) cannot be split into
// the scores of the two halves of a cut tree, so a neighbour must be scored as a
// whole, which is slow.  Two devices avoid most of that work without changing any
// decision:
//
// 1. A lower bound that *can* be split.  Label each node with "-" or an
//    applicable state, and let a labelling cost its number of applicable regions
//    plus the number of state changes within them, less one.  The three-pass
//    score is the cost of some labelling (see below), so cannot be less than the
//    cost of the cheapest.  The cheapest is found by dynamic programming; the
//    result for a neighbour follows from one message about each of the edges
//    that are joined.  Messages have two levels, so fit one bit per state.
//
// 2. Where the bound does not rule a neighbour out, characters are scored
//    exactly, a block at a time, starting with those whose bound was loose on
//    the original tree.  Usually a single block settles the matter.  Only nodes
//    whose states differ from those of the original tree are evaluated.
//
// Why the three-pass score is the cost of a labelling: write E for the steps
// counted in the third pass at and below a node.  By induction, if any leaf below
// the node is "active" (subtree_actives), then for each state x in the node's
// down2 set there is a labelling of the subtree in which the node has state x,
// with (regions + changes) <= E + 1; and if none is, every leaf below can be
// labelled "-", at no cost.
//   - At a node that is "-", the regions of its children are separate; the third
//     pass adds a step exactly when both children have one.
//   - At an applicable node whose children's sets share an applicable state,
//     choosing that state unites two regions, and no step is added.
//   - At an applicable node whose children's sets do not intersect, any state of
//     either child costs at most one more change, and a step is added if both
//     children are active.
// The sets of an applicable node's children cannot intersect in "-" alone with
// both children active, for a child with an applicable first-pass state is made
// applicable by an applicable parent.
//
// Supports equal weights, implied weights (IW, XPIWE) and profile parsimony.

#include "ts_data.h"
#include "ts_tree.h"
#include <cstdint>
#include <memory>
#include <vector>

namespace ts {

class NaNeighbourScorer {
public:
  // `tree` must be fully scored, with its postorder current.  It is copied, so
  // may then be changed freely.
  NaNeighbourScorer(const TreeState& tree, const DataSet& ds);
  ~NaNeighbourScorer();
  NaNeighbourScorer(const NaNeighbourScorer&) = delete;
  NaNeighbourScorer& operator=(const NaNeighbourScorer&) = delete;

  // Cut the edge above `clip`, which must be neither the root nor its child.
  void cut(int clip);
  // Cut the edge on which the root sits.  The left child is the cut subtree.
  void cut_root();
  // Root the cut subtree on the edge between `rp` and its child `rc`, as numbered
  // in the original tree; or, if `rp` < 0, leave its root where it was.
  // `rp` must not be the top of the subtree, which would change nothing.
  // Must be called after each cut.
  void reroot(int rp, int rc);

  // After cut(): score with the subtree attached to the edge above `below`.
  // The result is the value of score_tree() if that is less than `limit`;
  // otherwise it is a lower bound on that value, and is at least `limit`.
  double score(int below, double limit);
  // After cut_root(): the same, with the other half rooted at `rp`, `rc`.
  double score_rooted(int rp, int rc, double limit);

private:
  struct Character;
  struct Block;
  class Engine;

  const DataSet& ds_;
  const int n_tip_, n_node_;
  const bool weighted_;
  std::vector<int> left_, right_, parent_, postorder_;   // indexed by node

  std::vector<Block> blocks_;       // applicable characters first
  int n_plain_ = 0;                 // number of blocks without inapplicables
  int words_ = 0;                   // state words per node
  std::vector<std::unique_ptr<Engine>> engines_;    // one per later block

  // Messages, `words_` per node.  down_: about the subtree below a node; up_:
  // about all else (within the cut subtree, for nodes that belong to it).
  std::vector<uint64_t> down_, up_;
  // Characters that gain a step at each node; a word per block
  std::vector<uint64_t> extra_;
  // For each edge of the remainder: `words_` intersections of the messages from
  // either side, then as many unions
  std::vector<uint64_t> edge_;
  std::vector<uint64_t> edge_credit_;       // A word per block
  std::vector<uint64_t> top_, top_credit_;  // Message from the cut subtree's root
  std::vector<uint64_t> other_, other_credit_;  // score_rooted(): as for an edge
  std::vector<uint64_t> buf_;

  // Restores down_ and extra_ after each cut
  std::vector<int> path_;
  std::vector<uint64_t> path_down_, path_extra_;

  // What is currently cut: the edge above clip_, or the root edge if n_tip_.
  // While an edge is cut, left_, right_ and parent_ bypass the clip's parent.
  int clip_ = -1, rp_ = -1, rc_ = -1;
  int spare_sibling_ = -1;     // sibling of clip_ in the original tree
  std::vector<int> stack_;
  unsigned cut_id_ = 0, root_id_ = 0;

  // Steps in the two halves, before joining them.  Equal weights: a total per
  // block.  Otherwise: a count per character, 64 to a block.
  std::vector<int64_t> steps_, base_steps_;
  std::vector<int> char_steps_, base_char_steps_;
  // Weighted: least cost of a pattern with at least so many steps
  std::vector<double> cost_;
  int cost_cols_ = 0;
  double fixed_cost_ = 0;           // Patterns with no active character
  bool bounded_ = true;
  std::vector<double> block_cost_;  // cost of char_steps_, by block
  std::vector<double> bound_;
  std::vector<int> pattern_steps_;

  void pack(const std::vector<char>& loose);
  void prepare_costs();
  void restore_path();
  // Message about two subtrees that meet at a node, sent rootward (or, if
  // `to_child`, to a child of that node); and characters that gain a step
  void join(const uint64_t* a, const uint64_t* b, uint64_t* out,
            uint64_t* extra, bool to_child) const;
  void add_steps(const uint64_t* extra, int sign, std::vector<int64_t>& steps,
                 std::vector<int>& char_steps) const;
  void add_block(size_t b, uint64_t bits, int sign);
  void set_halves(int a, int b);
  void set_top(int top);
  void sync(Engine& engine);
  void set_edge(const uint64_t* a, const uint64_t* b, uint64_t* edge,
                uint64_t* credit) const;
  void fill_up(int top);
  void message_from(int rp, int rc, int top, uint64_t* out,
                    uint64_t* credit) const;
  template <typename Attach>
  double evaluate(const uint64_t* edge, const uint64_t* credit, double limit,
                  Attach attach);
  double pattern_cost(int block, int bit, int steps) const {
    return cost_[row(block, bit) + steps];
  }
  size_t row(int block, int bit) const;
  int64_t weigh(int block, uint64_t bits) const;
};

} // namespace ts

#endif // TS_NA_NEIGHBOURS_H
