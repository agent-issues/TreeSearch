#ifndef TS_NEIGHBOURS_H
#define TS_NEIGHBOURS_H

// Exact scores of the SPR neighbours of a rooted tree, for the terms that
// hierarchical characters add to the Fitch score ("hsj" and "xform").
//
// Rescoring a neighbour from scratch visits every node.  Here that price is
// paid a few times per clipped subtree instead of once per neighbour: each edge
// stores a message that summarizes everything below it, and another for
// everything above it, so a neighbour is scored by joining three messages.
//
// The position of the root is respected, so scores are exact even where they
// depend on it, as with asymmetric step matrices.

#include "ts_data.h"
#include <memory>
#include <vector>

namespace ts {

class NeighbourScorer {
public:
  virtual ~NeighbourScorer() = default;

  // Set the tree whose neighbours are to be scored.  Arrays follow the
  // conventions of TreeState; the root is n_tip.  They are copied, so the tree
  // may then be rearranged freely.
  virtual void set_tree(const std::vector<int>& left,
                        const std::vector<int>& right,
                        const std::vector<int>& parent,
                        const std::vector<int>& postorder) = 0;

  // Score every regraft of the subtree at `clip`, which must not be the root
  // or a child of the root.
  virtual void set_regrafts(int clip) = 0;

  // Score every rerooting of the subtree at `clip`, left in its place.
  // `clip` may be a child of the root.
  virtual void set_rerootings(int clip) = 0;

  // Score of the tree itself.
  double score() const { return score_; }

  // After set_regrafts(): score on moving the subtree to the edge above `below`.
  double regraft(int below) const { return regraft_[below]; }

  // After set_rerootings(): score on rerooting the subtree on the edge above
  // `below`, a node in the subtree that is neither `clip` nor its child.
  double rerooting(int below) const { return rerooting_[below]; }

protected:
  double score_ = 0.0;
  std::vector<double> regraft_, rerooting_;
};

// Scorer for the non-Fitch characters of `ds`; null if its scoring mode
// has none.
std::unique_ptr<NeighbourScorer> make_neighbour_scorer(const DataSet& ds);

// `Term` scores one character (or block of characters).  It must provide:
//   Message               a small, copyable handle to a message
//   Message tip(int t)    everything at or below tip t
//   Message root()        what lies above the root, i.e. nothing
//   Message up(a, b)      join a and b at a node; pass the result to its parent
//   Message down(a, b)    join a and b at a node; pass the result to a child
//   double close(a, b, c) score of a tree in which a, b and c meet at a node
//   mark(), rewind(mark)  discard the messages created since mark()
template <class Term>
class TermNeighbours : public NeighbourScorer {
public:
  TermNeighbours(int n_tip, std::vector<Term> terms) : n_tip_(n_tip) {
    for (Term& term : terms) work_.emplace_back(std::move(term));
  }

  void set_tree(const std::vector<int>& left, const std::vector<int>& right,
                const std::vector<int>& parent,
                const std::vector<int>& postorder) override {
    left_ = left;
    right_ = right;
    parent_ = parent;
    const int n_node = n_tip_ + static_cast<int>(left_.size());
    regraft_.assign(n_node, 0.0);
    rerooting_.assign(n_node, 0.0);
    score_ = 0.0;

    for (Work& w : work_) {
      w.term.rewind(w.start);
      w.below.resize(n_node);
      w.above.resize(n_node);
      w.clipped_above.resize(n_node);
      w.from_clip.resize(n_node);

      for (int tip = 0; tip < n_tip_; ++tip) w.below[tip] = w.term.tip(tip);
      w.above[n_tip_] = w.term.root();
      for (int node : postorder) {
        const Message& l = w.below[left_[node - n_tip_]];
        const Message& r = w.below[right_[node - n_tip_]];
        if (node == n_tip_) {
          score_ += w.term.close(w.above[n_tip_], l, r);
        } else {
          w.below[node] = w.term.up(l, r);
        }
      }
      w.clipped_below = w.below;

      for (auto it = postorder.rbegin(); it != postorder.rend(); ++it) {
        const int l = left_[*it - n_tip_];
        const int r = right_[*it - n_tip_];
        w.above[l] = w.term.down(w.above[*it], w.below[r]);
        w.above[r] = w.term.down(w.above[*it], w.below[l]);
      }
      w.ready = w.term.mark();
    }
  }

  void set_regrafts(int clip) override {
    const int nx = parent_[clip];
    const int nz = parent_[nx];
    const int sister =
        left_[nx - n_tip_] == clip ? right_[nx - n_tip_] : left_[nx - n_tip_];
    // Children of a node once the clipped subtree and its parent are removed
    auto child = [&](int node, int i) {
      const int c = i == 0 ? left_[node - n_tip_] : right_[node - n_tip_];
      return c == nx ? sister : c;
    };

    std::fill(regraft_.begin(), regraft_.end(), 0.0);
    for (Work& w : work_) {
      w.term.rewind(w.ready);
      // Only the ancestors of the clipped subtree have changed below
      for (int node = nz; node != n_tip_; node = parent_[node]) {
        w.clipped_below[node] = w.term.up(w.clipped_below[child(node, 0)],
                                          w.clipped_below[child(node, 1)]);
      }

      w.clipped_above[n_tip_] = w.above[n_tip_];
      stack_.assign(1, n_tip_);
      while (!stack_.empty()) {
        const int node = stack_.back();
        stack_.pop_back();
        for (int i = 0; i < 2; ++i) {
          const int c = child(node, i);
          w.clipped_above[c] = w.term.down(w.clipped_above[node],
                                           w.clipped_below[child(node, 1 - i)]);
          regraft_[c] += w.term.close(w.clipped_above[c], w.clipped_below[c],
                                      w.below[clip]);
          if (c >= n_tip_) stack_.push_back(c);
        }
      }

      // Restore the ancestors, ready for the next subtree
      for (int node = nz; node != n_tip_; node = parent_[node]) {
        w.clipped_below[node] = w.below[node];
      }
    }
  }

  void set_rerootings(int clip) override {
    std::fill(rerooting_.begin(), rerooting_.end(), 0.0);
    if (clip < n_tip_) return;

    const int top[2] = {left_[clip - n_tip_], right_[clip - n_tip_]};
    for (Work& w : work_) {
      w.term.rewind(w.ready);
      stack_.clear();
      // With its root elsewhere, `clip` lies in the middle of an edge, and each
      // of its children hangs from the other.
      for (int i = 0; i < 2; ++i) {
        w.from_clip[top[i]] = w.below[top[1 - i]];
        if (top[i] >= n_tip_) stack_.push_back(top[i]);
      }
      while (!stack_.empty()) {
        const int node = stack_.back();
        stack_.pop_back();
        const int children[2] = {left_[node - n_tip_], right_[node - n_tip_]};
        for (int i = 0; i < 2; ++i) {
          const int c = children[i];
          // What was above `node` now lies below it, so this goes up
          w.from_clip[c] = w.term.up(w.from_clip[node],
                                     w.below[children[1 - i]]);
          rerooting_[c] += w.term.close(w.above[clip], w.from_clip[c],
                                        w.below[c]);
          if (c >= n_tip_) stack_.push_back(c);
        }
      }
    }
  }

private:
  using Message = typename Term::Message;
  using Mark = typename Term::Mark;

  struct Work {
    explicit Work(Term t) : term(std::move(t)), start(term.mark()),
                            ready(start) {}
    Term term;
    Mark start;   // no messages
    Mark ready;   // messages of the tree itself
    std::vector<Message> below;   // from the subtree at a node, to its parent
    std::vector<Message> above;   // from the rest of the tree, to the node
    // As above, for the tree without its clipped subtree
    std::vector<Message> clipped_below, clipped_above;
    std::vector<Message> from_clip;   // from the rest of a rerooted subtree
  };

  int n_tip_;
  std::vector<int> left_, right_, parent_;
  std::vector<Work> work_;
  std::vector<int> stack_;
};

} // namespace ts

#endif // TS_NEIGHBOURS_H
