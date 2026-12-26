#include "ts_na_neighbours.h"
#include "ts_fitch.h"
#include <algorithm>

namespace ts {

// One active character, and where to find its states
struct NaNeighbourScorer::Character {
  int block, bit;              // in ds.blocks
  std::vector<int> states;     // in order; "-" first if applicable
  bool loose;
};

// Characters are repacked with only as many state planes as they need.  State s
// is redundant if every leaf whose token includes s also includes some other
// state t: unions and intersections of such tokens keep that property, so s never
// decides whether an intersection is empty.  This matters where a few characters
// have many states, for build_dataset() gives every character the same planes.
struct NaNeighbourScorer::Block {
  int off;                     // word offset within a state set
  int k;                       // number of states; 0 is "-" if has_na
  bool has_na;
  int weight;
  bool loose;
  uint64_t active, upweight;
  uint64_t required;           // characters with a leaf that must be applicable
  std::vector<int> pattern;
};

// --- Exact scores -----------------------------------------------------------
//
// A working copy of the tree, and of the states that fitch_na_score() would
// compute for one block of characters with inapplicable tokens.  Rearrangements
// are applied in stages (cut; reroot the cut subtree; reattach), each of which can
// be undone alone, so neighbours that share a stage share its cost.
class NaNeighbourScorer::Engine {
public:
  // Characters are those of `blk`; `tips` holds their tokens, blk.k words a tip.
  Engine(const NaNeighbourScorer& owner, const Block& blk, const uint64_t* tips,
         size_t tip_stride);

  struct Mark {
    size_t n_state, n_link;
    int64_t steps;
  };
  Mark mark() const { return {state_log_.size(), link_log_.size(), steps_}; }
  // Undo every change made since `m` was taken.
  void undo(const Mark& m);

  // Cut the edge above `clip`.  Its parent stays above it as a spare node,
  // joined to nothing else.
  void cut(int clip);
  void reroot_cut(int clip, int rp, int rc);
  // Attach the cut subtree, whose top is now `top` and spare node `nx`, to the
  // edge above `below`.
  void attach(int nx, int top, int below);
  // Reroot the subtree at `half`, a child of the root, leaving it joined there.
  void reroot_half(int half, int rp, int rc);

  int64_t steps() const { return steps_; }                // Equal weights
  const int* char_steps() const { return char_steps_; }   // Other weights

  // Stage that has been applied, as numbered by the owner
  unsigned cut_id = 0, root_id = 0;
  Mark uncut, unrooted;

private:
  const int n_tip_, n_node_;
  const bool weighted_;
  const int k_;
  const int weight_;
  const uint64_t active_, upweight_;

  // Per node: k_ words each of prelim, final, down2 and subtree_actives states;
  // then the characters that add a step.
  enum Field { PRELIM, FINAL, DOWN2, ACTIVE, COST };
  std::vector<uint64_t> state_;
  const size_t stride_;
  std::vector<int> left_, right_, parent_;    // all indexed by node
  int64_t steps_ = 0;
  int char_steps_[64] = {};

  struct StateChange { size_t at; uint64_t old; };
  struct LinkChange { int* at; int old; };
  std::vector<StateChange> state_log_;
  std::vector<LinkChange> link_log_;

  // Scratch
  std::vector<int> stamp_seed_, stamp_down_, stamp_third_;
  int stamp_ = 0;
  std::vector<int> visited_, stack_, path_;

  uint64_t* at(int node, Field field) {
    return &state_[static_cast<size_t>(node) * stride_ + field * k_];
  }
  void link(int& slot, int value) {
    link_log_.push_back({&slot, slot});
    slot = value;
  }
  void replace_child(int node, int from, int to) {
    link(left_[node] == from ? left_[node] : right_[node], to);
  }
  bool store(uint64_t* slot, uint64_t value) {
    if (*slot == value) return false;
    state_log_.push_back({static_cast<size_t>(slot - state_.data()), *slot});
    *slot = value;
    return true;
  }
  void store_cost(int node, uint64_t value);
  void count(uint64_t gained, uint64_t lost);

  // Evaluate one node.  Returns whether states used by other nodes changed.
  bool eval_first(int node);   // First downpass
  bool eval_second(int node);  // First uppass; also evaluates tips
  bool eval_third(int node);   // Second downpass

  void reverse_path(int top, int rp, int rc);
  // Re-evaluate states after the children of each node stamped as a seed have
  // changed.  The seeds must be the first few nodes on the path from `lowest`
  // to `end`, the last node that may be evaluated.
  void update(int lowest, int end);
  void seed(int node) { stamp_seed_[node] = stamp_; }
};

NaNeighbourScorer::Engine::Engine(const NaNeighbourScorer& owner,
                                  const Block& blk, const uint64_t* tips,
                                  size_t tip_stride)
    : n_tip_(owner.n_tip_), n_node_(owner.n_node_), weighted_(owner.weighted_),
      k_(blk.k), weight_(blk.weight), active_(blk.active),
      upweight_(blk.upweight), stride_(4 * static_cast<size_t>(blk.k) + 1),
      left_(owner.left_), right_(owner.right_), parent_(owner.parent_),
      stamp_seed_(n_node_, 0), stamp_down_(n_node_, 0),
      stamp_third_(n_node_, 0) {
  state_.assign(stride_ * n_node_, 0);
  for (int tip = 0; tip < n_tip_; ++tip) {
    // Down2 states of tips, except "-", are those of the first downpass
    std::copy_n(tips + tip * tip_stride, k_, at(tip, PRELIM));
    std::copy_n(tips + tip * tip_stride, k_, at(tip, DOWN2));
  }
  const std::vector<int>& postorder = owner.postorder_;
  for (int node : postorder) eval_first(node);
  for (size_t i = postorder.size(); i-- > 0; ) eval_second(postorder[i]);
  for (int tip = 0; tip < n_tip_; ++tip) eval_second(tip);
  for (int node : postorder) eval_third(node);
  state_log_.clear();
}

inline void NaNeighbourScorer::Engine::count(uint64_t gained, uint64_t lost) {
  if (weighted_) {
    for (; gained; gained &= gained - 1) ++char_steps_[ctz64(gained)];
    for (; lost; lost &= lost - 1) --char_steps_[ctz64(lost)];
  } else {
    int n = popcount64(gained) - popcount64(lost);
    if (upweight_) n += popcount64(gained & upweight_) - popcount64(lost & upweight_);
    steps_ += static_cast<int64_t>(weight_) * n;
  }
}

inline void NaNeighbourScorer::Engine::store_cost(int node, uint64_t value) {
  uint64_t* slot = at(node, COST);
  const uint64_t old = *slot;
  if (store(slot, value)) count(value & ~old, old & ~value);
}

void NaNeighbourScorer::Engine::undo(const Mark& m) {
  while (state_log_.size() > m.n_state) {
    const StateChange& change = state_log_.back();
    if (weighted_ && change.at % stride_ == stride_ - 1) {
      const uint64_t now = state_[change.at];
      count(change.old & ~now, now & ~change.old);
    }
    state_[change.at] = change.old;
    state_log_.pop_back();
  }
  while (link_log_.size() > m.n_link) {
    *link_log_.back().at = link_log_.back().old;
    link_log_.pop_back();
  }
  steps_ = m.steps;
}

// The logic of these three functions must match fitch_na_score().

bool NaNeighbourScorer::Engine::eval_first(int node) {
  const uint64_t* L = at(left_[node], PRELIM);
  const uint64_t* R = at(right_[node], PRELIM);
  uint64_t* N = at(node, PRELIM);
  uint64_t I_app = 0, L_app = 0, R_app = 0;
  for (int s = 1; s < k_; ++s) {
    I_app |= L[s] & R[s];
    L_app |= L[s];
    R_app |= R[s];
  }
  const uint64_t I0 = L[0] & R[0];
  const uint64_t both_app = L_app & R_app;
  const uint64_t keep = I_app | (I0 & ~both_app);
  const uint64_t strip = ~I0 & ~I_app & both_app;
  bool changed = store(&N[0], (I0 & keep) | ((L[0] | R[0]) & ~keep & ~strip));
  for (int s = 1; s < k_; ++s) {
    changed |= store(&N[s], (L[s] & R[s] & keep) | ((L[s] | R[s]) & ~keep));
  }
  return changed;
}

bool NaNeighbourScorer::Engine::eval_second(int node) {
  const uint64_t* N = at(node, PRELIM);
  uint64_t* F = at(node, FINAL);
  bool changed = false;
  if (node == n_tip_) {
    for (int s = 0; s < k_; ++s) changed |= store(&F[s], N[s]);
    return changed;
  }

  const uint64_t* A = at(parent_[node], FINAL);
  uint64_t anc_app = 0;
  for (int s = 1; s < k_; ++s) anc_app |= A[s];

  if (node < n_tip_) {
    uint64_t any = 0;
    for (int s = 0; s < k_; ++s) any |= N[s] & A[s];
    // A tip's final and down2 states are identical, and no other node reads the
    // final states of a tip.  Its applicable states are always those of N.
    changed |= store(at(node, DOWN2), N[0] & ~(any & anc_app));
    uint64_t* act = at(node, ACTIVE);
    for (int s = 1; s < k_; ++s) changed |= store(&act[s], N[s] & (A[s] | ~any));
    return changed;
  }

  const uint64_t* L = at(left_[node], PRELIM);
  const uint64_t* R = at(right_[node], PRELIM);
  uint64_t app = 0, children_app = 0;
  for (int s = 1; s < k_; ++s) {
    app |= N[s];
    children_app |= L[s] | R[s];
  }
  const uint64_t anc_is_NA = A[0] & ~anc_app;
  const uint64_t pass = ~N[0] & active_;
  const uint64_t strip = N[0] & app & ~anc_is_NA;
  const uint64_t children = N[0] & ~app & ~anc_is_NA & children_app;
  changed |= store(&F[0], active_ & ~pass & ~strip & ~children);
  for (int s = 1; s < k_; ++s) {
    changed |= store(&F[s], (N[s] & (pass | strip)) | ((L[s] | R[s]) & children));
  }
  return changed;
}

bool NaNeighbourScorer::Engine::eval_third(int node) {
  const uint64_t* F = at(node, FINAL);
  const uint64_t* L = at(left_[node], DOWN2);
  const uint64_t* R = at(right_[node], DOWN2);
  const uint64_t* la = at(left_[node], ACTIVE);
  const uint64_t* ra = at(right_[node], ACTIVE);
  uint64_t* D = at(node, DOWN2);
  uint64_t* act = at(node, ACTIVE);
  uint64_t app = 0, I_app = 0, l_act = 0, r_act = 0;
  for (int s = 1; s < k_; ++s) {
    app |= F[s];
    I_app |= L[s] & R[s];
    l_act |= la[s];
    r_act |= ra[s];
  }
  const uint64_t any = I_app | (L[0] & R[0]);
  store_cost(node, l_act & r_act & ~(app & any) & active_);

  bool changed = store(&D[0], (~app | (any & ~I_app)) & active_);
  for (int s = 1; s < k_; ++s) {
    changed |= store(&D[s], app & ((L[s] & R[s]) | ((L[s] | R[s]) & ~any)));
    changed |= store(&act[s], la[s] | ra[s]);
  }
  return changed;
}

void NaNeighbourScorer::Engine::update(int lowest, int end) {
  // First downpass
  int top = lowest;
  for (int node = lowest; ; node = parent_[node]) {
    const bool changed = eval_first(node);
    stamp_down_[node] = stamp_;
    top = node;
    if (node == end) break;
    if (!changed && stamp_seed_[parent_[node]] != stamp_) break;
  }

  // First uppass, from the highest node reached.  A node must be evaluated if
  // its own first-pass states or its children's changed, or its parent did, or
  // its parent's final states changed.
  visited_.clear();
  stack_.clear();
  stack_.push_back(top);
  while (!stack_.empty()) {
    const int node = stack_.back();
    stack_.pop_back();
    const bool changed = eval_second(node);
    if (node < n_tip_) {
      if (changed) stamp_third_[parent_[node]] = stamp_;
      continue;
    }
    visited_.push_back(node);
    const bool all = changed || stamp_seed_[node] == stamp_;
    if (all) stamp_third_[node] = stamp_;
    for (const int child : {left_[node], right_[node]}) {
      if (all || stamp_down_[child] == stamp_) stack_.push_back(child);
    }
  }

  // Second downpass.  Each node precedes its descendants in visited_.
  for (size_t i = visited_.size(); i-- > 0; ) {
    const int node = visited_[i];
    if (stamp_third_[node] == stamp_ && eval_third(node) && node != end) {
      stamp_third_[parent_[node]] = stamp_;
    }
  }
  while (top != end && stamp_third_[parent_[top]] == stamp_) {
    top = parent_[top];
    if (eval_third(top) && top != end) stamp_third_[parent_[top]] = stamp_;
  }
}

void NaNeighbourScorer::Engine::cut(int clip) {
  ++stamp_;
  const int nx = parent_[clip];
  const int nz = parent_[nx];
  const int ns = left_[nx] == clip ? right_[nx] : left_[nx];
  replace_child(nz, nx, ns);
  link(parent_[ns], nz);
  store_cost(nx, 0);      // The spare node counts for nothing until attached
  seed(nz);
  update(nz, n_tip_);
}

// Reverse the links between `top` and `rp`, so that `rp` becomes the top of the
// subtree, with children `rc` and its former parent.  Seeds the nodes whose
// children change.  The caller sets the links between `rp` and its new parent.
// Matches apply_tbr_move().
void NaNeighbourScorer::Engine::reverse_path(int top, int rp, int rc) {
  path_.clear();
  for (int node = rp; node != top; node = parent_[node]) path_.push_back(node);
  path_.push_back(top);
  std::reverse(path_.begin(), path_.end());
  for (size_t j = 0; j + 1 < path_.size(); ++j) {
    const int a = path_[j];
    const int b = path_[j + 1];
    const int keep = j + 2 < path_.size() ? path_[j + 2] : rc;
    const int moved = left_[b] == keep ? right_[b] : left_[b];
    replace_child(a, b, moved);
    link(parent_[moved], a);
    replace_child(b, moved, a);
    link(parent_[a], b);
    seed(a);
  }
  seed(rp);
}

void NaNeighbourScorer::Engine::reroot_cut(int clip, int rp, int rc) {
  ++stamp_;
  const int nx = parent_[clip];
  reverse_path(clip, rp, rc);
  link(parent_[rp], nx);
  update(clip, rp);
}

void NaNeighbourScorer::Engine::attach(int nx, int top, int below) {
  ++stamp_;
  const int above = parent_[below];
  replace_child(above, below, nx);
  link(parent_[nx], above);
  link(left_[nx], top);
  link(right_[nx], below);
  link(parent_[below], nx);
  seed(nx);
  seed(above);
  update(nx, n_tip_);
}

void NaNeighbourScorer::Engine::reroot_half(int half, int rp, int rc) {
  ++stamp_;
  reverse_path(half, rp, rc);
  link(parent_[rp], n_tip_);
  replace_child(n_tip_, half, rp);
  seed(n_tip_);
  update(half, n_tip_);
}

// --- Preparation --------------------------------------------------------------

NaNeighbourScorer::~NaNeighbourScorer() = default;

NaNeighbourScorer::NaNeighbourScorer(const TreeState& tree, const DataSet& ds)
    : ds_(ds), n_tip_(tree.n_tip), n_node_(tree.n_node),
      weighted_(ds.scoring_mode == ScoringMode::IW ||
                ds.scoring_mode == ScoringMode::XPIWE ||
                ds.scoring_mode == ScoringMode::PROFILE),
      left_(n_node_, -1), right_(n_node_, -1), parent_(tree.parent),
      postorder_(tree.postorder) {
  std::copy(tree.left.begin(), tree.left.end(), left_.begin() + n_tip_);
  std::copy(tree.right.begin(), tree.right.end(), right_.begin() + n_tip_);

  // See on which patterns the bound falls short of the score of this tree
  pack({});
  std::vector<int> actual(ds.n_patterns, 0), least(ds.n_patterns, 0);
  extract_char_steps(tree, ds, actual);
  const int n_blocks = static_cast<int>(blocks_.size());
  const uint64_t* root = &down_[static_cast<size_t>(n_tip_) * words_];
  for (int b = n_plain_; b < n_blocks; ++b) {
    const Block& blk = blocks_[b];
    const auto add = [&](uint64_t bits, int n) {
      for (; bits; bits &= bits - 1) least[blk.pattern[ctz64(bits)]] += n;
    };
    for (int node : postorder_) add(extra_[static_cast<size_t>(node) * n_blocks + b], 1);
    add(blk.active & ~root[blk.off], 1);
    add(blk.required, -1);
  }
  std::vector<char> loose(ds.n_patterns, 0);
  for (int p = 0; p < ds.n_patterns; ++p) loose[p] = actual[p] > least[p];
  pack(loose);

  for (size_t b = n_plain_; b < blocks_.size(); ++b) {
    engines_.emplace_back(new Engine(*this, blocks_[b], &up_[blocks_[b].off],
                                     words_));
  }
  if (weighted_) prepare_costs();

  // Above the root there is nothing, so a region at the root costs a step
  for (const Block& blk : blocks_) {
    uint64_t* U = &up_[static_cast<size_t>(n_tip_) * words_ + blk.off];
    std::fill_n(U, blk.k, 0);
    if (blk.has_na) U[0] = blk.active; else std::fill_n(U, blk.k, blk.active);
  }
}

// Sets blocks_, and messages and steps for the original tree.  `loose` flags
// patterns that belong in the first blocks with inapplicables.  Leaves the tokens
// of the tips in up_.
void NaNeighbourScorer::pack(const std::vector<char>& loose) {
  std::vector<Character> chars;
  for (int b = 0; b < ds_.n_blocks; ++b) {
    const CharBlock& blk = ds_.blocks[b];
    if (blk.active_mask == 0) continue;
    const int k = blk.n_states;
    const int first = blk.has_inapplicable ? 1 : 0;   // "-" is never redundant

    // without[s * k + t]: characters with a leaf that has state s but not t
    std::vector<uint64_t> without(static_cast<size_t>(k) * k, 0);
    for (int tip = 0; tip < n_tip_; ++tip) {
      const uint64_t* T = &ds_.tip_states[
          static_cast<size_t>(tip) * ds_.total_words + ds_.block_word_offset[b]];
      for (int s = first; s < k; ++s) {
        if (!T[s]) continue;
        for (int t = first; t < k; ++t) without[s * k + t] |= T[s] & ~T[t];
      }
    }
    std::vector<uint64_t> redundant(k, 0);
    for (int s = first; s < k; ++s) {
      for (int t = first; t < k; ++t) {
        if (s == t) continue;
        // Of two states that always occur together, keep the first
        redundant[s] |= ~without[s * k + t] &
                        (t < s ? ~uint64_t(0) : without[t * k + s]);
      }
    }
    for (uint64_t left = blk.active_mask; left; left &= left - 1) {
      Character ch;
      ch.block = b;
      ch.bit = ctz64(left);
      ch.loose = !loose.empty() && loose[blk.pattern_index[ch.bit]];
      for (int s = 0; s < k; ++s) {
        if (!(redundant[s] >> ch.bit & 1)) ch.states.push_back(s);
      }
      chars.push_back(std::move(ch));
    }
  }

  const auto has_na = [&](const Character& ch) {
    return ds_.blocks[ch.block].has_inapplicable;
  };
  const auto weight = [&](const Character& ch) {
    return weighted_ ? 1 : ds_.blocks[ch.block].weight;
  };
  std::stable_sort(chars.begin(), chars.end(),
                   [&](const Character& a, const Character& b) {
    if (has_na(a) != has_na(b)) return has_na(b);
    if (has_na(a) && a.loose != b.loose) return a.loose;
    if (weight(a) != weight(b)) return weight(a) > weight(b);
    return a.states.size() < b.states.size();
  });

  blocks_.clear();
  words_ = 0;
  n_plain_ = 0;
  for (const Character& ch : chars) {
    const CharBlock& from = ds_.blocks[ch.block];
    const bool na = has_na(ch);
    if (blocks_.empty() || blocks_.back().pattern.size() == 64 ||
        blocks_.back().has_na != na || blocks_.back().weight != weight(ch) ||
        (na && blocks_.back().loose != ch.loose)) {
      blocks_.push_back({words_, 0, na, weight(ch), na && ch.loose, 0, 0, 0, {}});
      if (!na) ++n_plain_;
    }
    Block& blk = blocks_.back();
    const uint64_t bit = uint64_t(1) << blk.pattern.size();
    blk.active |= bit;
    if (from.upweight_mask >> ch.bit & 1) blk.upweight |= bit;
    blk.pattern.push_back(from.pattern_index[ch.bit]);
    const int k = static_cast<int>(ch.states.size());
    words_ += std::max(0, k - blk.k);
    blk.k = std::max(blk.k, k);
  }

  const int n_blocks = static_cast<int>(blocks_.size());
  const size_t n_words = static_cast<size_t>(n_node_) * words_;
  const size_t n_masks = static_cast<size_t>(n_node_) * n_blocks;
  down_.assign(n_words, 0);
  up_.assign(n_words, 0);
  edge_.assign(2 * n_words, 0);
  extra_.assign(n_masks, 0);
  edge_credit_.assign(n_masks, 0);
  top_.assign(words_, 0);
  top_credit_.assign(n_blocks, 0);
  other_.assign(2 * static_cast<size_t>(words_), 0);
  other_credit_.assign(n_blocks, 0);
  buf_.assign(words_, 0);
  bound_.assign(n_blocks, 0);
  block_cost_.assign(n_blocks, 0);

  size_t i = 0;
  for (Block& blk : blocks_) {
    for (size_t bit = 0; bit < blk.pattern.size(); ++bit, ++i) {
      const Character& ch = chars[i];
      const int from = ds_.block_word_offset[ch.block];
      for (int tip = 0; tip < n_tip_; ++tip) {
        const uint64_t* T =
            &ds_.tip_states[static_cast<size_t>(tip) * ds_.total_words + from];
        uint64_t* to = &up_[static_cast<size_t>(tip) * words_ + blk.off];
        for (size_t s = 0; s < ch.states.size(); ++s) {
          to[s] |= (T[ch.states[s]] >> ch.bit & 1) << bit;
        }
      }
    }
    // A tip that may be "-" places no demand on its parent
    for (int tip = 0; tip < n_tip_; ++tip) {
      const size_t at = static_cast<size_t>(tip) * words_ + blk.off;
      const uint64_t any_state = blk.has_na ? up_[at] : 0;
      for (int s = 0; s < blk.k; ++s) down_[at + s] = up_[at + s] | any_state;
      if (blk.has_na) blk.required |= blk.active & ~up_[at];
    }
  }

  base_steps_.assign(n_blocks, 0);
  base_char_steps_.assign(weighted_ ? 64 * static_cast<size_t>(n_blocks) : 0, 0);
  for (int node : postorder_) {
    uint64_t* extra = &extra_[static_cast<size_t>(node) * n_blocks];
    join(&down_[static_cast<size_t>(left_[node]) * words_],
         &down_[static_cast<size_t>(right_[node]) * words_],
         &down_[static_cast<size_t>(node) * words_], extra, false);
    add_steps(extra, 1, base_steps_, base_char_steps_);
  }
}

void NaNeighbourScorer::prepare_costs() {
  const int n_pattern = ds_.n_patterns;
  // Bounds, on halves of a tree, can stray two steps either side of the possible
  cost_cols_ = 2 * n_tip_ + 8;
  cost_.assign(static_cast<size_t>(n_pattern) * cost_cols_, 0);
  std::vector<int> n_chars(n_pattern, 0);
  for (const Block& blk : blocks_) for (int p : blk.pattern) ++n_chars[p];
  pattern_steps_.assign(n_pattern, 0);
  fixed_cost_ = 0;
  const bool profile = ds_.scoring_mode == ScoringMode::PROFILE;
  for (int p = 0; p < n_pattern; ++p) {
    double* cost = &cost_[static_cast<size_t>(p) * cost_cols_];
    for (int col = 0; col < cost_cols_; ++col) {
      const int steps = std::max(0, col - 4);
      // As compute_weighted_score()
      if (profile) {
        int s = steps;
        if (!ds_.precomputed_steps.empty()) s += ds_.precomputed_steps[p];
        const int idx = std::min(s, ds_.info_max_steps) - 1;
        cost[col] = idx < 0 ? 0 : ds_.pattern_freq[p] *
          ds_.info_amounts[idx + static_cast<size_t>(ds_.info_max_steps) * p];
      } else {
        const int over = steps - ds_.min_steps[p];
        cost[col] = over <= 0 ? 0 : ds_.pattern_freq[p] * ds_.phi[p] *
          (static_cast<double>(over) / (ds_.eff_k[p] + over));
      }
    }
    if (n_chars[p] == 0) fixed_cost_ += cost[4];
    if (n_chars[p] > 1) bounded_ = false;
    // A bound on steps gives a bound on cost only if cost never decreases
    for (int col = cost_cols_ - 1; col-- > 0; ) {
      cost[col] = std::min(cost[col], cost[col + 1]);
    }
  }
}

inline size_t NaNeighbourScorer::row(int block, int bit) const {
  return static_cast<size_t>(blocks_[block].pattern[bit]) * cost_cols_ + 4;
}

inline int64_t NaNeighbourScorer::weigh(int block, uint64_t bits) const {
  const Block& blk = blocks_[block];
  int n = popcount64(bits);
  if (blk.upweight) n += popcount64(bits & blk.upweight);
  return static_cast<int64_t>(blk.weight) * n;
}

void NaNeighbourScorer::add_block(size_t b, uint64_t bits, int sign) {
  if (weighted_) {
    for (; bits; bits &= bits - 1) char_steps_[64 * b + ctz64(bits)] += sign;
  } else {
    steps_[b] += sign * weigh(static_cast<int>(b), bits);
  }
}

void NaNeighbourScorer::add_steps(const uint64_t* extra, int sign,
                                  std::vector<int64_t>& steps,
                                  std::vector<int>& char_steps) const {
  for (size_t b = 0; b < blocks_.size(); ++b) {
    if (weighted_) {
      for (uint64_t m = extra[b]; m; m &= m - 1) char_steps[64 * b + ctz64(m)] += sign;
    } else {
      steps[b] += sign * weigh(static_cast<int>(b), extra[b]);
    }
  }
}

// --- Lower bound ----------------------------------------------------------------
//
// A message gives, for each state of the node that receives it, the least cost of
// the part of the tree that it describes.  These costs take only two values, m and
// m + 1; a set bit marks m.  Each region is counted at its most rootward node.
// A message to a parent has m + 1 for "-" unless the sender can be "-" at cost m,
// in which case every state has m.  A message to a child always has m for "-".
// Without inapplicables, messages are the state sets of the Fitch algorithm.

void NaNeighbourScorer::join(const uint64_t* a, const uint64_t* b, uint64_t* out,
                             uint64_t* extra, bool to_child) const {
  for (size_t i = 0; i < blocks_.size(); ++i) {
    const Block& blk = blocks_[i];
    const uint64_t* A = a + blk.off;
    const uint64_t* B = b + blk.off;
    uint64_t* N = out + blk.off;
    uint64_t any = 0;
    for (int s = 0; s < blk.k; ++s) any |= A[s] & B[s];
    for (int s = 0; s < blk.k; ++s) N[s] = (A[s] & B[s]) | ((A[s] | B[s]) & ~any);
    if (extra) extra[i] = blk.active & ~any;
    if (blk.has_na) {
      if (to_child) {
        N[0] = blk.active;
      } else {
        for (int s = 1; s < blk.k; ++s) N[s] |= N[0];
      }
    }
  }
}

// Describe the edge between two parts of the tree, for evaluate()
void NaNeighbourScorer::set_edge(const uint64_t* a, const uint64_t* b,
                                 uint64_t* edge, uint64_t* credit) const {
  for (size_t i = 0; i < blocks_.size(); ++i) {
    const Block& blk = blocks_[i];
    const uint64_t* A = a + blk.off;
    const uint64_t* B = b + blk.off;
    uint64_t* both = edge + blk.off;
    uint64_t* either = both + words_;
    uint64_t any = 0;
    for (int s = 0; s < blk.k; ++s) {
      both[s] = A[s] & B[s];
      either[s] = A[s] | B[s];
      any |= both[s];
    }
    credit[i] = blk.active & ~any;
    if (!blk.has_na) {
      for (int s = 0; s < blk.k; ++s) both[s] |= either[s] & ~any;
    }
  }
}

// Fill up_ below `top`, having set up_ there, and edges unless in a cut subtree
void NaNeighbourScorer::fill_up(int top) {
  const bool cut = top != n_tip_;
  const size_t w = words_, n_blocks = blocks_.size();
  stack_.clear();
  stack_.push_back(top);
  while (!stack_.empty()) {
    const int node = stack_.back();
    stack_.pop_back();
    if (node < n_tip_) continue;
    for (const bool first : {true, false}) {
      const int child = first ? left_[node] : right_[node];
      const int sib = first ? right_[node] : left_[node];
      join(&up_[node * w], &down_[sib * w], &up_[child * w], nullptr, !cut);
      if (!cut) {
        set_edge(&up_[child * w], &down_[child * w], &edge_[2 * child * w],
                 &edge_credit_[child * n_blocks]);
      }
      stack_.push_back(child);
    }
  }
}

// Message from a subtree, originally rooted at `top`, if rooted at (rp, rc)
void NaNeighbourScorer::message_from(int rp, int rc, int top, uint64_t* out,
                                     uint64_t* credit) const {
  const size_t w = words_;
  if (rp < 0) {
    std::copy_n(&down_[top * w], w, out);
  } else {
    join(&up_[rc * w], &down_[rc * w], out, nullptr, false);
  }
  for (size_t b = 0; b < blocks_.size(); ++b) {
    const Block& blk = blocks_[b];
    credit[b] = blk.has_na ? blk.active & ~out[blk.off] : 0;
  }
}

void NaNeighbourScorer::restore_path() {
  const size_t w = words_, n_blocks = blocks_.size();
  for (size_t i = 0; i < path_.size(); ++i) {
    std::copy_n(&path_down_[i * w], w, &down_[path_[i] * w]);
    std::copy_n(&path_extra_[i * n_blocks], n_blocks, &extra_[path_[i] * n_blocks]);
  }
  path_.clear();
  path_down_.clear();
  path_extra_.clear();
  if (clip_ >= 0 && clip_ != n_tip_) {
    const int nx = parent_[clip_];
    const int nz = parent_[nx];
    (left_[nz] == spare_sibling_ ? left_[nz] : right_[nz]) = nx;
    parent_[spare_sibling_] = nx;
  }
}

void NaNeighbourScorer::cut(int clip) {
  restore_path();
  clip_ = clip;
  ++cut_id_;
  const size_t w = words_, n_blocks = blocks_.size();
  steps_ = base_steps_;
  char_steps_ = base_char_steps_;

  const int nx = parent_[clip];
  const int nz = parent_[nx];
  const int ns = left_[nx] == clip ? right_[nx] : left_[nx];
  spare_sibling_ = ns;
  (left_[nz] == nx ? left_[nz] : right_[nz]) = ns;
  parent_[ns] = nz;

  add_steps(&extra_[nx * n_blocks], -1, steps_, char_steps_);
  for (int node = nz; ; node = parent_[node]) {
    uint64_t* down = &down_[node * w];
    uint64_t* extra = &extra_[node * n_blocks];
    path_.push_back(node);
    path_down_.insert(path_down_.end(), down, down + w);
    path_extra_.insert(path_extra_.end(), extra, extra + n_blocks);
    add_steps(extra, -1, steps_, char_steps_);
    join(&down_[left_[node] * w], &down_[right_[node] * w], down, extra, false);
    add_steps(extra, 1, steps_, char_steps_);
    if (node == n_tip_) break;
  }

  set_halves(clip, n_tip_);

  fill_up(n_tip_);
  set_top(clip);
}

void NaNeighbourScorer::cut_root() {
  restore_path();
  clip_ = n_tip_;
  ++cut_id_;
  steps_ = base_steps_;
  char_steps_ = base_char_steps_;
  add_steps(&extra_[n_tip_ * blocks_.size()], -1, steps_, char_steps_);
  set_halves(left_[n_tip_], right_[n_tip_]);
  set_top(left_[n_tip_]);
  set_top(right_[n_tip_]);
}

// Complete steps_ for halves with tops `a` and `b`, as if each stood alone
void NaNeighbourScorer::set_halves(int a, int b) {
  for (size_t i = 0; i < blocks_.size(); ++i) {
    const Block& blk = blocks_[i];
    if (!blk.has_na) continue;
    for (const int top : {a, b}) {
      add_block(i, blk.active & ~down_[top * static_cast<size_t>(words_) + blk.off], 1);
    }
    add_block(i, blk.required, -1);
  }
  if (!weighted_) return;
  for (size_t b2 = 0; b2 < blocks_.size(); ++b2) {
    double sum = 0;
    for (size_t bit = 0; bit < blocks_[b2].pattern.size(); ++bit) {
      sum += pattern_cost(b2, bit, char_steps_[64 * b2 + bit]);
    }
    block_cost_[b2] = sum;
  }
}

// Prepare messages from every rooting of the subtree at `top`
void NaNeighbourScorer::set_top(int top) {
  const size_t w = words_;
  for (const Block& blk : blocks_) {
    std::fill_n(&up_[top * w + blk.off], blk.k, blk.active);
  }
  fill_up(top);
}

void NaNeighbourScorer::reroot(int rp, int rc) {
  rp_ = rp;
  rc_ = rc;
  ++root_id_;
  message_from(rp, rc, clip_ == n_tip_ ? left_[n_tip_] : clip_, top_.data(),
               top_credit_.data());
}

// Bring `engine` to the current cut and rooting
void NaNeighbourScorer::sync(Engine& engine) {
  if (engine.cut_id != cut_id_) {
    if (engine.cut_id) engine.undo(engine.uncut);
    engine.uncut = engine.mark();
    if (clip_ != n_tip_) engine.cut(clip_);
    engine.unrooted = engine.mark();
    engine.cut_id = cut_id_;
  } else if (engine.root_id != root_id_) {
    engine.undo(engine.unrooted);
  }
  if (engine.root_id != root_id_) {
    if (rp_ >= 0) {
      if (clip_ == n_tip_) engine.reroot_half(left_[n_tip_], rp_, rc_);
      else engine.reroot_cut(clip_, rp_, rc_);
    }
    engine.root_id = root_id_;
  }
}

template <typename Attach>
double NaNeighbourScorer::evaluate(const uint64_t* edge, const uint64_t* credit,
                                   double limit, Attach attach) {
  const int n_blocks = static_cast<int>(blocks_.size());
  // Guard against rounding: near the limit, the exact score decides.
  const double stop = weighted_ ? limit + 1e-6 : limit;
  double total = weighted_ ? fixed_cost_ : ds_.ew_offset;

  for (int b = 0; b < n_blocks; ++b) {
    const Block& blk = blocks_[b];
    const uint64_t* F = &top_[blk.off];
    const uint64_t* both = edge + blk.off;
    uint64_t all = 0;
    for (int s = 0; s < blk.k; ++s) all |= F[s] & both[s];
    // One step if no state suits all three parts; two if none suits two of them
    const uint64_t one = blk.active & ~all;
    uint64_t two = 0;
    if (blk.has_na) {
      const uint64_t* either = both + words_;
      for (int s = 0; s < blk.k; ++s) two |= F[s] & either[s];
      two = credit[b] & ~two;
    }
    // Steps counted in steps_ that would not be needed once the parts are joined
    const uint64_t less1 = blk.has_na ? credit[b] : 0;
    const uint64_t less2 = top_credit_[b];
    if (weighted_) {
      double cost = block_cost_[b];
      for (uint64_t m = one | two | less1 | less2; m; m &= m - 1) {
        const int bit = ctz64(m);
        const int gain = static_cast<int>((one >> bit & 1) + (two >> bit & 1)) -
                         static_cast<int>((less1 >> bit & 1) + (less2 >> bit & 1));
        if (gain == 0) continue;
        const double* c = &cost_[row(b, bit) + char_steps_[64 * b + bit]];
        cost += c[gain] - c[0];
      }
      bound_[b] = cost;
    } else {
      bound_[b] = static_cast<double>(steps_[b] + weigh(b, one) + weigh(b, two) -
                                      weigh(b, less1) - weigh(b, less2));
    }
    total += bound_[b];
  }
  if (bounded_ && total >= stop) return total;

  if (weighted_) {
    std::fill(pattern_steps_.begin(), pattern_steps_.end(), 0);
    for (int b = 0; b < n_plain_; ++b) {
      const Block& blk = blocks_[b];
      const uint64_t* F = &top_[blk.off];
      const uint64_t* both = edge + blk.off;
      uint64_t all = 0;
      for (int s = 0; s < blk.k; ++s) all |= F[s] & both[s];
      for (size_t bit = 0; bit < blk.pattern.size(); ++bit) {
        pattern_steps_[blk.pattern[bit]] +=
          char_steps_[64 * b + bit] + static_cast<int>(~all >> bit & 1);
      }
    }
  }
  for (int b = n_plain_; b < n_blocks; ++b) {
    Engine& engine = *engines_[b - n_plain_];
    sync(engine);
    const Engine::Mark detached = engine.mark();
    attach(engine);
    double exact = 0;
    if (weighted_) {
      const Block& blk = blocks_[b];
      const int* steps = engine.char_steps();
      for (size_t bit = 0; bit < blk.pattern.size(); ++bit) {
        exact += pattern_cost(b, bit, steps[bit]);
        pattern_steps_[blk.pattern[bit]] += steps[bit];
      }
    } else {
      exact = static_cast<double>(engine.steps());
    }
    engine.undo(detached);
    total += exact - bound_[b];
    if (bounded_ && total >= stop) return total;
  }
  return weighted_ ? compute_weighted_score(ds_, pattern_steps_) : total;
}

double NaNeighbourScorer::score(int below, double limit) {
  return evaluate(&edge_[2 * static_cast<size_t>(below) * words_],
                  &edge_credit_[below * blocks_.size()], limit,
                  [&](Engine& engine) {
    engine.attach(parent_[clip_], rp_ < 0 ? clip_ : rp_, below);
  });
}

double NaNeighbourScorer::score_rooted(int rp, int rc, double limit) {
  const int half = right_[n_tip_];
  message_from(rp, rc, half, buf_.data(), other_credit_.data());
  set_edge(&up_[n_tip_ * static_cast<size_t>(words_)], buf_.data(),
           other_.data(), other_credit_.data());
  return evaluate(other_.data(), other_credit_.data(), limit,
                  [&](Engine& engine) {
    if (rp >= 0) engine.reroot_half(half, rp, rc);
  });
}

} // namespace ts
