// Fast Monte Carlo Fitch scoring for single characters.
// Uses random_tree() from build_postorder (compiled as C).

#include <Rcpp.h>
#include <vector>
#include <cstdint>
#include <limits>

extern "C" {
  void random_tree(int *parent_of, int *left, int *right, const int *n_tip);
  void seed_random_tree(unsigned long zs, unsigned long ws);
}

using namespace Rcpp;

// Seed for one stream of the random-tree generator, determined by the
// character alone (32-bit FNV-1a over the state counts).  `basis` separates the
// two streams.
static uint32_t character_seed(const IntegerVector& state_counts,
                               uint32_t basis) {
  uint32_t h = basis;
  for (int i = 0; i < state_counts.size(); ++i) {
    uint32_t v = static_cast<uint32_t>(state_counts[i]);
    for (int byte = 0; byte < 4; ++byte) {
      h = (h ^ (v & 0xffu)) * 16777619u;
      v >>= 8;
    }
  }
  return h;
}

//' Monte Carlo Fitch scores for a single character
//'
//' Generates `mcSamples` random trees and scores each with a Fitch parsimony
//' downpass for a single character defined by `state_counts`.
//' Tree generation and scoring are done entirely in C with no R object
//' allocation per tree, making this very fast (~0.01 ms per tree).
//'
//' @param state_counts Integer vector giving the number of tips in each
//'   state.  Length determines the number of states (k); sum determines
//'   the number of tips (n).  For example, `c(13, 13, 12)` defines a
//'   3-state character with 38 tips.  Counts must not be negative or `NA`.
//'   There is no limit on the number of states.
//' @param mcSamples Non-negative integer: number of random trees to generate
//'   and score.
//' @param fixedSeed Logical.  If `FALSE`, trees are drawn using R's random
//'   number stream, so vary between calls unless [set.seed()] is used.
//'   If `TRUE`, the seed is derived from `state_counts`: the same character
//'   always meets the same trees, and R's random number stream is not advanced.
//' @return Integer vector of length `mcSamples` containing the Fitch parsimony
//'   score (number of state changes) for each random tree.
//' @keywords internal
//' @export
// [[Rcpp::export]]
IntegerVector mc_fitch_scores(IntegerVector state_counts, int mcSamples,
                              bool fixedSeed = false) {
  // NA_INTEGER is negative, so these tests also reject missing values.
  if (mcSamples < 0) {
    stop("`mcSamples` must be a non-negative integer.");
  }
  int64_t total = 0;
  int k = 0; // Number of states that occur at a tip
  for (int count : state_counts) {
    if (count < 0) {
      stop("`state_counts` must contain non-negative integers.");
    }
    total += count;
    if (count > 0) ++k;
  }
  // Nodes are numbered up to 2n - 1 using `int`
  if (total > std::numeric_limits<int>::max() / 2) {
    stop("`state_counts` describes too many tips.");
  }
  const int n = static_cast<int>(total);
  if (n < 2) return IntegerVector(mcSamples, 0);

  // A character's profile must not depend on when it is computed, or trees
  // scored in separate calls could not be compared: StepInformation() therefore
  // requests `fixedSeed`.  Otherwise draw two non-zero 32-bit seeds from R's RNG
  // (whose state the Rcpp wrapper's RNGScope has loaded).
  unsigned long zs, ws;
  if (fixedSeed) {
    zs = character_seed(state_counts, 2166136261u);
    ws = character_seed(state_counts, 521288629u);
  } else {
    zs = 1UL + static_cast<unsigned long>(R::unif_rand() * 4294967294.0);
    ws = 1UL + static_cast<unsigned long>(R::unif_rand() * 4294967294.0);
  }
  seed_random_tree(zs, ws);


  int n_internal = n - 1;
  int n_node = 2 * n - 1;
  std::vector<int> parent(n_node), left(n_internal), right(n_internal);

  // State sets are bitmasks, one bit per state, spanning `n_word` words per
  // node.  Tips occupy the first n nodes and are never overwritten.
  constexpr int word_bits = 64;
  const int n_word = (k + word_bits - 1) / word_bits;
  std::vector<uint64_t> state(static_cast<size_t>(n_node) * n_word, 0);
  int tip = 0;
  int bit = 0;
  for (int count : state_counts) {
    if (count == 0) continue;
    for (int j = 0; j < count; j++) {
      state[static_cast<size_t>(tip++) * n_word + bit / word_bits] =
        uint64_t(1) << (bit % word_bits);
    }
    ++bit;
  }

  std::vector<int> preorder;
  preorder.reserve(n_internal);
  std::vector<int> stack;
  stack.reserve(n_internal);

  IntegerVector scores(mcSamples);
  for (int rep = 0; rep < mcSamples; rep++) {
    random_tree(parent.data(), left.data(), right.data(), &n);

    // Build postorder: collect preorder via DFS, then process in reverse.
    preorder.clear();
    stack.clear();
    stack.push_back(n);  // root = n_tip
    while (!stack.empty()) {
      int node = stack.back();
      stack.pop_back();
      if (node < n) continue;
      preorder.push_back(node);
      int ni = node - n;
      stack.push_back(right[ni]);
      stack.push_back(left[ni]);
    }

    // Fitch downpass in postorder (reverse of preorder)
    int score = 0;
    for (int i = static_cast<int>(preorder.size()) - 1; i >= 0; --i) {
      int node = preorder[i];
      int ni = node - n;
      const uint64_t *ls = &state[static_cast<size_t>(left[ni]) * n_word];
      const uint64_t *rs = &state[static_cast<size_t>(right[ni]) * n_word];
      uint64_t *ns = &state[static_cast<size_t>(node) * n_word];
      uint64_t any_shared = 0;
      for (int w = 0; w < n_word; ++w) {
        ns[w] = ls[w] & rs[w];
        any_shared |= ns[w];
      }
      if (!any_shared) {
        for (int w = 0; w < n_word; ++w) ns[w] = ls[w] | rs[w];
        ++score;
      }
    }

    scores[rep] = score;
  }
  return scores;
}
