#ifndef TS_SCORE_TIE_H
#define TS_SCORE_TIE_H

// Which scores count as equal?
//
// Under implied weights, profile parsimony and HSJ a tree's score is a sum of
// non-representable fractions, so two trees that are exactly equally
// parsimonious can differ in the last few bits, depending on which characters
// contribute which terms.  Comparing such totals with `==` / `<=` splits a set
// of optimal trees arbitrarily; use these helpers wherever a score decides
// whether a tree is "at the best score", or whether the best has improved.
//
// The tolerance is relative because rounding error scales with the total, and
// because implied-weights scores (and the genuine differences between them)
// shrink without limit as `concavity` grows.  Summing n non-negative terms
// incurs a relative error below n * 1.1e-16, so 1e-11 leaves ample headroom.
// Integer-valued scores (equal weights, x-transformation) are unaffected.
//
// `.AtBestScore()` in R/ScoreTies.R must use the same tolerance.

#include <cmath>

namespace ts {

constexpr double SCORE_TIE_REL_TOL = 1e-11;

// `score` is no worse than `limit`, allowing for rounding error.
inline bool score_within(double score, double limit) {
  return score <= limit + SCORE_TIE_REL_TOL * std::fabs(limit);
}

// `score` is better than `best` by more than rounding error.
inline bool score_improves(double score, double best) {
  return score < best - SCORE_TIE_REL_TOL * std::fabs(best);
}

} // namespace ts

#endif // TS_SCORE_TIE_H
