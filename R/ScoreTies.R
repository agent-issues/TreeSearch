# Which `scores` match `best`, allowing for floating point rounding?
#
# Scores under implied weights, profile parsimony and HSJ are sums of fractions,
# so equally parsimonious trees can differ in the last few bits.
# The tolerance must match `SCORE_TIE_REL_TOL` in src/ts_score_tie.h, which
# decides which trees the search retains; see there for its rationale.
.AtBestScore <- function(scores, best = min(scores)) {
  scores <= best + 1e-11 * abs(best)
}
