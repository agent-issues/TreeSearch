#' Select a topologically diverse subset of trees
#'
#' Selects `n` trees from a `multiPhylo` object that are as topologically
#' distinct from one another as possible, by solving the Max-Min Diversity
#' Problem (MMDP): maximize the *minimum* pairwise distance within the chosen
#' subset.  This is useful when a search returns many most-parsimonious trees
#' and downstream analyses (consensus, tree-space visualization) need a
#' manageable but diverse subset.
#'
#' Uniform random subsampling of MPTs is misleading: the number of trees in a
#' region of tree space reflects the density of the parsimony landscape, not
#' the likelihood or support for that topology.  A random draw over-represents
#' topologies that sit on broad plateaux and under-represents isolated optima.
#' `WideSample()` instead selects for topological *spread*, density-blind, by
#' dispatching to the appropriate Max-Min Diversity Problem solver from the
#' \pkg{Coreset} package:
#'
#  TODO replace {TreeSearch} refs with {Coreset} once package is imported, 
#  and remove refs from inst/REFERENCES.bib (DRY)
#' \describe{
#'   \item{`FarFirst()` (`effort = 1`)}{Greedy farthest-first selection
#'     \insertCite{Gonzalez1985}{TreeSearch} from a peripheral seed.
#'     Fast and matrix-free: the only feasible option for very large tree sets.}
#'   \item{`DropAdd()` (`effort = 2`)}{Drop-add tabu search
#'     \insertCite{Porumbel2011}{TreeSearch}: a fast heuristic that
#'     terminates at a deterministic plateau.  The diversity it attains is
#'     typically within 10% of the optimum.
#'     Requires the full distance matrix.}
#'   \item{`Grasp()` (`effort = 3`)}{GRASP with path relinking
#'     \insertCite{@Resende2010}{TreeSearch}: attains the highest \eqn{T_k} of the package's
#'     heuristics, at a cost that grows steeply with `n`.  Requires the full
#'     distance matrix.  Draws on the session RNG, so the particular trees it
#'     returns vary between runs unless you call [set.seed()] first (the
#'     achieved diversity is essentially unaffected).}
#'   \item{exact (`effort = 4`)}{Node-packing integer program
#'     \insertCite{@Sayyady2016}{TreeSearch}: the proven optimum.  The solver is now
#'     sparse-matrix and heuristic warm-started, so it is practical up to a few
#'     hundred trees; it needs the \pkg{highs} package.  If optimality cannot be
#'     proven within `maxSeconds`, a warning is given, and the best set found
#'     (by this solver or `DropAdd()`) is returned.  The optimal
#'     *diversity* is deterministic, but when several subsets are tied-optimal
#'     the particular trees returned can vary with the session RNG.}
#' }
#'
#' With `effort = NULL` (default) the tier is chosen automatically from
#' `length(trees)`: the exact solver for small sets (up to ~200 trees, when
#' \pkg{highs} is available), `DropAdd()` while the distance matrix is
#' affordable to build, and `FarFirst()` beyond that.
#' A matrix is affordable if it fits in memory and is expected to take no
#' longer than `maxSeconds` to calculate: at the default of 60 seconds, up to
#' around 1700 trees with 40 leaves, or 900 trees with 75 leaves.
#' The expected time is computed from the number of trees and leaves, not
#' measured, so the choice does not depend on the speed of the machine.
#' It is calibrated to `ClusteringInfoDistance()` on a typical desktop; where
#' `dist` is much faster (e.g. [TreeDist::RobinsonFoulds()]), a larger
#' `maxSeconds` will allow `DropAdd()` to be used with more trees.
#' `Grasp()` (`effort = 3`) is never selected automatically, as its cost grows
#'  steeply with `n`.  A dense
#' distance matrix is roughly `8 * length(trees)^2` bytes (about 1.1 GB at
#' 12,000 trees, 12.8 GB at 40,000), so for the largest sets only the
#' matrix-free `FarFirst()` tier is reachable.
#'
#' Two size thresholds govern automatic selection; tune them for the host
#' machine with [options()] rather than per call:
#' \describe{
#'   \item{`WideSample.buildCeiling`}{Largest `length(trees)` for
#'     which a dense distance matrix is built from a distance function (default
#'     `12000`; ~1.1 GB).  Beyond it only the matrix-free `FarFirst()` tier is
#'     reachable from a function (a pre-computed matrix is always honoured).}
#'   \item{`WideSample.exactCeiling`}{Largest `length(trees)` at
#'     which automatic selection reaches the exact tier (default `200`).}
#' }
#'
#' @param trees A `multiPhylo` object, or a single `phylo` (coerced silently).
#' @param n Integer specifying number of trees to retain.
#' @param dist Either:
#'   \itemize{
#'     \item A function giving pairwise distances (default:
#'       [TreeDist::ClusteringInfoDistance()]).  It must support the form
#'       `dist(trees)` returning a `dist` object; for the largest tree sets it
#'       is additionally called as `dist(trees[[i]], trees)` and must then
#'       return a numeric vector of length `length(trees)` (the distances from
#'       tree `i` to every tree).  `ClusteringInfoDistance()` satisfies both.
#'       When `dist` is one of the \pkg{TreeDist} split-based distances, such
#'       as `ClusteringInfoDistance()`, `trees` are converted to `Splits` once
#'       for this matrix-free path, so that the conversion is not repeated
#'       for every tree `i`.
#'     \item A pre-computed `dist` object or square numeric matrix whose size
#'       matches `length(trees)`.
#'   }
#'   Values must be *distances*: zero for identical trees, and larger for less
#'   similar trees.  A similarity would cause `WideSample()` to select trees
#'   that resemble one another.  [TreeDist::NyeSimilarity()] is therefore
#'   called with `similarity = FALSE`; any other function that does not return
#'   zero when comparing a tree with itself (such as [TreeDist::MASTSize()]),
#'   or matrix whose diagonal is not zero, produces an error.
#'   A `dist` object has no diagonal, so similarities supplied in this form
#'   cannot be detected.
#' @param effort Integer solver tier, or `NULL` (default) to choose
#'   automatically by `length(trees)`.  `1` = `FarFirst()` (fast, matrix-free),
#'   `2` = `DropAdd()` (fast heuristic, deterministic), `3` = `Grasp()`
#'   (highest-quality heuristic, higher cost), `4` = exact optimum,
#'   if it can be proven within `maxSeconds`.
#'   Setting `effort` 2, 3 or 4 with a distance function fails when a tree set
#'   is too large to store the distance matrix in memory; pass a pre-computed
#'   `dist` or use `effort = 1` for such sets.
#' @param maxSeconds Numeric: wall-clock budget, in seconds, for the
#'   refinement (`effort = 2`, `3`) and exact (`effort = 4`) tiers.
#'   Default `60`.
#'   This does not include the time taken to calculate distances.  Unless
#'   `effort` is specified, a full distance matrix will only be calculated if
#'   this is expected to take less than `maxSeconds`; use `maxSeconds = Inf` to
#'   remove this restriction.
#'   If `effort` is `2`, `3` or `4`, all distances are calculated, however long
#'   this takes.  `FarFirst()` (`effort = 1`) calculates around
#'   `n * length(trees)` distances, and is not subject to a time limit.
#'
#' @return A `multiPhylo` object of length `min(n, length(trees))` containing
#' a topologically diverse (Max-Min) subset of `trees`.
#' If `n == 1`, the single most central tree (the medoid) is returned; if
#' calculating all distances is not affordable, centrality is measured relative
#' to an evenly spaced sample of 10--100 trees, as `maxSeconds` allows.
#' Attributes of the input (e.g. `score`, `hits_to_best`) are preserved,
#' except `firstHit`, which describes the pre-subset set of trees and is
#' dropped; call [WhenFirstHit()] on the result to recompute it.
#'
#' @examples
#' library("TreeTools")
#' trees <- as.phylo(0:99, nTip = 8)
#'
#' # WideSample() needs the Coreset package (Max-Min diversity solvers)
#' if (requireNamespace("Coreset", quietly = TRUE)) {
#'
#' # Fast FarFirst subsample (deterministic, matrix-free)
#' sub10 <- WideSample(trees, 10, effort = 1)
#' length(sub10)  # 10
#'
#' # The remaining tiers (DropAdd, Grasp, exact) all dispatch to 'Coreset'/
#' # 'highs' solvers whose runtime is environment-dependent (e.g. a
#' # from-source 'highs' build can be far slower than the CRAN binary) and
#' # whose calling convention tracks 'Coreset' development. Demonstrate them
#' # interactively only.
#' if (interactive()) {
#' # Pre-computed distances
#' dists <- TreeDist::ClusteringInfoDistance(trees)
#' sub5 <- WideSample(trees, 5, dist = dists)
#'
#' # Automatic tier selection (exact at this size when 'highs' is installed,
#' # otherwise the DropAdd heuristic)
#' auto10 <- WideSample(trees, 10)
#'
#' # Highest-quality heuristic (Grasp); set a seed for a reproducible selection
#' set.seed(1)
#' sub8 <- WideSample(trees, 8, effort = 3)
#'
#' # Force the exact optimum on a small set (needs the 'highs' package)
#' if (requireNamespace("highs", quietly = TRUE)) {
#'   sub4 <- WideSample(trees[1:20], 4, effort = 4)
#' }
#' }
#'
#' }
#'
#' @references
#' \insertRef{Gonzalez1985}{TreeSearch}
#'
#' \insertRef{Porumbel2011}{TreeSearch}
#'
#' \insertRef{Resende2010}{TreeSearch}
#'
#' \insertRef{Sayyady2016}{TreeSearch}
#'
#' @template MRS
#' @family tree scoring
#' @importFrom TreeDist ClusteringInfoDistance
#' @export
WideSample <- function(
    trees,
    n,
    dist = TreeDist::ClusteringInfoDistance,
    effort = NULL,
    maxSeconds = 60
) {
  if (!requireNamespace("Coreset", quietly = TRUE)) {
    stop("`WideSample()` requires the 'Coreset' package, which provides the ",
         "Max-Min diversity solvers; install it with ",
         "`install.packages(\"Coreset\")`", call. = FALSE)
  }
  # Build ceiling: largest N for which we materialize a dense N x N matrix from
  # a distance function. ~1.1 GB at 12,000; as.matrix.dist overflows near
  # 46,340 (the dist half-vector exceeds .Machine$integer.max).
  buildCeiling <- getOption("WideSample.buildCeiling", 12000L)
  # Exact ceiling: largest N at which auto-selection reaches the exact tier.
  # Coreset::ExactMaxMin() is now a sparse-matrix, heuristic-warm-started solver
  # (~20x faster than the dense form), practical to a few hundred trees at the
  # small `n` of interest; beyond that the node-packing IP wall bites (the
  # MaxMin optimum sits near the diameter, where the threshold graph is
  # near-complete). Kept conservative because the IP cost turns on `n` and
  # instance structure, not on `length(trees)` alone.
  exactCeiling <- getOption("WideSample.exactCeiling", 200L)

  if (inherits(trees, "phylo")) {
    trees <- c(trees)
  } else if (!inherits(trees, "multiPhylo")) {
    stop("`trees` must be a multiPhylo object")
  }
  nTrees <- length(trees)

  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 0L) {
    stop("`n` must be a single non-negative integer")
  }
  if (n >= nTrees) {
    # Return:
    return(trees)
  }
  if (n == 0L) {
    # Return:
    return(.SubsetMultiPhylo(trees, integer(0)))
  }

  # --- classify `dist`: pre-computed matrix vs distance function -------------
  distIsMatrix <- inherits(dist, "dist") ||
    (is.matrix(dist) && is.numeric(dist))
  distIsFun <- is.function(dist)
  if (!distIsMatrix && !distIsFun) {
    stop("`dist` must be a function, a `dist` object, or a numeric matrix")
  }

  if (distIsFun) {
    dist <- .WideSampleDistance(dist, trees)
  }

  dmat <- NULL
  if (distIsMatrix) {
    dmat <- as.matrix(dist)
    if (nrow(dmat) != ncol(dmat)) {
      stop("`dist` matrix must be square")
    }
    if (nrow(dmat) != nTrees) {
      stop("`dist` has ", nrow(dmat), " rows but `trees` has ", nTrees,
           " trees")
    }
    if (any(diag(dmat) > .wideSampleZero, na.rm = TRUE)) {
      stop("`dist` must contain distances, not similarities: ",
           "its diagonal must be zero")
    }
  }
  matrixAvailable <- !is.null(dmat)

  if (!is.numeric(maxSeconds) || length(maxSeconds) != 1L ||
      is.na(maxSeconds) || maxSeconds <= 0) {
    stop("`maxSeconds` must be a single positive number (or Inf)")
  }

  # A single tree has no pairwise distance to maximize; return the medoid (the
  # most central tree) as the most representative single choice. Independent of
  # `effort`, so handled before it is validated.
  if (n == 1L) {
    # Return:
    return(.SubsetMultiPhylo(
      trees,
      .WideSampleMedoid(dist, trees, nTrees, dmat, buildCeiling, maxSeconds)
    ))
  }

  if (!is.null(effort)) {
    effort <- as.integer(effort)
    if (length(effort) != 1L || is.na(effort) || !effort %in% 1:4) {
      stop("`effort` must be NULL, 1, 2, 3, or 4")
    }
  }

  # --- select the solver tier on (matrix-available, N) ----------------------
  # FarFirst reads one column per selected tree, plus two to find its seed.
  tier <- .SelectWideSampleTier(
    effort, matrixAvailable, nTrees, buildCeiling, exactCeiling,
    matrixSlow = !matrixAvailable &&
      .WideSampleMatrixSlow(nTrees, max(NTip(trees)), n + 2L, maxSeconds)
  )

  # --- build the matrix when the chosen tier needs one (tiers 2-4) ----------
  # Tier 1 (FarFirst) stays matrix-free: it reads distances through a column
  # oracle, so it never builds an N x N matrix it was not already handed. The
  # matrix-bound tiers (DropAdd, Grasp, exact) have no oracle path.
  if (tier > 1L && !matrixAvailable) {
    # .SelectWideSampleTier guarantees nTrees <= buildCeiling here.
    dmat <- as.matrix(dist(trees))
    matrixAvailable <- TRUE
  }

  # --- dispatch -------------------------------------------------------------
  # switch() on an integer selects by position, so the cases MUST stay in tier
  # order (1, 2, 3, 4); the backtick labels are cosmetic.
  idx <- switch(
    tier,
    # Tier 1: FarFirst fed by a column oracle. Reading the oracle from a
    # supplied matrix or from the on-demand tree callback feeds FarFirst the
    # identical distances, so the selection does not depend on whether distances
    # were pre-computed; the deterministic peripheral seed keeps it RNG-free.
    `1` = {
      colFn <- if (matrixAvailable) {
        function(i) dmat[, i]
      } else {
        .WideSampleColumnOracle(dist, trees, nTrees)
      }
      Coreset::FarFirst(k = n, d = colFn, N = nTrees)
    },
    # Tier 2: DropAdd returns the bare (sorted) index vector; it runs to its
    # deterministic plateau, with `maxSeconds` as a safety cap.
    `2` = Coreset::DropAdd(n, dmat, maxSeconds = maxSeconds),
    # Tier 3: Grasp likewise returns the bare index vector (RNG-dependent).
    `3` = Coreset::Grasp(n, dmat, maxSeconds = maxSeconds),
    # Tier 4: exact solver returns the bare (ascending) index vector, like the
    # other tiers.
    `4` = {
      if (nTrees > exactCeiling) {
        warning("Exact MMDP (effort = 4) on ", nTrees,
                " trees may be very slow; consider effort = 2 (DropAdd) ",
                "or 3 (Grasp), or a larger `maxSeconds`.",
                immediate. = TRUE)
      }
      .WideSampleExact(n, dmat, maxSeconds)
    }
  )

  # FarFirst returns farthest-first (selection) order; sort to ascending tree
  # order so the subset preserves the input ordering. A no-op for tiers 2-4,
  # which already return ascending indices.
  .SubsetMultiPhylo(trees, sort(as.integer(idx)))
}

# Largest value treated as zero, allowing for rounding error, when checking that
# a tree's distance from itself is zero
.wideSampleZero <- 1e-6

# `NyeSimilarity()`, expressed as a distance
.NyeDistance <- function(tree1, tree2 = NULL) {
  TreeDist::NyeSimilarity(tree1, tree2, similarity = FALSE)
}

#' Ensure that a `dist` function returns distances
#'
#' [TreeDist::NyeSimilarity()] returns similarities by default, but can return
#' distances, so is replaced with a version that does.  Any other function is
#' checked by comparing a tree with itself, which must give zero.  The most
#' resolved tree is used, as an unresolved tree contains no splits, so may have
#' zero similarity to itself.
#'
#' The check is skipped if `dist` cannot be evaluated on so small a set of
#' trees; any genuine problem is reported when `dist` is applied to `trees`.
#' @return A function that returns distances; errors if `dist` returns
#'   similarities.
#' @keywords internal
.WideSampleDistance <- function(dist, trees) {
  if (identical(dist, TreeDist::NyeSimilarity)) {
    # Return:
    return(.NyeDistance)
  }
  i <- which.max(vapply(trees, function(tr) as.integer(tr[["Nnode"]]),
                        integer(1)))
  self <- tryCatch({
    pair <- as.matrix(dist(trees[c(i, i)]))
    if (identical(dim(pair), c(2L, 2L))) pair[1, 2] else NA
  }, error = function(e) {
    # `dist` may only support the two-argument form
    tryCatch({
      single <- dist(trees[[i]], trees[i])
      if (length(single) == 1L) single[[1]] else NA
    }, error = function(e) NA)
  })
  if (is.numeric(self) && !is.na(self) && self > .wideSampleZero) {
    stop("`dist` must return distances, not similarities: ",
         "comparing a tree with itself gave ", signif(self, 4),
         ", not zero.  Use a distance such as ",
         "`TreeDist::ClusteringInfoDistance`", call. = FALSE)
  }
  # Return:
  dist
}

#' Choose the `WideSample()` solver tier
#'
#' Keyed on whether a distance matrix is already available and on
#' `length(trees)`, never on N alone: a supplied matrix keeps the higher tiers
#' reachable past the build ceiling, whereas a distance function past the
#' ceiling cannot reach them (building the matrix would exhaust memory). The
#' exact tier is additionally gated on a (smaller) exact ceiling and on the
#' \pkg{highs} package being installed; `Grasp()` (`effort = 3`) is never
#' auto-selected.
#' If building a matrix would be too slow (`matrixSlow`; see
#' `.WideSampleMatrixSlow()`), automatic selection opts for the matrix-free
#' tier; a forced effort is honoured.
#' @return Integer tier (1, 2, 3 or 4); errors when a forced effort is
#'   unreachable.
#' @keywords internal
.SelectWideSampleTier <- function(effort, matrixAvailable, nTrees, ceiling,
                                  exactCeiling = 200L,
                                  highsAvailable =
                                    requireNamespace("highs", quietly = TRUE),
                                  matrixSlow = FALSE) {
  if (is.null(effort)) {
    if (matrixSlow && !matrixAvailable) {
      # Return:
      return(1L)                       # FarFirst, matrix-free
    }
    if (nTrees <= exactCeiling && highsAvailable) {
      # Return:
      return(4L)                       # exact, when affordable and available
    }
    if (matrixAvailable || nTrees <= ceiling) {
      # Return:
      return(2L)                       # DropAdd (build matrix if needed)
    }
    # Return:
    return(1L)                         # FarFirst, matrix-free
  }
  if (effort == 1L) {
    # Return:
    return(1L)
  }
  # effort 2 (DropAdd), 3 (Grasp) and 4 (exact) all need the full matrix.
  if (matrixAvailable || nTrees <= ceiling) {
    # Return:
    return(effort)
  }
  stop("`effort = ", effort, "` needs a distance matrix, but ", nTrees,
       " trees exceeds the build ceiling (", ceiling, ") and no pre-computed ",
       "`dist` was supplied. Use `effort = 1` (FarFirst) for sets ",
       "this large, or pass a pre-computed distance matrix.")
}

#' Exact solver, with a fallback if it runs out of time
#'
#' If [Coreset::ExactMaxMin()] cannot prove that its solution is optimal within
#' `maxSeconds`, the solution may be worse than that of the much faster
#' [Coreset::DropAdd()], so the better of the two is returned, with a warning.
#' @return Integer vector: indices of selected trees.
#' @keywords internal
.WideSampleExact <- function(n, dmat, maxSeconds) {
  # Coreset 1.0.0 does not search at all if `maxSeconds` is infinite
  exact <- Coreset::ExactMaxMin(k = n, dmat, maxSeconds = min(maxSeconds, 1e9))
  if (!isFALSE(attr(exact, "proven"))) {
    # Return:
    return(exact)
  }
  warning("Could not prove within `maxSeconds` (", maxSeconds,
          " s) that the selected trees are the most diverse possible; ",
          "returning the best set found. Increase `maxSeconds` to search for ",
          "longer.", call. = FALSE)
  MinDist <- function(idx) {
    sub <- dmat[as.integer(idx), as.integer(idx)]
    min(sub[upper.tri(sub)])
  }
  dropAdd <- Coreset::DropAdd(n, dmat, maxSeconds = maxSeconds)
  # Return:
  if (MinDist(dropAdd) > MinDist(exact)) dropAdd else exact
}

#' Expected time to calculate distances
#'
#' Times are predicted, not measured, so that decisions based on them are
#' reproducible.
#' Constants reflect `ClusteringInfoDistance()` with 8--300 leaves, whose time
#' per pair of trees increases with the square of the number of leaves.
#' Distances calculated one column at a time each take longer.
#' @param nTip Integer: number of leaves in each tree.
#' @return Named numeric vector: expected seconds to calculate a full distance
#'   `matrix`, and a single `column` thereof.
#' @keywords internal
.WideSampleSeconds <- function(nTrees, nTip) {
  # Double arithmetic: products may exceed .Machine$integer.max
  nTrees <- as.double(nTrees)
  pairSeconds <- 2.5e-8 * as.double(nTip) ^ 2
  # Return:
  c(matrix = pairSeconds * nTrees * (nTrees - 1) / 2,
    column = (5e-5 + 1.3 * pairSeconds) * nTrees)
}

#' Would a distance matrix take too long to build?
#'
#' Compares the expected time to build a full distance matrix with
#' `maxSeconds`, and with the expected time to calculate `nCol` of its columns
#' one at a time.  Columns are slower per distance, so if many are needed it is
#' quicker to build the matrix.
#' @param nCol Integer: number of columns required by the matrix-free approach.
#' @inheritParams .WideSampleSeconds
#' @return Logical scalar: `TRUE` if the matrix-free approach should be used.
#' @keywords internal
.WideSampleMatrixSlow <- function(nTrees, nTip, nCol, maxSeconds) {
  seconds <- .WideSampleSeconds(nTrees, nTip)
  # Return:
  seconds[["matrix"]] > maxSeconds &&
    seconds[["column"]] * nCol < seconds[["matrix"]]
}

#' The medoid tree, for the single-tree (`n == 1`) case
#'
#' Returns the index of the most central tree -- the medoid, minimizing summed
#' distance to all others. Uses the distance matrix when one is available or
#' affordable to build. Otherwise, distances are summed over an evenly spaced
#' sample of trees, each requiring one matrix column: as many as are expected
#' to be calculated within `maxSeconds`, between 10 and 100.
#' @return Integer index (1-based) of the selected tree.
#' @keywords internal
.WideSampleMedoid <- function(dist, trees, nTrees, dmat, buildCeiling,
                              maxSeconds = Inf) {
  total <- if (is.null(dmat)) {
    nTip <- max(NTip(trees))
    affordable <- maxSeconds / .WideSampleSeconds(nTrees, nTip)[["column"]]
    nRef <- min(nTrees, max(10, min(100, floor(affordable))))
    if (nTrees <= buildCeiling &&
        !.WideSampleMatrixSlow(nTrees, nTip, nRef, maxSeconds)) {
      rowSums(as.matrix(dist(trees)))
    } else {
      colFn <- .WideSampleColumnOracle(dist, trees, nTrees)
      refs <- unique(round(seq(1, nTrees, length.out = nRef)))
      Reduce(function(sum, i) sum + colFn(i), refs, numeric(nTrees))
    }
  } else {
    # The diagonal is zero, so does not bias the sum
    rowSums(dmat)
  }
  # which.min breaks ties on the smallest index.
  # Return:
  which.min(total)
}

#' Build a column-oracle closure for the matrix-free `FarFirst()` path
#'
#' Returns a function of one 1-based index `i` giving the distances from tree
#' `i` to every tree, as required by the distance-column oracle path of
#' [Coreset::FarFirst()]. Probes
#' the `(tree, trees)` calling form once up front and fails clearly if the
#' supplied `dist` function does not support it.
#'
#' When `dist` is a \pkg{TreeDist} function known to accept `Splits` (see
#' `.WideSampleSplitsDist()`), the trees are converted with
#' [TreeTools::as.Splits()] once, here, rather than by `dist` on every column.
#' The distances are bit-identical; each column is faster.  Any other `dist`
#' receives the `phylo` trees, as does a listed one if conversion fails.
#' @keywords internal
.WideSampleColumnOracle <- function(dist, trees, nTrees) {
  if (.WideSampleSplitsDist(dist)) {
    trees <- tryCatch(as.Splits(trees), error = function(e) trees)
  }
  probe <- tryCatch(
    dist(trees[[1L]], trees),
    error = function(e) {
      stop("`dist` must accept `dist(trees[[i]], trees)` for tree sets too ",
           "large to build a full distance matrix; calling it raised: ",
           conditionMessage(e), call. = FALSE)
    }
  )
  if (!is.numeric(probe) || length(probe) != nTrees) {
    stop("`dist(trees[[i]], trees)` must return a numeric vector of length ",
         nTrees, "; got ",
         if (is.numeric(probe)) paste0("length ", length(probe))
         else class(probe)[[1L]], ".")
  }
  function(i) as.numeric(dist(trees[[i]], trees))
}

#' Is `dist` a TreeDist function that takes pre-computed `Splits`?
#'
#' Each listed function returns bit-identical `dist(tree, trees)` columns
#' from `Splits` as from `phylo` input, and is faster from `Splits`.
#' Matching is by identity, so wrappers and user functions are not listed and
#' keep receiving `phylo` trees.
#' @return Logical scalar.
#' @keywords internal
.WideSampleSplitsDist <- function(dist) {
  splitsFns <- list(
    TreeDist::ClusteringInfoDistance,
    TreeDist::PhylogeneticInfoDistance,
    TreeDist::MatchingSplitInfoDistance,
    TreeDist::MatchingSplitDistance,
    TreeDist::RobinsonFoulds,
    TreeDist::InfoRobinsonFoulds,
    .NyeDistance,
    TreeDist::JaccardRobinsonFoulds
  )
  # Return:
  any(vapply(splitsFns, identical, logical(1), dist))
}

#' Subset a multiPhylo preserving attributes
#'
#' Non-standard attributes describe the whole `multiPhylo` object (e.g.
#' `score`, `hits_to_best`, `replicate_scores`) and are copied over
#' unchanged, with one exception: `firstHit` is a per-*stage* tally computed
#' from the (pre-subset) set of tree names, so it no longer describes the
#' returned subset and is dropped rather than carried over stale.
#' [WhenFirstHit()] can recompute it from the subset's own names if needed.
#' @keywords internal
.SubsetMultiPhylo <- function(trees, idx) {
  saved <- attributes(trees)
  result <- trees[idx]
  standard <- c("names", "class")
  invalidated <- "firstHit"
  for (nm in setdiff(names(saved), c(standard, invalidated))) {
    attr(result, nm) <- saved[[nm]]
  }
  # Return:
  result
}
