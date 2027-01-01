# Tier 1: runs on CRAN
# Tests for WideSample() — Max-Min diversity (MMDP) tree subsampling
skip_if_not_installed("Coreset")

test_that("n >= length(trees) returns all trees", {
  trees <- as.phylo(0:9, nTip = 8)
  attr(trees, "score") <- 42
  result <- WideSample(trees, 10)
  expect_equal(length(result), 10)
  expect_equal(attr(result, "score"), 42)
  result2 <- WideSample(trees, 20)
  expect_equal(length(result2), 10)
})

test_that("n = 0 returns empty multiPhylo", {
  trees <- as.phylo(0:4, nTip = 8)
  result <- WideSample(trees, 0)
  expect_s3_class(result, "multiPhylo")
  expect_equal(length(result), 0)
})

test_that("n = 1 returns the medoid deterministically", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  names(trees) <- paste0("t", seq_along(trees))
  d <- as.matrix(TreeDist::ClusteringInfoDistance(trees))
  result <- WideSample(trees, 1, dist = d)
  expect_equal(length(result), 1)
  # The medoid minimizes summed distance to the rest (most central tree).
  expect_equal(names(result), names(trees)[which.min(rowSums(d))])
  expect_equal(result, WideSample(trees, 1, dist = d))  # deterministic, no RNG
})

test_that("n = 1 returns a central tree without building a matrix", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(seq(0, 10000, length.out = 150), nTip = 8)
  names(trees) <- paste0("t", seq_along(trees))
  centrality <- rowMeans(as.matrix(TreeDist::ClusteringInfoDistance(trees)))
  columnsOnly <- function(tree1, tree2 = NULL) {
    if (is.null(tree2) && length(tree1) > 2) stop("Full matrix requested")
    TreeDist::ClusteringInfoDistance(tree1, tree2)
  }

  # Too many trees for a matrix
  withr::with_options(list(WideSample.buildCeiling = 5L), {
    result <- WideSample(trees, 1, dist = columnsOnly)
    # All trees serve as references in a small set, so the medoid is exact
    few <- trees[1:10]
    expect_identical(
      names(WideSample(few, 1)),
      names(few)[which.min(rowSums(as.matrix(
        TreeDist::ClusteringInfoDistance(few))))]
    )
  })
  expect_length(result, 1)
  # Reference trees are a sample, so the result is near-optimal
  expect_lt(centrality[[names(result)]], quantile(centrality, 0.1))

  # Too slow to build a matrix
  local_mocked_bindings(.WideSampleMatrixSlow = function(...) TRUE)
  expect_identical(WideSample(trees, 1, dist = columnsOnly), result)

  # Fewer reference trees are used when time is short
  counter <- new.env(parent = emptyenv())
  counter[["n"]] <- 0
  counting <- function(tree1, tree2 = NULL) {
    if (length(tree2) == length(trees)) {
      counter[["n"]] <- counter[["n"]] + 1
    }
    columnsOnly(tree1, tree2)
  }
  WideSample(trees, 1, dist = counting, maxSeconds = 1e-6)
  expect_equal(counter[["n"]], 10 + 1)  # Including one to check validity
  counter[["n"]] <- 0
  WideSample(trees, 1, dist = counting, maxSeconds = Inf)
  expect_equal(counter[["n"]], 100 + 1)
})

test_that("WideSample selects more diverse trees than random draws", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:99, nTip = 12)
  n <- 10
  # Minimum pairwise distance within a tree subset (the T_k objective).
  minGap <- function(treeSub) {
    m <- as.matrix(TreeDist::ClusteringInfoDistance(treeSub))
    min(m[lower.tri(m)])
  }

  wideGap <- minGap(WideSample(trees, n, effort = 1))

  set.seed(5028)
  randomGaps <- vapply(1:20, function(i)
    minGap(trees[sample.int(length(trees), n)]), double(1))
  # The dispersion-maximising subset should beat the median random draw.
  expect_gte(wideGap, median(randomGaps))
})

test_that("pre-computed dist (object and matrix) match the function path", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:29, nTip = 8)
  d <- TreeDist::ClusteringInfoDistance(trees)

  result_fn   <- WideSample(trees, 5, effort = 1)
  result_dist <- WideSample(trees, 5, dist = d, effort = 1)
  result_mat  <- WideSample(trees, 5, dist = as.matrix(d), effort = 1)

  expect_equal(result_fn, result_dist)
  expect_equal(result_fn, result_mat)
})

test_that("attributes are preserved", {
  trees <- as.phylo(0:9, nTip = 8)
  attr(trees, "score") <- 123.4
  attr(trees, "hits_to_best") <- 5L
  result <- WideSample(trees, 3)
  expect_equal(attr(result, "score"), 123.4)
  expect_equal(attr(result, "hits_to_best"), 5L)
})

test_that("effort = 1 (FarFirst) preserves ascending input order", {
  trees <- as.phylo(0:99, nTip = 8)
  names(trees) <- paste0("tree", 0:99)
  result <- WideSample(trees, 6, effort = 1)
  idx <- match(names(result), names(trees))
  expect_equal(idx, sort(idx))
})

test_that("firstHit is dropped rather than carried over stale", {
  trees <- as.phylo(0:9, nTip = 8)
  names(trees) <- paste0("tree", seq_along(trees))
  attr(trees, "firstHit") <- table(rep("seed", length(trees)))
  result <- WideSample(trees, 3, effort = 1)
  expect_null(attr(result, "firstHit"))
})

test_that("a whole-object attribute is copied unsubsetted, even if its length coincides with n", {
  trees <- as.phylo(0:9, nTip = 8)
  # `replicate_scores` is indexed by search replicate, not by tree, so its
  # length has no relationship to length(trees); here it coincides with the
  # requested subset size (3) purely to check that coincidence isn't
  # mistaken for a per-tree vector and scrambled.
  attr(trees, "replicate_scores") <- c(50, 48, 45)
  result <- WideSample(trees, 3, effort = 1)
  expect_equal(attr(result, "replicate_scores"), c(50, 48, 45))
})

test_that("WideSample is deterministic on the RNG-free tiers", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:49, nTip = 10)
  # FarFirst (peripheral seed) and DropAdd (tabu search) draw on no RNG, so a
  # forced effort 1 or 2 is bit-reproducible. (Auto, Grasp and exact may vary
  # their selection with the session RNG -- see the Grasp test below.)
  expect_equal(WideSample(trees, 8, effort = 1),
               WideSample(trees, 8, effort = 1))
  expect_equal(WideSample(trees, 8, effort = 2),
               WideSample(trees, 8, effort = 2))
})

test_that("Grasp tier (effort 3) is reproducible under set.seed", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:39, nTip = 10)
  set.seed(1)
  a <- WideSample(trees, 6, effort = 3)
  set.seed(1)
  b <- WideSample(trees, 6, effort = 3)
  expect_equal(a, b)
})

# Input validation --------------------------------------------------------

test_that("input validation works", {
  trees <- as.phylo(0:4, nTip = 8)
  expect_error(WideSample(list(1, 2), 2), "multiPhylo")
  expect_error(WideSample(trees, -1), "non-negative")
  expect_error(WideSample(trees, c(1, 2)), "single")
  expect_error(WideSample(trees, NA), "non-negative")
})

test_that("effort is validated", {
  trees <- as.phylo(0:9, nTip = 8)
  expect_error(WideSample(trees, 3, effort = 5), "effort")
  expect_error(WideSample(trees, 3, effort = 0), "effort")
})

test_that("dist dimension mismatch is caught", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  bad_dist <- TreeDist::ClusteringInfoDistance(trees[1:5])
  expect_error(WideSample(trees, 3, dist = bad_dist), "rows")
})

test_that("bad dist argument is caught", {
  trees <- as.phylo(0:4, nTip = 8)
  expect_error(WideSample(trees, 2, dist = "nope"),
               "must be a function")
})

# Similarities ------------------------------------------------------------

test_that("NyeSimilarity() is used as a distance", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(seq(0, 10000, length.out = 60), nTip = 8)
  nye <- TreeDist::NyeSimilarity(trees, similarity = FALSE)
  for (eff in 1:2) {
    expect_identical(
      WideSample(trees, 6, dist = TreeDist::NyeSimilarity, effort = eff),
      WideSample(trees, 6, dist = nye, effort = eff)
    )
  }

  # Selected trees are more distinct than the set as a whole
  wide <- WideSample(trees, 6, dist = TreeDist::NyeSimilarity, effort = 2)
  expect_gt(mean(TreeDist::ClusteringInfoDistance(wide)),
            mean(TreeDist::ClusteringInfoDistance(trees)))

  # A single tree is the most central, not the most peripheral
  expect_identical(
    WideSample(trees, 1, dist = TreeDist::NyeSimilarity)[[1]],
    trees[[which.min(rowSums(as.matrix(nye)))]]
  )

  # Matrix-free path
  withr::local_options(WideSample.buildCeiling = 5L)
  expect_identical(
    WideSample(trees, 6, dist = TreeDist::NyeSimilarity, effort = 1),
    WideSample(trees, 6, dist = nye, effort = 1)
  )
})

test_that("similarities are rejected", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  similarities <- list(
    TreeDist::MASTSize,
    TreeDist::MASTInfo,
    TreeDist::MutualClusteringInfo,
    TreeDist::SharedPhylogeneticInfo,
    TreeDist::MatchingSplitInfo,
    function(...) TreeDist::NyeSimilarity(..., normalize = TRUE),
    function(tree1, tree2) TreeDist::MutualClusteringInfo(tree1, tree2)
  )
  for (fn in similarities) {
    expect_error(WideSample(trees, 3, dist = fn), "not similarities")
    expect_error(WideSample(trees, 1, dist = fn), "not similarities")
  }
  # An unresolved tree shares no information with itself
  withStar <- c(StarTree(trees[[1]]), trees)
  expect_error(WideSample(withStar, 3, dist = TreeDist::MutualClusteringInfo),
               "not similarities")

  expect_error(WideSample(trees, 3, dist = TreeDist::NyeSimilarity(trees)),
               "diagonal must be zero")
})

test_that("distances are not mistaken for similarities", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  distances <- list(
    TreeDist::ClusteringInfoDistance,
    TreeDist::PhylogeneticInfoDistance,
    TreeDist::MatchingSplitInfoDistance,
    TreeDist::MatchingSplitDistance,
    TreeDist::RobinsonFoulds,
    TreeDist::InfoRobinsonFoulds,
    TreeDist::JaccardRobinsonFoulds,
    TreeDist::KendallColijn,
    TreeDist::PathDist,
    TreeDist::SPRDist,
    function(...) TreeDist::NyeSimilarity(..., similarity = FALSE)
  )
  for (fn in distances) {
    expect_identical(TreeSearch:::.WideSampleDistance(fn, trees), fn)
  }

  # Functions that cannot be checked on a single tree are used as supplied
  d <- TreeDist::ClusteringInfoDistance(trees)
  fixed <- function(...) d
  expect_identical(TreeSearch:::.WideSampleDistance(fixed, trees), fixed)
  fussy <- function(trees) {
    if (length(trees) < 3) stop("Too few trees")
    TreeDist::ClusteringInfoDistance(trees)
  }
  expect_identical(TreeSearch:::.WideSampleDistance(fussy, trees), fussy)
  fixedColumn <- function(tree1, tree2) as.matrix(d)[, 1]
  expect_identical(TreeSearch:::.WideSampleDistance(fixedColumn, trees),
                   fixedColumn)
})

# Solver tiers ------------------------------------------------------------

test_that("FarFirst() is called with named arguments, robust to formal order", {
  # A stub with formals in a different order to Coreset::FarFirst()'s
  # (k, d, N, ...): only fully-named call sites bind correctly regardless of
  # the package's chosen formal order.
  mockFarFirst <- function(d, k, N, ...) {
    stopifnot(is.numeric(k), length(k) == 1, is.function(d), is.numeric(N))
    seq_len(k)
  }
  testthat::local_mocked_bindings(FarFirst = mockFarFirst, .package = "Coreset")

  trees <- as.phylo(0:9, nTip = 8)
  expect_length(WideSample(trees, 3, effort = 1), 3)      # tier-1 selection
})

test_that("effort 1/2/3 return valid diverse subsets", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:39, nTip = 10)
  set.seed(1)  # effort 3 (Grasp) draws on the session RNG
  for (eff in 1:3) {
    res <- WideSample(trees, 6, effort = eff, maxSeconds = 0.05)
    expect_equal(length(res), 6)
    expect_true(all(names(res) %in% names(trees)))
  }
})

test_that("effort 4 matches or beats the heuristic optimum on small sets", {
  skip_if_not_installed("TreeDist")
  skip_if_not_installed("highs")
  trees <- as.phylo(0:14, nTip = 8)
  n <- 4
  minGap <- function(treeSub) {
    m <- as.matrix(TreeDist::ClusteringInfoDistance(treeSub))
    min(m[lower.tri(m)])
  }
  exact     <- WideSample(trees, n, effort = 4)
  heuristic <- WideSample(trees, n, effort = 1)
  expect_gte(minGap(exact), minGap(heuristic))  # exact optimum is best-or-equal
})

test_that("forced effort 4 above the exact ceiling warns about cost", {
  skip_if_not_installed("TreeDist")
  skip_if_not_installed("highs")
  skip_on_cran()
  trees <- as.phylo(0:209, nTip = 8)  # > 200 trips the warning
  # The solver may also warn that it ran out of time
  suppressWarnings(expect_warning(
    WideSample(trees, 3, effort = 4, maxSeconds = 0.05),
    "may be very slow"
  ), classes = "warning")
})

test_that("exact tier warns, and uses the better set, if optimum not proven", {
  skip_if_not_installed("TreeDist")
  skip_if_not_installed("highs")
  trees <- as.phylo(0:39, nTip = 10)
  names(trees) <- paste0("t", seq_along(trees))
  d <- TreeDist::ClusteringInfoDistance(trees)
  n <- 6
  dropAdd <- WideSample(trees, n, dist = d, effort = 2)
  optimum <- WideSample(trees, n, dist = d, effort = 4, maxSeconds = Inf)
  minGap <- function(treeSub) min(TreeDist::ClusteringInfoDistance(treeSub))
  poor <- trees[seq_len(n)]
  expect_lt(minGap(poor), minGap(dropAdd))
  expect_no_warning(WideSample(trees, n, dist = d, effort = 4,
                               maxSeconds = Inf))

  # Simulate a solver that runs out of time with a given solution
  found <- NULL
  local_mocked_bindings(
    ExactMaxMin = function(k, d, maxSeconds) {
      structure(match(names(found), names(trees)), proven = FALSE)
    },
    .package = "Coreset"
  )
  found <- poor
  expect_warning(result <- WideSample(trees, n, dist = d, effort = 4),
                 "Could not prove")
  expect_identical(result, dropAdd)

  found <- optimum
  expect_warning(result <- WideSample(trees, n, dist = d, effort = 4),
                 "Could not prove")
  expect_gte(minGap(result), minGap(dropAdd))
  expect_equal(minGap(result), minGap(optimum))

  # The solver is also used by default for small sets
  found <- poor
  expect_warning(WideSample(trees, n, dist = d), "Could not prove")
})

# Tier-selection logic (no solving) ---------------------------------------

test_that(".SelectWideSampleTier keys on (matrix-available, N)", {
  sel <- TreeSearch:::.SelectWideSampleTier
  ceil <- 12000L
  exCeil <- 200L
  # Auto: matrix present beyond the build ceiling still reaches DropAdd, not
  # the matrix-free FarFirst.
  expect_equal(sel(NULL, TRUE,  20000L, ceil), 2L)
  # Auto: a function beyond the build ceiling falls back to FarFirst.
  expect_equal(sel(NULL, FALSE, 20000L, ceil), 1L)
  # Auto: moderate N builds the matrix for DropAdd.
  expect_equal(sel(NULL, FALSE, 5000L,  ceil), 2L)
  # Auto: small N reaches the exact tier when highs is available, else DropAdd.
  expect_equal(sel(NULL, FALSE, 50L, ceil, exCeil, highsAvailable = TRUE), 4L)
  expect_equal(sel(NULL, FALSE, 50L, ceil, exCeil, highsAvailable = FALSE), 2L)
  # Auto: just above the exact ceiling never auto-selects exact (Grasp is
  # opt-in, so DropAdd is the auto heuristic here).
  expect_equal(sel(NULL, TRUE, 201L, ceil, exCeil, highsAvailable = TRUE), 2L)
  # Forced effort 1 is always reachable.
  expect_equal(sel(1L,   FALSE, 20000L, ceil), 1L)
  # Forced effort 2/3/4 with a function past the build ceiling is a hard error.
  expect_error(sel(2L, FALSE, 20000L, ceil), "build ceiling")
  expect_error(sel(3L, FALSE, 20000L, ceil), "build ceiling")
  expect_error(sel(4L, FALSE, 20000L, ceil), "build ceiling")
  # Forced effort 2/3/4 with a supplied matrix past the ceiling is fine.
  expect_equal(sel(2L, TRUE, 20000L, ceil), 2L)
  expect_equal(sel(3L, TRUE, 20000L, ceil), 3L)
  expect_equal(sel(4L, TRUE, 20000L, ceil), 4L)
})

test_that(".SelectWideSampleTier avoids matrices that are slow to build", {
  sel <- TreeSearch:::.SelectWideSampleTier
  ceil <- 12000L
  exCeil <- 200L
  for (nTrees in c(50L, 5000L)) {
    expect_equal(sel(NULL, FALSE, nTrees, ceil, exCeil, TRUE,
                     matrixSlow = TRUE), 1L)
  }
  # A matrix that already exists costs nothing to build
  expect_equal(sel(NULL, TRUE, 5000L, ceil, exCeil, TRUE, matrixSlow = TRUE),
               2L)
  # A forced effort is honoured
  for (effort in 1:4) {
    expect_equal(sel(effort, FALSE, 5000L, ceil, exCeil, TRUE,
                     matrixSlow = TRUE), effort)
  }
})

test_that(".WideSampleMatrixSlow() reflects trees, leaves and time limit", {
  slow <- TreeSearch:::.WideSampleMatrixSlow
  expect_false(slow(1000, 40, 22, 60))
  expect_true(slow(12000, 40, 22, 60))
  expect_true(slow(1000, 200, 22, 60))
  expect_true(slow(1000, 40, 22, 1))
  expect_false(slow(12000, 200, 22, Inf))
  # Integer input does not overflow
  expect_true(slow(100000L, 1000L, 22L, 60))
  # A matrix is cheaper than calculating most of its columns individually
  expect_false(slow(12000, 40, 11000, 60))
})

test_that("maxSeconds limits time spent calculating distances", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:59, nTip = 12)
  columnsOnly <- function(tree1, tree2 = NULL) {
    if (is.null(tree2) && length(tree1) > 2) stop("Full matrix requested")
    TreeDist::ClusteringInfoDistance(tree1, tree2)
  }
  expect_error(WideSample(trees, 2, dist = columnsOnly), "Full matrix")

  # Pretend that distances are slow, but heed `maxSeconds`
  local_mocked_bindings(.WideSampleMatrixSlow = function(
    nTrees, nTip, nCol, maxSeconds) {
    expect_equal(c(nTrees, nTip, nCol), c(60, 12, 7))
    maxSeconds < 60
  })
  expect_identical(WideSample(trees, 5, dist = columnsOnly, maxSeconds = 59),
                   WideSample(trees, 5, effort = 1))
  expect_error(WideSample(trees, 5, dist = columnsOnly, maxSeconds = Inf),
               "Full matrix")
  # A specified effort takes precedence
  expect_error(
    WideSample(trees, 5, dist = columnsOnly, effort = 2, maxSeconds = 1),
    "Full matrix"
  )
  # Existing distances are used
  d <- TreeDist::ClusteringInfoDistance(trees)
  expect_identical(WideSample(trees, 5, dist = d, effort = 2, maxSeconds = 59),
                   WideSample(trees, 5, dist = d, effort = 2))

  expect_error(WideSample(trees, 5, maxSeconds = 0), "maxSeconds")
  expect_error(WideSample(trees, 1, maxSeconds = NA), "maxSeconds")
})

test_that(".WideSampleColumnOracle probes the (tree, trees) contract", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  oracle <- TreeSearch:::.WideSampleColumnOracle(
    TreeDist::ClusteringInfoDistance, trees, length(trees)
  )
  col1 <- oracle(1L)
  expect_length(col1, length(trees))
  expect_true(is.numeric(col1))

  # A function that returns the wrong length is rejected up front.
  badFn <- function(a, b) 1:3
  expect_error(
    TreeSearch:::.WideSampleColumnOracle(badFn, trees, length(trees)),
    "length"
  )
})

test_that(".WideSampleColumnOracle converts to Splits once for TreeDist dists", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  # Reorder one tree's leaves: conversion must still align leaf labels.
  trees[[4]] <- RenumberTips(trees[[4]], rev(TipLabels(trees[[4]])))
  nTrees <- length(trees)
  ref <- as.matrix(TreeDist::ClusteringInfoDistance(trees))

  oracle <- TreeSearch:::.WideSampleColumnOracle(
    TreeDist::ClusteringInfoDistance, trees, nTrees
  )
  held <- environment(oracle)[["trees"]]
  expect_true(all(vapply(held, inherits, logical(1), "Splits")))
  for (i in seq_len(nTrees)) {
    expect_equal(oracle(i), unname(ref[, i]))
  }

  # Each listed function gives the same column from Splits as from phylo.
  for (fn in list(TreeDist::PhylogeneticInfoDistance,
                  TreeDist::MatchingSplitInfoDistance,
                  TreeDist::MatchingSplitDistance,
                  TreeDist::RobinsonFoulds,
                  TreeDist::InfoRobinsonFoulds,
                  TreeSearch:::.NyeDistance,
                  TreeDist::JaccardRobinsonFoulds)) {
    expect_true(TreeSearch:::.WideSampleSplitsDist(fn))
    expect_identical(TreeSearch:::.WideSampleColumnOracle(fn, trees, nTrees)(4L),
                     as.numeric(fn(trees[[4]], trees)))
  }

  # Unlisted functions, including wrappers of listed ones, receive phylo.
  wrapper <- function(a, b) TreeDist::ClusteringInfoDistance(a, b)
  expect_false(TreeSearch:::.WideSampleSplitsDist(wrapper))
  phyloOnly <- function(a, b) {
    stopifnot(inherits(a, "phylo"), inherits(b, "multiPhylo"))
    TreeDist::ClusteringInfoDistance(a, b)
  }
  expect_equal(
    TreeSearch:::.WideSampleColumnOracle(phyloOnly, trees, nTrees)(2L),
    unname(ref[, 2L])
  )
})

test_that(".WideSampleColumnOracle keeps phylo trees if conversion fails", {
  skip_if_not_installed("TreeDist")
  trees <- as.phylo(0:9, nTip = 8)
  local_mocked_bindings(as.Splits = function(...) stop("no splits"))
  oracle <- TreeSearch:::.WideSampleColumnOracle(
    TreeDist::ClusteringInfoDistance, trees, length(trees)
  )
  expect_s3_class(environment(oracle)[["trees"]], "multiPhylo")
  expect_equal(oracle(3L),
               as.numeric(TreeDist::ClusteringInfoDistance(trees[[3]], trees)))
})

test_that("matrix-free FarFirst selects as from a pre-computed matrix", {
  skip_if_not_installed("TreeDist")
  skip_if_not_installed("Coreset")
  trees <- as.phylo(0:59, nTip = 12)
  withr::local_options(WideSample.buildCeiling = 5L)
  expect_identical(
    WideSample(trees, 6, effort = 1),
    WideSample(trees, 6, dist = TreeDist::ClusteringInfoDistance(trees),
               effort = 1)
  )
})
