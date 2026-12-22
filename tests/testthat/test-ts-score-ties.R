# Tier 2: skipped on CRAN; see tests/testing-strategy.md
skip_on_cran()

# Equally parsimonious trees can obtain scores that differ in the last few bits
# when a score is a sum of fractions.  Such trees must be treated as tied.

PoolTest <- function(scores, ids = seq_along(scores), ...) {
  edges <- lapply(ids, function(i) as.phylo(i, 8)[["edge"]])
  TreeSearch:::ts_pool_test(edges, scores, 8L, ...)
}

# 0.1 + 0.2 > 0.3 in floating point arithmetic
lower <- 0.3
higher <- 0.1 + 0.2

test_that("Pool retains trees tied to within rounding error", {
  expect_gt(higher, lower)
  for (scores in list(c(lower, higher), c(higher, lower),
                      c(higher, lower, higher))) {
    result <- PoolTest(scores)
    expect_true(all(result$added))
    expect_equal(result$pool_size, length(scores))
    expect_equal(result$hits_to_best, length(scores))
    # Lowest representative is reported, whichever order trees arrive in
    expect_identical(result$best_score, lower)
  }
})

test_that("Rediscovering a tied topology counts as a hit", {
  result <- PoolTest(c(lower, higher, higher), ids = c(1, 2, 2))
  expect_equal(result$added, c(TRUE, TRUE, FALSE))
  expect_equal(result$hits_to_best, 3)
})

test_that("Suboptimal threshold allows for rounding error", {
  # 0.7 + 0.1 < 0.8
  expect_lt(0.7 + 0.1, 0.8)
  expect_equal(PoolTest(c(0.7, 0.8), suboptimal = 0.1)$pool_size, 2)
  expect_equal(PoolTest(c(0.8, 0.7), suboptimal = 0.1)$pool_size, 2)
})

test_that("Genuine differences in score are respected", {
  result <- PoolTest(c(1 + 1e-9, 1, 1 + 1e-9))
  expect_equal(result$added, c(TRUE, TRUE, FALSE))
  expect_equal(result$pool_size, 1)
  expect_equal(result$hits_to_best, 1)

  # Tolerance is relative: high concavity constants give very small scores
  result <- PoolTest(c(1.001e-8, 1e-8, 1.001e-8))
  expect_equal(result$added, c(TRUE, TRUE, FALSE))
  expect_equal(result$pool_size, 1)
})

test_that("Full pool swaps, but does not grow, on a tie", {
  result <- PoolTest(c(lower, higher, lower, higher), max_size = 2L)
  expect_true(all(result$added))
  expect_equal(result$pool_size, 2)
  expect_equal(result$hits_to_best, 4)
})

test_that(".AtBestScore() recognizes ties", {
  AtBest <- TreeSearch:::.AtBestScore
  expect_equal(AtBest(c(higher, lower, 0.4)), c(TRUE, TRUE, FALSE))
  expect_equal(AtBest(c(12, 13, 12)), c(TRUE, FALSE, TRUE))
  expect_equal(AtBest(c(0, 1e-15)), c(TRUE, FALSE))
  expect_equal(AtBest(1 + c(0, 1e-9)), c(TRUE, FALSE))
  expect_equal(AtBest(numeric(0), 5), logical(0))
})

test_that("Suboptimality() reports zero for tied trees", {
  trees <- lapply(c(higher, lower, 0.4), function(score) {
    structure(as.phylo(1, 8), score = score)
  })
  expect_identical(Suboptimality(trees)[1:2], c(0, 0))
  expect_equal(Suboptimality(trees)[[3]], 0.1)
  expect_equal(Suboptimality(trees, normalize = TRUE), c(0, 0, 1 / 3))
})

# Compare a search against an exhaustive evaluation of every topology.
# `chars` lists each character's tokens for tips t1..t6.
ExpectAllOptimal <- function(chars, ...) {
  tips <- paste0("t", 1:6)
  dataset <- MatrixToPhyDat(matrix(unlist(strsplit(chars, "")), 6,
                                   dimnames = list(tips, NULL)))
  allTrees <- as.phylo(seq_len(NUnrooted(6)) - 1L, 6, tips)
  scores <- TreeLength(allTrees, dataset, ...)
  # Deliberately independent of the tolerance used within the package
  optimal <- scores < min(scores) + 1e-8
  # Check that the dataset exercises the problem
  expect_gt(length(unique(scores[optimal])), 1)

  Key <- function(trees) {
    vapply(trees, function(tr) {
      as.integer(as.TreeNumber(RootTree(RenumberTips(tr, tips), 1)))
    }, integer(1))
  }
  for (nThreads in 1:2) {
    set.seed(1)
    found <- MaximizeParsimony(dataset, ..., maxReplicates = 50,
                               targetHits = 50, collapse = FALSE,
                               nThreads = nThreads, verbosity = 0)
    expect_setequal(Key(found), Key(allTrees[optimal]))
    expect_equal(attr(found, "score"), min(scores))

    # collapse = TRUE filters the pool in R
    set.seed(1)
    collapsed <- MaximizeParsimony(dataset, ..., maxReplicates = 50,
                                   targetHits = 50, nThreads = nThreads,
                                   verbosity = 0)
    expect_true(all.equal(
      Consensus(collapsed),
      Consensus(allTrees[optimal]),
      use.edge.length = FALSE
    ))
  }
}

test_that("Implied weights search finds every equally optimal tree", {
  ExpectAllOptimal(c("001101", "101010", "101111", "011001", "111010",
                     "110001", "100111"),
                   concavity = 10, extended_iw = FALSE)
})

test_that("Profile search finds every equally optimal tree", {
  ExpectAllOptimal(c("010101", "111101", "100110", "000101", "111000",
                     "100110", "100000"),
                   concavity = "profile")
})

test_that("Each topology is returned only once", {
  # Collapsed flags, on which the pool deduplicates, depend on root position
  tips <- paste0("t", 1:6)
  dataset <- MatrixToPhyDat(matrix(
    unlist(strsplit(c("101111", "001111", "100010", "100101"), "")), 6,
    dimnames = list(tips, NULL)))
  for (nThreads in 1:2) {
    set.seed(1)
    found <- MaximizeParsimony(dataset, maxReplicates = 30, targetHits = 30,
                               collapse = FALSE, nThreads = nThreads,
                               verbosity = 0)
    ids <- vapply(found, function(tr) {
      as.integer(as.TreeNumber(RootTree(RenumberTips(tr, tips), 1)))
    }, integer(1))
    expect_equal(anyDuplicated(ids), 0)
    expect_equal(attr(found, "n_topologies"), length(ids))
  }
})
