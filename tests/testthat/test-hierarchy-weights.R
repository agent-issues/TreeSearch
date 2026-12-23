# Character weights when scoring under a CharacterHierarchy

library("TreeTools", quietly = TRUE)

weightMat <- cbind(
  c(0, 0, 0, 1, 1, 1, 1, 1),
  c("-", "-", "-", 0, 1, 0, 1, 0),
  c("-", "-", "-", 0, 0, 1, 1, 1),
  c(0, 1, 0, 1, 1, 0, 1, 0),
  c(0, 0, 1, 1, 0, 1, 1, 0)
)
rownames(weightMat) <- paste0("t", 1:8)
weightHier <- CharacterHierarchy("1" = 2:3)
weightTree <- PectinateTree(rownames(weightMat))

WeightedData <- function(weight, mat = weightMat) {
  dataset <- MatrixToPhyDat(mat)
  attr(dataset, "weight") <- weight
  dataset
}

Score <- function(weight, method, tree = weightTree) {
  TreeLength(tree, WeightedData(weight), hierarchy = weightHier,
             inapplicable = method)
}

test_that("TreeLength() weights hierarchy blocks and ordinary characters", {
  # Ordinary characters contribute 4 and 3 steps
  for (method in c("hsj", "xform")) {
    block <- c(hsj = 2.5, xform = 6)[[method]]
    expect_equal(Score(rep(1, 5), method), block + 4 + 3)
    expect_equal(Score(rep(2, 5), method), 2 * (block + 4 + 3))
    expect_equal(Score(c(1, 1, 1, 3, 2), method), block + 3 * 4 + 2 * 3)
    expect_equal(Score(c(3, 3, 3, 1, 0), method), 3 * block + 4)

    # Exclude blocks or ordinary characters
    expect_equal(Score(c(0, 0, 0, 1, 1), method), 4 + 3)
    expect_equal(Score(c(1, 1, 1, 0, 0), method), block)
    expect_equal(Score(rep(0, 5), method), 0)

    # Fractional weights share a scale
    expect_equal(Score(c(1, 1, 1, 0.5, 0.5), method), 1260 * (block + 3.5))
    expect_equal(Score(c(0.5, 0.5, 0.5, 1, 1), method), 1260 * (block / 2 + 7))
  }
})

test_that("TreeLength() weights lists of trees consistently", {
  trees <- c(weightTree, BalancedTree(rownames(weightMat)))
  for (method in c("hsj", "xform")) {
    for (weight in list(rep(1, 5), c(2, 2, 2, 0.5, 1), c(0, 0, 0, 1, 1))) {
      expect_equal(
        Score(weight, method, trees),
        c(Score(weight, method, trees[[1]]), Score(weight, method, trees[[2]]))
      )
    }
  }
})

test_that("Weights must be equal within a block", {
  expect_error(Score(c(1, 2, 1, 1, 1), "hsj"),
               "must have equal weights; characters 1, 2, 3 have weights 1, 2, 1")
  expect_error(Score(c(1, 1, 0, 1, 1), "xform"), "equal weights")
  expect_error(Score(c(1, 1, NA, 1, 1), "hsj"), "finite")
  expect_error(Score(c(1, 1, -1, 1, 1), "xform"), "non-negative")
  expect_error(
    MaximizeParsimony(WeightedData(c(1, 2, 1, 1, 1)), hierarchy = weightHier,
                      inapplicable = "hsj", verbosity = 0),
    "equal weights")
  expect_error(
    Resample(WeightedData(c(1, 2, 1, 1, 1)), hierarchy = weightHier,
             inapplicable = "hsj"),
    "equal weights")
})

test_that("Pattern weights are shared between characters", {
  # Characters 2 and 3 are identical; character 6 duplicates character 1
  mat <- weightMat[, c(1, 2, 2, 4, 5, 1)]
  dataset <- MatrixToPhyDat(mat)
  expect_equal(max(attr(dataset, "weight")), 2)
  weights <- TreeSearch:::.HierarchyWeights(dataset, weightHier)
  expect_identical(weights[["block"]], 1L)
  index <- attr(dataset, "index")
  expect_identical(weights[["free"]][index[4:6]], rep(1L, 3))
  expect_identical(weights[["free"]][index[2]], 0L)

  # An integer pattern weight that is shared unevenly requires scaling
  attr(dataset, "weight")[] <- 1
  weights <- TreeSearch:::.HierarchyWeights(dataset, weightHier)
  expect_identical(weights[["block"]], 630L)
  expect_identical(weights[["free"]][index[4:6]], c(1260L, 1260L, 630L))
})

test_that("Nested blocks inherit the weight of their parent", {
  hierarchy <- CharacterHierarchy("1" = list(2, "3" = 4), "5" = 6)
  Weights <- function(blockWeights) {
    vapply(TreeSearch:::.HierarchyToBlocks(hierarchy, blockWeights),
           `[[`, double(1), "weight")
  }
  expect_equal(Weights(2:3), c(2, 2, 3))
  expect_equal(Weights(c(0, 3)), 3)
  expect_identical(TreeSearch:::.HierarchyToBlocks(hierarchy, c(0, 0)), list())
})

test_that("MaximizeParsimony() reports weighted hierarchical scores", {
  skip_on_cran()
  for (method in c("hsj", "xform")) {
    for (weight in list(c(1, 1, 1, 0.5, 0.5), rep(2, 5), c(0, 0, 0, 1, 1))) {
      set.seed(1)
      dataset <- WeightedData(weight)
      trees <- MaximizeParsimony(dataset, hierarchy = weightHier,
                                 inapplicable = method, maxReplicates = 4,
                                 verbosity = 0)
      expect_equal(
        attr(trees, "score"),
        min(TreeLength(RootTree(MakeTreeBinary(trees[[1]]), "t1"), dataset,
                       hierarchy = weightHier, inapplicable = method))
      )
    }
  }
})

test_that("MaximizeParsimony() lets weights determine the optimal tree", {
  skip_on_cran()
  # Exclude all but the final character, so it alone determines the tree
  for (method in c("hsj", "xform")) {
    set.seed(1)
    trees <- MaximizeParsimony(WeightedData(c(0, 0, 0, 0, 1)),
                               hierarchy = weightHier, inapplicable = method,
                               maxReplicates = 4, verbosity = 0)
    expect_equal(attr(trees, "score"), 1)
  }
})

test_that("Resampling retains character weights", {
  HRW <- TreeSearch:::.HierarchicalResampleWeights
  dataset <- WeightedData(c(3, 3, 3, 2, 0))
  index <- attr(dataset, "index")
  set.seed(1)
  jack <- replicate(20, HRW(dataset, weightHier, FALSE, 0.5), simplify = FALSE)
  for (rep in jack) {
    # Two units with non-zero weight, of which one is retained
    expect_identical(rep[["blockWeights"]], 3L)
    expect_equal(rep[["blockCounts"]] + rep[["nonHierarchyWeights"]][index[4]] / 2,
                 1)
    expect_equal(rep[["nonHierarchyWeights"]][index[5]], 0)
  }

  # Fractional weights share a scale
  boot <- HRW(WeightedData(c(1, 1, 1, 0.5, 0.5)), weightHier, TRUE, 1)
  expect_identical(boot[["blockWeights"]], 1260L)
  expect_true(all(boot[["nonHierarchyWeights"]] %in% (0:3 * 630L)))
  expect_equal(sum(boot[["nonHierarchyWeights"]]) / 630 +
                 boot[["blockCounts"]], 3)

  # Too few units to resample
  single <- HRW(WeightedData(c(2, 2, 2, 0, 0)), weightHier, FALSE, 0.5)
  expect_identical(single[["blockCounts"]], 1L)
  expect_equal(sum(single[["nonHierarchyWeights"]]), 0)
  none <- HRW(WeightedData(rep(0, 5)), weightHier, FALSE, 0.5)
  expect_identical(none[["blockCounts"]], 0L)
})

test_that("Resample() accepts weighted hierarchical data", {
  skip_on_cran()
  for (method in c("hsj", "xform")) {
    set.seed(1)
    dataset <- WeightedData(c(0.5, 0.5, 0.5, 1, 2))
    trees <- Resample(dataset, hierarchy = weightHier, inapplicable = method,
                      nReplicates = 3)
    expect_length(trees, 3)
    # Any score is a multiple of the smallest scaled weight, 630, or, as HSJ
    # block scores may be multiples of a half, 315
    expect_equal(vapply(trees, attr, 1, "score") %% 315, rep(0, 3))
  }
})
