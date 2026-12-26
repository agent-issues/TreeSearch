library("TreeTools", quietly = TRUE)

# Issue #136 (A15-04): Ratchet()'s early-exit paths (stopAtScore= met either
# before or during search) skipped the bookkeeping that its return value
# depends on, so the returned tree and its "score" attribute could disagree.
# The property that must hold on every exit path: a tree's own recomputed
# TreeLength() must equal its "score" attribute.

trueTree <- ape::read.tree(text = "(((((1,2),3),4),5),6);")
dataset <- TreeTools::StringToPhyDat("110000 111000 111100", 1:6, byTaxon = FALSE)
startTree <- TreeTools::RenumberTips(ape::read.tree(
  text = "(((1, 6), 3), (2, (4, 5)));"), trueTree$tip.label)
startScore <- TreeLength(startTree, dataset)
trueScore <- TreeLength(trueTree, dataset)
preparedData <- PrepareData(dataset)

test_that("Ratchet(stopAtScore=) already met on entry returns a consistent tree", {
  result <- Ratchet(startTree, preparedData, stopAtScore = startScore,
                    verbosity = 0)
  expect_false(is.null(attr(result, "score")))
  expect_equal(TreeLength(result, dataset), attr(result, "score"))
  expect_equal(attr(result, "score"), startScore)

  resultAll <- Ratchet(startTree, preparedData, stopAtScore = startScore,
                       returnAll = TRUE, verbosity = 0)
  expect_s3_class(resultAll, "multiPhylo")
  expect_length(resultAll, 1)
  expect_equal(TreeLength(resultAll[[1]], dataset), attr(resultAll[[1]], "score"))
})

test_that("Ratchet(stopAtScore=) met mid-search returns a consistent tree", {
  oldSeed <- if (exists(".Random.seed", .GlobalEnv)) .GlobalEnv[[".Random.seed"]] else NULL
  on.exit(if (is.null(oldSeed)) rm(".Random.seed", envir = .GlobalEnv) else
    assign(".Random.seed", oldSeed, envir = .GlobalEnv))
  set.seed(1)

  result <- Ratchet(startTree, preparedData, stopAtScore = trueScore,
                    swappers = list(TBRSwap, SPRSwap, NNISwap),
                    ratchIter = 3, searchHits = 5, verbosity = 0)
  expect_equal(attr(result, "score"), trueScore)
  # This is the assertion that failed pre-fix: the tree returned carried the
  # improved score but was, independently, the untouched input tree.
  expect_equal(TreeLength(result, dataset), attr(result, "score"))

  resultAll <- Ratchet(startTree, preparedData, stopAtScore = trueScore,
                       swappers = list(TBRSwap, SPRSwap, NNISwap),
                       ratchIter = 3, searchHits = 5, returnAll = TRUE,
                       verbosity = 0)
  expect_s3_class(resultAll, "multiPhylo")
  # A stopAtScore hit mid-search can only ever bank the single hitting
  # candidate: every earlier iteration scored above stopAtScore + suboptimal,
  # so only the BREAK-path forest slot survives the keepers filter.
  expect_length(resultAll, 1)
  expect_equal(TreeLength(resultAll[[1]], dataset), attr(resultAll[[1]], "score"))
})

test_that("MultiRatchet() survives an already-met stopAtScore", {
  expect_silent(result <- MultiRatchet(startTree, preparedData,
                                       stopAtScore = startScore,
                                       nSearch = 2, verbosity = 0)
  )
  expect_s3_class(result, "multiPhylo")
  for (phy in result) {
    expect_equal(TreeLength(phy, dataset), attr(phy, "score"))
  }
})

test_that("Ratchet() sends TreeScorer to its bootstrap phase (#137)", {
  calls <- new.env(parent = emptyenv())
  calls[["n"]] <- 0
  Scorer <- function(parent, child, dataset, ...) {
    calls[["n"]] <- calls[["n"]] + 1
    EdgeListScore(parent, child, dataset, ...)
  }
  calls[["booting"]] <- 0
  Count <- function(Bootstrap) {
    before <- calls[["n"]]
    result <- Bootstrap
    calls[["booting"]] <- calls[["booting"]] + calls[["n"]] - before
    result
  }
  Run <- function(Bootstrapper) {
    calls[["booting"]] <- 0
    Ratchet(startTree, preparedData, TreeScorer = Scorer,
            Bootstrapper = Bootstrapper, ratchIter = 1, searchIter = 5,
            verbosity = 0)
    calls[["booting"]]
  }
  
  # Has an argument named `TreeScorer`
  expect_gt(Run(function(edgeList, dataset, TreeScorer, ...) {
    expect_identical(TreeScorer, Scorer)
    Count(BootstrapTree(edgeList, dataset, TreeScorer = TreeScorer, ...))
  }), 0)
  # Passes on whatever arguments it receives
  expect_gt(Run(function(...) Count(BootstrapTree(...))), 0)
  # Sets its own TreeScorer, so mustn't be sent another in `...`
  expect_equal(Run(function(edgeList, dataset, ...) {
    Count(BootstrapTree(edgeList, dataset, TreeScorer = EdgeListScore, ...))
  }), 0)
  # Accepts no other arguments
  expect_equal(Run(function(edgeList, dataset, EdgeSwapper, maxIter, maxHits,
                            verbosity, stopAtPeak, stopAtPlateau) {
    edgeList[1:2]
  }), 0)
  
  # The default Bootstrapper
  BootOnly <- function(parent, child, dataset, ...) {
    if (!identical(dataset[["weight"]], preparedData[["weight"]])) {
      calls[["reweighted"]] <- TRUE
    }
    EdgeListScore(parent, child, dataset)
  }
  set.seed(1)
  Ratchet(startTree, preparedData, TreeScorer = BootOnly, ratchIter = 3,
          searchIter = 5, verbosity = 0)
  expect_true(calls[["reweighted"]])
})

test_that("BootstrapTree() explains that it needs ParsimonyData", {
  expect_error(Ratchet(startTree, dataset, verbosity = 0,
                       TreeScorer = function(parent, child, dataset, ...) 1),
               "supply your own `Bootstrapper`")
})

test_that("Ratchet(returnAll = TRUE) includes an optimal starting tree (#155)", {
  comb <- TreeTools::PectinateTree(20)
  splits <- t(as.logical(TreeTools::as.Splits(comb, TreeTools::TipLabels(comb))))
  splits[] <- as.integer(splits)
  rownames(splits) <- TreeTools::TipLabels(comb)
  combData <- PrepareData(TreeTools::MatrixToPhyDat(splits))
  for (seed in 1:5) {
    # Too short to recover the only optimal tree
    set.seed(seed)
    result <- Ratchet(comb, combData, returnAll = TRUE, ratchIter = 2,
                      searchIter = 2, verbosity = 0)
    expect_length(result, 1)
    expect_equal(attr(result[[1]], "score"), 17)
    expect_equal_tree(TreeTools::RootTree(result[[1]], 1),
                      TreeTools::RootTree(comb, 1))
  }
  # Even if `suboptimal` leaves no margin
  expect_length(Ratchet(comb, combData, returnAll = TRUE, ratchIter = 1,
                        searchIter = 2, suboptimal = 0, verbosity = 0), 1)
})

test_that("Ratchet(returnAll = TRUE) reports each unrooted tree once (#155)", {
  small <- TreeTools::StringToPhyDat(
    "11000000 11100000 11110000 00001100 00000011 10101010",
    paste0("t", 1:8), byTaxon = FALSE)
  smallData <- PrepareData(small)
  SplitKey <- function(tree) {
    splits <- as.logical(TreeTools::as.Splits(TreeTools::UnrootTree(tree),
                                              names(small)))
    paste(sort(apply(splits, 1, function(x) {
      paste(+(x == x[[1]]), collapse = "")
    })), collapse = "|")
  }
  set.seed(1)
  start <- TreeTools::RandomTree(small, root = TRUE)
  Search <- function(...) {
    Ratchet(start, smallData, returnAll = TRUE, ratchIter = 20, ratchHits = 20,
            searchIter = 200, verbosity = 0, ...)
  }
  found <- Search()
  expect_gt(length(found), 1)
  expect_false(any(duplicated(vapply(found, SplitKey, ""))))
  for (tree in found) {
    expect_equal(attr(tree, "score"), TreeLength(tree, small))
  }
  
  # A custom scorer may depend on the root, so rootings remain distinct
  rootings <- Search(TreeScorer = function(...) EdgeListScore(...))
  expect_true(any(duplicated(vapply(rootings, SplitKey, ""))))
  expect_false(any(duplicated(lapply(rootings, `[[`, "edge"))))
})

test_that("MultiRatchet() reports each unrooted tree once", {
  set.seed(1)
  found <- MultiRatchet(startTree, preparedData, nSearch = 6,
                        swappers = list(TBRSwap, SPRSwap))
  # Only one tree is optimal
  expect_length(found, 1)
  expect_equal(attr(found[[1]], "score"), trueScore)
})
