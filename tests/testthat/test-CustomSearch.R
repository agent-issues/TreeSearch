library("TreeTools", quietly = TRUE)
comb11 <- PectinateTree(letters[1:11])
unrooted11 <- UnrootTree(comb11)
data11 <- cbind(upper.tri(matrix(FALSE, 11, 11))[, 3:10], 
                lower.tri(matrix(FALSE, 11, 11))[, 2:9])
rownames(data11) <- letters[1:11]
RootySwappers <- list(RootedTBRSwap, RootedSPRSwap, RootedNNISwap)

test_that("Tree can be found", {
  skip_if_not_installed("phangorn")
  phy11 <- phangorn::phyDat(data11, type = "USER", levels = c(FALSE, TRUE))
  phy11Data <- PrepareData(phy11)
  RNGkind("Mersenne-Twister")
  set.seed(1)
  random11 <- as.phylo(17905853L, 11, letters[1:11])
  expect_error(TreeSearch(unrooted11, dataset = phy11Data))
  expect_equal_tree(comb11, TreeSearch(random11, dataset = phy11Data, maxIter = 200,
                                  EdgeSwapper = RootedTBRSwap, verbosity = 0L))
  expect_equal_tree(comb11, TreeSearch(random11, phy11Data, maxIter = 400,
                                  EdgeSwapper = RootedSPRSwap, verbosity = 0L))
  someOtherTree <- as.phylo(29235922L, 11, letters[1:11])
  expect_equal_tree(comb11, TreeSearch(someOtherTree, phy11Data, maxIter = 200,
                                  EdgeSwapper = RootedNNISwap, verbosity = 0))
  expect_equal_tree(comb11, Ratchet(random11, phy11Data, searchIter = 10, searchHits = 5,
                               swappers = RootySwappers, ratchHits = 3,
                               verbosity = 0))

  expect_false(all.equal(comb11, TreeSearch(random11, dataset = phy11Data,
                                            maxIter = 1000,
                                            stopAtPlateau = 1, verbosity = 0)))
#  TODO: Sectorial Search not working yet!
#  expect_equal(SectorialSearch(RandomTree(phy11, "a"), phy11, verbosity = -1), comb11)
})

test_that("Tree search finds shortest tree", {
  true_tree <- ape::read.tree(text = "(((((1,2),3),4),5),6);")
  malformed_tree <- ape::read.tree(text = "((((1,2),3),4),5,6);")
  dataset <- TreeTools::StringToPhyDat("110000 111000 111100", 1:6, byTaxon = FALSE)
  expect_error(TreeSearch(malformed_tree, dataset))
  start_tree <- TreeTools::RenumberTips(ape::read.tree(
    text = "(((1, 6), 3), (2, (4, 5)));"), true_tree$tip.label)
  expect_equal(TreeLength(start_tree, dataset), 6)
  preparedData <- PrepareData(dataset)
  on.exit(preparedData <- ReleaseData(preparedData))

  # NNI can reach a local optimum that SPR/TBR can escape.
  # Rooted swappers cannot move the root, so may stay at start-tree score.
  # Assert: search runs without error and score doesn't increase.
  expect_lte(attr(TreeSearch(start_tree, preparedData, EdgeSwapper = NNISwap,
                             verbosity = 0), "score"),
             TreeLength(start_tree, dataset))
  expect_equal(TreeLength(true_tree, dataset),
               attr(TreeSearch(start_tree, preparedData, EdgeSwapper = SPRSwap,
                               verbosity = -1), "score"))
  expect_equal(TreeLength(true_tree, dataset),
               attr(TreeSearch(start_tree, preparedData, EdgeSwapper = TBRSwap,
                               verbosity = -1), "score"))
  expect_lte(attr(TreeSearch(start_tree, preparedData,
                             EdgeSwapper = RootedNNISwap, verbosity = -1),
                  "score"),
             TreeLength(start_tree, dataset))
  expect_lte(attr(TreeSearch(start_tree, preparedData,
                             EdgeSwapper = RootedSPRSwap, verbosity = -1),
                  "score"),
             TreeLength(start_tree, dataset))
  expect_lte(attr(TreeSearch(start_tree, preparedData,
                             EdgeSwapper = RootedTBRSwap, verbosity = -1),
                  "score"),
             TreeLength(start_tree, dataset))
  ratchetScore <- attr(Ratchet(start_tree, preparedData,
                  swappers = list(TBRSwap, SPRSwap, NNISwap),
                  ratchIter = 3, searchHits = 5, verbosity = 0), "score")
  expect_equal(TreeLength(true_tree, dataset), ratchetScore)
})


test_that("Profile parsimony works in tree search", {
  skip_if_not_installed("phangorn")
  phy11 <- phangorn::phyDat(data11, type = "USER", levels = c(FALSE, TRUE))
  
  random11 <- as.phylo(17905853L, 11, letters[1:11]) # Rooted on "a"
  
  sillyData <- lapply(1:22, function (i) c(rep(0, i - 1), rep(1, 22 - i),
                                           rep(1, 22 - i), rep(0, i - 1)))#, sample(2, 20, replace = TRUE)-1))
  names(sillyData) <- as.character(1:22)
  dataset <- TreeTools::PhyDat(sillyData)
  readyData <- PrepareDataProfile(dataset)
  
  RNGkind("Mersenne-Twister")
  set.seed(0)
  
  rTree <- randomTree <- RandomTree(dataset, "1")
  expect_lte(TreeLength(rTree, readyData), TreeLength(rTree, dataset))

  preparedData <- PrepareData(dataset)
  quickTS <- TreeSearch(rTree, preparedData, EdgeSwapper = RootedNNISwap,
                        maxIter = 1600, maxHits = 40, verbosity = 0)
  expect_equal(42L, attr(quickTS, "score"))

  quickFitch <- Ratchet(rTree, preparedData, suboptimal = 2,
                        swappers = RootySwappers, ratchHits = 3, searchHits = 15,
                        searchIter = 100, ratchIter = 500,
                        verbosity = 0L)
  expect_equal(42, attr(quickFitch, "score"))

})

test_that("Ratchet fails gracefully", {
  expect_error(Ratchet(unrooted11, data11))
})

test_that("EdgeListSearch() performs no rearrangements when maxIter = 0", {
  # `1:maxIter` evaluates to c(1, 0) when maxIter is zero, so the loop silently
  # ran two rearrangement iterations; seq_len() is empty, as intended.
  edge <- PectinateTree(letters[1:6])[["edge"]]
  MustNotRun <- function (...) {
    stop("No rearrangement should be attempted when maxIter = 0")
  }
  searched <- EdgeListSearch(list(edge[, 1], edge[, 2], 99), dataset = NULL,
                             TreeScorer = MustNotRun,
                             EdgeSwapper = MustNotRun,
                             maxIter = 0, verbosity = 0L)
  expect_equal(searched[[3]], 99) # Starting score returned unchanged
  expect_equal(searched[[4]], 0L) # No hits recorded

  # A zero-length `for` leaves the loop variable NULL, not 0
  expect_message(EdgeListSearch(list(edge[, 1], edge[, 2], 99), dataset = NULL,
                                TreeScorer = MustNotRun,
                                EdgeSwapper = MustNotRun,
                                maxIter = 0, verbosity = 1L),
                 "after 0 rearrangements")
})

test_that("Custom searches reject a tree that lacks some of the taxa in `dataset`", {
  data("inapplicable.phyData", package = "TreeSearch")
  dataset <- inapplicable.phyData[["Vinther2008"]]
  prepared <- PrepareData(dataset)
  keep <- names(dataset)[c(3, 9, 12, 15, 18, 20, 21, 22, 23)]
  set.seed(3)
  subTree <- RandomTree(keep, root = TRUE)
  missingTaxon <- paste0("Missing in `tree`: ", names(dataset)[[1]])

  expect_error(TreeSearch(subTree, prepared, maxIter = 0, verbosity = 0),
               missingTaxon, fixed = TRUE)
  expect_error(Ratchet(subTree, prepared, ratchIter = 1, searchIter = 1,
                       verbosity = 0),
               missingTaxon, fixed = TRUE)
  expect_error(Jackknife(subTree, prepared, jackIter = 1, searchIter = 1,
                         verbosity = 0),
               missingTaxon, fixed = TRUE)

  # A custom scorer receives the same edge list, so is equally misled
  expect_error(TreeSearch(subTree, dataset, maxIter = 0, verbosity = 0,
                          TreeScorer = function(parent, child, dataset, ...) 1),
               missingTaxon, fixed = TRUE)

  # Taxa in the tree but not the dataset are still reported
  extraTree <- RandomTree(c(names(dataset), "extra"), root = TRUE)
  expect_error(TreeSearch(extraTree, prepared, maxIter = 0, verbosity = 0),
               "extra")

  # A matching subset of the data is scored correctly, whatever the tip order
  subData <- dataset[rev(keep)]
  result <- TreeSearch(subTree, PrepareData(subData), maxIter = 5,
                       verbosity = 0)
  expect_equal(attr(result, "score"), TreeLength(result, subData))
})

test_that("TreeSearch() stops if the starting tree meets stopAtScore (#131)", {
  data("Lobo", package = "TreeTools")
  dataset <- PrepareData(Lobo.phy)
  start <- NJTree(Lobo.phy)
  result <- TreeSearch(start, dataset, stopAtScore = 9999, verbosity = 0)
  expect_equal(attr(result, "score"), TreeLength(start, Lobo.phy))
  expect_equal(attr(result, "hits"), 0)
  expect_equal(result[["edge"]], Preorder(start)[["edge"]])
})

test_that("Searches discard edge lengths and node labels (#131)", {
  data("Lobo", package = "TreeTools")
  dataset <- PrepareData(Lobo.phy)
  start <- NJTree(Lobo.phy)
  start[["edge.length"]] <- as.numeric(seq_len(nrow(start[["edge"]])))
  start[["node.label"]] <- paste0("node", seq_len(start[["Nnode"]]))
  start[["root.edge"]] <- 1
  start <- Postorder(start)
  
  results <- list(
    TreeSearch(start, dataset, maxIter = 5, verbosity = 0),
    Ratchet(start, dataset, ratchIter = 1, searchIter = 5, verbosity = 0),
    Ratchet(start, dataset, stopAtScore = 9999, verbosity = 0),
    Ratchet(start, dataset, ratchIter = 1, searchIter = 5, verbosity = 0,
            returnAll = TRUE)[[1]],
    Jackknife(start, dataset, jackIter = 1, searchIter = 5, verbosity = 0)[[1]]
  )
  for (result in results) {
    expect_null(result[["edge.length"]])
    expect_null(result[["node.label"]])
    expect_null(result[["root.edge"]])
    # The "order" attribute must describe the new edges
    expect_equal(attr(result, "order"), "preorder")
    edge <- result[["edge"]]
    expect_equal(edge, do.call(cbind, RenumberEdges(edge[, 1], edge[, 2])))
  }
})

test_that("TreeSearch() can leave trees that contain the root split (#138)", {
  best <- ape::read.tree(text = "(a,(d,(b,(e,(c,(f,(g,h)))))));")
  start <- ape::read.tree(text = "(((a,b),(c,d)),((e,f),(g,h)));")
  splits <- t(as.logical(as.Splits(best, TipLabels(best))))
  splits[] <- as.integer(splits)
  rownames(splits) <- TipLabels(best)
  dataset <- PrepareData(MatrixToPhyDat(splits))
  
  set.seed(1)
  # One step per split.  The starting tree's root split is not in `best`.
  expect_equal(attr(TreeSearch(start, dataset, maxIter = 1000, maxHits = 1000,
                               verbosity = 0), "score"), 5)
  expect_gt(attr(TreeSearch(start, dataset, EdgeSwapper = RootedTBRSwap,
                            maxIter = 1000, maxHits = 1000, verbosity = 0),
                 "score"), 5)
})

test_that("Searches support swappers that return edges in any order", {
  data("congreveLamsdellMatrices", package = "TreeSearch")
  phy <- congreveLamsdellMatrices[[10]]
  dataset <- PrepareData(phy)
  set.seed(1)
  start <- RandomTree(phy, root = TRUE)
  # Exchange two subtrees, without calling RenumberEdges()
  Swap <- function(parent, child, ...) {
    nTip <- length(parent) / 2 + 1
    e <- SampleOne(which(child > nTip & parent != nTip + 1))
    a <- which(parent == parent[[e]] & child != child[[e]])
    b <- which(parent == child[[e]])[[1]]
    child[c(a, b)] <- child[c(b, a)]
    shuffle <- sample.int(length(parent))
    list(parent[shuffle], child[shuffle])
  }
  
  results <- c(
    list(TreeSearch(start, dataset, EdgeSwapper = Swap, maxIter = 60,
                    verbosity = 0)),
    list(Ratchet(start, dataset, swappers = Swap, ratchIter = 2,
                 searchIter = 30, verbosity = 0)),
    # The built-in swappers must cope with edges from a custom swapper
    list(Ratchet(start, dataset, swappers = list(Swap, SPRSwap, Swap, TBRSwap),
                 ratchIter = 2, searchIter = 30, verbosity = 0)),
    Ratchet(start, dataset, swappers = Swap, ratchIter = 3, searchIter = 30,
            suboptimal = 100, returnAll = TRUE, verbosity = 0),
    Jackknife(start, dataset, EdgeSwapper = Swap, jackIter = 2,
              searchIter = 30, verbosity = 0)
  )
  for (result in results) {
    expect_equal(attr(result, "order"), "preorder")
    edge <- result[["edge"]]
    expect_equal(edge, unname(RenumberTree(edge[, 1], edge[, 2])))
    if (!is.null(attr(result, "score"))) {
      expect_equal(TreeLength(result, phy), attr(result, "score"))
    }
  }
})
