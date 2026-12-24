library("TreeTools")

test_that("SPR handles root rearrangement", {
  # Soft tests.
  expect_true(inherits(SPR(BalancedTree(4), edgeToBreak = 1), "phylo"))
  expect_true(inherits(SPR(BalancedTree(5), edgeToBreak = 1), "phylo"))
  
  expect_equal(sum(sapply(c(
    # hard-coded 1 %in% 2 due to 
    # https://github.com/r-lib/testthat/issues/1661
    SPR(PectinateTree(4), edgeToBreak = 1, mergeEdge = 3),
    SPR(PectinateTree(4), edgeToBreak = 1, mergeEdge = 4),
    SPR(PectinateTree(4), edgeToBreak = 1, mergeEdge = 5),
    SPR(PectinateTree(4), edgeToBreak = 1, mergeEdge = 6)),
    all.equal, SPR(PectinateTree(4), edgeToBreak = 1))), 1)
  # Edge 2 leads from the root to leaves 2-4: only leaf 1 can move
  moved <- SPR(PectinateTree(4), edgeToBreak = 2)
  expect_false(all(as.Splits(moved) %in% as.Splits(PectinateTree(4))))
})

test_that("SPRMoves() and TBRMoves() reject edges that do not form a tree", {
  # ape::unroot(TreeTools::BalancedTree(9)), as returned by ape 5.8-1:
  # node 10 is its own parent, and leaf 8 is missing.
  # Without a check, TreeTools 2.5.0's RootTree() loops forever.
  broken <- structure(list(
    edge = cbind(
      c(10L, 11L, 12L, 13L, 13L, 12L, 11L, 14L, 14L, 10L, 10L, 15L, 15L, 10L,
        16L),
      c(11L, 12L, 13L,  1L,  2L,  3L, 14L,  4L,  5L, 10L, 15L,  6L,  7L, 16L,
        9L)
    ),
    Nnode = 7L,
    tip.label = paste0("t", 1:9)
  ), class = "phylo", order = "preorder")

  expect_error(SPRMoves(broken), "not a valid tree")
  expect_error(TBRMoves(broken), "not a valid tree")
  expect_error(SPRMoves(broken[["edge"]]), "not a valid tree")
  expect_error(TBRMoves(broken[["edge"]]), "not a valid tree")

  valid <- TreeTools::BalancedTree(9)
  valid[["edge"]][4, 2] <- NA
  expect_error(SPRMoves(valid[["edge"]]), "malformed edge matrix")
})
