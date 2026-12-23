test_that("SuccessiveApproximations() roots on `outgroup`", {
  dataset <- TreeTools::StringToPhyDat("110000 111000 111100 011100", 1:6,
                                       byTaxon = FALSE)
  names(dataset) <- paste0("t", 1:6)
  Rooted <- function(outgroup) {
    set.seed(1)
    SuccessiveApproximations(TreeTools::PectinateTree(names(dataset)), dataset,
                             outgroup = outgroup, maxSuccIter = 1,
                             ratchetHits = 1, searchHits = 1, searchIter = 5,
                             ratchetIter = 1)[[1]]
  }
  for (outgroup in list("t3", c("t1", "t2"), c("t1", "t6"))) {
    tree <- Rooted(outgroup)
    expect_true(TreeTools::TreeIsRooted(tree))
    expect_equal(tree, TreeTools::RootTree(tree, outgroup))
    expect_setequal(tree[["tip.label"]], names(dataset))
  }
  # A single-leaf outgroup is a child of the root
  edge <- Rooted("t3")[["edge"]]
  expect_equal(edge[edge[, 2] == 3, 1], 7)
})

test_that(".IsRootedBinary() works", {
  tree <- TreeTools::BalancedTree(9)
  expect_true(.IsRootedBinary(tree))
  expect_false(.IsRootedBinary(TreeTools::UnrootTree(tree)))
  expect_false(.IsRootedBinary(TreeTools::CollapseNode(tree, 12)))
  expect_false(.IsRootedBinary(TreeTools::StarTree(4)))
})
