test_that("Groups present/contradicted produces sense", {
  library("TreeTools", quietly = TRUE) # for as.phylo
  forest <- as.phylo(1:100, 8)
  tree <- as.phylo(0, 8)
  expect_equal(PresCont(tree, forest, plot = FALSE),
               c("", "", (c(13, 8, 14, 100, 100) - c(15, 15, 15, 0, 0)) / 100))
})

test_that("Contradictory splits are tallied whichever way round they occur", {
  tree <- ape::read.tree(text = "((a, b), (c, d, e, f));")
  forest <- c(ape::read.tree(text = "((a, c), (b, d, e, f));"),
              ape::read.tree(text = "((b, d, e, f), (a, c));"))
  expect_equal(unname(MostContradictedFreq(tree, forest)), 2)
  expect_equal(unname(MostContradictedFreq(tree, unclass(forest))), 2)
  expect_equal(PresCont(tree, forest, plot = FALSE), c("", "-1", ""))
})

test_that("MostContradictedFreq() handles forests without contradiction", {
  tree <- ape::read.tree(text = "((a, b), (c, d, e, f));")
  star <- TreeTools::StarTree(letters[1:6])
  expect_equal(unname(MostContradictedFreq(tree, c(tree, tree))), 0)
  expect_equal(unname(MostContradictedFreq(tree, c(star, star))), 0)
  expect_equal(unname(MostContradictedFreq(tree, c(star, tree))), 0)
})

test_that("MostContradictedFreq() matches an independent count", {
  # Splits as logical vectors, oriented such that the first leaf is FALSE
  Members <- function(tr, labels) {
    m <- as.logical(TreeTools::as.Splits(tr, tipLabels = labels))
    unique(lapply(seq_len(nrow(m)), function(i) unname(m[i, ] != m[i, 1])))
  }
  Conflict <- function(a, b) {
    any(a & b) && any(a & !b) && any(!a & b) && any(!a & !b)
  }
  CountWorst <- function(tree, forest) {
    labels <- tree[["tip.label"]]
    pool <- unlist(lapply(forest, Members, labels), recursive = FALSE)
    key <- vapply(pool, function(x) paste(which(x), collapse = " "), "")
    vapply(Members(tree, labels), function(ref) {
      bad <- vapply(pool, Conflict, logical(1), ref)
      if (any(bad)) max(table(key[bad])) else 0L
    }, integer(1))
  }

  # Nine leaves: splits span more than one byte.
  trees <- ape::as.phylo(0:59 * 97, 9)
  tree <- trees[[1]]
  leaves <- tree[["tip.label"]]
  # Same topologies, but with varied rootings and leaf orders
  shuffled <- structure(lapply(seq_along(trees), function(i) {
    TreeTools::RenumberTips(
      TreeTools::RootTree(trees[[i]], leaves[[i %% 9 + 1]]),
      leaves[(seq_along(leaves) + i) %% 9 + 1])
  }), class = "multiPhylo")

  expected <- CountWorst(tree, trees)
  expect_gt(max(expected), 1)
  expect_equal(unname(MostContradictedFreq(tree, trees)), expected)
  expect_equal(unname(MostContradictedFreq(tree, shuffled)), expected)
  
  # Taxa absent from `tree` are ignored
  small <- TreeTools::DropTip(tree, leaves[[9]])
  pruned <- lapply(trees, TreeTools::DropTip, leaves[[9]])
  expect_equal(unname(MostContradictedFreq(small, trees)),
               CountWorst(small, pruned))
})

test_that("Trees and lists of Splits give equivalent results", {
  tree <- ape::read.tree(text = "((a, b), (c, d, e, f));")
  forest <- c(ape::read.tree(text = "((a, c), (b, d, e, f));"),
              ape::read.tree(text = "((b, d, e, f), (a, c));"),
              tree)
  splits <- TreeTools::as.Splits(forest)
  expect_equal(unname(MostContradictedFreq(tree, splits)), 2)
  expect_equal(PresCont(tree, splits, plot = FALSE),
               PresCont(tree, forest, plot = FALSE))
})
