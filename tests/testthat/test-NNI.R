test_that("Errors fail gracefully", {
  expect_error(nni(TreeTools::BalancedTree(2)$edge, 0, 0))
})

test_that("cNNI()", {
  tr <- Preorder(root(TreeTools::BalancedTree(letters[1:7]), "a", resolve.root = TRUE))
  expect_equal_tree(ape::read.tree(text="(a,(b,((c,d),((e,g),f))));"),
               cNNI(tr, 0, 1)) # Edge "9"
  expect_equal_tree(ape::read.tree(text="(a,(b,((c,d),((f,g),e))));"),
               cNNI(tr, 0, 0)) # Edge "9"
  expect_equal(cNNI(tr, 0, 1), cNNI(tr, 4, 1))
  expect_equal_tree(ape::read.tree(text="(a, (b, (g, ((c, d), (e, f)))));"), # Edge 8
               cNNI(tr, 1, 1))
  expect_equal(cNNI(tr, 1, 1), cNNI(tr, 1, 3))
  expect_equal_tree(ape::read.tree(text="(a, (b, ((e, f), ((c, d), g))));"), # Edge 8
               cNNI(tr, 1, 2))
  expect_equal(cNNI(tr, 1, 2), cNNI(tr, 1, 0))
  expect_equal_tree(ape::read.tree(text="(a, (b, (d, (c, (g, (e, f))))));"), # Edge 5
               cNNI(tr, 2, 1))
  expect_equal_tree(ape::read.tree(text="(a, ((b, (c, d)), ((e, f), g)));"), # Edge 4
               cNNI(tr, 3, 1))
  withr::local_rng_version("3.5.0")
  set.seed(0) # sample.int gives 4, 1
  expect_equal(cNNI(tr, 0, 1), cNNI(tr))
})

# Identify an unrooted topology by its splits
.NNIKey <- function(tree) {
  splits <- as.logical(TreeTools::as.Splits(TreeTools::UnrootTree(tree),
                                            sort(TreeTools::TipLabels(tree))))
  paste(sort(apply(splits, 1, function(x) paste(+(x == x[[1]]), collapse = ""))),
        collapse = "|")
}

# The two groups of leaves either side of the root
.RootSplit <- function(tree) {
  kids <- tree[["edge"]][tree[["edge"]][, 1] == TreeTools::NTip(tree) + 1, 2]
  lapply(kids, function(node) {
    if (node <= TreeTools::NTip(tree)) TreeTools::TipLabels(tree)[[node]] else
      sort(TreeTools::TipLabels(TreeTools::Subtree(TreeTools::Preorder(tree), node)))
  })
}

.NNITestTrees <- list(
  balanced4 = TreeTools::BalancedTree(4), # Both children of root are internal
  comb4 = TreeTools::PectinateTree(4),    # One child of root is a leaf
  balanced7 = TreeTools::BalancedTree(7),
  comb7 = TreeTools::PectinateTree(7),
  deepRoot = TreeTools::RootTree(TreeTools::PectinateTree(8), 5:8)
)

test_that("NNI(edgeToBreak = -1) lists every neighbour once (#143)", {
  for (tree in .NNITestTrees) {
    neighbours <- NNI(tree, edgeToBreak = -1)
    expect_s3_class(neighbours, "multiPhylo")
    keys <- vapply(neighbours, .NNIKey, "")
    expect_length(keys, 2 * (TreeTools::NTip(tree) - 3))
    expect_false(any(duplicated(keys)))
    expect_false(.NNIKey(tree) %in% keys)
  }
  expect_length(NNI(TreeTools::BalancedTree(3), edgeToBreak = -1), 0)
})

test_that("NNISwap() reaches all neighbours, and never the original (#143)", {
  set.seed(1)
  for (tree in .NNITestTrees) {
    found <- vapply(seq_len(150), function(i) .NNIKey(NNI(tree)), "")
    expect_setequal(found, vapply(NNI(tree, -1), .NNIKey, ""))
  }
  
  # No neighbours exist
  threeLeaves <- TreeTools::Preorder(TreeTools::BalancedTree(3))
  expect_equal(NNI(threeLeaves)[["edge"]], threeLeaves[["edge"]])
})

test_that("NNISwap() can move the root", {
  set.seed(1)
  tree <- TreeTools::RootTree(TreeTools::BalancedTree(6), 1)
  onLeaf <- character(200)
  for (i in seq_along(onLeaf)) {
    tree <- NNI(tree)
    split <- .RootSplit(tree)
    onLeaf[[i]] <- paste(split[[which.min(lengths(split))]], collapse = " ")
  }
  expect_true(all(paste0("t", 1:6) %in% onLeaf))
  expect_true(any(grepl(" ", onLeaf)))
})

test_that("RootedNNI(edgeToBreak = -1) lists neighbours (#125)", {
  for (tree in .NNITestTrees) {
    neighbours <- RootedNNI(tree, edgeToBreak = -1)
    expect_s3_class(neighbours, "multiPhylo")
    # Two neighbours per edge that touches neither the root nor a leaf
    edge <- tree[["edge"]]
    root <- TreeTools::NTip(tree) + 1
    expect_length(neighbours, 2 * sum(edge[, 1] != root & edge[, 2] > root))
    keys <- vapply(neighbours, .NNIKey, "")
    expect_false(any(duplicated(keys)))
    expect_true(all(keys %in% vapply(NNI(tree, -1), .NNIKey, "")))
    for (neighbour in neighbours) {
      expect_setequal(.RootSplit(neighbour), .RootSplit(tree))
    }
  }
})

test_that("NNI functions check their input (#144, #156)", {
  tree <- TreeTools::Preorder(TreeTools::BalancedTree(8))
  parent <- tree[["edge"]][, 1]
  child <- tree[["edge"]][, 2]
  for (Swap in list(NNISwap, RootedNNISwap)) {
    expect_error(Swap(parent, child, edgeToBreak = 99), "between 1 and 14")
    expect_error(Swap(parent, child, edgeToBreak = 0), "between 1 and 14")
    expect_error(Swap(parent, child, edgeToBreak = 2:3), "single edge")
    expect_error(Swap(parent, child, edgeToBreak = NA), "single edge")
    expect_error(Swap(parent, child, edgeToBreak = -1), "use `.*NNI\\(\\)`")
  }
  leafEdge <- which(child == 1)
  expect_error(NNI(tree, leafEdge), "must be an internal edge")
  expect_error(RootedNNI(tree, leafEdge), "cannot include a tip")
  expect_error(RootedNNI(tree, 1), "root node")
  # Edges at the root represent an internal edge only if neither ends in a leaf
  expect_false(.NNIKey(NNI(tree, 1)) == .NNIKey(tree))
  expect_false(.NNIKey(NNI(tree, which(parent == 9)[[2]])) == .NNIKey(tree))
  comb <- TreeTools::Preorder(TreeTools::PectinateTree(5))
  # ... in which case, all that can move is the root
  moved <- NNI(comb, which(comb[["edge"]][, 1] == 6 & comb[["edge"]][, 2] > 6))
  expect_equal(.NNIKey(moved), .NNIKey(comb))
  expect_false(setequal(.RootSplit(moved), .RootSplit(comb)))
  
  expect_error(RootedNNI(TreeTools::BalancedTree(4)),
               "No NNI rearrangement possible with this root position")
  
  polytomy <- TreeTools::CollapseNode(tree, 11)
  expect_error(NNI(polytomy), "bifurcating")
  expect_error(NNI(polytomy, -1), "bifurcating")
  expect_error(RootedNNI(polytomy), "bifurcating")
  expect_error(RootedNNI(polytomy, -1), "bifurcating")
})
