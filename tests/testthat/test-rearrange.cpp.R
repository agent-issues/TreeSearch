library("TreeTools")

# Identify topologies by split membership, which is injective over unrooted tree
# space and blind to where a tree happens to be rooted.
# Trees may be `phylo` objects or two-column edge matrices with leaves 1..nTip.
TopologyKey <- function (trees) {
  vapply(trees, function (tree) {
    edge <- if (is.matrix(tree)) tree else tree[["edge"]]
    vertices <- unique(as.integer(edge))
    leaves <- if (is.matrix(tree)) {
      seq_len(sum(tabulate(edge) == 1))
    } else {
      order(tree[["tip.label"]])
    }
    splits <- vapply(seq_len(nrow(edge)), function (i) {
      # Flood-fill from one end of edge i, without crossing it
      from <- edge[-i, 1]
      to <- edge[-i, 2]
      side <- edge[i, 1]
      repeat {
        grown <- unique(c(side, to[from %in% side], from[to %in% side]))
        if (length(grown) == length(side)) break
        side <- grown
      }
      inSplit <- leaves %in% side
      # Complement so that the first tip is always outside the split
      if (inSplit[[1]]) inSplit <- !inSplit
      if (sum(inSplit) > 1) paste0(which(inSplit), collapse = ",") else ""
    }, character(1))
    paste0(sort(unique(splits[splits != ""])), collapse = "|")
  }, character(1))
}

# List the SPR neighbourhood directly from its definition, sharing no code with
# the package: treat the tree as an undirected graph; cut each edge; then attach
# each side in turn to each edge of the other.
SPRNeighbours <- function (tree) {
  edge <- UnrootTree(tree)[["edge"]]
  nTip <- length(tree[["tip.label"]])
  neighbours <- list()
  for (i in seq_len(nrow(edge))) {
    for (pruned in 1:2) {
      kept <- edge[i, 3 - pruned]
      if (kept <= nTip) next # Nothing remains on which to graft
      # Suppress the vertex to which the pruned side was attached
      rest <- edge[-i, ]
      atKept <- rowSums(rest == kept) > 0
      joined <- setdiff(rest[atKept, ], kept)
      rest <- rbind(rest[!atKept, ], joined, deparse.level = 0)
      # Edges on the side that has been kept
      side <- joined
      repeat {
        touching <- rest[, 1] %in% side | rest[, 2] %in% side
        grown <- unique(c(side, rest[touching, ]))
        if (length(grown) == length(side)) break
        side <- grown
      }
      for (graft in which(touching)) {
        neighbours[[length(neighbours) + 1]] <- rbind(
          rest[-graft, ],
          c(rest[graft, 1], kept),
          c(rest[graft, 2], kept),
          c(edge[i, pruned], kept)
        )
      }
    }
  }
  setdiff(TopologyKey(neighbours), TopologyKey(list(tree)))
}

test_that("TBR errors", {
  tr <- Preorder(root(TreeTools::BalancedTree(7), 't1', resolve.root = TRUE))
  expect_warning(r1 <- TreeSearch:::all_tbr(tr$edge, -1));   expect_equal(0, length(r1))
  expect_warning(r2 <- TreeSearch:::all_tbr(tr$edge, 1));    expect_equal(0, length(r2))
  expect_warning(r3 <- TreeSearch:::all_tbr(tr$edge, 111));  expect_equal(0, length(r3))
})

test_that("SPR errors", {
  tr <- Preorder(root(TreeTools::BalancedTree(7), 't1', resolve.root = TRUE))
  expect_warning(r1 <- TreeSearch:::all_spr(tr$edge, -1));   expect_equal(0, length(r1))
  expect_warning(r2 <- TreeSearch:::all_spr(tr$edge, 1));    expect_equal(0, length(r2))
  expect_warning(r3 <- TreeSearch:::all_spr(tr$edge, 111));  expect_equal(0, length(r3))
})

test_that("TBR working", {
  tr <- Preorder(root(TreeTools::BalancedTree(7), 't1', resolve.root = TRUE))

  # Move single tip
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 12)))
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 11)))
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 10)))
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 7)))
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 6)))
  expect_equal(8, length(x <- TreeSearch:::all_tbr(tr$edge, 3)))

  # Move tip 1, by bisecting the root edge.  Edges 1 and 2 are the two halves
  # of tip 1's pendant edge, so this is a bisection like any other: the
  # fragment has n - 1 = 6 leaves and hence 2 * 6 - 3 = 9 places to re-root,
  # one of which recreates `tr`.
  expect_equal(2 * (7 - 1) - 3 - 1, length(TreeSearch:::all_tbr(tr$edge, 2)))
  # The severed tip 1 admits no re-rooting, so TBR and SPR coincide here.
  expect_identical(TreeSearch:::all_tbr(tr$edge, 2),
                   TreeSearch:::.all_spr(tr$edge, 2))

  # Move cherry
  expect_equal(6, length(x <- TreeSearch:::all_tbr(tr$edge, 9)))
  expect_equal(6, length(x <- TreeSearch:::all_tbr(tr$edge, 5)))
  expect_equal(6, length(TBRMoves(tr, 5)))

  # Move more
  expect_equal(6, length(unique(x <- TreeSearch:::all_tbr(tr$edge, 4))))
  expect_equal(3 * 4 + 2, length(unique(x <- TreeSearch:::all_tbr(tr$edge, 8))))

  # All moves: seven single-leaf bisections (six pendant edges plus the root
  # edge) at eight apiece, then the two cherries, the third-from-root edge,
  # and the deepest internal edge.
  expect_equal(7*8 + 12+ 6 + 14, length(x <- TreeSearch:::all_tbr(tr$edge, integer(0))))
  # 64 = size of the complete TBR neighbourhood of this tree, from the
  # independent oracle in dev/tbr-root-edge/, which agrees with an exhaustive
  # TBRSwap() sweep and with every unrooted seven-leaf topology.
  expect_equal(64, length(unique(x <- TreeSearch:::all_tbr(tr$edge, integer(0)))))
  expect_equal(64, length(TBRMoves(tr)))

  # TBR contains SPR by definition; omitting a break edge from either
  # enumerator breaks this (agent-issues/TreeSearch#147).
  expect_true(all(TopologyKey(SPRMoves(tr)) %in% TopologyKey(TBRMoves(tr))))

  tr <- Preorder(root(TreeTools::BalancedTree(14), 't1', resolve.root = TRUE))
  desc <- TreeTools::CladeSizes(tr)

  external <- c(3, 6, 7, 11, 12, 13, 17, 18, 20, 21, 24:26)
  # Move single
  for (leaf in external) {
    expect_equal(22, length(x <- TreeSearch:::all_tbr(tr$edge, leaf)))
  }
  # Moving tip 1 by bisecting the root edge costs the same, for the same
  # reason: 2 * 13 - 3 re-rootings of the 13-leaf fragment, less the identity.
  expect_equal(2 * (14 - 1) - 3 - 1, length(TreeSearch:::all_tbr(tr$edge, 2)))
  expect_identical(TreeSearch:::all_tbr(tr$edge, 2),
                   TreeSearch:::.all_spr(tr$edge, 2))

  Test <- function (edge) {
    nDesc <- desc[tr$edge[edge, 2]]
    expected <- (2 * nDesc - 3) * (22 - (2 * nDesc - 3)) - 1
    expect_equal(expected, length(TreeSearch:::all_tbr(tr$edge, edge)))
  }
  for (internal in which(!1:26 %in% external)[-(1:2)]) {
    Test(internal)
  }
})

test_that("SPR fails gracefully", {
  # `.all_spr` guards the conditions that ASAN dislikes seeing Rcpp::stop() on.
  expect_error(TreeSearch:::.all_spr(as.phylo(1, 3)$edge, integer(0)),
               "< 5 edges")
  expect_error(TreeSearch:::.all_spr(Postorder(as.phylo(1, 6))$edge, integer(0)),
               "must connect root to leaf")
  expect_error(TreeSearch:::.all_spr(SortTree(as.phylo(1, 6))$edge, integer(0)),
               "must connect root to leaf")
})

test_that("SPR works", {
  t2 <- as.phylo(518, 7) # (t1, ((t2, t3), ((t4, t5), (t6, t7))))
  expect_equal(8, length(TreeSearch:::all_spr(t2$edge, 2)))
  
  tr <- Preorder(root(TreeTools::BalancedTree(7), 't1', resolve.root = TRUE))

  # Move single tip
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 12)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 11)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 10)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 7)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 6)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 3)))
  expect_equal(8, length(TreeSearch:::all_spr(tr$edge, 2)))
  
  # Move cherry
  expect_equal(6, length(TreeSearch:::all_spr(tr$edge, 9)))
  expect_equal(6, length(TreeSearch:::all_spr(tr$edge, 5)))
  expect_equal(12, length(TreeSearch:::all_spr(tr$edge, c(9, 5))))
  
  # Bisecting an internal edge gives parts with m and n - m leaves.  Each can be
  # pruned from its place and moved to the other 2m - 4 (or 2(n - m) - 4) edges
  # of the other part, giving 2n - 8 = 6 moves in all.
  expect_equal(6, length(unique(TreeSearch:::all_spr(tr$edge, 4))))
  expect_equal(6, length(unique(TreeSearch:::all_spr(tr$edge, 8))))
  
  # All moves: n = 7 external edges, and n - 3 internal
  expect_equal(7 * 8 + 4 * 6,
               length(TreeSearch:::all_spr(tr$edge, integer(0))))
  uniqueMoves <- length(unique(TreeSearch:::all_spr(tr$edge, integer(0))))
  # Neighbourhood size is 2(n - 3)(2n - 7): Allen & Steel 2001
  expect_equal(2 * (7 - 3) * (2 * 7 - 7), uniqueMoves)
  expect_equal(uniqueMoves, length(SPRMoves(tr)))
  
  tr <- Preorder(root(TreeTools::BalancedTree(14), 't1', resolve.root = TRUE))
  tr$edge
  desc <- TreeTools::CladeSizes(tr)
  
  external <- c(3, 6, 7, 11, 12, 13, 17, 18, 20, 21, 24:26)
  # Move single
  for (leaf in external) {
    expect_equal(22, length(x <- TreeSearch:::all_spr(tr$edge, leaf)))
  }
  
  # Internal edges: see above
  for (internal in which(!1:26 %in% external)[-(1:2)]) {
    expect_equal(2 * 14 - 8, length(TreeSearch:::all_spr(tr$edge, internal)))
  }
  expect_equal(2 * (14 - 3) * (2 * 14 - 7), length(SPRMoves(tr)))
  
  expect_equal(SPRMoves(tr)[[428]]$edge, SPRMoves(tr$edge)[[428]])
  
  tr <- BalancedTree(7)
  expect_equal(SPRMoves(tr)[[54]]$edge, SPRMoves(tr$edge)[[54]])
})

test_that("SPRMoves() lists the complete SPR neighbourhood", {
  Test <- function (tree) {
    nTip <- NTip(tree)
    expected <- SPRNeighbours(tree)
    # Check the reference against the formula of Allen & Steel (2001)
    expect_length(expected, 2 * (nTip - 3) * (2 * nTip - 7))
    # expect_setequal() ignores duplicates, so check length too
    moves <- SPRMoves(tree)
    expect_length(moves, length(expected))
    expect_setequal(TopologyKey(moves), expected)
    
    # Edge matrices give the same trees
    expect_identical(SPRMoves(tree[["edge"]]),
                     lapply(unclass(moves), `[[`, "edge"),
                     ignore_attr = TRUE)
  }
  
  for (nTip in 4:8) {
    Test(BalancedTree(nTip))
    Test(PectinateTree(nTip))
  }
  # Where the first leaf falls; how the tree is rooted
  Test(as.phylo(9876, 8))
  Test(RootTree(PectinateTree(8), "t4"))
  Test(RootTree(BalancedTree(8), c("t5", "t6", "t7")))
  Test(UnrootTree(BalancedTree(8)))
  
  # No rearrangement is possible with three leaves
  expect_error(SPRMoves(BalancedTree(3)), "< 5 edges")
})

test_that("SPRMoves(edgeToBreak) moves the parts on both sides of an edge", {
  # (t1, (t2, (t3, (t4, (t5, t6))))): edge 6 separates t1-t3 from t4-t6
  tr <- Preorder(RootTree(PectinateTree(6), 1))
  expect_equal(CladeSizes(tr)[[tr[["edge"]][6, 2]]], 3)
  moves <- SPRMoves(tr, 6)
  expected <- ape::read.tree(text = c(
    # Prune t4-t6
    "((t1, (t4, (t5, t6))), (t2, t3));", "((t1, t3), (t2, (t4, (t5, t6))));",
    # Prune t1-t3
    "(((t1, t2), t3), (t5, (t4, t6)));", "(((t1, t2), t3), (t6, (t4, t5)));"
  ))
  expect_setequal(TopologyKey(moves), TopologyKey(expected))
  expect_length(moves, 4)
})

if (FALSE) test_that("SPR works", {
  testTree <- Preorder(root(TreeTools::BalancedTree(7), 't1', resolve.root = TRUE))
  plot(testTree); nodelabels(); edgelabels()
  edge <- testTree$edge
  
  t2 <- testTree
  #t2$edge = root_on_node(edge, 11)
  plot(t2)
  
  1L + tbr_moves(edge)
  
  Test <- function (m, p1, r1) {
    test.tr <- testTree
    test.tr$edge <- spr(edge, m)
    plot(test.tr)
    
    oldWay <- SortTree(root(SPR(testTree, p1, r1), 't1', resolve.root = TRUE))
    expect_equal(oldWay, SortTree(test.tr))
  }
  Test(0, 1, 5)
  Test(1, 1, 6)
  Test(2, 1, 7)
  Test(3, 1, 8)
  Test(4, 1, 9)
  Test(5, 1, 10)
  Test(6, 1, 11)
  Test(7, 1, 12)
  
  Test(8 , 3, 5)
  Test(9 , 3, 6)
  Test(10, 3, 7)
  Test(11, 3, 8)
  Test(12, 3, 9)
  Test(13, 3, 10)
  Test(14, 3, 11)
  Test(15, 3, 12)
  

})

test_that("cSPR() can reach the complete SPR neighbourhood", {
  Test <- function (tree) {
    tree <- Preorder(RootTree(tree, 1))
    nTip <- NTip(tree)
    # Every bisection of each external and internal edge; see "SPR works"
    nMoves <- nTip * (2 * nTip - 6) + (nTip - 3) * (2 * nTip - 8)
    expect_equal(nrow(TreeSearch:::spr_moves(tree[["edge"]])), nMoves)
    reached <- TopologyKey(lapply(seq_len(nMoves) - 1, function (move) {
      cSPR(tree, move)
    }))
    # No move leaves the tree unchanged
    expect_setequal(reached, SPRNeighbours(tree))
    # Indices wrap
    expect_equal(cSPR(tree, nMoves + 2), cSPR(tree, 2))
  }
  for (nTip in 4:8) {
    Test(BalancedTree(nTip))
    Test(PectinateTree(nTip))
  }
  Test(as.phylo(9876, 8))
})

test_that("SPR() can reach the complete SPR neighbourhood", {
  Test <- function (tree) {
    tree <- Preorder(tree)
    edges <- seq_len(nrow(tree[["edge"]]))
    moves <- expand.grid(edgeToBreak = edges, mergeEdge = edges)
    # Some pairs warn that they will not change the topology
    trees <- suppressWarnings(Map(SPR, list(tree), moves[["edgeToBreak"]],
                                  moves[["mergeEdge"]]))
    neighbours <- SPRNeighbours(tree)
    expect_setequal(setdiff(TopologyKey(trees), TopologyKey(list(tree))),
                    neighbours)
    neighbours
  }
  for (nTip in 4:7) {
    Test(BalancedTree(nTip))
    Test(PectinateTree(nTip))
  }
  # Root edges that lead to a leaf, a cherry, and larger clades
  Test(RootTree(BalancedTree(7), "t1"))
  Test(RootTree(BalancedTree(7), c("t1", "t2")))
  tree <- RootTree(PectinateTree(7), c("t1", "t2", "t3"))
  neighbours <- Test(tree)
  
  # Edges chosen at random.  Each neighbour has a probability of around 1% or
  # more, so 2500 draws will miss one with a probability below 1e-8.
  withr::local_seed(1)
  drawn <- unique(lapply(seq_len(2500), function (i) SPR(tree)))
  expect_setequal(setdiff(TopologyKey(drawn), TopologyKey(list(tree))),
                  neighbours)
})

test_that("SPR move indices do not overflow in large trees", {
  # int_fast16_t has 16 bits on Windows and macOS: a tree with 120 leaves has
  # more than 2^15 - 1 moves.
  nTip <- 120
  tr <- Preorder(RootTree(PectinateTree(nTip), 1))
  moves <- TreeSearch:::spr_moves(tr[["edge"]])
  nEdge <- nrow(tr[["edge"]])
  expect_gt(nrow(moves), 2 ^ 15)
  expect_true(all(moves[, 1:2] >= 0 & moves[, 1:2] < nEdge))
  expect_false(any(duplicated(moves[, 1:2])))
  # Every edge can be pruned except (counting from zero) 1, which represents the
  # same split as 0
  expect_setequal(moves[, 1], setdiff(seq_len(nEdge) - 1, 1))

  for (move in c(0, 32766, 32767, 32768, nrow(moves) - 1)) {
    result <- cSPR(tr, move)
    expect_equal(sort(result[["edge"]][, 2]), sort(tr[["edge"]][, 2]))
    expect_false(all(as.Splits(result) %in% as.Splits(tr)))
  }
})

test_that("Compiled rearrangement functions reject invalid indices", {
  tr <- Preorder(RootTree(BalancedTree(8), 1))
  for (bad in list(-1L, -3L, NA_integer_, integer(0), 1:2)) {
    expect_error(cNNI(tr, bad, 1L), "edgeToBreak.* non-negative integer")
    expect_error(cNNI(tr, 1L, bad), "whichSwitch.* non-negative integer")
    expect_error(cSPR(tr, bad), "whichMove.* non-negative integer")
  }
})

test_that("Compiled rearrangement functions reject unsuitable trees", {
  # Too few leaves for a move: previously a division by zero
  expect_error(cSPR(Preorder(BalancedTree(2)), 1), "< 5 edges")
  expect_error(cSPR(Preorder(RootTree(BalancedTree(3), 1)), 1), "< 5 edges")

  # Not bifurcating
  unrooted <- UnrootTree(BalancedTree(8))
  polytomy <- Preorder(ape::read.tree(text = "(a, ((b, c, d, e), (f, g)));"))
  single <- Preorder(ape::read.tree(text = "(a, ((b, (c)), (d, (e, f))));"))
  star <- StarTree(8)
  for (tree in list(unrooted, polytomy, single, star)) {
    expect_error(cNNI(tree, 0, 0), "must be rooted and bifurcating")
    expect_error(cSPR(tree, 0))
    expect_error(TreeSearch:::all_tbr(tree[["edge"]], integer(0)))
  }
  expect_error(cSPR(polytomy, 0), "bifurcating")
  expect_error(SPRMoves(polytomy), "bifurcating")
  expect_error(TBRMoves(polytomy), "bifurcating")

  # Malformed or misordered edge matrices
  edge <- Preorder(RootTree(BalancedTree(8), 1))[["edge"]]
  expect_error(TreeSearch:::nni(edge[, 1, drop = FALSE], 0, 0), "two columns")
  duplicated <- edge
  duplicated[3, 2] <- 1L
  expect_error(TreeSearch:::nni(duplicated, 0, 0), "not numbered as expected")
  misordered <- edge[c(1, 2, nrow(edge):3), ]
  expect_error(TreeSearch:::spr_moves(misordered), "listed in preorder")
  expect_error(TreeSearch:::all_spr(misordered, integer(0)),
               "listed in preorder")
  renumbered <- edge
  renumbered[edge == 10] <- 11L
  renumbered[edge == 11] <- 10L
  expect_error(TreeSearch:::spr_moves(renumbered), "numbered in preorder")
})
