test_that("PlotCharacter.phylo()", {
  
  dataset <- TreeTools::StringToPhyDat("1111 1111 0000", tips = 12)
  expect_error(PlotCharacter(TreeTools::BalancedTree(14), dataset),
               "Taxa in tree missing from dataset:\\s*t13, t14$")
  expect_error(PlotCharacter(TreeTools::StarTree(12), dataset),
               "bifurcating")
  
  Character <- function(str, plot = FALSE, edges = FALSE, ...) {
    tree <- ape::read.tree(text = 
     "((((((a, b), c), d), e), f), (g, (h, (i, (j, (k, l))))));")
    if (edges) {
      tree$edge.length <- rep(2, 22)
    }
    dataset <- TreeTools::StringToPhyDat(str, tips = tree)
    PlotCharacter(tree, dataset,
                  edge.width = 3, plot = plot, ...)
  }
  
  expect_equal(
    Character("23--1??--032", updateTips = TRUE),
    structure(
      c(FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE,
        TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE,
        TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
        FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE,
        FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE,
        FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE,
        FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
        FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE,
        FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE,
        FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE,
        TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
        FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
        TRUE, FALSE, FALSE, FALSE, TRUE, TRUE), dim = c(23L, 5L),
      dimnames = list(NULL, c("-", "0", "1", "2", "3"))))
  
  skip_if_not_installed("vdiffr")

  Test <- if (interactive()) {
    function(str, edges = FALSE, ...) {
      invisible(Character(str, plot = TRUE, edges = edges, ...))
    }
  } else {
    function(str, edges = FALSE, ...) {
      vdiffr::expect_doppelganger(
        paste0("PlotChar_",
               gsub("?", "Q",
                    gsub("(", "d",
                         gsub(")", "b",
                              gsub("-", "I", str,
                                   fixed = TRUE), fixed = TRUE), fixed = TRUE), fixed = TRUE)),
        function() Character(str, plot = TRUE, edges = edges, ...))
    }
  }
  
  Test("23--1??--032", edges = TRUE)
  Test("23--1??(-0)-(01)32")
  Test("23??1????032")
  Test("11--????--11", unitEdge = TRUE)
  Test("000011????00")
  Test("????????????")
  Test("-------?????")
  Test("------------")
  Test("1234(45)AACGTTT")
  
  # From TGuillerme testing suite:
  Test("11-------100")
  Test("1100----1100")
  Test("000011110000")
  Test("1---1111---1")
  Test("----1111---1")
  Test("01----010101")
  Test("01---1010101")
  Test("1??--??--100")
  Test("21--3??--032")
  Test("11--1??--111")
  Test("11--1000001-")
  Test("01------0101")
  Test("110--?---100")
  Test("210--100--21")
  Test("????----1???")
  Test("23--1----032")
  Test("1----1----1-")
  Test("-1-1-1--1-1-")
  
  Test("--------0101")
  Test("10101-----01")
  Test("011--?--0011")
  Test("110--??--100")
  Test("21--1----012")
  Test("11----111111")
  Test("210210------")
  Test("----1111----")
  Test("230--??1--32")
  Test("023--??1--32")
  Test("023-???1--32")
  Test("23--1?1--023")
  Test("----1010----")
  Test("------11---1")
  Test("10----11---1")
  Test("320--??3--21")
})

test_that("Edge cases work", {
  tree <- ape::read.tree(text = "(a, (b, ((c, d), (e, f))));")
  dataset <- TreeTools::StringToPhyDat("-01100", tips = tree)
  if (interactive()) {
    PlotCharacter(tree, dataset)
  } else {
    expect_equal(c("-" = FALSE, "0" = TRUE, "1" = FALSE),
                 PlotCharacter(tree, dataset, plot = FALSE)[9, ])
  }
  
  tree <- ape::read.tree(text = "(a, (b, (c, (d, (e, f)))));")
  dataset <- TreeTools::StringToPhyDat("--0101", tips = tree)
  if (interactive()) {
    PlotCharacter(tree, dataset)
  } else {
    expect_equal(cbind("-" = c(1, 1, 0, 0, 0),
                       "0" = c(0, 0, 1, 1, 1),
                       "1" = c(0, 0, 1, 1, 1)),
                 1 * PlotCharacter(tree, dataset, plot = FALSE)[7:11, ])
  }
})

test_that("PlotCharacter() with wide rootings", {
  trees <- c(
    ape::read.tree(text = "((c, (a, d)), (e, (g, (f, b))));"),
    ape::read.tree(text = "((c, (a, d)), (e, (b, (f, g))));")
  )
  rooted <- RootTree(trees, c("a", "b"))
  expect_equal(
    PlotCharacter(rooted,
                  TreeTools::StringToPhyDat("0011111", tips = letters[1:7]),
                  plot = FALSE)[, "1"],
    !1:12 %in% c(2, 7)
  )
})

test_that("Out-of-sequence works", {
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger("PlotChar_out-of-sequence", function() {
    PlotCharacter(ape::read.tree(text = "(a, (b, (c, d)));"),
                  TreeTools::StringToPhyDat("1342",
                                            tips = c("a", "c", "d", "b"))
                  )}
  )
})

test_that("PlotCharacter.multi()", {
  Bal <- TreeTools::BalancedTree
  a..h <- letters[1:8]
  expect_error(PlotCharacter(list(Bal(8), 9), "dataset"), "class `phylo`")
  expect_error(PlotCharacter(list(Bal(8), Bal(9)), "dataset"),
               "same tip labels")
  expect_error(PlotCharacter(list(Bal(8), Bal(a..h)), "dataset"),
               "same tip labels")
  
  trees <- ape::read.tree(text = c("(a, (b, (c, (d, ((g, h), (e, f))))));",
                                   "(a, (b, (c, ((d, e), (f, (g, h))))));"))
  
  dat <-  TreeTools::StringToPhyDat("00011011", tips = a..h)
  expect_equal(PlotCharacter(trees[1], dat, plot = FALSE),
               PlotCharacter(trees[[1]], dat, plot = FALSE))
                             
                             
  state1 <- PlotCharacter(trees[[1]], dat, plot = FALSE)
  state2 <- PlotCharacter(trees[[2]], dat, plot = FALSE)
  stateCons <- PlotCharacter(trees, dat, plot = FALSE)
  expect_equal(stateCons, state1[-c(13, 15), ] | 
                 state2[c(match(TipLabels(trees[[1]]), TipLabels(trees[[2]])),
                          9:12, 15), ])
  
  
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger("PlotChar_consensus", function() {
    PlotCharacter(trees, dat)
  })
  vdiffr::expect_doppelganger("PlotChar_invariant", function() {
    inv <- TreeTools::StringToPhyDat("00000000", tips = a..h)
    PlotCharacter(trees, inv)
  })
  vdiffr::expect_doppelganger("PlotChar_invar_ambig", function() {
    invq <- TreeTools::StringToPhyDat("000?00?{01}", tips = a..h)
    PlotCharacter(trees, invq)
  })
})

test_that("PlotCharacter.multiPhylo() is independent of node numbering", {
  tree <- ape::read.tree(text = "(((a, b), (c, d)), ((e, f), g));")
  renumbered <- tree
  renumbered[["edge"]][] <- c(1:7, 8, 11, 9, 10, 13, 12)[tree[["edge"]]]
  attr(renumbered, "order") <- NULL
  dat <- TreeTools::StringToPhyDat("0011222", tips = letters[1:7])
  
  expected <- PlotCharacter(tree, dat, plot = FALSE)
  # Nodes 10 and 11 are the ancestors of (a, b) and (c, d)
  expect_equal(unname(expected[10:11, ]),
               rbind(c(TRUE, FALSE, FALSE), c(FALSE, TRUE, FALSE)))
  expect_equal(PlotCharacter(c(tree, renumbered), dat, plot = FALSE), expected)
  expect_equal(PlotCharacter(c(renumbered, tree), dat, plot = FALSE), expected)
  expect_equal(PlotCharacter(c(renumbered, renumbered), dat, plot = FALSE),
               expected)
})

test_that("PlotCharacter.multiPhylo() reconstructs on trees as displayed", {
  # Inapplicable tokens make the reconstruction depend on the root position
  tree <- ape::read.tree(text = "(a, (b, (c, (d, (e, (f, (g, h)))))));")
  for (outgroup in list("e", "h", c("g", "h"), c("d", "e"))) {
    Display <- function(tr) RootTree(tr, outgroup)
    for (char in c("0011--11", "1--0-110", "00112233")) {
      dat <- TreeTools::StringToPhyDat(char, tips = letters[1:8])
      expect_equal(
        PlotCharacter(c(tree, tree), dat, plot = FALSE, Display = Display),
        PlotCharacter(Preorder(Display(tree)), dat, plot = FALSE)
      )
    }
  }
})

test_that("PlotCharacter.multiPhylo() handles conflicting displayed roots", {
  # (a, b) is a clade in only one tree, so Display() roots the trees differently
  trees <- c(
    ape::read.tree(text = "((c, (a, d)), (e, (g, (f, b))));"),
    ape::read.tree(text = "((c, (a, d)), (e, (b, (f, g))));")
  )
  dat <- TreeTools::StringToPhyDat("0011111", tips = letters[1:7])
  Display <- function(tr) RootTree(tr, c("a", "b"))
  cons <- Display(TreeTools::Consensus(trees, p = 1))
  recon <- PlotCharacter(trees, dat, plot = FALSE, Display = Display)
  expect_equal(nrow(recon), 7 + cons[["Nnode"]])
  expect_equal(unname(recon[1:7, "1"]), !TipLabels(cons) %in% c("a", "b"))
  
  # Display() may collapse nodes of the consensus
  Collapse <- function(tr) TreeTools::CollapseNode(tr, 10)
  expect_equal(nrow(PlotCharacter(trees, dat, plot = FALSE,
                                  Display = Collapse)),
               7 + TreeTools::Consensus(trees, p = 1)[["Nnode"]] - 1)
  
  expect_error(PlotCharacter(c(trees, TreeTools::StarTree(letters[1:7])), dat),
               "bifurcating")
})

test_that("PlotCharacter() supports named tokenCol", {
  tree <- ape::read.tree(text = "((a, b), ((c, d), (e, f)));")
  dat <- TreeTools::StringToPhyDat("0011--", tips = letters[1:6])
  levels <- attr(dat, "levels")
  cols <- c("0" = "red", "1" = "blue", "-" = "grey")
  
  pdf(NULL)
  on.exit(dev.off())
  NodeCol <- function(tree, tokenCol) {
    labelCol <- NULL
    local_mocked_bindings(nodelabels = function(..., bg) {
      labelCol <<- as.character(bg)
    }, .package = "TreeSearch")
    PlotCharacter(tree, dat, tokenCol = tokenCol)
    labelCol
  }
  expected <- c("red", "red", "blue", "blue", "grey", "grey")
  positional <- unname(cols[levels])
  
  expect_equal(NodeCol(tree, positional)[1:6], expected)
  # Matched by name, whatever the sequence
  expect_equal(NodeCol(tree, cols), NodeCol(tree, positional))
  expect_equal(NodeCol(tree, rev(cols)), NodeCol(tree, positional))
  expect_equal(NodeCol(c(tree, tree), cols), NodeCol(tree, positional))
  # Unnamed tokens take default colour
  expect_equal(NodeCol(tree, cols["0"])[1:6],
               c("red", "red", NodeCol(tree, NULL)[3:6]))
  # Names that are not tokens are ignored
  expect_equal(NodeCol(tree, setNames(positional, c("x", "y", "z"))),
               NodeCol(tree, positional))
})

test_that("PlotCharacter() supports wholly unresolved consensus", {
  trees <- c(
    ape::read.tree(text = "((a, b), (c, (d, (e, f))));"),
    ape::read.tree(text = "((f, c), (a, (e, (b, d))));")
  )
  expect_equal(TreeTools::Consensus(trees, p = 1)[["Nnode"]], 1)
  dat <- TreeTools::StringToPhyDat("0011--", tips = letters[1:6])
  levels <- attr(dat, "levels")
  
  pdf(NULL)
  on.exit(dev.off())
  Expect <- function(Display, Reroot = Display) {
    cons <- Display(TreeTools::Consensus(trees, p = 1))
    expect_equal(cons[["Nnode"]], 1)
    recon <- PlotCharacter(trees, dat, Display = Display)
    expect_equal(dim(recon), c(7, 3))
    # Tips retain their observed states
    expect_equal(levels[apply(recon[1:6, ], 1, which)],
                 c(a = "0", b = "0", c = "1", d = "1", e = "-", f = "-")[
                   TipLabels(cons)], ignore_attr = TRUE)
    # Root combines the states at the root of each tree
    expected <- logical(3)
    names(expected) <- levels
    for (tr in trees) {
      root <- PlotCharacter(Preorder(Reroot(tr)), dat, plot = FALSE)[7, ]
      expected[names(root)] <- expected[names(root)] | root
    }
    expect_equal(recon[7, ], expected)
  }
  
  Expect(identity)
  Expect(function(tr) RootTree(tr, c("a", "b")))
  # If Display() collapses nodes, reconstruct on the trees as supplied
  Expect(function(tr) TreeTools::CollapseNode(
    tr, setdiff(seq_len(tr[["Nnode"]]), 1) + 6), identity)
})

test_that("PlotCharacter() matches names whatever their declared encoding", {
  skip_if_not(l10n_info()$`UTF-8`)
  taxa <- c("caf\u00e9", "Zo\u00eb", "\u00fcber", "plain")
  dataset <- TreeTools::StringToPhyDat("0011", taxa)
  marked <- TreeTools::BalancedTree(taxa)
  unmarked <- marked
  Encoding(unmarked[["tip.label"]]) <- "unknown"
  expect_equal(PlotCharacter(unmarked, dataset, plot = FALSE),
               PlotCharacter(marked, dataset, plot = FALSE))
})
