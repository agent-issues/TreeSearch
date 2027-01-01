# Tier 2: skipped on CRAN; see tests/testing-strategy.md
skip_on_cran()

# Regressions for red-team T-393, T-394 and T-401: how a hierarchy block's
# secondary state space is derived, what happens when a secondary has no
# observed state, and what `MaximizeParsimony()` may score its own output with.

library("TreeTools")

# `MatrixToPhyDat()` rather than the `phangorn::phyDat()` helper the rest of the
# xform suite uses: only it puts an ambiguity token such as "{01}" in the
# contrast matrix as the state SET it denotes, which is the whole subject here.
XssDat <- function(mat) MatrixToPhyDat(mat)

XssTree <- function() ape::read.tree(text = "(((t1,t2),(t3,t4)),(t5,t6));")


# ===== T-393: an ambiguity token is a state set, not a state =================
# Deriving a secondary's levels from the observed token STRINGS admitted "{01}"
# as a level of its own, one Hamming step from both "0" and "1" rather than
# matching either -- so a polymorphic cell cost a step no resolution of it
# needs, and every polymorphic cell multiplied the combination count.

test_that("Polymorphic secondary costs no more than its best resolution", {
  mat <- matrix(c(
    "1", "0",
    "1", "1",
    "1", "{01}",
    "1", "0",
    "0", "-",
    "1", "1"
  ), nrow = 6, byrow = TRUE, dimnames = list(paste0("t", 1:6), NULL))
  ds <- XssDat(mat)
  h <- CharacterHierarchy("1" = 2L)
  tree <- XssTree()

  # "{01}" is a subset of {"0", "1"}, so the block's length is the smallest any
  # concrete resolution attains -- never more.
  resolved <- vapply(c("0", "1"), function(state) {
    m <- mat
    m[3, 2] <- state
    TreeLength(tree, XssDat(m), hierarchy = h, inapplicable = "xform")
  }, numeric(1))
  expect_equal(
    TreeLength(tree, ds, hierarchy = h, inapplicable = "xform"),
    min(resolved)
  )

  # The binary secondary has two levels, not three.
  expect_equal(RecodeHierarchy(ds, h)$sankoff_chars[[1]]$n_states, 3)
})


test_that("Polymorphic cells do not inflate the state space", {
  # Four binary secondaries = 2^4 + 1 = 17 states.  Reading a state space off
  # the token strings made each polymorphic cell a third level, giving 82 and a
  # spurious "> 32 states" warning (with the quadratic-per-node cost to match).
  mat <- matrix(c(
    "1", "0",    "0",    "0",    "0",
    "1", "1",    "1",    "1",    "1",
    "1", "{01}", "0",    "1",    "0",
    "1", "0",    "{01}", "0",    "1",
    "1", "1",    "0",    "{01}", "1",
    "1", "0",    "1",    "0",    "{01}",
    "0", "-",    "-",    "-",    "-"
  ), nrow = 7, byrow = TRUE, dimnames = list(paste0("t", 1:7), NULL))
  ds <- XssDat(mat)
  h <- CharacterHierarchy("1" = 2:5)

  expect_silent(recoded <- RecodeHierarchy(ds, h))
  expect_equal(recoded$sankoff_chars[[1]]$n_states, 17)
})


test_that("A secondary beyond the mask's width is reported, not mis-recoded", {
  # One bit per level, so 31 is the most a secondary can carry.
  tokens <- c(0:9, LETTERS)[1:32]
  mat <- cbind(c("0", rep("1", 32)), c("-", tokens))
  rownames(mat) <- paste0("t", seq_len(33))

  expect_error(RecodeHierarchy(XssDat(mat), CharacterHierarchy("1" = 2L)),
               "more than 31 informative states")
})


test_that("Polymorphism narrows a multistate secondary without freeing it", {
  # With three levels available, "{01}" is neither resolved nor unconstrained:
  # t2 must not be allowed to take state "2" to match its sister t1.
  mat <- matrix(c(
    "1", "2",
    "1", "{01}",
    "1", "2",
    "1", "0",
    "0", "-",
    "1", "1"
  ), nrow = 6, byrow = TRUE, dimnames = list(paste0("t", 1:6), NULL))
  ds <- XssDat(mat)
  h <- CharacterHierarchy("1" = 2L)
  tree <- XssTree()

  resolved <- vapply(c("0", "1", "2"), function(state) {
    m <- mat
    m[2, 2] <- state
    TreeLength(tree, XssDat(m), hierarchy = h, inapplicable = "xform")
  }, numeric(1))
  # Precondition: resolving to "2" is strictly cheaper here, so treating the
  # token as wholly unknown would be a measurable under-count.
  expect_lt(resolved[["2"]], min(resolved[c("0", "1")]))

  expect_equal(
    TreeLength(tree, ds, hierarchy = h, inapplicable = "xform"),
    min(resolved[c("0", "1")])
  )

  recoded <- RecodeHierarchy(ds, h)$sankoff_chars[[1]]
  # Three levels plus absent, not four plus absent: the length assertion above
  # holds under the old encoding too, so this is what pins the state space.
  expect_equal(recoded$n_states, 4)
  # A mask of more than one bit, which is what distinguishes the mask encoding
  # from the single level index it replaced.
  expect_equal(recoded$tip_sec_known[2, 1], 3L)
})


test_that("A multi-bit mask drives the search without mis-scoring", {
  # The mask is read in two places -- `unpack_xform()` for the search and
  # `ts_sankoff_test()` for `TreeLength()`.  This drives the first of them over
  # data that produces a mask of more than one bit, which is the only shape that
  # tells the mask encoding apart from the single level index it replaced.
  #
  # It does NOT establish that the two readings agree, and no test here does.
  # `MaximizeParsimony()` derives its reported score by calling `TreeLength()`
  # on the pool (T-385), so comparing the two is true by construction; and on
  # this data every reading of the mask yields the same optimum (3, brute-forced
  # over all 105 six-taxon topologies for `{01}` and for each of `0`, `1`, `2`
  # and `?`), so the search cannot be misled into a measurable difference
  # either.  What keeps the two sites honest is that they are edited together --
  # recorded in `.AGENTS/memory/feature-inapplicable.md`.
  mat <- matrix(c(
    "1", "2",
    "1", "{01}",
    "1", "2",
    "1", "0",
    "0", "-",
    "1", "1"
  ), nrow = 6, byrow = TRUE, dimnames = list(paste0("t", 1:6), NULL))
  ds <- XssDat(mat)
  h <- CharacterHierarchy("1" = 2L)
  expect_equal(RecodeHierarchy(ds, h)$sankoff_chars[[1]]$tip_sec_known[2, 1], 3L)

  res <- MaximizeParsimony(ds, tree = XssTree(), hierarchy = h,
                           inapplicable = "xform", maxReplicates = 3L,
                           verbosity = 0L)
  # The optimum, computed without reference to anything the search reports.
  topologies <- lapply(seq_len(NUnrooted(6)), function(i) {
    RootTree(as.phylo(i - 1L, 6, tipLabels = names(ds)), 1)
  })
  expect_equal(
    attr(res, "score"),
    min(TreeLength(structure(topologies, class = "multiPhylo"), ds,
                   hierarchy = h, inapplicable = "xform")))
})


# ===== T-394: a secondary with no observed state ============================
# Validation asks that a secondary be coded inapplicable where its primary is
# absent, never that any state of it remain observed, so dropping a taxon can
# leave a secondary all-gap/all-missing in a dataset that validated.  A
# zero-width state space then admitted no state at any tip: every tip cost was
# infinite and the block's length `Inf`.

XssDegenerate <- function() {
  # Character 3 is resolved at s5 alone; scoring any tree over {s1..s4} drops
  # s5, leaving char 3 with nothing observed.
  matrix(c(
    "1", "0", "?",
    "1", "1", "?",
    "1", "0", "?",
    "0", "-", "-",
    "1", "1", "0"
  ), nrow = 5, byrow = TRUE, dimnames = list(paste0("s", 1:5), NULL))
}

test_that("Unobserved secondary leaves a finite length after taxon dropping", {
  ds <- XssDat(XssDegenerate())
  h <- CharacterHierarchy("1" = 2:3)
  tree <- ape::read.tree(text = "((s1,s2),(s3,s4));")

  # Precondition: the dataset as supplied validates and recodes normally.
  expect_equal(RecodeHierarchy(ds, h)$sankoff_chars[[1]]$n_states, 3)

  # The finite value, not merely finiteness: HSJ scores this 1.5, and every
  # concrete reading of the unobserved secondary gives the same 2.
  expect_equal(TreeLength(tree, ds, hierarchy = h, inapplicable = "xform"), 2)
})


test_that("Search over a subset with an unobserved secondary completes", {
  ds <- XssDat(XssDegenerate())
  h <- CharacterHierarchy("1" = 2:3)
  tree <- ape::read.tree(text = "((s1,s2),(s3,s4));")

  res <- suppressWarnings(
    MaximizeParsimony(ds, tree = tree, hierarchy = h, inapplicable = "xform",
                      maxReplicates = 2L, verbosity = 0L))
  # Not merely finite: this also pins `.XformPoolScore()`'s edge-count test
  # against the SUBSET dataset.  Were it measured against the dataset as
  # supplied, no returned tree would look binary, the pool would empty and the
  # search's own mid-search score would be reported here instead.
  expect_equal(
    attr(res, "score"),
    min(TreeLength(res, TreeSearch:::.Recompress(ds[res[[1]][["tip.label"]]]),
                   hierarchy = h, inapplicable = "xform")))
})


test_that("A pool with no finite length is reported, not branched on", {
  # This once failed with "missing value where TRUE/FALSE needed".
  expect_warning(reported <- TreeSearch:::.ReportXformScore(c(Inf, Inf), 7),
                 "no finite x-transformation length")
  expect_equal(reported, 7)

  # A pool that is only partly infinite still reports the shortest finite
  # length.
  expect_warning(mixed <- TreeSearch:::.ReportXformScore(c(Inf, 3, 5), 7),
                 "no finite x-transformation length")
  expect_equal(mixed, 3)
})


# ===== T-401: the report block must not score a contracted tree =============
# `MaximizeParsimony()` rescores its own output at the canonical rooting.  With
# `collapse = TRUE` that output may be polytomous, and `TreeLength()` scores the
# topology it is given: the length of a polytomy is that of its best resolution,
# which the Sankoff kernel does not compute.  Only the HSJ/XFORM no-op in
# `compute_collapsed_flags_aggressive()` keeps the returned trees binary today.

test_that("Contracted trees are not scored as though binary", {
  # The T-330 fixture, whose equal-weights arm genuinely collapses (10 -> 8
  # edges) while the hierarchy character supports the contracted clade.
  mat <- matrix(c(
    "0", "0",
    "0", "0",
    "1", "0",
    "1", "1",
    "1", "1",
    "1", "-"
  ), nrow = 6, byrow = TRUE, dimnames = list(paste0("t", 1:6), NULL))
  ds <- phangorn::phyDat(mat, type = "USER", levels = c("-", "0", "1"),
                         ambiguity = "?")
  h <- CharacterHierarchy("2" = integer(0))
  binary <- Preorder(RenumberTips(
    ape::read.tree(text = "(((t1,t2),(t3,(t4,t5))),t6);"), names(ds)))

  at <- attributes(ds)
  collapsed <- TreeSearch:::ts_collapse_pool(
    list(binary[["edge"]]), at$contrast,
    matrix(unlist(ds, use.names = FALSE), nrow = length(ds), byrow = TRUE),
    as.integer(TreeSearch:::.NonHierarchyWeights(ds, h)), at$levels,
    list(min_steps = integer(0), concavity = Inf, xpiwe = FALSE,
         xpiwe_r = 0.5, xpiwe_max_f = 5.0, obs_count = integer(0),
         infoAmounts = NULL),
    NULL, NULL, NULL)
  polytomous <- Renumber(structure(
    list(edge = collapsed$trees[[1]],
         Nnode = max(collapsed$trees[[1]]) - length(ds),
         tip.label = names(ds)),
    class = "phylo"))
  expect_lt(dim(polytomous[["edge"]])[[1]], dim(binary[["edge"]])[[1]])

  reference <- TreeLength(binary, ds, hierarchy = h, inapplicable = "xform")

  # What handing `polytomous` straight to `TreeLength()` returns is deliberately
  # NOT asserted here: until the kernel bounds-checks a non-binary edge matrix
  # (T-400) that call writes past the end of its Fitch word vector, which no
  # `tryCatch()` can contain -- measured as a silently wrong length on x86 and a
  # `double free or corruption` abort on arm64.  That is the behaviour this call
  # site must avoid, so the test must not perform it either.

  # The reporting path scores the binary pool the tree was contracted from,
  # and says so -- that length is not one `TreeLength()` of a returned tree
  # reproduces, which is the discrepancy T-385 was filed for.
  expect_warning(
    substituted <- TreeSearch:::.XformPoolScore(list(polytomous), list(binary),
                                               ds, h, -1),
    "Returned trees contain polytomies")
  expect_equal(substituted, reference)

  # With nothing binary to fall back on, the search's own score is reported
  # rather than a length read off a contracted tree.
  expect_warning(
    fellBack <- TreeSearch:::.XformPoolScore(list(polytomous),
                                             list(polytomous), ds, h, -1),
    "Returned trees contain polytomies")
  expect_equal(fellBack, -1)
})


# ===== Oversized blocks ======================================================

test_that("Blocks with too many combinations are refused before allocation", {
  BinaryBlock <- function(n) {
    mat <- rbind(c("0", rep("-", n)), c("1", rep("0", n)), c("1", rep("1", n)),
                 c("1", rep("0", n)))
    rownames(mat) <- paste0("t", 1:4)
    XssDat(mat)
  }
  Hierarchy <- function(n) CharacterHierarchy("1" = 1L + seq_len(n))

  expect_warning(atLimit <- RecodeHierarchy(BinaryBlock(10), Hierarchy(10)),
                 "1025 states")
  expect_equal(atLimit$sankoff_chars[[1]]$n_states, 1025)

  expect_error(RecodeHierarchy(BinaryBlock(11), Hierarchy(11)),
               "character 1 is too large.*11 secondary.*2,048")
  # The matrix for this block could not be allocated
  expect_error(
    TreeLength(BalancedTree(4), BinaryBlock(40), hierarchy = Hierarchy(40),
               inapplicable = "xform"),
    "too large for the x-transformation"
  )
  expect_error(
    MaximizeParsimony(BinaryBlock(40), hierarchy = Hierarchy(40),
                      inapplicable = "xform", verbosity = 0L),
    "too large for the x-transformation"
  )
  expect_true(is.finite(
    TreeLength(BalancedTree(4), BinaryBlock(40), hierarchy = Hierarchy(40),
               inapplicable = "hsj")
  ))
})


test_that("Cost matrix matches its definition with mixed state counts", {
  mat <- rbind(c("0", "-", "-", "-"), c("1", "0", "0", "?"),
               c("1", "1", "1", "?"), c("1", "2", "0", "-"))
  rownames(mat) <- paste0("t", 1:4)
  block <- RecodeHierarchy(XssDat(mat),
                           CharacterHierarchy("1" = 2:4))$sankoff_chars[[1]]
  combos <- block$combo_grid
  n <- block$n_states
  expect_equal(n, 3 * 2 * 1 + 1)
  expected <- outer(seq_len(n), seq_len(n), Vectorize(function(from, to) {
    if (from == to) 0 else if (from == 1) 4 else if (to == 1) 1 else {
      sum(combos[from - 1, ] != combos[to - 1, ])
    }
  }))
  expect_identical(block$cost_matrix, expected)
})


# ===== Published matrix ======================================================

test_that("Conrad2008, with an unobserved secondary, has finite length", {
  data("inapplicable.phyData", package = "TreeSearch", envir = environment())
  dataset <- inapplicable.phyData[["Conrad2008"]]
  # Character 238 is only ever coded "-" or "?"
  hierarchy <- CharacterHierarchy("226" = 238)
  tree <- AdditionTree(dataset)

  score <- TreeLength(tree, dataset, hierarchy = hierarchy,
                      inapplicable = "xform")
  expect_true(is.finite(score))

  result <- MaximizeParsimony(dataset, hierarchy = hierarchy,
                              inapplicable = "xform", maxReplicates = 1L,
                              maxSeconds = 5, verbosity = 0L)
  expect_equal(attr(result, "score"),
               TreeLength(result[[1]], dataset, hierarchy = hierarchy,
                          inapplicable = "xform"))
})


# ===== Trees lacking taxa ====================================================

test_that("Length does not depend on tip label order when taxa are dropped", {
  mat <- cbind(c(0, 0, 0, 0, 1, 1, 0, 1),
               c("-", "-", "-", "-", 1, 1, "-", 0),
               c("-", "-", "-", "-", 0, 1, "-", 0))
  rownames(mat) <- paste0("t", 1:8)
  dataset <- XssDat(mat)
  Score <- function(tree, data = dataset) {
    TreeLength(tree, data, hierarchy = CharacterHierarchy("1" = 2:3),
               inapplicable = "xform")
  }

  # No tree contains t8
  tree <- ape::read.tree(text = "((((((t1,t4),t7),t3),t6),t2),t5);")
  relabelled <- lapply(
    list(1:7, c(3, 7, 1, 5, 2, 4, 6), 7:1),
    function(i) RenumberTips(tree, paste0("t", i))
  )
  # The score when rooted on t1, as if t8 had never been in the dataset
  expected <- Score(tree, XssDat(mat[1:7, ]))

  expect_equal(vapply(relabelled, Score, numeric(1)), rep(expected, 3))
  # In a list, the first tree must not determine the root
  expect_equal(Score(relabelled), rep(expected, 3))
  expect_equal(Score(rev(relabelled)), rep(expected, 3))
  expect_equal(Score(structure(relabelled[2:3], class = "multiPhylo")),
               rep(expected, 2))
  # Nor may the rooting of the tree
  expect_equal(Score(RootTree(relabelled[[2]], "t5")), expected)
})


test_that("Trees can leave out every taxon coded inapplicable", {
  # Characters 2-3 depend on 1; t1 and t2 are the only taxa coded "-".
  # The `present` taxa carry no "0", so no state denotes absence.
  mat <- cbind(c(0, 0, 1, 1, 1, 1),
               c("-", "-", 1, 2, 1, 2),
               c("-", "-", 1, 1, 2, 2),
               c(1, 1, 1, 2, 1, 2))
  present <- paste0("t", 3:6)
  rownames(mat) <- paste0("t", 1:6)
  dataset <- XssDat(mat)
  hierarchy <- CharacterHierarchy("1" = 2:3)
  Score <- function(tree, inapplicable) {
    TreeLength(tree, dataset, hierarchy = hierarchy, inapplicable = inapplicable)
  }
  tree <- ape::read.tree(text = "((t3,t5),(t4,t6));")

  # The controlling character is constant, so characters 2 and 3 behave as
  # ordinary characters, taking one step and two.  Each counts in full under
  # "xform", and as half a step under "hsj".
  expect_equal(Score(tree, "xform"), 3 + 1)
  expect_equal(Score(list(tree, tree), "xform"), rep(3 + 1, 2))
  expect_equal(Score(tree, "hsj"), 3 / 2 + 1)
  expect_equal(Score(list(tree, tree), "hsj"), rep(3 / 2 + 1, 2))

  expect_no_error(ValidateHierarchy(hierarchy, dataset[present]))
  for (inapplicable in c("xform", "hsj")) {
    # A dataset that never held the other taxa
    result <- MaximizeParsimony(XssDat(mat[present, ]), hierarchy = hierarchy,
                                inapplicable = inapplicable,
                                maxReplicates = 2L, verbosity = 0L)
    expect_equal(attr(result, "score"), Score(result[[1]], inapplicable))
    expect_equal(attr(result, "score"), min(Score(as.phylo(0:2, 4, present),
                                                  inapplicable)))
  }
})


# ===== Large blocks and the time limit =======================================

test_that("Timed-out searches of the largest blocks report a correct score", {
  set.seed(4108)
  nTip <- 100
  nSec <- 10
  primary <- rep(c("0", "1", "1", "1"), length.out = nTip)
  secondaries <- vapply(seq_len(nSec), function(i) {
    ifelse(primary == "1", sample(c("0", "1"), nTip, replace = TRUE), "-")
  }, character(nTip))
  other <- matrix(sample(c("0", "1"), nTip * 6, replace = TRUE), nTip)
  mat <- cbind(primary, secondaries, other)
  rownames(mat) <- paste0("t", seq_len(nTip))
  dataset <- XssDat(mat)
  hierarchy <- CharacterHierarchy(`1` = 1 + seq_len(nSec))

  result <- suppressWarnings(
    MaximizeParsimony(dataset, hierarchy = hierarchy, inapplicable = "xform",
                      maxSeconds = 1, nThreads = 1, verbosity = 0)
  )
  expect_true(attr(result, "timed_out"))
  expect_equal(
    attr(result, "score"),
    min(suppressWarnings(TreeLength(result, dataset, hierarchy = hierarchy,
                                    inapplicable = "xform")))
  )
})
