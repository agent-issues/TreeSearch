# Tier 2: skipped on CRAN; see tests/testing-strategy.md
skip_on_cran()

## A `constraint` must bind the trees the caller is handed, at each of the three
## boundaries where it can be lost: the starting tree, the pool capture, and the
## final collapse (T-402, T-324, T-403).
##
## Each test asserts COMPLIANCE of the returned trees, not the score alone.  A
## constraint-violating tree is drawn from a wider set of topologies than a legal
## one, so it scores better; a score assertion alone would pass on exactly the
## tree that breaks the contract.

library("TreeTools", quietly = TRUE)

taxa <- letters[1:8]

# Does `tr` display a split with all of `one` on one side and all of `zero` on
# the other?  Spelled out from the edge matrix rather than via `Splits`: `%in%`
# on a Splits object dispatches differently under test_check() than under
# load_all(), and this has to answer the same way in both.
ConstraintShown <- function(tr, one, zero) {
  tr <- Postorder(tr)
  edge <- tr[["edge"]]
  label <- tr[["tip.label"]]
  nOne <- integer(max(edge))
  nZero <- integer(max(edge))
  nOne[match(one, label)] <- 1L
  nZero[match(zero, label)] <- 1L
  for (i in seq_len(nrow(edge))) {
    nOne[edge[i, 1]] <- nOne[edge[i, 1]] + nOne[edge[i, 2]]
    nZero[edge[i, 1]] <- nZero[edge[i, 1]] + nZero[edge[i, 2]]
  }
  # Postorder lists every node before its parent, so the first node holding a
  # whole group is that group's MRCA.
  nodes <- c(edge[, 2], edge[nrow(edge), 1])
  mrcaOne <- nodes[nOne[nodes] == length(one)][1]
  mrcaZero <- nodes[nZero[nodes] == length(zero)][1]
  (!is.na(mrcaOne) && nZero[mrcaOne] == 0L) ||
    (!is.na(mrcaZero) && nOne[mrcaZero] == 0L)
}

AllShown <- function(trees, one, zero) {
  sum(vapply(trees, ConstraintShown, logical(1), one, zero))
}

# Two characters supporting (a, e) and two supporting (b, f): the unconstrained
# optimum groups a with e and b with f, which no tree holding {a, b} together
# can do.  Optimum 6 unconstrained, 10 under an {a, b} constraint.
abDataset <- local({
  m <- rbind(
    c(1, 0, 0, 0, 1, 0, 0, 0),
    c(1, 0, 0, 0, 1, 0, 0, 0),
    c(0, 1, 0, 0, 0, 1, 0, 0),
    c(0, 1, 0, 0, 0, 1, 0, 0),
    c(0, 0, 0, 0, 0, 0, 1, 1),
    c(0, 0, 0, 0, 0, 0, 1, 1)
  )
  colnames(m) <- taxa
  MatrixToPhyDat(t(m))
})

# {a, b} against every other taxon: no ambiguous tip, so the constraint the
# user states and the stricter one the search enforces internally coincide.
abConstraint <- MatrixToPhyDat(matrix(
  c(1, 1, 0, 0, 0, 0, 0, 0), ncol = 1, dimnames = list(taxa, NULL)
))

# Scores 6 -- better than any {a, b}-compliant tree -- and violates {a, b}.
abViolatingStart <- ape::read.tree(text = "(((a,e),(b,f)),((c,d),(g,h)));")


test_that("a violating `tree` cannot beat the constrained optimum (T-402)", {
  # Control: the same constraint from a cold start reaches 10 and complies.
  set.seed(1)
  cold <- MaximizeParsimony(abDataset, constraint = abConstraint,
                            maxReplicates = 4L, verbosity = 0L)
  expect_equal(as.numeric(attr(cold, "score")), 10)
  expect_equal(AllShown(cold, c("a", "b"), setdiff(taxa, c("a", "b"))),
               length(cold))

  # maxReplicates = 1: gating the pool capture alone would leave the pool
  # empty here, and MaximizeParsimony() would fall back to returning the
  # supplied start.  The start must be dealt with at the boundary.
  set.seed(1)
  expect_warning(
    one <- MaximizeParsimony(abDataset, tree = abViolatingStart,
                             constraint = abConstraint, maxReplicates = 1L,
                             verbosity = 0L),
    "do not satisfy `constraint`"
  )
  expect_equal(as.numeric(attr(one, "score")), 10)
  expect_equal(AllShown(one, c("a", "b"), setdiff(taxa, c("a", "b"))),
               length(one))

  # Several replicates: an illegal score is better than any legal one, so it
  # evicts every compliant tree the other replicates find.  One bad start must
  # not cost the whole search.
  set.seed(1)
  expect_warning(
    many <- MaximizeParsimony(abDataset, tree = abViolatingStart,
                              constraint = abConstraint, maxReplicates = 8L,
                              verbosity = 0L),
    "do not satisfy `constraint`"
  )
  expect_equal(as.numeric(attr(many, "score")), 10)
  expect_equal(AllShown(many, c("a", "b"), setdiff(taxa, c("a", "b"))),
               length(many))
})


test_that("no tree in the returned pool breaks the constraint (T-324)", {
  # What this asserts is the outcome -- every tree handed back complies -- over
  # the whole pool, not just the best-score trees: `poolSuboptimal` retains the
  # near-misses, which is where an ungated capture shows up.  It does NOT prove
  # the capture gate itself fires; the route that motivated T-324 is Wagner
  # retry-exhaustion, whose reachability is unconfirmed and which cannot be
  # forced from R.  Treat this as a contract test, not a gate test.
  set.seed(2)
  expect_warning(
    result <- MaximizeParsimony(abDataset, tree = abViolatingStart,
                                constraint = abConstraint, maxReplicates = 3L,
                                verbosity = 0L, collapse = FALSE,
                                poolSuboptimal = 4),
    "do not satisfy `constraint`"
  )
  expect_equal(AllShown(result, c("a", "b"), setdiff(taxa, c("a", "b"))),
               length(result))
  expect_gte(as.numeric(attr(result, "score")), 10)

  # The parallel driver has its own copy of the capture, on a per-thread
  # constraint and pool; two threads is the project's per-agent core limit.
  set.seed(2)
  expect_warning(
    parallel <- MaximizeParsimony(abDataset, tree = abViolatingStart,
                                  constraint = abConstraint, maxReplicates = 4L,
                                  nThreads = 2L, verbosity = 0L),
    "do not satisfy `constraint`"
  )
  expect_equal(AllShown(parallel, c("a", "b"), setdiff(taxa, c("a", "b"))),
               length(parallel))
  expect_equal(as.numeric(attr(parallel, "score")), 10)
})


test_that("every flat kernel takes .PrepareConstraint()'s output", {
  # The flat `ts_*` kernels declare their constraint arguments as formals, so a
  # field .PrepareConstraint() adds for the list-config entry points is an
  # unused-argument error at any site that splats the whole list into one.
  # Assert the filter covers every formal each kernel actually declares, and
  # exercise the entry points that splat -- `Resample(nReplicates > 1)` had no
  # constrained coverage at all, so an unfiltered splat there stayed green.
  kernels <- list(TreeSearch:::ts_wagner_tree,
                  TreeSearch:::ts_random_wagner_tree,
                  TreeSearch:::ts_resample_search,
                  TreeSearch:::ts_parallel_resample,
                  TreeSearch:::ts_successive_approx)
  consArgs <- TreeSearch:::.PrepareConstraint(abConstraint, abDataset)
  filtered <- names(TreeSearch:::.KernelConstraintArgs(consArgs))
  for (k in kernels) {
    kernelFormals <- names(formals(k))
    # Nothing the kernel does not declare -- an unused-argument error...
    expect_equal(setdiff(filtered, kernelFormals), character(0))
    # ...and nothing it declares left behind, which would silently fall back to
    # the kernel's own default instead of the constraint the caller gave.
    expect_equal(setdiff(intersect(names(consArgs), kernelFormals), filtered),
                 character(0))
  }

  set.seed(4)
  expect_s3_class(
    Resample(abDataset, constraint = abConstraint, nReplicates = 2L,
             maxReplicates = 2L),
    "multiPhylo"
  )
  set.seed(4)
  expect_s3_class(AdditionTree(abDataset, constraint = abConstraint), "phylo")
})


test_that("a three-state constraint says what it does and does not enforce", {
  # Constraints are enforced as bipartitions throughout -- locked-node filter,
  # capture gate, and impose_constraint(), which can repair to nothing else.  A
  # third state's taxa are therefore unconstrained, and a character can sit
  # above its minimum length with the enforced split intact.  What must not
  # happen is that silently: judging captures by the stricter full-Fitch reading
  # instead would discard every replicate of a search that cannot do better,
  # turning a partial answer into no answer at all.
  taxa6 <- letters[1:6]
  constraint <- MatrixToPhyDat(matrix(
    c("2", "2", "0", "0", "1", "1"), ncol = 1,
    dimnames = list(taxa6, NULL)
  ))
  expect_equal(as.numeric(MinimumLength(constraint)), 2)
  # {a, b} is an exact clade here -- the enforced split holds -- yet the
  # character costs 3, which is the gap the warning is about.
  expect_equal(as.numeric(TreeLength(
    ape::read.tree(text = "((a,b),(e,(c,(f,d))));"), constraint)), 3)

  expect_warning(TreeSearch:::.PrepareConstraint(constraint, constraint),
                 "more than two states")

  # Data pulling against the constraint: it supports (a,b) but also (c,e) and
  # (d,f), which splits the intermediate state apart.
  m <- rbind(
    c(1, 1, 0, 0, 0, 0), c(1, 1, 0, 0, 0, 0),
    c(0, 0, 1, 0, 1, 0), c(0, 0, 1, 0, 1, 0),
    c(0, 0, 0, 1, 0, 1), c(0, 0, 0, 1, 0, 1)
  )
  colnames(m) <- taxa6
  dataset <- MatrixToPhyDat(t(m))

  # collapse = FALSE keeps the trees binary for TreeLength().
  set.seed(7)
  expect_warning(
    result <- MaximizeParsimony(dataset, constraint = constraint,
                                maxReplicates = 4L, verbosity = 0L,
                                collapse = FALSE),
    "more than two states"
  )
  # The enforced split still binds on every returned tree...
  expect_equal(AllShown(result, c("a", "b"), c("c", "d")), length(result))
  # ...and a search that can only partially satisfy the constraint returns
  # trees rather than erroring with an empty pool.
  expect_gt(length(result), 0)
})


test_that("an ignored constraint character does not disable the others", {
  # The post-hoc check used to score the whole of `constraint`, ignored
  # characters included, against a minimum length to which each singleton
  # contributed a step that the engine's own length leaves out.  Compliant trees
  # therefore failed the check, and trees one step too long passed it.
  outgroup <- c("0", rep("1", 7))
  Coded <- function(...) {
    MatrixToPhyDat(matrix(c(...), nrow = 8, dimnames = list(taxa, NULL)))
  }
  ab <- c("1", "1", "0", "0", "0", "0", "0", "0")

  for (constraint in list(Coded(ab, outgroup), Coded(outgroup, ab))) {
    expect_warning(
      consArgs <- TreeSearch:::.PrepareConstraint(constraint, abDataset),
      "Ignoring trivial constraint character"
    )
    expect_equal(
      consArgs,
      TreeSearch:::.PrepareConstraint(Coded(ab), abDataset)
    )

    for (seed in 1:3) {
      set.seed(seed)
      expect_warning(
        result <- MaximizeParsimony(abDataset, constraint = constraint,
                                    maxReplicates = 4L, verbosity = 0L),
        "Ignoring trivial constraint character"
      )
      expect_equal(AllShown(result, c("a", "b"), letters[3:8]), length(result))
      expect_equal(as.numeric(attr(result, "score")), 10)
    }
  }
})


test_that("an ignored constraint character is harmless on real data", {
  vinther <- TreeSearch::inapplicable.phyData[["Vinther2008"]]
  labels <- names(vinther)
  set.seed(2)
  clade <- sample(labels[-1], 4)
  constraint <- cbind(ifelse(labels %in% clade, "1", "0"),
                      c("0", rep("1", length(labels) - 1)))
  rownames(constraint) <- labels
  # A seed for which every returned tree used to break the constraint, with a
  # score of 89: too good to be true.
  set.seed(8)
  expect_warning(
    result <- MaximizeParsimony(vinther,
                                constraint = MatrixToPhyDat(constraint),
                                maxReplicates = 6L, verbosity = 0L),
    "Ignoring trivial constraint character 2"
  )
  expect_equal(AllShown(result, clade, setdiff(labels, clade)), length(result))
  expect_equal(as.numeric(attr(result, "score")), 90)
})


test_that("the post-hoc check scores exactly the enforced splits", {
  # `c` holds an intermediate state that no other taxon shares: like a
  # singleton, it costs a step on every tree, which the engine does not count.
  # `d` is ambiguous, and `h` is absent from the constraint.
  constraint <- MatrixToPhyDat(matrix(
    c("2", "2", "1", "?", "0", "0", "0",
      "0", "0", "0", "0", "0", "2", "2"),
    nrow = 7, dimnames = list(taxa[1:7], NULL)
  ))
  expect_warning(
    consArgs <- TreeSearch:::.PrepareConstraint(constraint, abDataset),
    "more than two states"
  )
  # Read the characters back as sets of permitted states.
  permitted <- consArgs[["consContrast"]][consArgs[["consTipData"]], ]
  coding <- matrix(ifelse(rowSums(permitted) == 2, NA, permitted[, 2]),
                   nrow = 8)
  expect_equal(coding, unname(t(consArgs[["consSplitMatrix"]])),
               ignore_attr = TRUE)
  expect_equal(consArgs[["consWeight"]], c(1L, 1L))
  expect_equal(consArgs[["consExpectedScore"]], 2L)

  # Pulling against the constraint: abDataset supports (a, e) and (b, f).
  for (seed in 1:3) {
    set.seed(seed)
    suppressWarnings(
      result <- MaximizeParsimony(abDataset, constraint = constraint,
                                  maxReplicates = 4L, verbosity = 0L)
    )
    expect_equal(AllShown(result, c("a", "b"), c("e", "f", "g")),
                 length(result))
    expect_equal(AllShown(result, c("f", "g"), letters[1:5]), length(result))
  }
})


test_that("collapse keeps the constraint visible (T-403)", {
  # Only (a, e) and (b, f) are supported, so the branch that separates
  # {a, b} from {c, d} is unsupported and collapses -- taking the constraint
  # with it.  The node realising the split is {a, e, b, f}, not the "1" group
  # {a, b}, so protection keyed on an exact match with the "1" group does not
  # reach it.
  m <- rbind(
    c(1, 0, 0, 0, 1, 0, 0, 0),
    c(1, 0, 0, 0, 1, 0, 0, 0),
    c(0, 1, 0, 0, 0, 1, 0, 0),
    c(0, 1, 0, 0, 0, 1, 0, 0)
  )
  colnames(m) <- taxa
  dataset <- MatrixToPhyDat(t(m))

  # e--h ambiguous: the constraint asks only that {a, b} be separated from
  # {c, d}, which the start below already does.
  constraint <- MatrixToPhyDat(matrix(
    c("1", "1", "0", "0", "?", "?", "?", "?"),
    ncol = 1, dimnames = list(taxa, NULL)
  ))
  start <- ape::read.tree(text = "(((a,e),(b,f)),(c,(d,(g,h))));")

  set.seed(1)
  collapsed <- MaximizeParsimony(dataset, tree = start,
                                 constraint = constraint, maxReplicates = 2L,
                                 verbosity = 0L)
  expect_equal(AllShown(collapsed, c("a", "b"), c("c", "d")),
               length(collapsed))

  # Built-in control: without collapsing, the split was never at risk.
  set.seed(1)
  resolved <- MaximizeParsimony(dataset, tree = start,
                                constraint = constraint, maxReplicates = 2L,
                                verbosity = 0L, collapse = FALSE)
  expect_equal(AllShown(resolved, c("a", "b"), c("c", "d")),
               length(resolved))
  expect_equal(as.numeric(attr(collapsed, "score")),
               as.numeric(attr(resolved, "score")))
})
