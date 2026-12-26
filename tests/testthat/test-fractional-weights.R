# Fractional per-character weights via attr(dat, "weight").
#
# The C++ scoring engine still stores int weights, so .ScaleWeight() converts
# fractional vectors to integer at the R-level chokepoints with a configurable
# precision (option TreeSearch.fractional.scale, default 1260 = 2*2*3*3*5*7).

weight_multiplier <- 1260L

test_that(".ScaleWeight is a no-op for integer weights", {
  w <- c(1L, 2L, 3L, 1L)
  expect_identical(TreeSearch:::.ScaleWeight(w), w)
})

test_that(".ScaleWeight rejects non-finite or negative weights (RTS-004)", {
  # A negative weight previously passed straight through to the C++ scorer as a
  # negative int (undefined behaviour); NA/NaN/Inf surfaced only as an opaque
  # "missing value where TRUE/FALSE needed".
  expect_error(TreeSearch:::.ScaleWeight(c(0.5, -1.3)), "non-negative")
  expect_error(TreeSearch:::.ScaleWeight(c(1L, -2L)), "non-negative")
  expect_error(TreeSearch:::.ScaleWeight(c(0.5, NA)), "finite")
  expect_error(TreeSearch:::.ScaleWeight(c(0.5, NaN)), "finite")
  expect_error(TreeSearch:::.ScaleWeight(c(0.5, Inf)), "finite")
  # Zero weights remain valid (a character may legitimately be switched off)
  expect_identical(TreeSearch:::.ScaleWeight(c(0, 1.5)), c(0L, 1890L))
})

test_that(".ScaleWeight passes integer-valued doubles through unscaled", {
  w <- c(1, 2, 3)
  expect_identical(TreeSearch:::.ScaleWeight(w), c(1L, 2L, 3L))
})

test_that(".ScaleWeight scales true fractional weights by default", {
  w <- c(0.5, 1.25, 2.0)
  expect_identical(TreeSearch:::.ScaleWeight(w),
                   as.integer(round(w * weight_multiplier)))
})

test_that(".ScaleWeight honours TreeSearch.fractional.scale option", {
  withr::local_options(TreeSearch.fractional.scale = 100L)
  expect_identical(TreeSearch:::.ScaleWeight(c(0.5, 0.75)),
                   c(50L, 75L))
})

test_that(".ScaleWeight floors tiny positive weights at 1 to avoid drop", {
  # A weight whose scaled value rounds to 0 would silently drop the character.
  # Floor at 1 to preserve it.
  tiny <- 0.4 / weight_multiplier  # scales to 0 without the floor
  expect_identical(TreeSearch:::.ScaleWeight(c(tiny, 0.5)),
                   c(1L, as.integer(round(0.5 * weight_multiplier))))
})

test_that("TreeLength respects fractional weights end-to-end", {
  dat <- TreeTools::MatrixToPhyDat(matrix(
    c(0, 0, 1, 1,
      0, 1, 0, 1,
      0, 1, 1, 0,
      1, 0, 0, 1),
    nrow = 4, byrow = TRUE,
    dimnames = list(c("A", "B", "C", "D"),
                    c("c1", "c2", "c3", "c4"))
  ))
  tr <- ape::read.tree(text = "((A, B), (C, D));")

  base <- TreeLength(tr, dat)  # integer weights, all 1

  attr(dat, "weight") <- c(2, 2, 2, 2)  # numeric but integer-valued
  expect_equal(TreeLength(tr, dat), base * 2)

  attr(dat, "weight") <- rep(0.5, 4L)
  half <- TreeLength(tr, dat)
  expect_equal(half, base * 0.5 * weight_multiplier)

  attr(dat, "weight") <- rep(1.5, 4L)
  one_half <- TreeLength(tr, dat)
  expect_equal(one_half, base * 1.5 * weight_multiplier)
})

test_that(".ScaleWeight errors when sum(scaled) > .Machine$integer.max", {
  # Each weight of (INT_MAX / 4 + 1) * scale would push total >> INT_MAX.
  # Use a non-integer value so the fractional branch runs.
  big_w <- (.Machine$integer.max %/% 4L + 1L) / weight_multiplier
  withr::local_options(TreeSearch.fractional.scale = weight_multiplier)
  expect_error(
    TreeSearch:::.ScaleWeight(rep(big_w, 5L)),
    regexp = "integer.max",
    fixed = FALSE
  )
})

test_that("Resample() errors cleanly when sum(weights) > INT_MAX", {
  # Bypass .ScaleWeight() by setting integer weights directly on the phyDat.
  # This exercises the C++ guard in ts_resample.cpp.
  big_w <- .Machine$integer.max %/% 4L + 1L
  dat <- TreeTools::MatrixToPhyDat(matrix(
    c(0, 0, 1, 1, 0,
      0, 1, 0, 1, 0,
      0, 1, 1, 0, 1,
      1, 0, 0, 1, 0,
      1, 0, 1, 0, 0),
    nrow = 5, byrow = TRUE,
    dimnames = list(letters[1:5], paste0("c", 1:5))
  ))
  # Force integer weights summing to > INT_MAX on the nr unique patterns.
  attr(dat, "weight") <- rep(big_w, attr(dat, "nr"))
  expect_error(
    Resample(dat, nReplicates = 1L),
    regexp = "INT_MAX|integer.max",
    ignore.case = TRUE
  )
})

test_that("MaximizeParsimony accepts fractional weights without crashing", {
  set.seed(42)
  dat <- TreeTools::MatrixToPhyDat(matrix(
    sample(0:1, 60, replace = TRUE),
    nrow = 6, byrow = TRUE,
    dimnames = list(letters[1:6], paste0("c", 1:10))
  ))
  attr(dat, "weight") <- runif(attr(dat, "nr"), min = 0.1, max = 1)
  expect_error(
    MaximizeParsimony(dat, maxSeconds = 5L, maxReplicates = 4L,
                      verbosity = 0L),
    NA
  )
})

# Three binary characters whose lengths on a pectinate tree are all distinct
WeightedData <- function(weight) {
  tips <- paste0("t", 1:8)
  dat <- TreeTools::MatrixToPhyDat(matrix(
    c(0, 1, 0, 1, 0, 1, 0, 1,
      0, 0, 0, 0, 1, 1, 1, 1,
      0, 0, 1, 1, 0, 0, 1, 1),
    nrow = 8, dimnames = list(tips, NULL)
  ))
  attr(dat, "weight") <- weight
  dat
}

test_that("CharacterLength() does not depend on weight", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  expected <- CharacterLength(tr, WeightedData(c(1L, 1L, 1L)))
  expect_equal(expected, c(4, 1, 3))
  expect_equal(CharacterLength(tr, WeightedData(c(1L, 0L, 1L))), expected)
  expect_equal(CharacterLength(tr, WeightedData(c(0L, 0L, 0L))), expected)
  expect_equal(CharacterLength(tr, WeightedData(c(0.5, 0, 1.5))), expected)
})

test_that("Consistency() does not depend on weight", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  expected <- Consistency(WeightedData(c(1L, 1L, 1L)), tr)
  expect_equal(expected[, "ci"], 1 / c(4, 1, 3))
  # A zero-weight character once had zero length, and so an infinite ci
  expect_equal(Consistency(WeightedData(c(1L, 0L, 1L)), tr), expected)
  expect_equal(Consistency(WeightedData(c(0.5, 0, 1.5)), tr), expected)
})

test_that("Implied weights: zero-weight characters are excluded", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  zero <- WeightedData(c(1L, 0L, 1L))
  # Homoplasies 3 and 2; no missing data, so extended_iw has no effect
  expected <- 3 / 13 + 2 / 12
  for (extended in c(TRUE, FALSE)) {
    expect_equal(TreeLength(tr, zero, 10, extended_iw = extended), expected)
    expect_equal(TreeLength(list(tr), zero, 10, extended_iw = extended),
                 expected)
  }
  expect_equal(TreeLength(tr, WeightedData(c(0L, 0L, 0L)), 10), 0)
})

test_that("Implied weights: tree, list and search share a scale", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  frac <- WeightedData(c(0.5, 1, 1.5))
  expected <- (0.5 * 3 / 13 + 1.5 * 2 / 12) * weight_multiplier
  expect_equal(TreeLength(tr, frac, 10), expected)
  expect_equal(TreeLength(list(tr), frac, 10), expected)

  # Fractional and zero weights together
  both <- WeightedData(c(0.5, 0, 1.5))
  expect_equal(TreeLength(tr, both, 10), expected)
  expect_equal(TreeLength(list(tr), both, 10), expected)

  best <- MaximizeParsimony(frac, concavity = 10, maxSeconds = 5L,
                            maxReplicates = 4L, verbosity = 0L, collapse = FALSE)
  expect_equal(TreeLength(best[[1]], frac, 10), attr(best, "score"))

  withr::local_options(TreeSearch.fractional.scale = 100L)
  expect_equal(TreeLength(tr, frac, 10), expected * 100 / weight_multiplier)
  expect_equal(TreeLength(tr, frac, 10), TreeLength(list(tr), frac, 10))
})

test_that("Fractional weights: tree and list agree under every method", {
  tips <- paste0("t", 1:8)
  tr <- TreeTools::PectinateTree(tips)
  # Characters 1-3 are a hierarchy block, so must share a weight
  hierarchy <- CharacterHierarchy("1" = 2:3)
  dat <- TreeTools::MatrixToPhyDat(matrix(
    c(0, 0, 1, 1, 1, 0, 1, 1,
      "-", "-", 0, 1, 0, "-", 1, 0,
      "-", "-", 1, 1, 0, "-", 0, 0,
      0, 1, 0, 1, 0, 1, 0, 1,
      0, 0, 0, 0, 1, 1, 1, 1,
      0, 0, 1, 1, 0, 0, 1, 1),
    nrow = 8, dimnames = list(tips, NULL)
  ))
  fractional <- dat
  attr(fractional, "weight") <- c(0.5, 0.5, 0.5, 1, 1.5, 2.5)
  doubled <- dat
  attr(doubled, "weight") <- c(1L, 1L, 1L, 2L, 3L, 5L)

  methods <- list(
    equal = list(),
    implied = list(concavity = 10),
    impliedUnextended = list(concavity = 10, extended_iw = FALSE),
    profile = list(concavity = "profile"),
    missing = list(inapplicable = "missing"),
    missingImplied = list(inapplicable = "missing", concavity = 10),
    hsj = list(inapplicable = "hsj", hierarchy = hierarchy),
    xform = list(inapplicable = "xform", hierarchy = hierarchy)
  )
  for (method in names(methods)) {
    Score <- function(tree, dataset) {
      suppressMessages(
        do.call(TreeLength, c(list(tree, dataset), methods[[method]]))
      )
    }
    # Compare with an equivalent dataset that has whole-number weights
    expected <- Score(tr, doubled) * weight_multiplier / 2
    expect_gt(expected, 0)
    expect_equal(Score(tr, fractional), expected, info = method)
    expect_equal(Score(list(tr, tr), fractional), rep(expected, 2),
                 info = method)
    expect_equal(Score(structure(list(tr), class = "multiPhylo"), fractional),
                 expected, info = method)
  }
})

test_that("Profile parsimony: tree, prepared data and search share a scale", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  frac <- WeightedData(c(0.5, 0, 1.5))
  score <- TreeLength(tr, frac, "profile")
  expect_equal(TreeScore(tr, PrepareData(frac, "profile")), score)

  best <- MaximizeParsimony(frac, concavity = "profile", maxSeconds = 5L,
                            maxReplicates = 4L, verbosity = 0L,
                            collapse = FALSE)
  expect_equal(TreeLength(best[[1]], frac, "profile"), attr(best, "score"))

  withr::local_options(TreeSearch.fractional.scale = 100L)
  expect_equal(TreeLength(tr, frac, "profile"),
               score * 100 / weight_multiplier)
})

test_that("SuccessiveWeights() scales fractional weights", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  frac <- WeightedData(c(0.5, 1, 1.5))
  expect_equal(SuccessiveWeights(tr, frac), TreeLength(tr, frac))
  attr(frac, "sa.weights") <- c(1, 0.25, 2)
  expect_equal(SuccessiveWeights(tr, frac),
               (0.5 * 4 + 0.25 * 1 + 2 * 1.5 * 3) * weight_multiplier)
})

test_that("Weights that could overflow scores are refused", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  huge <- WeightedData(rep(3e8, 3)) # Length: 8 * 3e8 > .Machine$integer.max
  tooLarge <- "weights are too large"
  expect_error(TreeLength(tr, huge), tooLarge)
  expect_error(TreeLength(list(tr), huge), tooLarge)
  expect_error(EdgeListScore(tr[["edge"]][, 1], tr[["edge"]][, 2],
                             PrepareData(huge)), tooLarge)
  expect_error(AdditionTree(huge), tooLarge)
  expect_error(MaximizeParsimony(huge, verbosity = 0L), tooLarge)
  expect_error(MaximizeParsimony(huge, concavity = 10, verbosity = 0L),
               tooLarge)
  expect_error(SuccessiveApproximations(tr, huge), tooLarge)
  expect_error(Resample(huge, nReplicates = 1L), tooLarge)
  expect_error(Resample(huge, nReplicates = 2L), tooLarge)

  # Scaling fractional weights can bring a total over the limit
  scaled <- WeightedData(rep(3e8 / weight_multiplier + 0.5, 3))
  expect_error(TreeLength(tr, scaled), tooLarge)

  expect_error(TreeLength(tr, WeightedData(c(1, 1, 3e9))), "integer.max")

  # Lengths and implied-weights scores do not overflow
  expect_equal(CharacterLength(tr, huge), c(4, 1, 3))
  expect_equal(TreeLength(tr, huge, 10), (3 / 13 + 2 / 12) * 3e8)
  expect_equal(TreeLength(list(tr), huge, 10), (3 / 13 + 2 / 12) * 3e8)
  # Also with inapplicable tokens, which use a separate routine
  hugeNA <- TreeTools::MatrixToPhyDat(matrix(
    c("-", "-", "-", 0, 1, 0, 1, 0), nrow = 8,
    dimnames = list(paste0("t", 1:8), NULL)
  ))
  expect_equal(unname(CharacterLength(tr, hugeNA)), 2)
  lightScore <- TreeLength(tr, hugeNA, 10)
  attr(hugeNA, "weight") <- 2e9
  expect_equal(TreeLength(tr, hugeNA, 10), lightScore * 2e9)
  expect_equal(TreeLength(list(tr), hugeNA, 10), lightScore * 2e9)
})

test_that("Large weights are accepted where scores cannot overflow", {
  tr <- TreeTools::PectinateTree(paste0("t", 1:8))
  # No tree is longer than 4 + 4 + 4 steps
  large <- WeightedData(rep(6e7, 3))
  expect_equal(TreeLength(tr, large), 8 * 6e7)
  expect_equal(TreeLength(list(tr), large), 8 * 6e7)

  # A heavy invariant character adds no steps, as in a long alignment.
  # Missing entries do not count as variation.
  tips <- paste0("t", 1:8)
  invariant <- TreeTools::MatrixToPhyDat(matrix(
    c(0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, "?", "?"),
    nrow = 8, dimnames = list(tips, NULL)
  ))
  attr(invariant, "weight") <- c(1L, 2000000000L)
  expect_equal(TreeLength(tr, invariant), 4)

  # Inapplicable tokens
  inapp <- TreeTools::MatrixToPhyDat(matrix(
    c("-", "-", 0, 1, "-", "-", 1, 0),
    nrow = 8, dimnames = list(tips, NULL)
  ))
  steps <- TreeLength(tr, inapp)
  attr(inapp, "weight") <- 190000000L
  expect_equal(TreeLength(tr, inapp), steps * 190000000)
  attr(inapp, "weight") <- 210000000L
  expect_error(TreeLength(tr, inapp), "weights are too large")
})

# Conflicting signal, so that the score of the best tree depends on which
# characters are drawn.
.ConflictingData <- function() {
  TreeTools::MatrixToPhyDat(matrix(
    c(1, 1, 0, 0, 1, 0, 0, 1,
      1, 1, 1, 0, 0, 1, 0, 0,
      0, 0, 1, 1, 0, 0, 1, 0,
      0, 0, 0, 1, 1, 1, 0, 1,
      0, 0, 1, 0, 0, 1, 1, 1,
      0, 0, 0, 0, 1, 0, 1, 0),
    nrow = 6, byrow = TRUE,
    dimnames = list(letters[1:6], NULL)
  ))
}

test_that("Resampling units follow integer and fractional weights", {
  # Integer weights: `w` copies, however stored
  expect_identical(.ResampleUnits(c(3, 0, 1), c(1, 2, 3)), c(3L, 0L, 1L))
  expect_identical(.ResampleUnits(c(3L, 0L, 1L), 1:3), c(3L, 0L, 1L))

  # Fractional weights: one unit per character
  units <- .ResampleUnits(c(1.5, 0.5, 0, 3), c(1, 2, 1, 3, 4))
  expect_identical(units, c(2L, 1L, 0L, 1L))
  # Pattern missing from index, or no index at all
  expect_identical(.ResampleUnits(c(0.5, 0.5), 1L), c(1L, 1L))
  expect_identical(.ResampleUnits(c(0.5, 0), NULL), c(1L, 0L))

  # Characters contribute their share of the pattern's weight when drawn
  scaled <- .ScaleWeight(c(1.5, 0.5, 0, 3))
  expect_identical(.DrawnWeight(c(1, 2, 0, 0), units, scaled),
                   c(945L, 1260L, 0L, 0L))
  expect_identical(.DrawnWeight(c(2, 0, 0, 1), units, scaled),
                   c(1890L, 0L, 0L, 3780L))
  # Never round a drawn character to nothing
  expect_identical(.DrawnWeight(c(1, 0), c(9L, 1L), c(1L, 1L)), c(1L, 0L))
  # Integer weights: number drawn is the weight
  expect_identical(.DrawnWeight(c(5, 1), c(4L, 2L), c(4L, 2L)), c(5L, 1L))
})

test_that("Resample() resamples characters that have fractional weights", {
  dat <- .ConflictingData()
  half <- dat
  attr(half, "weight") <- attr(dat, "weight") / 2

  Scores <- function(dataset, ...) {
    set.seed(4812)
    vapply(Resample(dataset, ...), attr, double(1), "score")
  }

  for (method in c("jackknife", "bootstrap")) {
    for (nThreads in 1:2) {
      unit <- Scores(dat, method = method, nReplicates = 12L,
                     nThreads = nThreads)
      expect_gt(length(unique(unit)), 1)
      # Same characters drawn, so scores differ only in scale
      expect_equal(
        Scores(half, method = method, nReplicates = 12L, nThreads = nThreads),
        unit * weight_multiplier / 2
      )
    }
    # Single-replicate path
    expect_equal(Scores(half, method = method),
                 Scores(dat, method = method) * weight_multiplier / 2)
  }
})

test_that("Resample() draws whole characters when some weights are fractional", {
  # A single dominant character: omitted from around a third of jackknife
  # replicates, but never thinned.
  dat <- .ConflictingData()
  nr <- attr(dat, "nr")
  attr(dat, "weight") <- c(20.5, rep(0.5, nr - 1L))
  set.seed(1)
  trees <- Resample(dat, nReplicates = 60L)
  clade <- vapply(trees, function(tr) {
    ab <- TreeTools::as.Splits(c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
                               letters[1:6])
    any(TreeTools::as.Splits(tr, letters[1:6]) %in% ab)
  }, logical(1))
  expect_gt(sum(!clade), 5)
  expect_gt(sum(clade), 30)
})

test_that("Bootstrapping refuses weights that could overflow", {
  dat <- .ConflictingData()
  nr <- attr(dat, "nr")
  attr(dat, "weight") <- c(1e6 + 0.5, rep(0.5, nr - 1L))
  expect_error(Resample(dat, method = "bootstrap"), "integer\\.max")
  expect_error(BootstrapTree(list(1, 2), PrepareData(dat)), "integer\\.max")
})

test_that("C++ resampling validates `unitCount`", {
  dat <- .ConflictingData()
  at <- attributes(dat)
  tipData <- matrix(unlist(dat, use.names = FALSE), length(dat), byrow = TRUE)
  nr <- at$nr
  for (Fn in list(ts_resample_search, ts_parallel_resample)) {
    Run <- function(units) {
      Fn(at$contrast, tipData, at$weight, at$levels, unitCount = units)
    }
    expect_error(Run(1L), "`unitCount` length")
    expect_error(Run(integer(nr)), "`unitCount` must be positive")
    expect_error(Run(rep(.Machine$integer.max, nr)), "exceeds INT_MAX")
  }
})

test_that("BootstrapTree(), JackknifeTree() draw fractionally weighted characters", {
  captured <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    EdgeListSearch = function(edgeList, dataset, ...) {
      captured$weight <- dataset[["weight"]]
      edgeList
    },
    .package = "TreeSearch"
  )
  dat <- .ConflictingData()
  half <- dat
  attr(half, "weight") <- attr(dat, "weight") / 2
  Drawn <- function(Fn, dataset) {
    set.seed(3)
    Fn(list(1, 2), PrepareData(dataset), maxIter = 1, maxHits = 1)
    captured$weight
  }
  for (Fn in list(BootstrapTree, JackknifeTree)) {
    drawn <- Drawn(Fn, dat)
    expect_true(any(drawn == 0L))
    expect_equal(Drawn(Fn, half), drawn * weight_multiplier / 2)
  }
})
