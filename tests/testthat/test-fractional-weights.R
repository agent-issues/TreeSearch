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
