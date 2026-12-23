test_that("IW Scoring", {
  library("TreeTools", quietly = TRUE)
  data("Lobo", package = "TreeTools")
  dataset <- Lobo.phy
  tree <- NJTree(dataset)

  concavity <- 4.5

  tree <- Preorder(RenumberTips(tree, names(dataset)))
  weight <- attr(dataset, "weight")
  minLength <- MinimumLength(dataset, compress = TRUE)

  # Verify IW score matches manually computed value.
  # Reference: per-character step counts from C++ engine, IW formula applied in R.
  charSteps <- CharacterLength(tree, dataset, compress = TRUE)
  homoplasies <- charSteps - minLength
  fit <- homoplasies / (homoplasies + concavity)
  manualIW <- sum(fit * weight)

  expect_equal(TreeLength(tree, dataset, concavity = concavity,
                         extended_iw = FALSE), manualIW)

  # Sanity check: IW score should be positive for a non-trivial dataset

  expect_gt(manualIW, 0)
})

test_that("concavity = 0 rejected with informative error", {
  library("TreeTools", quietly = TRUE)
  data("Lobo", package = "TreeTools")
  dataset <- Lobo.phy
  tree <- NJTree(dataset)

  expect_error(TreeLength(tree, dataset, concavity = 0),
               "`concavity` must be positive")
  expect_error(TreeLength(tree, dataset, concavity = -5),
               "`concavity` must be positive")
  expect_error(TreeLength(list(tree, tree), dataset, concavity = 0),
               "`concavity` must be positive")
  expect_error(AdditionTree(dataset, concavity = 0),
               "`concavity` must be positive")
  expect_error(AdditionTree(dataset, concavity = -1),
               "`concavity` must be positive")
  expect_error(MaximizeParsimony(dataset, tree, concavity = 0,
                                  maxReplicates = 1L, verbosity = 0L),
               "`concavity` must be positive")
  expect_error(MaximizeParsimony(dataset, tree, concavity = -3,
                                  maxReplicates = 1L, verbosity = 0L),
               "`concavity` must be positive")
  expect_error(SuccessiveApproximations(tree, dataset, concavity = 0),
               "`concavity` must be positive")
})

test_that(".NormalizeConcavity() standardizes valid values", {
  Norm <- TreeSearch:::.NormalizeConcavity
  expect_identical(Norm(10L), 10)
  expect_identical(Norm("10"), 10)
  expect_identical(Norm(Inf), Inf)
  expect_identical(Norm("Inf"), Inf)
  for (profile in c("profile", "Profile", "prof")) {
    expect_identical(Norm(profile), "profile")
  }
})

test_that("Invalid `concavity` is rejected, not scored under equal weights", {
  data("inapplicable.phyData", package = "TreeSearch", envir = environment())
  dataset <- inapplicable.phyData[["Vinther2008"]]
  tree <- TreeTools::BalancedTree(dataset)
  char <- dataset[, 11]

  takesConcavity <- list(
    TreeLength.phylo = function(k) TreeLength(tree, dataset, k),
    TreeLength.list = function(k) TreeLength(list(tree, tree), dataset, k),
    TreeLength.numeric = function(k) TreeLength(1, dataset, k),
    PrepareData = function(k) PrepareData(dataset, k),
    AdditionTree = function(k) AdditionTree(dataset, k),
    Resample = function(k) Resample(dataset, tree, concavity = k),
    SuccessiveApproximations = function(k) {
      SuccessiveApproximations(tree, dataset, concavity = k)
    },
    ParsSim = function(k) ParsSim(tree, nChar = 1L, concavity = k),
    LengthAdded = function(k) LengthAdded(tree, char, k),
    Bremer = function(k) Bremer(tree, dataset, concavity = k),
    MaximizeParsimony = function(k) {
      MaximizeParsimony(dataset, tree, concavity = k, verbosity = 0L)
    }
  )
  invalid <- list("profle", "", NA, NA_character_, NaN, NULL, c(3, 10),
                  factor("10"))
  for (fn in names(takesConcavity)) {
    for (k in invalid) {
      expect_error(takesConcavity[[!!fn]](!!k),
                   "`concavity` must be a single positive number")
    }
    expect_error(takesConcavity[[!!fn]](-Inf), "`concavity` must be positive")
    expect_error(takesConcavity[[!!fn]]("-1"), "`concavity` must be positive")
  }
})

test_that("Equivalent spellings of `concavity` give equal results", {
  data("inapplicable.phyData", package = "TreeSearch", envir = environment())
  dataset <- inapplicable.phyData[["Vinther2008"]]
  tree <- TreeTools::BalancedTree(dataset)
  trees <- list(tree, TreeTools::PectinateTree(dataset))
  char <- dataset[, 11]

  expect_equal(TreeLength(tree, dataset, "10"), TreeLength(tree, dataset, 10))
  expect_equal(TreeLength(trees, dataset, "10"), TreeLength(trees, dataset, 10))
  expect_equal(PrepareData(dataset, "10"), PrepareData(dataset, 10))
  expect_equal(LengthAdded(trees, char, "10"), LengthAdded(trees, char, 10))
  suppressMessages({
    expect_equal(PrepareData(dataset, "Profile"),
                 PrepareData(dataset, "profile"))
    expect_equal(AdditionTree(dataset, "Profile", sequence = names(dataset)),
                 AdditionTree(dataset, "profile", sequence = names(dataset)))
  })
})

test_that("Searches treat equivalent spellings of `concavity` alike", {
  skip_on_cran()
  data("inapplicable.phyData", package = "TreeSearch", envir = environment())
  dataset <- inapplicable.phyData[["Vinther2008"]]
  tree <- TreeTools::BalancedTree(dataset)

  Resampled <- function(k) {
    set.seed(4)
    suppressMessages(Resample(dataset, tree, concavity = k, nReplicates = 1L))
  }
  expect_equal(Resampled("10"), Resampled(10))
  expect_equal(Resampled("Profile"), Resampled("profile"))

  Successive <- function(k) {
    set.seed(4)
    suppressMessages(
      SuccessiveApproximations(tree, dataset, concavity = k, maxSuccIter = 2,
                               ratchetHits = 2, searchHits = 1)
    )
  }
  expect_equal(Successive("10"), Successive(10))
  expect_equal(Successive("Profile"), Successive("profile"))

  Searched <- function(k) {
    set.seed(4)
    suppressMessages(
      MaximizeParsimony(dataset, concavity = k, effort = -9L, verbosity = 0L,
                        maxReplicates = 2L, targetHits = 1L)
    )
  }
  # The recorded criterion must match too, or Bremer() warns of a mismatch
  expect_equal(attr(Searched("10"), "scoring"), attr(Searched(10), "scoring"))
  expect_equal(attr(Searched("prof"), "scoring"),
               attr(Searched("profile"), "scoring"))
})
