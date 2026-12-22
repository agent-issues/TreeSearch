# Invalid input should be met with an informative message

leaves <- letters[1:8]
bal8 <- TreeTools::BalancedTree(leaves)
star8 <- TreeTools::StarTree(leaves)
mat8 <- matrix(c(0, 0, 0, 0, 1, 1, 1, 1,
                 0, 0, 1, 1, 1, 1, 1, 1,
                 0, 0, 1, 1, 1, 1, 1, 1,
                 0, 1, 0, 1, 0, 1, 0, 1,
                 1, 1, 1, 1, 0, 0, 1, 1,
                 0, 0, 1, 1, 0, 0, 0, 0), 8,
               dimnames = list(leaves, NULL))
dat8 <- TreeTools::MatrixToPhyDat(mat8)
allAmbiguous <- mat8
allAmbiguous[] <- "?"
allAmbiguous <- TreeTools::MatrixToPhyDat(allAmbiguous)

test_that("SuccessiveWeights() scores phyDat objects", {
  expect_equal(SuccessiveWeights(bal8, dat8), TreeLength(bal8, dat8))

  weighted <- dat8
  saWeights <- seq_along(attr(dat8, "weight")) / 2
  attr(weighted, "sa.weights") <- saWeights
  expect_equal(
    SuccessiveWeights(bal8, weighted),
    sum(CharacterLength(bal8, dat8, compress = TRUE) *
          attr(dat8, "weight") * saWeights)
  )

  expect_error(SuccessiveWeights(bal8, mat8), "must be of class `phyDat`")
})

test_that("SuccessiveWeights() aligns weights when tree lacks taxa", {
  # Dropping taxa makes some patterns identical; they may then be merged
  few <- TreeTools::BalancedTree(leaves[1:4])
  weighted <- dat8
  patternWeights <- 10 ^ (seq_along(attr(dat8, "weight")) - 1)
  attr(weighted, "sa.weights") <- patternWeights
  expect_equal(
    suppressMessages(SuccessiveWeights(few, weighted)),
    sum(c(0, 1, 1, 2, 0, 1) * patternWeights[attr(dat8, "index")])
  )
})

test_that("Jackknife() requests prepared data", {
  expect_error(Jackknife(bal8, dat8, jackIter = 1, verbosity = 0),
               "PrepareData")
})

test_that("Resample() validates `proportion`", {
  expect_error(Resample(dat8, bal8, proportion = 2), "too high")
  expect_error(Resample(dat8, bal8, proportion = 1), "too high")
  expect_error(Resample(dat8, bal8, proportion = 0), "must be positive")
  for (bad in list(NA_real_, "a", c(0.4, 0.5), NULL)) {
    expect_error(Resample(dat8, bal8, proportion = bad), "single number")
  }
})

test_that("Resample() warns of unknown arguments", {
  expect_warning(res <- Resample(dat8, bal8, bogus = 3),
                 "Unknown arguments ignored: .*bogus")
  expect_s3_class(res, "multiPhylo")
  expect_no_warning(Resample(dat8, bal8, inapp = "missing"))
})

test_that("Bremer() validates `format` before searching", {
  for (bad in list("bogus", "", NA_character_, 1, c("numeric", "text"))) {
    # `dataset` is invalid too, so any later check would give another message
    expect_error(Bremer(bal8, NULL, format = bad), "`format` must be")
  }
  expect_equal(.BremerFormatMode("n"), "numeric")
  expect_equal(.BremerFormatMode("Num"), "numeric")
  expect_equal(.BremerFormatMode("double"), "numeric")
  expect_equal(.BremerFormatMode("char"), "character")
  expect_equal(.BremerFormatMode("text"), "character")
})

test_that("MaximizeParsimony() validates `dataset`", {
  expect_error(MaximizeParsimony(NULL), "cannot be NULL")
  expect_error(MaximizeParsimony("x"), "must be a phyDat object")
  expect_error(MaximizeParsimony("x", concavity = "profile"),
               "must be a phyDat object")
  expect_no_warning(
    expect_error(MaximizeParsimony(mat8), "must be a phyDat object")
  )
  duplicated <- dat8
  names(duplicated)[2:3] <- "a"
  expect_error(MaximizeParsimony(duplicated), "must be unique; duplicated: a$")
})

test_that("TreeLength() handles zero trees", {
  expect_identical(TreeLength(0, dat8), numeric(0))
  expect_identical(TreeLength(list(), dat8), numeric(0))
  expect_identical(TreeLength(structure(list(), class = "multiPhylo"), dat8),
                   numeric(0))
  expect_length(TreeLength(2, dat8), 2)
  for (bad in list(-1, NA_real_, Inf, c(1, 2), numeric(0))) {
    expect_error(TreeLength(bad, dat8), "single non-negative integer")
  }
})

test_that("AdditionTree() reports uninformative data", {
  expect_error(AdditionTree(allAmbiguous), "no informative character")
  expect_error(AdditionTree(allAmbiguous, concavity = 10),
               "no informative character")
  expect_error(suppressMessages(AdditionTree(allAmbiguous,
                                             concavity = "profile")),
               "no informative character")
})

test_that("Clustering concordance handles trees without splits", {
  for (type in c("edge", "char", "all")) {
    expect_warning(
      expect_null(ClusteringConcordance(star8, dat8, return = type)),
      "no resolved splits"
    )
  }
  expect_warning(expect_null(MutualClusteringConcordance(star8, dat8)),
                 "no resolved splits")
})

test_that("Swapped `tree` and `dataset` are reported", {
  dataFirst <- c("Consistency", "ExpectedLength", "MaximizeParsimony",
                 "PaintCharacters", "Resample", "SuboptimalTrees",
                 "TaxonInfluence")
  treeFirst <- c("Bremer", "CharacterLength", "ClusteringConcordance",
                 "ConcordanceTable", "ConcordantInformation", "Jackknife",
                 "MutualClusteringConcordance", "PhylogeneticConcordance",
                 "PlotCharacter", "QuartetConcordance", "Ratchet",
                 "SharedPhylogeneticConcordance", "SuccessiveApproximations",
                 "SuccessiveWeights", "TreeLength", "TreeScore", "TreeSearch")
  for (fn in dataFirst) {
    expect_error(do.call(fn, list(bal8, dat8)),
                 paste0("swapped; use `", fn, "(dataset, tree)`"), fixed = TRUE)
  }
  for (fn in treeFirst) {
    expect_error(do.call(fn, list(dat8, bal8)),
                 paste0("swapped; use `", fn, "(tree, dataset)`"), fixed = TRUE)
  }

  # Other classes of tree and dataset
  expect_error(TreeLength(dat8, c(bal8, bal8)), "swapped")
  expect_error(TreeLength(dat8, list(bal8, bal8)), "swapped")
  expect_error(TreeScore(PrepareData(dat8), bal8), "swapped")
})

test_that(".CheckArgOrder() ignores valid and missing arguments", {
  expect_no_error(.CheckArgOrder(bal8, dat8, ""))
  expect_no_error(.CheckArgOrder(NULL, dat8, ""))
  expect_no_error(.CheckArgOrder(dat8, list(), ""))
  Caller <- function(dataset, tree) .CheckArgOrder(tree, dataset, "")
  expect_no_error(Caller(dat8))
  expect_no_error(Caller(tree = bal8))
})
