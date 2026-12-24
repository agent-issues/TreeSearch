library("TreeTools", quietly = TRUE)

tokens <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1),
                c(0, 0, 0, 0, 1, 1, 1, 1),
                c(0, 0, 1, 1, 0, 0, 1, 1))
rownames(tokens) <- paste0("t", 1:8)
dat <- MatrixToPhyDat(tokens)
weighted <- Reweight(dat, c(3, 1, 2))
tree7 <- DropTip(PectinateTree(rownames(tokens)), "t8")
# Ground truth: the taxon was never in the dataset
weighted7 <- Reweight(MatrixToPhyDat(tokens[1:7, ]), c(3, 1, 2))

test_that(".KeepTaxa() retains weights", {
  Weight <- function(taxa, dataset = weighted) {
    attr(.KeepTaxa(dataset, taxa), "weight")
  }
  expect_equal(.KeepTaxa(dat, 1:7), .Recompress(dat[1:7]))
  expect_identical(Weight(paste0("t", 7:1)), c(3L, 1L, 2L))

  # Characters 1 and 3 become identical when only these taxa are retained
  merged <- .KeepTaxa(weighted, c("t1", "t4", "t5", "t8"))
  expect_identical(attr(merged, "index"), c(1L, 2L, 1L))
  expect_identical(attr(merged, "weight"), c(5L, 1L))

  expect_identical(Weight(1:7, Reweight(dat, c(0, 1, 2))), 0:2)
  expect_equal(Weight(1:7, Reweight(dat, c(0.5, 1, 2.25))), c(0.5, 1, 2.25))
  expect_equal(Weight(1:7, Reweight(dat, c(1, 1, 2 ^ 33))), c(1, 1, 2 ^ 33))

  # 49 * (1 / 49) != 1; a fractional weight would rescale tree length
  many <- Reweight(MatrixToPhyDat(tokens[, rep(1, 49)]), c(1, rep(0, 48)))
  expect_identical(Weight(1:7, many), 1L)

  noWeight <- dat
  attr(noWeight, "weight") <- NULL
  expect_identical(Weight(1:7, noWeight), c(1L, 1L, 1L))
})

test_that("TreeLength() respects weights when dataset has extra taxa", {
  expect_equal(TreeLength(tree7, weighted), 3 * 3 + 1 * 1 + 2 * 3)
  for (k in list(Inf, 10, "profile")) {
    expected <- TreeLength(tree7, weighted7, concavity = k)
    expect_equal(TreeLength(tree7, weighted, concavity = k), expected)
    expect_equal(TreeLength(c(tree7, tree7), weighted, concavity = k),
                 TreeLength(c(tree7, tree7), weighted7, concavity = k))
  }
})

test_that("MaximizeParsimony() respects weights when dropping taxa", {
  Score <- function(dataset) {
    attr(MaximizeParsimony(dataset, tree7, maxReplicates = 3L, nThreads = 1L,
                           verbosity = 0L), "score")
  }
  expect_warning(score <- Score(weighted), "Dropping taxa in dataset.* t8")
  expect_equal(score, Score(weighted7))
  # Weights affect the score, so the comparison above is meaningful
  expect_gt(score, Score(MatrixToPhyDat(tokens[1:7, ])))
})

test_that("TaxonInfluence() respects weights", {
  seen <- new.env(parent = emptyenv())
  seen$weights <- list()
  local_mocked_bindings(MaximizeParsimony = function(dataset, ...) {
    seen$weights <- c(seen$weights, list(attr(dataset, "weight")))
    c(PectinateTree(names(dataset)))
  })
  TaxonInfluence(weighted, tree = PectinateTree(rownames(tokens)),
                 Distance = function(x, y = x) {
                   matrix(0, length(y), if (inherits(x, "phylo")) 1 else length(x))
                 }, verbosity = 0)
  expect_equal(seen$weights, rep(list(c(3L, 1L, 2L)), 8))
})

test_that("Weights of constraint characters are ignored", {
  constraint <- MatrixToPhyDat(tokens[, 2, drop = FALSE])
  expect_equal(.PrepareConstraint(Reweight(constraint, 0.5), dat),
               .PrepareConstraint(constraint, dat))
})

test_that(".KeepTaxa() retains the order of taxa in the dataset", {
  dataset <- TreeTools::StringToPhyDat("00110101 01010011", paste0("t", 1:8),
                                       byTaxon = FALSE)
  shuffled <- .KeepTaxa(dataset, c("t7", "t2", "t5", "t1"))
  expect_equal(names(shuffled), c("t1", "t2", "t5", "t7"))
  expect_equal(shuffled, .KeepTaxa(dataset, c("t1", "t2", "t5", "t7")))
})

test_that("Characters in a hierarchy keep their weights when taxa are dropped", {
  # Characters 2 and 4 differ only in t2
  mat <- cbind(c(0, 0, 1, 1, 1, 1, 1),
               c("-", "-", 0, 1, 0, 1, 1),
               c("-", "-", 0, 0, 1, 1, 1),
               c("-", 0, 0, 1, 0, 1, 1))
  rownames(mat) <- paste0("t", 1:7)
  kept <- setdiff(rownames(mat), "t2")
  hierarchy <- CharacterHierarchy("1" = 2:3)
  tree <- PectinateTree(kept)

  for (weights in list(c(1, 1, 1, 3), c(2, 2, 2, 0), c(0.5, 0.5, 0.5, 1.5))) {
    dataset <- Reweight(MatrixToPhyDat(mat), weights)

    split <- .KeepTaxa(dataset, kept, splitWeights = TRUE)
    expect_equal(PhyDatToMatrix(split), PhyDatToMatrix(dataset[kept]))
    expect_equal(attr(split, "weight")[attr(split, "index")], weights)

    # Characters 1:3 form a block; 4 is an ordinary character, scored alone.
    # Scores with fractional weights are in units of `steps * scale`
    scale <- if (all(weights == round(weights))) 1 else 1260
    for (inapplicable in c("hsj", "xform")) {
      Score <- function(tree, dataset) {
        TreeLength(tree, dataset, hierarchy = hierarchy,
                   inapplicable = inapplicable)
      }
      block <- Score(tree, MatrixToPhyDat(mat[kept, 1:3]))
      other <- TreeLength(tree, MatrixToPhyDat(mat[kept, 4, drop = FALSE]))
      expected <- scale * (weights[[1]] * block + weights[[4]] * other)
      expect_equal(Score(tree, dataset), expected)
      expect_equal(Score(list(tree, tree), dataset), rep(expected, 2))

      expect_warning(
        result <- MaximizeParsimony(dataset, tree, hierarchy = hierarchy,
                                    inapplicable = inapplicable,
                                    maxReplicates = 1L, verbosity = 0L),
        "Dropping taxa in dataset"
      )
      expect_equal(attr(result, "score"), Score(result[[1]], dataset))
    }
  }

  # TaxonInfluence() drops each taxon in turn, t2 included
  expect_no_error(TaxonInfluence(
    Reweight(MatrixToPhyDat(mat), c(1, 1, 1, 3)), hierarchy = hierarchy,
    inapplicable = "xform", maxReplicates = 1L, verbosity = 0L
  ))
})
