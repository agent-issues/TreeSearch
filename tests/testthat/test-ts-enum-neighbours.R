# Tier 2: skipped on CRAN; see tests/testing-strategy.md
skip_on_cran()

# The trees returned by a search should include every optimal tree that is one
# rearrangement from another returned tree.  On matrices this small, that means
# every optimal tree there is.

nTip <- 7L
tips <- paste0("t", seq_len(nTip))

RandomMatrix <- function(seed, gapFreq) {
  set.seed(seed)
  nChar <- sample(5:12, 1)
  states <- matrix(sample(c("0", "1", "2"), nTip * nChar, TRUE), nTip, nChar,
                   dimnames = list(tips, NULL))
  states[runif(nTip * nChar) < gapFreq] <- "-"
  MatrixToPhyDat(states)
}

# Splits as strings, polarized so that the first leaf is always outside
SplitKeys <- function(tree) {
  member <- as.logical(as.Splits(tree, tips))
  if (length(member) == 0L) {
    return(character(0))
  }
  if (is.null(dim(member))) {
    member <- t(member)
  }
  apply(member != member[, 1], 1, function(x) paste(which(x), collapse = " "))
}

everyTree <- structure(
  lapply(seq_len(NUnrooted(nTip)) - 1L, as.phylo, nTip = nTip,
         tipLabels = tips),
  class = "multiPhylo"
)
everyKey <- lapply(everyTree, SplitKeys)

# Number of optimal trees that are not a resolution of any returned tree
NMissing <- function(dataset, eligible = TRUE, nThreads = 1L,
                     searchArgs = list(), ...) {
  scores <- TreeLength(everyTree, dataset, ...)
  scores[!eligible] <- Inf
  optimal <- which(scores < min(scores) + 1e-6)
  result <- do.call(MaximizeParsimony, c(
    list(dataset, ..., maxReplicates = 20L, targetHits = 20L,
         poolMaxSize = 1000L, nThreads = nThreads, verbosity = 0L),
    searchArgs
  ))
  expect_equal(attr(result, "score"), min(scores))
  if (inherits(result, "phylo")) {
    result <- c(result)
  }
  returned <- lapply(result, SplitKeys)
  found <- vapply(everyKey[optimal], function(key) {
    any(vapply(returned, function(x) all(x %in% key), logical(1)))
  }, logical(1))
  sum(!found)
}

test_that("No neighbouring optimal tree is missed with inapplicable data", {
  # Each of these matrices once lost at least one tree
  for (seed in c(5, 7, 24, 34, 41, 55)) {
    set.seed(seed)
    expect_equal(NMissing(RandomMatrix(seed, 0.25)), 0)
  }
})

test_that("Optimal trees are complete under other scoring settings", {
  for (seed in 1:4) {
    expect_equal(NMissing(RandomMatrix(seed, 0)), 0)
    expect_equal(NMissing(RandomMatrix(seed, 0), concavity = 10), 0)
    expect_equal(NMissing(RandomMatrix(seed, 0.25), concavity = 10), 0)
  }
})

test_that("Optimal trees are complete in parallel searches", {
  for (seed in c(5, 7, 41)) {
    set.seed(seed)
    expect_equal(NMissing(RandomMatrix(seed, 0.25), nThreads = 2L), 0)
  }
})

test_that("Optimal trees are complete under profile parsimony", {
  dataset <- PrepareDataProfile(RandomMatrix(3, 0))
  expect_equal(NMissing(dataset, concavity = "profile"), 0)
})

test_that("Constraints are respected when neighbours are collected", {
  constraint <- MatrixToPhyDat(matrix(
    c(0, 0, 0, 0, 0, 1, 1), dimnames = list(tips, NULL)
  ))
  displaysSplit <- vapply(everyKey, function(key) "6 7" %in% key, logical(1))
  for (seed in c(5, 7, 24)) {
    dataset <- RandomMatrix(seed, 0.25)
    set.seed(seed)
    result <- MaximizeParsimony(dataset, constraint = constraint,
                                maxReplicates = 20L, targetHits = 20L,
                                poolMaxSize = 1000L, collapse = FALSE,
                                verbosity = 0L)
    if (inherits(result, "phylo")) {
      result <- c(result)
    }
    expect_true(all(vapply(result, function(tree) "6 7" %in% SplitKeys(tree),
                           logical(1))))
    set.seed(seed)
    expect_equal(NMissing(dataset, eligible = displaysSplit,
                          searchArgs = list(constraint = constraint)), 0)
  }
})

test_that("Better trees met whilst collecting neighbours are kept", {
  # One replicate of bare hill-climbing often stops short of the optimum.
  # The scores reported must then describe the trees actually returned.
  for (seed in 246:249) {
    set.seed(seed)
    states <- matrix(sample(c("0", "1", "2"), 14 * 30, TRUE), 14, 30,
                     dimnames = list(paste0("t", 1:14), NULL))
    states[runif(14 * 30) < 0.35] <- "-"
    dataset <- MatrixToPhyDat(states)
    result <- MaximizeParsimony(dataset, maxReplicates = 1L,
                                targetHits = 1L, ratchetCycles = 0L,
                                nniPerturbCycles = 0L, driftCycles = 0L,
                                xssRounds = 0L, rssRounds = 0L, cssRounds = 0L,
                                collapse = FALSE, verbosity = 0L)
    if (inherits(result, "phylo")) {
      result <- structure(list(result), class = "multiPhylo",
                          score = attr(result, "score"))
    }
    expect_equal(unname(TreeLength(result, dataset)),
                 rep(attr(result, "score"), length(result)))
  }
})

test_that("The limit on the number of trees is respected", {
  dataset <- RandomMatrix(27, 0.25)  # over 100 optimal trees
  result <- MaximizeParsimony(dataset, maxReplicates = 5L, targetHits = 5L,
                              poolMaxSize = 10L, collapse = FALSE,
                              verbosity = 0L)
  expect_length(result, 10)
})

test_that("Collecting neighbours copes with very small trees", {
  for (n in 4:5) {
    dataset <- RandomMatrix(5, 0.25)[seq_len(n)]
    result <- MaximizeParsimony(dataset, maxReplicates = 3L, targetHits = 3L,
                                verbosity = 0L)
    expect_equal(attr(result, "score"), min(TreeLength(
      lapply(seq_len(NUnrooted(n)) - 1L, as.phylo, nTip = n,
             tipLabels = tips[seq_len(n)]),
      dataset
    )))
  }
})

test_that("Optimal trees are complete with hierarchical characters", {
  set.seed(1)
  primary <- c("0", "0", "0", "1", "1", "1", "1")
  secondary <- replicate(2, ifelse(primary == "0", "-",
                                   sample(c("0", "1"), nTip, TRUE)))
  other <- replicate(4, sample(c("0", "1"), nTip, TRUE))
  states <- cbind(primary, secondary, other)
  dimnames(states) <- list(tips, NULL)
  expect_equal(NMissing(MatrixToPhyDat(states),
                        hierarchy = CharacterHierarchy("1" = 2:3),
                        inapplicable = "hsj"), 0)
})

test_that("Optimal trees are complete with x-transformation", {
  # Two blocks with differing numbers of states.  In each of these matrices, the
  # best score at any root is also the best at the root used to report scores;
  # where it is not, neighbours of the trees returned may be missed.
  hierarchy <- CharacterHierarchy("1" = 2:4, "5" = 6)
  RandomBlock <- function(primary, nSecondary) {
    cbind(primary, replicate(nSecondary, ifelse(
      primary == "0", "-", sample(c("0", "1"), nTip, TRUE)
    )))
  }
  ExpectComplete <- function(...) {
    states <- cbind(...)
    dimnames(states) <- list(tips, NULL)
    # Trees that owe their place to another rooting prompt a warning
    expect_equal(suppressWarnings(
      NMissing(MatrixToPhyDat(states), hierarchy = hierarchy,
               inapplicable = "xform")
    ), 0)
  }
  for (seed in c(1, 2, 9, 21, 35)) {
    set.seed(seed)
    blocks <- cbind(
      RandomBlock(c("0", "0", "1", "1", "1", "1", "1"), 3),
      RandomBlock(sample(c("0", "0", "0", "1", "1", "1", "1")), 1)
    )
    other <- replicate(4, sample(c("0", "1"), nTip, TRUE))
    gappy <- replicate(4, sample(c("0", "1", "-"), nTip, TRUE))
    ExpectComplete(blocks, other)
    if (seed < 3) {
      ExpectComplete(blocks)
      ExpectComplete(blocks, gappy)
    }
  }
})

TreeIsBinary <- function(tree) {
  nrow(tree[["edge"]]) == 2 * NTip(tree) - 2
}

# Expect each returned tree to have the reported score
ExpectScoresMatch <- function(dataset, searchArgs = list(), ...) {
  for (collapse in c(FALSE, TRUE)) {
    set.seed(1)
    result <- do.call(MaximizeParsimony, c(
      list(dataset, ..., maxReplicates = 4L, poolMaxSize = 1000L,
           collapse = collapse, verbosity = 0L),
      searchArgs
    ))
    score <- attr(result, "score")
    if (inherits(result, "phylo")) {
      result <- c(result)
    }
    # Trees with collapsed branches cannot be scored directly
    result <- result[vapply(result, TreeIsBinary, logical(1))]
    scores <- vapply(result, TreeLength, double(1), dataset, ...)
    expect_equal(unname(scores), rep(score, length(result)))
  }
}

test_that("Every returned tree has the reported score", {
  constraint <- MatrixToPhyDat(matrix(
    c(0, 0, 0, 0, 0, 1, 1), dimnames = list(tips, NULL)
  ))
  for (seed in 1:3) {
    gappy <- RandomMatrix(seed, 0.25)
    ExpectScoresMatch(RandomMatrix(seed, 0))
    ExpectScoresMatch(gappy)
    ExpectScoresMatch(gappy, searchArgs = list(constraint = constraint))
    ExpectScoresMatch(gappy, concavity = 10)
    ExpectScoresMatch(gappy, concavity = 10, extended_iw = FALSE)
    ExpectScoresMatch(PrepareDataProfile(RandomMatrix(seed, 0)),
                      concavity = "profile")
  }
})

test_that("Every returned tree has the reported score under a hierarchy", {
  # The score under "xform" depends on the root.  Neighbours scored at another
  # root than TreeLength() uses would add trees that are not optimal.
  states <- cbind(
    c(0, 0, 0, 1, 1, 1, 1, 1),
    c("-", "-", "-", 0, 1, 0, 1, 0),
    c("-", "-", "-", 0, 0, 1, 1, 1),
    c(0, 1, 0, 1, 1, 0, 1, 0),
    c(0, 0, 1, 1, 0, 1, 1, 0)
  )
  rownames(states) <- paste0("t", 1:8)
  constraint <- MatrixToPhyDat(matrix(
    c(0, 0, 0, 0, 0, 0, 1, 1), dimnames = list(rownames(states), NULL)
  ))
  dataset <- MatrixToPhyDat(states)
  hierarchy <- CharacterHierarchy("1" = 2:3)
  for (method in c("hsj", "xform")) {
    ExpectScoresMatch(dataset, hierarchy = hierarchy, inapplicable = method)
    ExpectScoresMatch(dataset, hierarchy = hierarchy, inapplicable = method,
                      searchArgs = list(constraint = constraint))
  }
})
