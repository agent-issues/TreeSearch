test_that("PrepareDataProfile() handles empty matrices", {
  dat <- TreeTools::MatrixToPhyDat(matrix(c(0, 1, rep("?", 5)),
                                          dimnames = list(letters[1:7], NULL)))
  expect_message(PrepareDataProfile(dat), "No informative characters")
  result <- suppressMessages(PrepareDataProfile(dat))
  expect_equal(attr(result, "info.amounts"), matrix(double(0), nrow = 1, ncol = 0))
  expect_equal(attr(result, "nr"), 0L)
})

test_that("PrepareDataProfile() signals a catchable message for inapplicables", {
  # Inapplicable tokens are reported via cli_inform() (a message condition), so
  # callers can suppressMessages() it and tests can capture it -- not printed
  # uncatchably to stdout.
  mtx <- cbind(c("0", "0", "1", "1", "-", "-"),
               c("0", "0", "1", "1", "1", "1"))
  rownames(mtx) <- letters[seq_len(nrow(mtx))]
  phy <- TreeTools::MatrixToPhyDat(mtx)
  expect_message(PrepareDataProfile(phy),
                 "Inapplicable tokens treated as ambiguous")
})

Dehash <- function (x) {
  lapply(x, function (xi) {
    attr(xi, ".match.hash") <- NULL
    if (!is.null(dimnames(xi))) {
      dimnames(xi) <- Dehash(dimnames(xi))
    }
    xi
  })
}

test_that("PrepareDataProfile() signals progress", {
  # The Shiny app relies on this signal to report progress and to cancel
  dataset <- MatrixToPhyDat(cbind(
    c(0, 0, 0, 1, 1, 1), c(0, 0, 1, 1, 1, 1), c(0, 0, 0, 1, 1, 1),
    c(0, 1, 0, 1, 0, 1)
  ) |> `rownames<-`(paste0("t", 1:6)))
  done <- integer(0)
  total <- integer(0)
  prepared <- withCallingHandlers(
    PrepareDataProfile(dataset),
    TreeSearchProfileProgress = function(cond) {
      done <<- c(done, cond$done)
      total <<- c(total, cond$total)
    }
  )
  expect_equal(done, 1:3)
  expect_equal(total, rep(3, 3))
  expect_equal(prepared, PrepareDataProfile(dataset))
})

test_that("PrepareDataProfile()", {
  
  # Easy one
  mtx <- cbind(c("0", "0", 1,1,1,1),
               c(0,0,1,1,1,1),# again
               c(0,0,0,1,1,"?"))
  rownames(mtx) <- letters[seq_len(nrow(mtx))]
  phy1 <- TreeTools::MatrixToPhyDat(mtx)
  # PrepareDataProfile renormalizes token labels to 1..k; check structural
  # attributes that should be preserved, not levels/allLevels/contrast.
  # PrepareDataProfile() emits a cli message about inapplicable tokens
  # being treated as ambiguous; suppress to keep test output clean.
  pp1 <- suppressMessages(PrepareDataProfile(phy1))
  expect_equal(attr(pp1, "weight"), attr(phy1, "weight"))
  expect_equal(attr(pp1, "nr"), attr(phy1, "nr"))
  expect_equal(attr(pp1, "nc"), attr(phy1, "nc"))
  expect_equal(attr(pp1, "index"), attr(phy1, "index"))
  
  # Flipped binary char: PrepareDataProfile does not flip-normalize, so phy2
  # produces 3 unique patterns (not deduplicated with phy1's 2)
  mtx <- cbind(c("0", "0", 1,1,1,1),
               c(1,1,0,0,0,0),# flipped
               c(0,0,0,1,1,"{012}"))
  rownames(mtx) <- letters[seq_len(nrow(mtx))]
  phy2 <- TreeTools::MatrixToPhyDat(mtx)
  pp2 <- suppressMessages(PrepareDataProfile(phy2))
  expect_equal(attr(pp2, "nr"), 3L)
  expect_equal(attr(pp2, "nc"), attr(pp1, "nc"))
  # Both informative binary patterns have the same information content
  expect_equal(attr(pp2, "info.amounts")[, 1], attr(pp1, "info.amounts")[, 1])
  
  
  mtx <- cbind(c("0", "0", 1,1,1, "2", "2", 3,3,3,3),
               c("?", "?", 1,1,1, "?", "?", 0,0,0,0),
               c(0,0,1,1,1,2,2,3,3,3,3),# again
               c(rep("?", 5), "2", "2", 0,0,0,0),
               c("?", "?", 1,1,1, 1,1, 0,0,0,0),
               c("0", "1", rep("?", 9))
               )
  rownames(mtx) <- letters[seq_len(nrow(mtx))]
  dataset <- TreeTools::MatrixToPhyDat(mtx)
  
  # After T-107/T-144: 4-state chars with 11 tips are within the
  # MaddisonSlatkin feasibility threshold (k=4, max=18 tips), so they are
  # preserved as 4-state — no binary reduction, no warning.
  pd <- suppressMessages(PrepareDataProfile(dataset))
  expect_equal(4L, length(attr(pd, "levels")))
  expect_equal(dim(PhyDatToMatrix(pd)), c(11L, 6L))
  expect_equal(c(1L, 2L, 1L, 3L, 4L, 5L), attr(pd, "index"))
  expect_equal(c(2L, 1L, 1L, 1L, 1L), attr(pd, "weight"))
  
  dataset2 <- TreeTools::MatrixToPhyDat(mtx[!mtx[, 1] %in% c(0, 2), ])
  # The first informative pattern in dataset2 matches the informative pattern
  # in pd (both are the same 2-state split with 3 tips vs 4 tips)
  expect_equal(attr(suppressMessages(PrepareDataProfile(dataset2)),
                    "info.amounts")[, 1, drop = FALSE],
               attr(pd, "info.amounts")[1:3, 2, drop = FALSE])


  data("Lobo", package = "TreeTools")
  prep <- suppressMessages(PrepareDataProfile(Lobo.phy, mcSamples = 1000L))
  info_dims <- dim(attr(prep, "info.amounts"))
  expect_equal(info_dims[2], attr(prep, "nr"))
  expect_true(info_dims[1] >= 1)
  
})

test_that("PrepareDataProfile() treats all fully ambiguous tokens as missing", {
  tree <- ape::read.tree(text = "(((t1,t4),(t2,t5)),((t3,t6),(t7,t8)));")
  Phy <- function(...) {
    mtx <- cbind(...)
    rownames(mtx) <- paste0("t", seq_len(nrow(mtx)))
    TreeTools::MatrixToPhyDat(mtx)
  }
  missing <- PrepareDataProfile(Phy(c(0, 0, 1, 1, 1, "?", "?", "?")))
  expected <- TreeLength(tree, missing, "profile")
  expect_equal(expected, log2(5))

  # The outcome must not depend on which token is encountered first
  for (tokens in list(c("{01}", "?", "?"), c("?", "{01}", "{01}"),
                      c("{01}", "{01}", "?"), rep("{01}", 3))) {
    dat <- Phy(c(0, 0, 1, 1, 1, tokens))
    expect_equal(unlist(PrepareDataProfile(dat)), unlist(missing))
    expect_equal(TreeLength(tree, dat, "profile"), expected)
    expect_equal(TreeLength(c(tree, tree), dat, "profile"), rep(expected, 2))
  }

  # Three states
  tree9 <- TreeTools::BalancedTree(paste0("t", 1:9))
  threeState <- c(0, 1, 2, 0, 1, 2)
  expect_equal(
    TreeLength(tree9, Phy(c(threeState, "?", "{012}", "{012}")), "profile"),
    TreeLength(tree9, Phy(c(threeState, "?", "?", "?")), "profile")
  )

  # Characters that differ only in their ambiguous tokens are one pattern,
  # as are inapplicable tokens, with or without partial ambiguity
  mixed <- PrepareDataProfile(Phy(c(0, 0, 1, 1, 1, "?", "?", "?"),
                                  c(0, 0, 1, 1, 1, "{01}", "?", "{01}")))
  expect_equal(attr(mixed, "nr"), 1L)
  expect_equal(attr(mixed, "weight"), 2L)
  withGap <- suppressMessages(PrepareDataProfile(
    Phy(c(0, 0, 1, 1, 1, "{-01}", "?", "-"),
        c(0, 0, 1, 1, 1, "{01}", "{-01}", "?"))))
  expect_equal(attr(withGap, "nr"), 1L)
  expect_equal(withGap[["t6"]], withGap[["t8"]])
})

test_that("PrepareDataProfile() retains character weights", {
  tips <- paste0("t", 1:8)
  tree <- TreeTools::PectinateTree(tips)
  mtx <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1),
               c(0, 0, 0, 0, 1, 1, 1, 1),
               c(0, 0, 1, 1, 0, 0, 1, 1))
  rownames(mtx) <- tips
  dat <- TreeTools::MatrixToPhyDat(mtx)
  Reweight <- function(weight) {
    attr(dat, "weight") <- weight
    dat
  }
  each <- vapply(1:3, function(i) {
    TreeLength(tree, TreeTools::MatrixToPhyDat(mtx[, i, drop = FALSE]),
               "profile")
  }, double(1))
  # Premise: unequal scores, so any misallocated weight will be detected
  expect_gt(min(dist(each)), 0.1)

  for (weight in list(rep(1L, 3), c(3L, 1L, 2L), c(1, 0, 1), c(0, 0, 2),
                      c(0.5, 1, 1.5))) {
    weighted <- Reweight(weight)
    expected <- sum(each * weight)
    expect_equal(attr(PrepareDataProfile(weighted), "weight"), weight)
    expect_equal(TreeLength(tree, weighted, "profile"), expected)

    # The C++ engine expresses fractional weights in units of `scale`
    scale <- if (all(weight == round(weight))) 1 else
      getOption("TreeSearch.fractional.scale", 1260L)
    expect_equal(TreeLength(c(tree, tree), weighted, "profile"),
                 rep(expected * scale, 2))
  }

  # Integer weighting is equivalent to replicating characters
  weighted <- Reweight(c(3L, 1L, 2L))
  replicated <- TreeTools::MatrixToPhyDat(mtx[, c(1, 1, 1, 2, 3, 3)])
  SearchScore <- function(dataset) {
    attr(MaximizeParsimony(dataset, concavity = "profile", maxReplicates = 4L,
                           nThreads = 1L, verbosity = 0L), "score")
  }
  expect_equal(SearchScore(weighted), SearchScore(replicated))
  expect_gt(SearchScore(weighted), SearchScore(dat))
})

test_that("PrepareDataProfile() sums weights of merged patterns", {
  # Singleton `2` and `{01}` are both treated as ambiguous, so characters
  # 1, 2 and 4 collapse to a single pattern
  mtx <- cbind(c(0, 0, 0, 1, 1, 1, "?"),
               c(0, 0, 0, 1, 1, 1, "2"),
               c(0, 0, 1, 1, 1, 0, 0),
               c(0, 0, 0, 1, 1, 1, "{01}"))
  rownames(mtx) <- letters[1:7]
  dat <- TreeTools::MatrixToPhyDat(mtx)
  expect_equal(attr(dat, "nr"), 4L)
  prepared <- PrepareDataProfile(dat)
  expect_identical(attr(prepared, "weight"), c(3L, 1L))
  expect_equal(attr(prepared, "index"), c(1, 1, 2, 1))
  
  attr(dat, "weight") <- c(0.5, 0, 4, 1.25)
  prepared <- PrepareDataProfile(dat)
  expect_equal(attr(prepared, "weight"), c(1.75, 4))
  expect_equal(attr(prepared, "nr"), 2L)
})
