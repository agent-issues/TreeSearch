# Tier 2: skipped on CRAN; see tests/testing-strategy.md
skip_on_cran()

# Tests for parallel driven search (Phase 5).
# Helpers from helper-ts.R: make_ts_data, ts_score, validate_result

data("inapplicable.phyData", package = "TreeSearch")
vinther <- inapplicable.phyData[["Vinther2008"]]

# --- 1. Serial equivalence (nThreads=1) ---

test_that("nThreads=1 produces identical results to default serial search", {
  skip_on_cran()
  set.seed(8741)
  result_default <- TreeSearch:::ts_driven_search(
    contrast = attributes(vinther)$contrast,
    tip_data = matrix(unlist(vinther, use.names = FALSE),
                      nrow = length(vinther), byrow = TRUE),
    weight = attributes(vinther)$weight,
    levels = attributes(vinther)$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L,
    nThreads = 1L
  )

  set.seed(8741)
  result_serial <- TreeSearch:::ts_driven_search(
    contrast = attributes(vinther)$contrast,
    tip_data = matrix(unlist(vinther, use.names = FALSE),
                      nrow = length(vinther), byrow = TRUE),
    weight = attributes(vinther)$weight,
    levels = attributes(vinther)$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L
  )

  expect_equal(result_default$best_score, result_serial$best_score)
  expect_equal(result_default$replicates, result_serial$replicates)
})

# --- 2. Parallel correctness ---

test_that("Parallel search (2 threads) produces valid trees with correct scores", {
  skip_on_cran()
  set.seed(3192)
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L,
    nThreads = 2L
  )

  expect_true(length(result$trees) > 0)
  expect_true(result$best_score > 0)
  expect_true(result$pool_size > 0)
  expect_true(is.finite(result$best_score))

  # Verify each tree is valid and scores correctly
  for (i in seq_along(result$trees)) {
    edge <- result$trees[[i]]
    score <- TreeSearch:::ts_fitch_score(
      edge, ds$contrast, ds$tip_data, ds$weight, ds$levels
    )
    expect_equal(score, result$scores[i], tolerance = 0.01,
                 info = paste("Tree", i, "score mismatch"))
    n_tip <- length(vinther)
    expect_equal(nrow(edge), 2 * (n_tip - 1))
  }
})

# --- 3. Timeout in parallel mode ---

test_that("Parallel search respects timeout", {
  skip_on_cran()
  # Use a larger dataset so each replicate takes long enough to trigger
  # timeout reliably on fast hardware (23-tip Vinther completes <1ms/rep)
  agnarsson <- inapplicable.phyData[["Agnarsson2004"]]
  ds_lg <- make_ts_data(agnarsson)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds_lg$contrast, tip_data = ds_lg$tip_data,
    weight = ds_lg$weight, levels = ds_lg$levels,
    maxReplicates = 1000L, targetHits = 999L,
    maxSeconds = 2.0, verbosity = 0L,
    nThreads = 2L
  )

  # Assert the timeout BEHAVIOUR with no wall-clock dependency.  A ceiling on
  # elapsed time is unworkable here: under covr the C++ engine is rebuilt -O0 +
  # gcov-instrumented, so the single in-flight sectorial pass that overruns the
  # 2 s deadline can take ~85 s — not a broken timeout, just slow code (an
  # earlier `elapsed < 60` bound failed covr at 84.7 s).  Instead:
  # `timed_out` is set only on the deadline/cancel path (never on natural
  # completion), and `replicates < maxReplicates` proves the search stopped
  # rather than exhausting its budget.  Together these are a robust
  # working-vs-broken discriminator that holds on any hardware and under
  # instrumentation, where a wall-clock assertion cannot.
  expect_true(result$timed_out)
  expect_lt(result$replicates, 1000L)
})

test_that("Timed-out parallel search keeps its unfinished replicates", {
  skip_on_cran()
  # The budget is far below the time one replicate needs, so only trees that
  # the deadline cut short are available.  They used to be dropped, and the
  # random starting tree returned with a score of -1.
  zhu <- inapplicable.phyData[["Zhu2013"]]
  set.seed(1)
  randomScore <- TreeLength(TreeTools::RandomTree(zhu, root = TRUE), zhu)
  for (collapse in c(TRUE, FALSE)) {
    expect_no_warning(
      result <- MaximizeParsimony(zhu, maxSeconds = 0.05, nThreads = 2L,
                                  collapse = collapse, verbosity = 0L)
    )
    expect_true(attr(result, "timed_out"))
    # An unfinished replicate is neither a replicate nor a hit
    expect_equal(attr(result, "replicates"), 0L)
    expect_equal(attr(result, "hits_to_best"), 0L)
    expect_length(attr(result, "replicate_scores"), 0L)
    # Any Wagner tree is far shorter than a random one
    expect_gt(attr(result, "score"), 0)
    expect_lt(attr(result, "score"), randomScore / 2)
  }
  # `collapse = FALSE` returns binary trees, which can be scored directly
  expect_equal(TreeLength(result[[1]], zhu), attr(result, "score"))
})

test_that("Timed-out parallel search respects its constraint", {
  skip_on_cran()
  zhu <- inapplicable.phyData[["Zhu2013"]]
  clade <- names(zhu)[c(5, 20, 35, 50)]
  constraint <- TreeTools::MatrixToPhyDat(
    matrix(as.character(as.integer(names(zhu) %in% clade)),
           dimnames = list(names(zhu), NULL))
  )
  set.seed(1)
  result <- MaximizeParsimony(zhu, constraint = constraint, maxSeconds = 0.05,
                              nThreads = 2L, collapse = FALSE, verbosity = 0L)
  expect_true(attr(result, "timed_out"))
  expect_equal(TreeLength(result[[1]], zhu), attr(result, "score"))
  for (tree in result) {
    expect_equal(TreeLength(tree, constraint), 1)
  }
})

test_that("Sectorial searches stop at the time limit", {
  skip_on_cran()
  # With inapplicable tokens, solving a single sector takes seconds.
  # The allowance is generous, as test machines may be heavily loaded.
  zhu <- inapplicable.phyData[["Zhu2013"]]
  for (nThreads in 1:2) {
    set.seed(2)
    elapsed <- system.time(
      result <- MaximizeParsimony(zhu, maxSeconds = 0.5, nThreads = nThreads,
                                  collapse = FALSE, verbosity = 0L)
    )[["elapsed"]]
    expect_lt(elapsed, 1.5)
    expect_true(attr(result, "timed_out"))
    expect_equal(TreeLength(result[[1]], zhu), attr(result, "score"))
  }
})

test_that("Cutting short the listing of optimal trees is a timeout", {
  skip_on_cran()
  # Six unlinked groups of five leaves: optimal trees are effectively unlimited,
  # and are found by accepting one equal-score move after another.
  tokens <- matrix("0", 40, 6, dimnames = list(paste0("t", 1:40), NULL))
  for (i in 1:6) {
    tokens[5 * i - 4:0, i] <- "1"
  }
  dataset <- TreeTools::MatrixToPhyDat(tokens)
  Search <- function(nThreads, maxSeconds, enumMaxTrees) {
    set.seed(1)
    MaximizeParsimony(dataset, maxReplicates = 2L, targetHits = 1L,
                      maxSeconds = maxSeconds, nThreads = nThreads,
                      collapse = FALSE, verbosity = 0L,
                      control = SearchControl(enumMaxTrees = enumMaxTrees))
  }
  for (nThreads in 1:2) {
    elapsed <- system.time(
      cut <- Search(nThreads, maxSeconds = 1, enumMaxTrees = 1e6L)
    )[["elapsed"]]
    expect_lt(elapsed, 3)
    # The replicates themselves finished
    expect_gt(attr(cut, "replicates"), 0L)
    expect_true(attr(cut, "timed_out"))

    # Filling the pool is not a timeout
    full <- Search(nThreads, maxSeconds = 60, enumMaxTrees = 20L)
    expect_false(attr(full, "timed_out"))
  }
})

# --- 4. Edge cases ---

test_that("nThreads=0 (auto-detect) is capped at 2 in tests", {
  skip_on_cran()
  # nThreads=0 auto-detects CPU count; use nThreads=2 to stay within

  # the 2-core-per-agent limit (see AGENTS.md).
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 2L, targetHits = 2L, verbosity = 0L,
    nThreads = 2L
  )

  expect_true(length(result$trees) > 0)
  expect_true(result$best_score > 0)
})

test_that("nThreads > maxReplicates is clamped", {
  skip_on_cran()
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 2L, targetHits = 2L, verbosity = 0L,
    nThreads = 100L
  )

  expect_true(length(result$trees) > 0)
  expect_true(result$replicates <= 2L)
})

test_that("Single replicate in parallel mode works", {
  skip_on_cran()
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 1L, targetHits = 1L, verbosity = 0L,
    nThreads = 2L
  )

  expect_true(length(result$trees) > 0)
  expect_equal(result$replicates, 1L)
})

# --- 5. IW + parallel ---

test_that("Implied weights works in parallel mode", {
  skip_on_cran()
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L,
    concavity = 10.0,
    nThreads = 2L
  )

  expect_true(length(result$trees) > 0)
  expect_true(result$best_score > 0)

  # Verify IW scores
  for (i in seq_along(result$trees)) {
    score <- TreeSearch:::ts_fitch_score(
      result$trees[[i]], ds$contrast, ds$tip_data,
      ds$weight, ds$levels, concavity = 10.0
    )
    expect_equal(score, result$scores[i], tolerance = 0.01)
  }
})

# --- 6. NA + parallel ---

test_that("Inapplicable characters work in parallel mode", {
  skip_on_cran()
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L,
    nThreads = 2L
  )

  # Vinther2008 has inapplicable characters
  expect_true(length(result$trees) > 0)
  expect_true(result$best_score > 0)
})

# --- 7. R-level MaximizeParsimony with parallel ---

test_that("MaximizeParsimony with nThreads > 1 works end-to-end", {
  skip_on_cran()
  set.seed(5023)
  result <- MaximizeParsimony(vinther, maxReplicates = 3L,
                              targetHits = 2L, nThreads = 2L,
                              verbosity = 0L)

  expect_s3_class(result, "multiPhylo")
  expect_true(length(result) > 0)
  expect_true(attr(result, "score") > 0)
  expect_true(is.finite(attr(result, "score")))

  # All trees should have correct number of tips
  for (i in seq_along(result)) {
    expect_equal(length(result[[i]]$tip.label), length(vinther))
    expect_true(ape::is.binary(result[[i]]))
  }
})

# --- 8. Parallel hits_to_best matches serial ---

test_that("Parallel hits_to_best tracks independent replicate hits", {
  skip_on_cran()
  # Bug (T-242): extract_into() rebuilt hits_to_best from pool entries,

  # losing the real count.  A 1-topology pool always reported 1 hit.
  agn <- inapplicable.phyData[["Agnarsson2004"]]
  ds <- make_ts_data(agn)

  set.seed(6291)
  r_serial <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 15L, targetHits = 15L,
    verbosity = 0L, nThreads = 1L
  )

  set.seed(6291)
  r_par <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 15L, targetHits = 15L,
    verbosity = 0L, nThreads = 2L
  )

  # Parallel hits should be in the same ballpark as serial, not 1
  expect_true(r_par$hits_to_best >= 2,
              info = paste("Parallel hits:", r_par$hits_to_best,
                           "Serial hits:", r_serial$hits_to_best))
  # And serial should also have multiple hits on this dataset
  expect_true(r_serial$hits_to_best >= 2)
})

# --- 9. Pool suboptimal in parallel ---


test_that("Pool suboptimal collection works in parallel", {
  skip_on_cran()
  ds <- make_ts_data(vinther)
  result <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 3L, targetHits = 2L, verbosity = 0L,
    poolSuboptimal = 5.0,
    nThreads = 2L
  )

  expect_true(length(result$trees) > 0)
  # With suboptimal > 0, we might get multiple trees
  # All scores should be within suboptimal of best
  for (i in seq_along(result$scores)) {
    expect_true(result$scores[i] <= result$best_score + 5.0 + 0.01)
  }
})

# --- 10. nThreads = 0 (auto-detect) actually engages the parallel path ---
# T-339: the Rcpp dispatch gate used to read `nThreads > 1`, so nThreads = 0
# (documented as "auto-detect: use one fewer thread than the number of CPU
# cores") silently fell through to the single-threaded path instead of
# reaching parallel_driven_search()'s own auto-detect. `strategy_diagnostics`
# is only populated on the parallel branch (see ts_rcpp.cpp), so its presence
# is a reliable, thread-count-independent signal of which branch ran.

test_that("nThreads = 0 dispatches to the parallel search, not serial", {
  skip_on_cran()
  ds <- make_ts_data(vinther)

  # maxReplicates = 2L caps the auto-detected thread count at 2 regardless of
  # host core count (see AGENTS.md: max 2 cores per agent).
  r_serial <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 2L, targetHits = 1L, verbosity = 0L,
    nThreads = 1L
  )
  r_auto <- TreeSearch:::ts_driven_search(
    contrast = ds$contrast, tip_data = ds$tip_data,
    weight = ds$weight, levels = ds$levels,
    maxReplicates = 2L, targetHits = 1L, verbosity = 0L,
    nThreads = 0L
  )

  expect_equal(length(r_serial$strategy_diagnostics), 0L)
  expect_gt(length(r_auto$strategy_diagnostics), 0L)
})

# --- Interrupting a parallel search ---

# Interrupt a search in a child R process, so that a regression cannot take the
# test session down with it.  `call` must run for well over a second.
InterruptInChild <- function(call) {
  skip_on_os("windows") # No SIGINT to send
  libs <- .libPaths()
  installedAt <- dirname(getNamespaceInfo("TreeSearch", "path"))
  skip_if_not(file.exists(file.path(installedAt, "TreeSearch", "Meta")),
              "TreeSearch is not installed")

  script <- tempfile(fileext = ".R")
  on.exit(unlink(script))
  writeLines(c(
    sprintf(".libPaths(%s)", paste(deparse(unique(c(installedAt, libs))),
                                   collapse = "")),
    "suppressPackageStartupMessages(library('TreeSearch'))",
    "data('inapplicable.phyData', package = 'TreeSearch')",
    "nThreads <- function() length(list.files('/proc/self/task'))",
    "before <- nThreads()",
    "for (i in 1:2) {",
    "  system(sprintf('(sleep 1; kill -INT %d) &', Sys.getpid()))",
    "  outcome <- tryCatch({",
    call,
    "    'finished'",
    "  }, interrupt = function(e) 'interrupted')",
    "  cat('outcome:', outcome, '\\n')",
    "  cat('extra threads:', nThreads() - before, '\\n')",
    "}",
    # Give any orphaned worker the chance to touch its dead stack frame
    "invisible(lapply(1:200, function(i) runif(1e4)))",
    "gc()",
    "cat('survived\\n')"
  ), script)
  suppressWarnings(
    system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script),
            stdout = TRUE, stderr = TRUE, timeout = 120)
  )
}

ExpectCleanInterrupt <- function(out) {
  info <- paste(out, collapse = "\n")
  expect_equal(sum(grepl("outcome: interrupted", out, fixed = TRUE)), 2,
               info = info)
  # Without /proc the count is always zero, so this checks nothing off Linux
  expect_equal(sum(grepl("extra threads: 0", out, fixed = TRUE)), 2,
               info = info)
  expect_true("survived" %in% out, info = info)
}

test_that("Interrupting a parallel search stops its workers", {
  ExpectCleanInterrupt(InterruptInChild(
    "MaximizeParsimony(inapplicable.phyData[['Zhu2013']], nThreads = 2L,
                       maxReplicates = 1000L, targetHits = 1000L,
                       verbosity = 0L)"
  ))
})

test_that("Interrupting parallel resampling stops its workers", {
  ExpectCleanInterrupt(InterruptInChild(
    "Resample(inapplicable.phyData[['Vinther2008']], nThreads = 2L,
              nReplicates = 2000L, maxReplicates = 5L)"
  ))
})

test_that("Interrupting a progress callback stops the search's workers", {
  ExpectCleanInterrupt(InterruptInChild(
    "MaximizeParsimony(inapplicable.phyData[['Vinther2008']], nThreads = 2L,
                       maxReplicates = 10000L, targetHits = 10000L,
                       verbosity = 0L,
                       progressCallback = function(info) Sys.sleep(5))"
  ))
})

# --- Every resampling replicate runs to completion ---

test_that("Parallel resampling does not cut short its last replicates", {
  # Each replicate must outlast the main thread's 200 ms poll
  ds <- make_ts_data(inapplicable.phyData[["Zhu2013"]])
  Scores <- function(nReplicates) {
    set.seed(1)
    TreeSearch:::ts_parallel_resample(
      ds$contrast, ds$tip_data, ds$weight, ds$levels,
      nReplicates = nReplicates, nThreads = 2L, maxReplicates = 1L
    )$scores
  }
  # Seeds are drawn per replicate, so a replicate's score should not depend on
  # whether others are queued behind it
  expect_equal(Scores(2L), Scores(4L)[1:2])
})
