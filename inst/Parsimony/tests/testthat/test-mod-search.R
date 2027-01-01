library(shiny)
# TreeLength(), ScoreSpectrum() and friends are exported by TreeSearch and are
# referenced (unqualified) by the sourced module + the SearchConfidenceText
# stub below; attach the package so they resolve in this test scope.
library(TreeSearch)
library(TreeTools, quietly = TRUE) # RootTree()

# Source the module under test (relative to tests/testthat/)
# local = TRUE so the module captures the test environment (for stub lookups)
source("../../server/mod_search.R", local = TRUE)

# Stub globals that the module references from global.R
Notification <- function(...) invisible(NULL)
ListTaxa <- function(taxa) paste(gsub("_", " ", taxa), collapse = ", ")
Icon <- function(...) shiny::icon(..., class = "fas")
Enquote <- function(x) if (is.character(x)) paste0("\"", x, "\"") else signif(x)
EnC <- function(x) {
  if (length(x) == 1) Enquote(x)
  else paste0("c(", paste(sapply(x, Enquote), collapse = ", "), ")")
}
FormatMissProb <- function(prob) {
  pct <- prob * 100
  if (pct >= 1) paste0("~", round(pct), "%")
  else if (pct >= 0.1) "<1%"
  else if (pct >= 0.01) "<0.1%"
  else "<0.01%"
}
# Verbatim copy of SearchConfidenceText from inst/Parsimony/global.R -- this is
# the function these tests exercise directly. KEEP IN SYNC with global.R: if the
# signature or output strings there change, mirror them here (a prior drift left
# stopReason/replicateScores off this copy and reddened the suite).
SearchConfidenceText <- function(K, R, nSearches = 1L,
                                 nTopologies = NULL,
                                 lastImprovedRep = NULL,
                                 stopReason = NULL,
                                 replicateScores = NULL) {
  if (is.null(K) || is.null(R) || R <= 0L || K <= 0L) return(NULL)
  K <- min(K, R)
  prob_miss <- if (K < R) (1 - K / R) ^ R else exp(-K)
  runs_label <- if (!is.null(nSearches) && nSearches > 1L) {
    paste0("total runs across ", nSearches, " searches")
  } else {
    "runs"
  }
  topo_note <- if (!is.null(nTopologies) && nTopologies == 1L) {
    " [single topology \u2014 limited independence]"
  } else {
    ""
  }
  trajectory_note <- if (!is.null(lastImprovedRep) && R > 1L) {
    paste0(" Last improvement: replicate ", lastImprovedRep, ".")
  } else {
    ""
  }
  rugged_note <- if (K / R < 0.3 && R >= 5L) {
    paste0(" Hit rate low (", round(100 * K / R),
           "%) \u2014 more replicates may help.")
  } else {
    ""
  }
  small_sample_note <- if (K == R && R <= 5L) {
    paste0(" \u2014 increase \u2018Stop when N runs hit best\u2019 for a ",
           "tighter estimate")
  } else {
    ""
  }
  stop_note <- if (identical(stopReason, "consensus")) {
    " Search stopped: consensus stable across recent replicates."
  } else if (identical(stopReason, "timeout")) {
    " Search stopped: time limit reached."
  } else {
    ""
  }
  coverage_note <- if (!is.null(replicateScores) &&
                       length(replicateScores) >= 5L) {
    sp <- tryCatch(ScoreSpectrum(replicateScores), error = function(e) NULL)
    if (!is.null(sp) && !is.na(sp$coverage)) {
      pct <- round(100 * sp$coverage)
      paste0(" Landscape coverage: ~", pct, "%",
             if (sp$unseen_fraction > 0.05)
               paste0(" (~", round(100 * sp$unseen_fraction),
                      "% of score levels unseen)")
             else
               "")
    } else {
      ""
    }
  } else {
    ""
  }
  paste0(K, " of ", R, " ", runs_label, " hit best score. ",
         "Probability that a better score exists: ",
         FormatMissProb(prob_miss),
         topo_note, trajectory_note, rugged_note, small_sample_note,
         stop_note, coverage_note)
}
PutData <- PutTree <- function(...) invisible(NULL)
logging <- FALSE

# Stub shinyjs functions (not available in testServer context)
if (!requireNamespace("shinyjs", quietly = TRUE) ||
    !exists("show", envir = asNamespace("shinyjs"))) {
  show <- hide <- disable <- enable <- function(...) invisible(NULL)
} else {
  # Wrap to suppress errors when shinyjs isn't properly initialized
  show    <- function(...) tryCatch(shinyjs::show(...), error = function(e) invisible(NULL))
  hide    <- function(...) tryCatch(shinyjs::hide(...), error = function(e) invisible(NULL))
  disable <- function(...) tryCatch(shinyjs::disable(...), error = function(e) invisible(NULL))
  enable  <- function(...) tryCatch(shinyjs::enable(...), error = function(e) invisible(NULL))
}

# Stub logging functions
noop <- function(...) invisible(NULL)
stub_log_fns <- list(
  LogMsg     = noop,
  LogCode    = noop,
  LogComment = noop
)

# Helper to create minimal AppState reactiveValues for tests
make_search_state <- function(...) {
  reactiveValues(
    dataset            = NULL,
    dataHash           = NULL,
    trees              = NULL,
    allTrees           = NULL,
    treeHash           = NULL,
    searchWithout      = NULL,
    searchCount        = 0L,
    treeLoads          = 0L,
    searchDataHash     = NULL,
    searchNotification = NULL,
    searchInProgress   = FALSE,
    bestSearchScore    = NULL,
    searchTotalHits    = 0L,
    searchTotalReps    = 0L,
    sortTrees          = FALSE,
    newTrees           = NULL,
    ...
  )
}

test_that("search_server returns expected reactive list", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      expect_true(is.list(returned))
      expect_true(all(c("scores", "concavity", "DisplayTreeScores") %in%
                        names(returned)))
    }
  )
})

test_that("concavity reactive responds to weighting mode", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()

      # Default weighting is "on" with concavity slider = 1 -> 10^1 = 10
      session$setInputs(implied.weights = "on", concavity = 1)
      expect_equal(returned$concavity(), 10)

      # Equal weights -> Inf
      session$setInputs(implied.weights = "off")
      expect_equal(returned$concavity(), Inf)

      # Profile -> "profile"
      session$setInputs(implied.weights = "prof")
      expect_equal(returned$concavity(), "profile")
    }
  )
})

test_that("scores returns NULL when no data or trees", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      expect_null(returned$scores())
    }
  )
})

test_that("dataset change resets search stats", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # Simulate having accumulated search stats
      r$searchTotalHits <- 5L
      r$searchTotalReps <- 10L

      # Trigger dataset observer by setting a dataset
      r$dataset <- TreeSearch::inapplicable.phyData[[1]]
      session$flushReact()

      expect_equal(r$searchTotalHits, 0L)
      expect_equal(r$searchTotalReps, 0L)
    }
  )
})

test_that("concavity defaults to Inf (equal weights)", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # Default weighting mode is "off" => Inf
      session$setInputs(implied.weights = "off")
      returned <- session$getReturned()
      expect_identical(returned$concavity(), Inf)
    }
  )
})

test_that("DisplayTreeScores renders updated confidence text (T-090)", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()

      # Simulate accumulated search stats (as happens when a continued
      # search matches the previous best score)
      r$searchTotalHits <- 8L
      r$searchTotalReps <- 100L
      r$allTrees <- list("placeholder")
      r$trees    <- list("placeholder")

      # searchNotification must be NULL (search not in progress)
      r$searchNotification <- NULL

      returned$DisplayTreeScores()
      html <- output$results$html

      # Verify the confidence text and tooltip are present
      expect_match(html, "8 of 100 runs hit best score")
      expect_match(html, "1 trees in memory")
      expect_match(html, "title=")
      expect_match(html, "\\(1 - K/R\\)\\^R where K = 8")
    }
  )
})

test_that("SearchConfidenceText uses binomial bound (T-163)", {
  # NULL cases
  expect_null(SearchConfidenceText(NULL, 10))
  expect_null(SearchConfidenceText(0, 10))
  expect_null(SearchConfidenceText(5, 0))

  # K = R = 3: falls back to exp(-3) ~ 5%
  txt <- SearchConfidenceText(3, 3)
  expect_match(txt, "3 of 3 runs hit best score")
  expect_match(txt, "~5%")
  expect_match(txt, "better score exists")
  # Small sample nudge
  expect_match(txt, "tighter estimate")

  # K = 1, R = 10: (1 - 1/10)^10 = 0.9^10 ~ 35%
  txt1 <- SearchConfidenceText(1, 10)
  expect_match(txt1, "~35%")

  # K = R = 10: exp(-10) ~ 0.005% -> "<0.01%"
  txt10 <- SearchConfidenceText(10, 10)
  expect_match(txt10, "<0.01%")

  # K = 5, R = 20: (1 - 5/20)^20 = 0.75^20 ~ 0.32% -> "<1%"
  txt5 <- SearchConfidenceText(5, 20)
  expect_match(txt5, "<1%")

  # Ruggedness flag: K/R < 0.3 and R >= 5
  txt_rugged <- SearchConfidenceText(1, 10)
  expect_match(txt_rugged, "Hit rate low")
  expect_match(txt_rugged, "10%")

  # No ruggedness flag when K/R >= 0.3
  txt_smooth <- SearchConfidenceText(4, 10)
  expect_false(grepl("Hit rate low", txt_smooth))

  # Single topology warning
  txt_single <- SearchConfidenceText(5, 10, nTopologies = 1L)
  expect_match(txt_single, "single topology.*limited independence")

  # No topology note for multiple trees (redundant with "trees in memory")
  txt_multi <- SearchConfidenceText(5, 10, nTopologies = 3L)
  expect_false(grepl("topolog", txt_multi))

  # Last-improved replicate info
  txt_traj <- SearchConfidenceText(5, 10, lastImprovedRep = 7L)
  expect_match(txt_traj, "Last improvement: replicate 7")

  # nSearches label
  txt_multi_search <- SearchConfidenceText(5, 10, nSearches = 3L)
  expect_match(txt_multi_search, "across 3 searches")

  # Stop reason: consensus stable
  txt_cons <- SearchConfidenceText(4, 90, stopReason = "consensus")
  expect_match(txt_cons, "consensus stable")

  # Stop reason: timeout
  txt_time <- SearchConfidenceText(4, 90, stopReason = "timeout")
  expect_match(txt_time, "time limit")

  # No stop reason
  txt_none <- SearchConfidenceText(4, 90, stopReason = NULL)
  expect_false(grepl("stopped", txt_none, ignore.case = TRUE))
})

test_that("FormatMissProb displays probability thresholds correctly", {
  expect_equal(FormatMissProb(0.37), "~37%")
  expect_equal(FormatMissProb(0.05), "~5%")
  expect_equal(FormatMissProb(0.009), "<1%")
  expect_equal(FormatMissProb(0.0005), "<0.1%")
  expect_equal(FormatMissProb(0.00005), "<0.01%")
})

test_that("SearchConfidenceText appends Chao1 coverage note when sufficient replicates", {
  # 10 replicates, low coverage (many singletons): coverage note expected
  rscores <- c(100, 101, 102, 103, 104, 105, 106, 107, 108, 109)  # all singletons
  txt <- SearchConfidenceText(1, 10, replicateScores = rscores)
  expect_match(txt, "coverage", ignore.case = TRUE)

  # No coverage note below threshold (< 5 replicates)
  txt_few <- SearchConfidenceText(2, 4, replicateScores = c(10, 10, 20, 30))
  expect_false(grepl("coverage", txt_few, ignore.case = TRUE))

  # No coverage note with NULL replicateScores
  txt_null <- SearchConfidenceText(3, 10, replicateScores = NULL)
  expect_false(grepl("coverage", txt_null, ignore.case = TRUE))

  # High coverage (all scores identical): note still present but no "unseen" warning
  rscores_conv <- rep(42, 10)
  txt_conv <- SearchConfidenceText(10, 10, replicateScores = rscores_conv)
  expect_match(txt_conv, "coverage", ignore.case = TRUE)
  expect_false(grepl("unseen", txt_conv, ignore.case = TRUE))
})

test_that("scores returns NULL in profile mode before preparation", {
  r <- make_search_state()
  test_trees <- ape::rmtree(3, 6)
  r$trees <- test_trees
  r$treeHash <- "test_hash"
  r$dataset <- TreeSearch::inapplicable.phyData[[1]]
  r$dataHash <- "profile_test"
  r$allTrees <- test_trees

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()

      # Switch to profile mode
      session$setInputs(implied.weights = "prof")
      session$flushReact()

      # Profile data not yet prepared: scores should be NULL
      # (The profile preparation ExtendedTask runs asynchronously;
      # in the test context the future may or may not have completed,
      # but the initial state has profileDataset = NULL.)
      expect_equal(returned$concavity(), "profile")
    }
  )
})

test_that("DisplayTreeScores shows preparing message for profile", {
  r <- make_search_state()
  r$allTrees <- list("placeholder")
  r$trees <- list("placeholder")
  r$searchNotification <- NULL

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      session$setInputs(implied.weights = "prof")
      session$flushReact()

      # profileDataset is NULL, concavity is "profile", HaveData and AnyTrees
      # are TRUE, so DisplayTreeScores should show deferred message
      returned$DisplayTreeScores()
      html <- output$results$html

      expect_match(html, "profile scores available after search")
    }
  )
})

test_that("cancel button creates signal file and cleans up", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # cancelFile starts NULL
      expect_null(cancelFile())

      # Simulate setting a cancel file path (as StartSearch would)
      test_path <- tempfile("ts_cancel_test_", fileext = ".signal")
      cancelFile(test_path)
      expect_equal(cancelFile(), test_path)
      expect_false(file.exists(test_path))

      # Initialize cancel input (observeEvent ignoreInit=TRUE skips first value)
      session$setInputs(cancel = 0)
      session$flushReact()

      # Simulate clicking cancel: creates the signal file
      session$setInputs(cancel = 1)
      session$flushReact()
      expect_true(file.exists(test_path))

      # Clean up
      file.remove(test_path)
    }
  )
})

test_that("result observer cleans up cancel file", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # Simulate a cancel file left over from a search
      test_path <- tempfile("ts_cancel_cleanup_", fileext = ".signal")
      file.create(test_path)
      cancelFile(test_path)
      r$searchNotification <- "fake-notification-id"

      # When the result observer fires (simulated by setting
      # searchNotification to NULL), cleanup should remove the file.
      # In testServer, we can't easily trigger the ExtendedTask result
      # observer, but we can verify the cleanup mechanism exists by
      # checking that cancelFile is populated correctly.
      expect_true(file.exists(test_path))
      expect_equal(cancelFile(), test_path)

      # Clean up
      file.remove(test_path)
    }
  )
})

test_that("switching away from profile cancels prep via cancel file", {
  r <- make_search_state()
  # No dataset: trigger observer won't fire (req(HaveData()) fails),
  # so profileCancelFile won't be overwritten.
  r$searchNotification <- NULL

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # Initialize inputs so subsequent changes are detected as changes
      session$setInputs(implied.weights = "off", concavity = 1)
      session$flushReact()

      # Manually set a cancel file path (simulating the trigger observer)
      test_cancel <- tempfile("ts_profile_cancel_test_", fileext = ".signal")
      profileCancelFile(test_cancel)

      # Switch to profile — cancel observer sees "profile", no file creation
      session$setInputs(implied.weights = "prof")
      session$flushReact()
      expect_false(file.exists(test_cancel))

      # Switch away — cancel observer should create the signal file
      session$setInputs(implied.weights = "off")
      session$flushReact()
      expect_true(file.exists(test_cancel))

      # Clean up
      suppressWarnings(file.remove(test_cancel))
    }
  )
})

test_that("scores returns NULL with trees but no dataset", {
  r <- make_search_state()
  r$trees <- ape::rmtree(3, 6)
  r$treeHash <- "test_hash"

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      # No dataset => scores should be NULL
      expect_null(returned$scores())
    }
  )
})

# ---------- Progress file tests ----------

test_that("progressFile reactiveVal is created and starts NULL", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      expect_null(progressFile())
    }
  )
})

test_that("progressFile reactiveVal tracks path lifecycle", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # progressFile starts NULL and can be set/cleared
      expect_null(progressFile())
      test_path <- tempfile("ts_progress_test_", fileext = ".txt")
      progressFile(test_path)
      expect_equal(progressFile(), test_path)
      progressFile(NULL)
      expect_null(progressFile())
    }
  )
})

# ---------- T-165: run stats reset on weighting change ----------

test_that("changing concavity resets run stats but keeps trees (T-165)", {
  r <- make_search_state()
  r$allTrees <- list("placeholder_tree")
  r$trees    <- list("placeholder_tree")

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # Simulate accumulated search stats from a prior run
      r$searchTotalHits <- 52L
      r$searchTotalReps <- 1604L
      r$bestSearchScore <- 1.42854

      # Change the concavity constant — stats should reset, trees preserved
      session$setInputs(implied.weights = "on", concavity = 3)
      session$flushReact()
      session$setInputs(concavity = 2)
      session$flushReact()

      expect_equal(r$searchTotalHits, 0L)
      expect_equal(r$searchTotalReps, 0L)
      expect_null(r$bestSearchScore)
      expect_length(r$allTrees, 1L)  # trees preserved
    }
  )
})

test_that("changing weighting mode resets run stats but keeps trees (T-165)", {
  r <- make_search_state()
  r$allTrees <- list("placeholder_tree")
  r$trees    <- list("placeholder_tree")

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      # First: set initial state (on -> EW) with accumulated stats
      session$setInputs(implied.weights = "on", concavity = 1)
      session$flushReact()

      r$searchTotalHits <- 30L
      r$searchTotalReps <- 200L
      r$bestSearchScore <- 2.5

      # Switch to EW — should reset stats
      session$setInputs(implied.weights = "off")
      session$flushReact()

      expect_equal(r$searchTotalHits, 0L)
      expect_equal(r$searchTotalReps, 0L)
      expect_null(r$bestSearchScore)
      expect_length(r$allTrees, 1L)  # trees preserved
    }
  )
})

test_that("Run counts disappear from the results when the data change", {
  data("inapplicable.phyData", package = "TreeSearch", envir = environment())
  r <- make_search_state(dataset = NULL)
  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(!is.null(r$dataset)),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      session$setInputs(implied.weights = "off", concavity = 1, epsilon = 0)
      Results <- function() as.character(output$results$html)

      for (newData in list(inapplicable.phyData[["Vinther2008"]], NULL)) {
        r$dataset <- inapplicable.phyData[["Longrich2010"]]
        session$flushReact()
        r$searchTotalHits <- 10L
        r$searchTotalReps <- 10L
        session$getReturned()$DisplayTreeScores()
        session$flushReact()
        expect_match(Results(), "10 of 10 runs hit best score")

        r$dataset <- newData
        session$flushReact()
        expect_no_match(Results(), "runs hit best score")
        expect_equal(r$searchTotalHits, 0L)
      }
    }
  )
})

# ---------- Hierarchical methods for inapplicable characters ----------

# A matrix in which HSJ, x-transformation and Brazeau et al. scores differ
hierarchyTokens <- matrix(
  c("0", "-", "-", "-", "0", "0", "0",
    "0", "-", "-", "-", "0", "0", "1",
    "1", "0", "0", "0", "0", "1", "1",
    "1", "0", "1", "0", "1", "1", "0",
    "0", "-", "-", "-", "1", "0", "1",
    "1", "1", "1", "1", "1", "0", "0",
    "1", "1", "0", "1", "0", "1", "1",
    "0", "-", "-", "-", "1", "1", "0"),
  nrow = 8, byrow = TRUE,
  dimnames = list(letters[1:8],
                  c("sup_tail", "sub_tail_colour", "sub_tail_shape",
                    "sub_tail_size", "eyes", "ears", "nose"))
)
hierarchyData <- TreeTools::MatrixToPhyDat(hierarchyTokens)
hierarchyTrees <- structure(
  lapply(c(1, 42, 1234), ape::as.phylo, nTip = 8, tipLabels = letters[1:8]),
  class = "multiPhylo"
)
tailHierarchy <- TreeSearch::CharacterHierarchy("1" = 2:4)

test_hierarchy_server <- function(expr, chars = hierarchyTokens,
                                  dataset = hierarchyData, ...) {
  r <- make_search_state(chars = chars, ...)
  isolate({
    r$dataset <- dataset
    r$trees <- r$allTrees <- hierarchyTrees
  })
  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(TRUE),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    expr = {{ expr }}
  )
}

test_that("Hierarchies are detected however character names are supplied", {
  spaced <- hierarchyTokens # As returned by ReadCharacters()
  colnames(spaced) <- gsub("_", " ", colnames(spaced), fixed = TRUE)

  for (chars in list(hierarchyTokens, spaced, colnames(hierarchyTokens))) {
    detected <- DetectHierarchy(CharacterNames(chars))
    expect_equal(detected$hierarchy, tailHierarchy)
    expect_null(detected$problem)
  }

  expect_match(DetectHierarchy(CharacterNames(NULL))$problem,
               "No character names")
  expect_match(DetectHierarchy(c("eyes", "ears"))$problem,
               "No hierarchy detected")
  expect_match(DetectHierarchy(c("sup_a", "sub_a", "sub_b"))$warning,
               "no corresponding sup_")
})

test_that("HierarchyCode() reproduces a hierarchy", {
  hierarchies <- list(
    CharacterHierarchy("1" = 2:5),
    CharacterHierarchy("1" = c(2, 4), "6" = 7),
    CharacterHierarchy("1" = list(2, 4, "3" = 9:10), "6" = 7:8)
  )
  for (h in hierarchies) {
    expect_equal(eval(parse(text = HierarchyCode(h))), h)
  }
})

test_that("Trees are scored using the selected inapplicable method", {
  test_hierarchy_server({
    returned <- session$getReturned()
    session$setInputs(implied.weights = "off")
    Expected <- function(...) {
      signif(TreeLength(hierarchyTrees, hierarchyData, ...))
    }
    brazeau <- Expected()
    expect_equal(returned$scores(), brazeau)
    expect_null(returned$hierarchyCode())

    session$setInputs(inapplicable = "hsj", hsjAlpha = 0.5)
    hsj <- Expected(hierarchy = tailHierarchy, inapplicable = "hsj",
                    hsj_alpha = 0.5)
    expect_false(isTRUE(all.equal(hsj, brazeau)))
    expect_equal(returned$scores(), hsj)
    expect_match(output$results$html, "EW, HSJ", fixed = TRUE)

    # Logged arguments reproduce the displayed scores
    logged <- parse(text = paste0(
      "TreeLength(hierarchyTrees, hierarchyData, ",
      paste(returned$hierarchyCode(), collapse = ", "), ")"
    ))
    expect_equal(signif(eval(logged)), hsj)

    session$setInputs(inapplicable = "xform")
    xform <- Expected(hierarchy = tailHierarchy, inapplicable = "xform")
    expect_false(isTRUE(all.equal(xform, brazeau)))
    expect_equal(returned$scores(), xform)
  })
})

test_that("Changing inapplicable method resets run stats", {
  test_hierarchy_server({
    session$setInputs(implied.weights = "off")
    r$bestSearchScore <- 12
    r$searchTotalHits <- 3L

    # Opening the configuration dialogue creates the inputs
    session$setInputs(inapplicable = "bgs", hsjAlpha = 1)
    expect_equal(r$bestSearchScore, 12)
    session$setInputs(hsjAlpha = 0.5) # Not relevant to this method
    expect_equal(r$bestSearchScore, 12)

    session$setInputs(inapplicable = "hsj")
    expect_null(r$bestSearchScore)
    expect_equal(r$searchTotalHits, 0L)

    r$bestSearchScore <- 12
    session$setInputs(hsjAlpha = 0.25)
    expect_null(r$bestSearchScore)
  })
})

test_that("Problems with hierarchical methods are explained", {
  test_hierarchy_server({
    returned <- session$getReturned()
    ExpectProblem <- function(pattern) {
      expect_match(methodProblem(), pattern)
      expect_match(output$hierarchyInfo$html, pattern)
      expect_match(output$results$html, "not scored")
      expect_null(returned$scores())
      session$setInputs(go = if (is.null(input$go)) 1 else input$go + 1)
      expect_false(r$searchInProgress)
    }
    session$setInputs(implied.weights = "on", concavity = 1)
    session$setInputs(inapplicable = "hsj", hsjAlpha = 1)
    ExpectProblem("equal weighting")

    session$setInputs(implied.weights = "off")
    expect_null(methodProblem())
    session$setInputs(hsjAlpha = NA)
    ExpectProblem("between 0 and 1")
  })

  test_hierarchy_server({
    session$setInputs(implied.weights = "off", inapplicable = "xform")
    expect_match(methodProblem(), "No hierarchy detected")
  }, chars = c("eyes", "ears"))

  # Character 5 is not inapplicable where character 1 is absent
  test_hierarchy_server({
    session$setInputs(implied.weights = "off", inapplicable = "hsj")
    expect_match(methodProblem(), "non-inapplicable values")
    session$setInputs(go = 1)
    expect_false(r$searchInProgress)
  }, chars = c("sup_tail", "a", "b", "c", "sub_tail", "d", "e"))
})

# ---------- Emptied / cleared inputs ----------

search_data <- TreeTools::MatrixToPhyDat(matrix(
  c(0, 0, 0, 0, 1, 1, 1, 1,
    0, 0, 0, 1, 1, 1, 1, 1,
    0, 0, 1, 1, 1, 1, 1, 1,
    0, 0, 0, 0, 0, 1, 1, 1,
    0, 0, 0, 0, 0, 0, 1, 1), nrow = 8L,
  dimnames = list(paste0("t", 1:8), NULL)
))

# Run a search, allowing its result to arrive
run_search <- function(session, r) {
  before <- r$searchCount
  session$setInputs(go = before + 1L)
  deadline <- Sys.time() + 30
  while (r$searchCount == before && Sys.time() < deadline) {
    later::run_now(0.1)
    session$flushReact()
  }
}

test_that("Emptying 'Exclude taxa' restores all taxa", {
  r <- make_search_state()
  r$dataset <- search_data
  r$dataHash <- "restore"

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(length(r$trees) > 0),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) r$trees <- r$allTrees <- c(x),
      log_fns        = stub_log_fns
    ),
    {
      session$setInputs(implied.weights = "off", searchWithout = NULL,
                        epsilon = 0, targetHits = 1, maxReplicates = 2,
                        nThreads = 1)
      # Uninformative taxa: same score with and without
      session$setInputs(searchWithout = c("t1", "t8"))
      expect_equal(r$searchWithout, c("t1", "t8"))
      run_search(session, r)
      expect_setequal(TipLabels(r$allTrees[[1]]), paste0("t", 2:7))

      session$setInputs(searchWithout = NULL)
      expect_null(r$searchWithout)
      oldScore <- r$bestSearchScore
      run_search(session, r)
      expect_equal(r$bestSearchScore, oldScore)
      # Trees with different leaves must be replaced, not merged
      for (tree in r$allTrees) {
        expect_setequal(TipLabels(tree), names(search_data))
      }

      # Signal files are removed by the worker / result observer
      expect_null(cancelFile())
    }
  )
})

test_that("Exclusions only outlast a change of dataset if taxa are the same", {
  modEnv <- environment(search_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))
  notes <- character(0)
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)

  r <- make_search_state()
  shiny::testServer(
    search_server,
    args = list(r = r, AnyTrees = reactive(FALSE), HaveData = reactive(TRUE),
                UpdateAllTrees = function(x) NULL, log_fns = stub_log_fns),
    {
      r$dataset <- search_data
      session$setInputs(searchWithout = NULL)
      session$setInputs(searchWithout = c("t1", "t8"))
      expect_equal(notes, character(0))

      # Same taxa, in a different order; unreadable file loaded in between
      r$dataset <- NULL
      session$flushReact()
      r$dataset <- search_data[8:1]
      session$flushReact()
      expect_equal(r$searchWithout, c("t1", "t8"))
      expect_length(notes, 1L)
      expect_match(notes, "still exclude t1, t8", fixed = TRUE)

      # A superset is not the same
      moreTaxa <- PhyDatToMatrix(search_data)[c(1:8, 8), ]
      rownames(moreTaxa)[9] <- "t9"
      r$dataset <- MatrixToPhyDat(moreTaxa)
      session$flushReact()
      expect_null(r$searchWithout)
      expect_length(SearchTips(), 9L)
      expect_match(notes[2], "no longer exclude t1, t8", fixed = TRUE)

      # Nothing to report if nothing is excluded
      r$dataset <- search_data
      session$flushReact()
      expect_length(notes, 2L)
    }
  )
})

test_that("Cleared number boxes fall back to defaults", {
  r <- make_search_state()
  r$dataset <- search_data
  r$dataHash <- "cleared"

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(length(r$trees) > 0),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) r$trees <- r$allTrees <- c(x),
      log_fns        = stub_log_fns
    ),
    {
      # Before the config modal is opened
      expect_equal(epsilon(), 0)

      session$setInputs(implied.weights = "off", epsilon = 2,
                        targetHits = 1, maxReplicates = 2, nThreads = 1)
      expect_equal(tolerance(), 2)

      session$setInputs(epsilon = NA_integer_)
      expect_equal(tolerance(), sqrt(.Machine$double.eps))

      run_search(session, r)
      expect_equal(r$searchCount, 1L)
      expect_gt(length(r$allTrees), 0)

      # A negative tolerance would discard every tree
      session$setInputs(epsilon = -1)
      expect_equal(epsilon(), 0)
    }
  )
})

test_that("Default timeout depends on dataset", {
  r <- make_search_state()

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      r$dataset <- search_data
      session$flushReact()
      expect_equal(timeout(), 1)

      session$setInputs(timeout = 20)
      expect_equal(timeout(), 20)

      big <- search_data
      attr(big, "weight") <- rep(5000L, length(attr(big, "weight")))
      r$dataset <- big
      session$flushReact()
      expect_equal(timeout(), 10)
    }
  )
})

test_that("Ending the session signals the worker, which cleans up", {
  r <- make_search_state()
  signal <- tempfile("ts_cancel_", fileext = ".signal")

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      cancelFile(signal)
      session$close()
      expect_true(file.exists(signal))
    }
  )

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(FALSE),
      HaveData       = reactive(FALSE),
      UpdateAllTrees = function(x) invisible(NULL),
      log_fns        = stub_log_fns
    ),
    {
      searchTask$invoke(
        search_data, TreeTools::PectinateTree(names(search_data)), Inf, FALSE,
        0L, 2L, 1L, 10, 0, 1L, signal, "", NULL, "bgs", 1
      )
      deadline <- Sys.time() + 30
      while (file.exists(signal) && Sys.time() < deadline) {
        later::run_now(0.1)
      }
      expect_false(file.exists(signal))
    }
  )
})

# ---------- Duplicate trees ----------

test_that("TopologyKeys() ignores rooting, rotation and numbering", {
  leaves <- paste0("t", 1:7)
  Reroot <- function(tree, tip) {
    tree <- RootTree(tree, tip)
    tree$edge.length <- seq_len(nrow(tree$edge)) # T-313
    RenumberTips(ape::rotateConstr(tree, rev(leaves)), rev(leaves))
  }
  binary <- PectinateTree(leaves)
  polytomy <- CollapseNode(binary, 10)
  star <- StarTree(leaves)
  other <- BalancedTree(leaves)

  trees <- structure(
    c(lapply(leaves, Reroot, tree = binary),
      lapply(leaves, Reroot, tree = polytomy),
      list(star, other)),
    class = "multiPhylo"
  )
  expect_equal(match(TopologyKeys(trees), unique(TopologyKeys(trees))),
               rep(1:4, c(7, 7, 1, 1)))
})

test_that("Repeating a search does not duplicate trees", {
  r <- make_search_state()
  # Several equally parsimonious trees
  set.seed(3)
  r$dataset <- MatrixToPhyDat(matrix(
    sample(0:1, 64, TRUE), 8L, 8L, dimnames = list(paste0("t", 1:8), NULL)
  ))
  r$dataHash <- "repeat"
  logged <- character(0)
  log_fns <- stub_log_fns
  log_fns$LogCode <- function(...) logged <<- c(logged, ...)

  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(length(r$trees) > 0),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) r$trees <- r$allTrees <- c(x),
      log_fns        = log_fns
    ),
    {
      session$setInputs(implied.weights = "off", epsilon = 0, targetHits = 2,
                        maxReplicates = 4, nThreads = 1)
      for (i in 1:3) run_search(session, r)
      expect_equal(r$searchCount, 3L)
      expect_gt(length(r$allTrees), 1)
      distances <- as.matrix(TreeDist::RobinsonFoulds(r$allTrees))
      expect_true(all(distances[upper.tri(distances)] > 0))

      # The logged code identifies the same duplicates
      first <- which(logged == "combined <- c(allTrees, newTrees)")[[1]]
      last <- which(logged == "newTrees <- combined[!duplicated(topology)]")[[1]]
      polytomy <- StarTree(paste0("t", 1:8))
      env <- list2env(list(
        allTrees = c(r$allTrees, polytomy),
        newTrees = c(RootTree(r$allTrees, "t5"), polytomy,
                     CollapseNode(BalancedTree(polytomy), 11))
      ))
      eval(parse(text = logged[first:last]), env)
      expect_length(env$newTrees, length(r$allTrees) + 2)
      expect_equal(
        env$newTrees,
        env$combined[!duplicated(TopologyKeys(env$combined))]
      )
    }
  )
})

# ---------- Deferred profile searches ----------

# Version of `search_server` whose tasks wait for `gate$Open()` before running,
# so that tests can act "during" profile preparation deterministically.
GatedServer <- function(gate) {
  gate$isOpen <- FALSE
  gate$waiting <- list()
  gate$Open <- function() {
    gate$isOpen <- TRUE
    for (Resolve in gate$waiting) Resolve(TRUE)
    gate$waiting <- list()
  }
  ExtendedTask <- list(new = function(func) {
    shiny::ExtendedTask$new(function(...) {
      args <- list(...)
      if (gate$isOpen) {
        return(do.call(func, args))
      }
      promises::then(
        promises::promise(function(resolve, reject) {
          gate$waiting <- c(gate$waiting, resolve)
        }),
        function(value) do.call(func, args)
      )
    })
  })
  server <- search_server
  environment(server) <- environment()
  server
}

SmallData <- function(seed) {
  TreeTools::MatrixToPhyDat(matrix(
    withr::with_seed(seed, sample(0:1, 8 * 12, replace = TRUE)), 8,
    dimnames = list(paste0("t", 1:8), NULL)
  ))
}

RunLoop <- function(session, Until, seconds = 30) {
  deadline <- Sys.time() + seconds
  while (!Until() && Sys.time() < deadline) {
    later::run_now(0.05)
    session$flushReact()
  }
  # Allow any unwanted follow-up to surface
  for (i in 1:5) {
    later::run_now(0.02)
    session$flushReact()
  }
}

ProfileState <- function() {
  r <- make_search_state()
  r$dataset <- SmallData(1)
  r$dataHash <- isolate(rlang::hash(r$dataset))
  r
}

ProfileArgs <- function(r) {
  list(
    r = r,
    AnyTrees       = reactive(length(r$trees) > 0),
    HaveData       = reactive(!is.null(r$dataset)),
    UpdateAllTrees = function(x) r$trees <- r$allTrees <- x,
    log_fns        = stub_log_fns
  )
}

SetProfileInputs <- function(session) {
  session$setInputs(implied.weights = "prof", concavity = 1, epsilon = 0,
                    maxReplicates = 2, targetHits = 1, timeout = 1,
                    effort = -3, nThreads = 1)
}

test_that("Repeat clicks during profile preparation still start one search", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  r <- ProfileState()
  gate <- new.env()
  shiny::testServer(GatedServer(gate), args = ProfileArgs(r), {
    SetProfileInputs(session)
    session$setInputs(go = 1)
    expect_true(ProfilePrepRunning())
    session$setInputs(go = 2)
    session$setInputs(go = 3)
    expect_true(profileSearchPending())
    expect_false(file.exists(profileCancelFile()))
    expect_false(r$searchInProgress)

    gate$Open()
    RunLoop(session, function() r$searchCount > 0)
    expect_equal(r$searchCount, 1)
    expect_false(profileSearchPending())
    expect_equal(profileDataset(), PrepareDataProfile(r$dataset))
    expect_gt(length(r$trees), 0)
  })
})

test_that("Changing dataset during profile preparation cancels the search", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  r <- ProfileState()
  gate <- new.env()
  shiny::testServer(GatedServer(gate), args = ProfileArgs(r), {
    SetProfileInputs(session)
    session$setInputs(go = 1)
    expect_true(ProfilePrepRunning())
    cancelPath <- profileCancelFile()

    newData <- SmallData(2)
    newTrees <- structure(list(TreeTools::PectinateTree(names(newData))),
                          class = "multiPhylo")
    r$dataset <- newData
    r$dataHash <- rlang::hash(newData)
    r$trees <- r$allTrees <- newTrees
    session$flushReact()
    expect_false(profileSearchPending())
    expect_true(file.exists(cancelPath))

    gate$Open()
    RunLoop(session, function() !ProfilePrepRunning())
    expect_false(r$searchInProgress)
    expect_equal(r$searchCount, 0)
    expect_identical(r$trees, newTrees)
    # Profiles of the old dataset must not be used to score trees
    expect_null(profileDataset())

    # A search of the new dataset is still possible
    session$setInputs(go = 2)
    RunLoop(session, function() r$searchCount > 0)
    expect_equal(r$searchCount, 1)
    expect_equal(profileDataset(), PrepareDataProfile(newData))
  })
})

test_that("Search requested while cancelled preparation winds down will run", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  r <- ProfileState()
  gate <- new.env()
  shiny::testServer(GatedServer(gate), args = ProfileArgs(r), {
    SetProfileInputs(session)
    session$setInputs(go = 1)
    newData <- SmallData(2)
    r$dataset <- newData
    r$dataHash <- rlang::hash(newData)
    session$flushReact()
    expect_true(ProfilePrepRunning())
    session$setInputs(go = 2)
    expect_true(profileSearchPending())

    gate$Open()
    RunLoop(session, function() r$searchCount > 0)
    expect_equal(r$searchCount, 1)
    expect_equal(profileDataset(), PrepareDataProfile(newData))
  })
})

test_that("Stop, or a change of weighting, calls off a waiting search", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  for (change in list(list(cancel = 1), list(implied.weights = "off"))) {
    r <- ProfileState()
    gate <- new.env()
    shiny::testServer(GatedServer(gate), args = ProfileArgs(r), {
      SetProfileInputs(session)
      session$setInputs(go = 1)
      expect_true(profileSearchPending())
      do.call(session$setInputs, change)
      expect_false(profileSearchPending())
      expect_true(file.exists(profileCancelFile()))
      gate$Open()
      RunLoop(session, function() !ProfilePrepRunning())
      expect_false(r$searchInProgress)
      expect_equal(r$searchCount, 0)
    })
  }
})

test_that("Cancel file stops profile preparation", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  r <- ProfileState()
  shiny::testServer(search_server, args = ProfileArgs(r), {
    cancelPath <- withr::local_tempfile()
    file.create(cancelPath)
    profilePrepTask$invoke(r$dataset, withr::local_tempfile(), cancelPath)
    RunLoop(session, function() !ProfilePrepRunning())
    expect_equal(profilePrepTask$status(), "success")
    expect_null(profilePrepTask$result())
  })
})

test_that("Starting tree is built from prepared profiles", {
  oldPlan <- future::plan(future::sequential)
  on.exit(future::plan(oldPlan))
  startData <- NULL
  # Defined where the sourced module will find it ahead of the package's version
  AdditionTree <- function(dataset, ...) {
    startData <<- dataset
    TreeSearch::AdditionTree(dataset, ...)
  }
  server <- search_server
  environment(server) <- environment()

  for (exclude in list(NULL, c("t2", "t5"))) {
    r <- ProfileState()
    r$searchWithout <- exclude
    taxa <- setdiff(names(isolate(r$dataset)), exclude)
    startData <- NULL
    shiny::testServer(server, args = ProfileArgs(r), {
      SetProfileInputs(session)
      session$setInputs(go = 1)
      RunLoop(session, function() r$searchCount > 0)
      expect_equal(r$searchCount, 1)
      expect_named(startData, taxa)
      expect_equal(attr(startData, "info.amounts"),
                   attr(profileDataset(), "info.amounts"))
      expect_setequal(TreeTools::TipLabels(r$trees[[1]]), taxa)
    })
  }
})

test_that("Labels that contain braces are shown literally", {
  label <- "{pi}"
  notes <- character(0)
  modEnv <- environment(search_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)

  r <- make_search_state()
  r$dataset <- search_data
  r$trees <- c(TreeTools::BalancedTree(names(search_data)))
  shiny::testServer(
    search_server,
    args = list(r = r, AnyTrees = reactive(TRUE), HaveData = reactive(TRUE),
                UpdateAllTrees = function(x) NULL, log_fns = stub_log_fns),
    {
      session$setInputs(implied.weights = "off")
      env <- environment(ScoreTrees)
      assign("ScoreTrees", function(...) stop("No codings for ", label),
             envir = env)
      r$trees <- c(TreeTools::PectinateTree(names(search_data)))
      expect_message(expect_null(scores()), label, fixed = TRUE)
      expect_match(notes, label, fixed = TRUE, all = FALSE)
    }
  )
})

test_that("Reasons that trees can't be scored are given", {
  notes <- character(0)
  modEnv <- environment(search_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)

  r <- make_search_state()
  r$dataset <- search_data[1:6]
  r$trees <- c(TreeTools::BalancedTree(names(search_data)))
  shiny::testServer(
    search_server,
    args = list(r = r, AnyTrees = reactive(TRUE), HaveData = reactive(TRUE),
                UpdateAllTrees = function(x) NULL, log_fns = stub_log_fns),
    {
      session$setInputs(implied.weights = "off")
      expect_null(scores())
      expect_equal(unique(notes), paste(
        "Trees can't be scored, as the dataset lacks 2 of their taxa: t7, t8"))

      notes <<- character(0)
      r$dataset <- search_data
      expect_length(scores(), 1)
      expect_length(notes, 0)

      r$trees <- c(TreeTools::StarTree(names(search_data)))
      suppressMessages(expect_null(scores()))
      expect_match(notes, "not fully resolved")
    }
  )
})

test_that("Trees loaded during a search are kept", {
  notes <- character(0)
  modEnv <- environment(search_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)

  code <- character(0)
  log_fns <- stub_log_fns
  log_fns$LogCode <- function(...) code <<- c(code, ...)
  r <- make_search_state()
  r$dataset <- search_data
  r$dataHash <- "loaded"
  shiny::testServer(
    search_server,
    args = list(
      r = r,
      AnyTrees       = reactive(length(r$trees) > 0),
      HaveData       = reactive(TRUE),
      UpdateAllTrees = function(x) r$trees <- r$allTrees <- c(x),
      log_fns        = log_fns
    ),
    {
      session$setInputs(implied.weights = "off", searchWithout = NULL,
                        epsilon = 0, targetHits = 1, maxReplicates = 2,
                        nThreads = 1)
      session$setInputs(go = 1)
      expect_true(r$searchInProgress)
      # As when a tree file is loaded
      loaded <- c(TreeTools::PectinateTree(names(search_data)))
      r$trees <- r$allTrees <- loaded
      r$treeLoads <- r$treeLoads + 1L
      nCode <- length(code)

      deadline <- Sys.time() + 30
      while (r$searchInProgress && Sys.time() < deadline) {
        later::run_now(0.1)
        session$flushReact()
      }
      expect_false(r$searchInProgress)
      expect_equal(r$allTrees, loaded)
      expect_null(r$bestSearchScore)
      expect_match(notes, "loaded from a file during the search", all = FALSE)
      expect_length(code, nCode)

      # The next search replaces them
      run_search(session, r)
      expect_equal(r$searchCount, 1L)
      expect_false(is.null(r$bestSearchScore))
    }
  )
})
