library(shiny)
library(shinyjs)
# As global.R: the tree-file reader calls read.tree() / read.nexus() unqualified
library(TreeTools)
library(TreeSearch)

# Stub globals that the module references from global.R
# Must be in global env BEFORE source() so debounce() can find them
palettes <- list("#cc9966")
Notification <- function(...) invisible(NULL)
logging <- FALSE
aJiffy <- 42
typingJiffy <- 105
aFewTrees <- 48L
fastSampleAbove <- 512L
LogMsg <- function(...) invisible(NULL)
ListTaxa <- function(taxa) paste(gsub("_", " ", taxa), collapse = ", ")

# Source the module under test (relative to tests/testthat/)
source("../../server/mod_data.R", local = TRUE)

# Stub logging functions
noop <- function(...) invisible(NULL)
stub_log_fns <- list(
  LogMsg     = noop,
  LogComment = noop,
  LogCode    = noop,
  CacheInput = noop,
  LastFile   = function(type) "stub.txt"
)

# Stub callbacks
stub_callbacks <- list(
  DisplayTreeScores       = noop,
  UpdateKeepNTipsRange    = noop,
  UpdateDroppedTaxaDisplay = noop,
  UpdateOutgroupInput     = noop
)

test_that("data_server returns expected reactive list", {
  r <- reactiveValues(
    trees       = NULL,
    allTrees    = NULL,
    treeHash    = NULL,
    dataset     = NULL,
    dataHash    = NULL,
    nTree       = 1L,
    treeRange   = c(1L, 1L),
    oldNTree    = NULL,
    oldTreeRange = NULL,
    updatingTrees = FALSE,
    newTrees    = NULL,
    dataFileVisible = FALSE,
    chars       = NULL,
    charNotes   = NULL,
    readDataFile = NULL,
    sortTrees   = FALSE,
    bestSearchScore = NULL,
    excelFiles  = 0,
    searchTotalHits = 0L,
    searchTotalReps = 0L,
    searchWithout = character(0),
    visibleConfigs = character(0),
    outgroup    = NULL,
    keepNTips   = 0L
  )

  shiny::testServer(
    data_server,
    args = list(
      r              = r,
      parent_session = NULL,
      callbacks      = stub_callbacks,
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      expect_true(is.list(returned))
      expect_true(all(c("AnyTrees", "HaveData", "tipLabels", "nChars",
                         "TaxonOrder", "DatasetMatchesTrees",
                         "UpdateAllTrees", "UpdateActiveTrees",
                         "dataSource") %in% names(returned)))
    }
  )
})

make_data_state <- function(...) {
  reactiveValues(
    trees       = NULL,
    allTrees    = NULL,
    treeHash    = NULL,
    dataset     = NULL,
    dataHash    = NULL,
    nTree       = 1L,
    treeRange   = c(1L, 1L),
    oldNTree    = NULL,
    oldTreeRange = NULL,
    updatingTrees = FALSE,
    newTrees    = NULL,
    dataFileVisible = FALSE,
    chars       = NULL,
    charNotes   = NULL,
    readDataFile = NULL,
    sortTrees   = FALSE,
    bestSearchScore = NULL,
    excelFiles  = 0,
    searchTotalHits = 0L,
    searchTotalReps = 0L,
    treeLoads   = 0L,
    searchWithout = character(0),
    visibleConfigs = character(0),
    outgroup    = NULL,
    keepNTips   = 0L,
    ...
  )
}

test_that("AnyTrees and HaveData respond to state", {
  r <- make_data_state()

  shiny::testServer(
    data_server,
    args = list(
      r              = r,
      parent_session = NULL,
      callbacks      = stub_callbacks,
      log_fns        = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      expect_false(returned$AnyTrees())
      expect_false(returned$HaveData())

      r$trees <- ape::rmtree(3, 6)
      session$flushReact()
      expect_true(returned$AnyTrees())
    }
  )
})

test_that("tipLabels returns tree tips when trees present", {
  r <- make_data_state()
  trees <- ape::rmtree(3, 6)

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()
      # No trees => tipLabels is an empty character vector (mod_data.R guards
      # `if (!length(r$trees)) return(character(0L))` -- safer than NULL for the
      # downstream intersect()/choices= consumers).
      expect_equal(returned$tipLabels(), character(0L))

      r$trees <- trees
      session$flushReact()
      expect_equal(returned$tipLabels(), trees[[1]]$tip.label)
    }
  )
})

test_that("nChars returns 0 when no dataset", {
  r <- make_data_state()

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()
      expect_equal(returned$nChars(), 0L)
    }
  )
})

test_that("HaveData requires phyDat class", {
  r <- make_data_state()
  r$dataset <- list(a = 1)  # Not a phyDat object

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()
      expect_false(returned$HaveData())
    }
  )
})

# Helper: minimal fake phyDat (class only; enough for HaveData + DatasetMatchesTrees)
fake_phyDat <- function(tip_names) {
  structure(setNames(vector("list", length(tip_names)), tip_names),
            class = "phyDat")
}

test_that("dataset observer preserves compatible trees (T-151 regression)", {
  # Reproduce the blank-plot bug: UpdateData() sets r$dataset AND r$allTrees
  # in the same reactive flush; the observeEvent(r$dataset,...) must NOT clear
  # trees that are already compatible with the new dataset.
  r <- make_data_state()
  tips <- paste0("t", 1:6)

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()

      trees <- ape::rmtree(3, 6)
      for (i in seq_along(trees)) trees[[i]]$tip.label <- tips

      # Simulate UpdateData(): allTrees set first, then dataset triggers observer
      r$allTrees <- trees
      r$trees    <- trees
      r$dataset  <- fake_phyDat(tips)
      session$flushReact()

      # Trees must survive the observer — fix for T-151
      expect_equal(length(r$allTrees), 3L,
                   label = "compatible trees cleared by dataset observer (T-151)")
    }
  )
})

test_that("UpdateActiveTrees does not crash when allTrees cleared with stale nTree (T-292)", {
  # Regression: UpdateAllTrees(list()) clears r$allTrees but does NOT reset
  # r$nTree (the `if (nTrees > 0L)` guard skips it). UpdateActiveTrees() then
  # reaches the else branch, computes r$allTrees[1:old_nTree] = list of NULLs,
  # and WideSample() throws "trees must be a multiPhylo object".
  r <- make_data_state()
  tips <- paste0("t", 1:6)
  trees <- ape::rmtree(5, 6)
  for (i in seq_along(trees)) trees[[i]]$tip.label <- tips

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()

      # Simulate post-search state: 5 trees
      r$allTrees  <- trees
      r$trees     <- trees
      r$nTree     <- 5L
      r$treeRange <- c(1L, 5L)
      session$flushReact()

      # Simulate UpdateAllTrees(list()): clears allTrees but leaves nTree = 5
      r$allTrees <- list()
      session$flushReact()

      expect_no_error(returned$UpdateActiveTrees())
      expect_null(r$trees)
    }
  )
})

test_that("dataset observer clears incompatible trees on dataset switch", {
  # When old trees have different taxa than the new dataset, they must be cleared.
  r <- make_data_state()
  tips_new <- paste0("x", 1:5)  # Different from tree tips

  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = NULL,
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      returned <- session$getReturned()

      old_trees <- ape::rmtree(2, 6)  # 6-taxon trees: tip labels t1..t6
      r$allTrees <- old_trees
      r$trees    <- old_trees

      # Switch to a 5-taxon dataset with completely different names
      r$dataset <- fake_phyDat(tips_new)
      session$flushReact()

      expect_null(r$allTrees,
                  label = "incompatible trees should be cleared on dataset switch")
    }
  )
})

test_that("PrethinIndex() and WideSampleCode() agree", {
  expect_null(PrethinIndex(512, 48, maxTrees = 512))
  expect_null(PrethinIndex(5000, 6000, maxTrees = 512))
  expect_equal(PrethinIndex(10000, 48, maxTrees = 512),
               round(seq(1, 10000, length.out = 512)))
  expect_equal(anyDuplicated(PrethinIndex(513, 48, maxTrees = 512)), 0)
  # Asking for more trees than the cap keeps that many, not the cap
  expect_length(PrethinIndex(10000, 5000, maxTrees = 512), 5000)

  # Small ranges log the unchanged pre-fix expression (download snapshots)
  expect_equal(WideSampleCode("trees", c(77, 125), 48, maxTrees = 512),
               "trees <- WideSample(trees[77:125], 48)")
  expect_equal(WideSampleCode("allTrees", c(1, 125), 48, maxTrees = 512,
                              nAll = 125),
               "trees <- WideSample(allTrees, 48)")
  code <- WideSampleCode("allTrees", c(11, 10010), 48, maxTrees = 512)
  expect_equal(code, paste0("trees <- WideSample(allTrees[11:10010]",
                            "[round(seq(1, 10000, length.out = 512))], 48)"))
  allTrees <- 1:20000
  WideSample <- function(x, n) x
  eval(parse(text = code))
  expect_equal(trees, (11:10010)[PrethinIndex(10000, 48, maxTrees = 512)])
})

# Upload a tree file through input$treeFile, recording notifications and
# logged code.  Large tree sets froze EasyTrees() for minutes with no message:
# WideSample() built a 10 000 x 10 000 distance matrix (2026-11 report).
# `trees` may be a character vector: the lines of a tree file.
upload_trees <- function(trees, maxTrees = 512L, wideSample = NULL,
                         callbacks = stub_callbacks, ...) {
  modEnv <- environment(data_server)
  oldMax <- get("fastSampleAbove", modEnv)
  oldNotification <- get("Notification", modEnv)
  on.exit({
    assign("fastSampleAbove", oldMax, envir = modEnv)
    assign("Notification", oldNotification, envir = modEnv)
    if (exists("WideSample", envir = modEnv, inherits = FALSE)) {
      rm("WideSample", envir = modEnv)
    }
  })
  rec <- new.env()
  rec$notes <- list()
  rec$code <- character(0)
  assign("fastSampleAbove", maxTrees, envir = modEnv)
  assign("Notification", function(ui, ..., type = "default") {
    rec$notes[[length(rec$notes) + 1L]] <- list(text = ui, type = type)
  }, envir = modEnv)
  if (!is.null(wideSample)) {
    assign("WideSample", wideSample, envir = modEnv)
  }
  log_fns <- stub_log_fns
  log_fns$LogCode <- function(...) rec$code <- c(rec$code, ...)

  treeFile <- tempfile(fileext = ".nex")
  on.exit(unlink(treeFile), add = TRUE)
  if (is.character(trees)) {
    writeLines(trees, treeFile)
  } else {
    ape::write.nexus(trees, file = treeFile)
  }

  r <- make_data_state(readTreeFile = NULL, thinningSeed = NULL)
  state <- list(...)
  for (name in names(state)) {
    r[[name]] <- state[[name]]
  }
  rec$r <- r
  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = shiny::MockShinySession$new(),
                callbacks = callbacks, log_fns = log_fns),
    {
      session$setInputs(nTree = 48L)
      session$setInputs(treeFile = data.frame(name = "trees.nex",
                                              datapath = treeFile))
      rec$allTrees <- r$allTrees
      rec$trees <- r$trees
      rec$newTrees <- r$newTrees
      rec$readTreeFile <- r$readTreeFile
    }
  )
  as.list(rec)
}

dotted_trees <- function(nTree) {
  # Punctuated labels as in the reporting MorphoBank matrix
  tips <- c("Cf._Peytoia", "Cricocosmia_n._sp.", "Scolecofurca_",
            "MAOTIANSHANIA_cylindrica", paste0("t", 5:9))
  set.seed(0)
  trees <- ape::rmtree(nTree, length(tips), tip.label = tips)
  for (i in seq_along(trees)) trees[[i]][["edge.length"]] <- NULL
  trees
}

test_that("large uploaded tree sets are thinned from evenly spaced trees", {
  trees <- dotted_trees(60)
  out <- upload_trees(trees, maxTrees = 20L)

  types <- vapply(out$notes, `[[`, "", "type")
  texts <- vapply(out$notes, `[[`, "", "text")
  expect_false("error" %in% types)
  expect_equal(out$readTreeFile, "read.nexus(treeFile)")
  expect_length(out$allTrees, 60)
  expect_setequal(out$allTrees[[1]]$tip.label, trees[[1]]$tip.label)
  # nTree (48) exceeds maxTrees (20), so 48 evenly spaced trees are kept
  expect_length(out$trees, 48)
  keep <- round(seq(1, 60, length.out = 48))
  expect_equal(unname(out$trees), unname(out$allTrees[keep]))
  expect_true(any(grepl("Sampled 48 trees from 48 evenly spaced among 60",
                        texts, fixed = TRUE)))
  expect_true(any(grepl("Loaded 60 trees (48 sampled)", texts, fixed = TRUE)))

  # Logged code reproduces the selection
  logged <- grep("WideSample(", out$code, fixed = TRUE, value = TRUE)
  expect_equal(logged, paste0("trees <- WideSample(allTrees",
                              "[round(seq(1, 60, length.out = 48))], 48)"))
  allTrees <- out$allTrees
  eval(parse(text = logged))
  expect_equal(unname(trees), unname(out$trees))
})

test_that("tree sets within the cap are thinned from every tree", {
  # Stub WideSample(): with 'highs' installed, the real one would run the
  # exact solver (up to 60 s); here we need only what it is given.
  nGiven <- NULL
  out <- upload_trees(dotted_trees(60), maxTrees = 512L,
                      wideSample = function(trees, n) {
                        nGiven <<- length(trees)
                        trees[seq_len(n)]
                      })
  expect_false("error" %in% vapply(out$notes, `[[`, "", "type"))
  expect_equal(nGiven, 60)
  expect_length(out$trees, 48)
  expect_equal(grep("WideSample(", out$code, fixed = TRUE, value = TRUE),
               "trees <- WideSample(allTrees, 48)")
})

test_that("errors processing uploaded trees are shown, not swallowed", {
  out <- upload_trees(dotted_trees(60), maxTrees = 512L,
                      wideSample = function(...) stop("boom"))
  types <- vapply(out$notes, `[[`, "", "type")
  texts <- vapply(out$notes, `[[`, "", "text")
  expect_equal(types, "error")
  expect_match(texts, "Read 60 trees, but could not process them: boom",
               fixed = TRUE)
  # Forgotten, so that a re-upload is not skipped as "unchanged"
  expect_null(out$newTrees)
})

test_that("Loading new data clears notes and hash from the old", {
  matrixLines <- c("t1 0011", "t2 0011", "t3 0101", "t4 1100", "t5 1100")
  tntFile <- tempfile(fileext = ".tnt")
  junkFile <- tempfile(fileext = ".txt")
  on.exit(unlink(c(tntFile, junkFile)))
  writeLines(c("xread", "4 5", matrixLines, ";", "proc /;"), tntFile)
  writeLines("this is not a data file", junkFile)

  modEnv <- environment(data_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv), add = TRUE)
  notes <- character(0)
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)

  r <- make_data_state(readTreeFile = NULL)
  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = shiny::MockShinySession$new(),
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      session$setInputs(nTree = 1L, dataSource = "file")
      session$setInputs(dataSource = "Sun2018")
      expect_gt(length(r$charNotes), 0L)
      sunHash <- r$dataHash
      expect_false(is.null(sunHash))

      session$setInputs(dataSource = "file")
      session$setInputs(dataFile = data.frame(name = "new.tnt",
                                              datapath = tntFile))
      expect_length(r$dataset, 5L)
      expect_null(r$charNotes)
      expect_equal(r$dataHash, rlang::hash(r$dataset))

      session$setInputs(dataFile = data.frame(name = "junk.txt",
                                              datapath = junkFile))
      expect_null(r$dataset)
      expect_null(r$dataHash)
      expect_match(notes[length(notes)], "file: no character matrix found")
    }
  )
})

test_that("Cleared number boxes are tolerated", {
  r <- reactiveValues(
    trees = NULL, allTrees = NULL, treeHash = NULL, newTrees = NULL,
    dataset = NULL, dataHash = NULL, nTree = 5L, treeRange = c(1L, 60L),
    oldNTree = NULL, oldTreeRange = NULL, updatingTrees = TRUE,
    dataFileVisible = FALSE
  )
  shiny::testServer(
    data_server,
    args = list(
      r              = r,
      parent_session = NULL,
      callbacks      = stub_callbacks,
      log_fns        = stub_log_fns
    ),
    {
      session$setInputs(nTree = NA_integer_, treeRange = c(1L, 60L))
      r$allTrees <- structure(rep(list(TreeTools::BalancedTree(8)), 60),
                              class = "multiPhylo")
      # Was "missing value where TRUE/FALSE needed"
      expect_true(UpdateNTree(20L))
      expect_equal(r$nTree, 20L)
      expect_false(UpdateNTree(NA_integer_))

      # A new set of trees is sampled despite the cleared box
      UpdateAllTrees(structure(rep(list(TreeTools::PectinateTree(8)), 50),
                               class = "multiPhylo"))
      expect_equal(r$nTree, 48L)

      expect_equal(SheetStart(NA_integer_), 2L)
      expect_equal(SheetStart(4L), 4L)
    }
  )
})

# Load sheet `sheet` of a spreadsheet, whose taxa are "Sp 1" ... "Sp 5",
# through the module.  Returns the dataset it settles on, the dataset
# obtained by running the code that it logs for the user, and notifications.
upload_excel <- function(sheet, skipCols = 2L,
                         xlFile = test_path("testdata", "taxa.xlsx")) {
  xlFile <- normalizePath(xlFile)
  modEnv <- environment(data_server)
  oldNotification <- get("Notification", modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))
  notes <- character(0)
  assign("Notification", function(ui, ..., type = "default") {
    notes <<- c(notes, setNames(ui, type))
  }, envir = modEnv)
  code <- character(0)
  log_fns <- stub_log_fns
  log_fns$LogCode <- function(...) code <<- c(code, ...)
  log_fns$LastFile <- function(type) basename(xlFile)

  # The module compares the upload with the copy cached in tempdir()
  cached <- file.path(tempdir(), basename(xlFile))
  if (!file.exists(cached)) {
    file.copy(xlFile, cached)
  }
  on.exit(unlink(cached), add = TRUE)

  r <- make_data_state()
  r$dataFileVisible <- TRUE
  dataset <- NULL
  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = shiny::MockShinySession$new(),
                callbacks = stub_callbacks, log_fns = log_fns),
    {
      session$setInputs(dataSource = "file", readxl_sheet = sheet,
                        readxlSkip = 2L, readxlSkipCols = skipCols)
      code <<- notes <<- character(0)
      session$setInputs(dataFile = data.frame(name = basename(xlFile),
                                              datapath = xlFile))
      dataset <<- r$dataset
    }
  )
  logEnv <- new.env()
  oldWd <- setwd(dirname(xlFile))
  on.exit(setwd(oldWd), add = TRUE)
  eval(parse(text = code), logEnv)
  list(dataset = dataset, logged = logEnv$dataset, notes = notes)
}

test_that("Excel imports keep taxon names", {
  skip_if_not_installed("readxl")
  taxa <- paste0("Sp_", 1:5)

  headed <- upload_excel("Headed")
  expect_equal(names(headed$dataset), taxa)
  expect_equal(PhyDatToMatrix(headed$logged), PhyDatToMatrix(headed$dataset))

  # Header cell above the taxon names is empty
  blank <- upload_excel("Blank")
  expect_equal(names(blank$dataset), taxa)
  expect_equal(PhyDatToMatrix(blank$logged), PhyDatToMatrix(blank$dataset))

  # Taxon names are in the second column
  offset <- upload_excel("Offset", skipCols = 3L)
  expect_equal(names(offset$dataset), taxa)
  expect_equal(PhyDatToMatrix(offset$logged), PhyDatToMatrix(offset$dataset))
})

test_that("Blank cells and rows in spreadsheets are tolerated", {
  skip_if_not_installed("readxl")
  gapFile <- test_path("testdata", "gaps.xlsx")
  gaps <- upload_excel("Gaps", xlFile = gapFile)
  # Rows 4 and 7 are blank; "Sp 6" has a name, but no codings
  expect_equal(names(gaps$dataset), paste0("Sp_", 1:6))
  mat <- PhyDatToMatrix(gaps$dataset)
  expect_equal(mat["Sp_2", ], c("0", "1", "?", "1"), ignore_attr = TRUE)
  expect_equal(mat["Sp_6", ], rep("?", 4), ignore_attr = TRUE)
  expect_equal(PhyDatToMatrix(gaps$logged), mat)
  expect_match(gaps$notes[names(gaps$notes) == "warning"],
               "missing data (?) in: Sp 2, Sp 6.", fixed = TRUE)

  # Non-breaking spaces: blank cells of "Sp 2" and "Sp 4", a blank row, and
  # around the name and first coding of "Sp 5"
  spaces <- upload_excel("Spaces", xlFile = gapFile)
  expect_equal(names(spaces$dataset), paste0("Sp_", 1:5))
  mat <- PhyDatToMatrix(spaces$dataset)
  expect_equal(mat["Sp_2", ], c("0", "1", "?", "1"), ignore_attr = TRUE)
  expect_equal(mat["Sp_4", ], c("?", "?", "1", "1"), ignore_attr = TRUE)
  expect_equal(mat["Sp_5", ], c("1", "1", "0", "0"), ignore_attr = TRUE)
  expect_equal(PhyDatToMatrix(spaces$logged), mat)
  expect_match(spaces$notes[names(spaces$notes) == "warning"],
               "missing data (?) in: Sp 2, Sp 4.", fixed = TRUE)

  # No such warning, or extra code, without gaps
  expect_false("warning" %in% names(upload_excel("Headed")$notes))
})

test_that("Reasons that a file cannot be read are given", {
  skip_if_not_installed("readxl")
  Problem <- function(...) {
    upload <- upload_excel(...)
    expect_null(upload$dataset)
    upload$notes[names(upload$notes) == "error"]
  }
  gapFile <- test_path("testdata", "gaps.xlsx")
  expect_match(Problem("Unnamed", xlFile = gapFile),
               "Could not read .*: some rows contain data but no taxon name")
  expect_match(Problem("Repeated", xlFile = gapFile),
               "taxon names are repeated (Sp 1).", fixed = TRUE)
  expect_match(Problem("Notes", xlFile = gapFile), "no characters found")
  expect_match(Problem("Headed", skipCols = 1L),
               "first character column must be 2 or higher")

  notSheet <- tempfile(fileext = ".xlsx")
  on.exit(unlink(notSheet))
  writeLines("Not a spreadsheet", notSheet)
  expect_match(Problem("Sheet 1", xlFile = notSheet),
               "Could not read data from file: .+")
})

test_that("Spreadsheets are recognized if their extension is in capitals", {
  skip_if_not_installed("readxl")
  upperFile <- tempfile(fileext = ".XLSX")
  on.exit(unlink(upperFile))
  file.copy(test_path("testdata", "taxa.xlsx"), upperFile)
  expect_equal(names(upload_excel("Headed", xlFile = upperFile)$dataset),
               paste0("Sp_", 1:5))
})

# Load a Nexus matrix through the module; return the dataset and notifications
upload_nexus <- function(rows, nTax = length(rows)) {
  nexFile <- tempfile(fileext = ".nex")
  modEnv <- environment(data_server)
  oldNotification <- get("Notification", modEnv)
  on.exit({
    unlink(nexFile)
    assign("Notification", oldNotification, envir = modEnv)
  })
  writeLines(c("#NEXUS", "BEGIN DATA;",
               paste0("DIMENSIONS ", if (!is.null(nTax)) paste0("NTAX=", nTax),
                      " NCHAR=4;"),
               "FORMAT DATATYPE=STANDARD MISSING=? GAP=-;",
               "MATRIX", rows, ";", "END;"), nexFile)
  notes <- character(0)
  assign("Notification", function(ui, ..., type = "default") {
    notes <<- c(notes, setNames(ui, type))
  }, envir = modEnv)

  r <- make_data_state()
  r$dataFileVisible <- TRUE
  dataset <- NULL
  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = shiny::MockShinySession$new(),
                callbacks = stub_callbacks, log_fns = stub_log_fns),
    {
      session$setInputs(dataSource = "file")
      notes <<- character(0)
      session$setInputs(dataFile = data.frame(name = "matrix.nex",
                                              datapath = nexFile))
      dataset <<- r$dataset
    }
  )
  list(dataset = dataset, warnings = unname(notes[names(notes) == "warning"]))
}

test_that("Repeated taxa in Nexus files prompt a warning", {
  rows <- c("t1 0101", "t2 0011", "t2 1111", "t3 1110")
  repeated <- upload_nexus(rows)
  expect_equal(names(repeated$dataset), c("t1", "t2", "t3"))
  expect_length(repeated$warnings, 1)
  expect_match(repeated$warnings, "twice|more than once")

  expect_length(upload_nexus(rows[-3])$warnings, 0)
  expect_length(upload_nexus(rows[-3], nTax = NULL)$warnings, 0)
})

test_that("ReadNewick() only reads Newick files", {
  newick_file <- function(...) {
    path <- tempfile(fileext = ".txt")
    withr::defer(unlink(path), envir = parent.frame())
    writeLines(c(...), path)
    path
  }
  bal <- "(a,(b,(c,d)));"
  expect_equal(ReadNewick(newick_file(bal)), ape::read.tree(text = bal))
  expect_length(ReadNewick(newick_file("[&R] (a,(b,(c,d)));", bal)), 2)
  expect_equal(names(ReadNewick(newick_file(paste("tr1", bal),
                                            paste("tr2", bal)))),
               c("tr1", "tr2"))

  # read.tree() of ape 5.8-1 returns meaningless trees from each of these
  expect_error(ReadNewick(newick_file("#NEXUS", "BEGIN TREES;",
                                      paste("TREE a =", bal), "END;")),
               "Not a Newick file")
  expect_error(ReadNewick(newick_file("tread 'tree(s) from TNT'",
                                      "(0 (1 (2 3 )))*", "(0 (2 (1 3 )));",
                                      "proc-;")),
               "Not a Newick file")
  expect_error(ReadNewick(newick_file("xread", "4 2", "t1 01", "t2 00",
                                      "t3 11", "t4 10", ";", "proc /;")),
               "Not a Newick file")
  expect_error(ReadNewick(newick_file("t1 01", "t2 00;")))
})

test_that("Data loaded through the tree box are logged and exported", {
  # Forward slashes, as this path is pasted into code below.  The app itself
  # logs a file name with no directory.
  nexFile <- gsub("\\", "/", tempfile(fileext = ".nex"), fixed = TRUE)
  on.exit(unlink(nexFile))
  writeLines(c("#NEXUS", "BEGIN DATA;", "DIMENSIONS NTAX=4 NCHAR=4;",
               "FORMAT DATATYPE=STANDARD MISSING=? GAP=-;", "MATRIX",
               "t1 0101", "t2 0011", "t3 1111", "t4 1110", ";", "END;"),
             nexFile)
  code <- character(0)
  copied <- NULL
  log_fns <- stub_log_fns
  log_fns$LogCode <- function(...) code <<- c(code, ...)
  log_fns$CacheInput <- function(type, fileName) copied <<- type
  log_fns$LastFile <- function(type) nexFile

  r <- make_data_state(readTreeFile = NULL)
  out <- NULL
  shiny::testServer(
    data_server,
    args = list(r = r, parent_session = shiny::MockShinySession$new(),
                callbacks = stub_callbacks, log_fns = log_fns),
    {
      session$setInputs(treeFile = data.frame(name = "matrix.nex",
                                              datapath = nexFile))
      out <<- list(dataset = r$dataset, file = r$loadedFile,
                   code = r$loadDataCode)
    }
  )
  expect_equal(copied, "data")
  expect_equal(out$file, nexFile)

  logEnv <- new.env()
  eval(parse(text = code), logEnv)
  expect_equal(logEnv$dataset, out$dataset)
  plotEnv <- list2env(list(dataFile = out$file))
  eval(parse(text = out$code), plotEnv)
  expect_equal(plotEnv$dataset, out$dataset)
})

test_that("RemoveSingles() retains the relationships and distances of leaves", {
  Check <- function(text, expected) {
    tree <- ape::read.tree(text = text)
    tidy <- RemoveSingles(tree)
    expect_false(HasSingles(list(tidy)))
    expect_true(all.equal(tidy, ape::read.tree(text = expected)))
    expect_equal(ape::write.tree(tidy), expected)
    # Edges are still in order
    expect_equal(Preorder(tidy)$edge, tidy$edge)
    expect_equal(tidy$Nnode, length(unique(tidy$edge[, 1])))
    if (!is.null(tree$edge.length)) {
      tips <- tree$tip.label
      expect_equal(ape::cophenetic.phylo(tidy)[tips, tips],
                   ape::cophenetic.phylo(tree)[tips, tips])
    }
  }
  # Redundant outer brackets
  Check("(((a,b),(c,d)));", "((a,b),(c,d));")
  Check("((((a,b),c,d)));", "((a,b),c,d);")
  Check("(((a:1,b:2):3,(c:4,d:5):6):7);", "((a:1,b:2):3,(c:4,d:5):6);")
  # Within a tree; above a leaf; and all at once
  Check("((((a,b))),(c,((d))));", "((a,b),(c,d));")
  Check("((a:1,b:2):3,(((c:4):5,d:6):7):8);", "((a:1,b:2):3,(c:9,d:6):15);")
  Check("((((a:1):1,b:2):3,((c:4,d:5):6):1):2);",
        "((a:2,b:2):3,(c:4,d:5):7);")
  # Nothing to remove
  Check("((a,b),(c,d));", "((a,b),(c,d));")
  # A single leaf
  expect_equal(RemoveSingles(ape::read.tree(text = "((a));"))$tip.label, "a")
})

test_that("Trees with single-child nodes are tidied when loaded", {
  newick <- c("(((a,b),(c,(d,e))));", "(((a,b),(c,(d,e))));",
              "((a,b),(d,(c,e)));")
  nexus <- c("#NEXUS", "BEGIN TREES;", "TRANSLATE", "1 a,", "2 b,", "3 c,",
             "4 d,", "5 e;", "TREE one = [&R] (((1,2),(3,(4,5))));",
             "TREE two = [&R] (((1,2),(3,(4,5))));",
             "TREE three = [&R] ((1,2),(4,(3,5)));", "END;")
  for (input in list(newick, nexus, newick[[1]])) {
    out <- upload_trees(input)
    nTree <- if (length(input) == 1) 1 else 3
    expect_length(out$allTrees, nTree)
    expect_false(any(HasSingles(out$allTrees)))
    # Without tidying, this crashes R if TreeTools <= 2.5.0
    expect_equal(NSplits(Consensus(out$allTrees)), if (nTree == 1) 2 else 1)
    expect_false("error" %in% vapply(out$notes, `[[`, "", "type"))

    # The logged code does the same
    logEnv <- new.env(parent = globalenv())
    treeFile <- tempfile()
    writeLines(input, treeFile)
    code <- sub("^treeFile <- .*$", "", out$code)
    logEnv$treeFile <- treeFile
    eval(parse(text = code), logEnv)
    expect_false(any(HasSingles(logEnv$allTrees)))
    expect_length(logEnv$allTrees, nTree)
    for (i in seq_len(nTree)) {
      expect_true(all.equal(logEnv$allTrees[[i]], out$allTrees[[i]]))
    }
    unlink(treeFile)
  }

  # Usual case: no extra code
  usual <- upload_trees(c("((a,b),(c,d));", "((a,c),(b,d));"))
  expect_false(any(grepl("RemoveSingles", usual$code)))
})

test_that("Search results aren't added to trees loaded from a file", {
  shown <- integer(0)
  RecordHits <- function() {
    shown <<- c(shown, get("r", parent.frame())$searchTotalHits)
  }
  # If bestSearchScore is retained, a search that equals it keeps loaded trees
  out <- upload_trees(c("((a,b),(c,d));", "(a,b,c,d);"),
                      bestSearchScore = 12, searchTotalHits = 3L,
                      searchTotalReps = 5L, searchCount = 2L,
                      callbacks = replace(stub_callbacks, "DisplayTreeScores",
                                          list(RecordHits)))
  # The counts are displayed after they are reset
  expect_equal(shown[length(shown)], 0L)
  shiny::isolate({
    expect_length(out$r$allTrees, 2)
    expect_null(out$r$bestSearchScore)
    expect_equal(out$r$searchTotalHits, 0L)
    expect_equal(out$r$searchTotalReps, 0L)
    expect_equal(out$r$searchCount, 0L)
    expect_equal(out$r$treeLoads, 1L)
  })

  # A file that can't be read leaves the search results as they were
  out <- upload_trees("Not a tree", bestSearchScore = 12)
  expect_equal(shiny::isolate(out$r$bestSearchScore), 12)
})

test_that("Redundant brackets do not affect whether trees count as resolved", {
  # NSplits() counts an extra split in "(((a,b),(c,d)));" (TreeTools 2.5.0).
  # mod_consensus.R compares it with that of a resolved tree.
  loaded <- upload_trees(c("(((a,b),(c,(d,e))));", "(((a,b),(c,d,e)));"))
  expect_equal(NSplits(loaded$allTrees), c(2, 1), ignore_attr = TRUE)
  consEnv <- new.env(parent = globalenv())
  sys.source("../../server/mod_consensus.R", consEnv)
  expect_equal(consEnv$IsResolved(loaded$allTrees), c(TRUE, FALSE))
})

test_that("Trees with fewer than three leaves are refused", {
  nexus <- c("#NEXUS", "BEGIN TREES;", "TREE a = [&R] (a,b);",
             "TREE b = [&R] (a,b);", "END;")
  for (input in list(c("(a,b);", "(a,b);"), "((a,b));", nexus,
                     c("(a,b,c);", "(a,b);"))) {
    out <- upload_trees(input)
    expect_null(out$allTrees)
    expect_match(vapply(out$notes, `[[`, "", "text"), "three or more leaves")
    expect_length(out$code, 0)
  }
  expect_length(upload_trees(c("(a,b,c);", "((a,b),c);"))$allTrees, 2)
})

test_that("Leaf names from tree files are marked as UTF-8", {
  skip_if_not(l10n_info()$`UTF-8`)
  taxa <- c("caf\u00e9", "Zo\u00eb", "\u00fcber", "plain")
  input <- c("((caf\u00e9,Zo\u00eb),(\u00fcber,plain));",
             "((caf\u00e9,plain),(\u00fcber,Zo\u00eb));")
  out <- upload_trees(input)
  expect_length(out$allTrees, 2)
  for (tree in out$allTrees) {
    expect_equal(as.character(tree$tip.label), taxa)
    # fmatch() distinguishes encodings; dataset names are marked
    # paste0(): fmatch() attaches a hash table to its second argument
    expect_equal(fastmatch::fmatch(tree$tip.label, paste0(taxa)), 1:4)
  }
  expect_match(out$code, "enc2utf8", all = FALSE)
  logEnv <- new.env(parent = globalenv())
  logEnv$treeFile <- tempfile()
  on.exit(unlink(logEnv$treeFile))
  writeLines(input, logEnv$treeFile)
  eval(parse(text = sub("^treeFile <- .*$", "", out$code)), logEnv)
  expect_equal(Encoding(logEnv$allTrees[[2]]$tip.label),
               Encoding(out$allTrees[[2]]$tip.label)[
                 match(logEnv$allTrees[[2]]$tip.label, taxa)])
})

test_that("Trees from TNT files are matched to taxa", {
  matrixFile <- tempfile(fileext = ".tnt")
  on.exit(unlink(matrixFile))
  writeLines(c("xread", "3 4", "one 001", "two 011", "three 110", "four 100",
               ";", "proc-;"), matrixFile)
  Tread <- function(comment = "tree(s) from TNT") {
    c(paste0("tread '", comment, "'"), "(0 (1 (2 3 )))*", "(0 (2 (1 3 )));",
      "proc-;")
  }
  dataset <- MatrixToPhyDat(matrix(
    c(0, 0, 1, 1), 4, dimnames = list(c("w", "x", "y", "z"), NULL)))
  linked <- Tread(paste("tree(s) from TNT, for data in", matrixFile))
  Texts <- function(out) vapply(out$notes, `[[`, "", "text")

  # Names come from the dataset, whether or not the file names its source
  for (input in list(linked, Tread())) {
    out <- upload_trees(input, dataset = dataset)
    expect_length(out$allTrees, 2)
    expect_setequal(out$allTrees[[1]]$tip.label, names(dataset))
    expect_match(out$readTreeFile, "TipLabels(dataset)", fixed = TRUE)
    expect_match(Texts(out), "Inferring tip labels", all = FALSE)

    # Dataset needed
    out <- upload_trees(input)
    expect_null(out$allTrees)
    expect_match(Texts(out), "first load the corresponding dataset")
  }

  # Names in the same file take precedence
  out <- upload_trees(c(readLines(matrixFile)[1:7], linked), dataset = dataset)
  expect_setequal(out$allTrees[[1]]$tip.label, c("one", "two", "three", "four"))
  expect_equal(out$readTreeFile, "ReadTntTree(treeFile)")

  # Named leaves
  out <- upload_trees(c("tread", "(a (b (c d )))*", "(a (c (b d )));", "proc-;"),
                      dataset = dataset)
  expect_setequal(out$allTrees[[1]]$tip.label, letters[1:4])
  expect_equal(out$readTreeFile, "ReadTntTree(treeFile)")

  # Neither
  expect_equal(Texts(upload_trees("Not a tree")),
               "Trees not in a recognized format")
})
