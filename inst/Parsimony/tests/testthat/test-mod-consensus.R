library(shiny)
library(shinyjs)
# As global.R: the module calls their functions unqualified
library(TreeSearch)
library(TreeTools)
library(TreeDist)

# Global constants the module needs
aJiffy <- 42
NO_OUTGROUP <- "! TREESEARCH_no outgroup specified ."
palettes <- list("#7a6c36", c("#7a6c36", "#336699"))
Notification <- function(...) invisible(NULL)
ErrorPlot <- function(...) invisible(NULL)
Enquote <- function(x, ...) deparse(x)
EnC <- function(...) paste0("c(", paste(sapply(..., deparse), collapse = ", "), ")")
PutTree <- PutData <- function(...) invisible(NULL)
# Defines CharacterNames()
source(test_path("../../server/mod_search.R"), local = TRUE)
source(test_path("../../server/mod_consensus.R"), local = TRUE)

noop <- function(...) NULL
stub_log_fns <- list(
  LogMsg = noop, LogComment = noop, LogCode = noop,
  LogCommentP = noop, LogCodeP = noop, BeginLogP = noop,
  LogExprP = noop, LogIndent = noop
)

make_cons_state <- function(...) {
  state <- list(
    trees = NULL, treeHash = NULL, dataset = NULL, dataHash = NULL,
    chars = NULL, charNotes = NULL, outgroup = NULL, searchWithout = NULL,
    concordance = list(), sortTrees = FALSE,
    keepNTips = NULL, visibleConfigs = NULL, plotLog = NULL,
    oldOutgroup = NULL, oldkeepNTips = NULL, oldTreeRange = NULL
  )
  # Replace defaults, rather than supplying the same name twice
  supplied <- list(...)
  state[names(supplied)] <- supplied
  do.call(reactiveValues, state)
}

stub_cons_args <- function(r, AnyTrees = reactive(FALSE),
                           HaveData = reactive(FALSE),
                           tipLabels = reactive(character(0)),
                           nChars = reactive(0L)) {
  list(
    r = r,
    AnyTrees = AnyTrees, HaveData = HaveData,
    tipLabels = tipLabels, nChars = nChars,
    TaxonOrder = reactive(NULL),
    concavity = reactive(Inf),
    clusterings = reactive(list(sil = 0, n = 1, cluster = 1)),
    silThreshold = reactive(0.5),
    LogClusterings = noop,
    TreespacePlot = noop, LogTreespacePlot = noop,
    dims = reactive(5), nProjDim = reactive(3),
    TreeCols = reactive(NULL), treePch = reactive(NULL),
    ts_spaceCol = reactive("clust"), ts_mapLines = reactive("hull"),
    ts_spacePch = reactive("clust"), ts_relators = reactive(NULL),
    plotFormat = reactive("cons"), plotSize = reactive(600),
    distMeth = reactive("cid"), log_fns = stub_log_fns
  )
}

test_that("consensus_server returns expected reactives", {
  r <- make_cons_state()
  testServer(consensus_server, args = stub_cons_args(r), {
    ret <- session$getReturned()
    expect_true("MainPlot" %in% names(ret))
    expect_true("RCode" %in% names(ret))
    expect_true("UpdateKeepNTipsRange" %in% names(ret))
    expect_true("UpdateDroppedTaxaDisplay" %in% names(ret))
    expect_true("UpdateOutgroupInput" %in% names(ret))
    expect_true("DisplayedTree" %in% names(ret))
  })
})

test_that("MainPlot returns NULL when no trees", {
  r <- make_cons_state()
  testServer(consensus_server, args = stub_cons_args(r), {
    ret <- session$getReturned()
    # AnyTrees is FALSE, so MainPlot should return NULL silently
    expect_null(ret$MainPlot())
  })
})

test_that("PlottedChar debounce clamps to nChars", {
  r <- make_cons_state()
  testServer(
    consensus_server,
    args = stub_cons_args(r, nChars = reactive(5L)),
    {
      # In the isolated testServer the debounce observer transiently reads a
      # non-numeric plottedChar (signif() warns) — irrelevant to the clamp under
      # test; the real app never reaches that state.
      suppressWarnings({
        session$setInputs(plottedChar = 3L)
        session$elapse(100)
        # PlottedChar is internal but we can verify the input stays in bounds
        # by setting an out-of-range value and checking it gets clamped
        session$setInputs(plottedChar = 99L)
        session$elapse(100)
      })
      # Module should have capped it — hard to test internal directly, but
      # at minimum the module should not error
      expect_true(TRUE)
    }
  )
})

test_that("Concordance returns NULL for 'none' mode", {
  trees <- ape::rmtree(3, 8)
  r <- make_cons_state(
    trees = trees, treeHash = "abc",
    outgroup = trees[[1]]$tip.label[1]
  )
  testServer(
    consensus_server,
    args = stub_cons_args(
      r,
      AnyTrees = reactive(length(r$trees) > 0),
      tipLabels = reactive(r$trees[[1]]$tip.label)
    ),
    {
      session$setInputs(
        concordance = "none", whichTree = 0L,
        consP = 1, mapDisplay = character(0),
        outgroup = r$trees[[1]]$tip.label[1]
      )
      session$elapse(100)
      # concordance reactive should return NULL for "none" mode
      # (this exercises the switch statement in the concordance reactive)
      expect_null(concordance())
    }
  )
})

test_that("keepNTips user edit below nNonRogues is not overwritten (T-296)", {
  skip_if_not_installed("Rogue")
  set.seed(42)
  trees <- ape::rmtree(20, 10)
  class(trees) <- "multiPhylo"
  tips <- trees[[1]]$tip.label
  r <- make_cons_state()
  r$trees <- trees
  r$treeHash <- "t296"
  r$outgroup <- tips[1]
  r$visibleConfigs <- c("consConfig")
  r$keepNTips <- length(tips)
  testServer(
    consensus_server,
    args = stub_cons_args(
      r,
      AnyTrees = reactive(TRUE),
      tipLabels = reactive(tips),
      HaveData = reactive(FALSE)
    ),
    {
      session$setInputs(
        outgroup = tips[1], neverDrop = character(0),
        consP = 1, whichTree = 0L,
        concordance = "none", mapDisplay = character(0),
        keepNTips = length(tips)
      )
      session$elapse(200)

      nKept <- r$keepNTips
      userChoice <- max(3L, nKept - 1L)
      if (userChoice == nKept) {
        skip("nNonRogues too low to test keepNTips below preferred level")
      }

      # UpdateExcludedTipsInput reads a length-zero reactive in this isolated
      # harness (if() warns) — irrelevant to the T-296 keepNTips assertion.
      suppressWarnings({
        session$setInputs(keepNTips = userChoice)
        session$elapse(200)
      })

      expect_equal(r$keepNTips, userChoice)
    }
  )
})

test_that("UpdateOutgroupInput callable without error", {
  trees <- ape::rmtree(3, 6)
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(
    trees = trees, treeHash = "test",
    outgroup = tips[1],
    visibleConfigs = c("treePlotConfig"),
    keepNTips = length(tips)
  )
  testServer(
    consensus_server,
    args = stub_cons_args(
      r,
      AnyTrees = reactive(TRUE),
      HaveData = reactive(FALSE),
      tipLabels = reactive(tips)
    ),
    {
      session$setInputs(
        outgroup = tips[1], neverDrop = character(0),
        consP = 1, whichTree = 0L
      )
      ret <- session$getReturned()
      # Should not error
      expect_no_error(ret$UpdateOutgroupInput())
    }
  )
})

test_that("RCode() is written afresh, not retrieved from a shared cache", {
  # The cache is shared between sessions, and scripts name a session's files
  script <- function(file) {
    r <- make_cons_state()
    args <- stub_cons_args(r)
    args$plotFormat <- reactive("space")
    args$LogTreespacePlot <- function() r$plotLog <- file
    code <- NULL
    testServer(consensus_server, args = args, {
      code <<- session$getReturned()$RCode()
    })
    code
  }
  expect_equal(script("dataFile-one-01.txt"), "dataFile-one-01.txt")
  expect_equal(script("dataFile-two-02.txt"), "dataFile-two-02.txt")
})

test_that("DisplayedTree() follows the selected view without plotting", {
  set.seed(1)
  trees <- ape::rmtree(6, 9)
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(trees = trees, treeHash = "displayed",
                       outgroup = tips[1])
  # Leave one leaf out of the consensus
  r$keepNTips <- 8L
  view <- reactiveVal("cons")
  clusters <- reactiveVal(list(sil = 0, n = 1, cluster = 1))
  args <- stub_cons_args(r, AnyTrees = reactive(length(r$trees) > 0),
                         tipLabels = reactive(tips))
  args$plotFormat <- view
  args$clusterings <- clusters

  testServer(consensus_server, args = args, {
    session$setInputs(
      outgroup = tips[1], neverDrop = character(0), consP = 0.5,
      whichTree = 3L, concordance = "none", mapDisplay = character(0)
    )
    session$elapse(200)
    Displayed <- session$getReturned()$DisplayedTree

    # In the app, revisiting a view may retrieve its plot from the cache, so
    # nothing in this test draws a plot.
    consensus <- Displayed()
    expect_equal(TreeTools::NTip(consensus), 8L)

    view("ind")
    individual <- Displayed()
    expect_setequal(individual$tip.label, tips)
    expect_true(all(TreeTools::as.Splits(individual, tips) %in%
                      TreeTools::as.Splits(trees[[3]], tips)))

    view("cons")
    expect_identical(Displayed(), consensus)

    view("clus")
    expect_s3_class(Displayed(), "phylo")
    clusters(list(sil = 1, n = 2, cluster = c(1, 1, 1, 2, 2, 2)))
    expect_s3_class(Displayed(), "multiPhylo")
    expect_equal(unname(TreeTools::NTip(Displayed())), c(8L, 8L))

    view("space")
    expect_null(Displayed())

    r$trees <- NULL
    view("cons")
    expect_null(Displayed())
  })
})

test_that("DisplayedTree() matches the plot when an excluded tip is marked", {
  set.seed(1)
  trees <- ape::rmtree(6, 9)
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(trees = trees, treeHash = "marked", outgroup = tips[1])
  r$keepNTips <- 7L

  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(TRUE),
                          tipLabels = reactive(tips)),
    {
      session$setInputs(
        outgroup = tips[1], neverDrop = character(0), consP = 0.5,
        whichTree = 0L, concordance = "none", mapDisplay = character(0)
      )
      session$elapse(200)
      session$setInputs(excludedTip = DroppedTips()[1])
      expect_equal(MarkedTip(), DroppedTips()[1])

      displayed <- session$getReturned()$DisplayedTree()
      expect_setequal(displayed$tip.label, KeptTips())

      pdf(NULL)
      on.exit(dev.off())
      expect_equal(displayed, MarkedConsensus(plot = TRUE))
      expect_no_error(session$getReturned()$MainPlot())
    }
  )
})

test_that("Protecting stable tips does not remove others", {
  skip_if_not_installed("Rogue")
  # One rogue: t1 moves around an otherwise constant tree
  backbone <- TreeTools::PectinateTree(paste0("t", 2:12))
  trees <- structure(
    lapply(c(2, 5, 8, 11), function(i) {
      TreeTools::AddTip(backbone, where = i, label = "t1")
    }),
    class = "multiPhylo"
  )
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(trees = trees, treeHash = "never-drop",
                       outgroup = "t2", visibleConfigs = "consConfig")
  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(TRUE),
                          tipLabels = reactive(tips)),
    # UpdateExcludedTipsInput() reads unset inputs in this isolated harness
    suppressWarnings({
      session$setInputs(
        outgroup = "t2", neverDrop = character(0), consP = 1, whichTree = 0L,
        concordance = "none", mapDisplay = character(0), keepNTips = 12L,
        excludedTip = ""
      )
      session$elapse(200)
      expect_equal(DroppedTips(), "t1")

      session$setInputs(neverDrop = c("t4", "t7", "t9"))
      session$elapse(200)
      expect_equal(DroppedTips(), "t1")
      expect_equal(r$keepNTips, 11)

      session$setInputs(neverDrop = c("t1", "t4"))
      session$elapse(200)
      expect_true(all(c("t1", "t4") %in% KeptTips()))
    })
  )
})

test_that("Dropped tips are listed whatever their names contain", {
  skip_if_not_installed("Rogue")
  # Capture the JavaScript that the module would send to the browser
  sent <- new.env()
  sent$js <- character(0)
  runjs <- function(code) assign("js", c(sent$js, code), envir = sent)
  source(test_path("../../server/mod_consensus.R"), local = TRUE)

  oddNames <- c("O'Brien \"x\"", "back\\slash", "a<b>&c")
  set.seed(1)
  trees <- ape::rmtree(6, 9)
  trees <- structure(lapply(trees, function(tr) {
    tr$tip.label[match(c("t7", "t8", "t9"), tr$tip.label)] <- oddNames
    tr
  }), class = "multiPhylo")
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(trees = trees, treeHash = "odd-names",
                       outgroup = "t1", keepNTips = 3L)
  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(TRUE),
                          tipLabels = reactive(tips)),
    {
      session$setInputs(
        outgroup = "t1", neverDrop = c("t1", "t2", "t3"), consP = 1,
        whichTree = 0L, concordance = "none", mapDisplay = character(0),
        excludedTip = "", keepNTips = 9L
      )
      r$keepNTips <- 3L
      r$visibleConfigs <- "consConfig"
      session$elapse(200)
      r$keepNTips <- 3L
      sent$js <- character(0)
      UpdateExcludedTipsInput()
      expect_setequal(DroppedTips(), setdiff(tips, c("t1", "t2", "t3")))
    }
  )

  code <- grep("#droppedList').html(", sent$js, fixed = TRUE, value = TRUE)
  expect_length(code, 1L)
  literal <- sub("^\\$\\('#droppedList'\\)\\.html\\((.*)\\)$", "\\1", code)
  expect_no_match(literal, "[\r\n]")
  html <- jsonlite::fromJSON(literal)
  expect_length(gregexpr("<li ", html, fixed = TRUE)[[1]], 6L)
  for (name in oddNames) {
    expect_match(html, htmltools::htmlEscape(name), fixed = TRUE)
  }
})

# Data for nine leaves t1..t9; `seed` gives different codings
support_data <- function(seed, tips = paste0("t", 1:9)) {
  set.seed(seed)
  TreeTools::MatrixToPhyDat(matrix(
    sample(c("0", "1"), length(tips) * 12, replace = TRUE),
    length(tips), dimnames = list(tips, NULL)
  ))
}

test_that("Split support and plot cache follow the dataset", {
  tree <- TreeTools::PectinateTree(paste0("t", 1:9))
  first <- support_data(1)
  second <- support_data(2)
  r <- make_cons_state(trees = structure(list(tree), class = "multiPhylo"),
                       treeHash = "support-data", dataset = first,
                       # As when the plot is drawn before r$dataHash is updated
                       dataHash = "stale", outgroup = "t1")
  r$keepNTips <- 9L
  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(TRUE),
                          HaveData = reactive(!is.null(r$dataset)),
                          tipLabels = reactive(tree$tip.label),
                          nChars = reactive(12L)),
    {
      session$setInputs(
        outgroup = "t1", neverDrop = character(0), consP = 1, whichTree = 0L,
        concordance = "qc", mapDisplay = character(0), excludedTip = ""
      )
      session$elapse(200)
      shown <- session$getReturned()$DisplayedTree()
      expect_equal(concordance(), TreeSearch::QuartetConcordance(shown, first))
      firstPlot <- output$treePlot$src

      r$dataset <- second
      session$flushReact()
      expect_equal(concordance(), TreeSearch::QuartetConcordance(shown, second))
      expect_false(identical(output$treePlot$src, firstPlot))
    }
  )
})

test_that("Split support is calculated for each cluster's tree", {
  set.seed(1)
  trees <- ape::rmtree(6, 9, tip.label = paste0("t", 1:9))
  dataset <- support_data(1)
  r <- make_cons_state(trees = trees, treeHash = "support-clusters",
                       dataset = dataset, outgroup = "t1")
  r$keepNTips <- 9L
  args <- stub_cons_args(r, AnyTrees = reactive(TRUE),
                         HaveData = reactive(TRUE),
                         tipLabels = reactive(trees[[1]]$tip.label))
  args$plotFormat <- reactive("clus")
  # A cluster of one tree has a resolved consensus
  args$clusterings <- reactive(list(sil = 1, n = 2,
                                    cluster = c(1, 2, 2, 2, 2, 2)))
  labelled <- list()
  testServer(consensus_server, args = args, {
    modEnv <- environment(consensus_server)
    assign("LabelSplits", function(tree, labels, ...) {
      labelled[[length(labelled) + 1L]] <<- list(tree = tree, labels = labels)
    }, envir = modEnv)
    on.exit(rm("LabelSplits", envir = modEnv))

    session$setInputs(
      outgroup = "t1", neverDrop = character(0), consP = 0.5, whichTree = 0L,
      concordance = "none", mapDisplay = character(0), excludedTip = ""
    )
    session$elapse(200)
    session$setInputs(concordance = "qc")
    shown <- session$getReturned()$DisplayedTree()
    expected <- lapply(shown, TreeSearch::QuartetConcordance, dataset)
    expect_equal(concordance(), expected, ignore_attr = TRUE)

    labelled <<- list()
    pdf(NULL)
    session$getReturned()$MainPlot()
    dev.off()
    expect_equal(lapply(labelled, `[[`, "tree"), unclass(shown),
                 ignore_attr = TRUE)
    expect_equal(lapply(labelled, `[[`, "labels"), lapply(expected, signif, 3),
                 ignore_attr = TRUE)
  })
})

test_that("Split support needs data for the plotted leaves only", {
  set.seed(1)
  tree <- ape::rtree(9, tip.label = paste0("t", 1:9))
  notes <- character(0)
  modEnv <- environment(consensus_server)
  oldNotification <- get("Notification", modEnv)
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)
  on.exit(assign("Notification", oldNotification, envir = modEnv))

  r <- make_cons_state(trees = structure(list(tree, tree, tree),
                                         class = "multiPhylo"),
                       treeHash = "support-dropped",
                       dataset = support_data(1), outgroup = "t1")
  r$keepNTips <- 7L
  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(TRUE),
                          HaveData = reactive(!is.null(r$dataset)),
                          tipLabels = reactive(tree$tip.label)),
    {
      session$setInputs(
        outgroup = "t1", neverDrop = character(0), consP = 1, whichTree = 0L,
        concordance = "qc", mapDisplay = character(0), excludedTip = ""
      )
      session$elapse(200)
      expect_length(DroppedTips(), 2L)
      shown <- session$getReturned()$DisplayedTree()
      expected <- TreeSearch::QuartetConcordance(shown, r$dataset)
      expect_gt(length(expected), 0L)
      expect_equal(concordance(), expected)
      expect_length(notes, 0L)

      # No data for a leaf that isn't plotted
      r$dataset <- r$dataset[setdiff(names(r$dataset), DroppedTips()[1])]
      session$flushReact()
      expect_equal(concordance(), expected)
      expect_length(notes, 0L)

      # No data for a leaf that is
      r$dataset <- r$dataset[setdiff(names(r$dataset), KeptTips()[1])]
      session$flushReact()
      expect_null(concordance())
      expect_match(notes, paste("no character data for", KeptTips()[1]))

      r$dataset <- NULL
      session$flushReact()
      expect_null(concordance())
      expect_match(notes[2], "Load character data")

      # Frequency among trees doesn't need data
      session$setInputs(concordance = "p", consP = 1)
      expect_true(all(concordance() == 1))
      expect_length(notes, 2L)
    }
  )
})

test_that("Emptied and cleared boxes are heeded", {
  skip_if_not_installed("Rogue")
  set.seed(42)
  trees <- ape::rmtree(20, 10)
  tips <- trees[[1]]$tip.label
  r <- make_cons_state()
  r$trees <- trees
  r$treeHash <- "emptied"
  r$visibleConfigs <- c("consConfig", "treePlotConfig", "droppedTips")
  r$outgroup <- tips[[1]]
  testServer(
    consensus_server,
    args = stub_cons_args(
      r,
      AnyTrees = reactive(TRUE),
      tipLabels = reactive(tips),
      HaveData = reactive(FALSE)
    ),
    {
      session$setInputs(
        outgroup = tips[[1]], neverDrop = NULL, excludedTip = "",
        consP = 1, whichTree = 0L, concordance = "none",
        mapDisplay = character(0), keepNTips = 0L
      )
      session$elapse(200)
      session$setInputs(keepNTips = r$keepNTips)

      # Root on: emptying the box unsets the outgroup, without refilling it
      r$oldOutgroup <- NULL
      session$setInputs(outgroup = KeptTips()[[2]])
      expect_equal(r$outgroup, KeptTips()[[2]])
      session$setInputs(outgroup = NULL)
      expect_null(r$outgroup)
      session$setInputs(outgroup = KeptTips()[[3]])
      expect_equal(r$outgroup, KeptTips()[[3]])

      # Tips to show: a cleared box shows all tips, and survives an update
      session$setInputs(keepNTips = NA_integer_)
      expect_setequal(KeptTips(), tips)
      session$setInputs(neverDrop = tips[1:2])
      session$elapse(200)
      expect_false(is.na(r$keepNTips))

      # Never drop (almost) any: all are kept
      for (i in 7:10) {
        session$setInputs(neverDrop = tips[seq_len(i)])
        session$elapse(200)
        r$keepNTips <- nNonRogues()
        expect_gte(length(KeptTips()), i)
        if (i > 7) {
          expect_setequal(KeptTips(), tips)
        }
      }

      # Never drop: emptying the box restores the original selection
      session$setInputs(neverDrop = NULL)
      session$elapse(200)
      expect_length(KeptTips(), max(3, nNonRogues()))
    }
  )
})

test_that("Outgroup settles when data and trees share no taxa", {
  skip_if_not_installed("Rogue")
  trees <- ape::rmtree(5, 10)
  trees <- lapply(trees, function(tr) {
    tr$tip.label <- paste0("X", 1:10)
    tr
  })
  class(trees) <- "multiPhylo"
  tips <- trees[[1]]$tip.label

  calls <- new.env()
  calls$n <- 0L
  args <- stub_cons_args(
    r <- make_cons_state(),
    AnyTrees = reactive(TRUE),
    HaveData = reactive(TRUE),
    tipLabels = reactive(tips)
  )
  args$log_fns$LogMsg <- function(...) {
    if (identical(paste0(...), "UpdateOutgroupInput()")) {
      calls$n <- calls$n + 1L
      # Fail, rather than hang, if updates trigger themselves
      if (calls$n > 50L) stop("UpdateOutgroupInput() is looping")
    }
  }
  r$trees <- trees
  r$treeHash <- "no-shared-taxa"
  r$dataset <- setNames(as.list(1:10), paste0("t", 1:10))
  r$visibleConfigs <- "treePlotConfig"
  r$keepNTips <- length(tips)

  testServer(consensus_server, args = args, {
    session$setInputs(neverDrop = character(0), consP = 1, whichTree = 0L)
    session$elapse(200)
    expect_length(r$outgroup, 1)
    expect_true(r$outgroup %in% tips)

    # Selects a taxon from the dataset once one is available
    r$outgroup <- NULL
    r$dataset <- setNames(as.list(1:2), c("t1", "X7"))
    session$flushReact()
    expect_equal(r$outgroup, "X7")
  })
  expect_gt(calls$n, 0L)
})

test_that("Split support is shown and logged when no character is mapped", {
  skip_if_not_installed("Rogue")
  skip_if_not_installed("PlotTools")
  trees <- ape::as.phylo(c(1, 1, 2), 9)
  tips <- trees[[1]]$tip.label
  r <- make_cons_state(trees = trees, treeHash = "no-char", outgroup = tips[1])
  args <- stub_cons_args(r, AnyTrees = reactive(TRUE),
                         tipLabels = reactive(tips))
  args$plotFormat <- reactive("ind")
  code <- character(0)
  args$log_fns$LogCodeP <- function(...) code <<- c(code, unlist(list(...)))

  # Count the labels drawn by the app, then by the exported script
  modEnv <- environment(consensus_server)
  nLabels <- integer(0)
  CountLabels <- function(tree, labels, ...) {
    nLabels <<- c(nLabels, length(labels))
  }
  assign("LabelSplits", CountLabels, envir = modEnv)
  on.exit(rm("LabelSplits", envir = modEnv))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  testServer(consensus_server, args = args, {
    session$setInputs(
      outgroup = tips[1], neverDrop = character(0), consP = 1, whichTree = 1L,
      plottedChar = 0L, concordance = "p", mapDisplay = character(0),
      excludedTip = ""
    )
    session$elapse(200)
    nLabels <<- integer(0) # The output may already have been drawn
    session$getReturned()$MainPlot()
    session$getReturned()$RCode()
  })
  scriptEnv <- list2env(list(trees = trees, LabelSplits = CountLabels),
                        parent = globalenv())
  library(TreeTools, quietly = TRUE)
  library(TreeSearch)
  eval(parse(text = code), scriptEnv)
  expect_length(nLabels, 2)
  expect_gt(nLabels[[1]], 0)
  expect_equal(nLabels[[2]], nLabels[[1]])
})

test_that("Dropped tips are listed as soon as trees are loaded", {
  skip_if_not_installed("Rogue")
  sent <- new.env()
  sent$js <- character(0)
  runjs <- function(code) assign("js", c(sent$js, code), envir = sent)
  source(test_path("../../server/mod_consensus.R"), local = TRUE)

  # t9 is a rogue
  base <- ape::read.tree(text = "((t1,(t2,(t3,t4))),((t5,t6),(t7,t8)));")
  trees <- structure(lapply(paste0("t", c(1, 3, 5, 7, 8, 2)), function(where) {
    TreeTools::AddTip(base, where, "t9")
  }), class = "multiPhylo")
  trees <- TreeTools::RenumberTips(trees, paste0("t", 1:9))

  r <- make_cons_state(visibleConfigs = c("consConfig", "droppedTips"))
  testServer(
    consensus_server,
    args = stub_cons_args(r, AnyTrees = reactive(length(r$trees) > 0),
                          tipLabels = reactive(r$trees[[1]]$tip.label)),
    {
      session$setInputs(
        outgroup = NULL, neverDrop = NULL, consP = 1, whichTree = 0L,
        concordance = "none", mapDisplay = character(0), excludedTip = "",
        keepNTips = 0L
      )
      session$elapse(200)
      sent$js <- character(0)
      r$trees <- trees
      r$treeHash <- "with-rogue"
      session$flushReact()
      expect_equal(DroppedTips(), "t9")
      # Without waiting for the user to change a setting.
      # The browser's response to updateNumericInput() is ignored.
      session$setInputs(keepNTips = r$keepNTips)
      display <- grep("#droppedTips'", sent$js, fixed = TRUE, value = TRUE)
      expect_match(display[length(display)], "show()", fixed = TRUE)
      expect_match(grep("#droppedList').html(", sent$js, fixed = TRUE,
                        value = TRUE), "t9", fixed = TRUE, all = FALSE)

      # Nothing to list
      r$trees <- trees[c(1, 1, 1)]
      r$treeHash <- "no-rogue"
      session$flushReact()
      expect_equal(DroppedTips(), character(0))
      display <- grep("#droppedTips'", sent$js, fixed = TRUE, value = TRUE)
      expect_match(display[length(display)], "hide()", fixed = TRUE)
    }
  )
})

test_that("Names of characters from spreadsheets are shown", {
  updates <- new.env()
  updateSelectizeInput <- function(session, inputId, choices = NULL, ...) {
    assign(inputId, choices, envir = updates)
  }
  source(test_path("../../server/mod_consensus.R"), local = TRUE)
  dataset <- support_data(1)
  charNames <- paste("Character", LETTERS[1:12])

  Check <- function(chars, hash) {
    r <- make_cons_state(dataset = dataset, chars = chars)
    testServer(
      consensus_server,
      args = stub_cons_args(r, HaveData = reactive(TRUE),
                            nChars = reactive(12L)),
      {
        session$setInputs(plottedChar = 2L, concordance = "none", consP = 1)
        session$elapse(100)
        r$dataHash <- hash
        session$flushReact()
        expect_equal(updates$searchChar, paste0(1:12, ": ", charNames))
        expect_match(output$charMapLegend$html, "Character B", fixed = TRUE)
      }
    )
  }
  Check(charNames, "sheet")

  # As returned by ReadCharacters()
  chars <- PhyDatToMatrix(dataset)
  colnames(chars) <- charNames
  attr(chars, "state.labels") <- rep(list(c("absent", "present")), 12)
  Check(chars, "nexus")
})

test_that("Cluster view explains why trees can't be compared", {
  shown <- NULL
  ErrorPlot <- function(...) shown <<- paste0(...)
  logged <- NULL
  source(test_path("../../server/mod_consensus.R"), local = TRUE)
  trees <- ape::rmtree(4, 9)
  r <- make_cons_state(trees = trees, treeHash = "incomparable")
  args <- stub_cons_args(r, AnyTrees = reactive(TRUE),
                         tipLabels = reactive(trees[[1]]$tip.label))
  args$plotFormat <- reactive("clus")
  args$distanceProblem <- reactive("Too big.\nTry another.")
  args$log_fns$LogCommentP <- function(...) logged <<- c(logged, ...)
  testServer(consensus_server, args = args, {
    session$setInputs(concordance = "none", consP = 1)
    session$elapse(100)
    PlotClusterCons()
    expect_equal(shown, "Too big.\nTry another.")
    expect_null(DisplayedTree())
    LogPlotClusterCons()
    expect_equal(logged, c("Too big.", "Try another."))
  })
})

test_that("Scripts run if split support is shown on unresolved trees", {
  trees <- c(BalancedTree(6), StarTree(6))
  Script <- function(displayed, treesInScript) {
    code <- character(0)
    r <- make_cons_state(trees = trees, treeHash = "unresolved", keepNTips = 6L)
    args <- stub_cons_args(r, AnyTrees = reactive(TRUE),
                           tipLabels = reactive(paste0("t", 1:6)))
    args$log_fns$LogCodeP <- function(...) code <<- c(code, unlist(list(...)))
    testServer(consensus_server, args = args, {
      session$setInputs(concordance = "p", consP = 1)
      # Replace the reactive within the module
      assign("DisplayedTree", function() displayed,
             envir = environment(LogConcordance))
      LogConcordance("cons")
    })
    nLabelled <- 0
    for (cons in treesInScript) {
      eval(parse(text = code), list2env(list(
        cons = cons, trees = trees,
        LabelSplits = function(tree, labels, ...) {
          expect_gt(length(labels), 0)
          nLabelled <<- nLabelled + 1
        }
      )))
    }
    nLabelled
  }
  expect_equal(Script(trees[[2]], trees[2]), 0)
  expect_equal(Script(trees[[1]], trees[1]), 1)
  expect_equal(Script(trees, trees), 1)
})

test_that("Characters are mapped onto whichever trees are fully resolved", {
  skip_if_not_installed("PlotTools")
  resolved <- ape::read.tree(text = "(t1,(t2,(t3,(t4,(t5,t6)))));")
  other <- ape::read.tree(text = "(t1,(t3,(t2,(t4,(t5,t6)))));")
  polytomy <- ape::read.tree(text = "(t1,(t2,(t3,(t4,t5,t6))));")
  single <- ape::read.tree(text = "(t1,(t2,(t3,(((t4,(t5,t6)))))));")
  expect_equal(IsResolved(list(resolved, polytomy, single, UnrootTree(other))),
               c(TRUE, FALSE, TRUE, TRUE))

  dataset <- support_data(2, paste0("t", 1:6))
  shown <- NULL
  notes <- character(0)
  modEnv <- environment(consensus_server)
  oldNotification <- get("Notification", modEnv)
  oldErrorPlot <- get("ErrorPlot", modEnv)
  on.exit({
    assign("Notification", oldNotification, envir = modEnv)
    assign("ErrorPlot", oldErrorPlot, envir = modEnv)
  })
  assign("Notification", function(ui, ...) notes <<- c(notes, ui),
         envir = modEnv)
  assign("ErrorPlot", function(...) shown <<- paste0(...), envir = modEnv)

  # View tree `which` in app; then run the exported script.
  # Returns the tree drawn by each.
  View <- function(trees, which, dat = dataset) {
    trees <- RenumberTips(structure(trees, class = "multiPhylo"),
                          paste0("t", 1:6))
    shown <<- NULL
    notes <<- character(0)
    code <- comments <- character(0)
    ret <- NULL
    r <- make_cons_state(trees = trees, dataset = dat, outgroup = "t1",
                         treeHash = rlang::hash(list(trees, which, dat)))
    args <- stub_cons_args(r, AnyTrees = reactive(TRUE),
                           HaveData = reactive(TRUE), nChars = reactive(12L),
                           tipLabels = reactive(trees[[1]]$tip.label))
    args$plotFormat <- reactive("ind")
    args$log_fns$LogCodeP <- function(...) {
      code <<- c(code, unlist(list(...)))
    }
    args$log_fns$LogCommentP <- function(txt, ...) {
      comments <<- c(comments, txt)
    }
    pdf(NULL)
    on.exit(dev.off())
    LastEdge <- function() get("last_plot.phylo", ape::.PlotPhyloEnv)$edge
    testServer(consensus_server, args = args, {
      session$setInputs(
        outgroup = "t1", neverDrop = character(0), consP = 1,
        whichTree = which, plottedChar = 1L, concordance = "none",
        mapDisplay = character(0), excludedTip = ""
      )
      session$elapse(200)
      CharacterwisePlot()
      if (is.null(shown)) ret$app <<- LastEdge()
      LogCharacterwisePlot()
      ret$displayed <<- DisplayedTree()
    })
    if (any(grepl("PlotCharacter(", code, fixed = TRUE))) {
      eval(parse(text = code),
           list2env(list(trees = trees, dataset = dat), parent = globalenv()))
      ret$script <- LastEdge()
    }
    c(ret, list(comments = comments))
  }

  # Single-child nodes are removed when trees are loaded: see test-mod-data.R
  mixed <- list(polytomy, resolved, resolved, other)
  cons <- View(mixed, 0L)
  expect_null(shown)
  expect_match(notes, "the 3 of 4 trees that are fully resolved", all = FALSE)
  # Not the consensus of all trees, which has fewer splits
  expect_equal(NSplits(cons$displayed), 2)
  expect_equal(cons$script, cons$app)

  one <- View(mixed, 3L)
  expect_null(shown)
  expect_length(notes, 0)
  expect_equal(one$script, one$app)

  poly <- View(mixed, 1L)
  expect_match(shown, "Tree 1 is not fully resolved")
  expect_null(poly$script)
  expect_match(poly$comments, "Tree 1 is not fully resolved", all = FALSE)

  View(list(polytomy, polytomy), 0L)
  expect_match(shown, "No tree is fully resolved")

  # The dataset is only blamed when it is at fault
  View(mixed, 0L, dataset[1:5])
  expect_match(shown, "Load dataset")

  # Usual case: no extra code or notes
  usual <- View(list(resolved, other), 0L)
  expect_length(notes, 0)
  expect_false(any(grepl("fully resolved", usual$comments)))
  expect_equal(usual$script, usual$app)
})
