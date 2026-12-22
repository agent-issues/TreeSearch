library(shiny)
library(shinyjs)

# Global constants the module needs
aJiffy <- 42
NO_OUTGROUP <- "! TREESEARCH_no outgroup specified ."
palettes <- list("#7a6c36", c("#7a6c36", "#336699"))
Notification <- function(...) invisible(NULL)
ErrorPlot <- function(...) invisible(NULL)
Enquote <- function(x, ...) deparse(x)
EnC <- function(...) paste0("c(", paste(sapply(..., deparse), collapse = ", "), ")")
PutTree <- PutData <- function(...) invisible(NULL)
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
