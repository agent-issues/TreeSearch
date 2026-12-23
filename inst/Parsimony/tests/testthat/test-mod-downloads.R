library(shiny)

source("../../server/mod_downloads.R")

# ---------------------------------------------------------------------------
# Minimal stubs
# ---------------------------------------------------------------------------
make_args <- function() {
  stub_state <- reactiveValues(
    allTrees    = NULL,
    trees       = NULL,
    dataFiles   = 0L,
    excelFiles  = 0L,
    treeFiles   = 0L
  )
  list(
    state         = stub_state,
    dataSource    = reactive("Agnarsson2004"),
    plotSize      = reactive(600L),
    cmdLogFile    = tempfile(fileext = ".R"),
    stashTrees    = function(trees) invisible(NULL),
    dataFileName  = function(n) paste0("dataFile-", formatC(n, width = 2, flag = "0"), ".txt"),
    excelFileName = function(n) paste0("excelFile-", formatC(n, width = 2, flag = "0"), ".xlsx"),
    treeFileName  = function(n) paste0("treeFile-", formatC(n, width = 2, flag = "0"), ".txt"),
    lastFile      = function(type) NULL,
    mainPlot      = function() invisible(NULL),
    # Nine lines so the testmode sub() for lines 5:9 doesn't go out of bounds
    rCode         = reactive(c("# placeholder", "", "# line3", "# line4",
                               "# - pkg ver1",  "# - pkg ver2", "# - pkg ver3",
                               "# - pkg ver4",  "# - pkg ver5")),
    saveDetails   = reactive(list(fileName = "TestFile", title = "Test", asp = 1)),
    plottedTree   = reactive(NULL)
  )
}

# ---------------------------------------------------------------------------
# Tests
# testServer() executes both the filename and content functions when
# output$xxx is accessed, returning the path of the written temp file.
# ---------------------------------------------------------------------------

test_that("saveZip testmode: copies cmdLogFile and filename is correct", {
  args <- make_args()
  writeLines("# sentinel log", con = args$cmdLogFile)

  with_options(list(shiny.testmode = TRUE), {
    testServer(downloads_server, args = args, {
      path <- output$saveZip
      expect_true(file.exists(path))
      expect_equal(basename(path), "TreeSearch-session.zip")
      expect_equal(readLines(path)[1], "# sentinel log")
    })
  })
})

test_that("savePlotZip testmode: filename uses saveDetails and content is written", {
  args <- make_args()

  with_options(list(shiny.testmode = TRUE), {
    testServer(downloads_server, args = args, {
      path <- output$savePlotZip
      expect_true(file.exists(path))
      expect_equal(basename(path), "TestFile.zip")
      # In testmode the content function calls writeLines() on the file
      content <- readLines(path)
      expect_true(length(content) > 0)
    })
  })
})

test_that("savePlotNwk and savePlotNex save the current plottedTree()", {
  library(ape)
  args <- make_args()
  current <- reactiveVal(rtree(5))
  args$plottedTree <- current

  testServer(downloads_server, args = args, {
    nwk_path <- output$savePlotNwk
    expect_true(file.exists(nwk_path))
    expect_equal(basename(nwk_path), "TreeSearch-consensus.nwk")
    expect_equal(Ntip(read.tree(nwk_path)), 5L)
    expect_equal(Ntip(read.nexus(output$savePlotNex)), 5L)
  })

  # One tree per cluster
  current(c(rtree(6), rtree(6)))
  testServer(downloads_server, args = args, {
    expect_equal(length(read.tree(output$savePlotNwk)), 2L)
    expect_equal(length(read.nexus(output$savePlotNex)), 2L)
  })
})

test_that("saveNwk and saveNex use state$trees", {
  library(ape)
  args <- make_args()
  args$state$trees <- c(rtree(4), rtree(4))

  testServer(downloads_server, args = args, {
    nwk_path <- output$saveNwk
    expect_true(file.exists(nwk_path))
    recovered <- read.tree(nwk_path)
    expect_equal(length(recovered), 2L)
  })
})

test_that("savePlotZip contains exactly the files its script reads", {
  skip_if_not_installed("zip")
  args <- make_args()
  # An Excel file was loaded, then two other data files, then the first again
  files <- c("dataFile-x-02.txt", "excelFile-x-01.xlsx", "treeFile-x-01.txt")
  paths <- file.path(tempdir(), files)
  file.create(paths)
  on.exit(unlink(paths))
  args$state$dataFiles <- 2L
  args$state$excelFiles <- 1L
  args$state$loadedFile <- "excelFile-x-01.xlsx"
  args$stashTrees <- function(trees) {
    args$state$treeFiles <- isolate(args$state$treeFiles) + 1L
  }
  args$lastFile <- function(type) {
    c(data = files[[1]], excel = files[[2]], tree = files[[3]])[[type]]
  }
  # Script names the tree file that stashTrees() has just written
  args$rCode <- function() isolate(paste("trees", args$state$treeFiles))

  with_options(list(shiny.testmode = FALSE), {
    testServer(downloads_server, args = args, {
      zipped <- output$savePlotZip
      expect_setequal(zip::zip_list(zipped)$filename,
                      c("TestFile.R", files[[2]], files[[3]]))
      script <- unz(zipped, "TestFile.R")
      on.exit(close(script))
      expect_equal(readLines(script), "trees 1")
    })
  })
})
