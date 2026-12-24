library(shiny)

# Source the module under test (relative to tests/testthat/)
source("../../server/mod_treespace.R", local = TRUE)

# Stub globals that the module references from global.R
palettes <- list(
  "#cc9966",
  c("#cc9966", "#336699"),
  c("#cc9966", "#336699", "#669933")
)
badToGood <- hcl.colors(108, "Temps")
Notification <- function(...) invisible(NULL)
ErrorPlot <- function(msg) {
  plot.new()
  text(0.5, 0.5, msg)
}
Enquote <- function(x) paste0("\"", x, "\"")
EnC <- function(x) paste0("c(", paste(Enquote(x), collapse = ", "), ")")
LogMsg <- function(...) invisible(NULL)
MSTEdges <- TreeTools::MSTEdges

# Stub logging functions
noop <- function(...) invisible(NULL)
stub_log_fns <- list(
  BeginLogP      = noop,
  LogCommentP    = noop,
  LogCodeP       = noop,
  LogIndent      = noop,
  LogClusterings = noop
)

# Minimal clustering stub
stub_clustering <- list(sil = -1, n = 1, cluster = rep(1, 3), method = "none")

# Stub distances (moved to clustering module; treespace now receives as arg)
stub_distances <- reactive({
  matrix(0, 0, 0)
})
stub_LogDistances <- function() invisible(NULL)

test_that("treespace_server returns expected reactive list", {
  r <- reactiveValues(
    trees    = ape::rmtree(5, 10),
    treeHash = "hash1"
  )

  shiny::testServer(
    treespace_server,
    args = list(
      r            = r,
      clusterings  = reactive(stub_clustering),
      silThreshold = reactive(0.5),
      scores       = reactive(rep(10, 5)),
      concavity    = reactive(Inf),
      distMeth     = reactive("cid"),
      plotFormat    = reactive("cons"),
      distances    = stub_distances,
      mapLines     = reactive(c("hull", "mst")),
      LogDistances = stub_LogDistances,
      log_fns      = stub_log_fns
    ),
    {
      # Module should return a named list
      returned <- session$getReturned()
      expect_true(is.list(returned))
      expect_true(all(c("mapping", "dims", "nProjDim",
                         "TreeCols", "treePch", "saveDetails",
                         "TreespacePlot", "LogTreespacePlot") %in%
                        names(returned)))
    }
  )
})

test_that("saveDetails returns correct metadata per plot format", {
  r <- reactiveValues(
    trees    = ape::rmtree(3, 6),
    treeHash = "hash2"
  )

  shiny::testServer(
    treespace_server,
    args = list(
      r            = r,
      clusterings  = reactive(stub_clustering),
      silThreshold = reactive(0.5),
      scores       = reactive(NULL),
      concavity    = reactive(Inf),
      distMeth     = reactive("rf"),
      plotFormat    = reactive("space"),
      distances    = stub_distances,
      mapLines     = reactive(c("hull", "mst")),
      LogDistances = stub_LogDistances,
      log_fns      = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      sd <- returned$saveDetails()
      expect_equal(sd$fileName, "TreeSpace")
      expect_equal(sd$asp, 1L)
    }
  )
})

test_that("saveDetails for non-space format has tree prefix", {
  r <- reactiveValues(
    trees    = ape::rmtree(3, 6),
    treeHash = "hash3"
  )

  shiny::testServer(
    treespace_server,
    args = list(
      r            = r,
      clusterings  = reactive(stub_clustering),
      silThreshold = reactive(0.5),
      scores       = reactive(NULL),
      concavity    = reactive(Inf),
      distMeth     = reactive("cid"),
      plotFormat    = reactive("cons"),
      distances    = stub_distances,
      mapLines     = reactive(character(0)),
      LogDistances = stub_LogDistances,
      log_fns      = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      sd <- returned$saveDetails()
      expect_true(grepl("Tree", sd$fileName))
    }
  )
})

test_that("Logged tree scores specify the inapplicable method", {
  LoggedScores <- function(...) {
    logged <- NULL
    shiny::testServer(
      treespace_server,
      args = list(
        r            = reactiveValues(trees = ape::rmtree(3, 10)),
        clusterings  = reactive(stub_clustering),
        silThreshold = reactive(0.5),
        scores       = reactive(c(10, 11, 12)),
        concavity    = reactive(Inf),
        distMeth     = reactive("cid"),
        plotFormat   = reactive("space"),
        distances    = stub_distances,
        mapLines     = reactive(character(0)),
        LogDistances = stub_LogDistances,
        log_fns      = stub_log_fns,
        ...
      ),
      {
        session$setInputs(spaceCol = "score")
        logged <<- paste(trimws(LogTreeCols()), collapse = " ")
      }
    )
    logged
  }
  expect_no_match(LoggedScores(), "hierarchy")
  expect_match(
    LoggedScores(hierarchyCode = reactive(c(
      "hierarchy = CharacterHierarchy(\"1\" = 2:4)", "inapplicable = \"hsj\""
    ))),
    "TRUE, hierarchy = CharacterHierarchy(\"1\" = 2:4), inapplicable = \"hsj\" ))",
    fixed = TRUE
  )
})

test_that("Tree space can be plotted when topologies are repeated", {
  tree1 <- ape::read.tree(text = "(a, (b, (c, (d, (e, f)))));")
  tree2 <- ape::read.tree(text = "(a, (f, (c, (d, (e, b)))));")

  CheckMap <- function(trees, nPoints) {
    logEnv <- new.env()
    logEnv$code <- character(0)
    fns <- stub_log_fns
    fns$LogCodeP <- function(...) logEnv$code <- c(logEnv$code, ...)
    dists <- TreeDist::RobinsonFoulds(trees)
    r <- reactiveValues(
      trees    = trees,
      treeHash = paste("repeated", nPoints)
    )
    shiny::testServer(
      treespace_server,
      args = list(
        r            = r,
        clusterings  = reactive(stub_clustering),
        silThreshold = reactive(0.5),
        scores       = reactive(NULL),
        concavity    = reactive(Inf),
        distMeth     = reactive("rf"),
        plotFormat   = reactive("space"),
        distances    = reactive(dists),
        mapLines     = reactive(c("hull", "mst", "seq")),
        LogDistances = stub_LogDistances,
        log_fns      = fns
      ),
      {
        session$setInputs(spaceDim = 5, spaceCol = "clust", spacePch = "clust")
        session$elapse(500)
        returned <- session$getReturned()
        map <- suppressMessages(returned$mapping())
        expect_equal(nrow(map), length(trees))
        expect_equal(nrow(unique(round(map, 6))), nPoints)

        pdf(NULL)
        on.exit(dev.off())
        expect_no_error(returned$TreespacePlot())

        returned$LogTreespacePlot()
        env <- new.env(parent = globalenv())
        env$MSTEdges <- MSTEdges
        env$trees <- trees
        env$dists <- dists
        expect_no_error(eval(parse(text = logEnv$code), env))
        expect_equal(nrow(env$map), length(trees))
      }
    )
  }

  CheckMap(c(tree1, tree1, tree1, tree1), 1)
  CheckMap(c(tree1, tree2, tree1, tree2), 2)
})

# Run the code that the module logs for a tree space plot of `trees`, as if in
# the user's R session.  `clustering` is a clustering result, as clusterings().
run_treespace_script <- function(trees, inputs, scores = NULL,
                                 clustering = list(
                                   sil = 1, n = 2,
                                   cluster = rep(1:2, length.out = length(trees))
                                 ),
                                 scriptScores = NULL) {
  dists <- TreeDist::ClusteringInfoDistance(trees)
  code <- character(0)
  log_fns <- stub_log_fns
  log_fns$LogCodeP <- function(...) code <<- c(code, unlist(list(...)))

  shiny::testServer(
    treespace_server,
    args = list(
      r            = reactiveValues(trees = trees, treeHash = rlang::hash(trees)),
      clusterings  = reactive(clustering),
      silThreshold = reactive(0.5),
      scores       = reactive(scores),
      concavity    = reactive(Inf),
      distMeth     = reactive("cid"),
      plotFormat   = reactive("space"),
      distances    = reactive(dists),
      mapLines     = reactive(c("hull", "mst", "seq")),
      LogDistances = stub_LogDistances,
      log_fns      = log_fns
    ),
    {
      do.call(session$setInputs, inputs)
      session$elapse(1000) # Debounced inputs
      session$getReturned()$LogTreespacePlot()
    }
  )

  pdf(NULL)
  on.exit(dev.off())
  # As logged by LogClusterings(), which is a stub here
  env <- list2env(list(trees = trees, dists = dists,
                       clustering = clustering$cluster,
                       nClusters = clustering$n,
                       clusterCol = palettes[[clustering$n]],
                       dataset = NULL,
                       # Stands in for scoring `trees` against a dataset
                       TreeLength = function(...) scriptScores),
                  parent = globalenv())
  eval(parse(text = code), env)
  env
}

test_that("Exported tree space scripts run", {
  library(TreeTools, quietly = TRUE)
  library(TreeSearch)
  trees <- as.phylo(c(0, 5, 20, 300, 1200, 9000), 8)

  # Cluster symbols
  base <- list(spacePch = "clust", spaceCol = "clust")
  env <- run_treespace_script(trees, c(base, spaceDim = 3))
  expect_equal(env$treePch, c(0, 1, 0, 1, 0, 1))
  expect_equal(env$nDim, 3)

  # One dimension
  env <- run_treespace_script(trees, c(base, spaceDim = 1))
  expect_equal(env$nDim, 2)
  expect_equal(unname(env$map[, 2]), rep(0, 6))

  # Symbols by name, coloured by when found
  names(trees) <- c("seed_00", "seed_01", "ratch1_02", "ratch1_03",
                    "final_04", "final_05")
  env <- run_treespace_script(
    trees, list(spacePch = "name", spaceCol = "firstHit", spaceDim = 2))
  expect_equal(substr(env$treeCols, 1, 7),
               rep(hcl.colors(3, "viridis"), each = 2))
  expect_length(env$treePch, 6)

  # Legend for scores: trees with the lowest score are green
  scores <- c(12, 10, 15, 11, 10, 14)
  env <- run_treespace_script(
    trees, list(spacePch = "clust", spaceCol = "score", spaceDim = 2),
    scores = scores, scriptScores = scores)
  expect_equal(as.numeric(env$leg[c(1, 108)]), c(10, 15))
  expect_equal(substr(env$treeCols[c(2, 3)], 1, 7), env$goodToBad[c(1, 108)])

  # Two trees can't be mapped
  expect_null(run_treespace_script(trees[1:2], c(base, spaceDim = 1))$map)
})

test_that("Tree space view explains why trees can't be compared", {
  shown <- NULL
  logged <- NULL
  oldErrorPlot <- ErrorPlot
  modEnv <- environment(treespace_server)
  assign("ErrorPlot", function(...) shown <<- paste0(...), envir = modEnv)
  on.exit(assign("ErrorPlot", oldErrorPlot, envir = modEnv))
  log_fns <- stub_log_fns
  log_fns$LogCommentP <- function(...) logged <<- c(logged, ...)
  shiny::testServer(
    treespace_server,
    args = list(
      r            = reactiveValues(trees = ape::rmtree(5, 10),
                                    treeHash = "incomparable"),
      clusterings  = reactive(stub_clustering),
      silThreshold = reactive(0.5),
      scores       = reactive(NULL),
      concavity    = reactive(Inf),
      distMeth     = reactive("qd"),
      plotFormat   = reactive("space"),
      distances    = reactive(stop("Should not be calculated")),
      mapLines     = reactive("mst"),
      LogDistances = stub_LogDistances,
      log_fns      = log_fns,
      distanceProblem = reactive("Too big.\nTry another.")
    ),
    {
      session$setInputs(spaceDim = 5, spaceCol = "clust", spacePch = "clust")
      session$elapse(500)
      expect_equal(nProjDim(), 0)
      TreespacePlot()
      expect_equal(shown, "Too big.\nTry another.")
      LogTreespacePlot()
      expect_equal(logged, c("Too big.", "Try another."))
    }
  )
})
