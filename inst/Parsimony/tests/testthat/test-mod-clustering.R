library(shiny)
library(shinyjs)  # mod_clustering's clThresh observer calls runjs()

# Source the module under test (relative to tests/testthat/)
source("../../server/mod_clustering.R", local = TRUE)

# Stub globals that the module references from global.R
palettes <- list(
  "#cc9966",
  c("#cc9966", "#336699"),
  c("#cc9966", "#336699", "#669933")
)
Notification <- function(...) invisible(NULL)
EnC <- function(x) paste0("c(", paste(paste0("\"", x, "\""), collapse = ", "), ")")

# Stub logging functions
noop <- function(...) invisible(NULL)
stub_log_fns <- list(
  LogMsg      = noop,
  LogCommentP = noop,
  LogCodeP    = noop,
  LogIndent   = noop,
  BeginLogP   = noop,
  LogExprP    = noop
)

test_that("clustering_server returns expected reactive list", {
  r <- reactiveValues(
    trees    = ape::rmtree(5, 10),
    treeHash = "hash1"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      expect_true(is.list(returned))
      expect_true(all(c("distances", "LogDistances", "silThreshold",
                         "clusterings", "LogClusterings") %in%
                        names(returned)))
    }
  )
})

test_that("silThreshold tracks clThresh input", {
  r <- reactiveValues(
    trees    = ape::rmtree(3, 6),
    treeHash = "hash2"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      session$setInputs(clThresh = 0.7)
      returned <- session$getReturned()
      expect_equal(returned$silThreshold(), 0.7)
    }
  )
})

test_that("distances returns matrix for single tree", {
  r <- reactiveValues(
    trees    = ape::rmtree(1, 6),
    treeHash = "hash3"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      d <- returned$distances()
      expect_equal(dim(d), c(0, 0))
    }
  )
})

test_that("clusterings returns 'none' for fewer than 3 trees", {
  r <- reactiveValues(
    trees    = ape::rmtree(2, 6),
    treeHash = "hash4"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      session$setInputs(clThresh = 0.5)
      returned <- session$getReturned()
      cl <- returned$clusterings()
      expect_equal(cl$method, "no significant clustering")
      expect_equal(cl$n, 1)
    }
  )
})

test_that("distances returns valid dist object for multiple trees", {
  set.seed(4821)
  r <- reactiveValues(
    trees    = ape::rmtree(5, 8),
    treeHash = "hash5"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      returned <- session$getReturned()
      d <- returned$distances()
      dm <- as.matrix(d)
      expect_equal(nrow(dm), 5)
      expect_equal(ncol(dm), 5)
      # Diagonal should be zero
      expect_equal(unname(diag(dm)), rep(0, 5))
    }
  )
})

test_that("clusterings with many trees returns valid structure", {
  set.seed(7293)
  r <- reactiveValues(
    trees    = ape::rmtree(10, 8),
    treeHash = "hash6"
  )

  shiny::testServer(
    clustering_server,
    args = list(
      r        = r,
      distMeth = reactive("rf"),
      log_fns  = stub_log_fns
    ),
    {
      session$setInputs(clThresh = 0.5)
      returned <- session$getReturned()
      cl <- returned$clusterings()
      expect_true(cl$n >= 1)
      expect_true(is.numeric(cl$sil))
      # Cluster vector length matches tree count when clustering is found;
      # may be scalar 1 when no significant clustering
      expect_true(length(cl$cluster) %in% c(1, 10))
    }
  )
})

# Three topologies, one of which differs only slightly from the first
DistinctTrees <- function() {
  c(ape::read.tree(text = "(a, (b, (c, (d, (e, (f, (g, h)))))));"),
    ape::read.tree(text = "(a, (b, (c, (d, (e, (g, (f, h)))))));"),
    ape::read.tree(text = "(a, (h, (d, (f, (b, (g, (c, e)))))));"))
}

test_that("Clustering copes with repeated topologies", {
  distinct <- DistinctTrees()
  CheckClusters <- function(index, nExpected, distMethod) {
    fns <- stub_log_fns
    logEnv <- new.env()
    logEnv$code <- character(0)
    fns$LogCodeP <- function(...) logEnv$code <- c(logEnv$code, ...)
    trees <- distinct[index]
    r <- reactiveValues(
      trees    = trees,
      treeHash = paste(c("repeated", index), collapse = "-")
    )
    shiny::testServer(
      clustering_server,
      args = list(r = r, distMeth = reactive(distMethod), log_fns = fns),
      {
        session$setInputs(clThresh = 0.5)
        returned <- session$getReturned()
        cl <- returned$clusterings()
        expect_equal(cl$n, nExpected)
        expect_equal(length(unique(cl$cluster)), nExpected)
        if (nExpected > 1) {
          # Identical trees belong to the same cluster
          expect_equal(nrow(unique(cbind(index, cl$cluster))),
                       length(unique(index)))
        }

        # Logged code should run, and reproduce the clustering
        returned$LogClusterings()
        env <- new.env(parent = asNamespace("TreeDist"))
        env$trees <- trees
        eval(parse(text = logEnv$code), env)
        expect_equal(env$nClusters, nExpected)
        expect_equal(attr(env$dists, "Size"), length(index))
      }
    )
  }

  for (distMethod in c("cid", "rf")) {
    CheckClusters(rep(1L, 20), 1, distMethod)
    CheckClusters(rep(c(1L, 3L), 10), 1, distMethod)
    # The two similar topologies cluster together
    CheckClusters(rep(1:3, c(8, 7, 5)), 2, distMethod)
  }
})

test_that("Quartet distances are only offered for trees of manageable size", {
  Problem <- function(nLeaves, method) {
    trees <- structure(rep(list(TreeTools::BalancedTree(nLeaves)), 4),
                       class = "multiPhylo")
    ret <- NULL
    shiny::testServer(
      clustering_server,
      args = list(
        r = reactiveValues(trees = trees, treeHash = paste("q", nLeaves)),
        distMeth = reactive(method), log_fns = stub_log_fns
      ),
      {
        session$setInputs(clThresh = 0.5)
        session$elapse(100)
        ret <<- distanceProblem()
        if (!is.null(ret)) {
          expect_equal(clusterings()$n, 1)
        }
      }
    )
    ret
  }
  expect_null(Problem(402, "qd"))
  expect_match(Problem(403, "qd"), "up to 402 leaves; these have 403")
  expect_null(Problem(403, "cid"))

  skip_if_not_installed("Quartet")
  Dist <- function(nLeaves) {
    trees <- structure(list(TreeTools::BalancedTree(nLeaves),
                            TreeTools::PectinateTree(nLeaves)),
                       class = "multiPhylo")
    suppressWarnings(Quartet::QuartetDivergence(
      Quartet::ManyToManyQuartetAgreement(trees), similarity = FALSE))
  }
  expect_false(anyNA(Dist(402)))
  # If this fails, Quartet now supports larger trees: raise maxQuartetLeaves
  expect_true(anyNA(Dist(403)))
})
