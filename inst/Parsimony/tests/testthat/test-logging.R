library(TreeTools)

# Source logging.R as server() would, with an environment in place of AppState
start_log <- function(dataset = NULL, allTrees = NULL) {
  env <- new.env()
  env$r <- list2env(list(dataset = dataset, allTrees = allTrees,
                         trees = allTrees, sortTrees = FALSE))
  env$session <- list(token = "test-logging")
  env$logging <- FALSE
  env$.DateTime <- function() "now"
  env$Enquote <- function(x) paste0("\"", x, "\"")
  env$EnC <- function(x) deparse(x)
  env$HaveData <- function() !is.null(env$r$dataset)
  env$AnyTrees <- function() length(env$r$trees) > 0
  source(test_path("../../server/logging.R"), local = env)
  env
}

test_that("Cached spreadsheets keep their extension", {
  log <- start_log()
  uploads <- file.path(tempdir(), c("a.xlsx", "b.xls", "c.XLS"))
  file.create(uploads)
  for (upload in uploads) log$CacheInput("excel", upload)
  cached <- file.path(tempdir(), log$ExcelFileName(1:3))
  on.exit(unlink(c(uploads, cached, log$cmdLogFile)))

  expect_equal(tools::file_ext(cached), c("xlsx", "xls", "xls"))
  expect_true(all(file.exists(cached)))
  expect_equal(log$LastFile("excel"), basename(cached[[3]]))
  expect_null(log$ExcelFileName(integer(0)))
})

test_that("Plot scripts number leaves as the app does", {
  tntFile <- system.file("extdata", "tests", "tnt-trees-and-matrix.tnt",
                         package = "TreeTools")
  skip_if(tntFile == "")
  trees <- c(ReadTntTree(tntFile))
  dataset <- ReadTntAsPhyDat(tntFile)

  # Read `log`'s trees as an exported script would
  FromScript <- function(log) {
    log$StashTrees(log$r$allTrees)
    treeFile <- file.path(tempdir(), log$LastFile("tree"))
    on.exit(unlink(c(treeFile, log$cmdLogFile)))
    env <- list2env(list(dataset = log$r$dataset,
                         trees = ape::read.nexus(treeFile, force.multi = TRUE)))
    code <- log$RenumberCode()
    if (!is.null(code)) eval(parse(text = code), env)
    env$trees
  }
  cons <- Consensus(trees)
  withData <- start_log(dataset, trees)
  expect_match(withData$RenumberCode(), "(trees, names(dataset))",
               fixed = TRUE)
  expect_equal(Consensus(FromScript(withData)), cons)
  withoutData <- start_log(allTrees = trees)
  expect_equal(Consensus(FromScript(withoutData)), cons)

  withData$BeginLogP()
  expect_equal(sum(grepl("RenumberTips", withData$r$plotLog)), 1L)

  # No need if trees are already numbered in order
  newick <- ape::read.tree(text = c("(a, (b, (c, d)));", "(a, (d, (c, b)));"))
  expect_null(start_log(allTrees = RenumberTips(newick, letters[1:4]))$
                RenumberCode())
})
