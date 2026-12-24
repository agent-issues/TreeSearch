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
