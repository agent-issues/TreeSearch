library(TreeTools)

# Source logging.R as server() would, with an environment in place of AppState
start_log <- function(dataset = NULL, allTrees = NULL) {
  env <- new.env()
  env$r <- list2env(list(dataset = dataset, allTrees = allTrees,
                         trees = allTrees, sortTrees = FALSE,
                         loadedFile = "data.txt"))
  env$session <- list(token = "test-logging")
  env$logging <- FALSE
  env$.DateTime <- function() "now"
  # Use the definitions in global.R, which can't be sourced without side effects
  for (line in parse(test_path("../../global.R"), keep.source = FALSE)) {
    if (is.call(line) && identical(line[[1]], quote(`<-`)) &&
        as.character(line[[2]])[1] %in% c("Enquote", "EnC")) {
      eval(line, env)
    }
  }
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

# Names that would end a string or comment, or that NEXUS files alter
awkward <- c("\"Megalo\"_kochi", "O'Brien_sp.", "a\\", "b,c;[d]", "(e)", "f g",
             "g\nh", "\"); i(\"")

test_that("Exported code reproduces awkward names", {
  log <- start_log()
  on.exit(unlink(log$cmdLogFile))
  expect_equal(eval(parse(text = log$EnC(awkward))), awkward)
  expect_equal(eval(parse(text = log$Enquote(awkward[[8]]))), awkward[[8]])
  expect_equal(eval(parse(text = log$EnC(c(1.5, 2)))), c(1.5, 2))

  log$r$plotLog <- NULL
  log$LogCommentP(paste("Plot", awkward))
  expect_length(parse(text = log$r$plotLog), 0)
  # Blank lines are retained
  log$r$plotLog <- NULL
  log$LogCommentP(c("One", "", "Two"), 0)
  expect_equal(log$r$plotLog, c("# One", "# ", "# Two"))
})

test_that("Plot scripts restore names that tree files can't hold", {
  # In the app, trees may not be numbered in the order in which leaves occur
  trees <- RenumberTips(as.phylo(0:3 * 1000, 8, tipLabels = awkward),
                        rev(awkward))
  dataset <- StringToPhyDat("00001111", awkward)
  FromScript <- function(log) {
    log$StashTrees(log$r$allTrees)
    treeFile <- file.path(tempdir(), log$LastFile("tree"))
    on.exit(unlink(c(treeFile, log$cmdLogFile)))
    env <- list2env(list(dataset = log$r$dataset,
                         trees = ape::read.nexus(treeFile, force.multi = TRUE)))
    eval(parse(text = log$RenumberCode()), env)
    env$trees
  }
  for (dat in list(NULL, dataset, dataset[rev(awkward)])) {
    asRead <- FromScript(start_log(dat, trees))
    expect_length(asRead, 4)
    for (i in 1:4) {
      expect_equal(asRead[[i]]$tip.label, rev(awkward))
      expect_equal(asRead[[i]]$edge, trees[[i]]$edge)
    }
  }
})

test_that("Names are only replaced if necessary", {
  trees <- as.phylo(0:3, 8)
  # Matching with 'fastmatch' adds an attribute to the table that it searches
  attr(trees[[1]][["tip.label"]], ".match.hash") <- "hash"
  log <- start_log(allTrees = trees)
  log$StashTrees(trees)
  treeFile <- file.path(tempdir(), log$LastFile("tree"))
  on.exit(unlink(c(treeFile, log$cmdLogFile)))
  asRead <- ape::read.nexus(treeFile, force.multi = TRUE)
  expect_setequal(asRead[[1]][["tip.label"]], TipLabels(8))
  expect_false(any(grepl("Restore names", log$RenumberCode())))
})
