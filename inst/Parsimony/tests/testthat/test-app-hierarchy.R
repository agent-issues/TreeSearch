test_that("Hierarchical methods work with a NEXUS file", {
  # Taxa a-d lack a tail.
  nexus <- withr::local_tempfile(fileext = ".nex", lines = c(
    "#NEXUS", "BEGIN CHARACTERS;", "DIMENSIONS NCHAR=8;",
    "FORMAT DATATYPE=STANDARD MISSING=? GAP=- SYMBOLS=\"01\";",
    "CHARSTATELABELS",
    "  1 sup_tail / absent present,",
    "  2 sub_tail_colour / red blue,",
    "  3 sub_tail_shape / round square,",
    "  4 sub_tail_size / small large,",
    "  5 eyes / absent present,",
    "  6 ears / absent present,",
    "  7 nose / absent present,",
    "  8 mouth / absent present;",
    "MATRIX",
    "  a  0---0001", "  b  0---1101", "  c  0---1010", "  d  0---1011",
    "  e  10111010", "  f  11010011", "  g  11011100", "  h  11111001",
    ";", "END;"
  ))

  app <- new_app_driver("hierarchy")
  on.exit(app$stop(), add = TRUE)
  app$set_inputs(`data-dataSource` = "file")
  app$upload_file(`data-dataFile` = nexus)
  wait_stable(app)

  app$click("search-searchConfig")
  wait_stable(app)
  app$set_inputs(`search-inapplicable` = "hsj")
  wait_stable(app)
  info <- app$get_value(output = "search-hierarchyInfo")$html
  expect_match(info, "Detected 1 hierarchy block(s) covering 4 character(s)",
               fixed = TRUE)
  # Default weighting is not supported
  expect_match(info, "equal weighting")
  app$click("search-modalGo")
  wait_stable(app)
  expect_equal(app$get_value(export = "searchCount"), 0L)

  app$click("search-searchConfig")
  wait_stable(app)
  app$set_inputs(`search-implied.weights` = "off")
  app$set_inputs(`search-hsjAlpha` = 0.5)
  app$set_inputs(`search-maxReplicates` = 4L, `search-targetHits` = 2L,
                 allow_no_input_binding_ = FALSE)
  wait_stable(app)
  Search <- function(button, previousCount) {
    app$click(button)
    app$wait_for_value(export = "searchCount",
                       ignore = list(NULL, previousCount), timeout = 60000)
    wait_stable(app)
    results <- app$get_value(output = "search-results")$html
    as.integer(sub("\\D*(\\d+) trees in memory.*", "\\1", results))
  }
  nFirst <- Search("search-modalGo", 0L)
  expect_gt(nFirst, 1)
  # Trees optimal under HSJ differ in their Brazeau et al. scores, but must all
  # be retained when the results of a second search are merged with the first
  expect_gte(Search("search-go", 1L), nFirst)

  # Displayed score matches that of the trees returned
  results <- app$get_value(output = "search-results")$html
  expect_match(results, "EW, HSJ", fixed = TRUE)
  displayed <- as.numeric(sub(".*each with score ([0-9.]+) .*", "\\1", results))
  trees <- ape::read.tree(app$get_download("dl-saveNwk"))
  dataset <- TreeTools::ReadAsPhyDat(nexus)
  scores <- TreeSearch::TreeLength(
    TreeTools::RootTree(trees, 1), dataset,
    hierarchy = TreeSearch::CharacterHierarchy("1" = 2:4),
    inapplicable = "hsj", hsj_alpha = 0.5
  )
  expect_equal(signif(unique(scores)), displayed)

  # Session log runs, and gives the same score
  log <- readLines(app$get_download("dl-saveZip"))
  log <- sub("^dataFile <- .*", "dataFile <- nexus", log)
  logEnv <- new.env(parent = globalenv())
  logEnv$nexus <- nexus
  from <- grep("^\\s*library", log)[[1]]
  calls <- parse(text = log[from:length(log)], keep.source = FALSE)
  isSearch <- vapply(calls, function(x) {
    any(grepl("MaximizeParsimony", deparse(x), fixed = TRUE))
  }, logical(1))
  isCitation <- vapply(calls, function(x) {
    any(grepl("^citation", deparse(x)))
  }, logical(1))
  toRun <- setdiff(seq_len(which(isSearch)[[1]]), which(isCitation))
  for (i in toRun) {
    suppressMessages(eval(calls[[i]], logEnv))
  }
  expect_equal(signif(attr(logEnv$newTrees, "score")), displayed)
})
