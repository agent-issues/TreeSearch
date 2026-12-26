# Module: Data loading and tree management
#
# Absorbs data.R + trees.R + data/tree event bindings from events.R.
# Owns inputs: dataSource, dataFile, readxl.sheet, readxlSkip, readxlSkipCols,
#   treeFile, nTree, treeRange.
# Writes most data/tree state fields in AppState.
#
# Returns a list of reactives/functions consumed by other modules/source'd files.

# Indices of the evenly spaced trees that WideSample() thins from when a tree
# range holds more than `maxTrees` (and more than the `nTree` requested);
# NULL when every tree can be used.  Evenly spaced, not random, so the logged
# R code reproduces the selection without the RNG.
PrethinIndex <- function(nTrees, nTree, maxTrees = fastSampleAbove) {
  keep <- max(maxTrees, nTree)
  if (nTrees <= keep) {
    # Return:
    return(NULL)
  }
  # Return:
  round(seq(1, nTrees, length.out = keep))
}

# R code reproducing the WideSample() thinning of `treesVar[range]`,
# including any pre-thinning by PrethinIndex().
# If the range spans all `nAll` trees, it is omitted, so that the code runs if a
# repeated search happens to find fewer trees.
WideSampleCode <- function(treesVar, range, nTree,
                           maxTrees = fastSampleAbove, nAll = Inf) {
  nRanged <- range[2] - range[1] + 1L
  keep <- max(maxTrees, nTree)
  # Return:
  paste0(
    "trees <- WideSample(", treesVar,
    if (nRanged < nAll) paste0("[", range[1], ":", range[2], "]"),
    if (nRanged > keep) {
      paste0("[round(seq(1, ", nRanged, ", length.out = ", keep, "))]")
    },
    ", ", nTree, ")")
}

# Do trees contain nodes with a single child, such as arise from the redundant
# outer bracket in "(((a, b), (c, d)));"?
HasSingles <- function(trees) {
  vapply(trees, function(tr) any(tabulate(tr[["edge"]][, 1]) == 1L),
         logical(1), USE.NAMES = FALSE)
}

# Remove nodes with a single child, retaining the distances between leaves.
# Such nodes overflow the C stack, ending the R process and thus every open
# session, when TreeTools <= 2.5.0 (or packages built against it) calculates a
# consensus.
# This function is copied into session logs, so must only call exported
# functions of packages that the log loads.
RemoveSingles <- function(tree) {
  tree <- Preorder(tree)
  root <- NTip(tree) + 1L
  # CollapseNode() can't remove the root, so absorb its only child instead.
  # In preorder, this child is numbered root + 1.
  while (tree$Nnode > 1L && sum(tree$edge[, 1] == root) == 1L) {
    if (!is.null(tree$edge.length)) {
      tree$edge.length[tree$edge[, 2] == root + 1L] <- 0
    }
    tree <- CollapseNode(tree, root + 1L)
  }
  singles <- which(tabulate(tree$edge[, 1]) == 1L)
  CollapseNode(tree, setdiff(singles, root))
}

data_ui <- function(id) {
  ns <- NS(id)
  list(
    data_source = selectInput(
      ns("dataSource"), "Dataset",
      c("< Load from file below >" = "file",
        "Agnarsson 2004" = "Agnarsson2004",
        "Sun et al. 2018" = "Sun2018",
        "Wills et al. 2012" = "Wills2012",
        if (logging) setNames(names(inapplicable.datasets),
                              names(inapplicable.datasets)))
    ),
    data_file = fileInput(
      ns("dataFile"),
      tags$span(
        tags$i(class = "fas fa-solid fa-table"),
        tags$span("Load data from file")
      ),
      placeholder = "No data file selected"
    ),
    readxl_options = hidden(tags$span(
      id = ns("readxl_options"),
      selectInput(ns("readxl_sheet"), "Excel sheet to read:",
                  "Sheet 1", "Sheet 1"),
      tags$span("First character row & column:"),
      numericInput(ns("readxlSkip"), label = NULL,
                   min = 2L, value = 2L, step = 1L),
      numericInput(ns("readxlSkipCols"), label = NULL,
                   min = 2L, value = 2L, step = 1L),
      htmlOutput(ns("readxl_chars"), style = "clear: both;"),
      htmlOutput(ns("readxl_taxa"), style = "clear: both; margin-bottom: 1em;")
    )),
    tree_file = fileInput(
      ns("treeFile"),
      label = tags$span(
        tags$i(class = "fas fa-solid fa-tree"),
        tags$span("Load trees")
      ),
      placeholder = "No tree file selected"
    ),
    nTree_input = numericInput(ns("nTree"),
                   label = HTML("Sample <i>n</i> trees from range:"),
                   min = 1L, value = 1L, step = 1L),
    treeRange_input = sliderInput(ns("treeRange"), label = "",
                  min = 1L, max = 1L, step = 1L, value = c(1, 1))
  )
}

# Number of taxa that a Nexus file declares for its matrix; NA if none
NexusNTax <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  lines <- toupper(iconv(lines, to = "ASCII", sub = "?"))
  matrixStart <- grep("^\\s*MATRIX\\b", lines)
  if (length(matrixStart)) {
    lines <- lines[seq_len(matrixStart[1])]
  }
  pattern <- "^.*\\bNTAX\\s*=\\s*(\\d+).*$"
  declared <- grep(pattern, lines, value = TRUE, perl = TRUE)
  if (length(declared)) {
    as.integer(sub(pattern, "\\1", declared[length(declared)], perl = TRUE))
  } else {
    NA_integer_
  }
}

# Read trees from a Newick file; stop if it holds something else.
# From ape 5.8, read.tree() no longer fails on Nexus, TNT and data files, but
# returns a meaningless "tree" for each semicolon.
ReadNewick <- function(filepath) {
  lines <- suppressWarnings(readLines(filepath, warn = FALSE))
  if (any(grepl("^\\s*(#NEXUS|TREAD|XREAD)\\b", lines, ignore.case = TRUE,
                useBytes = TRUE))) {
    stop("Not a Newick file")
  }
  trees <- read.tree(filepath)
  if (inherits(trees, "phylo")) {
    nTip <- length(trees$tip.label)
  } else {
    nTip <- lengths(lapply(trees, `[[`, "tip.label"))
  }
  if (any(nTip < 2)) {
    stop("Not a Newick file")
  }
  trees
}

# Do any names contain non-ASCII characters not marked as UTF-8?
NeedsRecoding <- function(labels) {
  any(Encoding(labels) != Encoding(enc2utf8(labels)))
}

# R code to mark leaf labels as UTF-8, as they are in datasets
RecodeCode <- function(treesVar) {
  c(
    "# Use the same encoding for names of leaves as for taxa in the dataset",
    paste0(treesVar, "[] <- lapply(", treesVar, ", function(tree) {"),
    "  tree$tip.label <- enc2utf8(tree$tip.label)",
    "  tree",
    "})"
  )
}

# Read trees from a TNT file.
# Trees may refer to leaves by number, in which case names are taken from any
# matrix in the same file, or otherwise from `dataset`.
# Returns a list: `trees`, and the `code` that reads them; or NULL on failure.
ReadTntFile <- function(filepath, dataset) {
  # Files that TNT names as the source of its data are not used: they are sought
  # in an empty directory
  emptyDir <- tempfile("empty-")
  dir.create(emptyDir)
  on.exit(unlink(emptyDir, recursive = TRUE))
  Quietly <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      if (grepl("incomplete final line", conditionMessage(w),
                ignore.case = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
  }
  Result <- function(trees, code) {
    if (is.null(trees)) NULL else list(trees = trees, code = code)
  }
  NamesFromData <- function(cond) {
    if (length(dataset) < 3L) {
      return(NULL)
    }
    tryCatch(
      Result(suppressWarnings(
        ReadTntTree(filepath, tipLabels = TipLabels(dataset))
      ), "ReadTntTree(treeFile, tipLabels = TipLabels(dataset))"),
      error = function(e) NULL
    )
  }
  # ReadTntTree() may fail if names are needed, but there's no link to a file
  tryCatch(
    Result(Quietly(ReadTntTree(filepath, relativePath = emptyDir)),
           "ReadTntTree(treeFile)"),
    warning = NamesFromData,
    error = NamesFromData
  )
}

# Is this a file of trees from TNT?
IsTntTrees <- function(filepath) {
  any(grepl("^\\s*tread?\\b", suppressWarnings(readLines(filepath)),
            ignore.case = TRUE, useBytes = TRUE))
}

# Do all trees have enough leaves to analyse?
# TreeDist 2.15.0's ConsensusInfo(), called when looking for rogue taxa, ends the
# R process, and thus every open session, if given trees with two leaves.
EnoughLeaves <- function(trees) {
  all(vapply(c(trees), function(tr) length(TipLabels(tr)), 1L) >= 3L)
}
tooFewLeaves <- "Trees not loaded: each tree must have three or more leaves"

# Advice if a spreadsheet does not have the expected layout
checkStart <- "Check the sheet, and the first character row and column."

# Remove all types of space from around the text in each cell of a spreadsheet.
# readxl::read_excel() leaves non-breaking spaces, which would otherwise be
# treated as a character state. Cells that contain only spaces are blank (NA).
# Keep the code logged by UpdateData() in step with this function.
TrimSheet <- function(sheet) {
  sheet[] <- lapply(sheet, function(cells) {
    cells <- trimws(cells, whitespace = "[\\h\\v]")
    replace(cells, cells %in% "", NA)
  })
  sheet
}

# Coding matrix from a spreadsheet, as read by readxl::read_excel() with
# `col_types = "text"`: taxon names are in column `nameCol`, with characters in
# the columns to its right.
# Rows with neither a name nor any codings are ignored. Blank cells (NA) are
# treated as missing data; attribute "blankTaxa" names the taxa that have some.
# Keep the code logged by UpdateData() in step with this function.
SheetToMatrix <- function(sheet, nameCol) {
  nameBlank <- is.na(sheet[[nameCol]])
  dat <- as.matrix(sheet[, -seq_len(nameCol)])
  blank <- is.na(dat)
  unused <- nameBlank & rowSums(!blank) == 0
  if (all(unused)) {
    stop("no taxa found. ", checkStart)
  }
  if (any(nameBlank & !unused)) {
    stop("some rows contain data but no taxon name. ", checkStart)
  }

  # `[[`, not unlist(): MatrixToPhyDat() would use the names that
  # unlist() adds ("Taxon1", "Taxon2", ...) as the leaf labels
  taxNames <- gsub(" ", "_", trimws(sheet[[nameCol]]))[!unused]
  repeated <- unique(taxNames[duplicated(taxNames)])
  if (length(repeated)) {
    stop("taxon names are repeated (", ListTaxa(repeated), "). ", checkStart)
  }

  dat[blank] <- "?"
  dat <- dat[!unused, , drop = FALSE]
  rownames(dat) <- taxNames
  structure(dat, blankTaxa = taxNames[rowSums(blank)[!unused] > 0],
            blankRows = any(unused))
}

#' @param id Module namespace id.
#' @param r AppState reactiveValues.
#' @param parent_session The top-level Shiny session (for cross-module
#'   \code{updateXxxInput} calls targeting non-namespaced inputs).
#' @param callbacks Named list of callback functions from events.R / consensus.R
#'   that the module triggers on tree updates:
#'   \code{DisplayTreeScores}, \code{UpdateKeepNTipsRange},
#'   \code{UpdateDroppedTaxaDisplay}, \code{UpdateOutgroupInput},
#'   \code{KeptTips}.
#' @param log_fns Named list of logging functions from logging.R:
#'   \code{LogMsg}, \code{LogComment}, \code{LogCode}, \code{CacheInput},
#'   \code{LastFile}.
data_server <- function(id, r, parent_session, callbacks, log_fns) {
  moduleServer(id, function(input, output, session) {

    # Unpack logging
    LogMsg      <- log_fns$LogMsg
    LogComment  <- log_fns$LogComment
    LogCode     <- log_fns$LogCode
    CacheInput  <- log_fns$CacheInput
    LastFile    <- log_fns$LastFile

    # Log the code that loads `dataset`, and record it so that exported plot
    # scripts load the same file in the same way.
    # `code` reads `dataset` from `dataFile`: the copy that CacheInput(type) made,
    # unless `fileCode` gives an expression that locates it for the session log.
    LogLoadData <- function(type, code, fileCode = NULL) {
      cached <- LastFile(type)
      r$loadedFile <- cached
      r$loadDataCode <- code
      LogCode(c(
        paste0("dataFile <- ",
               if (is.null(fileCode)) paste0("\"", cached, "\"") else fileCode),
        code
      ))
    }

    # Unpack callbacks (from events.R / consensus.R — use isolate-safe pattern)
    DisplayTreeScores      <- callbacks$DisplayTreeScores
    UpdateKeepNTipsRange   <- callbacks$UpdateKeepNTipsRange
    UpdateDroppedTaxaDisplay <- callbacks$UpdateDroppedTaxaDisplay
    UpdateOutgroupInput    <- callbacks$UpdateOutgroupInput

    # Cross-module shinyjs helpers (target top-level DOM ids, not namespaced)
    parentShow <- function(id) {
      runjs(paste0("$('#", id, "').removeClass('shinyjs-hide').show()"))
    }
    parentHide <- function(id) {
      runjs(paste0("$('#", id, "').hide()"))
    }

    ############################################################################
    # Helper reactives (from data.R)
    ############################################################################

    AnyTrees <- reactive({
      !is.null(r$trees) && length(r$trees) > 0
    })

    HaveData <- reactive({
      !is.null(r$dataset) && length(r$dataset) > 0 &&
        inherits(r$dataset, "phyDat")
    })

    tipLabels <- reactive({
      if (!length(r$trees)) return(character(0L))
      r$trees[[1]][["tip.label"]]
    })

    nChars <- reactive({
      if (HaveData()) {
        as.integer(length(attr(r$dataset, "index")))
      } else {
        0L
      }
    })

    TaxonOrder <- reactive({
      if (HaveData()) {
        names(r$dataset)
      } else {
        tipLabels()
      }
    })

    DatasetMatchesTrees <- reactive({
      length(intersect(names(r$dataset), tipLabels())) == length(r$dataset)
    })

    ############################################################################
    # Tree management (from trees.R)
    ############################################################################

    UpdateNTree <- function(n) {
      # Guard NA too: clearing the nTree numericInput yields NA, so the
      # `n > length(r$allTrees)` test below would evaluate `if (NA)`
      # ("missing value where TRUE/FALSE needed") inside observe(FetchNTree()).
      if (is.null(n) || length(n) == 0 || is.na(n)) return(FALSE)
      if (n > length(r$allTrees)) {
        r$oldNTree <- n
        n <- length(r$allTrees)
      }
      if (r$nTree == n) {
        FALSE
      } else {
        LogMsg("UpdateNTree(", r$nTree, " -> ", n, ")")
        r$nTree <- n
        # isTRUE(): input$nTree is NA if its box has been cleared
        if (!isTRUE(input$nTree == n)) {
          updateNumericInput(session, "nTree", value = n)
        }
        TRUE
      }
    }

    UpdateTreeRange <- function(range) {
      if (is.null(range) || length(range) == 0) return(FALSE)
      if (identical(range, r$treeRange)) {
        FALSE
      } else {
        LogMsg("UpdateTreeRange([", paste(r$treeRange, collapse = ", "),
               "] -> [", paste(range, collapse = ", "), "])")
        r$treeRange <- range
        span <- r$treeRange[2] - r$treeRange[1]
        if (r$nTree > span + 1L) {
          UpdateNTree(span + 1L)
        }
        TRUE
      }
    }

    UpdateActiveTrees <- reactive({
      if (r$updatingTrees) {
        LogMsg("   Skipping UpdateActiveTrees()")
        return()
      }
      r$updatingTrees <- TRUE
      on.exit(r$updatingTrees <- FALSE)
      LogMsg("UpdateActiveTrees()")

      nTrees <- length(r$allTrees)
      if (nTrees == 0L) {
        if (!is.null(r$trees)) {
          r$trees <- NULL
          r$treeHash <- NULL
          DisplayTreeScores()
        }
        return()
      }
      if (r$nTree == nTrees &&
          r$treeRange[1] == 1L && r$treeRange[2] == nTrees) {
        thinnedTrees <- r$allTrees
        if (!is.null(r$allTrees) && !identical(r$trees, thinnedTrees)) {
          LogCode("trees <- allTrees")
        }
      } else {
        rangedTrees <- r$allTrees[r$treeRange[1]:r$treeRange[2]]
        nRanged <- length(rangedTrees)
        # Large sets: WideSample()'s distance matrix would freeze the app for
        # minutes, so sample from evenly spaced trees instead.
        prethin <- PrethinIndex(nRanged, r$nTree)
        if (!is.null(prethin)) {
          rangedTrees <- rangedTrees[prethin]
        }
        # Seed before WideSample() so its Grasp/exact tiers' tie-breaks are
        # reproducible from the logged set.seed() call (T-360).
        thinningSeed <- sample.int(.Machine$integer.max, 1L)
        set.seed(thinningSeed)
        thinnedTrees <- withProgress(
          message = paste("Sampling", r$nTree, "of", nRanged, "trees"),
          value = 0.5,
          WideSample(rangedTrees, r$nTree)
        )

        if (!is.null(r$allTrees) && !identical(r$trees, thinnedTrees)) {
          r$thinningSeed <- thinningSeed
          LogCode(paste0("set.seed(", thinningSeed, ")"))
          LogCode(WideSampleCode("allTrees", r$treeRange, r$nTree,
                                 nAll = nTrees))
          if (!is.null(prethin)) {
            Notification(paste0(
              "Sampled ", r$nTree, " trees from ", length(prethin),
              " evenly spaced among ", nRanged, ". Narrow the tree range to ",
              max(fastSampleAbove, r$nTree),
              " or fewer trees to sample from every tree."),
              type = "message", duration = 10)
          }
        }
      }

      r$trees <- thinnedTrees
      r$treeHash <- rlang::hash(r$trees)

      DisplayTreeScores()

      # Consensus module observes r$treeHash for whichTree, keepNTips,
      # neverDrop, outgroup, droppedTips updates (T-063).

      updateSelectizeInput(session = parent_session,
                           inputId = "treespace-relators",
                           choices = tipLabels(),
                           selected = parent_session$input[["treespace-relators"]])
    })

    UpdateAllTrees <- function(newTrees) {
      LogMsg("UpdateAllTrees()")
      on.exit(LogMsg("/UpdateAllTrees()"), add = TRUE)

      newTrees <- c(newTrees)
      if (length(newTrees) > 1L) {
        newTrees <- RenumberTips(newTrees, newTrees[[1]]$tip.label)
      }
      # 'fastmatch' distinguishes identical names with different encodings
      recode <- length(newTrees) && NeedsRecoding(newTrees[[1]]$tip.label)
      if (recode) {
        newTrees[] <- lapply(newTrees, function(tree) {
          tree$tip.label <- enc2utf8(tree$tip.label)
          tree
        })
      }
      singles <- which(HasSingles(newTrees))
      for (i in singles) {
        newTrees[[i]] <- RemoveSingles(newTrees[[i]])
      }
      if (identical(newTrees, r$newTrees)) {
        LogMsg("   <Trees unchanged; returning>")
        return()
      }
      r$newTrees <- newTrees

      oldNTrees <- length(r$allTrees)

      if (!identical(r$allTrees, newTrees)) {
        # c() gives a list of trees even if newTrees is a single tree
        LogCode("allTrees <- c(newTrees)")
        if (recode) {
          LogCode(RecodeCode("allTrees"))
        }
        if (length(singles)) {
          LogComment("Remove nodes with a single child")
          LogCode(c(
            "RemoveSingles <-",
            deparse(RemoveSingles),
            "for (i in seq_along(allTrees)) {",
            "  allTrees[[i]] <- RemoveSingles(allTrees[[i]])",
            "}"
          ))
        }
        r$allTrees <- newTrees
      }
      nTrees <- length(newTrees)

      if (nTrees != oldNTrees) {
        if (nTrees > 0L) {
          if (!identical(input$treeRange, c(1L, nTrees))) {
            r$oldTreeRange <- input$treeRange
          }
          UpdateTreeRange(c(1L, nTrees))
          updateSliderInput(session, "treeRange",
                            min = 1L, max = nTrees,
                            value = r$treeRange)

          r$oldNTree <- input$nTree
          # A cleared box gives NA: retain the sample size in use
          nRequested <- if (anyNA(input$nTree)) r$nTree else input$nTree
          UpdateNTree(min(max(nRequested, aFewTrees), nTrees))
          updateNumericInput(session, "nTree", max = nTrees,
                             value = r$nTree)
        }
        # When nTrees == 0, skip slider updates — the tree manipulation panel
        # is hidden by the parentHide("manipulateTreeset") call below, so no
        # visible element needs updating and we avoid min > max warnings.
      }

      UpdateActiveTrees()
      if (AnyTrees()) {
        parentShow("manipulateTreeset")
      } else {
        parentHide("manipulateTreeset")
      }
    }

    # Debounced nTree / treeRange watchers
    FetchNTree <- debounce(reactive({
      if (!is.null(r$oldNTree)) {
        if (!identical(input$nTree, r$oldNTree)) {
          r$oldNTree <- NULL
        }
      } else {
        if (UpdateNTree(input$nTree)) {
          UpdateActiveTrees()
        }
      }
    }), typingJiffy)

    FetchTreeRange <- debounce(reactive({
      if (!is.null(r$oldTreeRange)) {
        if (!identical(input$treeRange, r$oldTreeRange)) {
          r$oldTreeRange <- NULL
        }
      } else {
        if (UpdateTreeRange(input$treeRange)) {
          UpdateActiveTrees()
        }
      }
    }), aJiffy)

    # Force evaluation of the debounced reactives
    observe(FetchNTree())
    observe(FetchTreeRange())

    ############################################################################
    # Data loading (from data.R + events.R bindings)
    ############################################################################

    # First row / column of data in a spreadsheet. A cleared box gives NA, which
    # would otherwise unload the dataset: use the default until it is refilled.
    SheetStart <- function(value) {
      if (anyNA(value)) 2L else value
    }

    UpdateData <- reactive({
      source <- input$dataSource
      if (source == "file") {
        if (!r$dataFileVisible) {
          showElement("dataFile")
          r$dataFileVisible <- TRUE
          dfId <- session$ns("dataFile")
          runjs(paste0("console.log($('#", dfId, "-label'));"))
          runjs(paste0(
            "$('#", dfId, "-label').parent()",
            ".css({'outline': 'dashed #428bca 20px', ",
            "'width': '100%'})",
            ".animate({'outline-width': '0px'}, 'slow');"))
          return()
        }

        fileInput <- input$dataFile
        r$dataset <- NULL
        r$chars <- NULL
        r$charNotes <- NULL # Not every format has notes to replace these
        if (is.null(fileInput)) {
          Notification(type = "error", "No data file selected")
          return("No data file selected.")
        }
        dataFile <- fileInput$datapath
        if (is.null(dataFile)) {
          Notification(type = "error", "No data file found.")
          return("No data file specified.")
        }

        LogMsg("UpdateData(): from file")
        r$sortTrees <- FALSE
        r$readDataFile <- NULL
        r$loadedFile <- NULL
        r$loadDataCode <- NULL
        r$bestSearchScore <- NULL

        # Why the file could not be read, to tell the user
        readProblem <- NULL
        isSheet <- length(grep("\\.xlsx?$", dataFile, ignore.case = TRUE)) > 0
        if (isSheet) {
          if (!requireNamespace("readxl", quietly = TRUE)) {
            install.packages("readxl")
          }
          showElement("readxl_options")

          r$dataset <- tryCatch({
            sheets <- readxl::excel_sheets(dataFile)
            updateSelectInput(session,
                              inputId = "readxl_sheet",
                              choices = setNames(sheets, sheets),
                              selected = if (input$readxl_sheet %in% sheets) {
                                input$readxl_sheet
                              } else {
                                sheets[1]
                              })

            tibble <- readxl::read_excel(
              path = dataFile,
              sheet = match(input$readxl_sheet, sheets, nomatch = 1L),
              skip = max(0L, SheetStart(input$readxlSkip) - 2L),
              .name_repair = "minimal",
              col_types = "text"
            )

            firstCol <- SheetStart(input$readxlSkipCols) - 1L
            if (firstCol < 1L) {
              stop("the first character column must be 2 or higher, ",
                   "as taxon names are read from the column before it.")
            }
            if (ncol(tibble) <= firstCol) {
              stop("no characters found. ", checkStart)
            }
            trimmed <- TrimSheet(tibble)
            spaces <- !identical(trimmed, tibble)
            tibble <- trimmed
            chars <- colnames(tibble)[-seq_len(firstCol)]
            taxNames <- gsub(" ", "_", trimws(tibble[[firstCol]]))
            ShowFirst <- function(x) {
              htmltools::htmlEscape(paste(head(x, 3), collapse = ", "))
            }
            output$readxl_taxa <- renderUI(HTML(paste(
              "<em>Taxon names</em>:",
              ShowFirst(taxNames[!is.na(taxNames)]), "...\n")))
            output$readxl_chars <- renderUI(HTML(paste(
              "<em>Character names</em>:",
              ShowFirst(chars), "...")))
            r$chars <- chars

            codings <- SheetToMatrix(tibble, firstCol)
            blankTaxa <- attr(codings, "blankTaxa")
            blankRows <- attr(codings, "blankRows")
            attr(codings, "blankTaxa") <- attr(codings, "blankRows") <- NULL
            dat <- MatrixToPhyDat(codings)
            if (attr(dat, "nr") == 0) {
              stop("No characters loaded; throw error")
            }

            LogComment("Load data from spreadsheet", 2)
            if (r$excelFiles == 0 ||
                tools::md5sum(dataFile) !=
                tools::md5sum(paste0(tempdir(), "/", LastFile("excel")))) {
              CacheInput("excel", dataFile)
            }
            LogLoadData("excel", c(
              "excelSheet <- readxl::read_excel(",
              "  path = dataFile,",
              paste0("  sheet = ",
                     match(input$readxl_sheet, sheets, 1L), ","),
              paste0("  skip = ", max(0L, SheetStart(input$readxlSkip) - 2L),
                     ","),
              "  .name_repair = \"minimal\",",
              "  col_types = \"text\"",
              ")",
              if (spaces) c(
                "# Remove non-breaking spaces from around the text in each cell",
                "excelSheet[] <- lapply(excelSheet, function(cells) {",
                "  cells <- trimws(cells, whitespace = \"[\\\\h\\\\v]\")",
                "  replace(cells, cells %in% \"\", NA)",
                "})"
              ),
              if (blankRows) c(
                "# Ignore blank rows",
                paste0("excelSheet <- excelSheet[!is.na(excelSheet[[",
                       firstCol, "]]), ]")
              ),
              paste0("dat <- as.matrix(excelSheet[, -seq_len(",
                     firstCol, ")])"),
              if (length(blankTaxa)) {
                "dat[is.na(dat)] <- \"?\" # Treat blank cells as missing data"
              },
              paste0("rownames(dat) <- gsub(\" \", \"_\", trimws(excelSheet[[",
                     firstCol, "]]))"),
              "dataset <- MatrixToPhyDat(dat)"
            ))

            if (length(blankTaxa)) {
              Notification(type = "warning", duration = 10, paste0(
                "Blank cells treated as missing data (?) in: ",
                ListTaxa(blankTaxa), "."))
            }

            dat
          }, error = function(e) {
            readProblem <<- conditionMessage(e)
            NULL
          })
        } else {
          hideElement("readxl_options")
        }

        if (is.null(r$dataset) && !isSheet) suppressWarnings({
          r$dataset <- tryCatch({
            r$readDataFile <- "ReadTntAsPhyDat(dataFile)"
            ReadTntAsPhyDat(dataFile)
          }, error = function(e) tryCatch({
            r$chars <- tryCatch(
              ReadCharacters(dataFile),
              error = function(e) {
                Notification(type = "error",
                             "Error reading characters from file")
                NULL
              })

            r$charNotes <- tryCatch(
              ReadNotes(dataFile),
              error = function(e) {
                Notification(type = "error",
                             "Error reading character notes")
                NULL
              })

            r$readDataFile <- "ReadAsPhyDat(dataFile)"
            repeated <- NULL
            dat <- withCallingHandlers(
              ReadAsPhyDat(dataFile),
              warning = function(w) {
                # Reported by TreeTools > 2.5.0
                if (grepl("listed more than once", conditionMessage(w))) {
                  repeated <<- conditionMessage(w)
                }
              })
            if (is.null(repeated)) {
              # Earlier versions of TreeTools merge repeated taxa silently
              nTax <- NexusNTax(dataFile)
              if (!is.na(nTax) && nTax != length(dat)) {
                repeated <- paste0(
                  "File specifies ", nTax, " taxa (NTAX), but ", length(dat),
                  " were loaded. Is a taxon missing, or listed twice?")
              }
            }
            if (!is.null(repeated)) {
              Notification(type = "warning", repeated)
            }
            dat
          }, error = function(e) {
            # ReadCharacters() returns a list if it finds no matrix
            readProblem <<- if (is.null(r$chars) || is.list(r$chars)) {
              "no character matrix found."
            } else {
              conditionMessage(e)
            }
            r$readDataFile <- NULL
            NULL
          }))

          if (!is.null(r$dataset)) {
            LogComment("Load data from file", 2)
            CacheInput("data", dataFile)
            LogLoadData("data", paste0("dataset <- ", r$readDataFile))
          }
        })
      } else {
        LogMsg("UpdateData(): from package")

        r$sortTrees <- TRUE
        r$bestSearchScore <- NULL

        r$dataFileVisible <- FALSE
        hideElement("dataFile")

        dataFile <- system.file(paste0("datasets/", source, ".nex"),
                                package = "TreeSearch")
        CacheInput("data", dataFile)
        r$chars <- ReadCharacters(dataFile)
        r$charNotes <- ReadNotes(dataFile)
        r$readDataFile <- "ReadAsPhyDat(dataFile)"
        r$dataset <- ReadAsPhyDat(dataFile)
        LogComment("Load dataset file from TreeSearch package")
        LogLoadData("data", "dataset <- ReadAsPhyDat(dataFile)",
                    paste0("system.file(\"datasets/", source,
                           ".nex\", package = \"TreeSearch\")"))
      }

      if (is.null(r$dataset)) {
        Notification(type = "error", duration = 10, paste(
          c("Could not read data from file", readProblem), collapse = ": "))
        # Consensus module observes nChars() for plottedChar/searchChar (T-063)
        return("Could not read data from file")
      } else {
        Notification(type = "message",
                     paste("Loaded", nChars(), "characters and",
                           length(r$dataset), "taxa"))
        # Consensus module observes nChars() for plottedChar/searchChar (T-063)
      }

      tryCatch({
        # suppressWarnings: ape::read.nexus emits a spurious recycling warning
        # when a NEXUS file has unequal counts of [ and ] comment brackets on
        # a line (upstream ape bug; does not affect parsing correctness).
        dataFileTrees <- suppressWarnings(read.nexus(dataFile))
        if (!EnoughLeaves(dataFileTrees)) {
          Notification(tooFewLeaves, type = "error")
          stop(tooFewLeaves)
        }
        LogComment("Read trees from dataset file")
        LogCode("newTrees <- read.nexus(dataFile)")
        UpdateAllTrees(dataFileTrees)
        r$treeLoads <- r$treeLoads + 1L
        CacheInput("tree", dataFile)
        r$readTreeFile <- "read.nexus(treeFile)"
      }, error = function(e) {
        # Data file has no trees — clear stale trees only if they don't
        # match the new dataset (prevents blank plot from incompatible tips).
        # Keep trees if they match (e.g., re-selecting same dataset after search).
        if (AnyTrees() && !DatasetMatchesTrees()) {
          UpdateAllTrees(list())
        }
      })
      if (AnyTrees() && DatasetMatchesTrees()) {
        parentShow("displayConfig")
      }
      # Button labels reactively managed by mod_search.R

      DisplayTreeScores()
    })

    ############################################################################
    # Tree file loading (from events.R)
    ############################################################################

    observeEvent(input$treeFile, {
      tmpFile <- input$treeFile$datapath
      newTrees <- tryCatch({
        r$readTreeFile <- "read.tree(treeFile)"
        LogMsg("Trying read.tree()")
        ReadNewick(tmpFile)
      },
      error = function(x) tryCatch({
        r$readTreeFile <- "read.nexus(treeFile)"
        LogMsg("Trying read.nexus()")
        suppressWarnings(read.nexus(tmpFile))
      },
      error = function(err) tryCatch({
        if (grepl("NA/NaN argument", err)) {
          LogMsg("Terminating tree block")
          withEnd <- tempfile()
          on.exit(unlink(withEnd))
          # suppressWarnings: readLines emits "incomplete final line" warning
          # for files without trailing newline; benign, does not affect parsing.
          writeLines(c(suppressWarnings(readLines(tmpFile)), "\nEND;"), withEnd)
          terminated <- read.nexus(withEnd)
          # Exported scripts read a copy of this file
          file.copy(withEnd, tmpFile, overwrite = TRUE)
          terminated
        } else {
          stop("Next handler, please")
        }
      },
      error = function(x) {
        tnt <- ReadTntFile(tmpFile, r$dataset)
        if (!is.null(tnt)) {
          r$readTreeFile <- tnt$code
          if (grepl("tipLabels", tnt$code, fixed = TRUE)) {
            Notification("Inferring tip labels from dataset", type = "warning")
          }
        }
        tnt$trees
      })))

      if (is.null(newTrees)) {
        # No trees found: check whether the file is a data file uploaded to
        # the wrong input.  Mirror the data-loader fallback chain
        # (ReadTntAsPhyDat → ReadAsPhyDat).
        autoData <- tryCatch({
          r$readDataFile <- "ReadTntAsPhyDat(dataFile)"
          suppressWarnings(ReadTntAsPhyDat(tmpFile))
        }, error = function(e) tryCatch({
          r$readDataFile <- "ReadAsPhyDat(dataFile)"
          suppressWarnings(ReadAsPhyDat(tmpFile))
        }, error = function(e) NULL))
        if (!is.null(autoData)) {
          # Treat as a data file: load it as the active dataset.
          # observeEvent(r$dataset) handles tree-clearing + hash update.
          r$dataset         <- autoData
          r$chars           <- tryCatch(suppressWarnings(ReadCharacters(tmpFile)),
                                        error = function(e) NULL)
          r$charNotes       <- tryCatch(suppressWarnings(ReadNotes(tmpFile)),
                                        error = function(e) NULL)
          LogComment("Load data from file", 2)
          CacheInput("data", tmpFile)
          LogLoadData("data", paste0("dataset <- ", r$readDataFile))
          r$sortTrees       <- FALSE
          r$bestSearchScore <- NULL
          Notification(
            paste0("No trees found \u2014 loaded ",
                   length(autoData), " taxa and ",
                   length(attr(autoData, "index")), " characters as dataset"),
            type = "message"
          )
        } else {
          Notification(
            if (IsTntTrees(tmpFile)) {
              paste("Could not match trees to taxa. If they refer to taxa by",
                    "number, first load the corresponding dataset.")
            } else {
              "Trees not in a recognized format"
            }, type = "error")
        }
      } else if (!EnoughLeaves(newTrees)) {
        Notification(tooFewLeaves, type = "error")
      } else {
        LogComment("Load tree from file", 2)
        CacheInput("tree", tmpFile)
        LogCode(paste0("treeFile <- \"", LastFile("tree"), "\""))
        LogCode(paste0("newTrees <- ", r$readTreeFile))

        # An error here would otherwise escape the observer and end the
        # session, greying out the app with no message.
        loaded <- tryCatch({
          UpdateAllTrees(newTrees)
          TRUE
        }, error = function(e) {
          # UpdateAllTrees() records newTrees before it fails: forget them, so
          # that re-uploading the file is not skipped as "unchanged".
          r$newTrees <- NULL
          Notification(paste("Read", length(newTrees),
                             "trees, but could not process them:",
                             conditionMessage(e)),
                       type = "error", duration = NULL)
          FALSE
        })

        if (loaded) {
          r$treeLoads <- r$treeLoads + 1L
          # These trees are not search results: old run counts and best score no
          # longer apply, and the next search must replace the trees, not add to
          # them.
          r$searchTotalHits <- 0L
          r$searchTotalReps <- 0L
          r$searchReplicateScores <- numeric(0)
          r$bestSearchScore <- NULL
          r$searchLastImprovedRep <- NULL
          r$searchConsensusStable <- FALSE
          r$searchTimedOut <- FALSE
          r$searchCount <- 0L
          DisplayTreeScores() # Last drawn before the counts were reset

          removeModal()
          Notification(paste("Loaded", length(r$allTrees), "trees",
                             if (length(r$trees) < length(r$allTrees)) {
                               paste0("(", length(r$trees), " sampled)")
                             }),
                       type = "message")
          # Button labels reactively managed by mod_search.R
          parentShow("displayConfig")
        }
      }
    })

    ############################################################################
    # Data event bindings (from events.R)
    ############################################################################

    observeEvent(input$dataSource, UpdateData(), ignoreInit = TRUE)
    observeEvent(input$dataFile, UpdateData(), ignoreInit = TRUE)
    observeEvent(input$readxl_sheet, UpdateData(), ignoreInit = TRUE)
    observeEvent(input$readxlSkip, UpdateData(), ignoreInit = TRUE)
    observeEvent(input$readxlSkipCols, UpdateData(), ignoreInit = TRUE)

    # ignoreNULL: `r$dataset` becomes NULL if a file could not be read
    observeEvent(r$dataset, ignoreNULL = FALSE, {
      if (is.null(r$dataset)) {
        r$dataHash <- NULL
        return()
      }
      r$dataHash <- rlang::hash(r$dataset)
      # Clear stale trees only when they are incompatible with the new dataset.
      # UpdateData() may call UpdateAllTrees() *before* this observer fires, so
      # trees from the same .nex file are already in r$allTrees and are
      # compatible. Unconditionally clearing them blanks the plot and resets
      # the tree count to 0 for all 31 bundled example datasets (T-151).
      if (!HaveData() || !DatasetMatchesTrees()) {
        r$allTrees <- NULL
        r$trees <- NULL
        r$treeHash <- NULL
        r$newTrees <- NULL
        parentHide("manipulateTreeset")
      }
      # Search stat reset + timeout default handled by mod_search.R
    })

    ############################################################################
    # Return reactives/functions for other modules
    ############################################################################

    list(
      AnyTrees            = AnyTrees,
      HaveData            = HaveData,
      tipLabels           = tipLabels,
      nChars              = nChars,
      TaxonOrder          = TaxonOrder,
      DatasetMatchesTrees = DatasetMatchesTrees,
      UpdateAllTrees      = UpdateAllTrees,
      UpdateActiveTrees   = UpdateActiveTrees,
      dataSource          = reactive(input$dataSource)
    )
  })
}
