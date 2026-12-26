# Module: Search
#
# Owns: searchTask (ExtendedTask), StartSearch(), result observer, search
# config modal, scoring, and weighting logic.
#
# Owns inputs: go, modalGo, searchConfig, effort, maxReplicates,
#   targetHits, timeout, epsilon, searchWithout, implied.weights, concavity,
#   nThreads, inapplicable, hsjAlpha.
#
# Reactive args:
#   r              AppState reactiveValues
#   AnyTrees       reactive (from trees.R)
#   HaveData       reactive (from trees.R)
#   UpdateAllTrees function (from trees.R)
#   log_fns        named list: LogMsg, LogCode, LogComment
#
# Returns a list of reactives/functions consumed by other server files:
#   scores, concavity, hierarchyCode, DisplayTreeScores

# ---------------------------------------------------------------------------
# Character hierarchies (HSJ and x-transformation)
# ---------------------------------------------------------------------------

# Character names from `r$chars`, which is a matrix with one named column per
# character when read by ReadCharacters(), but a vector of names when read from
# a spreadsheet.
CharacterNames <- function(chars) {
  if (is.matrix(chars)) colnames(chars) else as.character(chars)
}

# Detect the hierarchy denoted by character names.
# Returns a list: `hierarchy`, or NULL if none is available; `problem`, text
# explaining why; and `warning`, text of any warnings.
DetectHierarchy <- function(charNames) {
  if (length(charNames) == 0L) {
    return(list(
      problem = "No character names available for hierarchy auto-detection."
    ))
  }
  warnings <- character(0)
  tryCatch({
    hierarchy <- withCallingHandlers(
      HierarchyFromNames(charNames),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(
      hierarchy = hierarchy,
      problem = if (is.null(hierarchy)) paste(
        "No hierarchy detected. Character names must follow the convention",
        "sup_<tag> (primary) and sub_<tag>[_<suffix>] (secondary);",
        "see ?HierarchyFromNames."
      ),
      warning = if (length(warnings)) paste(warnings, collapse = " ")
    )
  }, error = function(e) list(problem = conditionMessage(e)))
}

# R code that reproduces a CharacterHierarchy, for the session log
HierarchyCode <- function(hierarchy) {
  Block <- function(node) {
    subControllers <- vapply(node$children, `[[`, integer(1), "controlling")
    dependents <- as.integer(setdiff(node$dependents, subControllers))
    paste0("\"", node$controlling, "\" = ", if (length(node$children)) {
      paste0("list(", paste(c(dependents, vapply(node$children, Block, "")),
                            collapse = ", "), ")")
    } else {
      paste(deparse(dependents), collapse = "")
    })
  }
  paste0("CharacterHierarchy(",
         paste(vapply(unclass(hierarchy), Block, ""), collapse = ", "), ")")
}

# ---------------------------------------------------------------------------
# UI — returns a named list so scattered elements can be placed individually
# in ui.R (same pattern as downloads_ui).
# ---------------------------------------------------------------------------
search_ui <- function(id) {
  ns <- NS(id)
  list(
    label   = tags$label("Search", class = "control-label",
                          style = "display: block; margin-top: -15px;"),
    config  = actionButton(ns("searchConfig"), "Configure",
                           icon = Icon("gears")),
    go      = hidden(actionButton(ns("go"), "Search",
                                  icon = Icon("magnifying-glass"))),
    cancel  = hidden(actionButton(ns("cancel"), "Stop",
                                  icon = Icon("circle-stop"),
                                  class = "btn-danger btn-sm",
                                  style = "margin-left: 4px;")),
    results = htmlOutput(ns("results"))
  )
}

# ---------------------------------------------------------------------------
# Topology comparison
# ---------------------------------------------------------------------------

# One string per tree, equal if trees have the same unrooted topology. Based on
# splits, so ignores the position of the root, the rotation and numbering of
# nodes, the order of tips, and branch lengths (T-313). Unlike as.TreeNumber(),
# this supports polytomies.
TopologyKeys <- function(trees) {
  leaves <- TipLabels(trees[[1]])
  vapply(trees, function(tree) {
    splits <- PolarizeSplits(as.Splits(tree, leaves), 1L)
    # unique(): the same split may occur on both sides of the root
    paste(sort(unique(apply(unclass(splits), 1, paste, collapse = ""))),
          collapse = " ")
  }, character(1L))
}

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
search_server <- function(id, r, AnyTrees, HaveData, UpdateAllTrees, log_fns) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Unpack logging functions
    LogMsg     <- log_fns$LogMsg
    LogCode    <- log_fns$LogCode
    LogComment <- log_fns$LogComment

    ##########################################################################
    # Local helpers
    ##########################################################################

    DatasetTips <- reactive(names(r$dataset))
    SearchTips  <- reactive(setdiff(DatasetTips(), r$searchWithout))

    # Adaptive note under the targetHits slider (shown inside config modal)
    output$targetHitsNote <- renderUI({
      N <- input$targetHits
      if (is.null(N) || N < 1L) return(NULL)
      # Worst-case miss probability: lim_{R->inf} (1 - N/R)^R = exp(-N)
      helpText(title = paste0(
                 "Theoretical worst-case: exp(-", N,
                 "). After searching, the results panel uses actual hit counts."
               ),
               paste0("Probability of missing best score: ",
                      FormatMissProb(exp(-N))))
    })

    ##########################################################################
    # Weighting / concavity
    ##########################################################################

    weighting <- reactive(
      if (length(input$implied.weights) > 0) {
        input$implied.weights
      } else {
        "xpiwe"
      }
    )

    wtType <- reactive(paste0(
      switch(weighting(),
             "xpiwe" = paste0("k = ", signif(concavity(), 3)),
             "on" = paste0("k = ", signif(concavity(), 3)),
             "off" = "EW",
             "prof" = "PP"),
      switch(inapplicable(),
             "hsj" = paste0(", HSJ, \u03b1 = ", hsjAlpha()),
             "xform" = ", x-transformation")
    ))

    concavity <- reactive({
      kExp <- if (length(input$concavity)) input$concavity else 1
      switch(weighting(),
             "xpiwe" = 10 ^ kExp,
             "on" = 10 ^ kExp,
             "off" = Inf,
             "prof" = "profile")
    })

    # Whether to apply extended implied weighting (missing-entries correction)
    extendedIw <- reactive(identical(weighting(), "xpiwe"))

    # A numericInput is NULL until the config modal is first opened, and NA once
    # its box has been cleared: fall back to the default in either case.
    NumberOr <- function(value, default) {
      if (length(value) == 1L && !is.na(value)) value else default
    }

    epsilon <- reactive(max(0, NumberOr(input$epsilon, 0)))

    # Minutes. Set according to the dataset, until changed in the config modal,
    # whose slider does not exist (so can't be updated) until the modal opens.
    timeout <- reactiveVal(5)
    observeEvent(input$timeout, timeout(input$timeout))

    tolerance <- reactive({
      if (epsilon() == 0) sqrt(.Machine$double.eps) else epsilon()
    })

    # Show/hide concavity slider when weighting mode changes
    observeEvent(input$implied.weights, {
      switch(input$implied.weights,
             "xpiwe" = , "on" = show("concavity"),
             hide("concavity")
      )
      # Weighting mode changed: old run counts no longer apply; keep trees
      r$searchTotalHits <- 0L
      r$searchTotalReps <- 0L
      r$searchReplicateScores <- numeric(0)
      r$bestSearchScore  <- NULL
      r$searchLastImprovedRep <- NULL
      r$searchConsensusStable <- FALSE
      r$searchTimedOut <- FALSE
      DisplayTreeScores()
    })

    observeEvent(input$concavity, {
      # Concavity constant changed: old run counts no longer apply; keep trees
      r$searchTotalHits <- 0L
      r$searchTotalReps <- 0L
      r$searchReplicateScores <- numeric(0)
      r$bestSearchScore  <- NULL
      r$searchLastImprovedRep <- NULL
      r$searchConsensusStable <- FALSE
      r$searchTimedOut <- FALSE
      DisplayTreeScores()
    }, ignoreInit = TRUE)

    ##########################################################################
    # Inapplicable characters
    ##########################################################################

    inapplicable <- reactive(
      if (length(input$inapplicable)) input$inapplicable else "bgs"
    )

    hsjAlpha <- reactive(
      if (length(input$hsjAlpha)) as.double(input$hsjAlpha) else 1
    )

    detected <- reactive(DetectHierarchy(CharacterNames(r$chars)))

    # Hierarchy employed when scoring trees; NULL if the method needs none
    hierarchy <- reactive(
      if (!identical(inapplicable(), "bgs")) detected()$hierarchy
    )

    # Why the selected method cannot be used with the current data and settings;
    # NULL if it can.
    methodProblem <- reactive({
      if (identical(inapplicable(), "bgs")) {
        NULL
      } else if (!is.null(detected()$problem)) {
        detected()$problem
      } else if (!identical(weighting(), "off")) {
        paste("This method is only available with equal weighting:",
              "set \u201cStep weighting\u201d to \u201cEqual\u201d.")
      } else if (identical(inapplicable(), "hsj") &&
                 !isTRUE(hsjAlpha() >= 0 && hsjAlpha() <= 1)) {
        "The HSJ \u03b1 parameter must be between 0 and 1."
      } else if (HaveData()) {
        tryCatch({
          ValidateHierarchy(hierarchy(), r$dataset[SearchTips()])
          NULL
        }, error = conditionMessage)
      }
    })

    # Arguments to TreeLength() that specify the inapplicable method
    inapplicableArgs <- reactive(
      if (!identical(inapplicable(), "bgs")) {
        c(list(hierarchy = hierarchy(), inapplicable = inapplicable()),
          if (identical(inapplicable(), "hsj")) list(hsj_alpha = hsjAlpha()))
      }
    )

    # The same arguments, as code for the session log
    hierarchyCode <- reactive({
      args <- inapplicableArgs()
      if (!is.null(args$hierarchy)) {
        c(paste0("hierarchy = ", HierarchyCode(args$hierarchy)),
          paste0("inapplicable = \"", args$inapplicable, "\""),
          if (!is.null(args$hsj_alpha)) {
            paste0("hsj_alpha = ", args$hsj_alpha)
          })
      }
    })

    # Score trees under the selected settings
    ScoreTrees <- function(trees, dataset) {
      do.call(TreeLength, c(
        list(RootTree(trees, 1), dataset, concavity = concavity(),
             extended_iw = extendedIw()),
        inapplicableArgs()
      ))
    }

    # Show/hide hsjAlpha input when inapplicable method changes
    observeEvent(input$inapplicable, {
      if (identical(input$inapplicable, "hsj")) {
        show("hsjAlpha")
      } else {
        hide("hsjAlpha")
      }
    }, ignoreInit = TRUE)

    # Compare with the previous method, as opening the config modal creates
    # these inputs without changing the settings they represent.
    scoredMethod <- reactiveVal(list("bgs", NULL))
    observe({
      method <- list(inapplicable(),
                     if (identical(inapplicable(), "hsj")) hsjAlpha())
      isolate({
        if (!identical(method, scoredMethod())) {
          scoredMethod(method)
          # Scoring method changed: old run counts and best score no longer
          # apply; keep trees
          r$searchTotalHits <- 0L
          r$searchTotalReps <- 0L
          r$searchReplicateScores <- numeric(0)
          r$bestSearchScore  <- NULL
          r$searchLastImprovedRep <- NULL
          r$searchConsensusStable <- FALSE
          r$searchTimedOut <- FALSE
          DisplayTreeScores()
        }
      })
    })

    # Dynamic help text for hierarchy detection (shown inside config modal)
    output$hierarchyInfo <- renderUI({
      if (identical(inapplicable(), "bgs")) return(NULL)
      h <- hierarchy()
      problem <- methodProblem()
      tagList(
        if (!is.null(h)) {
          helpText(paste0(
            "Detected ", length(h), " hierarchy block(s) covering ",
            length(HierarchyChars(h)), " character(s)."
          ))
        },
        if (!is.null(detected()$warning)) {
          helpText(class = "text-warning", detected()$warning)
        },
        if (!is.null(problem)) helpText(class = "text-danger", problem)
      )
    })

    ##########################################################################
    # Async profile data preparation (with progress + cancel)
    ##########################################################################

    profileDataset      <- reactiveVal(NULL)
    profileDataHash     <- reactiveVal(NULL)
    profileNotification <- reactiveVal(NULL)
    profileProgressFile <- reactiveVal(NULL)
    profileCancelFile   <- reactiveVal(NULL)
    # T-309: hash of the dataset actually sent to prep, captured at invoke time.
    # Compared with r$dataHash at completion so that results are discarded if
    # the dataset was swapped *during* prep.
    profilePrepHash     <- reactiveVal(NULL)
    # Is a search waiting for preparation to finish?  Set when the user asks for
    # a search; cleared once it starts, or by anything that calls it off.
    profileSearchPending <- reactiveVal(FALSE)

    # PrepareDataProfile() signals a condition after each pattern, which lets us
    # report progress and check for the cancel file.  Returns NULL if cancelled.
    profilePrepTask <- ExtendedTask$new(
      function(dataset, progressPath, cancelPath) {
        future::future({
          # If the session has ended, nobody else will remove these files
          on.exit(unlink(c(progressPath, cancelPath)))
          tryCatch(
            withCallingHandlers(
              TreeSearch::PrepareDataProfile(dataset),
              TreeSearchProfileProgress = function(cond) {
                if (file.exists(cancelPath)) {
                  stop(errorCondition("Profile preparation cancelled",
                                      class = "profilePrepCancelled"))
                }
                writeLines(paste(cond$done, cond$total), progressPath)
              }
            ),
            profilePrepCancelled = function(e) NULL
          )
        }, seed = TRUE, conditions = character(0))
      }
    )

    ProfilePrepRunning <- function() {
      identical(isolate(profilePrepTask$status()), "running")
    }

    # Call off any waiting search, and signal any running preparation to stop.
    # The worker notices once it completes the pattern it is working on.
    # Returns TRUE if a search was waiting.
    CancelProfilePrep <- function() {
      wasPending <- isolate(profileSearchPending())
      profileSearchPending(FALSE)
      nid <- isolate(profileNotification())
      if (!is.null(nid)) {
        removeNotification(nid)
        profileNotification(NULL)
      }
      cf <- isolate(profileCancelFile())
      if (!is.null(cf) && !file.exists(cf)) {
        file.create(cf)
      }
      if (wasPending) {
        shinyjs::hide("cancel")
      }
      wasPending
    }

    # Start async profile data preparation. Called from StartSearch() when the
    # user requests profile scoring and data hasn't been prepared yet. NOT
    # triggered eagerly on mode change: deferred until the user actually starts
    # a search. The search itself begins when preparation completes.
    StartProfilePrep <- function(dataset) {
      profileSearchPending(TRUE)
      shinyjs::show("cancel")
      if (is.null(profileNotification())) {
        profileNotification(
          showNotification("Preparing profile scores\u2026",
                           duration = NULL, type = "message")
        )
      }
      if (ProfilePrepRunning()) {
        # Either this dataset is already being prepared, or a cancelled
        # preparation is winding down. Either way, the completion observer
        # calls StartSearch() again.
        return(invisible())
      }

      profileDataset(NULL)
      LogMsg("Starting async profile data preparation")

      progPath <- tempfile("ts_profile_prog_", fileext = ".txt")
      cancPath <- tempfile("ts_profile_cancel_", fileext = ".signal")
      profileProgressFile(progPath)
      profileCancelFile(cancPath)
      profilePrepHash(rlang::hash(dataset))  # T-309: remember what we prepared
      profilePrepTask$invoke(dataset, progPath, cancPath)
      invisible()
    }

    # Poll progress file and update notification while profile prep runs
    observe({
      progFile <- profileProgressFile()
      nid <- profileNotification()
      if (is.null(progFile) || is.null(nid)) return()
      invalidateLater(500)
      if (!file.exists(progFile)) return() # No pattern completed yet
      progress <- tryCatch(
        readLines(progFile, warn = FALSE), error = function(e) NULL
      )
      if (is.null(progress) || length(progress) == 0L || !nzchar(progress[1])) {
        return()
      }
      parts <- strsplit(trimws(progress[1]), "\\s+")[[1]]
      if (length(parts) != 2L) return()
      current <- suppressWarnings(as.integer(parts[1]))
      total   <- suppressWarnings(as.integer(parts[2]))
      if (is.na(current) || is.na(total) || total < 1L) return()
      pct <- round(100 * current / total)
      showNotification(
        id = nid,
        paste0("Preparing profile scores\u2026 ", current, "/", total,
               " patterns (", pct, "%)"),
        duration = NULL, type = "message"
      )
    })

    # Process profile preparation result
    observe({
      result <- tryCatch(
        profilePrepTask$result(),
        error = function(e) {
          if (inherits(e, "shiny.silent.error")) stop(e)
          LogMsg("Profile data preparation failed: ", conditionMessage(e))
          e
        }
      )
      isolate({
        nid <- profileNotification()
        if (!is.null(nid)) {
          removeNotification(nid)
          profileNotification(NULL)
        }
        # Clean up temp files
        pf <- profileProgressFile()
        if (!is.null(pf)) {
          suppressWarnings(file.remove(pf))
          profileProgressFile(NULL)
        }
        cf <- profileCancelFile()
        if (!is.null(cf)) {
          suppressWarnings(file.remove(cf))
          profileCancelFile(NULL)
        }
        # T-309: ignore the result if another dataset has since been loaded.
        isCurrent <- identical(profilePrepHash(), r$dataHash)
        failed <- isCurrent && inherits(result, "error")
        if (failed) {
          Notification(paste("Could not prepare profile scores:",
                             conditionMessage(result)), type = "error")
        } else if (isCurrent && !is.null(result)) {
          profileDataset(result)
          profileDataHash(profilePrepHash())
        }
        searchPending <- profileSearchPending()
        profileSearchPending(FALSE)
        if (searchPending) {
          shinyjs::hide("cancel")
        }
        if (searchPending && !failed) {
          # Start the search that was deferred for profile preparation.
          # If the data are now prepared, it begins at once; if this was the
          # tail of a cancelled preparation, StartSearch() prepares afresh.
          StartSearch()
        } else {
          DisplayTreeScores()
        }
      })
    })

    # Cancel profile prep if user switches away from profile mode
    observe({
      if (!identical(concavity(), "profile")) {
        CancelProfilePrep()
      }
    })

    ##########################################################################
    # Scores
    ##########################################################################

    scores <- reactive({
      if (!HaveData() || !AnyTrees()) {
        return(NULL)
      }
      if (!is.null(methodProblem())) {
        return(NULL)
      }
      conc <- concavity()
      ds <- if (identical(conc, "profile")) {
        pd <- profileDataset()
        if (is.null(pd)) return(NULL)
        pd
      } else {
        r$dataset
      }
      uncoded <- setdiff(TipLabels(r$trees[[1]]), names(ds))
      if (length(uncoded)) {
        Notification(type = "warning", paste0(
          "Trees can't be scored, as the dataset lacks ", length(uncoded),
          " of their taxa: ", ListTaxa(uncoded)))
        return(NULL)
      }
      PutTree(r$trees)
      PutData(ds)
      useXpiwe <- extendedIw()
      LogMsg("scores(): Recalculating scores with k = ", conc,
             if (useXpiwe) " (extended)")
      tryCatch(
        signif(ScoreTrees(r$trees, ds)),
        error = function (x) {
          if (HaveData() && AnyTrees()) {
            # Pass message as a value: cli interprets {braces} in its message text
            msg <- conditionMessage(x)
            cli::cli_alert_danger("{msg}")
            if (grepl("must be binary", msg, fixed = TRUE)) {
              Notification(type = "warning",
                           "Trees can't be scored, as some are not fully resolved")
            } else {
              Notification(type = "error", msg)
            }
          }
          NULL
       })
    })

    ##########################################################################
    # DisplayTreeScores
    ##########################################################################

    DisplayTreeScores <- function () {
      # Don't overwrite "Searching..." indicator while a search is running.
      # Guard on both fields: searchNotification can be NULL if the
      # notification was dismissed externally, but searchInProgress is the
      # authoritative flag.
      if (!is.null(r$searchNotification) || isTRUE(r$searchInProgress)) return(invisible())
      LogMsg("DisplayTreeScores()")
      treeScores <- scores()
      score <- if (!is.null(methodProblem())) {
        paste0("; not scored. ", htmltools::htmlEscape(methodProblem()))
      } else if (is.null(treeScores) && identical(concavity(), "profile") &&
                   is.null(profileDataset()) && HaveData() && AnyTrees()) {
        "; profile scores available after search"
      } else if (is.null(treeScores)) {
        "; could not be scored from dataset"
      } else if (length(unique(treeScores)) == 1) {
        paste0(", each with score ", treeScores[1], " (", wtType(), ")")
      } else {
        paste0(" with scores ", min(treeScores), " to ", max(treeScores),
               " (", wtType(), ")")
      }

      msg <- paste0(
        length(r$allTrees), " trees in memory: ",
        length(r$trees), " sampled",
        score
      )
      stopReason <- if (isTRUE(r$searchConsensusStable)) {
        "consensus"
      } else if (isTRUE(r$searchTimedOut)) {
        "timeout"
      }
      confText <- SearchConfidenceText(r$searchTotalHits, r$searchTotalReps,
                                        r$searchCount,
                                        nTopologies = length(r$allTrees),
                                        lastImprovedRep = r$searchLastImprovedRep,
                                        stopReason = stopReason,
                                        replicateScores = r$searchReplicateScores)
      html <- if (!is.null(confText)) {
        nS <- r$searchCount
        tooltip <- paste0(
          "Estimated as (1 - K/R)^R where K = ",
          r$searchTotalHits, " and R = ", r$searchTotalReps,
          " (runs hitting best score",
          if (!is.null(nS) && nS > 1L)
            paste0(" across ", nS, " searches")
          else
            "",
          "). Falls back to exp(-K) when K = R. ",
          "Assumes independent runs. ",
          "'Maximum independent runs' limits each individual search; ",
          "this tally accumulates across all continued searches."
        )
        paste0(msg, "<br><small style='color:#666' title='",
               htmltools::htmlEscape(tooltip, attribute = TRUE),
               "'>", confText, "</small>")
      } else {
        msg
      }
      output$results <- renderUI(HTML(html))
      invisible(msg)
    }

    ##########################################################################
    # ExtendedTask for async search
    ##########################################################################

    # Cancel file path — created before each search, deleted on completion.
    # The C++ engine checks for this file's existence every ~200ms and stops
    # gracefully if it appears.
    cancelFile <- reactiveVal(NULL)
    # Progress file path — C++ callback writes per-replicate status here;
    # polled by an invalidateLater observer to update the notification.
    progressFile <- reactiveVal(NULL)

    # T-311: when the session ends (user disconnects or closes the app), signal
    # any in-flight search or profile-prep worker to stop by creating its
    # cancel-signal file. Without this the future::future() worker keeps running
    # (up to the full timeout) orphaned after the client is gone.
    # The worker removes the file once it has stopped.
    session$onSessionEnded(function() {
      try({
        for (cf in c(isolate(cancelFile()), isolate(profileCancelFile()))) {
          if (!is.null(cf) && nzchar(cf) && !file.exists(cf)) {
            file.create(cf)
          }
        }
      }, silent = TRUE)
    })

    searchTask <- ExtendedTask$new(
      function(dataset, tree, concavity, extendedIw, effort,
               maxReplicates, targetHits, maxSeconds, poolSuboptimal,
               nThreads, cancelPath, progressPath,
               hierarchy, inapplicable, hsjAlpha, searchSeed = NULL) {
        future::future({
          # Specify the default generator, which users' scripts will employ:
          # future() selects another.
          set.seed(searchSeed, kind = "Mersenne-Twister",
                   normal.kind = "Inversion", sample.kind = "Rejection")
          on.exit({
            Sys.unsetenv("TREESEARCH_CANCEL_FILE")
            Sys.unsetenv("TREESEARCH_PROGRESS_FILE")
            # If the session has ended, nobody else will remove these files
            unlink(c(cancelPath, progressPath))
          })
          if (nzchar(cancelPath)) {
            Sys.setenv(TREESEARCH_CANCEL_FILE = cancelPath)
          }
          if (nzchar(progressPath)) {
            Sys.setenv(TREESEARCH_PROGRESS_FILE = progressPath)
          }
          args <- list(
            dataset,
            tree = tree,
            concavity = concavity,
            extended_iw = extendedIw,
            effort = effort,
            maxReplicates = maxReplicates,
            targetHits = targetHits,
            maxSeconds = maxSeconds,
            nThreads = nThreads,
            # The app scores every returned tree, to display its length and to
            # apply the suboptimality tolerance; only a binary tree can be
            # scored, and an arbitrary resolution of a collapsed one need not
            # be most parsimonious.
            collapse = FALSE,
            verbosity = 0L
          )
          # Only pass control when non-default, so the effort rung applies
          if (poolSuboptimal > 0) {
            args$control <- TreeSearch::SearchControl(
              poolSuboptimal = poolSuboptimal
            )
          }
          # Inapplicable handling (non-Brazeau requires hierarchy)
          if (!is.null(hierarchy) && !identical(inapplicable, "bgs")) {
            args$hierarchy    <- hierarchy
            args$inapplicable <- inapplicable
            if (identical(inapplicable, "hsj")) {
              args$hsj_alpha <- hsjAlpha
            }
          }
          do.call(TreeSearch::MaximizeParsimony, args)
        }, seed = TRUE)
      }
    )

    ##########################################################################
    # StartSearch
    ##########################################################################

    # Subset a prepared dataset by taxon, retaining attributes such as
    # `info.amounts`.
    KeepTaxa <- function(dataset, taxa) {
      at <- attributes(dataset)
      at[["names"]] <- taxa
      ret <- unclass(dataset)[taxa]
      attributes(ret) <- at
      ret
    }

    StartSearch <- function () {
      # T-310: re-entrancy guard. shinyjs::disable("go") is an async browser
      # round-trip, so a fast double-click (or go + modalGo) can fire input$go
      # twice before the disable lands; ExtendedTask would queue the second
      # invoke and clobber the single cancelFile/progressFile/notification
      # state. The profile-prep branch below returns before searchInProgress is
      # set TRUE, so the auto-restart from the prep-completion observer still
      # proceeds past this guard.
      if (isTRUE(r$searchInProgress)) {
        return(invisible())
      }
      if (!HaveData()) {
        Notification("No data loaded", type = "error")
        return(invisible())
      }

      # The selected method cannot be used: explain why
      problem <- methodProblem()
      if (!is.null(problem)) {
        methodLabel <- switch(inapplicable(),
                              hsj   = "Hopkins & St. John (HSJ)",
                              xform = "X-transformation (Goloboff)",
                              inapplicable())
        Notification(
          paste0("Cannot search using \u201c", methodLabel, "\u201d. ", problem),
          type = "error", duration = 10
        )
        return(invisible())
      }

      # Profile mode: defer search until profile data is prepared
      if (identical(concavity(), "profile") &&
          !identical(r$dataHash, profileDataHash())) {
        StartProfilePrep(r$dataset)
        return(invisible())
      }

      # Read search parameters early (before any slow prep)
      searchEffort    <- if (length(input$effort)) as.integer(input$effort) else 0L
      searchMaxRep    <- if (length(input$maxReplicates)) {
        as.integer(input$maxReplicates)
      } else {
        96L
      }
      searchTargetHits <- if (length(input$targetHits)) {
        as.integer(input$targetHits)
      } else {
        10L
      }
      searchMaxSeconds <- as.double(timeout()) * 60
      searchPoolSub <- epsilon()
      searchNThreads <- if (length(input$nThreads)) as.integer(input$nThreads) else 1L

      # Inapplicable handling
      searchInapplicable <- inapplicable()
      searchHsjAlpha     <- hsjAlpha()
      searchHierarchy    <- hierarchy()

      # Show search-in-progress indicator BEFORE tree selection (which may
      # call AdditionTree synchronously). The guard in DisplayTreeScores()
      # checks r$searchNotification to avoid overwriting this indicator.
      disable("go")
      disable("modalGo")
      disable("searchConfig")
      shinyjs::show("cancel")
      # Create unique temp file paths for cancel + progress signaling
      cancelPath <- tempfile("ts_cancel_", fileext = ".signal")
      cancelFile(cancelPath)
      progressPath <- tempfile("ts_progress_", fileext = ".txt")
      progressFile(progressPath)
      searchLabel <- paste0(
        "Searching (", searchMaxRep, " runs, ", wtType(),
        if (searchNThreads > 1L) paste0(", ", searchNThreads, " threads") else "",
        ")\u2026"
      )
      r$searchNotification <- showNotification(
        searchLabel, duration = NULL, type = "message", closeButton = FALSE
      )
      r$searchDataHash <- r$dataHash
      r$searchTreeLoads <- r$treeLoads
      r$searchInProgress <- TRUE
      output$results <- renderUI(HTML(searchLabel))

      searchDataset <- r$dataset[SearchTips()]
      # Data from which to build a starting tree. AdditionTree() runs in the main
      # process, so must not be left to repeat the slow profile preparation.
      startData <- if (identical(concavity(), "profile")) {
        if (length(SearchTips()) < length(DatasetTips())) {
          # `[.phyDat` would discard the profiles
          KeepTaxa(profileDataset(), SearchTips())
        } else {
          # Spare the worker from repeating the preparation, too.
          # If taxa are excluded, their profiles must be calculated afresh.
          searchDataset <- profileDataset()
        }
      } else {
        searchDataset
      }

      searchDataCode <- if (length(r$searchWithout)) {
        paste0("dataset[setdiff(names(dataset), ", EnC(r$searchWithout), ")]")
      } else {
        "dataset"
      }

      # Logged, so that users' scripts can repeat the search
      searchSeed <- sample.int(.Machine$integer.max, 1L)
      LogSeed <- function() LogCode(paste0("set.seed(", searchSeed, ")"))
      set.seed(searchSeed)

      startTree <- tryCatch({
        if (!AnyTrees()) {
          LogComment("Select starting tree")
          LogSeed()
          LogCode(paste0("startTree <- AdditionTree(", searchDataCode,
                         ", concavity = ", Enquote(concavity()), ")"))
          AdditionTree(startData, concavity = concavity())
        } else {
          LogComment("Select starting tree")
          treeLabels <- TipLabels(r$trees[[1]])
          if (all(SearchTips() %in% treeLabels)) {
            if (length(setdiff(treeLabels, SearchTips())) > 0) {
              if (length(r$searchWithout)) {
                LogCode(paste0(
                  "searchTips <- setdiff(names(dataset), ", EnC(r$searchWithout),
                  ")"),
                  "startTree <- KeepTip(trees[[1]], searchTips)")
              } else {
                LogCode("startTree <- KeepTip(trees[[1]], names(dataset))")
              }
              KeepTip(r$trees[[1]], SearchTips())
            } else {
              sc <- scores()
              firstOptimal <- if (length(sc)) which.min(sc) else 1L
              LogCode(paste0("startTree <- trees[[", firstOptimal, "]]",
                             " # First tree with optimal score"))
              r$trees[[firstOptimal]]
            }
          } else {
            # Fuzzy-match labels
            matching <- TreeDist::LAPJV(adist(treeLabels, SearchTips()))$matching
            scaffold <- KeepTip(r$trees[[1]], !is.na(matching))
            scaffold[["tip.label"]] <- SearchTips()[matching[!is.na(matching)]]
            LogComment("Match tree labels to most similar taxon names", 0)
            LogCode(
              paste0("searchTips <- names(", searchDataCode, ")"),
              "treeLabels <- TipLabels(trees[[1]])",
              "matching <- TreeDist::LAPJV(adist(treeLabels, searchTips))$matching",
              "scaffold <- KeepTip(trees[[1]], !is.na(matching))",
              "scaffold$tip.label <- searchTips[matching[!is.na(matching)]]",
              paste0("set.seed(", searchSeed, ")"),
              paste0("startTree <- AdditionTree(dataset, concavity = ",
                     Enquote(concavity()), ", constraint = scaffold)")
            )
            AdditionTree(startData, concavity = concavity(),
                         constraint = scaffold)
          }
        }
      }, error = function(e) {
        LogMsg("Starting tree error: ", conditionMessage(e), "; using fresh tree")
        set.seed(searchSeed)
        LogSeed()
        LogCode(paste0("startTree <- AdditionTree(", searchDataCode,
                       ", concavity = ", Enquote(concavity()), ")"))
        AdditionTree(startData, concavity = concavity())
      })
      LogMsg("StartSearch()")
      PutData(r$dataset[SearchTips()])
      PutTree(startTree)
      # Snapshot reactive values for the async task
      searchConcavity <- concavity()
      searchExtendedIw <- extendedIw()
      LogComment("Search for optimal trees", 1)
      if (searchNThreads > 1L) {
        LogComment(c("Results may differ slightly each time:",
                     "searches that use multiple threads are not repeatable"), 0)
      }
      LogSeed()
      LogCode(c(
        "newTrees <- MaximizeParsimony(",
        paste0("  ", searchDataCode, ","),
        "  tree = startTree,",
        paste0("  concavity = ", Enquote(concavity()), ","),
        if (!searchExtendedIw && is.finite(searchConcavity))
          "  extended_iw = FALSE,",
        paste0("  effort = ", searchEffort, ","),
        paste0("  maxReplicates = ", searchMaxRep, ","),
        paste0("  targetHits = ", searchTargetHits, ","),
        if (searchMaxSeconds > 0)
          paste0("  maxSeconds = ", searchMaxSeconds, ","),
        if (searchPoolSub > 0)
          paste0("  control = SearchControl(poolSuboptimal = ", searchPoolSub, "),"),
        if (searchNThreads > 1L)
          paste0("  nThreads = ", searchNThreads, "L,"),
        if (!is.null(hierarchyCode()))
          paste0("  ", hierarchyCode(), ","),
        "  collapse = FALSE,",
        "  verbosity = 0",
        ")"))

      searchTask$invoke(
        searchDataset, startTree, searchConcavity, searchExtendedIw,
        searchEffort, searchMaxRep, searchTargetHits,
        searchMaxSeconds, searchPoolSub, searchNThreads,
        cancelPath, progressPath,
        searchHierarchy, searchInapplicable, searchHsjAlpha, searchSeed
      )
    }

    ##########################################################################
    # Input observers
    ##########################################################################

    # ignoreNULL = FALSE: an emptied box is NULL, and means "exclude nothing"
    observeEvent(input$searchWithout, {
      r$searchWithout <- input$searchWithout
      # Any notice about the previous exclusions is out of date
      removeNotification(ns("exclusions"))
    }, ignoreInit = TRUE, ignoreNULL = FALSE)

    observeEvent(input$go, StartSearch())
    observeEvent(input$modalGo, {
      removeModal()
      show("go")
      StartSearch()
    })

    # Cancel button: create the signal file so the C++ engine stops
    observeEvent(input$cancel, {
      if (CancelProfilePrep()) {
        # Stopped before the search began
        return()
      }
      cf <- cancelFile()
      if (!is.null(cf)) {
        file.create(cf)
        shinyjs::hide("cancel")
        # Remove search notification immediately so it doesn't linger
        if (!is.null(r$searchNotification)) {
          removeNotification(r$searchNotification)
          r$searchNotification <- NULL
        }
        output$results <- renderUI(HTML(
          "Stopping \u2014 waiting for current search phase to finish\u2026"
        ))
      }
    })

    # Poll progress file during search to update notification
    observe({
      pf <- progressFile()
      nid <- r$searchNotification
      if (is.null(pf) || is.null(nid) || !isTRUE(r$searchInProgress)) return()
      invalidateLater(500)
      if (!file.exists(pf)) return()  # C++ hasn't written first status yet
      progress <- tryCatch(
        readLines(pf, warn = FALSE),
        error = function(e) NULL
      )
      if (is.null(progress) || length(progress) == 0L ||
          !nzchar(progress[[1L]])) return()
      parts <- strsplit(progress[[1L]], " ", fixed = TRUE)[[1L]]
      if (length(parts) < 5L) return()
      rep_cur   <- parts[1L]
      rep_max   <- parts[2L]
      best      <- parts[3L]
      hits      <- parts[4L]
      target    <- parts[5L]
      msg <- paste0(
        "Searching\u2026 Rep ", rep_cur, "/", rep_max,
        " | Best: ", best,
        " | Hits: ", hits, "/", target
      )
      # Update both the results area and the toast (belt-and-suspenders: if
      # DisplayTreeScores() was called and overwrote output$results, the next
      # poll restores the progress message within 500 ms).
      output$results <- renderUI(HTML(msg))
      showNotification(msg, id = nid, duration = NULL,
                       type = "message", closeButton = FALSE)
    })

    ##########################################################################
    # Search config modal
    ##########################################################################

    observeEvent(input$searchConfig, {
      nCores <- max(1L, parallel::detectCores(logical = FALSE), na.rm = TRUE)
      updateSelectInput(session, "implied.weights",
                        selected = input$implied.weights)
      updateSliderInput(session, "concavity", value = input$concavity)
      updateNumericInput(session, "epsilon", value = epsilon())
      updateSliderInput(session, "effort", value = input$effort)
      updateSliderInput(session, "maxReplicates", value = input$maxReplicates)
      updateSliderInput(session, "targetHits", value = input$targetHits)
      updateSliderInput(session, "timeout", value = timeout())
      if (nCores > 1L) {
        updateSliderInput(session, "nThreads", value = input$nThreads)
      }
      # Sync inapplicable selector and show/hide hsjAlpha accordingly
      inapplicable_cur <- if (length(input$inapplicable)) input$inapplicable else "bgs"
      updateSelectInput(session, "inapplicable", selected = inapplicable_cur)
      updateNumericInput(session, "hsjAlpha", value = hsjAlpha())
      if (identical(inapplicable_cur, "hsj")) show("hsjAlpha") else hide("hsjAlpha")
      # Initialise all modal inputs from current values so that opening the
      # modal does not fire observeEvent(input$concavity) or
      # observeEvent(input$implied.weights), which reset the run counters.
      cur_weights   <- if (length(input$implied.weights)) input$implied.weights else "xpiwe"
      cur_concavity <- if (length(input$concavity))       input$concavity       else 1L
      cur_effort    <- if (length(input$effort))          input$effort          else 0L
      cur_maxRep    <- if (length(input$maxReplicates))   input$maxReplicates   else 96L
      cur_hits      <- if (length(input$targetHits))      input$targetHits      else 10L
      cur_timeout   <- timeout()
      cur_epsilon   <- epsilon()
      cur_threads   <- if (length(input$nThreads))        input$nThreads        else max(1L, floor(nCores / 2L))
      # Concavity slider should start hidden unless weighting mode uses it
      concavityInput <- sliderInput(ns("concavity"), "Concavity constant",
                                    min = 0L, max = 3L, pre = "10^",
                                    value = cur_concavity)
      if (!cur_weights %in% c("xpiwe", "on")) {
        concavityInput <- hidden(concavityInput)
      }
      showModal(modalDialog(
        easyClose = TRUE,
        fluidPage(column(6,
          selectInput(ns("implied.weights"), "Step weighting",
                     list("Implied (extended)" = "xpiwe",
                          "Implied" = "on", "Profile" = "prof",
                          "Equal" = "off"), cur_weights),
          concavityInput,
          selectInput(ns("inapplicable"), "Inapplicable characters",
                      list("Brazeau et al. (default)" = "bgs",
                           "Hopkins & St. John (HSJ)"  = "hsj",
                           "X-transformation (Goloboff)" = "xform"),
                      inapplicable_cur),
          hidden(numericInput(ns("hsjAlpha"), "HSJ \u03b1 parameter",
                              value = hsjAlpha(),
                              min = 0, max = 1, step = 0.1)),
          uiOutput(ns("hierarchyInfo")),
          if (nCores > 1L) {
            sliderInput(ns("nThreads"), "Parallel search threads",
                        min = 1L, max = nCores,
                        value = cur_threads,
                        step = 1L)
          },
          selectizeInput(ns("searchWithout"), "Exclude taxa", DatasetTips(),
                         r$searchWithout, multiple = TRUE),
          numericInput(ns("epsilon"), "Keep if suboptimal by \u2264", min = 0,
                      value = cur_epsilon)
        ), column(6,
          # Relative, not absolute: 0 is "however hard this dataset warrants",
          # so the control means the same thing on a 20-taxon and a 200-taxon
          # matrix and the user never has to know which rung it started on.
          sliderInput(ns("effort"), "Search effort (0 = auto)",
                      min = -3L, max = 4L, value = cur_effort, step = 1L),
          sliderInput(ns("maxReplicates"), "Maximum independent runs",
                      min = 48L, max = 960L, value = cur_maxRep, step = 48L),
          sliderInput(ns("targetHits"),
                      "Stop when N runs have hit best score",
                      min = 1L, max = 50L, value = cur_hits, step = 1L),
          uiOutput(ns("targetHitsNote")),
          sliderInput(ns("timeout"), "Maximum run duration", min = 1,
                      max = 60, value = cur_timeout, post = "min", step = 1)
        )),
        title = "Tree search settings",
        footer = tagList(modalButton("Close", icon = Icon("rectangle-xmark")),
                         actionButton(ns("modalGo"), icon = Icon("magnifying-glass"),
                                      "Search"))
      ))
    })

    ##########################################################################
    # Async search result observer
    ##########################################################################

    # Only searchTask$result() should be a reactive dependency;
    # isolate everything else to prevent reactive cascade re-runs.
    observe({
      # Use a single `error` handler rather than separate `shiny.silent.error`
      # + `error` handlers. With two handlers, `req(FALSE)` thrown inside the
      # `shiny.silent.error` handler is caught by the sibling `error` handler
      # (R's tryCatch does not fully unwind before sibling handlers), causing
      # the isolate block below to run prematurely (notification removed,
      # cancel hidden) while the search task is still running.
      newTrees <- tryCatch(
        searchTask$result(),
        error = function(e) {
          if (inherits(e, "shiny.silent.error")) {
            # ExtendedTask signals shiny.silent.error when status is "initial"
            # or "running". Re-throw so Shiny's observer wrapper terminates
            # this cycle cleanly; the observer will re-fire on task completion.
            stop(e)
          }
          msg <- conditionMessage(e)
          if (nzchar(msg)) {
            Notification(paste("Search error:", msg), type = "error")
          }
          NULL
        }
      )
      isolate({
        # Clean up search-in-progress UI state. Gate on searchInProgress
        # (not searchNotification) because the cancel observer may have
        # already dismissed the notification.
        if (isTRUE(r$searchInProgress)) {
          if (!is.null(r$searchNotification)) {
            removeNotification(r$searchNotification)
            r$searchNotification <- NULL
          }
          enable("go")
          enable("modalGo")
          enable("searchConfig")
          shinyjs::hide("cancel")
          cf <- cancelFile()
          if (!is.null(cf)) {
            suppressWarnings(file.remove(cf))
            cancelFile(NULL)
          }
          pf <- progressFile()
          if (!is.null(pf)) {
            suppressWarnings(file.remove(pf))
            progressFile(NULL)
          }
          r$searchInProgress <- FALSE
        }

        if (is.null(newTrees)) {
          DisplayTreeScores()
          return()
        }
        if (!identical(r$dataHash, r$searchDataHash)) {
          Notification("Dataset changed during search; results discarded.",
                       type = "warning")
          DisplayTreeScores()
          return()
        }

        if (!identical(r$treeLoads, r$searchTreeLoads)) {
          Notification(
            paste("Trees were loaded from a file during the search. These are",
                  "shown, and the search results have been discarded.",
                  "Search again to replace the loaded trees."),
            type = "warning", duration = 10
          )
          LogComment("Search results discarded: trees loaded during search")
          DisplayTreeScores()
          return()
        }

        r$sortTrees <- TRUE

        # Accumulate trees across searches: if the new result matches the
        # current best score, merge with existing trees (dedup by topology).
        newScore    <- attr(newTrees, "score")
        newHitsRaw  <- attr(newTrees, "hits_to_best")
        newRepsRaw  <- attr(newTrees, "replicates")
        newHits     <- if (is.null(newHitsRaw)) 0L else as.integer(newHitsRaw)
        newReps     <- if (is.null(newRepsRaw)) 0L else as.integer(newRepsRaw)
        newLastImp  <- attr(newTrees, "last_improved_rep")
        r$searchConsensusStable <- isTRUE(attr(newTrees, "consensus_stable"))
        r$searchTimedOut <- isTRUE(attr(newTrees, "timed_out"))
        prevCount <- length(r$allTrees)
        treesToStore <- if (
          !is.null(newScore) && !is.null(r$bestSearchScore) &&
          isTRUE(abs(newScore - r$bestSearchScore) < sqrt(.Machine$double.eps)) &&
          prevCount > 0L &&
          # Trees from before a change to "Exclude taxa" can't be combined
          setequal(TipLabels(newTrees[[1]]), TipLabels(r$allTrees[[1]]))
        ) {
          LogComment("Same optimal score: accumulating trees across search runs")
          r$searchTotalHits <- r$searchTotalHits + newHits
          r$searchTotalReps <- r$searchTotalReps + newReps
          newRepScores <- attr(newTrees, "replicate_scores")
          if (!is.null(newRepScores)) {
            r$searchReplicateScores <- c(r$searchReplicateScores, newRepScores)
          }
          # Keep existing last_improved_rep (new search didn't improve score)
          combined <- c(r$allTrees, newTrees)
          combined <- combined[!duplicated(TopologyKeys(combined))]
          LogCode(
            "combined <- c(allTrees, newTrees)",
            "# Identify trees by their splits, ignoring the position of the root",
            "leaves <- TipLabels(combined[[1]])",
            "topology <- vapply(combined, function(tree) {",
            "  splits <- PolarizeSplits(as.Splits(tree, leaves), 1)",
            "  paste(sort(unique(apply(unclass(splits), 1, paste, collapse = \"\"))),",
            "        collapse = \" \")",
            "}, character(1))",
            "newTrees <- combined[!duplicated(topology)]"
          )
          # Filter out trees exceeding current poolSuboptimal threshold
          tol <- tolerance()
          if (tol < Inf && length(combined) > 1L) {
            conc <- concavity()
            ds <- if (identical(conc, "profile")) profileDataset() else r$dataset
            if (!is.null(ds)) {
              sc <- tryCatch(
                ScoreTrees(combined, ds),
                error = function(e) NULL
              )
              if (!is.null(sc)) {
                LogComment("Remove trees longer than the chosen threshold", 0)
                LogCode(
                  "scores <- TreeLength(",
                  "  RootTree(newTrees, 1),",
                  "  dataset,",
                  paste0("  concavity = ", Enquote(conc), ","),
                  paste0("  extended_iw = ", extendedIw(),
                         if (!is.null(hierarchyCode())) ","),
                  if (!is.null(hierarchyCode())) {
                    paste0("  ", paste(hierarchyCode(), collapse = ", "))
                  },
                  ")",
                  paste0("newTrees <- newTrees[scores <= min(scores) + ",
                         signif(tol), " + sqrt(.Machine$double.eps)]")
                )
                combined <- combined[sc <= min(sc) + tol +
                                       sqrt(.Machine$double.eps)]
              }
            }
          }
          combined
        } else {
          LogComment("New score or taxa: replacing trees")
          prevCount <- 0L # Report every tree as new
          r$bestSearchScore  <- newScore
          r$searchTotalHits  <- newHits
          r$searchTotalReps  <- newReps
          r$searchLastImprovedRep <- if (!is.null(newLastImp) && newLastImp > 0L) {
            as.integer(newLastImp)
          } else {
            NULL
          }
          newRepScores2 <- attr(newTrees, "replicate_scores")
          r$searchReplicateScores <- if (!is.null(newRepScores2)) {
            newRepScores2
          } else {
            numeric(0)
          }
          newTrees
        }

        UpdateAllTrees(treesToStore)
        # Always refresh the display — UpdateAllTrees may short-circuit
        # when trees are unchanged, but hit/rep counts have been updated.
        DisplayTreeScores()
        updateActionButton(session, "go", "Search")
        updateActionButton(session, "modalGo", "Search")
        shinyjs::show(selector = "#displayConfig")
        newCount <- length(r$allTrees)
        Notification(
          if (newCount > prevCount)
            paste0("Search complete \u2014 ", newCount, " trees in pool (+",
                   newCount - prevCount, " new)")
          else
            "Search complete",
          type = "message", duration = 5
        )
        r$searchCount <- r$searchCount + 1L
      })
    })

    ##########################################################################
    # Dataset change: reset search stats + update timeout default
    ##########################################################################

    ResetSearchStats <- function() {
      r$searchTotalHits <- 0L
      r$searchTotalReps <- 0L
      r$searchReplicateScores <- numeric(0)
      r$bestSearchScore <- NULL
      r$searchLastImprovedRep <- NULL
      r$searchConsensusStable <- FALSE
      r$searchTimedOut <- FALSE
      r$searchCount <- 0L
      # T-309: invalidate any prepared profile data — it belonged to the old
      # dataset. Clearing forces StartSearch() to re-prepare, and makes scores()
      # return NULL (rather than stale numbers) until it does.
      profileDataset(NULL)
      profileDataHash(NULL)
      profilePrepHash(NULL)
      # UpdateData() displayed the results before these values were reset
      DisplayTreeScores()
      if (CancelProfilePrep()) {
        Notification("Dataset changed before search began; search cancelled.",
                     type = "warning")
      }
    }

    # Taxa in the last dataset loaded, whose names "Exclude taxa" refers to
    lastTips <- reactiveVal(NULL)

    # Exclusions chosen for one dataset make no sense for another, unless it
    # contains the same taxa. Don't apply (or drop) them without saying so.
    # NB: input$searchWithout keeps its old value until the config modal is next
    # opened, so r$searchWithout is the setting in force.
    ReviewExclusions <- function() {
      sameTips <- is.null(lastTips()) || setequal(DatasetTips(), lastTips())
      lastTips(DatasetTips())
      excluded <- r$searchWithout
      removeNotification(ns("exclusions"))
      if (length(excluded)) {
        if (sameTips) {
          Notification(
            paste0("Searches will still exclude ", ListTaxa(excluded),
                   ". To change this, select \u201cConfigure\u201d."),
            type = "warning", duration = NULL, id = ns("exclusions"))
        } else {
          r$searchWithout <- NULL
          Notification(
            paste0("New taxa loaded: searches no longer exclude ",
                   ListTaxa(excluded), "."),
            type = "message", duration = 10, id = ns("exclusions"))
        }
      }
    }

    # No dataset remains if a file could not be read
    observeEvent(is.null(r$dataset), {
      if (is.null(r$dataset)) ResetSearchStats()
    }, ignoreInit = TRUE)

    observeEvent(r$dataset, {
      ReviewExclusions()
      ResetSearchStats()
      nTip <- length(r$dataset)
      nChar <- sum(attr(r$dataset, "weight", exact = TRUE))
      timeout(max(1L, min(15L, ceiling(nTip * nChar / 20000L))))
    })

    ##########################################################################
    # Button label management — react to tree/data state changes
    ##########################################################################

    observe({
      hasTrees <- !is.null(r$allTrees) && length(r$allTrees) > 0
      hasData  <- !is.null(r$dataset) && length(r$dataset) > 0
      if (!hasData) return()
      if (!hasTrees) {
        updateActionButton(session, "go", "Search")
      }
    })

    ##########################################################################
    # Return values for other server files
    ##########################################################################

    list(
      scores            = scores,
      concavity         = concavity,
      extendedIw        = extendedIw,
      weighting         = weighting,
      hierarchyCode     = hierarchyCode,
      DisplayTreeScores = DisplayTreeScores
    )
  })
}
