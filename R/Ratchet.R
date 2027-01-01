#' Parsimony Ratchet
#'
#' `Ratchet()` uses the parsimony ratchet \insertCite{Nixon1999}{TreeSearch} 
#' to search for a more parsimonious tree using custom optimality criteria.
#' For standard parsimony searches, [`MaximizeParsimony()`] is faster;
#' use `Ratchet()` when you need a custom `TreeScorer` or `EdgeSwapper`.
#' 
#' For usage pointers, see the 
#' [vignette](https://ms609.github.io/TreeSearch/articles/custom.html).
#'
#' @param dataset a dataset in the format required by `TreeScorer()`; the
#' default [`EdgeListScore()`] requires a [`ParsimonyData`][PrepareData]
#' object.
#' @inheritParams TreeSearch
#' @inheritParams Bootstrap
#' @param Bootstrapper Function to perform bootstrapped rearrangements of tree.
#'  First arguments will be an `edgeList` and `dataset`.
#'  Should return a rearranged `edgeList`.
#'  If the function has an argument named `TreeScorer`, it will be sent the
#'  `TreeScorer` specified; if not, it must itself make sure that trees are
#'  scored using the intended criterion.
#' @param swappers A list of functions to use to conduct edge rearrangement
#'  during tree search.
#'  Provide functions like \code{\link{NNISwap}} to shuffle root position,
#'  or \code{\link{RootedTBRSwap}} if the position of the root should be
#'  retained.
#'  You may wish to use extreme swappers (such as \acronym{TBR}) early in the
#'  list, and a more subtle rearranger (such as \acronym{NNI}) later in the list
#'  to make incremental tinkerings once an almost-optimal tree has been found.
#' @param BootstrapSwapper Function such as \code{\link{RootedNNISwap}} to use 
#' to rearrange trees within `Bootstrapper()`.
#' @param returnAll Set to \code{TRUE} to report all MPTs encountered during the
#'  search, including the starting tree if it is optimal, perhaps to analyse
#'  consensus.
#'  Under the default `TreeScorer`, the position of the root does not affect the
#'  score, so trees that differ only in the position of the root are reported once.
#'  The score of a custom `TreeScorer` may depend on the root, so each rooting is
#'  reported.
#' @param ratchIter Stop when this many ratchet iterations have been performed.
#' @param ratchHits Stop when this many ratchet iterations have found the same
#' best score.
#' @param searchIter Integer specifying maximum rearrangements to perform on
#'  each bootstrap or ratchet iteration.  
#'  To override this value for a single swapper function, set e.g. 
#'  `attr(SwapperFunction, "searchIter") <- 99`
#' @param searchHits Integer specifying maximum times to hit best score before
#'  terminating a tree search within a ratchet iteration.
#'  To override this value for a single swapper function, set e.g. 
#'  `attr(SwapperFunction, "searchHits") <- 99`
#' @param bootstrapIter Integer specifying maximum rearrangements to perform on
#'  each bootstrap iteration (default: `searchIter`).
#' @param bootstrapHits Integer specifying maximum times to hit best score on
#'  each bootstrap iteration (default: `searchHits`).
#' @param suboptimal retain trees that are suboptimal by this score.
#'  Defaults to a small value that will counter rounding errors.
#' 
#' @return When `returnAll = FALSE` (the default), `Ratchet()` returns a single
#'  optimal `phylo` tree, with its parsimony score in attribute `"score"`.
#'  When `returnAll = TRUE`, it returns a `multiPhylo` of the optimal (and
#'  near-optimal, within `suboptimal`) trees encountered, each carrying its own
#'  `"score"` attribute.
#'
#' @references 
#' \insertAllCited{}
#'
#' @examples
#' data("Lobo", package = "TreeTools")
#' njtree <- TreeTools::NJTree(Lobo.phy)
#' loboData <- PrepareData(Lobo.phy)
#' # Increase value of ratchIter and searchHits to do a proper search
#' quickResult <- Ratchet(njtree, loboData, ratchIter = 2, searchHits = 3)
#' 
#' # Plot result (legibly)
#' oldPar <- par(mar = rep(0, 4), cex = 0.75)
#' plot(quickResult)
#' par(oldPar)
#' @template MRS
#' 
#' @seealso
#' - Adapted from \code{\link[phangorn:parsimony]{pratchet()}} in the 
#' \pkg{phangorn} package.
#' 
#' @family custom search functions
#' @importFrom TreeTools Preorder RenumberEdges RenumberTips RootTree
#' @export
Ratchet <- function(tree, dataset,
                    InitializeData = NULL,
                    CleanUpData    = NULL,
                    TreeScorer     = EdgeListScore,
                    Bootstrapper   = BootstrapTree,
                    swappers = list(TBRSwap, SPRSwap, NNISwap),
                    BootstrapSwapper = if (is.list(swappers))
                     swappers[[length(swappers)]] else swappers,
                    returnAll = FALSE, stopAtScore = NULL,
                    stopAtPeak = FALSE, stopAtPlateau = 0L,
                    ratchIter = 100, ratchHits = 10,
                    searchIter = 4000, searchHits = 42,
                    bootstrapIter = searchIter, bootstrapHits = searchHits,
                    verbosity = 1L,
                    suboptimal = sqrt(.Machine[["double.eps"]]), ...) {
  .CheckArgOrder(tree, dataset, "Ratchet(tree, dataset)")
  epsilon <- sqrt(.Machine[["double.eps"]])
  if (dim(tree[["edge"]])[1] != 2 * tree[["Nnode"]]) {
    stop("tree must be bifurcating; try rooting with ape::root")
  }
  tree <- .RenumberSearchTips(tree, dataset)
  edgeList <- tree[["edge"]]
  edgeList <- RenumberEdges(edgeList[, 1], edgeList[, 2])

  if (!is.null(InitializeData) || !is.null(CleanUpData)) {
    .DeprecatedSearchHooks("Ratchet")
    initializedData <- if (is.null(InitializeData)) dataset else
      InitializeData(dataset)
    if (!is.null(CleanUpData)) {
      on.exit(initializedData <- CleanUpData(initializedData))
    }
  } else {
    initializedData <- dataset
  }

  bestScore <- TreeScorer(edgeList[[1]], edgeList[[2]], initializedData, ...)
  
  if (verbosity > 0L) {
    message("* Beginning Parsimony Ratchet, with initial score ", bestScore,    # nocov
            if (!is.null(stopAtScore)) "; will stop at score ", stopAtScore)    # nocov
  }
  if (!is.null(stopAtScore) && bestScore < stopAtScore + epsilon) {
    if (verbosity > 1L) {
      message("*** Target score of ", stopAtScore, " met.")                     # nocov
    }
    tree <- .SetEdgeList(tree, edgeList)
    attr(tree, "score") <- bestScore
    return(
      if (returnAll) {
        structure(list(tree), class = "multiPhylo")
      } else {
        tree
      }
    )
  }
  if (is.function(swappers)){
    swappers <- list(swappers)
  }
  
  if (returnAll) {
    # The starting tree is the first entry, as it may prove to be optimal
    forest <- vector("list", ratchIter + 1L)
    forest[[1]] <- edgeList
    forestScores <- rep.int(NA_real_, ratchIter + 1L)
    forestScores[[1]] <- bestScore
  }
  
  # A `Bootstrapper` that lacks a `TreeScorer` argument may set its own scorer,
  # which would conflict with one received through `...`.
  # One whose only argument is `...` can only pass its arguments on.
  bootArgs <- names(formals(Bootstrapper))
  Bootstrap <- if ("TreeScorer" %in% bootArgs || identical(bootArgs, "...")) {
    function(...) Bootstrapper(..., TreeScorer = TreeScorer)
  } else {
    Bootstrapper
  }

  iterationsWithBestScore <- 0
  BREAK <- FALSE
  for (i in seq_len(ratchIter)) {
    if (verbosity > 1L) {                                                       # nocov start
      message("\n* Ratchet iteration ", i, ".")
      if (verbosity > 2L) {
        message(" - Generating new candidate tree by bootstrapping dataset.")   
      }
    }                                                                           # nocov end
    candidate <- Bootstrap(edgeList, initializedData,
                           maxIter = bootstrapIter, maxHits = bootstrapHits,
                           verbosity = verbosity - 2L,
                           EdgeSwapper = BootstrapSwapper,
                           stopAtPeak = stopAtPeak,
                           stopAtPlateau = stopAtPlateau, ...)
    candScore <- 1e+08
    
    if (verbosity > 2L) message(" - Rearranging from new candidate tree:")
    for (EdgeSwapper in swappers) {
      at <- attributes(EdgeSwapper)
      Argument <- function (arg) if (!is.null(at[[arg]])) at[[arg]] else get(arg)
      candidate <- EdgeListSearch(candidate, dataset = initializedData,
                                  TreeScorer = TreeScorer, 
                                  EdgeSwapper = EdgeSwapper, 
                                  maxIter = Argument("searchIter"),
                                  stopAtScore = Argument("stopAtScore"), 
                                  stopAtPeak = Argument("stopAtPeak"),
                                  stopAtPlateau = Argument("stopAtPlateau"),
                                  maxHits = Argument("searchHits"),
                                  verbosity = verbosity - 2L, ...)
      candScore <- candidate[[3]]
      if (!is.null(stopAtScore) && candScore < stopAtScore + epsilon) {
        BREAK <- TRUE
        if (verbosity > 1L) {                                                   # nocov start
          message("  * Target score ", stopAtScore,
                  " met; terminating tree search.")
        }                                                                       # nocov end
        edgeList <- candidate
        bestScore <- candScore
        if (returnAll) {
          forest[[i + 1L]] <- candidate
          forestScores[[i + 1L]] <- candScore
        }
        break
      }
    }
    if (BREAK) {
      break
    }
    
    if (verbosity > 2L) {
      message(" - Rearranged candidate tree scored ", candScore)                # nocov
    }
    if (returnAll && candScore < (bestScore + suboptimal)) { # Worth saving this tree in forest
      forest[[i + 1L]] <- candidate
      forestScores[[i + 1L]] <- candScore
    }
    if ((candScore + epsilon) < bestScore) {
      # New "best" tree
      edgeList <- candidate
      bestScore <- candScore
      iterationsWithBestScore <- 1L
    } else if (bestScore + epsilon > candScore) { # i.e. best == cand, allowing for floating point error
      iterationsWithBestScore <- iterationsWithBestScore + 1L
      edgeList <- candidate
    }
    if (verbosity > 1L) {                                                       # nocov start
      message("* Best score after ", i, "/", ratchIter, 
              " ratchet iterations: ", signif(bestScore), " (hit ", 
              iterationsWithBestScore, "/", ratchHits, ")\n")
    }                                                                           # nocov end
    if ((!is.null(stopAtScore) && bestScore < stopAtScore + epsilon) 
    || (iterationsWithBestScore >= ratchHits)) {
      break
    }
  } # end for

  if (verbosity > 0L) {
    message("Completed parsimony ratchet after ", i, " iterations with score ",
            bestScore, "\n")
  }
  
  if (returnAll) {
    keepers <- !is.na(forestScores) &
      forestScores < bestScore + max(suboptimal, epsilon)
    if (verbosity > 1L) {                                                       # nocov start
      message("\n - Keeping ", sum(keepers), 
              " trees from iterations numbered (0 = starting tree):\n   ",
              paste(which(keepers) - 1L, collapse = ", "))
    }                                                                           # nocov end
    ret <- .UniqueTopologies(
      .mapply(function(edges, score) {
        phy <- .SetEdgeList(tree, edges)
        attr(phy, "score") <- score
        phy
      }, list(forest[keepers], forestScores[keepers]), NULL),
      ignoreRoot = .IgnoresRoot(TreeScorer)
    )
    class(ret) <- "multiPhylo"
    if (verbosity > 1L) {
      message(" - Removing duplicates leaves ", length(ret), " unique trees")   # nocov
    }
    if (verbosity > 0L) {                                                       # nocov start
      nBest <- sum(vapply(ret, attr, double(1), "score") < bestScore + epsilon)
      message("\nFound ", nBest, " unique MPTs and ", length(ret) - nBest,
              " suboptimal trees.\n")
    }                                                                           # nocov end
    # Return:
    ret
  } else {
    tree <- .SetEdgeList(tree, edgeList)
    attr(tree, "score") <- bestScore
    # Return:
    tree
  }
}

# Does the score of a tree depend on where it is rooted?
# We can only be sure in the case of our own scorer.
.IgnoresRoot <- function(TreeScorer) {
  is.null(TreeScorer) || identical(TreeScorer, EdgeListScore)
}

# Remove trees with duplicate topologies, whatever their attributes.
# `trees` must bear the same leaves, numbered identically.
.UniqueTopologies <- function(trees, ignoreRoot = TRUE) {
  edges <- lapply(trees, function(tree) {
    edge <- tree[["edge"]]
    # Preorder() numbers identical topologies identically
    Preorder(if (ignoreRoot) RootTree(edge, 1L) else edge)
  })
  # Return:
  trees[!duplicated(edges)]
}

#' Unique trees (ignoring "hits" attribute)
#' @author Martin R. Smith
#' @keywords internal
#' @export
.UniqueExceptHits <- function (trees) {
  unique(lapply(trees, function(tree) {
    attr(tree, "hits") <- NULL
    tree
  }))
}

#' @rdname Ratchet 
#' @return `MultiRatchet()` returns a list of optimal trees 
#' produced by `nSearch` `Ratchet()` searches, from which a consensus tree can
#' be generated using [`TreeTools::Consensus()`] or
#' [`TreeTools::ConsensusWithout()`].
#' @param nSearch Number of Ratchet searches to conduct
#' (for `RatchetConsensus()`)
#' @export
MultiRatchet <- function (tree, dataset, ratchHits = 10, 
                          searchIter = 500, searchHits = 20, verbosity = 0L,
                          swappers = list(RootedNNISwap), nSearch = 10,
                          stopAtScore = NULL, ...) {
  trees <- lapply(seq_len(nSearch), function (i) {
    if (verbosity > 1L) message("\nRatchet search ", i, "/", nSearch, ":")
    Ratchet(tree, dataset, ratchIter = 1, ratchHits = 0L, 
            searchIter = searchIter, searchHits = searchHits, 
            verbosity = verbosity, swappers = swappers, 
            stopAtScore = stopAtScore, ...)
  })
  scores <- vapply(trees, function (x) attr(x, "score"), double(1))
  trees <- .UniqueTopologies(trees[.AtBestScore(scores)],
                             .IgnoresRoot(list(...)[["TreeScorer"]]))
  
  if (verbosity > 0L) {
    message("Found ", length(trees), " unique trees from ", nSearch,
            " searches.")
  }
  
  # Return:
  structure(trees, class = "multiPhylo")
}

#' @describeIn Ratchet deprecated alias for `MultiRatchet()`
#' @export
RatchetConsensus <- MultiRatchet
