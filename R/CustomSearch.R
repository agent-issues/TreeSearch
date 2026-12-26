# Tip labels for a `TreeSearch()`/`Ratchet()`/`Jackknife()` `dataset`, whether
# it is a prepared `ParsimonyData` object or a raw `phyDat` dataset consumed
# by a custom `TreeScorer`.
.SearchTipLabels <- function(dataset) {
  if (is.ParsimonyData(dataset)) dataset[["tip.label"]] else names(dataset)
}

# Number the tips of a starting `tree` to match the rows of `dataset`.
# Scorers see only an edge list, so they read tip `i` as row `i` of `dataset`.
# `RenumberTips()` allows a tree to lack some of the taxa in `dataset`, but
# numbers those that remain consecutively: they would be scored against the
# wrong rows.
.RenumberSearchTips <- function(tree, dataset) {
  dataLabels <- .SearchTipLabels(dataset)
  absent <- setdiff(dataLabels, tree[["tip.label"]])
  if (length(absent)) {
    stop("`tree` must contain every taxon in `dataset`.\n  Missing in `tree`: ",
         paste0(absent, collapse = ", "))
  }
  # Return:
  .TopologyOnly(RenumberTips(tree, dataLabels))
}

# Remove elements of `tree` that describe its edges and nodes, which will be
# wrong once `tree[["edge"]]` is replaced.
.TopologyOnly <- function(tree) {
  tree[c("edge.length", "node.label", "root.edge")] <- NULL
  tree
}

# Replace the edges of `tree` with a matrix `edge`, in any order.
.SetEdges <- function(tree, edge) {
  tree <- .TopologyOnly(tree)
  tree[["edge"]] <- edge
  # Preorder() does nothing if it finds this attribute, which describes the edges
  # that have just been replaced
  attr(tree, "order") <- NULL
  Preorder(tree)
}

# As .SetEdges(), with edges as a list of `parent` and `child` vectors.
# A custom `EdgeSwapper` may return edges in any order.
.SetEdgeList <- function(tree, edgeList) {
  .SetEdges(tree, cbind(edgeList[[1]], edgeList[[2]]))
}

# Shared deprecation notice for the `InitializeData`/`CleanUpData` hooks.
.DeprecatedSearchHooks <- function(callingFn) {
  .Deprecated(
    msg = paste0(
      "In `", callingFn, "()`: `InitializeData`/`CleanUpData` are deprecated ",
      "and will be removed in a future release.  Prepare `dataset` yourself ",
      "(e.g. with `PrepareData()`) before calling `", callingFn, "()`; if ",
      "your `TreeScorer` holds an external resource that needs releasing, ",
      "use your own `on.exit()`."))
}

#' @describeIn TreeSearch Tree search from edge lists
#' @param edgeList a list containing the following:
#' 
#' - vector of integers corresponding to the parent of each edge in turn
#' 
#' - vector of integers corresponding to the child of each edge in turn
#' 
#' - (optionally) score of the tree
#' 
#' - (optionally, if score provided) number of times this score has been hit
#' @param dataset Data in the format required by `TreeScorer`; the default
#' [`EdgeListScore()`] requires a [`ParsimonyData`][PrepareData] object.
#' @keywords internal
#' @export
EdgeListSearch <- function (edgeList, dataset,
                            TreeScorer = EdgeListScore,
                            EdgeSwapper = TBRSwap,
                            maxIter = 100, maxHits = 20, 
                            bestScore = NULL, stopAtScore = NULL, 
                            stopAtPeak = FALSE, stopAtPlateau = 0L,
                            verbosity = 1L, ...) {
  epsilon <- 1e-07
  
  if (is.null(bestScore)) {
    if (length(edgeList) < 3L) {
      bestScore <- TreeScorer(edgeList[[1]], edgeList[[2]], dataset, ...)
    } else {
      bestScore <- edgeList[[3]]
    }
  }
  if (verbosity > 0L && maxIter > 0L) {
    message("  - Performing tree search.  Initial score: ", bestScore) #nocov
  }
  if (!is.null(stopAtScore) && bestScore < stopAtScore + epsilon) {
    if (verbosity > 0L) {  #nocov start
      message("  - Aborting tree search as tree score ", bestScore, 
              " already below target of ", stopAtScore)
    } #nocov end
    edgeList[3:4] <- c(bestScore, 0L)
    return(edgeList)
  }
  # Swappers may require preorder, which the last swapper may not have retained
  edgeList[1:2] <- RenumberEdges(edgeList[[1]], edgeList[[2]])
  hits <- 0L
  unimprovedSince <- 0L

  for (iter in seq_len(maxIter)) {
    candidateLists <- RearrangeEdges(edgeList[[1]], edgeList[[2]], 
                                     dataset = dataset, 
                                     TreeScorer = TreeScorer,
                                     EdgeSwapper = EdgeSwapper,
                                     hits = hits, iter = iter,
                                     verbosity = verbosity, ...)
    scoreThisIteration <- candidateLists[[3]]
    hits <- candidateLists[[4]]

    if (scoreThisIteration < bestScore + epsilon) {
      if (scoreThisIteration + epsilon < bestScore) unimprovedSince <- -1L
      bestScore <- scoreThisIteration
      edgeList  <- candidateLists
      if (!is.null(stopAtScore) && bestScore < stopAtScore + epsilon) {
        return(edgeList)
      }
    } else if (stopAtPeak && scoreThisIteration > bestScore + epsilon) {
      if (verbosity > 1L) { #nocov start
        message("    ! Iteration ", iter, 
                " - No TBR rearrangement improves score. ",
                scoreThisIteration, " doesn't beat ", bestScore)
      } #nocov end
      break
    }
    unimprovedSince <- unimprovedSince + 1L
    if (stopAtPlateau > 0L) {
      if (verbosity > 2L && unimprovedSince > 0L) {
        message(" Last improvement ", unimprovedSince, " iterations ago.")
      }
      if (unimprovedSince >= stopAtPlateau) {
        if (verbosity > 1L) message("  - Terminating search, as score has ",
                                    "not improved over past ",
                                    unimprovedSince, " searches.")
        break
      }
    }
    
    if (hits >= maxHits) {
      if (verbosity > 1L) { #nocov start
        message("  - Terminating search; hit best score ", hits, " times.")
      } #nocov end
      break
    }
  }
  if (verbosity > 0L) { #nocov start
    message("  - Final score ", bestScore, " found ", hits, " times after ",
            # `for` leaves the loop variable NULL when maxIter < 1
            if (maxIter > 0L) iter else 0L,
            " rearrangements.", if (verbosity > 1L) "\n" else "")
  } #nocov end
  
  edgeList[3:4] <- c(bestScore, hits)
  
  # Return:
  edgeList
}

#' Search for most parsimonious trees
#'
#' Run standard search algorithms (\acronym{NNI}, \acronym{SPR} or \acronym{TBR})
#' to search for a more parsimonious tree.
#' For standard parsimony searches, [`MaximizeParsimony()`] is faster;
#' use `TreeSearch()` when you need a custom `TreeScorer` or `EdgeSwapper`.
#'  
#' For detailed documentation of the "TreeSearch" package, including full
#' instructions for loading phylogenetic data into R and initiating and
#' configuring tree search, see the
#' [package documentation](https://ms609.github.io/TreeSearch/).
#'  
#' @param tree A fully-resolved starting tree in \code{\link[ape]{phylo}} format, 
#' with the desired outgroup.
#' Must contain every taxon in `dataset`.
#' Edge lengths and node labels are not supported and will be removed.
#' @inheritParams MaximizeParsimony
#' @param EdgeSwapper a function that rearranges a parent and child vector,
#' and returns a list with modified vectors; for example [`SPRSwap()`].
#' `TreeSearch()` uses [`TBRSwap()`] by default, which treats trees as unrooted.
#' Use [`RootedTBRSwap()`] to consider only trees with the same two groups of
#' leaves either side of the root as the starting tree.
#' If the score of a tree depends on the position of its root, [`SPRSwap()`] and
#' [`NNISwap()`] are better able to move the root.
#' @param maxIter Numeric specifying maximum number of iterations to perform
#' before abandoning the search.
#' @param maxHits Numeric specifying maximum times to hit the best score
#' before abandoning the search.
#' @param stopAtPeak Logical specifying whether to terminate search once a 
#' subsequent iteration recovers a sub-optimal score.
#' `Ratchet()` overrides this value for any member of `swappers` with an
#' attribute `stopAtPeak`, set by `attr(FunctionName, "stopAtPeak") <- TRUE`.
#' @param stopAtPlateau Integer. If > 0, tree search will terminate if the score
#' has not improved after `stopAtPlateau` iterations.
#' `Ratchet()` overrides this value for any member of `swappers` with an
#' attribute `stopAtPlateau`, set by
#' `attr(FunctionName, "stopAtPlateau") <- 10L`.
#'
#' @param InitializeData,CleanUpData Deprecated and will be removed in a
#'        future release.  Prepare `dataset` yourself (e.g. with
#'        [`PrepareData()`]) before
#'        calling `TreeSearch()`, rather than supplying these hooks; and use
#'        your own `on.exit()` if your `TreeScorer` holds an external resource
#'        that needs releasing.
#' @param TreeScorer function to score a given tree.
#'        The function will be passed three parameters, corresponding to the
#'        `parent` and `child` entries of a tree's edge list, and `dataset`.
#'        The default, [`EdgeListScore()`], requires `dataset` to be a
#'        [`ParsimonyData`][PrepareData] object (equal weights, implied
#'        weights or profile parsimony, according to how it was prepared).
#'        Under implied weights, its scores match those of
#'        `TreeLength(extended_iw = FALSE)`, not the default `TreeLength()`.
#'
#' @param verbosity Numeric specifying level of detail to display in console:
#' larger numbers provide more verbose feedback to the user.
#' @param \dots further arguments to pass to `TreeScorer()`, or to
#' `EdgeListSearch()`: for example, `stopAtScore`, a score at which to end the
#' search.
#'
#' @return
#' `TreeSearch()` returns a tree, with attributes `score`, giving its score
#' according to `TreeScorer()`, and `hits`, giving the number of times that the
#' search found this score.
#'
#' @seealso
#' \itemize{
#' \item \code{\link{Fitch}}, calculates parsimony score;
#' \item \code{\link{RootedNNI}}, conducts tree rearrangements;
#' \item \code{\link{Ratchet}}, alternative heuristic, useful to escape local
#'   optima.
#' }
#'
#' @examples
#' data("Lobo", package="TreeTools")
#' njtree <- TreeTools::NJTree(Lobo.phy)
#' loboData <- PrepareData(Lobo.phy)
#'
#' ## Only run examples in interactive R sessions
#' if (interactive()) {
#'   TreeSearch(njtree, loboData, maxIter = 20, EdgeSwapper = NNISwap)
#'   TreeSearch(njtree, loboData, maxIter = 20, EdgeSwapper = RootedSPRSwap)
#'   TreeSearch(njtree, loboData, maxIter = 20, EdgeSwapper = TBRSwap)
#'
#'   # Implied weighting (concavity constant k = 10):
#'   TreeSearch(njtree, PrepareData(Lobo.phy, concavity = 10), maxIter = 20)
#' }
#' @template MRS
#' @family custom search functions
#' @importFrom TreeTools Preorder RenumberEdges RenumberTips
#' @export
TreeSearch <- function (tree, dataset,
                        InitializeData = NULL,
                        CleanUpData    = NULL,
                        TreeScorer     = EdgeListScore,
                        EdgeSwapper    = TBRSwap,
                        maxIter = 100L, maxHits = 20L,
                        stopAtPeak = FALSE, stopAtPlateau = 0L,
                        verbosity = 1L, ...) {
  .CheckArgOrder(tree, dataset, "TreeSearch(tree, dataset)")
  if (dim(tree[["edge"]])[1] != 2 * tree[["Nnode"]]) {
    stop("tree must be bifurcating; try rooting with ape::root")
  }
  tree <- .RenumberSearchTips(tree, dataset)
  edgeList <- tree[["edge"]]
  edgeList <- RenumberEdges(edgeList[, 1], edgeList[, 2])

  if (!is.null(InitializeData) || !is.null(CleanUpData)) {
    .DeprecatedSearchHooks("TreeSearch")
    initializedData <- if (is.null(InitializeData)) dataset else
      InitializeData(dataset)
    if (!is.null(CleanUpData)) {
      on.exit(initializedData <- CleanUpData(initializedData))
    }
  } else {
    initializedData <- dataset
  }

  edgeList <- EdgeListSearch(edgeList, initializedData, TreeScorer = TreeScorer, 
                             EdgeSwapper = EdgeSwapper, maxIter = maxIter, 
                             maxHits = maxHits, stopAtPeak = stopAtPeak,
                             stopAtPlateau = stopAtPlateau,
                             verbosity = verbosity, ...)
  
  tree <- .SetEdgeList(tree, edgeList)
  attr(tree, "score") <- edgeList[[3]]
  attr(tree, "hits") <- edgeList[[4]]
  
  # Return:
  tree 
}
