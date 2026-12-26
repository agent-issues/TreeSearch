#' @inheritParams TreeSearch
#' @inheritParams EdgeListSearch
#' @param dataset For `BootstrapTree()`, a `ParsimonyData` object from
#' [`PrepareData()`].
#' @param maxIter Numeric specifying maximum number of iterations to perform in
#' tree search.
#' @param maxHits Numeric specifying maximum number of hits to accomplish in
#' tree search.
#' @param stopAtScore stop search as soon as this score is hit or beaten.
#' @param \dots further parameters to send to `TreeScorer()`
#'
#' @return `BootstrapTree()` returns a tree that is optimal under a random
#' sampling of the original characters.
#' Characters with whole-number and fractional weights are resampled as described
#' in [`Resample()`].
#'
#' @rdname Ratchet
#' @export
BootstrapTree <- function (edgeList, dataset, EdgeSwapper = NNISwap,
                           maxIter, maxHits, verbosity = 1L,
                           stopAtPeak = FALSE, stopAtPlateau = 0L,
                           TreeScorer = EdgeListScore, ...) {
  startWeights <- dataset[["original_weight"]]
  if (is.null(startWeights)) {
    stop("`dataset` must be a `ParsimonyData` object; prepare it first with ",
         "`PrepareData()`, or supply your own `Bootstrapper`.")
  }
  if (sum(startWeights) == 0L) {
    stop("`dataset[[\"original_weight\"]]` sums to zero; no characters ",
         "to resample.")
  }
  units <- dataset[["resample_units"]]
  if (is.null(units)) {
    units <- startWeights
  }
  .CheckBootstrapWeight(units, startWeights)
  eachChar <- seq_along(startWeights)
  deindexedChars <- rep.int(eachChar, units)
  resampling <- tabulate(
    deindexedChars[sample.int(length(deindexedChars), replace = TRUE)],
    length(startWeights)
  )
  # R copy-on-modify: the caller's `dataset` is unchanged.
  dataset[["weight"]] <- .DrawnWeight(resampling, units, startWeights)

  res <- EdgeListSearch(edgeList[1:2], dataset, TreeScorer = TreeScorer,
                        EdgeSwapper = EdgeSwapper,
                        maxIter = maxIter, maxHits = maxHits,
                        stopAtPeak = stopAtPeak, stopAtPlateau = stopAtPlateau,
                        verbosity = verbosity - 1L, ...)

  # Return:
  res[1:2]
}
