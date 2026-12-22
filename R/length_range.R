#' Minimum and Maximum lengths possible for a character
#' 
#' The smallest and largest length that a phylogenetic character can attain on
#' any tree.
#' 
#' Lengths are those calculated by [`TreeLength()`] under its default treatment
#' of inapplicable tokens \insertCite{Brazeau2019}{TreeSearch}.
#' A leaf whose applicability is ambiguous (e.g. `{0, -}`) is thus treated as
#' inapplicable only where a tree can reconstruct it as such.
#' 
#' `MinimumLength()` is exact: some tree attains the length returned.
#' 
#' No tree is longer than `MaximumLength()`, and some tree usually attains it.
#' It may be an overestimate where tokens overlap without all sharing a state
#' (e.g. `{01}`, `{12}` and `{02}`), if the character also includes inapplicable
#' tokens or has six or more states.
#' 
#' @param x An object of class `phyDat`;
#' or a string to be coerced to a `phyDat` object via 
#' [`TreeTools::StringToPhyDat()`];
#' or an integer vector listing the tokens that may be present at each 
#' tip along a single character, with each token represented as a binary digit;
#' e.g. a value of 11 ( = 2^0 + 2^1 + 2^3) means that
#' the tip may have tokens 0, 1 or 3.
#' 
#' Inapplicable tokens should be denoted with the integer `0` (not 2^0).
#' 
#' @inheritParams CharacterLength
#' 
#' @return `MinimumLength()` returns a vector of integers specifying the 
#' minimum number of steps that each character must contain.
#'
#' @examples
#' data("inapplicable.datasets")
#' myPhyDat <- inapplicable.phyData[[4]]
#' 
#' # load your own data with
#' # my.PhyDat <- as.phyDat(read.nexus.data("filepath"))
#' # or Windows users can select a file interactively using:
#' # my.PhyDat <- as.phyDat(read.nexus.data(choose.files()))
#' 
#' class(myPhyDat) # phyDat object
#' 
#' # Minimum length of each character in turn
#' MinimumLength(myPhyDat)
#' 
#' # Collapse duplicate characters, per phyDat compression
#' MinimumLength(myPhyDat, compress = TRUE)
#' 
#' # Calculate length of a single character from its textual representation
#' MinimumLength("-{-1}{-2}{-3}2233")
#' MaximumLength("----0011")
#' @references \insertAllCited{}
#' @template MRS
#' @family tree scoring
#' @export
MinimumLength <- function (x, compress = FALSE) UseMethod("MinimumLength")

# Decompose the tokens of a `phyDat` object by applicability.
# @return A list of three matrices, with a row per character and a column per
# leaf:
# - `states`: integer whose bits denote the applicable states in each token;
# - `isInapp`: is the token unambiguously inapplicable?
# - `maybeInapp`: is the token {-, X}, i.e. of ambiguous applicability?
.TokenStates <- function(x) {
  at <- attributes(x)
  levels <- at[["levels"]]
  cont <- at[["contrast"]]
  isGap <- levels == "-"
  powersOf2 <- 2L ^ (seq_len(sum(!isGap)) - 1L)
  
  states <- as.integer(cont[, !isGap, drop = FALSE] %*% powersOf2)
  hasGap <- rowSums(cont[, isGap, drop = FALSE]) > 0
  
  token <- unlist(x, use.names = FALSE)
  .ByChar <- function(value) matrix(value[token], at[["nr"]], length(x))
  list(states = .ByChar(states),
       isInapp = .ByChar(hasGap & states == 0),
       maybeInapp = .ByChar(hasGap & states != 0))
}

#' @rdname MinimumLength
#' @export
MinimumLength.phyDat <- function (x, compress = FALSE) {
  tokens <- .TokenStates(x)
  states <- tokens[["states"]]
  maybeInapp <- tokens[["maybeInapp"]]
  
  # Applicability is reconstructed before states are, with ties resolved in
  # favour of applicability.  A {-, X} leaf can therefore only be inapplicable
  # if an inapplicable region can exist: that is, if there are two inapplicable
  # leaves, or if there is one and no leaf is unambiguously applicable.
  nInapp <- rowSums(tokens[["isInapp"]])
  nApp <- length(x) - nInapp - rowSums(maybeInapp)
  gapPossible <- nInapp > 1 | (nInapp == 1 & nApp == 0)
  states[gapPossible & maybeInapp] <- 0L
  
  ret <- apply(states, 1, MinimumLength.numeric)
  
  # Return:
  if (compress) {
    ret
  } else {
    ret[attr(x, "index")]
  }
}

#' @rdname MinimumLength
#' @export
MinimumLength.numeric <- function (x, compress = NA) {
  
  uniqueTokens <- unique(x[x > 0])
  if (length(uniqueTokens) < 2) {
    return (0)
  }
  tokens <- vapply(uniqueTokens, intToBits, raw(32)) != 00
  
  # Return:
  .FewestStates(tokens[rowSums(tokens) > 0, , drop = FALSE]) - 1
}

# Size of the smallest set of states that includes a state from every token.
# This is the minimum hitting set problem, solved exactly by branch and bound.
# @param tokens Logical matrix: is state (row) a member of token (column)?
# @param best Integer: size of the smallest set known; return this value if it
# cannot be improved upon.
.FewestStates <- function(tokens, best = nrow(tokens)) {
  if (ncol(tokens) == 0) {
    return(0)
  }
  if (best < 2) {
    return(best)
  }
  
  # Any state that satisfies a token also satisfies its supersets
  tokens <- tokens[, !duplicated(tokens, MARGIN = 2), drop = FALSE]
  nShared <- crossprod(tokens)
  superset <- colSums(nShared == diag(nShared)) > 1
  tokens <- tokens[, !superset, drop = FALSE]
  
  tokenSize <- colSums(tokens)
  if (all(tokenSize == 1)) {
    return(min(best, ncol(tokens)))
  }
  
  # Ignore states that occur only where some other state also occurs
  tokens <- tokens[!duplicated(tokens), , drop = FALSE]
  nShared <- tcrossprod(tokens)
  dominated <- rowSums(nShared == diag(nShared)) > 1
  tokens <- tokens[!dominated, , drop = FALSE]
  
  # Abandon this branch if even the most widespread states are insufficient
  nTokens <- rowSums(tokens)
  if (sum(cumsum(sort(nTokens, decreasing = TRUE)) < ncol(tokens)) + 1 >= best) {
    return(best)
  }
  
  # One state from the smallest token must be selected: try each in turn,
  # starting with the most widespread
  options <- which(tokens[, which.min(colSums(tokens))])
  for (state in options[order(nTokens[options], decreasing = TRUE)]) {
    remaining <- tokens[, !tokens[state, ], drop = FALSE]
    best <- min(best, 1 + .FewestStates(remaining, best - 1))
  }
  best
}

#' @importFrom TreeTools NexusTokens StringToPhyDat
.MumLength.character <- function (x, Func) {
  nTip <- length(NexusTokens(x[[1]]))
  vapply(x, function (x) Func(StringToPhyDat(x, nTip)), 1, USE.NAMES = FALSE)
}

#' @rdname MinimumLength
#' @export
MinimumLength.character <- function (x, compress = TRUE) {
  .MumLength.character(x, MinimumLength.phyDat)
}

#' @rdname MinimumLength
#' @export
MaximumLength.character <- function (x, compress = TRUE) {
  .MumLength.character(x, MaximumLength.phyDat)
}


#' @rdname MinimumLength
MinimumSteps <- function(x) {
  .Deprecated("MinimumLength",
              msg = "Renamed to `MinimumLength()` and recoded to better support inapplicable tokens")
  MinimumLength(x, compress = TRUE)
}

#' @rdname MinimumLength
#' @return `MaximumLength()` returns a vector of integers specifying the
#' maximum number of steps that each character can attain in a parsimonious
#' reconstruction on a tree.
#' @export
MaximumLength <- function(x, compress = FALSE) {
  UseMethod("MaximumLength")
}

#' @rdname MinimumLength
#' @export
MaximumLength.numeric <- function(x, compress = NA) {
  .MaxLength(x[x > 0], sum(x == 0))
}

# @param states Integer vector whose bits denote the applicable states of each
# leaf that is not unambiguously inapplicable.
# @param nInapp Integer: number of unambiguously inapplicable leaves.
# @param maybeInapp Logical vector: might each entry of `states` alternatively
# be inapplicable?
.MaxLength <- function(states, nInapp, maybeInapp = logical(length(states))) {
  if (any(states >= 2 ^ 30)) {
    stop("MaximumLength() does not support more than 30 character states.")
  }
  
  if (nInapp > 0) {
    # A {-, X} leaf that includes every state present can never add a step
    repeat {
      uninformative <- maybeInapp & states == Reduce(bitwOr, states, 0L)
      if (!any(uninformative)) {
        break
      }
      states <- states[!uninformative]
      maybeInapp <- maybeInapp[!uninformative]
    }
  }
  
  if (length(states) == 0) {
    return(0)
  }
  
  # Assigning a single state to every node gives a reconstruction with (at most)
  # one step per leaf that lacks that state, so no tree can be longer than this.
  # This length is attained by joining leaves or clades whose state sets are
  # disjoint, each such union adding a step and removing one leaf that lacks
  # each state, until all that remain have a state in common.  (With six or more
  # states, tokens can overlap in ways that make the limit unattainable.)
  hasState <- vapply(states, intToBits, raw(32)) != 00
  steps <- length(states) - max(rowSums(hasState))
  
  # Inapplicable leaves can divide the applicable leaves into regions, with each
  # region after the first adding a step.  Two inapplicable leaves are
  # needed to separate the first pair of regions, and one for each region after.
  # Each region must contain an unambiguously applicable leaf, or it would be
  # reconstructed as inapplicable.
  nRegions <- min(max(1, nInapp - 1), sum(!maybeInapp))
  if (nInapp > 0 && nRegions == 0) {
    return(0)
  }
  extraRegions <- if (nInapp > 0) nRegions - 1 else 0
  
  # Return:
  # Each leaf after the first can add no more than one step.
  min(steps + extraRegions, length(states) - 1)
}

#' @rdname MinimumLength
#' @export
MaximumLength.phyDat <- function (x, compress = FALSE) {
  tokens <- .TokenStates(x)
  isInapp <- tokens[["isInapp"]]
  
  ret <- vapply(seq_len(nrow(isInapp)), function(i) {
    app <- !isInapp[i, ]
    .MaxLength(tokens[["states"]][i, app], sum(!app),
               tokens[["maybeInapp"]][i, app])
  }, double(1))
  
  # Return:
  if (compress) {
    ret
  } else {
    ret[attr(x, "index")]
  }
}
