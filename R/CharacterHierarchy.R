#' Define character hierarchy for inapplicable data
#'
#' Specify the dependency structure between characters in a morphological
#' dataset that uses reductive coding.  A "controlling primary" character
#' (typically presence/absence of a structure) determines whether its
#' associated "secondary" characters are applicable.  Secondary characters
#' can in turn control tertiary characters, and so on.
#'
#' This hierarchy is required by the HSJ
#' \insertCite{Hopkins2021}{TreeSearch} and step-matrix
#' \insertCite{Goloboff2021}{TreeSearch} approaches to inapplicable
#' characters, and is passed to [`MaximizeParsimony()`] via the `hierarchy`
#' argument.
#'
#' @section Coding controlling characters:
#' A controlling character is coded `0` where a structure is absent and `1` where
#' it is present.  Where this is not known, `{01}` and `?` are equivalent.
#'
#' @section Character weights:
#' A controlling character and all the characters that depend on it (directly or
#' indirectly) are scored as a single block, whose score is multiplied by the
#' weight of its characters.  All characters in a block must therefore have the
#' same weight in `attr(dataset, "weight")`; a weight of zero excludes the block.
#' Where several characters share a pattern, the weight of that pattern is
#' divided equally between them.
#'
#' @param ... Named arguments where each name is the index of a controlling
#'   character (coerced to integer) and each value is an integer vector of
#'   the character indices it controls.  Use nested [`list()`]s for deeper
#'   hierarchies (see Examples).  Nested hierarchies can be constructed, but are
#'   not yet supported by scoring and search functions, which will give an error.
#'
#' @return An object of class `"CharacterHierarchy"`.
#'
#' @examples
#' # Simple: character 1 controls characters 2-5
#' h <- CharacterHierarchy("1" = 2:5)
#'
#' # Multiple controlling primaries
#' h <- CharacterHierarchy("1" = 2:5, "6" = 7:8)
#'
#' # Nested: char 1 controls 2-5; char 3 further controls 9-10
#' h <- CharacterHierarchy("1" = list(2, 3, 4, 5, "3" = 9:10))
#'
#' @references
#' \insertAllCited{}
#' @family tree scoring
#' @seealso [MaximizeParsimony()], [HierarchyFromNames()]
#' @export
CharacterHierarchy <- function(...) {
  args <- list(...)
  if (length(args) == 0L) {
    stop("At least one controlling character must be specified.")
  }
  tree <- .ParseHierarchyArgs(args)
  structure(tree, class = "CharacterHierarchy")
}

# Parse user args into a normalized tree structure.
# Returns a list of nodes, each:
#   list(controlling = int, dependents = int[], children = list(<node>, ...))
# "children" are sub-hierarchies (controlling secondaries).
.ParseHierarchyArgs <- function(args) {
  if (is.null(names(args)) || any(names(args) == "")) {
    stop("Every element of `...` must be named with the controlling ",
         "character index.")
  }
  controllingIndices <- .CharacterIndex(
    names(args), "Controlling character names must be integer indices"
  )

  lapply(seq_along(args), function(i) {
    ctrl <- controllingIndices[i]
    val <- args[[i]]
    .ParseOneBlock(ctrl, val)
  })
}

# Convert `x` to integer character indices, with an error (rather than silent
# truncation) if any entry is not a whole number.
.CharacterIndex <- function(
    x, message = "Dependent characters must be specified by integer indices") {
  index <- suppressWarnings(as.numeric(x))
  bad <- is.na(index) | index != trunc(index) |
    abs(index) > .Machine[["integer.max"]]
  if (any(bad)) {
    stop(message, "; got ", paste0("'", x[bad], "'", collapse = ", "), ".",
         call. = FALSE)
  }
  as.integer(index)
}

# Error if any character occurs more than once within a block.
.CheckBlockRepeats <- function(ctrl, dependents) {
  indices <- c(ctrl, dependents)
  if (anyDuplicated(indices)) {
    stop("Character(s) ",
         paste(unique(indices[duplicated(indices)]), collapse = ", "),
         " repeated within the block controlled by character ", ctrl, ".",
         call. = FALSE)
  }
}

# Parse a single controlling-character block.
# val can be:
#   - integer vector: simple list of dependent character indices
#   - list with mixed named/unnamed elements: unnamed = dependents,
#     named = sub-hierarchies (controlling secondaries)
.ParseOneBlock <- function(ctrl, val) {
  if (is.numeric(val) && is.null(names(val))) {
    # Simple case: vector of dependent indices
    dependents <- .CharacterIndex(val)
    .CheckBlockRepeats(ctrl, dependents)
    return(list(
      controlling = as.integer(ctrl),
      dependents = dependents,
      children = list()
    ))
  }
  if (is.list(val)) {
    nms <- names(val)
    if (is.null(nms)) nms <- rep("", length(val))
    dependents <- integer(0)
    subControllers <- integer(0)
    children <- list()
    for (j in seq_along(val)) {
      if (nms[j] == "") {
        # Unnamed: a dependent character index
        dependents <- c(dependents, .CharacterIndex(val[[j]]))
      } else {
        # Named: a sub-hierarchy
        subCtrl <- .CharacterIndex(
          nms[j], "Sub-hierarchy names must be integer character indices"
        )
        subControllers <- c(subControllers, subCtrl)
        children <- c(children, list(.ParseOneBlock(subCtrl, val[[j]])))
      }
    }
    # Check explicit dependents and sub-controllers separately, as a character
    # may legitimately be listed once as each
    .CheckBlockRepeats(ctrl, dependents)
    .CheckBlockRepeats(ctrl, subControllers)
    return(list(
      controlling = as.integer(ctrl),
      # Sub-controlling characters are also dependents of this block.
      # A sub-controller may also be listed as an explicit dependent (e.g.
      # `list(2, 3, 4, 5, "3" = 9:10)`); keep it once so ValidateHierarchy()
      # does not flag it as appearing in multiple blocks.
      dependents = unique(c(dependents, subControllers)),
      children = children
    ))
  }
  # Other vectors, e.g. named or character
  dependents <- .CharacterIndex(val)
  .CheckBlockRepeats(ctrl, dependents)
  list(
    controlling = as.integer(ctrl),
    dependents = dependents,
    children = list()
  )
}

#' @export
print.CharacterHierarchy <- function(x, ...) {
  cat("CharacterHierarchy\n")
  .PrintBlock <- function(node, indent = 1L) {
    pad <- strrep("  ", indent)
    cat(sprintf("%sChar %d controls: {%s}\n",
                pad, node$controlling,
                paste(node$dependents, collapse = ", ")))
    for (child in node$children) {
      .PrintBlock(child, indent + 1L)
    }
  }
  for (node in x) {
    .PrintBlock(node)
  }
  invisible(x)
}

#' Validate a CharacterHierarchy against a dataset
#'
#' Check that a [`CharacterHierarchy`] object is consistent with a
#' [`phyDat`][phangorn::phyDat] dataset: character indices exist,
#' controlling characters are binary (absent/present), secondaries are
#' coded inapplicable where expected, and no character appears in
#' multiple blocks.
#'
#' @param hierarchy A [`CharacterHierarchy`] object.
#' @param dataset A `phyDat` object.
#'
#' @return `hierarchy`, invisibly (called for side effects: stops with an
#'   informative error if validation fails).
#'
#' @keywords internal
#' @importFrom utils head
#' @export
ValidateHierarchy <- function(hierarchy, dataset) {
  if (!inherits(hierarchy, "CharacterHierarchy")) {
    stop("`hierarchy` must be a CharacterHierarchy object.")
  }
  if (!inherits(dataset, "phyDat")) {
    stop("`dataset` must be a phyDat object.")
  }

  nChar <- length(attr(dataset, "index"))
  allLevels <- attr(dataset, "allLevels")

  # `dataset` need not contain the inapplicable token: dropping taxa may leave
  # only those in which every controlling character is present or unknown.

  # Build the original character matrix, as tokens
  idx <- attr(dataset, "index")
  tokenMat <- do.call(rbind, lapply(dataset, `[`, idx))
  origMat <- tokenMat
  origMat[] <- allLevels[tokenMat]

  # What each token says about a structure, in a controlling character
  presence <- .TokenPresence(dataset)

  # Track all characters claimed by any block

  claimed <- integer(0)

  .ValidateBlock <- function(node) {
    ctrl <- node$controlling
    deps <- node$dependents

    # Scoring nested blocks independently would count a change in a
    # sub-controlling character twice
    if (length(node$children) > 0L) {
      stop("Nested hierarchies are not yet supported: character ",
           node$children[[1]]$controlling, " is controlled by character ",
           ctrl, " but controls further characters.", call. = FALSE)
    }

    # Check indices exist
    allIdx <- c(ctrl, deps)
    bad <- allIdx[allIdx < 1L | allIdx > nChar]
    if (length(bad) > 0L) {
      stop(sprintf(
        "Character index(es) %s out of range [1, %d].",
        paste(bad, collapse = ", "), nChar
      ))
    }

    # Check for repeats within this block
    .CheckBlockRepeats(ctrl, deps)

    # Check no double-claiming
    overlap <- intersect(allIdx, claimed)
    if (length(overlap) > 0L) {
      stop(sprintf(
        "Character(s) %s appear in multiple hierarchy blocks.",
        paste(overlap, collapse = ", ")
      ))
    }
    claimed <<- c(claimed, allIdx)

    # Check controlling character is binary (has exactly states "0" and "1",
    # possibly with inapplicable/missing, or an ambiguity between them)
    ctrlTokens <- tokenMat[, ctrl]
    if (anyNA(presence[ctrlTokens])) {
      stop(sprintf(
        paste0("Controlling character %d must be binary (states '0' and '1'),",
               " but has states: %s."),
        ctrl,
        paste(setdiff(allLevels[unique(ctrlTokens)], c("?", "-")),
              collapse = ", ")
      ))
    }

    # Check secondaries are "-" where controlling is "0"
    absentTaxa <- which(presence[ctrlTokens] == "absent" &
                          allLevels[ctrlTokens] != "-")
    if (length(absentTaxa) > 0L) {
      for (d in deps) {
        depVals <- origMat[absentTaxa, d]
        badTaxa <- which(!depVals %in% c("-", "?"))
        if (length(badTaxa) > 0L) {
          badNames <- rownames(origMat)[absentTaxa[badTaxa]]
          stop(sprintf(
            paste0("Secondary character %d has non-inapplicable values for ",
                   "taxa where controlling character %d is absent: %s."),
            d, ctrl, paste(head(badNames, 5), collapse = ", ")
          ))
        }
      }
    }
  }

  for (node in hierarchy) {
    .ValidateBlock(node)
  }

  invisible(hierarchy)
}


# Interpret each token of `dataset` as an entry in a controlling character.
#
# Returns a character vector, corresponding to `attr(dataset, "allLevels")`:
#   "absent": "0", "-", or an ambiguity between them;
#   "present": "1";
#   "unknown": "?", or an ambiguity that includes "1", such as "{01}";
#   NA: a token with any other state, which a controlling character can't take.
.TokenPresence <- function(dataset) {
  allLevels <- attr(dataset, "allLevels")
  levels <- attr(dataset, "levels")
  possible <- attr(dataset, "contrast") > 0

  absent <- rowSums(possible[, levels %in% c("0", "-"), drop = FALSE]) > 0
  present <- rowSums(possible[, levels == "1", drop = FALSE]) > 0
  other <- rowSums(possible[, !levels %in% c("0", "1", "-"), drop = FALSE]) > 0

  presence <- ifelse(present, ifelse(absent, "unknown", "present"), "absent")
  presence[other] <- NA_character_
  presence[allLevels == "-"] <- "absent"
  presence[allLevels == "?"] <- "unknown"
  presence
}


#' Construct a CharacterHierarchy from TNT-style character names
#'
#' Parse character names following the TNT convention where controlling
#' characters are named `sup_<tag>` and their dependent characters are
#' named `sub_<tag>[_suffix]`.  Tags must match between a controlling
#' character and its dependents.
#'
#' Tags may themselves contain underscores: `sub_long_tail_colour` depends on
#' `sup_long_tail`.  If it could also depend on another character, such as
#' `sup_long`, the longest matching tag is used, with a warning.
#' `sub_` characters that match no controlling character are treated as ordinary
#' characters, with a warning.
#'
#' Nested hierarchies, in which a dependent character itself controls further
#' characters, cannot be expressed in character names;
#' see [`CharacterHierarchy()`].
#'
#' [`ReadCharacters()`][TreeTools::ReadCharacters] replaces underscores in
#' character names with spaces, so spaces are treated as underscores in any name
#' that contains no underscore: `sub tail colour` is equivalent to
#' `sub_tail_colour`.
#'
#' @param charNames Character vector of names, one per original character.
#'
#' @return A [`CharacterHierarchy`] object, or `NULL` if no hierarchy is
#'   detected.
#'
#' @examples
#' names <- c("sup_tail", "sub_tail_colour", "sub_tail_shape",
#'             "sup_wing", "sub_wing_venation", "eyes")
#' HierarchyFromNames(names)
#'
#' @family tree scoring
#' @seealso [CharacterHierarchy()]
#' @export
HierarchyFromNames <- function(charNames) {
  if (!is.character(charNames) || length(charNames) == 0L) {
    stop("`charNames` must be a non-empty character vector.")
  }

  # TreeTools::ReadCharacters() replaces "_" with " "
  spaced <- !grepl("_", charNames, fixed = TRUE)
  charNames[spaced] <- gsub(" ", "_", charNames[spaced], fixed = TRUE)

  # Find sup_ and sub_ characters
  supIdx <- grep("^sup_", charNames)
  subIdx <- grep("^sub_", charNames)

  if (length(supIdx) == 0L) {
    return(NULL)
  }

  # Extract tags
  supTags <- sub("^sup_", "", charNames[supIdx])
  if (anyDuplicated(supTags)) {
    stop("Each controlling character must have its own tag; repeated: ",
         paste0("sup_", unique(supTags[duplicated(supTags)]), collapse = ", "),
         ".")
  }

  # Match each sub_ character to the sup_ character whose tag begins its name.
  # Tags may contain underscores, so several may match: use the longest.
  subNames <- sub("^sub_", "", charNames[subIdx])
  matches <- lapply(subNames, function(subName) {
    hits <- which(startsWith(paste0(subName, "_"), paste0(supTags, "_")))
    hits[order(nchar(supTags[hits]), decreasing = TRUE)]
  })

  orphan <- lengths(matches) == 0L
  if (any(orphan)) {
    warning("Treating sub_ characters with no corresponding sup_ character as ",
            "ordinary characters: ",
            paste(charNames[subIdx[orphan]], collapse = ", "), ".")
  }

  ambiguous <- lengths(matches) > 1L
  if (any(ambiguous)) {
    chosen <- vapply(matches[ambiguous], `[[`, integer(1), 1L)
    warning("Some sub_ characters match several sup_ characters; ",
            "using the longest match: ",
            paste0(charNames[subIdx[ambiguous]], " (",
                   charNames[supIdx[chosen]], ")", collapse = ", "), ".")
  }

  parent <- vapply(matches, `[`, integer(1), 1L)
  args <- lapply(seq_along(supIdx), function(i) subIdx[which(parent == i)])
  names(args) <- supIdx

  do.call(CharacterHierarchy, args)
}


#' Extract all character indices from a hierarchy
#'
#' Returns all character indices (controlling + dependent) referenced by
#' a [`CharacterHierarchy`], useful for partitioning characters into
#' hierarchy vs. non-hierarchy sets.
#'
#' @param hierarchy A [`CharacterHierarchy`] object.
#'
#' @return An integer vector of character indices (unsorted, may contain
#'   duplicates if the hierarchy is malformed).
#'
#' @keywords internal
#' @export
HierarchyChars <- function(hierarchy) {
  .CollectIndices <- function(node) {
    c(node$controlling, node$dependents,
      unlist(lapply(node$children, .CollectIndices)))
  }
  unique(unlist(lapply(hierarchy, .CollectIndices)))
}


#' List top-level controlling characters
#'
#' @param hierarchy A [`CharacterHierarchy`] object.
#' @return Integer vector of top-level controlling character indices.
#' @keywords internal
#' @export
HierarchyControlling <- function(hierarchy) {
  vapply(hierarchy, `[[`, integer(1), "controlling")
}


# Build the tip-labels matrix for HSJ scoring.
#
# Converts a phyDat dataset into an integer matrix of per-tip, per-character
# TOKEN labels (0-based indices into `attr(dataset, "allLevels")`, NOT state
# indices into `attr(dataset, "levels")`; the two only sometimes coincide --
# see T-375/T-376) for the C++ HSJ scorer: length(dataset) rows (tips) by
# length(attr(dataset, "index")) columns (original characters).
.BuildTipLabels <- function(dataset) {
  idx <- attr(dataset, "index")
  nTip <- length(dataset)
  nChar <- length(idx)

  # dataset is a list of integer vectors (pattern indices per tip)
  # Expand via index to original characters, convert to 0-based
  mat <- matrix(0L, nrow = nTip, ncol = nChar)
  for (t in seq_len(nTip)) {
    patternTokens <- dataset[[t]]    # token indices for each pattern
    mat[t, ] <- patternTokens[idx] - 1L  # 0-based
  }
  mat
}


# Identify the primary "absent" state for HSJ scoring.
#
# Returns the 0-based STATE (`levels`) index of the controlling primary
# character's *absent* state, for the C++ HSJ scorer's `absent_state`
# argument -- NOT a token/`allLevels` index (T-375/T-376: `tip_labels`, built
# by .BuildTipLabels() below, holds token indices, a different index space;
# the C++ kernel translates a tip's token into this state space via
# `DataSet::token_states` before comparing it to this value).
#
# Under reductive coding (Hopkins & St John 2021) the primary codes a
# structure's presence/absence, conventionally "0" = absent, "1" = present.
# The index of "0" depends on the dataset's `levels` ordering (e.g. it is 1 for
# c("-", "0", "1") but 0 for c("0", "1")), so it must be computed rather than
# hard-coded.  The inapplicable token "-" is also treated as absent by the
# scorer; if no "0" level exists, the index of "-" is returned, or -1 if there
# is no "-" either, and thus no state that denotes absence.
.HSJAbsentState <- function(dataset) {
  lv <- attr(dataset, "levels")
  idx <- match("0", lv)
  if (is.na(idx)) {
    idx <- match("-", lv)
  }
  if (is.na(idx)) -1L else as.integer(idx - 1L)
}


# Convert a CharacterHierarchy into a flat list of hierarchy blocks for the C++
# ts_hsj_score() bridge.  Each block is a list with `primary` (0-based),
# `secondaries` (0-based integer vector) and `weight` (multiplier applied to the
# block's score).  `blockWeights` gives one weight per top-level block, inherited
# by the blocks nested within it; blocks with zero weight are omitted.
.HierarchyToBlocks <- function(hierarchy,
                               blockWeights = rep(1, length(hierarchy))) {
  .FlattenBlock <- function(node, weight) {
    block <- list(
      primary = node$controlling - 1L,
      secondaries = node$dependents - 1L,
      weight = as.double(weight)
    )
    childBlocks <- lapply(node$children, .FlattenBlock, weight)
    c(list(block), unlist(childBlocks, recursive = FALSE))
  }
  keep <- blockWeights > 0
  blocks <- unlist(Map(.FlattenBlock, unclass(hierarchy)[keep],
                       blockWeights[keep]),
                   recursive = FALSE)
  if (is.null(blocks)) list() else unname(blocks)
}


# Apply block weights to the step-matrix characters from RecodeHierarchy(),
# which correspond one-to-one with top-level blocks.  Scaling a cost matrix
# scales the character's length; characters with zero weight are omitted.
.WeightSankoffChars <- function(sankoffChars, blockWeights) {
  keep <- blockWeights > 0
  Map(function(ch, weight) {
    ch$cost_matrix <- ch$cost_matrix * weight
    ch
  }, sankoffChars[keep], blockWeights[keep])
}


# All characters in a top-level hierarchy block, including nested dependents.
.BlockChars <- function(node) {
  unique(c(node$controlling, node$dependents,
           unlist(lapply(node$children, .BlockChars))))
}


# Partition character weights between ordinary characters and hierarchy blocks.
#
# `attr(dataset, "weight")` holds the total weight of each *pattern*, which is
# shared equally between the characters that exhibit that pattern.
#
# A block is scored as a unit, so has a single weight: that shared by all of its
# characters.  How to weight a block whose characters differ in weight is not
# defined, so this is an error.
#
# Returns a list with:
#   char: weight of each original character
#   free: weight of each pattern, counting only non-hierarchy characters
#   block: weight of each top-level block
# These are unscaled, and may be fractional.
.PartitionWeights <- function(dataset, hierarchy) {
  weight <- attr(dataset, "weight")
  index <- attr(dataset, "index")
  .ScaleWeight(weight) # Error if weights are invalid

  nChar <- tabulate(index, length(weight))
  charWeight <- (weight / nChar)[index]

  blockChars <- lapply(hierarchy, .BlockChars)
  blockWeight <- vapply(blockChars, function(chars) {
    w <- charWeight[chars]
    if (diff(range(w)) > sqrt(.Machine$double.eps) * max(w)) {
      stop("Characters in a hierarchy block must have equal weights; ",
           "characters ", paste(chars, collapse = ", "), " have weights ",
           paste(signif(w, 4), collapse = ", "), ".", call. = FALSE)
    }
    w[[1]]
  }, double(1))

  nHierarchy <- tabulate(index[unlist(blockChars)], length(weight))
  free <- ifelse(nHierarchy == 0L, weight,
                 weight * (nChar - nHierarchy) / nChar)

  list(char = charWeight, free = free, block = blockWeight)
}


# Express the weights of ordinary characters and hierarchy blocks on a common
# integer scale: if any is fractional, all are multiplied by the same factor.
# `free` and `block` are as returned by .PartitionWeights().
.ScaleHierarchyWeights <- function(free, block) {
  scaled <- .ScaleWeight(c(free, block))
  isFree <- seq_along(scaled) <= length(free)
  list(free = scaled[isFree], block = scaled[!isFree])
}


# Weights for scoring `dataset` under `hierarchy`: a list with integer entries
# `free` (one per pattern, excluding the contribution of hierarchy characters)
# and `block` (one per top-level block).
.HierarchyWeights <- function(dataset, hierarchy) {
  weights <- .PartitionWeights(dataset, hierarchy)
  .ScaleHierarchyWeights(weights[["free"]], weights[["block"]])
}


# Pattern weights for the ordinary (Fitch) part of a hierarchical score.
# Patterns appearing only in hierarchy characters end up with weight 0.
.NonHierarchyWeights <- function(dataset, hierarchy) {
  .HierarchyWeights(dataset, hierarchy)[["free"]]
}


# Generate resampled weights for hierarchical resampling.
#
# Instead of treating every character independently, groups characters into
# resampling units: each non-hierarchy character is one unit, and each
# top-level hierarchy block (primary + all dependents, recursively) is one
# unit.  Jackknife or bootstrap operates on these units.  A unit retains its
# weight when sampled; units with zero weight are excluded from sampling.
#
# Returns a list with:
#   nonHierarchyWeights: pattern weights for Fitch scoring (non-hierarchy
#     chars only, reflecting which free chars were sampled)
#   blockWeights: weight of each top-level block when sampled once, on the same
#     scale as nonHierarchyWeights
#   blockCounts: integer vector (length = number of top-level blocks)
#     giving how many times each block was sampled (0/1 for jackknife,
#     0+ for bootstrap)
.HierarchicalResampleWeights <- function(dataset, hierarchy, bootstrap,
                                         proportion) {
  idx <- attr(dataset, "index")
  weights <- .PartitionWeights(dataset, hierarchy)
  blockWeight <- weights[["block"]]
  nBlocks <- length(blockWeight)

  freeChars <- setdiff(seq_along(idx), HierarchyChars(hierarchy))
  freeChars <- freeChars[weights[["char"]][freeChars] > 0]
  activeBlocks <- which(blockWeight > 0)
  nFree <- length(freeChars)
  nUnits <- nFree + length(activeBlocks)
  # Use one scale for every replicate
  scaled <- .ScaleHierarchyWeights(weights[["char"]][freeChars], blockWeight)

  blockCounts <- integer(nBlocks)
  if (nUnits < 2L) {
    # Degenerate: can't jackknife with < 2 units
    unitCounts <- rep(1L, nUnits)
  } else {
    sampled <- if (bootstrap) {
      sample.int(nUnits, nUnits, replace = TRUE)
    } else {
      nKeep <- max(1L, ceiling(proportion * nUnits))
      nKeep <- min(nKeep, nUnits - 1L)
      sample.int(nUnits, nKeep, replace = FALSE)
    }
    unitCounts <- tabulate(sampled, nbins = nUnits)
  }

  # Non-hierarchy pattern weights from retained free chars
  nhWeights <- integer(length(attr(dataset, "weight")))
  for (i in seq_len(nFree)) {
    pat <- idx[freeChars[i]]
    nhWeights[pat] <- nhWeights[pat] + unitCounts[i] * scaled[["free"]][i]
  }

  blockCounts[activeBlocks] <- unitCounts[nFree + seq_along(activeBlocks)]

  list(
    nonHierarchyWeights = nhWeights,
    blockWeights = scaled[["block"]],
    blockCounts = blockCounts
  )
}
