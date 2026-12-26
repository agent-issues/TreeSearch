#' Nearest neighbour interchange (NNI)
#' 
#' `NNI()` performs a single iteration of the nearest-neighbour interchange
#' algorithm; `RootedNNI()` retains the position of the root.
#' These functions are based on equivalents in the \pkg{phangorn} package.
#' `cNNI()` is an equivalent function coded in C, that runs much faster.
#' 
#' Branch lengths are not supported.
#' 
#' `NNI()` and `NNISwap()` treat trees as unrooted: the two edges that meet at
#' the root represent a single edge, and every rearrangement produces a
#' different unrooted topology.
#' A rearrangement next to the root may also move the root.
#' `RootedNNI()` and `RootedNNISwap()` do not rearrange the edges that meet at
#' the root, so trees retain the same two groups on either side of the root.
#' 
#' All nodes in a tree must be bifurcating; [ape::collapse.singles()] and
#' [ape::multi2di()] may help.
#' 
#' @param tree A tree of class `phylo`. 
#' For `cNNI()`, this must be a binary tree rooted on a single leaf, whose root
#' node is the lowest numbered internal node.
#' @inheritParams TreeTools::Renumber
#' @param edgeToBreak In (`Rooted`/`Double`)`NNI()`, an optional integer
#' specifying the index of an edge to rearrange, generated randomly if not
#' specified.
#' This must be an internal edge; in `NNI()`, an edge that connects the root to
#' an internal node counts as internal unless the root's other child is a leaf.
#' If \code{-1}, `NNI()` and `RootedNNI()` return a complete list of all trees one
#' step from the input tree.
#' In `cNNI()`, an integer from zero to `nEdge(tree) - nTip(tree) - 2`,
#' specifying which internal edge to break; negative values are not supported.
#' 
#' @return `NNI()` and `RootedNNI()` return a tree of class \code{phylo} or, if
#' `edgeToBreak = -1`, a set of trees of class \code{multiPhylo}.
#'
#' @references \insertCite{Felsenstein2004}{TreeSearch}
#' \insertAllCited{}
#' 
#' 
#' @examples
#' tree <- TreeTools::BalancedTree(8)
#' # A random rearrangement
#' NNI(tree)
#' cNNI(tree)
#' 
#' # All trees one NNI rearrangement away
#' NNI(tree, edgeToBreak = -1)
#' 
#' # Manual random sampling
#' cNNI(tree, sample.int(14 - 8 - 1, 1), sample.int(2, 1))
#' 
#' # A specified rearrangement
#' cNNI(tree, 0, 0)
#' 
#' # If a tree may not be binary, collapse nodes with
#' tree <- TreeTools::MakeTreeBinary(tree)
#' 
#' # If a tree may be improperly rooted, use
#' tree <- TreeTools::RootTree(tree, 1)
#' 
#' # If a tree may exhibit unusual node ordering, this can be addressed with
#' tree <- TreeTools::Preorder(tree)
#' @template MRS
#'
#' @family tree rearrangement functions
#' @export
NNI <- function (tree, edgeToBreak = NULL) {
  .TreeNNI(tree, edgeToBreak, NNISwap, .NNIEdges)
}

.TreeNNI <- function(tree, edgeToBreak, Swap, Breakable) {
  edge <- tree[["edge"]]
  parent <- edge[, 1]
  child <- edge[, 2]
  if (identical(as.numeric(edgeToBreak), -1)) {
    StopUnlessBifurcating(parent)
    breakable <- which(Breakable(parent, child, length(parent) / 2L + 2L))
    newEdges <- unlist(lapply(breakable, DoubleNNI,
                              parent = parent, child = child),
                       recursive = FALSE)
    # Return:
    structure(lapply(newEdges, function(edges) {
      tree[["edge"]] <- edges
      tree
    }), class = "multiPhylo")
  } else {
    newEdge <- Swap(parent, child, edgeToBreak = edgeToBreak)
    tree[["edge"]] <- cbind(newEdge[[1]], newEdge[[2]])
    
    # Return:
    tree
  }
}

# Which edges can be broken by NNI?
# The edges from the root to its two children correspond to a single edge of the
# unrooted tree, which is internal only if neither child is a leaf.
.NNIEdges <- function(parent, child, rootNode) {
  breakable <- .RootedNNIEdges(parent, child, rootNode)
  rootEdges <- which(parent == rootNode)
  if (all(child[rootEdges] > rootNode)) {
    breakable[[rootEdges[[1]]]] <- TRUE
  }
  breakable
}

.RootedNNIEdges <- function(parent, child, rootNode) {
  parent != rootNode & child > rootNode
}

# Edges whose `child` entries are exchanged when performing NNI on `edgeToBreak`:
# exchange the first with either of the others.
.NNIEnds <- function(parent, child, edgeToBreak) {
  sister <- which(parent == parent[[edgeToBreak]])
  sister <- sister[sister != edgeToBreak]
  if (!any(child == parent[[edgeToBreak]])) {
    # The root lies within the broken edge, whose other end is thus the sister
    # node.  Exchanging the sister node itself would only move the root.
    sister <- which(parent == child[[sister]])[[1]]
  }
  c(sister, which(parent == child[[edgeToBreak]]))
}


#' @param whichSwitch Integer from zero to one, specifying which way to re-build
#' the broken internal edge.
#' 
#' @return `cNNI()` returns a tree of class `phylo`, rooted on the same leaf,
#' on which the specified rearrangement has been conducted.
#' @rdname NNI
#' @importFrom TreeTools NTip
#' @export
cNNI <- function (tree, edgeToBreak = NULL, whichSwitch = NULL) {
  edge <- tree[["edge"]]
  if (is.null(edgeToBreak)) {
    edgeToBreak <- sample.int(dim(edge)[[1]] - NTip(tree) - 1L, 1L)
  }
  if (is.null(whichSwitch)) {
    whichSwitch <- sample.int(2L, 1L)
  }
  tree[["edge"]] <- nni(edge, edgeToBreak, whichSwitch)
  
  # Return:
  tree
}
  
#' @describeIn NNI faster version that takes and returns parent and child parameters
#' @inheritParams TBRSwap
#' @param nTips (optional) Number of tips.
#' @return `NNISwap()` returns a list containing two elements, corresponding in
#' turn to the  rearranged parent and child parameters.
#' @importFrom TreeTools SampleOne
#' @export
NNISwap <- function (parent, child, nTips = (length(parent) / 2L) + 1L,
                     edgeToBreak = NULL) {
  StopUnlessBifurcating(parent)
  if (is.null(edgeToBreak) && nTips < 4) {
    # As with TBRSwap() and SPRSwap(), there is no other tree to return
    return(list(parent, child))
  }
  rootNode <- nTips + 1L
  breakable <- .NNIEdges(parent, child, rootNode)
  if (is.null(edgeToBreak)) {
    edgeToBreak <- SampleOne(which(breakable))
  } else {
    .CheckNNIEdge(edgeToBreak, length(parent), "NNI")
    if (parent[[edgeToBreak]] == rootNode) {
      # Either edge at the root represents the same edge of the unrooted tree
      breakable[parent == rootNode] <- any(breakable[parent == rootNode])
    }
    if (!breakable[[edgeToBreak]]) {
      stop("edgeToBreak must be an internal edge")
    }
  }
  .DoNNI(parent, child, edgeToBreak, moveRoot = TRUE)
}

.CheckNNIEdge <- function(edgeToBreak, nEdge, enumerator) {
  .CheckEdgeToBreak(edgeToBreak, enumerator)
  if (edgeToBreak < 1 || edgeToBreak > nEdge) {
    stop("`edgeToBreak` must be between 1 and ", nEdge, ", the number of edges",
         call. = FALSE)
  }
}

.DoNNI <- function(parent, child, edgeToBreak, moveRoot = FALSE) {
  ends <- .NNIEnds(parent, child, edgeToBreak)
  if (moveRoot) {
    # The parent node of the broken edge has two neighbours besides its child:
    # its other child, and its own parent.  Where the root lies on the edge to
    # its parent, exchanging what lies beyond the root produces the same unrooted
    # trees as exchanging the other child, but with a different root.
    # Choose between these at random, so that a search can move the root.
    above <- which(child == parent[[edgeToBreak]])
    if (length(above)) {
      aunt <- which(parent == parent[[above]])
      if (!any(child == parent[[above]]) && sample.int(2L, 1L) == 2L) {
        ends[[1]] <- aunt[aunt != above]
      }
    }
  }
  swap <- ends[c(1L, 1L + sample.int(2L, 1L, useHash = FALSE))]
  child[swap] <- child[rev(swap)]
  RenumberEdges(parent, child)
}

#' Double NNI
#' 
#' Returns the edge parameter of the two trees consistent with the speficied \acronym{NNI} rearrangement
#'
#' @inheritParams NNISwap
#'
#' @return the \code{tree[["edge"]]} parameter of the two trees consistent with the specified rearrangement
#'
#' @keywords internal
#' @importFrom TreeTools RenumberTree
#' @author Martin R. Smith
#' 
DoubleNNI <- function (parent, child, edgeToBreak) {
  ends <- .NNIEnds(parent, child, edgeToBreak)
  # Return:
  lapply(ends[3:2], function(end2) {
    swap <- c(ends[[1]], end2)
    child[swap] <- child[rev(swap)]
    RenumberTree(parent, child)
  })
}

#' Rooted NNI 
#' @describeIn NNI Perform \acronym{NNI} rearrangement, retaining position of root
#' @export
RootedNNI <- function (tree, edgeToBreak = NULL) {
  .TreeNNI(tree, edgeToBreak, RootedNNISwap, .RootedNNIEdges)
}

#' @describeIn NNI faster version that takes and returns parent and child parameters
#' @return a list containing two elements, corresponding in turn to the rearranged parent and child parameters
#' @export
RootedNNISwap <- function (parent, child, nTips = (length(parent) / 2L) + 1L,
                           edgeToBreak = NULL) {
  StopUnlessBifurcating(parent)
  breakable <- .RootedNNIEdges(parent, child, nTips + 1L)
  if (is.null(edgeToBreak)) {
    if (!any(breakable)) {
      stop("No NNI rearrangement possible with this root position")
    }
    edgeToBreak <- SampleOne(which(breakable))
  } else {
    .CheckNNIEdge(edgeToBreak, length(parent), "RootedNNI")
    if (!breakable[[edgeToBreak]]) {
      stop("edgeToBreak cannot include a tip or the root node")
    }
  }
  .DoNNI(parent, child, edgeToBreak)
}
