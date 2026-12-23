// Legacy R-level NNI/SPR/TBR rearrangement, superseded for search by the driven
// engine (ts_*.cpp) but NOT dead: `nni`, `spr` and `spr_moves` are still
// registered and still called.
//
// The commented-out [[Rcpp::export]] tags below are misleading. RcppExports.cpp
// and TreeSearch-init.c were never regenerated after they were commented out, so
// the generated wrappers persist, R/RcppExports.R:60-68 still binds them, and
// three test files exercise them: test-NNI.R, test-zzz-tree-rearrange.R, and
// test-rearrange.cpp.R (via all_spr). Deleting this file, or regenerating
// attributes from the tags as they stand, breaks those tests and leaves dangling
// registrations. Of the functions here only `tbr_moves` is genuinely unexported.

#include <Rcpp.h>
// [ [Rcpp::depends(TreeTools)]]
#include <TreeTools/renumber_tree.h> /* for preorder_edges_and_nodes */
#include <TreeTools/root_tree.h> /* for root_binary */
#include <memory> /* for unique_ptr */
#include <vector>
#include <climits> /* for INT_MAX */
using namespace std;
using namespace Rcpp;

// Use `int` for edge, vertex and move indices.  Do not use the `int16` alias
// (int_fast16_t) that TreeTools/types.h provides: it has 64 bits on Linux, but
// only 16 on Windows and macOS, where a tree with around 100 leaves has too many
// SPR moves to count.
const int UNDEFINED = -1;

// Stop unless every internal node has two children, tips are numbered 1..n_tip
// and the root is n_tip + 1.  The functions below size their arrays, and index
// into them, on this basis; ape permits trees that do not conform (e.g. with
// polytomies, or an unrooted tree's trifurcation).
static void check_binary(const IntegerMatrix& edge) {
  const int
    n_edge = edge.nrow(),
    n_tip = (n_edge / 2) + 1,
    n_vert = n_edge + 1,
    root_node = n_tip + 1
  ;
  if (edge.ncol() != 2) {
    Rcpp::stop("`edge` must have two columns");
  }
  if (n_edge < 2 || n_edge % 2) {
    Rcpp::stop("Tree must be rooted and bifurcating. Try MakeTreeBinary(tree).");
  }
  std::vector<int> n_children(n_vert + 1);
  for (int i = 0; i != n_edge; ++i) {
    const int parent = edge(i, 0);
    if (parent < root_node || parent > n_vert || ++n_children[parent] > 2) {
      Rcpp::stop("Tree must be rooted and bifurcating. Try MakeTreeBinary(tree).");
    }
  }
  std::vector<bool> has_parent(n_vert + 1);
  for (int i = 0; i != n_edge; ++i) {
    const int child = edge(i, 1);
    if (child < 1 || child > n_vert || child == root_node ||
        has_parent[child]) {
      Rcpp::stop("Tree nodes are not numbered as expected. Try Preorder(tree).");
    }
    has_parent[child] = true;
  }
}

// Stop unless edges are listed in preorder.  Assumes check_binary(edge).
static void check_preorder(const IntegerMatrix& edge) {
  const int
    n_edge = edge.nrow(),
    n_tip = (n_edge / 2) + 1
  ;
  std::vector<int> awaiting_child; // One entry per child yet to be encountered
  awaiting_child.reserve(n_edge);
  awaiting_child.assign(2, n_tip + 1);
  for (int i = 0; i != n_edge; ++i) {
    if (awaiting_child.empty() || edge(i, 0) != awaiting_child.back()) {
      Rcpp::stop("Edges must be listed in preorder. Try Preorder(tree).");
    }
    awaiting_child.pop_back();
    if (edge(i, 1) > n_tip) {
      awaiting_child.insert(awaiting_child.end(), 2, edge(i, 1));
    }
  }
}

// Read an index that must be a single non-negative integer
static int read_index(const IntegerVector& x, const char* name) {
  // NA_INTEGER is negative
  if (x.length() != 1 || x[0] < 0) {
    Rcpp::stop("`%s` must be a single non-negative integer", name);
  }
  return x[0];
}

// Assumptions: 
//  * Tree is bifurcating and rooted on a tip; root node is labelled with n_tip + 1
//  [[Rcpp::export]]
IntegerMatrix nni(const IntegerMatrix edge,
                  const IntegerVector randomEdge,
                  const IntegerVector whichSwitch) {
  check_binary(edge);
  const int n_edge = edge.nrow(),
    chosen_edge = read_index(randomEdge, "edgeToBreak"),
    chosen_switch = read_index(whichSwitch, "whichSwitch") % 2,
    n_tip = (n_edge / 2) + 1;
    
  int n_samplable = 0;
  std::unique_ptr<int[]> samplable = std::make_unique<int[]>(n_edge);
  for (int i = n_edge; --i; ) {
    if (edge(i, 1) > n_tip && edge(i, 0) != n_tip + 1) {
      samplable[n_samplable++] = i;
    }
  }
  if (!n_samplable) {
    Rcpp::stop("Not enough edges to allow NNI rearrangement");
  }
   
  const int
    edge_to_break = samplable[chosen_edge % n_samplable],
    end1 = edge(edge_to_break, 0),
    end2 = edge(edge_to_break, 1);
  int
    ind1 = UNDEFINED,
    ind2 = UNDEFINED;
  
  for (int i = n_edge; i--; ) {
    if (i != edge_to_break && edge(i, 0) == end1) {
      ind1 = i;
      break;
    }
  }
  
  for (int i = n_edge; i--; ) {
    if (edge(i, 0) == end2) {
      if (ind2 != UNDEFINED || chosen_switch) {
        ind2 = i;
        break;
      } else {
        ind2 = i;
      }
    }
  }
  
  IntegerMatrix ret = clone(edge);
  ret(ind1, 1) = edge(ind2, 1);
  ret(ind2, 1) = edge(ind1, 1);
  
  return TreeTools::preorder_edges_and_nodes(ret(_, 0), ret(_, 1));
}

inline int edge_above(const int vert, unique_ptr<int[]> &parent_edge) {
  return parent_edge[vert - 1];
}

// Re-root the fragment descended from `fragment_root` on edge `new_root`, leaving
// the rest of the tree as it is.  `base_right` and `base_left` are the edges
// leading from `fragment_root`, neither of which may be `new_root`.
//
// The matrix returned is not in preorder.
static IntegerMatrix reroot_at(const IntegerMatrix &edge,
                               const int new_root,
                               const int fragment_root,
                               const int base_right,
                               const int base_left,
                               unique_ptr<int[]> &parent_edge) {
  int invert_next = new_root;
  IntegerMatrix rerooted = clone(edge);

  rerooted(invert_next, 0) = fragment_root; // Borrow fragment-root node id
  rerooted(invert_next, 1) = edge(invert_next, 0);

  do {
    invert_next = edge_above(edge(invert_next, 0), parent_edge);
    rerooted(invert_next, 0) = edge(invert_next, 1);
    rerooted(invert_next, 1) = edge(invert_next, 0);
  } while (edge(invert_next, 0) != fragment_root);

  const int repurposed_edge = invert_next == base_right ?
    base_left :
    base_right;
  rerooted(invert_next, 1) = edge(repurposed_edge, 1);
  rerooted(repurposed_edge, 1) = edge(new_root, 1);
  return rerooted;
}

// List SPR moves, one per row, with edges counted from zero.  Columns:
//   0: The edge to bisect.
//   1: The edge on which to graft the part that is pruned.
//   2: The edge above the vertex that moves.
//   3: An edge below that vertex, other than that in column 0.
//
// If column 2 differs from column 0, the part below the bisected edge is pruned.
// If they match, the other part is pruned, and the graft edge is below the
// bisected edge.  Edge 0 is the exception: it is pruned with column 2 = -1.
//
// edge must be in preorder
//  [[Rcpp::export]]
IntegerMatrix spr_moves(const IntegerMatrix edge) {
  const int
    n_edge = edge.nrow(),
    n_node = n_edge / 2,
    n_tip = n_node + 1,
    root_node = n_tip + 1,
    second_root_child = root_node + 1
  ;
  if (n_edge < 5) return IntegerMatrix(0, 0);
  check_binary(edge);
  if (edge(0, 0) != root_node) Rcpp::stop("edge[1,] must connect root to leaf. Try Preorder(root(tree)).");
  if (edge(1, 0) != root_node) Rcpp::stop("edge[2,] must connect root to leaf. Try Preorder(root(tree)).");
  check_preorder(edge);
  if (edge(1, 1) != second_root_child) {
    Rcpp::stop("Tree nodes must be numbered in preorder. Try Preorder(tree).");
  }
  
  const double max_moves = double(n_edge - 1) * (n_edge - 3);
  if (max_moves > INT_MAX) {
    Rcpp::stop("Tree has too many leaves to list SPR moves");
  }
  
  std::unique_ptr<int[]> 
    prune = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    graft = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    above = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    bside = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3))
  ;
  std::vector<int> edges_above(n_edge), edges_beside(n_edge);
  int n_moves = 0, root_daughter_2 = 0;
  
  // Root edge first
  for (int i = 3; i != n_edge; i++) {
    if (edge(i, 0) == second_root_child) {
      //Rcout << "Root daughter edges are 3 and " << (1+i) << "\n";
      root_daughter_2 = i;
    } else {
      //Rcout << "\n _ Logging graft option, 1 -> "  << (i + 1) << "\n";
      prune[n_moves] = 0;
      graft[n_moves] = i;
      ++n_moves;
    }
  }
  
  for (int i = 0; i != n_moves; i++) {
    above[i] = -1;
    bside[i] = root_daughter_2;
  }
  
  for (int prune_candidate = 2; prune_candidate != n_edge; prune_candidate++) {
    const int
      prune_parent = edge(prune_candidate, 0),
      first_prune_move = n_moves;
    ;
    int edge_above = 0, edge_beside = 0, i = 0;
    bool adrift = false;
    
    if (edge(1, 1) == prune_parent) edge_above = 1;
    for (i = 2; i != n_edge; i++) {
      if (edge(i, 1) == prune_parent) {
        //Rcout << "\n - Edge above broken is " << (1 + i);
        edge_above = i;
        continue;
      }
      if (i == prune_candidate) {
        if (edge(i, 1) <= n_tip) {
          ++i;
          break;
        }
        //Rcout << "\n - We're adrift! " << (1 + i);
        adrift = true;
        continue;
      }
      if (adrift) {
        if (edge(i, 0) == prune_parent) {
          //Rcout << "\n ...   Back to shore! " << (1 + i);
          break; // Now we know that all remaining edges will be potential merge sites
        }
        //Rcout << "\n ...   Still adrift! " << (1 + i);
      } else {
        if (edge(i, 0) == prune_parent) {
          //Rcout << "\n - Edge beside broken = " << (1 + i);
          edge_beside = i;
        } else {
          prune[n_moves] = prune_candidate;
          graft[n_moves] = i;
          ++n_moves;
        }
      }
    }
    if (!edge_beside) {
      //Rcout << "\n - Oo Err. Edge beside broken = " << (1 + i);
      edge_beside = i++;
    }
    if (i != n_edge + 1) while (i != n_edge) {
      prune[n_moves] = prune_candidate;
      graft[n_moves] = i;
      ++n_moves;
      ++i;
    }
    for (int j = first_prune_move; j != n_moves; j++) {
      above[j] = edge_above;
      bside[j] = edge_beside;
    }
    edges_beside[prune_candidate] = edge_beside;
    edges_above[prune_candidate] = edge_above;
  }
  
  // Moves that complete the neighbourhood are listed last, so that they do not
  // alter the index of those above.  Bisecting an edge allows at most
  // n_edge - 4 moves in total, so there is space for them.
  std::vector<int> n_below(n_edge + 2); // Edges descended from each vertex
  for (int i = n_edge; i--; ) {
    n_below[edge(i, 0)] += 1 + n_below[edge(i, 1)];
  }
  for (int prune_candidate = 2; prune_candidate != n_edge; prune_candidate++) {
    // Graft beside leaf 1
    if (edges_above[prune_candidate] != 1) {
      prune[n_moves] = prune_candidate;
      graft[n_moves] = 1;
      above[n_moves] = edges_above[prune_candidate];
      bside[n_moves] = edges_beside[prune_candidate];
      ++n_moves;
    }
    
    const int below = n_below[edge(prune_candidate, 1)];
    
    // If the pruned part follows its sibling, the loop above takes every later
    // edge to be within it
    if (below && edges_beside[prune_candidate] < prune_candidate) {
      for (int i = prune_candidate + below + 1; i < n_edge; i++) {
        prune[n_moves] = prune_candidate;
        graft[n_moves] = i;
        above[n_moves] = edges_above[prune_candidate];
        bside[n_moves] = edges_beside[prune_candidate];
        ++n_moves;
      }
    }
    
    // Prune the part that contains leaf 1
    if (below > 2) {
      const int
        base_right = prune_candidate + 1,
        base_left = base_right + 1 + n_below[edge(base_right, 1)]
      ;
      for (int i = base_right + 1; i <= prune_candidate + below; i++) {
        if (i != base_left) {
          prune[n_moves] = prune_candidate;
          graft[n_moves] = i;
          above[n_moves] = prune_candidate;
          bside[n_moves] = base_left;
          ++n_moves;
        }
      }
    }
  }
  
  IntegerMatrix ret(n_moves, 4);
  for (int i = n_moves; i--; ) {
    ret(i, 0) = prune[i];
    ret(i, 1) = graft[i];
    ret(i, 2) = above[i];
    ret(i, 3) = bside[i];
  }
  return (ret);
}


// Assumptions: 
//  * Tree is bifurcating, in preorder; first two edges have root as parent.
//  [[Rcpp::export]]
IntegerMatrix spr (const IntegerMatrix edge,
                   const IntegerVector move) {
  if (edge.nrow() < 5) Rcpp::stop("No SPR rearrangements possible on a tree with < 5 edges");
  const int chosen_move = read_index(move, "whichMove");
  const IntegerMatrix move_list = spr_moves(edge); // Validates `edge`
  const int
    move_id = chosen_move % move_list.nrow(),
    prune_edge = move_list(move_id, 0),
    graft_edge = move_list(move_id, 1),
    broken_edge_parent = edge(prune_edge, 0)
  ;
  
  IntegerMatrix ret = clone(edge);
  
  if (prune_edge && move_list(move_id, 2) == prune_edge) {
    // Pruning the part that contains leaf 1 is equivalent to re-rooting the rest
    const int n_edge = edge.nrow();
    std::unique_ptr<int[]> parent_edge = std::make_unique<int[]>(n_edge + 1);
    for (int i = n_edge; i--; ) {
      parent_edge[edge(i, 1) - 1] = i;
    }
    ret = reroot_at(edge, graft_edge, edge(prune_edge, 1), prune_edge + 1,
                    move_list(move_id, 3), parent_edge);
  } else if (prune_edge) { // We are breaking a non-root edge
    const int
      edge_above = move_list(move_id, 2),
      edge_beside = move_list(move_id, 3)
    ;
    
    ret(edge_beside, 0) = edge(edge_above, 0);
    ret(edge_above, 0) = edge(graft_edge, 0);
    ret(graft_edge, 0) = broken_edge_parent;
  } else { // We are breaking the root edge
    ret(2, 0) = broken_edge_parent;
    ret(move_list(move_id, 3), 0) = broken_edge_parent;
    
    //child [brokenEdgeSister] <- child[mergeEdge]
    ret(1, 1) = edge(graft_edge, 1);
    //parent[brokenEdge | brokenEdgeSister] <- spareNode
    const int spare_node = edge(1, 1);
    ret(0, 0) = spare_node;
    ret(1, 0) = spare_node;
    // child[mergeEdge] <- spareNode
    ret(graft_edge, 1) = spare_node;
  }
  ret = TreeTools::preorder_edges_and_nodes(ret(_, 0), ret(_, 1));
  return TreeTools::root_binary(ret, 1);
}

// Assumptions: 
//  * Tree is bifurcating, in preorder; first two edges have root as parent.
//  #TODO once working: [[Rcpp::export]] // Also add to TreeSearch-init.c
IntegerMatrix tbr_moves(const IntegerMatrix edge) {
  const int
    n_edge = edge.nrow(),
    n_node = n_edge / 2,
    n_tip = n_node + 1,
    root_node = n_tip + 1,
    second_root_child = root_node + 1
  ;
  if (n_edge < 5) Rcpp::stop("No TBR rearrangements possible on a tree with < 5 edges");
  check_binary(edge);
  if (edge(0, 0) != root_node) Rcpp::stop("edge[1,] must connect root to leaf. Try Preorder(root(tree)).");
  if (edge(1, 0) != root_node) Rcpp::stop("edge[2,] must connect root to leaf. Try Preorder(root(tree)).");
  check_preorder(edge);
  
  std::unique_ptr<int[]>
    n_edges_above = std::make_unique<int[]>(n_edge),
    probibited_parent = std::make_unique<int[]>(n_edge),
    probibited_sibling = std::make_unique<int[]>(n_edge),
    prune = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    graft = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    above = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3)),
    bside = std::make_unique<int[]>((n_edge - 1) * (n_edge - 3))
  ;
  int n_moves = 0, root_daughter_2 = 0;
  
  // Root edge first
  for (int i = 3; i != n_edge; i++) {
    if (edge(i, 0) == second_root_child) {
      //Rcout << "Root daughter edges are 3 and " << (1+i) << "\n";
      root_daughter_2 = i;
    } else {
      //Rcout << "\n _ Logging graft option, 1 -> "  << (i + 1) << "\n";
      prune[n_moves] = 0;
      graft[n_moves] = i;
      ++n_moves;
    }
  }
  
  for (int i = 0; i != n_moves; i++) {
    above[i] = -1;
    bside[i] = root_daughter_2;
  }
  
  for (int bisect = 1; bisect != n_edge; bisect++) {
    
  }
  
  IntegerMatrix ret(n_moves, 4);
  for (int i = n_moves; i--; ) {
    ret(i, 0) = prune[i];
    ret(i, 1) = graft[i];
    ret(i, 2) = above[i];
    ret(i, 3) = bside[i];
  }
  return (ret);
}

//  [[Rcpp::export]]
IntegerMatrix tbr (const IntegerMatrix edge,
                   const IntegerVector move) {
  const IntegerMatrix move_list = tbr_moves(edge);
  // Actually do TBR move
  return IntegerMatrix(0, 0);
}

inline void set_child(unique_ptr<int[]> &side, const int parent, 
               const int value, const int n_tip) {
  side[parent - 1 - n_tip] = value;
}

inline int get_child(unique_ptr<int[]> &side, const int parent, const int n_tip) {
  return side[parent - 1 - n_tip];
}

inline int count_children(unique_ptr<int[]> &n_children, const int vert) {
  return n_children[vert - 1];
}

inline void add_children(unique_ptr<int[]> &n_children,
                         const int parent, const int child) {
  n_children[parent - 1] += n_children[child - 1];
}

inline IntegerMatrix fuse(const IntegerMatrix& tree_bits,
                          const int* graft_edge, const int* break_edge, 
                          const int* spare_edge, const int* spare_node) {
  IntegerMatrix new_tree = clone(tree_bits);
  new_tree(*spare_edge, 1) = tree_bits(*graft_edge, 1);
  new_tree(*graft_edge, 1) = *spare_node;
  new_tree(*break_edge, 0) = *spare_node;
  return TreeTools::preorder_edges_and_nodes(new_tree(_, 0), new_tree(_, 1));
}

// List every re-rooting of the fragment below `break_edge` (counting from zero),
// except the present one.  `two_bits` is the edge matrix after bisection;
// the fragment must have at least two leaves.
//
// The matrices returned are not in preorder.
static std::vector<IntegerMatrix> reroot_fragment(
    const IntegerMatrix &two_bits,
    const int break_edge,
    const int fragment_root,
    const int fragment_max_edge,
    unique_ptr<int[]> &left_edge,
    unique_ptr<int[]> &parent_edge,
    const int n_tip) {
  const int
    fragment_base_right = break_edge + 1,
    fragment_base_left = get_child(left_edge, fragment_root, n_tip)
  ;
  std::vector<IntegerMatrix> ret;

  for (int new_root = break_edge + 2; new_root <= fragment_max_edge;
       new_root++) {
    if (new_root == fragment_base_left) {
      continue;
    }

    ret.push_back(reroot_at(two_bits, new_root, fragment_root,
                            fragment_base_right, fragment_base_left,
                            parent_edge));
  }
  return ret;
}

// Append every move that bisects the root edge -- i.e. tip 1's pendant edge,
// which the tip-1-rooted representation splits into edges 1 and 2.
//
// Bisecting it leaves tip 1 alone on one side.  A single vertex admits no
// re-rooting, so the only freedom is where to re-root the fragment, and each
// choice gives the tree in which tip 1 attaches there.  SPR and TBR therefore
// coincide on this one edge, and all_spr() and all_tbr() share this code so
// that they cannot silently diverge again (agent-issues/TreeSearch#147).
inline void push_root_edge_moves(std::vector<IntegerMatrix> &ret,
                                 const IntegerMatrix &two_bits,
                                 const int fragment_root,
                                 const int fragment_max_edge,
                                 unique_ptr<int[]> &left_edge,
                                 unique_ptr<int[]> &parent_edge,
                                 const int n_tip) {
  for (const IntegerMatrix &rerooted :
         reroot_fragment(two_bits, 1, fragment_root, fragment_max_edge,
                         left_edge, parent_edge, n_tip)) {
    ret.push_back(TreeTools::preorder_edges_and_nodes(rerooted(_, 0),
                                                      rerooted(_, 1)));
  }
}


// Assumptions:
//  * Tree is bifurcating, in preorder; first two edges have root as parent.
//  [[Rcpp::export]]
List all_spr (const IntegerMatrix edge,
              const IntegerVector break_order) {
  const int
    n_edge = edge.nrow(),
    n_internal = n_edge / 2,
    n_tip = n_internal + 1,
    n_vert = n_internal + n_tip,
    root_node = n_tip + 1
  ;
  // ASAN reports stack-use-after-scope (false positive?) if we fail here.
  // So we test for these exceptions in R.
  // # nocov start
  if (n_edge < 5) {
    Rcpp::stop("No SPR rearrangements possible on a tree with < 5 edges");
  }
  check_binary(edge);
  if (edge(0, 0) != root_node) {
    Rcpp::stop("edge[1,] must connect root to leaf. Try Preorder(root(tree)).");
  }
  if (edge(1, 0) != root_node) {
    Rcpp::stop("edge[2,] must connect root to leaf. Try Preorder(root(tree)).");
  }
  // # nocov end
  check_preorder(edge);
  
  IntegerVector break_seq;
  if (break_order.length()) {
    break_seq = clone(break_order);
  } else {
    IntegerVector tmp (n_edge - 1);
    break_seq = tmp;
    for (int i = n_edge - 1; i--; ) {
      break_seq[i] = i + 2;
    }
  }
  
  unique_ptr<int[]> n_children = make_unique<int[]>(n_vert);
  // if both internal, left_node < right_node
  unique_ptr<int[]> left_node = make_unique<int[]>(n_internal);
  unique_ptr<int[]> right_node = make_unique<int[]>(n_internal);
  // left_edge is plotted on top with ape::plot.phylo
  unique_ptr<int[]> left_edge = make_unique<int[]>(n_internal);
  unique_ptr<int[]> right_edge = make_unique<int[]>(n_internal);
  unique_ptr<int[]> parent_edge = make_unique<int[]>(n_vert);
  for (int i = n_tip; i--; ) {
    n_children[i] = 1;
  }
  
  for (int i = n_edge; i--; ) {
    const int parent = edge(i, 0);
    const int child = edge(i, 1);
    add_children(n_children, parent, child);
    parent_edge[child - 1] = i;
    if (get_child(left_node, parent, n_tip)) {
      set_child(right_node, parent, child, n_tip);
      set_child(right_edge, parent, i, n_tip);
    } else {
      set_child(left_node, parent, child, n_tip);
      set_child(left_edge, parent, i, n_tip);
    }
  }
  
  
  // Rcpp's List::push_back() copies the whole list, so collect trees in a vector
  std::vector<IntegerMatrix> ret;
  
  // Let's go.
  for (int i = break_seq.length(); i--; ) {
    IntegerMatrix two_bits = clone(edge);
    if (break_seq[i] > n_edge) {
      Rf_warning("Ignoring SPR break locations that exceed number of edges in tree.\n");
      continue;
    }
    if (break_seq[i] < 2) {
      Rf_warning("Ignoring break locations < 2");
      continue;
    }
    const int
      break_edge = break_seq[i] - 1,
      break_parent = edge(break_edge, 0),
      break_child = edge(break_edge, 1),
      spare_node = break_parent,
        
      fragment_root = break_child,
      fragment_leaves = count_children(n_children, break_child),
      fragment_edges = fragment_leaves + fragment_leaves - 1,
      fragment_min_edge = break_edge,
      fragment_max_edge = break_edge + fragment_edges - 1
    ;
    const bool broken_on_left = get_child(left_edge, break_parent, n_tip) == break_edge;
    const int
      spare_edge = broken_on_left ?
        get_child(right_edge, break_parent, n_tip) :
        get_child(left_edge, break_parent, n_tip)
      ;
    
    two_bits(edge_above(break_parent, parent_edge), 1) = broken_on_left ?
      get_child(right_node, break_parent, n_tip) :
      get_child(left_node, break_parent, n_tip);
    if (break_edge == 1) {
      push_root_edge_moves(ret, two_bits, fragment_root, fragment_max_edge,
                           left_edge, parent_edge, n_tip);
    } else {
      for (int graft_edge = n_edge - 1; graft_edge; graft_edge--) {
        if (graft_edge == fragment_max_edge) {
          graft_edge = fragment_min_edge;
          continue;
        } else if (broken_on_left && graft_edge == get_child(right_edge, break_parent, n_tip)) {
          graft_edge = edge_above(break_parent, parent_edge);
          continue;
        } else if (graft_edge == spare_edge) {
          continue;
        } else if (graft_edge == edge_above(break_parent, parent_edge)) {
          continue;
        }
        ret.push_back(fuse(two_bits, &graft_edge, &break_edge, &spare_edge,
                           &spare_node));
        if (graft_edge < 0) break; // TODO REMOVE
      }
      
      // The moves above prune the fragment that lacks tip 1.  Now prune the
      // other fragment: grafting it elsewhere on this one is equivalent to
      // re-rooting this one, then replacing it where it was.
      if (fragment_leaves > 2) {
        const int original_site = edge_above(break_parent, parent_edge);
        for (const IntegerMatrix &rerooted :
               reroot_fragment(two_bits, break_edge, fragment_root,
                               fragment_max_edge, left_edge, parent_edge,
                               n_tip)) {
          ret.push_back(fuse(rerooted, &original_site, &break_edge, &spare_edge,
                             &spare_node));
        }
      }
    }
  }
  return wrap(ret);
}

// Assumptions: 
//  * Tree is bifurcating, in preorder; first two edges have root as parent.
//  [[Rcpp::export]]
List all_tbr (const IntegerMatrix edge,
              const IntegerVector break_order) {
  const int
    n_edge = edge.nrow(),
    n_internal = n_edge / 2,
    n_tip = n_internal + 1,
    n_vert = n_internal + n_tip,
    root_node = n_tip + 1
  ;
  if (n_edge < 5) Rcpp::stop("No TBR rearrangements possible on a tree with < 5 edges");
  check_binary(edge);
  if (edge(0, 0) != root_node) Rcpp::stop("edge[1,] must connect root to leaf. Try Preorder(root(tree)).");
  if (edge(1, 0) != root_node) Rcpp::stop("edge[2,] must connect root to leaf. Try Preorder(root(tree)).");
  check_preorder(edge);
  
  IntegerVector break_seq;
  if (break_order.length()) {
    break_seq = clone(break_order);
  } else {
    // Edges 1 and 2 are the two halves of tip 1's pendant edge in the
    // tip-1-rooted representation, so breaking edges 2..n_edge visits each of
    // the 2n-3 edges of the unrooted tree exactly once.  Starting at 3 would
    // skip that pendant edge -- and with it every move that relocates tip 1.
    IntegerVector tmp (n_edge - 1);
    break_seq = tmp;
    for (int i = n_edge - 1; i--; ) {
      break_seq[i] = i + 2;
    }
  }

  unique_ptr<int[]> n_children = make_unique<int[]>(n_vert);
  unique_ptr<int[]> left_node = make_unique<int[]>(n_internal);
  unique_ptr<int[]> right_node = make_unique<int[]>(n_internal);
  unique_ptr<int[]> left_edge = make_unique<int[]>(n_internal);
  unique_ptr<int[]> right_edge = make_unique<int[]>(n_internal);
  unique_ptr<int[]> parent_edge = make_unique<int[]>(n_vert);
  for (int i = n_tip; i--; ) {
    n_children[i] = 1;
  }
  
  for (int i = n_edge; i--; ) {
    const int parent = edge(i, 0);
    const int child = edge(i, 1);
    add_children(n_children, parent, child);
    parent_edge[child - 1] = i;
    if (get_child(left_node, parent, n_tip)) {
      set_child(right_node, parent, child, n_tip);
      set_child(right_edge, parent, i, n_tip);
    } else {
      set_child(left_node, parent, child, n_tip);
      set_child(left_edge, parent, i, n_tip);
    }
  }
  
  
  std::vector<IntegerMatrix> ret; // Not a List: see all_spr()
  
  // Let's go.
  for (int i = break_seq.length(); i--; ) {
    IntegerMatrix two_bits = clone(edge);
    if (break_seq[i] > n_edge) {
      Rf_warning("Ignoring TBR break locations that exceed number of edges in tree.\n");
      continue;
    }
    if (break_seq[i] < 2) {
      Rf_warning("Ignoring break locations < 2");
      continue;
    }
    const int
      break_edge = break_seq[i] - 1,
      break_parent = edge(break_edge, 0),
      break_child = edge(break_edge, 1),
      spare_node = break_parent,
      
      fragment_root = break_child,
      fragment_leaves = count_children(n_children, break_child),
      fragment_edges = fragment_leaves + fragment_leaves - 1,
      fragment_min_edge = break_edge,
      fragment_max_edge = break_edge + fragment_edges - 1
    ;
    const bool broken_on_left = get_child(left_edge, break_parent, n_tip) == break_edge;
    const int
      spare_edge = broken_on_left ?
        get_child(right_edge, break_parent, n_tip) :
        get_child(left_edge, break_parent, n_tip)
    ;
    
    two_bits(edge_above(break_parent, parent_edge), 1) = broken_on_left ?
      get_child(right_node, break_parent, n_tip) :
      get_child(left_node, break_parent, n_tip);
    if (break_edge == 1) {
      // TBR on the root edge is SPR on the root edge: the severed tip 1 has no
      // re-rooting freedom.  Handled before the fragment_leaves test, which
      // would otherwise route this break into the general TBR branch, where
      // the fragment spans every edge but the first and the graft loop
      // consequently finds nowhere to reattach.
      push_root_edge_moves(ret, two_bits, fragment_root, fragment_max_edge,
                           left_edge, parent_edge, n_tip);
    } else if (fragment_leaves < 3) {
      for (int graft_edge = n_edge - 1; graft_edge; graft_edge--) {
        if (graft_edge == fragment_max_edge) {
          graft_edge = fragment_min_edge;
          continue;
        } else if (broken_on_left && graft_edge == get_child(right_edge, break_parent, n_tip)) {
          graft_edge = edge_above(break_parent, parent_edge);
          continue;
        } else if (graft_edge == spare_edge) {
          continue;
        } else if (graft_edge == edge_above(break_parent, parent_edge)) {
          continue;
        }
        ret.push_back(fuse(two_bits, &graft_edge, &break_edge, &spare_edge,
                           &spare_node));
      }
    } else {
      const std::vector<IntegerMatrix> rooty_bits =
        reroot_fragment(two_bits, break_edge, fragment_root, fragment_max_edge,
                        left_edge, parent_edge, n_tip);
      for (int graft_edge = n_edge - 1; graft_edge; graft_edge--) {
        if (graft_edge == fragment_max_edge) {
          graft_edge = fragment_min_edge;
          continue; 
        } else if (graft_edge == spare_edge) {
          continue;
        }
        for (const IntegerMatrix &rooty_bit : rooty_bits) {
          ret.push_back(fuse(rooty_bit, &graft_edge, &break_edge, &spare_edge,
                             &spare_node));
        }
        if (graft_edge != edge_above(break_parent, parent_edge)) {
          ret.push_back(fuse(two_bits, &graft_edge, &break_edge, &spare_edge,
                             &spare_node));
        }
      }
    }
    
    
  }
  return wrap(ret);
}
