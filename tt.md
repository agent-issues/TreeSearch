<!-- claude-projects-attribution: {"github_login":"ms609"} -->

**How to merge.** This is built on #9; **merge that first**. GitHub then points this pull request at `main`: please check that it has before merging.

Fixes four cases in which reordering or rooting a tree returned an invalid tree without an error, one in which rooting an edge matrix failed, one in which node labels were repeated, and two faults in handling leaf names. All but the first are also in `main`. One commit each, except that 2 and 3 share one.

**1. Broken trees marked as already in order.** `u <- ape::unroot(Preorder(BalancedTree(9)))` gives edges that aren't a tree: node 10 is its own parent. `Preorder(u)` and `Cladewise(u)` returned it unchanged, because it is marked as being in preorder. They now give an error, as NEWS already said, and so do `Postorder()`, `ApePostorder()` and `Pruningwise()` when a tree is already marked as being in the order requested. A valid tree is still returned as it was.

**2. Roots with a single child.** `RootTree(ape::read.tree(text = "((a:1,b:2,c:3):5);"), "a")` returned a tree with four leaves and three labels: once the root moved, the old root was left with no children. `RootTree()`, `RootOnNode()` and `root_on_node()` now remove such a root, and the edge that leads from it, before rooting. The length of that edge is dropped, as it isn't on any path between leaves.

**3. Trees with two leaves.** `RootOnNode(ape::read.tree(text = "(a:1,b:2);"), 1)` deleted a leaf. A tree with two leaves can't be unrooted, so it is now returned unchanged.

**4. `Pruningwise()` with a single-child root.** For `(((a,b),c,d));` it listed one edge twice and left out another. A count of a node's edges could carry over from one pass through the tree to the next; it is now reset. On some such trees, the repeated edges were also written past the end of the result, so R could crash. Released 2.5.0 is affected. `Cladewise()`, `ApePostorder()` and `Pruningwise()` also accept valid trees with as many internal nodes as leaves, such as `((a,b));`, which they used to refuse.

**5. `RootTree()` on an edge matrix.** `RootTree(Preorder(ape::read.tree(text = "((a,b),(c,d),e);"))[["edge"]], c(1, 3))` stopped with "`outgroup` exceeds number of nodes"; the same call on the tree returned it unchanged. The matrix method now uses the tree method, so it gives the same root, and no longer ignores `fallback`. This adds 5 to 12 µs per call.

**6. Repeated node labels.** `Preorder()` and `Postorder()` gave a node with a single child the same label as that child: `(((a,b)x,c)y)z;` came back labelled y, y, x rather than z, y, x. Such nodes are now matched one by one. Trees without node labels don't use this code; for labelled trees that aren't yet in preorder, `Preorder()` takes 160 → 190 µs with 2000 leaves, and is unchanged to within 1 µs up to 200.

**7. Leaf names in different encodings.** `RoguePlot()` stopped with "Tree labels and tipOrder must match" if `tip` was, say, Latin-1 and the trees UTF-8, as when names such as `Zoë` come from different files. `fastmatch` treats these as different strings. `ArtificialExtinction()` could sample replacement tokens from the template itself for the same reason. Both now use base `match()`; they were the only places that used `fastmatch` for leaf names. It is still used for numbers and ASCII strings, and timings are unchanged to within noise.

**8. Apostrophes in Nexus names.** Within quotes, Nexus writes an apostrophe as two. `ReadCharacters()` and `ReadAsPhyDat()` left `'O''Brien'` as written, and split `'O''Brien sp'` at the space. That caused an error or, without any warning, put `s` and `p` among the taxon's character states. The names are now read as `O'Brien` and `O'Brien_sp`. `ReadNotes()` does the same for names in TAXLABELS. `ape` reads such names differently in tree files (`NA` from Newick, quotes kept from Nexus), which this doesn't change.

`RootOnNode()` also now gives an error if more than one node has no parent.

**Speed.** The check in 1 costs about 1.5 µs on trees of up to 200 leaves. Best times in microseconds, before then after:

| | 20 leaves | 200 leaves | 2000 leaves | 20,000 leaves |
|---|---|---|---|---|
| `Preorder()`, tree already in preorder | 1.4 → 2.8 | 1.5 → 3.2 | 1.5 → 6.4 | 1.6 → 134 |
| `Cladewise()`, tree in preorder | 2.6 → 3.7 | 2.5 → 4.1 | 2.1 → 7.6 | 2.3 → 134 |
| `RootTree()`, one leaf | 8.5 → 8.7 | 14 → 14 | 67 → 68 | 960 → 970 |
| `RootTree()`, two leaves | 17 → 18 | 26 → 28 | 122 → 143 | 1700 → 1900 |

The check is a commit of its own (ffdd2dc). To do without it, revert that commit and take `Preorder()` and `Cladewise()` out of the NEWS entry.

**Downstream.** `root_tree.h` is compiled into TreeDist and TreeSearch, which get fix 2 in their own compiled code once rebuilt. Results for other trees don't change.

**Tests**

- New file `test-root-single-child.R`, and new tests in `test-tree_numbering.R`, `test-RoguePlot.R`, `test-ArtificialExtinction.R` and `test-parsers.R`.
- `ReadCharacters()`, `ReadTntCharacters()` and `ReadNotes()` gave identical results before and after fix 8 on 73 Nexus and TNT files, none of which has a doubled apostrophe in a name.
- `Pruningwise()` matches `ape::reorder.phylo()` on 1500 random trees with polytomies.
- 11 rooting and reordering calls on each of 800 random trees gave identical results before and after, except where fix 5 changes the result for an edge matrix.
- The TreeTools suite passes, except for `print.Splits()` and "Rooting and partition counting", which already fail on `main` on this machine.
- TreeSearch (`cpp-search`, ea56b3b) and TreeDist 2.15.0, rebuilt against this branch, pass their suites, apart from two TreeDist test files. Those fail in the same places without these commits: `test-MCITree.R` because of how I ran it, and `test-tree_distance_spr.R` because TBRDist is not installed. In the latest run, `test-t381-min_steps-guard.R` in TreeSearch also failed; it is an unseeded test that fails at random on unmodified `cpp-search`.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
