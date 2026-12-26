<!-- claude-projects-attribution: {"github_login":"ms609"} -->

**The label behaviour is still for the maintainer to confirm.** It is on its own branch, separate from the other fixes, so it can be changed or dropped without affecting them.

**How to merge.** This is built on #10; **merge #9 and #10 first**. GitHub then points this pull request at `main`: please check that it has before merging.

`RootTree()`, `RootOnNode()`, `root_on_node()` and `UnrootTree()` left the original tree's node labels in place after moving nodes, without a warning. Support values could therefore end up on unrelated splits. Rooting `((((a,b)90,c)60,d)75,(e,f)99);` on a and b gave:

- before: `((a,b)75,(c,(d,(e,f)99)90)60);`
- now: `((a,b)90,(c,(d,(e,f)99)60));`

Released 2.5.0 has the same fault. The `RootTree()` help said that labels weren't retained.

**Behaviour**

- Each label stays with the split between the leaves below its node and all others.
- The label of the root stays at the root.
- The two nodes below a root mark the same split. After rerooting, only one of them bears its label. If both were labelled and only one node now marks the split, the label of the node with the same leaves below it is kept, and the other is lost (75, above).
- Labels that name clades may move to the rest of the tree if the root moves into that clade. The help page now says so.

**Alternatives:** labels could follow their node, as `ape::root()` does by default, or be dropped, as the help used to say. Following the split matches `ape::root(edgelabel = TRUE)`.

**Speed.** Best times in microseconds for trees with 20, 200 and 2000 leaves:

| | Before, with labels | Now, no labels | Now, with labels |
|---|---|---|---|
| `RootTree()`, one leaf | 10, 15, 80 | 7.1, 12, 61 | 15, 26, 149 |
| `RootTree()`, several leaves | 12, 18, 92 | 13, 20, 93 | 20, 33, 181 |
| `RootOnNode()`, resolving the root | 47, 159, 1305 | 46, 160, 1308 | 58, 182, 1435 |
| `UnrootTree()` | 11, 23, 112 | 12, 23, 111 | 16, 28, 129 |

Trees without labels take as long as before, to within about 1 µs.

**Implementation.** `split_label_order()`, in `src/match_nodes.cpp`, gives each set of leaves a 64-bit key, and matches nodes by key in linear time, using a flat hash table. The headers in `inst/include/` don't change.

**Tests**

- New file `test-root-node-labels.R` checks that every label marks the same split after rooting on each leaf, pair of leaves and node of four trees. It also covers numeric, factor, missing and too few labels, shuffled edges, and nodes with a single child.
- 11 rooting and reordering calls on each of 400 random trees without labels gave the same results as before.
- A separate check, not in the package, compared every label with its split after some 199,000 rooting and unrooting calls on 8,400 random trees with polytomies, unrooted trees, missing labels and shuffled edges. Every label marked its original split, none was lost while its split remained, and topology and edge lengths matched those of the same tree without labels.
- One known limit: where a node has a single child, as in `(((a,b,c))x,d);`, `UnrootTree()` can drop the label of a split that remains in the tree. It never puts a label on the wrong split.
- GitHub's R-CMD-check [passes](https://github.com/agent-issues/TreeTools/actions/runs/51916263133), including its checks of packages that use TreeTools. It ran on b72119c; the only later change is to `NEWS.md`.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
