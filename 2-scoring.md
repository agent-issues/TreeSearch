Ten fixes to how trees are scored. This is the group that most affects published results, so it deserves the closest look.

Fixes #11
Fixes #12
Fixes #17

Replaces #56, whose commits are included.

**How to merge.** This is part 2 of 5. It is built on part 1, so shows only its own changes; **merge part 1 first**. GitHub then points this pull request at `cpp-search`: please check that it has before merging. Use "Create a merge commit", not a squash: a squash would make the later parts conflict.

About 1,130 lines of code are added and 850 removed, plus 1,390 lines of tests. Each fix below links to its own branch, which is the easiest place to review it alone. `NEWS.md` describes every change to users.

## Results that change

| Affected | Change |
|---|---|
| Profile parsimony scores | Change with several kinds of ambiguous token, with weights, and for characters whose profile is approximated; no longer vary between calls |
| HSJ scores | May fall: the exact minimum is now found, and `"-"` counts as `"?"` where the controlling character is `"1"` or `"?"` |
| X-transformation scores | May fall where secondary characters are ambiguous; infinite scores become finite |
| Hierarchy scores with weights other than one | Now respect the weights |
| Single-tree implied-weights scores with fractional weights | Now in units of steps × scale (1260 by default), matching lists of trees and searches |
| Consistency indices of characters with zero weight | No longer infinite |
| `ConcordantInformation()` | Respects weights and ignores ambiguous tokens |

**Default that changes:** `maxSeconds` is `Inf` in `StepInformation()` and `PrepareDataProfile()` (was 2 seconds).

## Profile parsimony

**Missing data in profile parsimony** ([branch][rofbyo]). Every fully ambiguous token counts as missing data, and character weights are respected. Profile scores change for affected data, as does `ConcordantInformation()`.

**Repeatable profile scores** ([branch][u00449]). The same character always gets the same profile, whatever the random seed or the speed of the computer. Characters with more than 152 informative leaves are supported. Scores of approximated characters change once.

**Large characters in `StepInformation()`** ([branch][uexg25]). Steps are no longer undercounted when more than 32 tokens each occur more than once. Invalid counts give an error instead of corrupting memory.

## Weights, taxa and concavity

**Implied weights with weighted characters** ([branch][dcr7oh]). Zero weights no longer stop `TreeLength()`. Fractional weights give the same scale for one tree as for a list. Weights that could overflow an integer give an error, not a wrong score.

**Weights lost when taxa are dropped** ([branch][9bhqf8]). `TreeLength()`, `MaximizeParsimony()` and `TaxonInfluence()` keep character weights when the dataset is reduced to match a tree. They were silently reset to 1.

**Trees that lack taxa** ([branch][q8sno2]). `TreeSearch()`, `Ratchet()`, `Jackknife()` and `EdgeListScore()` give an error when the tree and dataset don't match. Leaves were scored against the wrong rows.

**Concavity values** ([branch][vhui60]). Every function checks `concavity` in the same way. `NA` or a misspelt `"profle"` gives an error, where some functions returned equal-weights scores.

## Inapplicable characters

**Exact HSJ scores** ([branch][hvnx16]). Primary and secondary characters are resolved together, so scores reach the minimum and don't depend on taxon order. `"-"` is read as `"?"` where the controlling character is `"1"` or `"?"`. Scores may fall, and may be lower than the algorithm printed in Hopkins & St John (2021) gives.

**Weights in hierarchies** ([branch][9ccg6t]). A block takes the weight that its characters share; unequal weights within a block give an error. Fractional weights no longer drop characters. Nested hierarchies are reported as not yet supported.

**X-transformation scores** ([branch][tzqi5e]). Tokens such as `{01}` are no longer treated as a state of their own, and a character with no observed state no longer makes a score infinite. Blocks with more than 1024 combinations of states give an error.

## Checks

- All 1,197 package tests pass on Linux with TreeTools 2.5.0 from CRAN (6 skipped).
- The [package check](https://github.com/agent-issues/TreeSearch/actions/runs/51402945996) passes on Windows and Linux.
- The full package check on macOS, which must pass before merging, runs on this pull request.
- Together, the five parts give exactly the code of `claude/project-thread-ayr39h` (`fe9c5d8a`), on which all package and app tests pass.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZa4gXXLh7TqpG5HUBX

[9bhqf8]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-9bhqf8
[9ccg6t]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-9ccg6t
[dcr7oh]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-dcr7oh
[hvnx16]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-hvnx16
[q8sno2]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-q8sno2
[rofbyo]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-rofbyo
[tzqi5e]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-tzqi5e
[u00449]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-u00449
[uexg25]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-uexg25
[vhui60]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-vhui60
