Nine fixes to the measures calculated from trees and characters, and to the package checks.

**How to merge.** This is part 1 of 5, and the first to merge. Each later part is built on the one before, and shows only its own changes. Merge them in order. Use "Create a merge commit", not a squash: a squash would make the later parts conflict.

About 490 lines of code are added and 290 removed, plus 680 lines of tests. Each fix below links to its own branch, which is the easiest place to review it alone. `NEWS.md` describes every change to users.

## Results that change

| Affected | Change |
|---|---|
| Retention indices | Change for data that mix `"-"` with `"?"` or partly ambiguous tokens |
| Consistency indices, and some implied-weights scores | Change where polymorphisms overlap |
| `PhylogeneticConcordance()` | Changes with missing or inapplicable data |
| `ClusteringConcordance()` with an integer `chanceCorrect` | The requested correction is now applied |
| `PresCont()`, `MostContradictedFreq()` | Overstated support is corrected |

## Measures

**Group support in `PresCont()`** ([branch][1sb2ut]). `PresCont()` and `MostContradictedFreq()` recognize a contradictory split however each tree is written or rooted. Support was previously overstated.

**`JackLabels()` and `TaxonInfluence()` edge cases** ([branch][9r5d6z]). Trees with one split, a single jackknife tree, and identical trees now work. An unknown `format` gives an error.

**Minimum and maximum length** ([branch][qe7bk7]). `MinimumLength()` was too high for overlapping polymorphisms, and `MaximumLength()` for characters mixing `-` with `?`. Consistency and retention indices, and some implied-weights scores, change.

**Expected length with inapplicable tokens** ([branch][mo7f5v]). `ExpectedLength()`, and so the `rhi` column of `Consistency()`, no longer mistakes another state for `-` when `-` is the third or a later level.

**Concordance with missing data** ([branch][etpikj]). `PhylogeneticConcordance()` credits a character to every split that missing data makes identical, and no longer misses agreement when more than eight leaves are unambiguous. Several failures on edge cases are fixed.

**Chance correction in `ClusteringConcordance()`** ([branch][52v2mj]). An integer `chanceCorrect` was ignored for `return = "edge"`, `"all"` and `"tree"`. Invalid settings now give an error.

## Plotting, sampling and package checks

**`PlotCharacter()` with several trees** ([branch][9c5i4n]). Reconstructions no longer appear at the wrong nodes when trees are not numbered in preorder, or are rerooted by `Display`. A named `tokenCol` is accepted.

**`WideSample()` with similarities** ([branch][chd36j]). `NyeSimilarity()` is used as a distance. Other similarity functions give an error, rather than a sample of trees that resemble one another.

**Package checks for CRAN** ([branch][j7py7n]). Requires TreeDist 2.10.0 or later. `QALegend()` arrows display in any locale. Slow examples and unreliable tests are corrected. No scores change.

## Proposed separately

The denominator of `SharedPhylogeneticConcordance()` has its own pull request, because it changes published values.

## Checks

- All 1,138 package tests pass on Linux with TreeTools 2.5.0 from CRAN (6 skipped).
- The [package check](https://github.com/agent-issues/TreeSearch/actions/runs/51402941934) passes on Windows and Linux.
- The full package check on macOS, which must pass before merging, runs on this pull request.
- Together, the five parts give exactly the code of `claude/project-thread-ayr39h` (`fe9c5d8a`), on which all package and app tests pass.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZa4gXXLh7TqpG5HUBX

[1sb2ut]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-1sb2ut
[52v2mj]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-52v2mj
[9c5i4n]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-9c5i4n
[9r5d6z]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-9r5d6z
[chd36j]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-chd36j
[etpikj]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-etpikj
[j7py7n]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-j7py7n
[mo7f5v]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-mo7f5v
[qe7bk7]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-qe7bk7
