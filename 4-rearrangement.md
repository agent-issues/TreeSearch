Seven fixes: three to the functions that rearrange trees, and four to how invalid or outdated arguments are handled and to the help pages.

**How to merge.** This is part 4 of 5. It is built on part 3, so shows only its own changes; **merge part 3 first**. GitHub then points this pull request at `cpp-search`: please check that it has before merging. Use "Create a merge commit", not a squash: a squash would make the later parts conflict.

About 620 lines of code are added and 260 removed, plus 620 lines of tests. Each fix below links to its own branch, which is the easiest place to review it alone. `NEWS.md` describes every change to users.

## Results that change

| Affected | Change |
|---|---|
| `SPRMoves()`, `cSPR()` | More trees listed; a given random seed gives a different `cSPR()` tree |

## Tree rearrangement

**Memory corruption on large trees** ([branch][wswvnz]). `cSPR()` is safe on trees with more than about 100 leaves. Invalid trees and arguments give an error, not a crash.

**Complete SPR neighbourhood** ([branch][opu358]). `SPRMoves()` lists every tree one move away, and `cSPR()` can reach them all. Both `SPRMoves()` and `TBRMoves()` are much faster on large trees. Searches are unaffected.

**Trees that aren't valid** ([branch][hrvpy4]). `SPRMoves()` and `TBRMoves()` give an error, instead of running forever, on the broken trees that `ape::unroot()` can return. TreeTools functions replace several of ape's.

## Arguments, errors and help

**Arguments from 1.x** ([branch][h96mp1]). `maxTime` is converted from minutes to seconds, with a warning. Discontinued arguments such as `ratchIter` give an error that names the replacements.

**Search settings** ([branch][so7kwp]). Missing, negative or out-of-range settings give an error instead of reaching the search engine.

**Invalid input** ([branch][a6lhes]). Clear errors replace obscure ones, including when `tree` and `dataset` are swapped. `SuccessiveWeights()` accepts `phyDat` objects.

**Help pages and vignettes** ([branch][ok0yah]). Corrections only.

`SharedPhylogeneticConcordance()` also uses `TreeTools::KeepTip()` in place of `ape::keep.tip()`; results are the same.

## Checks

- All 1,278 package tests pass on Linux with TreeTools 2.5.0 from CRAN (6 skipped).
- The [package check](https://github.com/agent-issues/TreeSearch/actions/runs/51402954908) passes on Windows and Linux.
- The full package check on macOS, which must pass before merging, runs on this pull request.
- The app, before the changes in part 5, passes its 58 tests on Linux with this version.
- Together, the five parts give exactly the code of `claude/project-thread-ayr39h` (`fe9c5d8a`), on which all package and app tests pass.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZa4gXXLh7TqpG5HUBX

[a6lhes]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-a6lhes
[h96mp1]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-h96mp1
[hrvpy4]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-hrvpy4
[ok0yah]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-ok0yah
[opu358]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-opu358
[so7kwp]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-so7kwp
[wswvnz]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-wswvnz
