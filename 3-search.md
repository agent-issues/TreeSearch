Eleven fixes to searches and to the trees that they return.

**How to merge.** This is part 3 of 5. It is built on part 2, so shows only its own changes; **merge part 2 first**. GitHub then points this pull request at `cpp-search`: please check that it has before merging. Use "Create a merge commit", not a squash: a squash would make the later parts conflict.

About 1,190 lines of code are added and 360 removed, plus 1,090 lines of tests. Each fix below links to its own branch, which is the easiest place to review it alone. `NEWS.md` describes every change to users.

## Results that change

| Affected | Change |
|---|---|
| Trees returned by `MaximizeParsimony()` | More equally short trees may be found and kept, so strict consensus trees may lose unsupported clades |
| Resampling support with fractional weights | Falls to its correct level |
| `Resample()` with several threads | Support may change, because every replicate now finishes |
| Score reported by `SuccessiveApproximations()` | Matches `TreeLength()` under the chosen `concavity` |

## Several threads and time limits

**Crash after interrupting parallel searches** ([branch][yfdrp8]). Threads stop before control returns to the prompt. Multi-threaded `Resample()` completes every replicate, so its support values may change.

**Timed-out parallel searches** ([branch][jc3g5y]). A search that runs out of time returns the best tree reached, not a random tree with a score of -1.

**Time limits** ([branch][ttze90]). Searches keep to `maxSeconds` and respond promptly to an interrupt. `timed_out` is also set when the final listing of trees is cut short.

**Progress callback** ([branch][vlpqxy]). `progressCallback` works with several threads.

## Finding and keeping optimal trees

**Neighbouring optimal trees** ([branch][estdio]). A final pass finds optimal trees one rearrangement away from those returned. More trees may be found, and very short searches may take more than twice as long.

**Equally optimal trees** ([branch][634z8m]). Trees whose scores differ only by rounding are kept, so strict consensus trees may lose unsupported clades. `collapse = FALSE` no longer returns a tree twice.

**Topological constraints** ([branch][lcv0cn]). Searches no longer return trees that break the constraint when it also contains a trivial character.

**Collapsed search results** ([branch][4iklx3]). Scoring a tree that `MaximizeParsimony()` has collapsed still gives an error, which now explains how to proceed. NEWS lists the default `collapse = TRUE` as a breaking change.

## Resampling, support and weighting

**Resampling with fractional weights** ([branch][e2v1kb]). `Resample()`, `BootstrapTree()` and `JackknifeTree()` draw each character whole. Support was overstated. Results with whole-number weights are unchanged.

**Bremer support from tree pools** ([branch][undwl7]). `Bremer(method = "pool")` warns when support is reported as `Inf` because it could not be estimated. Values are unchanged.

**Successive approximations** ([branch][wreyfd]). Large weights no longer overflow, which gave poor trees or endless searches. The reported score matches `TreeLength()`. `suboptimal` has no effect in 2.0, and setting it gives a warning.

## Checks

- All 1,247 package tests pass on Linux with TreeTools 2.5.0 from CRAN (6 skipped).
- The [package check](https://github.com/agent-issues/TreeSearch/actions/runs/51402950321) passes on Windows and Linux.
- The full package check on macOS, which must pass before merging, runs on this pull request.
- Together, the five parts give exactly the code of `claude/project-thread-ayr39h` (`fe9c5d8a`), on which all package and app tests pass.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZa4gXXLh7TqpG5HUBX

[4iklx3]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-4iklx3
[634z8m]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-634z8m
[e2v1kb]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-e2v1kb
[estdio]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-estdio
[jc3g5y]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-jc3g5y
[lcv0cn]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-lcv0cn
[ttze90]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-ttze90
[undwl7]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-undwl7
[vlpqxy]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-vlpqxy
[wreyfd]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-wreyfd
[yfdrp8]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-yfdrp8
