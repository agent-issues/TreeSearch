Eight fixes to the app. Package functions are otherwise unchanged, except that `HierarchyFromNames()` recognizes names in which underscores have become spaces.

**How to merge.** This is part 5 of 5. It is built on part 4, so shows only its own changes; **merge part 4 first**. GitHub then points this pull request at `cpp-search`: please check that it has before merging. Use "Create a merge commit", so that each fix keeps its own commits.

About 1,070 lines of code are added and 630 removed, plus 2,000 lines of tests. Each fix below links to its own branch, which is the easiest place to review it alone. `NEWS.md` describes every change to users.

**Default that changes:** the search time limit depends on the size of the dataset, and is 1 minute for small ones. It always showed 5 minutes.

## Results and saved files

**Saved trees** ([branch][c8fpz4]). The app saves the tree on screen. "Never drop" no longer removes other taxa, and the list of dropped tips appears.

**Outdated results** ([branch][5xyun9]). Support values, notes and messages are updated when the data change. Split support appears on cluster consensus trees.

**Exported scripts** ([branch][p08iei]). Exported R scripts run and reproduce the plot shown. The parsimony score legend is no longer upside down.

## Searches

**Emptied settings** ([branch][e4gcyj]). Emptying a box takes effect and no longer ends the session. Repeated searches don't add duplicate trees, and closing the tab stops the search. Small datasets now have a 1-minute limit by default.

**Profile parsimony searches** ([branch][cpepc6]). Repeated clicks no longer cancel a search, "Stop" works while profiles are prepared, and the app no longer freezes at the start.

**Hierarchy methods** ([branch][o8w2lz]). HSJ and the x-transformation work in the app, which explains when they can't be used.

## Loading data

**Taxon names from Excel** ([branch][q41vkd]). Names are kept, instead of becoming `Taxon1`, `Taxon2` and so on.

**Unusual tree files** ([branch][hzrw9g]). The app no longer locks up when trees and data share no taxa, and handles sets with few distinct topologies. One or two distinct topologies show as having no clustering.

## Checks

- This is the code tested as `fe9c5d8a`: all 1,280 package tests and 98 app tests pass on Linux, and the package tests on [macOS](https://github.com/agent-issues/TreeSearch/actions/runs/51053789458).
- The [package check](https://github.com/agent-issues/TreeSearch/actions/runs/51050764568) passes on Windows and Linux, and [also](https://github.com/agent-issues/TreeSearch/actions/runs/51050760321) with R 4.1 and the development version of R.
- The full package check on macOS, which must pass before merging, runs on this pull request.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZa4gXXLh7TqpG5HUBX

[5xyun9]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-5xyun9
[c8fpz4]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-c8fpz4
[cpepc6]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-cpepc6
[e4gcyj]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-e4gcyj
[hzrw9g]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-hzrw9g
[o8w2lz]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-o8w2lz
[p08iei]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-p08iei
[q41vkd]: https://github.com/agent-issues/TreeSearch/tree/claude/project-thread-q41vkd
