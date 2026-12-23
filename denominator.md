> **Maintainer: please review before merging. This changes published values.** The question for you is whether the old denominator was deliberate.

**How to merge.** This is separate from the five-part set of 2.0 fixes, but builds on part 1, so shows only its own change. Merge part 1 first; GitHub then points this pull request at `cpp-search`: please check that it has before merging. It can go in at any point after that, and merges without conflicts either before or after the other parts.

## What changes

The denominator changes from `ClusteringInfo()` to `SplitwiseInfo()`, so a split that every character matches exactly scores 1.

## Where the old value came from

- The line `possible = ClusteringInfo(trimmed)` dates from the first version of the function (fc9dd187, April 2021, #65), and has not changed since.
- It was added directly below `MutualClusteringConcordance()`, which has the same structure and correctly pairs `MutualClusteringInfo()` with `ClusteringEntropy()`.
- `ClusteringInfo()` is that entropy multiplied by the number of leaves. It is a total in bits, like `SharedPhylogeneticInfo()`, but it measures how a split clusters leaves, not how many trees it rules out.
- TreeDist 2.0.3, released three months earlier, already normalized `SharedPhylogeneticInfo()` by `SplitwiseInfo()`.
- No commit message, comment, test or help text gives a reason for `ClusteringInfo()`. The help text and `weighted.mean` added in December 2025 do not mention the denominator.

**Most likely explanation (inferred, not documented):** the function was adapted from its clustering counterpart, and the denominator kept the clustering measure. #65 was squashed, so any intermediate steps are not visible in this repository.

## Effect

The old maximum depended on the size and balance of the split:

| Split | Phylogenetic information (bits) | Clustering information (bits) | Old score for a perfect match |
|---|---|---|---|
| 4 : 4 | 5.53 | 8.00 | 0.69 |
| 2 : 6 | 3.46 | 6.49 | 0.53 |
| 10 : 10 | 17.51 | 20.00 | 0.88 |
| 2 : 18 | 5.13 | 9.38 | 0.55 |
| 24 : 24 | 45.50 | 48.00 | 0.95 |
| 2 : 46 | 6.51 | 11.99 | 0.54 |

So uneven splits were marked down most, and the ranking of splits can change. For `congreveLamsdellMatrices[[1]]` on `referenceTree`, the weighted mean goes from 0.104 to 0.131. The app's "Shared Phylog. conc." option uses the same function.

## Validation

New tests cover perfect matches at four split sizes, and compare values and `weighted.mean` with a direct calculation. The concordance tests pass.

[Package checks](https://github.com/agent-issues/TreeSearch/actions/runs/51049282243) pass on Ubuntu and Windows.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01PuewZcQHZDASep1cha19BC
