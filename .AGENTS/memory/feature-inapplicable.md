# Alternative Inapplicable-Handling Algorithms

Load this when: working on HSJ scoring, x-transform recoding, Sankoff engine,
`inapplicable=` parameter, or character hierarchy specification.

Plan: `.positai/plans/2026-03-19-0643-alternative-inapplicable-handling-algorithms.md`

Adding HSJ (Hopkins & St. John 2021) and step-matrix/x-transformation
(Goloboff et al. 2021) scoring as alternatives to the existing Brazeau
et al. (2019) three-pass algorithm. Both require an explicit character
hierarchy specification.

---

## New files

| File | Purpose | Status |
|------|---------|--------|
| `R/CharacterHierarchy.R` | `CharacterHierarchy` S3 class, `validate_hierarchy()`, `hierarchy_from_names()`, `hierarchy_chars()`, `hierarchy_controlling()`, `non_hierarchy_weights()` | Complete, 34 tests passing |
| `tests/testthat/test-CharacterHierarchy.R` | Unit tests for hierarchy specification + weight partitioning | Complete |
| `src/ts_hsj.h` | `HierarchyBlock` struct (with `absent_state`), `hsj_score()` declaration, `partition_weights()` | Complete |
| `src/ts_hsj.cpp` | `partition_weights()`, `score_hierarchy_block()` (exact minimum), `hsj_score()` | Complete (full-rescore only; not wired to search pipeline) |
| `src/ts_sankoff.h` | `SankoffChar`, `SankoffData` structs, `sankoff_score()`, `sankoff_score_char()`, `sankoff_uppass()` | Complete |
| `src/ts_sankoff.cpp` | Sankoff downpass, uppass, root forcing | Complete |
| `R/recode_hierarchy.R` | `recode_hierarchy()`: x-transformation recoding (Goloboff et al. 2021) | Complete, 49 tests |
| `tests/testthat/test-recode-hierarchy.R` | Unit tests for recode_hierarchy() | Complete |
| `inst/REFERENCES.bib` | Added `Goloboff2021` entry | Complete |

---

## Modified files

| File | Change |
|------|--------|
| `DESCRIPTION` | Added `CharacterHierarchy.R` to Collate field |
| `R/MaximizeParsimony.R` | Added `hierarchy`, `inapplicable`, `hsj_alpha` params with validation |
| `src/ts_data.h` | Added `inapp_state` field to `DataSet` (for HSJ) |
| `src/ts_data.cpp` | Populate `inapp_state` in `build_dataset()` |

---

## Design decisions

- `hierarchy` is a **separate argument** to `MaximizeParsimony()` (not a phyDat attribute)
- `inapplicable` and `hsj_alpha` are **top-level args** alongside `concavity`
- Default `hsj_alpha = 1.0`
- IW + hierarchy and Profile + hierarchy: **deferred**
- Constraint interaction: **ignored** for now
- Weights: `.HierarchyWeights()` splits pattern weights into `free` (Fitch) and
  `block` parts on one `.ScaleWeight()` scale. Unequal weights within a block are
  an error. HSJ applies the block weight via `HierarchyBlock::weight`; xform by
  scaling the cost matrix. Zero-weight blocks are omitted.
- Resampling: **hierarchical** — resample top-level chars; when a controlling primary is sampled, also resample within its block; recurse for nested hierarchies

---

## Resampling with hierarchy (T-124)

`Resample()` now accepts `hierarchy`, `inapplicable`, and `hsj_alpha`
parameters. When `inapplicable != "brazeau"`, resampling is hierarchy-aware:

- **Resampling units**: each non-hierarchy character = 1 unit; each
  top-level hierarchy block (primary + all dependents) = 1 atomic unit.
- **Jackknife**: retain `proportion` of units without replacement.
- **Bootstrap**: sample `n_units` units with replacement (blocks can be
  duplicated).
- Per replicate: `.HierarchicalResampleWeights()` computes pattern weights
  for non-hierarchy chars and per-block sample counts. `.ResampleHierarchy()`
  calls `ts_driven_search` per replicate with filtered HSJ blocks or xform
  chars.
- **No C++ changes**: reuses existing `ts_driven_search` HSJ/xform infrastructure.
- **Parallelism**: serial R loop over replicates (C++ inter-search parallelism
  via `nThreads` still available within each replicate).

---

## Key algorithm notes (HSJ)

- Paper's Algorithm 1 initializes `a(l) = p(l) = 0` for all leaves. This is
  incorrect for enforcing observed leaf states. Correct initialization:
  leaf with primary absent → `a(l) = 0, p(l) = INF`; primary present →
  `a(l) = INF, p(l) = 0`. Verified against hand-computed example.
- `score_hierarchy_block()` operates per hierarchy block. Non-hierarchy
  characters use standard Fitch. Total = Fitch(non-hierarchy) + Σ HSJ(blocks).
- `score_hierarchy_block()` returns the exact minimum over internal labellings.
  Each node keeps every (cost, Fitch sets) pair that could still prove best;
  pairs costing `alpha` more than the cheapest never survive, so lists stay
  short (mean ~1.1, longest seen 10). There is no proven polynomial bound.
- Algorithm 1 as printed fixes secondary labels first, so can exceed the minimum
  that the paper's Theorem 2 claims. Do not "restore" it: doing so
  made scores depend on taxon order.
- HSJ is full-rescore only (no incremental variant). Performance mitigation:
  candidate screening via Fitch, full HSJ only for promising candidates.

---

## Phase 2 (step-matrix/x-transform) — Complete

Sankoff engine (`ts_sankoff.h/.cpp`) implements downpass, uppass, root forcing.
R-level `recode_hierarchy()` combines primary + secondaries into composite
step-matrix character with asymmetric costs (gain:loss = n+1:1). Multistate
secondaries supported (state count = ∏k_i + 1). Nested hierarchies deferred.
Integration complete: `ScoringMode::XFORM` in `score_tree()` dispatches
Fitch(non-hierarchy) + Sankoff(recoded). `MaximizeParsimony()` accepts
`inapplicable = "xform"`. End-to-end search verified.

### State spaces come from `contrast`, never from token strings (T-393/T-394)

A secondary's levels are the applicable states its column's tokens contrast
against — the R-side counterpart of `DataSet::token_states`, which HSJ reads.
Do not reach for `unique()` on the token strings: an ambiguity token such as
`"{01}"` is then a level of its own (a Hamming step from both `"0"` and `"1"`,
and one more factor in `prod(k_i)`), and level ordering follows locale
collation. A token admitting every applicable state establishes none.

Things to preserve when touching `RecodeHierarchy()`:

- Scoring relies on `SankoffChar::find_factors()` recognizing the cost matrix
  (gain, loss, and a cost per differing secondary; whole numbers; first secondary
  varying fastest). Then each edge costs O(states x secondaries). A matrix that
  departs from this pattern still scores correctly, but in O(states^2), which is
  about 100 times slower at 1024 combinations.
- `tip_sec_known` holds a **bit mask** of admissible levels per (tip,
  secondary), 0 = unconstrained — not a single level index. Both consumers are
  in `src/ts_rcpp.cpp` (`unpack_xform` and `ts_sankoff_test`); change them
  together.
- A secondary with no observed level is carried as one unobserved level, not
  dropped. `ValidateHierarchy()` asks that a secondary be coded inapplicable
  where its primary is absent, never that any state of it remain observed, so
  the taxon subsetting in `MaximizeParsimony()` / `TreeLength()` can leave a
  block degenerate in a dataset that validated — and re-validating after the
  subset would not catch it either. Keeping it in `nSec` keeps the gain cost a
  property of the hierarchy, not of the taxa sampled.

---

## Memory-safety checking: reach for `-D_GLIBCXX_ASSERTIONS` before ASan

The HSJ/XFORM kernels index a lot of flat `std::vector` scratch (`tip_labels`
row-major over `n_orig_chars`, the HSJ pool of Fitch sets, `m` per pair), so container-bounds bugs are this subsystem's
recurring failure mode. libstdc++ hardened mode catches them locally on
Windows in seconds, where ASan needs a Linux container round-trip:

```bash
# The flag MUST go in PKG_CPPFLAGS: ~/.R/Makevars.win zeroes PKG_CXXFLAGS.
TMPBUILD=$(mktemp -d)
(cd "$TMPBUILD" && R CMD build --no-build-vignettes --no-manual --no-resave-data <src>)
PKG_CPPFLAGS="-D_GLIBCXX_ASSERTIONS" \
  R CMD INSTALL --library=.agent-<id> --preclean "$TMPBUILD"/TreeSearch_*.tar.gz
# Confirm the flag took: grep -c _GLIBCXX_ASSERTIONS <build log>  -->  expect ~34
NOT_CRAN=true Rscript -e "library(TreeSearch, lib.loc='<ABSOLUTE Windows path>');
  testthat::test_file('tests/testthat/test-ts-hsj.R', reporter='summary')"
```

Three things to know when reading the result:

- A failure aborts the process printing `stl_vector.h:<n>: ... Assertion
  '__n < this->size()' failed`, naming the **container type only** — not the
  call site. `_Tp = int` plus a `const_reference` return narrows it to a read
  through a const `std::vector<int>`. Bisect by guarding candidate sites.
- `lib.loc` must be an absolute *Windows* path. A relative one makes
  `test_file()` (which chdirs to `tests/testthat/`) fail to find the lazy-load
  DB, which looks like several real regressions.
- It only instruments `operator[]` on libstdc++ containers, so raw-pointer
  arithmetic off `.data()` still needs ASan.

Always run the same file against a pristine-trunk build too, and treat only a
*difference* as signal: `test-CharacterHierarchy.R` reports 5 errors under
`library()` + `test_file()` either way, because it calls internals unqualified
and only `R CMD check`'s namespace environment can see them.
