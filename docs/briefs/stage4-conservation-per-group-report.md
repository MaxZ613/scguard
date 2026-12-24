# Stage 4 fix: conservation compared per group

> **For the user**
>
> The strongest check in this tool had a hole in it. When a pipeline step adds up each donor's
> cells into one row per donor, the check added up *everything* on both sides and compared the
> two totals. That catches a step that lost counts, doubled them, or took an average by mistake.
> It does not catch a step that kept every count and put it on the wrong donor's row, which is a
> common mistake: one widely used library hands back the groups in alphabetical order, while the
> row labels often come back in the order the donors first appeared. Mix the two up and every
> donor's numbers end up under somebody else's name.
>
> Measured before the fix: a file with six donors' totals rotated by one produced a report
> character for character identical to the correct file's, and both passed. The check now adds up
> each donor's own cells and compares them against that donor's own row, so the rotated file
> fails and the report names which donors are wrong and what the pattern means. The correct file
> still passes.
>
> The obvious way to do this would read a large file once per donor, which for a thousand-sample
> study means a thousand reads. It reads each file once instead, however many groups there are,
> and a test keeps it that way.
>
> Four smaller things came with it: the report now says what went wrong in words rather than in
> internal codes; if the grouping column turns out to sit on the gene side of the file it says
> the file may be stored the other way round; and a file that lists the same donor (or the same
> gene) twice is now flagged instead of quietly passing, because there is then no single row to
> compare against.

## Progress

Done, within budget apart from the review round. The per-group comparison, the one-pass
accumulator, all four smaller fixes, 21 new tests, lint and format clean, and one fresh reviewer
pass with its findings fixed.

## Files changed

Only the two files this brief owns:

- `src/scguard/checks/diff.py` (+472/-…): the per-group comparison and the four smaller fixes.
- `tests/test_diff.py` (+463/-…): 21 new tests, one test renamed.

Nothing else in the worktree is touched, nothing is committed, and the main checkout was only
read (see Deviations).

## What changed in `diff.py`

- **`_region_blocks` now yields `(rows, piece)`** and takes `row_groups=`. With it, a row chunk is
  split in memory into one piece per group it holds; `rows` says which original rows a piece
  holds, which is what lets the caller tell groups apart without re-reading. The slicing moved
  into a new `_select` helper so that `catch_warnings` no longer wraps a `yield` — wrapped around
  a yield it would have suppressed warnings in the *caller's* code, which is the mistake
  `scguard.matrix.row_chunks` warns about.
- **`_group_column_sums`**: `(n_groups, n_columns)` float64 accumulator, one walk per matrix.
  Each piece's sums come from the existing `_column_sums` (`mean * n` off `column_moments`).
- **`_aligned_columns`**: `_aligned_sums` for a block of rows, same strict-zip guard.
- **`_VectorAgreement` gained a `changed` mask**, so "which genes moved in at least one group" has
  one definition of the tolerance rule rather than two.
- **`_conserved_entry`** compares per group, and reports three readings: per group (the verdict),
  per gene (how wide), and pooled (kept, because pooled-agrees-while-groups-disagree *is* the
  mis-assignment signature).
- **`_conservation_diagnosis`** gained that mis-assignment branch, placed before the ratio
  branches because the case has a pooled ratio of exactly 1.0.
- **`check_counts_conserved`** builds `pre_row_groups` / `post_row_groups`, warns on a duplicated
  post group row, and names the groups that moved in the headline.
- **`_check_retention`** warns where `n_post_distinct < n_post` (both numbers were already in
  `details` with nothing comparing them).
- Reason codes translated to prose at the edge (`_LAYER_REASON_PHRASE`, `_layer_phrase`,
  `_layer_summary`); codes unchanged in `details`.
- The aggregation-key FAIL now says when the named column exists on `var` instead of `obs`.

## How the one-pass property was established

Three ways, not one:

1. **By construction**: the matrix is read only by `view.row_chunks()`, once per layer. The
   per-group split is a fancy-index of a chunk already in memory.
2. **By test**: `test_the_matrices_are_walked_once_whatever_the_number_of_groups` counts calls at
   `MatrixView.row_chunks` and classifies them by shape. Whole-matrix walks: 2 for five groups
   and 2 for fifty. A per-group loop would show 50.
3. **By measurement under chunking**: `test_a_group_whose_rows_span_several_chunks_still_sums_to_one_total`
   lowers `CHUNK_TARGET_BYTES` so a group's rows straddle boundaries, and asserts the verdict,
   the message and `total_pre` are identical to the single-chunk reading.

Accumulator memory is `n_groups x n_genes` float64 — 16 MB at 1000 samples x 2000 genes, which is
the one real cost of the design and is bounded by the post file's own row count.

## Deviations

- **The brief is not in my base.** `docs/briefs/stage4-conservation-per-group.md` does not exist
  in this worktree or anywhere in git — it is untracked in the main checkout. I read it from
  there (read-only; nothing in the main checkout was written). A reviewer or a later worktree
  will not find it at the path this report cites. **Request to the planner: commit the brief.**
- **One fix outside the brief's list**: the mean-for-sum diagnosis was keyed to the *average*
  group size, so on the uneven cohort the brief asks for it stopped firing. See Decisions.
- `docs/progress.md` not updated — it is yours, not mine. The house rule says to update it when a
  step moves; please do that at the merge.

## Decisions made

1. **Keep `total_pre` / `total_post` / `total_ratio` pooled.** The pooled vectors are computed with
   `sum`, not `nansum`, which reproduces the old numbers exactly, so the mean-for-sum and
   double-count diagnoses keep their measured behaviour rather than needing re-derivation.
2. **`n_genes_with_changed_sum` is the union over groups** (a gene that moved in at least one
   group), not a per-group count. It keeps the existing "all 2000 genes moved" assertion true for
   a constant-factor error, which a per-largest-group count would not.
3. **Pooled kept as a reported number** (`n_genes_with_changed_pooled_sum`) rather than dropped:
   it is what makes the mis-assignment diagnosable rather than merely detectable.
4. **A duplicated post group row is `warn`, not `fail`.** The file may be fine; what is not
   established is which row is the group's total. A check that cannot measure what it claims does
   not pass, and does not fail either (docs/plan.md, "A check establishes its own precondition").
   Placed after the existing guards so a more basic problem still wins.
5. **The retention duplicate warn applies to both axes.** `_positions`' first-occurrence rule
   aliases a duplicated gene id exactly as it aliases a donor id. See Open questions — this one
   is worth a second opinion.
6. **The mean-for-sum diagnosis is now per group**: every group of more than one cell must hold
   its own cells' total over its own cell count. Strictly stronger than the average-size
   heuristic and correct for uneven groups; a one-cell group is excluded from both sides of the
   count, since its mean *is* its sum and counting it in the denominator silenced the diagnosis
   on a real mean-for-sum file (measured).
7. **No new check id.** Same id, same contract keys; only `details` gained keys.
8. **`CHUNK_TARGET_BYTES` is monkeypatched in one test.** The chunk size is a pure function of
   shape and dtype, so the alternative was a 200,000-gene fixture. Deterministic either way.

## Tests

`tests/test_diff.py`: **104 passed**, no warnings. 83 existing tests all still pass unchanged
(apart from one rename). Targeted run only, as briefed — the full suite is the planner's on the
merged tree.

New coverage: the permuted pseudobulk fails while its pooled totals are provably identical; the
report names the groups and the mis-assignment; a two-group swap names exactly two; a single
group still passes; mean-for-sum and double-count still diagnosed; a group straddling chunk
boundaries; sparse and dense, backed and in-memory, all four combinations agreeing message for
message; the real CLI at exit 1 for the permutation and exit 0 for the honest sum; a duplicated
post row warning on both conservation and retention, and a distinct post still passing; every
layer reason code having a phrase and an unknown code spelled out rather than crashing; no reason
code reaching a message; the `var`-axis clause present when the column is there and absent when it
is not; the one-pass count; and the three reviewer findings below.

Renamed: `test_the_cli_json_envelope_carries_the_four_records` ->
`..._carries_a_record_for_every_diff_check`. No test of mine pins the envelope's key set or order,
as you asked.

## Self-review findings (one fresh reviewer, on the diff)

The reviewer found **no correctness defect** in the accumulator and verified the edge cases by
probe rather than by reading: non-contiguous, unsorted and interleaved group rows plus a null
label, at eight chunk sizes, exact to 0.0 against a numpy reference; scrambled post row order with
a junk row and a dropped group; shuffled, dropped and added genes through `_aligned_columns`.

- **Fixed.** A one-cell group silenced the mean-for-sum diagnosis, and that shape *was* diagnosed
  before — a genuine regression. Singletons are now excluded from both sides of the count; two
  tests pin it, including that one honest group among means still does not read as a mean.
- **Fixed.** The duplicate-retention message said "row(s)" on the gene axis, where they are
  columns. Now axis-neutral, with a test on `diff.gene_retention`.
- **Fixed (documented + pinned).** `n_genes_nan_in_both` and `n_genes_nan_in_one` no longer
  partition the genes: each is now "NaN that way in at least one group", so one gene can be in
  both and their sum can exceed `n_genes_compared`. Documented in the entry docstring and pinned
  by a test. The verdict does not rest on them.
- **Fixed (documented).** `max_column_sum_difference` and `max_column_sum_relative_difference` are
  now the worst over all (group, gene) pairs rather than over the pooled vector, so the same
  broken file reports a smaller figure than before. Documented as a deliberate narrowing — it is
  the figure a person can act on, where the pooled one described no row in either file.
- **Accepted as noted, not changed.** The duplicate warn fires on `diff.gene_retention` too, where
  duplicated gene symbols are an everyday occurrence. See Open questions.
- Nits fixed: the `_region_blocks` docstring's claim about ordering.
- Rejected nothing outright; one speculation left alone (a contrived all-NaN pooled vector could
  in principle reach the mis-assignment branch — the NaN branch returns first in every case either
  of us could construct, and neither of us could build the counterexample).

## Open questions (for the planner)

1. **Should the duplicate warn apply to `diff.gene_retention`?** A post file with repeated gene
   symbols — CellRanger output where `var_names_make_unique()` was never called — now warns rather
   than passes. For: `_positions` really does alias the duplicate column in `_compare_layer`, so
   the comparison is silently partial. Against: it is common and honest, and the warn's own
   comment justifies it through an obs-axis consumer. Options: (a) keep both axes, as now;
   (b) obs only, and leave genes to `scguard check`; (c) keep both but add a contract key to
   switch it off. **Recommendation: (a) for now** — it exits 0 and is pinnable, and a silently
   partial comparison is the thing this tool exists to surface. Worth a line in docs/plan.md
   either way, which is your file.
2. **Does `docs/plan.md` need its two documented limits restated?** One of them — "a rearrangement
   balanced on both axes is invisible" — is now narrower: a rearrangement across *groups* is
   visible. Your file, so I only flag it.
3. Please commit the brief (see Deviations).

## Risks

- `details` consumers: four keys gained, two changed meaning (both documented, neither load-bearing
  for a verdict). No key was removed or renamed; no check id moved.
- The accumulator is `n_groups x n_genes` float64. A pathological post file with as many rows as
  pre has cells would make that as large as a dense copy of the matrix. Not guarded; the aggregation
  the contract declares is what bounds it.
- The `CHUNK_TARGET_BYTES` monkeypatch in one test reaches into `scguard.matrix`'s module state. If
  that constant is ever renamed, that test breaks loudly rather than silently.

## Blocked

Nothing.
