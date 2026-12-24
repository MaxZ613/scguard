# Stage 4 — `scguard diff` — builder report

Branch `stage4-diff`, worktree `.worktrees/stage4`. Base `cd893b2` (verified an ancestor of HEAD).

## For the user

The second command works: point it at a file from before a pipeline step and a file from after, and
it tells you what the step kept and what it quietly changed. Five judgements — how many cells
survived, how many genes survived, whether a matrix you asked it to protect still holds the same
values, whether the matrix thinned out or filled in, and whether an aggregating step changed any
gene's total. On a real-shaped test pair (300 cells, 2000 genes, 10 donors) a tidy quality filter
is passed clean, and four kinds of silent damage are caught: a counts matrix log-transformed in
place, a group summary that averaged where it should have added, one that counted every cell
twice, and one cell left out of its group.

One thing needs your judgement. Your plan called the totals check "the strongest check in the whole
tool" and put it in this stage; the brief I was given listed only four checks and left it out. I
built it as a fifth, because without it a group summary that divides by thirty passes every other
check with the same output and the same exit code as a correct one — I measured that. If you would
rather ship four tonight, it comes out by deleting one line.

Worth trying by hand: run it on a real before/after pair of yours where you know the step was fine,
and check it does not cry wolf. Two cases it deliberately reports as "not judged" rather than
guessing: a step that renames cell ids, and a step whose two files share no ids at all without
telling the contract why.

## Progress

Done. Implementation, tests, lint, a fresh reviewer's pass and the fix round are all complete. The
one deviation from the brief (a fifth check id) is flagged below and is yours to keep or drop.

## Files changed

| file | state |
| --- | --- |
| `src/scguard/checks/diff.py` | new, 1428 lines — the whole stage's logic |
| `tests/test_diff.py` | new, 1313 lines, 83 tests |
| `src/scguard/cli.py` | +43/−3 — the `diff` subcommand, its docstring, `metavar="COMMAND"` |
| `docs/briefs/stage4-diff-report.md` | this file |

Nothing else is touched. `src/scguard/checks/__init__.py`, `contract.py`, `report.py`,
`docs/progress.md` and `tests/conftest.py` are untouched, as instructed — the two registry changes
they need are requests in "For the planner" below, not edits.

## Deviations from the brief

**A fifth check id: `diff.counts_conserved`.** The brief names four. `docs/plan.md:365-375` requires
column-sum conservation *in stage 4*, calling it "the strongest check in the whole tool: exact,
needs no threshold… so it goes in stage 4 first rather than last". The brief lost it. I implemented
it, because the gap is not theoretical: under a declared aggregation `diff.protected_layers`
correctly stands down (no cell is shared, so no pair of values exists to compare), which leaves the
aggregation itself judged by nothing. Measured — a pseudobulk that took `.mean()` where `.sum()` was
meant deflates every count 30-fold, and `scguard diff`'s entire output is byte-identical to the
correct sum's, exit code 0 included. Same for a double count and for an aggregation that introduces
a NaN. It needs no new contract key (it reads `obs_aggregated_by` and `protected_layers`, both in
the schema since stage 1) and no new threshold. To drop it: remove `check_counts_conserved` from
`DIFF_CHECKS` and `COUNTS_CONSERVED` from `DIFF_CHECK_IDS`; four tests named `*conservation*` and
`*conserved*` then need deleting too.

No other deviation. The 16 required tests are all present.

## Decisions made

1. **Conservation compares the declared protected layers, never `X`.** After an aggregating step
   post's `X` may legitimately be a different representation (normalised, scaled, logged) and v1 has
   no contract key that says whether it is, so judging its totals would mean guessing and would fail
   honest aggregate-then-normalise pipelines. The contract already names which matrices carry a
   promise; those are the ones summed.
2. **Conservation sums only the cells whose group post actually kept.** A dropped donor is
   `diff.cell_retention`'s verdict and is not given twice (G4). A cell with a null group label is
   outside every group and is excluded, with the count reported.
3. **Conservation stands down entirely when no aggregation is declared** (`skipped`,
   `not_an_aggregation`): `diff.protected_layers` then compares those same layers value by value,
   which is strictly stronger.
4. **One tolerance, not two.** Column sums reuse `VALUE_RTOL = 1e-9`. `matrix.column_moments`'s
   docstring warns that two chunk sizes agree "never bit for bit" — true of the *variance*, whose
   combination cancels. A column sum recovered as `mean * n` does not: swept over six value
   populations (counts, log1p, CP10K, 1e8±1e-3, 1e-6…1e6, near-empty with one huge entry), three
   formats (dense/CSR/CSC) and four chunk sizes (1, 7, 97, whole), the worst disagreement with an
   exact float64 reference was **2.2e-16** relative and the sub-region path matched the whole-matrix
   path **exactly**. The quietest damage it must separate from that is one count lost from one gene:
   **8.5e-03**. Seven orders of headroom either side, so a second looser constant would have been
   invented rather than measured.
5. **An absent `obs_aggregated_by` reports `key_absent`, an explicit `null` reports
   `not_an_aggregation`.** Both skip, and both mean "not an aggregation" to every other check. They
   are reported apart only so an empty `diff:` section reads the same way for all five ids.
6. **`matrix.py` has no `column_sums()`**, so per-column sums come from `column_moments()` as
   `mean * n` (justified above). I did not touch `matrix.py` — not my file.

## Test summary

* `pytest tests/test_diff.py -q` — **83 passed**, 0 failed.
* Full suite through the dashboard queue, `--cores 2`, exact briefed line, background, exit code of
  the command itself — **950 passed, exit 0**; only pre-existing warnings (a non-unique-obs-names
  `UserWarning` from `tests/test_cli.py:256`). The redirected log does not carry pytest's final
  summary line, so the number is 950 progress characters, every one a dot, ending at `[100%]`,
  with the command's own exit code 0 — not a `tail`'s.
* `ruff check .` — all checks passed. `ruff format --check .` — 46 files already formatted.
* `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)|todense\(\)|getnnz\('` over my three files — empty.
* Both inputs' sha256 unchanged across a run (pinned as a test).
* Backed and in-memory pairs give identical ids, statuses and messages (pinned, both for the filter
  pair and the pseudobulk pair).

Sample output, the aggregation cases (`counts_conserved` is the new line):

```
FAIL  diff.counts_conserved  1 of 1 protected layer(s) did not conserve counts across the declared
  aggregation (300 of 300 pre cell(s) summed into 10 group(s) by 'donor_id' over 2000 shared
  gene(s)): counts counts_not_conserved; 2000 of 2000 gene totals moved in 'counts', largest
  relative difference 9.666667e-01 -- post holds 0.033333 of pre's total and 30.0 cells went into
  the average group, so this is what a mean where a sum was meant looks like
```

A correct pseudobulk: `0 failed, 1 warned, 3 passed, 1 skipped`, exit 0. The mean bug: `1 failed, 1
warned, 2 passed, 1 skipped`, exit 1. A double count: the same, "post holds 2.0000x pre's total, as
if every cell were counted 2 times". One donor dropped: exit 0, and the conservation line says "270
of 300 pre cell(s) summed into 9 group(s)", so the loss is visible in prose even where it is inside
the user's own bound.

## Seen items and guesses

| item | verdict | how |
| --- | --- | --- |
| Seen 1 — retention fails the user's own pipeline | confirmed | the pseudobulk pair shares 0 obs ids; with the key set retention is 1.0000 off 10 levels, without it a `fail` that names the key |
| Seen 2 — density divides by zero on that pair | confirmed | the intersection is `0 x 2000`; measured, and the check falls back to each file's own shape instead |
| Seen 3 — density *rises* under aggregation | confirmed | 0.2743 → 1.0000, +0.7256; a one-sided drop bound sees nothing, so the rise is a `warn` |
| Seen 4 — an in-place overwrite is invisible to cheap properties | confirmed | log1p leaves shape, dtype, stored `nnz` *and* `count_nonzero` equal; only row sums (max 450.38) and extrema move |
| Seen 5 — retention passes a row from nowhere | confirmed | a post id outside the universe is a `fail` at retention 0.9 |
| Seen 6 — the honest passing case | confirmed | the 200-cell filter passes every check that applies |
| G1 — row sums + count_nonzero + extrema catch every realistic overwrite | **partly rejected** | confirmed for log1p, scalar multiply and a zeroed row; rejected for anything that *moves* values. Measured: a within-row permutation, two counts moved between genes of one cell, one count moved in every cell, and two gene columns swapped were all invisible to the three. Per-column sums were added as a fourth reduction and catch all four; the admission is now narrowed to a rearrangement balanced on *both* axes (the `+1 −1 / −1 +1` square), which is pinned as a test |
| G2 — an aggregated post always has fewer rows | not relied on | nothing anywhere reads a shape as evidence; `_axes` works on labels only |
| G3 — `count_nonzero` over a backed matrix costs one pass, no materialisation | confirmed | one chunked pass through `matrix.view`; backed and in-memory agree exactly |
| G4 — the checks are independent | confirmed | pinned: each check alone returns the same record it returns in the runner, now for all five |

## Self-review (fresh reviewer, review-only, changed nothing)

Its question was "which pipeline step does this `diff` call a bug, and which real bug does it call a
pipeline step?". Eight findings; six fixed, one rejected, one passed up.

1. **No column-sum conservation (the plan requirement the brief lost).** *Fixed* — implemented as
   `diff.counts_conserved` (see Deviations). The reviewer's four scenarios (mean-for-sum, double
   count, dropped donor, an aggregation that introduced a NaN) are each a test now; the dropped
   donor deliberately stays conservation-clean and is `cell_retention`'s number.
2. **Two ordinary steps hard-fail.** (a) obs-id re-prefixing → a `fail` whose message recommended
   setting `obs_aggregated_by`, which would make it worse. *Fixed* — the message now also names a
   renamed or re-prefixed id as a different cause with a different answer, and says this check
   matches ids. (b) concatenating a second batch → `fail` at retention 1.0000 via the
   "post id from nowhere" branch. *Rejected*: that is the brief's explicit Seen 5 ruling, and
   silently accepting unknown ids is exactly what it forbids. Noted for the docs: reverse the
   argument order, or diff each input against the concatenated output.
3. **A NaN in the same cell of both files read as `values_changed`,** with self-contradictory
   details (`max_row_sum_difference: nan` beside `max_relative: 0.0`). *Fixed* — a NaN in the same
   place on both sides is not a change (the values are the same, and a NaN is
   `integrity.no_nonfinite`'s verdict under `scguard check`); a NaN on exactly one side still fails,
   and is counted separately. Reported maxima now cover only the comparable entries, so they can no
   longer read `nan` beside "nothing changed". Both directions are pinned as tests.
4. **`check_density` returned PASS on `region_reason: intersection_empty`,** contradicting
   `cell_retention`'s fail on the same evidence in the same run. *Fixed* — that case is now always a
   `warn` carrying both densities, reason `region_not_comparable`, judged neither way.
5. **The documented blind spot was narrower than the real one.** *Fixed* — per-column sums added
   (finding 1's machinery), the docstring rewritten to the true claim, and three "moves a gene
   total" cases plus the balanced square pinned as tests.
6. **Two merge hazards, confirmed by measurement.** *Passed up* — see "For the planner"; both are in
   files I do not own.
7. **`report.py:28` prints `scguard check <pre> -> <post>` for a diff run.** *Passed up* — not my
   file. Confirmed in every sample above.
8. **Test gaps:** reasons `layer_absent_in_pre`, `layer_unreadable`, `matrix_unreadable` and
   `no_matched_levels` were never asserted; no test for the NaN case, the `intersection_empty` pass,
   or `X is None`; the backed test exercised only `density`'s backed path. *Fixed* — all now
   asserted. `layer_unreadable` is unreachable through a real file (anndata refuses a LIL layer with
   `ValueError: Only CSR and CSC matrices are supported`, and a 3-D layer too), so that branch is
   unit-tested with a stand-in and the test says why. A new test pins the measured fact that **in
   backed mode only `X` is backed and layers come back as real sparse matrices**.

Its negative results, worth keeping: the matrix rule holds (grep empty, every touch via `view`);
region reductions are exactly equal to a whole-matrix read of the same rows and columns (137×311
region: non-zeros 11715 = 11715, extrema (0.0, 8.0), row sums bit-identical) for CSR, CSC, dense and
a backed `_CSRDataset`; the tolerance survives an h5ad round trip, float32→float64, reversed CSR
indices and two explicit stored zeros; neither file is written to; the inclusive bound holds exactly
at 200/2000.

## For the planner

1. **Registering the ids breaks `scguard check` until `run_checks` is told about them.** Measured:
   appending them to `CHECK_IDS` makes every `scguard check` run raise
   `CheckRegistryError: registered check did not run: diff.cell_retention, …`, because `run_checks`
   requires every id in `CHECK_IDS` to have run. The registry needs the diff ids kept apart from the
   ids `run_checks` demands — e.g. `CHECK_IDS` for contract validation and a separate tuple for the
   `check` command's completeness guard.
2. **Until they are registered, none of the five can be softened.** `severity: {diff.cell_retention:
   warn}` is `ContractError: unknown check id`, exit 2, because `_validate_severity` rejects ids not
   in `CHECK_IDS`. So (1) is a prerequisite for anyone pinning a diff severity.
3. **`report.py:28` hardcodes `scguard check`.** A diff run's header reads
   `scguard check <pre> -> <post>` in every sample above. A verb parameter on `render_human` would
   fix it; it is your file, and it is cosmetic.
4. **Five ids, not four** — `docs/plan.md:365-375` against the brief's four. Decide whether
   `diff.counts_conserved` ships; if it does, it goes in the registry with the other four.
5. **`docs/progress.md` is untouched**, as instructed. Stage 4 is ready for review.

## Risks

* **A backed CSC file is slow.** Selecting rows in chunks re-reads much of the matrix (noted in
  `matrix.row_chunks`). anndata writes CSR by default, so this is slow, not wrong; the docstring
  says so.
* **Conservation is only as good as `protected_layers`.** A pseudobulk that writes its sums to `X`
  and carries no protected layer is conserved by nothing — `protected_layers` fails on the absent
  layer, which is a different message about the same step. A contract that names no layer gets a
  `skipped`, not a pass.
* **The balanced rearrangement is still invisible** to the value comparison. Documented, pinned, and
  nothing cheap closes it.
* **A dropped group inside the retention bound exits 0.** With the shipped `min_cell_retention: 0.5`,
  losing one donor of ten is retention 0.9000 and passes — the user's own declared tolerance. The
  conservation line names the cell and group counts it summed, so it is visible, but it is not a
  failure.
