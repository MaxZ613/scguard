# Stage 4 — `scguard diff <pre.h5ad> <post.h5ad>`

**Base:** `cd893b2` must be an ancestor of your `HEAD`. Check with
`git merge-base --is-ancestor cd893b2 HEAD` before writing anything. Wrong base: stop.
**Model:** Opus. **Budget:** 3 hours, queue time included.
**Standing rules:** `docs/briefs/COMMON.md`. Read it first.

## Why this stage is not four easy comparisons

`check` judges one file against a contract. `diff` judges a *step* — what a pipeline did between
two files — and that is harder, because the tool is not told what the step was meant to be. A cell
disappearing is data loss if the step was a normalisation and the whole point if the step was a QC
filter. Every check here has to be told the difference, and the contract key that tells it is
`obs_aggregated_by`.

I measured all six of the following on this PC before writing this brief; the scripts are in my
scratchpad and the numbers are reproducible with seed 0, 300 cells x 2000 genes, 10 donors, 26%
density.

### Seen 1 — the obvious retention check fails the user's own pipeline, completely

The pipeline this tool is built against (`docs/plan.md`, "The pipeline this is built against") is
raw counts → **pseudobulk sums** → TMM + voom. So the single most likely real `diff` call is a
cell-level pre against a donor-level post. Measured on exactly that pair:

| | |
|---|---|
| pre | 300 x 2000, `obs_names` = `cell_0 …` |
| post | 10 x 2000, `obs_names` = `donor_0 …` |
| retained obs ids (`pre ∩ post`) | **0** |
| cell retention | **0.0000** — against a default `min_cell_retention: 0.5` |

A correct, deliberate, published aggregation reads as a total loss of every cell. That is not a
threshold to loosen; it is the wrong denominator. With `obs_aggregated_by: donor_id` the post rows
are matched against **the levels of that column in pre**, and the same pair measures **1.0000**.

### Seen 2 — the plan's own density design divides by zero on that same pair

`docs/plan.md` says density is measured "over the intersection of retained ids", which is right for
a subset and undefined for an aggregation: the intersection is **0 x 2000**, and the division
raises `ZeroDivisionError`. An empty intersection is not a density of zero. It is a question the
check has not been given enough to answer.

### Seen 3 — and density *rises* under aggregation, so a drop bound sees nothing

Summing 30 cells per donor fills in zeros: density went **0.2600 → 0.9998**, a change of **+0.7398**.
`max_density_drop` is a one-sided bound, so it is blind to it. A near-total change in the matrix's
character passes silently.

### Seen 4 — the headline: an in-place layer overwrite is invisible to every cheap property

`protected_layers: [counts]` exists to catch `layers["counts"]` being overwritten in place, which
is one of the four bugs named in the project's statement of purpose. I overwrote it with
`log1p` — the realistic accident — and compared what a naive implementation would compare:

| property | pre | post | equal? |
|---|---|---|---|
| shape | (300, 2000) | (300, 2000) | **yes** |
| dtype | float32 | float32 | **yes** |
| `nnz` | 156000 | 156000 | **yes** |
| row sums | — | — | **no**: max difference **5106.34** |
| extrema | — | — | **no** |

So a check comparing shape, dtype and non-zero count reports a protected layer intact after it has
been destroyed. **Only a comparison of values catches this**, and it must be one the chunked
adapter can do on a backed file.

### Seen 5 — retention alone passes a post row that came from nowhere

A post whose rows are nine real donors plus `donor_NOT_IN_PRE` measures retention **0.9000** and
passes a 0.5 bound, while a row exists that no pre cell contributed to. Retention is one-directional
by construction. The count of post ids absent from pre is a separate fact and must be reported too.

### Seen 6 — the honest passing case, so the checks are not merely strict

A QC filter keeping 200 of 300 cells: cell retention **0.6667**, gene retention **1.0000**, density
**0.2600 → 0.2595**, a drop of **0.0005**. Against the default bounds this passes, and it must.

## The ruling this stage inherits

From `docs/plan.md`, settled at 2a-orientation: **an axis the check cannot read is never a pass**,
and a shape is not evidence. The consequence here is specific. When no obs id survives and
`obs_aggregated_by` is null, the check cannot tell a deliberate aggregation from a catastrophic
loss. It must not guess either way:

* It must not infer aggregation from the shapes. `post.n_obs < pre.n_obs` is true of a QC filter too.
* It must not report retention `0.0000` as ordinary data loss, which reads as a measurement when it
  is a mismatch of units.

It is a hard **`fail`** whose message says no obs id is shared, that an aggregating step is the
likely cause, and names `obs_aggregated_by` as the key that would say so. The user then writes down
what their pipeline does, which is the whole contract-driven premise.

## Four checks

Four ids, because severity is pinned per id and a user may well want gene retention as a `warn`
while cell retention stays a `fail`. Append-only; never renamed.

1. **`diff.cell_retention`** — `|matched post obs| / |pre obs universe|` against `min_cell_retention`.
   The universe is `pre.obs_names`, or the levels of `obs_aggregated_by` when that key is set.
   Reports the retention, the matched count, the universe size, and the count of post ids absent
   from the universe (Seen 5). Below the bound: `fail`. Post ids absent from the universe, whatever
   the retention: `fail` — a row from nowhere is never a rounding matter.
2. **`diff.gene_retention`** — the same against `var_names` and `min_gene_retention`. No aggregation
   key applies: a step that aggregates genes is out of v1 scope, and if every gene id differs, say
   so as a `fail` rather than inventing a reason.
3. **`diff.protected_layers`** — for each name in `protected_layers`, present in both files and
   unchanged in **values**, not merely in shape (Seen 4). Absent from post: `fail`. Present and
   changed: `fail`. Absent from *pre*: `skipped` with a reason naming the layer — there was nothing
   to protect, and that is not a pass.
4. **`diff.density`** — `count_nonzero()` over the compared region, pre against post, against
   `max_density_drop`. Never `.nnz`: `.nnz` counts *stored* values including explicit zeros, so a
   step that writes zeros in place looks like it changed nothing (verified in the plan: stored 2,
   actually non-zero 1). Under aggregation the comparison is each file over its own shape, and a
   **rise** past the same magnitude is a `warn`, not a silent pass (Seen 3) — it is expected of a
   sum and suspicious of anything else.

## Rules

1. **Every matrix read goes through `scguard.matrix.view`.** A backed matrix has almost none of the
   in-memory API; touching `adata.X` directly passes in memory and breaks on the first backed file.
   `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)'` over your files must come back empty.
2. **Compare values with the adapter's existing reductions**, not a pairwise compare and not a
   materialised difference. `row_sums()` plus `count_nonzero()` plus `extrema()` caught the
   overwrite above and agreed exactly on an untouched copy (max row-sum difference 0.000000). Say
   plainly in your docstring what this does not catch — a rearrangement preserving every row sum —
   rather than claiming an exactness you have not got.
3. **Shared predicates come from `scguard.values`**; column levels are read with `column_values`,
   which decodes a pandas Categorical. `obs_aggregated_by` names an `obs` column of **pre**; a
   contract naming a column pre does not have is a `fail` about the contract, not about the data.
4. **A missing `diff:` section is `skipped`, never `pass`**, with the established reason spellings
   (`section_absent` / `key_absent` / `not_required`). Match `integrity.py`; invent no near-variants.
5. **Neither file is ever written to.** Both open read-only, backed where it helps.
6. **Both orders are the caller's to give.** `diff post pre` is a different question with different
   answers, and the tool never reorders its arguments to make the numbers look better.
7. **Deterministic**, no wall clock, no network, float64 accumulation for anything summed.

## Owned files

`src/scguard/checks/diff.py`, `tests/test_diff.py`, the `diff` subcommand in `src/scguard/cli.py`,
and your report `docs/briefs/stage4-diff-report.md`. You are the only lane touching `cli.py`.

**Not** `src/scguard/checks/__init__.py` — the planner registers check ids at merge. **Not**
`contract.py`: the `diff:` section was written into the schema in stage 1 and has been waiting for
a reader; if a key is genuinely missing, report it rather than adding it.

So your tests call the check functions directly with a contract built by
`scguard.contract.parse_contract` (there is no `Contract.from_mapping`), and the CLI tests go
through the `diff` subcommand.

## Required tests

Fixtures synthetic only (`cell_0`, `gene_0`, `donor_A`), built in temp dirs, never committed.

1. The pseudobulk pair with `obs_aggregated_by: donor_id` — retention 1.0 (Seen 1).
2. The same pair with the key **absent** — a `fail` naming `obs_aggregated_by`, not a 0.0 retention.
3. The same pair, density — no `ZeroDivisionError`, and a `warn` on the rise (Seen 2, 3).
4. A QC filter at 0.6667 retention — `pass` on all four checks (Seen 6).
5. A QC filter below the bound — `fail` on cell retention only.
6. Gene subsetting to exactly 200 of 2000 HVGs — retention 0.1 against a `min_gene_retention` of
   0.1 lands exactly on the bound. Decide which side is inclusive, test both neighbours (199 and
   201 genes), and state the choice in the docstring: a boundary a user cannot predict is a
   boundary they will hit in CI.
7. `layers["counts"]` log1p'd in place — `fail`, with shape, dtype and nnz all equal (Seen 4).
8. `layers["counts"]` byte-identical — `pass`.
9. `layers["counts"]` dropped from post — `fail`.
10. `layers["counts"]` absent from pre — `skipped`, not `pass`.
11. A post obs id absent from the universe — `fail` even at 0.9 retention (Seen 5).
12. `obs_aggregated_by` naming a column pre does not have — a `fail` about the contract.
13. Every check on a **backed** pair, agreeing with the in-memory verdict.
14. A sparse pre against a dense post, same values — every verdict identical.
15. No `diff:` section — four `skipped`, with reasons.
16. `diff post pre` — the reversed call, asserting the numbers are the reverse question's and that
    nothing silently reorders.

## Guesses to confirm or reject

* **G1:** `row_sums` + `count_nonzero` + `extrema` is enough to catch every realistic in-place
  overwrite. Confirm on at least log1p, a scalar multiply, and a zeroing of one row.
* **G2:** an aggregated post always has *fewer* rows than pre. Probably true, not evidence, and
  nothing may depend on it.
* **G3:** `count_nonzero` over a backed sparse matrix costs one pass and no materialisation.
* **G4:** the four checks are independent — none needs another's result.

## Done when

1. `pytest tests/test_diff.py -q` passes, with its real number in the report.
2. The full suite passes on the merged tree, through the dashboard queue, with its real number.
3. `ruff check .` and `ruff format --check .` both clean.
4. `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)'` over your files: empty.
5. Every Seen above has a test that would fail if the fix were reverted.
6. Every guess recorded confirmed or rejected, with how.
7. A fresh reviewer has answered the question below and its findings are each fixed or rejected.

## For your reviewer

Give it the plan, this brief and your diff, and ask it one question:

> **Which pipeline step does this `diff` call a bug, and which real bug does it call a pipeline
> step?** Name the pre/post pair for each.
