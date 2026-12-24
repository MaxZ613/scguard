# Step 2b: is the matrix on the scale the contract says it is?

**Base:** `d66e947` must be an ancestor of your `HEAD`. Check with
`git merge-base --is-ancestor d66e947 HEAD` before writing anything. Wrong base: stop.
**Model:** Opus. **Budget:** 3 hours of wall clock, queue time included.
**Read first:** [COMMON.md](COMMON.md), then `docs/plan.md` -- especially "How `log_normalized` is
actually detected", which contains measured numbers you are implementing, not guesses you may revise.

## What this step is

The scale checks: whether a matrix the contract calls `raw_counts`, `log_normalized` or `scaled`
actually looks like it. This is the step the whole project was pitched on -- "counts that were
already log-normalised" is the first bug in the README's list.

It is also the step where a plausible design was already measured and found wrong, so read the plan
before you form your own. The original design compared the maximum value against a bound. On one
synthetic matrix: raw counts max 7.00, `log1p(CP10K)` max 4.31, `log1p` applied **twice** max 1.67.
With the planned `value_max: 50`, all three pass -- the headline bug is invisible to the test built
to catch it. That is why the detector is what it is below, and why `value_max` survives only as a
cheap sanity bound.

## Three checks, and which bug each one catches

| id | contract kind it judges | the real catch |
|---|---|---|
| `representation.raw_counts` | every target declared `raw_counts` | **the headline bug**: counts that are not counts |
| `representation.log_normalized` | every target declared `log_normalized` | a matrix that is not on a per-cell-constant scale |
| `representation.scaled` | every target declared `scaled` | not centred, or dead features |

**Get this division right or the step is wrong.** A reader of the plan tends to assume the
double-log-normalised file is caught by the `log_normalized` check. It is not. If the user's
contract says `X: raw_counts` and the file holds double-logged values, those values are
*fractional*, so `raw_counts` fails on integrality -- that is the catch, and it is a hard `fail`. If
the contract says `X: log_normalized` and the file is double-logged, the data genuinely is log-ish,
just twice over, and the honest answer is a `warn` with the numbers. Each check tests the assertion
the contract actually made; neither guesses at an assertion the user did not make.

One id per *kind*, not per target, and not one id for all three. Per kind is the right severity
surface: the `log_normalized` detector has a known false-alarm mode (below) that a user may want
pinned to `warn` or `fail` independently of the other two. Check ids are an append-only
compatibility surface -- users pin `severity:` to them -- so a dynamic id per layer is not an option.

Each check judges **every** target declared as its kind: `representation.X` names one kind for `X`,
and `representation.layers` maps layer names to kinds. A check whose kind no target declares is
`skipped`. A declared layer that is not in the file is named and is not a pass.

## The `log_normalized` detector

Log-normalised data has almost exactly constant row sums by construction. So invert the transform
and take the coefficient of variation of the row sums. Measured on one synthetic matrix:

| matrix | CV of `expm1` row sums |
|---|---|
| raw counts | 0.0742 |
| `log1p(CP10K)` | **0.000000** |
| `log1p` twice | 0.0185 |

This self-calibrates: it reads the normalisation target (10 000, 1e6, whatever the pipeline used)
out of the file rather than comparing against a number someone guessed. Report the inferred target.

**Base inference.** Not every pipeline uses natural log: `log2(CPM + 1)` inverts as `2**x - 1`
against a target of 1e6, not `expm1` against 1e4, and a hardwired base gets it wrong. Try each
candidate base and take the one minimising the row-sum CV. Measured: `log1p(CP10K)` recovers e at CV
0.000000 against 0.059 and 0.252 for the wrong bases; `log2(CPM+1)` recovers 2. Ties must break in a
documented, fixed order -- this check is deterministic or it is nothing.

**Pseudocount.** It comes out in the wash: inverting `log(x + 0.5)` with `expm1` scales every row by
the same factor, which moves the mean and leaves the standard deviation at zero, so the CV is
pseudocount-agnostic for free. Do not add a pseudocount key.

**The known false alarm, which you must not hide.** HVG selection destroys the constancy. Subsetting
the same log-normalised matrix from 2000 genes to 200 moves the CV from 0.000000 to 0.0943 -- past
any sane threshold -- so a legitimately subset matrix looks un-normalised. Cell subsetting is
harmless (CV stays 0.000000). Therefore a CV above `row_sum_cv_max` is a **`warn`, not a `fail`**,
the detail carries the measured CV, the inferred base and the inferred target, and the message names
gene subsetting as the likely innocent cause. A user who knows their matrix is whole pins it to
`fail` through `severity`. Softening this into a pass, or hardening it into a fail, both make the
check lie.

## Rules

1. **Every matrix read goes through `matrix.view`.** `matrix.py` is the chunked adapter from
   2a-matrix: dense/sparse x memory/backed behind one interface. Do not touch it, do not go round
   it, and do not reach for `.data`, `.nnz` or `toarray()`. A backed `X` is a `_CSRDataset` and has
   none of them; code that works in memory and breaks on the first backed file is the thing the
   adapter exists to prevent.
2. **Row sums accumulate in float64.** float32 counts are exact even above 2^24, but their *sums*
   are not. The CV of a row sum is the whole detector, so this is not a nicety.
3. **Report the measurement, not just the verdict.** Every record carries the numbers it judged on
   -- CV, inferred base, inferred target, fractional-entry count, mean and sd per the kind. A user
   disputing a verdict must be able to see what convinced it without re-running anything.
4. **A message names the likely cause and the fix**, in the user's terms: "X is declared raw_counts
   but 31% of entries are fractional and row sums are near-constant (CV 0.000000) -- this looks
   already log-normalised" beats any restatement of the rule.
5. **Never mutate the input, never write to the file**, and never "fix" a scale.
6. **One record per id, always**, including on an internal error, and a check that could not read
   its target does not pass. Nothing printed, nothing exited.
7. **Missing contract section or kind: `skipped`, never `pass`.** Match the existing spelling in
   `integrity.py` exactly -- `section_absent`, `key_absent`, `not_required` -- rather than inventing
   a second convention for the same thing.

## Files you own

- `src/scguard/checks/representation.py` -- new, yours entirely
- `tests/test_representation.py` -- new, yours entirely
- `docs/briefs/stage2b-representation-report.md` -- your report

**Nothing else.** Specifically **not** `src/scguard/checks/__init__.py`: the planner registers your
checks when merging, so your step touches no file any other builder touches and the two lanes
running tonight cannot collide. The consequence for you: your checks are not wired into
`run_checks`, so **your tests call your check functions directly**, passing a `Contract` you built.
That is better unit testing anyway, and the wiring is covered by the CLI tests after merge.

Also not yours: `matrix.py`, `contract.py` (every key you need is already in the schema from stage
1 -- `max_fractional_entries`, `base`, `target`, `row_sum_cv_max`, `value_max`,
`mean_tolerance_sigmas`, `std_tolerance`, `max_zero_fraction`), `results.py`, `report.py`, `cli.py`,
`tests/test_cli.py`, `tools/`, either `conftest.py`, `pyproject.toml`, `CLAUDE.md`, `docs/plan.md`,
`docs/progress.md`, `COMMON.md`. A change you need in one of those goes in your report as a request.

## Tests

In `tests/test_representation.py`. The plan's measured table is not background reading, it is your
acceptance test: build the three matrices and assert the CVs come out at 0.0742, 0.000000 and 0.0185
within a stated tolerance. If your implementation disagrees with those numbers, the implementation
is wrong until proven otherwise -- they were measured on this project's own fixtures.

Required behaviours:

1. The three-matrix CV table reproduces.
2. `raw_counts` passes on counts; fails on a double-log-normalised matrix declared as counts, with
   a message naming the fractional entries. **This is the headline test.**
3. `raw_counts` fails on negative values.
4. `max_fractional_entries` is honoured at its boundary, inclusive.
5. `log_normalized` passes on `log1p(CP10K)`.
6. `log_normalized` never *passes* on raw counts declared as log-normalised. Which way it reports
   depends on how far the values sit from any log scale -- measured in stage 2b, 2026-12-24, and
   this requirement amended to match. A maximum over `value_max` cannot be a log value under any
   base or pseudocount, so it is a confident `fail` naming the measured maximum; a maximum inside
   the plausible log range is genuinely ambiguous, so it warns and names gene subsetting as a
   possible innocent cause. The plan's 7.00-max fixture is the ambiguous case and warns; a
   realistic counts matrix (max 82 in the planner's probe) fails.
7. Base inference recovers e for `log1p(CP10K)` and 2 for `log2(CPM + 1)`, and the record says which.
8. The inferred target comes back as roughly 1e4 and 1e6 respectively.
9. A pseudocount of 0.5 does not change the verdict (CV unmoved).
10. The gene-subset false alarm: 2000 genes down to 200 warns with a CV near 0.0943; the same matrix
    subset by *cells* still passes.
11. `scaled` passes on centred data; flags a constant feature and an all-zero feature.
12. `value_max` catches an absurd maximum, and is not what separates the three kinds.
13. Every check: declared layer missing from the file, kind not declared, section absent -- each
    with the right status and `reason`.
14. **Every behaviour above is tested on a sparse matrix and on a backed file as well as dense
    in memory**, or at minimum the row-sum path is. In-memory-only tests passed for 2a-matrix and
    would have hidden every `_CSRDataset` bug.
15. One constant-row matrix (every row identical): CV is 0 by construction, and the check must not
    divide by zero on a zero mean.

## Seen and Guess

**Seen** (measured, in `docs/plan.md`): the max-value table; the CV table; the base-inference
numbers; the HVG-subset CV of 0.0943; the pseudocount argument; that cell subsetting is harmless.

**Guess** (confirm or reject each in the report, with what you ran):
- **G1.** `matrix.view`'s chunked row-sum path gives bit-identical sums in memory and backed, so the
  CV and therefore the verdict do not depend on the mode.
- **G2.** `expm1` on a float32 matrix promoted to float64 does not lose enough precision to move the
  CV across a 0.01 threshold for any of the fixtures.
- **G3.** An all-zero row (a cell with no counts) appears in real filtered data and makes the
  inverted row sum 0; the CV is then computed over a mean that includes it, and the check should
  report such rows rather than silently skewing.
- **G4.** `scaled` data from the usual pipelines is clipped (scanpy's `max_value=10`), so a
  tolerance built on standard deviations alone may misjudge clipped input.

## Done when

1. `.venv/Scripts/python.exe -m pytest tests/test_representation.py -q` passes
2. The full suite, once, through the dashboard queue exactly as `CLAUDE.md` writes it, still passes
3. `ruff check . && ruff format --check .` both clean
4. `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)' src/scguard/checks/representation.py` -- no hit
5. `git status --short` shows only your three files
6. The report records G1-G4 as confirmed or rejected, with what you ran
7. The report's "For the planner" section states the three check ids in the order they should be
   appended to `CHECK_IDS`, and the function names to add to `DEFAULT_CHECKS`

One fresh Opus reviewer before you report, asked: **"which of these three checks gives a confident
verdict about a matrix it has not actually measured, and which ordinary pipeline output does it call
a bug?"** Record each finding as fixed or rejected with a reason.
