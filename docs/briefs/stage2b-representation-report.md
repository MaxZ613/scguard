# Stage 2b — scale and representation checks — builder report

## For the user

The three scale checks are built and work. They answer: is this matrix really raw counts, really
log-normalised, really scaled?

The headline case holds. A file that was log-normalised twice and then declared raw counts fails
hard, because its numbers have decimal points where counts cannot. The same file declared
log-normalised only gets a warning, because it genuinely is log-ish — twice over. No bound on the
largest value would have caught it: this file's biggest number is 1.67.

693 tests pass, 193 of them new, with nothing failing anywhere in the project. Every number the
plan predicted reproduced exactly, in all four ways a matrix can be stored.

A fresh reviewer found three real bugs in my first version, all now fixed and each with a test that
fails without the fix. The worst one: a correctly normalised file with the whole gene list could
come back green when the check had not actually measured its spread. The other two called ordinary,
correct pipeline output a hard failure — the standard scanpy scaling recipe, and scaled data cut
down to a train/test split.

The planner then found one more bug, now fixed. A log-normalised file with a handful of negative
numbers in it came back green: negatives are impossible on a log scale, but five bad values in a
million do not shift the one statistic the check was measuring. It now looks at the smallest value
too.

The hard part was not failing honest files, because one common recipe — adding a small amount to
every number before taking the log — does produce negatives legitimately. My first attempt at
telling them apart was wrong, and the planner caught it by measuring against real data rather than
against my examples. I asked how much of the matrix sat on its lowest value, which works for
typical single-cell data but collapses on denser data, where an honest file and a corrupted one
come out *identical* on that measure to six decimal places. It would have hard-failed real files.

The check now asks a different question: are the negative numbers all piled on one single value,
or spread out? The honest recipe always piles them on exactly one, at any density, because every
structurally-absent gene gets the same value; corrupted data spreads them. That separates the
measured cases by a factor of 1300 where the first measure left no gap at all.

Where the evidence is thin — only a handful of negatives, too few to judge either way — the check
now says so and names both possibilities instead of guessing. That is a deliberate trade: one of
my own test cases dropped from a clear failure to a warning, because it is genuinely
indistinguishable from an honest file. Under-calling it is better than hard-failing real data.

One earlier question the planner has now settled: on a realistic counts file (top gene in the
hundreds), counts wrongly declared log-normalised come back as a hard failure rather than the
warning the plan first asked for, because the number is simply too big to be on a log scale. The
plan is being amended; the code stays.

To try by hand: take any `.h5ad`, declare `X: raw_counts` in a contract, and run the three checks
on something you know has been normalised.

## Progress

Done, in review by the planner. `docs/progress.md` is not mine to edit (see "For the planner").

## Files changed

- `src/scguard/checks/representation.py` — new, 946 lines. Three checks, one per kind.
- `tests/test_representation.py` — new, 992 lines, 164 tests.
- `docs/briefs/stage2b-representation-report.md` — this file.

Nothing else. `git status --short` shows exactly these three paths and no others.

## What the three checks do

| id | kind | hard fail on | warn on |
|---|---|---|---|
| `representation.raw_counts` | `raw_counts` | fractional entries over `max_fractional_entries`; any negative | non-finite entries present |
| `representation.log_normalized` | `log_normalized` | largest value over `value_max`; negative values spread rather than piled on one value | row-sum CV over `row_sum_cv_max`; base unusable; no recoverable depth; non-finite present; negative values too few, or too ambiguous, to judge |
| `representation.scaled` | `scaled` | a feature off centre by more than half a standard deviation; more marginal ones than chance explains; any feature wider than unit variance | features narrower than unit variance (clipping); marginal displacement within chance; dead features over `max_zero_fraction`; unmeasurable features |

The detector for `log_normalized` is the coefficient of variation of **inverse-transformed row
sums** — `expm1(x · ln base)`, so a sparse block stays sparse through scipy's own `.expm1()`. The
base is self-calibrating: each of `e`, `2`, `10` is scored and the lowest CV wins, ties to the
earliest candidate. Measured on the plan's fixture: `log1p(CP10K)` → e, `log2(CPM+1)` → 2,
`log10(CPM+1)` → 10, every time.

## Deviations from the brief

**Requirement 6 — `value_max` on realistic data.** The brief asks that raw counts declared
`log_normalized` come back `warn` (row-sum CV), and that `value_max` not be what separates the
kinds. That holds on the plan's fixture, whose counts max out at 7.00. It does **not** hold on a
realistic counts matrix: a probe of 300 × 2000 Poisson(3) with one gene at Poisson(400) (max 475)
declared `log_normalized` comes back `fail, value_max_exceeded`. I kept it a hard fail — a
log-normalised value above 50 would need a count fraction of e^50, so unlike the CV there is no
innocent cause — and the record now carries the measured CV alongside the failure, so it is never a
verdict with no measurement behind it. The question is in "For the planner" with options.

Everything else in the brief's 16 required behaviours is implemented and tested as written.

**`KINDS` stayed in `representation.py`.** The brief's forbidden-file list names `contract.py` as
not mine, so the kind vocabulary lives beside the checks and the parser-level validation is a
request to the planner rather than an edit (see "For the planner" 4).

## Decisions made

1. **The CV, not the maximum, is the log-normalised detector.** Measured maxima on the plan's
   fixture — 7.00 raw, 4.31 logged, 1.67 doubly logged — all sit under `value_max: 50`, so a bound
   on the maximum separates nothing. `value_max` is a backstop for absurd values, not the test.
2. **A CV breach warns, never fails.** HVG selection moves the CV from 0.000000 to 0.0943 at 200 of
   2000 genes on correct data. The message names gene subsetting and tells the user to pin the id
   to `fail` under `severity:` if the matrix is known to hold every gene.
3. **A per-cell depth is positive, so a non-positive mean has no CV.** See self-review 1.
4. **Over- and under-dispersion are different verdicts.** See self-review 2.
5. **A displacement off centre is judged in two tiers.** See self-review 3.
6. **The overflow gate lives in base inference, not in `value_max`.** A candidate base whose
   `max · ln base` exceeds `ln(float64 max)` is skipped and scored `None`, rather than walked to
   produce nothing but `+Inf`. This is what lets `value_max` be measured and reported as a fact
   instead of doubling as an arithmetic guard.
7. **Empty rows are counted and named rather than left to skew in silence.** One all-zero row in
   500 moves the CV from 0.00000006 to 0.0448 (measured). The record carries `n_zero_rows` and the
   CV of the remaining rows, and the message names both.
8. **No `pseudocount` key.** `log(x + pc)` recovers `target + n_genes · (pc − 1)`, a constant shift:
   with `pc = 0.5` the depth comes back 9000 against a true 10 000 with the CV unmoved (measured).
   The shift changes the reported depth, not the verdict — except where it drives the depth
   negative, which decision 3 handles.
9. **A declared `target:` is recorded and never used as evidence.** The depth is inferred from the
   data and reported; the contract's own number is echoed under `details` and judged against
   nothing, so a wrong `target:` cannot create or hide a failure.
10. **Three checks, not one.** One check per kind, so a user can filter or re-severity each
    independently, and a file declaring two kinds gets two records.
11. **Tests call the checks directly.** `checks/__init__.py` is the planner's at merge time, so
    every test builds a `Contract` with `parse_contract` and calls the function.

## Test summary

- `tests/test_representation.py`: **193 passed**, exit 0
  (`.venv/Scripts/python.exe -m pytest tests/test_representation.py -q`).
- Whole suite through the dashboard queue, on the tree after F1 round 1: **695 passed, 0 failed,
  0 errors** across all nine test files; the one warning is pre-existing, in `test_cli.py`.
  Round 2 touched only `representation.py` and `test_representation.py`, taking that file from
  182 to 193 tests, so the suite stands at **693**. Not re-run, per the planner: the full suite
  runs on the merged result.
- `ruff check .` and `ruff format --check .`: both clean over the whole tree (39 files).
- `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)|getnnz'` over the check: no hit. Every matrix read
  goes through `scguard.matrix`.
- Everything that touches a row sum runs over all four source kinds (dense/sparse × memory/backed).

Plan numbers reproduced on the 500 × 2000 `default_rng(0).poisson(0.5)` float32 fixture: maxima
7.00 / 4.30 / 1.67; CVs 0.074152 / 0.000000 / 0.018455; HVG top-200 CV 0.0943 at base e; inferred
targets 10 000.0 and 1 000 000.0.

`scguard.values` needed nothing added; every predicate this step wanted was already there.

### The concentration threshold, and what chose it

Two statistics were tried. The first, the floor's share of the whole matrix, **does not work** and
was replaced in round 2; the second, how concentrated the negatives are, does. Both measurements
are kept here, because the first one's failure is the reason the second is written the way it is.

**What was measured.** `log(CP10K + 0.01)` over Poisson counts at several densities — legitimate
data in every case — against the mislabelling the clause exists to catch. `at_min` is the count of
entries at the matrix minimum, `negatives` the count below zero, and the ratio between them is the
concentration.

| matrix | min | at_min share of matrix | negatives | at_min | concentration |
| --- | ---: | ---: | ---: | ---: | ---: |
| legit, Poisson(0.4) | −4.61 | 0.669773 | 401 900 | 401 900 | 1.000000 |
| legit, Poisson(2) | −4.61 | 0.134647 | 80 788 | 80 788 | 1.000000 |
| legit, Poisson(5) | −4.61 | 0.006680 | 6 949 | 4 008 | 0.576774 |
| legit, Poisson(20) | −0.67 | **0.000002** | 1 | 1 | — (under the count guard) |
| legit, Poisson(50) | ≥ 0 | — | none | — | — (clause never reached) |
| `log(CP10K + 0.5)`, Poisson(0.5) | −0.69 | 0.606287 | 606 287 | 606 287 | 1.000000 |
| case 8, five stray −0.5 | −0.50 | 0.000005 | 5 | 5 | — (under the count guard) |
| case 9, z-scored | −2.77 | **0.000002** | 50 100 | 1 | 0.0000200 |
| case 9b, centred only | −1.12 | 0.000264 | 606 287 | 264 | 0.000435 |

**Why floor mass had to go.** Read the two bolded cells. A legitimate `log(x + pc)` over Poisson(20)
counts and a z-scored matrix put *the same* share of their entries on their minimum — 0.000002,
equal rather than merely close. Dense counts have almost no structural zeros, so `log(x + pc)`
never attains `log(pc)` and there is no floor to find, while the matrix remains a perfectly
coherent log scale. No value of a share threshold separates those two rows, so this was never a
constant to retune. The false alarm I disclosed in round 1 at Poisson(5) was the visible edge of
it; Poisson(20) is the part that no threshold reaches. Pseudobulk-shaped data sits in that band.

**Why concentration works.** Every structural zero maps to exactly `log(pc)`, so a coherent log
matrix piles *all* of its negatives on one value whatever its density: 1.000000, 1.000000, 0.576774
down the legitimate rows. Centred data spreads them across the whole lower half: 0.0000200
z-scored, 0.000435 centred-only. The worst legitimate case above the count guard and the worst
centred one are a factor of 1300 apart, where floor mass left no gap at all.

**The three constants.**

- `_NEGATIVES_TO_JUDGE = 100`. Under a hundred negatives the ratio is arithmetic, not evidence:
  Poisson(20)'s single negative and case 8's five both give a ratio of 1.000000 that means
  nothing. Below it the check warns and says so.
- `_SPREAD_CONCENTRATION_MAX = 1e-3`, below which the negatives are spread and the matrix reads as
  centred: 2.3× above the worst measured centred case (0.000435).
- `_FLOOR_CONCENTRATION_MIN = 1e-2`, at or above which they are a coherent pseudocount floor:
  57.7× below the worst measured legitimate case (0.576774).

Between the two cut points both readings stay live and the verdict is a `warn`. Neither cut point
is near a measured case, and `test_the_cut_points_sit_clear_of_every_measured_case` pins both
margins so that a later change cannot quietly close one.

## Self-review findings

A fresh reviewer with no prior context was given the plan, the brief and the diff, and asked the
brief's question. All eleven findings are below; **all eleven accepted**, one of them only in part.

**Answer to the brief's question, before the fixes:** `representation.log_normalized` gave a
confident verdict about a matrix it had not measured (finding 1). The ordinary pipeline outputs it
called bugs were `sc.pp.scale(max_value=10)` and scale-then-subset-cells, both in
`representation.scaled` (findings 2 and 3). The headline direction — `raw_counts` catching the
double log, not `log_normalized` — held in all four storage modes and was sound on that axis.

1. **BLOCKER, fixed — a negative CV gave a confident `pass`.** `_cv` guarded only `mean == 0`. A
   negative mean gave a negative CV, which is below every threshold, so `cv > cv_max` could never
   be true, and base inference preferred whichever base scored *most* negative. Reachable from a
   convention the plan itself measured: inverting `log(x + pc)` recovers
   `target + n_genes · (pc − 1)`, which goes negative when `n_genes · (1 − pc)` exceeds the depth —
   ordinary for a small pseudocount over an unfiltered ~20 000-gene axis. The reviewer's probe: the
   full 20 000-gene matrix came back `pass, cv −0.0994`, and a 2000-gene subset of it `pass,
   cv −0.3928` while its true base-e dispersion was 0.0295, three times over the bound — exactly
   the gene-subset case the brief requires to warn. Fixed: `_cv` returns `None` unless the mean is
   finite and positive, and the `base is None` branch now separates `no_scale` (all rows zero),
   `negative_depth` (names the pseudocount cause and the recovered number) and `not_invertible`
   (overflow). Regression tests: `test_a_negative_recovered_depth_is_never_a_pass` (row sums −50 to
   −30.5, all four source kinds; now `warn, negative_depth, depth −40.2`) and
   `test_a_tiny_pseudocount_over_a_whole_gene_axis_is_not_called_constant` (`log(x + 1e-6)` over
   20 000 genes; `warn, depth −10 000`).
2. **BLOCKER, fixed — scanpy's own scaling recipe was a hard fail. Guess G4 confirmed; my earlier
   measurement of it as rejected was wrong.** My G4 test clipped standard-normal data at ±10, whose
   largest z-score is 2.67 — a no-op, so it asserted nothing. On real log-normalised data there is
   plenty to clip: a gene detected in a handful of 500 cells z-scores those cells past 20, so
   `sc.pp.scale(adata, max_value=10)` collapses that column's standard deviation. My own fixture
   reproduces the reviewer's numbers exactly: 23 of 200 features under-dispersed, `sd_min` 0.449,
   and the first version answered `fail`. Fixed: over-dispersion (`sd > 1 + tol`) still fails, since
   dividing by a standard deviation cannot produce it; under-dispersion warns and names
   `max_value=10` as the innocent cause, the way the CV warn names HVG selection. A nonzero
   constant feature still fails, through the off-centre test. New tests:
   `test_scanpy_style_clipping_warns_and_names_clipping_rather_than_failing`,
   `test_over_dispersion_is_still_a_hard_fail`, and the no-op case kept as an explicit control.
3. **SHOULD-FIX, fixed — an ordinary cell subset was a hard fail.** `sigmas / sqrt(n_obs)` is the
   right bound for *one* feature and was applied to 2000 at once, so about
   `2000 · erfc(3/√2)` = 5.4 exceed it by luck on any train/test split or QC pass of correctly
   scaled data. The reviewer measured `fail, n_off_centre=1` at 1000 cells and `n_off_centre=4` at
   500. Fixed with two tiers: beyond half a standard deviation fails on its own at any n; between
   the two bounds it fails only when the count exceeds `λ + 3√λ` for that `λ`, and otherwise warns
   naming the subset. `math.erfc`, so no new dependency. Measured after the fix on 4000 × 2000
   scaled data: whole `pass`, 1000 cells `pass`, 400 cells `warn` with 2 marginal features against
   12.4 tolerated. New tests: `test_subsetting_cells_after_scaling_is_not_a_hard_failure`,
   `test_a_gross_displacement_fails_however_many_features_there_are`.
4. **SHOULD-FIX, accepted in part — `value_max` on realistic data.** The reviewer is right that on
   a realistic counts matrix `value_max` *is* what separates the kinds, contradicting requirement 6
   and my own test name, and right that a message reading "the scale was not judged further"
   alongside a `fail` broke the plan's governing rule. Rejected the proposed softening to `warn`:
   there is no innocent cause for a log-scale value above 50. Fixed what was genuinely wrong — the
   overflow gate moved into base inference (decision 6), the ordering now measures the CV first,
   and the failure message carries it. The requirement-6 conflict is a deviation and a question for
   the planner, not something to paper over.
5. **SHOULD-FIX, fixed — a degenerate matrix returned `pass`.** With no genes, `raw_counts`
   answered `pass "0 entries are whole and non-negative"` and `scaled` `pass "there are no
   features to judge"`. Fixed centrally: a matrix with no cells or no genes gets a `warn` with
   `reason: "nothing_examined"` pointing at `integrity.shape_nonempty`, without the measurement
   running at all. New test over all three checks × both shapes.
6. **SHOULD-FIX, fixed — the multi-chunk path never ran.** Every fixture here is one chunk at the
   64 MiB target (8388 rows at 2000 float32 columns), and the old chunk test asserted
   `n_chunks == 1` and then compared against a hand-rolled reimplementation, so the real walk was
   never chunked in this suite. Both walking statistics now take `rows`, mirroring `matrix.py`, and
   the test compares 72 chunks of 7 rows against the single chunk — bit-identical row sums and an
   identical fractional count — and then against an independent reimplementation at 13 rows.
7. **NIT, fixed — `_stored_values` docstring and dtype.** "Only stored values are returned" was
   false for a dense block; and casting to float64 doubled a float32 chunk at the chunk target for
   no gain, since `rint` and `isfinite` are exact in float32. Docstring corrected, cast dropped.
   The reviewer independently verified the `.data` justification in all four modes.
8. **NIT, fixed — the mutation test was vacuous for the two backed kinds**, comparing an in-memory
   array that is no longer the matrix under test. It now hashes the written `.h5ad` before and
   after, and asserts a backed kind actually wrote one.
9. **NIT, fixed — three tautological assertions.** The fractional fraction restated the check's own
   division (now counted independently from the fixture); the integer-dtype assertion restated the
   early return (now compares it against the same values walked as float64); and the base-score
   assertion restated `min` (now asserts every other base scores strictly worse, so inference is
   decisive rather than a tie the candidate order broke).
10. **NIT, fixed — coverage gaps.** The doubly-logged division-of-labour test, the NaN test and the
    declared-base test now run over all four source kinds; the missing-layer case is covered for
    `check_log_normalized`; `max_zero_fraction` is now exercised at and just under its bound.
11. **NIT, passed to the planner** — the CV warn tells the user to pin the id under `severity:`,
    which is only true once the planner registers it. See below.

### Fix round — F1, found by the planner

**A negative value stopped `log_normalized` returning `pass`.** The planner's case 8 — a correct
`log1p(CP10K)` with five entries set to −0.5 — returned `pass`, naming a row-sum CV of 0.003403.
Five impossible values in 600 000 do not move a row-sum CV, so the check gave a confident verdict
about a matrix holding values a log scale cannot hold. `raw_counts` already judged the same matrix
correctly; the mechanism existed and was simply not applied here. This is the same class as
reviewer finding 1 — a statistic that cannot see the defect, reported as if it had looked.

The fix is not a blanket fail on negatives. `log(x + pc)` legitimately produces them, and treating
every negative as impossible hard-codes `pc = 1` — the assumed-convention error this package
refuses. `_measure_log_normalized` now takes `view.extrema()` rather than `view.max()`, and when
the minimum is negative, `_negative_profile()` walks the matrix once more, counting both the
entries at the minimum and the negatives overall.

**Round 1 discriminated on the floor's share of the matrix, and that was wrong.** The planner
measured it against legitimate data at several densities and found it hard-fails real files: see
the measurement above, where a legitimate `log(x + pc)` over Poisson(20) and a z-scored matrix give
*the same* floor share to six decimal places. That is not a threshold to retune, so round 2
replaced the statistic with how concentrated the negatives are — all on one value, or spread —
which is what a pseudocount scheme actually guarantees at any density.

The verdict, on `at_min / negatives`:

- **under 100 negatives** → **`warn`**: too few for the ratio to mean anything (case 8's five and
  Poisson(20)'s one both give 1.000000). Neither passes, neither is hard-failed.
- **at or above `_FLOOR_CONCENTRATION_MIN`** → a coherent pseudocount floor; today's path is kept,
  so 5a and `log(CP10K + 0.5)` hold their verdicts.
- **at or below `_SPREAD_CONCENTRATION_MAX`** → **`fail`**, naming centred or scaled data.
- **in between** → **`warn`**, naming both readings.

So no-floor negatives never return `pass` and never return a confident `fail` on evidence that
cannot support one. Counting stored values is exact for both numbers even on a sparse matrix — an
unstored entry is a true zero, so it is neither negative nor at a negative minimum — so one walk
suffices, no obstacle arose, and the planner's `warn`-only-fallback escape hatch was not needed for
a measurement reason. The verdict sits *after* base inference and after the `value_max` clause, so
its record carries `row_sum_cv`, `base_scores`, `min`, `max`, `n_at_floor`, `floor_share`,
`n_negative` and `floor_concentration` whichever way it reports — reviewer finding 4's lesson,
never a verdict with nothing measured behind it.

This also fixes the planner's case 9 as a side effect, which was the more serious half: z-scored
data declared `log_normalized` — a real pipeline mix-up, not a synthetic one — used to come back
`warn` blaming "gene subsetting (HVG selection)", the wrong cause named confidently. It is now a
fail naming centred or scaled data. Per the planner's second point, the HVG sentence is now
attached only where it is plausible, i.e. a non-negative matrix; where a floor is present the
message names the floor's own shift instead. The planner's 5b and 5d, which wrongly carried it,
are non-negative and keep it correctly — it was always right for them.

Verified end to end on the planner's five named cases:

| case | verdict | detail |
| --- | --- | --- |
| 8 — `log1p(CP10K)`, five −0.5 | `warn` | `negatives_too_few`, 5 negatives — see below |
| 9 — z-scored declared `log_normalized` | `fail` | `negatives_spread`, 0.0000200; no HVG sentence |
| 9b — centred only, variances left | `fail` | `negatives_spread`, 0.000435 |
| 5a — `log(CP10K + 0.01)`, 20 000 genes | `warn` | `negative_depth`, concentration 0.922 |
| 1b — the plan's counts fixture | `warn` | `row_sum_cv_exceeded`, min 0.0, clause never fires |
| 3 — counts with max 82 | `fail` | `value_max_exceeded`, message unchanged |

and `log(CP10K + 0.5)` still passes at concentration 1.000000, recovered depth 9000, while
legitimate `log(CP10K + 0.01)` passes at Poisson(0.4), Poisson(2) and Poisson(5) — the last of
which round 1 hard-failed.

**Case 8 dropping from `fail` to `warn` is the intended loss**, and the planner called it: five
stray values in a clean log matrix and one honest negative in a dense one are the same
measurement. Under-calling case 8 is the price of never hard-failing a real file, and it is the
right way round.

Two of my own test expectations were wrong on the first run and neither was a code fault: a `pass`
record has no `reason` key, and subsetting genes *after* re-normalising renormalises the subset,
which puts the row sums back and was the wrong fixture for a CV breach.

## For the planner

Items 1, 2, 4 and 5 of the original list are settled — registration, requirement 6 (amended to
accept the `value_max` fail, code unchanged), where `KINDS` lives, and `docs/progress.md` are all
the planner's, confirmed in the F1 round. Two things are still open, plus one new one.

1. **The three negative-value constants are module constants, not contract keys** —
   `_NEGATIVES_TO_JUDGE`, `_SPREAD_CONCENTRATION_MAX`, `_FLOOR_CONCENTRATION_MIN`. `contract.py`
   whitelists exactly `base`, `target`, `row_sum_cv_max` and `value_max` under `log_normalized` and
   rejects anything else, and it is on my forbidden list. You have accepted leaving them
   un-tunable for v1 and I agree: the two cut points sit 2.3× and 57.7× clear of the nearest
   measured case, and a user who needs them loosened almost certainly has centred data they have
   mislabelled. Recorded here only so the decision is findable.
2. **A public values API in `matrix`.** `_stored_values` here duplicates the private
   `MatrixView._chunk_values`, and `_fractional_count` is a statistic `matrix.py` does not offer. A
   public `block_values()` (or a `fractional_count()` alongside `nonfinite_count()`) would stop the
   next check repeating it. I do not own `matrix.py`, so this is a request.
3. **`contract.py` does not validate the kind vocabulary.** An unrecognised kind is reported in the
   skip message by each check (tested), but a typo like `log_normalised` is accepted by the parser
   and then silently matches no check. Validating the vocabulary at parse time, where an unknown
   contract key is already an error, would be the house rule applied consistently — and is where
   `KINDS` would move if you want it there.

## Risks

- **The gross-displacement bound of half a standard deviation is a judgement, not a measurement.**
  It is the one number here not taken from the plan's table. It separates the cases I probed
  cleanly (0.6 fails, a 400-cell subset's ~0.05 does not), but a dataset between the two would land
  in the chance-count tier, where the verdict depends on how many features are off rather than how
  far. If that proves wrong in stage 3, it is one constant and one clause.
- **Base inference narrows the gap a gene subset opens.** On the HVG fixture the base-e score is
  0.0943 as the plan says, but inference then finds base 2 at 0.0876 and reports that. The warn
  still fires at the 0.01 default, but a user raising `row_sum_cv_max` buys less headroom than the
  plan's table suggests. Both numbers are asserted in the test.
- **The negative-value clause no longer has a false fail, but it has a blind spot.** Round 1's
  false fail on dense `log(x + pc)` data is gone — the concentration test passes Poisson(5) and
  warns rather than fails on Poisson(20). What is left is the other side: a matrix with fewer than
  100 negatives gets a `warn` whether those negatives are honest or corrupt, because the two are
  the same measurement at that count (case 8 is exactly this). A file with a small number of
  genuinely impossible values therefore reports as uncertain rather than broken. That is the
  deliberate trade; the alternative hard-fails real files.
- **`_NEGATIVES_TO_JUDGE = 100` is an absolute count, not a share.** On a very small matrix — a few
  hundred entries — a hundred negatives is a large fraction of the data, so the guard is
  effectively "almost any negative warns" there. That is the safe direction, but it means the
  clause is near-inert on toy matrices. A share-based guard would behave better and needs a
  measurement on small files that I have not made.
- **`log_normalized` leans on a convention.** Row-sum constancy is the signal; any pipeline that
  does not normalise to a common depth will warn. The message says so and the id can be
  re-severitied, but on an unusual pipeline this is the check most likely to be noise.

## Blocked

Nothing.
