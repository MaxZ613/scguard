# Stage 5c report: the axis-dependent diff checks consult the orientation reading

Brief: [stage5-orientation-entitlement.md](stage5-orientation-entitlement.md). Branch
`stage5-entitlement`, worktree `.worktrees/stage5-entitle`, uncommitted.

## For the user

- Comparing two data files, the tool first works out which way round each one stores its rows and
  columns. Until now, if it could not tell, or decided they were stored backwards, it said so in
  one line and then went on printing confident verdicts about "cells" and "genes" anyway.
- Three of those verdicts are now held back. They still report the number they measured, but as a
  caution rather than a pass, and the line says the number may be about the other axis.
- Two others still pass. They were checked, by measurement and by reading the code, to compare
  exactly the same things whichever way round a file is stored, so holding them back would have
  been a false alarm rather than caution.
- A run on normal, right-way-up files is unchanged, word for word. That was the thing most likely
  to break, and it is checked directly by pinning the old wording in the tests.
- It works: the whole test suite passes, 1011 tests, nothing failing, nothing skipped.
- Worth your judgment: when the tool merely *cannot tell* which way round the files are, nothing
  fails, so the run still ends with the success code even though five lines are cautions. A build
  that only looks at that code reads it as fine. The fix is one flag (`--strict`), which is now
  documented, but whether that should be the default is a call for you, not me.
- To try by hand: run the tool over any pair of files and look at the summary; then run it over a
  pair whose rows and columns are swapped and see the three cautions, the one failure, and the two
  passes that stay.

## Progress

Done. Implemented, reviewed by a fresh reviewer, review findings applied, suite green, lint clean.
`docs/progress.md` moved to `reviewing`.

## Files changed

| File | What |
|---|---|
| `src/scguard/checks/diff.py` | the entitlement gate, the shared pair reading, the shortened `pass` message |
| `tests/test_diff.py` | 3 tests whose premise this step changes, 14 new ones |
| `README.md` | the `diff.orientation_plausible` `pass` line in the two example blocks (shortened message) |
| `docs/progress.md` | `state: building` -> `state: reviewing` |

`src/scguard/checks/integrity.py` and `tests/test_integrity.py` are **untouched**, which is the
strongest available form of "`integrity.orientation_plausible`'s status for every input must not
change": there is no code path that could have changed it. `git diff --stat` names four files and
neither of those two is among them.

## What the change is

1. `run_diff_checks` reads the pair's orientation **once** (`_read_pair_orientation`) and hands the
   same `_PairOrientation` to every check marked `@_reads_orientation`. A check called on its own
   reads it lazily, at the one point it needs it, so a `skipped` verdict still costs nothing and a
   consumer calling one check directly gets the same record the CLI prints (tested both ways).
2. `diff.cell_retention`, `diff.gene_retention` and `diff.counts_conserved` convert their **`pass`
   and only their `pass`** into a `warn` when the pair is not established, keeping the number, the
   id and every existing `details` key, and adding `details["reason"] == "orientation_unestablished"`
   plus `details["orientation_reason"]` (`both_transposed`, `both_unestablished`, `pre_transposed`,
   ...) so a consumer can tell a transposed pair from an unreadable one without parsing prose.
   `UNESTABLISHED_REASON` is exported and documented as a consumer surface, append-only like the ids.
3. `diff.density` and `diff.protected_layers` deliberately do not consult the reading; each says so
   in its docstring, with the measurement behind the claim.
4. The orientation check's `pass` message is now one clause (`both files read as stored cells x
   genes ...; --json carries the per-axis evidence`), down from ~400 characters. The evidence is
   unchanged in `details`.

## Decisions made

1. **Only the `pass` path converts.** `fail`, `skipped` and pre-existing `warn` paths are untouched.
   A `fail` is already not green and a second cause on top would duplicate the orientation check's
   own fail; a `skipped` measured nothing.
2. **The gate is the pair's `status is PASS`, not a particular reason code.** This is what keeps the
   pseudobulk case passing: its post side reads `var_is_genes_obs_unknown` (donor ids in `obs`,
   genes in `var`), which is a `pass` on `var` alone. Tested as the brief asked.
3. **An unreadable pair is treated exactly like a transposed one** by the three checks -- one
   reason code for both, the cause in `orientation_reason`. The consumer's question is the same
   either way: is this number about the axis it names?
4. **The reading is plumbed by a function-attribute marker**, not signature inspection, because
   `run_diff_checks` also accepts a caller's own `checks` sequence of plain three-argument callables.
5. **`integrity._orientation_message` was not shortened.** The brief's parenthetical assumed it is
   shared by both commands; it is not. The diff message was built inline in `_orientation_verdict`,
   and what the two genuinely share is `orientation_evidence_phrase`. Leaving integrity alone is
   also what makes decision-free the requirement that its status never change. The reviewer
   confirmed this independently.
6. **The README's two diff blocks were re-pasted** -- the brief said to do so only if the upright
   examples changed, and to explain it if they did. They changed in exactly one line each, the
   `diff.orientation_plausible` `pass` message, which is the shortening the brief itself asked for.
   The other five lines in both blocks are character for character what they were. Not a regression.
7. **A pass no longer reads `.shape`.** The shortened `pass` returns before the evidence clauses are
   rendered, so a file whose labels read as cells x genes but whose `.shape` raises now passes
   instead of coming back `warn internal_error`. Accepted as an improvement -- the shape was never
   evidence, and the old message said so in its own text -- and pinned by a test in both directions.
8. **`docs/progress.md` edited** (one word) rather than left to the planner: the house rule in
   `CLAUDE.md` is explicit that the block moves when a step moves to review, and the block's
   `step_id` is this step's.

## Deviations

- Three existing tests changed premise and were edited, not deleted:
  `test_a_consistently_transposed_pair_no_longer_comes_back_green` (two retention verdicts
  `PASS` -> `WARN`, every number assertion kept and reason codes added),
  `test_the_transposed_pair_fails_through_the_real_cli` (`1 failed, 0 warned, 4 passed` ->
  `1 failed, 2 warned, 2 passed`), and `test_a_raising_shape_is_a_record_too_and_not_an_escape`
  (rebased on a `cryptic` pair so it still exercises the path that renders evidence; the pass case
  it used to cover is now its own test, decision 7).
- `test_a_user_can_pin_the_new_id_to_a_severity`'s docstring said pinning the orientation check
  "hands back exactly the run this check was added to stop". It no longer does, and the docstring
  and assertions were corrected rather than left to read as a promise the code stopped keeping.

## Test summary

- **Full suite through the dashboard queue (`--cores 2`), exit 0: 1011 tests, 0 failed, 0 skipped**,
  1 pre-existing `UserWarning` from `tests/test_cli.py` about non-unique obs names. Run twice: once
  before the review fixes and once after. The repo's `-q` plus the queue's `-q` suppresses the tally
  line, so the count comes from `pytest tests --collect-only -q` (1011, matching 999 at the end of
  stage 5b plus the 12 tests this step adds net). `.mc/test-runs.jsonl` recorded nothing for these
  runs: the recorder prints `not recording this run: linked git worktree`, by design.
- Targeted: `tests/test_diff.py tests/test_integrity.py` -> 309 passed.
- `ruff check .` -> `All checks passed!`; `ruff format --check .` -> `55 files already formatted`.
- Not run: the pinned-library leg (`pandas 2.3.3` / `anndata 0.12.19` / `scipy 1.17.1`). `CLAUDE.md`
  places it before a merge to `main`, which is the planner's step, and this change touches no
  library-version-sensitive code.

## Self-review

One fresh reviewer, no prior context, asked the brief's two questions. Both answered with evidence
it gathered itself (a probe script over nine kinds of layer damage, and a run of the suite with the
column-sum reduction deliberately neutered).

**(a) Does a `warn` still let a careless consumer treat the run as usable?** Partly yes, and it
named the case precisely: on a pair that merely cannot be *read*, the run is `0 failed, 5 warned,
0 passed, 1 skipped` and **exit 0**, so a job gating on `$?` or on `counts.fail == 0` still reads it
as green. That is the brief's explicit ruling (a `warn`, never a `fail`) and no exit code regressed
-- `--strict` already promoted the orientation warn to a fail before this step. Accepted as a
finding about documentation, not behaviour: see open question 1.

**(b) Is the invariance claim true for `density` and `protected_layers`?** Yes, for verdict *and*
sensitivity, and the reviewer measured it rather than taking the planner's word: nine damages
(count moved within a row, within a column, a closed `+1 -1 / -1 +1` square, a NaN, a zeroed row, a
zeroed column, `log1p`, two rows swapped, untouched) each produce the same verdict upright and
transposed. The reason is structural: `_values_agree` compares `count_nonzero` and `extrema`
(invariant) and **both** margins, row sums and column sums (which trade places), so transposition
permutes the set it compares rather than shrinking it. One honest caveat it found: the two margins
are not computed by the same code path -- row sums accumulate exactly in float64, column sums are
recovered as `mean * n` -- so transposition does move a given margin between an exact and an
approximate reading, at ~2.2e-16 relative against a `VALUE_RTOL` of 1e-9. Six orders of magnitude of
headroom; cannot flip a verdict; now stated in the docstring instead of the flat "compares the same
entries either way round".

Findings and what became of them:

| # | Finding | Outcome |
|---|---|---|
| 1 (must) | `ruff format --check` failed: the appended test block was LF in a CRLF file | **Fixed.** Normalised; format and lint both clean. My mid-work lint predated the append -- the gate was run again at the end, which is what caught it |
| 2 (should) | A docstring pointed at `stage5-orientation-entitlement-report.md`, which did not exist | **Fixed by writing this file**, which carries the note it points at (open question 1) |
| 3 (should) | `docs/progress.md` still said `building` | **Fixed** (decision 8) |
| 4 (should) | `test_the_two_invariant_checks_keep_their_numbers_either_way_round` claimed to guard the both-margins property and did not; and the numbers swap rather than keep | **Fixed.** Renamed to `..._reach_the_same_verdict_either_way_round`, docstring corrected to credit the pre-existing `test_a_rearrangement_that_moves_a_gene_total_is_caught` as the real guard, and the swap is now asserted as a swap (`n_rows_compared` upright == `n_columns_compared` flipped, and back) |
| 5 (optional) | `_unestablished_phrase` said "both files do not read as stored cells x genes" where the orientation check says "neither file reads as" | **Fixed.** One phrasing for one state |
| 6 (optional) | `check_protected_layers`' docstring overstated "byte-identical" (true of status and message, not of `details`) | **Fixed**, with the reductions named |
| 7 (optional) | The pair reading sits in `run_diff_checks`, outside the `try` it used to live in; an unexpected status would yield **zero** records | **Fixed.** Wrapped, with `_unreadable_pair` degrading to the same `warn` one unreadable side produces, and a test that forces it |
| 8 (optional) | `test_a_skipped_run_pays_for_no_reading_it_does_not_report` asserts two readings, not none | **Fixed.** Renamed and the docstring says what the two are for |
| extra | A contract already pinning `severity: {diff.gene_retention: fail}` now exits 1 on a merely-unreadable pair (a pinned `fail` promotes the new `warn`) | **Accepted as intended, and pinned by its own test** so it is documented rather than discovered. Named here as a compatibility-surface change |

Nothing was rejected. The reviewer also confirmed independently: no new or renamed ids,
`SCHEMA_VERSION` untouched, no `PASS` path left ungated, nothing mutates either file, and the
README's re-pasted lines match what the code emits.

## Open questions, for the planner

1. **Exit 0 on a pair whose orientation cannot be read.** Five warns, no fail, exit 0 -- documented
   now in `check_orientation_plausible`'s docstring, with `--strict` named as the lever.
   Recommendation: leave the default as it is (no evidence is not evidence of fault, and promoting
   it would make an unlabelled-but-correct file fail), but say so in the README where `--strict` is
   introduced, so a CI author chooses rather than discovers. A README sentence is not in this step's
   scope, so it is left for you.
2. **The README documents none of this.** Every example block in it is an upright pass, so nothing
   in it is false, but a reader of the README cannot learn that three checks stand down. One short
   subsection under the `diff` examples would fix it. Recommendation: do it in the stage 5
   documentation pass rather than here, where it would be the only prose change in a code step.
3. **`counts_conserved` on a transposed pair is `skipped`, not warned**, because `adata.T` moves
   `obs` columns to `var` and the declared `obs_aggregated_by` key is then absent. That is correct
   -- a check that did not run must not warn about axes it never read -- but it means the
   transposed-pair story in the tests is told by the *unreadable* aggregating pair instead.
   Recommendation: no change. Noted so nobody reads the test layout as an oversight.

## Risks

- **Low.** The entitlement gate sits at one point in each of three functions, on the `pass` return
  only, and an upright run is pinned word for word in two golden tests (filtering and aggregating).
- The orientation `pass` message changed, which is a user-visible string. Anything matching on its
  old text breaks -- but it is one release old (stage 5b) and `details` is the documented surface.
- `_unreadable_pair` is a path nothing in production is expected to reach; it exists so that no
  input can make the run produce zero records, and it is exercised by a test that forces it.
