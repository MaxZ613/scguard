# Stage 5 — `diff.orientation_plausible` — implementer's report

Brief: [stage5-diff-orientation.md](stage5-diff-orientation.md). Branch `stage5-orientation`,
worktree `.worktrees/stage5-orient`, base `4b08764` confirmed an ancestor of HEAD `b66b894`.
**Nothing is committed** — the planner commits.

---

## For the user

```
WHAT CHANGED
  `scguard diff` now checks that both files are stored cells-by-genes before it
  trusts its own numbers. It did not before, and that was a real hole: on a pair
  of files written the other way round, all four of its applicable checks came
  back green and the command exited 0 — on a step that had actually thrown away
  two thirds of the cells.

DOES IT WORK
  On that exact pair, built synthetically: before, exit 0, "cell retention
  1.0000". Now, exit 1, naming both files and saying to transpose them. On the
  same pair the right way up, the verdicts are unchanged and the real loss is
  caught, as it was before. 999 tests pass; lint is clean.

WHAT NEEDS YOUR JUDGMENT
  The new check reports the problem but does not stop the other five checks from
  printing their wrong numbers alongside it. Closing that means four existing
  checks saying "warn" where they now say "pass". That changes behaviour people
  may already filter on, so I left it for you. It is the first open question.

TO TRY BY HAND
  Write any .h5ad pair, transpose both with adata.T, and run `scguard diff` on
  each version. Exit 0 before the change, exit 1 after.
```

---

## Progress

Done. Implemented, tested, self-reviewed by a fresh reviewer, one fix round applied.
`docs/progress.md` is out of scope per the brief — the planner owns that block.

## Files changed

| File | Change |
| --- | --- |
| `src/scguard/checks/integrity.py` | The lift: `_evidence_phrase` → public `orientation_evidence_phrase`, new `OrientationReading` NamedTuple and `read_orientation()`, and `check_orientation_plausible` now delegates to it. Reported behaviour unchanged. |
| `src/scguard/checks/diff.py` | New check `diff.orientation_plausible` (id, phrases, `_side_*` helpers, `check_orientation_plausible` + `_orientation_verdict`), registered in `DIFF_CHECK_IDS` (appended) and `DIFF_CHECKS` (run first). Module docstring rewritten. |
| `tests/test_diff.py` | 17 new tests; 6 existing tests updated for a premise that genuinely changed (see Deviations). |
| `tests/test_integrity.py` | 5 new tests (2 functions, one parametrized ×4) pinning the lift's seam. Purely additive — 42 insertions, 0 deletions. |

`src/scguard/checks/__init__.py` needed **no** change: `CHECK_IDS = CHECK_COMMAND_IDS + diff.DIFF_CHECK_IDS`
picks the id up on its own, and `run_diff_checks`'s completeness guard covers it. `CHECK_IDS` is now 19.

## Decisions made

1. **Ungated by the contract.** The other five diff checks are gated on a `diff:` key and are
   `skipped` without one. This one always runs. There is no number for the user to choose, nothing
   a contract can say makes a transposed pair comparable, and a key would be a precondition the user
   must remember to switch on — the same silent-pass shape the check exists to remove. It reads no
   matrix, so always running it costs nothing. Reasoning is in the docstring, as the brief asked.
2. **The id is appended at the end of `DIFF_CHECK_IDS`**, which is the only operation an append-only
   surface permits. `DIFF_CHECKS` is execution order, not a surface, so there it runs *first* — the
   cheap check before the two that touch every retained entry.
3. **The verdict is the worse of the two sides.** A comparison is no more trustworthy than its least
   trustworthy side. `fail` beats `warn` beats `pass`.
4. **An unreadable side is `warn`, never `pass`**, matching `integrity.orientation_plausible`. A pair
   is not grounds to soften it: two unreadable files are two unestablished preconditions.
5. **A `warn` gets different advice from a `fail`.** Nothing established that an unreadable file is
   transposed, so "transpose it" there would be the confident wrong instruction this package exists
   to catch.

## Deviations from the brief

**The brief's "the existing 104 `tests/test_diff.py` tests still pass unchanged" could not hold,
and should not have.** A check that always runs adds a verdict to every `diff` run, so six of those
104 asserted a premise that is no longer true. All 104 pass; six were edited, none weakened:

| Test | Was | Now |
| --- | --- | --- |
| `test_no_diff_section_skips_every_check_with_reasons` | all five `skipped` | the five gated ones `skipped`, **plus** the new id asserted `PASS` |
| `test_an_empty_diff_section_skips_each_check_by_key` | same | same |
| `test_a_qc_filter_passes_every_check_that_applies` | `[PASS] * 4` | `[PASS] * 5` |
| `test_each_check_gives_the_same_record_alone_as_in_the_runner` | five callables | six |
| CLI tally at former line 949 | `passed=4` | `passed=5` |
| CLI tally at former line 1206 | `passed=2` | `passed=3` |

The two skip tests kept their assertion and *gained* one (`status_of(results, ORIENTATION) is PASS`)
rather than dropping the new id from the set — the honest form of this edit, and the reviewer agreed.
The tally helper `diff_summary_line` is designed to speak up exactly when a verdict moves, so
`passed=4 → 5` is the response it was built for, not a fudge. A new shared helper `gated()` carries
the reasoning for why "an absent key is `skipped`" is a statement about five checks and not six.

The only alternative that keeps all 104 byte-identical is putting the check behind its own contract
key, which the brief steers against for the right reason.

**Second deviation: the full suite ran twice, not once.** The brief's budget says each check once. The
first full run was green, then the fix round changed source materially, so the first run no longer
described the code. Running it again was cheaper than reporting a stale green.

## Test summary

* **Full suite: 999 passed, 0 failed, 0 skipped**, through the dashboard's test queue at `--cores 2`,
  the line written exactly as `CLAUDE.md` gives it.
* `tests/test_diff.py` + `tests/test_integrity.py` targeted: **295 passed** (121 + 174). The 999 is
  those 295 plus 704 elsewhere, which is how it was checked. `tests/test_diff.py` holds 104
  pre-existing collected tests and **17 new** ones.
* `ruff check .` and `ruff format --check .`: **both clean** (52 files).
* Pinned-library leg: **not run.** It belongs before a merge to `main`, which is the planner's step.

### Before and after, through the real CLI

Synthetic pair in a temp dir: pre 300 cells × 2000 genes over 10 donors with a `counts` layer; post
the first 100 cells. A real QC filter that kept a third of the cells. Both files then `adata.T`.
Contract: `min_cell_retention 0.5`, `min_gene_retention 0.1`, `protected_layers [counts]`,
`max_density_drop 0.2`. The "before" CLI is HEAD's own source, exported with `git archive` and run
from the worktree venv — the main checkout was not touched.

**Before — transposed pair — `exit 0`:**

```
  PASS  diff.cell_retention    cell retention 1.0000 (2000 of 2000 pre.obs_names) is at or above `diff.min_cell_retention` 0.5000
  SKIP  diff.counts_conserved  `diff.obs_aggregated_by` is not declared in the contract
  PASS  diff.density           density 0.2739 -> 0.2739 (+0.0000) over the 2000 x 100 intersection of retained ids
  PASS  diff.gene_retention    gene retention 0.3333 (100 of 300 pre.var_names) is at or above `diff.min_gene_retention` 0.1000
  PASS  diff.protected_layers  1 protected layer(s) unchanged in value: counts

  0 failed, 0 warned, 4 passed, 1 skipped
```

**After — same pair, same contract — `exit 1`:**

```
  FAIL  diff.orientation_plausible  neither file reads as stored cells x genes, so any verdict in this
  run about the cell axis is about the gene axis and the other way round: pre is stored genes x cells
  -- its obs carries gene identifiers and its var cell ones (obs: 500 of 500 `gene_`/`feature_`-prefixed;
  var: 300 of 300 `cell_`/`barcode_`-prefixed; shape 2000 x 300, not used as evidence); post is stored
  genes x cells -- ... (shape 2000 x 100, not used as evidence); transpose them (`adata.T`) before
  writing, or run `scguard check` on each file first

  1 failed, 0 warned, 4 passed, 1 skipped
```

**Control — the same pair the right way up — `exit 1` before and after**, with the five existing
verdicts byte-identical between the two versions and the real damage caught where it belongs:
`FAIL diff.cell_retention — cell retention 0.3333 ... below min_cell_retention 0.5000`, and the new
`PASS diff.orientation_plausible`. The change adds a verdict; it alters none.

(The `500 of 500` in the evidence is `MAX_SAMPLED_LABELS`, not a count of genes — a 2000-gene axis
is sampled at 500 evenly spaced labels.)

## Self-review findings

One fresh reviewer, given the diff and the brief's question verbatim: *does the new check establish
the precondition the other four need, or only something adjacent to it?* Its answer was
**"adjacent only"** — not because the heuristic is weak, but because the change reports the
precondition without enforcing it. Eight findings:

| # | Finding | Disposition |
| --- | --- | --- |
| 1 | The precondition is reported, never enforced: on a transposed pair `diff.cell_retention` still prints `PASS 1.0000` beside the failure, and `plan.md` says a check establishes its precondition *before it reports a verdict*. | **Escalated, not fixed** — open question 1. Docstring now names the gap. |
| 2 | My own test's docstring recommended `severity: {diff.orientation_plausible: warn}` to teams whose files are stored the other way round — which hands back exit 0 and the original bug. | **Fixed.** Test kept (the id must be pinnable); its docstring now says plainly that pinning this one down restores the run the check was added to stop. |
| 3 | The module docstring and the headline test over-claimed: "all five come back green … nothing was checked". `diff.density` and `diff.protected_layers` are *invariant* under a consistent transposition, so two of those greens were true. | **Fixed**, after measuring it myself: density 0.2739 → 0.2739 identically both ways. The accurate claim is narrower and still damning — the two retention numbers swap axes. The test now asserts the invariant numbers as true. |
| 4 | `integrity.check_orientation: false` silences the per-file check but not this one, from one contract. | **Documented, escalated** — open question 2. |
| 5 | The fail message asserted "every other verdict in this run compares the wrong axis", which is false when there is no `diff:` section and all five are `skipped`. | **Fixed** — verified by running it. Message now says "any verdict in this run about the cell axis is about the gene axis and the other way round", true in every configuration. New test pins it. |
| 6 | `_side_clause` read `.shape` outside the guard, so a file raising there escaped the check entirely — CLI exit 2, no record for the id. | **Fixed.** Body split into `_orientation_verdict` under one `try`. New test. |
| 7 | `conflicting_evidence` was reported as `..._unreadable`; contradictory evidence is readable, just contradictory. Reason codes are easier to settle now than later. | **Fixed** — `unestablished` replaces `unreadable`. The `fail` headline likewise no longer asserts "stored genes x cells" for the one-axis readings; each side's clause says which it was. |
| 8 | The free check ran last, after the two that touch every retained entry. | **Fixed** — first in `DIFF_CHECKS`; `DIFF_CHECK_IDS` keeps the append. |

It also confirmed, independently: `integrity.orientation_plausible`'s behaviour is unchanged and its
tests are purely additive; the six edited tests were edited honestly; and no new test is vacuous.

**One vacuous test I caught myself before the review**, worth recording as an anndata wrinkle: a test
that booby-trapped `adata._X` to prove the check reads no matrix passed *without arming the trap* —
**anndata 0.14 does not keep the matrix in `_X`.** It is now a plain stand-in object whose `X`
property raises, which the reviewer verified is a live trap.

## For the planner

**Open question 1 — do the other five checks consult the reading themselves?** My recommendation:
**yes, in a follow-up step, not here.**

The reviewer is right that `plan.md`'s rule is not yet met: a CI job filtering on
`diff.cell_retention` still reads green on a pair the tool has just declared unmeasurable. It also
points out that `plan.md:425-431` fixes the duplicated-group-row residue — the same shape of finding
— by making the *existing* check `warn`, with no new id, so the brief's framing of "new id vs.
silently redefining the four" was a false dichotomy. Converting an unentitled `pass` into a `warn`
that still carries its measured number does not change what a `diff.cell_retention` **fail** means.

I did not do it, because it changes what five existing ids report and the brief named the new-id
decision as yours. It is also larger than it looks: `_check_retention` and `check_counts_conserved`
would each need a `warn` path with a new reason code, and every test asserting those ids on an
odd-orientation fixture would move. Worth its own brief.

**Open question 2 — `integrity.check_orientation: false`.** One contract, two commands:
`scguard check` honours that key and exits 0; `scguard diff` on the same files and contract hard-fails.
My recommendation: **leave it as is and keep the documented asymmetry** — it is an `integrity:` key
switching off a verdict about one file, not the ground the next five verdicts stand on, and a user
who means to silence this one has `severity:`. The docstring now says so. Your call if you disagree;
honouring it would mean a `skipped` with `reason="not_required"`.

**Open question 3 — the pinned-library leg.** Not run; it belongs before your merge to `main`.

## Risks

* The `severity:` escape hatch is a loaded foot-gun until open question 1 is settled: one contract
  line turns the new `fail` into a `warn` and returns exit 0 with the wrong numbers. Documented in
  the check's docstring and in the test, but documentation is the only guard today.
* The orientation heuristic's recorded residue is inherited whole: a guide-capture matrix stored
  features × cells passes confidently, because 20-nt protospacers read as barcodes. That is
  `plan.md`'s known limit, not new here, and the docstring says so.
* `pseudobulk` fixtures (`donor_0 …`) read as `('unknown', 'genes')` → `PASS var_is_genes_obs_unknown`.
  Sound (if `var` is the gene axis, `obs` is the other one), but it means aggregated files lean on the
  weakest of the three passing readings.
