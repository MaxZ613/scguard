# Stage 3 — split hygiene — builder report

## For the user

- The split checks are written and working: scguard can now tell you whether your train/test
  split is really a split, and whether any donor has cells on both sides of it.
- Real numbers: 102 tests for these three checks, all passing; the project's whole suite is 615
  tests and all green; both linters clean.
- The one bug this stage existed to prevent is pinned by tests. A split column that went through
  a spreadsheet and came back as the words "True" and "False" is now a hard failure that says the
  quoting is the likely cause. Previously-written code would have read every cell as "train" and
  told you the split was perfect.
- A fresh reviewer, given the code and nothing else, found a real false "all clear" that I had
  written and a test of mine that locked it in. If your file marks only the training cells and
  leaves the rest blank — the most common way a split is recorded — a donor with cells in both the
  marked and the blank group was reported as clean. That is fixed, and the check now names those
  donors. I count that review as the most valuable half-hour of the stage.
- Needs your judgement, two things. (1) When donors straddle the marked/blank boundary the check
  reports a **warning**, not a failure, so the command still exits zero. I think that is right,
  because nobody records what the blank cells are for, but if you want CI to stop on it, say so.
  (2) `docs/plan.md` lists a fourth check id (`split.column_dtype_usable`) that my brief did not
  ask for; the work it names is done inside the other three, so I did not add it.
- To try it by hand: build a small file with a `split` column and a `donor_id` column, put one
  donor on both sides, and run `scguard check` against a contract with `no_overlap_on: [donor_id]`.
  It should name that donor and tell you to split on donors before splitting on cells. Note the
  three checks are not registered in the CLI yet — the planner wires them in at merge — so for now
  the way to see them is the test suite.

## Progress

Done. All four of the brief's "done when" gates pass (evidence below).

## Files changed

| file | what |
|---|---|
| `src/scguard/checks/split.py` | new, 1107 lines: the three checks and their helpers |
| `tests/test_split.py` | new, 1066 lines, 102 tests |
| `docs/briefs/stage3-split-report.md` | this report |

`git status --short` shows those three and nothing else. Nothing was committed, pushed, or
branched; the main checkout and the other worktree were not touched.

## Deviations from the brief

1. **A fourth and fifth status path in `split.no_overlap`,** beyond the brief's fail/pass: a
   `warn` for groups that straddle the declared/unclaimed boundary, and a `warn` when the contract
   declares one side only. Both came out of the review (F1, F2 below) and both close a false green
   on real leakage. The brief's rule "a group id in more than one split is always a `fail`" is
   unchanged — these are cases where the straddle is *not* between two declared splits.
2. **`split.partition` never skips on `require_partition: false`,** so the brief's `not_required`
   skip reason is unused by all three checks. Skipping would turn convention E off with a contract
   key. Recorded as a decision rather than a gap.
3. **Required test 12** ("`no_overlap_on` naming a non-split column, with the right `reason`")
   asserts a `fail` with no `reason` key, because nothing in `obs` marks a column as a split
   column — the check can describe that contract mistake but cannot detect it. The test asserts
   what it *does* report (every value straddling, by name).
4. **`docs/progress.md` not updated.** It is not one of my three files and a second builder is
   working in `.worktrees/stage2b` against the same block; an edit here would collide. Request to
   the planner below.

## Decisions made

- **`split.partition` never skips on `require_partition`.** See deviation 2.
- **A cell in two splits without `require_partition` is a `warn`, not a pass.** A held-out pool
  excuses an unassigned cell; nothing makes a cell legitimately both train and test.
- **When the split reading is unusable, the two group checks `warn`** — never `fail`, never
  `pass`. A `fail` would claim a leak that was never measured, which is this project's own bug
  class; `docs/plan.md` allows only `skipped` or `warn` where the convention cannot be
  established. `split.partition` carries the `fail`, so the exit code is still non-zero.
- **A declared group column absent from `obs`, or entirely null, is a `fail`** (brief rule 4,
  matching integrity's `_fail("absent")`). Nulls *within* a readable column are a `warn`, reported
  as missing and never as a group.
- **Two kinds of identity, deliberately opposite.** Split *labels* are keyed by `(type, value)` so
  `3` and `"3"` never fuse — two splits read as one hide every overlap between them. Group *ids*
  are keyed by value so `3` and `3.0` *do* fuse — splitting one donor into two is what hides a
  leak. Both directions are the conservative one for their side.
- **`columns:` entries each factorise the cells on their own; `boolean_columns:` entries are sides
  of one split.** A cell is in `split=train` *and* `fold=f1` (one side of each), while a cell in
  both `is_train` and `is_test` is in two sides of one split. See F4.
- **Group columns are reported in the order the contract wrote them**; split names, group values
  and strata are sorted (by `repr` where types are mixed) so two runs agree.

## Tests

- `.venv/Scripts/python.exe -m pytest tests/test_split.py -q` → **102 passed**.
- Full suite through the dashboard queue, once, as `CLAUDE.md` spells it → **615 passed**, no
  failures, exit code 0. One pre-existing warning from `tests/test_cli.py` about non-unique
  observation names, not mine and not new.
- `ruff check .` → "All checks passed!"; `ruff format --check .` → "39 files already formatted".

**The suite was green on its first run, which the brief says to distrust.** So I mutated the
implementation six times and confirmed each mutant dies:

| mutant | tests that caught it |
|---|---|
| `_flag` coerces text with `bool()` (convention E) | 9, incl. the `n_assigned == 0` assertion |
| only the first `no_overlap_on` column examined | 2 |
| thin-stratum boundary off by one | 4 |
| the unclaimed cells are not a side (F1's fix removed) | 4 |
| the factorisations pooled again (F4's fix removed) | 3 |
| convention E coerced, re-run against the fixed module | 9 |

The convention-E mutant's `pass` message was `"every cell is in exactly one split -- 2 of 2"` —
the exact confident pass the package exists to prevent, which is what makes those tests real.

## Gates (brief's "done when")

| gate | evidence |
|---|---|
| G1 `pytest tests/test_split.py -q` passes | 102 passed |
| G2 full suite once through the queue | one `test_queue.py run --cores 2` call; 615 passed, exit 0 |
| G3 `ruff check` + `ruff format --check` clean | both quoted above |
| G4 `grep -rn "bool(" src/scguard/checks/split.py` | 5 hits: three are prose about the hazard; `bool(value)` is inside `_flag` after `is_boolean_value(value)` has proved the value a real boolean; `bool(self.splits)` is on a list |

Four probes measured before writing, all confirmed: a real boolean obs column round-trips as
`dtype=bool` while a text flag comes back `category` of `str` (so convention E arrives via CSV
round trips, not via anndata); a Categorical decodes to its labels, not its codes; a null donor is
dropped and counted, never made a group; mixed group types sort deterministically by `repr` —
**and anndata refuses to write a mixed-type or bytes obs column at all** (`TypeError: Can't
implicitly convert non-string objects to strings`), so those shapes are an in-memory-only hazard.

## Self-review findings

One fresh Opus reviewer, no prior context, given `docs/plan.md`, the brief and the diff, and asked
the brief's question: *find the input that makes a leaked split pass this check*. It found one.
Every finding, with what I did:

| # | finding | verdict |
|---|---|---|
| F1 | **Critical, accepted and fixed.** With `boolean_columns: [is_train]` (one indicator, "not train" meaning test — the ordinary way a binary split is written), donors with cells inside `is_train` and cells in no split at all were reported **pass** by `split.no_overlap`, on genuine leakage. Reachable three ways: one indicator column; a label column whose other side is null; a pandas nullable boolean. `require_partition: true` did not rescue it. **And a test of mine pinned the false green.** Fix: the cells no split claims are now a side (`UNCLAIMED`), and a group straddling it is a `warn` that names the donors. The test that pinned it is rewritten; 6 tests now cover the path. |
| F2 | **Major, accepted and fixed.** A split column recording one label only (convention D: a Categorical's second level survives a round trip with zero rows) reported a clean non-overlap over a single side. Now a `warn`, `reason: "single_split"`, pointing at `split.partition`. |
| F3 | **Minor, accepted and fixed.** The `mixed_types` guard was computed *after* `plain()`, so it was blind to the types `plain()` rewrites: a `bytes` donor id keyed as `"b'donor_A'"`, split one donor in two, and three checks passed silently on a real straddle. Fix: types are judged on the values as stored, and `bytes` are decoded in the group key. Now a `fail` naming the donor. Unreachable from an `.h5ad` (anndata will not write the column), fixed anyway because the cost was two lines. |
| F4 | **Accepted and fixed** (reported as a false red). Two `columns:` entries made every donor in a nested-CV design straddle, because all splits shared one flat namespace. Fix: the factorisation model above. A clean nested design now passes; a leak inside either factorisation is still caught, and the message names only the sides it actually crossed. |
| F5 | **Accepted and fixed.** `np.str_("train")` beside `"train"` failed as `ambiguous_labels`, and the same mix in a group column raised `mixed_types: ['str', 'str_']`. Fixed locally with a `_type_name` helper rather than by touching `values.py`, which I do not own. |
| F6 | **Accepted and fixed.** `split.partition`'s held-out-pool `pass` dropped the clauses it had already computed, so a split column with nulls passed with no mention of them. Now `warn` with the clauses when there are any. |
| — | **Reviewer note on the determinism idiom:** comparing two calls in one process cannot catch hash-order dependence, since `PYTHONHASHSEED` is fixed within a run. Accepted as accurate; what protects those tests is the explicit `== donors[:5]` assertions, which do pin the sort. Left as is rather than reworked. |

Nothing was rejected. All of F1–F6 are verified fixed by re-running the reviewer's own inputs
against the patched module, and F1, F2, F4 and F5's behaviours are now pinned by tests.

## For the planner

**The three check ids, in append order, with their functions** — to add to `CHECK_IDS` and
`DEFAULT_CHECKS` in `src/scguard/checks/__init__.py`:

| order | id | function | module constant |
|---|---|---|---|
| 1 | `split.partition` | `check_split_partition` | `split.PARTITION` |
| 2 | `split.no_overlap` | `check_split_no_overlap` | `split.NO_OVERLAP` |
| 3 | `split.stratum_coverage` | `check_split_stratum_coverage` | `split.STRATUM_COVERAGE` |

All three are `(adata, contract) -> CheckResult` and are exported in `split.__all__`.

Three things for you to settle:

1. **`docs/progress.md` is not updated** (deviation 4) — please set the stage-3 block, or tell me
   to and I will, once the stage-2b builder is out of that file.
2. **`docs/plan.md` names a check id `split.column_dtype_usable`** that my brief's three ids do not
   include. The work it describes (a declared split column whose dtype has no usable reading) is
   done inside `split.partition`, which fails by name with the quoting diagnosis. Options: (a) drop
   it from the plan, my recommendation, since check ids are append-only and publishing a fourth id
   that never fires is worse than not publishing it; (b) add it as a thin fourth check that
   restates `split.partition`'s column verdict; (c) rename in the plan to point at
   `split.partition`. Recommend (a) or (c).
3. **Severity of the F1 path.** Donors straddling the declared/unclaimed boundary currently
   `warn`, so `scguard check` still exits zero. Rationale: what the unclaimed cells are for is
   recorded nowhere, and `docs/plan.md` says a check that cannot establish its convention reports
   `skipped` or `warn`, never `fail`. The alternative is to `fail` it when `require_partition:
   true` is set, where unclaimed cells are a declared contract violation anyway. I recommend
   keeping the `warn` and revisiting if a user reports the CI gap, but it is a judgement call
   about the headline check and yours to make.

## Risks

- **`split.no_overlap` now has five outcomes** (fail / warn-partial / warn-single-side /
  warn-unusable / pass) where the brief described two. More surface for a CI filter to misread,
  and `details` grew three keys (`n_unclaimed_overlapping_groups`, `unclaimed_overlaps`,
  `n_factors`). All are additive; nothing was renamed.
- **The factorisation model is mine, not the brief's.** It is right for `columns: [split, fold]`
  and for `boolean_columns: [is_train, is_test]`, which are the two shapes `docs/plan.md` shows,
  but the plan never states which reading it intends. If you disagree, F4 is the place to look.
- **Not wired into `run_checks`,** so none of this has been exercised through the CLI or
  `--json`. The tests call the functions directly with contracts built via `parse_contract`.
  First end-to-end exercise happens when you register the ids.
- Mixed-type and `bytes` group columns are in-memory-only hazards (anndata will not write them),
  so those tests build AnnData by hand. If a future stage reads another format, revisit.

## One more thing for the planner

The test recorder skipped every run in this worktree: `[test-record] not recording this run: linked
git worktree`. So stage 3's runs are absent from `.mc/test-runs.jsonl` and from the dashboard's test
health, and that will be true of every builder working in a worktree. I left it alone — `COMMON.md`
says not to touch `MC_TEST_RECORD` and `tools/` is not mine — but if the dashboard is meant to show
builder runs, that check in `tools/test_record_pytest.py` is why it does not.

## Blocked

Nothing.

---

# Fix round — `require_partition` over a single indicator

The planner probed the three checks with their own cases and found a false alarm: with
`boolean_columns: ["is_train"]`, real booleans, no nulls, donors cleanly separated and
`require_partition: true`, `split.partition` **failed a correct file**, naming the `False` cells as
"in no split". That is the ordinary spelling of a binary split written by someone who asked CI to be
strict, and the tool called it a bug — the false alarm the brief forbids. Reproduced before changing
anything; it was exactly as reported.

**Root cause.** `_read_boolean_column` makes the `True` cells the only side, so every `False` cell is
unclaimed, and `require_partition` read "recorded as not-train" as "not recorded at all".

**Not fixed by reading the complement as a side,** per the planner's instruction and the existing
comment's reasoning: with `boolean_columns: [is_train, is_val, is_test]` the complement reading is
incoherent, and making the key mean one thing with one entry and another with two is the
shape-dependent convention this package exists to refuse. What changed is not the reading but the
*confidence*: where the declared sides come from `boolean_columns` and there is exactly one, an
unclaimed cell makes `split.partition` **`warn`**, not `fail`, even under `require_partition: true`.
Two or more declared sides can establish the convention, so there the hard `fail` stands. The reason
is `docs/plan.md`'s rule, now quoted in `_coverage`'s docstring: a check that cannot establish the
convention it ran under reports `skipped` or `warn`, never `pass` and never `fail`.

The new message names the column, says the cells may be the other side and that the file does not
record which, and gives both explicit spellings:

```
warn  `split.require_partition` is true and 2 cell(s) are in no split: 'cell_4', 'cell_5', but the
      only declared split is the single indicator 'is_train', so those cells may be the other side
      of the split and the file does not record which (4 of 6 cell(s) in 1 split(s): is_train 4);
      to be judged either way, add the complementary indicator column (`split.boolean_columns`) or
      record the split as a label column (`split.columns`)
```

**One refinement beyond the instruction, flagged for your call.** The softening is per cell, not per
contract: only cells the indicator actually *states* are excused. A **null** states nothing, so it is
unassigned on any reading and keeps the hard `fail`, while the `False` cells beside it stay excused.
Without this the new docstring's own distinction — "recorded as not-train" versus "not recorded" —
would have been false in the same way the `_straddles` docstring was, which is the defect class you
just caught. It cost one field on `_Split` (`recorded`) and four lines, and it cannot change the
answer in either case you named. Simplify it away if you would rather have the coarser rule.

**`_straddles`'s docstring is fixed.** It claimed `boolean_columns: [is_train]` is a contract "where
'not train' means test", which the code does not implement and should not. It now says the complement
is never made a side, why (three indicators), and that this is exactly why the unclaimed cells are a
side there — a straddle across them is real uncertainty, not a boundary the file drew. That sentence
is how the defect survived my own review, so the correction names the thing it got wrong.

**Left alone, as instructed:** `split.no_overlap`'s partial-assignment `warn`, and `docs/progress.md`.

## What I re-ran

- `pytest tests/test_split.py -q` → **110 passed** (was 102; 7 added, 1 changed).
- `ruff check .` → "All checks passed!"; `ruff format --check .` → "40 files already formatted".
- `grep -n "bool(" src/scguard/checks/split.py` → still no hit on a value that could be text (the
  one new hit is `bool(len(unassigned))`, on an int).
- `git status --short` → my three files, nothing else.
- Full suite **not** re-run, as instructed — you run it on the merged result.

Three mutants on the new rule, all caught: softening every shape kills 5 tests (including two
pre-existing partition tests); softening nothing — the defect restored — kills 2; softening nulls
too kills the test written for it. Nine mutants over the step, nine caught.

## Tests added

In `TestRequirePartitionOverOneIndicator`, plus one in `TestTheUnclaimedSide`:

| test | holds |
|---|---|
| `test_a_correct_file_is_not_failed` | the planner's case: one indicator, no nulls, clean donors, `require_partition: true` → `warn`, naming both spellings |
| `test_two_or_more_indicators_keep_the_hard_failure` | three indicators, a cell in none → still `fail`, cells named |
| `test_two_indicators_covering_every_cell_still_pass` | the explicit spelling is unaffected |
| `test_a_cell_in_two_splits_is_still_failed` | the softening is about unclaimed cells only |
| `test_convention_e_is_not_softened_by_this_path` | a text flag still fails before any coverage arithmetic |
| `test_a_null_in_the_indicator_is_still_a_hard_failure` | the `False`/null distinction the rule rests on |
| `test_a_label_column_is_never_softened` | a null in a label column is genuinely unrecorded |
| `test_the_label_spelling_escalates_to_a_hard_failure` | the escalation route you verified, now pinned |

One test changed: `test_it_is_still_not_a_pass_when_require_partition_is_set` asserted
`split.partition` *fails* for the single-indicator shape. It now asserts `warn` for both ids — its
point was that the headline id must not go green because another id reported the same uncertainty,
and that still holds.

## Your three answers, recorded

Taken as given, nothing waits on them: F1 severity needs no ruling (`require_partition: true`
escalates it on the label spelling); `docs/progress.md` is yours and left alone; no fourth id added,
and `split.column_dtype_usable` is yours to drop from the plan.

---

# Fix round 2 — a blank label is not a split (F7)

## For the user

A split column is sometimes written out with blanks in it rather than real blanks — a cell holding
`""`, a space, or the words `nan` or `None`, which is what the text `None` turns into when a column
that had real blanks is converted to text. The checker used to treat each of those as the *name* of
a split, so a file where half the cells were unlabelled came back as "every cell is in exactly one
split", with one of the splits called nothing at all. That was the worst kind of wrong answer: a
confident green on the one thing you had asked it to be strict about.

Now it recognises those as stand-ins for a missing label. It does not pretend to know which of the
two readings is true — maybe a side really is called `na`, maybe those cells were never assigned —
so it reports it rather than guessing, names the values it found, and tells you the two ways to make
the answer definite: write unassigned cells as real blanks, or give the side a name. If you would
rather it stop a run outright, you can pin it to a hard failure in your config.

A real blank is still a hard failure under strict mode, as before — the checker can judge that,
because a blank says nothing and a word in a blank's place says something unclear. The donor-leak
check gained the same care: donors spread across a split and the blanks are still named, as partly
assigned rather than as a leak between two named sides.

## The defect

`_read_label_column` made every distinct non-null value a split, and `is_label_value("")` is true
because a string is a label. So `['train','train','train','','','']` under `require_partition: true`
returned `pass` with "6 of 6 cell(s) in 2 split(s): ` ` 3, train 3" — and `split.no_overlap` printed
an empty side name into a hard failure, "appear(s) in more than one split (, train)".

Not a regression from fix round 1 and not an anndata artefact: a column of real nulls still fails
correctly, in memory and backed. The defect is reached by how the column was written upstream.

## The predicate, and its exact vocabulary

`scguard.values.is_placeholder_value` — true for a `str` whose `.strip().lower()` is in
`PLACEHOLDER_TEXT`, which is exactly:

```python
PLACEHOLDER_TEXT = frozenset({"", "nan", "none", "na", "n/a", "null"})
```

So the empty string, any whitespace-only string, and `nan` / `none` / `na` / `n/a` / `null` in any
case with any surrounding space. Substrings do not count: `nancy`, `nan_1`, `na_pool`,
`none_of_the_above` and `N/As` are names somebody chose and stay labels. `"0"` stays a label too.

**Non-strings are never placeholders**, deliberately. A real null is already absent, pandas reports
it, and folding the two together would lose the distinction the whole fix rests on. `PLACEHOLDER_TEXT`
is pinned by a test of its own, so widening it is a visible change — each string added stops being
usable as a split or group name.

## What changed in the checks

- `_read_label_column` sets a `placeholder_mask` instead of making a split, and records a
  `placeholder_labels` warn carrying the distinct values, their count, and separately the cell count.
- `_Split.recorded` became `_Split.doubtful` — cells the column says something unclear about rather
  than cells it says anything about. The boolean reader passes `~is_null & ~members` (a `False`
  under a lone indicator may be the other side); the label reader passes `placeholder_mask`. A null
  is in neither: it states nothing, so it stays confidently unassigned and keeps the hard verdict.
- `_coverage`'s gate is now `if factor != "boolean_columns" or len(splits) == 1`, so a label
  column's placeholders are in doubt however many real labels sit beside them.
- `split.partition` **warns, never passes**, when any placeholder is present, and stays a warn under
  `require_partition: true`. That differs from convention E on purpose: there the text contradicts a
  boolean declaration, here a label column holds text as it should and only the meaning is unclear.
  Placeholders are **not** silently counted as unassigned — that would assume one reading and make
  the case indistinguishable in the record from a real null.
- `split.no_overlap` needed no change: with placeholders no longer splits, those cells fall to the
  partial-assignment path that already existed.

## One thing I changed beyond the prescription

The `require_partition` warn message from fix round 1 opened "the only declared split is the single
indicator …" — wrong for a label column, and it dropped the column clauses it had just computed, so
the resolution never reached the message. It now states the reason that applies (lone indicator,
placeholders, or both) and appends the clauses. Also: the clause counted occurrences while listing
distinct values, so three blank cells printed as `'' (+2 more)`, inventing two values nobody wrote.
Cells and distinct values are now separate numbers.

## Verification

- `tests/test_split.py` + `tests/test_values.py`: **129 passed** (19 new). Integrity suite re-run
  too, since `values.py` is shared: **169 passed**. Contract suite clean. Full suite left to you.
- All five of your spellings, plus `na`/`N/A`/`NULL` and whitespace, now warn under
  `require_partition: true`; the null control still **fails** naming `cell_3`–`cell_5`; the two-way
  control still **passes**.
- Your straddle case: `donor_B` (really in train and test) still **fails**, `donor_A` and `donor_C`
  named as partly assigned, and no side named `''` anywhere in the record.
- Five more mutants, all caught: vocabulary narrowed to the empty string (12 failures), placeholders
  silently unassigned (11), stripping dropped (6), the `_coverage` gate inverted back (11), nulls
  folded into placeholders (1 — caught only in `test_values.py`, correctly: nulls never reach the
  predicate in `split.py`, so that mutant changes no verdict there).
- `ruff check .` clean, `ruff format --check .` clean on 40 files.
