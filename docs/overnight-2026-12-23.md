# Overnight plan, night of 2026-12-23

Written so the night does not stop to ask you anything. The rule it is built on: **every approval
this project needs is an approval to send something outward, and nothing outward has to happen
tonight.** Commits, merges, worktrees, builders, reviewers, test suites and lint are all local and
all already permitted. So the night runs entirely on local work and batches the one outward step --
the push -- into a single ask in the morning.

## What makes the lanes possible

Two facts, both checked tonight rather than assumed:

1. **No remaining step needs to touch `contract.py`.** Stage 1 wrote the entire v1 schema, including
   every key stages 2b, 3 and 4 will read (`row_sum_cv_max`, `base`, `target`, `boolean_columns`,
   `no_overlap_on`, `obs_aggregated_by`, `protected_layers`, `max_density_drop`). They have been
   sitting there with no reader. 2a-orientation adds the one key stage 1 did not anticipate, and
   after it the schema is complete.
2. **The check registry is the only other shared file, and the planner can own it.** Registration is
   two lines in `checks/__init__.py`. If builders don't do it, their briefs touch *no file any other
   builder touches*, and the lanes are genuinely independent instead of nearly independent.

The cost of (2): a builder's checks are not wired into `run_checks`, so its tests call the check
functions directly. That is better unit testing anyway, and the wiring is covered by the CLI tests
once the planner registers them at merge.

## Verification without a push

CI runs on three Pythons and only on a push, so not pushing normally means not knowing. Tonight has
a stand-in for most of it.

- **Local suite, every merge.** 3.13, through the dashboard queue at `--cores 2`.
- **Pinned-library leg, every merge.** A second venv holding *CI's 3.11 dependency set* --
  pandas 2.3.3, anndata 0.12.19, scipy 1.17.1 -- on a 3.13 interpreter. Set up and proven tonight:
  389 tests, exit 0. This catches the library-version hazard, which is the realistic one here (the
  pandas 2 / pandas 3 split in how an object column comes back was a confirmed finding last step).
- **What it does not catch:** anything about the 3.11 *interpreter* itself. There is no 3.11 on this
  PC, and installing one is a download, so it waits for you. The code uses no syntax newer than
  3.11, so the exposure is small but it is not zero, and the morning push is what closes it.

Each merge therefore gets: local suite, pinned leg, `ruff check`, `ruff format --check`. Four gates,
no network, no approvals.

## The order

**Lane 0 -- serial, and everything waits on it**

1. `2a-orientation` (running now). Review the diff, rule on its questions, merge `--no-ff`, four
   gates, record the landing.
2. **The tally mechanism.** `tests/test_cli.py` hard-codes 13 check counts; registering a check
   breaks all of them, as it did last step. Replace the literals with values derived from the
   registry and the contract, so a future registration changes behaviour or nothing. Small, mine,
   not a builder's. This is the green base the lanes start from -- a shared-fixture change goes in
   before anything builds on it, not after.

**Lane A -- stage 2b, scale and representation.** Opus. Owns `src/scguard/checks/representation.py`
and `tests/test_representation.py`, nothing else. The heaviest remaining step and the one with the
measured heuristics behind it: the coefficient of variation of inverse-transformed row sums as the
log-normalisation discriminator, base inference by argmin CV, and the `raw_counts` / `log_normalized`
/ `scaled` judgements. Its brief carries the calibration numbers already in the plan and the warning
that a double-log-normalised file is the headline case.

**Lane B -- stage 3, split hygiene.** Opus. Owns `src/scguard/checks/split.py` and
`tests/test_split.py`, nothing else. Donor and batch IDs overlapping across train/val/test, columns
that are degenerate or single-valued, strata with one group. Its brief carries convention E: `"False"`
as a *string* is truthy, which is exactly how a broken split passes a partition check, so a text
form of a boolean is never accepted -- the check demands real booleans and says so.

**Filler, whenever a lane is between builds**

- Bump `actions/checkout@v4` and `actions/setup-python@v5` to v5/v6 for the Node 20 deprecation
  notice. One line each; verified by the morning push, not before.
- Stage 4 (`diff`) gets briefed and started if either lane finishes early. It needs nothing from
  2b or 3.

Two lanes, not three: the test queue serialises heavy runs at two cores, and a third builder would
spend its budget waiting rather than working. Two is also what keeps one stall from holding up the
night.

## What stops a lane, and what happens instead of waiting

A lane that hits one of these stops, writes down why, and I move it to the next item rather than
leaving the night idle on a question nobody will read until morning:

- **Needs a dependency.** Forbidden tonight. Report and stop. (`anndata`, `numpy`, `scipy`,
  `pyyaml`, `pytest`, `ruff` are what we have.)
- **Needs something pushed, published or sent.** Nothing tonight does; if something turns out to,
  it waits for you.
- **Needs data deleted.** Including the three merged worktrees still on disk. They stay.
- **The test-queue guard asks.** Then the line was misspelled. The exact line is in `CLAUDE.md`
  section "Running the tests" and every brief copies it character for character. It has run four
  times tonight without a prompt. If it ever does ask, that lane stops and leaves it for you --
  trying other spellings is explicitly not allowed.
- **Three honest attempts at the same failure.** Goes under "Blocked" and the lane moves on.

## What you will find in the morning

A branch of local commits, each with its own four gates passed, and one question: whether to push
them. Plus a short summary per lane -- what merged with real test numbers, what is blocked, and
anything that needs your judgement. Nothing will have left this machine.

The one thing that would make the night better and only you can grant: pre-authorising the pushes,
so each merge goes out and CI's real 3.11 leg runs on it while you sleep. Without it the night is
still fully productive; it just verifies one dimension less, and the morning has one more thing to
check.
