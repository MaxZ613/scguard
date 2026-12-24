# Stage 5b -- `diff` establishes its own orientation, instead of inheriting it

**Base commit:** `4b08764` (main). Check it first:
`git merge-base --is-ancestor 4b08764 HEAD` -- if that fails, stop and report; do not rebase.

**Model:** the planner's. This is the project's own headline bug class, in the project's own code.

**Standing rules:** `docs/briefs/COMMON.md`. Read it before starting.

## The decision this step implements (planner's, already made)

The fresh reviewer's third finding, deferred from stage 4: on a *consistently transposed pair* --
both files genes-by-cells, which anndata writes without complaint -- every `diff` check measures the
wrong axis against the wrong bound. A 0.333 cell retention is compared against a gene floor and
passes. Four confident greens come back on a pair where nothing was checked at all.

`docs/plan.md` names the two honest options: a new check id, or silently changing what the existing
four checks mean. **It is a new check id: `diff.orientation_plausible`.** Reasons, so you can push
back if you find one of them false:

- Check ids are an append-only compatibility surface. *Appending* is the operation that surface
  permits; it is changing or renaming that it forbids. Users pin `severity:` entries and CI filters
  to ids, and nothing is pinned to an id that does not exist yet.
- v1 is unreleased and the repo is private, so an additive check that newly fails a transposed pair
  costs no existing user anything. This is the one moment when it is free.
- The alternative -- folding orientation into the four existing checks -- changes what a
  `diff.cell_retention` failure *means* without changing its id, which is the thing the id promises
  not to do.

**Extend, do not duplicate.** `integrity.check_orientation_plausible` already exists
(`src/scguard/checks/integrity.py:1117`, "convention C" in the plan) and already decides this
question for one file. Reuse its judgement. If its internals are not callable from `diff` as they
stand, lift the shared part into a function both call -- do not write a second orientation heuristic.
A parallel mechanism for one question is the thing `COMMON.md` tells you to flag, and writing one
here would be the same mistake this check exists to catch.

## Owned files

- `src/scguard/checks/diff.py`
- `src/scguard/checks/integrity.py` -- **only** to lift shared orientation logic into something both
  modules can call. No change to what `integrity.orientation_plausible` reports: it has tests that
  pin its verdicts, and they must still pass untouched.
- `src/scguard/checks/__init__.py` -- to register the new id (`CHECK_COMMAND_IDS`, `CHECK_IDS`,
  `DIFF_CHECKS` as the registry requires).
- `tests/test_diff.py`, `tests/test_integrity.py`
- `docs/briefs/stage5-diff-orientation-report.md` (your report)

Out of scope: `README.md`, `examples/`, `pyproject.toml` (a parallel lane owns those), `docs/plan.md`
and `docs/progress.md` (the planner's).

## What the check must decide

Work out the verdicts from the project's existing rules rather than inventing a policy:

- **A pair that reads as cells-by-genes on both sides:** `pass`.
- **A pair where either side reads as transposed:** this is a `fail`. The four checks that follow it
  cannot measure what they claim on that pair, and the plan's rule is that a check which cannot
  measure what it claims does not pass. Say which side, and say what the user should do (transpose,
  or run `scguard check` on each file).
- **A pair whose orientation cannot be read at all** (too few genes to judge, no recognisable
  feature ids, whatever `integrity`'s logic already treats as unreadable): **not** `pass`. Follow
  what `integrity.orientation_plausible` does in the same situation -- it already has a considered
  answer and a docstring explaining it ("a file whose orientation cannot be read never comes back
  `pass`"). Match it; do not soften it because this is a pair.
- **Both files transposed consistently** is the headline case and must be covered by a test that
  asserts the *old* behaviour is gone: build the pair, show the four checks would have passed, and
  show the run now fails. The plan describes this case concretely; reproduce it rather than trusting
  the description.

Where the contract should gate this, follow the existing `diff:` section's conventions. A missing
section is `skipped`, never `pass` -- but think carefully before putting this check behind a
contract key at all: a precondition the user must remember to switch on is the same silent-pass
shape the check exists to remove. Decide, and write the reasoning into the docstring.

## Tests

- The consistently-transposed pair, end to end through the real CLI (not just the check function),
  with the exit code recorded.
- One-sided transposition, both directions.
- A normal pair still passes, and the existing 104 `tests/test_diff.py` tests still pass unchanged.
- `tests/test_integrity.py` passes unchanged -- that is what proves the lift did not alter
  `integrity.orientation_plausible`'s behaviour.
- Whatever the unreadable-orientation case needs.

Run `tests/test_diff.py` and `tests/test_integrity.py` on your worktree, then the **full suite once**
through the dashboard's test queue exactly as `CLAUDE.md` writes that line (one Bash call of its
own). You are adding a check id, which touches the registry that many tests share, so the full suite
is the thing that proves it.

## Self-review

This is a high-risk step: shared code, a new compatibility surface, and the registry. Before
reporting, start **one fresh reviewer** subagent on your diff and ask it specifically: *does the new
check actually establish the precondition the other four need, or only establish something adjacent
to it?* Record each finding as fixed or rejected, with the reason.

## Done when

1. `diff.orientation_plausible` is registered and appears in both `--json` and the human summary.
2. A consistently transposed pair fails through the real CLI, with a message naming the problem and
   the remedy; the test asserts the exit code.
3. `integrity.orientation_plausible`'s own tests pass untouched.
4. The existing 104 diff tests pass unchanged.
5. Full suite green on your worktree; `ruff check .` and `ruff format --check .` clean.
6. The docstring says what the check establishes **and what it does not** -- the plan's three
   conservation limits are the house style for that.

## Budget

Five hours of wall clock, queue time included, self-review inside it. Past that, report what is done
and list the rest as out of time. Each check once.

## For the planner

Decisions you make, record. Questions go in the report with a recommendation -- do not stop to ask.
In particular: if you conclude the new id should **not** be a `fail`, or should sit behind a
contract key, say so with your reasoning rather than quietly doing it -- that reverses a planner
decision, which you are allowed to argue for and not to make alone.
