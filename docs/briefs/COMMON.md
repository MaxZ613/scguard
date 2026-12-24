# Standing rules for every scguard brief

Each rule carries a date, a one-line why, and a sunset. At the end of v1 a fresh reviewer lists the
rules no step used; they go unless the user keeps them. Budget: ~60 lines.

## Environment (2026-12-23, why: the PC's other Pythons cannot install h5py; sunset: end of v1)

You work in a **linked git worktree**, not the main checkout. The main checkout's `.venv` is an
editable install pointing at *its own* `src/`, so using that interpreter would silently import the
wrong copy of `scguard`. Build your own first:

```
<python3.13> -m venv .venv
.venv/Scripts/python.exe -m pip install -q -e ".[dev]"
```

Then always `.venv/Scripts/python.exe -m pytest ...` from your worktree root. Confirm once with
`.venv/Scripts/python.exe -c "import scguard; print(scguard.__file__)"` that the path is inside
your worktree. Do not set `MC_TEST_RECORD`.

## Base commit (2026-12-23, why: a builder on the wrong base silently reverts work; sunset: end of v1)

Your brief names the expected base. Check it before touching anything:
`git merge-base --is-ancestor <base> HEAD`. If a clean worktree is on the wrong base, reset to the
named base. If it is dirty, stop and report.

## Never (2026-12-23, why: the planner owns history and the user owns pushes; sunset: never)

Do not commit, push, switch branches, create branches, merge, or touch the main checkout at
`<the main checkout>` (anything outside `.worktrees/<yours>/`). Do not add
dependencies. Do not write to `pipeline.log`. Do not open real or personal data; fixtures are
purely synthetic (`cell_0`, `gene_0`, `donor_A`). Never commit `.h5ad` files.

## Lint (2026-12-23, why: CI runs both and a red CI blocks the user; sunset: end of v1)

Before reporting: `.venv/Scripts/python.exe -m ruff check .` and
`.venv/Scripts/python.exe -m ruff format --check .` must both be clean.

## Decide, don't ask (2026-12-23, why: the planner batches questions to the user; sunset: never)

Never stop to ask the user. Decide from the plan, then from existing behaviour; record it under
"Decisions made" and carry on. Questions go to the planner in a "For the planner" section with
options and a recommendation. A change needed in a file you do not own goes in the report as a
request, not an edit.

## Each check once (2026-12-03, why: a builder once spent ~7 h re-running checks; sunset: end of v1)

Run each check your brief names as often as it names, never again "to be sure". Read the real exit
code of the test command, not of a `tail` it was piped through. Past your wall-clock budget, report
what is done and list the rest as out of time. The same failure after three honest attempts goes
under "Blocked" and the work moves on.

## Report (2026-12-23, why: the user reads the box, not the diff; sunset: never)

Write `docs/briefs/<step>-report.md`: a "For the user" box first — at most ~12 plain lines, no code
names: what changed, whether it works with real test numbers, what needs the user's judgment, what
to try by hand. Then progress, files changed, deviations, decisions made, test summary, self-review
findings, open questions, risks, blocked. Keep it current as you go, so a restart loses nothing.
