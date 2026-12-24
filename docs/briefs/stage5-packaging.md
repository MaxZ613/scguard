# Stage 5a -- the front door: README examples, a sample contract, and a wheel that installs

**Base commit:** `d59fcdf` (main). Check it first:
`git merge-base --is-ancestor d59fcdf HEAD` -- if that fails, stop and report; do not rebase.

**Model:** the planner's. The examples in this file are the first thing a user sees, and an example
that does not match the tool's real output is worse than no example.

**Standing rules:** `docs/briefs/COMMON.md`. Read it before starting.

## Why this step

Stages 1-4 built the tool; nothing has yet checked that a stranger can install it and use it. Three
things are missing, and one is actively false:

- **`README.md` says "Status: in development. The CLI described below is not built yet."** It is
  built. Two commands, 18 check ids, 977 passing tests. The README is the only file a stranger
  reads, and it currently tells them not to bother.
- **There is no sample contract anywhere in the repo.** The README points at `docs/plan.md` for the
  schema -- a 400-line design document. A user who wants to run the tool has nothing to copy.
- **Nothing has ever installed this package from a built wheel.** Every test run so far has used an
  editable install of the source tree, which hides a whole class of packaging bug: a missing
  `py.typed`, a subpackage left out of the wheel, a `console_scripts` entry point that does not
  resolve. The plan's own done-criterion for stage 5 is `pip install` from a built wheel into a
  clean venv with `scguard --help` working, and it has not been run.

## Owned files

- `README.md`
- `examples/contract.yaml` (new; create the directory)
- `pyproject.toml` -- **packaging metadata only** (what goes into the wheel, entry points,
  classifiers). Not dependencies: adding, removing or re-pinning one needs the user's yes, so if the
  wheel needs a dependency change, report it and stop there.
- `docs/briefs/stage5-packaging-report.md` (your report)

Everything else is out of scope, `src/` included. If the packaging check turns up a real defect in
the package, **report it, do not fix it** -- except where the fix is purely pyproject metadata.

## What to do

### 1. The wheel, first

Do this before writing a word of the README, because what you find may change what the README can
honestly claim.

Build a wheel and install it into a venv built **outside the checkout** (`<scratchpad>/wheelcheck`),
so it can never be mistaken for `.venv`. Network at build and install time is allowed and expected
here -- `CLAUDE.md` says so for this stage. Network **at runtime** is not: after installing, the
tool must work with nothing fetched.

Then, in that venv and with the checkout's own `src/` **not** importable (`cd` somewhere else, or
run with `-I` from another directory -- this is the trap recorded in `CLAUDE.md`: an editable
install elsewhere resolves `import scguard` to the main `src/`, so a wheel that ships nothing at all
can look like it works):

- `scguard --help`, `scguard check --help`, `scguard diff --help` all exit 0.
- `import scguard` works, and `scguard.__file__` points **into the venv's site-packages**, not into
  the checkout. Print it in the report; this is the one line that proves the wheel was tested.
- Run both commands end to end on a synthetic fixture you build in a temp dir, with
  `examples/contract.yaml`, and check the exit codes are what the README will claim.
- Confirm `py.typed` is present in the installed package (the project ships it; a wheel that drops
  it silently turns off downstream type checking).
- List what the wheel actually contains (`python -m zipfile -l <wheel>` or similar) and put the
  package files in the report. Anything missing that the source tree has is a finding.

### 2. `examples/contract.yaml`

One commented, copy-pasteable contract that exercises a realistic subset -- not every key. It must
**parse** (`scguard check` against it must not exit 2) and every key in it must be real: the loader
rejects an unknown key *and* an unknown representation kind, so a typo here fails loudly, which is
the point. Say in comments what each section buys and what happens if you leave it out (a missing
section is `skipped`, never `pass`).

Keep it honest about the project's own opinion: thresholds live in the contract, so the sample is a
starting point and not a recommendation. Where a value is a judgement call, say so in a comment
rather than implying a default is correct.

### 3. `README.md`

Rewrite it around what the tool now does. It must contain:

- The status line **corrected**. Say what is built and what is not (stage 5 is in progress; the
  public Python API is not settled -- use the CLI).
- A worked `scguard check` example and a worked `scguard diff` example, each with **real output,
  pasted from a real run** of the installed wheel, not retyped or imagined. Trim with `[...]` if
  long, and say you trimmed.
- One example of the thing the tool exists for: a silent bug caught. The strongest one available is
  the pseudobulk whose group totals are right but on the wrong rows -- `diff.counts_conserved`
  catches it now, and the verdict names the cause. Build the fixture, run it, paste the real verdict.
- `--json`, with a real (trimmed) envelope, and what the fields mean.
- The exit codes, and one line on how to gate CI on them.
- A pointer to `examples/contract.yaml` and a short word on severity overrides (check ids are
  append-only and pinnable, which is why they exist).
- What scguard is **not**: no curation schema, no biological claims, never modifies data.

Plain words, no marketing. Say what it does not do as clearly as what it does.

## Tests

No new test files are expected; this step's evidence is the wheel check above. **Run the full suite
once** on your worktree before reporting, through the dashboard's test queue exactly as `CLAUDE.md`
writes that line (one Bash call of its own), and report real numbers. If `pyproject.toml` changed at
all, that run is the thing that proves it still installs.

## Done when

1. The wheel is built, installed into a venv outside the checkout, and `scguard.__file__` is shown
   in the report pointing into that venv's site-packages.
2. `scguard --help`, `check --help`, `diff --help` all exit 0 from that venv.
3. Both commands run end to end from that venv against `examples/contract.yaml`, with the exit codes
   recorded.
4. `examples/contract.yaml` parses and every key in it is real.
5. `README.md` carries no false status claim and no example that was not pasted from a real run.
6. Full suite green on your worktree; `ruff check .` and `ruff format --check .` clean.

## Budget

Four hours of wall clock, queue time included. Past that, report what is done and list the rest as
out of time. Each check once: run each of the above as often as this brief names, and no more.

## For the planner

Record anything you decided rather than asking. Three things are **not** yours to settle and belong
in your report as questions, with a recommendation:

- whether the package should expose a public Python API at all in v1 (the plan leaves
  `src/scguard/__init__.py` to stage 5, and the README has to say something either way);
- whether `--json` should emit an envelope on exit 2 (today it does not; the README has to describe
  current behaviour, not preferred behaviour);
- any dependency change the wheel turns out to need.
