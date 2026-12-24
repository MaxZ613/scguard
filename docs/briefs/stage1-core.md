# Stage 1 — core: result model, contract loader, report, CLI, one real check

Read [COMMON.md](COMMON.md) first; its rules apply in full and are not repeated here.
Read [../plan.md](../plan.md) — it is the authority on design. This brief adds detail, never
contradicts it; where you think it does, follow the plan and note it.

- **Base commit:** the tip of branch `stage1-core`, which must have `4c2338f` as an ancestor
  (`git merge-base --is-ancestor 4c2338f HEAD`). That tip is where this brief itself landed.
- **Worktree:** `.worktrees/stage1/`
- **Budget:** 90 minutes wall clock, queue time included.
- **Model:** Opus (shared foundation code; everything later depends on these contracts).

## Goal

`scguard check <file.h5ad> --contract <spec.yaml>` runs end to end on a synthetic file and prints a
correct human summary or `--json`, with the right exit code. One real check is implemented, not a
stub, so the result model and severity resolution are designed against a real payload.

## Files you own

```
src/scguard/results.py          CheckResult, Status, severity resolution, JSON envelope
src/scguard/contract.py         load + strictly validate the YAML contract
src/scguard/report.py           human summary + --json rendering
src/scguard/cli.py              argparse; `check` subcommand only
src/scguard/checks/__init__.py
src/scguard/checks/integrity.py only obs/var index uniqueness this stage
tests/test_results.py
tests/test_contract.py
tests/test_report.py
tests/test_cli.py
tests/conftest.py               synthetic AnnData fixture helpers
```

Do not create `matrix.py`, `representation.py`, `split.py` or `diff.py`. Do not touch
`tools/`, `conftest.py` at the repo root, `pyproject.toml`, `CLAUDE.md` or `docs/progress.md`.

## Contracts to honour exactly

**Four statuses.** `pass`, `warn`, `fail`, `skipped`. A check whose contract section is absent
yields `skipped` — never `pass`, and never silently nothing. This is the single most important
behaviour in the stage; the plan explains why.

**`CheckResult`** has `id: str`, `status: Status`, `message: str`, `details: dict`. Ids are
append-only and never renamed. Use `integrity.obs_index_unique` and `integrity.var_index_unique`.

**Strict contract.** An unknown key anywhere is an error, not a warning, and so is an unknown
`severity:` id or an unknown severity value. Loading raises a `ContractError` the CLI turns into
exit 2 with a message naming the offending key and its path (e.g. `integrity.allow_nam`). YAML that
is not a mapping, a missing `version`, or a `version` that is not `1` are the same kind of error.

**Severity.** `severity: {<check id>: fail|warn|skip}` overrides a check's own status. `skip` turns
any outcome into `skipped`. A check that passes is never promoted by an override — an override only
changes what a *non-pass* outcome is reported as (a `fail` pinned to `warn` reports `warn`;
`integrity.var_index_unique: fail` on a passing file still reports `pass`). Resolution lives in
`results.py`, applied in one place, not in each check.

**Exit codes.** `0` when every result is `pass`, `warn` or `skipped`; `1` when any is `fail`; `2`
when scguard could not run. `--strict` promotes every `warn` to `fail` (applied after severity
overrides, so a user who pinned something to `warn` still gets it promoted — document this).

**Deterministic.** Sort results by check id before rendering. No wall-clock, no randomness, no
network.

**JSON envelope**, exactly as the plan has it: `schema_version`, `tool_version`, `target`,
`counts` (all four statuses, always present, zeros included), `exit_code`, `checks`.

**Never mutate.** Open the file read-only.

## Why, split

**Seen** (verified, re-verify nothing):
- anndata iterates `X` as the layer key `None`, and the order differs between in-memory
  (`['counts', None]`) and backed (`[None, 'counts']`). Filter `None` and sort. You do not read
  layers this stage, but the fixture helpers may create them.
- Writing an `.h5ad` and reading it back coerces every string-ish `obs` column to `category`.
- Building a fixture `obs` column as an index-less `pd.Series` inside a `DataFrame` with string row
  labels fills it with `NaN` and then fails on write with a misleading error. Always pass `index=`.

**Guess** (confirm or reject, and say which in the report):
- That `anndata.read_h5ad(..., backed="r")` is the right default for `check`. It may not be worth
  it for a file this stage only reads indices from; decide and record. If plain `read_h5ad` is
  simpler, use it and leave a note for stage 2a.
- That `argparse` subparsers are enough for two commands with a shared `--contract`/`--json`/
  `--strict`. If a shared parent parser is cleaner, do that.
- That a duplicate `obs` index is a `fail` by default. Check the plan; if it reads better as a
  `warn` that users pin to `fail`, argue it in the report rather than changing it silently.

## Tests

Thorough behaviour tests, not line coverage. Cover every decision the stage makes:

- all four statuses reachable, including `skipped` from an absent `integrity:` section;
- severity override in both directions, `skip`, and that a passing check is not promoted;
- `--strict` promoting `warn` to `fail`, including after an override;
- each exit code 0, 1, 2 from a real CLI invocation;
- contract errors: unknown key (nested too), unknown severity id, unknown severity value, missing
  version, wrong version, non-mapping YAML, unreadable path — each naming the offender;
- JSON output parses, has every envelope field, counts sum to the number of checks, and
  `exit_code` matches the process exit code;
- deterministic order with checks deliberately registered out of order;
- the input file's mtime and size are unchanged after a run.

Fixtures: purely synthetic, built in `tmp_path`. Verification level: **normal** — the touched tests
once, plus one self-review.

## Self-review

Before reporting, start one fresh reviewer subagent (read-only, no prior context) and ask it:
"how does this fail on its first real run?" Give it the plan, this brief and the diff — not your
conclusions. Fix what you accept; record every finding as fixed or rejected with a reason.

## Done when

All of these, each run once and quoted in the report with real numbers:

1. `.venv/Scripts/python.exe -c "import scguard; print(scguard.__file__)"` prints a path inside
   your worktree.
2. `.venv/Scripts/python.exe -m pytest tests -q` is green; quote passed/failed/skipped.
3. `.venv/Scripts/python.exe -m ruff check .` and `ruff format --check .` are both clean.
4. On a synthetic file with a duplicate `obs` index and a contract requiring uniqueness:
   `.venv/Scripts/python.exe -m scguard.cli check <file> --contract <c>` exits 1 and names the
   duplicate; with `--json` the envelope's `exit_code` is 1.
5. The same file with `severity: {integrity.obs_index_unique: warn}` exits 0, and with `--strict`
   exits 1.
6. A contract with `integrity.allow_nam: false` exits 2 and names `integrity.allow_nam`.
7. A contract with no `integrity:` section reports `skipped`, and the summary shows a skipped count.
