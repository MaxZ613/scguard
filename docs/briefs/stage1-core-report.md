# Stage 1 — core: result model, contract, report, CLI, first check

Branch `stage1-core`, worktree `.worktrees/stage1`, base `4c2338f` (verified an ancestor of HEAD). Nothing committed.

## For the user

- `scguard check` runs end to end now: it reads an `.h5ad`, reads a contract, judges, prints, and exits.
- The first real check is in: a duplicated cell or gene label, named in the message, not just counted.
- A contract typo stops the run (`allow_nam` → "did you mean 'allow_nan'?", exit 2) instead of being ignored.
- A check with no contract section reads `SKIP`, never `PASS`, and the summary says so out loud.
- `severity:` can demote a failure to a warning; `--strict` promotes warnings back to failures.
- Exit codes are the CI contract: 0 clean, 1 something failed, 2 scguard could not run.
- 139 tests pass; lint and format are clean.
- The scale, split and `diff` checks are still to come — this stage is the frame they plug into.
- One small thing to know: `severity:` only accepts ids of checks that exist, so a pin for a stage-2 check
  is an error today. That is the plan's own rule; it just means the plan's `severity:` snippet is early.

## Progress

Done. All ten files the brief assigns are written, all seven "done when" items verified with real output
(below), the fresh-reviewer round is complete and its accepted findings are fixed.

## Files changed

All eleven are new; none existed at the base commit, so the diff is purely additions.

| File | Lines | What it is |
| --- | --- | --- |
| `src/scguard/results.py` | 144 | `Status`, `CheckResult`, severity/`--strict` policy, counts, exit codes, JSON envelope |
| `src/scguard/contract.py` | 300 | strict loader for the whole v1 contract, with path-naming errors |
| `src/scguard/report.py` | 66 | human summary and JSON rendering |
| `src/scguard/cli.py` | 157 | argument parsing, read-only open, `check`, exit codes |
| `src/scguard/checks/__init__.py` | 64 | the id registry, `run_checks`, the registry guard |
| `src/scguard/checks/integrity.py` | 93 | `integrity.obs_index_unique`, `integrity.var_index_unique` |
| `tests/conftest.py` | 112 | synthetic AnnData and contract fixtures |
| `tests/test_results.py` | 258 | the result model and the policy table |
| `tests/test_contract.py` | 244 | loader strictness, including the plan's full v1 contract |
| `tests/test_report.py` | 84 | rendering, in both modes |
| `tests/test_cli.py` | 328 | end-to-end: exit codes, both modes, the input left untouched |

Nothing outside the worktree was touched, and no file I do not own was modified.

## Requests for files I do not own

1. **`src/scguard/__init__.py`** — nothing is re-exported, so library users write
   `from scguard.checks import run_checks`, `from scguard.contract import load_contract`. If the public API is
   meant to be `scguard.check(...)`-shaped, that file needs the re-exports; I left it alone.
2. **`pyproject.toml`** — there is no console-script entry point, so the CLI runs as
   `python -m scguard.cli`, not `scguard`. The brief's `[project.scripts] scguard = "scguard.cli:main"` belongs
   to whoever owns that file. Stage 5's clean-venv install will need it.
3. **`docs/progress.md`** — not mine to edit; the stage-1 row needs moving.

## Deviations from the brief

- **The contract loader covers all of v1, not just `integrity:`.** The brief scopes stage 1 to the integrity
  section, but a loader that errors on `representation:` would make the plan's own example contract unusable
  until stage 4, and every user who wrote one early would have to edit it at each stage. The schema knows all
  four sections; only the integrity keys are read by a check today. The plan's full contract is a test fixture,
  so it keeps loading.
- **`severity:` ids are restricted to implemented ids,** as the plan says. See "For the planner" — this is the
  one place where "unknown key is an error" and "a contract written once keeps loading" genuinely conflict,
  and it makes the plan's own `severity:` example exit 2 until stage 2b.

## Decisions made

- **Backed read by default, with a plain read as fallback.** `read_h5ad(..., backed="r")` keeps `X` on disk,
  which stage 2a needs. An `.h5ad` written with `X=None` cannot be opened backed at all, so a failure retries
  unbacked rather than calling a legal file unreadable.
- **A duplicated obs index is `fail`, a duplicated var index is `fail`.** The plan's own `severity:` example
  pins `integrity.var_index_unique: warn`, which only makes sense if the default is `fail`.
- **Three ways to be skipped, all of them `skipped`:** no `integrity:` section, the key absent, or the key set
  to `false`. "You did not ask for this" and "you asked me not to" are the same fact for a reader; neither is
  a pass.
- **An override never revives a skipped check, and never promotes a pass.** `severity: fail` on a check that
  did not run would manufacture a failure out of nothing.
- **`--strict` applies after severity overrides,** so a pinned `warn` still becomes `fail` under `--strict` —
  `--strict` is "today I want everything to count", not an argument with the contract.
- **Exit 2 prints to stderr only and emits no JSON.** The plan's envelope has no error field, so a half-filled
  envelope would be a lie; a consumer keys on the exit code. Flagged for stage 5.
- **An exception escaping a check is exit 2, not exit 1.** Exit 1 would be indistinguishable in CI from a file
  that genuinely failed, which is the exact confusion this tool exists to prevent.
- **Messages name at most five duplicated labels**, then say how many more. A message is for a human.
- **`check` and `diff` share a parent parser** carrying `--contract`, `--json`, `--strict`, so stage 4 adds
  `diff` without re-declaring them or letting the two drift.

## Test summary

**Full suite, through the dashboard's test queue** (`test_queue.py run --cores 2`), QUEUE_EXIT=0:

```
139 passed, 0 failed, 0 skipped, 0 errors
```

(`addopts = "-q"` plus the queue line's own `-q` makes `-qq`, which hides the count line; the 139 is the count
of progress characters, all of them dots. A direct `pytest tests -p no:randomly` run prints `139 passed`.)

The recorder prints `[test-record] not recording this run: linked git worktree`, so these runs are absent from
`.mc/test-runs.jsonl` by design.

**Lint**, both clean:

```
ruff check .          All checks passed!              exit 0
ruff format --check . 22 files already formatted      exit 0
```

### The seven "done when" items, with real output

1. **Imports resolve inside the worktree.**
   `python -c "import scguard; print(scguard.__file__)"` →
   `...\.worktrees\stage1\src\scguard\__init__.py`. Not the main checkout.

2. **`pytest tests` is green.** 139 passed, 0 failed (above).

3. **Lint and format are clean.** Exit 0 and exit 0 (above).

4. **A duplicated obs index fails, and the message names the label.**

   ```
     FAIL  integrity.obs_index_unique  obs index has 1 duplicated label(s) over 2 of 4 rows: 'cell_0'
     PASS  integrity.var_index_unique  var index is unique across 2 columns

     1 failed, 0 warned, 1 passed, 0 skipped
   ```
   EXIT=1. With `--json`, the envelope carries `"counts": {"pass": 1, "warn": 0, "fail": 1, "skipped": 0}`
   and `"exit_code": 1`, EXIT=1. anndata's "names are not unique" `UserWarning` goes to stderr, so `--json`
   stdout stays parseable.

5. **`severity:` demotes it; `--strict` promotes it back.**
   With `severity: {integrity.obs_index_unique: warn}` → `WARN`, `0 failed, 1 warned, 1 passed, 0 skipped`,
   **EXIT=0**. Add `--strict` → `FAIL`, `1 failed, 0 warned, 1 passed, 0 skipped`, plus
   `--strict: warnings were promoted to failures`, **EXIT=1**.

6. **An unknown contract key is an error that names it.**
   `integrity: {allow_nam: false}` → stdout empty, stderr
   `scguard: error: unknown key 'allow_nam' at integrity.allow_nam (did you mean 'allow_nan'?)`, **EXIT=2**.

7. **A missing section is skipped, not passed.**
   A contract of only `version: 1` →

   ```
     SKIP  integrity.obs_index_unique  no `integrity:` section in the contract
     SKIP  integrity.var_index_unique  no `integrity:` section in the contract

     0 failed, 0 warned, 0 passed, 2 skipped
     a skipped check did not run; it is not a pass
   ```
   **EXIT=0**.

## Self-review

One fresh read-only reviewer subagent, no prior context, given the plan, the brief and the diff, asked how
this fails on its first real run. Eleven findings; seven fixed, four rejected.

**Fixed**

| # | Finding | Fix |
| --- | --- | --- |
| 2 | A legal `.h5ad` with no `X` (data in `layers`) cannot be opened backed: exit 2 on a valid file | `open_adata` falls back to an unbacked read; `test_an_h5ad_without_x_is_still_readable` |
| 3 | Any exception inside a check escaped `main()`: traceback, and `--json` promised an envelope stdout did not carry | catch-all → exit 2 with a "this is a bug in scguard, not a verdict" line; `BrokenPipeError` handled too |
| 4 | A non-ASCII label plus redirected stdout on Windows is cp1252: `UnicodeEncodeError` took the run down | `_write_out` degrades the label via `backslashreplace`; tested in a subprocess with `PYTHONIOENCODING=cp1252` |
| 5 | Nothing checked that the ids produced match `CHECK_IDS`; a check silently dropped from the registry would read as a clean run | `CheckRegistryError` guard in `run_checks` — duplicate id, unregistered id, or a registered check that did not run, all exit 2 |
| 6 | A contract with the same key twice loaded silently, last one winning — both keys known, so key-name strictness never saw it | `_StrictLoader` rejects duplicate keys and names the line |
| 7 | A quoted `"false"` was truthy and `[]` was falsy, so either could decide whether a check runs | `_BOOL` on all five boolean keys: "expected true or false at `<path>`" |
| 9 | Detail keys were axis-dependent (`n_obs`/`n_var`), so a consumer could not read both checks the same way | `axis`, `n_labels`, `n_duplicated_labels`, `n_affected`, `duplicated_labels` |

**Rejected, with reasons**

| # | Finding | Why not |
| --- | --- | --- |
| 1 | Backed mode still materialises `layers`, `obsm`, `obsp`, `varm`, so a real file with a neighbour graph is largely read into memory anyway | True, and documented in `open_adata`. Plain `read_h5ad` is strictly worse (it adds `X`), and stage 2a needs backed slicing. Escalated below rather than changed blind. |
| 8 | A zero-row or zero-column `.h5ad` passes the uniqueness checks | An empty index *is* unique. Shape is `integrity.shape`, stage 2a per the plan; failing it here would put the verdict under the wrong id. |
| 10 | Exit 2 emits no JSON even in `--json` mode | Deliberate, and now tested. The plan's envelope has no error field; inventing one here would make stage 5's real decision harder. Flagged for stage 5. |
| 11 | A `false` requirement reads as `skipped` rather than `pass` | That is the plan's rule, and the brief's. Working as designed. |

The reviewer also confirmed, by reading the code: severity and `--strict` precedence matches the plan and the
brief; the exit code and the envelope's `exit_code` always agree; the input file is genuinely untouched and the
h5py handle released (the file is deletable immediately afterwards on Windows); UTF-8-BOM contracts load, UTF-16
gives a clean exit 2, CRLF is fine; every version-typing rejection names its path; integer and mixed-dtype
indices stringify deterministically.

Tests the reviewer's findings added: X-less file, non-ASCII labels through a cp1252 console, an exception
inside a check, a vanished registered check, exit 2 under `--json`, duplicate YAML keys, a repeated top-level
section, boolean strictness across nine spellings, every boolean key in the schema actually typed, backed and
in-memory agreeing check-for-check on the same file, and two subprocesses with different `PYTHONHASHSEED`
agreeing byte for byte. Three weak assertions the reviewer caught (`assert "2 failed" not in out`-style
negatives that would pass on an empty string) were replaced with positive ones, and
`test_json_mode_prints_no_human_summary` now parses the JSON instead of just grepping it.

Two test-hygiene fixes of my own, found while fixing the above: `from conftest import ...` in two test modules
resolved to the *root* `conftest.py` under pytest's importlib import mode and only worked through `sys.path`
ordering — replaced with a `build_adata` fixture and a module-local constant.

## For the planner

1. **`severity:` ids versus unknown-key strictness — worth a ruling, not blocking.** The plan is explicit
   ("only for ids that exist (a typo is an error)"), so the loader rejects an id that is not an implemented
   check. The plan's own full sample contract has `severity: {}` and loads fine (it is a test fixture,
   `test_the_plan_contract_loads`); it is the plan's short `severity:` *example* at line 59, which pins
   `representation.x_kind: fail`, that is exit 2 today. The options:
   - (a) keep it strict — a typo'd id is caught, but a forward-looking contract is unusable until stage 4;
   - (b) accept any id matching `^[a-z_]+\.[a-z_]+$` and warn about unrecognised ones — a contract survives
     every stage, at the cost of letting `integrity.obs_index_uniqe` silence nothing, silently;
   - (c) **(recommended)** keep it strict, and list the full stage-4 id set in `CHECK_IDS` now as
     "known but not yet implemented", so a pin resolves and an actual typo still errors.
   I did not pick (c) myself because it would mean writing ids for checks whose semantics stage 2–4 may change,
   and ids are append-only and never renamed.
2. **The backed-open strategy, before stage 2a.** `backed="r"` keeps `X` on disk but anndata still reads
   `layers`, `obsm`, `obsp` and `varm` into memory at open time. For stage 1 that is pure cost: these checks
   read only `obs_names` and `var_names`. A multi-GB file with a neighbour graph may be read almost entirely
   into memory for a check that needed two indices. The real fix is reading `obs`/`var` straight from the HDF5
   file with `h5py` (already a transitive dependency) and only opening the AnnData when a check needs a matrix.
   That is a stage-2a design decision, not a stage-1 patch, so I documented the limit in `open_adata` and left
   it alone.
3. **The two files I need but do not own:** the `[project.scripts]` entry point in `pyproject.toml` (without it
   there is no `scguard` command, only `python -m scguard.cli`) and the `docs/progress.md` row.

## Risks

- **The entry point is missing**, so nothing on this branch proves the installed `scguard` command works. The
  CLI is exercised as `python -m scguard.cli` in a real subprocess, which covers everything except the script
  shim itself. Stage 5's clean-venv install is the first run that would catch it.
- **The JSON envelope is now a compatibility surface** that stage 2a will extend, but nothing version-gates the
  `details` keys. `schema_version` is 1 and the brief makes ids append-only; the detail keys inside each check
  have no such rule yet. Worth a line in the plan before a consumer depends on them.
- **The registry guard raises rather than reports.** A dropped check is exit 2 with no envelope, which is the
  safe direction, but it means a packaging mistake looks like a crash rather than a diagnosis.

## Blocked

Nothing.
