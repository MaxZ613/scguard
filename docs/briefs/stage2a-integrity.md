# Stage 2a part 2 — the integrity checks that read the matrix and the declared columns

Read [COMMON.md](COMMON.md) first; it holds the standing rules (own venv, base commit, never
commit, lint, decide-don't-ask). This brief adds only what is specific to this step.

- **Branch:** `stage2a-integrity`, in your own worktree.
- **Base:** the tip of `stage2a-integrity`, which must have `8b28140` as an ancestor. Check with
  `git merge-base --is-ancestor 8b28140 HEAD` before anything else.
- **Model:** Opus. **Budget:** 3 hours including queue time.

## Why this is its own step, and what it is not

`matrix.py` landed in part 1 and is **merged and green on all three CI legs**. This step is its
first real consumer: four checks that judge a file against the `integrity:` section of a contract.

It does **not** include the orientation check. That one catches a genes-by-cells matrix, it is the
most valuable check in the package, and it needs a contract key that does not exist yet — it gets
its own brief after this one. If you find yourself writing anything about transposition, stop; it
is not yours.

## Owned files

| file | what |
|---|---|
| `src/scguard/checks/integrity.py` | extend — four new checks beside the two index checks |
| `src/scguard/checks/__init__.py` | **append only** — new ids and new entries in `DEFAULT_CHECKS` |
| `tests/test_integrity.py` | extend |
| `docs/briefs/stage2a-integrity-report.md` | new — your report |

**Not yours, and do not edit:** `src/scguard/matrix.py` (use it; if it cannot answer something you
need, that is a report item, not an edit), `contract.py` (every key this step needs already
exists — see below), `results.py`, `report.py`, `cli.py`, `tools/`, the root `conftest.py`,
`pyproject.toml`, `CLAUDE.md`, `docs/plan.md`, `docs/progress.md`, `COMMON.md`.

`CHECK_IDS` is a compatibility surface: **append** to the tuple, never reorder or rename the two
ids already in it. `run_checks` already fails when a registered check does not run, so every id
you add must also go into `DEFAULT_CHECKS`.

## Seen (observed, with how)

- **The contract keys already exist.** `grep -n '"integrity"' -A 10 src/scguard/contract.py`
  shows `require_unique_obs_index`, `require_unique_var_index`, `allow_nan`, `allow_inf`,
  `obs_columns` and `var_columns`, the last two being `_FreeSection(_COLUMN_SPEC)` where
  `_COLUMN_SPEC` accepts `kind`, `min_levels`, `max_levels`, `values`, `min`, `max`.
  **This step adds no contract key.** If you think you need one, you have left your scope.
- **The skip pattern to copy** is `_check_index_unique` in `checks/integrity.py`: `section_absent`,
  `key_absent`, `not_required`, each returning `Status.SKIPPED` with a `reason` in the detail.
- **`matrix.view(obj, name=...)` is the only way to touch a matrix.** It gives `nonfinite_count()`
  -> `.n_nan`, `.n_posinf`, `.n_neginf`, plus `shape`, `dtype`, `is_sparse`, `is_backed`. Read its
  module docstring before you use it. `view(None)` raises `MatrixError`.
- **`anndata.layers` iterates `X` as the key `None`** (see `CLAUDE.md`). Filter `None` out.
- **CI runs pandas 2.3.3 on the 3.11 leg and pandas 3.1.2 on 3.12 and 3.13.** Read from the run
  log, not assumed. This is the whole reason for rule 2 below.

## Guess (unconfirmed — confirm or reject each, in the report)

- **G1. The two pandas majors store a string `obs` column differently** — pandas 3 may give a
  `str` dtype where pandas 2 gives `object`, before or after a write/read round trip. Confirm what
  your venv does; rule 2 is designed so the answer cannot matter, but say what you saw.
- **G2. A column written as object-of-strings may come back as a pandas `Categorical`** after an
  h5ad round trip, so "what you wrote" and "what a check sees" may differ in kind.
- **G3. Backed mode does not change `obs`/`var` at all** — part 1 measured that anndata
  materialises the annotations at open. If so, "in memory and backed" is only a real distinction
  for the non-finite check, and the column checks need it only once. Confirm before deciding how
  wide to parametrise.
- **G4. A nullable `BooleanDtype` column behaves unlike a numpy `bool` one** under
  `.unique()`/`.isna()`, and an `integer` column may arrive as nullable `Int64`.

## The four checks

| id | contract keys | what it judges |
|---|---|---|
| `integrity.shape_nonempty` | none (see below) | neither axis is empty |
| `integrity.no_nonfinite` | `allow_nan`, `allow_inf` | no NaN / no Inf in `X` and declared layers |
| `integrity.obs_columns_declared` | `obs_columns` | every declared `obs` column exists and fits its spec |
| `integrity.var_columns_declared` | `var_columns` | the same on `var` |

`shape_nonempty` is the one check with **no key of its own**: it runs whenever the `integrity:`
section is present, and is `skipped` with `section_absent` when it is not. Deliberate — a
zero-length axis makes every other verdict vacuous, and there is no contract under which zero
cells is the intended answer. `integrity: {}` runs it; that is intended too.

## Non-negotiable rules

1. **A check reports the set it looked at.** `no_nonfinite` must name, in its detail, every matrix
   it examined and every declared layer it could not find. A check that quietly examined only `X`
   and returned `pass` is the failure this package exists to catch.
2. **Judge a column by its values, never by the name of its dtype.** No comparison anywhere
   against `"object"`, `"category"`, `"str"`, `"bool"` or any other dtype string. Ask what the
   values *are*: are they integral, are they within bounds, how many distinct non-null ones are
   there. The stored dtype goes in the detail as information, never in the verdict. This is what
   makes the pandas-major difference (G1) unable to change a result, and it is the same rule the
   plan's convention section argues for.
3. **`kind` means "usable as", not "stored as".** An `integer` column stored as float64 holding
   integral values passes; one holding `1.5` fails. A `categorical` column stored as
   object-of-strings passes. Report the stored dtype and the reason, so a user can see why.
4. **A declared column that is absent is a `fail`**, naming the column and listing (capped) what
   `obs` does have. You declared it; it is not there.
5. **A null in a declared column is a `fail`**, with the count. Reason: a null in a column someone
   declared is a silent bug by definition, and the split checks in stage 3 will depend on it.
6. **A value outside a declared `values:` set is a `fail`; a declared value that never appears is
   a `warn`.** Both report the offending or missing values, capped. The asymmetry is deliberate:
   an unexpected label is wrong, a missing one is often a legitimate subset.
7. **`min`/`max` are inclusive**, and are compared against the column's own values with no
   rounding. `min_levels`/`max_levels` count **distinct non-null** values and are inclusive too.
8. **Every matrix read goes through `matrix.view`.** Never `adata.X` directly, never `.nnz`, never
   `toarray()`. A backed file must give the same verdict as the same file in memory.
9. **One result record per check id, always.** Four ids in, four records out, whatever the file
   looks like; no check returns two records or none.
10. **Checks never print and never exit.** They return `CheckResult`.

## Tests (`tests/test_integrity.py`, extending what is there)

Every behaviour below needs a test that fails if the behaviour is removed. Reuse the existing
fixtures; add new ones as synthetic data only (`cell_0`, `gene_0`, `donor_A`).

1. Each of the four checks: `skipped` with `section_absent` when `integrity:` is missing, and
   (except `shape_nonempty`) `skipped` with `key_absent` when its own key is missing.
2. `shape_nonempty`: passes on a normal file; fails on zero cells; fails on zero genes; the detail
   names which axis.
3. `no_nonfinite`: passes on a clean matrix; fails on a NaN in `X`; fails on an Inf in `X`; fails
   on a NaN in a declared layer while `X` is clean; passes when `allow_nan: true` and a NaN is
   present; reports a declared layer that does not exist without crashing.
4. `no_nonfinite` gives the same verdict in memory and backed, on the same file, for a NaN in `X`
   and for a NaN in a layer. Sparse and dense both.
5. `kind: integer` passes on int64, passes on float64 holding integral values, fails on 1.5.
6. `kind: categorical` passes whether the column is stored as object-of-strings or as a pandas
   Categorical — build both and assert the same verdict.
7. `kind: float` / `text` / `boolean`: one passing and one failing case each.
8. `min_levels` / `max_levels`: at the boundary (equal passes), and one either side.
9. `values`: an extra label fails; a declared label that never appears warns; both name the
   values.
10. `min` / `max`: inclusive at the boundary, failing just outside.
11. A declared column absent from `obs` fails and names it.
12. A null in a declared column fails and counts the nulls.
13. `var_columns` gets the same treatment as `obs_columns` — parametrise over both axes rather
    than writing the suite twice, and assert the two axes produce **identical detail keys**.
14. A contract declaring several columns where one is bad reports every column's outcome in the
    detail, not just the first.
15. All four checks run through `run_checks` together on one file and produce exactly four
    records with the four expected ids.

## Self-review

Before reporting, start **one fresh Opus reviewer** with no prior context. Give it the plan, this
brief and your diff, and ask it specifically: **"which of these checks would return a confident
`pass` on a file that is actually broken, and which would fail on a file that is fine?"** Record
every finding as fixed or rejected with a reason.

## Done when

Each of these runs clean, once:

1. `git merge-base --is-ancestor 8b28140 HEAD`
2. `.venv/Scripts/python.exe -m pytest tests/test_integrity.py -q`
3. the full suite through the dashboard queue, exactly as `CLAUDE.md` section writes it
4. `.venv/Scripts/python.exe -m ruff check . && .venv/Scripts/python.exe -m ruff format --check .`
5. `.venv/Scripts/python.exe -c "from scguard.checks import CHECK_IDS; print(len(CHECK_IDS))"`
   prints `6`, and the first two entries are still the two index ids in their original order
6. `grep -nE '== *.(object|category|str|bool)' src/scguard/checks/integrity.py` finds no code hit
   (rule 2) — prose is fine
7. `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)' src/scguard/checks/integrity.py` finds no code
   hit (rule 8). It forbids *reading through* `X` (`adata.X[0:5]`, `adata.X.data`), not handing
   the object to `view()`, which no check can avoid. *(Corrected after the first build, which
   the original spelling pushed into `getattr(adata, "X")  # noqa: B009` -- the only form that
   satisfied both the grep and ruff.)*

## Report

`docs/briefs/stage2a-integrity-report.md`, following the shape COMMON.md describes: the
**For the user** box first (at most ~12 plain lines, no code names, real test numbers, what needs
judgement, what to try by hand), then progress, files changed, decisions, test summary, the
self-review findings and their disposition, G1–G4 confirmed or rejected, open questions, risks.
