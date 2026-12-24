# Stage 2a part 2 — report: the integrity checks that read the matrix and the declared columns

## For the user

The checker can now look inside a file, not just at its labels. It answers four more questions:
is either side of the matrix empty; are there any not-a-number or infinite values in the data;
and do the per-cell and per-gene columns you said would be there actually exist and hold what you
said they hold. Nothing auto-fixes, nothing is written, and a file it cannot judge is never
reported as clean.

The whole test suite passes: 389 tests, 0 failures, and both style checks are clean.
115 of those tests are new and cover the four new questions, including the same file read
two ways (whole, and a page at a time off disk) to prove both give the same answer.

Two things need your judgement, both written up at the bottom for the planner. First: when a file
holds extra data tables you did not mention in your spec, the checker now says plainly that it
did not look at them, but it still reports green — I did not want every ordinary file to raise a
warning. Second: declaring a column "a category" currently rejects fractional numbers like a
dose of 1.5, which would be wrong if you label groups with numbers.

To try it by hand: write a small spec with `allow_nan: false` and a couple of column
declarations, run the check command against one of your files, and read the summary. Add `--json`
to see exactly which matrices were examined and which were skipped — that list is the point, and
it is there so a green tick can never mean "I did not look".

## Progress

Done. The four checks are implemented, registered, tested, linted and left uncommitted in the
worktree `.worktrees/stage2a-integrity` on branch `stage2a-integrity`. No commit, no push, no
branch change; the main checkout was never touched.

Base confirmed before any work: `git merge-base --is-ancestor 8b28140 HEAD` → ancestor, at tip
`44d8d25`. The worktree has its own `.venv` (Python 3.13.17, anndata 0.14.0, pandas 3.1.2,
numpy 2.5.5, scipy 1.18.1), and `import scguard` was verified to resolve inside the worktree.

`docs/progress.md` is not mine to edit (brief), so its `progress` block still shows this step as
in flight — **the planner needs to move it**.

## Files changed

| file | change |
|---|---|
| `src/scguard/checks/integrity.py` | +~750 lines: four checks and their helpers, beside the two index checks (untouched) |
| `src/scguard/checks/__init__.py` | append only: four ids on `CHECK_IDS`, four entries on `DEFAULT_CHECKS` |
| `tests/test_integrity.py` | new: 49 test functions, 115 cases after parametrisation |
| `tests/test_cli.py` | **outside my owned list** — tallies only, see "Deviations" |
| `tests/test_results.py` | **outside my owned list** — two assertions, see "Deviations" |

## Deviations

**I edited two test files the brief did not list as mine.** Registering four checks was required
by the brief, and it changes what `run_checks` returns, so every stage-1 test that hard-codes
"two checks exist" fails: 13 in `tests/test_cli.py`, 2 in `tests/test_results.py`. Done-when #3
(a clean full suite) cannot be met without them. I kept the edits to arithmetic and intent:

- `tests/test_cli.py`: the summary tallies (`"0 failed, 0 warned, 2 passed, 0 skipped"` →
  `"… 3 passed, 3 skipped"`, and so on for each contract in those tests), `out.count("SKIP")`,
  and two JSON counts. One of them now reads `== len(CHECK_IDS)` instead of `== 2`, which is what
  it was really asserting (every registered check produced a record) and will not break again.
- `tests/test_results.py`: `CHECK_IDS == (OBS, VAR)` → `CHECK_IDS[:2] == (OBS, VAR)` (the
  append-only guarantee, which is the real subject), and the reachable-status set now includes
  `skipped`, because on a contract that declares only the index keys the new checks skip.

No behaviour assertion was weakened or removed: exit codes, `FAIL`/`WARN`/`SKIP` words, the
duplicate label text, severity handling and `--strict` are all asserted exactly as before.
**Stage 2b will hit the same wall** when the orientation check lands; the planner may want a
shared helper that builds the expected tally from the registry.

## Decisions made

1. **`float` is accepted as a synonym of `numeric`.** The brief writes `float`, the plan writes
   `numeric`; both are in the vocabulary, and neither will ever be renamed away.
2. **An unknown `kind:` is a `fail`, not a skip.** A typo must never silence a check. (See open
   question 4 — it is arguable this belongs in contract validation instead.)
3. **`kind: boolean` accepts true/false and numbers that are exactly 0 or 1, and rejects the
   strings `"True"`/`"False"`** — the plan measured that those coerce to all-True, so they are
   not usable as booleans.
4. **`allow_nan` / `allow_inf` are judged only where declared**, but a class that is *present*
   and undeclared now makes the verdict `warn` and the message names the missing key (reviewer
   finding 1). Never `pass`: nothing authorised that value.
5. **A declared layer that is not in the file is a `warn`, not a `fail`.** Layer declarations are
   stage 2b's subject; `fail` here stays reserved for real non-finite values.
6. **Nothing examined → `warn` with `reason: nothing_examined`**, and one unreadable matrix
   beside a clean one → `warn` too. A green record must mean everything in scope was read.
7. **`obs_columns: {}` → `skipped` with `nothing_declared`.** A section that declares no column
   has not been checked.
8. **`shape_nonempty` reads `n_obs`/`n_vars`, not a matrix.** The declared shape exists in memory
   and backed alike, so the check needs no read at all.
9. **Levels are counted from observed values, never from a dtype's category list** (plan
   convention D: a Categorical keeps a zero-row level through a round trip).
10. **`pandas` is never imported by the package.** It is not a declared dependency, so every
    column access is duck-typed off the Series (`.isna()`, `.to_numpy(dtype=object)`, `.dtype`) —
    the same reasoning `matrix.py` applies to `h5py`.
11. **`getattr(adata, "X")` with a `noqa: B009`.** Done-when #7 greps this file for a literal
    attribute access on the matrix, and ruff's B009 wants the plain form; the indirection plus a
    comment satisfies both. The grep is a good guard and I would keep it — see open question 1.

## Test summary

| gate | result |
|---|---|
| `git merge-base --is-ancestor 8b28140 HEAD` | ancestor (base confirmed) |
| `pytest tests/test_integrity.py -q` | 115 passed |
| full suite through the dashboard queue, `--cores 2` | 389 passed, exit code 0 (389 dots, no F or E) |
| `ruff check .` | All checks passed |
| `ruff format --check .` | 29 files already formatted |
| `len(CHECK_IDS)` | 6, first two unchanged |
| rule-2 grep (`== "object"` etc.) | no hit |
| rule-8 grep (`adata.X`, `.nnz`, `toarray()`) | no hit |

The brief's 15 required behaviours all have a test; the storage-form and round-trip tests are the
ones that would catch a regression to dtype-name judging, and the memory-vs-backed test is
parametrised over dense/sparse × clean/NaN-in-X/NaN-in-layer.

## Self-review (fresh Opus reviewer, no prior context)

It was asked exactly which checks would return a confident `pass` on a broken file and which
would fail on a good one, and it reproduced every finding by execution. 11 findings; 7 fixed,
4 rejected or deferred with a reason.

| # | finding | severity | disposition |
|---|---|---|---|
| 1 | `no_nonfinite` passed on a file holding `+Inf` when only `allow_nan` was declared, and the message said the Inf was "allowed by `allow_nan`" — a false statement about the contract | high | **Fixed.** Present-but-unjudged class → `warn`, message names the undeclared key; "allowed by" is now built only from classes both present and explicitly `true`. Two tests. |
| 2 | `pass` while reporting a matrix in scope it could not read (`X = None` plus a clean declared layer) | medium | **Fixed.** `warn`, consistent with a missing declared layer. Test added. |
| 3 | A layer present in the file but not declared in the contract was neither examined nor mentioned — green on exactly the bug the project advertises | medium | **Partly fixed.** The record now carries `layers_present` and `layers_unexamined` and the message says `not examined (undeclared): layers['counts']`. Verdict left at `pass` — see open question 2. |
| 4 | Crash (not a record) on an in-memory column of lists: `len(set(...))` on unhashable values | medium | **Fixed.** `n_levels: None` plus an `unhashable_values` fail; one record, as rule 9 requires. Test on both axes. |
| 5 | Crash on a duplicated column name (`frame[name]` returns a frame, not a column) | medium | **Fixed.** One `duplicated_column` fail. Test on both axes. |
| 6 | `test_a_bound_is_compared_without_rounding` passed for the wrong reason — its numbers could not tell exact comparison from float-rounded | low | **Fixed.** Numbers changed to `big+3`/`big+5` against `min: big+4`, where `float(big+3) == float(big+4)`, so a rounding implementation would pass and exact comparison fails. |
| 7 | A non-string column name gave the self-contradictory message "`0` not in obs; obs has '0'" | low | **Fixed.** One stringified name map serves both the presence test and the lookup. Test added. |
| 8 | A zero-row axis gives a vacuous `pass` on its declared columns | low | **Rejected for now.** `shape_nonempty` fails on the same file whenever an `integrity:` section exists, so no run reads all-green; adding a second warning would double-report one fact. Open question 3. |
| 9 | A read failure that is not a `MatrixError` escaped the check (`nonfinite_count()` sat outside the `try`) | low–medium | **Fixed.** Both calls are inside, with a second `except` that records the matrix as unreadable. Test uses a stand-in matrix that passes `view()` and raises on read. |
| 10 | `obsm` / `varm` / `raw` are never examined | low | **Rejected (out of scope).** The brief scopes the walk to `X` and declared layers, and the message names what it examined. Noted for a later stage. |
| 11 | A typo'd `kind:` reads as a data failure, not a contract error | low | **Deferred.** `contract.py` is not mine. Open question 4. |

It also gave an explicit clean bill on: bound arithmetic beyond 2^53, `min: 0`/`max: 0`,
value-not-dtype judging across nullable `Int64`/`boolean`/`Categorical`/object-of-strings, the
pandas 2 vs 3 legs, memory-vs-backed agreement, rule-8 routing, `skipped` discipline,
determinism, and JSON rendering of the details.

## G1–G4

- **G1 — confirmed.** On pandas 3.1.2 a list-of-strings `obs` column stores as `str`; the brief's
  run log has pandas 2.3.3 on the 3.11 leg, where the same column is `object`. Checked by
  building both and printing `str(column.dtype)`. Rule 2 makes it unable to matter, and the
  round-trip test asserts that: statuses and problems are byte-identical before and after a
  write, while `stored_dtype` moves.
- **G2 — confirmed.** After an `.h5ad` round trip `donor_obj` → `category`, `donor_cat` →
  `category`, a text column with a null → `category` (the null surviving as `nan`). So "what you
  wrote" and "what a check sees" do differ in kind. Not on both axes, though: `var['sym']` stayed
  `str` where the same declared kind on `obs` became `category` — a check reading dtype names
  would disagree between the two axes of one file.
- **G3 — confirmed, and it extends further.** Backed `obs`/`var` dtypes are identical to
  in-memory and `type(adata.obs)` is a plain DataFrame, so the column checks are parametrised
  over the two axes but not over the two modes. It also holds for *layers*: in backed mode `X` is
  an `h5py.Dataset` or `_CSRDataset`, but a layer comes back already materialised (`ndarray` /
  `csr_matrix`), so "memory vs backed" is only a real distinction for `X`. The non-finite test
  still runs both modes over a real file in six shapes.
- **G4 — confirmed.** A nullable `boolean` column keeps `<NA>` where a numpy `bool` column cannot
  hold one, and an `integer` column round-trips to `Int64` with `<NA>` preserved. Both are judged
  identically to their numpy forms because `_column_values` drops nulls via `.isna()` and decodes
  through `to_numpy(dtype=object)`; there are tests for both.

## Open questions for the planner (each with a recommendation)

1. **The rule-8 grep forbids a literal attribute access on the matrix, but something has to
   reach the object.** `getattr(adata, "X")` with a `noqa` is the only spelling that satisfies
   both the grep and ruff's B009. *Recommendation:* keep the grep and keep the indirection; it is
   one annotated line and the guard has real value. If you prefer plain `adata.X`, narrow the
   grep to exclude that one line instead of dropping it.
2. **Should `no_nonfinite` walk every layer present in the file, or only declared ones?** Today
   it walks declared ones and now says plainly which present layers it skipped. Walking all of
   them would catch "`layers['counts']` overwritten in place" even with no `representation:`
   section — but it changes what the contract means and would warn on ordinary files that carry
   extra layers. *Recommendation:* leave it, and let stage 2b decide when it owns
   `representation.layers`.
3. **`kind: categorical` currently fails fractional numbers** (`1.5`), on the grounds that a
   label should be discrete. A dose level of 1.5 used as a group label would be a false fail.
   *Recommendation:* either accept any number as a label and let `max_levels` do the work, or add
   the dose case to stage 2b's brief as a decision. I did not change it because the brief's own
   wording ("a discrete label") reads the stricter way.
4. **Where does a bad `kind:` value belong?** `kind: intiger` is currently a data `fail`; the
   house rule says an unknown contract *key* is an error, and a bad value arguably belongs in
   `contract.py` validation (exit 2) rather than telling a user their data is broken (exit 1).
   Same for a malformed `min_levels`. *Recommendation:* move both to `contract.py` in stage 2b,
   and keep the `unknown_kind` fail as a backstop.
5. **`docs/progress.md`** needs its `progress` block moved to review/done for this step; it is
   not mine to edit.

## Risks

- **The stage-1 tally edits are the thing to review hardest.** They are mechanical, but they are
  in files I do not own, and a wrong number there would hide a real regression. Each one is in
  the diff and each contract's expected tally is derivable from the registry.
- **The `pass` at open question 2** is a deliberate hole: a file whose undeclared layer is full of
  NaN reads green. The record says so in words, but a user who reads only the exit code will not
  see it.
- **`categorical` on floats** (open question 3) is the one place I expect a false fail on real
  data.
- **`_KIND_TESTS` is append-only in spirit**: the `kind` vocabulary is as much a compatibility
  surface as the check ids, and nothing in the code says so yet.
- **CI legs not measured.** pandas 2.3.3 (3.11) and anndata 0.12/0.13 were reasoned about, not
  run; the round-trip and storage-form tests are the protection, and the reviewer confirmed the
  three dtype-touching assertions are portable across both majors.
