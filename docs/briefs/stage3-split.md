# Step 3: split hygiene -- did the train/test split actually separate anything?

**Base:** `d66e947` must be an ancestor of your `HEAD`
(`git merge-base --is-ancestor d66e947 HEAD`). Wrong base: stop.
**Model:** Opus. **Budget:** 3 hours of wall clock, queue time included.
**Read first:** [COMMON.md](COMMON.md), then `docs/plan.md`, then the paragraph below on convention E,
which is the whole reason this step is Opus and not Sonnet.

## What this step is

Three checks on how a file's train/val/test split is recorded. The bug being hunted is **donor
leakage**: the same donor's cells on both sides of the split, so a model is scored on people it was
trained on and every metric is optimistic. Nothing raises. The split column looks perfect.

## Convention E, which you must not re-create

The project's own bug class, written down because this project nearly shipped it:

```python
>>> bool("False")
True
```

A non-empty string is truthy. A split column that was round-tripped through a CSV, or written as an
h5ad categorical, holds the *strings* `"True"` and `"False"` -- and a partition check written the
obvious way reads every single cell as train, finds complete coverage, and returns a confident
**pass on a split that does not exist**. That is the exact shape of bug this whole package exists to
catch, which makes writing it here the one unforgivable outcome of this step.

So: **a text form is never accepted as a boolean.** Not `"True"`, not `"False"`, not `"true"`, not
`"0"`. A declared boolean column holding text is a hard **`fail`** whose message says what was found
and that quoting is the likely cause -- never a coercion, never a warn, never a pass.

Do not write your own value predicates for this. `src/scguard/values.py` exists as of the base
commit and holds the shared ones, promoted out of the integrity checks precisely so that both
modules judge a value the same way. Read it first; it is about 130 lines. You will want:

* `usable_as_boolean(value)` -- true/false, or a number that is exactly 0 or 1. **This is the one
  that refuses `"False"`.** Judge every declared boolean column with it.
* `is_boolean_value`, `is_label_value`, `is_integral`, `is_text_value`, `is_number_value`,
  `as_real` -- the rest of the vocabulary. A boolean is deliberately not a number.
* `column_values(column)` -- a column's non-null values as plain objects, plus a null count. **Use
  this to read every column.** It decodes a pandas Categorical to the labels it stands for, which
  is the only reason the two pandas majors in CI cannot change a verdict; reading a column any
  other way quietly loses that, and your G2 and G3 both land on it.
* `plain`, `capped`, `named_values`, `MAX_NAMED_VALUES` -- the detail and message conventions, so
  your records read like the integrity ones rather than near-like them.

`tests/test_values.py` pins all of it, convention E first; read those 62 tests before writing your
own, and do not restate them. If one of these is missing something you need, say so in your report
rather than defining a second opinion next door.

## Three checks

| id | contract keys | what it catches |
|---|---|---|
| `split.partition` | `columns`, `boolean_columns`, `require_partition` | a split that does not partition the cells |
| `split.no_overlap` | `no_overlap_on` | **donor leakage -- the headline** |
| `split.stratum_coverage` | `min_groups_per_stratum` | a stratum resting on one donor |

**`split.partition`.** Two spellings of the same thing. `columns:` names one obs column holding the
label (`train`/`val`/`test`); `boolean_columns:` names several (`is_train`, `is_test`), one per
split. With `require_partition: true`, every cell belongs to exactly one split: no cell unassigned,
no cell in two. Report the counts per split and the number of cells in neither or both. An unassigned
cell is not automatically a bug -- a held-out pool is legitimate -- so without `require_partition`
report the coverage and pass; with it, fail and name the cells.

**`split.no_overlap`.** For each column named in `no_overlap_on` (`donor_id`, `batch`, `subject`),
take the set of its values per split and intersect. **Any non-empty intersection is a `fail`**, and
the message names the overlapping groups (capped -- `integrity.py` has the capping convention
already; match it) and which splits they straddle. This is the check the package was pitched on;
it does not warn.

**`split.stratum_coverage`.** Within each split, how many distinct groups does each
`no_overlap_on` column have? Fewer than `min_groups_per_stratum` is a `warn`: a test split drawn from
one donor is not wrong, it is just not measuring what its owner thinks. Name the thin strata.

## Rules

1. **No matrix is read.** This step judges `obs` columns, nothing else. The one check here that
   touches `X` is no check at all.
2. **Shared predicates come from `scguard.values`** (above). No second opinion on what a boolean is.
3. **Missing section or key: `skipped`, never `pass`**, with `section_absent` / `key_absent` /
   `not_required` spelled exactly as `integrity.py` spells them.
4. **A declared column that is not in `obs` is named and is not a pass.** Same for a column that is
   entirely null.
5. **Report the sets, not just the verdict**: per-split counts, the overlapping values, the thin
   strata. A user disputing a leakage verdict must see which donors.
6. **A `fail` message names the fix** in the user's terms -- "donor_A and donor_C appear in both
   train and test; split on donor before splitting on cell" beats restating the rule.
7. **Deterministic:** every set you report is sorted, every cap is applied the same way twice. Python
   set iteration order is not an ordering.
8. One record per id, nothing printed, nothing exited, input never mutated.

## Files you own

- `src/scguard/checks/split.py` -- new, yours entirely
- `tests/test_split.py` -- new, yours entirely
- `docs/briefs/stage3-split-report.md` -- your report

**Nothing else**, and specifically not `src/scguard/checks/__init__.py` (the planner registers your
checks at merge, so you collide with no other builder), not `scguard/values.py`, not `contract.py`
(every key you need is in the schema already), not `integrity.py`, not `tests/test_cli.py`, not
either `conftest.py`. Consequence: your checks are not wired into `run_checks`, so **your tests call
your check functions directly** with a `Contract` you built. A change you need elsewhere is a request
in your report.

## Tests

In `tests/test_split.py`. Required:

1. **Convention E, head on:** a `boolean_columns` split whose values are the strings `"True"` and
   `"False"` **fails**, and the message mentions the quoting. Write this test first. If it passes
   against your implementation on the first run, check that the test is real before believing it.
2. The same again for a column of `"0"`/`"1"` strings.
3. A real boolean split passes; 0/1 integers pass (they are usable as booleans).
4. `require_partition` catches a cell in no split, and a cell in two.
5. Without `require_partition`, an unassigned held-out pool passes, with coverage reported.
6. **Donor leakage fails**, with the overlapping donor named -- the headline test.
7. Leakage on the second of two `no_overlap_on` columns is caught (not just the first).
8. A clean donor-wise split passes with no overlap.
9. Overlap reporting is capped and the cap is deterministic across runs.
10. A single-donor test split warns, not fails, and names the stratum.
11. `min_groups_per_stratum` at its exact boundary, inclusive.
12. Declared column absent from `obs`; column present but all null; `no_overlap_on` naming a column
    that is not a split column -- each with the right status and `reason`.
13. A split column stored as a pandas `Categorical` behaves the same as one stored as plain objects.
14. Group values of mixed type in one column (`donor_A` and `3`) do not crash the set logic, and the
    sorted report is still deterministic.

Fixture note: `donor_A`/`cell_0` is house style, but convention E is a *real-file* bug, so test it
with the values a real round-trip produces. And always pass `index=` when building an `obs` column --
an index-less `pd.Series` silently fills the column with `NaN`.

## Seen and Guess

**Seen:** `bool("False") is True` (run it); the contract keys exist in the stage 1 schema; the
capping and `reason` conventions in `integrity.py`; `scguard.values` exports the four predicates.

**Guess** (confirm or reject with what you ran):
- **G1.** A boolean obs column written to h5ad and read back is still `numpy.bool_`, not text -- so
  convention E arrives via CSV round-trips and hand-built files, not via anndata itself.
- **G2.** A pandas `Categorical` column yields its *values*, not its codes, when iterated, so the
  set logic needs no special case for it.
- **G3.** `NaN` in a group column forms its own "group" and would silently look like a non-overlap;
  it should be reported as missing rather than treated as a value.
- **G4.** Nothing in `obs` guarantees a column is a split column, so a user naming a non-split column
  in `no_overlap_on` is a contract mistake that this check can only describe, not detect.

## Done when

1. `.venv/Scripts/python.exe -m pytest tests/test_split.py -q` passes
2. The full suite, once, through the dashboard queue exactly as `CLAUDE.md` writes it
3. `ruff check . && ruff format --check .` both clean
4. `grep -rn "bool(" src/scguard/checks/split.py` -- every hit is on a value already known not to be
   text, or there are no hits
5. `git status --short` shows only your three files
6. The report records G1-G4 with what you ran, and lists the three check ids in append order plus
   their function names under "For the planner"

One fresh Opus reviewer before you report, asked: **"find the input that makes a leaked split pass
this check."** Record each finding as fixed or rejected with a reason.
