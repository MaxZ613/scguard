# Stage 2a part 1 — `matrix.py`: report

Brief: [stage2a-matrix.md](stage2a-matrix.md) · branch `stage2a-matrix` · base `b0d2d78`

---

## For the user

- scguard can now read a count matrix in fixed-size pieces instead of all at once, so a big
  file no longer has to fit in memory. Every later check will go through this one door.
- It handles all four shapes the file loader hands back — in memory or left on disk, dense or
  sparse — and gives the same answers for each. That is tested, not assumed.
- Real numbers: 135 new tests, all passing; the whole suite is green; memory while scanning a
  20000 x 2000 file stays around 8 MB instead of the 16 MB the matrix itself occupies on disk.
- The numbers it computes (totals per cell, smallest and largest value, how many entries are
  zero, per-gene averages) come out the same whatever piece size is used. Totals per cell are
  identical to the last bit; per-gene averages agree to about 10 decimal places, and I have
  written down exactly when they agree less well and why.
- **One thing needs your judgement.** The project currently promises to work on Python 3.11.
  On that version, the library combination our CI installs cannot read a sparse on-disk file at
  all — it fails inside somebody else's code, not ours. So the 3.11 column of CI will go red.
  Two ways out: drop 3.11 and require 3.12, or keep 3.11 and pin an older scipy there. I could
  not choose, because it means editing a file this step does not own.
- Separately, 3.11 already cannot even write a test file with the newest pandas. That breakage
  predates this step and affects the existing tests too.
- To try it by hand: open a Python prompt in the worktree and run
  `from scguard.matrix import view` — there is no command-line change to see yet, by design.

---

## Progress

Done. Both owned source files are written, reviewed by a fresh reviewer, fixed, and green.
One item is **blocked on a decision that is not mine to make** (see *For the planner*).

## Files changed

| file | what |
|---|---|
| `src/scguard/matrix.py` | new — the chunked read interface (~480 lines) |
| `tests/test_matrix.py` | new — 135 tests (~680 lines) |
| `docs/briefs/stage2a-matrix-report.md` | new — this report |

Nothing else was touched. No commit, no push, no branch change; the main checkout was never
written to. `pyproject.toml`, `docs/progress.md` and `tests/conftest.py` were read for context
only — they are not this step's files, so the changes they need are requests below, not edits.

## What it provides

`view(obj, *, name="X") -> MatrixView` is the only constructor. `MatrixView` exposes `shape`,
`dtype`, `is_sparse`, `is_backed`, `n_obs`, `n_vars`, `default_chunk_rows`, `n_chunks`, and the
statistics `extrema`, `min`, `max`, `nonfinite_count`, `count_nonzero`, `row_sums`,
`column_moments`, plus the `row_chunks` iterator underneath them all. Every statistic takes the
same optional `rows` override, so a caller or a test can pin the chunk size without changing the
answer. `MatrixError` is the single failure type; `NonFinite` and `ColumnMoments` are frozen
records.

## Guesses G1–G4 — all four measured

| | guess | verdict |
|---|---|---|
| G1 | backed dense is `h5py.Dataset`, backed sparse is anndata's private `_CSRDataset`; neither is `issparse` nor `ndarray` | **confirmed.** The h5py Dataset has none of `data/nnz/min/sum/getnnz/format/indptr`; `_CSRDataset` has only `format` and `group` |
| G2 | slicing a backed source materialises a real in-memory object | **confirmed.** `h5py.Dataset[0:5]` → `ndarray`; `_CSRDataset[0:5]` → real `csr_matrix`; `[0:0]` works on both and keeps the column count |
| G3 | row-slicing a CSC costs about a full conversion per chunk | **premise holds, conclusion rejected.** On 20000 x 2000, nnz 2e6: 20 CSC row slices 0.0743 s; one `tocsr()` 0.0297 s plus 20 CSR slices 0.0072 s. So slicing CSC is ~2x slower overall but ~8x *cheaper per chunk* than a conversion. **Decided not to convert up front** — a conversion doubles peak memory for the sparse structure, and bounded memory is this module's entire purpose. Slow is acceptable; unbounded is not |
| G4 | scipy warns on CSC row-slicing | **rejected.** scipy 1.18.1 emits no warning at all. A CSC-only `catch_warnings` suppression is kept as cheap insurance for older scipy, scoped to the slice alone and never held across a `yield` |

## The backed-open cost measurement

Both files 20000 x 2000, sparse `X`, measured in fresh child processes via
`psapi.GetProcessMemoryInfo` (no new dependency). `cost_graph` additionally carries an `obsp`
neighbour graph (300k nnz) and an `obsm` X_pca (20000 x 50 float32).

| file | on disk MiB | open s | peak MiB | peak delta MiB |
|---|---|---|---|---|
| `cost_plain.h5ad` | 16.4 | 0.016 | 113.5 | **8.2** |
| `cost_graph.h5ad` | 22.6 | 0.027 | 120.4 | **15.5** |

Reading: `X` itself stays on disk — 16.4 MiB of matrix costs 8.2 MiB resident. But `obsp` and
`obsm` are **read in full at open**, costing ~7.3 MiB extra here. This confirms the plan's
qualitative claim with numbers: backed mode bounds `X`, not the annotations beside it. A file
whose `obsp` is large will still spend that memory the moment it is opened, and no amount of
chunking in this module changes that.

### Two more measured costs worth knowing

- **Backed CSC row-slicing is pathological.** 8000 x 1200 at 5% density: backed CSR `row_sums`
  takes 0.014 s in one chunk and 0.015 s in sixteen — flat. Backed **CSC** takes 0.007 s in one
  chunk and 0.069 s in sixteen — ~10x worse, because each row slice reads essentially the whole
  matrix. anndata writes CSR by default so this is uncommon, and it is slow, not wrong. Noted in
  `row_chunks`' docstring.
- **Peak memory per statistic**, on a dense float32 source whose chunk is exactly the 64 MiB
  target (4000 x 4096), traced with `tracemalloc`: `row_sums` 0.1 MiB, `extrema` 78.1 MiB
  (1.22x), `column_moments` 125.2 MiB (1.96x). The honest bound is "about two chunk-sized
  float64 buffers", not literally 64 MiB — a float32 chunk must be widened to float64 to be
  reduced accurately, and that copy is the cost. `column_moments` was 366.3 MiB (5.7x) before
  the review; see finding 5.

## Decisions made

1. **No up-front CSC→CSR conversion** (G3 above). Bounded memory beats a 2x wall-clock win.
2. **`view()` admits CSR and CSC only.** anndata accepts no other format for `X`, and LIL would
   be *silently wrong* rather than loud: `lil.data` is an object array of Python lists, so
   `np.count_nonzero` counts non-empty rows instead of non-zero values. A wrong number that does
   not raise is exactly the failure class this package exists to catch, so the format is refused
   at the door.
3. **The backed-sparse probe prefers `.format` over a trial slice.** Recent anndata tags its
   backed datasets with `.format`, which costs no I/O. The trial slice remains as a fallback for
   versions that do not.
4. **A failed probe names the underlying error.** A library mismatch must not be reported to a
   user as "your file is unreadable" (see finding 1).
5. **`row_sums` casts to float64 before summing** rather than trusting scipy's `dtype=` argument.
   Measured, `dtype=np.float64` does accumulate correctly, but correct by construction beats
   correct by a behaviour no test of ours pins.
6. **Cross-kind equality is tested on exact small integers.** Dense and sparse sum in different
   orders, so float32 results are not bitwise equal; integer-valued data makes every statistic
   order-independent and lets the four source kinds be compared exactly. Cross-*chunk* identity
   is tested separately, on awkward values where order genuinely matters.
7. **`column_moments` uses Chan's pairwise combination**, not a sum-of-squares form. On a column
   near 1e8 with spread 1e-1 the subtracting form is wrong by a relative 385; this one by 1e-13.

## Test summary

135 tests in `tests/test_matrix.py`, covering all 16 behaviours the brief lists. Every statistic
is exercised across all four source kinds and chunk sizes 1, 7 and 1000. The suite includes an
explicit determinism check (identical results under three `PYTHONHASHSEED` values in fresh
subprocesses), a read-only check (on-disk digest and in-memory values *and* structure unchanged
after every operation), and a check that a CSC read raises no warning into the caller.

| check | command | exit |
|---|---|---|
| base commit | `git merge-base --is-ancestor 71c5bf8 HEAD` | 0 |
| targeted tests | `.venv/Scripts/python.exe -m pytest tests/test_matrix.py -q` | 0 (135 passed) |
| full suite | through the dashboard queue, `pytest tests -q` | 0 (274 passed: stage 1's 139 plus these 135) |
| lint | `.venv/Scripts/python.exe -m ruff check .` | 0 |
| format | `.venv/Scripts/python.exe -m ruff format --check .` | 0 |
| import | `.venv/Scripts/python.exe -c "import scguard.matrix"` | 0 |
| no densification | `grep -rn "\.nnz\|densify\|toarray()\|todense()" src/scguard/matrix.py` | 0 |

The full-suite run reports only pre-existing `UserWarning`s from `tests/test_cli.py`; nothing
in this step's files warns.

The grep exits 0 because it *finds* matches — all of them in prose. The hits are docstring and
comment lines explaining why `.nnz` is the wrong thing to count and that no path densifies. No
code in the module calls `toarray`, `todense`, or reads `.nnz`.

## Self-review findings

A fresh Opus reviewer with no prior context was given the plan, the brief and the diff, and asked
specifically which operation is wrong on a backed sparse matrix and which on an all-zero one. Its
direct answer to both: **none** — it verified all five realisations of an all-zero matrix agree,
and 7 of the brief's 8 non-negotiable rules hold as written. It raised 13 findings.

| # | finding | disposition |
|---|---|---|
| 1 | **Blocker:** anndata 0.12 (CI's 3.11 leg) cannot slice a backed sparse matrix at all | **Confirmed independently** in a throwaway venv: anndata 0.12.2 + scipy 1.18.1 raises `AttributeError: 'backed_csr_matrix' object has no attribute '_validate_indices'` on `[0:0]`, `[0:1]` and `[0:2]` alike. **Escalated** — the fix is in `pyproject.toml`, not my file. The part that *is* mine is fixed: the probe no longer buries the original error |
| 2 | `column_moments`' documented 1e-10 cross-chunk tolerance does not hold | **Fixed as documentation.** Measured: ordinary column 3e-15, `1e4 ± 1e-3` → 2.5e-10, `5.0 ± 1e-7` → 6.0e-09, `1e8 ± 1e-3` → 1.9e-06. This is float64's limit for columns whose spread is far below their offset (degrading as `(mean/sd) · 2⁻⁵²`), not an implementation defect — a whole-matrix two-pass computation is no better. The docstring now states the real bound, the measured figures and the reason. **The brief's rule 5 itself needs amending** (see *For the planner*) |
| 3 | The named "single most likely silent bug" test ran in exactly **one** chunk, so it proved nothing | **Fixed.** `default_chunk_rows((4,2), float32)` is 8,388,608, so every row landed together. Now parametrised over `rows` 1, 2 and 3 and both sparse kinds, with the extremes in a different chunk from the implicit zero. Behaviour was already correct; the test was not testing it |
| 4 | The comment "the case a sum-of-squares form would ruin" was **false** of that data | **Fixed.** The naive form's error on the old input was 4.0e-12, well inside the assertion. Added a test on genuinely hostile data (1e8 offset, 1e-1 spread) that asserts the naive form is wrong by >100% *and* that ours is right, so the test now discriminates what it claims to |
| 5 | Dense `column_moments` peaked at ~5.7x the chunk target | **Fixed, by a different route than suggested.** The reviewer's in-place version used `np.asarray`, which returns the *caller's own array* for a float64 input — the subtraction would have mutated the user's matrix, violating the read-only rule. Used `np.array` (always copies) plus in-place `-=` and `*=`. Measured 366.3 → 125.2 MiB. Kept `.sum(axis=0)` over `einsum`, whose accumulation is weaker |
| 6 | `view()` accepted sparse formats the module cannot read; **LIL silently wrong** | **Fixed.** Gated on `format in {csr, csc}`; all five other formats now raise `MatrixError`, with a test pinning each |
| 7 | `if n_implicit:` is truthy for *negative* counts | **Fixed** to `> 0`, with a test using a hand-built non-canonical matrix that stores one cell twice. Real but hard to reach; cheap to close |
| 8 | Two `pragma: no cover` fallbacks unreachable | **Fixed** — both deleted, now that finding 6 guarantees the format |
| 9 | `-0.0` differs across source kinds | **Rejected.** `0.0 == -0.0` in every comparison, print and JSON encoding scguard performs. No observable difference to fix |
| 10 | NaN policy documented for min/max but not for the accumulators | **Fixed.** Both `row_sums` and `column_moments` now say that NaN propagates and point at `nonfinite_count()`, so a caller does not report "the scale check failed" where "your matrix has a NaN" is the truth |
| 11 | Walking a backed CSC costs ~one full read per chunk | **Fixed as documentation** + measured in this report |
| 12 | Report missing, `docs/progress.md` not updated | Report: this file. `docs/progress.md` is not this step's file — **escalated** |
| 13 | The unchanged-in-memory test hashed `.data` but not `indices`/`indptr` | **Fixed** — all three are hashed now |

## For the planner

**1. The 3.11 decision — blocking, and not mine to make.** `pyproject.toml` declares
`requires-python = ">=3.11"` and CI runs a 3.11 leg against anndata 0.12. Confirmed by
measurement: on anndata 0.12.2 with scipy ≥1.17, *every* backed sparse slice raises. This module
cannot work around it — there is no alternative read path; the object is unusable. `tests/
test_matrix.py` is the first code in this repo to read a backed **sparse** matrix (stage 1's
fixtures write dense `X`), so ~25 parametrisations would turn the 3.11 leg red the moment this
lands.

- *Option A — require 3.12.* Set `requires-python = ">=3.12"` and `anndata>=0.13`, drop the 3.11
  leg. Honest, simple, and the version matrix then matches what is actually tested.
- *Option B — keep 3.11, pin scipy there.* Add `scipy<1.17; python_version < "3.12"`. Keeps the
  promise, but pins users of a current Python to an old scipy to support an old anndata.
- **I recommend A.** 3.11's anndata is two minor versions behind, the breakage is in a dependency
  pair we do not control, and B spends real constraint on users' environments to keep a leg that
  only this step revealed to be broken. A is also the smaller diff.

**2. A second, pre-existing 3.11 breakage, independent of the above.** anndata 0.12.2 with
pandas 3.1.2 refuses to *write* an `.h5ad` at all — `RuntimeError: allow_write_nullable_strings
is False` on a pandas-3 string index. Pinning `pandas<3` in that venv made the write succeed.
This hits **stage 1's existing suite** too, not just mine, so the 3.11 leg may already be red
before this branch. Option A resolves it as a side effect; option B needs a pandas pin as well.

**3. Rule 5 of the brief needs amending.** It asks for a relative `1e-10` agreement between chunk
sizes for `column_moments`. Measured, that holds for well-conditioned columns and cannot hold for
columns whose spread is far below their offset — it is a float64 limit, not something an
implementation choice can recover, and a whole-matrix computation is no better. The docstring now
documents the real behaviour with figures. Suggest the brief say "1e-10 for well-conditioned
columns, degrading as `(mean/sd) · 2⁻⁵²`" so the next step does not inherit a promise that cannot
be kept.

**4. `docs/progress.md` needs its stage-2a entry moved to review/done.** Not this step's file,
so I did not touch it.

**5. The 64 MiB chunk target is a chunk target, not a memory cap.** Peak is about two
chunk-sized float64 buffers (measured 1.96x for `column_moments`, 1.22x for `extrema`) because a
float32 chunk must be widened to be reduced accurately. If 64 MiB was meant as the *memory*
ceiling rather than the chunk size, halve `CHUNK_TARGET_BYTES` — one constant, no logic change.
I left it as written in the brief.

## Risks

- **anndata's backed-sparse class is private** (`_CSRDataset`). The module never names it — it
  asks `.format`, then falls back to an empty-slice probe — but a future anndata could still
  change what a row slice returns. The four-kind parametrisation would catch that immediately.
- **`column_moments` on pathologically conditioned columns** is accurate to ~1e-6, not 1e-10.
  Documented; a check that thresholds on variance of such a column should know it.
- **Backed CSC files will be slow** (~10x), by the deliberate G3 decision. Correct, just slow.

## Open questions

None beyond the planner items above.

## Out of time / not done

Nothing. Every brief item is complete within budget.
