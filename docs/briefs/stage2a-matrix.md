# Stage 2a, part 1: `matrix.py`, the one read interface over every matrix

Read `docs/briefs/COMMON.md` first; it carries the standing rules (worktree venv, base check, the
"never" list, lint, decide-don't-ask, each-check-once, report shape). This brief adds only what is
specific to this step.

- **Base commit:** the tip of branch `stage2a-matrix`, which must have `71c5bf8` as an ancestor
  (`git merge-base --is-ancestor 71c5bf8 HEAD`). CI is green on all three legs at that commit.
- **Model:** Opus. This is shared code every later check runs through, it reads arbitrary
  third-party files, and it is numerically delicate.
- **Wall-clock budget:** 3 hours including queue time.

## Why this is its own step

The plan has stage 2a as "`matrix.py` + `checks/integrity.py`". I have split it. The adapter is
shared code that every check from here to stage 4 reads through, so it gets its own merged full
suite before anything builds on it. The integrity checks follow in `stage2a-integrity`, on top of
a merged adapter. **This step adds no checks and no contract keys.** If you find yourself editing
`checks/` you have left your scope.

## Owned files

Create:
- `src/scguard/matrix.py`
- `tests/test_matrix.py`
- `docs/briefs/stage2a-matrix-report.md`

Nothing else. Explicitly **not** yours: `checks/` (any file), `contract.py`, `results.py`,
`report.py`, `cli.py`, `tools/`, the root `conftest.py`, `pyproject.toml`, `CLAUDE.md`,
`docs/plan.md`, `docs/progress.md`, `docs/briefs/COMMON.md`. A change you need in any of them goes
in the report as a request.

You may add fixture helpers to `tests/test_matrix.py` itself. Do **not** edit `tests/conftest.py`:
if you want a helper shared with later steps, say so in the report and keep your copy local.

## What it is for

Every check that touches a matrix goes through this module, or it will pass in memory and break on
the first backed file. The four things anndata hands back are an in-memory `ndarray`, a
`csr_matrix`/`csc_matrix`, a backed-mode `_CSRDataset`, and a raw `h5py.Dataset`. **Never densify
the whole matrix**: work in row chunks, and keep a sparse chunk sparse.

## Contracts

One entry point and one view object:

```python
def view(obj: Any, *, name: str = "X") -> MatrixView
```

`name` is for error messages only (`"X"`, `"layers['counts']"`). `view(None)` raises
`MatrixError("X is absent")` — a legal `.h5ad` can have `X=None`, and that is the check layer's
business to report, not a crash here.

```python
class MatrixView:
    shape: tuple[int, int]       # (n_obs, n_vars)
    dtype: np.dtype
    is_sparse: bool
    is_backed: bool
    name: str

    def row_chunks(self, rows: int | None = None) -> Iterator[tuple[int, Any]]
    def min(self) -> float | None
    def max(self) -> float | None
    def nonfinite_count(self) -> NonFinite          # .n_nan, .n_posinf, .n_neginf
    def count_nonzero(self) -> int
    def row_sums(self) -> np.ndarray                # float64, length n_obs
    def column_moments(self) -> ColumnMoments       # .n, .mean, .var (float64, length n_vars)
```

`row_chunks` yields `(start_row, block)`, blocks in ascending row order, every row exactly once.
A sparse source yields sparse blocks; a dense source yields dense blocks. `MatrixError` subclasses
`Exception` and is exported; it is not a verdict, so the CLI already turns an escape into exit 2.

Rules that are not negotiable, because each one is a way this module can be quietly wrong:

1. **`count_nonzero()` counts values that are not zero, never stored entries.** `.nnz` counts
   explicitly stored entries, which includes stored zeros, and the `diff` density check in stage 4
   compares these numbers across files written by different tools. Use `np.count_nonzero` on chunk
   data.
2. **`row_sums()` accumulates in float64** whatever the input dtype. float32 counts are exact for
   integrality even above 2^24, but their *sums* are not, and the `log_normalized` check judges on
   the CV of these sums.
3. **`min()`/`max()` on a sparse matrix must account for implicit zeros.** A sparse matrix whose
   stored values are all positive has a minimum of `0.0` as soon as one entry is implicit. Taking
   `data.min()` is the single most likely silent bug in this module.
4. **An empty axis returns `None` from `min()`/`max()`**, not an exception and not `0.0`. A matrix
   with zero rows or zero columns has no values; `row_sums()` returns an empty float64 array and
   `count_nonzero()` returns `0`.
5. **Chunking never changes a per-row answer.** `row_sums()` must be bit-identical for chunk sizes
   1, 7 and "the whole matrix", because a row's sum never spans a chunk. `column_moments()`
   accumulates across chunks, so it only has to agree to a relative `1e-10` *for
   well-conditioned columns*, degrading as `(mean/sd) * 2^-52` -- a column near `1e8` with a
   spread of `1e-3` agrees only to `1.9e-06`, and that is float64's limit, not an implementation
   defect (a whole-matrix two-pass computation is no better). Say in a docstring which of the two
   it is, what the real bound is, and why. *(Amended after measurement, 2026-12-24.)*
6. **The default chunk size is deterministic** and depends only on `shape` and `dtype` — never on
   free memory, wall clock or environment. Target roughly 64 MiB per dense-equivalent chunk, floor
   of 1 row, and document the formula.
7. **Read-only.** Nothing here writes to the file or mutates the object it was handed. A dense
   block you hand out may be a view into the caller's array; say so in the docstring, and never
   modify one in place yourself.
8. **A single pass per question.** `nonfinite_count()` and `column_moments()` each walk the matrix
   once. Do not walk it twice to get both; it is fine for them to be separate walks of one chunk
   each, but not to materialise the matrix.

## Seen (observed in this repo, with how)

- A backed `_CSRDataset` has only `.shape` and `.dtype`; `.data`, `.nnz`, `.min()`, `.sum()` and
  `.getnnz()` are all absent. Slicing it (`X[0:5]`) materialises a real `csr_matrix`. Verified
  directly on a backed file; recorded in `CLAUDE.md`.
- `adata.layers` iterates `X` as the key `None`, and the key order differs between in-memory
  (`['counts', None]`) and backed (`[None, 'counts']`). Filter `None` out and sort. You do not
  iterate layers in this step, but `view()` will be handed a layer in the next one.
- `backed="r"` keeps `X` on disk but anndata still materialises `layers`, `obsm`, `obsp` and
  `varm` at open time. Measured in stage 1 only qualitatively — quantifying it is a task below.
- float32 counts are exact for integrality above 2^24; row sums are the precision hazard.
- Building an `obs` column from a bare `pd.Series([...])` against string row labels fills it with
  `NaN` and then fails on write with a misleading error. Always pass `index=`.

## Guess (unconfirmed — confirm or reject each, and say which in the report)

- **G1.** `anndata.read_h5ad(path, backed="r")` gives `adata.X` as `_CSRDataset` for a sparse file
  and as `h5py.Dataset` for a dense one. If a dense backed file instead comes back as an in-memory
  `ndarray`, the four-type list above is wrong and the report should say so.
- **G2.** Slicing an `h5py.Dataset` by a row range returns a plain `ndarray`, so dense backed
  chunking needs no special case beyond the slice.
- **G3.** A `csc_matrix` sliced by rows is cheap enough to chunk row-wise without converting the
  whole matrix to CSR. If row slicing a CSC matrix turns out to cost a full conversion per chunk,
  converting once up front (in memory only, never backed) is the better trade — measure before
  choosing, and record the measurement.
- **G4.** `scipy.sparse` emits an efficiency warning on row-slicing CSC. If so, it must not reach
  the user's terminal, and silencing it is yours to arrange locally (not in `pyproject.toml`).

## The measurement this step owes the planner

The plan commits stage 2a to measuring what backed open really costs, before anyone proposes a new
dependency to fix it. Do it here, in a **throwaway script in your scratchpad, not in the repo**:

- Build two synthetic files with the same `X` (sparse, around 20k cells x 2k genes is enough):
  one plain, one carrying an `obsp` neighbour graph and an `obsm` embedding.
- For each, in a **fresh child process**, time `read_h5ad(path, backed="r")` and record peak
  working set. Use stdlib `ctypes` against `psapi.GetProcessMemoryInfo`; no new dependency, and
  nothing in the shipped package.
- Report four numbers (two times, two peaks) and the file sizes, as a small table.

That table is the whole deliverable — do not act on it, do not add `h5py` to anything, and do not
redesign the open path. The planner takes it to the user.

## Tests (behaviours, not implementation)

`tests/test_matrix.py`. Each of these is a required behaviour; name them so a failure reads as a
sentence. Run every one of the four source kinds through the same assertions with a fixture
parameter, rather than writing four near-copies.

1. The same logical matrix gives identical `shape`, `dtype.kind`, `min`, `max`,
   `count_nonzero` and `row_sums` as dense in-memory, sparse in-memory, dense backed and sparse
   backed.
2. `row_chunks` yields every row exactly once, in ascending order, for chunk sizes 1, 7 and larger
   than the matrix.
3. Reassembling the chunks reproduces the matrix exactly.
4. `row_sums` is bit-identical across those three chunk sizes.
5. `row_sums` of an integer-valued float32 matrix large enough to exceed float32 precision in the
   sum is exact in float64 (construct one deliberately; this is rule 2's regression test).
6. `column_moments` agrees across chunk sizes to a relative 1e-10 on well-conditioned columns
   (see rule 5 for the real bound), and its `mean` matches `numpy`'s on the dense equivalent.
7. A sparse matrix with all-positive stored values and at least one implicit zero has `min() == 0.0`.
8. A sparse matrix with all-negative stored values and at least one implicit zero has `max() == 0.0`.
9. A sparse matrix with no implicit zeros reports the true stored min and max.
10. `count_nonzero()` ignores an explicitly stored zero: build a sparse matrix with a stored `0.0`
    and assert `count_nonzero() < nnz`.
11. `nonfinite_count` separates NaN, +Inf and -Inf, and finds them in a backed sparse matrix.
12. A matrix with zero rows, and one with zero columns: `min()`/`max()` are `None`,
    `count_nonzero()` is 0, `row_sums()` is empty, and nothing raises.
13. `view(None)` raises `MatrixError` naming the matrix, and the message contains the `name` it
    was given.
14. The source object and the file on disk are both unchanged after every operation (compare a
    hash of the file before and after, and the array's own bytes).
15. The default chunk size is a pure function of shape and dtype: the same inputs give the same
    number of chunks in two processes with different hash seeds.
16. A 1x1 matrix and a single-row matrix behave (the off-by-one cases).

Full suite once, through the dashboard's test queue, exactly as `CLAUDE.md` section "Running the
tests" spells it out, with your worktree path and your scratchpad. Read the real exit code.

## Self-review

Before reporting, start **one fresh reviewer** (Opus) with no prior context: the plan, this brief
and your diff. Ask it specifically "which of these operations is wrong on a backed sparse matrix,
and which is wrong on an all-zero one?" Fix what you accept; record every finding as fixed or
rejected with a reason.

## Done when

Each of these is machine-checkable; put the real command and its exit code in the report.

1. `.venv/Scripts/python.exe -m pytest tests/test_matrix.py -q` passes.
2. The full suite passes through the queue, with stage 1's 139 tests still green.
3. `ruff check .` and `ruff format --check .` are both clean.
4. `.venv/Scripts/python.exe -c "import scguard.matrix"` works, and
   `print(scguard.__file__)` points inside your worktree.
5. `grep -rn "\.nnz\|densify\|toarray()\|todense()" src/scguard/matrix.py` shows no use that
   materialises a whole matrix (a per-chunk `toarray()` is fine; say in the report which lines it
   found and why each is safe).
6. The backed-cost table is in the report, with four numbers.
7. Every G1-G4 guess is marked confirmed or rejected, with how.
