"""One chunked read interface over every matrix anndata hands back.

Every check that touches a matrix goes through `view()`, or it will work in memory and break
on the first backed file. anndata returns four different things and they share almost no API:

| source                    | `is_sparse` | `is_backed` | what a row slice gives |
|---------------------------|-------------|-------------|------------------------|
| in-memory `ndarray`       | False       | False       | an ndarray *view*      |
| in-memory `csr`/`csc`     | True        | False       | a sparse matrix        |
| backed `_CSRDataset`      | True        | True        | a real `csr_matrix`    |
| backed `h5py.Dataset`     | False       | True        | a plain `ndarray`      |

A backed matrix is not a sparse matrix: on a `_CSRDataset`, `.data`, `.nnz`, `.min()`, `.sum()`
and `.getnnz()` are all absent, and an `h5py.Dataset` has none of them either -- only `.shape`
and `.dtype` survive on both. Slicing is the only operation all four support, so every statistic
here is computed from row slices.

**Never densify a whole matrix.** Work in row chunks; a sparse chunk stays sparse.

Four numerical rules this module exists to get right, each of which is a way it could be
quietly wrong:

* `count_nonzero()` counts values that are *not zero*, never stored entries. `.nnz` counts
  explicitly stored values, stored zeros included, so a step that writes zeros in place would
  look like it changed nothing.
* `row_sums()` accumulates in float64 whatever the input dtype. float32 counts are exact for
  integrality even above 2**24, but their *sums* are not.
* `min()` and `max()` on a sparse matrix account for implicit zeros: a matrix whose stored
  values are all positive has a minimum of `0.0` as soon as one entry is implicit.
* An empty axis has no values, so `min()`/`max()` return `None` -- not `0.0`, and not an error.

Read-only throughout: nothing here writes to a file or mutates the object it was handed.
"""

from __future__ import annotations

import dataclasses
import math
import warnings
from collections.abc import Iterator
from typing import Any

import numpy as np
import scipy.sparse as sparse

__all__ = [
    "CHUNK_TARGET_BYTES",
    "ColumnMoments",
    "MatrixError",
    "MatrixView",
    "NonFinite",
    "default_chunk_rows",
    "view",
]

#: Target size of one row chunk, measured as if the chunk were dense. 64 MiB.
#:
#: Deterministic on purpose: the chunk size is a pure function of `shape` and `dtype` and never
#: consults free memory, the wall clock or the environment, because two runs over the same file
#: must walk it the same way and reach the same verdict.
CHUNK_TARGET_BYTES = 64 * 1024 * 1024

#: dtype kinds that cannot hold NaN or infinity, so questions about them need no pass at all.
#:
#: `checks/representation.py` defines a set with this name and the same three letters, and
#: the two are deliberately not shared. This one means *cannot hold a non-finite value*; that
#: one means *cannot hold a fractional part*. Those are different properties that happen to
#: have the same answer for `b`, `i` and `u`, and numpy offers no kind that separates them --
#: a fixed-point dtype would be finite-only and fractional, and `f2` is fractional and
#: non-finite-capable. Folding them into one name would assert the two questions are one
#: question, and the next kind added would answer one of them wrongly without a test failing.
_EXACT_KINDS = frozenset("biu")

#: The sparse formats whose row slice keeps its values in a plain array. anndata accepts only
#: these two for `X` ("Only CSR and CSC matrices are supported"), so nothing is lost by it.
_SPARSE_FORMATS = frozenset({"csr", "csc"})


class MatrixError(Exception):
    """A matrix could not be read at all.

    Not a verdict: a check reports `pass`/`warn`/`fail`/`skipped`, and an escaping
    `MatrixError` is the CLI's exit 2 ("scguard could not run").
    """


@dataclasses.dataclass(frozen=True, slots=True)
class NonFinite:
    """How many NaN, +Inf and -Inf values a matrix holds."""

    n_nan: int = 0
    n_posinf: int = 0
    n_neginf: int = 0

    @property
    def total(self) -> int:
        """Every non-finite value, of any kind."""
        return self.n_nan + self.n_posinf + self.n_neginf


@dataclasses.dataclass(frozen=True, slots=True)
class ColumnMoments:
    """Per-column count, mean and population variance, all float64 of length `n_vars`.

    `n` is the number of values behind each column -- `n_obs` for every column of a whole
    matrix, implicit zeros included. `var` is the population variance (`ddof=0`), matching
    `numpy.var`. A column with no values at all reports `nan` for `mean` and `var`.
    """

    n: np.ndarray
    mean: np.ndarray
    var: np.ndarray


def default_chunk_rows(shape: tuple[int, int], dtype: np.dtype) -> int:
    """Rows per chunk: `CHUNK_TARGET_BYTES // (n_vars * itemsize)`, floored at 1.

    A pure function of `shape` and `dtype`, so the same matrix is always walked in the same
    number of chunks -- in any process, on any machine, whatever memory happens to be free.
    The size is a *dense-equivalent* bound, which makes it conservative for sparse sources.
    """
    n_vars = int(shape[1])
    row_bytes = max(1, n_vars * int(dtype.itemsize))
    return max(1, CHUNK_TARGET_BYTES // row_bytes)


def _is_h5py_dataset(obj: Any) -> bool:
    """Is this an `h5py.Dataset`, without importing h5py?

    h5py is a transitive dependency of anndata but is not one scguard declares, so this
    module never imports it -- declaring a new dependency is the user's call, not this
    module's. The class name plus the h5py module path is enough to recognise one.
    """
    cls = type(obj)
    return cls.__name__ == "Dataset" and cls.__module__.split(".")[0] == "h5py"


def _sparse_columns(block: Any) -> tuple[np.ndarray, np.ndarray]:
    """A sparse block's stored values and the column each one sits in.

    A row slice of a CSR source already stores its column indices, so there is nothing to
    convert, and a CSC block's column for each value falls straight out of its `indptr`.
    Neither path densifies, and `view()` admits no other sparse format.
    """
    if block.format == "csr":
        return np.asarray(block.indices), np.asarray(block.data)
    per_column = np.diff(np.asarray(block.indptr))
    columns = np.repeat(np.arange(int(block.shape[1]), dtype=np.intp), per_column)
    return columns, np.asarray(block.data)


def view(obj: Any, *, name: str = "X") -> MatrixView:
    """Wrap whatever anndata handed back in a `MatrixView`.

    `name` appears in error messages only (`"X"`, `"layers['counts']"`).

    `view(None)` raises `MatrixError`: a legal `.h5ad` can carry `X=None` with its data in a
    layer, and reporting that is the check layer's business, not a crash here.
    """
    if obj is None:
        raise MatrixError(f"{name} is absent")

    if isinstance(obj, np.ndarray):
        is_sparse, is_backed = False, False
    elif sparse.issparse(obj):
        # Only CSR and CSC survive a row slice with their values intact -- `lil.data` is an
        # array of Python lists and would quietly give the wrong count -- and anndata itself
        # accepts no other format for `X`, so no other format is admitted here either.
        if getattr(obj, "format", None) not in _SPARSE_FORMATS:
            raise MatrixError(
                f"{name} is a {type(obj).__name__}; scguard reads CSR and CSC sparse matrices only"
            )
        is_sparse, is_backed = True, False
    elif _is_h5py_dataset(obj):
        is_sparse, is_backed = False, True
    elif hasattr(obj, "shape") and hasattr(obj, "dtype") and hasattr(obj, "__getitem__"):
        # A backed sparse dataset (anndata's `_CSRDataset`/`_CSCDataset`), whose class name and
        # module are private and have moved between anndata versions. Recent anndata tags it
        # with `.format`, which costs no I/O; failing that, ask it what an empty row slice looks
        # like -- the one operation every source supports.
        is_backed = True
        if getattr(obj, "format", None) in _SPARSE_FORMATS:
            is_sparse = True
        else:
            try:
                is_sparse = sparse.issparse(obj[0:0])
            except Exception as exc:
                # Either it is not a matrix at all, or the installed anndata and scipy cannot
                # slice it together (anndata <=0.12 against scipy >=1.17 is one such pair). The
                # user's file may be perfectly fine, so the original error is named, not buried.
                raise MatrixError(
                    f"{name} is a {type(obj).__name__} that scguard cannot read: {type(exc).__name__}: {exc}"
                ) from exc
    else:
        raise MatrixError(f"{name} is a {type(obj).__name__}, which scguard cannot read")

    shape = tuple(int(size) for size in obj.shape)
    if len(shape) != 2:
        raise MatrixError(f"{name} has {len(shape)} dimensions; scguard reads 2-D matrices only")

    return MatrixView(
        obj,
        shape=(shape[0], shape[1]),
        dtype=np.dtype(obj.dtype),
        is_sparse=is_sparse,
        is_backed=is_backed,
        name=name,
    )


class MatrixView:
    """A read-only, chunked view over one matrix. Build one with `view()`, not directly."""

    __slots__ = ("_obj", "_slice_warns", "dtype", "is_backed", "is_sparse", "name", "shape")

    def __init__(
        self,
        obj: Any,
        *,
        shape: tuple[int, int],
        dtype: np.dtype,
        is_sparse: bool,
        is_backed: bool,
        name: str,
    ) -> None:
        self._obj = obj
        self.shape = shape
        self.dtype = dtype
        self.is_sparse = is_sparse
        self.is_backed = is_backed
        self.name = name
        # scipy has warned about row-slicing a CSC matrix in some versions ("changing the
        # sparsity structure ... is expensive"). It does not in the version measured here, but
        # it must never reach a user's terminal, so the slice -- and only the slice, never the
        # caller's code downstream of a `yield` -- is taken with that warning silenced.
        self._slice_warns = (not is_backed) and is_sparse and getattr(obj, "format", None) == "csc"

    def __repr__(self) -> str:
        kind = "sparse" if self.is_sparse else "dense"
        where = "backed" if self.is_backed else "memory"
        return f"<MatrixView {self.name} {self.shape[0]}x{self.shape[1]} {self.dtype} {kind}/{where}>"

    @property
    def n_obs(self) -> int:
        """Rows."""
        return self.shape[0]

    @property
    def n_vars(self) -> int:
        """Columns."""
        return self.shape[1]

    @property
    def default_chunk_rows(self) -> int:
        """The rows-per-chunk this view uses when `row_chunks()` is given no size."""
        return default_chunk_rows(self.shape, self.dtype)

    @property
    def n_chunks(self) -> int:
        """How many chunks `row_chunks()` yields at the default size."""
        return math.ceil(self.n_obs / self.default_chunk_rows)

    def _block(self, start: int, stop: int) -> Any:
        if not self._slice_warns:
            return self._obj[start:stop]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", sparse.SparseEfficiencyWarning)
            return self._obj[start:stop]

    def row_chunks(self, rows: int | None = None) -> Iterator[tuple[int, Any]]:
        """Yield `(start_row, block)` in ascending row order, every row exactly once.

        A sparse source yields sparse blocks and a dense source yields dense blocks; nothing is
        converted between the two. `rows` defaults to `default_chunk_rows`.

        A dense block from an in-memory source **may be a view into the caller's own array**.
        Nothing here ever modifies a block in place, and nor should a caller: write to one and
        you have written to the matrix you were asked only to read.

        A matrix with zero rows yields nothing.

        Every statistic below takes the same optional `rows`, so a caller -- or a test -- can
        pin the chunk size without the answer changing.

        One cost to know about: a row slice of a *backed CSC* dataset reads essentially the
        whole matrix, so chunking it multiplies I/O rather than dividing it (measured: 8000 x
        1200 at 5% density, 0.007 s in one chunk against 0.069 s in sixteen). CSR, backed or
        not, is flat in the number of chunks. anndata writes CSR by default, so this is the
        uncommon case, but a check over a backed CSC file will be slow, not wrong.
        """
        if rows is None:
            rows = self.default_chunk_rows
        rows = int(rows)
        if rows < 1:
            raise MatrixError(f"chunk size for {self.name} must be at least 1 row, got {rows}")
        for start in range(0, self.n_obs, rows):
            yield start, self._block(start, min(start + rows, self.n_obs))

    def _chunk_values(self, block: Any) -> tuple[np.ndarray, int]:
        """A block's stored values as a flat array, plus how many of its cells are implicit.

        For a dense block every cell is stored, so the implicit count is 0. For a sparse block
        the unstored cells are all exactly zero, and how many there are decides whether `0.0`
        belongs in `min()`/`max()`.
        """
        if sparse.issparse(block):
            values = np.asarray(block.data).ravel()
            cells = int(block.shape[0]) * int(block.shape[1])
            return values, cells - int(values.size)
        return np.asarray(block).ravel(), 0

    def extrema(self, rows: int | None = None) -> tuple[float, float] | None:
        """`(min, max)` in a single pass, or `None` when the matrix holds no value.

        `min()` and `max()` are one walk each, so a caller that wants both over a large backed
        file should ask for them together here rather than calling both.
        """
        low = math.inf
        high = -math.inf
        seen = False
        drop_nan = self.dtype.kind not in _EXACT_KINDS
        for _start, block in self.row_chunks(rows):
            values, n_implicit = self._chunk_values(block)
            if n_implicit > 0:
                # An unstored cell is exactly zero, so zero is one of the matrix's values.
                # Strictly `> 0`: a hand-built non-canonical matrix can store a cell twice,
                # which would make the count negative, and that is not an implicit zero.
                low = min(low, 0.0)
                high = max(high, 0.0)
                seen = True
            if values.size and drop_nan:
                # Keep +/-Inf (they are real extremes) and drop NaN, which is not an extreme and
                # would otherwise poison both ends. The NaN count is `nonfinite_count()`'s job.
                values = values[~np.isnan(values)]
            if values.size:
                low = min(low, float(values.min()))
                high = max(high, float(values.max()))
                seen = True
        if not seen:
            return None
        return low, high

    def min(self, rows: int | None = None) -> float | None:
        """The smallest value, implicit zeros included and NaN ignored.

        `None` when there is nothing to take a minimum of: an empty axis, or a matrix whose
        every stored value is NaN with no implicit zero to fall back on.

        NaN is ignored rather than propagated on purpose. A bound like the contract's
        `value_max` compared against a NaN maximum is False, so a matrix full of NaN would pass
        a bound it never met; NaN gets counted, and named, by `nonfinite_count()` instead.
        Infinities are kept, because they are genuine extremes and should trip such a bound.
        """
        extrema = self.extrema(rows)
        return None if extrema is None else extrema[0]

    def max(self, rows: int | None = None) -> float | None:
        """The largest value, implicit zeros included and NaN ignored. See `min()`."""
        extrema = self.extrema(rows)
        return None if extrema is None else extrema[1]

    def nonfinite_count(self, rows: int | None = None) -> NonFinite:
        """Count NaN, +Inf and -Inf separately, in one pass.

        Implicit zeros are finite, so only stored values are examined. An integer or boolean
        matrix cannot hold any of the three, so it is answered without reading the matrix at
        all -- the answer is the same and the file stays untouched.
        """
        if self.dtype.kind in _EXACT_KINDS:
            return NonFinite()
        n_nan = n_posinf = n_neginf = 0
        for _start, block in self.row_chunks(rows):
            values, _n_implicit = self._chunk_values(block)
            if not values.size:
                continue
            n_nan += int(np.count_nonzero(np.isnan(values)))
            # NaN compares false against everything, so these two never double-count it.
            n_posinf += int(np.count_nonzero(values == np.inf))
            n_neginf += int(np.count_nonzero(values == -np.inf))
        return NonFinite(n_nan=n_nan, n_posinf=n_posinf, n_neginf=n_neginf)

    def count_nonzero(self, rows: int | None = None) -> int:
        """How many values are not zero -- never how many are stored.

        `.nnz` counts stored entries, which includes stored zeros, so the two differ on any
        file whose writer kept explicit zeros. `diff` compares this number across files written
        by different tools, so it has to mean the same thing in both. NaN is not zero and is
        counted; implicit zeros are zero and are not.
        """
        total = 0
        for _start, block in self.row_chunks(rows):
            values, _n_implicit = self._chunk_values(block)
            total += int(np.count_nonzero(values))
        return total

    def row_sums(self, rows: int | None = None) -> np.ndarray:
        """Each row's sum, float64, length `n_obs`.

        Accumulated in float64 whatever the input dtype: a float32 matrix of exact integer
        counts still loses the low bits of its *sums* above 2**24, and the `log_normalized`
        check judges on the coefficient of variation of these numbers.

        **Bit-identical for any chunk size**, because a row's sum never spans a chunk: within
        one row the summation order depends only on the row's length. (`column_moments()`
        accumulates *across* chunks and cannot promise that; see its docstring.) An empty
        matrix gives an empty float64 array.

        Unlike `min()`/`max()`, a NaN anywhere in a row makes that row's sum NaN -- a sum over
        an unknown value is unknown. A caller that judges on these numbers should establish
        with `nonfinite_count()` that there are no NaN first, or it will report "the scale
        check failed" where "your matrix has a NaN" is the truth.
        """
        sums = np.zeros(self.n_obs, dtype=np.float64)
        for start, block in self.row_chunks(rows):
            if sparse.issparse(block):
                # Cast the stored values to float64 *before* summing, rather than trusting a
                # `dtype=` argument to accumulate rather than merely cast the result.
                block_sums = np.asarray(block.astype(np.float64, copy=False).sum(axis=1))
            else:
                block_sums = np.asarray(block).sum(axis=1, dtype=np.float64)
            sums[start : start + int(block.shape[0])] = block_sums.reshape(-1)
        return sums

    def column_moments(self, rows: int | None = None) -> ColumnMoments:
        """Per-column count, mean and population variance, in one pass.

        Each chunk's own mean and sum of squared deviations are exact two-pass quantities --
        for a sparse chunk the unstored cells contribute `k * mean**2` without being
        materialised -- and chunks are combined by Chan's pairwise formula rather than by
        subtracting squared sums, which cancels catastrophically: on a column of values near
        `1e8` with a spread near `1e-1`, the subtracting form is wrong by a relative 385, and
        this one by 1e-13. `m2` here is a sum of non-negative terms, so a negative variance is
        not reachable.

        **How closely two chunk sizes agree depends on the column, and it is never bit for
        bit.** Unlike `row_sums()`, a column's statistic does accumulate across chunks, and the
        combination centres on a mean computed to float64's relative precision. A column whose
        spread is far smaller than its offset therefore degrades roughly as
        `(|mean| / sd) * 2**-52`: measured, an ordinary column agrees to 3e-15, a column of
        `1e4 +/- 1e-3` to 2.5e-10, one of `5.0 +/- 1e-7` to 6.0e-09, and a deliberate `1e8
        +/- 1e-3` to 1.9e-06. That is a property of float64 and not of the chunking -- a
        single-pass two-pass computation over the whole matrix is no better -- so `1e-10` holds
        for well-conditioned columns and nothing tighter is promised for the rest.

        A NaN in a column makes that column's `mean` and `var` NaN; see `row_sums()`.
        """
        n_vars = self.n_vars
        count = 0
        mean = np.zeros(n_vars, dtype=np.float64)
        m2 = np.zeros(n_vars, dtype=np.float64)

        for _start, block in self.row_chunks(rows):
            block_rows = int(block.shape[0])
            if block_rows == 0 or n_vars == 0:
                continue
            block_mean, block_m2 = self._block_moments(block, block_rows, n_vars)

            delta = block_mean - mean
            combined = count + block_rows
            mean = mean + delta * (block_rows / combined)
            m2 = m2 + block_m2 + np.square(delta) * (count * block_rows / combined)
            count = combined

        n = np.full(n_vars, float(count), dtype=np.float64)
        if count == 0:
            empty = np.full(n_vars, np.nan, dtype=np.float64)
            return ColumnMoments(n=n, mean=empty, var=empty.copy())
        return ColumnMoments(n=n, mean=mean, var=m2 / count)

    @staticmethod
    def _block_moments(block: Any, rows: int, n_vars: int) -> tuple[np.ndarray, np.ndarray]:
        """One block's column means and sums of squared deviations, both float64."""
        if sparse.issparse(block):
            cols, values = _sparse_columns(block)
            cols = np.asarray(cols, dtype=np.intp).ravel()
            data = np.asarray(values, dtype=np.float64).ravel()
            stored = np.bincount(cols, minlength=n_vars).astype(np.float64)
            block_mean = np.bincount(cols, weights=data, minlength=n_vars) / rows
            # Stored values deviate individually; every unstored cell is exactly zero and
            # deviates by the mean, so it contributes mean**2 -- no densifying needed.
            deviations = data - block_mean[cols]
            block_m2 = np.bincount(cols, weights=np.square(deviations), minlength=n_vars)
            block_m2 = block_m2 + (rows - stored) * np.square(block_mean)
            return block_mean, block_m2
        # `np.array`, not `np.asarray`: this must be our own buffer, because the next two
        # steps are in place and the block may be a view into the caller's array. One float64
        # copy of the chunk is the whole cost -- centring and squaring add no temporaries, and
        # `.sum` stays pairwise, which `einsum` would not.
        dense = np.array(block, dtype=np.float64)
        block_mean = dense.mean(axis=0)
        dense -= block_mean
        dense *= dense
        return block_mean, dense.sum(axis=0)
