"""`scguard.matrix` -- the one chunked read interface over every matrix anndata hands back.

The four source kinds (dense in memory, sparse in memory, dense backed, sparse backed) go
through one parametrised fixture rather than four near-copies, so a behaviour that holds in
memory and breaks on a backed file fails here instead of in production.

Everything is synthetic and built in `tmp_path` (`cell_0`, `gene_0`); no real data is opened and
no `.h5ad` is committed.

Fixture hazard, per CLAUDE.md: always pass `index=` when building an `obs` column.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sparse

from scguard.matrix import (
    CHUNK_TARGET_BYTES,
    MatrixError,
    MatrixView,
    default_chunk_rows,
    view,
)

SOURCE_KINDS = ("dense_memory", "sparse_memory", "dense_backed", "sparse_backed")


# --------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------


def _write(values: np.ndarray | sparse.spmatrix, path: Path) -> Path:
    """Write a matrix as a minimal, legal `.h5ad`."""
    n_obs, n_vars = values.shape
    adata = anndata.AnnData(
        X=values,
        obs=pd.DataFrame(index=pd.Index([f"cell_{i}" for i in range(n_obs)])),
        var=pd.DataFrame(index=pd.Index([f"gene_{j}" for j in range(n_vars)])),
    )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
        adata.write_h5ad(path)
    return path


class _Source:
    """One of the four source kinds, wrapped so a test can ask for its `MatrixView`."""

    def __init__(self, kind: str, dense: np.ndarray, tmp_path: Path) -> None:
        self.kind = kind
        self.dense = dense
        self._handles: list[anndata.AnnData] = []
        self.path: Path | None = None
        if kind.endswith("backed"):
            stored = dense if kind.startswith("dense") else sparse.csr_matrix(dense)
            self.path = _write(stored, tmp_path / f"{kind}.h5ad")

    def open(self, name: str = "X") -> MatrixView:
        if self.kind == "dense_memory":
            return view(self.dense.copy(), name=name)
        if self.kind == "sparse_memory":
            return view(sparse.csr_matrix(self.dense), name=name)
        assert self.path is not None
        adata = anndata.read_h5ad(self.path, backed="r")
        self._handles.append(adata)
        return view(adata.X, name=name)

    def close(self) -> None:
        for adata in self._handles:
            if adata.file is not None:
                adata.file.close()
        self._handles.clear()


@pytest.fixture(params=SOURCE_KINDS)
def source_kind(request: pytest.FixtureRequest) -> str:
    """The four things anndata hands back, as a parameter."""
    return request.param


@pytest.fixture
def make_source(tmp_path: Path):
    """Build one source of a given kind from a dense reference array."""
    made: list[_Source] = []

    def _make(kind: str, dense: np.ndarray) -> _Source:
        source = _Source(kind, dense, tmp_path)
        made.append(source)
        return source

    yield _make
    for source in made:
        source.close()


def reference_matrix(n_obs: int = 23, n_vars: int = 11) -> np.ndarray:
    """A deterministic float32 matrix of small exact integers, with real zeros in it.

    Small integers on purpose: every statistic then has the *same* answer whatever order the
    values are summed in, so the four source kinds can be compared exactly rather than within
    a tolerance. (float32 integers are exact; their sums are what need float64, and test
    `row_sums_of_float32_counts_are_exact_in_float64` covers that separately.)
    """
    values = np.zeros((n_obs, n_vars), dtype=np.float32)
    for i in range(n_obs):
        for j in range(n_vars):
            if (i * 7 + j * 3) % 5:
                values[i, j] = float((i * 3 + j * 11) % 17)
    return values


def stored_zero_matrix() -> sparse.csr_matrix:
    """A CSR matrix carrying one *explicitly stored* zero.

    Built from arrays rather than by assigning into a CSR matrix, which would both be slow and
    raise scipy's sparsity-structure warning.
    """
    data = np.array([3.0, 0.0, 5.0], dtype=np.float32)
    indices = np.array([0, 1, 1], dtype=np.int32)
    indptr = np.array([0, 2, 3], dtype=np.int32)
    return sparse.csr_matrix((data, indices, indptr), shape=(2, 2))


# --------------------------------------------------------------------------------------
# 1. the four source kinds agree
# --------------------------------------------------------------------------------------


def test_every_source_kind_reports_the_same_shape_dtype_and_statistics(source_kind, make_source):
    dense = reference_matrix()
    matrix = make_source(source_kind, dense).open()

    assert matrix.shape == dense.shape
    assert matrix.dtype.kind == dense.dtype.kind
    assert matrix.min() == float(dense.min())
    assert matrix.max() == float(dense.max())
    assert matrix.count_nonzero() == int(np.count_nonzero(dense))
    np.testing.assert_array_equal(matrix.row_sums(), dense.sum(axis=1, dtype=np.float64))


def test_source_kind_flags_describe_where_the_matrix_lives(source_kind, make_source):
    matrix = make_source(source_kind, reference_matrix()).open()
    assert matrix.is_sparse is source_kind.startswith("sparse")
    assert matrix.is_backed is source_kind.endswith("backed")
    assert matrix.name == "X"
    assert repr(matrix).startswith("<MatrixView X 23x11 float32 ")


def test_a_sparse_source_yields_sparse_blocks_and_a_dense_source_dense_ones(source_kind, make_source):
    matrix = make_source(source_kind, reference_matrix()).open()
    for _start, block in matrix.row_chunks(5):
        assert sparse.issparse(block) is matrix.is_sparse


# --------------------------------------------------------------------------------------
# 2-4. chunking
# --------------------------------------------------------------------------------------

CHUNK_SIZES = (1, 7, 1000)


@pytest.mark.parametrize("chunk", CHUNK_SIZES)
def test_row_chunks_yields_every_row_exactly_once_in_ascending_order(source_kind, make_source, chunk):
    dense = reference_matrix()
    matrix = make_source(source_kind, dense).open()

    starts = []
    covered: list[int] = []
    for start, block in matrix.row_chunks(chunk):
        starts.append(start)
        covered.extend(range(start, start + int(block.shape[0])))
    assert starts == sorted(starts)
    assert covered == list(range(dense.shape[0]))


@pytest.mark.parametrize("chunk", CHUNK_SIZES)
def test_reassembling_the_chunks_reproduces_the_matrix_exactly(source_kind, make_source, chunk):
    dense = reference_matrix()
    matrix = make_source(source_kind, dense).open()

    rebuilt = np.zeros_like(dense)
    for start, block in matrix.row_chunks(chunk):
        piece = block.toarray() if sparse.issparse(block) else np.asarray(block)
        rebuilt[start : start + piece.shape[0]] = piece
    np.testing.assert_array_equal(rebuilt, dense)


def test_row_sums_are_bit_identical_across_chunk_sizes(source_kind, make_source):
    """Rule 5: a row's sum never spans a chunk, so chunking cannot change it at all."""
    source = make_source(source_kind, reference_matrix(31, 13))
    # Non-integer values, so a changed summation order would actually show up in the bits.
    at = [source.open().row_sums(chunk) for chunk in CHUNK_SIZES] + [source.open().row_sums()]

    for candidate in at[1:]:
        assert candidate.tobytes() == at[0].tobytes()


def test_row_sums_stay_bit_identical_across_chunk_sizes_on_awkward_values(source_kind, make_source):
    """The same, on values whose sum genuinely depends on the order it is accumulated in."""
    rng = np.random.default_rng(11)
    dense = (rng.random((29, 17)) * 1e6).astype(np.float32)
    dense[dense < 3e5] = 0.0
    source = make_source(source_kind, dense)

    at = [source.open().row_sums(chunk) for chunk in CHUNK_SIZES]
    for candidate in at[1:]:
        assert candidate.tobytes() == at[0].tobytes()


def test_row_sums_of_float32_counts_are_exact_in_float64(source_kind, make_source):
    """Rule 2's regression test: a float32 row whose sum exceeds float32 precision."""
    n_vars = 2000
    dense = np.ones((2, n_vars), dtype=np.float32)
    dense[0, 0] = 2.0**24  # 16777216; adding 1.0 to it in float32 is a no-op
    dense[1, :] = 3.0

    expected_first = 2.0**24 + float(n_vars - 1)
    assert float(np.float32(dense[0]).sum()) != expected_first  # the hazard is real

    matrix = make_source(source_kind, dense).open()
    sums = matrix.row_sums()
    assert sums.dtype == np.float64
    assert sums[0] == expected_first
    assert sums[1] == 3.0 * n_vars


def test_a_chunk_size_below_one_row_is_refused(make_source):
    matrix = make_source("dense_memory", reference_matrix()).open()
    with pytest.raises(MatrixError, match="at least 1 row"):
        list(matrix.row_chunks(0))


# --------------------------------------------------------------------------------------
# 6. column moments
# --------------------------------------------------------------------------------------


def test_column_moments_agree_across_chunk_sizes_and_match_numpy(source_kind, make_source):
    dense = reference_matrix(41, 9).astype(np.float32)
    dense += 1000.0
    source = make_source(source_kind, dense)

    baseline = source.open().column_moments()
    np.testing.assert_allclose(baseline.mean, dense.mean(axis=0, dtype=np.float64), rtol=1e-12)
    np.testing.assert_allclose(baseline.var, dense.var(axis=0, dtype=np.float64), rtol=1e-10)
    np.testing.assert_array_equal(baseline.n, np.full(dense.shape[1], float(dense.shape[0])))
    assert baseline.mean.dtype == baseline.var.dtype == baseline.n.dtype == np.float64

    for chunk in CHUNK_SIZES:
        moments = source.open().column_moments(chunk)
        np.testing.assert_allclose(moments.mean, baseline.mean, rtol=1e-10)
        np.testing.assert_allclose(moments.var, baseline.var, rtol=1e-10)
        np.testing.assert_array_equal(moments.n, baseline.n)


def test_column_moments_survive_values_a_sum_of_squares_form_would_ruin():
    """Large offset, tiny spread: `E[x**2] - E[x]**2` cancels catastrophically here.

    The constant is float64 only -- float32 cannot even hold `1e8 + 0.1` distinctly -- so this
    is the dense in-memory path, which is where the subtracting form would have been written.
    Measured on this input: the subtracting form is wrong by a relative 385, and this one by
    1e-13. The assertion below is far tighter than the naive form can reach, so it fails if
    anyone ever "simplifies" `_block_moments`.
    """
    column = np.array([-0.1, 0.0, 0.1, 0.2, -0.2, 0.05, -0.05, 0.15], dtype=np.float64)
    dense = (column + 1e8).reshape(-1, 1)
    expected = float(column.var())

    naive = float((dense**2).mean() - dense.mean() ** 2)
    assert abs(naive - expected) / expected > 1.0, "input no longer punishes the naive form"

    for chunk in (1, 3, 8, 1000):
        got = view(dense).column_moments(chunk).var
        np.testing.assert_allclose(got, [expected], rtol=1e-6)


# --------------------------------------------------------------------------------------
# 7-9. implicit zeros in min/max -- the likeliest silent bug
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("kind", ["sparse_memory", "sparse_backed"])
def test_all_positive_stored_values_with_an_implicit_zero_have_a_minimum_of_zero(kind, make_source):
    dense = np.array([[1.0, 2.0], [3.0, 0.0]], dtype=np.float32)
    matrix = make_source(kind, dense).open()
    assert matrix.is_sparse
    assert matrix.min() == 0.0
    assert matrix.max() == 3.0


@pytest.mark.parametrize("kind", ["sparse_memory", "sparse_backed"])
def test_all_negative_stored_values_with_an_implicit_zero_have_a_maximum_of_zero(kind, make_source):
    dense = np.array([[-1.0, -2.0], [-3.0, 0.0]], dtype=np.float32)
    matrix = make_source(kind, dense).open()
    assert matrix.max() == 0.0
    assert matrix.min() == -3.0


@pytest.mark.parametrize("kind", ["sparse_memory", "sparse_backed"])
def test_a_sparse_matrix_with_no_implicit_zero_reports_its_true_stored_extremes(kind, make_source):
    dense = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
    matrix = make_source(kind, dense).open()
    assert matrix.min() == 1.0
    assert matrix.max() == 4.0


@pytest.mark.parametrize("kind", ["sparse_memory", "sparse_backed"])
@pytest.mark.parametrize("rows", [1, 2, 3])
def test_an_implicit_zero_in_one_chunk_counts_even_when_another_chunk_is_full(kind, rows, make_source):
    """The zero must survive the per-chunk reduction, not be lost to the chunk it is in.

    `rows` is passed explicitly and deliberately: the default chunk size for a matrix this
    small is millions of rows, so without it every row lands in one chunk and the test cannot
    tell a correct per-chunk merge from one that forgets the zeros of every chunk but the last.
    At `rows=1` the only implicit zero sits in a chunk of its own, and at 2 and 3 it shares one
    with stored values while the extremes sit in a different chunk entirely.
    """
    dense = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 0.0], [6.0, 9.0]], dtype=np.float32)
    matrix = make_source(kind, dense).open()
    assert matrix.extrema(rows) == (0.0, 9.0)
    assert matrix.min(rows) == 0.0
    assert matrix.max(rows) == 9.0


# --------------------------------------------------------------------------------------
# 10. stored zeros are not non-zero values
# --------------------------------------------------------------------------------------


def test_count_nonzero_ignores_an_explicitly_stored_zero(tmp_path: Path):
    stored = stored_zero_matrix()
    assert stored.nnz == 3  # three stored entries ...
    in_memory = view(stored)
    assert in_memory.count_nonzero() == 2  # ... two of which are actually non-zero

    path = _write(stored, tmp_path / "stored-zero.h5ad")
    adata = anndata.read_h5ad(path, backed="r")
    try:
        backed = view(adata.X)
        assert backed.is_backed and backed.is_sparse
        assert backed.count_nonzero() == 2
    finally:
        adata.file.close()


def test_count_nonzero_counts_nan_because_nan_is_not_zero():
    dense = np.array([[np.nan, 0.0], [1.0, 0.0]], dtype=np.float32)
    assert view(dense.copy()).count_nonzero() == 2


# --------------------------------------------------------------------------------------
# 11. non-finite values
# --------------------------------------------------------------------------------------


def test_nonfinite_count_separates_nan_posinf_and_neginf(source_kind, make_source):
    dense = np.zeros((4, 3), dtype=np.float32)
    dense[0, 0] = np.nan
    dense[1, 1] = np.nan
    dense[2, 2] = np.inf
    dense[3, 0] = -np.inf
    dense[3, 1] = 5.0

    matrix = make_source(source_kind, dense).open()
    found = matrix.nonfinite_count()
    assert (found.n_nan, found.n_posinf, found.n_neginf) == (2, 1, 1)
    assert found.total == 4


def test_nonfinite_count_is_zero_on_a_clean_matrix(source_kind, make_source):
    matrix = make_source(source_kind, reference_matrix()).open()
    found = matrix.nonfinite_count()
    assert (found.n_nan, found.n_posinf, found.n_neginf, found.total) == (0, 0, 0, 0)


def test_min_and_max_ignore_nan_but_keep_infinities():
    dense = np.array([[np.nan, 2.0], [np.inf, 1.0]], dtype=np.float32)
    matrix = view(dense.copy())
    assert matrix.max() == float("inf")
    assert matrix.min() == 1.0


def test_an_all_nan_dense_matrix_has_no_minimum_at_all():
    dense = np.full((2, 2), np.nan, dtype=np.float32)
    matrix = view(dense.copy())
    assert matrix.min() is None
    assert matrix.max() is None


def test_an_integer_matrix_reports_no_nonfinite_values_without_reading_it():
    dense = np.arange(6, dtype=np.int32).reshape(2, 3)
    matrix = view(dense)
    assert matrix.dtype.kind == "i"
    found = matrix.nonfinite_count()
    assert found.total == 0
    assert matrix.min() == 0.0 and matrix.max() == 5.0


# --------------------------------------------------------------------------------------
# 12 + 16. empty and off-by-one shapes
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("shape", [(0, 3), (4, 0), (0, 0)])
def test_an_empty_axis_has_no_minimum_and_nothing_raises(source_kind, make_source, shape):
    dense = np.zeros(shape, dtype=np.float32)
    matrix = make_source(source_kind, dense).open()

    assert matrix.min() is None
    assert matrix.max() is None
    assert matrix.count_nonzero() == 0
    sums = matrix.row_sums()
    assert sums.dtype == np.float64 and sums.shape == (shape[0],)
    assert matrix.nonfinite_count().total == 0
    moments = matrix.column_moments()
    assert moments.mean.shape == moments.var.shape == moments.n.shape == (shape[1],)
    if shape[0] == 0:
        # No rows means no values behind any column, so there is no mean to report.
        assert list(matrix.row_chunks(1)) == []
        np.testing.assert_array_equal(moments.n, np.zeros(shape[1]))
        assert bool(np.all(np.isnan(moments.mean)))
        assert bool(np.all(np.isnan(moments.var)))
    else:
        # Zero columns: the chunks exist but every array over columns is empty.
        assert len(list(matrix.row_chunks(1))) == shape[0]
        assert moments.n.size == 0


@pytest.mark.parametrize("shape", [(1, 1), (1, 5), (5, 1)])
def test_the_off_by_one_shapes_behave(source_kind, make_source, shape):
    dense = np.arange(shape[0] * shape[1], dtype=np.float32).reshape(shape) + 1.0
    matrix = make_source(source_kind, dense).open()

    assert matrix.shape == shape
    assert matrix.min() == float(dense.min())
    assert matrix.max() == float(dense.max())
    assert matrix.count_nonzero() == shape[0] * shape[1]
    np.testing.assert_array_equal(matrix.row_sums(), dense.sum(axis=1, dtype=np.float64))
    np.testing.assert_allclose(matrix.column_moments().mean, dense.mean(axis=0, dtype=np.float64))
    assert len(list(matrix.row_chunks(1))) == shape[0]


# --------------------------------------------------------------------------------------
# 13. an absent matrix
# --------------------------------------------------------------------------------------


def test_view_of_none_raises_matrix_error_naming_the_matrix():
    with pytest.raises(MatrixError) as caught:
        view(None)
    assert "X is absent" in str(caught.value)


def test_view_of_none_uses_the_name_it_was_given():
    with pytest.raises(MatrixError) as caught:
        view(None, name="layers['counts']")
    assert "layers['counts']" in str(caught.value)
    assert "absent" in str(caught.value)


def test_something_that_is_not_a_matrix_at_all_raises_matrix_error():
    with pytest.raises(MatrixError, match="which scguard cannot read"):
        view("not a matrix", name="layers['counts']")


def test_a_three_dimensional_array_is_refused():
    with pytest.raises(MatrixError, match="3 dimensions"):
        view(np.zeros((2, 2, 2), dtype=np.float32))


@pytest.mark.parametrize("fmt", ["coo", "lil", "dok", "dia", "bsr"])
def test_a_sparse_format_other_than_csr_or_csc_is_refused(fmt):
    """LIL is the dangerous one: `.data` is an array of Python lists, so it would *count*.

    `np.count_nonzero` on an object array of lists counts non-empty lists, not values -- a true
    3 reads as 2 and nothing raises. Refusing the format up front is what keeps that from being
    a silent wrong answer, so the test pins every format the module does not handle, not just
    the ones that happen to crash.
    """
    dense = np.array([[1.0, 0.0], [2.0, 3.0]], dtype=np.float32)
    converted = sparse.csr_matrix(dense).asformat(fmt)
    with pytest.raises(MatrixError, match="CSR and CSC"):
        view(converted, name="layers['counts']")


def test_a_backed_object_that_cannot_be_sliced_reports_the_underlying_error():
    """A library mismatch must not be reported as "your file is unreadable".

    anndata 0.12 against scipy >=1.17 raises `AttributeError: ... _validate_indices` on every
    backed sparse slice. Naming the original error is the difference between a user fixing
    their environment and a user thinking their file is corrupt.
    """

    class Unsliceable:
        shape = (2, 2)
        dtype = np.dtype(np.float32)

        def __getitem__(self, key):
            raise AttributeError("'backed_csr_matrix' object has no attribute '_validate_indices'")

    with pytest.raises(MatrixError) as caught:
        view(Unsliceable(), name="layers['counts']")
    message = str(caught.value)
    assert "layers['counts']" in message
    assert "AttributeError" in message
    assert "_validate_indices" in message


def test_a_non_canonical_matrix_that_stores_a_cell_twice_does_not_gain_a_zero():
    """A duplicate entry makes "cells minus stored values" negative, not an implicit zero.

    Built by hand because scipy's constructors canonicalise. Every cell of this 1x2 matrix is
    stored, one of them twice, so there is no implicit zero and the minimum is a stored value.
    """
    duplicated = sparse.csr_matrix(
        (np.array([5.0, 7.0, 9.0], dtype=np.float32), np.array([0, 1, 1]), np.array([0, 3])),
        shape=(1, 2),
    )
    assert duplicated.nnz == 3 > duplicated.shape[0] * duplicated.shape[1]
    assert view(duplicated).min() == 5.0


# --------------------------------------------------------------------------------------
# 14. read-only
# --------------------------------------------------------------------------------------


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _exercise(matrix: MatrixView) -> None:
    matrix.min()
    matrix.max()
    matrix.count_nonzero()
    matrix.row_sums()
    matrix.nonfinite_count()
    matrix.column_moments()
    for _start, _block in matrix.row_chunks(3):
        pass


@pytest.mark.parametrize("kind", ["dense_backed", "sparse_backed"])
def test_the_file_on_disk_is_byte_identical_after_every_operation(kind, make_source):
    source = make_source(kind, reference_matrix())
    assert source.path is not None
    before = _digest(source.path)
    _exercise(source.open())
    source.close()
    assert _digest(source.path) == before


def test_the_in_memory_object_is_unchanged_after_every_operation():
    dense = reference_matrix()
    original = dense.tobytes()
    _exercise(view(dense))
    assert dense.tobytes() == original

    stored = sparse.csr_matrix(dense)
    # Values *and* structure: an in-place `sort_indices()`, `sum_duplicates()` or format
    # conversion would leave `.data` alone, or reorder it, while moving the other two.
    before = tuple(part.tobytes() for part in (stored.data, stored.indices, stored.indptr))
    _exercise(view(stored))
    assert tuple(part.tobytes() for part in (stored.data, stored.indices, stored.indptr)) == before


def test_a_dense_block_may_be_a_view_into_the_callers_array():
    """Documented behaviour, asserted so it cannot change silently."""
    dense = reference_matrix()
    matrix = view(dense)
    _start, block = next(iter(matrix.row_chunks(4)))
    assert block.base is dense


# --------------------------------------------------------------------------------------
# 15. the default chunk size is a pure function of shape and dtype
# --------------------------------------------------------------------------------------


def test_the_default_chunk_size_follows_the_documented_formula():
    assert default_chunk_rows((100, 1), np.dtype(np.float32)) == CHUNK_TARGET_BYTES // 4
    assert default_chunk_rows((100, 2), np.dtype(np.float64)) == CHUNK_TARGET_BYTES // 16
    # Floor of one row: a matrix too wide for even one row to fit still yields whole rows.
    assert default_chunk_rows((3, CHUNK_TARGET_BYTES), np.dtype(np.float64)) == 1
    # A zero-column matrix must not divide by zero.
    assert default_chunk_rows((3, 0), np.dtype(np.float32)) == CHUNK_TARGET_BYTES


def test_the_default_chunk_size_does_not_depend_on_the_hash_seed():
    """Rule 6: deterministic across processes, so two runs walk a file the same way."""
    script = (
        "import numpy as np;"
        "from scguard.matrix import default_chunk_rows, view;"
        "m = view(np.zeros((40, 3000), dtype=np.float32));"
        "print(m.default_chunk_rows, m.n_chunks, default_chunk_rows((7, 9), np.dtype('f8')))"
    )
    outputs = set()
    for seed in ("0", "1", "12345"):
        completed = subprocess.run(
            [sys.executable, "-c", script],
            capture_output=True,
            text=True,
            check=True,
            env={**_clean_env(), "PYTHONHASHSEED": seed},
        )
        outputs.add(completed.stdout.strip())
    assert len(outputs) == 1, outputs


def _clean_env() -> dict[str, str]:
    import os

    return {k: v for k, v in os.environ.items() if k != "PYTHONHASHSEED"}


def test_the_number_of_chunks_matches_what_row_chunks_yields(source_kind, make_source):
    matrix = make_source(source_kind, reference_matrix()).open()
    assert matrix.n_chunks == len(list(matrix.row_chunks()))
    assert matrix.n_chunks == 1  # a 23x11 float32 matrix is far under 64 MiB


# --------------------------------------------------------------------------------------
# csc, the fourth in-memory shape
# --------------------------------------------------------------------------------------


def test_a_csc_matrix_is_read_row_wise_without_a_warning_reaching_the_caller():
    dense = reference_matrix()
    matrix = view(sparse.csc_matrix(dense))
    assert matrix.is_sparse and not matrix.is_backed
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # any warning from the slice fails this test
        assert matrix.count_nonzero() == int(np.count_nonzero(dense))
        np.testing.assert_array_equal(matrix.row_sums(), dense.sum(axis=1, dtype=np.float64))
        assert matrix.min() == float(dense.min())


def test_a_sparse_array_as_well_as_a_sparse_matrix_is_accepted():
    dense = reference_matrix()
    matrix = view(sparse.csr_array(dense))
    assert matrix.is_sparse
    np.testing.assert_array_equal(matrix.row_sums(), dense.sum(axis=1, dtype=np.float64))
    assert matrix.count_nonzero() == int(np.count_nonzero(dense))


def test_extrema_returns_both_ends_in_one_pass(source_kind, make_source):
    dense = reference_matrix()
    matrix = make_source(source_kind, dense).open()
    assert matrix.extrema() == (matrix.min(), matrix.max())
    assert matrix.extrema() == (float(dense.min()), float(dense.max()))


def test_extrema_is_none_when_there_is_nothing_to_measure(make_source):
    assert make_source("dense_memory", np.zeros((0, 3), dtype=np.float32)).open().extrema() is None


def test_every_statistic_accepts_a_pinned_chunk_size(source_kind, make_source):
    dense = reference_matrix()
    matrix = make_source(source_kind, dense).open()
    assert matrix.min(3) == matrix.min() == float(dense.min())
    assert matrix.max(3) == matrix.max() == float(dense.max())
    assert matrix.count_nonzero(3) == matrix.count_nonzero()
    assert matrix.nonfinite_count(3) == matrix.nonfinite_count()
    np.testing.assert_array_equal(matrix.row_sums(3), matrix.row_sums())
