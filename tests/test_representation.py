"""`scguard.checks.representation` -- the scale and representation checks.

The plan's measured table is the acceptance test, not background reading. Every CV asserted
here was measured on this fixture before a line of the check was written, and the fixture is
reproduced exactly: **500 cells x 2000 genes, `default_rng(0).poisson(0.5)`, float32**. It gives
raw-count max 7.00 and `expm1` row-sum CV 0.0742, `log1p(CP10K)` max 4.30 and CV 0.000000,
`log1p` twice max 1.67 and CV 0.0185, and the top-200-variance gene subset CV 0.0943 -- the whole
table in docs/plan.md. If a change moves any of these numbers, the change is wrong until proven
otherwise.

Everything that touches a row sum runs over all four source kinds (dense/sparse x memory/backed),
because in-memory-only tests passed for 2a-matrix and would have hidden every `_CSRDataset` bug.

Everything is synthetic and built in `tmp_path` (`cell_0`, `gene_0`); no real data is opened and
no `.h5ad` is committed. Fixture hazard, per CLAUDE.md: always pass `index=` when building an
`obs` column.
"""

from __future__ import annotations

import dataclasses
import hashlib
import itertools
import math
import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sparse

from scguard import matrix
from scguard.checks import representation
from scguard.contract import ContractError, parse_contract
from scguard.results import Status

SOURCE_KINDS = ("dense_memory", "sparse_memory", "dense_backed", "sparse_backed")

#: The CVs measured in docs/plan.md, to the precision the plan states them at.
MEASURED_CV = {"raw_counts": 0.0742, "log_normalized": 0.0, "double_logged": 0.0185}

#: float32 storage costs the log-normalised CV about 6e-08 against an exact zero (measured), so
#: "0.000000" is asserted to 1e-06 and never to 0.0 exactly.
CV_TOLERANCE = 1e-4


# --------------------------------------------------------------------------------------
# the fixture the plan's numbers were measured on
# --------------------------------------------------------------------------------------


def raw_counts() -> np.ndarray:
    """500 x 2000 Poisson(0.5) counts, float32, seeded. Max 7.00."""
    return np.random.default_rng(0).poisson(0.5, size=(500, 2000)).astype(np.float32)


def log_normalized(counts: np.ndarray, *, target: float = 1e4) -> np.ndarray:
    """`log1p(counts / row_total * target)` -- the ordinary scanpy normalisation."""
    totals = counts.sum(axis=1, keepdims=True, dtype=np.float64)
    return np.log1p(counts / totals * target).astype(np.float32)


def double_logged(counts: np.ndarray) -> np.ndarray:
    """The headline bug: `log1p` applied to an already log-normalised matrix."""
    return np.log1p(log_normalized(counts)).astype(np.float32)


def log2_cpm(counts: np.ndarray) -> np.ndarray:
    """`log2(CPM + 1)` -- real, and the reason the base is inferred (docs/plan.md, convention B)."""
    totals = counts.sum(axis=1, keepdims=True, dtype=np.float64)
    return np.log2(counts / totals * 1e6 + 1.0).astype(np.float32)


def top_variance_genes(values: np.ndarray, keep: int) -> np.ndarray:
    """The `keep` most variable genes, in their original order -- HVG selection."""
    chosen = np.sort(np.argsort(values.var(axis=0))[-keep:])
    return values[:, chosen]


def _write(adata: anndata.AnnData, path: Path) -> Path:
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
        adata.write_h5ad(path)
    return path


@pytest.fixture(params=SOURCE_KINDS)
def source_kind(request: pytest.FixtureRequest) -> str:
    """The four things anndata hands back, as a parameter."""
    return request.param


@pytest.fixture
def open_adata(tmp_path: Path):
    """Build an AnnData around a matrix under one of the four source kinds.

    A backed one is written to `tmp_path` and reopened read-only; its handle is closed at
    teardown, which matters on Windows, where an open handle keeps the file locked.
    """
    handles: list[anndata.AnnData] = []
    written: list[Path] = []
    counter = itertools.count()

    def _open(
        values: np.ndarray,
        kind: str = "dense_memory",
        *,
        layers: Mapping[str, np.ndarray] | None = None,
        var_names: Sequence[str] | None = None,
    ) -> anndata.AnnData:
        n_obs, n_vars = values.shape
        names = list(var_names) if var_names is not None else [f"gene_{j}" for j in range(n_vars)]
        store = (lambda m: m) if kind.startswith("dense") else sparse.csr_matrix
        adata = anndata.AnnData(
            X=store(values),
            obs=pd.DataFrame(index=pd.Index([f"cell_{i}" for i in range(n_obs)])),
            var=pd.DataFrame(index=pd.Index(names)),
        )
        for name, layer in (layers or {}).items():
            adata.layers[name] = store(layer)
        if not kind.endswith("backed"):
            return adata
        path = _write(adata, tmp_path / f"t{next(counter)}.h5ad")
        written.append(path)
        backed = anndata.read_h5ad(path, backed="r")
        handles.append(backed)
        return backed

    _open.written = written
    yield _open
    for handle in handles:
        if handle.file is not None:
            handle.file.close()


def contract_for(**representation_section: Any):
    """A `Contract` built straight from a mapping.

    The checks are not wired into `run_checks` yet -- the planner registers the ids at merge
    time -- so every test here calls a check function directly with a contract it built. There
    is no `Contract.from_mapping`; `parse_contract` is the constructor.
    """
    return parse_contract({"version": 1, "representation": representation_section})


def only(result: Any) -> dict[str, Any]:
    """The one examined matrix's detail block, asserting there is exactly one."""
    matrices = result.details["matrices"]
    assert len(matrices) == 1, f"expected one examined matrix, got {[m['matrix'] for m in matrices]}"
    return matrices[0]


# --------------------------------------------------------------------------------------
# 1. the measured CV table reproduces, in every source kind
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("label", "expected"),
    [
        ("raw_counts", MEASURED_CV["raw_counts"]),
        ("log_normalized", MEASURED_CV["log_normalized"]),
        ("double_logged", MEASURED_CV["double_logged"]),
    ],
)
def test_the_plans_cv_table_reproduces(open_adata, source_kind, label, expected):
    """docs/plan.md's table: 0.0742 / 0.000000 / 0.0185, from `expm1` row sums.

    Asserted on the detector itself at base e, which is what the plan measured -- base
    *inference* is a separate question and gets its own test, because on raw counts the best
    base is not e.
    """
    counts = raw_counts()
    values = {
        "raw_counts": counts,
        "log_normalized": log_normalized(counts),
        "double_logged": double_logged(counts),
    }[label]
    adata = open_adata(values, source_kind)
    view = matrix.view(adata.X)
    cv = representation._cv(representation._inverse_row_sums(view, "e"))
    assert cv == pytest.approx(expected, abs=CV_TOLERANCE)


def test_the_plans_max_table_does_not_separate_the_three(open_adata):
    """The design this one replaced: with `value_max: 50` all three matrices pass (7.00/4.30/1.67)."""
    counts = raw_counts()
    maxima = [
        matrix.view(open_adata(values).X).max()
        for values in (counts, log_normalized(counts), double_logged(counts))
    ]
    assert maxima == pytest.approx([7.00, 4.30, 1.67], abs=0.01)
    assert all(value < 50 for value in maxima)


def test_the_statistics_do_not_depend_on_the_chunk_size(open_adata, source_kind):
    """A row's sum never spans a chunk, so chunking cannot move the verdict (guess G1).

    Every fixture here is 500 x 2000, which is one chunk at the 64 MiB target -- 8388 rows --
    so without forcing the chunk height this suite would never execute the multi-chunk path at
    all, and the first large file would be its first run. Both walking statistics therefore
    take a `rows` argument, and this compares 72 chunks of 7 rows against the single chunk.
    """
    adata = open_adata(log_normalized(raw_counts()), source_kind)
    view = matrix.view(adata.X)
    assert view.n_chunks == 1, "the fixture is one chunk at the default size, hence `rows` below"

    whole = representation._inverse_row_sums(view, "e")
    chunked = representation._inverse_row_sums(view, "e", 7)
    assert np.array_equal(whole, chunked), "row sums must be bit-identical, not merely close"
    assert representation._fractional_count(view) == representation._fractional_count(view, 7)

    # ...and against an independent reimplementation, so "identical" is not two copies of the
    # same mistake.
    by_hand = np.zeros_like(whole)
    for start, block in view.row_chunks(13):
        dense = np.asarray(block.todense() if sparse.issparse(block) else block, dtype=np.float64)
        by_hand[start : start + dense.shape[0]] = np.expm1(dense).sum(axis=1)
    assert np.allclose(whole, by_hand, rtol=0, atol=1e-9)


# --------------------------------------------------------------------------------------
# 2-4. raw_counts -- the headline catch
# --------------------------------------------------------------------------------------


def test_raw_counts_passes_on_counts(open_adata, source_kind):
    result = representation.check_raw_counts(
        open_adata(raw_counts(), source_kind), contract_for(X="raw_counts")
    )
    assert result.id == "representation.raw_counts"
    assert result.status is Status.PASS
    assert only(result)["n_fractional_entries"] == 0


def test_raw_counts_fails_on_a_doubly_log_normalised_matrix(open_adata, source_kind):
    """**The headline test.** A doubly-logged matrix declared `raw_counts` is fractional.

    This -- not `representation.log_normalized` -- is what catches counts that were already
    log-normalised, and it is a hard fail. No bound on the maximum would have seen it: this
    matrix's largest value is 1.67.
    """
    adata = open_adata(double_logged(raw_counts()), source_kind)
    result = representation.check_raw_counts(adata, contract_for(X="raw_counts"))
    assert result.status is Status.FAIL
    assert "fractional" in result.message
    detail = only(result)
    # Counted independently from the fixture, rather than by restating the check's own division.
    values = double_logged(raw_counts())
    expected = int(np.count_nonzero(values != np.rint(values)))
    assert expected > 0
    assert detail["n_fractional_entries"] == expected
    assert detail["fraction_fractional"] == pytest.approx(expected / values.size)
    # The count is named in the user's terms, with the percentage, not as a restated rule.
    assert f"{detail['fraction_fractional']:.1%}" in result.message


def test_raw_counts_names_log_normalisation_as_the_cause_when_the_row_sums_are_constant(open_adata):
    """A singly log-normalised matrix declared `raw_counts`: fail, and say *why* it looks wrong."""
    result = representation.check_raw_counts(
        open_adata(log_normalized(raw_counts())), contract_for(X="raw_counts")
    )
    assert result.status is Status.FAIL
    assert "already log-normalised" in result.message
    assert only(result)["row_sum_cv"] == pytest.approx(0.0, abs=CV_TOLERANCE)


def test_raw_counts_fails_on_negative_values(open_adata, source_kind):
    counts = raw_counts()
    counts[7, 11] = -1.0
    result = representation.check_raw_counts(open_adata(counts, source_kind), contract_for(X="raw_counts"))
    assert result.status is Status.FAIL
    assert "never negative" in result.message
    assert only(result)["min"] == -1.0


@pytest.mark.parametrize(
    ("limit", "status"),
    [(0.03, Status.PASS), (0.031, Status.PASS), (0.029, Status.FAIL), (0.0, Status.FAIL)],
)
def test_max_fractional_entries_is_inclusive_at_its_boundary(open_adata, source_kind, limit, status):
    """3 fractional entries in 100 is a fraction of exactly 0.03; `0.03` passes, `0.029` fails."""
    counts = np.arange(100, dtype=np.float32).reshape(10, 10) % 4
    counts[0, :3] = [0.5, 1.5, 2.5]
    adata = open_adata(counts, source_kind)
    result = representation.check_raw_counts(
        adata, contract_for(X="raw_counts", raw_counts={"max_fractional_entries": limit})
    )
    assert only(result)["fraction_fractional"] == 0.03
    assert result.status is status


def test_raw_counts_does_not_call_nan_a_fraction(open_adata, source_kind):
    """A NaN is not a fractional entry, and failing counts for "1 fractional entry" that is
    really one NaN would name the wrong cause. The verdict is a warn pointing at the right id."""
    counts = raw_counts()
    counts[3, 4] = np.nan
    result = representation.check_raw_counts(open_adata(counts, source_kind), contract_for(X="raw_counts"))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["n_fractional_entries"] == 0
    assert detail["n_nan"] == 1
    assert "integrity.no_nonfinite" in result.message


def test_raw_counts_passes_on_an_integer_dtype_without_reading_it(open_adata):
    """An integer matrix cannot hold a fraction, so the answer needs no walk at all."""
    adata = open_adata(np.arange(20, dtype=np.int32).reshape(4, 5))
    result = representation.check_raw_counts(adata, contract_for(X="raw_counts"))
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["dtype"] == "int32" and detail["n_fractional_entries"] == 0
    # The same values as float64 are judged whole too, so the early return agrees with the walk.
    as_float = open_adata(np.arange(20, dtype=np.float64).reshape(4, 5))
    assert representation._fractional_count(matrix.view(as_float.X)) == 0


# --------------------------------------------------------------------------------------
# 5-10. log_normalized -- the detector, its inference, and its known false alarm
# --------------------------------------------------------------------------------------


def test_log_normalized_passes_on_log1p_cp10k(open_adata, source_kind):
    adata = open_adata(log_normalized(raw_counts()), source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.id == "representation.log_normalized"
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["row_sum_cv"] == pytest.approx(0.0, abs=CV_TOLERANCE)
    assert detail["n_zero_rows"] == 0


def test_log_normalized_warns_on_raw_counts_and_names_gene_subsetting(open_adata, source_kind):
    """Raw counts declared log-normalised: `warn`, never `fail` and never `pass`.

    A `fail` here would false-fail every legitimately HVG-subset matrix (measured: CV 0.0943 on
    200 of 2000 genes), which is why the known false alarm is named in the message instead of
    being hidden behind a harder verdict.
    """
    adata = open_adata(raw_counts(), source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.status is Status.WARN
    assert "gene subsetting" in result.message
    assert "severity" in result.message
    assert only(result)["row_sum_cv"] > 0.01


def test_log_normalized_warns_on_a_doubly_log_normalised_matrix(open_adata, source_kind):
    """The division of labour: the same file `raw_counts` hard-fails is only a warn here.

    Declared `log_normalized`, doubly-logged data genuinely is log-ish -- twice over -- so the
    honest answer is a warn carrying the numbers, and the fractional-entry fail under
    `raw_counts` is where the bug actually gets caught.
    """
    result = representation.check_log_normalized(
        open_adata(double_logged(raw_counts())), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    assert only(result)["row_sum_cv"] > 0.01


@pytest.mark.parametrize(
    ("builder", "base", "target"),
    [(log_normalized, "e", 1e4), (log2_cpm, 2, 1e6)],
)
def test_base_inference_recovers_the_base_and_reports_it(open_adata, source_kind, builder, base, target):
    """`log1p(CP10K)` recovers e, `log2(CPM + 1)` recovers 2, and the record says which."""
    adata = open_adata(builder(raw_counts()), source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["base"] == base
    assert detail["base_inferred"] is True
    assert f"base {base} (inferred)" in result.message
    # Every candidate's score is reported, so a disputed verdict needs no re-run.
    assert set(detail["base_scores"]) == {"e", "2", "10"}
    # Decisive, not a tie the candidate order happened to break: every other base scores worse.
    others = [cv for name, cv in detail["base_scores"].items() if name != str(base)]
    assert all(cv > detail["row_sum_cv"] for cv in others), detail["base_scores"]


@pytest.mark.parametrize(("builder", "target"), [(log_normalized, 1e4), (log2_cpm, 1e6)])
def test_the_inferred_target_comes_back_as_the_real_depth(open_adata, builder, target):
    detail = only(
        representation.check_log_normalized(
            open_adata(builder(raw_counts())), contract_for(X="log_normalized")
        )
    )
    assert detail["inferred_target"] == pytest.approx(target, rel=1e-3)


def test_a_declared_base_is_reported_as_declared_not_inferred(open_adata, source_kind):
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts()), source_kind),
        contract_for(X="log_normalized", log_normalized={"base": "e"}),
    )
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["base"] == "e" and detail["base_inferred"] is False
    assert "base e (declared)" in result.message


def test_base_inference_ties_break_in_candidate_order():
    """Deterministic or nothing: equal CVs give the earliest candidate, never dict order."""

    class _Flat:
        """A view whose every candidate base scores exactly the same CV."""

        n_obs = 3

        def __init__(self) -> None:
            self.seen: list[Any] = []

    flat = _Flat()

    def constant_sums(view: Any, base: Any, rows: int | None = None) -> np.ndarray:
        flat.seen.append(base)
        return np.array([2.0, 2.0, 2.0])

    original = representation._inverse_row_sums
    representation._inverse_row_sums = constant_sums
    try:
        best, cv, scores = representation._infer_base(flat, representation.BASE_CANDIDATES)
    finally:
        representation._inverse_row_sums = original
    assert best == "e" and cv == 0.0
    assert flat.seen == list(representation.BASE_CANDIDATES)
    assert scores == {"e": 0.0, "2": 0.0, "10": 0.0}


def test_a_pseudocount_of_half_does_not_move_the_verdict(open_adata, source_kind):
    """`log(x + 0.5)` shifts the recovered depth by a constant and leaves the spread at zero.

    Measured on this fixture: the depth comes back as 9000 against a true 1e4 -- `n_genes *
    (pc - 1)` -- with the CV unmoved. That is exactly why there is no pseudocount key.
    """
    counts = raw_counts()
    totals = counts.sum(axis=1, keepdims=True, dtype=np.float64)
    with_pseudocount = np.log(counts / totals * 1e4 + 0.5).astype(np.float32)
    adata = open_adata(with_pseudocount, source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["row_sum_cv"] == pytest.approx(0.0, abs=CV_TOLERANCE)
    assert detail["inferred_target"] == pytest.approx(9000.0, rel=1e-3)


def test_gene_subsetting_is_the_false_alarm_and_cell_subsetting_is_not(open_adata, source_kind):
    """2000 genes down to 200 warns at CV 0.0943; the same matrix cut to 100 cells still passes."""
    values = log_normalized(raw_counts())
    genes = open_adata(
        top_variance_genes(values, 200), source_kind, var_names=[f"gene_{j}" for j in range(200)]
    )
    subset = representation.check_log_normalized(genes, contract_for(X="log_normalized"))
    assert subset.status is Status.WARN
    # 0.0943 is the plan's number, measured at base e. Base inference then shops for a better
    # base and finds one (0.0876 at base 2) -- which is worth knowing: inference *narrows* the
    # gap a subset matrix opens, so it buys the detector less headroom than the plan assumed.
    detail = only(subset)
    assert detail["base_scores"]["e"] == pytest.approx(0.0943, abs=1e-3)
    assert detail["row_sum_cv"] == pytest.approx(0.0876, abs=1e-3)
    assert "gene subsetting" in subset.message

    cells = open_adata(values[:100], source_kind)
    kept = representation.check_log_normalized(cells, contract_for(X="log_normalized"))
    assert kept.status is Status.PASS
    assert only(kept)["row_sum_cv"] == pytest.approx(0.0, abs=CV_TOLERANCE)


def test_an_empty_cell_is_counted_and_named_rather_than_skewing_in_silence(open_adata, source_kind):
    """Guess G3: one all-zero row in 500 moves the CV from 6e-08 to 0.0448.

    So the warn it produces has to say so, and carry the CV over the rows that are not empty.
    """
    values = log_normalized(raw_counts())
    values[3] = 0.0
    adata = open_adata(values, source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["n_zero_rows"] == 1
    assert detail["row_sum_cv"] == pytest.approx(0.0448, abs=1e-3)
    assert detail["row_sum_cv_nonzero_rows"] == pytest.approx(0.0, abs=CV_TOLERANCE)
    assert "sum to 0" in result.message


def test_value_max_catches_an_absurd_maximum(open_adata, source_kind):
    """The sanity bound still earns its keep -- it just is not what separates the three kinds."""
    values = log_normalized(raw_counts())
    values[1, 1] = 1e6
    adata = open_adata(values, source_kind)
    result = representation.check_log_normalized(adata, contract_for(X="log_normalized"))
    assert result.status is Status.FAIL
    assert only(result)["reason"] == "value_max_exceeded"
    assert "value_max" in result.message


def test_a_constant_row_matrix_does_not_divide_by_zero(open_adata, source_kind):
    """Every row identical: the CV is 0 by construction, and a zero mean must not raise."""
    identical = np.tile(np.linspace(0.0, 2.0, 50, dtype=np.float32), (20, 1))
    constant = representation.check_log_normalized(
        open_adata(identical, source_kind), contract_for(X="log_normalized")
    )
    assert constant.status is Status.PASS
    assert only(constant)["row_sum_cv"] == 0.0

    empty = representation.check_log_normalized(
        open_adata(np.zeros((20, 50), dtype=np.float32), source_kind), contract_for(X="log_normalized")
    )
    assert empty.status is Status.WARN
    assert only(empty)["reason"] == "no_scale"
    assert representation._cv(np.zeros(5)) is None


def test_log_normalized_cannot_judge_a_matrix_with_a_nan(open_adata):
    """A NaN makes its row's sum NaN, so the CV would be a statement about nothing."""
    values = log_normalized(raw_counts())
    values[2, 2] = np.nan
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    assert result.status is Status.WARN
    assert only(result)["reason"] == "nonfinite_present"
    assert "integrity.no_nonfinite" in result.message


def test_a_declared_target_is_named_as_not_used_as_evidence(open_adata):
    """`target:` is in the schema and is never judged on -- but it is not silently dropped."""
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts())),
        contract_for(X="log_normalized", log_normalized={"target": 1e4}),
    )
    assert result.status is Status.PASS
    assert result.details["keys_not_judged"] == ["target"]
    assert "not used as evidence" in result.message


@pytest.mark.parametrize("base", ["ln", 1, 0, True, None])
def test_an_unusable_base_is_said_out_loud(open_adata, base):
    """`base: 1` is not a base. Guessing `auto` instead would be a verdict under a convention
    nobody declared, which is the worst failure mode this tool has."""
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts())),
        contract_for(X="log_normalized", log_normalized={"base": base}),
    )
    if base is None:
        # `base:` written with no value is the same as not writing it: infer.
        assert result.status is Status.PASS
        return
    assert result.status is Status.WARN
    assert only(result)["reason"] == "base_unusable"


def test_an_unusable_threshold_is_said_out_loud(open_adata):
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts())),
        contract_for(X="log_normalized", log_normalized={"row_sum_cv_max": "tight"}),
    )
    assert result.status is Status.WARN
    assert only(result)["unusable_key"] == "row_sum_cv_max"


# --------------------------------------------------------------------------------------
# 11. scaled
# --------------------------------------------------------------------------------------


def centred(n_obs: int = 200, n_vars: int = 20) -> np.ndarray:
    """Column-centred, unit-variance data -- what `scaled` is supposed to mean."""
    block = np.random.default_rng(3).normal(size=(n_obs, n_vars))
    return ((block - block.mean(axis=0)) / block.std(axis=0)).astype(np.float32)


def test_scaled_passes_on_centred_data(open_adata, source_kind):
    result = representation.check_scaled(open_adata(centred(), source_kind), contract_for(X="scaled"))
    assert result.id == "representation.scaled"
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["n_off_centre"] == 0 and detail["n_off_scale"] == 0
    assert detail["mean_bound"] == pytest.approx(3 / np.sqrt(200))


def test_scaled_fails_on_uncentred_data(open_adata, source_kind):
    result = representation.check_scaled(open_adata(centred() + 5.0, source_kind), contract_for(X="scaled"))
    assert result.status is Status.FAIL
    assert "not centred" in result.message
    assert only(result)["n_off_centre"] == 20


def test_scaled_flags_a_constant_feature(open_adata, source_kind):
    """A *nonzero* constant feature cannot come out of dividing by a standard deviation."""
    values = centred()
    values[:, 5] = 2.0
    result = representation.check_scaled(open_adata(values, source_kind), contract_for(X="scaled"))
    assert result.status is Status.FAIL
    assert "gene_5" in result.message
    detail = only(result)
    assert detail["n_constant_features"] == 1
    assert detail["off_scale_features"] == ["gene_5"] or detail["off_centre_features"] == ["gene_5"]


def test_scaled_flags_an_all_zero_feature_as_dead_rather_than_mis_scaled(open_adata, source_kind):
    """Scaling a gene with no variance leaves a column of zeros, so this is dead-feature debris
    and is judged against `max_zero_fraction` -- a warn that names it, not a scale contradiction."""
    values = centred()
    values[:, 5] = 0.0
    result = representation.check_scaled(open_adata(values, source_kind), contract_for(X="scaled"))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["n_zero_features"] == 1
    assert detail["zero_fraction"] == pytest.approx(0.05)
    assert detail["reason"] == "zero_features"
    assert "all zero" in result.message


def test_clipping_a_matrix_with_nothing_to_clip_changes_no_verdict(open_adata):
    """Clipping standard-normal data at scanpy's `max_value=10` is a no-op: its largest z-score
    is 2.67. Kept as the control for the test below, which has something to clip."""
    values = centred()
    assert np.abs(values).max() < 10.0, "this fixture must have nothing to clip, or it proves nothing"
    result = representation.check_scaled(open_adata(np.clip(values, -10.0, 10.0)), contract_for(X="scaled"))
    assert result.status is Status.PASS
    assert only(result)["sd_max"] == pytest.approx(1.0, abs=1e-3)


# --------------------------------------------------------------------------------------
# 12-13. kinds, targets, layers and skips
# --------------------------------------------------------------------------------------


def test_value_max_is_not_what_separates_the_three_kinds(open_adata):
    """All three matrices pass `value_max: 50` when declared log-normalised, so the bound cannot
    be the test; only the row-sum CV tells them apart."""
    counts = raw_counts()
    verdicts = {}
    for label, values in (
        ("raw_counts", counts),
        ("log_normalized", log_normalized(counts)),
        ("double_logged", double_logged(counts)),
    ):
        result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
        verdicts[label] = result.status
        assert only(result).get("reason") != "value_max_exceeded"
    assert verdicts == {
        "raw_counts": Status.WARN,
        "log_normalized": Status.PASS,
        "double_logged": Status.WARN,
    }


def test_every_target_of_a_kind_is_judged(open_adata):
    """`X` and a layer, both declared `raw_counts`: one record, worst-wins, both named."""
    counts = raw_counts()
    adata = open_adata(counts, layers={"logcounts": log_normalized(counts)})
    result = representation.check_raw_counts(
        adata, contract_for(X="raw_counts", layers={"logcounts": "raw_counts"})
    )
    assert result.status is Status.FAIL
    assert result.details["matrices_examined"] == ["X", "layers['logcounts']"]
    assert [entry["status"] for entry in result.details["matrices"]] == ["pass", "fail"]


def test_a_layer_and_x_can_declare_different_kinds(open_adata):
    counts = raw_counts()
    adata = open_adata(counts, layers={"logcounts": log_normalized(counts)})
    contract = contract_for(X="raw_counts", layers={"logcounts": "log_normalized"})
    assert representation.check_raw_counts(adata, contract).status is Status.PASS
    logged = representation.check_log_normalized(adata, contract)
    assert logged.status is Status.PASS
    assert logged.details["matrices_examined"] == ["layers['logcounts']"]


def test_a_declared_layer_missing_from_the_file_is_named_and_is_not_a_pass(open_adata):
    adata = open_adata(raw_counts())
    result = representation.check_raw_counts(
        adata, contract_for(X="raw_counts", layers={"counts": "raw_counts"})
    )
    assert result.status is Status.WARN
    assert result.details["layers_missing"] == ["counts"]
    assert "not in the file" in result.message


def test_a_kind_whose_only_target_is_a_missing_layer_examines_nothing(open_adata):
    result = representation.check_scaled(open_adata(centred()), contract_for(layers={"scaled": "scaled"}))
    assert result.status is Status.WARN
    assert result.details["reason"] == "nothing_examined"


@pytest.mark.parametrize(
    "check",
    [representation.check_raw_counts, representation.check_log_normalized, representation.check_scaled],
)
def test_an_absent_representation_section_skips(open_adata, check):
    result = check(open_adata(raw_counts()), parse_contract({"version": 1}))
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "section_absent"
    assert "no `representation:` section" in result.message


@pytest.mark.parametrize(
    "check",
    [representation.check_raw_counts, representation.check_log_normalized, representation.check_scaled],
)
def test_a_kind_no_target_declares_skips(open_adata, check):
    """And `skipped` is never `pass`: a check that did not run must not read as green."""
    result = check(open_adata(raw_counts()), contract_for())
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "key_absent"


def test_the_loader_rejects_an_unrecognised_kind():
    """`X: raw_count` would declare no kind at all: all three checks skip and the matrix goes
    unjudged at exit 0. A declared kind selects the check rather than tuning it, so a typo is a
    broken contract, not a mis-tuned one, and the loader says so before anything is measured."""
    with pytest.raises(ContractError) as raised:
        contract_for(X="raw_count")
    assert "unknown kind 'raw_count'" in str(raised.value)
    assert "did you mean 'raw_counts'?" in str(raised.value)

    with pytest.raises(ContractError):
        contract_for(layers={"counts": "raw_count"})


def test_an_unrecognised_kind_is_still_named_in_the_skip(open_adata):
    """The loader is the guard; this is the backstop behind it.

    Reached by building a `Contract` around `parse_contract`, which is the only way a bad kind
    can now exist. Kept rather than deleted because the check must not read green if a future
    constructor forgets the guard -- and tested, because a backstop nobody exercises is a
    guarantee nobody has.
    """
    honest = contract_for(X="raw_counts")
    smuggled = dataclasses.replace(honest, data={**honest.data, "representation": {"X": "raw_count"}})
    result = representation.check_raw_counts(open_adata(raw_counts()), smuggled)
    assert result.status is Status.SKIPPED
    assert "unrecognised kind" in result.message
    assert "'raw_count'" in result.message


def test_a_kind_declared_without_its_tuning_section_still_runs_on_the_documented_defaults(open_adata):
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts())), contract_for(X="log_normalized")
    )
    assert result.status is Status.PASS
    assert result.details["thresholds"] == {"base": "auto", "row_sum_cv_max": 0.01, "value_max": 50}
    assert result.details["thresholds_defaulted"] == ["base", "row_sum_cv_max", "value_max"]


def test_a_matrix_that_cannot_be_read_is_named_and_is_not_a_pass(tmp_path: Path):
    """A legal `.h5ad` can carry `X=None` with its data in a layer; that is data, not a crash."""
    adata = anndata.AnnData(
        obs=pd.DataFrame(index=pd.Index(["cell_0", "cell_1"])),
        var=pd.DataFrame(index=pd.Index(["gene_0", "gene_1"])),
    )
    adata.layers["counts"] = np.zeros((2, 2), dtype=np.float32)
    result = representation.check_raw_counts(adata, contract_for(X="raw_counts"))
    assert result.status is Status.WARN
    assert result.details["reason"] == "nothing_examined"
    assert result.details["matrices_unreadable"][0]["matrix"] == "X"


def test_every_record_carries_the_numbers_it_judged_on(open_adata):
    """Rule 3: a user disputing a verdict must see what convinced it without re-running anything."""
    counts = raw_counts()
    adata = open_adata(counts, layers={"logcounts": log_normalized(counts), "z": centred(500, 2000)})
    contract = contract_for(X="raw_counts", layers={"logcounts": "log_normalized", "z": "scaled"})
    for check, keys in (
        (representation.check_raw_counts, ("n_fractional_entries", "fraction_fractional", "min", "max")),
        (
            representation.check_log_normalized,
            ("row_sum_cv", "base", "base_inferred", "inferred_target", "n_zero_rows"),
        ),
        (representation.check_scaled, ("n_off_centre", "n_off_scale", "sd_min", "sd_max", "mean_bound")),
    ):
        detail = only(check(adata, contract))
        assert set(keys) <= set(detail), f"{check.__name__} is missing {set(keys) - set(detail)}"
        assert {"matrix", "shape", "dtype", "is_sparse", "is_backed", "status"} <= set(detail)


def test_nothing_is_printed_and_nothing_exits(open_adata, capsys):
    """Rule 6: a check returns a record. It never prints and never calls `sys.exit`."""
    adata = open_adata(double_logged(raw_counts()))
    contract = contract_for(X="raw_counts")
    assert representation.check_raw_counts(adata, contract).status is Status.FAIL
    assert capsys.readouterr() == ("", "")


def test_the_checks_never_mutate_the_matrix(open_adata, source_kind):
    """Rule 5: read, judge, report. The file and the object come back untouched."""
    values = log_normalized(raw_counts())
    before = values.copy()
    adata = open_adata(values, source_kind)
    contract = contract_for(X="log_normalized")
    # For a backed kind the array above is no longer the matrix under test, so the file's own
    # bytes are what has to come back unchanged.
    digests = [hashlib.sha256(path.read_bytes()).hexdigest() for path in open_adata.written]
    representation.check_log_normalized(adata, contract)
    representation.check_raw_counts(adata, contract_for(X="raw_counts"))
    representation.check_scaled(adata, contract_for(X="scaled"))
    assert np.array_equal(values, before)
    assert [hashlib.sha256(path.read_bytes()).hexdigest() for path in open_adata.written] == digests
    assert source_kind.endswith("memory") or digests, "a backed kind must have written a file to hash"


def test_a_value_too_large_to_invert_reports_no_scale_rather_than_overflowing(open_adata):
    """With `value_max` raised out of the way, a huge entry overflows `expm1` to +Inf.

    Found by the test above: the first version measured `value_max` *after* inferring the base,
    so a matrix whose largest value was 1e6 came back "no scale to judge" instead of naming the
    value. `value_max` is now a precondition. This test covers what is left when a user raises
    the bound past the overflow -- a warn naming the largest value, never a crash and never a
    numpy warning on their stderr.
    """
    values = log_normalized(raw_counts())
    values[1, 1] = 1e6
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = representation.check_log_normalized(
            open_adata(values), contract_for(X="log_normalized", log_normalized={"value_max": 1e9})
        )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "not_invertible"
    assert detail["max"] == pytest.approx(1e6)
    assert "1e+06" in result.message


# --------------------------------------------------------------------------------------
# 17. regressions for what the fresh review found
# --------------------------------------------------------------------------------------


def negative_depth_values() -> np.ndarray:
    """Row sums that invert to a *negative* depth, varying from row to row.

    Every entry is `log(pc)` for a tiny pseudocount, which inverts to about -1, so a row of 50
    inverts to about -50; row `i` has `i` entries at `log(0.5)` instead, which invert to -0.5,
    so the sums run from -50 up to -30.5. Mean -40, CV about -0.15.
    """
    values = np.full((40, 50), math.log(1e-6), dtype=np.float32)
    for i in range(40):
        values[i, :i] = math.log(0.5)
    return values


def test_a_negative_recovered_depth_is_never_a_pass(open_adata, source_kind):
    """**Regression, found by review.** A negative CV is below every threshold.

    `_cv` originally guarded only a zero mean, so a matrix whose inverted row sums were
    *negative* produced a negative CV, `cv > cv_max` could never be true, and `_infer_base`
    preferred whichever base scored most negative -- the one most strongly guaranteeing a pass.
    This matrix's row sums run from -50 to -30.5 and it came back
    `pass "row sums are per-cell constant"`. A per-cell depth is a positive quantity; a
    negative one means the convention was not recovered and must not read as green.
    """
    values = negative_depth_values()
    assert np.expm1(values.astype(np.float64)).sum(axis=1).mean() < 0  # the premise, measured
    result = representation.check_log_normalized(
        open_adata(values, source_kind), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "negative_depth"
    assert detail["recovered_depth"] < 0
    assert detail["base"] is None and all(cv is None for cv in detail["base_scores"].values())
    assert "pseudocount" in result.message


def test_a_tiny_pseudocount_over_a_whole_gene_axis_is_not_called_constant(open_adata):
    """The same bug in its realistic clothes: `log(x + 1e-6)` over an unfiltered gene axis.

    Inverting recovers `target + n_genes * (pc - 1)`, so 20 000 genes at a depth of 10 000 come
    back at about -10 000. The convention is real and the data is fine; scguard simply cannot
    establish the scale from it, which is a warn carrying the number, not a pass.
    """
    counts = np.random.default_rng(0).poisson(0.5, size=(60, 20000)).astype(np.float32)
    totals = counts.sum(axis=1, keepdims=True, dtype=np.float64)
    values = np.log(counts / totals * 1e4 + 1e-6).astype(np.float32)
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "negative_depth"
    assert detail["recovered_depth"] == pytest.approx(-10000.0, rel=0.05)


def clipped_scaled_values() -> np.ndarray:
    """Scaled data with something to clip: genes detected in few cells, z-scored, clipped at 10.

    A gene detected in a handful of the 500 cells z-scores those cells far past 10 -- the single
    outlier of a 500-cell column lands near sqrt(500) = 22 -- so `sc.pp.scale(max_value=10)`
    collapses that column's standard deviation. Deterministic: gene `j` is detected in
    `j % 25 + 1` cells, chosen by a seeded generator.
    """
    rng = np.random.default_rng(11)
    counts = np.zeros((500, 200), dtype=np.float64)
    for j in range(200):
        rows = rng.choice(500, size=(j % 25) + 1, replace=False)
        counts[rows, j] = rng.integers(5, 50, size=rows.size)
    counts[:, 0] = rng.integers(50, 200, size=500)  # one well-detected gene, so depths are nonzero
    totals = counts.sum(axis=1, keepdims=True)
    logged = np.log1p(counts / totals * 1e4)
    scaled = (logged - logged.mean(axis=0)) / logged.std(axis=0)
    return np.clip(scaled, -10.0, 10.0).astype(np.float32)


def test_scanpy_style_clipping_warns_and_names_clipping_rather_than_failing(open_adata):
    """**Regression, found by review (guess G4, confirmed after all).**

    `sc.pp.scale(adata, max_value=10)` is scanpy's own documented recipe, and on real
    log-normalised data it has plenty to clip: a review measured 23 of 200 features over z = 10
    and 12 left at a standard deviation as low as 0.449. The first version of this check called
    that `fail`, with no innocent cause named. Under-dispersion now warns and names clipping;
    over-dispersion, which dividing by a standard deviation cannot produce, still fails.
    """
    values = clipped_scaled_values()
    assert (values.std(axis=0) < 0.8).any(), "this fixture must have something clipped, or it proves nothing"
    result = representation.check_scaled(open_adata(values), contract_for(X="scaled"))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["n_under_dispersed"] > 0 and detail["n_over_dispersed"] == 0
    assert detail["reason"] == "under_dispersed"
    assert "max_value=10" in result.message


def test_over_dispersion_is_still_a_hard_fail(open_adata, source_kind):
    """The other side of the split: no scaling leaves a feature wider than unit variance."""
    values = centred()
    values[:, 5] *= 1.5
    result = representation.check_scaled(open_adata(values, source_kind), contract_for(X="scaled"))
    assert result.status is Status.FAIL
    detail = only(result)
    assert detail["n_over_dispersed"] == 1 and detail["n_under_dispersed"] == 0
    assert "gene_5" in result.message and "wider than unit variance" in result.message


def test_subsetting_cells_after_scaling_is_not_a_hard_failure(open_adata):
    """**Regression, found by review.** The mean bound is per-feature and applied 2000 times.

    `sigmas / sqrt(n_cells)` is the right bound for *one* feature, so across 2000 of them about
    `2000 * erfc(3 / sqrt 2)` = 5.4 exceed it by luck alone -- on any train/test split, QC pass
    or per-celltype export of correctly scaled data. The first version failed on the first such
    feature: a review measured `fail, n_off_centre=1` at 1000 cells and `n_off_centre=4` at 500.
    A displacement is now judged in two tiers, and this subset must not be a hard failure.
    """
    whole = centred(n_obs=4000, n_vars=2000)
    assert representation.check_scaled(open_adata(whole), contract_for(X="scaled")).status is Status.PASS
    result = representation.check_scaled(open_adata(whole[:400].copy()), contract_for(X="scaled"))
    assert result.status is not Status.FAIL, only(result)
    detail = only(result)
    assert detail["n_off_centre_gross"] == 0
    assert detail["n_off_centre"] <= detail["off_centre_tolerated"]


def test_a_gross_displacement_fails_however_many_features_there_are(open_adata):
    """The other tier: half a standard deviation is not a sampling fluctuation at any n."""
    values = centred(n_obs=4000, n_vars=2000)
    values[:, 7] += 0.6
    result = representation.check_scaled(open_adata(values), contract_for(X="scaled"))
    assert result.status is Status.FAIL
    detail = only(result)
    assert detail["n_off_centre_gross"] == 1
    assert "gene_7" in result.message and "half a standard deviation" in result.message


@pytest.mark.parametrize(
    "check",
    [representation.check_raw_counts, representation.check_log_normalized, representation.check_scaled],
)
@pytest.mark.parametrize("shape", [(5, 0), (0, 5)])
def test_a_matrix_with_no_cells_or_no_genes_is_not_a_pass(open_adata, check, shape):
    """**Regression, found by review.** `raw_counts` answered
    `pass "0 entries are whole and non-negative"` on a matrix with no genes, and `scaled`
    `pass "there are no features to judge"`. Emptiness is `integrity.shape_nonempty`'s verdict
    to give; a check that examined nothing must not read as green.
    """
    kind = {representation.check_raw_counts: "raw_counts", representation.check_scaled: "scaled"}.get(
        check, "log_normalized"
    )
    result = check(open_adata(np.zeros(shape, dtype=np.float32)), contract_for(X=kind))
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "nothing_examined"
    assert "integrity.shape_nonempty" in result.message


def test_a_kind_whose_only_target_is_a_missing_layer_examines_nothing_for_log_normalized(open_adata):
    """The missing-layer path, for `log_normalized` as well as `raw_counts`."""
    result = representation.check_log_normalized(
        open_adata(log_normalized(raw_counts())),
        contract_for(layers={"normalised": "log_normalized"}),
    )
    assert result.status is Status.WARN
    assert result.details["reason"] == "nothing_examined"
    assert result.details["matrices"] == []
    assert "normalised" in result.message


def test_max_zero_fraction_is_inclusive_at_its_boundary(open_adata):
    """One dead feature in 20 is exactly 0.05; `0.05` passes and `0.049` warns."""
    values = centred()
    values[:, 5] = 0.0
    at_the_limit = representation.check_scaled(
        open_adata(values), contract_for(X="scaled", scaled={"max_zero_fraction": 0.05})
    )
    assert at_the_limit.status is Status.PASS
    assert only(at_the_limit)["zero_fraction"] == pytest.approx(0.05)
    just_under = representation.check_scaled(
        open_adata(values), contract_for(X="scaled", scaled={"max_zero_fraction": 0.049})
    )
    assert just_under.status is Status.WARN
    assert only(just_under)["reason"] == "zero_features"


# --------------------------------------------------------------------------------------
# 18. F1 -- a negative value is not something a log scale can hold
# --------------------------------------------------------------------------------------


def log_with_pseudocount(counts: np.ndarray, pc: float) -> np.ndarray:
    """`log(CP10K + pc)`: a real scheme that legitimately produces negative values."""
    totals = counts.sum(axis=1, keepdims=True, dtype=np.float64)
    return np.log(counts / totals * 1e4 + pc).astype(np.float32)


def test_stray_negative_values_are_never_a_pass(open_adata, source_kind):
    """**Regression, found by the planner's probe (case 8).**

    Correct `log1p(CP10K)` with five entries set to -0.5. Five impossible values in a million do
    not move a row-sum CV, so the only thing the check measured came back clean (CV 0.003403)
    and it answered `pass` -- confident about a matrix holding values a log scale cannot hold.
    `raw_counts` already judged the same matrix correctly; the mechanism existed and was simply
    not applied here.

    A `warn`, not a `fail`, and deliberately so: five stray values in a clean log matrix give a
    concentration of 1.000, and so do the six honest negatives of a legitimate `log(x + pc)` over
    dense counts. They are the same measurement, so neither gets a confident verdict. Under-calling
    this is the price of never hard-failing the real file -- see `test_dense_counts_...` below.
    """
    values = log_normalized(raw_counts())
    values.reshape(-1)[[3, 1000, 50_000, 123_456, 999_999]] = -0.5
    result = representation.check_log_normalized(
        open_adata(values, source_kind), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "negatives_too_few"
    assert detail["min"] == pytest.approx(-0.5)
    assert detail["n_negative"] == 5
    assert detail["n_at_floor"] == 5
    assert "too few to tell which cause" in result.message
    # Both live readings are named, neither asserted.
    assert "pseudocount" in result.message and "sc.pp.scale" in result.message
    # The CV it would otherwise have judged on is still reported, so the record is never a
    # verdict with no measurement behind it.
    assert detail["row_sum_cv"] is not None


def test_z_scored_data_declared_log_normalized_fails_and_names_the_right_cause(open_adata, source_kind):
    """**Regression, found by the planner's probe (case 9)** -- the real pipeline mix-up.

    Scaled data declared `log_normalized` used to come back `warn` blaming "gene subsetting
    (HVG selection)": the wrong cause, named confidently. Its minimum is attained once, so there
    is no floor under it and it is a fail naming centred or scaled data.
    """
    values = centred(n_obs=200, n_vars=500)
    result = representation.check_log_normalized(
        open_adata(values, source_kind), contract_for(X="log_normalized")
    )
    assert result.status is Status.FAIL
    detail = only(result)
    assert detail["reason"] == "negatives_spread"
    assert detail["n_negative"] >= detail["negatives_to_judge"]
    assert detail["floor_concentration"] <= detail["spread_concentration_max"]
    assert "sc.pp.scale" in result.message
    assert "HVG" not in result.message and "gene subsetting" not in result.message


@pytest.mark.parametrize("pc", [0.5, 0.01, 1e-6])
def test_a_pseudocount_floor_is_not_called_centred_data(open_adata, pc):
    """The other side of F1: `log(x + pc)` must keep today's verdict, whatever `pc` is.

    Every structural zero maps to exactly `log(pc)`, so 60.6% of this fixture's entries sit on
    its minimum at every pseudocount -- the pseudocount moves the floor's value, never its mass.
    Hard-coding `pc = 1` by calling all negatives impossible is the assumed-convention error this
    package exists to refuse.
    """
    values = log_with_pseudocount(raw_counts(), pc)
    assert values.min() < 0, "this fixture must have negatives, or it proves nothing"
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    assert result.status is not Status.FAIL
    detail = only(result)
    assert detail["floor_share"] == pytest.approx(0.6063, abs=5e-4)
    # Every negative on one value: that is what makes it a coherent log scale.
    assert detail["floor_concentration"] == pytest.approx(1.0)
    assert detail.get("reason") not in {"negatives_spread", "negatives_ambiguous"}


def test_a_pseudocount_over_a_whole_gene_axis_still_only_warns(open_adata):
    """The planner's case 5a: `log(CP10K + 0.01)` over 20 000 genes. Floor, so not a fail."""
    counts = np.random.default_rng(0).poisson(0.5, size=(60, 20000)).astype(np.float32)
    result = representation.check_log_normalized(
        open_adata(log_with_pseudocount(counts, 0.01)), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "negative_depth"
    assert detail["floor_concentration"] > detail["floor_concentration_min"]


def test_a_pseudocount_matrix_that_breaches_the_cv_blames_the_floor_not_hvg(open_adata):
    """Bookkeeping, per the planner: the HVG sentence belongs only to a non-negative matrix."""
    # Subset *after* normalising, or the subset is renormalised and the row sums come back
    # constant -- which is the whole mechanism the CV detects.
    values = top_variance_genes(log_with_pseudocount(raw_counts(), 0.5), keep=200)
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    assert result.status is Status.WARN
    assert only(result)["reason"] == "row_sum_cv_exceeded"
    assert "pseudocount floor" in result.message
    assert "HVG" not in result.message


def test_the_plans_fixture_counts_declared_log_normalized_still_only_warn(open_adata, source_kind):
    """The planner's case 1b: the plan's 7.00-max fixture stays a `warn`, as requirement 6 says.

    F1 must not turn the genuinely ambiguous case into a failure: raw counts are non-negative, so
    the floor test never fires on them, and the verdict is still the row-sum CV.
    """
    result = representation.check_log_normalized(
        open_adata(raw_counts(), source_kind), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "row_sum_cv_exceeded"
    assert detail["min"] == 0.0 and "floor_concentration" not in detail
    assert "gene subsetting" in result.message


def test_realistic_counts_declared_log_normalized_fail_on_the_maximum(open_adata):
    """The planner's case 3, the amended requirement 6: a real counts max is over `value_max`."""
    counts = raw_counts()
    counts[0, 0] = 82.0
    result = representation.check_log_normalized(open_adata(counts), contract_for(X="log_normalized"))
    assert result.status is Status.FAIL
    assert only(result)["reason"] == "value_max_exceeded"
    assert "the largest value is 82" in result.message and "row-sum CV" in result.message


# --------------------------------------------------------------------------------------
# 19. F1, second round -- concentration, not floor mass
# --------------------------------------------------------------------------------------


def log_pc_poisson(lam: float, pc: float = 0.01, shape: tuple[int, int] = (300, 2000)) -> np.ndarray:
    """`log(CP10K + pc)` over Poisson(`lam`) counts: legitimate data at a chosen density."""
    counts = np.random.default_rng(0).poisson(lam, size=shape).astype(np.float32)
    return log_with_pseudocount(counts, pc)


@pytest.mark.parametrize(
    ("lam", "concentration"),
    [(0.4, 1.0), (2.0, 1.0), (5.0, 0.5768)],
)
def test_legitimate_log_with_pseudocount_is_never_failed(open_adata, lam, concentration):
    """**Regression, found by the planner measuring against legitimate data.**

    `log(CP10K + 0.01)` over Poisson counts is a real scheme at every density, and the first
    version of this clause hard-failed it from Poisson(5) upward: its floor carries only the
    structural zeros, so as the counts get denser the floor's share of the matrix collapses while
    the matrix stays a perfectly coherent log scale. Concentration does not collapse -- every
    negative still sits on `log(pc)`.
    """
    result = representation.check_log_normalized(
        open_adata(log_pc_poisson(lam)), contract_for(X="log_normalized")
    )
    assert result.status is Status.PASS
    detail = only(result)
    assert detail["floor_concentration"] == pytest.approx(concentration, abs=5e-4)
    assert detail["n_negative"] >= detail["negatives_to_judge"]


def test_dense_counts_with_too_few_negatives_warn_rather_than_fail(open_adata):
    """The case that killed floor mass: legitimate `log(x + pc)` over Poisson(20).

    Almost no counts are zero, so the matrix barely reaches `log(pc)` at all -- 3 negatives here.
    Its floor share and a z-scored matrix's are *equal* to six decimal places (0.000002), which is
    why no floor-mass threshold could separate them. Three negatives is also too few to trust a
    concentration ratio, so this warns. The requirement is only that it is not a `fail`.
    """
    result = representation.check_log_normalized(
        open_adata(log_pc_poisson(20.0)), contract_for(X="log_normalized")
    )
    assert result.status is Status.WARN
    detail = only(result)
    assert detail["reason"] == "negatives_too_few"
    assert 0 < detail["n_negative"] < detail["negatives_to_judge"]


def test_very_dense_counts_never_reach_the_clause(open_adata):
    """Poisson(50): every CP10K value clears 1.0, so nothing is negative and nothing is judged."""
    values = log_pc_poisson(50.0)
    assert values.min() >= 0
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    assert result.status is Status.PASS
    assert "n_negative" not in only(result)


def test_centred_without_scaling_is_also_a_fail(open_adata, source_kind):
    """The planner's case 9b: gene means removed, variances left alone.

    Its negatives are as many as a pseudocount matrix's (both 0.606287 of the matrix here), so
    counting negatives proves nothing; only their spread does. This is the closest legitimate-
    looking case to the cut, at a measured 0.000435, and the reason `_SPREAD_CONCENTRATION_MAX`
    sits at 1e-3 rather than lower.
    """
    logged = log_normalized(raw_counts())
    values = (logged - logged.mean(axis=0)).astype(np.float32)
    result = representation.check_log_normalized(
        open_adata(values, source_kind), contract_for(X="log_normalized")
    )
    assert result.status is Status.FAIL
    detail = only(result)
    assert detail["reason"] == "negatives_spread"
    assert detail["floor_concentration"] == pytest.approx(0.000435, abs=2e-5)
    assert "spread, not piled on one value" in result.message
    assert "sc.pp.scale" in result.message


def test_the_ambiguous_band_warns_and_names_both_readings(open_adata):
    """Between the cut points the check has two live readings and asserts neither.

    Built to land there on purpose, since no natural fixture does: a log matrix whose negatives
    are 0.4% concentrated. The band exists so that a matrix near the boundary is reported as
    uncertain rather than tipped to whichever side the constant happens to fall on.
    """
    rng = np.random.default_rng(1)
    values = log_normalized(raw_counts())
    flat = values.reshape(-1)
    spread = rng.choice(flat.size, size=50_000, replace=False)
    flat[spread] = -rng.uniform(0.1, 0.9, size=spread.size).astype(np.float32)
    flat[rng.choice(flat.size, size=200, replace=False)] = -1.0
    result = representation.check_log_normalized(open_adata(values), contract_for(X="log_normalized"))
    detail = only(result)
    assert detail["spread_concentration_max"] < detail["floor_concentration"]
    assert detail["floor_concentration"] < detail["floor_concentration_min"]
    assert result.status is Status.WARN
    assert detail["reason"] == "negatives_ambiguous"
    assert "too concentrated" in result.message and "too spread" in result.message


def test_the_cut_points_sit_clear_of_every_measured_case():
    """The thresholds are a measurement, not a preference; this pins the margins.

    Worst legitimate case above the count guard: Poisson(5) at 0.5768. Worst centred case:
    9b at 0.000435. If a future change narrows either margin, this fails and says so.
    """
    worst_legitimate = 0.5768  # `log(CP10K + 0.01)` over Poisson(5), measured
    worst_centred = 0.000435  # case 9b, gene means removed, measured
    spread_max = representation._SPREAD_CONCENTRATION_MAX
    floor_min = representation._FLOOR_CONCENTRATION_MIN
    assert worst_centred < spread_max < floor_min < worst_legitimate
    assert spread_max / worst_centred > 2.0
    assert worst_legitimate / floor_min > 50.0
