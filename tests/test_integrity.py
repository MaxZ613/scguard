"""The integrity checks: shape, non-finite values and the declared obs/var columns.

Two things this suite exists to hold honest, beyond "the check works":

* **A verdict never depends on a stored dtype.** The same values are judged as a plain list of
  strings, as a pandas `Categorical`, and after an `.h5ad` round trip (which turns an `obs`
  string column into a `category`), and all three must agree. CI runs pandas 2.3.3 on the 3.11
  leg and pandas 3.1.2 on the other two, and those two majors do not spell a pre-write string
  column the same way, so a check that read a dtype name would differ between legs.
* **A matrix verdict is the same in memory and backed.** A backed matrix has almost none of the
  in-memory API, so every non-finite case is run over a real file in both modes, sparse and
  dense.

Everything here is synthetic (`cell_0`, `gene_0`, `donor_A`) and built in `tmp_path`.
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sparse

from scguard.checks import CHECK_COMMAND_IDS, CHECK_IDS, integrity, run_checks
from scguard.contract import parse_contract
from scguard.results import Status

SHAPE = "integrity.shape_nonempty"
NONFINITE = "integrity.no_nonfinite"
OBS_COLUMNS = "integrity.obs_columns_declared"
VAR_COLUMNS = "integrity.var_columns_declared"

#: The four checks this step adds, with the contract key each one skips on when it is absent.
NEW_CHECKS = {
    SHAPE: (integrity.check_shape_nonempty, None),
    NONFINITE: (integrity.check_no_nonfinite, "allow_nan"),
    OBS_COLUMNS: (integrity.check_obs_columns_declared, "obs_columns"),
    VAR_COLUMNS: (integrity.check_var_columns_declared, "var_columns"),
}

COLUMN_CHECKS = {"obs": integrity.check_obs_columns_declared, "var": integrity.check_var_columns_declared}


# --------------------------------------------------------------------------- fixtures, local


def _as_series(values: Any, index: pd.Index) -> pd.Series:
    """Build a column with an explicit `index=`.

    An index-less `pd.Series` dropped into a frame with string row labels aligns against its own
    `RangeIndex` and fills the column with `NaN` (CLAUDE.md, fixture hazard).
    """
    if isinstance(values, pd.Series):
        return values.set_axis(index)
    return pd.Series(values, index=index)


def make(
    *,
    n_obs: int = 4,
    n_vars: int = 3,
    obs: Mapping[str, Any] | None = None,
    var: Mapping[str, Any] | None = None,
    x: Any = None,
    layers: Mapping[str, Any] | None = None,
) -> anndata.AnnData:
    """A small, fully deterministic in-memory AnnData."""
    rows = pd.Index([f"cell_{i}" for i in range(n_obs)], dtype=str)
    cols = pd.Index([f"gene_{j}" for j in range(n_vars)], dtype=str)
    obs_df = pd.DataFrame(index=rows)
    for name, column in (obs or {}).items():
        obs_df[name] = _as_series(column, rows)
    var_df = pd.DataFrame(index=cols)
    for name, column in (var or {}).items():
        var_df[name] = _as_series(column, cols)
    if x is None:
        x = np.arange(n_obs * n_vars, dtype=np.float32).reshape(n_obs, n_vars) + 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        adata = anndata.AnnData(X=x, obs=obs_df, var=var_df)
        for name, layer in (layers or {}).items():
            adata.layers[name] = layer
    return adata


def write(adata: anndata.AnnData, path: Path) -> Path:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        adata.write_h5ad(path)
    return path


def contract_of(integrity_section: Any = None, representation: Any = None) -> Any:
    body: dict[str, Any] = {"version": 1}
    if integrity_section is not None:
        body["integrity"] = integrity_section
    if representation is not None:
        body["representation"] = representation
    return parse_contract(body)


def column_result(
    axis: str,
    values: Any,
    spec: Any,
    *,
    name: str = "col",
    extra: Mapping[str, Any] | None = None,
) -> Any:
    """Judge one column of `values` on `axis` against `spec`."""
    size = len(values)
    annotations = {name: values, **dict(extra or {})}
    if axis == "obs":
        adata = make(n_obs=size, n_vars=3, obs=annotations)
    else:
        adata = make(n_obs=4, n_vars=size, var=annotations)
    specs = {name: spec, **{other: {} for other in (extra or {})}}
    return COLUMN_CHECKS[axis](adata, contract_of({f"{axis}_columns": specs}))


def entry_for(result: Any, name: str = "col") -> dict[str, Any]:
    """One column's detail entry."""
    return next(item for item in result.details["columns"] if item["column"] == name)


def issues(result: Any, name: str = "col") -> list[str]:
    return [problem["issue"] for problem in entry_for(result, name)["problems"]]


# ------------------------------------------------------------------------------- 1. skipping


@pytest.mark.parametrize("check_id", sorted(NEW_CHECKS))
def test_section_absent_is_skipped_not_passed(check_id: str) -> None:
    check, _key = NEW_CHECKS[check_id]
    result = check(make(), contract_of())
    assert result.id == check_id
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "section_absent"


@pytest.mark.parametrize("check_id", sorted(key for key in NEW_CHECKS if NEW_CHECKS[key][1]))
def test_own_key_absent_is_skipped(check_id: str) -> None:
    check, _key = NEW_CHECKS[check_id]
    # A sibling key is present, so the section exists and only this check's key is missing.
    result = check(make(), contract_of({"require_unique_obs_index": True}))
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "key_absent"


def test_shape_runs_on_an_empty_integrity_section() -> None:
    """`integrity: {}` runs `shape_nonempty`; it is the one check with no key of its own."""
    result = integrity.check_shape_nonempty(make(), contract_of({}))
    assert result.status is Status.PASS


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_declared_nothing_is_skipped(axis: str) -> None:
    result = COLUMN_CHECKS[axis](make(), contract_of({f"{axis}_columns": {}}))
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "nothing_declared"


# --------------------------------------------------------------------------------- 2. shape


def test_shape_passes_on_a_normal_file() -> None:
    result = integrity.check_shape_nonempty(make(), contract_of({}))
    assert result.status is Status.PASS
    assert result.details == {"n_obs": 4, "n_vars": 3, "empty_axes": []}


@pytest.mark.parametrize(
    ("n_obs", "n_vars", "axis"),
    [(0, 3, "obs"), (4, 0, "var")],
)
def test_shape_fails_on_an_empty_axis(n_obs: int, n_vars: int, axis: str) -> None:
    result = integrity.check_shape_nonempty(make(n_obs=n_obs, n_vars=n_vars), contract_of({}))
    assert result.status is Status.FAIL
    assert result.details["empty_axes"] == [axis]
    assert axis in result.message


def test_shape_survives_a_round_trip_of_an_empty_axis(tmp_path: Path) -> None:
    path = write(make(n_obs=0, n_vars=3), tmp_path / "empty.h5ad")
    adata = anndata.read_h5ad(path)
    assert integrity.check_shape_nonempty(adata, contract_of({})).status is Status.FAIL


# ---------------------------------------------------------------------------- 3. no_nonfinite

CLEAN_X = np.arange(12, dtype=np.float32).reshape(4, 3) + 1.0


def nonfinite_contract(**overrides: Any) -> Any:
    section = {"allow_nan": False, "allow_inf": False}
    section.update(overrides)
    return contract_of(section, representation={"layers": {"counts": "raw_counts"}})


def test_nonfinite_passes_on_a_clean_matrix() -> None:
    adata = make(x=CLEAN_X.copy(), layers={"counts": CLEAN_X.copy()})
    result = integrity.check_no_nonfinite(adata, nonfinite_contract())
    assert result.status is Status.PASS
    assert result.details["matrices_examined"] == ["X", "layers['counts']"]
    assert result.details["n_nan"] == 0


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_nonfinite_fails_on_a_bad_value_in_x(bad: float) -> None:
    x = CLEAN_X.copy()
    x[1, 1] = bad
    result = integrity.check_no_nonfinite(make(x=x), contract_of({"allow_nan": False, "allow_inf": False}))
    assert result.status is Status.FAIL
    assert result.details["matrices_examined"] == ["X"]
    assert result.details["n_nan"] + result.details["n_posinf"] + result.details["n_neginf"] == 1


def test_nonfinite_fails_on_a_nan_in_a_declared_layer_while_x_is_clean() -> None:
    layer = CLEAN_X.copy()
    layer[2, 2] = np.nan
    adata = make(x=CLEAN_X.copy(), layers={"counts": layer})
    result = integrity.check_no_nonfinite(adata, nonfinite_contract())
    assert result.status is Status.FAIL
    assert "layers['counts']" in result.message
    assert [entry["n_nan"] for entry in result.details["matrices"]] == [0, 1]


def test_nonfinite_examines_only_declared_layers_and_says_so() -> None:
    """Rule 1: the detail names the set that was looked at, so a `pass` is never about 'the file'."""
    layer = CLEAN_X.copy()
    layer[0, 0] = np.nan
    adata = make(x=CLEAN_X.copy(), layers={"undeclared": layer})
    result = integrity.check_no_nonfinite(adata, contract_of({"allow_nan": False}))
    assert result.status is Status.PASS
    assert result.details["matrices_examined"] == ["X"]
    assert result.details["layers_present"] == ["undeclared"]
    assert result.details["layers_unexamined"] == ["undeclared"]
    assert "examined X" in result.message
    assert "not examined (undeclared): layers['undeclared']" in result.message


def test_nonfinite_passes_when_nan_is_allowed() -> None:
    x = CLEAN_X.copy()
    x[0, 0] = np.nan
    result = integrity.check_no_nonfinite(make(x=x), contract_of({"allow_nan": True}))
    assert result.status is Status.PASS
    assert result.details["n_nan"] == 1
    assert result.details["judged"] == []


def test_nonfinite_warns_on_a_class_the_contract_says_nothing_about() -> None:
    """An Inf with no `allow_inf` cannot fail -- and must not read as green either."""
    x = CLEAN_X.copy()
    x[0, 0] = np.inf
    result = integrity.check_no_nonfinite(make(x=x), contract_of({"allow_nan": False}))
    assert result.status is Status.WARN
    assert result.details["n_posinf"] == 1
    assert result.details["judged"] == ["nan"]
    assert result.details["unjudged"] == [
        {"class": "Inf", "count": 1, "undeclared_key": "integrity.allow_inf"}
    ]
    assert "`integrity.allow_inf` is not declared" in result.message


def test_nonfinite_never_calls_an_undeclared_class_allowed() -> None:
    """The message may only say "allowed by" about a key that is really there and really true."""
    x = CLEAN_X.copy()
    x[0, 0] = np.nan
    x[1, 1] = np.inf
    result = integrity.check_no_nonfinite(make(x=x), contract_of({"allow_nan": True}))
    assert result.status is Status.WARN
    assert "allowed by" not in result.message


def test_nonfinite_reports_a_declared_layer_that_does_not_exist() -> None:
    adata = make(x=CLEAN_X.copy())
    result = integrity.check_no_nonfinite(adata, nonfinite_contract())
    assert result.status is Status.WARN
    assert result.details["layers_missing"] == ["counts"]
    assert "counts" in result.message


def test_nonfinite_warns_when_a_matrix_in_scope_could_not_be_read() -> None:
    """`X` absent and a clean declared layer: two matrices in scope, one judged. Not a pass."""
    adata = anndata.AnnData(
        obs=pd.DataFrame(index=pd.Index(["cell_0", "cell_1"], dtype=str)),
        var=pd.DataFrame(index=pd.Index(["gene_0"], dtype=str)),
    )
    adata.layers["counts"] = np.zeros((2, 1), dtype=np.float32)
    result = integrity.check_no_nonfinite(adata, nonfinite_contract())
    assert result.status is Status.WARN
    assert result.details["matrices_examined"] == ["layers['counts']"]
    assert result.details["matrices_unreadable"] == [{"matrix": "X", "reason": "X is absent"}]
    assert "unreadable: X" in result.message


class _UnreadableMatrix:
    """Passes `matrix.view` (shape, dtype, `__getitem__`, a sparse `format`) and fails to read.

    The shape of the anndata/scipy pairs whose backed sparse slice raises, and of a truncated
    file: the failure lands on the read, not on the wrap.
    """

    shape = (4, 3)
    dtype = np.dtype("float32")
    format = "csr"

    def __getitem__(self, item: Any) -> Any:
        raise OSError("Can't read data (file read failed)")


class _StandInAdata:
    """Just the two attributes `check_no_nonfinite` reads.

    anndata refuses to store `_UnreadableMatrix` as a layer at all, so a real AnnData cannot
    carry one; what is under test is the check's reaction to a read that fails, which needs
    nothing else from the object.
    """

    def __init__(self, x: Any, layers: Mapping[str, Any]) -> None:
        self.X = x
        self.layers = dict(layers)


def test_nonfinite_returns_a_record_when_a_read_fails_mid_walk() -> None:
    """Rule 9: one record per check id, always -- a failed read is reported, never raised."""
    adata = _StandInAdata(CLEAN_X.copy(), {"counts": _UnreadableMatrix()})
    result = integrity.check_no_nonfinite(adata, nonfinite_contract())
    assert result.id == NONFINITE
    assert result.status is Status.WARN
    assert result.details["matrices_examined"] == ["X"]
    assert result.details["matrices_unreadable"][0]["matrix"] == "layers['counts']"
    assert "OSError" in result.details["matrices_unreadable"][0]["reason"]


def test_nonfinite_warns_rather_than_passes_when_nothing_could_be_read(tmp_path: Path) -> None:
    """A file with `X=None` and no declared layer leaves nothing to judge; that is not a pass."""
    adata = anndata.AnnData(
        obs=pd.DataFrame(index=pd.Index(["cell_0", "cell_1"], dtype=str)),
        var=pd.DataFrame(index=pd.Index(["gene_0"], dtype=str)),
    )
    adata.layers["counts"] = np.zeros((2, 1), dtype=np.float32)
    result = integrity.check_no_nonfinite(adata, contract_of({"allow_nan": False}))
    assert result.status is Status.WARN
    assert result.details["reason"] == "nothing_examined"
    assert result.details["matrices_unreadable"][0]["matrix"] == "X"


# -------------------------------------------------- 4. the same verdict in memory and backed


def _nonfinite_file(tmp_path: Path, *, as_sparse: bool, where: str) -> Path:
    x = CLEAN_X.copy()
    layer = CLEAN_X.copy()
    if where == "X":
        x[1, 1] = np.nan
    elif where == "layer":
        layer[2, 2] = np.nan
    if as_sparse:
        x, layer = sparse.csr_matrix(x), sparse.csr_matrix(layer)
    name = f"{'sparse' if as_sparse else 'dense'}-{where}.h5ad"
    return write(make(x=x, layers={"counts": layer}), tmp_path / name)


@pytest.mark.parametrize("as_sparse", [False, True], ids=["dense", "sparse"])
@pytest.mark.parametrize("where", ["none", "X", "layer"])
def test_nonfinite_agrees_in_memory_and_backed(tmp_path: Path, as_sparse: bool, where: str) -> None:
    path = _nonfinite_file(tmp_path, as_sparse=as_sparse, where=where)
    contract = nonfinite_contract()

    in_memory = integrity.check_no_nonfinite(anndata.read_h5ad(path), contract)
    backed_adata = anndata.read_h5ad(path, backed="r")
    try:
        backed = integrity.check_no_nonfinite(backed_adata, contract)
    finally:
        backed_adata.file.close()

    assert in_memory.status is backed.status
    assert (in_memory.status is Status.FAIL) == (where != "none")
    for key in (
        "matrices_examined",
        "n_nan",
        "n_posinf",
        "n_neginf",
        "layers_missing",
        "layers_present",
        "layers_unexamined",
        "unjudged",
    ):
        assert in_memory.details[key] == backed.details[key], key
    assert [entry["n_nan"] for entry in in_memory.details["matrices"]] == [
        entry["n_nan"] for entry in backed.details["matrices"]
    ]
    assert any(entry["is_backed"] for entry in backed.details["matrices"])


# ------------------------------------------------------------------------ 5-7. `kind` by value


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize(
    ("values", "expected"),
    [
        ([1, 2, 3], Status.PASS),
        ([1.0, 2.0, 3.0], Status.PASS),
        (np.array([1, 2, 3], dtype=np.int64), Status.PASS),
        ([1.0, 1.5, 3.0], Status.FAIL),
    ],
    ids=["int64", "float-integral", "numpy-int", "fractional"],
)
def test_kind_integer_judges_values_not_dtype(axis: str, values: Any, expected: Status) -> None:
    result = column_result(axis, values, {"kind": "integer"})
    assert result.status is expected
    if expected is Status.FAIL:
        assert issues(result) == ["kind"]
        assert 1.5 in entry_for(result)["problems"][0]["offending_values"]


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_kind_categorical_agrees_across_storage_forms(axis: str) -> None:
    """Rule 2: object-of-strings and a Categorical of the same labels are one verdict."""
    labels = ["donor_A", "donor_B", "donor_A"]
    as_strings = column_result(axis, labels, {"kind": "categorical", "min_levels": 2})
    as_categorical = column_result(axis, pd.Categorical(labels), {"kind": "categorical", "min_levels": 2})

    assert as_strings.status is Status.PASS
    assert as_strings.status is as_categorical.status
    assert entry_for(as_strings)["problems"] == entry_for(as_categorical)["problems"]
    assert entry_for(as_strings)["n_levels"] == entry_for(as_categorical)["n_levels"] == 2
    # The stored dtype differs, is reported, and changed nothing.
    assert entry_for(as_strings)["stored_dtype"] != entry_for(as_categorical)["stored_dtype"]


def test_kind_verdicts_survive_an_h5ad_round_trip(tmp_path: Path) -> None:
    """The round trip coerces an `obs` string column to `category`; no verdict may move."""
    specs = {
        "donor_id": {"kind": "categorical", "min_levels": 2},
        "label": {"kind": "text"},
        "n_genes": {"kind": "integer", "min": 0},
        "score": {"kind": "float"},
        "is_train": {"kind": "boolean"},
    }
    columns = {
        "donor_id": ["donor_A", "donor_B", "donor_A", "donor_B"],
        "label": ["a", "b", "c", "d"],
        "n_genes": [1.0, 2.0, 3.0, 4.0],
        "score": [0.5, 1.5, 2.5, 3.5],
        "is_train": [True, False, True, False],
    }
    adata = make(obs=columns, var={"gene_symbol": ["A", "B", "C"]})
    contract = contract_of({"obs_columns": specs, "var_columns": {"gene_symbol": {"kind": "text"}}})

    before = integrity.check_obs_columns_declared(adata, contract)
    path = write(adata, tmp_path / "round-trip.h5ad")
    after = integrity.check_obs_columns_declared(anndata.read_h5ad(path), contract)

    assert before.status is Status.PASS
    assert after.status is Status.PASS
    assert [entry["status"] for entry in before.details["columns"]] == [
        entry["status"] for entry in after.details["columns"]
    ]
    stored_before = [entry["stored_dtype"] for entry in before.details["columns"]]
    stored_after = [entry["stored_dtype"] for entry in after.details["columns"]]
    # The point of the test: at least one dtype moved and not one verdict did.
    assert stored_before != stored_after


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize(
    ("kind", "good", "bad"),
    [
        ("float", [0.5, 1.5, 2.5], ["0.5", "1.5", "2.5"]),
        ("numeric", [0.5, 1.5, 2.5], ["a", "b", "c"]),
        ("text", ["a", "b", "c"], [1, 2, 3]),
        ("boolean", [True, False, True], ["True", "False", "True"]),
        ("categorical", ["a", "b", "c"], [0.5, 1.5, 2.5]),
    ],
)
def test_kind_passes_and_fails_by_value(axis: str, kind: str, good: Any, bad: Any) -> None:
    assert column_result(axis, good, {"kind": kind}).status is Status.PASS
    failed = column_result(axis, bad, {"kind": kind})
    assert failed.status is Status.FAIL
    assert issues(failed) == ["kind"]


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_kind_boolean_accepts_zero_and_one_but_not_their_text(axis: str) -> None:
    """Measured: `1.0`/`0.0` coerce to a boolean correctly, `"False"` coerces to True."""
    assert column_result(axis, [1.0, 0.0, 1.0], {"kind": "boolean"}).status is Status.PASS
    assert column_result(axis, [2.0, 0.0, 1.0], {"kind": "boolean"}).status is Status.FAIL


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_nullable_boolean_column_behaves_like_a_numpy_one(axis: str) -> None:
    plain = column_result(axis, [True, False, True], {"kind": "boolean"})
    nullable = column_result(axis, pd.array([True, False, True], dtype="boolean"), {"kind": "boolean"})
    assert plain.status is nullable.status is Status.PASS
    assert entry_for(plain)["n_levels"] == entry_for(nullable)["n_levels"] == 2


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_nullable_integer_column_is_judged_on_its_values(axis: str) -> None:
    nullable = column_result(axis, pd.array([1, 2, 3], dtype="Int64"), {"kind": "integer"})
    assert nullable.status is Status.PASS
    with_null = column_result(axis, pd.array([1, None, 3], dtype="Int64"), {"kind": "integer"})
    assert with_null.status is Status.FAIL
    assert issues(with_null) == ["nulls"]


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_an_unknown_kind_fails_rather_than_silently_passing(axis: str) -> None:
    result = column_result(axis, [1, 2, 3], {"kind": "intiger"})
    assert result.status is Status.FAIL
    assert issues(result) == ["unknown_kind"]
    assert "integer" in result.message


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_an_infinity_in_a_numeric_column_fails(axis: str) -> None:
    result = column_result(axis, [1.0, np.inf, 3.0], {"kind": "float"})
    assert result.status is Status.FAIL
    assert "non_finite_values" in issues(result)


# ------------------------------------------------------------------------------- 8. levels


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize(
    ("spec", "expected", "issue"),
    [
        ({"min_levels": 3}, Status.PASS, None),
        ({"min_levels": 4}, Status.FAIL, "too_few_levels"),
        ({"min_levels": 2}, Status.PASS, None),
        ({"max_levels": 3}, Status.PASS, None),
        ({"max_levels": 2}, Status.FAIL, "too_many_levels"),
        ({"max_levels": 4}, Status.PASS, None),
    ],
)
def test_levels_are_inclusive_and_count_distinct_values(
    axis: str, spec: Mapping[str, Any], expected: Status, issue: str | None
) -> None:
    result = column_result(axis, ["a", "b", "c"], dict(spec))
    assert result.status is expected
    assert issues(result) == ([issue] if issue else [])
    assert entry_for(result)["n_levels"] == 3


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_levels_count_rows_not_declared_categories(axis: str) -> None:
    """A Categorical keeps a level with no rows; the count must follow the data (convention D)."""
    column = pd.Categorical(["a", "b", "a"], categories=["a", "b", "c"])
    result = column_result(axis, column, {"max_levels": 2})
    assert result.status is Status.PASS
    assert entry_for(result)["n_levels"] == 2


# ------------------------------------------------------------------------------- 9. `values`


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_an_unexpected_label_fails_and_names_it(axis: str) -> None:
    result = column_result(axis, ["train", "val", "holdout"], {"values": ["train", "val", "test"]})
    assert result.status is Status.FAIL
    assert issues(result) == ["unexpected_values", "missing_values"]
    assert "holdout" in result.message


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_declared_label_that_never_appears_warns_and_names_it(axis: str) -> None:
    result = column_result(axis, ["train", "val", "train"], {"values": ["train", "val", "test"]})
    assert result.status is Status.WARN
    assert issues(result) == ["missing_values"]
    assert entry_for(result)["problems"][0]["missing_values"] == ["test"]
    assert "test" in result.message


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_values_are_matched_by_value_across_storage_forms(axis: str) -> None:
    labels = ["train", "val", "train"]
    spec = {"values": ["train", "val"]}
    assert column_result(axis, labels, dict(spec)).status is Status.PASS
    assert column_result(axis, pd.Categorical(labels), dict(spec)).status is Status.PASS


# ------------------------------------------------------------------------------ 10. min / max


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize(
    ("values", "spec", "expected", "issue"),
    [
        ([0.0, 1.0, 2.0], {"min": 0}, Status.PASS, None),
        ([-0.5, 1.0, 2.0], {"min": 0}, Status.FAIL, "below_min"),
        ([0.0, 1.0, 2.0], {"max": 2}, Status.PASS, None),
        ([0.0, 1.0, 2.5], {"max": 2}, Status.FAIL, "above_max"),
        ([0.0, 1.0, 2.0], {"min": 0, "max": 2}, Status.PASS, None),
    ],
)
def test_bounds_are_inclusive(
    axis: str, values: Any, spec: Mapping[str, Any], expected: Status, issue: str | None
) -> None:
    result = column_result(axis, list(values), dict(spec))
    assert result.status is expected
    assert issues(result) == ([issue] if issue else [])


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_bound_on_a_text_column_fails_loudly(axis: str) -> None:
    result = column_result(axis, ["a", "b", "c"], {"min": 0})
    assert result.status is Status.FAIL
    assert issues(result) == ["bounds_need_numeric"]


def test_a_bound_is_compared_without_rounding() -> None:
    """A big int64 would change value on the way through a float; the comparison must not."""
    # Chosen so that rounding hides the breach: `float(big + 3) == float(big + 4)`, so a
    # bound compared in floats would pass this column. Exact comparison fails it.
    big = 2**53
    assert float(big + 3) == float(big + 4)
    result = column_result("obs", [big + 3, big + 5], {"kind": "integer", "min": big + 4})
    assert result.status is Status.FAIL
    assert issues(result) == ["below_min"]
    assert entry_for(result)["problems"][0]["offending_values"] == [big + 3]


# ------------------------------------------------------------------ 11-12. absent and null


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_declared_column_that_is_absent_fails_and_names_it(axis: str) -> None:
    check = COLUMN_CHECKS[axis]
    annotations = {"donor_id": ["donor_A", "donor_B", "donor_A"]}
    adata = make(n_obs=3, n_vars=3, **{axis: annotations})
    result = check(adata, contract_of({f"{axis}_columns": {"batch": {"kind": "categorical"}}}))
    assert result.status is Status.FAIL
    assert issues(result, "batch") == ["absent"]
    assert "batch" in result.message
    assert "donor_id" in result.message  # what the axis does have
    assert result.details["available_columns"] == ["donor_id"]


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_null_in_a_declared_column_fails_with_its_count(axis: str) -> None:
    result = column_result(axis, ["a", None, None], {"kind": "text"})
    assert result.status is Status.FAIL
    assert issues(result) == ["nulls"]
    assert entry_for(result)["n_null"] == 2
    assert entry_for(result)["n_levels"] == 1
    assert "2 null" in result.message


def test_a_null_still_fails_after_a_round_trip(tmp_path: Path) -> None:
    adata = make(n_obs=3, obs={"donor_id": ["donor_A", None, "donor_B"]})
    contract = contract_of({"obs_columns": {"donor_id": {"kind": "categorical"}}})
    assert integrity.check_obs_columns_declared(adata, contract).status is Status.FAIL
    path = write(adata, tmp_path / "null.h5ad")
    reread = integrity.check_obs_columns_declared(anndata.read_h5ad(path), contract)
    assert reread.status is Status.FAIL
    assert issues(reread, "donor_id") == ["nulls"]


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_column_of_unhashable_values_fails_instead_of_raising(axis: str) -> None:
    """Rule 9: lists per row have no level count, and that is a verdict, not a traceback."""
    result = column_result(axis, [[1], [2], [3]], {"kind": "text", "min_levels": 2})
    assert result.status is Status.FAIL
    assert "unhashable_values" in issues(result)
    assert entry_for(result)["n_levels"] is None


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_a_duplicated_column_name_fails_instead_of_raising(axis: str) -> None:
    """Rule 9: AnnData accepts a frame with one name twice; `frame[name]` then is not a column."""
    adata = make(n_obs=3, n_vars=3, **{axis: {"col": ["a", "b", "c"]}})
    frame = adata.obs if axis == "obs" else adata.var
    frame.insert(1, "col", ["x", "y", "z"], allow_duplicates=True)
    result = COLUMN_CHECKS[axis](adata, contract_of({f"{axis}_columns": {"col": {"kind": "text"}}}))
    assert result.status is Status.FAIL
    assert issues(result) == ["duplicated_column"]
    assert "appears 2 times" in result.message


def test_an_absent_column_message_agrees_with_what_it_lists() -> None:
    """A non-string column name must not produce "`0` not in obs; obs has '0'"."""
    adata = make(n_obs=3)
    adata.obs.insert(0, 0, ["a", "b", "c"])
    result = integrity.check_obs_columns_declared(
        adata, contract_of({"obs_columns": {"0": {"kind": "text"}}})
    )
    assert result.status is Status.PASS
    assert entry_for(result, "0")["present"] is True


# ------------------------------------------------------------- 13-14. both axes, every column


def test_the_two_axes_produce_identical_detail_keys() -> None:
    spec = {"col": {"kind": "categorical", "min_levels": 2, "values": ["a", "b"]}}
    labels = ["a", "b", "a"]
    obs_result = COLUMN_CHECKS["obs"](make(n_obs=3, obs={"col": labels}), contract_of({"obs_columns": spec}))
    var_result = COLUMN_CHECKS["var"](make(n_vars=3, var={"col": labels}), contract_of({"var_columns": spec}))
    assert set(obs_result.details) == set(var_result.details)
    assert set(entry_for(obs_result)) == set(entry_for(var_result))
    assert obs_result.details["axis"] == "obs"
    assert var_result.details["axis"] == "var"
    assert obs_result.status is var_result.status is Status.PASS


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_every_declared_column_is_reported_not_just_the_first(axis: str) -> None:
    annotations = {
        "a_good": ["x", "y", "z"],
        "b_bad": [1.0, 1.5, 2.0],
        "c_good": [1, 2, 3],
    }
    specs = {
        "a_good": {"kind": "text"},
        "b_bad": {"kind": "integer"},
        "c_good": {"kind": "integer"},
        "d_absent": {"kind": "text"},
    }
    size = 3
    adata = make(n_obs=size, n_vars=size, **{axis: annotations})
    result = COLUMN_CHECKS[axis](adata, contract_of({f"{axis}_columns": specs}))
    assert result.status is Status.FAIL
    assert [entry["column"] for entry in result.details["columns"]] == sorted(specs)
    assert [entry["status"] for entry in result.details["columns"]] == ["pass", "fail", "pass", "fail"]
    assert result.details["n_failed"] == 2
    assert result.details["n_passed"] == 2


def test_several_problems_on_one_column_are_all_reported() -> None:
    result = column_result("obs", ["a", None, "zzz"], {"kind": "text", "values": ["a", "b"]})
    assert result.status is Status.FAIL
    assert issues(result) == ["nulls", "unexpected_values", "missing_values"]


# ---------------------------------------------------------------------------- 15. run_checks


def test_all_four_checks_run_together() -> None:
    adata = make(
        obs={"donor_id": ["donor_A", "donor_B", "donor_A", "donor_B"]},
        var={"gene_symbol": ["A", "B", "C"]},
        layers={"counts": CLEAN_X.copy()},
    )
    contract = contract_of(
        {
            "allow_nan": False,
            "allow_inf": False,
            "obs_columns": {"donor_id": {"kind": "categorical", "min_levels": 2}},
            "var_columns": {"gene_symbol": {"kind": "text"}},
        },
        representation={"layers": {"counts": "raw_counts"}},
    )
    four = [NEW_CHECKS[check_id][0] for check_id in sorted(NEW_CHECKS)]
    results = run_checks(adata, contract, four)
    assert [result.id for result in results] == sorted(NEW_CHECKS)
    assert {result.status for result in results} == {Status.PASS}

    everything = run_checks(adata, contract)
    assert len(everything) == len(CHECK_COMMAND_IDS)
    assert set(NEW_CHECKS) <= {result.id for result in everything}


def test_the_registry_keeps_the_two_original_ids_first() -> None:
    assert CHECK_IDS[:2] == ("integrity.obs_index_unique", "integrity.var_index_unique")
    assert len(CHECK_IDS) == len(set(CHECK_IDS))


def test_no_verdict_is_built_from_a_dtype_name() -> None:
    """Rule 2, as a grep: the module compares values, never the name of a stored dtype."""
    source = Path(integrity.__file__).read_text(encoding="utf-8")
    code = [line for line in source.splitlines() if not line.lstrip().startswith(("#", "*"))]
    for forbidden in ('== "object"', '== "category"', '== "str"', '== "bool"', '== "float64"'):
        assert not any(forbidden in line for line in code), forbidden


def test_details_are_json_safe() -> None:
    import json

    from scguard.report import render_json
    from scguard.results import build_envelope

    adata = make(obs={"n_genes": [1.0, 2.0, 3.5, 4.0]}, layers={"counts": CLEAN_X.copy()})
    contract = contract_of(
        {"allow_nan": False, "obs_columns": {"n_genes": {"kind": "integer", "min": 0, "max": 3}}}
    )
    envelope = build_envelope("synthetic.h5ad", run_checks(adata, contract), command="check")
    assert json.loads(render_json(envelope))["counts"]["fail"] == 1


# ------------------------------------------- 6. orientation: is the matrix the way round?
#
# The check that decides whether any other check's answer is about what the user thinks it is
# about. Every behaviour below that can be stated with *realistic* identifiers is: `cell_0` /
# `gene_0` are this repo's house style, and a check tuned only to them would meet its first
# Ensembl file in production (plan.md: a measurement taken in the wrong environment).

ORIENTATION = "integrity.orientation_plausible"

#: Cryptic labels -- a real shape this check must call `unknown` rather than guess at.
CRYPTIC_OBS = [f"s{i}" for i in range(12)]
CRYPTIC_VAR = [f"f{j}" for j in range(15)]

#: Real human symbols, including the two hyphenated shapes that trip a naive regex.
SYMBOLS = ["CD3E", "MT-CO1", "HLA-DRB1", "TP53", "EGFR", "FOXP3", "IL2RA", "PTPRC", "NKG7"]


def barcodes(n: int, *, suffix: str = "-1") -> list[str]:
    """`n` distinct 10x-style 16-mers, `ACGTACGTACGTACGT-1`-shaped. Deterministic by index."""
    out = []
    for i in range(n):
        value, digits = i, []
        for _ in range(16):
            digits.append("ACGT"[value % 4])
            value //= 4
        out.append("".join(reversed(digits)) + suffix)
    return out


def ensembl(n: int) -> list[str]:
    """`n` distinct Ensembl-shaped accessions, `ENSG00000141510`-shaped."""
    return [f"ENSG{i:011d}" for i in range(n)]


def make_labelled(
    obs_names: Any,
    var_names: Any,
    *,
    obs: Mapping[str, Any] | None = None,
    var: Mapping[str, Any] | None = None,
) -> anndata.AnnData:
    """An AnnData with the labels and annotation columns this check reads, and nothing else."""
    rows = pd.Index(list(obs_names), dtype=str)
    cols = pd.Index(list(var_names), dtype=str)
    obs_df = pd.DataFrame(index=rows)
    for name, column in (obs or {}).items():
        obs_df[name] = _as_series(column, rows)
    var_df = pd.DataFrame(index=cols)
    for name, column in (var or {}).items():
        var_df[name] = _as_series(column, cols)
    x = np.zeros((len(rows), len(cols)), dtype=np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return anndata.AnnData(X=x, obs=obs_df, var=var_df)


def orient(adata: anndata.AnnData, *, flag: Any = True) -> Any:
    return integrity.check_orientation_plausible(adata, contract_of({"check_orientation": flag}))


# --- it never comes back green without evidence ---------------------------------------------


def test_cryptic_labels_on_both_axes_warn_and_do_not_pass() -> None:
    """The central rule: no evidence is `warn`, never `pass`."""
    result = orient(make_labelled(CRYPTIC_OBS, CRYPTIC_VAR))
    assert result.id == ORIENTATION
    assert result.status is Status.WARN
    assert result.status is not Status.PASS
    assert result.details["reason"] == "indeterminate"
    assert result.details["obs"]["reading"] == "unknown"
    assert result.details["var"]["reading"] == "unknown"


def test_gene_identifiers_on_both_axes_are_conflicting_not_a_coin_toss() -> None:
    result = orient(make_labelled(ensembl(12), ensembl(15)))
    assert result.status is Status.WARN
    assert result.details["reason"] == "conflicting_evidence"


def test_contradictory_signals_on_one_axis_are_conflicting() -> None:
    """A gene-only and a cell-only column name on the same axis resolve nothing."""
    adata = make_labelled(
        CRYPTIC_OBS,
        CRYPTIC_VAR,
        obs={"highly_variable": [True] * len(CRYPTIC_OBS), "n_genes": list(range(len(CRYPTIC_OBS)))},
    )
    result = orient(adata)
    assert result.status is Status.WARN
    assert result.details["reason"] == "conflicting_evidence"
    assert result.details["obs_reading"] == "conflict"


# --- the ordinary file passes, on realistic identifiers --------------------------------------


def test_realistic_cells_x_genes_passes() -> None:
    result = orient(make_labelled(barcodes(40), ensembl(60)))
    assert result.status is Status.PASS
    assert result.details["reason"] == "cells_x_genes"
    assert result.details["obs"]["morphology_counts"]["barcode"] == 40
    assert result.details["var"]["morphology_counts"]["ensembl"] == 60


def test_bare_barcodes_and_versioned_accessions_pass() -> None:
    """No `-1` suffix on the barcodes, a `.3` version suffix on the accessions."""
    adata = make_labelled(
        barcodes(30, suffix=""),
        [f"{name}.3" for name in ensembl(40)],
    )
    assert orient(adata).details["reason"] == "cells_x_genes"


def test_symbol_shaped_var_names_pass() -> None:
    result = orient(make_labelled(barcodes(20), SYMBOLS))
    assert result.status is Status.PASS
    assert result.details["var"]["morphology_counts"]["symbol"] == len(SYMBOLS)


def test_the_house_synthetic_fixture_passes() -> None:
    """`cell_0` / `gene_0` -- and not the only passing fixture, see the tests above."""
    result = orient(make())
    assert result.status is Status.PASS
    assert result.details["obs"]["morphology_counts"]["cell_prefix"] == 4
    assert result.details["var"]["morphology_counts"]["gene_prefix"] == 3


@pytest.mark.parametrize(
    ("obs_names", "var_names", "reason"),
    [
        (barcodes(20), CRYPTIC_VAR, "obs_is_cells_var_unknown"),
        (CRYPTIC_OBS, ensembl(15), "var_is_genes_obs_unknown"),
    ],
)
def test_one_axis_recognised_and_right_passes(obs_names: Any, var_names: Any, reason: str) -> None:
    result = orient(make_labelled(obs_names, var_names))
    assert result.status is Status.PASS
    assert result.details["reason"] == reason
    assert "not recognised either way" in result.message


# --- the headline: the transposed file the audit wrote ---------------------------------------


def test_a_genuinely_transposed_file_on_disk_fails(tmp_path: Path) -> None:
    """plan.md convention C, written out and read back: 600 genes x 400 cells on disk.

    This is the probe's own case. A row-sum CV on this file returns 1.896785 -- a well-formed
    number that is a statement about genes -- and nothing anywhere raises.
    """
    upright = make_labelled(
        barcodes(400),
        ensembl(600),
        obs={"cell_type": ["T cell"] * 400},
        var={"highly_variable": [True] * 600},
    )
    path = write(upright.T.copy(), tmp_path / "transposed.h5ad")
    loaded = anndata.read_h5ad(path)
    assert loaded.shape == (600, 400)

    result = orient(loaded)
    assert result.status is Status.FAIL
    assert result.details["reason"] == "axes_swapped"
    assert result.details["obs_reading"] == "genes"
    assert result.details["var_reading"] == "cells"
    # G2: `.T` carried the annotation columns across, so both signals agree.
    assert result.details["obs"]["gene_only_columns"] == ["highly_variable"]
    assert result.details["var"]["cell_only_columns"] == ["cell_type"]
    assert "adata.T" in result.message


def test_the_same_file_upright_passes(tmp_path: Path) -> None:
    """The control for the test above: same labels, same columns, written the right way round."""
    upright = make_labelled(
        barcodes(400),
        ensembl(600),
        obs={"cell_type": ["T cell"] * 400},
        var={"highly_variable": [True] * 600},
    )
    loaded = anndata.read_h5ad(write(upright, tmp_path / "upright.h5ad"))
    result = orient(loaded)
    assert result.status is Status.PASS
    assert result.details["reason"] == "cells_x_genes"


@pytest.mark.parametrize(
    ("obs_names", "var_names", "reason"),
    [
        (ensembl(15), CRYPTIC_VAR, "obs_carries_gene_identifiers"),
        (CRYPTIC_OBS, barcodes(20), "var_carries_cell_identifiers"),
    ],
)
def test_one_axis_recognised_and_wrong_fails(obs_names: Any, var_names: Any, reason: str) -> None:
    result = orient(make_labelled(obs_names, var_names))
    assert result.status is Status.FAIL
    assert result.details["reason"] == reason
    assert "adata.T" in result.message


def test_highly_variable_on_obs_fails_on_its_own() -> None:
    """Metadata alone, with cryptic labels on both axes: no convention puts it on `obs`."""
    adata = make_labelled(CRYPTIC_OBS, CRYPTIC_VAR, obs={"highly_variable": [True] * len(CRYPTIC_OBS)})
    result = orient(adata)
    assert result.status is Status.FAIL
    assert result.details["reason"] == "obs_carries_gene_identifiers"
    assert result.details["obs"]["gene_only_columns"] == ["highly_variable"]
    assert "`highly_variable`" in result.message


def test_a_name_on_neither_list_contributes_nothing() -> None:
    """`total_counts` and `batch` sit on either axis in the wild, so they say nothing."""
    adata = make_labelled(
        CRYPTIC_OBS,
        CRYPTIC_VAR,
        obs={"total_counts": [1.0] * len(CRYPTIC_OBS), "batch": ["a"] * len(CRYPTIC_OBS)},
        var={"total_counts": [1.0] * len(CRYPTIC_VAR)},
    )
    assert orient(adata).details["reason"] == "indeterminate"


# --- the shape gets no vote -------------------------------------------------------------------


def test_many_more_genes_than_cells_passes_and_the_reverse_fails() -> None:
    """500 x 2000 with good labels passes; 2000 x 500 with the labels reversed fails.

    The shapes are each other's mirror image, so nothing here is decided by the ratio.
    """
    wide = orient(make_labelled(barcodes(500), ensembl(2000)))
    assert wide.status is Status.PASS
    assert wide.details["n_obs"] == 500
    assert wide.details["n_vars"] == 2000

    tall = orient(make_labelled(ensembl(2000), barcodes(500)))
    assert tall.status is Status.FAIL
    assert tall.details["reason"] == "axes_swapped"


def test_the_shape_travels_as_context_only() -> None:
    result = orient(make_labelled(barcodes(40), ensembl(60)))
    assert result.details["shape_is_context_only"] is True
    assert "not used as evidence" in result.message


# --- sampling ----------------------------------------------------------------------------------


def test_sampling_is_deterministic_across_runs() -> None:
    adata = make_labelled(barcodes(5000), ensembl(5000))
    first, second = orient(adata), orient(adata)
    assert first.details["obs"]["morphology_counts"] == second.details["obs"]["morphology_counts"]
    assert first.details["var"]["morphology_counts"] == second.details["var"]["morphology_counts"]
    assert first.message == second.message
    assert first.details["var"]["n_sampled"] == 500


def test_sampling_is_not_the_first_n() -> None:
    """The first 500 var labels are Ensembl and the remaining 1500 are cryptic.

    A first-500 implementation reads this axis as a confident gene axis (500 of 500). An
    evenly-spaced sample sees a quarter of them, reads `unknown`, and says so.
    """
    sorted_axis = ensembl(500) + [f"f{j}" for j in range(1500)]
    result = orient(make_labelled(barcodes(100), sorted_axis))
    counts = result.details["var"]["morphology_counts"]
    assert result.details["var"]["n_sampled"] == 500
    assert counts["ensembl"] == 125  # a first-N sample would say 500
    assert counts["unknown"] == 375
    assert result.details["var"]["reading"] == "unknown"
    assert result.details["reason"] == "obs_is_cells_var_unknown"


def test_a_near_even_split_does_not_read_as_anything() -> None:
    """340 of 500 is not a two-thirds majority, and the counts are reported either way."""
    half = ensembl(5) + [f"f{j}" for j in range(5)]
    result = orient(make_labelled(barcodes(20), half))
    assert result.details["var"]["reading"] == "unknown"
    assert result.details["var"]["morphology_counts"]["ensembl"] == 5
    assert result.details["majority_fraction"] == pytest.approx(2 / 3)


@pytest.mark.parametrize(("n_obs", "n_vars"), [(1, 1), (1, 60), (40, 1)])
def test_a_single_cell_or_single_gene_does_not_crash(n_obs: int, n_vars: int) -> None:
    result = orient(make_labelled(barcodes(n_obs), ensembl(n_vars)))
    assert result.status is Status.PASS
    assert result.details["obs"]["n_sampled"] == n_obs


def test_an_empty_axis_does_not_crash() -> None:
    """`shape_nonempty` fails this file; orientation still has to return one record."""
    result = orient(make_labelled([], ensembl(5)))
    assert result.id == ORIENTATION
    assert result.details["obs"]["n_sampled"] == 0
    assert result.details["reason"] == "var_is_genes_obs_unknown"


# --- skipping ------------------------------------------------------------------------------------


def test_orientation_section_absent_is_skipped() -> None:
    result = integrity.check_orientation_plausible(make(), contract_of())
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "section_absent"


def test_orientation_key_absent_is_skipped() -> None:
    result = integrity.check_orientation_plausible(make(), contract_of({"require_unique_obs_index": True}))
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "key_absent"


def test_orientation_false_is_skipped_not_passed() -> None:
    result = orient(make(), flag=False)
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "not_required"


# --- it reads no matrix, and it is registered -------------------------------------------------


def test_orientation_reads_no_matrix() -> None:
    """A file whose `X` raises on any access still gets a verdict from the labels alone."""

    class Exploding:
        shape = (4, 3)

        def __getattr__(self, name: str) -> Any:
            raise AssertionError(f"orientation touched the matrix: .{name}")

        def __getitem__(self, item: Any) -> Any:
            raise AssertionError("orientation sliced the matrix")

    adata = make_labelled(barcodes(4), ensembl(3))
    object.__setattr__(adata, "_X", Exploding())
    assert orient(adata).status is Status.PASS


def test_orientation_is_registered_and_runs_with_the_rest() -> None:
    """Registered once, and actually runs in the default set.

    Deliberately not pinned to a position or a count. `CHECK_IDS` is append-only by design, so
    "is last" and "there are seven" are facts about when this test was written, not about the
    registry -- the next stage appends and they break while nothing is wrong. What is worth
    pinning is that the id is there exactly once and that running everything produces it.
    """
    assert CHECK_IDS.count(ORIENTATION) == 1
    results = run_checks(make(), contract_of({"check_orientation": True}))
    assert {result.id for result in results} == set(CHECK_COMMAND_IDS)
    assert next(r for r in results if r.id == ORIENTATION).status is Status.PASS


# --- the batched extra: anndata's duplicate-name notice stays off the user's stderr ------------


def test_the_cli_reports_a_duplicate_index_without_leaking_anndatas_warning(tmp_path: Path) -> None:
    """A `fail` on stdout, a clean stderr.

    This test belongs in `tests/test_cli.py`; it lives here because that file is the planner's
    this step (its hard-coded tallies are being fixed at the mechanism level). Run out of
    process on purpose: pytest's own warning capture would hide the leak in-process.
    """
    import subprocess  # local: this is the one test in this module that shells out
    import sys

    import yaml

    target = tmp_path / "duplicated.h5ad"
    write(make_labelled(["cell_0", "cell_1", "cell_0"], ensembl(3)), target)
    contract = tmp_path / "contract.yaml"
    contract.write_text(
        yaml.safe_dump({"version": 1, "integrity": {"require_unique_obs_index": True}}),
        encoding="utf-8",
    )

    completed = subprocess.run(
        [sys.executable, "-m", "scguard.cli", "check", str(target), "--contract", str(contract)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 1
    assert "FAIL" in completed.stdout
    assert "'cell_0'" in completed.stdout
    assert completed.stderr == ""


# --- the symbol shape is not decisive, and barcodes come wearing decorations ------------------
#
# Every test below was written from a self-review question: *on which real file does this check
# state the wrong axis with confidence, and which ordinary file does it call indeterminate?*
# Each one failed before the fix it pins.

#: Mouse symbols. Title case, so this check reads them as `unknown` -- which is the point: the
#: axis they label is identified by the *other* axis, never by a guess at these.
MOUSE_SYMBOLS = ["Xkr4", "Rp1", "Sox17", "Mrpl15", "Lypla1", "Tcea1", "Actb", "Gapdh", "Malat1"]

#: Plate wells. Symbol-shaped to any regex, and not a gene in sight: a SMART-seq plate, a
#: pseudobulk design (`CTRL1`, `KO12`) and a GEO accession (`GSM4293024`) all look like this.
WELLS = [f"{row}{column}" for row in "ABCDEFGH" for column in range(1, 13)]

#: Every barcode spelling this check should recognise, as written by the tools that write them.
BARCODE_SPELLINGS = [
    "AAACCTGAGAAACCAT",  # bare, as a `.mtx` import leaves it
    "AAACCTGAGAAACCAT-1",  # 10x
    "AAACCTGAGAAACCAT-1-0",  # a second suffix, from `anndata.concat`
    "AAACCTGAGAAACCAT-1_1",  # a Seurat merge
    "AAACCTGAGAAACCAT.1",  # R's `make.unique`
    "AAACCTGAGAAACCAT-L001",  # a lane
    "AAACCTGAGAAACCAT-1-TSP2",  # a donor suffix (Tabula Sapiens)
    "10X_P7_4_AAACCTGAGAAACCAT-1",  # two prefix segments (Tabula Muris)
    "donor1_tissueA_AAACCTGAGAAACCAT-1",
    "PT1-AAACCTGAGAAACCAT",
    "sample:AAACCTGAGAAACCAT-1",
]


def test_a_plate_against_unrecognised_gene_names_is_not_a_pass() -> None:
    """A SMART-seq plate stored genes x wells: `A1 ... H12` is symbol-shaped but names no gene,
    so this is indeterminate -- the old reading called it a pass, about the wrong axis."""
    result = orient(make_labelled(MOUSE_SYMBOLS, WELLS))
    assert result.status is Status.WARN
    assert result.status is not Status.PASS
    assert result.details["reason"] == "indeterminate"
    assert result.details["var"]["morphology_reading"] == "genes_provisional"
    assert result.details["var"]["reading"] == "unknown"
    assert result.details["var"]["reading_was_provisional"] is True
    assert "symbol-shaped alone does not name an axis" in result.message


def test_wells_on_obs_do_not_fail_an_upright_file() -> None:
    """The mirror: a correct file whose rows are wells must not be told to transpose itself."""
    result = orient(make_labelled(WELLS, MOUSE_SYMBOLS))
    assert result.status is Status.WARN
    assert result.status is not Status.FAIL
    assert result.details["reason"] == "indeterminate"
    assert "adata.T" not in result.message


def test_a_symbol_shaped_axis_passes_once_the_other_axis_names_cells() -> None:
    """Corroborated, the same shape is enough: barcodes x symbols is the commonest real file."""
    result = orient(make_labelled(barcodes(20), SYMBOLS))
    assert result.status is Status.PASS
    assert result.details["reason"] == "cells_x_genes"
    assert result.details["var"]["morphology_reading"] == "genes_provisional"
    assert result.details["var"]["reading"] == "genes"
    assert result.details["var"]["reading_was_provisional"] is True


def test_a_gene_only_column_corroborates_a_symbol_shaped_axis() -> None:
    """The other way to earn it: `highly_variable` on the same axis as the symbols."""
    result = orient(
        make_labelled(
            CRYPTIC_OBS,
            WELLS,
            var={"highly_variable": [True] * len(WELLS)},
        )
    )
    assert result.status is Status.PASS
    assert result.details["reason"] == "var_is_genes_obs_unknown"


def test_a_cell_only_column_outweighs_a_symbol_shaped_axis() -> None:
    """`cell_type` on the plate's own axis: the wells label cells, whatever they look like."""
    result = orient(make_labelled(WELLS, ensembl(15), obs={"cell_type": ["T cell"] * len(WELLS)}))
    assert result.status is Status.PASS
    assert result.details["reason"] == "cells_x_genes"
    assert result.details["obs"]["reading"] == "cells"


def test_a_distinctive_gene_shape_is_still_decisive_on_its_own() -> None:
    """Fix B loosened nothing for Ensembl accessions: obs full of them still fails alone."""
    result = orient(make_labelled(ensembl(12), CRYPTIC_VAR))
    assert result.status is Status.FAIL
    assert result.details["reason"] == "obs_carries_gene_identifiers"


@pytest.mark.parametrize("spelling", BARCODE_SPELLINGS)
def test_every_real_barcode_spelling_reads_as_a_barcode(spelling: str) -> None:
    """One per spelling, so a failure names the decoration that broke."""
    result = orient(make_labelled([spelling] * 1, ensembl(4)))
    assert result.details["obs"]["morphology_counts"]["barcode"] == 1
    assert result.details["reason"] == "cells_x_genes"


def test_the_cellxgene_spelling_passes_with_both_axes_read() -> None:
    """`AAACCCAAGAAACTCA-1-0` is the most downloaded `.h5ad` flavour's row label."""
    names = [f"{name}-0" for name in barcodes(25)]
    result = orient(make_labelled(names, ensembl(40)))
    assert result.status is Status.PASS
    assert result.details["reason"] == "cells_x_genes"
    assert result.details["obs"]["morphology_counts"]["barcode"] == 25


def test_a_gene_identifier_is_never_read_as_a_barcode() -> None:
    """The widened barcode shape must not swallow gene ids: none of these has a 12-base run."""
    names = ["ENSG00000141510", "MT-CO1", "AT1G01010", "TTN", "HLA-DRB1", "ENSMUSG00000051951"]
    result = orient(make_labelled(barcodes(10), names))
    assert result.details["var"]["morphology_counts"]["barcode"] == 0


def test_n_cells_on_obs_contributes_nothing() -> None:
    """A pseudobulk or metacell object counts its members in `obs['n_cells']`, so that name
    cannot identify an axis -- and must not fail an upright file."""
    adata = make_labelled(
        CRYPTIC_OBS,
        CRYPTIC_VAR,
        obs={"n_cells": list(range(len(CRYPTIC_OBS)))},
    )
    result = orient(adata)
    assert result.status is not Status.FAIL
    assert result.details["reason"] == "indeterminate"
    assert result.details["obs"]["gene_only_columns"] == []


# --- the shape still gets no vote, on a file whose shape says the opposite ---------------------


@pytest.mark.parametrize(
    ("obs_names", "var_names", "status", "reason"),
    [
        (barcodes(60), ensembl(20), Status.PASS, "cells_x_genes"),
        (ensembl(20), barcodes(60), Status.FAIL, "axes_swapped"),
    ],
)
def test_the_labels_win_against_the_shape(
    obs_names: Any, var_names: Any, status: Status, reason: str
) -> None:
    """60 cells x 20 genes passes and 20 x 60 fails -- the reverse of what counting the axes
    would say. A check that voted on the shape survives every other test in this file."""
    result = orient(make_labelled(obs_names, var_names))
    assert result.status is status
    assert result.details["reason"] == reason


# --- the majority threshold is two thirds, not a bare majority ---------------------------------


@pytest.mark.parametrize(
    ("n_barcodes", "reason"),
    [(7, "obs_is_cells_var_unknown"), (6, "indeterminate")],
)
def test_two_thirds_of_ten_is_seven(n_barcodes: int, reason: str) -> None:
    """Ten labels need seven to read as anything: six of ten is a bare majority, which this
    check does not accept -- pin the fraction, not just `more than half`."""
    names = barcodes(n_barcodes) + [f"s{i}" for i in range(10 - n_barcodes)]
    result = orient(make_labelled(names, CRYPTIC_VAR))
    assert result.details["obs"]["n_sampled"] == 10
    assert result.details["reason"] == reason


# --- the shared reading: one question, one answer -----------------------------------------------
#
# Stage 5 lifted this check's judgement into `integrity.read_orientation` so that
# `diff.orientation_plausible` could ask the same question of each file of a pair instead of
# growing a second heuristic. Nothing above this line changed, and nothing above it was edited --
# that is the point, and the tests above are the evidence. These two hold the seam itself.


@pytest.mark.parametrize(
    ("obs_names", "var_names"),
    [
        (barcodes(12), ensembl(15)),
        (ensembl(12), barcodes(15)),
        (CRYPTIC_OBS, CRYPTIC_VAR),
        (barcodes(12), CRYPTIC_VAR),
    ],
)
def test_the_record_says_exactly_what_the_shared_reading_said(obs_names: Any, var_names: Any) -> None:
    """The `CheckResult` adds a contract gate, a message and an id -- never a second opinion."""
    adata = make_labelled(obs_names, var_names)
    reading = integrity.read_orientation(adata)
    result = orient(adata)

    assert result.status is reading.status
    assert result.details["reason"] == reading.reason
    assert result.details["obs"] == reading.obs
    assert result.details["var"] == reading.var


def test_the_shared_reading_takes_no_contract_and_returns_no_record() -> None:
    """It is deliberately smaller than a check: no gate, no id, no message, no printing. Two
    callers gate it two different ways (see `diff.orientation_plausible`'s docstring), so the
    gating cannot live in here."""
    reading = integrity.read_orientation(make_labelled(barcodes(12), ensembl(15)))

    assert reading.status is Status.PASS
    assert reading.reason == "cells_x_genes"
    assert not hasattr(reading, "id")
    assert not hasattr(reading, "message")
    assert set(reading._fields) == {"status", "reason", "obs", "var"}
