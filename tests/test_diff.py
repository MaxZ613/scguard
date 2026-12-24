"""`scguard diff`: what a pipeline step preserved, and what the tool may not guess.

Every fixture here is synthetic and built in a temp dir (`cell_0`, `gene_0`, `donor_0`); no real
or personal data is opened and no `.h5ad` is committed. The shapes are the ones the stage was
briefed on -- 300 cells x 2000 genes over 10 donors, seed 0 -- because three of the numbers these
tests assert (retention 0.6667, gene retention exactly 0.1, a density rise past 0.2) only mean
something at that size.

Most tests build AnnData objects in memory and call the check functions directly; files are
written only where the test is about a *file* (the backed pair, and the CLI).

Fixture hazard, learned the hard way: an `obs` column built as an index-less `pd.Series` inside a
`DataFrame` with string row labels aligns against its own `RangeIndex`, fills the column with
`NaN`, and then fails on write with a misleading error. Always pass `index=`.
"""

from __future__ import annotations

import hashlib
import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from scguard.checks import integrity
from scguard.checks.diff import (
    CELL_RETENTION,
    COUNTS_CONSERVED,
    DENSITY,
    DIFF_CHECK_IDS,
    GENE_RETENTION,
    ORIENTATION,
    PROTECTED_LAYERS,
    check_cell_retention,
    check_counts_conserved,
    check_density,
    check_gene_retention,
    check_orientation_plausible,
    check_protected_layers,
    run_diff_checks,
)
from scguard.cli import main
from scguard.contract import parse_contract
from scguard.matrix import view
from scguard.results import Status

N_OBS = 300
N_VARS = 2000
N_DONORS = 10

#: The contract bounds docs/plan.md ships, written out rather than defaulted: a `diff:` key that
#: is absent is `skipped`, so every test that wants a verdict declares what it is judging on.
BOUNDS: dict[str, Any] = {
    "min_cell_retention": 0.5,
    "min_gene_retention": 0.1,
    "protected_layers": ["counts"],
    "max_density_drop": 0.2,
}


def contract_for(diff: Mapping[str, Any] | None = None, **extra: Any) -> Any:
    """A parsed contract whose `diff:` section is exactly what the test asked for."""
    raw: dict[str, Any] = {"version": 1, **extra}
    if diff is not None:
        raw["diff"] = dict(diff)
    return parse_contract(raw)


def counts(n_obs: int = N_OBS, n_vars: int = N_VARS, *, seed: int = 0) -> np.ndarray:
    """A deterministic float32 counts matrix: sparse, whole-numbered, a few bright genes."""
    rng = np.random.default_rng(seed)
    base = rng.poisson(0.3, size=(n_obs, n_vars))
    bright = rng.binomial(1, 0.02, size=(n_obs, n_vars)) * 5
    return (base + bright).astype(np.float32)


def build(
    values: np.ndarray,
    *,
    obs_names: Sequence[str] | None = None,
    var_names: Sequence[str] | None = None,
    donors: Sequence[Any] | None = None,
    layers: Mapping[str, np.ndarray] | None = None,
    as_sparse: bool = True,
) -> anndata.AnnData:
    """One AnnData from a dense array, sparse by default (which is what a real file is)."""
    n_obs, n_vars = values.shape
    rows = list(obs_names) if obs_names is not None else [f"cell_{i}" for i in range(n_obs)]
    cols = list(var_names) if var_names is not None else [f"gene_{j}" for j in range(n_vars)]
    obs_df = pd.DataFrame(index=pd.Index(rows, dtype=object))
    if donors is not None:
        obs_df["donor_id"] = pd.Series(list(donors), index=obs_df.index)  # index= -- see the docstring
    adata = anndata.AnnData(
        X=sp.csr_matrix(values) if as_sparse else np.array(values),
        obs=obs_df,
        var=pd.DataFrame(index=pd.Index(cols, dtype=object)),
    )
    for name, layer in (layers or {}).items():
        adata.layers[name] = sp.csr_matrix(layer) if as_sparse else np.array(layer)
    return adata


def donor_of(i: int) -> str:
    return f"donor_{i % N_DONORS}"


def cell_pre(values: np.ndarray | None = None, *, with_counts: bool = True) -> anndata.AnnData:
    """The pre file every test starts from: 300 cells x 2000 genes, 10 donors."""
    values = counts() if values is None else values
    return build(
        values,
        donors=[donor_of(i) for i in range(values.shape[0])],
        layers={"counts": values} if with_counts else None,
    )


def pseudobulk_values(values: np.ndarray, *, groups: Sequence[str] | None = None) -> np.ndarray:
    """Donor-level sums as a plain array, for a post file that needs them without a layer."""
    names = sorted({donor_of(i) for i in range(values.shape[0])}) if groups is None else list(groups)
    rows = np.zeros((len(names), values.shape[1]), dtype=np.float32)
    for position, name in enumerate(names):
        mask = np.array([donor_of(i) == name for i in range(values.shape[0])])
        if mask.any():
            rows[position] = values[mask].sum(axis=0)
    return rows


def pseudobulk(values: np.ndarray, *, groups: Sequence[str] | None = None) -> anndata.AnnData:
    """Donor-level sums of `values` -- the step this tool is actually built against.

    It carries a summed `counts` layer, as a real pseudobulk step does: the interesting question
    is what a protected layer means once the rows are groups, not whether one is missing.
    """
    names = sorted({donor_of(i) for i in range(values.shape[0])}) if groups is None else list(groups)
    rows = pseudobulk_values(values, groups=groups)
    return build(rows, obs_names=names, layers={"counts": rows})


def qc_filter(values: np.ndarray, keep: int) -> anndata.AnnData:
    """The honest passing case: the first `keep` cells survive, every gene and layer intact."""
    kept = values[:keep]
    return build(
        kept,
        obs_names=[f"cell_{i}" for i in range(keep)],
        donors=[donor_of(i) for i in range(keep)],
        layers={"counts": kept},
    )


def status_of(results: Sequence[Any], check_id: str) -> Status:
    return next(result.status for result in results if result.id == check_id)


def record(results: Sequence[Any], check_id: str) -> Any:
    return next(result for result in results if result.id == check_id)


def write(adata: anndata.AnnData, path: Path) -> Path:
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
        adata.write_h5ad(path)
    return path


def diff_summary_line(*, failed: int = 0, warned: int = 0, passed: int = 0) -> str:
    """The reporter's tally line, with `skipped` derived from the registry, never written out.

    A tally written as a literal breaks the moment a later stage appends an id, while nothing is
    wrong; derived, these tests speak up only when a *verdict* moves.
    """
    accounted = failed + warned + passed
    assert accounted <= len(DIFF_CHECK_IDS)
    return f"{failed} failed, {warned} warned, {passed} passed, {len(DIFF_CHECK_IDS) - accounted} skipped"


# --- Seen 1: the pseudobulk pair, with and without the key ----------------------------------


def test_pseudobulk_pair_with_the_aggregation_key_retains_everything():
    """Seen 1: the user's own pipeline step. 0 shared obs ids, and retention 1.0000."""
    values = counts()
    pre, post = cell_pre(values), pseudobulk(values)
    assert not set(pre.obs_names) & set(post.obs_names), "the fixture must share no obs id"

    result = check_cell_retention(pre, post, contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"}))

    assert result.status is Status.PASS
    assert result.details["retention"] == 1.0
    assert result.details["n_universe"] == N_DONORS
    assert result.details["n_matched"] == N_DONORS
    assert result.details["universe_source"] == "levels of pre.obs['donor_id']"
    assert "1.0000" in result.message


def test_pseudobulk_pair_without_the_key_fails_naming_the_key():
    """Seen 1, reverted: a correct aggregation must not read as the loss of every cell."""
    values = counts()
    result = check_cell_retention(cell_pre(values), pseudobulk(values), contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["reason"] == "no_shared_obs_ids"
    assert "obs_aggregated_by" in result.message
    assert "aggregating step" in result.message
    # Not reported as ordinary data loss: the message must not read as a measurement.
    assert "0.0000" not in result.message
    assert "shapes were not used as evidence" in result.message


def test_the_universe_is_the_levels_that_have_rows_not_the_declared_categories():
    """Convention D: a declared level with no rows is not a level (docs/plan.md)."""
    values = counts()
    pre = cell_pre(values)
    pre.obs["donor_id"] = pd.Categorical(
        pre.obs["donor_id"], categories=[donor_of(i) for i in range(N_DONORS)] + ["donor_PHANTOM"]
    )
    result = check_cell_retention(
        pre, pseudobulk(values), contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})
    )

    assert result.details["n_universe"] == N_DONORS, "a category with no rows must not be a level"
    assert result.status is Status.PASS


# --- Seen 2 and 3: density under aggregation ------------------------------------------------


def test_pseudobulk_density_warns_on_the_rise_instead_of_dividing_by_zero():
    """Seen 2 and 3: the intersection is 0 x 2000, and density *rises* past a one-sided bound."""
    values = counts()
    pre, post = cell_pre(values), pseudobulk(values)
    result = check_density(pre, post, contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"}))

    assert result.status is Status.WARN
    assert result.details["reason"] == "density_rose"
    assert result.details["region"] == "whole_shape"
    assert result.details["region_reason"] == "aggregated"
    assert result.details["n_shared_obs"] == 0
    assert result.details["density_change"] > 0.2
    assert result.details["density_post"] > result.details["density_pre"]
    assert "one-sided" in result.message


def test_an_empty_intersection_without_the_key_still_measures_something():
    """Seen 2 without a contract to explain it: no ZeroDivisionError, and the reason is named."""
    values = counts()
    result = check_density(cell_pre(values), pseudobulk(values), contract_for(BOUNDS))

    assert result.details["region"] == "whole_shape"
    assert result.details["region_reason"] == "intersection_empty"
    assert result.details["density_pre"] is not None
    assert result.status is Status.WARN  # the rise is still reported


def test_a_zero_entry_region_has_no_density_rather_than_a_density_of_zero():
    empty = build(np.zeros((0, N_VARS), dtype=np.float32), obs_names=[])
    result = check_density(empty, empty, contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.details["reason"] == "region_empty"
    assert result.details["density_pre"] is None


# --- Seen 6: the honest passing case ----------------------------------------------------------


def test_a_qc_filter_passes_every_check_that_applies():
    """Seen 6: 200 of 300 cells, every gene, counts intact. The checks are not merely strict."""
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 200), contract_for(BOUNDS))

    judged = [result for result in results if result.id != COUNTS_CONSERVED]
    assert [result.status for result in judged] == [Status.PASS] * 5, [
        (result.id, result.status, result.message) for result in results
    ]
    # Not an aggregation, so conservation stands down and says so: `protected_layers` has
    # already compared those same values cell by cell, which is stricter.
    conserved = record(results, COUNTS_CONSERVED)
    assert conserved.status is Status.SKIPPED
    assert conserved.details["reason"] == "key_absent"
    assert record(results, CELL_RETENTION).details["retention"] == pytest.approx(0.6667, abs=5e-5)
    assert record(results, GENE_RETENTION).details["retention"] == 1.0
    assert record(results, DENSITY).details["region"] == "intersection"
    assert abs(record(results, DENSITY).details["density_change"]) < 0.01


def test_a_qc_filter_below_the_bound_fails_cell_retention_only():
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 100), contract_for(BOUNDS))

    assert status_of(results, CELL_RETENTION) is Status.FAIL
    assert record(results, CELL_RETENTION).details["retention"] == pytest.approx(1 / 3, abs=1e-9)
    assert status_of(results, GENE_RETENTION) is Status.PASS
    assert status_of(results, PROTECTED_LAYERS) is Status.PASS
    assert status_of(results, DENSITY) is Status.PASS


def test_density_over_the_intersection_ignores_an_hvg_selection():
    """The reason density is not `nnz`: keeping the densest genes must not read as a loss."""
    values = counts()
    kept = np.argsort(np.count_nonzero(values, axis=0))[-200:]
    post = build(
        values[:, kept],
        obs_names=[f"cell_{i}" for i in range(N_OBS)],
        var_names=[f"gene_{j}" for j in sorted(kept)],
        layers={"counts": values[:, kept]},
    )
    # The fixture must really be the trap: far fewer non-zeros, far higher density of its own.
    assert view(post.X).count_nonzero() < view(cell_pre(values).X).count_nonzero() / 2

    result = check_density(cell_pre(values), post, contract_for(BOUNDS))
    assert result.status is Status.PASS
    assert result.details["region"] == "intersection"
    assert result.details["density_change"] == pytest.approx(0.0, abs=1e-12)


# --- the boundary a user will hit in CI ---------------------------------------------------------


@pytest.mark.parametrize(
    ("n_genes", "expected"),
    [(201, Status.PASS), (200, Status.PASS), (199, Status.FAIL)],
)
def test_the_gene_retention_bound_is_inclusive(n_genes: int, expected: Status):
    """200 of 2000 is exactly 0.1: `retention >= min_gene_retention` passes, 199 does not."""
    values = counts()
    post = build(
        values[:, :n_genes],
        obs_names=[f"cell_{i}" for i in range(N_OBS)],
        var_names=[f"gene_{j}" for j in range(n_genes)],
    )
    result = check_gene_retention(cell_pre(values), post, contract_for(BOUNDS))

    assert result.status is expected
    assert result.details["retention"] == pytest.approx(n_genes / N_VARS, abs=1e-12)


def test_the_density_bound_is_inclusive_too():
    """A drop of exactly `max_density_drop` passes; the next one along fails."""
    pre = build(np.ones((10, 10), dtype=np.float32))
    half = np.ones((10, 10), dtype=np.float32)
    half[:2] = 0.0  # density 1.00 -> 0.80, a drop of exactly 0.2
    assert check_density(pre, build(half), contract_for(BOUNDS)).status is Status.PASS

    more = np.ones((10, 10), dtype=np.float32)
    more[:3] = 0.0
    dropped = check_density(pre, build(more), contract_for(BOUNDS))
    assert dropped.status is Status.FAIL
    assert dropped.details["reason"] == "density_dropped"


# --- Seen 4: the protected layer ------------------------------------------------------------------


def test_a_log1p_overwrite_in_place_fails_though_every_cheap_property_agrees():
    """Seen 4, the headline: shape, dtype and non-zero count all survive the destruction."""
    values = counts()
    damaged = np.log1p(values).astype(np.float32)
    pre, post = (
        cell_pre(values),
        build(values, donors=[donor_of(i) for i in range(N_OBS)], layers={"counts": damaged}),
    )

    before, after = view(pre.layers["counts"]), view(post.layers["counts"])
    assert before.shape == after.shape
    assert before.dtype == after.dtype
    assert before.count_nonzero() == after.count_nonzero()
    # Read straight at the in-memory fixtures: the point is that even the *stored* entry count,
    # which a cheaper check might compare, is identical across the destruction.
    assert pre.layers["counts"].data.size == post.layers["counts"].data.size

    result = check_protected_layers(pre, post, contract_for(BOUNDS))
    assert result.status is Status.FAIL
    assert result.details["layers"][0]["reason"] == "values_changed"
    assert result.details["layers"][0]["max_row_sum_difference"] > 1.0
    assert "counts" in result.message


def test_an_untouched_protected_layer_passes():
    values = counts()
    pre, post = cell_pre(values), cell_pre(values)
    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.PASS
    assert result.details["layers"][0]["max_row_sum_difference"] == 0.0
    assert result.details["layers"][0]["reason"] == "unchanged"


def test_a_protected_layer_dropped_from_post_fails():
    values = counts()
    post = build(values, donors=[donor_of(i) for i in range(N_OBS)])
    result = check_protected_layers(cell_pre(values), post, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["layers"][0]["reason"] == "layer_absent_in_post"


def test_a_protected_layer_absent_from_pre_is_skipped_not_passed():
    values = counts()
    pre = cell_pre(values, with_counts=False)
    result = check_protected_layers(pre, cell_pre(values), contract_for(BOUNDS))

    assert result.status is Status.SKIPPED, "nothing to protect is not a pass"
    assert result.details["reason"] == "layers_absent_in_pre"
    assert "counts" in result.message


def test_one_layer_intact_beside_one_absent_from_pre_is_not_a_pass():
    values = counts()
    pre = build(values, layers={"counts": values})
    post = build(values, layers={"counts": values})
    result = check_protected_layers(
        pre, post, contract_for({**BOUNDS, "protected_layers": ["counts", "spliced"]})
    )

    assert result.status is Status.WARN
    assert "spliced" in result.message


@pytest.mark.parametrize(
    ("label", "damage"),
    [
        ("log1p", lambda v: np.log1p(v).astype(np.float32)),
        ("scalar multiply", lambda v: (v * 2.0).astype(np.float32)),
        ("one row zeroed", lambda v: np.concatenate([np.zeros((1, v.shape[1]), np.float32), v[1:]])),
        ("one entry changed", lambda v: _bump(v)),
    ],
)
def test_every_realistic_in_place_overwrite_is_caught(label: str, damage: Any):
    """G1, swept rather than sampled: each of these must fail, on the same three reductions."""
    values = counts()
    pre = build(values, layers={"counts": values})
    post = build(values, layers={"counts": damage(values)})
    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.FAIL, f"{label} slipped through"
    assert result.details["layers"][0]["reason"] == "values_changed"


def _bump(values: np.ndarray) -> np.ndarray:
    """The quietest realistic edit: one count changed by one."""
    changed = values.copy()
    row, col = np.argwhere(changed > 0)[0]
    changed[row, col] += np.float32(1.0)
    return changed


def _protected(pre_values: np.ndarray, post_values: np.ndarray):
    return check_protected_layers(
        build(pre_values, layers={"counts": pre_values}),
        build(post_values, layers={"counts": post_values}),
        contract_for(BOUNDS),
    )


@pytest.mark.parametrize(
    ("name", "move"),
    [
        # Every one of these preserves each row's sum, so row sums alone miss all three; each
        # moves a gene's total, so the column sums catch them.
        (
            "two counts between two genes of one cell",
            lambda a: (a.__setitem__((0, 7), a[0, 7] + 2), a.__setitem__((0, 11), a[0, 11] - 2), a)[-1],
        ),
        (
            "one count in every cell",
            lambda a: (
                a.__setitem__((slice(None), 3), a[:, 3] + 1),
                a.__setitem__((slice(None), 4), a[:, 4] - 1),
                a,
            )[-1],
        ),
        (
            "two whole gene columns swapped",
            lambda a: (a.__setitem__((slice(None), [5, 6]), a[:, [6, 5]]), a)[-1],
        ),
    ],
)
def test_a_rearrangement_that_moves_a_gene_total_is_caught(name: str, move):
    """What the row sums miss on their own, the column sums see. Measured, all three."""
    values = counts()
    moved = move(values.astype(np.float64).copy())
    assert np.allclose(values.sum(axis=1), moved.sum(axis=1)), "the fixture must preserve row sums"

    result = _protected(values.astype(np.float64), moved)
    entry = result.details["layers"][0]
    assert result.status is Status.FAIL, result.message
    assert entry["max_row_sum_difference"] == 0.0
    assert entry["n_columns_with_changed_sum"] >= 2


def test_the_shipped_null_aggregation_key_skips_conservation_as_not_an_aggregation():
    """`obs_aggregated_by: null` is the shipped default and means "not an aggregation"."""
    values = counts(20, 50)
    pre, post = build(values, layers={"counts": values}), build(values, layers={"counts": values})
    result = check_counts_conserved(pre, post, contract_for({**BOUNDS, "obs_aggregated_by": None}))

    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "not_an_aggregation"


def test_a_rearrangement_balanced_on_both_axes_is_the_documented_blind_spot():
    """G1, rejected in part: these reductions establish "not transformed", not "not moved".

    Pinned as a test so the docstring's admission cannot quietly become untrue in either
    direction -- if a future change does catch this, the claim must be rewritten. The claim is
    now narrow: a rearrangement has to balance on *both* axes to survive, which the within-row
    permutation the first version of this test used does not (see the test above).
    """
    # Every value is non-zero and the square's corners move strictly inside the matrix's own
    # extremes, so the non-zero count and the extrema are blind to it as well -- which is what it
    # takes. A square drawn on the sparse fixture instead is *caught*, by a zero becoming a one
    # or by a new minimum, and that is luck rather than coverage.
    values = np.full((4, 4), 5.0)
    values[2, 2], values[3, 3] = 1.0, 9.0
    moved = values.copy()
    # The closed `+1 -1 / -1 +1` square: two rows and two columns, every sum unchanged.
    moved[0, 0] += 1.0
    moved[0, 1] -= 1.0
    moved[1, 0] -= 1.0
    moved[1, 1] += 1.0
    assert not np.array_equal(values, moved)
    assert np.allclose(values.sum(axis=0), moved.sum(axis=0))
    assert np.allclose(values.sum(axis=1), moved.sum(axis=1))
    assert np.count_nonzero(values) == np.count_nonzero(moved)
    assert (values.min(), values.max()) == (moved.min(), moved.max())

    result = _protected(values, moved)
    entry = result.details["layers"][0]
    assert result.status is Status.PASS
    assert entry["max_row_sum_difference"] == 0.0
    assert entry["max_column_sum_difference"] == 0.0


def test_a_dtype_widening_with_identical_values_is_not_a_change():
    values = counts()
    pre = build(values, layers={"counts": values})
    post = build(values, layers={"counts": values.astype(np.float64)})
    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.PASS
    assert result.details["layers"][0]["dtype_pre"] != result.details["layers"][0]["dtype_post"]


def test_a_filtered_layer_is_compared_over_the_cells_that_survived():
    """A QC filter drops rows from `counts` and has preserved it: the region is what matters."""
    values = counts()
    pre = build(values, layers={"counts": values})
    post = build(values[:100], obs_names=[f"cell_{i}" for i in range(100)], layers={"counts": values[:100]})
    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.PASS
    entry = result.details["layers"][0]
    assert entry["shape_pre"] != entry["shape_post"], "the shapes really do differ"
    assert entry["n_rows_compared"] == 100


def test_a_filtered_layer_whose_surviving_values_changed_still_fails():
    """The region is narrower, not softer: damage inside it is caught all the same."""
    values = counts()
    damaged = np.log1p(values[:100]).astype(np.float32)
    pre = build(values, layers={"counts": values})
    post = build(values[:100], obs_names=[f"cell_{i}" for i in range(100)], layers={"counts": damaged})
    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["layers"][0]["reason"] == "values_changed"


def test_a_reordered_layer_is_not_a_change():
    """Row sums are aligned by obs id, so a step that reshuffled what it kept is not damage."""
    values = counts(50, 80)
    order = list(range(49, -1, -1))
    pre = build(values, layers={"counts": values})
    post = build(values[order], obs_names=[f"cell_{i}" for i in order], layers={"counts": values[order]})

    assert check_protected_layers(pre, post, contract_for(BOUNDS)).status is Status.PASS


def test_a_layer_present_in_both_but_sharing_no_cell_is_not_judged():
    """Under an aggregation there is no pair of values to compare, so none is invented."""
    values = counts()
    post = pseudobulk(values)
    key = {**BOUNDS, "obs_aggregated_by": "donor_id"}
    aggregated = check_protected_layers(cell_pre(values), post, contract_for(key))
    assert aggregated.status is Status.SKIPPED
    assert aggregated.details["reason"] == "not_comparable_under_aggregation"

    unexplained = check_protected_layers(cell_pre(values), post, contract_for(BOUNDS))
    assert unexplained.status is Status.WARN
    assert unexplained.details["layers"][0]["reason"] == "no_shared_ids"


def test_a_protected_layer_dropped_by_an_aggregating_step_still_fails():
    values = counts()
    post = build(pseudobulk_values(values), obs_names=sorted({donor_of(i) for i in range(N_OBS)}))
    result = check_protected_layers(
        cell_pre(values), post, contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})
    )

    assert result.status is Status.FAIL
    assert result.details["layers"][0]["reason"] == "layer_absent_in_post"


# --- Seen 5: the row from nowhere --------------------------------------------------------------


def test_a_post_id_outside_the_universe_fails_at_nine_tenths_retention():
    """Seen 5: retention 0.9000 passes a 0.5 bound while a row exists that came from nowhere."""
    values = counts()
    groups = [donor_of(i) for i in range(N_DONORS - 1)] + ["donor_NOT_IN_PRE"]
    post = pseudobulk(values, groups=groups)
    result = check_cell_retention(
        cell_pre(values), post, contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})
    )

    assert result.details["retention"] == pytest.approx(0.9, abs=1e-12)
    assert result.details["retention"] > BOUNDS["min_cell_retention"]
    assert result.status is Status.FAIL
    assert result.details["n_post_absent_from_universe"] == 1
    assert "donor_NOT_IN_PRE" in result.message


def test_a_post_gene_from_nowhere_fails_too():
    values = counts()
    post = build(
        values,
        obs_names=[f"cell_{i}" for i in range(N_OBS)],
        var_names=[f"gene_{j}" for j in range(N_VARS - 1)] + ["gene_INVENTED"],
    )
    result = check_gene_retention(cell_pre(values), post, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert "gene_INVENTED" in result.message


# --- the contract itself -----------------------------------------------------------------------


def test_an_aggregation_key_naming_a_missing_column_fails_about_the_contract():
    values = counts()
    result = check_cell_retention(
        cell_pre(values), pseudobulk(values), contract_for({**BOUNDS, "obs_aggregated_by": "sample_id"})
    )

    assert result.status is Status.FAIL
    assert result.details["reason"] == "aggregation_column_absent"
    assert "sample_id" in result.message
    assert "donor_id" in result.message, "the columns pre does have are named"


def test_an_aggregation_key_that_is_not_a_column_name_fails():
    values = counts()
    result = check_cell_retention(
        cell_pre(values), pseudobulk(values), contract_for({**BOUNDS, "obs_aggregated_by": 7})
    )
    assert result.status is Status.FAIL
    assert result.details["reason"] == "aggregation_key_unusable"


def gated(results: Sequence[Any]) -> list[Any]:
    """Every check that judges against a number the contract supplies.

    `diff.orientation_plausible` judges against no number and is deliberately not contract-gated
    (stage 5; see its docstring): a precondition the user has to remember to switch on is the
    same silent pass the check exists to remove, and nothing a contract can say makes a
    transposed pair comparable. So "an absent key is `skipped`" is a statement about these five.
    """
    return [result for result in results if result.id != ORIENTATION]


def test_no_diff_section_skips_every_check_with_reasons():
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 200), contract_for(None))

    assert sorted(result.id for result in results) == sorted(DIFF_CHECK_IDS)
    assert all(result.status is Status.SKIPPED for result in gated(results))
    assert {result.details["reason"] for result in gated(results)} == {"section_absent"}
    assert status_of(results, ORIENTATION) is Status.PASS


def test_an_empty_diff_section_skips_each_check_by_key():
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 200), contract_for({}))

    assert all(result.status is Status.SKIPPED for result in gated(results))
    assert {result.details["reason"] for result in gated(results)} == {"key_absent"}
    assert status_of(results, ORIENTATION) is Status.PASS


@pytest.mark.parametrize(
    ("check", "key"),
    [
        (check_cell_retention, "min_cell_retention"),
        (check_gene_retention, "min_gene_retention"),
        (check_density, "max_density_drop"),
    ],
)
def test_a_bound_that_is_not_a_number_judges_nothing(check: Any, key: str):
    values = counts()
    result = check(cell_pre(values), qc_filter(values, 200), contract_for({**BOUNDS, key: "tight"}))

    assert result.status is Status.WARN
    assert result.details["reason"] == "threshold_unusable"


def test_protected_layers_that_is_not_a_list_judges_nothing():
    values = counts()
    result = check_protected_layers(
        cell_pre(values), cell_pre(values), contract_for({**BOUNDS, "protected_layers": "counts"})
    )
    assert result.status is Status.WARN
    assert result.details["reason"] == "protected_layers_unusable"


def test_an_empty_protected_layers_list_is_skipped():
    values = counts()
    result = check_protected_layers(
        cell_pre(values), cell_pre(values), contract_for({**BOUNDS, "protected_layers": []})
    )
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "nothing_declared"


def test_an_aggregation_column_with_no_values_leaves_retention_undefined():
    values = counts(20, 50)
    pre = build(values, donors=[None] * 20, layers={"counts": values})
    result = check_cell_retention(
        pre, pseudobulk(values), contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})
    )

    assert result.status is Status.WARN, "no denominator is neither a pass nor a fail"
    assert result.details["reason"] == "universe_empty"
    assert result.details["n_null_in_aggregation_column"] == 20


def test_an_empty_post_is_loss_and_never_reads_as_aggregation():
    values = counts(20, 50)
    pre = build(values, donors=[donor_of(i) for i in range(20)])
    empty = build(
        np.zeros((0, 50), dtype=np.float32), obs_names=[], var_names=[f"gene_{j}" for j in range(50)]
    )
    result = check_cell_retention(pre, empty, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["reason"] == "post_axis_empty"
    assert "aggregation" in result.message


def test_a_post_whose_gene_ids_all_differ_fails_without_inventing_a_reason():
    values = counts(20, 50)
    post = build(
        values, obs_names=[f"cell_{i}" for i in range(20)], var_names=[f"ENSG{j:05d}" for j in range(50)]
    )
    result = check_gene_retention(build(values), post, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["reason"] == "no_shared_var_ids"
    assert "obs_aggregated_by" not in result.message, "there is no aggregating key for genes"


# --- the same verdicts whatever the storage --------------------------------------------------


def test_every_check_agrees_between_a_backed_pair_and_an_in_memory_pair(tmp_path: Path):
    """The whole reason matrices go through the adapter: a backed `X` has almost no API."""
    values = counts()
    pre_mem, post_mem = cell_pre(values), qc_filter(values, 200)
    pre_path = write(pre_mem, tmp_path / "pre.h5ad")
    post_path = write(post_mem, tmp_path / "post.h5ad")
    contract = contract_for(BOUNDS)

    in_memory = run_diff_checks(pre_mem, post_mem, contract)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        backed_pre = anndata.read_h5ad(pre_path, backed="r")
        backed_post = anndata.read_h5ad(post_path, backed="r")
    try:
        assert view(backed_pre.X).is_backed, "the fixture must really be backed"
        backed = run_diff_checks(backed_pre, backed_post, contract)
    finally:
        backed_pre.file.close()
        backed_post.file.close()

    assert [(r.id, r.status) for r in backed] == [(r.id, r.status) for r in in_memory]
    for left, right in zip(backed, in_memory, strict=True):
        for field in ("retention", "density_pre", "density_post", "n_nonzero_pre", "n_nonzero_post"):
            if field in left.details or field in right.details:
                assert left.details.get(field) == right.details.get(field), (left.id, field)


def test_a_backed_pseudobulk_pair_agrees_too(tmp_path: Path):
    """The aggregation path reads whole matrices rather than a region; both must be backed-safe."""
    values = counts()
    pre_mem, post_mem = cell_pre(values), pseudobulk(values)
    contract = contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})
    pre_path = write(pre_mem, tmp_path / "pre.h5ad")
    post_path = write(post_mem, tmp_path / "post.h5ad")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        backed_pre = anndata.read_h5ad(pre_path, backed="r")
        backed_post = anndata.read_h5ad(post_path, backed="r")
    try:
        backed = run_diff_checks(backed_pre, backed_post, contract)
    finally:
        backed_pre.file.close()
        backed_post.file.close()

    assert [(r.id, r.status) for r in backed] == [
        (r.id, r.status) for r in run_diff_checks(pre_mem, post_mem, contract)
    ]


def test_a_sparse_pre_against_a_dense_post_gives_identical_verdicts():
    """Same values, two storage formats: every verdict and every number must match."""
    values = counts()
    kept = values[:200]
    contract = contract_for(BOUNDS)

    sparse_pair = run_diff_checks(
        build(values, donors=[donor_of(i) for i in range(N_OBS)], layers={"counts": values}),
        build(kept, obs_names=[f"cell_{i}" for i in range(200)], layers={"counts": kept}),
        contract,
    )
    mixed_pair = run_diff_checks(
        build(values, donors=[donor_of(i) for i in range(N_OBS)], layers={"counts": values}),
        build(kept, obs_names=[f"cell_{i}" for i in range(200)], layers={"counts": kept}, as_sparse=False),
        contract,
    )

    assert [(r.id, r.status) for r in mixed_pair] == [(r.id, r.status) for r in sparse_pair]
    assert (
        record(mixed_pair, DENSITY).details["density_post"]
        == record(sparse_pair, DENSITY).details["density_post"]
    )
    assert record(mixed_pair, PROTECTED_LAYERS).details["layers"][0]["max_row_sum_difference"] == 0.0


def test_a_csc_pre_is_read_the_same_way_as_a_csr_one():
    values = counts(60, 80)
    kept = values[:40]
    contract = contract_for(BOUNDS)
    csr_pre = build(values, layers={"counts": values})
    csc_pre = build(values, layers={"counts": values})
    csc_pre.X = sp.csc_matrix(values)
    post = build(kept, obs_names=[f"cell_{i}" for i in range(40)], layers={"counts": kept})

    with warnings.catch_warnings():
        warnings.simplefilter("error", sp.SparseEfficiencyWarning)
        from_csc = run_diff_checks(csc_pre, post, contract)

    assert [(r.id, r.status) for r in from_csc] == [
        (r.id, r.status) for r in run_diff_checks(csr_pre, post, contract)
    ]
    assert (
        record(from_csc, DENSITY).details["density_pre"]
        == record(run_diff_checks(csr_pre, post, contract), DENSITY).details["density_pre"]
    )


# --- order is the caller's ---------------------------------------------------------------------


def test_the_reversed_call_asks_the_reverse_question():
    """`diff post pre` is a different question; nothing reorders the arguments."""
    values = counts()
    pre, post = cell_pre(values), qc_filter(values, 200)
    contract = contract_for(BOUNDS)

    forward = run_diff_checks(pre, post, contract)
    reverse = run_diff_checks(post, pre, contract)

    assert record(forward, CELL_RETENTION).details["retention"] == pytest.approx(200 / 300, abs=1e-12)
    # The reverse direction retains all 200 of its universe, and finds 100 ids from nowhere.
    reversed_cells = record(reverse, CELL_RETENTION)
    assert reversed_cells.details["retention"] == 1.0
    assert reversed_cells.details["n_universe"] == 200
    assert reversed_cells.details["n_post_absent_from_universe"] == 100
    assert reversed_cells.status is Status.FAIL
    assert status_of(forward, CELL_RETENTION) is Status.PASS


# --- the runner and the independence of the checks --------------------------------------------


def test_each_check_gives_the_same_record_alone_as_in_the_runner():
    """G4: they are independent -- none needs another's result."""
    values = counts()
    pre, post = cell_pre(values), pseudobulk(values)
    contract = contract_for({**BOUNDS, "obs_aggregated_by": "donor_id"})

    together = run_diff_checks(pre, post, contract)
    alone = [
        check(pre, post, contract)
        for check in (
            check_cell_retention,
            check_gene_retention,
            check_protected_layers,
            check_density,
            check_counts_conserved,
            check_orientation_plausible,
        )
    ]
    assert sorted((r.id, r.status, r.message) for r in alone) == sorted(
        (r.id, r.status, r.message) for r in together
    )


def test_the_runner_refuses_a_check_that_reports_a_foreign_id():
    from scguard.checks import CheckRegistryError
    from scguard.results import CheckResult

    def rogue(pre: Any, post: Any, contract: Any) -> CheckResult:
        return CheckResult("diff.invented", Status.PASS, "", {})

    with pytest.raises(CheckRegistryError):
        run_diff_checks(build(counts(4, 4)), build(counts(4, 4)), contract_for(BOUNDS), checks=[rogue])


def test_the_runner_reports_every_registered_diff_id():
    values = counts(20, 50)
    results = run_diff_checks(build(values), build(values), contract_for(BOUNDS))
    assert sorted(result.id for result in results) == sorted(DIFF_CHECK_IDS)


# --- the CLI ------------------------------------------------------------------------------------


def run_cli(argv: list[str], capsys: pytest.CaptureFixture[str]) -> tuple[int, str, str]:
    code = main(argv)
    captured = capsys.readouterr()
    return code, captured.out, captured.err


@pytest.fixture
def written_pair(tmp_path: Path):
    """A pre/post pair on disk, plus a contract file. Returns `(pre, post, contract)` paths."""

    def _write(
        post: anndata.AnnData, diff: Mapping[str, Any] | None = None, *, values: np.ndarray | None = None
    ):
        values = counts() if values is None else values
        pre_path = write(cell_pre(values), tmp_path / "pre.h5ad")
        post_path = write(post, tmp_path / "post.h5ad")
        contract_path = tmp_path / "contract.yaml"
        body = {"version": 1, "diff": dict(BOUNDS if diff is None else diff)}
        contract_path.write_text(yaml.safe_dump(body, sort_keys=True), encoding="utf-8")
        return pre_path, post_path, contract_path

    return _write


def test_the_cli_exits_zero_on_a_clean_step(written_pair, capsys):
    values = counts()
    pre, post, contract = written_pair(qc_filter(values, 200), values=values)
    code, out, err = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert code == 0, err
    assert diff_summary_line(passed=5) in out
    assert "->" in out.splitlines()[0]


def test_the_cli_exits_one_and_names_the_key_on_an_unexplained_aggregation(written_pair, capsys):
    values = counts()
    pre, post, contract = written_pair(pseudobulk(values), values=values)
    code, out, _ = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert code == 1
    assert "obs_aggregated_by" in out
    assert "FAIL" in out


def test_the_cli_json_envelope_carries_a_record_for_every_diff_check(written_pair, capsys):
    import json

    values = counts()
    pre, post, contract = written_pair(
        pseudobulk(values), {**BOUNDS, "obs_aggregated_by": "donor_id"}, values=values
    )
    code, out, _ = run_cli(["diff", str(pre), str(post), "--contract", str(contract), "--json"], capsys)

    envelope = json.loads(out)
    assert code == envelope["exit_code"]
    assert [entry["id"] for entry in envelope["checks"]] == sorted(DIFF_CHECK_IDS)
    assert envelope["counts"]["warn"] == 1  # the density rise
    assert envelope["target"] == f"{pre} -> {post}"


def test_the_cli_promotes_the_density_rise_under_strict(written_pair, capsys):
    values = counts()
    pre, post, contract = written_pair(
        pseudobulk(values), {**BOUNDS, "obs_aggregated_by": "donor_id"}, values=values
    )
    code, out, _ = run_cli(["diff", str(pre), str(post), "--contract", str(contract), "--strict"], capsys)

    assert code == 1
    assert "warnings were promoted" in out


def test_the_cli_never_writes_to_either_file(written_pair, capsys):
    values = counts()
    pre, post, contract = written_pair(pseudobulk(values), values=values)
    before = {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in (pre, post)}

    run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in (pre, post)} == before


def test_the_cli_is_deterministic_across_two_runs(written_pair, capsys):
    values = counts()
    pre, post, contract = written_pair(qc_filter(values, 200), values=values)
    argv = ["diff", str(pre), str(post), "--contract", str(contract), "--json"]

    first = run_cli(argv, capsys)
    assert run_cli(argv, capsys) == first


def test_a_missing_post_file_exits_two(written_pair, tmp_path: Path, capsys):
    values = counts()
    pre, _post, contract = written_pair(qc_filter(values, 200), values=values)
    code, out, err = run_cli(
        ["diff", str(pre), str(tmp_path / "absent.h5ad"), "--contract", str(contract)], capsys
    )

    assert code == 2
    assert out == ""
    assert "absent.h5ad" in err


def test_diff_help_does_not_need_a_file(capsys):
    with pytest.raises(SystemExit) as excinfo:
        main(["diff", "--help"])
    assert excinfo.value.code == 0
    assert "PRE.H5AD" in capsys.readouterr().out


# --- diff.counts_conserved: the step nothing else judges -------------------------------------

AGG: dict[str, Any] = {**BOUNDS, "obs_aggregated_by": "donor_id"}


def grouped(rows: np.ndarray, *, groups: Sequence[str] | None = None) -> anndata.AnnData:
    """A post file whose rows are groups, from totals a test computed itself."""
    names = sorted({donor_of(i) for i in range(N_OBS)}) if groups is None else list(groups)
    return build(rows, obs_names=names, layers={"counts": rows})


def test_a_correct_pseudobulk_conserves_every_gene_total():
    values = counts()
    result = check_counts_conserved(cell_pre(values), pseudobulk(values), contract_for(AGG))

    assert result.status is Status.PASS, result.message
    assert result.details["n_cells_counted"] == N_OBS
    assert result.details["n_groups_matched"] == N_DONORS
    assert result.details["cells_per_group"] == pytest.approx(N_OBS / N_DONORS)
    entry = result.details["layers"][0]
    assert entry["n_genes_with_changed_sum"] == 0
    assert entry["total_pre"] == pytest.approx(entry["total_post"], rel=1e-12)


def test_a_mean_where_a_sum_was_meant_fails_conservation():
    """docs/plan.md's headline bug. Every other check in the tool reads this as correct."""
    values = counts()
    per_group = N_OBS / N_DONORS
    post = grouped(pseudobulk_values(values) / per_group)
    pre = cell_pre(values)

    conserved = check_counts_conserved(pre, post, contract_for(AGG))
    assert conserved.status is Status.FAIL
    entry = conserved.details["layers"][0]
    assert entry["reason"] == "counts_not_conserved"
    assert entry["n_genes_with_changed_sum"] == N_VARS
    assert entry["total_ratio"] == pytest.approx(1 / per_group, rel=1e-6)
    assert "mean where a sum was meant" in conserved.message

    # ... and the measured reason it is needed: nothing else moves.
    others = [
        check(pre, post, contract_for(AGG))
        for check in (check_cell_retention, check_gene_retention, check_protected_layers)
    ]
    assert [result.status for result in others] == [Status.PASS, Status.PASS, Status.SKIPPED]


def test_every_cell_counted_twice_fails_conservation():
    values = counts()
    result = check_counts_conserved(
        cell_pre(values), grouped(pseudobulk_values(values) * 2.0), contract_for(AGG)
    )

    assert result.status is Status.FAIL
    assert result.details["layers"][0]["total_ratio"] == pytest.approx(2.0, rel=1e-9)
    assert "counted 2 times" in result.message


def test_one_cell_left_out_of_its_group_fails_conservation():
    """The quietest of the four: one of 300 cells missing from one of ten groups."""
    values = counts()
    rows = pseudobulk_values(values)
    rows[0] -= values[0]  # cell_0 belongs to donor_0, which sorts first
    result = check_counts_conserved(cell_pre(values), grouped(rows), contract_for(AGG))

    assert result.status is Status.FAIL
    entry = result.details["layers"][0]
    assert 0 < entry["n_genes_with_changed_sum"] < N_VARS
    assert entry["max_column_sum_relative_difference"] > 1e-3


def test_a_nan_introduced_by_the_aggregation_fails_conservation():
    """A `nan` on one side only is a change, and is named as one."""
    values = counts()
    rows = pseudobulk_values(values).astype(np.float64)
    rows[0, 0] = np.nan
    result = check_counts_conserved(cell_pre(values), grouped(rows), contract_for(AGG))

    assert result.status is Status.FAIL
    entry = result.details["layers"][0]
    assert entry["n_genes_nan_in_one"] == 1
    assert entry["n_genes_nan_in_both"] == 0
    assert "NaN total on exactly one side" in result.message


def test_a_group_the_step_dropped_is_not_conservation_s_verdict():
    """Independence: a lost donor is `diff.cell_retention`'s business, and is judged once."""
    values = counts()
    names = sorted({donor_of(i) for i in range(N_OBS)})[:-1]
    post = grouped(pseudobulk_values(values, groups=names), groups=names)
    pre = cell_pre(values)

    conserved = check_counts_conserved(pre, post, contract_for(AGG))
    assert conserved.status is Status.PASS, conserved.message
    assert conserved.details["n_groups_matched"] == N_DONORS - 1
    assert conserved.details["n_cells_counted"] < N_OBS
    assert check_cell_retention(pre, post, contract_for(AGG)).details["retention"] == pytest.approx(0.9)


def test_cells_with_no_group_label_are_left_out_of_the_totals():
    values = counts(20, 50)
    donors = ["donor_0"] * 10 + [None] * 10
    pre = build(values, donors=donors, layers={"counts": values})
    rows = values[:10].sum(axis=0, keepdims=True)
    post = build(rows, obs_names=["donor_0"], layers={"counts": rows})

    result = check_counts_conserved(pre, post, contract_for(AGG))
    assert result.status is Status.PASS, result.message
    assert result.details["n_cells_counted"] == 10
    assert result.details["n_null_in_aggregation_column"] == 10


def test_conservation_skips_when_no_layer_is_declared():
    values = counts(20, 50)
    result = check_counts_conserved(
        cell_pre(values), pseudobulk(counts()), contract_for({**AGG, "protected_layers": []})
    )
    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "nothing_declared"


def test_conservation_warns_when_protected_layers_is_not_a_list():
    result = check_counts_conserved(
        cell_pre(counts()), pseudobulk(counts()), contract_for({**AGG, "protected_layers": "counts"})
    )
    assert result.status is Status.WARN
    assert result.details["reason"] == "protected_layers_unusable"


def test_conservation_warns_when_the_key_is_not_a_column():
    values = counts()
    result = check_counts_conserved(
        cell_pre(values), pseudobulk(values), contract_for({**BOUNDS, "obs_aggregated_by": "batch"})
    )
    assert result.status is Status.WARN
    assert result.details["reason"] == "aggregation_key_unusable"
    assert "'batch'" in result.message


def test_conservation_warns_when_no_post_id_matches_a_level():
    values = counts()
    post = grouped(pseudobulk_values(values), groups=[f"cluster_{i}" for i in range(N_DONORS)])
    result = check_counts_conserved(cell_pre(values), post, contract_for(AGG))

    assert result.status is Status.WARN
    assert result.details["reason"] == "no_matched_levels"
    assert result.details["n_groups_matched"] == 0


def test_conservation_skips_when_the_layer_is_absent_from_pre():
    values = counts()
    pre = cell_pre(values, with_counts=False)
    result = check_counts_conserved(pre, pseudobulk(values), contract_for(AGG))

    assert result.status is Status.SKIPPED
    assert result.details["reason"] == "layers_absent"
    assert result.details["layers"][0]["reason"] == "layer_absent_in_pre"


def test_conservation_warns_when_a_layer_passed_and_another_was_not_summed():
    values = counts()
    pre, post = cell_pre(values), pseudobulk(values)
    result = check_counts_conserved(
        pre, post, contract_for({**AGG, "protected_layers": ["counts", "spliced"]})
    )

    assert result.status is Status.WARN
    assert "spliced" in result.message


def test_the_mean_bug_exits_one_through_the_cli(written_pair, capsys):
    values = counts()
    post = grouped(pseudobulk_values(values) / (N_OBS / N_DONORS))
    pre, post_path, contract = written_pair(post, AGG, values=values)
    code, out, err = run_cli(["diff", str(pre), str(post_path), "--contract", str(contract)], capsys)

    assert code == 1, err
    assert "counts_conserved" in out
    assert diff_summary_line(failed=1, warned=1, passed=3) in out


# --- NaN, and the region a check cannot establish ---------------------------------------------


def test_a_nan_in_the_same_cell_of_both_files_is_not_a_change():
    """`integrity.no_nonfinite` under `scguard check` is where a NaN is a verdict, not here."""
    values = counts(20, 50).astype(np.float64)
    values[3, 4] = np.nan
    result = check_protected_layers(
        build(values, layers={"counts": values}),
        build(values, layers={"counts": values}),
        contract_for(BOUNDS),
    )
    entry = result.details["layers"][0]

    assert result.status is Status.PASS, result.message
    assert entry["n_rows_nan_in_both"] == 1
    assert entry["n_rows_nan_in_one"] == 0
    # The reported maximum covers the comparable entries only, so it can never read `nan` beside
    # "nothing changed" -- the self-contradiction this pins against.
    assert entry["max_row_sum_difference"] == 0.0
    assert entry["max_column_sum_difference"] == 0.0


def test_a_nan_on_one_side_only_is_a_change():
    values = counts(20, 50).astype(np.float64)
    damaged = values.copy()
    damaged[3, 4] = np.nan
    result = check_protected_layers(
        build(values, layers={"counts": values}),
        build(damaged, layers={"counts": damaged}),
        contract_for(BOUNDS),
    )
    entry = result.details["layers"][0]

    assert result.status is Status.FAIL
    assert entry["n_rows_nan_in_one"] == 1
    assert entry["n_rows_nan_in_both"] == 0


def test_density_warns_rather_than_passing_when_no_id_is_shared():
    """A density over two different regions is not a comparison, so neither verdict is earned."""
    values = counts(20, 50)
    pre = build(values, obs_names=[f"cell_{i}" for i in range(20)])
    post = build(values, obs_names=[f"other_{i}" for i in range(20)])
    result = check_density(pre, post, contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.details["reason"] == "region_not_comparable"
    assert result.details["region_reason"] == "intersection_empty"
    assert result.details["density_pre"] == result.details["density_post"]
    assert "not comparable" in result.message


def test_density_warns_when_x_cannot_be_read():
    values = counts(20, 50)
    pre = build(values)
    post = build(values)
    post.X = None
    result = check_density(pre, post, contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.details["reason"] == "matrix_unreadable"
    assert "X is absent" in result.message


def test_an_unreadable_layer_warns_and_is_named():
    """anndata itself refuses a layer `scguard.matrix` cannot read, so the branch is unit-tested.

    Assigning a LIL layer raises `ValueError: Only CSR and CSC matrices are supported` and a 3-D
    array is refused too, which is why this uses a stand-in rather than a written file: the
    branch exists for a file some other writer produced, and must not crash when it arrives.
    """

    class _Stub:
        def __init__(self) -> None:
            self.obs_names = [f"cell_{i}" for i in range(2)]
            self.var_names = [f"gene_{j}" for j in range(2)]
            self.layers = {"counts": np.zeros((2, 2, 2))}

    stub = _Stub()
    result = check_protected_layers(stub, stub, contract_for(BOUNDS))
    entry = result.details["layers"][0]

    assert result.status is Status.WARN
    assert entry["reason"] == "layer_unreadable"
    assert "dimensions" in entry["error"]


def test_a_backed_file_materialises_its_layers():
    """Measured, and relied on: in backed mode only `X` is backed, layers come back as CSR.

    Pinned because `diff.protected_layers` reads layers and would otherwise have an untested
    backed path; if a later anndata backs them too, this test is where that shows up.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        path = write(cell_pre(counts(20, 50)), Path(directory) / "pre.h5ad")
        backed = anndata.read_h5ad(path, backed="r")
        try:
            assert view(backed.X).is_backed, "the fixture must really be backed"
            assert sp.issparse(backed.layers["counts"]), "a backed layer is a real sparse matrix"
            assert not view(backed.layers["counts"]).is_backed
        finally:
            backed.file.close()


# --- conservation per group: the bug a pooled comparison cannot see ---------------------------

#: Deliberately uneven. Rolling the group totals of six *equal* groups drawn from one
#: distribution produces a file that a correct pipeline could plausibly have produced, and a
#: fixture an honest pipeline can satisfy is not a test of a mis-assignment. Uneven sizes make
#: each group's total unmistakably its own: 25 cells cannot sum to 13 cells' total.
UNEVEN_GROUPS: tuple[int, ...] = (25, 13, 13, 13, 13, 13)
N_UNEVEN_OBS = sum(UNEVEN_GROUPS)  # 90
N_UNEVEN_VARS = 40


def uneven_labels() -> list[str]:
    """One group label per cell: `donor_A` 25 times, then five groups of 13."""
    labels: list[str] = []
    for index, size in enumerate(UNEVEN_GROUPS):
        labels.extend([f"donor_{chr(ord('A') + index)}"] * size)
    return labels


def uneven_pre(values: np.ndarray, *, as_sparse: bool = True) -> anndata.AnnData:
    """The pre file: 90 cells in six groups of uneven size, with a `counts` layer."""
    return build(values, donors=uneven_labels(), layers={"counts": values}, as_sparse=as_sparse)


def uneven_totals(values: np.ndarray) -> tuple[list[str], np.ndarray]:
    """Each group's honest per-gene total, row-ordered by sorted label, as a post file is."""
    labels = uneven_labels()
    names = sorted(set(labels))
    rows = np.zeros((len(names), values.shape[1]), dtype=np.float32)
    for position, name in enumerate(names):
        rows[position] = values[np.array([label == name for label in labels])].sum(axis=0)
    return names, rows


def uneven_post(rows: np.ndarray, names: Sequence[str], *, as_sparse: bool = True) -> anndata.AnnData:
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*not unique.*", category=UserWarning)
        return build(rows, obs_names=list(names), layers={"counts": rows}, as_sparse=as_sparse)


def rolled(rows: np.ndarray) -> np.ndarray:
    """The whole bug in one line: the right totals, each on the next group's row.

    `groupby(...).sum()` returns levels sorted while `obs_names` came from `unique()`, which is
    first-seen order; assigning one to the other rotates the rows and raises nothing.
    """
    return np.roll(rows, 1, axis=0)


def test_a_permuted_pseudobulk_fails_though_every_pooled_total_is_right():
    """The defect this stage fixed: pooled totals are identical, and the file is still wrong."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    pre = uneven_pre(values)
    contract = contract_for(AGG)

    # What the pooled comparison had to work with: the two post files agree gene for gene.
    assert np.array_equal(rows.sum(axis=0), rolled(rows).sum(axis=0))

    honest = check_counts_conserved(pre, uneven_post(rows, names), contract)
    assert honest.status is Status.PASS, honest.message

    result = check_counts_conserved(pre, uneven_post(rolled(rows), names), contract)
    assert result.status is Status.FAIL, result.message
    entry = result.details["layers"][0]
    assert entry["n_groups_compared"] == len(UNEVEN_GROUPS)
    assert entry["n_groups_with_changed_sum"] == len(UNEVEN_GROUPS)
    assert entry["n_genes_with_changed_pooled_sum"] == 0, "pooled totals agree -- that is the bug"
    assert entry["total_ratio"] == pytest.approx(1.0)
    assert result.message != honest.message, "the two reports were byte-identical before this fix"


def test_the_permutation_report_names_the_groups_and_the_mis_assignment():
    """A verdict a person can act on: which groups, and what the signature means."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    result = check_counts_conserved(uneven_pre(values), uneven_post(rolled(rows), names), contract_for(AGG))
    entry = result.details["layers"][0]

    assert entry["groups_with_changed_sum"] == names[:5], "named, and capped at MAX_NAMED_VALUES"
    assert "donor_A" in result.message
    assert "(+1 more)" in result.message
    assert "6 of 6 group(s)" in result.message
    assert "wrong group label" in result.message
    assert "summed in one order and labelled in another" in result.message


def test_only_the_groups_that_moved_are_named():
    """One swapped pair is two groups, not six: the count is measured, not assumed."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    swapped = rows.copy()
    swapped[[1, 2]] = swapped[[2, 1]]

    result = check_counts_conserved(uneven_pre(values), uneven_post(swapped, names), contract_for(AGG))
    entry = result.details["layers"][0]

    assert result.status is Status.FAIL
    assert entry["n_groups_with_changed_sum"] == 2
    assert entry["groups_with_changed_sum"] == ["donor_B", "donor_C"]
    assert entry["n_genes_with_changed_pooled_sum"] == 0


def test_a_single_group_has_nothing_to_permute_and_still_passes():
    """The degenerate case the per-group comparison must not break: one group, one row."""
    values = counts(20, 50, seed=1)
    rows = values.sum(axis=0, keepdims=True)
    pre = build(values, donors=["donor_A"] * 20, layers={"counts": values})
    post = build(rows, obs_names=["donor_A"], layers={"counts": rows})

    result = check_counts_conserved(pre, post, contract_for(AGG))
    assert result.status is Status.PASS, result.message
    assert result.details["layers"][0]["n_groups_compared"] == 1


def test_a_mean_where_a_sum_was_meant_is_still_diagnosed_per_group():
    """The damage cases must survive the rewrite, diagnosis and all."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    labels, names = uneven_labels(), sorted(set(uneven_labels()))
    means = np.zeros((len(names), N_UNEVEN_VARS), dtype=np.float32)
    for position, name in enumerate(names):
        means[position] = values[np.array([label == name for label in labels])].mean(axis=0)

    result = check_counts_conserved(uneven_pre(values), uneven_post(means, names), contract_for(AGG))
    entry = result.details["layers"][0]

    assert result.status is Status.FAIL
    assert entry["n_groups_with_changed_sum"] == len(UNEVEN_GROUPS)
    assert entry["n_genes_with_changed_pooled_sum"] > 0, "a mean moves the pool as well"
    assert "mean where a sum was meant" in result.message


def test_a_doubled_group_is_still_diagnosed_as_a_double_count():
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)

    result = check_counts_conserved(uneven_pre(values), uneven_post(rows * 2, names), contract_for(AGG))
    entry = result.details["layers"][0]

    assert result.status is Status.FAIL
    assert entry["total_ratio"] == pytest.approx(2.0)
    assert "counted 2 times" in result.message
    assert entry["n_genes_with_changed_pooled_sum"] > 0


def test_a_group_whose_rows_span_several_chunks_still_sums_to_one_total(monkeypatch):
    """The accumulator's own failure mode: a group's rows arriving in more than one block.

    The chunk size is a pure function of shape and dtype, so a 90 x 40 fixture is a single chunk
    at the shipped 64 MiB target and the scatter would never be exercised across a boundary. The
    target is lowered rather than the fixture grown to 200k genes, and the numbers are compared
    against the single-chunk reading: chunking must not change a verdict or a total.
    """
    import scguard.matrix as matrix_module

    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    pre, honest, broken = uneven_pre(values), uneven_post(rows, names), uneven_post(rolled(rows), names)
    one_chunk = check_counts_conserved(pre, honest, contract_for(AGG))
    one_chunk_broken = check_counts_conserved(pre, broken, contract_for(AGG))

    monkeypatch.setattr(matrix_module, "CHUNK_TARGET_BYTES", 7 * N_UNEVEN_VARS * 4)
    assert view(pre.layers["counts"]).n_chunks > 1, "the fixture must really be chunked"

    chunked = check_counts_conserved(pre, honest, contract_for(AGG))
    chunked_broken = check_counts_conserved(pre, broken, contract_for(AGG))

    assert chunked.status is Status.PASS, chunked.message
    assert chunked_broken.status is Status.FAIL
    assert chunked.message == one_chunk.message
    assert chunked_broken.message == one_chunk_broken.message
    assert chunked.details["layers"][0]["total_pre"] == one_chunk.details["layers"][0]["total_pre"]


@pytest.mark.parametrize("as_sparse", [True, False], ids=["sparse", "dense"])
def test_the_per_group_verdict_is_the_same_dense_backed_or_in_memory(tmp_path: Path, as_sparse: bool):
    """Everything goes through the adapter, so every storage must give the same report."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    contract = contract_for(AGG)

    for label, post_values in (("honest", rows), ("rolled", rolled(rows))):
        pre = uneven_pre(values, as_sparse=as_sparse)
        post = uneven_post(post_values, names, as_sparse=as_sparse)
        in_memory = check_counts_conserved(pre, post, contract)

        pre_path = write(pre, tmp_path / f"pre_{label}_{as_sparse}.h5ad")
        post_path = write(post, tmp_path / f"post_{label}_{as_sparse}.h5ad")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            backed_pre = anndata.read_h5ad(pre_path, backed="r")
            backed_post = anndata.read_h5ad(post_path, backed="r")
        try:
            assert view(backed_pre.X).is_backed, "the fixture must really be backed"
            backed = check_counts_conserved(backed_pre, backed_post, contract)
        finally:
            backed_pre.file.close()
            backed_post.file.close()

        assert backed.status is in_memory.status, label
        assert backed.message == in_memory.message, label
        assert backed.details["layers"] == in_memory.details["layers"], label
        assert in_memory.status is (Status.PASS if label == "honest" else Status.FAIL), label


def test_the_permutation_fails_through_the_real_cli_and_the_honest_sum_passes(tmp_path: Path, capsys):
    """End to end, on files, at the exit codes a CI job reads."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)
    pre = write(uneven_pre(values), tmp_path / "pre.h5ad")
    good = write(uneven_post(rows, names), tmp_path / "good.h5ad")
    bad = write(uneven_post(rolled(rows), names), tmp_path / "bad.h5ad")
    contract = tmp_path / "contract.yaml"
    contract.write_text(yaml.safe_dump({"version": 1, "diff": dict(AGG)}, sort_keys=True), encoding="utf-8")

    good_code, good_out, good_err = run_cli(
        ["diff", str(pre), str(good), "--contract", str(contract)], capsys
    )
    bad_code, bad_out, _ = run_cli(["diff", str(pre), str(bad), "--contract", str(contract)], capsys)

    assert good_code == 0, good_err
    assert bad_code == 1, bad_out
    assert "donor_A" in bad_out
    assert good_out != bad_out, "the pooled comparison printed the same report for both"


# --- a group with two rows in post is not a verdict -------------------------------------------


def duplicated_post(values: np.ndarray) -> tuple[anndata.AnnData, list[str]]:
    """A post file carrying `donor_A` twice -- what a concatenated or re-run step produces."""
    names, rows = uneven_totals(values)
    return uneven_post(np.vstack([rows, rows[0]]), [*names, "donor_A"]), names


def test_a_duplicated_group_row_warns_and_names_the_label():
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    post, _ = duplicated_post(values)

    result = check_counts_conserved(uneven_pre(values), post, contract_for(AGG))

    assert result.status is Status.WARN, result.message
    assert result.details["reason"] == "post_group_rows_duplicated"
    assert result.details["post_groups_repeated"] == ["donor_A"]
    assert result.details["n_post_obs"] == 7
    assert result.details["n_post_obs_distinct"] == 6
    assert "donor_A" in result.message
    assert "no conservation verdict could be measured" in result.message


def test_a_duplicated_group_row_stops_cell_retention_from_reading_green():
    """Retention has carried `n_post` beside `n_post_distinct` all along with nothing comparing
    them: 6 of 6 groups "retained" while a seventh row inflates every total."""
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    post, _ = duplicated_post(values)

    result = check_cell_retention(uneven_pre(values), post, contract_for(AGG))

    assert result.status is Status.WARN, result.message
    assert result.details["reason"] == "post_ids_duplicated"
    assert result.details["post_ids_repeated"] == ["donor_A"]
    assert result.details["n_post_distinct"] < result.details["n_post"]
    assert "appear more than once" in result.message


def test_distinct_post_ids_still_pass_retention_without_a_duplicate_clause():
    values = counts(N_UNEVEN_OBS, N_UNEVEN_VARS, seed=4)
    names, rows = uneven_totals(values)

    result = check_cell_retention(uneven_pre(values), uneven_post(rows, names), contract_for(AGG))

    assert result.status is Status.PASS, result.message
    assert "more than once" not in result.message


# --- what a person reads: codes translated, axes named ----------------------------------------


def test_every_layer_reason_code_has_a_phrase():
    """`reason` stays a stable code in `details`; a message must never print one raw."""
    from scguard.checks.diff import _LAYER_REASON_PHRASE, _layer_phrase

    assert set(_LAYER_REASON_PHRASE) == {
        "layer_absent_in_pre",
        "layer_absent_in_post",
        "layer_unreadable",
        "not_comparable_under_aggregation",
        "no_shared_ids",
        "unchanged",
        "values_changed",
        "conserved",
        "counts_not_conserved",
    }
    assert all("_" not in phrase for phrase in _LAYER_REASON_PHRASE.values())
    # An id this check does not yet know is spelled out, never printed as a code and never a crash.
    assert _layer_phrase("some_later_reason") == "some later reason"


def test_a_reason_code_never_reaches_a_layer_message():
    values = counts(60, 40, seed=2)
    pre = build(values, donors=uneven_labels()[:60], layers={"counts": values})
    changed = np.log1p(values)
    post = build(changed, donors=uneven_labels()[:60], layers={"counts": changed})

    result = check_protected_layers(pre, post, contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert "values_changed" not in result.message
    assert "changed in value" in result.message
    assert result.details["layers"][0]["reason"] == "values_changed", "the code itself is unchanged"


def test_an_aggregation_key_found_on_the_var_axis_says_the_axes_may_be_swapped():
    """Convention C in the wild: genes x cells puts the cell metadata in `var`, and the contract
    then names a column that exists -- on the other axis."""
    values = counts(20, 50, seed=3)
    pre = build(values, layers={"counts": values})
    pre.var["donor_id"] = pd.Series(["donor_A"] * 50, index=pre.var_names)
    rows = values.sum(axis=0, keepdims=True)
    post = build(rows, obs_names=["donor_A"], layers={"counts": rows})

    result = check_cell_retention(pre, post, contract_for(AGG))
    assert result.status is Status.FAIL
    assert result.details["aggregation_column_in_var"] is True
    assert "other way round" in result.message
    assert "integrity.orientation_plausible" in result.message

    # Absent from both axes: the plain contract complaint, with no axis guess attached to it.
    plain = check_cell_retention(build(values, layers={"counts": values}), post, contract_for(AGG))
    assert plain.status is Status.FAIL
    assert plain.details["aggregation_column_in_var"] is False
    assert "other way round" not in plain.message


def test_the_matrices_are_walked_once_whatever_the_number_of_groups(monkeypatch):
    """The design constraint, pinned: per-group sums must not cost a pass per group.

    A loop calling the region reader once per group reads a backed file once per group, and a
    cohort of a thousand samples would read it a thousand times. Counted at the adapter, because
    that is the only place a matrix is read, and counted by *shape*: a walk over the whole matrix
    is a walk over the file, while the extra walks are each over one chunk's rows for one group --
    a piece already in memory, materialised by the slice, never read again from disk.
    """
    import scguard.matrix as matrix_module

    walks: list[tuple[int, int]] = []
    original = matrix_module.MatrixView.row_chunks

    def counting(self: Any, *args: Any, **kwargs: Any) -> Any:
        walks.append(tuple(int(side) for side in self.shape))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(matrix_module.MatrixView, "row_chunks", counting)

    def whole_matrix_passes(n_groups: int) -> int:
        n_cells = n_groups * 2
        values = counts(n_cells, 20, seed=5)
        labels = [f"donor_{index // 2}" for index in range(n_cells)]
        names = sorted(set(labels))
        rows = np.zeros((len(names), 20), dtype=np.float32)
        for position, name in enumerate(names):
            rows[position] = values[np.array([label == name for label in labels])].sum(axis=0)
        pre = build(values, donors=labels, layers={"counts": values})
        post = build(rows, obs_names=names, layers={"counts": rows})
        walks.clear()
        result = check_counts_conserved(pre, post, contract_for(AGG))
        assert result.status is Status.PASS, result.message
        whole = {(n_cells, 20), (n_groups, 20)}
        return sum(1 for shape in walks if shape in whole)

    few, many = whole_matrix_passes(5), whole_matrix_passes(50)
    assert few == many == 2, (few, many)  # pre and post, once each, at both sizes


def mixed_sizes_pre(sizes: Sequence[int], seed: int = 6) -> tuple[anndata.AnnData, list[str], np.ndarray]:
    """A pre file with the given group sizes in order, plus its labels and values."""
    labels: list[str] = []
    for index, size in enumerate(sizes):
        labels.extend([f"donor_{chr(ord('A') + index)}"] * size)
    values = counts(len(labels), 20, seed=seed)
    return build(values, donors=labels, layers={"counts": values}), labels, values


def group_rows(values: np.ndarray, labels: Sequence[str], reduce: str) -> tuple[list[str], np.ndarray]:
    names = sorted(set(labels))
    rows = np.zeros((len(names), values.shape[1]), dtype=np.float32)
    for position, name in enumerate(names):
        block = values[np.array([label == name for label in labels])]
        rows[position] = block.mean(axis=0) if reduce == "mean" else block.sum(axis=0)
    return names, rows


def test_a_one_cell_group_does_not_silence_the_mean_for_sum_diagnosis():
    """A group of one cannot answer the question -- its mean is its sum -- so it must not count
    as evidence against. Counted in the denominator it silenced the diagnosis on a real
    mean-for-sum file, which the old average-group-size heuristic did name."""
    pre, labels, values = mixed_sizes_pre((1, 10, 10, 10))
    names, means = group_rows(values, labels, "mean")

    result = check_counts_conserved(pre, uneven_post(means, names), contract_for(AGG))
    entry = result.details["layers"][0]

    assert result.status is Status.FAIL
    assert entry["n_groups_compared"] == 4
    assert entry["n_groups_sized_for_a_mean"] == 3, "the singleton is left out of both sides"
    assert entry["n_groups_like_a_mean"] == 3
    assert "mean where a sum was meant" in result.message
    assert "more than one cell" in result.message


def test_a_group_that_is_a_mean_and_one_that_is_not_is_not_called_a_mean():
    """Strictness kept: *every* group of more than one cell must look like a mean."""
    pre, labels, values = mixed_sizes_pre((5, 10, 10))
    names, rows = group_rows(values, labels, "sum")
    mixed = rows.copy()
    mixed[0] = values[: labels.index("donor_B")].mean(axis=0)

    result = check_counts_conserved(pre, uneven_post(mixed, names), contract_for(AGG))

    assert result.status is Status.FAIL
    assert result.details["layers"][0]["n_groups_like_a_mean"] == 1
    assert "mean where a sum was meant" not in result.message
    assert "donor_A" in result.message


def test_the_nan_counts_are_per_group_and_no_longer_partition_the_genes():
    """Pinned because `details` is pinnable: each count is now "NaN that way in at least one
    group", so one gene can be in both and their sum can exceed the genes compared."""
    pre, labels, values = mixed_sizes_pre((3, 3, 3))
    names, rows = group_rows(values, labels, "sum")
    broken = rows.copy()
    broken[0, 0] = np.nan  # gene_0 NaN on one side in donor_A
    broken[1, 0] = np.nan  # and on both sides in donor_B
    pre_values = values.copy()
    pre_values[labels.index("donor_B"), 0] = np.nan
    pre = build(pre_values, donors=labels, layers={"counts": pre_values})

    entry = check_counts_conserved(pre, uneven_post(broken, names), contract_for(AGG)).details["layers"][0]

    assert entry["n_genes_nan_in_one"] == 1
    assert entry["n_genes_nan_in_both"] == 1
    assert entry["n_genes_nan_in_one"] + entry["n_genes_nan_in_both"] > 1, "not a partition"


def test_a_duplicated_gene_id_warns_about_genes_and_not_about_rows():
    """`_check_retention` serves both axes; the message must not call a column a row."""
    values = counts(20, 6, seed=7)
    pre = build(values, layers={"counts": values})
    repeats = [0, 1, 2, 3, 4, 4]
    with warnings.catch_warnings():  # anndata says so at construction; the file is the point
        warnings.filterwarnings("ignore", message=".*not unique.*", category=UserWarning)
        post = build(values[:, repeats], var_names=[f"gene_{j}" for j in repeats])

    result = check_gene_retention(pre, post, contract_for(BOUNDS))

    assert result.status is Status.WARN, result.message
    assert result.details["post_ids_repeated"] == ["gene_4"]
    assert "6 gene(s) under 5 distinct id(s)" in result.message
    assert "row(s)" not in result.message


# --- diff.orientation_plausible: the precondition the other five rest on ----------------------
#
# docs/plan.md, "convention C": anndata writes a genes-by-cells file without a murmur, and on a
# consistently transposed *pair* every other check here measures the wrong axis against the wrong
# bound and comes back green. These tests reproduce that pair and hold the new verdict to it.


def transposed(adata: anndata.AnnData) -> anndata.AnnData:
    """`adata.T` -- a genes x cells file, which anndata writes without complaining."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
        return adata.T.copy()


def cryptic(n_obs: int = 6, n_vars: int = 5) -> anndata.AnnData:
    """A file whose axes name nothing this can read: `r0 ... c4`, no annotation columns."""
    values = counts(n_obs, n_vars, seed=5)
    return build(
        values,
        obs_names=[f"r{i}" for i in range(n_obs)],
        var_names=[f"c{j}" for j in range(n_vars)],
        layers={"counts": values},
    )


def test_a_consistently_transposed_pair_no_longer_comes_back_green():
    """The headline case of the whole audit, and the proof the old behaviour is gone.

    A step that really lost two thirds of its cells, stored genes x cells on both sides. The run
    used to exit 0 on it with four confident greens.

    Which of those numbers were wrong, exactly -- the module docstring makes this claim, so a test
    is where it is kept honest: the two *retention* numbers swapped axes, the real 0.3333 cell
    retention arriving as a gene retention against the ten-times-lower gene floor and the gene
    axis arriving as a cell retention of 1.0000. Both now `warn`, keeping the number they
    measured (stage 5c). `density` and `protected_layers` are invariant under a consistent
    transposition -- both intersect the two axes and compare the same entries either way round --
    so their greens here are *true* statements and stay `pass`, asserted as such below.
    `counts_conserved` stands down for want of a key.
    """
    values = counts()
    pre, post = transposed(cell_pre(values)), transposed(qc_filter(values, 100))
    results = run_diff_checks(pre, post, contract_for(BOUNDS))

    # The two axis-dependent numbers are unchanged; what went is the entitlement to their names.
    assert status_of(results, CELL_RETENTION) is Status.WARN
    assert record(results, CELL_RETENTION).details["retention"] == 1.0
    assert record(results, CELL_RETENTION).details["reason"] == "orientation_unestablished"
    assert record(results, CELL_RETENTION).details["orientation_reason"] == "both_transposed"
    assert "1.0000" in record(results, CELL_RETENTION).message
    assert status_of(results, GENE_RETENTION) is Status.WARN
    assert record(results, GENE_RETENTION).details["retention"] == pytest.approx(1 / 3, abs=1e-9)
    assert record(results, GENE_RETENTION).details["reason"] == "orientation_unestablished"
    # True greens, not lucky ones: the same numbers the upright run reports.
    assert status_of(results, PROTECTED_LAYERS) is Status.PASS
    assert status_of(results, DENSITY) is Status.PASS
    assert record(results, DENSITY).details["density_pre"] == pytest.approx(0.2739, abs=5e-5)
    assert status_of(results, COUNTS_CONSERVED) is Status.SKIPPED

    # And what is no longer green.
    orientation = record(results, ORIENTATION)
    assert orientation.status is Status.FAIL
    assert orientation.details["reason"] == "both_transposed"
    assert orientation.message.startswith("neither file reads as stored cells x genes")
    assert orientation.details["pre"]["reason"] == "axes_swapped"
    assert orientation.details["post"]["reason"] == "axes_swapped"
    assert "genes x cells" in orientation.message
    assert "adata.T" in orientation.message
    assert "scguard check" in orientation.message


def test_the_same_pair_the_right_way_up_fails_the_check_it_should_fail():
    """The control: upright, the step's real damage lands on the check written for it."""
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 100), contract_for(BOUNDS))

    assert status_of(results, ORIENTATION) is Status.PASS
    assert record(results, ORIENTATION).details["reason"] == "both_cells_x_genes"
    assert status_of(results, CELL_RETENTION) is Status.FAIL
    assert record(results, CELL_RETENTION).details["retention"] == pytest.approx(1 / 3, abs=1e-9)


@pytest.mark.parametrize(
    ("side", "reason"),
    [("pre", "pre_transposed"), ("post", "post_transposed")],
)
def test_one_sided_transposition_fails_and_names_the_side(side: str, reason: str):
    """Either way round. Retention would fail here too, but about the contract key, which is the
    wrong cause named with confidence -- the thing docs/plan.md calls the quietest of the lot."""
    values = counts()
    pre, post = cell_pre(values), qc_filter(values, 100)
    if side == "pre":
        pre = transposed(pre)
    else:
        post = transposed(post)

    result = check_orientation_plausible(pre, post, contract_for(BOUNDS))
    assert result.status is Status.FAIL
    assert result.details["reason"] == reason
    assert f"the {side} file does not read as stored cells x genes" in result.message
    assert result.details[side]["reason"] == "axes_swapped"
    other = "post" if side == "pre" else "pre"
    assert result.details[other]["reason"] == "cells_x_genes"


def test_a_pair_whose_orientation_cannot_be_read_warns_and_never_passes():
    """Matches `integrity.orientation_plausible`: no evidence is `warn`, never `pass`. A pair is
    not grounds to soften it -- two unreadable files are two unestablished preconditions."""
    result = check_orientation_plausible(cryptic(), cryptic(), contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.status is not Status.PASS
    assert result.details["reason"] == "both_unestablished"
    assert "not a pass" in result.message
    # The advice fits the verdict: nothing established that an unreadable file is transposed.
    assert "adata.T" not in result.message


def test_one_unreadable_side_is_enough_to_withhold_the_pass():
    values = counts()
    result = check_orientation_plausible(cell_pre(values), cryptic(), contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.details["reason"] == "post_unestablished"
    assert result.details["pre"]["reason"] == "cells_x_genes"


def test_a_transposed_side_outweighs_an_unreadable_one():
    """The verdict is the worse of the two: a comparison is no more trustworthy than its worst
    side, and `fail` is worse than `warn`."""
    values = counts()
    result = check_orientation_plausible(transposed(cell_pre(values)), cryptic(), contract_for(BOUNDS))

    assert result.status is Status.FAIL
    assert result.details["reason"] == "pre_transposed"


def test_the_check_is_not_gated_by_the_contract():
    """The one check here that always reports. Its docstring argues the case; this pins it."""
    values = counts()
    pre, post = transposed(cell_pre(values)), transposed(qc_filter(values, 100))

    verdicts = [
        check_orientation_plausible(pre, post, contract)
        for contract in (contract_for(None), contract_for({}), contract_for(BOUNDS), contract_for(AGG))
    ]
    assert {result.status for result in verdicts} == {Status.FAIL}
    assert len({result.message for result in verdicts}) == 1


def test_the_verdict_comes_from_integrity_and_not_a_second_heuristic():
    """One question, one answer. If this ever disagrees, there are two orientation heuristics in
    the tool -- which is the bug class the whole package exists to catch, committed by itself."""
    values = counts()
    for pre, post in (
        (cell_pre(values), qc_filter(values, 100)),
        (transposed(cell_pre(values)), transposed(qc_filter(values, 100))),
        (cryptic(), cell_pre(values)),
    ):
        result = check_orientation_plausible(pre, post, contract_for(BOUNDS))
        for name, adata in (("pre", pre), ("post", post)):
            reading = integrity.read_orientation(adata)
            assert result.details[name]["reason"] == reading.reason
            assert result.details[name]["status"] is reading.status


def test_every_orientation_reason_has_a_phrase():
    """No raw reason code ever reaches a user's message -- the same rule as the layer codes."""
    from scguard.checks.diff import _SIDE_PHRASE

    reasons = {reason for _, reason in integrity._ORIENTATION_TABLE.values()} | {"internal_error"}
    assert reasons <= set(_SIDE_PHRASE)
    assert set(_SIDE_PHRASE) == reasons


class NoMatrix:
    """A stand-in whose `X` raises on any access.

    Not an `AnnData` with a booby-trapped `_X`: anndata 0.14 does not keep the matrix there, so
    that version of this test passed without ever arming the trap. A plain object is honest.
    """

    def __init__(self, good: anndata.AnnData) -> None:
        self.obs, self.var = good.obs, good.var
        self.obs_names, self.var_names = good.obs_names, good.var_names
        self.shape = good.shape

    @property
    def X(self) -> Any:
        raise AssertionError("diff.orientation_plausible touched the matrix")

    @property
    def layers(self) -> Any:
        raise AssertionError("diff.orientation_plausible touched the layers")


def test_the_check_reads_no_matrix():
    """A pair whose matrix raises on any access still gets a verdict.

    Labels and column names only, so this costs the same on a 2-million-cell file as on a
    fixture -- which is half the argument for running it on every pair rather than on request.
    """
    good = build(counts(4, 3))

    assert (
        check_orientation_plausible(NoMatrix(good), NoMatrix(good), contract_for(BOUNDS)).status
        is Status.PASS
    )


class Unreadable:
    """A stand-in for a file whose labels raise -- a corrupt index, a half-written axis."""

    def __init__(self, good: anndata.AnnData) -> None:
        self.obs, self.var, self.var_names = good.obs, good.var, good.var_names
        self.shape = good.shape

    @property
    def obs_names(self) -> Any:
        raise RuntimeError("obs index is unreadable")


def test_an_axis_that_raises_becomes_a_warn_record_and_not_a_crash():
    """A check that returns nothing reads as green, so a raising index still yields a record --
    and it yields the same one `integrity.orientation_plausible` yields for the same file."""
    good = build(counts(4, 3))

    result = check_orientation_plausible(Unreadable(good), good, contract_for(BOUNDS))

    assert result.status is Status.WARN
    assert result.details["reason"] == "pre_unestablished"
    assert result.details["pre"]["reason"] == "internal_error"
    assert "obs index is unreadable" in result.message
    assert "RuntimeError" in result.message


def test_the_transposed_pair_fails_through_the_real_cli(tmp_path: Path, capsys):
    """End to end on files, with the exit code recorded: the run used to exit 0 on this pair."""
    values = counts()
    pre = write(transposed(cell_pre(values)), tmp_path / "pre.h5ad")
    post = write(transposed(qc_filter(values, 100)), tmp_path / "post.h5ad")
    contract = tmp_path / "contract.yaml"
    contract.write_text(yaml.safe_dump({"version": 1, "diff": dict(BOUNDS)}, sort_keys=True), "utf-8")

    code, out, err = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert code == 1, err
    assert "FAIL  diff.orientation_plausible" in out
    assert "genes x cells" in out
    assert "adata.T" in out
    # One fail (the orientation), two warns (the retention pair, whose claims name an axis) and
    # two true passes (density and protected_layers, invariant under a consistent transposition).
    assert diff_summary_line(failed=1, warned=2, passed=2) in out
    assert "WARN  diff.cell_retention" in out
    assert "PASS  diff.density" in out


def test_the_cli_json_envelope_carries_the_orientation_record(tmp_path: Path, capsys):
    import json

    values = counts()
    pre = write(transposed(cell_pre(values)), tmp_path / "pre.h5ad")
    post = write(transposed(qc_filter(values, 100)), tmp_path / "post.h5ad")
    contract = tmp_path / "contract.yaml"
    contract.write_text(yaml.safe_dump({"version": 1, "diff": dict(BOUNDS)}, sort_keys=True), "utf-8")

    code, out, _ = run_cli(["diff", str(pre), str(post), "--contract", str(contract), "--json"], capsys)

    envelope = json.loads(out)
    assert code == 1 == envelope["exit_code"]
    entry = next(item for item in envelope["checks"] if item["id"] == ORIENTATION)
    assert entry["status"] == "fail"
    assert entry["details"]["reason"] == "both_transposed"
    assert entry["details"]["pre"]["obs_reading"] == "genes"
    assert entry["details"]["pre"]["var_reading"] == "cells"


def test_a_user_can_pin_the_new_id_to_a_severity(tmp_path: Path, capsys):
    """The id is on the severity surface, like every other id, and this pins that it is.

    Not an endorsement of using it, but since stage 5c it is no longer a way to get the old run
    back. Turning *this* id down to `warn` drops the exit code to 0, and the two retention checks
    go on warning that their numbers were measured over an axis nothing establishes -- they
    consult the reading, not this check's reported status. A team whose files really are stored
    the other way round wants `adata.T`, or its axes named so the reading comes back `pass`, not
    this line in its contract.
    """
    values = counts()
    pre = write(transposed(cell_pre(values)), tmp_path / "pre.h5ad")
    post = write(transposed(qc_filter(values, 100)), tmp_path / "post.h5ad")
    contract = tmp_path / "contract.yaml"
    body = {"version": 1, "diff": dict(BOUNDS), "severity": {ORIENTATION: "warn"}}
    contract.write_text(yaml.safe_dump(body, sort_keys=True), "utf-8")

    code, out, err = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)
    assert code == 0, err
    assert "WARN  diff.orientation_plausible" in out
    # Turned down, not turned off: the axis-dependent numbers still carry the caveat.
    assert "WARN  diff.cell_retention" in out
    assert "WARN  diff.gene_retention" in out


class RaisingShape:
    """A stand-in for a file whose `.shape` raises -- labels readable, shape not."""

    def __init__(self, good: anndata.AnnData) -> None:
        self.obs, self.var = good.obs, good.var
        self.obs_names, self.var_names = good.obs_names, good.var_names

    @property
    def shape(self) -> Any:
        raise RuntimeError("shape is unreadable")


def test_a_raising_shape_is_a_record_too_and_not_an_escape():
    """`_side_reading` guards the reading; the evidence clause then reads `.shape`.

    Before the stage-5b fix round a file that raised *there* escaped the check entirely and the
    CLI exited 2 with no record for the id at all -- which is the one outcome the house rule
    forbids, since a check that returns nothing reads as green to anything downstream.

    The pair here is `cryptic`, so the verdict is one that renders the evidence. Since stage 5c a
    `pass` renders no clause at all and so never reaches `.shape`; the test below pins that, and
    this one keeps the path that does reach it honest.
    """
    result = check_orientation_plausible(RaisingShape(cryptic()), cryptic(), contract_for(BOUNDS))

    assert result.id == ORIENTATION
    assert result.status is Status.WARN
    assert result.details["reason"] == "internal_error"
    assert "shape is unreadable" in result.message


def test_a_pass_never_reads_the_shape_it_would_only_have_printed():
    """The shortened `pass` message drops the evidence clauses, and with them the `.shape` read.

    A behaviour change worth pinning rather than discovering: a file whose labels read as cells x
    genes but whose `.shape` raises used to come back `warn internal_error`, because the long
    message rendered a shape it then labelled "not used as evidence". It now passes on the
    evidence that was always the evidence. Still one record for the id, which is the rule.
    """
    good = build(counts(4, 3))
    result = check_orientation_plausible(RaisingShape(good), good, contract_for(BOUNDS))

    assert result.id == ORIENTATION
    assert result.status is Status.PASS
    assert result.details["reason"] == "both_cells_x_genes"
    assert "not used as evidence" not in result.message


def test_the_failure_message_claims_nothing_about_checks_that_did_not_run():
    """With no `diff:` section the other five are `skipped` and nothing compared anything, so a
    message asserting that they all compared the wrong axis would be the same confident
    overstatement this check exists to remove. It says what is true in every configuration."""
    values = counts()
    pre, post = transposed(cell_pre(values)), transposed(qc_filter(values, 100))
    results = run_diff_checks(pre, post, contract_for(None))

    assert all(result.status is Status.SKIPPED for result in gated(results))
    message = record(results, ORIENTATION).message
    assert record(results, ORIENTATION).status is Status.FAIL
    assert "any verdict in this run about the cell axis is about the gene axis" in message
    assert "every other verdict" not in message


# --- The three axis-dependent checks stand down when the axes are not established -------------
#
# Stage 5c. `diff.orientation_plausible` reports the precondition; these tests are about what the
# other checks do with it. The rule is docs/plan.md's: a check that cannot measure what it claims
# does not pass. No new id, no new severity, and -- the regression that matters most -- not one
# character different on a pair that reads upright.


def test_an_upright_pair_reports_word_for_word_what_it_reported_before():
    """The five gated verdicts on an upright pair, pinned as literals.

    Captured from the commit before this change and re-asserted here, because "the entitlement
    gate costs an upright run nothing" is the one claim a reader of these records has to be able
    to trust. Messages, not just statuses: a caveat appended to a `pass` would be just as much a
    regression as a changed verdict, and a status-only assertion would not see it.
    """
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 200), contract_for(BOUNDS))

    assert {result.id: (str(result.status), result.message) for result in gated(results)} == {
        CELL_RETENTION: (
            "pass",
            "cell retention 0.6667 (200 of 300 pre.obs_names) is at or above "
            "`diff.min_cell_retention` 0.5000",
        ),
        GENE_RETENTION: (
            "pass",
            "gene retention 1.0000 (2000 of 2000 pre.var_names) is at or above "
            "`diff.min_gene_retention` 0.1000",
        ),
        DENSITY: (
            "pass",
            "density 0.2743 -> 0.2743 (+0.0000) over the 200 x 2000 intersection of retained ids, "
            "within `diff.max_density_drop` 0.2000",
        ),
        PROTECTED_LAYERS: ("pass", "1 protected layer(s) unchanged in value: counts"),
        COUNTS_CONSERVED: ("skipped", "`diff.obs_aggregated_by` is not declared in the contract"),
    }
    assert status_of(results, ORIENTATION) is Status.PASS


def test_an_upright_pass_grows_no_new_details_keys():
    """`--json` is a surface too, and a consumer diffing two runs would see a new key as a change.

    The reason codes live on the warn record only. An upright pass carries exactly the keys it
    carried before, which is asserted here by naming the one thing that must be absent.
    """
    values = counts()
    results = run_diff_checks(cell_pre(values), pseudobulk(values), contract_for(AGG))

    for check_id in (CELL_RETENTION, GENE_RETENTION, COUNTS_CONSERVED):
        details = record(results, check_id).details
        assert record(results, check_id).status is Status.PASS
        assert "reason" not in details, check_id
        assert "orientation_reason" not in details, check_id


def test_an_upright_aggregation_reports_word_for_word_what_it_reported_before():
    """The pseudobulk pair, whose post side reads from `var` alone -- the case most likely to
    regress, since its `obs` holds donor ids that read as nothing at all. The gate asks for the
    pair's *status*, not for a particular reason code, so this still passes, caveat-free."""
    values = counts()
    results = run_diff_checks(cell_pre(values), pseudobulk(values), contract_for(AGG))

    assert record(results, ORIENTATION).details["post"]["reason"] == "var_is_genes_obs_unknown"
    assert status_of(results, ORIENTATION) is Status.PASS
    assert {result.id: (str(result.status), result.message) for result in gated(results)} == {
        CELL_RETENTION: (
            "pass",
            "cell retention 1.0000 (10 of 10 levels of pre.obs['donor_id']) is at or above "
            "`diff.min_cell_retention` 0.5000",
        ),
        GENE_RETENTION: (
            "pass",
            "gene retention 1.0000 (2000 of 2000 pre.var_names) is at or above "
            "`diff.min_gene_retention` 0.1000",
        ),
        COUNTS_CONSERVED: (
            "pass",
            "counts conserved in 1 protected layer(s) across the declared aggregation (300 of 300 "
            "pre cell(s) summed into 10 group(s) by 'donor_id' over 2000 shared gene(s)): each "
            "group's cells sum to its own row, gene by gene, to within 1e-09 relative",
        ),
        DENSITY: (
            "warn",
            "density 0.2743 -> 1.0000 (+0.7256) over each file's own shape (aggregation "
            "declared): a rise of 0.7256 is past `diff.max_density_drop` 0.2000, which is a "
            "one-sided bound -- expected of an aggregating sum, suspicious of anything else",
        ),
        PROTECTED_LAYERS: (
            "skipped",
            "no cell is shared between the two files, as the declared aggregation implies, so "
            "layer 'counts' holds no pair of values to compare",
        ),
    }


def unreadable_pseudobulk(values: np.ndarray) -> tuple[anndata.AnnData, anndata.AnnData]:
    """A correct aggregation whose axes name nothing: `r0 ... / c0 ...` on both sides.

    The donor column is still there, so every gated check runs and `counts_conserved` reaches the
    `pass` it is entitled to on the numbers -- which is exactly the record this stage is about.
    """
    names = sorted({donor_of(i) for i in range(values.shape[0])})
    genes = [f"c{j}" for j in range(values.shape[1])]
    rows = pseudobulk_values(values)
    pre = build(
        values,
        obs_names=[f"r{i}" for i in range(values.shape[0])],
        var_names=genes,
        donors=[donor_of(i) for i in range(values.shape[0])],
        layers={"counts": values},
    )
    post = build(rows, obs_names=names, var_names=genes, layers={"counts": rows})
    return pre, post


def test_an_unestablished_pair_warns_the_same_three_as_a_transposed_one():
    """Not being able to read the axes is not better news than reading them backwards.

    One reason code covers both causes, because the consumer's question is the same either way:
    is this number about the axis it says? `details['orientation_reason']` says which cause.
    """
    pre, post = unreadable_pseudobulk(counts())
    results = run_diff_checks(pre, post, contract_for(AGG))

    assert status_of(results, ORIENTATION) is Status.WARN
    assert record(results, ORIENTATION).details["reason"] == "both_unestablished"
    for check_id in (CELL_RETENTION, GENE_RETENTION, COUNTS_CONSERVED):
        entry = record(results, check_id)
        assert entry.status is Status.WARN, check_id
        assert entry.details["reason"] == "orientation_unestablished", check_id
        assert entry.details["orientation_reason"] == "both_unestablished", check_id
        assert "could not be established" in entry.message, check_id
    # The measurement itself is untouched: the numbers are the ones the readable pair reports.
    assert record(results, COUNTS_CONSERVED).details["n_cells_counted"] == N_OBS
    assert record(results, COUNTS_CONSERVED).details["layers"][0]["n_genes_with_changed_sum"] == 0
    assert record(results, CELL_RETENTION).details["retention"] == 1.0


def test_each_axis_dependent_check_warns_on_its_own_as_well_as_in_the_runner():
    """The run passes one reading down to the three; called alone, each reads its own.

    A record must not depend on who called it -- `scguard.checks.diff` is importable, and a
    consumer calling one check directly gets the same verdict the CLI prints.
    """
    pre, post = unreadable_pseudobulk(counts())
    contract = contract_for(AGG)
    alone = [
        check_cell_retention(pre, post, contract),
        check_gene_retention(pre, post, contract),
        check_counts_conserved(pre, post, contract),
    ]
    in_runner = run_diff_checks(pre, post, contract)

    assert all(result.status is Status.WARN for result in alone)
    for result in alone:
        assert result == record(in_runner, result.id)


def test_the_orientation_is_read_once_for_the_whole_run(monkeypatch):
    """Two files, two readings, however many checks consult them.

    Three checks asking the heuristic themselves would be three chances to disagree -- the same
    bug class this package exists to catch -- and would pay for the reading on a run where every
    gated check is skipped. The runner reads it once and hands it down.
    """
    calls: list[int] = []
    real = integrity.read_orientation

    def counted(adata: Any) -> integrity.OrientationReading:
        calls.append(1)
        return real(adata)

    monkeypatch.setattr(integrity, "read_orientation", counted)
    values = counts()
    run_diff_checks(cell_pre(values), pseudobulk(values), contract_for(AGG))

    assert sum(calls) == 2


def test_a_skipped_run_reads_no_more_than_the_one_check_that_reports(monkeypatch):
    """With no `diff:` section only the orientation check reports, and the run still reads once.

    Two readings, not six: the one check that does report is entitled to them, and the five that
    did not run cost nothing. The old shape -- each check reading for itself -- would have paid
    six times over for a report with five `skipped` lines in it.
    """
    calls: list[int] = []
    real = integrity.read_orientation

    def counted(adata: Any) -> integrity.OrientationReading:
        calls.append(1)
        return real(adata)

    monkeypatch.setattr(integrity, "read_orientation", counted)
    values = counts()
    results = run_diff_checks(cell_pre(values), qc_filter(values, 100), contract_for(None))

    assert all(result.status is Status.SKIPPED for result in gated(results))
    assert sum(calls) == 2


def test_the_two_invariant_checks_reach_the_same_verdict_either_way_round():
    """Why `density` and `protected_layers` do not warn, measured rather than asserted.

    Both compare the same entries whichever way the pair is stored: density is non-zeros over
    cells x genes, and the layer comparison reduces *both* margins -- row sums and column sums --
    plus the non-zero count and the extremes, so a transposition trades the two margin vectors
    and changes nothing about the set it compares. Neither claim names an axis, so neither has
    anything to stand down from.

    The *numbers* do not stay put, which is why this is not named for them: the per-margin counts
    trade places, and that trade is asserted below as the symmetry it is. The verdict and the
    message are what hold still. What keeps the both-margins property honest is the pre-existing
    `test_a_rearrangement_that_moves_a_gene_total_is_caught`, which fails if the column-sum
    comparison is ever dropped; this test would not, and does not claim to.
    """
    values = counts()
    upright = run_diff_checks(cell_pre(values), qc_filter(values, 100), contract_for(BOUNDS))
    flipped = run_diff_checks(
        transposed(cell_pre(values)), transposed(qc_filter(values, 100)), contract_for(BOUNDS)
    )

    for check_id in (DENSITY, PROTECTED_LAYERS):
        assert record(upright, check_id).status is record(flipped, check_id).status
    for key in ("density_pre", "density_post", "density_change"):
        assert record(upright, DENSITY).details[key] == pytest.approx(
            record(flipped, DENSITY).details[key], abs=1e-12
        )
    assert record(upright, PROTECTED_LAYERS).message == record(flipped, PROTECTED_LAYERS).message
    up, flip = (record(results, PROTECTED_LAYERS).details["layers"][0] for results in (upright, flipped))
    assert up["n_rows_compared"] == flip["n_columns_compared"]
    assert up["n_columns_compared"] == flip["n_rows_compared"]


def test_a_damaged_layer_is_caught_either_way_round():
    """The other half of the invariance claim: not just the same verdict, the same sensitivity.

    A pass that only held because the damage happened to be invisible from the transposed side
    would be a false green, and warning would have been the right answer after all. `log1p` is
    the headline destruction; it is caught both ways because the comparison reduces both margins.
    """
    values = counts()
    damaged = np.log1p(values).astype(np.float32)
    donors = [donor_of(i) for i in range(N_OBS)]
    pre = cell_pre(values)
    post = build(values, donors=donors, layers={"counts": damaged})

    upright = check_protected_layers(pre, post, contract_for(BOUNDS))
    flipped = check_protected_layers(transposed(pre), transposed(post), contract_for(BOUNDS))

    assert upright.status is Status.FAIL
    assert flipped.status is Status.FAIL
    assert flipped.details["layers"][0]["reason"] == upright.details["layers"][0]["reason"]


def test_an_axis_dependent_warn_can_still_be_silenced_by_id(tmp_path: Path, capsys):
    """The `severity:` surface is unchanged: the new warns answer to the ids they were added to.

    A team that has decided its own axes are fine, and does not want the caveat, has a line for
    it -- and it is their decision, written down in their contract, which is the whole point of
    that surface. Pinning the orientation check itself does not reach these (see above).
    """
    values = counts()
    pre = write(transposed(cell_pre(values)), tmp_path / "pre.h5ad")
    post = write(transposed(qc_filter(values, 100)), tmp_path / "post.h5ad")
    contract = tmp_path / "contract.yaml"
    body = {
        "version": 1,
        "diff": dict(BOUNDS),
        "severity": {CELL_RETENTION: "skip", GENE_RETENTION: "fail", ORIENTATION: "warn"},
    }
    contract.write_text(yaml.safe_dump(body, sort_keys=True), "utf-8")

    code, out, err = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert code == 1, err
    assert "SKIP  diff.cell_retention" in out
    assert "FAIL  diff.gene_retention" in out
    assert "WARN  diff.orientation_plausible" in out


def test_a_pinned_fail_now_bites_on_a_pair_that_only_reads_unestablished(tmp_path: Path, capsys):
    """The one exit-code change on the severity surface, pinned so it is not a surprise.

    `severity: {diff.gene_retention: fail}` used to promote nothing on an unreadable pair, because
    that check passed. It now warns, and a pinned `fail` promotes a warn -- so a contract that
    already carried that line exits 1 where it exited 0. That is the point of pinning `fail`, but
    it is a behaviour change on a compatibility surface and belongs in a test, not a surprise.
    """
    pre_obj, post_obj = unreadable_pseudobulk(counts())
    pre = write(pre_obj, tmp_path / "pre.h5ad")
    post = write(post_obj, tmp_path / "post.h5ad")
    contract = tmp_path / "contract.yaml"
    body = {"version": 1, "diff": dict(AGG), "severity": {GENE_RETENTION: "fail"}}
    contract.write_text(yaml.safe_dump(body, sort_keys=True), "utf-8")

    code, out, err = run_cli(["diff", str(pre), str(post), "--contract", str(contract)], capsys)

    assert code == 1, err
    assert "FAIL  diff.gene_retention" in out
    assert "WARN  diff.orientation_plausible" in out


def test_a_run_whose_pair_reading_raises_still_reports_every_id(monkeypatch):
    """The reading moved out of `check_orientation_plausible`'s `try` and into the runner.

    `_side_reading` already swallows a raising index, so this is the residue: whatever is left
    must still not take the whole run down, because a run that raises reports no record for any
    id, and nothing downstream reads an absent record as anything but fine.
    """
    from scguard.checks import diff as diff_module

    def boom(pre: Any, post: Any) -> Any:
        raise RuntimeError("pairing is unreadable")

    monkeypatch.setattr(diff_module, "_read_pair_orientation", boom)
    values = counts()
    results = run_diff_checks(cell_pre(values), pseudobulk(values), contract_for(AGG))

    assert {result.id for result in results} == set(DIFF_CHECK_IDS)
    assert record(results, ORIENTATION).status is Status.WARN
    assert record(results, CELL_RETENTION).status is Status.WARN
    assert record(results, CELL_RETENTION).details["reason"] == "orientation_unestablished"
    assert "pairing is unreadable" in record(results, ORIENTATION).message


def test_the_pass_message_stays_short_and_leaves_the_evidence_to_the_json():
    """The `pass` used to run to some 400 characters of per-axis evidence in a summary line that
    has one line per check. The evidence is `details`' job; the message says what was concluded."""
    values = counts()
    result = check_orientation_plausible(cell_pre(values), qc_filter(values, 100), contract_for(BOUNDS))

    assert result.status is Status.PASS
    assert len(result.message) < 160
    assert "`cell_`" not in result.message
    assert result.details["pre"]["obs_reading"] == "cells"
    assert result.details["post"]["var_reading"] == "genes"
