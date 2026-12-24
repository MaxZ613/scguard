"""`diff` checks: what a pipeline step preserved between two files.

`check` judges one file against a contract. `diff` judges a *step*, and that is harder, because
nothing tells the tool what the step was meant to be. A cell disappearing is data loss if the
step was a normalisation and the whole point if it was a QC filter. One contract key carries that
difference -- `diff.obs_aggregated_by` -- and every check here is told by it.

**The convention each check assumes, and how it establishes it** (docs/plan.md, "Assumed
conventions"):

* `diff.cell_retention` assumes that post's `obs` ids are drawn from the same universe as pre's.
  It establishes which universe that is from the contract, never from the shapes: with
  `obs_aggregated_by` unset the universe is `pre.obs_names`, and with it set the universe is the
  *observed levels* of that `obs` column of pre (rows, never declared categories -- docs/plan.md,
  convention D). Where no id is shared and the key is unset, it cannot tell a deliberate
  aggregation from a catastrophic loss, so it reports neither: it fails, names the key, and asks.
* `diff.gene_retention` assumes the same of `var_names`, and has no aggregating key at all: a step
  that aggregates genes is out of v1 scope, so if every gene id differs it says exactly that
  rather than inventing a reason.
* `diff.protected_layers` assumes that a layer named in the contract means the same cells' values
  in both files -- not the same *matrix*. A QC filter drops rows from `layers["counts"]` and has
  preserved it perfectly, so the values are compared over the retained ids, exactly as the density
  check does, and a shape that shrank by the cells the step dropped is not a change. It does not
  assume shape, dtype or non-zero count are evidence either: measured here, a `layers["counts"]`
  overwritten in place with `log1p` leaves shape `(300, 2000)`, dtype `float32`, stored `nnz`
  156000 *and* `count_nonzero()` all equal to pre's, and only the row sums (max difference 450.38
  on the fixture, relative 4.5e-01) and the extrema moved.
* `diff.counts_conserved` assumes only what the contract already declared: that the step
  aggregated pre's cells into post's groups. Summing a group's cells cannot change a gene's
  total, whatever the groups are, so per-gene column sums must carry across -- no threshold, no
  convention of its own. It exists because `diff.protected_layers` correctly stands down under an
  aggregation (no cell is shared, so no pair of values exists), which leaves the aggregation
  itself -- the step where a `.mean()` for a `.sum()`, a double count or a `nan` does its damage
  -- judged by nothing else. docs/plan.md calls it "the strongest check in the whole tool".
* `diff.density` assumes nothing about which region is comparable; it decides, and says which it
  used. Over a subset that is the intersection of retained ids, which is what keeps an HVG
  selection from reading as a 90% loss. Over an aggregation the intersection is empty -- `0 x
  2000`, whose density is a division by zero, not a density of zero -- so each file is measured
  over its own shape and the comparison is reported as such.

Four rules this module exists to get right:

* **Both orders are the caller's to give.** `diff post pre` is a different question with
  different answers, and nothing here reorders its arguments to make the numbers look better.
* **Every matrix read goes through `scguard.matrix.view`,** sub-regions included. A backed matrix
  has almost none of the in-memory API, so touching one directly passes in memory and breaks on
  the first backed file.
* **Neither file is ever written to** and nothing here mutates either object.
* **Deterministic:** every count is a pure function of the two files and the contract, every list
  in `details` is sorted, and nothing consults the clock, the network or free memory.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np
import scipy.sparse as sparse

from scguard import matrix
from scguard.results import CheckResult, Status
from scguard.values import MAX_NAMED_VALUES, as_real, column_values, named_values

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

CELL_RETENTION = "diff.cell_retention"
GENE_RETENTION = "diff.gene_retention"
PROTECTED_LAYERS = "diff.protected_layers"
DENSITY = "diff.density"
COUNTS_CONSERVED = "diff.counts_conserved"

#: The ids this module reports, in registration order. Append-only, never renamed: users pin
#: `severity:` entries and CI filters to them. The registry in `scguard.checks` appends these to
#: `CHECK_IDS`; nothing here derives a count or a position from that tuple.
DIFF_CHECK_IDS: tuple[str, ...] = (
    CELL_RETENTION,
    GENE_RETENTION,
    PROTECTED_LAYERS,
    DENSITY,
    COUNTS_CONSERVED,
)

#: Relative tolerance for calling two sums equal.
#:
#: Not a guess, and not a tolerance for *damage* -- it is the width of the noise floor between
#: two equally correct readings of the same values. Measured across five matrices (raw counts,
#: `log1p(counts)`, `log1p(CP10K)`, uniform floats, and values spanning 1e-6 to 1e6): sparse
#: against dense, CSR against CSC, and one chunk against seven-row chunks all agree to at worst
#: **1.4e-15** relative. The quietest realistic damage measures **1.0e-03** relative (a 0.1%
#: rescale; a single count changed by one measures 1.4e-03). This sits six orders above the noise
#: and six below the damage, so neither side is close to it.
#:
#: The same constant serves the per-column sums, measured the same way and separately: over raw
#: counts, `log1p(counts)`, CP10K, values near `1e8` with a spread of `1e-3`, values spanning 1e-6
#: to 1e6 and a near-empty matrix with one huge entry, in dense, CSR and CSC, at chunk sizes 1, 7,
#: 97 and whole, every column sum agreed with an exact float64 reference to at worst **2.2e-16**
#: relative, and the sub-region path agreed with the whole-matrix path exactly (0.0). The quietest
#: damage it has to separate from that is a **single count lost from one gene**, which measures
#: 8.5e-03 relative on the fixture. `matrix.column_moments` warns that two chunk sizes agree
#: "never bit for bit" -- true of the *variance*, whose combination cancels; a column sum
#: recovered as `mean * n` does not, and the sweep above is why this reuses one constant rather
#: than inventing a looser second one.
VALUE_RTOL = 1e-9

#: How many of an axis's actual column names a message lists when a declared one is absent.
MAX_NAMED_COLUMNS = 10


def _skipped(check_id: str, message: str, reason: str) -> CheckResult:
    """A `skipped` record with the reason a consumer can branch on."""
    return CheckResult(check_id, Status.SKIPPED, message, {"reason": reason})


def _section(contract: Contract) -> Mapping[str, Any] | None:
    return contract.section("diff")


def _unusable_threshold(check_id: str, key: str, value: Any) -> CheckResult:
    """The one verdict a check can give when its own bound is not a number.

    `warn`, not `fail`: the data has not been judged either way, and saying so is the honest
    report. The contract loader treats these values as the check's business (`_LEAF`), so this
    is where they are judged.
    """
    return CheckResult(
        check_id,
        Status.WARN,
        f"`diff.{key}` is {value!r}, which is not a number, so nothing was judged",
        {"reason": "threshold_unusable", "unusable_key": key},
    )


def _names(index: Any) -> list[str]:
    """An axis index as plain strings, in the file's own order."""
    return [str(label) for label in index]


def _layer_names(adata: Any) -> set[str]:
    """The layer names that really exist.

    `adata.layers` iterates `X` as the key `None`, in a different position in memory and backed,
    so the key is filtered out before any name is treated as a layer.
    """
    return {str(name) for name in adata.layers if name is not None}


def _ordered_intersection(left: Sequence[str], right: Iterable[str]) -> list[str]:
    """The labels in `left` that also occur in `right`, in `left`'s order, each once."""
    wanted = set(right)
    seen: set[str] = set()
    shared: list[str] = []
    for label in left:
        if label in wanted and label not in seen:
            seen.add(label)
            shared.append(label)
    return shared


class _Axes(NamedTuple):
    """Both files' axis labels and what they share, computed once per check."""

    pre_obs: list[str]
    post_obs: list[str]
    pre_var: list[str]
    post_var: list[str]
    shared_obs: list[str]
    shared_var: list[str]

    @property
    def comparable(self) -> bool:
        """Is there a region both files describe? An aggregation's is empty on the obs axis."""
        return bool(self.shared_obs) and bool(self.shared_var)


def _axes(pre: Any, post: Any) -> _Axes:
    pre_obs, post_obs = _names(pre.obs_names), _names(post.obs_names)
    pre_var, post_var = _names(pre.var_names), _names(post.var_names)
    return _Axes(
        pre_obs,
        post_obs,
        pre_var,
        post_var,
        _ordered_intersection(pre_obs, post_obs),
        _ordered_intersection(pre_var, post_var),
    )


def _positions(labels: Sequence[str], wanted: Sequence[str]) -> np.ndarray:
    """Ascending row/column positions of `wanted` within `labels` (first occurrence of each)."""
    first: dict[str, int] = {}
    for position, label in enumerate(labels):
        first.setdefault(label, position)
    found = [first[label] for label in wanted if label in first]
    return np.array(sorted(found), dtype=np.intp)


# ------------------------------------------------------------------ the obs/var universe


class _ContractProblem(Exception):
    """`obs_aggregated_by` cannot be read as a column of pre. Carries the record to report."""

    def __init__(self, result: CheckResult) -> None:
        super().__init__(result.message)
        self.result = result


def _aggregation_key(section: Mapping[str, Any]) -> tuple[Any, bool]:
    """`(value, declared)` for `obs_aggregated_by`.

    `declared` is False both when the key is absent and when it is explicitly `null`: the
    contract ships it as `obs_aggregated_by: null` meaning "this step is not an aggregation", so
    the two must mean the same thing.
    """
    if "obs_aggregated_by" not in section:
        return None, False
    value = section["obs_aggregated_by"]
    return value, value is not None


def _obs_universe(
    pre: Any, section: Mapping[str, Any], check_id: str
) -> tuple[list[str], str, dict[str, Any]]:
    """The universe post's `obs` ids are matched against, plus how it was derived.

    Without `obs_aggregated_by` that is `pre.obs_names`. With it, the **observed** levels of that
    `obs` column of pre -- counted in rows, never in declared categories, because a declared
    level with no rows survives a round trip and a level whose rows were subsetted away vanishes
    from the data while staying in the dtype (docs/plan.md, convention D).

    Raises `_ContractProblem` when the key does not name a readable column of pre: that is a
    `fail` about the contract, not about the data, and it says so.
    """
    value, declared = _aggregation_key(section)
    if not declared:
        return _names(pre.obs_names), "pre.obs_names", {}

    if not isinstance(value, str):
        raise _ContractProblem(
            CheckResult(
                check_id,
                Status.FAIL,
                f"`diff.obs_aggregated_by` is {value!r}, which is not the name of an `obs` column",
                {"reason": "aggregation_key_unusable", "aggregated_by": str(value)},
            )
        )

    columns = [str(name) for name in pre.obs.columns]
    if value not in columns:
        listed = ", ".join(repr(name) for name in sorted(columns)[:MAX_NAMED_COLUMNS])
        extra = len(columns) - min(len(columns), MAX_NAMED_COLUMNS)
        if extra > 0:
            listed = f"{listed} (+{extra} more)"
        raise _ContractProblem(
            CheckResult(
                check_id,
                Status.FAIL,
                f"`diff.obs_aggregated_by` names {value!r}, which is not a column of the pre file's "
                f"`obs` ({len(columns)} column(s): {listed or 'none'})",
                {
                    "reason": "aggregation_column_absent",
                    "aggregated_by": value,
                    "obs_columns": sorted(columns)[:MAX_NAMED_COLUMNS],
                    "n_obs_columns": len(columns),
                },
            )
        )

    values, n_null = column_values(pre.obs[value])
    levels = sorted({str(level) for level in values})
    return levels, f"levels of pre.obs[{value!r}]", {"n_null_in_aggregation_column": n_null}


# ----------------------------------------------------------------------- retention checks


def check_cell_retention(pre: Any, post: Any, contract: Contract) -> CheckResult:
    """`diff.cell_retention` -- enough of pre's cells (or its groups) survived into post.

    `|distinct matched post obs ids| / |distinct universe|` against `diff.min_cell_retention`.
    The universe is `pre.obs_names`, or the observed levels of `diff.obs_aggregated_by` when that
    key is set -- which is the difference between a correct pseudobulk step measuring `0.0000`
    and the same step measuring `1.0000` (measured: 300 cells over 10 donors, 0 shared obs ids,
    10 of 10 levels matched).

    **The bound is inclusive**: `retention >= min_cell_retention` passes, so exactly 200 of 2000
    against `0.1` is a pass and 199 of 2000 is a fail. Compared as float64 after one division.

    Two facts beyond the ratio, each its own hard `fail`:

    * **no obs id is shared and no aggregating key is declared.** The check cannot tell a
      deliberate aggregation from a catastrophic loss, and neither reading may be guessed: it
      must not infer aggregation from the shapes, since `post.n_obs < pre.n_obs` is true of a QC
      filter too, and it must not report `0.0000` as ordinary data loss, which reads as a
      measurement where it is a mismatch of units. (An empty post is exempt: a groupby produces
      at least one row per group, so zero post rows cannot be an aggregation of a non-empty pre.)
    * **a post id outside the universe.** Retention is one-directional by construction, so nine
      real donors plus one row from nowhere measures `0.9000` and would pass a `0.5` bound. A row
      no pre cell contributed to is never a rounding matter.
    """
    return _check_retention(
        pre,
        post,
        contract,
        check_id=CELL_RETENTION,
        axis="obs",
        bound_key="min_cell_retention",
    )


def check_gene_retention(pre: Any, post: Any, contract: Contract) -> CheckResult:
    """`diff.gene_retention` -- enough of pre's genes survived into post.

    `|distinct matched post var ids| / |distinct pre.var_names|` against
    `diff.min_gene_retention`, with the same inclusive bound and the same hard `fail` on a post
    gene id that is not in pre.

    No aggregation key applies here: a step that aggregates *genes* is out of v1 scope, so where
    every gene id differs this says exactly that -- a `fail` naming the count -- rather than
    inventing a reason for it. HVG selection is the ordinary case and is why the bound defaults
    an order of magnitude lower than the cell one.
    """
    return _check_retention(
        pre,
        post,
        contract,
        check_id=GENE_RETENTION,
        axis="var",
        bound_key="min_gene_retention",
    )


def _check_retention(
    pre: Any,
    post: Any,
    contract: Contract,
    *,
    check_id: str,
    axis: str,
    bound_key: str,
) -> CheckResult:
    """The shared body of the two retention checks. One verdict, whatever happens."""
    section = _section(contract)
    if section is None:
        return _skipped(check_id, "no `diff:` section in the contract", "section_absent")
    if bound_key not in section:
        return _skipped(check_id, f"`diff.{bound_key}` is not declared in the contract", "key_absent")
    bound = as_real(section[bound_key])
    if bound is None:
        return _unusable_threshold(check_id, bound_key, section[bound_key])

    noun = "cell" if axis == "obs" else "gene"
    if axis == "obs":
        try:
            universe, source, extra = _obs_universe(pre, section, check_id)
        except _ContractProblem as problem:
            return problem.result
        post_labels = _names(post.obs_names)
        n_post_rows = int(post.n_obs)
    else:
        universe, source, extra = _names(pre.var_names), "pre.var_names", {}
        post_labels = _names(post.var_names)
        n_post_rows = int(post.n_vars)

    universe_set = set(universe)
    post_set = set(post_labels)
    matched = sorted(post_set & universe_set)
    absent = sorted(post_set - universe_set)
    n_universe = len(universe_set)
    retention = (len(matched) / n_universe) if n_universe else None

    details: dict[str, Any] = {
        "axis": axis,
        "universe_source": source,
        "aggregated_by": _aggregation_key(section)[0] if axis == "obs" else None,
        "n_universe": n_universe,
        "n_matched": len(matched),
        "retention": retention,
        bound_key: bound,
        "n_post": n_post_rows,
        "n_post_distinct": len(post_set),
        "n_post_absent_from_universe": len(absent),
        "post_absent_from_universe": absent[:MAX_NAMED_VALUES],
        **extra,
    }
    measured = f"{len(matched)} of {n_universe} {source}"

    if n_universe == 0:
        # No denominator, so there is no ratio to report. Not a pass and not a fail: the
        # measurement is undefined, and `integrity.shape_nonempty` is where an empty axis is
        # judged (docs/plan.md, "A check establishes its own precondition").
        return CheckResult(
            check_id,
            Status.WARN,
            f"the pre file contributes no {noun} id ({source} is empty), so retention has no "
            f"denominator and nothing was judged",
            {**details, "reason": "universe_empty"},
        )

    if not matched:
        verdict = _no_match_verdict(
            check_id, section, axis=axis, noun=noun, source=source, n_post_rows=n_post_rows, details=details
        )
        if verdict is not None:
            return verdict

    problems: list[str] = []
    if retention is not None and retention < bound:
        problems.append(f"retention {retention:.4f} is below `diff.{bound_key}` {bound:.4f}")
    if absent:
        problems.append(
            f"{len(absent)} post {noun} id(s) are not in the universe at all: "
            f"{named_values(absent, len(absent))}"
        )

    if problems:
        return CheckResult(
            check_id,
            Status.FAIL,
            f"{noun} retention {retention:.4f} ({measured}); " + "; ".join(problems),
            details,
        )
    return CheckResult(
        check_id,
        Status.PASS,
        f"{noun} retention {retention:.4f} ({measured}) is at or above `diff.{bound_key}` {bound:.4f}",
        details,
    )


def _no_match_verdict(
    check_id: str,
    section: Mapping[str, Any],
    *,
    axis: str,
    noun: str,
    source: str,
    n_post_rows: int,
    details: Mapping[str, Any],
) -> CheckResult | None:
    """The verdict when nothing matched, or `None` to let the ordinary bound decide.

    The distinction this makes is the one the whole stage turns on. Zero matches with no
    aggregating key is a question, not a measurement, and it is asked rather than answered.
    """
    if n_post_rows == 0:
        return CheckResult(
            check_id,
            Status.FAIL,
            f"the post file has no {noun}s at all (0 rows against {details['n_universe']} in {source}), "
            f"so nothing was retained; an aggregating step produces one row per group, so this is loss, "
            f"not aggregation",
            {**details, "reason": "post_axis_empty"},
        )

    if axis == "obs" and not _aggregation_key(section)[1]:
        return CheckResult(
            check_id,
            Status.FAIL,
            f"no obs id is shared between the two files ({details['n_post_distinct']} post id(s) against "
            f"{details['n_universe']} in {source}); an aggregating step (pseudobulk, for instance) is the "
            f"likely cause, and `diff.obs_aggregated_by` is the contract key that would say so -- set it "
            f"to the `obs` column the step grouped by. A step that only *renamed* the ids reaches this "
            f"same evidence by a different road (a batch prefix from `anndata.concat`, for instance), "
            f"and that one is not an aggregation: this check matches ids, and a renamed id is not a "
            f"retained one. The shapes were not used as evidence",
            {**details, "reason": "no_shared_obs_ids"},
        )

    if axis == "obs":
        return CheckResult(
            check_id,
            Status.FAIL,
            f"no post obs id matches a level of {source} ({details['n_post_distinct']} post id(s) against "
            f"{details['n_universe']} level(s)); the step did not group by "
            f"`diff.obs_aggregated_by` as the contract says it did",
            {**details, "reason": "no_matched_levels"},
        )

    return CheckResult(
        check_id,
        Status.FAIL,
        f"no {noun} id is shared between the two files ({details['n_post_distinct']} post id(s) against "
        f"{details['n_universe']} in {source}); every {noun} id differs, and v1 reads that as loss rather "
        f"than inventing a reason for it",
        {**details, "reason": "no_shared_var_ids"},
    )


# --------------------------------------------------------------------- protected layers


class _VectorAgreement(NamedTuple):
    """How two aligned vectors of sums compared, and what `nan` did to the comparison."""

    n_changed: int
    max_difference: float
    max_relative: float
    n_nan_both: int
    n_nan_one_side: int

    @property
    def agree(self) -> bool:
        return self.n_changed == 0 and self.n_nan_one_side == 0


def _compare_vectors(left: np.ndarray, right: np.ndarray) -> _VectorAgreement:
    """Two aligned vectors of sums, compared at `VALUE_RTOL`, with `nan` handled on purpose.

    A `nan` in the **same place on both sides is not a change**: the two files hold the same
    value there, and whether a `nan` belongs in the data at all is `integrity.no_nonfinite`'s
    verdict under `scguard check`, not a diff's. A `nan` on exactly one side *is* a change, and
    is counted apart from the rest so a message can say which of the two it was.

    The reported maximum covers only the entries that are comparable on both sides, so a `nan`
    anywhere can no longer poison it into the self-contradictory `max_difference: nan` beside
    `max_relative: 0.0` -- the counts say what `nan` did instead.
    """
    left = np.asarray(left, dtype=np.float64)
    right = np.asarray(right, dtype=np.float64)
    left_nan, right_nan = np.isnan(left), np.isnan(right)
    both_nan = left_nan & right_nan
    one_nan = left_nan ^ right_nan
    comparable = ~(both_nan | one_nan)

    difference = np.abs(left - right)
    scale = np.maximum(np.abs(left), np.abs(right))
    with np.errstate(invalid="ignore", divide="ignore"):
        relative = np.where(scale > 0, difference / np.where(scale > 0, scale, 1.0), 0.0)
        changed = ~(difference <= VALUE_RTOL * scale) & ~both_nan
    return _VectorAgreement(
        n_changed=int(np.count_nonzero(changed)),
        max_difference=float(difference[comparable].max()) if comparable.any() else 0.0,
        max_relative=float(relative[comparable].max()) if comparable.any() else 0.0,
        n_nan_both=int(np.count_nonzero(both_nan)),
        n_nan_one_side=int(np.count_nonzero(one_nan)),
    )


def _values_agree(
    pre: _Reductions,
    post: _Reductions,
    *,
    pre_row_sums: np.ndarray,
    post_row_sums: np.ndarray,
    pre_column_sums: np.ndarray,
    post_column_sums: np.ndarray,
) -> tuple[bool, dict[str, Any]]:
    """Do two readings of the same region hold the same values? Plus what was compared.

    Four reductions from the chunked adapter -- `count_nonzero()`, `extrema()`, `row_sums()` and
    per-column sums -- rather than a pairwise compare or a materialised difference, because both
    sides may be backed and neither may be densified. Measured on a 300 x 2000 CSR fixture, each
    caught at least one realistic in-place edit and together all of them: `log1p` moved the
    extrema and the row sums (max 450.38) while leaving shape, dtype, stored `nnz` *and*
    `count_nonzero` equal; a scalar multiply the same (max 1021.00); zeroing one row moved
    `count_nonzero` and the row sums (max 944.00). An untouched copy agreed exactly (0.000000) on
    all four.

    **What this does not catch.** Only a rearrangement that preserves every row's sum, every
    column's sum, the non-zero count and both extremes. Row sums alone leave a wide gap -- moving
    a count between two genes of one cell, moving one count in every cell, and swapping two whole
    gene columns are all invisible to them, and all three are measured -- which is why the column
    sums are here: each of those three moves a column total. What survives both is a closed
    rearrangement, the `+1 -1 / -1 +1` square being the clear case, and that is measured too.
    So this establishes that the values were not *transformed*; it does not establish that they
    were not *moved* in a way that balances on both axes. Nothing cheap does, and a pairwise
    compare over two backed files is not cheap.

    Both vectors are compared with `VALUE_RTOL`, the width of the measured noise floor between
    two correct readings (sparse against dense, CSR against CSC, one chunk against many), not a
    tolerance for damage; see that constant. The sums arrive here **aligned by axis label**, so a
    step that reordered the rows or the genes it kept is not a change.
    """
    pre_nonzero, pre_extrema = pre.n_nonzero, pre.extrema
    post_nonzero, post_extrema = post.n_nonzero, post.extrema
    rows = _compare_vectors(pre_row_sums, post_row_sums)
    columns = _compare_vectors(pre_column_sums, post_column_sums)

    measured = {
        "n_nonzero_pre": pre_nonzero,
        "n_nonzero_post": post_nonzero,
        "extrema_pre": list(pre_extrema) if pre_extrema is not None else None,
        "extrema_post": list(post_extrema) if post_extrema is not None else None,
        "n_rows_with_changed_sum": rows.n_changed,
        "max_row_sum_difference": rows.max_difference,
        "max_row_sum_relative_difference": rows.max_relative,
        "n_columns_with_changed_sum": columns.n_changed,
        "max_column_sum_difference": columns.max_difference,
        "max_column_sum_relative_difference": columns.max_relative,
        "n_rows_nan_in_both": rows.n_nan_both,
        "n_rows_nan_in_one": rows.n_nan_one_side,
        "value_rtol": VALUE_RTOL,
    }
    agree = pre_nonzero == post_nonzero and pre_extrema == post_extrema and rows.agree and columns.agree
    return agree, measured


def _aligned_sums(values: np.ndarray, labels: Sequence[str], order: Sequence[str]) -> np.ndarray:
    """A region's sums put in `order`, by axis label rather than by position."""
    by_label = dict(zip(labels, values, strict=True))
    return np.array([by_label[label] for label in order], dtype=np.float64)


def _compare_layer(pre: Any, post: Any, name: str, axes: _Axes, *, aggregated: bool) -> dict[str, Any]:
    """One protected layer's entry: its status, why, and everything measured about it."""
    entry: dict[str, Any] = {"layer": name}
    if name not in _layer_names(pre):
        entry.update(status=Status.SKIPPED, reason="layer_absent_in_pre")
        return entry
    if name not in _layer_names(post):
        entry.update(status=Status.FAIL, reason="layer_absent_in_post")
        return entry

    try:
        pre_view = matrix.view(pre.layers[name], name=f"layers[{name!r}]")
        post_view = matrix.view(post.layers[name], name=f"layers[{name!r}]")
    except matrix.MatrixError as exc:
        # Not a verdict about the step: a matrix nobody could read is named, and is not a pass.
        entry.update(status=Status.WARN, reason="layer_unreadable", error=str(exc))
        return entry

    entry.update(
        shape_pre=list(pre_view.shape),
        shape_post=list(post_view.shape),
        dtype_pre=str(pre_view.dtype),
        dtype_post=str(post_view.dtype),
    )

    if not axes.comparable:
        # No cell and gene the two files both describe, so there is no pair of values to compare.
        # Where the contract declared an aggregation that is expected and explained; where it did
        # not, it is the thing `diff.cell_retention` is failing about, and either way a verdict
        # here would be invented rather than measured.
        entry.update(
            status=Status.SKIPPED if aggregated else Status.WARN,
            reason="not_comparable_under_aggregation" if aggregated else "no_shared_ids",
            n_shared_obs=len(axes.shared_obs),
            n_shared_var=len(axes.shared_var),
        )
        return entry

    rows = sorted(axes.shared_obs)
    pre_rows = _positions(axes.pre_obs, axes.shared_obs)
    post_rows = _positions(axes.post_obs, axes.shared_obs)
    pre_cols = _positions(axes.pre_var, axes.shared_var)
    post_cols = _positions(axes.post_var, axes.shared_var)
    whole_pre = len(pre_rows) == pre_view.shape[0] and len(pre_cols) == pre_view.shape[1]
    whole_post = len(post_rows) == post_view.shape[0] and len(post_cols) == post_view.shape[1]

    pre_region = _region_reductions(
        pre_view, None if whole_pre else pre_rows, None if whole_pre else pre_cols
    )
    post_region = _region_reductions(
        post_view, None if whole_post else post_rows, None if whole_post else post_cols
    )
    columns = sorted(axes.shared_var)
    agree, measured = _values_agree(
        pre_region,
        post_region,
        pre_row_sums=_aligned_sums(pre_region.row_sums, [axes.pre_obs[i] for i in pre_rows], rows),
        post_row_sums=_aligned_sums(post_region.row_sums, [axes.post_obs[i] for i in post_rows], rows),
        pre_column_sums=_aligned_sums(pre_region.column_sums, [axes.pre_var[i] for i in pre_cols], columns),
        post_column_sums=_aligned_sums(
            post_region.column_sums, [axes.post_var[i] for i in post_cols], columns
        ),
    )
    entry.update(measured)
    entry.update(
        n_rows_compared=len(rows),
        n_columns_compared=len(axes.shared_var),
        status=Status.PASS if agree else Status.FAIL,
        reason="unchanged" if agree else "values_changed",
    )
    return entry


def check_protected_layers(pre: Any, post: Any, contract: Contract) -> CheckResult:
    """`diff.protected_layers` -- each named layer still holds the same values for the same cells.

    Values, not properties. `layers["counts"]` overwritten in place with `log1p` -- the realistic
    accident, and one of the four bugs in this tool's statement of purpose -- leaves shape, dtype,
    stored `nnz` and `count_nonzero` all equal to pre's, so a check comparing those reports the
    layer intact after it has been destroyed. See `_values_agree` for what is compared, what it
    establishes, and the one thing it cannot see.

    **Compared over the retained ids, not over the whole matrix.** A QC filter drops rows from
    `counts` and has preserved it exactly; measuring the whole matrix would fail every honest
    filter, which is the kind of false alarm that gets a checker switched off. So the region is
    the cells and genes both files describe -- the same region `diff.density` uses -- and the row
    sums are aligned by obs id, so a step that reordered what it kept is not a change either. What
    the step *dropped* is `diff.cell_retention`'s and `diff.gene_retention`'s business, and it is
    not judged twice.

    Five per-layer outcomes, combined worst-first:

    * absent from **pre**: `skipped` naming the layer. There was nothing to protect, and that is
      not a pass. Where it is the only declared layer the whole check is `skipped`; alongside a
      layer that did pass it is a `warn`, because a clean verdict over an incomplete set is the
      green tick this package exists to prevent.
    * absent from **post**: `fail`. A protected layer the step did not carry forward is a broken
      promise whether or not the step aggregated.
    * present in both, but no cell is shared: no pair of values exists to compare. `skipped` where
      the contract declared the aggregation that explains it, `warn` where it did not -- never a
      pass, and never a `fail` about values nobody measured.
    * present in both, values changed over the retained region: `fail`.
    * present in both, values agree over the retained region: `pass`.

    A dtype change is reported and never judged on its own: `float32` to `float64` preserves every
    value, and a narrowing that loses one would move the row sums, where it is caught as a change.
    """
    check_id = PROTECTED_LAYERS
    section = _section(contract)
    if section is None:
        return _skipped(check_id, "no `diff:` section in the contract", "section_absent")
    if "protected_layers" not in section:
        return _skipped(check_id, "`diff.protected_layers` is not declared in the contract", "key_absent")

    declared = section["protected_layers"]
    listed_layers = isinstance(declared, Sequence) and not isinstance(declared, str)
    if declared is None or (listed_layers and not declared):
        return _skipped(
            check_id,
            "`diff.protected_layers` declares no layer, so no layer was compared",
            "nothing_declared",
        )
    if isinstance(declared, str) or not isinstance(declared, Sequence):
        return CheckResult(
            check_id,
            Status.WARN,
            f"`diff.protected_layers` is {declared!r}, which is not a list of layer names, "
            f"so nothing was compared",
            {"reason": "protected_layers_unusable"},
        )

    names = sorted({str(name) for name in declared})
    axes = _axes(pre, post)
    aggregated = _aggregation_key(section)[1]
    entries = [_compare_layer(pre, post, name, axes, aggregated=aggregated) for name in names]
    details: dict[str, Any] = {
        "protected_layers": names,
        "n_shared_obs": len(axes.shared_obs),
        "n_shared_var": len(axes.shared_var),
        "layers": [{**entry, "status": str(entry["status"])} for entry in entries],
        "layers_pre": sorted(_layer_names(pre)),
        "layers_post": sorted(_layer_names(post)),
    }

    by_status = {
        status: [entry["layer"] for entry in entries if entry["status"] is status]
        for status in (Status.FAIL, Status.WARN, Status.SKIPPED, Status.PASS)
    }
    changed = [entry for entry in entries if entry["reason"] == "values_changed"]
    summary = ", ".join(f"{entry['layer']} {entry['reason']}" for entry in entries)

    if by_status[Status.FAIL]:
        broken = len(by_status[Status.FAIL])
        headline = f"{broken} of {len(names)} protected layer(s) did not survive: {summary}"
        if changed:
            worst = max(entry["max_row_sum_difference"] for entry in changed)
            headline += f"; largest row-sum difference {worst:.6f}"
        return CheckResult(check_id, Status.FAIL, headline, details)
    if by_status[Status.WARN]:
        return CheckResult(
            check_id, Status.WARN, f"a protected layer could not be compared: {summary}", details
        )
    if by_status[Status.SKIPPED] and not by_status[Status.PASS]:
        skipped_names = by_status[Status.SKIPPED]
        listed = named_values(skipped_names, len(skipped_names))
        skips = [entry for entry in entries if entry["status"] is Status.SKIPPED]
        if all(entry["reason"] == "layer_absent_in_pre" for entry in skips):
            return _skipped(
                check_id,
                f"the pre file has no layer {listed}, so there was nothing to protect",
                "layers_absent_in_pre",
            )
        return _skipped(
            check_id,
            f"no cell is shared between the two files, as the declared aggregation implies, so "
            f"layer {listed} holds no pair of values to compare",
            "not_comparable_under_aggregation",
        )
    if by_status[Status.SKIPPED]:
        return CheckResult(
            check_id,
            Status.WARN,
            f"{len(by_status[Status.PASS])} of {len(names)} protected layer(s) are unchanged, but the "
            f"pre file has no layer "
            f"{named_values(by_status[Status.SKIPPED], len(by_status[Status.SKIPPED]))}, "
            f"so that one was not compared",
            details,
        )
    return CheckResult(
        check_id,
        Status.PASS,
        f"{len(names)} protected layer(s) unchanged in value: {', '.join(names)}",
        details,
    )


# ----------------------------------------------------------------------------- density


def _region_blocks(
    view: Any, row_positions: np.ndarray | None, column_positions: np.ndarray | None
) -> Iterator[Any]:
    """Each selected piece of a sub-region, as its own `MatrixView`, in ascending row order.

    The region is read one row chunk at a time and each selected sub-block is handed straight
    back to `matrix.view`, so a sparse block stays sparse, a backed source is read exactly as a
    whole-matrix reduction would read it, and nothing is ever densified. `row_positions` must be
    ascending; `None` on an axis means "all of it".
    """
    for start, block in view.row_chunks():
        rows_here = int(block.shape[0])
        if rows_here == 0:
            continue
        with warnings.catch_warnings():
            # Fancy-indexing a CSC block can draw scipy's efficiency warning, which is true and
            # not the user's problem; the cost is noted in `check_density`.
            warnings.simplefilter("ignore", sparse.SparseEfficiencyWarning)
            if row_positions is not None:
                local = row_positions[(row_positions >= start) & (row_positions < start + rows_here)] - start
                if local.size == 0:
                    continue
                block = block[local]
            if column_positions is not None:
                block = block[:, column_positions]
        yield matrix.view(block, name=view.name)


def _count_nonzero_region(
    view: Any, row_positions: np.ndarray | None, column_positions: np.ndarray | None
) -> int:
    """Values that are not zero inside a sub-region.

    Never the stored `nnz`: that counts *stored* entries, stored zeros included, so a step that writes
    zeros in place would look like it changed nothing (verified in docs/plan.md: stored 2,
    actually non-zero 1).
    """
    if row_positions is None and column_positions is None:
        return view.count_nonzero()
    return sum(block.count_nonzero() for block in _region_blocks(view, row_positions, column_positions))


class _Reductions(NamedTuple):
    """What one region of one matrix measures: the four readings values are compared on."""

    n_nonzero: int
    extrema: tuple[float, float] | None
    row_sums: np.ndarray
    column_sums: np.ndarray


def _column_sums(view: Any) -> np.ndarray:
    """Per-column sums of one view, from the reading the adapter actually has: `mean * n`.

    `scguard.matrix` exposes no `column_sums()`, and recovering it from `column_moments()` is
    exact enough to be worth it: swept over six value populations, three storage formats and
    four chunk sizes, this agrees with an exact float64 reference to 2.2e-16 relative at worst
    (see `VALUE_RTOL`). A column with no values at all reports `nan` for its mean, so an empty
    block contributes zero rather than a `nan` that would travel; a `nan` *value* still
    propagates, which is the point of having it.
    """
    moments = view.column_moments()
    counts = np.asarray(moments.n, dtype=np.float64)
    sums = np.asarray(moments.mean, dtype=np.float64) * counts
    return np.where(counts > 0, sums, 0.0)


def _region_reductions(
    view: Any, row_positions: np.ndarray | None, column_positions: np.ndarray | None
) -> _Reductions:
    """All four reductions over a region, in one walk of it.

    Each is the adapter's own: the non-zero count sums over the pieces, the extrema take the
    least minimum and the greatest maximum, the row sums concatenate -- a row's sum never
    spans a chunk, so these are the same numbers a whole-matrix `row_sums()` would give for
    those rows, bit for bit -- and the column sums add, since a column's total is the total of
    its pieces. Measured, the sub-region path and the whole-matrix path return *identical*
    column sums for the same rows and columns, in every format and at every chunk size tried.
    """
    if row_positions is None and column_positions is None:
        return _Reductions(view.count_nonzero(), view.extrema(), view.row_sums(), _column_sums(view))

    n_nonzero = 0
    low, high = math.inf, -math.inf
    seen = False
    pieces: list[np.ndarray] = []
    columns: np.ndarray | None = None
    for block in _region_blocks(view, row_positions, column_positions):
        n_nonzero += block.count_nonzero()
        pair = block.extrema()
        if pair is not None:
            low, high, seen = min(low, pair[0]), max(high, pair[1]), True
        pieces.append(block.row_sums())
        piece = _column_sums(block)
        columns = piece if columns is None else columns + piece
    return _Reductions(
        n_nonzero,
        (low, high) if seen else None,
        np.concatenate(pieces) if pieces else np.zeros(0, dtype=np.float64),
        columns if columns is not None else np.zeros(0, dtype=np.float64),
    )


def check_density(pre: Any, post: Any, contract: Contract) -> CheckResult:
    """`diff.density` -- the matrix did not thin out (or fill in) across the step.

    Density, never `nnz`: HVG selection on a measured fixture took non-zeros from 258 848 to
    25 756, a 90% drop, while density over the retained region did not move. And
    `count_nonzero()`, never the stored `nnz`, so a step that writes explicit zeros in place cannot look
    like it changed nothing.

    **Which region is compared is decided here and always reported.** Over a subset it is the
    intersection of retained obs and var ids, which is the only apples-to-apples region: a subset
    keeps the densest genes, so its own density rises against pre's whole matrix for no reason
    worth reporting. Two cases make that region unusable, and both fall back to measuring each
    file over its own shape, with `details["region"]` saying so:

    * `diff.obs_aggregated_by` is set. Post's rows are groups, not cells, so there is no
      intersection to take: measured, `0 x 2000`, whose density is a division by zero rather
      than a density of zero.
    * no id is shared on either axis with the key unset -- the same empty region, reached by a
      contract that has not said why. `diff.cell_retention` is where that is a verdict; here it
      is only a reason to measure differently, so the two checks stay independent. In that one
      case the two densities are over *different regions*, so this check reports `warn` with both
      numbers and judges neither way: a pass would contradict `diff.cell_retention`'s fail on the
      same evidence in the same run, and a fail would be a verdict on a comparison nobody made.

    A **drop** past `diff.max_density_drop` is a `fail`; the bound is inclusive, so a drop of
    exactly the bound passes. A **rise** past the same magnitude is a `warn`, not a silent pass:
    `max_density_drop` is one-sided, and summing 30 cells per donor fills zeros in -- measured,
    density went 0.3099 to 1.0000, a rise of 0.6901, a near-total change in the matrix's
    character that a one-sided bound is blind to. Expected of a sum, suspicious of anything else.

    One cost to know: over a *backed CSC* file, selecting rows in chunks re-reads much of the
    matrix (see `matrix.row_chunks`). anndata writes CSR by default, so this is slow, not wrong.
    """
    check_id = DENSITY
    section = _section(contract)
    if section is None:
        return _skipped(check_id, "no `diff:` section in the contract", "section_absent")
    if "max_density_drop" not in section:
        return _skipped(check_id, "`diff.max_density_drop` is not declared in the contract", "key_absent")
    bound = as_real(section["max_density_drop"])
    if bound is None:
        return _unusable_threshold(check_id, "max_density_drop", section["max_density_drop"])

    key, declared = _aggregation_key(section)
    if declared and not isinstance(key, str):
        return CheckResult(
            check_id,
            Status.WARN,
            f"`diff.obs_aggregated_by` is {key!r}, which is not the name of an `obs` column, so the "
            f"comparable region could not be established and nothing was judged",
            {"reason": "aggregation_key_unusable", "aggregated_by": str(key)},
        )

    axes = _axes(pre, post)
    shared_obs, shared_var = axes.shared_obs, axes.shared_var

    if declared:
        region, region_reason = "whole_shape", "aggregated"
    elif not shared_obs or not shared_var:
        region, region_reason = "whole_shape", "intersection_empty"
    else:
        region, region_reason = "intersection", "retained_ids"

    details: dict[str, Any] = {
        "region": region,
        "region_reason": region_reason,
        "aggregated_by": key if declared else None,
        "n_shared_obs": len(shared_obs),
        "n_shared_var": len(shared_var),
        "shape_pre": [int(pre.n_obs), int(pre.n_vars)],
        "shape_post": [int(post.n_obs), int(post.n_vars)],
        "max_density_drop": bound,
    }

    try:
        if region == "intersection":
            pre_count = _count_nonzero_region(
                matrix.view(pre.X), _positions(axes.pre_obs, shared_obs), _positions(axes.pre_var, shared_var)
            )
            post_count = _count_nonzero_region(
                matrix.view(post.X),
                _positions(axes.post_obs, shared_obs),
                _positions(axes.post_var, shared_var),
            )
            pre_entries = post_entries = len(shared_obs) * len(shared_var)
        else:
            pre_count = matrix.view(pre.X).count_nonzero()
            post_count = matrix.view(post.X).count_nonzero()
            pre_entries = int(pre.n_obs) * int(pre.n_vars)
            post_entries = int(post.n_obs) * int(post.n_vars)
    except matrix.MatrixError as exc:
        return CheckResult(
            check_id,
            Status.WARN,
            f"a matrix could not be read, so no density was measured: {exc}",
            {**details, "reason": "matrix_unreadable"},
        )

    details.update(
        n_nonzero_pre=pre_count,
        n_nonzero_post=post_count,
        n_entries_pre=pre_entries,
        n_entries_post=post_entries,
    )

    if pre_entries == 0 or post_entries == 0:
        # An empty region has no density, and that is not a density of zero. Never a division.
        return CheckResult(
            check_id,
            Status.WARN,
            f"the compared region is empty ({region}: {pre_entries} pre entries, {post_entries} post "
            f"entries), so density has no denominator and nothing was judged",
            {**details, "reason": "region_empty", "density_pre": None, "density_post": None},
        )

    density_pre = pre_count / pre_entries
    density_post = post_count / post_entries
    change = density_post - density_pre
    details.update(density_pre=density_pre, density_post=density_post, density_change=change)
    where = (
        f"over the {len(shared_obs)} x {len(shared_var)} intersection of retained ids"
        if region == "intersection"
        else f"over each file's own shape ({'aggregation declared' if declared else 'no shared ids'})"
    )
    measured = f"density {density_pre:.4f} -> {density_post:.4f} ({change:+.4f}) {where}"

    if region_reason == "intersection_empty":
        # Each file was measured over its own shape because nothing else was available, and the
        # contract has not said why that is. Two densities over two different regions are not a
        # comparison, so neither verdict is earned: a pass here would contradict
        # `diff.cell_retention`'s fail on the same evidence in the same run.
        return CheckResult(
            check_id,
            Status.WARN,
            f"{measured}; no id is shared on at least one axis and the contract has not said why, so "
            f"the two densities were measured over different regions and are not comparable. Nothing "
            f"was judged against `diff.max_density_drop` {bound:.4f} -- `diff.obs_aggregated_by` is the "
            f"key that would make these two numbers mean something",
            {**details, "reason": "region_not_comparable"},
        )
    if -change > bound:
        return CheckResult(
            check_id,
            Status.FAIL,
            f"{measured}: a drop of {-change:.4f} is past `diff.max_density_drop` {bound:.4f}",
            {**details, "reason": "density_dropped"},
        )
    if change > bound:
        return CheckResult(
            check_id,
            Status.WARN,
            f"{measured}: a rise of {change:.4f} is past `diff.max_density_drop` {bound:.4f}, which is a "
            f"one-sided bound -- expected of an aggregating sum, suspicious of anything else",
            {**details, "reason": "density_rose"},
        )
    return CheckResult(
        check_id, Status.PASS, f"{measured}, within `diff.max_density_drop` {bound:.4f}", details
    )


# ------------------------------------------------------------------ counts conserved


def _row_group_labels(column: Any) -> tuple[list[str | None], int]:
    """Each row's group label as a string, `None` where the cell is null, in row order.

    `scguard.values.column_values` drops the nulls, which is right for judging a column's values
    and wrong here: this needs to know *which rows* belong to which group, so the alignment has
    to survive. The `to_numpy(dtype=object)` decoding is the same one, so a pandas Categorical
    and the object column it came from still read identically.
    """
    is_null = np.asarray(column.isna(), dtype=bool)
    objects = np.asarray(column.to_numpy(dtype=object), dtype=object)
    labels = [None if null else str(value) for null, value in zip(is_null, objects, strict=True)]
    return labels, int(is_null.sum())


def _conserved_entry(
    pre: Any,
    post: Any,
    name: str,
    *,
    axes: _Axes,
    pre_rows: np.ndarray,
    post_rows: np.ndarray,
    shared_var: Sequence[str],
) -> dict[str, Any]:
    """One layer's conservation entry: its status, why, and every number behind it."""
    entry: dict[str, Any] = {"layer": name}
    if name not in _layer_names(pre):
        entry.update(status=Status.SKIPPED, reason="layer_absent_in_pre")
        return entry
    if name not in _layer_names(post):
        # `diff.protected_layers` already fails on this, and one broken promise is one verdict.
        entry.update(status=Status.SKIPPED, reason="layer_absent_in_post")
        return entry

    try:
        pre_view = matrix.view(pre.layers[name], name=f"layers[{name!r}]")
        post_view = matrix.view(post.layers[name], name=f"layers[{name!r}]")
    except matrix.MatrixError as exc:
        entry.update(status=Status.WARN, reason="layer_unreadable", error=str(exc))
        return entry

    pre_cols = _positions(axes.pre_var, shared_var)
    post_cols = _positions(axes.post_var, shared_var)
    whole_pre = len(pre_rows) == pre_view.shape[0] and len(pre_cols) == pre_view.shape[1]
    whole_post = len(post_rows) == post_view.shape[0] and len(post_cols) == post_view.shape[1]
    pre_region = _region_reductions(
        pre_view, None if whole_pre else pre_rows, None if whole_pre else pre_cols
    )
    post_region = _region_reductions(
        post_view, None if whole_post else post_rows, None if whole_post else post_cols
    )

    order = sorted(shared_var)
    pre_sums = _aligned_sums(pre_region.column_sums, [axes.pre_var[i] for i in pre_cols], order)
    post_sums = _aligned_sums(post_region.column_sums, [axes.post_var[i] for i in post_cols], order)
    agreement = _compare_vectors(pre_sums, post_sums)

    pre_total = float(np.nansum(pre_sums))
    post_total = float(np.nansum(post_sums))
    entry.update(
        n_genes_compared=len(order),
        n_genes_with_changed_sum=agreement.n_changed,
        max_column_sum_difference=agreement.max_difference,
        max_column_sum_relative_difference=agreement.max_relative,
        n_genes_nan_in_both=agreement.n_nan_both,
        n_genes_nan_in_one=agreement.n_nan_one_side,
        total_pre=pre_total,
        total_post=post_total,
        total_ratio=(post_total / pre_total) if pre_total else None,
        value_rtol=VALUE_RTOL,
        status=Status.PASS if agreement.agree else Status.FAIL,
        reason="conserved" if agreement.agree else "counts_not_conserved",
    )
    return entry


def _conservation_diagnosis(entry: Mapping[str, Any], cells_per_group: float) -> str:
    """The shape of the damage, named only when the measured numbers support naming it.

    A guess dressed as a finding is worse than no finding, so each of these is reported as what
    the numbers look like, and the numbers are always there beside it.
    """
    if entry.get("n_genes_nan_in_one"):
        return (
            f"{entry['n_genes_nan_in_one']} gene(s) hold a NaN total on exactly one side, which is "
            f"what an aggregation that divided by an empty group looks like"
        )
    ratio = entry.get("total_ratio")
    if not isinstance(ratio, float) or not math.isfinite(ratio) or ratio == 0.0:
        return ""
    if cells_per_group > 1 and abs(ratio * cells_per_group - 1.0) <= 0.01:
        return (
            f"post holds {ratio:.6f} of pre's total and {cells_per_group:.1f} cells went into the "
            f"average group, so this is what a mean where a sum was meant looks like"
        )
    nearest = round(ratio)
    if nearest >= 2 and abs(ratio - nearest) <= 0.01:
        return f"post holds {ratio:.4f}x pre's total, as if every cell were counted {nearest} times"
    return f"post holds {ratio:.6f} of pre's total"


def check_counts_conserved(pre: Any, post: Any, contract: Contract) -> CheckResult:
    """`diff.counts_conserved` -- an aggregating step moved the counts, it did not change them.

    docs/plan.md calls this "the strongest check in the whole tool: exact, needs no threshold",
    and it is the one verdict `diff.protected_layers` cannot give. Under a declared aggregation no
    cell is shared, so that check correctly stands down -- which leaves the aggregation itself,
    the step where the damage happens, judged by nothing else. Measured: a pseudobulk that took a
    `.mean()` where a `.sum()` was meant deflates every count 30-fold and `scguard diff`'s entire
    output is byte-identical to the correct sum's, exit code included. So are a double count and
    an aggregation that introduced a NaN.

    **What it compares:** per-gene column sums of each layer named in `diff.protected_layers`,
    over the pre cells that belong to a group post actually has, against the same genes in post.
    Summing a group's cells cannot change a gene's total, whatever the groups are, so this needs
    no convention of its own beyond the aggregation the contract already declared, and no
    threshold beyond the noise floor between two readings of the same numbers (`VALUE_RTOL`).

    **What it deliberately does not judge:**

    * **Anything but an aggregation.** With `diff.obs_aggregated_by` unset the check is `skipped`:
      `diff.protected_layers` then compares those same layers cell by cell, which is strictly
      stronger, and conservation would add nothing but a second chance to disagree.
    * **`X` itself.** After an aggregating step post's `X` may legitimately be a different
      representation of the data -- normalised, scaled, log'd -- and v1 has no contract key that
      says whether it is, so judging its totals would mean guessing. The contract names which
      matrices carry a promise, and those are the ones measured.
    * **Groups post dropped.** Only pre cells whose group survived are summed, so a lost donor
      does not land here as well: that is `diff.cell_retention`'s verdict, and it is not given
      twice. A cell whose group label is null is outside every group and is excluded too, with
      the count reported.
    """
    check_id = COUNTS_CONSERVED
    section = _section(contract)
    if section is None:
        return _skipped(check_id, "no `diff:` section in the contract", "section_absent")

    key, declared = _aggregation_key(section)
    if "obs_aggregated_by" not in section:
        # Absent and explicit `null` mean the same thing to every other check here, and they still
        # do -- both skip. They are reported apart only so an empty `diff:` section reads the same
        # way for all five ids: the key that would have made this check run is named as absent.
        return _skipped(check_id, "`diff.obs_aggregated_by` is not declared in the contract", "key_absent")
    if not declared:
        return _skipped(
            check_id,
            "`diff.obs_aggregated_by` declares no aggregating step, so no conservation of counts is "
            "claimed; `diff.protected_layers` compares those layers value by value instead",
            "not_an_aggregation",
        )
    if "protected_layers" not in section:
        return _skipped(
            check_id,
            "`diff.protected_layers` is not declared in the contract, so no matrix carries a promise "
            "to conserve",
            "key_absent",
        )
    layers = section["protected_layers"]
    listed = isinstance(layers, Sequence) and not isinstance(layers, str)
    if layers is None or (listed and not layers):
        return _skipped(
            check_id, "`diff.protected_layers` declares no layer, so nothing was summed", "nothing_declared"
        )
    if not listed:
        return CheckResult(
            check_id,
            Status.WARN,
            f"`diff.protected_layers` is {layers!r}, which is not a list of layer names, so nothing "
            f"was summed",
            {"reason": "protected_layers_unusable"},
        )

    try:
        levels, source, extra = _obs_universe(pre, section, check_id)
    except _ContractProblem as problem:
        # The same reading `diff.cell_retention` fails about; here it only means the groups could
        # not be established, and a check that could not run never reports a verdict on the data.
        return CheckResult(
            check_id,
            Status.WARN,
            f"{problem.result.message}, so no group was established and no total was compared",
            {**problem.result.details, "reason": "aggregation_key_unusable"},
        )

    axes = _axes(pre, post)
    names = sorted({str(name) for name in layers})
    matched = sorted(set(levels) & set(axes.post_obs))
    group_labels, n_null = _row_group_labels(pre.obs[key])
    wanted = set(matched)
    pre_rows = np.array(
        sorted(position for position, label in enumerate(group_labels) if label in wanted), dtype=np.intp
    )
    post_rows = _positions(axes.post_obs, matched)

    details: dict[str, Any] = {
        "aggregated_by": key,
        "protected_layers": names,
        "universe_source": source,
        "n_groups_matched": len(matched),
        "n_groups_in_pre": len(levels),
        "n_cells_counted": int(pre_rows.size),
        "n_cells_in_pre": int(pre.n_obs),
        "n_null_in_aggregation_column": extra.get("n_null_in_aggregation_column", n_null),
        "n_shared_var": len(axes.shared_var),
        "shape_pre": [int(pre.n_obs), int(pre.n_vars)],
        "shape_post": [int(post.n_obs), int(post.n_vars)],
    }

    if not matched:
        return CheckResult(
            check_id,
            Status.WARN,
            f"no post obs id matches a level of {source}, so there is no group whose total could be "
            f"compared; `diff.cell_retention` is where that is a verdict",
            {**details, "reason": "no_matched_levels"},
        )
    if not axes.shared_var:
        return CheckResult(
            check_id,
            Status.WARN,
            "no gene id is shared between the two files, so no gene's total could be compared",
            {**details, "reason": "no_shared_var_ids"},
        )
    if pre_rows.size == 0:
        return CheckResult(
            check_id,
            Status.WARN,
            f"no pre cell belongs to any of the {len(matched)} matched group(s), so there was nothing to sum",
            {**details, "reason": "region_empty"},
        )

    entries = [
        _conserved_entry(
            pre, post, name, axes=axes, pre_rows=pre_rows, post_rows=post_rows, shared_var=axes.shared_var
        )
        for name in names
    ]
    cells_per_group = pre_rows.size / len(matched)
    details.update(
        cells_per_group=cells_per_group,
        layers=[{**entry, "status": str(entry["status"])} for entry in entries],
        layers_pre=sorted(_layer_names(pre)),
        layers_post=sorted(_layer_names(post)),
    )
    by_status = {
        status: [entry["layer"] for entry in entries if entry["status"] is status]
        for status in (Status.FAIL, Status.WARN, Status.SKIPPED, Status.PASS)
    }
    summary = ", ".join(f"{entry['layer']} {entry['reason']}" for entry in entries)
    scope = (
        f"{pre_rows.size} of {int(pre.n_obs)} pre cell(s) summed into {len(matched)} group(s) by "
        f"{key!r} over {len(axes.shared_var)} shared gene(s)"
    )

    if by_status[Status.FAIL]:
        broken = [entry for entry in entries if entry["status"] is Status.FAIL]
        worst = max(broken, key=lambda entry: entry["n_genes_with_changed_sum"])
        diagnosis = _conservation_diagnosis(worst, cells_per_group)
        headline = (
            f"{len(broken)} of {len(names)} protected layer(s) did not conserve counts across the "
            f"declared aggregation ({scope}): {summary}; {worst['n_genes_with_changed_sum']} of "
            f"{worst['n_genes_compared']} gene totals moved in {worst['layer']!r}, largest relative "
            f"difference {worst['max_column_sum_relative_difference']:.6e}"
        )
        if diagnosis:
            headline += f" -- {diagnosis}"
        return CheckResult(check_id, Status.FAIL, headline, details)
    if by_status[Status.WARN]:
        return CheckResult(
            check_id, Status.WARN, f"a layer's totals could not be compared: {summary}", details
        )
    if by_status[Status.SKIPPED] and not by_status[Status.PASS]:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            f"no declared layer was present in both files to sum: {summary}",
            {**details, "reason": "layers_absent"},
        )
    if by_status[Status.SKIPPED]:
        return CheckResult(
            check_id,
            Status.WARN,
            f"{len(by_status[Status.PASS])} of {len(names)} protected layer(s) conserved their counts "
            f"({scope}), but {summary}, so that one was not summed",
            details,
        )
    return CheckResult(
        check_id,
        Status.PASS,
        f"counts conserved in {len(names)} protected layer(s) across the declared aggregation "
        f"({scope}): every gene total carried across to within {VALUE_RTOL:g} relative",
        details,
    )


# ------------------------------------------------------------------------------ the runner

#: The checks `scguard diff` runs. Order here is irrelevant: output is sorted by id.
DIFF_CHECKS: tuple[Callable[[Any, Any, Contract], CheckResult], ...] = (
    check_cell_retention,
    check_gene_retention,
    check_protected_layers,
    check_density,
    check_counts_conserved,
)


def run_diff_checks(
    pre: Any,
    post: Any,
    contract: Contract,
    checks: Sequence[Callable[[Any, Any, Contract], CheckResult]] | None = None,
) -> list[CheckResult]:
    """Run every `diff` check and collect its result. Pure: no printing, no mutation, no exit.

    The same guard as `scguard.checks.run_checks`: a check that vanished or doubled up would
    read as green, which is the one outcome this tool exists to prevent.
    """
    # Imported here, not at module scope: `scguard.checks` imports this module, so a top-level
    # import of the package would be a cycle.
    from scguard.checks import CheckRegistryError

    selected = DIFF_CHECKS if checks is None else checks
    results = [check(pre, post, contract) for check in selected]

    produced = [result.id for result in results]
    repeated = sorted({check_id for check_id in produced if produced.count(check_id) > 1})
    if repeated:
        raise CheckRegistryError(f"two checks reported the same id: {', '.join(repeated)}")
    unknown = sorted(set(produced) - set(DIFF_CHECK_IDS))
    if unknown:
        raise CheckRegistryError(f"check id not in the diff registry: {', '.join(unknown)}")
    if checks is None:
        missing = [check_id for check_id in DIFF_CHECK_IDS if check_id not in produced]
        if missing:
            raise CheckRegistryError(f"registered diff check did not run: {', '.join(missing)}")
    return results


__all__ = [
    "CELL_RETENTION",
    "COUNTS_CONSERVED",
    "DENSITY",
    "DIFF_CHECKS",
    "DIFF_CHECK_IDS",
    "GENE_RETENTION",
    "PROTECTED_LAYERS",
    "VALUE_RTOL",
    "check_cell_retention",
    "check_counts_conserved",
    "check_density",
    "check_gene_retention",
    "check_protected_layers",
    "run_diff_checks",
]
