"""`diff` checks: what a pipeline step preserved between two files.

`check` judges one file against a contract. `diff` judges a *step*, and that is harder, because
nothing tells the tool what the step was meant to be. A cell disappearing is data loss if the
step was a normalisation and the whole point if it was a QC filter. One contract key carries that
difference -- `diff.obs_aggregated_by` -- and every check here is told by it.

**The convention each check assumes, and how it establishes it** (docs/plan.md, "Assumed
conventions"):

* `diff.orientation_plausible` assumes nothing, and it is the only check here not gated by the
  contract. Every other check reads `obs` as cells and `var` as genes; anndata writes a
  genes-by-cells file without a murmur, and on a *consistently transposed pair* the two retention
  checks then measure the wrong axis against the wrong bound and come back green. Measured, on a
  step that really lost two thirds of its cells: `cell retention 1.0000` over the gene axis, and
  the true `0.3333` arriving as a gene retention against the ten-times-lower gene floor, for an
  exit code of 0. (Two of that run's greens were *true*: `diff.density` and
  `diff.protected_layers` are invariant under a consistent transposition, because both intersect
  the two axes and compare the same entries either way round. `diff.counts_conserved` was saved
  by nothing principled -- `adata.T` moves the aggregation key off `obs`, so the lookup fails.)
  This check reads each file's identifiers -- through the *same* `integrity.read_orientation`
  that `scguard check` uses, never a second heuristic for one question -- and reports whether
  that convention holds. The reading is taken **once per run**, in `run_diff_checks`, and handed
  to every check that depends on it, so one report can never carry two readings of one pair.
* **The three axis-dependent checks consult that reading before they pass.** `cell_retention`,
  `gene_retention` and `counts_conserved` name an axis in the claim they make, so where the
  reading does not come back `pass` each reports its measured number as a `warn` with
  `details["reason"] == "orientation_unestablished"` -- the id and the number unchanged, the
  entitlement to the name withdrawn (docs/plan.md: *a check that cannot measure what it claims
  does not pass*). `density` and `protected_layers` do **not** warn: both intersect the two axes
  and compare the same entries either way round, measured invariant (`0.3315 -> 0.3315` upright
  and transposed), so warning them would be a false claim of its own in the other direction.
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
  aggregated pre's cells into post's groups. Summing a group's cells cannot change that group's
  per-gene total, whatever the groups are, so **each group's cells must sum to that group's own
  row** -- no threshold, no convention of its own. It exists because `diff.protected_layers`
  correctly stands down under an aggregation (no cell is shared, so no pair of values exists),
  which leaves the aggregation itself -- the step where a `.mean()` for a `.sum()`, a double
  count, a `nan` or a mislabelled row does its damage -- judged by nothing else. docs/plan.md
  calls it "the strongest check in the whole tool"; comparing *pooled* totals instead of each
  group's own was what kept it from being that, because the pool is blind to every
  mis-assignment, which is the whole of the `groupby`-order family of bugs.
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
from scguard.checks import integrity
from scguard.results import CheckResult, Status
from scguard.values import MAX_NAMED_VALUES, as_real, column_values, named_values

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

ORIENTATION = "diff.orientation_plausible"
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
    # Appended by stage 5, at the end, because that is the operation this surface permits.
    ORIENTATION,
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


def _frame_columns(frame: Any) -> list[str]:
    """A `pandas.DataFrame`'s column names as strings, or `[]` for anything that has none.

    Deliberately forgiving: it is asked about `pre.var` only to *explain* a failure that has
    already been established, so a pre object without one must not turn that explanation into a
    crash.
    """
    return [str(name) for name in getattr(frame, "columns", ())]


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


def _label_counts(labels: Sequence[str]) -> dict[str, int]:
    """How many rows carry each label. The question `n_post` beside `n_post_distinct` asks."""
    counts: dict[str, int] = {}
    for label in labels:
        counts[label] = counts.get(label, 0) + 1
    return counts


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
        # The same key on the other axis is the one cause worth naming: recommending the key the
        # user already set helps nobody, and a file stored genes x cells puts the cell metadata in
        # `var` (docs/plan.md, convention C -- "the quietest of the lot"). One clause, no
        # heuristic: `diff.orientation_plausible` is where a transposed file is a verdict, and
        # this check does not render one of its own.
        on_var = value in _frame_columns(getattr(pre, "var", None))
        wrong_axis = (
            "; it *is* a column of the pre file's `var`, so the two axes may be the other way "
            "round -- a file stored genes x cells carries its cell metadata in `var`, and "
            "`diff.orientation_plausible` in this run -- and `integrity.orientation_plausible` "
            "under `scguard check` -- is where that is a verdict"
            if on_var
            else ""
        )
        raise _ContractProblem(
            CheckResult(
                check_id,
                Status.FAIL,
                f"`diff.obs_aggregated_by` names {value!r}, which is not a column of the pre file's "
                f"`obs` ({len(columns)} column(s): {listed or 'none'}){wrong_axis}",
                {
                    "reason": "aggregation_column_absent",
                    "aggregated_by": value,
                    "obs_columns": sorted(columns)[:MAX_NAMED_COLUMNS],
                    "n_obs_columns": len(columns),
                    "aggregation_column_in_var": on_var,
                },
            )
        )

    values, n_null = column_values(pre.obs[value])
    levels = sorted({str(level) for level in values})
    return levels, f"levels of pre.obs[{value!r}]", {"n_null_in_aggregation_column": n_null}


# ----------------------------------------------------------------------- retention checks


# --------------------------------------------------------- the precondition the rest rest on

#: How each side of the pair is described, keyed by the reason `integrity.read_orientation`
#: returned. Every reason in `integrity`'s decision table has an entry here, plus the
#: `internal_error` that only a raising index produces; a test holds that list and this one
#: together, so appending a reason there cannot leave a raw code in a user's message.
_SIDE_PHRASE: dict[str, str] = {
    "cells_x_genes": "reads as stored cells x genes",
    "obs_is_cells_var_unknown": "reads as stored cells x genes, on obs alone",
    "var_is_genes_obs_unknown": "reads as stored cells x genes, on var alone",
    "axes_swapped": "is stored genes x cells -- its obs carries gene identifiers and its var cell ones",
    "obs_carries_gene_identifiers": "carries gene identifiers on obs, whatever var holds",
    "var_carries_cell_identifiers": "carries cell identifiers on var, whatever obs holds",
    "indeterminate": "could not be read either way",
    "conflicting_evidence": "carries contradictory evidence about which axis is which",
    "internal_error": "could not be read at all: its labels raised",
}

#: The pair's verdict is the worse of the two files': a comparison is no more trustworthy than
#: its least trustworthy side. Index into this, never a comparison of the enum's strings.
_SEVERITY_ORDER: tuple[Status, ...] = (Status.PASS, Status.WARN, Status.FAIL)

#: What the worst status is called in a reason code, so the code says which of the two cases it
#: is without a consumer parsing the message. Append-only, like every other reason here.
_SEVERITY_WORD: dict[Status, str] = {Status.FAIL: "transposed", Status.WARN: "unestablished"}

#: The `details["reason"]` an axis-dependent check carries when it measured a number it is not
#: entitled to name. One code for both causes -- a transposed pair and an unreadable one -- because
#: the consumer's question is the same either way ("is this number about the axis it says?"), and
#: `details["orientation_reason"]` beside it says which of the two it was. A consumer surface:
#: append-only, never renamed, exactly like the ids.
UNESTABLISHED_REASON = "orientation_unestablished"

#: The advice each verdict ends with. Said, never done -- plan.md forbids auto-fixing and
#: forbids writing to either file. A `warn` gets different advice from a `fail` on purpose:
#: nothing established that such a file is transposed, so telling its owner to transpose it
#: would be the confident wrong instruction this check exists to prevent.
_FAIL_REMEDY = "transpose {pronoun} (`adata.T`) before writing, or run `scguard check` on each file first"
_WARN_REMEDY = (
    "give the axes identifiers this can tell apart, or run `scguard check` on each file to see "
    "the same evidence against the file on its own"
)


def _side_reading(adata: Any) -> integrity.OrientationReading:
    """One file's reading, with a raising index turned into a `warn`-shaped one.

    A file whose labels cannot be read is not a file whose orientation is fine: it comes back
    as the same `warn` an indeterminate axis does, carrying the error in place of evidence.
    """
    try:
        return integrity.read_orientation(adata)
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        empty = {"reading": "unknown", "error": error}
        return integrity.OrientationReading(Status.WARN, "internal_error", dict(empty), dict(empty))


def _side_clause(name: str, adata: Any, reading: integrity.OrientationReading) -> str:
    """`pre is stored genes x cells ... (obs: ...; var: ...)` -- the evidence, never the shape."""
    clause = f"{name} {_SIDE_PHRASE[reading.reason]}"
    if reading.reason == "internal_error":
        return f"{clause} ({reading.obs['error']})"
    obs = integrity.orientation_evidence_phrase(reading.obs)
    var = integrity.orientation_evidence_phrase(reading.var)
    rows, cols = adata.shape
    # The shape is printed last and labelled, so a reader can see it was context and not the reason.
    return f"{clause} (obs: {obs}; var: {var}; shape {rows} x {cols}, not used as evidence)"


def _side_details(reading: integrity.OrientationReading) -> dict[str, Any]:
    return {
        "status": reading.status,
        "reason": reading.reason,
        "obs_reading": reading.obs.get("reading"),
        "var_reading": reading.var.get("reading"),
        "obs": reading.obs,
        "var": reading.var,
    }


class _PairOrientation(NamedTuple):
    """Both files' orientation readings and the verdict the pair takes from them.

    **One reading per run.** Four checks here depend on which axis is which -- the orientation
    check that reports it and the three that are only entitled to their numbers if it holds --
    and three or four separate reads of the same two files could in principle disagree, which is
    the bug class this package exists to catch committed by the package itself. `run_diff_checks`
    reads it once and hands the same value to each of them; a check called on its own reads it
    for itself, lazily, so a `skipped` verdict still costs nothing.
    """

    pre: integrity.OrientationReading
    post: integrity.OrientationReading
    status: Status
    reason: str
    #: Which side(s) the pair's status came from: `('pre',)`, `('post',)` or both.
    affected: tuple[str, ...]

    @property
    def established(self) -> bool:
        """Did both files read as stored cells x genes?

        `pass` and nothing else. An unreadable pair is not an upright one -- the axis is
        unestablished either way, and `integrity.orientation_plausible`'s rule is that a file
        whose orientation cannot be read never comes back `pass`.
        """
        return self.status is Status.PASS


def _read_pair_orientation(pre: Any, post: Any) -> _PairOrientation:
    """Read both files once. The pair's status is the worse of the two, as the check reports it."""
    readings = (("pre", _side_reading(pre)), ("post", _side_reading(post)))
    status = max((reading.status for _, reading in readings), key=_SEVERITY_ORDER.index)
    affected = tuple(name for name, reading in readings if reading.status is status)
    if status is Status.PASS:
        reason = "both_cells_x_genes"
    else:
        reason = ("both" if len(affected) == 2 else affected[0]) + f"_{_SEVERITY_WORD[status]}"
    return _PairOrientation(readings[0][1], readings[1][1], status, reason, affected)


def _unreadable_pair(exc: BaseException) -> _PairOrientation:
    """The pair's reading when reading the pair itself raised: `warn`, like one unreadable side.

    `_side_reading` already turns a raising index into a `warn`-shaped reading, so what is left
    for this is the narrow residue -- an error in the pairing rather than in either file. It
    exists because the alternative is a run that raises out of `run_diff_checks` and produces no
    records at all, and a check that reports nothing reads as green to everything downstream.
    """
    error = f"{type(exc).__name__}: {exc}"
    empty = {"reading": "unknown", "error": error}
    side = integrity.OrientationReading(Status.WARN, "internal_error", dict(empty), dict(empty))
    return _PairOrientation(side, side, Status.WARN, "both_unestablished", ("pre", "post"))


def _pair_orientation(pre: Any, post: Any, given: _PairOrientation | None) -> _PairOrientation:
    """The run's reading if the runner passed one down, otherwise this call's own."""
    return given if given is not None else _read_pair_orientation(pre, post)


def _unestablished_phrase(pair: _PairOrientation) -> str:
    """How an axis-dependent check names the reading it could not stand on.

    The same distinction the orientation check's own message makes: a file that reads as
    transposed is a different statement from one that could not be read at all, and neither is
    softened into the other.
    """
    both = len(pair.affected) == 2
    which = "both files" if both else f"the {pair.affected[0]} file"
    if pair.status is Status.FAIL:
        if both:
            # The orientation check's own fail message for this state, word for word: two
            # phrasings for one state is how a reader ends up thinking they are two states.
            return "neither file reads as stored cells x genes"
        return f"{which} does not read as stored cells x genes"
    return f"the orientation of {which} could not be established"


def _unestablished_details(pair: _PairOrientation) -> dict[str, Any]:
    """What an unentitled verdict adds to `details`, for a consumer that branches on codes.

    `reason` is the one code both causes share; `orientation_reason` is the orientation check's
    own code for this pair, so a consumer can tell a transposed pair from an unreadable one
    without parsing prose or correlating two records.
    """
    return {"reason": UNESTABLISHED_REASON, "orientation_reason": pair.reason}


def _reads_orientation(func: Callable[..., CheckResult]) -> Callable[..., CheckResult]:
    """Mark a check as taking `orientation=` -- how `run_diff_checks` knows whom to hand it to.

    An attribute rather than signature inspection: the runner also accepts a caller's own
    `checks` sequence, which may hold plain three-argument callables, and a marker a function
    carries is cheaper and more explicit than guessing from its parameters.
    """
    func.reads_orientation = True  # type: ignore[attr-defined]
    return func


@_reads_orientation
def check_orientation_plausible(
    pre: Any, post: Any, contract: Contract, *, orientation: _PairOrientation | None = None
) -> CheckResult:
    """`diff.orientation_plausible` -- are these two files the kind of thing `diff` compares?

    **What it establishes.** That each file, read on its own identifiers, is stored cells x
    genes: `obs` is cells, `var` is genes. Every other check in this module measures one of
    those axes against a bound written for it, and anndata will write a genes-by-cells file
    without complaining, so until this is settled a `diff.cell_retention` of `1.0000` may be a
    statement about genes. The judgement is `integrity.read_orientation`, the same function
    `integrity.orientation_plausible` reports under `scguard check` -- one question, one
    answer, and a second heuristic here would be the very bug this package exists to catch.

    **The verdict is the worse of the two files'**, because a comparison is no more trustworthy
    than its least trustworthy side:

    * both read as cells x genes -> `pass`;
    * either reads as transposed -> `fail`, naming the side and the remedy. Not a `warn`: the
      five checks that follow cannot measure what they claim on that pair, and the plan's rule
      is that a check which cannot measure what it claims does not pass;
    * otherwise -> `warn`, which is what `integrity.orientation_plausible` reports for a file it
      cannot read ("a file whose orientation cannot be read never comes back `pass`"). A pair is
      not grounds to soften that: two unreadable files are two unestablished preconditions.

    **It is deliberately not behind a contract key,** the only check in this module that is not.
    Every other one judges against a number the user must choose, and an absent number is
    honestly `skipped`. There is no number to choose here, and nothing a contract can say makes
    a transposed pair comparable -- so a key would be a precondition the user has to remember to
    switch on, which is the same silent-pass shape this check exists to remove. The cost of
    always running it is nothing: no matrix is read, in memory or backed.

    **What it does not establish**, in the house style of the module's other limits:

    * *Not that the two files are comparable.* Two upright files can still be incommensurable --
      post's rows may be groups, or drawn from another experiment entirely. Which universe
      post's ids belong to is `diff.cell_retention`'s question, settled from the contract.
    * *Not that a `pass` is right.* It reads identifiers and column names, never the matrix, so
      the residue docs/plan.md records for `integrity.orientation_plausible` is inherited whole:
      a guide-capture matrix stored features x cells passes confidently, because 20-nt
      protospacers read as barcodes and plate wells as symbols. Only a biological claim
      separates those, and plan.md puts biological claims out of scope.
    * *Not that the layers agree with `X`.* It judges each file's `obs`/`var` as a whole.
      anndata requires every layer to match `X`'s shape, so on a square matrix a layer stored
      the other way round would satisfy that and nothing here would see it.
    * *Not that the step was sound.* A `pass` says the following verdicts are about the axes
      they name. What those verdicts then are is the other five checks' business.
    * *Not that the other five withhold their verdicts when this one fails.* They still report.
      What changed in stage 5c is narrower and is all that is true: the three checks whose claim
      names an axis -- `cell_retention`, `gene_retention`, `counts_conserved` -- no longer
      *pass* when this reading does not, they `warn` and keep their number. `density` and
      `protected_layers` pass, correctly: they are invariant under a consistent transposition.
      So a CI job filtering on `diff.cell_retention` no longer reads a transposed pair as green
      -- but a job that only counts *failures* still sees one failure, this one.

    **One contract, two commands, one asymmetry to know.** `integrity.check_orientation: false`
    turns the per-file check off under `scguard check`; it does not turn this one off, because it
    is an `integrity:` key and this is a `diff:` check, and because what it switches off there is
    a verdict about one file rather than the ground the next five verdicts stand on. A user who
    means to silence this one pins `severity: {diff.orientation_plausible: warn}` -- which turns
    the run's only `fail` into a `warn` and hands back exit 0. The three axis-dependent checks
    still `warn` there, so the report is no longer silent about it, but exit 0 is exit 0: pinning
    this id down is not like pinning another one down, and the note in
    docs/briefs/stage5-orientation-entitlement-report.md is worth reading first.

    **Exit 0 without pinning anything.** A pair whose orientation cannot be *read* -- unrecognised
    labels on both sides, no `axes_swapped` anywhere -- is a `warn` here, by the same rule that
    governs `integrity.orientation_plausible`: no evidence is not evidence of fault. So a run on
    such a pair exits 0 with five warns and no fail, and a job gating on the exit code alone reads
    it as green while every axis-named number in it rests on nothing. `--strict` is the lever that
    turns that into exit 1, and a job that cares about this precondition wants either `--strict`
    or `--json` and a look at `counts.warn`.
    """
    check_id = ORIENTATION
    try:
        return _orientation_verdict(pre, post, _pair_orientation(pre, post, orientation))
    except Exception as exc:  # one record per id, always -- a check that returns nothing is green
        return CheckResult(
            check_id,
            Status.WARN,
            f"orientation could not be read: {type(exc).__name__}: {exc}",
            {"reason": "internal_error", "error": f"{type(exc).__name__}: {exc}"},
        )


def _orientation_verdict(pre: Any, post: Any, pair: _PairOrientation) -> CheckResult:
    """The body of `check_orientation_plausible`, so one `try` covers all of it.

    `_side_reading` guards `read_orientation`, but `_side_clause` then reads `.shape` and renders
    the evidence; a file that raises there used to escape the check entirely and exit 2.
    """
    check_id = ORIENTATION
    sides = (("pre", pre, pair.pre), ("post", post, pair.post))
    status = pair.status
    affected = list(pair.affected)

    details: dict[str, Any] = {
        "reason": pair.reason,
        "shape_is_context_only": True,
        "pre": _side_details(pair.pre),
        "post": _side_details(pair.post),
    }

    if status is Status.PASS:
        # Short on purpose. A `pass` has nothing for the reader to act on, and the per-axis
        # evidence -- some 400 characters of it -- was three quarters of a line that only ever
        # says "carry on". `details` keeps every bit of it, which is what `--json` is for, and
        # which side was read on one axis alone is in `details["pre"]["reason"]`.
        return CheckResult(
            check_id,
            status,
            "both files read as stored cells x genes, so every axis the other checks measure is "
            "the axis they name; `--json` carries the per-axis evidence",
            details,
        )

    clauses = "; ".join(_side_clause(name, adata, reading) for name, adata, reading in sides)
    both = len(affected) == 2
    which = "both files" if both else f"the {affected[0]} file"
    if status is Status.FAIL:
        # "any verdict ... that is about" and not "every other verdict": with no `diff:` section
        # the other five are `skipped` and nothing compared anything, and a message that asserts
        # otherwise is the same confident overstatement this check exists to remove. The wording
        # also has to hold for the one-axis readings (`obs_carries_gene_identifiers`), where
        # "stored genes x cells" would be more than the evidence showed; each side's own clause
        # says which of the two it was.
        subject = "neither file reads" if both else f"the {affected[0]} file does not read"
        message = (
            f"{subject} as stored cells x genes, so any verdict "
            f"in this run about the cell axis is about the gene axis and the other way round: "
            f"{clauses}; " + _FAIL_REMEDY.format(pronoun="them" if both else "it")
        )
    else:
        message = (
            f"the orientation of {which} could not be established, so this is not a pass: until it "
            f"is, every cell-axis verdict in this run may be a statement about genes, and every "
            f"gene-axis one about cells: {clauses}; {_WARN_REMEDY}"
        )
    return CheckResult(check_id, status, message, details)


@_reads_orientation
def check_cell_retention(
    pre: Any, post: Any, contract: Contract, *, orientation: _PairOrientation | None = None
) -> CheckResult:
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

    **It does not pass on a pair whose cell axis is not established.** `obs` is read as cells
    here, and on a consistently transposed pair that makes `1.0000` a statement about genes. Where
    `diff.orientation_plausible` does not come back `pass`, this reports the same number as a
    `warn`: see `_check_retention`.
    """
    return _check_retention(
        pre,
        post,
        contract,
        check_id=CELL_RETENTION,
        axis="obs",
        bound_key="min_cell_retention",
        orientation=orientation,
    )


@_reads_orientation
def check_gene_retention(
    pre: Any, post: Any, contract: Contract, *, orientation: _PairOrientation | None = None
) -> CheckResult:
    """`diff.gene_retention` -- enough of pre's genes survived into post.

    `|distinct matched post var ids| / |distinct pre.var_names|` against
    `diff.min_gene_retention`, with the same inclusive bound and the same hard `fail` on a post
    gene id that is not in pre.

    No aggregation key applies here: a step that aggregates *genes* is out of v1 scope, so where
    every gene id differs this says exactly that -- a `fail` naming the count -- rather than
    inventing a reason for it. HVG selection is the ordinary case and is why the bound defaults
    an order of magnitude lower than the cell one.

    **It does not pass on a pair whose gene axis is not established**, for the reason
    `diff.cell_retention`'s docstring gives: on a transposed pair the two retention numbers trade
    places, and the one that arrives here is the cell loss measured against a gene floor.
    """
    return _check_retention(
        pre,
        post,
        contract,
        check_id=GENE_RETENTION,
        axis="var",
        bound_key="min_gene_retention",
        orientation=orientation,
    )


def _check_retention(
    pre: Any,
    post: Any,
    contract: Contract,
    *,
    check_id: str,
    axis: str,
    bound_key: str,
    orientation: _PairOrientation | None = None,
) -> CheckResult:
    """The shared body of the two retention checks. One verdict, whatever happens.

    **Where the orientation reading enters, and where it does not.** It is consulted at exactly
    one point: immediately before the `pass`. A `pass` here is a claim about an axis by name
    ("cell retention 1.0000"), and that claim needs the axis established; the `fail` and `skipped`
    verdicts above do not become truer or falser for it -- a `fail` is already not green, naming
    it twice would double-count one cause (`diff.orientation_plausible` already fails the run),
    and a `skipped` measured nothing to be wrong about. So the reading is read lazily, here, and a
    skipped check still costs nothing.
    """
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
    repeated = sorted(label for label, rows in _label_counts(post_labels).items() if rows > 1)
    if repeated:
        # `n_post_distinct` is below `n_post`, and both have been in `details` all along with
        # nothing comparing them. Retention counted *distinct* ids against a universe of distinct
        # levels, and the file does not hold distinct ids: a post with `donor_A` twice measures
        # 10 of 10 while its gene totals are inflated by a group's worth. Every verdict downstream
        # reads one row per id -- `diff.counts_conserved` sums a group's cells against the *first*
        # row carrying its label -- so this is not a rounding matter, and a check that cannot
        # measure what it claims does not pass (docs/plan.md, "A check establishes its own
        # precondition").
        return CheckResult(
            check_id,
            Status.WARN,
            f"{noun} retention {retention:.4f} ({measured}) is at or above `diff.{bound_key}` "
            f"{bound:.4f}, but {len(repeated)} {noun} id(s) appear more than once in the post file "
            f"({named_values(repeated, len(repeated))}): the post file holds {n_post_rows} "
            f"{noun}(s) under {len(post_set)} distinct id(s), so a count of distinct ids is not a "
            f"count of {noun}s and what each one holds was not established",
            {**details, "reason": "post_ids_duplicated", "post_ids_repeated": repeated[:MAX_NAMED_VALUES]},
        )

    entitled = f"{noun} retention {retention:.4f} ({measured}) is at or above `diff.{bound_key}` {bound:.4f}"
    pair = _pair_orientation(pre, post, orientation)
    if not pair.established:
        # The number is exactly what it always was; what is not established is that it is a number
        # about {noun}s. `diff.orientation_plausible` reports the fault, and reporting it never
        # stopped this check from printing a confident `pass` beside it -- a CI job filtering on
        # this id read a transposed pair as green, which is the confident wrong claim the package
        # exists to catch (docs/plan.md, "`diff` inherits its orientation assumption"). The id and
        # the measurement stay; only the entitlement to the name goes.
        return CheckResult(
            check_id,
            Status.WARN,
            f"{entitled}, but {_unestablished_phrase(pair)}, so this was measured over `{axis}` with "
            f"nothing establishing that `{axis}` holds {noun}s: read it as a statement about "
            f"whatever `{axis}` carries until `diff.orientation_plausible` in this same run comes "
            f"back `pass`",
            {**details, **_unestablished_details(pair)},
        )

    return CheckResult(check_id, Status.PASS, entitled, details)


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
    #: Which entries moved, as a boolean array as long as the two vectors. Carried so that a
    #: caller comparing many vectors (one per group) can say which *genes* moved in at least one
    #: of them without restating the tolerance rule, which must have exactly one definition.
    changed: np.ndarray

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
        changed=changed,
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


#: What each per-layer `reason` code says in a sentence meant for a person.
#:
#: The codes are a consumer surface and stay **verbatim** in `details`; they are not prose, and
#: joining one straight into a message gave the reader `counts counts_not_conserved`. Translating
#: happens here, at the edge, and never by renaming a code at the source.
#:
#: Every code a layer entry of `_compare_layer` or `_conserved_entry` can carry is a key here, and
#: a test holds this mapping to exactly that set, so a new code is a failing test rather than a
#: variable name in a sentence. The fallback below still never prints a bare code -- a run must
#: not crash on a verdict -- but it reads as the stand-in it is.
_LAYER_REASON_PHRASE: dict[str, str] = {
    "layer_absent_in_pre": "is not in the pre file",
    "layer_absent_in_post": "is missing from the post file",
    "layer_unreadable": "could not be read",
    "not_comparable_under_aggregation": "shares no cell with post under the declared aggregation",
    "no_shared_ids": "shares no cell with post",
    "unchanged": "is unchanged",
    "values_changed": "changed in value",
    "conserved": "conserved its group totals",
    "counts_not_conserved": "did not conserve its group totals",
}


def _layer_phrase(reason: str) -> str:
    """One `reason` code as prose. An unknown code is spelled out, never printed as a code."""
    return _LAYER_REASON_PHRASE.get(reason, reason.replace("_", " "))


def _layer_summary(entries: Sequence[Mapping[str, Any]]) -> str:
    """The per-layer verdicts as prose, for the part of a message a person reads."""
    return ", ".join(f"{entry['layer']!r} {_layer_phrase(str(entry['reason']))}" for entry in entries)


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

    **This check does not consult `diff.orientation_plausible`, and that is deliberate.** It names
    no axis in what it claims: it intersects both axes, aligns by id, and compares the same entries
    whichever way round the pair is stored -- measured, on the transposed pair of stage 5: the
    same verdict and the same message, with the row and column counts in `details` swapping
    places, because the four reductions it compares are the two margins (which trade), the
    non-zero count and the extremes (which do not). The three checks whose claims do name an axis
    (`cell_retention`, `gene_retention`, `counts_conserved`) `warn` where the reading is not
    established; warning this one would be a false claim in the other direction, since its green
    on a transposed pair is a true statement.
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
    summary = _layer_summary(entries)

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


def _select(block: Any, rows: np.ndarray | None, column_positions: np.ndarray | None) -> Any:
    """One sub-block out of a chunk already read. `rows` is `None` for "every row of it".

    A function of its own, and not a `with` block inside the generator below, because a
    `catch_warnings` wrapped around a `yield` silences the *caller's* code too -- the mistake
    `scguard.matrix.row_chunks` warns about in so many words.
    """
    with warnings.catch_warnings():
        # Fancy-indexing a CSC block can draw scipy's efficiency warning, which is true and
        # not the user's problem; the cost is noted in `check_density`.
        warnings.simplefilter("ignore", sparse.SparseEfficiencyWarning)
        if rows is not None:
            block = block[rows]
        if column_positions is not None:
            block = block[:, column_positions]
    return block


def _region_blocks(
    view: Any,
    row_positions: np.ndarray | None,
    column_positions: np.ndarray | None,
    *,
    row_groups: np.ndarray | None = None,
) -> Iterator[tuple[np.ndarray, Any]]:
    """Each selected piece of a sub-region as `(rows, piece)`, chunk by chunk.

    `rows` holds the piece's rows as positions in the **original** matrix, so a caller can tell
    what it is holding rather than only how much of it -- which is what lets a per-group
    reduction scatter a chunk's contribution without reading the chunk again.

    The region is read one row chunk at a time and each selected sub-block is handed straight
    back to `matrix.view`, so a sparse block stays sparse, a backed source is read exactly as a
    whole-matrix reduction would read it, and nothing is ever densified. `row_positions` must be
    ascending; `None` on an axis means "all of it".

    With `row_groups` -- an array as long as the matrix has rows, holding each row's group index
    and `-1` for a row in no group -- every piece holds the rows of exactly **one** group, and one
    chunk's pieces come in ascending group order. The matrix is still walked **once** whatever the
    number of groups: the split happens inside a chunk that has already been read, never by
    reading the chunk once per group.
    """
    for start, block in view.row_chunks():
        rows_here = int(block.shape[0])
        if rows_here == 0:
            continue
        if row_positions is None:
            local = np.arange(rows_here, dtype=np.intp)
        else:
            local = row_positions[(row_positions >= start) & (row_positions < start + rows_here)] - start
        if local.size == 0:
            continue
        if row_groups is None:
            pieces = [local]
        else:
            groups = np.asarray(row_groups, dtype=np.intp)[local + start]
            local, groups = local[groups >= 0], groups[groups >= 0]
            # `np.unique` is ascending, so one chunk's pieces come out in a fixed order.
            pieces = [local[groups == group] for group in np.unique(groups)]
        for piece in pieces:
            if piece.size == 0:
                continue
            # A piece that is the whole chunk needs no row index at all, which keeps the
            # single-group and whole-region cases free of a copy. The values are the same either
            # way: `piece` is ascending and distinct, so covering the chunk makes it the identity.
            rows = None if piece.size == rows_here else piece
            yield piece + start, matrix.view(_select(block, rows, column_positions), name=view.name)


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
    return sum(
        block.count_nonzero() for _rows, block in _region_blocks(view, row_positions, column_positions)
    )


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


def _aligned_columns(sums: np.ndarray, labels: Sequence[str], order: Sequence[str]) -> np.ndarray:
    """A `(n_groups, n_columns)` block of sums put in `order`, by column label, not by position.

    `_aligned_sums` for a block of rows rather than one vector, with the same strict zip as its
    guard: a label list that does not describe the block's columns raises here instead of
    misaligning silently.
    """
    at = dict(zip(labels, range(int(sums.shape[1])), strict=True))
    return sums[:, np.array([at[label] for label in order], dtype=np.intp)]


def _group_column_sums(
    view: Any,
    row_positions: np.ndarray | None,
    column_positions: np.ndarray | None,
    *,
    row_groups: np.ndarray,
    n_groups: int,
    n_columns: int,
) -> np.ndarray:
    """Per-group, per-column sums of a region: `(n_groups, n_columns)` float64, in **one pass**.

    One walk of the matrix whatever the number of groups. A loop that called `_region_blocks`
    once per group would read a backed file once per group, and a cohort of a thousand samples
    would read it a thousand times; instead each row chunk is read by the adapter exactly as a
    whole-matrix reduction reads it, split -- in memory, with no further reading -- into the rows
    of each group it happens to hold, and each piece's column sums are added into that group's row
    of the accumulator.

    So a group whose rows straddle a chunk boundary gets a contribution from each chunk, which is
    why the accumulator is float64 (CLAUDE.md: a float32 count is exact, a float32 *sum* is not)
    and why nothing here needs a group's rows to be contiguous or sorted by group.

    Each piece's sums come from `_column_sums`, which is the adapter's own reading (`mean * n`,
    agreeing with an exact float64 reference to 2.2e-16 relative over the sweep behind
    `VALUE_RTOL`); nothing is densified to make the arithmetic convenient. A group with no row at
    all keeps its row of zeros, and what that means is the caller's to say.
    """
    sums = np.zeros((n_groups, n_columns), dtype=np.float64)
    for rows, block in _region_blocks(view, row_positions, column_positions, row_groups=row_groups):
        sums[int(row_groups[rows[0]])] += _column_sums(block)
    return sums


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
    for _rows, block in _region_blocks(view, row_positions, column_positions):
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

    **This check does not consult `diff.orientation_plausible` either**, for the reason
    `diff.protected_layers` gives: a fraction of non-zero entries over a region defined by both
    axes is the same fraction whichever axis is which (measured: `0.3315 -> 0.3315` upright and
    transposed, and `0.2739` either way on the stage-5 pair). Its claim names no axis, so there is
    no axis for the reading to entitle it to.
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
    groups: Sequence[str],
    pre_rows: np.ndarray,
    post_rows: np.ndarray,
    pre_row_groups: np.ndarray,
    post_row_groups: np.ndarray,
    shared_var: Sequence[str],
) -> dict[str, Any]:
    """One layer's conservation entry: its status, why, and every number behind it.

    **Each group against its own post row, never the pool.** Pooling every matched cell into one
    per-gene vector let the group labels decide which cells were *counted* and never which post
    row they belonged *with*, so a pseudobulk carrying the right six total vectors on the wrong
    six rows -- `groupby().sum()` returns sorted levels while `obs_names` came from `unique()`,
    a real and common mistake -- passed byte-identically to a correct one. Measured: 90 cells, 40
    genes, 6 donors of uneven size, totals rolled by one; the two reports did not differ by a
    character. Per group this is strictly stronger: it catches everything the pooled comparison
    caught, plus every mis-assignment.

    Three readings, and the difference between them is the diagnosis:

    * **per group** (`n_groups_with_changed_sum`): the verdict. A group whose cells do not sum to
      its own post row is a failure whatever the pool says.
    * **per gene** (`n_genes_with_changed_sum`): how wide the damage is -- the genes whose total
      moved in *at least one* group, which is why a layer off by a constant factor still reports
      every gene rather than every gene in whichever group is largest.
    * **pooled** (`n_genes_with_changed_pooled_sum`): exactly what this check compared before,
      kept as a measured fact. Pooled totals that agree while the groups do not is the signature
      of a mis-assignment -- the counts arrived, under the wrong label -- and
      `_conservation_diagnosis` names that case from these two numbers and nothing else.

    Two kept keys changed meaning with the reading, which matters because `details` is pinnable:

    * `max_column_sum_difference` and `max_column_sum_relative_difference` are now the worst over
      all *(group, gene)* pairs rather than over the pooled vector, so for the same broken file
      they report a **smaller** figure than this check used to -- a group's own discrepancy, not
      several groups' summed. That is the figure a person can act on; the pooled one described no
      row in either file.
    * `n_genes_nan_in_both` and `n_genes_nan_in_one` count *distinct genes* NaN that way in **at
      least one group**, so they no longer partition the genes: a gene NaN on both sides in one
      group and on one side in another is counted in both, and their sum can exceed
      `n_genes_compared`. Measured. Neither was ever documented as a partition, and the verdict
      does not rest on them, but a consumer that bounded their sum should read them as two
      independent "at least one group" counts now.
    """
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
    order = sorted(shared_var)

    # One pass over each matrix, whatever the number of groups. `whole_*` keeps the region
    # unindexed where it is the whole matrix, exactly as the pooled reading did.
    pre_sums = _aligned_columns(
        _group_column_sums(
            pre_view,
            None if whole_pre else pre_rows,
            None if whole_pre else pre_cols,
            row_groups=pre_row_groups,
            n_groups=len(groups),
            n_columns=len(pre_cols),
        ),
        [axes.pre_var[i] for i in pre_cols],
        order,
    )
    post_sums = _aligned_columns(
        _group_column_sums(
            post_view,
            None if whole_post else post_rows,
            None if whole_post else post_cols,
            row_groups=post_row_groups,
            n_groups=len(groups),
            n_columns=len(post_cols),
        ),
        [axes.post_var[i] for i in post_cols],
        order,
    )

    per_group = [_compare_vectors(pre_sums[index], post_sums[index]) for index in range(len(groups))]
    moved = [label for label, one in zip(groups, per_group, strict=True) if not one.agree]
    changed_genes = np.zeros(len(order), dtype=bool)
    for one in per_group:
        changed_genes |= one.changed

    # The pooled vectors the old comparison used, kept because the difference between them and
    # the per-group reading *is* the mis-assignment signature. `sum`, not `nansum`: a NaN in a
    # group's total makes that gene's pooled total unknown, which is what it was before.
    pooled_pre, pooled_post = pre_sums.sum(axis=0), post_sums.sum(axis=0)
    pooled = _compare_vectors(pooled_pre, pooled_post)
    nan_pre, nan_post = np.isnan(pre_sums), np.isnan(post_sums)

    # Does each group hold its own cells' total divided by its *own* cell count? Asked per
    # group because the average group size answers it only when the groups are even, and a
    # cohort of 25, 13, 13, 13, 13, 13 cells is not even: 1/15 of pre is not what any of those
    # six groups holds, so a diagnosis keyed to the average misses the very case this check was
    # rewritten for. Per group it is exact, and it is also stricter -- *every* group must look
    # like a mean before the mean is named.
    group_cells = np.bincount(pre_row_groups[pre_row_groups >= 0], minlength=len(groups))
    pre_group_totals = np.nansum(pre_sums, axis=1)
    post_group_totals = np.nansum(post_sums, axis=1)
    # A group of one cell cannot answer the question at all -- its mean *is* its sum -- so it is
    # left out of both sides of the count rather than counted as evidence against. Measured: with
    # it in the denominator, one singleton in a cohort of 31 cells silenced the diagnosis on a
    # genuine mean-for-sum file that the old average-size heuristic did name.
    sized = [
        int(cells) > 1 and before > 0 for cells, before in zip(group_cells, pre_group_totals, strict=True)
    ]
    like_a_mean = [
        usable and abs((after / before) * int(cells) - 1.0) <= 0.01
        for usable, cells, before, after in zip(
            sized, group_cells, pre_group_totals, post_group_totals, strict=True
        )
    ]

    pre_total = float(np.nansum(pooled_pre))
    post_total = float(np.nansum(pooled_post))
    entry.update(
        n_groups_compared=len(groups),
        n_groups_with_changed_sum=len(moved),
        groups_with_changed_sum=moved[:MAX_NAMED_VALUES],
        n_genes_compared=len(order),
        n_genes_with_changed_sum=int(np.count_nonzero(changed_genes)),
        n_genes_with_changed_pooled_sum=pooled.n_changed,
        n_groups_like_a_mean=int(sum(like_a_mean)),
        n_groups_sized_for_a_mean=int(sum(sized)),
        max_column_sum_difference=max((one.max_difference for one in per_group), default=0.0),
        max_column_sum_relative_difference=max((one.max_relative for one in per_group), default=0.0),
        n_genes_nan_in_both=int(np.count_nonzero((nan_pre & nan_post).any(axis=0))),
        n_genes_nan_in_one=int(np.count_nonzero((nan_pre ^ nan_post).any(axis=0))),
        total_pre=pre_total,
        total_post=post_total,
        total_ratio=(post_total / pre_total) if pre_total else None,
        value_rtol=VALUE_RTOL,
        status=Status.FAIL if moved else Status.PASS,
        reason="counts_not_conserved" if moved else "conserved",
    )
    return entry


def _conservation_diagnosis(entry: Mapping[str, Any]) -> str:
    """The shape of the damage, named only when the measured numbers support naming it.

    A guess dressed as a finding is worse than no finding, so each of these is reported as what
    the numbers look like, and the numbers are always there beside it.
    """
    if entry.get("n_genes_nan_in_one"):
        return (
            f"{entry['n_genes_nan_in_one']} gene(s) hold a NaN total on exactly one side, which is "
            f"what an aggregation that divided by an empty group looks like"
        )
    if entry.get("n_groups_with_changed_sum") and not entry.get("n_genes_with_changed_pooled_sum"):
        # The counts are all there, under the wrong label. Named before the ratio branches
        # because this case has a ratio of exactly 1.0, where "post holds 1.000000 of pre's
        # total" is true and says nothing.
        return (
            f"every gene's total over all {entry['n_groups_compared']} group(s) together is "
            f"unchanged while {entry['n_groups_with_changed_sum']} group(s) hold the wrong total, "
            f"so the counts reached post under the wrong group label -- which is what a pseudobulk "
            f"whose rows were summed in one order and labelled in another looks like"
        )
    ratio = entry.get("total_ratio")
    if not isinstance(ratio, float) or not math.isfinite(ratio) or ratio == 0.0:
        return ""
    sized = entry.get("n_groups_sized_for_a_mean")
    if sized and entry.get("n_groups_like_a_mean") == sized:
        return (
            f"every one of the {sized} group(s) holding more than one cell holds its own cells' "
            f"total divided by its own cell count (pooled, post holds {ratio:.6f} of pre's "
            f"total), so this is what a mean where a sum was meant looks like"
        )
    nearest = round(ratio)
    if nearest >= 2 and abs(ratio - nearest) <= 0.01:
        return f"post holds {ratio:.4f}x pre's total, as if every cell were counted {nearest} times"
    return f"post holds {ratio:.6f} of pre's total"


@_reads_orientation
def check_counts_conserved(
    pre: Any, post: Any, contract: Contract, *, orientation: _PairOrientation | None = None
) -> CheckResult:
    """`diff.counts_conserved` -- an aggregating step moved the counts, it did not change them.

    docs/plan.md calls this "the strongest check in the whole tool: exact, needs no threshold",
    and it is the one verdict `diff.protected_layers` cannot give. Under a declared aggregation no
    cell is shared, so that check correctly stands down -- which leaves the aggregation itself,
    the step where the damage happens, judged by nothing else. Measured: a pseudobulk that took a
    `.mean()` where a `.sum()` was meant deflates every count 30-fold and `scguard diff`'s entire
    output is byte-identical to the correct sum's, exit code included. So are a double count and
    an aggregation that introduced a NaN.

    **What it compares:** for each layer named in `diff.protected_layers` and each group post
    actually has, the per-gene sums of the pre cells carrying that group's label against **that
    group's own row** in post. Summing a group's cells cannot change that group's per-gene total,
    whatever the groups are, so this needs no convention of its own beyond the aggregation the
    contract already declared, and no threshold beyond the noise floor between two readings of
    the same numbers (`VALUE_RTOL`).

    Per group, not pooled: a pooled comparison lets the labels decide which cells are *counted*
    and never which post row they belong *with*, so a pseudobulk holding the right total vectors
    on the wrong rows passes it exactly as a correct one does (measured: two byte-identical
    reports, exit 0 both times). The matrix is still read **once** per layer, not once per group;
    see `_group_column_sums`.

    **A group with two rows in post is not judged**, it is a `warn`. `_positions` keeps a label's
    first occurrence, so a repeated group id would be compared against its first row while the
    file's totals carry a group's worth more -- a verdict rendered through a number that is not
    the group's total. `diff.cell_retention` reports the same duplication on the axis it measures.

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

    **And it does not pass on a pair whose axes are not established.** It takes its groups from
    `obs` and sums down the `var` axis, so "each group's cells sum to its own row, gene by gene"
    names both axes at once. Where `diff.orientation_plausible` does not come back `pass`, the
    agreement it measured is reported as a `warn` with its number intact: what the totals are
    totals *of* is what was not established.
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
    # Each pre row's group as an index into `matched`, and `-1` for a row in no matched group
    # (an unmatched level, or a null label). This array is what makes the comparison per group:
    # the labels now say which post row a cell belongs *with*, not merely whether it is counted.
    group_index = {label: position for position, label in enumerate(matched)}
    pre_row_groups = np.array([group_index.get(label, -1) for label in group_labels], dtype=np.intp)
    pre_rows = np.flatnonzero(pre_row_groups >= 0).astype(np.intp)
    post_rows = _positions(axes.post_obs, matched)
    post_row_groups = np.full(len(axes.post_obs), -1, dtype=np.intp)
    for position in post_rows:
        post_row_groups[int(position)] = group_index[axes.post_obs[int(position)]]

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
        "n_post_obs": len(axes.post_obs),
        "n_post_obs_distinct": len(set(axes.post_obs)),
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

    repeated = sorted(label for label, rows in _label_counts(axes.post_obs).items() if rows > 1)
    repeated_groups = [label for label in repeated if label in group_index]
    if repeated_groups:
        # A group with two rows in post has no one row to compare against: `_positions` keeps a
        # label's first occurrence, so the second row's values would never be read while the
        # file's real gene totals carry a group's worth more than pre's. Measuring the first row
        # alone and calling it the group's total is the green tick this package exists to
        # prevent, so the numbers are reported and no verdict is rendered through them.
        return CheckResult(
            check_id,
            Status.WARN,
            f"{len(repeated_groups)} matched group(s) have more than one row in the post file "
            f"({named_values(repeated_groups, len(repeated_groups))}), so a group's total is not "
            f"one row's total and no conservation verdict could be measured: "
            f"{len(axes.post_obs)} post row(s) carry {len(set(axes.post_obs))} distinct id(s)",
            {
                **details,
                "reason": "post_group_rows_duplicated",
                "post_groups_repeated": repeated_groups[:MAX_NAMED_VALUES],
                "n_post_groups_repeated": len(repeated_groups),
            },
        )

    entries = [
        _conserved_entry(
            pre,
            post,
            name,
            axes=axes,
            groups=matched,
            pre_rows=pre_rows,
            post_rows=post_rows,
            pre_row_groups=pre_row_groups,
            post_row_groups=post_row_groups,
            shared_var=axes.shared_var,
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
    summary = _layer_summary(entries)
    scope = (
        f"{pre_rows.size} of {int(pre.n_obs)} pre cell(s) summed into {len(matched)} group(s) by "
        f"{key!r} over {len(axes.shared_var)} shared gene(s)"
    )

    if by_status[Status.FAIL]:
        broken = [entry for entry in entries if entry["status"] is Status.FAIL]
        worst = max(broken, key=lambda entry: entry["n_genes_with_changed_sum"])
        diagnosis = _conservation_diagnosis(worst)
        named_groups = named_values(worst["groups_with_changed_sum"], worst["n_groups_with_changed_sum"])
        headline = (
            f"{len(broken)} of {len(names)} protected layer(s) did not conserve counts across the "
            f"declared aggregation ({scope}): {summary}; in {worst['layer']!r} "
            f"{worst['n_groups_with_changed_sum']} of {worst['n_groups_compared']} group(s) "
            f"({named_groups}) hold a total that pre's cells do not sum to, over "
            f"{worst['n_genes_with_changed_sum']} of {worst['n_genes_compared']} gene(s), largest "
            f"relative difference {worst['max_column_sum_relative_difference']:.6e}"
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
    conserved = (
        f"counts conserved in {len(names)} protected layer(s) across the declared aggregation "
        f"({scope}): each group's cells sum to its own row, gene by gene, to within "
        f"{VALUE_RTOL:g} relative"
    )
    pair = _pair_orientation(pre, post, orientation)
    if not pair.established:
        # Same rule as the two retention checks, for the same reason: the sums agree, and nothing
        # established that the rows they were taken over are cells or that the columns are genes.
        return CheckResult(
            check_id,
            Status.WARN,
            f"{conserved} -- but {_unestablished_phrase(pair)}, so nothing establishes that the "
            f"rows summed are cells and the columns genes: the agreement is real, what it is "
            f"agreement about is not, until `diff.orientation_plausible` in this same run comes "
            f"back `pass`",
            {**details, **_unestablished_details(pair)},
        )
    return CheckResult(check_id, Status.PASS, conserved, details)


# ------------------------------------------------------------------------------ the runner

#: The checks `scguard diff` runs. Order here is irrelevant: output is sorted by id.
#:
#: Four of the six take the run's single orientation reading as a keyword argument and are marked
#: with `@_reads_orientation`; the type is `...` rather than a three-argument signature for that
#: reason. Every one of them still answers a plain `check(pre, post, contract)` call, reading
#: orientation for itself, which is what keeps "the same record alone as in the runner" true.
DIFF_CHECKS: tuple[Callable[..., CheckResult], ...] = (
    # First, not last: it reads no matrix, so learning a pair is transposed costs nothing, while
    # `density` and `protected_layers` touch every retained entry. Execution order only -- the
    # report sorts by id, and `DIFF_CHECK_IDS` keeps the append that the surface permits.
    check_orientation_plausible,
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
    checks: Sequence[Callable[..., CheckResult]] | None = None,
) -> list[CheckResult]:
    """Run every `diff` check and collect its result. Pure: no printing, no mutation, no exit.

    The same guard as `scguard.checks.run_checks`: a check that vanished or doubled up would
    read as green, which is the one outcome this tool exists to prevent.

    **One orientation reading for the run.** Which axis is which is one question about one pair of
    files, and four of these checks depend on the answer. It is read here, once, and handed to
    each of them, so they cannot report two readings of the same files in one report. Reading it
    costs no matrix access -- labels and column names only.
    """
    # Imported here, not at module scope: `scguard.checks` imports this module, so a top-level
    # import of the package would be a cycle.
    from scguard.checks import CheckRegistryError

    selected = DIFF_CHECKS if checks is None else checks
    try:
        orientation = _read_pair_orientation(pre, post)
    except Exception as exc:  # the reading moved out of a check's `try`; it keeps its guarantee
        orientation = _unreadable_pair(exc)
    results = [
        check(pre, post, contract, orientation=orientation)
        if getattr(check, "reads_orientation", False)
        else check(pre, post, contract)
        for check in selected
    ]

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
    "ORIENTATION",
    "PROTECTED_LAYERS",
    "UNESTABLISHED_REASON",
    "VALUE_RTOL",
    "check_cell_retention",
    "check_counts_conserved",
    "check_density",
    "check_gene_retention",
    "check_orientation_plausible",
    "check_protected_layers",
    "run_diff_checks",
]
