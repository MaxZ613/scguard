"""Representation checks: is the matrix really on the scale the contract says it is?

Three checks, one per *kind* a contract may declare -- `representation.raw_counts`,
`representation.log_normalized`, `representation.scaled`. Each judges **every** target declared
as its kind (`representation.X`, and each entry of `representation.layers`), and each judges only
the assertion the contract actually made. A kind no target declares is `skipped`.

One id per kind, not one per target and not one for all three, because that is the right
severity surface: the `log_normalized` detector has a known false-alarm mode a user may want
pinned independently of the other two, and a dynamic id per layer could not be pinned at all.

**Which check catches the headline bug, and why it is not the obvious one.** The bug this stage
exists for is counts that were already log-normalised -- worse, log-normalised twice. A reader
expects `log_normalized` to catch it. It does not:

* Declared `raw_counts`, a doubly-logged matrix is *fractional*, so it fails on integrality.
  That is the catch, and it is a hard `fail`.
* Declared `log_normalized`, the same matrix genuinely is log-ish -- twice over -- so the honest
  answer is a `warn` carrying the numbers, never a `fail`.

**Why the detector is a row-sum CV and not a maximum.** The original design bounded the maximum
value. Measured on this project's own fixture (docs/plan.md): raw counts reach 7.00, `log1p(CP10K)`
4.31, `log1p` applied twice 1.67 -- so `value_max: 50` passes all three and the headline bug is
invisible to the test built to catch it. What separates them is that log-normalised data has
almost exactly constant row sums by construction, so inverting the transform and taking the
coefficient of variation of the row sums gives 0.0742, 0.000000 and 0.0185 respectively.
`value_max` survives as a cheap sanity bound, never as the test.

The detector self-calibrates: it recovers the normalisation depth from the file instead of
comparing against a number someone guessed, and it recovers the *base* the same way, because
`log2(CPM + 1)` is real (docs/plan.md, convention B) and inverts as `2**x - 1` against 1e6, not
`expm1` against 1e4. A pseudocount needs no key at all: inverting `log(x + 0.5)` with `expm1` is
wrong by `n_genes * (pc - 1)`, the *same constant* for every row, so it moves the mean and leaves
the spread at zero.

**The known false alarm, documented rather than hidden.** HVG selection destroys the constancy:
subsetting the same log-normalised matrix from 2000 genes to 200 moves the CV from 0.000000 to
0.0943, past any sane threshold, so a legitimately subset matrix looks un-normalised. Cell
subsetting is harmless (CV stays 0.000000), and so -- measured here -- is a pseudocount. A single
all-zero row is *not* harmless: one empty cell in 500 moves the CV to 0.0448, which is why such
rows are counted and named. Therefore a CV above `row_sum_cv_max` is a **`warn`**, carrying the
measured CV, the inferred base, the inferred target and the empty-row count, with a message that
names gene subsetting as the likely innocent cause. Softening it into a pass, or hardening it into
a fail, both make the check lie; a user who knows their matrix is whole pins it to `fail` through
`severity`.

Every matrix read goes through `scguard.matrix.view`, which is the chunked adapter over the four
things anndata hands back. A backed `X` is a `_CSRDataset` with almost none of the in-memory API,
so code that reached at it directly would pass in memory and break on the first backed file.
Nothing here writes to a file, mutates the object it was handed, prints, or exits.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import scipy.sparse as sparse

from scguard import matrix
from scguard.results import CheckResult, Status
from scguard.values import MAX_NAMED_VALUES, as_real

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

#: The kinds a `representation.X` or `representation.layers` entry may name. Not a compatibility
#: surface in the way check ids are, but a contract naming anything else gets it said out loud.
KINDS: tuple[str, ...] = ("raw_counts", "log_normalized", "scaled")

#: Bases tried when `base:` is `auto` or absent, **in tie-break order**. The best base is the one
#: minimising the row-sum CV, and a tie goes to the earliest here -- strictly `<`, never `<=` --
#: so the verdict is a function of the file and nothing else. Order follows the contract's own
#: listing (`auto | e | 2 | 10`), so the documented default and the documented order agree.
BASE_CANDIDATES: tuple[Any, ...] = ("e", 2, 10)

#: What each kind assumes when its tuning section is absent, matching docs/plan.md's contract
#: example. A tuning section is not a target declaration: a kind declared on `X` with no
#: `representation.<kind>:` block is still judged, on these, and `details["thresholds"]` says so.
DEFAULTS: Mapping[str, Mapping[str, Any]] = {
    "raw_counts": {"max_fractional_entries": 0.0},
    "log_normalized": {"base": "auto", "row_sum_cv_max": 0.01, "value_max": 50},
    "scaled": {"mean_tolerance_sigmas": 3, "std_tolerance": 0.2, "max_zero_fraction": 0.01},
}

#: `target:` is in the contract schema but is never judged on. docs/plan.md is explicit about
#: why: an absolute depth shifts with an unknown pseudocount (measured: 0.5 moves a true 1e4 to
#: 9000 on this fixture) while the CV does not move at all. The recovered depth is *reported*.
#: Silently ignoring a key a user wrote would be the quiet switched-off check this tool exists
#: to prevent, so a declared `target:` is named in the message as not used as evidence.
_UNJUDGED_KEYS: tuple[str, ...] = ("target",)

#: Worst-wins ordering when several targets of one kind are judged under one id.
_RANK: Mapping[Status, int] = {Status.SKIPPED: 0, Status.PASS: 1, Status.WARN: 2, Status.FAIL: 3}

#: dtype kinds that cannot hold a fractional part. Used only to answer integrality without
#: reading the matrix.
#:
#: Not the same set as `matrix._EXACT_KINDS`, which carries the same name and the same three
#: letters for a different reason: that one means *cannot hold a non-finite value*. See the
#: note there before merging the two -- the agreement is a coincidence of numpy's kinds, not
#: one property under two names.
_EXACT_KINDS = frozenset("biu")

#: How concentrated a matrix's negative values must be, as the share of them sitting on the
#: single most negative value, for them to read as a pseudocount floor rather than as centred
#: data. **This, and not the floor's share of the whole matrix, is the discriminator.** Under
#: `log(x + pc)` every structural zero maps to exactly `log(pc)`, so *all* the negatives land on
#: one value whatever the data's density: measured 1.000000, 1.000000 and 0.576774 for
#: `log(CP10K + 0.01)` over Poisson(0.4), Poisson(2) and Poisson(5) -- the last of which the
#: first version of this clause hard-failed. Centred data spreads them: 0.0000200 z-scored,
#: 0.000435 centred-only. A 1300x gap between the worst legitimate case and the worst centred
#: one, where floor mass left no gap at all.
#:
#: Floor *mass* was tried first and cannot do this. A dense-count `log(x + pc)` matrix has
#: almost no structural zeros, so it never attains `log(pc)` and has no floor to find: Poisson(20)
#: and a z-scored matrix both put 0.000002 of their entries on their minimum -- equal, not close.
#: No threshold separates them, which is why this test counts negatives, not entries.
_FLOOR_CONCENTRATION_MIN = 1e-2

#: Below this, the negatives are spread and the matrix reads as centred or scaled. Between the
#: two cut points both readings stay live and the verdict is a `warn`. 1e-3 sits 2.3x above the
#: worst measured centred case (0.00044) and 167x below the worst legitimate one above the count
#: guard (0.594), so neither cut point is near a measured case.
_SPREAD_CONCENTRATION_MAX = 1e-3

#: Fewer negative entries than this and the concentration ratio is noise, not a measurement --
#: Poisson(20)'s 0.167 rests on six negatives, and five stray values in a clean log matrix give
#: a ratio of 1.000 that means nothing. Under this count the check says so and warns.
#:
#: **The plan's "known limit" has a sharper edge than the plan states** (measured 2026-12-24).
#: The plan already records this guard as "an absolute count, not a share", accepting that on a
#: small matrix the clause degrades to a warn. Two things it does not say, both arithmetic:
#:
#: 1. The fail is not merely less likely on a small matrix, it is *unreachable* below 1000
#:    negatives. Centred data puts one entry on its minimum, so the smallest ratio reachable at
#:    all is `1 / n_negative`, and reaching `_SPREAD_CONCENTRATION_MAX` (1e-3) needs 1000. The
#:    guard should be at least `1 / _SPREAD_CONCENTRATION_MAX` or it admits counts at which the
#:    cut beneath it cannot fire, whatever the data looks like.
#: 2. At exactly 100 negatives the ratio is 0.01, which is neither `<= 1e-3` nor `< 1e-2`, so the
#:    clause returns no verdict and falls through to the comment below reading "all the negatives
#:    on one value" -- where one of a hundred is.
#:
#: Measured on one `sc.pp.scale` generator declared `log_normalized`: 200x100 (10657 negatives,
#: ratio 9.4e-05) fails, exit 1; 20x10 (107 negatives, ratio 0.0093) warns "too concentrated to
#: call this centred data" -- of data that is centred -- exit 0; a 10x20 at exactly 100 negatives
#: falls through and warns on row-sum CV (0.665) instead. Same generator, different size,
#: different exit code.
#:
#: Left as it is on purpose. Both cut points came from a measurement sweep the plan records, and
#: the sweep ran on matrices large enough that `1 / n_negative` was negligible -- so the 1300x gap
#: it reports is real but measured at one size. Moving this guard without redoing the sweep on
#: small files trades a known hedge for an unmeasured false-positive rate. The row-sum CV check
#: catches all three cases independently, so nothing reads green; the cost today is a softer
#: verdict and a message naming the wrong cause. Stage 5, with the user.
_NEGATIVES_TO_JUDGE = 100

#: `ln(float64 max)`, rounded down. `expm1(x * ln base)` overflows to `+Inf` past it, so a
#: candidate base with `max * ln base` above this is skipped instead of walked: inverting it
#: would return nothing but `+Inf`, and a check that then said "no scale to judge" about a
#: matrix whose problem is plainly its largest value would be answering the wrong question.
_MAX_EXPONENT = 709.0


def check_raw_counts(adata: Any, contract: Contract) -> CheckResult:
    """`representation.raw_counts` -- every target declared `raw_counts` holds counts.

    Counts are whole and non-negative. The fractional-entry count is the headline catch: a
    matrix that was log-normalised (once or twice) and is still declared `raw_counts` is
    *fractional*, and no bound on its maximum would have seen it.
    """
    return _check_kind(
        adata, contract, kind="raw_counts", check_id="representation.raw_counts", measure=_measure_raw_counts
    )


def check_log_normalized(adata: Any, contract: Contract) -> CheckResult:
    """`representation.log_normalized` -- every target declared `log_normalized` is on a
    per-cell-constant scale.

    Judged on the coefficient of variation of the row sums after inverting the log, with the
    base recovered from the file. A CV over the bound is a `warn`, never a `fail`: see the module
    docstring on HVG selection.
    """
    return _check_kind(
        adata,
        contract,
        kind="log_normalized",
        check_id="representation.log_normalized",
        measure=_measure_log_normalized,
    )


def check_scaled(adata: Any, contract: Contract) -> CheckResult:
    """`representation.scaled` -- every target declared `scaled` is centred and unit-variance.

    Per-feature mean within `mean_tolerance_sigmas / sqrt(n_cells)` of zero and standard
    deviation within `std_tolerance` of one. An all-zero feature is counted separately and
    judged against `max_zero_fraction`, because scaling a zero-variance gene is what produces
    one and it is ordinary pipeline debris, not a contradiction of the declared scale.
    """
    return _check_kind(
        adata, contract, kind="scaled", check_id="representation.scaled", measure=_measure_scaled
    )


# --------------------------------------------------------------------------------------
# the shared driver
# --------------------------------------------------------------------------------------


def _declared_targets(contract: Contract) -> list[tuple[str, str | None, Any]]:
    """`(label, layer_name, declared_kind)` for every target `representation:` names.

    `layer_name` is `None` for `X`. Layers are sorted and anndata's `None` key is filtered out:
    `adata.layers` iterates `X` as the key `None`, in a different position in memory and backed,
    and the same hazard applies to a contract whose YAML produced a null key.
    """
    section = contract.section("representation")
    if not section:
        return []
    targets: list[tuple[str, str | None, Any]] = []
    if "X" in section:
        targets.append(("X", None, section["X"]))
    layers = section.get("layers")
    if isinstance(layers, Mapping):
        for name in sorted(str(key) for key in layers if key is not None):
            targets.append((f"layers[{name!r}]", name, layers[name]))
    return targets


def _layer_names(adata: Any) -> set[str]:
    """The layer names that really exist, with anndata's `None` key filtered out."""
    return {str(name) for name in adata.layers if name is not None}


def _skipped(check_id: str, message: str, reason: str) -> CheckResult:
    """A `skipped` record with the reason a consumer can branch on."""
    return CheckResult(check_id, Status.SKIPPED, message, {"reason": reason})


def _check_kind(
    adata: Any,
    contract: Contract,
    *,
    kind: str,
    check_id: str,
    measure: Any,
) -> CheckResult:
    """Judge every target declared `kind`, and report one record whatever happens.

    The statuses combine worst-wins. A declared layer that is not in the file, or a matrix that
    would not read, is **named and is not a pass**: like `integrity.no_nonfinite`, a clean result
    over an incomplete set of matrices reports `warn`, because the alternative is a green tick
    about matrices nobody looked at.
    """
    section = contract.section("representation")
    if section is None:
        return _skipped(check_id, "no `representation:` section in the contract", "section_absent")

    declared = _declared_targets(contract)
    mine = [(label, layer) for label, layer, declared_kind in declared if declared_kind == kind]
    if not mine:
        return _skipped(check_id, _no_target_message(kind, declared), "key_absent")

    thresholds = dict(DEFAULTS[kind])
    supplied = section.get(kind)
    if isinstance(supplied, Mapping):
        thresholds.update(supplied)
    defaulted = sorted(key for key in DEFAULTS[kind] if key not in (supplied or {}))
    unjudged = sorted(key for key in _UNJUDGED_KEYS if key in (supplied or {}))

    present = _layer_names(adata)
    examined: list[dict[str, Any]] = []
    statuses: list[Status] = []
    clauses: list[str] = []
    missing: list[str] = []
    unreadable: list[dict[str, Any]] = []

    for label, layer in mine:
        if layer is not None and layer not in present:
            missing.append(layer)
            continue
        view, failure = _open(adata, label, layer)
        if view is None:
            unreadable.append({"matrix": label, "reason": failure})
            continue
        if view.n_obs == 0 or view.n_vars == 0:
            # A matrix with no cells or no genes cannot be called right. `integrity.shape_nonempty`
            # judges emptiness; these checks must not each hand out a green tick about it as well.
            statuses.append(Status.WARN)
            clauses.append(
                f"{label}: has {view.n_obs} cells and {view.n_vars} features, so there was "
                "nothing to judge; see `integrity.shape_nonempty`"
            )
            examined.append(
                {
                    "matrix": label,
                    "shape": list(view.shape),
                    "dtype": str(view.dtype),
                    "is_sparse": view.is_sparse,
                    "is_backed": view.is_backed,
                    "status": str(Status.WARN),
                    "reason": "nothing_examined",
                }
            )
            continue
        try:
            status, clause, detail = measure(view, thresholds, names=_axis_names(adata, view))
        except matrix.MatrixError as exc:
            unreadable.append({"matrix": label, "reason": str(exc)})
            continue
        except Exception as exc:  # deliberately broad: one record is owed whatever we meet
            # A corrupt or truncated file, or an anndata/scipy pair that cannot slice a backed
            # sparse matrix. One matrix we could not judge is data, not a bug in scguard, and
            # this check still owes exactly one record (rule 6).
            unreadable.append({"matrix": label, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        statuses.append(status)
        clauses.append(f"{label}: {clause}")
        examined.append(
            {
                "matrix": label,
                "shape": list(view.shape),
                "dtype": str(view.dtype),
                "is_sparse": view.is_sparse,
                "is_backed": view.is_backed,
                "status": str(status),
                **detail,
            }
        )

    details: dict[str, Any] = {
        "kind": kind,
        "targets_declared": [label for label, _layer in mine],
        "matrices_examined": [entry["matrix"] for entry in examined],
        "matrices": examined,
        "matrices_unreadable": unreadable,
        "layers_missing": sorted(missing),
        "thresholds": {key: _plain_threshold(value) for key, value in thresholds.items()},
        "thresholds_defaulted": defaulted,
        "keys_not_judged": unjudged,
    }

    tail: list[str] = list(clauses)
    if missing:
        tail.append(f"declared layer(s) not in the file: {', '.join(repr(name) for name in sorted(missing))}")
    if unreadable:
        tail.append(
            "unreadable: " + ", ".join(f"{entry['matrix']} ({entry['reason']})" for entry in unreadable)
        )
    if unjudged:
        tail.append(
            "not used as evidence: "
            + ", ".join(f"`representation.{kind}.{key}`" for key in unjudged)
            + " (the depth is recovered from the file and reported, never asserted)"
        )

    if not examined:
        # Nothing was read, so there is nothing to call right. A `pass` here would be the exact
        # green tick that means nothing.
        details["reason"] = "nothing_examined"
        return CheckResult(
            check_id,
            Status.WARN,
            f"no matrix declared `{kind}` could be examined; {'; '.join(tail)}",
            details,
        )

    status = max(statuses, key=lambda value: _RANK[value])
    if status is Status.PASS and (missing or unreadable):
        status = Status.WARN
    return CheckResult(check_id, status, "; ".join(tail), details)


def _no_target_message(kind: str, declared: Sequence[tuple[str, str | None, Any]]) -> str:
    """Why this check skipped, naming any kind the contract spelled that scguard does not know.

    A misspelled kind (`raw_count`) declares no kind at all, so all three checks skip and the
    file goes unjudged while the run reads green-ish. The loader is the right place to reject it
    -- the report asks the planner for that -- but until then it is at least said out loud here.
    """
    message = f"no target in the contract is declared `{kind}`"
    if not declared:
        return f"{message} (`representation:` declares no `X:` and no `layers:`)"
    unknown = [(label, value) for label, _layer, value in declared if value not in KINDS]
    if unknown:
        named = ", ".join(f"{label} is {value!r}" for label, value in unknown[:MAX_NAMED_VALUES])
        message += f"; unrecognised kind(s): {named} -- scguard knows {', '.join(KINDS)}"
    return message


def _open(adata: Any, label: str, layer: str | None) -> tuple[Any, str]:
    """`(MatrixView, "")`, or `(None, reason)` when the matrix cannot be read at all.

    Reaching the object is the one thing `view()` cannot do for us, and on a backed file whose
    `X` is absent -- a legal `.h5ad` carrying its data in a layer -- reaching it raises. That is
    data, not a crash.
    """
    try:
        obj = adata.X if layer is None else adata.layers[layer]
    except Exception as exc:  # deliberately broad: an unreachable matrix is reported, not raised
        return None, f"{type(exc).__name__}: {exc}"
    try:
        return matrix.view(obj, name=label), ""
    except matrix.MatrixError as exc:
        return None, str(exc)
    except Exception as exc:  # deliberately broad, same reason
        return None, f"{type(exc).__name__}: {exc}"


def _axis_names(adata: Any, view: Any) -> Sequence[str]:
    """`var_names` when they line up with the matrix's columns, else an empty sequence.

    A name makes a message usable ("gene_7 is not centred" beats "feature 7"), and a mismatched
    axis makes it a lie, so the lengths are compared rather than assumed. Nothing here depends
    on the names being present.
    """
    try:
        names = [str(name) for name in adata.var_names]
    except Exception:  # deliberately broad: names are a convenience, never a precondition
        return ()
    return names if len(names) == view.n_vars else ()


def _plain_threshold(value: Any) -> Any:
    """A threshold as it goes into `details`: a number stays a number, anything else its text."""
    real = as_real(value)
    return real if real is not None else (value if isinstance(value, str | bool | type(None)) else str(value))


def _first_names(indices: Any, names: Sequence[str]) -> list[Any]:
    """The first few offenders for `details`: a name where there is one, else the index."""
    return [str(names[i]) if i < len(names) else int(i) for i in list(indices)[:MAX_NAMED_VALUES]]


def _named(indices: Sequence[int], names: Sequence[str]) -> str:
    """`gene_3, gene_7 (+5 more)` -- the first few offenders, by name where there is one."""
    shown = [str(names[i]) if i < len(names) else f"feature {i}" for i in indices[:MAX_NAMED_VALUES]]
    extra = len(indices) - len(shown)
    text = ", ".join(shown)
    return f"{text} (+{extra} more)" if extra > 0 else text


# --------------------------------------------------------------------------------------
# measurement
# --------------------------------------------------------------------------------------


def _stored_values(block: Any) -> np.ndarray:
    """One row block's values, flat, in the block's own dtype.

    From a **sparse** block, only the stored values: an unstored cell is an exact zero, and
    every caller below asks a question whose answer for an exact zero is known without reading
    it (whole, non-negative, finite, and inverting to zero under every base). From a **dense**
    block, every cell, because every cell is stored.

    `.data` here is not the forbidden reach at `adata.X`. `row_chunks()` yields a *materialised*
    block in all four modes -- a row slice of a backed `_CSRDataset` is a real `csr_matrix`, and
    of a backed dense dataset a real `ndarray`, per `matrix.py`'s own table -- so a block always
    has `.data` where the backed matrix itself has none. This duplicates
    `MatrixView._chunk_values`, which is private; the step report asks the planner for a public
    counterpart so that no second check has to repeat it.

    The dtype is left alone rather than widened to float64, as `_chunk_values` also leaves it:
    the only caller tests integrality and finiteness, both exact in float32, and casting a
    chunk sized in float32 would double its footprint at the chunk target.
    """
    if sparse.issparse(block):
        return np.asarray(block.data).ravel()
    return np.asarray(block).ravel()


def _fractional_count(view: Any, rows: int | None = None) -> int:
    """How many finite entries have a fractional part, `|x - round(x)| > 0`.

    `rows` is the chunk height, forwarded to `row_chunks` exactly as every statistic in
    `matrix.py` takes it. It exists so a test can force the multi-chunk path on a fixture small
    enough to check by hand; the answer must not depend on it.

    Non-finite entries are excluded rather than counted as fractional: a NaN is not a fraction,
    and failing a counts matrix for "31 fractional entries" that are really 31 NaN would name
    the wrong cause. `integrity.no_nonfinite` owns those, and this check reports them separately
    so neither verdict stands on the other's evidence.

    An integer or boolean matrix is answered without being read: it cannot hold a fraction.
    """
    if view.dtype.kind in _EXACT_KINDS:
        return 0
    total = 0
    for _start, block in view.row_chunks(rows):
        values = _stored_values(block)
        if not values.size:
            continue
        finite = np.isfinite(values)
        total += int(np.count_nonzero(finite & (values != np.rint(values))))
    return total


def _negative_profile(view: Any, floor: float, rows: int | None = None) -> tuple[int, int]:
    """How many entries sit at `floor`, the matrix's minimum, and how many are negative at all.

    Their ratio is the discriminator between a pseudocount scheme and centred data: `log(x + pc)`
    sends every structural zero to exactly `log(pc)`, so all of a coherent log matrix's negatives
    pile on one value, while centred data spreads them across the whole lower half. The share of
    the *matrix* at the floor cannot do this -- see `_FLOOR_CONCENTRATION_MIN`.

    Compared within a relative tolerance rather than exactly. Identical inputs do give identical
    floats, so `== floor` would work on a matrix written by one pipeline, but a file that has
    been through a float32 round trip, or stored at a different precision from the one it was
    computed at, can leave its floor entries a few ulps apart; a tolerance of 1e-6 of the floor's
    own magnitude is far narrower than any gap this is asked to resolve.

    Counting only stored values is exact for both numbers even on a sparse matrix: an unstored
    entry is a true zero, which is neither negative nor -- since this is only ever called with a
    negative floor -- at the floor. So no unstored entry needs visiting, and one walk suffices.
    """
    cutoff = floor + 1e-6 * max(1.0, abs(floor))
    at_floor = 0
    negative = 0
    for _start, block in view.row_chunks(rows):
        values = _stored_values(block)
        if values.size:
            at_floor += int(np.count_nonzero(values <= cutoff))
            negative += int(np.count_nonzero(values < 0.0))
    return at_floor, negative


def _inverse_row_sums(view: Any, base: Any, rows: int | None = None) -> np.ndarray:
    """Row sums of `base**x - 1`, float64, length `n_obs`.

    Written as `expm1(x * ln base)` for every base, not `base**x - 1`: one expression covers e,
    2 and 10 (measured identical to the power form to every digit the CV is read at), and it
    lets a sparse block be inverted with scipy's own `expm1()`, which touches stored values only
    and keeps the block sparse -- an unstored zero inverts to zero under every base.

    **float64 throughout**, like `matrix.row_sums()`: float32 counts are exact, their sums are
    not, and the CV of these numbers is the whole detector.

    A row's sum never spans a chunk, so the result does not depend on the chunk size -- `rows`
    is here, forwarded to `row_chunks` as in `matrix.py`, so that a test can prove that on a
    fixture it can check rather than leaving the multi-chunk path to the first large file.
    """
    scale = 1.0 if base == "e" else math.log(float(base))
    sums = np.zeros(view.n_obs, dtype=np.float64)
    # An entry too large to invert overflows to +Inf. That is information -- nothing on a log
    # scale is anywhere near it -- and the caller turns it into a verdict (`value_max`, or a
    # row sum with no usable mean), so it is not also shouted at the user's stderr. Every other
    # floating-point error is left to numpy's own handling.
    with np.errstate(over="ignore"):
        for start, block in view.row_chunks(rows):
            if sparse.issparse(block):
                inverted = block.astype(np.float64, copy=False)
                if scale != 1.0:
                    inverted = inverted * scale
                block_sums = np.asarray(inverted.expm1().sum(axis=1))
            else:
                dense = np.asarray(block, dtype=np.float64) * scale
                block_sums = np.expm1(dense).sum(axis=1, dtype=np.float64)
            sums[start : start + int(block.shape[0])] = np.asarray(block_sums).reshape(-1)
    return sums


def _cv(values: np.ndarray) -> float | None:
    """Coefficient of variation -- population sd over mean -- or `None` when there is no scale.

    Population sd (`ddof=0`, numpy's default), which is what the plan's measured table was taken
    with; `ddof=1` would move every number in it.

    `None`, not an exception and not a `nan`, when the mean is **not positive** or not finite.
    A per-cell sequencing depth is a positive quantity, so a zero or negative mean means the
    inversion did not recover one and there is no scale to be constant about.

    A *negative* mean is the dangerous case, and the reason this returns `None` rather than
    `std / abs(mean)`. Inverting `log(x + pc)` recovers `target + n_genes * (pc - 1)`, so with
    the plan's own `pc = 1e-6` over an unfiltered ~20 000-gene axis the recovered depth goes
    negative -- and a negative CV is below every threshold, so `cv > cv_max` could never be
    true and `_infer_base` would shop for the *most* negative score. A review found exactly
    that: a correctly normalised 20 000-gene matrix, and a 2000-gene subset of it whose true
    dispersion is 0.0295, both came back `pass` -- "row sums are per-cell constant", spread
    never examined. `None` routes them to a `warn` carrying the numbers instead, which is what
    the plan's governing rule asks for where the convention cannot be established.
    """
    if values.size == 0:
        return None
    mean = float(values.mean())
    if not math.isfinite(mean) or mean <= 0.0:
        return None
    return float(values.std() / mean)


def _threshold(thresholds: Mapping[str, Any], key: str) -> float | None:
    """A numeric threshold, or `None` when the contract put something unusable there.

    `as_real` refuses a boolean and a string, so `row_sum_cv_max: "tight"` and `: true` are both
    unusable rather than silently coerced -- the loader treats these values as the check's
    business (`_LEAF`), so this is where they are judged.
    """
    return as_real(thresholds.get(key))


def _unusable(key: str, thresholds: Mapping[str, Any], kind: str) -> tuple[Status, str, dict[str, Any]]:
    """The one verdict a check can give when its own threshold is not a number."""
    value = thresholds.get(key)
    return (
        Status.WARN,
        f"`representation.{kind}.{key}` is {value!r}, which is not a number, so nothing was judged",
        {"reason": "threshold_unusable", "unusable_key": key},
    )


def _measure_raw_counts(view: Any, thresholds: Mapping[str, Any], *, names: Sequence[str]) -> Any:
    """Whole, non-negative and finite? The fractional count is the headline measurement."""
    limit = _threshold(thresholds, "max_fractional_entries")
    if limit is None:
        return _unusable("max_fractional_entries", thresholds, "raw_counts")

    n_entries = view.n_obs * view.n_vars
    nonfinite = view.nonfinite_count()
    n_fractional = _fractional_count(view)
    fraction = (n_fractional / n_entries) if n_entries else 0.0
    extrema = view.extrema()
    low = None if extrema is None else extrema[0]

    # Only measured when there is something to explain: the CV turns "fractional entries" into
    # "this looks already log-normalised", which is the difference between a rule restated and
    # a cause named. Skipped on a clean matrix so a passing check stays one walk cheaper.
    cv = base = None
    if n_fractional and not nonfinite.total:
        base, cv, _scores = _infer_base(
            view, BASE_CANDIDATES, observed_max=None if extrema is None else extrema[1]
        )

    detail: dict[str, Any] = {
        "n_entries": int(n_entries),
        "n_fractional_entries": n_fractional,
        "fraction_fractional": fraction,
        "min": low,
        "max": None if extrema is None else extrema[1],
        "n_nonfinite": nonfinite.total,
        "n_nan": nonfinite.n_nan,
        "n_posinf": nonfinite.n_posinf,
        "n_neginf": nonfinite.n_neginf,
        "row_sum_cv": cv,
        "inferred_base": base,
    }

    faults: list[str] = []
    if fraction > limit:
        looks = ""
        if cv is not None:
            looks = (
                f" and row sums are near-constant (CV {cv:.6f}) -- this looks already log-normalised"
                if cv <= 0.05
                else f" (row-sum CV {cv:.6f})"
            )
        faults.append(
            f"{n_fractional} of {n_entries} entries ({fraction:.1%}) are fractional, over "
            f"`max_fractional_entries` {limit:g}{looks}"
        )
    # -Inf is non-finite, not a negative count; attributing it here would name the wrong cause.
    if low is not None and low < 0 and math.isfinite(low):
        faults.append(f"the smallest value is {low:g}; counts are never negative")
    if faults:
        return Status.FAIL, "; ".join(faults), detail

    if nonfinite.total:
        # Whether the rest is whole cannot be established over values that are not numbers, and
        # a check that cannot establish its precondition reports the numbers, never a verdict.
        detail["reason"] = "nonfinite_present"
        return (
            Status.WARN,
            f"{nonfinite.total} non-finite entr{'y' if nonfinite.total == 1 else 'ies'} "
            f"({nonfinite.n_nan} NaN, {nonfinite.n_posinf} +Inf, {nonfinite.n_neginf} -Inf), so "
            "integrality could not be established over the whole matrix; see `integrity.no_nonfinite`",
            detail,
        )
    return (
        Status.PASS,
        f"{n_entries} entries are whole and non-negative (min {low if low is None else f'{low:g}'})",
        detail,
    )


def _infer_base(
    view: Any,
    candidates: Sequence[Any],
    *,
    observed_max: float | None = None,
    rows: int | None = None,
) -> tuple[Any, float | None, dict[str, float | None]]:
    """`(best base, its CV, every candidate's CV)`.

    The best base is the one minimising the row-sum CV of the inverted matrix. Measured
    (docs/plan.md, convention B): `log1p(CP10K)` recovers e, `log2(CPM+1)` recovers 2,
    `log10(CPM+1)` recovers 10, every time.

    Ties break on `candidates` order, compared strictly -- the first candidate wins -- because a
    verdict that depended on dict ordering or on float noise would not be the same verdict twice.

    A candidate whose CV is not usable scores `None` and never wins: its inverted rows have no
    positive mean, or -- given `observed_max` -- `base ** max` is too large for a float64 and
    inverting would hand back nothing but `+Inf`. Skipping the second kind before the walk is
    what keeps an absurd value from quietly turning every base into a non-answer.
    """
    scores: dict[str, float | None] = {}
    best: Any = None
    best_cv: float | None = None
    for candidate in candidates:
        scale = 1.0 if candidate == "e" else math.log(float(candidate))
        if observed_max is not None and math.isfinite(observed_max) and observed_max * scale > _MAX_EXPONENT:
            scores[str(candidate)] = None
            continue
        cv = _cv(_inverse_row_sums(view, candidate, rows))
        scores[str(candidate)] = cv
        if cv is not None and (best_cv is None or cv < best_cv):
            best, best_cv = candidate, cv
    return best, best_cv, scores


def _resolve_base(thresholds: Mapping[str, Any]) -> tuple[Sequence[Any], str | None]:
    """`(bases to try, why none are usable)`.

    `auto`, or no `base:` at all, tries every candidate. A declared `e`, `2` or `10` is taken as
    given and reported as declared rather than inferred -- the user asserting the base is not the
    file proving it, and the record has to be able to say which happened. Any other number above
    1 is accepted too (a contract may know a base scguard does not list); anything at or below 1,
    or not a number at all, is unusable rather than quietly treated as `auto`.
    """
    declared = thresholds.get("base", "auto")
    if declared is None or (isinstance(declared, str) and declared.lower() in ("auto", "")):
        return BASE_CANDIDATES, None
    if isinstance(declared, str):
        if declared.lower() == "e":
            return ("e",), None
        return (
            (),
            f"`representation.log_normalized.base` is {declared!r}, which is not a base scguard can use",
        )
    real = as_real(declared)
    if real is None or real <= 1.0 or not math.isfinite(real):
        return (), f"`representation.log_normalized.base` is {declared!r}, which is not a base above 1"
    return (declared,), None


def _measure_log_normalized(view: Any, thresholds: Mapping[str, Any], *, names: Sequence[str]) -> Any:
    """Are the row sums per-cell constant once the log is inverted?"""
    cv_max = _threshold(thresholds, "row_sum_cv_max")
    if cv_max is None:
        return _unusable("row_sum_cv_max", thresholds, "log_normalized")
    value_max = _threshold(thresholds, "value_max")

    nonfinite = view.nonfinite_count()
    if nonfinite.total:
        # A NaN anywhere in a row makes that row's sum NaN (`matrix.row_sums`), so the CV would
        # be a statement about nothing. Reported, not guessed at.
        return (
            Status.WARN,
            f"{nonfinite.total} non-finite entr{'y' if nonfinite.total == 1 else 'ies'} "
            f"({nonfinite.n_nan} NaN, {nonfinite.n_posinf} +Inf, {nonfinite.n_neginf} -Inf) make every "
            "row sum unknown, so the scale could not be judged; see `integrity.no_nonfinite`",
            {
                "reason": "nonfinite_present",
                "n_nonfinite": nonfinite.total,
                "n_nan": nonfinite.n_nan,
                "n_posinf": nonfinite.n_posinf,
                "n_neginf": nonfinite.n_neginf,
            },
        )

    bases, refusal = _resolve_base(thresholds)
    if refusal:
        return Status.WARN, f"{refusal}, so nothing was judged", {"reason": "base_unusable"}

    extrema = view.extrema()
    observed_min = None if extrema is None else extrema[0]
    observed_max = None if extrema is None else extrema[1]
    inferred = len(bases) > 1
    base, cv, scores = _infer_base(view, bases, observed_max=observed_max)
    detail: dict[str, Any] = {
        "base": None if base is None else _plain_threshold(base),
        "base_inferred": inferred,
        "base_scores": scores,
        "row_sum_cv": cv,
        "row_sum_cv_max": cv_max,
        "min": observed_min,
        "max": observed_max,
        "value_max": value_max,
    }
    shown_cv = "n/a" if cv is None else f"{cv:.6f}"

    if value_max is not None and observed_max is not None and observed_max > value_max:
        # A hard fact, measured directly, with no innocent cause: a log-normalised value above
        # 50 would need a count fraction of e**50. Unlike the CV there is no HVG-shaped false
        # alarm, so this is a hard fail -- but the CV is measured and reported alongside it, so
        # the record is never a verdict with no measurement behind it.
        #
        # Note for the reader comparing this against the brief: on a *realistic* counts matrix
        # (max in the hundreds) this fires before the CV does, so raw counts declared
        # log-normalised come back `fail`, not the `warn` the brief asks for. The step report
        # puts that to the planner as an open question rather than softening a measured fact.
        detail["reason"] = "value_max_exceeded"
        return (
            Status.FAIL,
            f"the largest value is {observed_max:g}, over `value_max` {value_max:g}; nothing on a log "
            f"scale reaches that (row-sum CV {shown_cv})",
            detail,
        )

    if observed_min is not None and observed_min < 0 and math.isfinite(observed_min):
        # A log scale has no negative values -- but `log(x + pc)` is a real scheme that
        # legitimately produces them, and calling every negative impossible would hard-code
        # `pc = 1`, which is the assumed-convention error this package exists to refuse.
        #
        # What separates the two is how *concentrated* the negatives are, not how many there
        # are: `log(x + pc)` sends every structural zero to exactly `log(pc)`, so all of them
        # land on one value, while centred data spreads them. See `_FLOOR_CONCENTRATION_MIN`
        # for the measurements, and for why the floor's share of the matrix -- the first thing
        # tried here -- cannot do this job at any threshold.
        at_floor, n_negative = _negative_profile(view, observed_min)
        n_entries = view.n_obs * view.n_vars
        concentration = at_floor / n_negative if n_negative else None
        detail["n_at_floor"] = at_floor
        detail["floor_share"] = at_floor / n_entries if n_entries else 0.0
        detail["n_negative"] = n_negative
        detail["floor_concentration"] = concentration
        detail["floor_concentration_min"] = _FLOOR_CONCENTRATION_MIN
        detail["spread_concentration_max"] = _SPREAD_CONCENTRATION_MAX
        detail["negatives_to_judge"] = _NEGATIVES_TO_JUDGE

        both_readings = (
            "either a small pseudocount over counts with few zeros, which puts few values below "
            "zero, or centred or scaled data (`sc.pp.scale`) mislabelled as log-normalised"
        )
        if n_negative < _NEGATIVES_TO_JUDGE:
            # Too few to tell apart. Five stray values in a clean log matrix and six honest ones
            # in a dense matrix are the same measurement, so neither gets a confident verdict.
            detail["reason"] = "negatives_too_few"
            return (
                Status.WARN,
                f"the smallest value is {observed_min:g} and {n_negative} of {n_entries} entries "
                f"are negative; a log scale has no negative values, but {n_negative} is too few to "
                f"tell which cause this is -- {both_readings}. Check how this matrix was made "
                f"(row-sum CV {shown_cv})",
                detail,
            )
        if concentration is not None and concentration <= _SPREAD_CONCENTRATION_MAX:
            detail["reason"] = "negatives_spread"
            return (
                Status.FAIL,
                f"{n_negative} of {n_entries} entries are negative and they are spread, not piled "
                f"on one value: only {at_floor} sit at the minimum {observed_min:g}, a share of "
                f"{concentration:.2g}. `log(x + pc)` would put every one of them on exactly "
                f"`log(pc)`, so this is not a log scale at all -- centred or scaled data "
                f"(`sc.pp.scale`) is the cause (row-sum CV {shown_cv})",
                detail,
            )
        if concentration is not None and concentration < _FLOOR_CONCENTRATION_MIN:
            detail["reason"] = "negatives_ambiguous"
            return (
                Status.WARN,
                f"{n_negative} of {n_entries} entries are negative and {at_floor} of them sit at "
                f"the minimum {observed_min:g}, a share of {concentration:.2g} -- too concentrated "
                f"to call this centred data, too spread for a clean pseudocount floor. It is "
                f"{both_readings}. Check how this matrix was made (row-sum CV {shown_cv})",
                detail,
            )
        # A coherent pseudocount floor: all the negatives on one value. Today's path.

    if base is None:
        # No candidate gave row sums with a positive mean. Which of the three reasons it was
        # decides what the user should go and look at, so it is measured rather than lumped.
        probe = _inverse_row_sums(view, bases[0])
        depth = float(probe.mean()) if probe.size else float("nan")
        detail["recovered_depth"] = depth
        if not math.isfinite(depth):
            detail["reason"] = "not_invertible"
            clause = (
                f"inverting the log overflows a float64 under every base (largest value "
                f"{'n/a' if observed_max is None else f'{observed_max:g}'}), so there is no scale to judge"
            )
        elif depth < 0.0:
            detail["reason"] = "negative_depth"
            clause = (
                f"inverting the log recovers a depth of {depth:,.0f}, which is negative, so these row "
                "sums are not a per-cell depth and their spread says nothing. Inverting "
                "`log(x + pc)` recovers `target + n_genes * (pc - 1)`, so a pseudocount below 1 over "
                "a large gene axis lands here; scguard cannot establish the convention and will not "
                "guess at one"
            )
        else:
            detail["reason"] = "no_scale"
            clause = "every row sums to 0 once the log is inverted, so there is no scale to call constant"
        return Status.WARN, clause, detail

    sums = _inverse_row_sums(view, base)
    n_zero_rows = int(np.count_nonzero(sums == 0.0))
    target = float(sums.mean())
    how = "inferred" if inferred else "declared"
    detail.update(
        {
            "inferred_target": target,
            "n_rows": int(sums.size),
            "n_zero_rows": n_zero_rows,
            "row_sum_cv_nonzero_rows": _cv(sums[sums != 0.0]),
        }
    )
    where = f"base {base} ({how}), recovered depth {target:,.0f}"

    if cv > cv_max:
        # Only where it is plausible. A matrix that reaches here with negative values has a
        # pseudocount floor, and the floor's own shift -- not gene subsetting -- is what moved
        # its row sums; naming HVG selection there would name the wrong cause confidently.
        if observed_min is not None and observed_min < 0:
            causes = [
                f"a pseudocount floor at {observed_min:g} ({detail['floor_share']:.1%} of entries), whose "
                "shift of `n_genes * (pc - 1)` moves these row sums by a constant the CV still sees"
            ]
        else:
            causes = ["gene subsetting (HVG selection) leaves a real log-normalised matrix looking like this"]
        if n_zero_rows:
            nonzero = detail["row_sum_cv_nonzero_rows"]
            causes.append(
                f"{n_zero_rows} of {sums.size} cells sum to 0, which alone moves the CV (the other "
                f"rows score {'n/a' if nonzero is None else f'{nonzero:.6f}'})"
            )
        detail["reason"] = "row_sum_cv_exceeded"
        return (
            Status.WARN,
            f"row sums are not per-cell constant: CV {cv:.6f} over `row_sum_cv_max` {cv_max:g} "
            f"({where}) -- innocent causes: {'; '.join(causes)}. Pin this id to `fail` under "
            "`severity:` if the matrix is known to hold every gene",
            detail,
        )

    passed = f"row sums are per-cell constant: CV {cv:.6f} within `row_sum_cv_max` {cv_max:g} ({where})"
    if n_zero_rows:
        passed += f"; {n_zero_rows} of {sums.size} cells sum to 0"
    return Status.PASS, passed, detail


def _expected_by_chance(sigmas: float, n_vars: int) -> float:
    """How many of `n_vars` standard normal means land beyond `sigmas` sigmas by luck alone.

    `erfc(s / sqrt(2))` is the two-sided normal tail, so this is `n_vars * erfc(s / sqrt 2)` --
    5.4 features of 2000 at the documented 3 sigmas. `math.erfc` rather than `scipy.stats`,
    which is a heavy import for one number.
    """
    if n_vars <= 0 or not math.isfinite(sigmas):
        return 0.0
    return n_vars * math.erfc(abs(sigmas) / math.sqrt(2.0))


def _measure_scaled(view: Any, thresholds: Mapping[str, Any], *, names: Sequence[str]) -> Any:
    """Per-feature mean near 0 and standard deviation near 1.

    Two measurements that each needed splitting in two, both for the same reason: the obvious
    one-sided test calls an ordinary pipeline output a bug.

    **The mean.** The bound scales as `sigmas / sqrt(n_cells)`, because the mean of n samples of
    unit variance has that standard deviation. But it is applied to thousands of features at
    once, so on *any* cell subset of correctly scaled data -- a train/test split, a QC pass, a
    per-celltype export -- about `n_vars * erfc(sigmas / sqrt 2)` features exceed it by luck:
    measured by a review, 4 features of 2000 at 500 cells, which the first version of this check
    called a hard `fail`. So a displacement is judged in two tiers. Beyond half a standard
    deviation is not a sampling fluctuation at any n and fails on its own. Between the two, it
    fails only once there are more such features than chance explains, and otherwise warns
    naming the subset.

    **The standard deviation.** Over-dispersion (`sd > 1 + tol`) has no innocent cause: dividing
    by a standard deviation cannot leave a feature wider than one. Under-dispersion does, and it
    is scanpy's own documented recipe: `sc.pp.scale(adata, max_value=10)` clips the z-scores,
    and a gene detected in a handful of cells z-scores those cells past 10, so clipping collapses
    its sd. Measured by the same review: 12 features of 200 fell to `sd_min = 0.449` and the
    first version of this check hard-failed the most common scaled matrix in the ecosystem. So
    under-dispersion warns and names clipping, the way the row-sum CV warns and names HVG
    selection, and over-dispersion still fails.
    """
    sigmas = _threshold(thresholds, "mean_tolerance_sigmas")
    if sigmas is None:
        return _unusable("mean_tolerance_sigmas", thresholds, "scaled")
    std_tolerance = _threshold(thresholds, "std_tolerance")
    if std_tolerance is None:
        return _unusable("std_tolerance", thresholds, "scaled")
    zero_limit = _threshold(thresholds, "max_zero_fraction")
    if zero_limit is None:
        return _unusable("max_zero_fraction", thresholds, "scaled")

    moments = view.column_moments()
    mean, sd = moments.mean, np.sqrt(moments.var)
    n_vars = view.n_vars
    bound = float(sigmas) / math.sqrt(view.n_obs) if view.n_obs else math.inf
    # Half of a scaled feature's own standard deviation. At 200 cells that is 2.4 times the
    # chance bound and at 100 000 cells it is 50 times it, which is the point: the chance bound
    # vanishes with n while a real displacement does not.
    gross_bound = max(bound, 0.5)
    chance = _expected_by_chance(float(sigmas), int(n_vars))
    # Poisson slack around that expectation, so the count has to be unusual and not merely
    # non-zero. `max(1.0, ...)` keeps a narrow matrix from failing on its first lucky feature.
    tolerated = max(1.0, chance + 3.0 * math.sqrt(chance))

    finite_mean, finite_sd = np.isfinite(mean), np.isfinite(sd)
    all_zero = finite_sd & (sd == 0.0) & (mean == 0.0)
    gross_off = np.flatnonzero(finite_mean & (np.abs(mean) > gross_bound))
    marginal_off = np.flatnonzero(finite_mean & (np.abs(mean) > bound) & (np.abs(mean) <= gross_bound))
    over_dispersed = np.flatnonzero(finite_sd & ~all_zero & (sd > 1.0 + std_tolerance))
    under_dispersed = np.flatnonzero(finite_sd & ~all_zero & (sd < 1.0 - std_tolerance))
    unmeasurable = int(np.count_nonzero(~finite_mean | ~finite_sd))
    n_zero = int(all_zero.sum())
    zero_fraction = (n_zero / n_vars) if n_vars else 0.0

    detail: dict[str, Any] = {
        "n_features": int(n_vars),
        "n_cells": int(view.n_obs),
        "mean_bound": bound,
        "mean_gross_bound": gross_bound,
        "n_off_centre": int(gross_off.size + marginal_off.size),
        "n_off_centre_gross": int(gross_off.size),
        "n_off_centre_marginal": int(marginal_off.size),
        "off_centre_expected_by_chance": chance,
        "off_centre_tolerated": tolerated,
        "off_centre_features": _first_names(np.concatenate([gross_off, marginal_off]), names),
        "max_abs_mean": float(np.nanmax(np.abs(mean))) if n_vars and finite_mean.any() else None,
        "n_off_scale": int(over_dispersed.size + under_dispersed.size),
        "n_over_dispersed": int(over_dispersed.size),
        "n_under_dispersed": int(under_dispersed.size),
        "off_scale_features": _first_names(np.concatenate([over_dispersed, under_dispersed]), names),
        "sd_min": float(np.nanmin(sd)) if n_vars and finite_sd.any() else None,
        "sd_max": float(np.nanmax(sd)) if n_vars and finite_sd.any() else None,
        "n_constant_features": int(np.count_nonzero(finite_sd & (sd == 0.0))),
        "n_zero_features": n_zero,
        "zero_fraction": zero_fraction,
        "n_unmeasurable_features": unmeasurable,
    }

    faults: list[str] = []
    if gross_off.size:
        faults.append(
            f"{gross_off.size} of {n_vars} features are not centred by more than half a standard "
            f"deviation (|mean| over {gross_bound:.4g}): {_named(gross_off.tolist(), names)}"
        )
    if marginal_off.size > tolerated:
        faults.append(
            f"{marginal_off.size} of {n_vars} features are off centre (|mean| over "
            f"{bound:.4g} = {sigmas:g}/sqrt({view.n_obs})), where chance explains about "
            f"{chance:.1f}: {_named(marginal_off.tolist(), names)}"
        )
    if over_dispersed.size:
        faults.append(
            f"{over_dispersed.size} of {n_vars} features are wider than unit variance (sd over "
            f"{1.0 + std_tolerance:g}), which dividing by a standard deviation cannot produce: "
            f"{_named(over_dispersed.tolist(), names)}"
        )
    if faults:
        return Status.FAIL, "; ".join(faults), detail

    notes: list[tuple[str, str]] = []
    if under_dispersed.size:
        notes.append(
            (
                "under_dispersed",
                f"{under_dispersed.size} of {n_vars} features are narrower than unit variance (sd "
                f"down to {detail['sd_min']:.4g}): {_named(under_dispersed.tolist(), names)} -- "
                "clipping the z-scores (`sc.pp.scale(adata, max_value=10)`) collapses the spread of a "
                "feature detected in few cells and is the likely innocent cause",
            )
        )
    if marginal_off.size:
        notes.append(
            (
                "off_centre_within_chance",
                f"{marginal_off.size} of {n_vars} features are off centre (|mean| over {bound:.4g}), "
                f"which is within the {chance:.1f} chance explains for this many features -- subsetting "
                "cells after scaling leaves exactly this",
            )
        )
    if zero_fraction > zero_limit:
        notes.append(
            (
                "zero_features",
                f"{n_zero} of {n_vars} features ({zero_fraction:.1%}) are all zero, over "
                f"`max_zero_fraction` {zero_limit:g}; scaling a gene with no variance leaves one, so "
                "these are most likely dead features rather than a wrong scale",
            )
        )
    if unmeasurable:
        notes.append(
            (
                "unmeasurable_features",
                f"{unmeasurable} of {n_vars} features have no finite mean or sd, so they were not "
                "judged; see `integrity.no_nonfinite`",
            )
        )
    if notes:
        detail["reason"] = notes[0][0]
        detail["reasons"] = [reason for reason, _clause in notes]
        return Status.WARN, "; ".join(clause for _reason, clause in notes), detail

    return (
        Status.PASS,
        f"{n_vars} features are centred (|mean| within {bound:.4g}) and at unit variance "
        f"(sd {detail['sd_min']:.4g}..{detail['sd_max']:.4g})",
        detail,
    )
