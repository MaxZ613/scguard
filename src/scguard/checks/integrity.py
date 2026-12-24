"""Integrity checks: shape, indices, non-finite values and the declared obs/var columns.

**The convention each check here assumes, and how it establishes it** (docs/plan.md, "Assumed
conventions"):

* `integrity.shape_nonempty` assumes nothing. It runs on the AnnData's own declared shape, which
  exists in memory and backed alike, and it is the precondition of every other verdict: on a
  zero-length axis a row statistic is a statement about no rows and a `pass` means nothing.
* `integrity.no_nonfinite` assumes only that it was shown every matrix it was meant to judge, so
  it *names them all* -- every matrix examined and every declared layer it could not find -- in
  its message and in `details`. A check that quietly looked at `X` alone and returned `pass` is
  the failure this package exists to catch.
* `integrity.obs_columns_declared` / `integrity.var_columns_declared` assume nothing about how a
  column is **stored**. Writing an `.h5ad` and reading it back coerces string-ish columns to
  `category` (measured here: an object-of-strings `obs` column comes back `category`, while the
  same column on `var` stays as written), and the two pandas majors in CI spell the pre-write
  dtype differently (`str` on pandas 3.1.2, `object` on 2.3.3). So a verdict is never a statement
  about a dtype: it asks what the *values* are -- integral, in bounds, how many distinct non-null
  ones, which labels occur. The stored dtype is reported as information and never compared.

Every matrix read goes through `scguard.matrix.view`; a backed matrix has almost none of the
in-memory API, so touching one directly would pass in memory and break on the first backed file.
"""

from __future__ import annotations

import math
import numbers
import re
from collections.abc import Iterable, Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np

from scguard import matrix
from scguard.results import CheckResult, Status

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

#: How many duplicated labels a message names before it says "+N more".
MAX_NAMED_DUPLICATES = 5

#: How many offending or missing values one message or detail entry names before "+N more".
MAX_NAMED_VALUES = 5

#: How many of an axis's actual column names are listed when a declared one is absent.
MAX_NAMED_COLUMNS = 10

_AXES = {
    "obs": ("require_unique_obs_index", "rows"),
    "var": ("require_unique_var_index", "columns"),
}


def check_obs_index_unique(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.obs_index_unique` -- every `obs_name` occurs once."""
    return _check_index_unique(adata, contract, axis="obs", check_id="integrity.obs_index_unique")


def check_var_index_unique(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.var_index_unique` -- every `var_name` occurs once."""
    return _check_index_unique(adata, contract, axis="var", check_id="integrity.var_index_unique")


def _check_index_unique(adata: Any, contract: Contract, *, axis: str, check_id: str) -> CheckResult:
    key, noun = _AXES[axis]
    section = contract.section("integrity")

    if section is None:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            "no `integrity:` section in the contract",
            {"reason": "section_absent"},
        )
    if key not in section:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            f"`integrity.{key}` is not declared in the contract",
            {"reason": "key_absent"},
        )
    if not section[key]:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            f"`integrity.{key}` is false, so uniqueness was not checked",
            {"reason": "not_required"},
        )

    index = adata.obs_names if axis == "obs" else adata.var_names
    total = len(index)
    # `.duplicated()` marks the 2nd and later occurrences; `keep=False` marks all of them.
    repeated = sorted({str(label) for label in index[index.duplicated()]})
    affected = int(index.duplicated(keep=False).sum())

    # The same detail keys on both axes, so one consumer parses both; `axis` says which.
    details: dict[str, Any] = {
        "axis": axis,
        "n_labels": total,
        "n_duplicated_labels": len(repeated),
        "n_affected": affected,
        "duplicated_labels": repeated[:MAX_NAMED_DUPLICATES],
    }

    if not repeated:
        return CheckResult(
            check_id,
            Status.PASS,
            f"{axis} index is unique across {total} {noun}",
            details,
        )

    named = ", ".join(repr(label) for label in repeated[:MAX_NAMED_DUPLICATES])
    extra = len(repeated) - MAX_NAMED_DUPLICATES
    if extra > 0:
        named = f"{named} (+{extra} more)"
    return CheckResult(
        check_id,
        Status.FAIL,
        f"{axis} index has {len(repeated)} duplicated label(s) over {affected} of {total} {noun}: {named}",
        details,
    )


def check_shape_nonempty(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.shape_nonempty` -- neither axis is empty.

    The one check with no contract key of its own: it runs whenever `integrity:` is present,
    `integrity: {}` included. Deliberate -- a zero-length axis makes every other verdict
    vacuous ("0 of 0 cells have a duplicate label" is a `pass` that means nothing), and there
    is no contract under which zero cells is the intended answer.

    Judged on the AnnData's own declared shape, which anndata materialises at open in memory
    and backed alike, so this needs no matrix read at all.
    """
    check_id = "integrity.shape_nonempty"
    if contract.section("integrity") is None:
        return _skipped(check_id, "no `integrity:` section in the contract", "section_absent")

    n_obs, n_vars = int(adata.n_obs), int(adata.n_vars)
    empty = [axis for axis, size in (("obs", n_obs), ("var", n_vars)) if size == 0]
    details: dict[str, Any] = {"n_obs": n_obs, "n_vars": n_vars, "empty_axes": empty}

    if not empty:
        return CheckResult(
            check_id, Status.PASS, f"shape is {n_obs} x {n_vars}; neither axis is empty", details
        )
    named = " and ".join(f"{axis} has 0 {'cells' if axis == 'obs' else 'genes'}" for axis in empty)
    return CheckResult(
        check_id,
        Status.FAIL,
        f"shape is {n_obs} x {n_vars}: {named}, so every other verdict on this file is vacuous",
        details,
    )


def _declared_layers(contract: Contract) -> tuple[str, ...]:
    """Layer names the contract declares, sorted, with anndata's `None` key filtered out.

    `representation.layers` is where a contract names its layers (`allow_nan` says "in X and in
    every declared layer"), so this check reads that section for the *names* without judging
    what they claim to hold -- that is stage 2b's business.
    """
    representation = contract.section("representation")
    if not representation:
        return ()
    declared = representation.get("layers")
    if not isinstance(declared, Mapping):
        return ()
    return tuple(sorted(str(name) for name in declared if name is not None))


def _layer_names(adata: Any) -> set[str]:
    """The layer names that really exist.

    `adata.layers` iterates `X` as the key `None`, in a different position in memory and
    backed, so the key is filtered out before any name is treated as a layer.
    """
    return {str(name) for name in adata.layers if name is not None}


def check_no_nonfinite(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.no_nonfinite` -- no NaN and no Inf in `X` or in any declared layer.

    Reports the set it looked at: `details["matrices"]` carries one entry per matrix examined
    with its own counts, `details["layers_missing"]` every declared layer that is not in the
    file, and `details["matrices_unreadable"]` anything `matrix.view` refused (a legal `.h5ad`
    may carry `X=None` with its data in a layer). A `pass` from this check is a statement about
    a named list of matrices, never about "the file".

    `allow_nan` and `allow_inf` are judged only where the contract declares them: a class the
    contract says nothing about is counted and reported but never failed on, and
    `details["judged"]` says which classes could have failed.
    """
    check_id = "integrity.no_nonfinite"
    section = contract.section("integrity")
    if section is None:
        return _skipped(check_id, "no `integrity:` section in the contract", "section_absent")
    if "allow_nan" not in section and "allow_inf" not in section:
        return _skipped(
            check_id,
            "neither `integrity.allow_nan` nor `integrity.allow_inf` is declared in the contract",
            "key_absent",
        )

    allow_nan = section.get("allow_nan")
    allow_inf = section.get("allow_inf")
    judged = [name for name, allowed in (("nan", allow_nan), ("inf", allow_inf)) if allowed is False]

    declared_layers = _declared_layers(contract)
    present = _layer_names(adata)
    missing_layers = [name for name in declared_layers if name not in present]

    targets: list[tuple[str, Any]] = []
    unreadable: list[dict[str, Any]] = []
    try:
        # Reaching the object is the one thing `view()` cannot do for us. Every *read* of
        # it below goes through `matrix.view`; that, not the handoff here, is rule 8.
        targets.append(("X", adata.X))
    except Exception as exc:
        # A backed file whose `X` is absent raises here; that is data, not a crash.
        unreadable.append({"matrix": "X", "reason": f"{type(exc).__name__}: {exc}"})
    for name in declared_layers:
        if name in present:
            targets.append((f"layers[{name!r}]", adata.layers[name]))

    examined: list[dict[str, Any]] = []
    n_nan = n_posinf = n_neginf = 0
    for name, obj in targets:
        try:
            view = matrix.view(obj, name=name)
            counts = view.nonfinite_count()
        except matrix.MatrixError as exc:
            unreadable.append({"matrix": name, "reason": str(exc)})
            continue
        except Exception as exc:
            # The read itself failed -- a corrupt or truncated file, or a backed sparse
            # matrix on an anndata/scipy pair that cannot slice. Either way it is one
            # matrix we could not judge, not a crash of the whole run (rule 9).
            unreadable.append({"matrix": name, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        n_nan += counts.n_nan
        n_posinf += counts.n_posinf
        n_neginf += counts.n_neginf
        examined.append(
            {
                "matrix": name,
                "shape": list(view.shape),
                "dtype": str(view.dtype),
                "is_sparse": view.is_sparse,
                "is_backed": view.is_backed,
                "n_nan": counts.n_nan,
                "n_posinf": counts.n_posinf,
                "n_neginf": counts.n_neginf,
            }
        )

    names = [entry["matrix"] for entry in examined]
    unexamined_layers = sorted(present - {name for name in declared_layers if name in present})
    # A non-finite class the contract says nothing about cannot fail, but it also cannot be
    # waved through in silence: `allow_inf` absent with an infinity in the file means nobody
    # authorised that infinity, so the verdict is a warn and the message says which key is
    # missing. Reporting it as "allowed" would be a false statement about the contract.
    unjudged = [
        {"class": label, "count": count, "undeclared_key": f"integrity.{key}"}
        for label, count, key, allowed in (
            ("NaN", n_nan, "allow_nan", allow_nan),
            ("Inf", n_posinf + n_neginf, "allow_inf", allow_inf),
        )
        if count and allowed is None
    ]
    details: dict[str, Any] = {
        "allow_nan": allow_nan,
        "allow_inf": allow_inf,
        "judged": judged,
        "matrices_examined": names,
        "matrices": examined,
        "matrices_unreadable": unreadable,
        "layers_declared": list(declared_layers),
        "layers_missing": missing_layers,
        "layers_present": sorted(present),
        "layers_unexamined": unexamined_layers,
        "unjudged": unjudged,
        "n_nan": n_nan,
        "n_posinf": n_posinf,
        "n_neginf": n_neginf,
    }
    where = ", ".join(names) if names else "nothing"
    clauses = [f"examined {where}"]
    if unexamined_layers:
        # Present in the file, not declared in the contract, so outside this check's scope --
        # but a reader must be able to see from the record that it was not looked at.
        clauses.append(
            "not examined (undeclared): " + ", ".join(f"layers[{name!r}]" for name in unexamined_layers)
        )
    if missing_layers:
        clauses.append(
            f"declared layer(s) not in the file: {', '.join(repr(name) for name in missing_layers)}"
        )
    if unreadable:
        clauses.append(
            "unreadable: " + ", ".join(f"{entry['matrix']} ({entry['reason']})" for entry in unreadable)
        )
    if unjudged:
        clauses.append(
            "not judged: "
            + ", ".join(
                f"{item['count']} {item['class']} (`{item['undeclared_key']}` is not declared)"
                for item in unjudged
            )
        )
    tail = "; ".join(clauses)

    if not examined:
        # Nothing was read, so there is nothing to call clean. `pass` here would be the exact
        # green tick that means nothing.
        details["reason"] = "nothing_examined"
        return CheckResult(
            check_id, Status.WARN, f"no matrix could be examined for NaN or Inf; {tail}", details
        )

    n_inf = n_posinf + n_neginf
    offending = []
    if n_nan and allow_nan is False:
        offending.append(f"{n_nan} NaN")
    if n_inf and allow_inf is False:
        offending.append(f"{n_posinf} +Inf and {n_neginf} -Inf")
    if offending:
        culprits = ", ".join(
            entry["matrix"]
            for entry in examined
            if (entry["n_nan"] and allow_nan is False)
            or ((entry["n_posinf"] + entry["n_neginf"]) and allow_inf is False)
        )
        return CheckResult(
            check_id,
            Status.FAIL,
            f"{' and '.join(offending)} in {culprits}; {tail}",
            details,
        )

    found = f"{n_nan} NaN, {n_posinf} +Inf, {n_neginf} -Inf"
    # Only a class that is actually present *and* explicitly allowed may be called allowed.
    allowed = [
        name
        for name, value, count in (("nan", allow_nan, n_nan), ("inf", allow_inf, n_inf))
        if value is True and count
    ]
    if unjudged or missing_layers or unreadable:
        # Something in scope was not judged: a class the contract is silent about, a declared
        # layer that is not in the file, or a matrix that would not read. The numbers are
        # reported; the verdict is not green.
        return CheckResult(
            check_id,
            Status.WARN,
            f"found {found}, none of them a failure under this contract; {tail}",
            details,
        )
    if allowed:
        return CheckResult(
            check_id,
            Status.PASS,
            f"found {found}, allowed by `allow_{'`/`allow_'.join(allowed)}`; {tail}",
            details,
        )
    return CheckResult(check_id, Status.PASS, f"found {found}; {tail}", details)


def _skipped(check_id: str, message: str, reason: str) -> CheckResult:
    """A `skipped` record with the reason a consumer can branch on."""
    return CheckResult(check_id, Status.SKIPPED, message, {"reason": reason})


#: The semantic vocabulary a `kind:` may name. `float` and `numeric` are the same question asked
#: twice (docs/plan.md writes `numeric`, the stage brief writes `float`); both are accepted so a
#: contract written against either reads the same, and neither is ever renamed away.
KINDS: tuple[str, ...] = ("boolean", "categorical", "float", "integer", "numeric", "text")

_NUMERIC_KINDS = frozenset({"float", "integer", "numeric"})


def _is_boolean_value(value: Any) -> bool:
    """Is this value a boolean? Asked of the value, never of a dtype.

    `np.bool_` is not a `bool` subclass, so both are named. A `"True"` *string* is deliberately
    not a boolean: coercing one returns True for `"False"` as well, which is how a broken split
    passes a partition check (docs/plan.md, convention E).
    """
    return isinstance(value, bool | np.bool_)


def _real(value: Any) -> float | None:
    """The value as a float, or `None` when it is not a real number.

    Booleans are not numbers here. They convert to 0 and 1 without complaint, and letting them
    through would make `kind: integer` silently true of every flag column.
    """
    if _is_boolean_value(value) or isinstance(value, str):
        return None
    if isinstance(value, numbers.Real):
        return float(value)
    return None


def _is_integral(value: Any) -> bool:
    """Does this value hold a whole number? `3`, `3.0` and `np.int64(3)` do; `1.5` does not."""
    if _is_boolean_value(value) or isinstance(value, str):
        return False
    if isinstance(value, numbers.Integral):
        # Exact for an int of any size, which a float round trip would not be.
        return True
    real = _real(value)
    return real is not None and math.isfinite(real) and real == math.floor(real)


def _is_label_value(value: Any) -> bool:
    """Can this value serve as a discrete label -- a string, a boolean or a whole number?"""
    return isinstance(value, str) or _is_boolean_value(value) or _is_integral(value)


def _plain(value: Any) -> Any:
    """A detail-safe copy of a value: JSON types survive, anything else becomes its text.

    Determinism, not decoration: `repr(np.int64(3))` has changed between numpy majors, so a
    message built from raw values would differ between CI legs for no reason.
    """
    if value is None or isinstance(value, str | float):
        return value
    if _is_boolean_value(value):
        return bool(value)
    if isinstance(value, numbers.Integral):
        return int(value)
    if isinstance(value, numbers.Real):
        return float(value)
    return str(value)


def _capped(values: Sequence[Any]) -> list[Any]:
    """The first few values, made detail-safe. Order is the caller's; it is never sorted here."""
    return [_plain(value) for value in values[:MAX_NAMED_VALUES]]


def _named(values: Sequence[Any], total: int | None = None) -> str:
    """`'a', 'b' (+3 more)` -- what a message says about a capped list."""
    total = len(values) if total is None else total
    text = ", ".join(repr(_plain(value)) for value in values[:MAX_NAMED_VALUES])
    extra = total - min(len(values), MAX_NAMED_VALUES)
    return f"{text} (+{extra} more)" if extra > 0 else text


def _column_values(column: Any) -> tuple[np.ndarray, int]:
    """A column's non-null values as plain objects, plus how many nulls it has.

    Everything downstream judges *these*, never the column's dtype. `to_numpy(dtype=object)`
    decodes a pandas Categorical to the labels it stands for, so an object-of-strings column
    and the Categorical the same column becomes after an `.h5ad` round trip arrive here
    identical -- which is what makes the two CI pandas majors unable to change a verdict.
    """
    is_null = np.asarray(column.isna(), dtype=bool)
    objects = np.asarray(column.to_numpy(dtype=object), dtype=object)
    return objects[~is_null], int(is_null.sum())


def _fail(issue: str, **fields: Any) -> dict[str, Any]:
    return {"issue": issue, "severity": "fail", **fields}


def _warn(issue: str, **fields: Any) -> dict[str, Any]:
    return {"issue": issue, "severity": "warn", **fields}


def _usable_as_boolean(value: Any) -> bool:
    """True/False, or a number that is exactly 0 or 1.

    Measured (docs/plan.md, convention E): `1.0`/`0.0` coerce to a boolean correctly, while
    `"False"` coerces to True because a non-empty string is truthy. So the text form is not
    usable as a boolean and is not accepted here.
    """
    return _is_boolean_value(value) or _real(value) in (0.0, 1.0)


def _is_text_value(value: Any) -> bool:
    """Is the value itself a string?"""
    return isinstance(value, str)


def _is_number_value(value: Any) -> bool:
    """Is the value a real number (a boolean is not)?"""
    return _real(value) is not None


#: What each `kind:` asks of one value, and how a message words it. A table rather than a chain
#: of comparisons so that nothing in this module compares anything against a type name at all.
_KIND_TESTS: dict[str, tuple[Any, str]] = {
    "boolean": (_usable_as_boolean, "boolean (true/false, or exactly 0/1)"),
    "categorical": (_is_label_value, "a discrete label (text, boolean or whole number)"),
    "float": (_is_number_value, "a number"),
    "integer": (_is_integral, "a whole number"),
    "numeric": (_is_number_value, "a number"),
    "text": (_is_text_value, "text"),
}


def _kind_problems(kind: Any, values: np.ndarray) -> list[dict[str, Any]]:
    """What is wrong with these values under this `kind:`, as problem records.

    `kind` means *usable as*, never *stored as*: an `integer` column stored as float64 holding
    whole numbers passes and one holding `1.5` fails; a `categorical` column passes whether it
    is stored as object-of-strings or as a Categorical.
    """
    test = _KIND_TESTS.get(kind) if isinstance(kind, str) else None
    if test is None:
        return [_fail("unknown_kind", kind=_plain(kind), known_kinds=list(KINDS))]
    usable, wanted = test
    bad = [value for value in values if not usable(value)]

    problems = []
    if bad:
        problems.append(
            _fail(
                "kind",
                kind=kind,
                expected=wanted,
                n_offending=len(bad),
                offending_values=_capped(bad),
            )
        )
    if kind in _NUMERIC_KINDS:
        # An infinity in a column someone declared numeric is as silent a bug as a null: every
        # bound it is compared against is False, and every mean computed from it is `inf`.
        infinite = [value for value in values if (real := _real(value)) is not None and math.isinf(real)]
        if infinite:
            problems.append(_fail("non_finite_values", n_offending=len(infinite)))
    return problems


def _levels_problems(spec: Mapping[str, Any], n_levels: int | None) -> list[dict[str, Any]]:
    """`min_levels` / `max_levels`, both inclusive, counted in distinct non-null *values*.

    Counted in values and never in declared levels: a Categorical keeps a level with zero rows
    through a round trip and loses a level the data no longer has, so the dtype's own list of
    categories answers a different question (docs/plan.md, convention D).
    """
    problems: list[dict[str, Any]] = []
    if n_levels is None:
        # The values are unhashable, so they have no level count; `_judge_column` has already
        # failed the column for that and there is nothing here to add.
        return problems
    for key, issue, fails in (
        ("min_levels", "too_few_levels", lambda bound: n_levels < bound),
        ("max_levels", "too_many_levels", lambda bound: n_levels > bound),
    ):
        if key not in spec:
            continue
        bound = spec[key]
        if not _is_integral(bound):
            problems.append(_fail("malformed_spec", key=key, value=_plain(bound), expected="a whole number"))
            continue
        if fails(_real(bound)):
            problems.append(_fail(issue, key=key, bound=_plain(bound), n_levels=n_levels))
    return problems


def _bound_problems(spec: Mapping[str, Any], values: np.ndarray) -> list[dict[str, Any]]:
    """`min` / `max`, inclusive, compared against the column's own values with no rounding."""
    keys = [key for key in ("min", "max") if key in spec]
    if not keys:
        return []
    problems = []
    non_numeric = [value for value in values if _real(value) is None]
    if non_numeric:
        return [
            _fail(
                "bounds_need_numeric",
                keys=keys,
                n_offending=len(non_numeric),
                offending_values=_capped(non_numeric),
            )
        ]
    for key, issue in (("min", "below_min"), ("max", "above_max")):
        if key not in spec:
            continue
        bound = spec[key]
        if _real(bound) is None:
            problems.append(_fail("malformed_spec", key=key, value=_plain(bound), expected="a number"))
            continue
        # Compared against the stored values themselves, not a rounded copy: an int64 beyond
        # 2**53 would change value on the way through a float.
        outside = [value for value in values if (value < bound if key == "min" else value > bound)]
        if outside:
            problems.append(
                _fail(
                    issue,
                    key=key,
                    bound=_plain(bound),
                    n_offending=len(outside),
                    offending_values=_capped(outside),
                )
            )
    return problems


def _values_problems(spec: Mapping[str, Any], values: np.ndarray) -> list[dict[str, Any]]:
    """The declared `values:` set against the labels that actually occur.

    Asymmetric on purpose: a value outside the set is a `fail` (an unexpected label is wrong),
    a declared value that never appears is a `warn` (a missing one is often a legitimate
    subset). Both name what they found, capped.
    """
    if "values" not in spec:
        return []
    declared = spec["values"]
    if isinstance(declared, str) or not isinstance(declared, Sequence):
        return [_fail("malformed_spec", key="values", value=_plain(declared), expected="a list of values")]
    try:
        allowed = set(declared)
        observed = set(values.tolist())
    except TypeError:  # pragma: no cover - an unhashable label is its own problem
        return [_fail("malformed_spec", key="values", value=str(declared), expected="hashable values")]

    problems = []
    unexpected = sorted(observed - allowed, key=repr)
    if unexpected:
        problems.append(
            _fail(
                "unexpected_values",
                declared_values=[_plain(value) for value in declared][:MAX_NAMED_VALUES],
                n_offending=len(unexpected),
                offending_values=_capped(unexpected),
            )
        )
    never_seen = sorted(allowed - observed, key=repr)
    if never_seen:
        problems.append(
            _warn("missing_values", n_missing=len(never_seen), missing_values=_capped(never_seen))
        )
    return problems


#: The keys a column spec may carry, in the order a detail lists them.
_SPEC_KEYS: tuple[str, ...] = ("kind", "min_levels", "max_levels", "values", "min", "max")


def _worst(problems: Sequence[Mapping[str, Any]]) -> Status:
    if any(problem["severity"] == "fail" for problem in problems):
        return Status.FAIL
    return Status.WARN if problems else Status.PASS


def _judge_column(frame: Any, name: str, spec: Any) -> dict[str, Any]:
    """One declared column's outcome, as a detail entry.

    The same function answers for `obs` and for `var`, which is what makes the two checks'
    detail keys identical -- `axis` is the only thing that differs between them.
    """
    spec = spec if isinstance(spec, Mapping) else {}
    declared = [key for key in _SPEC_KEYS if key in spec]
    entry: dict[str, Any] = {
        "column": name,
        "present": False,
        "declared": declared,
        "stored_dtype": None,
        "n_values": None,
        "n_null": None,
        "n_levels": None,
        "problems": [],
        "status": str(Status.FAIL),
    }

    # One mapping for both the presence test and the lookup, so the record can never say
    # "`0` not in obs; obs has '0'" -- a column name need not be a string.
    by_name: dict[str, list[Any]] = {}
    for stored in frame.columns:
        by_name.setdefault(str(stored), []).append(stored)
    if name not in by_name:
        # You declared it; it is not there. A `fail`, never a skip.
        entry["problems"] = [_fail("absent")]
        return entry
    if len(by_name[name]) > 1:
        # Two columns of one name: `frame[name]` would hand back a frame, not a column, and
        # every judgement below would raise. One record, one fail (rule 9).
        entry["present"] = True
        entry["problems"] = [_fail("duplicated_column", n_occurrences=len(by_name[name]))]
        return entry

    column = frame[by_name[name][0]]
    values, n_null = _column_values(column)
    entry["present"] = True
    # Information only. No verdict anywhere below is a statement about this string.
    entry["stored_dtype"] = str(column.dtype)
    entry["n_values"] = len(column)
    entry["n_null"] = n_null
    try:
        entry["n_levels"] = len(set(values.tolist()))
    except TypeError:
        # Lists or arrays stored per cell: unhashable, so there is no level count to give.
        # An `.h5ad` cannot hold one, but an in-memory AnnData can, and a crash here would
        # cost the whole run its records.
        entry["n_levels"] = None

    problems: list[dict[str, Any]] = []
    if entry["n_levels"] is None:
        problems.append(_fail("unhashable_values"))
    if n_null:
        # A null in a column someone declared is a silent bug by definition, and stage 3's
        # split checks depend on there being none.
        problems.append(_fail("nulls", n_null=n_null))
    if "kind" in spec:
        problems.extend(_kind_problems(spec["kind"], values))
    problems.extend(_levels_problems(spec, entry["n_levels"]))
    problems.extend(_bound_problems(spec, values))
    problems.extend(_values_problems(spec, values))

    entry["problems"] = problems
    entry["status"] = str(_worst(problems))
    return entry


def _problem_text(entry: Mapping[str, Any], problem: Mapping[str, Any], *, axis: str, available: str) -> str:
    """One problem as a clause for the human message."""
    issue = problem["issue"]
    if issue == "absent":
        return f"not in {axis}; {axis} has {available}"
    if issue == "duplicated_column":
        return f"appears {problem['n_occurrences']} times in {axis}; a name must be unique"
    if issue == "unhashable_values":
        return "holds values that are not comparable labels (a list or array per row)"
    if issue == "nulls":
        return f"{problem['n_null']} null value(s)"
    if issue == "unknown_kind":
        return f"unknown kind {problem['kind']!r} (known: {', '.join(problem['known_kinds'])})"
    if issue == "kind":
        named = _named(problem["offending_values"], problem["n_offending"])
        return (
            f"{problem['n_offending']} value(s) are not {problem['expected']} "
            f"(stored as {entry['stored_dtype']}): {named}"
        )
    if issue == "non_finite_values":
        return f"{problem['n_offending']} infinite value(s)"
    if issue == "too_few_levels":
        return f"{problem['n_levels']} distinct value(s), fewer than `min_levels: {problem['bound']}`"
    if issue == "too_many_levels":
        return f"{problem['n_levels']} distinct value(s), more than `max_levels: {problem['bound']}`"
    if issue == "below_min":
        return (
            f"{problem['n_offending']} value(s) below `min: {problem['bound']}`: "
            f"{_named(problem['offending_values'], problem['n_offending'])}"
        )
    if issue == "above_max":
        return (
            f"{problem['n_offending']} value(s) above `max: {problem['bound']}`: "
            f"{_named(problem['offending_values'], problem['n_offending'])}"
        )
    if issue == "bounds_need_numeric":
        return (
            f"`{'`/`'.join(problem['keys'])}` needs numbers, but {problem['n_offending']} value(s) "
            f"are not: {_named(problem['offending_values'], problem['n_offending'])}"
        )
    if issue == "unexpected_values":
        return (
            f"{problem['n_offending']} value(s) outside the declared set: "
            f"{_named(problem['offending_values'], problem['n_offending'])}"
        )
    if issue == "missing_values":
        return (
            f"{problem['n_missing']} declared value(s) never occur: "
            f"{_named(problem['missing_values'], problem['n_missing'])}"
        )
    return f"{issue} {problem}"  # pragma: no cover - every issue above has a clause


def check_obs_columns_declared(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.obs_columns_declared` -- every declared `obs` column exists and fits its spec."""
    return _check_columns_declared(adata, contract, axis="obs", check_id="integrity.obs_columns_declared")


def check_var_columns_declared(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.var_columns_declared` -- the same, on `var`."""
    return _check_columns_declared(adata, contract, axis="var", check_id="integrity.var_columns_declared")


def _check_columns_declared(adata: Any, contract: Contract, *, axis: str, check_id: str) -> CheckResult:
    """Judge `integrity.{axis}_columns` against the values in that axis's annotations.

    Every declared column gets an entry in `details["columns"]`, whatever happened to the ones
    before it, so a contract with one bad column among five still reports all five.
    """
    key = f"{axis}_columns"
    section = contract.section("integrity")
    if section is None:
        return _skipped(check_id, "no `integrity:` section in the contract", "section_absent")
    if key not in section:
        return _skipped(check_id, f"`integrity.{key}` is not declared in the contract", "key_absent")

    declared = section[key] or {}
    frame = adata.obs if axis == "obs" else adata.var
    actual = [str(name) for name in frame.columns]
    if not declared:
        return _skipped(
            check_id,
            f"`integrity.{key}` declares no column, so none was checked",
            "nothing_declared",
        )

    columns = [_judge_column(frame, str(name), declared[name]) for name in sorted(declared, key=str)]
    counts = {status: 0 for status in ("pass", "warn", "fail")}
    for entry in columns:
        counts[entry["status"]] += 1

    details: dict[str, Any] = {
        "axis": axis,
        "n_declared": len(columns),
        "n_passed": counts["pass"],
        "n_warned": counts["warn"],
        "n_failed": counts["fail"],
        "n_available": len(actual),
        "available_columns": actual[:MAX_NAMED_COLUMNS],
        "columns": columns,
    }

    available = _named(actual, len(actual)) if actual else "no columns at all"
    clauses = [
        f"`{entry['column']}` {_problem_text(entry, problem, axis=axis, available=available)}"
        for entry in columns
        if entry["problems"]
        for problem in entry["problems"]
    ]
    noun = f"declared {axis} column(s)"
    if not clauses:
        return CheckResult(check_id, Status.PASS, f"all {len(columns)} {noun} fit their spec", details)
    summary = f"{counts['fail']} failed, {counts['warn']} warned of {len(columns)} {noun}: "
    status = Status.FAIL if counts["fail"] else Status.WARN
    return CheckResult(check_id, status, summary + "; ".join(clauses), details)


# ------------------------------------------------------- orientation (plan.md, convention C)
#
# The convention this check assumes, and how it establishes it: none and all of them. It is the
# check that establishes the convention every *other* check assumes -- that rows are cells and
# columns are genes. Nothing in the `.h5ad` format records which axis is which, and anndata
# accepts a genes x cells file without a murmur, so a row-sum statistic on one is a perfectly
# well-formed number about the wrong axis (plan.md measured 1.896785 on a 600x400 transposed
# file). It establishes the convention from the *labels* and the annotation column names, names
# the evidence in its detail, and reports `warn` rather than `pass` when there is none: a check
# that guesses the axis is worse than no check, because it turns an open question into a false
# certainty.

#: How many labels of one axis are classified. Shorter axes are classified whole.
MAX_SAMPLED_LABELS = 500

#: The share of a sample one reading must hold before the axis is read as that kind. Two thirds
#: is a clear majority: a file with a quarter of its labels cryptic still reads, and a near-even
#: split reads `unknown` rather than resolving a coin toss into a verdict.
MAJORITY_FRACTION = 2 / 3

#: The longest string still treated as symbol-shaped; past this it is prose or a path, not a gene.
MAX_SYMBOL_LENGTH = 20

#: Ensembl accessions -- `ENSG00000141510`, `ENSMUSG00000017167`, with or without a `.3` version
#: suffix. Transcript ids (`ENST...`) count: they label features, never cells.
_ENSEMBL = re.compile(r"^ENS[A-Z]{0,6}[GT]\d{6,}(?:\.\d+)?$")

#: `gene_0`, `feature_12`, `Gene-7` -- this repo's house style and many pipelines'.
_GENE_PREFIX = re.compile(r"^(?:gene|feature)[-_]\S*$", re.IGNORECASE)

#: `cell_0`, `barcode_12`.
_CELL_PREFIX = re.compile(r"^(?:cell|barcode)[-_]\S*$", re.IGNORECASE)

#: Barcodes: a run of 12 or more bases, with any number of prefix segments and any number of
#: suffix segments. Deliberately generous on the decorations, because real barcodes arrive
#: wearing all of them -- `AAACCTGAGAAACCAT-1`, `-1-0` from a `concat`, `-1_1` from a Seurat
#: merge, `.1` from `make.unique`, `-L001`, `10X_P7_4_AAACCTGAGAAACCAT-1` (two prefix segments),
#: `donor1_tissueA_AAACCTGA...-1`. The 12-base run is what identifies it, and no gene identifier
#: has one: `ENSG00000141510`, `AT1G01010` and `MT-CO1` carry no 12-letter stretch of A/C/G/T/N.
_BARCODE = re.compile(r"^(?:[A-Za-z0-9]+[-_.:])*[ACGTN]{12,}(?:[-_.][A-Za-z0-9]+)*$")

#: Symbol-shaped: `CD3E`, `MT-CO1`, `HLA-DRB1`. Upper case, starting with a letter. This is a
#: *shape*, never a gene list: shipping one would be a biological claim, which plan.md puts out
#: of scope. A label matching nothing is `unknown`, which is ordinary and costs the file nothing.
#:
#: **This shape is not distinctive, and it does not decide an axis on its own** -- see
#: `_PROVISIONAL_GENES`. No regex separates the gene `H19` from the plate well `H12`, or `TP53`
#: from the condition label `CTRL1`; a check that read one as decisive would state the wrong axis
#: with confidence on every plate-based and pseudobulk file, which is this project's own bug class.
_SYMBOL = re.compile(r"^[A-Z][A-Z0-9]*(?:[-.][A-Z0-9]+)*$")

#: Nucleotides, so a short all-ACGT string (`CAT`, `TAC`) is never read as a symbol on its shape.
_BASES = frozenset("ACGTN")

#: Every morphology class, in the order the detail reports them. Append-only, never renamed.
MORPHOLOGY_CLASSES: tuple[str, ...] = (
    "ensembl",
    "symbol",
    "gene_prefix",
    "barcode",
    "cell_prefix",
    "unknown",
)

#: Gene-ish shapes that identify an axis by themselves: an Ensembl accession and a `gene_` /
#: `feature_` prefix are written by a pipeline that meant genes, and nothing names a cell that way.
_GENE_CLASSES = frozenset({"ensembl", "gene_prefix"})

#: Gene-ish shapes that only *corroborate*. A majority of these reads `genes_provisional`, which
#: becomes a reading only if the same axis carries a gene-only column or the opposite axis reads
#: cells; otherwise the axis is `unknown`, which is the honest answer for `A1 ... P24`.
_PROVISIONAL_GENE_CLASSES = frozenset({"symbol"})

_CELL_CLASSES = frozenset({"barcode", "cell_prefix"})

#: Everything gene-ish, for the reported `n_gene_like` count only -- never for a verdict.
_ANY_GENE_CLASS = _GENE_CLASSES | _PROVISIONAL_GENE_CLASSES

#: The reading a majority of merely-provisional gene shapes gives. Never reaches the decision
#: table: `_resolve_provisional` turns it into `genes` or `unknown` first.
_PROVISIONAL_GENES = "genes_provisional"

#: How a message describes each class.
_CLASS_PHRASES: dict[str, str] = {
    "ensembl": "Ensembl-shaped",
    "symbol": "symbol-shaped",
    "gene_prefix": "`gene_`/`feature_`-prefixed",
    "barcode": "barcode-shaped",
    "cell_prefix": "`cell_`/`barcode_`-prefixed",
    "unknown": "unrecognised",
}

#: Annotation column names that can only describe genes. An **append-only convention**: a name
#: not listed here contributes exactly zero, and nothing that could sit on either axis belongs
#: (`total_counts` and `batch` are on both in the wild, so they say nothing and are absent).
GENE_AXIS_COLUMNS: tuple[str, ...] = (
    "dispersions",
    "dispersions_norm",
    "feature_biotype",
    "feature_id",
    "feature_name",
    "feature_reference",
    "gene_id",
    "gene_ids",
    "gene_name",
    "gene_symbol",
    "gene_symbols",
    "highly_variable",
    "highly_variable_rank",
    "mean_counts",
    "means",
    # Not `n_cells`: it is `var`'s after `filter_genes`, but it is also the standard `obs` column
    # of a pseudobulk or metacell object (how many cells went into this row), so by this list's
    # own rule -- only names that cannot belong to both axes -- it must contribute zero.
    "n_cells_by_counts",
    "pct_dropout_by_counts",
)

#: The same, for names that can only describe cells. Append-only, same rule.
CELL_AXIS_COLUMNS: tuple[str, ...] = (
    "cell_type",
    "celltype",
    "doublet_score",
    "leiden",
    "louvain",
    "n_genes",
    "n_genes_by_counts",
    "pct_counts_mt",
    "percent_mito",
    "predicted_doublet",
)

#: What a pair of axis readings means. `obs` first, `var` second. Shape is deliberately absent:
#: a 500-cell x 2000-HVG file is ordinary, so `n_obs` against `n_vars` gets no vote at all.
_ORIENTATION_TABLE: dict[tuple[str, str], tuple[Status, str]] = {
    ("cells", "genes"): (Status.PASS, "cells_x_genes"),
    ("cells", "unknown"): (Status.PASS, "obs_is_cells_var_unknown"),
    ("unknown", "genes"): (Status.PASS, "var_is_genes_obs_unknown"),
    ("genes", "cells"): (Status.FAIL, "axes_swapped"),
    ("genes", "unknown"): (Status.FAIL, "obs_carries_gene_identifiers"),
    ("unknown", "cells"): (Status.FAIL, "var_carries_cell_identifiers"),
    ("unknown", "unknown"): (Status.WARN, "indeterminate"),
    ("cells", "cells"): (Status.WARN, "conflicting_evidence"),
    ("genes", "genes"): (Status.WARN, "conflicting_evidence"),
}

#: The advice a `fail` ends with. Said, never done: plan.md forbids auto-fixing.
_TRANSPOSE_HINT = "the file looks stored genes x cells -- `adata.T` before writing"


def _label_class(label: Any) -> str:
    """Which morphology class one label falls in, or `unknown`.

    Order matters. A 10x barcode is an upper-case run of letters and satisfies the symbol shape
    as well, so the barcode and prefix tests run first; `CAT` is excluded from the symbol shape
    by `_BASES` for the mirror-image reason.
    """
    text = str(label).strip()
    if not text:
        return "unknown"
    if _CELL_PREFIX.match(text):
        return "cell_prefix"
    if _GENE_PREFIX.match(text):
        return "gene_prefix"
    if _BARCODE.match(text):
        return "barcode"
    if _ENSEMBL.match(text):
        return "ensembl"
    if 2 <= len(text) <= MAX_SYMBOL_LENGTH and _SYMBOL.match(text) and not set(text) <= _BASES:
        return "symbol"
    return "unknown"


def _sample_positions(length: int, limit: int = MAX_SAMPLED_LABELS) -> list[int]:
    """Evenly spaced positions into an axis of `length` labels -- never the first `limit`.

    Real files arrive sorted: by chromosome, by name, by mean expression. The first 500 labels
    of a sorted axis are not a sample of it, they are its corner, and a file whose first block
    is Ensembl and whose tail is cryptic would read as a confident gene axis. Spacing is a pure
    function of the length, so the same file always yields the same positions and the same
    counts.
    """
    if length <= 0:
        return []
    if length <= limit:
        return list(range(length))
    spaced = np.rint(np.linspace(0, length - 1, limit)).astype(np.int64)
    return [int(position) for position in np.unique(spaced)]


def _morphology(labels: Iterable[Any]) -> tuple[dict[str, int], str]:
    """Classify a sample of labels: the per-class counts and the reading they give.

    A reading needs `MAJORITY_FRACTION` of the sample, so 340 of 500 does not read as anything
    and the counts are reported either way -- a user disputing the verdict can see which it was.

    Only the distinctive gene shapes read as `genes` outright. A majority of symbol-shaped
    labels reads as `_PROVISIONAL_GENES`, because `A1 ... P24` (a plate), `CTRL1 ... KO12` (a
    pseudobulk design) and `GSM4293024` (an accession) are all symbol-shaped and none of them
    is a gene.
    """
    counts = dict.fromkeys(MORPHOLOGY_CLASSES, 0)
    for label in labels:
        counts[_label_class(label)] += 1

    sampled = sum(counts.values())
    if sampled == 0:
        return counts, "unknown"
    gene_like = sum(counts[name] for name in MORPHOLOGY_CLASSES if name in _GENE_CLASSES)
    provisional = sum(counts[name] for name in MORPHOLOGY_CLASSES if name in _PROVISIONAL_GENE_CLASSES)
    cell_like = sum(counts[name] for name in MORPHOLOGY_CLASSES if name in _CELL_CLASSES)
    # The classes are disjoint, so no two of these can clear a two-thirds majority at once and
    # the order below decides nothing.
    needed = math.ceil(sampled * MAJORITY_FRACTION)
    if gene_like >= needed:
        return counts, "genes"
    if cell_like >= needed:
        return counts, "cells"
    if gene_like + provisional >= needed:
        return counts, _PROVISIONAL_GENES
    return counts, "unknown"


def _metadata_reading(columns: Iterable[Any]) -> tuple[list[str], list[str], str]:
    """Recognised gene-only and cell-only column names on one axis, and the reading they give.

    Finding `highly_variable` on `obs` is evidence on its own: no convention puts it there. Both
    names at once on one axis is contradictory, not a tie-break.
    """
    names = [str(name) for name in columns]
    gene_names = sorted({name for name in names if name.lower() in GENE_AXIS_COLUMNS})
    cell_names = sorted({name for name in names if name.lower() in CELL_AXIS_COLUMNS})
    if gene_names and cell_names:
        return gene_names, cell_names, "conflict"
    if gene_names:
        return gene_names, cell_names, "genes"
    if cell_names:
        return gene_names, cell_names, "cells"
    return gene_names, cell_names, "unknown"


def _axis_evidence(index: Any, columns: Any, *, axis: str) -> dict[str, Any]:
    """Everything this check knows about one axis. Reads labels and column names; never `X`."""
    length = len(index)
    positions = _sample_positions(length)
    labels = [index[position] for position in positions]
    counts, morphology = _morphology(labels)
    gene_names, cell_names, metadata = _metadata_reading(columns)

    if metadata == "conflict":
        reading = "conflict"
    elif morphology == _PROVISIONAL_GENES:
        # A gene-only column on this axis is the corroboration the shape needed; a cell-only
        # column outweighs it outright, which is how a `cell_type` column rescues a plate.
        reading = metadata if metadata != "unknown" else _PROVISIONAL_GENES
    else:
        # A list, not a set: nothing about this verdict may depend on set iteration order.
        stated = [reading for reading in (morphology, metadata) if reading != "unknown"]
        if len(stated) == 2 and stated[0] != stated[1]:
            reading = "conflict"
        else:
            reading = stated[0] if stated else "unknown"

    return {
        "axis": axis,
        "n_labels": length,
        "n_sampled": len(positions),
        "morphology_counts": counts,
        "n_gene_like": sum(counts[name] for name in MORPHOLOGY_CLASSES if name in _ANY_GENE_CLASS),
        "n_cell_like": sum(counts[name] for name in MORPHOLOGY_CLASSES if name in _CELL_CLASSES),
        "morphology_reading": morphology,
        "gene_only_columns": gene_names,
        "cell_only_columns": cell_names,
        "metadata_reading": metadata,
        "reading": reading,
        "reading_was_provisional": False,
    }


def _resolve_provisional(
    obs: Mapping[str, Any], var: Mapping[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Turn a `_PROVISIONAL_GENES` reading into `genes` or `unknown`, one axis at a time.

    A symbol-shaped axis is read as genes only once the *other* axis is read as cells; alone it
    is `unknown`, so a plate (`A1 ... P24`) against unrecognised row labels is indeterminate
    rather than confidently wrong. Promotion never changes a verdict's status -- `genes` against
    `cells` fails where `unknown` against `cells` also fails, and `cells` against `genes` passes
    where `cells` against `unknown` also passes -- only which reason and message are reported.
    Both axes resolve against the other's *unresolved* reading, which is never `cells` for a
    provisional axis, so the result does not depend on the order of the two.
    """
    resolved: list[dict[str, Any]] = []
    for entry, other in ((obs, var), (var, obs)):
        if entry["reading"] != _PROVISIONAL_GENES:
            resolved.append(dict(entry))
            continue
        promoted = "genes" if other["reading"] == "cells" else "unknown"
        resolved.append({**entry, "reading": promoted, "reading_was_provisional": True})
    return resolved[0], resolved[1]


def _dominant_class(counts: Mapping[str, int]) -> str:
    """The class holding most of the sample. Ties break by `MORPHOLOGY_CLASSES` order, not by
    dict or set iteration, so the message is as deterministic as the verdict."""
    return max(MORPHOLOGY_CLASSES, key=lambda name: (counts.get(name, 0), -MORPHOLOGY_CLASSES.index(name)))


def _evidence_phrase(entry: Mapping[str, Any]) -> str:
    """One axis's evidence, short enough for a one-line message."""
    counts = entry["morphology_counts"]
    sampled = entry["n_sampled"]
    if sampled == 0:
        parts = ["no labels at all"]
    else:
        dominant = _dominant_class(counts)
        parts = [f"{counts[dominant]} of {sampled} {_CLASS_PHRASES[dominant]}"]
    recognised = list(entry["gene_only_columns"]) + list(entry["cell_only_columns"])
    if recognised:
        named = ", ".join(f"`{name}`" for name in recognised[:MAX_NAMED_COLUMNS])
        parts.append(f"column(s) {named}")
    if entry["reading_was_provisional"] and entry["reading"] == "unknown":
        parts.append("symbol-shaped alone does not name an axis")
    return "; ".join(parts)


def _orientation_message(reason: str, obs: Mapping[str, Any], var: Mapping[str, Any]) -> str:
    """The sentence a user acts on. A `fail` names the fix, not just the fault."""
    obs_evidence = f"obs ({_evidence_phrase(obs)})"
    var_evidence = f"var ({_evidence_phrase(var)})"
    shape = f"shape is {obs['n_labels']} x {var['n_labels']}, which was not used as evidence"

    if reason == "cells_x_genes":
        return f"stored cells x genes: {obs_evidence} reads as cells, {var_evidence} as genes; {shape}"
    if reason == "obs_is_cells_var_unknown":
        return (
            f"stored cells x genes on the evidence of obs alone: {obs_evidence} reads as cells, "
            f"while var was not recognised either way, {var_evidence}, which is ordinary; {shape}"
        )
    if reason == "var_is_genes_obs_unknown":
        return (
            f"stored cells x genes on the evidence of var alone: {var_evidence} reads as genes, "
            f"while obs was not recognised either way, {obs_evidence}, which is ordinary; {shape}"
        )
    if reason == "axes_swapped":
        return (
            f"the axes are swapped: {obs_evidence} carries gene identifiers and "
            f"{var_evidence} carries cell identifiers; {_TRANSPOSE_HINT}; {shape}"
        )
    if reason == "obs_carries_gene_identifiers":
        return (
            f"obs carries gene identifiers, whatever var holds: {obs_evidence}, "
            f"against {var_evidence}; {_TRANSPOSE_HINT}; {shape}"
        )
    if reason == "var_carries_cell_identifiers":
        return (
            f"var carries cell identifiers, whatever obs holds: {var_evidence}, "
            f"against {obs_evidence}; {_TRANSPOSE_HINT}; {shape}"
        )
    if reason == "conflicting_evidence":
        return (
            f"contradictory evidence about which axis is which: {obs_evidence}, {var_evidence}; "
            "this is not a pass -- until it is resolved, every per-cell verdict on this file "
            "may be a statement about genes"
        )
    return (
        f"cannot tell which axis is which: {obs_evidence}, {var_evidence}; "
        "this is not a pass -- every per-cell verdict on this file may be a statement about "
        f"genes; {shape}"
    )


def check_orientation_plausible(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.orientation_plausible` -- is the matrix stored cells x genes?

    Judged from identifier morphology (decisive where the shape is distinctive -- an Ensembl
    accession, a `gene_` prefix, a barcode; only corroborating where it is not, as a bare
    symbol shape is) and from `obs`/`var` column names, and never from the shape: a 500-cell
    x 2000-HVG file is an ordinary thing to own, so a check that voted on `n_obs` against
    `n_vars` would be a false alarm on half the real files in existence. The shape travels in
    the detail as context only.

    **A file whose orientation cannot be read never comes back `pass`.** `pass` means "I found
    positive evidence of cells x genes"; no evidence is `warn`, and contradictory evidence is
    `warn` too. The matrix is never read, so this costs the same on a 2-million-cell file as on
    a fixture, and nothing is mutated or transposed -- the message says what to do, this does
    not do it.
    """
    check_id = "integrity.orientation_plausible"
    key = "check_orientation"
    section = contract.section("integrity")
    if section is None:
        return _skipped(check_id, "no `integrity:` section in the contract", "section_absent")
    if key not in section:
        return _skipped(check_id, f"`integrity.{key}` is not declared in the contract", "key_absent")
    if not section[key]:
        return _skipped(
            check_id, f"`integrity.{key}` is false, so orientation was not checked", "not_required"
        )

    try:
        obs = _axis_evidence(adata.obs_names, adata.obs.columns, axis="obs")
        var = _axis_evidence(adata.var_names, adata.var.columns, axis="var")
    except Exception as exc:  # one record per id, always -- a check that returns nothing reads as green
        return CheckResult(
            check_id,
            Status.WARN,
            f"orientation could not be read: {type(exc).__name__}: {exc}",
            {"reason": "internal_error", "error": f"{type(exc).__name__}: {exc}"},
        )

    obs, var = _resolve_provisional(obs, var)

    if "conflict" in (obs["reading"], var["reading"]):
        status, reason = Status.WARN, "conflicting_evidence"
    else:
        status, reason = _ORIENTATION_TABLE[obs["reading"], var["reading"]]

    details: dict[str, Any] = {
        "reason": reason,
        "obs_reading": obs["reading"],
        "var_reading": var["reading"],
        "n_obs": obs["n_labels"],
        "n_vars": var["n_labels"],
        "shape_is_context_only": True,
        "majority_fraction": MAJORITY_FRACTION,
        "obs": obs,
        "var": var,
    }
    return CheckResult(check_id, status, _orientation_message(reason, obs, var), details)
