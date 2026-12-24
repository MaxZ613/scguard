"""Split hygiene: did the recorded train/val/test split actually separate anything?

The bug being hunted is **donor leakage** -- the same donor's cells on both sides of the split, so
a model is scored on people it was trained on and every metric is optimistic. Nothing raises, the
split column looks perfect, and `split.no_overlap` is the check this package was pitched on.

**The convention each check here assumes, and how it establishes it** (docs/plan.md, "Assumed
conventions"):

* Every check here assumes a declared split column can be *read as a split at all*, and
  `_read_split` establishes that before any arithmetic runs. This is convention E, the one this
  project nearly shipped: `bool("False")` is `True`, because a non-empty string is truthy. A
  split column that round-tripped through a CSV holds the strings `"True"`/`"False"`, and a
  partition check written the obvious way reads every single cell as train, finds complete
  coverage, and returns a confident **pass on a split that does not exist**. So a text form is
  never accepted as a boolean here -- not `"True"`, not `"False"`, not `"0"`. A declared boolean
  column holding text is a hard `fail` from `split.partition`, named as such, and the other two
  checks report `warn` rather than a verdict they could not measure.
* `split.partition` assumes nothing else. It counts rows.
* `split.no_overlap` and `split.stratum_coverage` additionally assume the split reading is
  usable. Where it is not, they `warn` with what they measured and point at `split.partition`:
  a `fail` from them would claim a leak that was never measured, and a `pass` would be the green
  tick this tool exists to prevent.
* Nothing here counts a *declared* level: `min_groups_per_stratum` and every group count observe
  the rows (docs/plan.md, convention D). A category with zero rows survives a round trip, and a
  level the data no longer has vanishes from the dtype, so the dtype's own list of categories
  answers a different question.

**No matrix is read.** These checks judge `obs` columns and nothing else; every column is read
through `scguard.values.column_values`, which decodes a pandas Categorical to the labels it
stands for, so an object-of-strings column and the Categorical it becomes after an `.h5ad` round
trip arrive here identical.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np

from scguard.results import CheckResult, Status
from scguard.values import (
    MAX_NAMED_VALUES,
    as_real,
    capped,
    column_values,
    is_boolean_value,
    is_integral,
    is_label_value,
    is_placeholder_value,
    is_text_value,
    named_values,
    plain,
)

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

PARTITION = "split.partition"
NO_OVERLAP = "split.no_overlap"
STRATUM_COVERAGE = "split.stratum_coverage"

#: How many cell labels a partition message names before it says "+N more". The same cap as
#: `MAX_NAMED_VALUES`, spelled separately only because it counts cells rather than values.
MAX_NAMED_CELLS = MAX_NAMED_VALUES

#: How many of `obs`'s actual column names are listed when a declared one is absent.
MAX_NAMED_COLUMNS = 10

#: The two spellings of a split, and the noun each one's entries get in a message.
_FORMS: tuple[str, ...] = ("boolean_columns", "columns")


def _fail(issue: str, **fields: Any) -> dict[str, Any]:
    return {"issue": issue, "severity": "fail", **fields}


def _warn(issue: str, **fields: Any) -> dict[str, Any]:
    return {"issue": issue, "severity": "warn", **fields}


def _skipped(check_id: str, message: str, reason: str) -> CheckResult:
    """A `skipped` record with the reason a consumer can branch on."""
    return CheckResult(check_id, Status.SKIPPED, message, {"reason": reason})


def _flag(value: Any) -> bool | None:
    """`True`/`False` for a value usable as a boolean, `None` for anything else.

    The `None` is convention E's whole point. A text value has no boolean reading at all, so it
    comes back `None` here rather than the truthiness Python would hand out -- `bool("False")`
    is `True`, and a column of those would read as every-cell-is-train.

    Deliberately not a second opinion on `scguard.values.usable_as_boolean`: it asks the same
    question through the same predicates, and only also returns *which* boolean.
    """
    if is_boolean_value(value):
        # Already known to be a real boolean, so this reads True or False and nothing else.
        return bool(value)
    real = as_real(value)
    if real == 1.0:
        return True
    if real == 0.0:
        return False
    return None


def _type_name(value: Any) -> str:
    """The type a value is judged as, with numpy's text and boolean twins read as their builtin.

    `numpy.str_` is a `str` subclass whose `__name__` is `str_`, so judging a value by its type
    name alone reports `np.str_("train")` and `"train"` as two different types that spell the
    same way -- a split column read from an `.h5ad` and the same column built by hand would then
    disagree. Only the spelling matters here, so a `str` is a `str`.
    """
    if isinstance(value, str):
        return "str"
    if isinstance(value, bool | np.bool_):
        return "bool"
    return type(value).__name__


def _identity(value: Any) -> tuple[str, Any]:
    """A hashable identity for a label that never merges two types into one.

    `str(plain(3))` and `str(plain("3"))` are both `'3'`, so a display name alone would silently
    fuse the number `3` and the string `"3"` into one split -- and two splits fused into one hide
    every overlap between them. The type name travels with the value so the fusion is detectable.
    """
    flat = plain(value)
    return (_type_name(flat), flat)


def _group_key(value: Any) -> Any:
    """The identity two cells must share to count as the same group.

    Not `_identity`: that one keeps two types apart, which is the safe direction for a split
    *name* (fusing train and test hides every overlap between them) and the dangerous one for a
    group *id* (splitting one donor in two hides the leak). So `3` and `3.0` are deliberately one
    donor here, and `mixed_types` warns that the file spells one id two ways.

    `bytes` are decoded rather than left to `plain`, which would stringify `b"donor_A"` to
    `"b'donor_A'"` -- a key distinct from `"donor_A"`, splitting one donor into two and reporting
    a real straddle as a clean non-overlap.
    """
    if isinstance(value, bytes | bytearray):
        return plain(bytes(value).decode("utf-8", "replace"))
    return plain(value)


def _decode(column: Any) -> tuple[np.ndarray, np.ndarray, int]:
    """A column's non-null values, a mask of where its nulls are, and how many there are.

    The values come from `column_values` -- the one decoding every check in this package reads a
    column through, and the only reason the two pandas majors in CI cannot change a verdict. The
    mask is what turns those values back into cell positions: `column_values` returns
    `objects[~is_null]` in order, so `values[k]` is the cell at `flatnonzero(~is_null)[k]`.
    """
    is_null = np.asarray(column.isna(), dtype=bool)
    values, n_null = column_values(column)
    return values, is_null, n_null


# ----------------------------------------------------------------------- reading the split


#: Distinguishes "this cell carries no group" from a group whose value is `None`.
_MISSING = object()

#: The side made of the cells no declared split claims. Not a split -- what those cells are
#: for is recorded nowhere, which is exactly why a group straddling it cannot read as clean.
UNCLAIMED = "(no split)"


@dataclasses.dataclass(frozen=True, slots=True)
class _Split:
    """One split: its name, the column it was read from, and which cells are in it."""

    name: str
    source: str
    form: str
    factor: str
    members: np.ndarray
    # Cells this column says something about without confidently placing them on a side: a
    # `False` under a lone indicator (it may be the other side), or a placeholder label. Not
    # nulls -- a null states nothing at all, so it is confidently unassigned. Read by `_coverage`.
    doubtful: np.ndarray


@dataclasses.dataclass(frozen=True, slots=True)
class _Reading:
    """What the declared split columns were found to say."""

    declared: tuple[str, ...]
    entries: tuple[dict[str, Any], ...]
    splits: tuple[_Split, ...]
    n_cells: int

    @property
    def broken(self) -> tuple[str, ...]:
        """The declared columns that could not be read as a split at all."""
        return tuple(
            str(entry["column"])
            for entry in self.entries
            if any(problem["severity"] == "fail" for problem in entry["problems"])
        )

    @property
    def usable(self) -> bool:
        """Is every declared column readable, and is there a split to speak of?"""
        return not self.broken and bool(self.splits)

    @property
    def factors(self) -> tuple[tuple[str, tuple[_Split, ...]], ...]:
        """The splits grouped into the factorisations they belong to.

        Every `boolean_columns` entry is one side of a single split, so together they are one
        factorisation. Each `columns` entry is a factorisation of its own: in a nested design a
        cell is in `split=train` *and* in `fold=f1`, which is one side of each and not two sides
        of one. Pooling them would report a cell in two splits and every donor as straddling, on
        a file with nothing wrong with it.
        """
        order: list[str] = []
        grouped: dict[str, list[_Split]] = {}
        for split in self.splits:
            if split.factor not in grouped:
                order.append(split.factor)
                grouped[split.factor] = []
            grouped[split.factor].append(split)
        return tuple((factor, tuple(grouped[factor])) for factor in order)


def _declared_columns(section: Mapping[str, Any], key: str) -> tuple[list[str], dict[str, Any] | None]:
    """The column names a split key declares, or the problem with how it was written."""
    declared = section[key]
    if declared is None:
        return [], None
    if isinstance(declared, str) or not isinstance(declared, Sequence):
        return [], _fail("malformed_key", key=key, value=plain(declared), expected="a list of column names")
    return [str(name) for name in declared], None


def _entry(column: str, form: str) -> dict[str, Any]:
    return {
        "column": column,
        "form": form,
        "present": False,
        "stored_dtype": None,
        "n_null": None,
        "n_levels": None,
        "problems": [],
        "status": str(Status.FAIL),
    }


def _locate(frame: Any, name: str) -> tuple[Any, dict[str, Any] | None]:
    """The one `obs` column of this name, or the problem that there is not exactly one.

    A column name need not be a string, and two columns can share a name -- `frame[name]` would
    then hand back a frame and every judgement below it would raise.
    """
    matches = [stored for stored in frame.columns if str(stored) == name]
    if not matches:
        return None, _fail("absent")
    if len(matches) > 1:
        return None, _fail("duplicated_column", n_occurrences=len(matches))
    return frame[matches[0]], None


def _read_boolean_column(frame: Any, name: str, n_cells: int) -> tuple[dict[str, Any], list[_Split]]:
    """One `boolean_columns` entry: the whole column is one split.

    **This is where convention E is refused.** Every non-null value must have a boolean reading;
    a text one has none, and the column is failed by name before any partition arithmetic runs.
    """
    entry = _entry(name, "boolean_columns")
    column, problem = _locate(frame, name)
    if problem is not None:
        entry["problems"] = [problem]
        return entry, []

    values, is_null, n_null = _decode(column)
    entry.update(present=True, stored_dtype=str(column.dtype), n_null=n_null)
    flags = [_flag(value) for value in values]
    unusable = [value for value, flag in zip(values, flags, strict=True) if flag is None]
    entry["n_levels"] = len({_identity(value) for value in values})

    if not len(values):
        entry["problems"] = [_fail("all_null", n_null=n_null)]
        return entry, []
    if unusable:
        text = [value for value in unusable if is_text_value(value)]
        entry["problems"] = [
            _fail(
                "not_boolean",
                n_offending=len(unusable),
                offending_values=capped(sorted(unusable, key=repr)),
                n_text=len(text),
            )
        ]
        entry["status"] = str(Status.FAIL)
        return entry, []

    members = np.zeros(n_cells, dtype=bool)
    positions = np.flatnonzero(~is_null)
    members[positions[[offset for offset, flag in enumerate(flags) if flag]]] = True
    problems: list[dict[str, Any]] = []
    if n_null:
        # Not a fail: an unknown membership is exactly an unassigned cell, which
        # `require_partition` already judges. Reported so it is never invisible.
        problems.append(_warn("nulls", n_null=n_null))
    entry["problems"] = problems
    entry["status"] = str(Status.WARN if problems else Status.PASS)
    return entry, [
        _Split(
            name=name,
            source=name,
            form="boolean_columns",
            # Every boolean column is one side of the same split, so they share a factorisation.
            factor="boolean_columns",
            members=members,
            # Stated as not-a-member. In doubt only where this is the one declared side, which
            # `_coverage` decides; a null is excluded, having stated nothing.
            doubtful=~is_null & ~members,
        )
    ]


def _read_label_column(
    frame: Any, name: str, n_cells: int, *, qualify: bool
) -> tuple[dict[str, Any], list[_Split]]:
    """One `columns` entry: each distinct label in the column is a split."""
    entry = _entry(name, "columns")
    column, problem = _locate(frame, name)
    if problem is not None:
        entry["problems"] = [problem]
        return entry, []

    values, is_null, n_null = _decode(column)
    entry.update(present=True, stored_dtype=str(column.dtype), n_null=n_null)
    if not len(values):
        entry["problems"] = [_fail("all_null", n_null=n_null)]
        return entry, []

    positions = np.flatnonzero(~is_null)
    members_by_label: dict[str, list[int]] = {}
    identities: dict[str, set[tuple[str, Any]]] = {}
    placeholder_mask = np.zeros(n_cells, dtype=bool)
    placeholders: list[Any] = []
    for offset, value in enumerate(values):
        if is_placeholder_value(value):
            # Text standing in for a missing value names no side. Making it one would publish a
            # split called `''` and -- worse -- a confident `pass` over cells nobody labelled.
            placeholder_mask[int(positions[offset])] = True
            placeholders.append(value)
            continue
        label = str(plain(value))
        members_by_label.setdefault(label, []).append(int(positions[offset]))
        identities.setdefault(label, set()).add(_identity(value))
    entry["n_levels"] = len(members_by_label)
    entry["n_placeholder"] = len(placeholders)

    problems: list[dict[str, Any]] = []
    fused = sorted(label for label, seen in identities.items() if len(seen) > 1)
    if fused:
        # Two spellings of one name would become one split, and two splits read as one hide
        # every overlap between them. Named rather than silently merged.
        problems.append(_fail("ambiguous_labels", n_offending=len(fused), offending_values=capped(fused)))
    not_labels = [value for value in values if not is_label_value(value)]
    if not_labels:
        # A fractional split label is the bug, not the verdict: float equality is itself one of
        # the ways group labels silently split (docs/plan.md).
        problems.append(
            _fail(
                "not_a_label",
                n_offending=len(not_labels),
                offending_values=capped(sorted(not_labels, key=repr)),
            )
        )
    if placeholders:
        # A warn, not a fail, and a warn even under `require_partition`: the column was declared
        # a label column and text is what a label column holds, so only the meaning is unclear.
        # (Convention E is the other case: there text contradicts a boolean declaration.)
        problems.append(
            _warn(
                "placeholder_labels",
                # Distinct values, and separately the cells holding them: three blank cells are
                # one offending value, and `n_offending` must agree with what is listed.
                n_offending=len({plain(value) for value in placeholders}),
                offending_values=capped(sorted({plain(value) for value in placeholders}, key=repr)),
                n_cells=len(placeholders),
            )
        )
    if n_null:
        problems.append(_warn("nulls", n_null=n_null))

    entry["problems"] = problems
    entry["status"] = str(Status.FAIL if fused or not_labels else (Status.WARN if problems else Status.PASS))
    if fused or not_labels:
        return entry, []

    splits = []
    for label in sorted(members_by_label):
        members = np.zeros(n_cells, dtype=bool)
        members[members_by_label[label]] = True
        splits.append(
            _Split(
                name=f"{name}={label}" if qualify else label,
                source=name,
                form="columns",
                # Each label column factorises the cells on its own.
                factor=name,
                members=members,
                doubtful=placeholder_mask,
            )
        )
    return entry, splits


def _read_split(adata: Any, section: Mapping[str, Any]) -> _Reading:
    """Read every declared split column into named cell masks, judging each column as it goes.

    Both spellings are read if both are declared. A `columns:` label is qualified with its
    column name only when more than one label column is in play, so the ordinary one-column
    contract reports `train` rather than `split=train`.
    """
    frame = adata.obs
    n_cells = int(adata.n_obs)
    declared = tuple(key for key in _FORMS if key in section)

    label_columns: list[str] = []
    boolean_columns: list[str] = []
    malformed: list[tuple[str, dict[str, Any]]] = []
    for key in declared:
        names, problem = _declared_columns(section, key)
        if problem is not None:
            malformed.append((key, problem))
        elif key == "columns":
            label_columns = names
        else:
            boolean_columns = names

    entries: list[dict[str, Any]] = []
    splits: list[_Split] = []
    for key, problem in malformed:
        entry = _entry(f"`split.{key}`", key)
        entry["problems"] = [problem]
        entries.append(entry)
    for name in boolean_columns:
        entry, found = _read_boolean_column(frame, name, n_cells)
        entries.append(entry)
        splits.extend(found)
    for name in label_columns:
        entry, found = _read_label_column(frame, name, n_cells, qualify=len(label_columns) > 1)
        entries.append(entry)
        splits.extend(found)

    taken: dict[str, _Split] = {}
    for split in splits:
        if split.name in taken:
            # One name, two splits: merging them would hide every overlap between them.
            entry = next(item for item in entries if item["column"] == split.source)
            entry["problems"] = [*entry["problems"], _fail("duplicate_split_name", split=split.name)]
            entry["status"] = str(Status.FAIL)
        else:
            taken[split.name] = split

    return _Reading(
        declared=declared,
        entries=tuple(entries),
        splits=tuple(sorted(taken.values(), key=lambda split: split.name)),
        n_cells=n_cells,
    )


def _column_problem_text(entry: Mapping[str, Any], problem: Mapping[str, Any], *, available: str) -> str:
    """One column problem as a clause for the human message."""
    issue = problem["issue"]
    if issue == "malformed_key":
        return f"is {problem['value']!r}, but it needs {problem['expected']}"
    if issue == "absent":
        return f"not in obs; obs has {available}"
    if issue == "duplicated_column":
        return f"appears {problem['n_occurrences']} times in obs; a name must be unique"
    if issue == "all_null":
        return f"is entirely null ({problem['n_null']} cell(s)), so it records no split at all"
    if issue == "not_boolean":
        offending = named_values(problem["offending_values"], problem["n_offending"])
        quoted = (
            " -- the values are text, so the column was most likely quoted on its way through a "
            "CSV or written as a string category; `bool('False')` is True, so reading it as a "
            "boolean would count every cell as a member"
            if problem["n_text"]
            else ""
        )
        return (
            f"is declared a boolean split column but {problem['n_offending']} value(s) have no "
            f"boolean reading (stored as {entry['stored_dtype']}): {offending}{quoted}"
        )
    if issue == "ambiguous_labels":
        return (
            f"holds {problem['n_offending']} label(s) that two different value types both spell the "
            f"same way: {named_values(problem['offending_values'], problem['n_offending'])}; "
            "store one type per split column"
        )
    if issue == "not_a_label":
        return (
            f"{problem['n_offending']} value(s) are not usable as a split label "
            f"(a whole number, text or a boolean): "
            f"{named_values(problem['offending_values'], problem['n_offending'])}"
        )
    if issue == "duplicate_split_name":
        return f"names a split {problem['split']!r} that another declared column already names"
    if issue == "placeholder_labels":
        return (
            f"has {problem['n_cells']} cell(s) whose value stands in for a missing label rather "
            f"than naming a split: "
            f"{named_values(problem['offending_values'], problem['n_offending'])} -- either a side "
            "is genuinely named that, or those cells are unassigned and were written as text "
            "instead of a null (what `str()` leaves behind for a null); record unassigned cells "
            "as a null, or name the side, and pin this id to `fail` under `severity:` to have it "
            "stop a run"
        )
    if issue == "nulls":
        return f"{problem['n_null']} null value(s), so those cells have no recorded membership"
    return f"{issue} {problem}"  # pragma: no cover - every issue above has a clause


def _reading_details(reading: _Reading, frame: Any) -> tuple[dict[str, Any], list[str]]:
    """The detail keys and message clauses every one of the three checks shares."""
    actual = [str(name) for name in frame.columns]
    available = named_values(actual, len(actual)) if actual else "no columns at all"
    details: dict[str, Any] = {
        "declared_forms": list(reading.declared),
        "n_cells": reading.n_cells,
        "split_columns": [dict(entry) for entry in reading.entries],
        "n_available_columns": len(actual),
        "available_columns": actual[:MAX_NAMED_COLUMNS],
    }
    clauses = [
        f"`{entry['column']}` {_column_problem_text(entry, problem, available=available)}"
        for entry in reading.entries
        for problem in entry["problems"]
    ]
    return details, clauses


def _coverage(reading: _Reading) -> tuple[np.ndarray, np.ndarray, bool]:
    """Which cells no split claims, which are in two splits of one factorisation, and whether
    the unclaimed cells could be the other side of the split under a name the file never gives.

    Counted per factorisation, so a nested design is judged as the two factorisations it is
    (see `_Reading.factors`) rather than as one flat list of sides.

    The third value is the difference between "this cell is not recorded" and "this cell is
    recorded as not-train". A factorisation of exactly one boolean indicator cannot tell them
    apart: `boolean_columns: ["is_train"]` is the ordinary spelling of a binary split, and its
    `False` cells are its other side -- but `boolean_columns: ["is_train", "is_val", "is_test"]`
    spells the sides out, so a cell in none of them really is unassigned. The reading of the key
    must not change with the number of entries (that is the shape-dependent convention this
    package refuses), so the complement is never made a side; what changes is only how confident
    `split.partition` may be that an unclaimed cell is a fault. True here means every unclaimed
    cell is unclaimed only in single-indicator factorisations and was stated by the indicator
    (a null states nothing, so it stays unassigned on any reading), so no confident `fail` is
    available -- `docs/plan.md`: a check that cannot establish the convention it ran under
    reports `skipped` or `warn`, never `pass` and never `fail`.
    """
    if not reading.factors:
        # No readable split: every cell is unassigned, not every cell assigned. Convention E
        # lands here, and the count a coercing implementation would report ("4 of 4 cells
        # assigned") is the whole finding -- it must never be reported from an unreadable column.
        return np.arange(reading.n_cells), np.array([], dtype=np.int64), False
    unassigned = np.zeros(reading.n_cells, dtype=bool)
    stated = np.zeros(reading.n_cells, dtype=bool)
    multiple = np.zeros(reading.n_cells, dtype=bool)
    for factor, splits in reading.factors:
        counts = np.zeros(reading.n_cells, dtype=np.int64)
        for split in splits:
            counts += split.members.astype(np.int64)
        empty = counts == 0
        unassigned |= empty
        doubt = np.zeros(reading.n_cells, dtype=bool)
        if factor != "boolean_columns" or len(splits) == 1:
            # A lone indicator's `False` cells may be its other side; two or more declared sides
            # spell the sides out, so there a cell in none of them really is unassigned. A label
            # column's placeholders are in doubt however many labels sit beside them.
            for split in splits:
                doubt |= split.doubtful
        stated |= empty & ~doubt
        multiple |= counts > 1
    return np.flatnonzero(unassigned), np.flatnonzero(multiple), not stated.any()


def _cell_labels(adata: Any, positions: np.ndarray) -> list[str]:
    """The first few of these cells, by name, for a message."""
    names = adata.obs_names
    return [str(names[position]) for position in positions[:MAX_NAMED_CELLS]]


# ------------------------------------------------------------------------ split.partition


def check_split_partition(adata: Any, contract: Contract) -> CheckResult:
    """`split.partition` -- the split columns are readable, and they cover the cells.

    Convention E lands here: a declared boolean column holding text fails by name, and the
    coverage arithmetic never runs on it.

    `require_partition` is judged against what the file records, not against what one spelling
    of a split implies: where the only declared side is a single boolean indicator, cells
    outside it may be its other side, so they are a `warn` naming both explicit spellings rather
    than a `fail` (see `_coverage`). Two or more declared sides can establish the convention, so
    there an unclaimed cell keeps the hard `fail`.
    """
    section = contract.section("split")
    if section is None:
        return _skipped(PARTITION, "no `split:` section in the contract", "section_absent")
    if not any(key in section for key in _FORMS):
        return _skipped(
            PARTITION,
            "neither `split.columns` nor `split.boolean_columns` is declared in the contract",
            "key_absent",
        )

    reading = _read_split(adata, section)
    details, clauses = _reading_details(reading, adata.obs)
    require = section.get("require_partition") is True  # the contract already rejects a non-bool
    details["require_partition"] = require

    if not reading.entries:
        return _skipped(
            PARTITION,
            "`split.columns`/`split.boolean_columns` declare no column, so no split was checked",
            "nothing_declared",
        )

    unassigned, multiple, may_be_other_side = _coverage(reading)
    details.update(
        splits=[
            {
                "split": split.name,
                "source": split.source,
                "form": split.form,
                "n_cells": int(split.members.sum()),
            }
            for split in reading.splits
        ],
        n_splits=len(reading.splits),
        n_factors=len(reading.factors),
        n_assigned=int(reading.n_cells - len(unassigned)),
        n_unassigned=len(unassigned),
        n_multiply_assigned=len(multiple),
        unassigned_cells=_cell_labels(adata, unassigned),
        multiply_assigned_cells=_cell_labels(adata, multiple),
    )

    per_split = ", ".join(f"{entry['split']} {entry['n_cells']}" for entry in details["splits"])
    coverage = f"{details['n_assigned']} of {reading.n_cells} cell(s) in {len(reading.splits)} split(s)"
    if per_split:
        coverage = f"{coverage}: {per_split}"

    if reading.broken:
        return CheckResult(
            PARTITION,
            Status.FAIL,
            f"the declared split column(s) cannot be read as a split: {'; '.join(clauses)}",
            details,
        )
    if not reading.splits:
        return CheckResult(
            PARTITION,
            Status.WARN,
            f"the declared split column(s) record no split at all over {reading.n_cells} cell(s)"
            + (f": {'; '.join(clauses)}" if clauses else ""),
            details,
        )

    faults: list[str] = []
    if len(unassigned):
        faults.append(
            f"{len(unassigned)} cell(s) are in no split: "
            f"{named_values(_cell_labels(adata, unassigned), len(unassigned))}"
        )
    if len(multiple):
        faults.append(
            f"{len(multiple)} cell(s) are in more than one split: "
            f"{named_values(_cell_labels(adata, multiple), len(multiple))}"
        )

    unclaimed_only = bool(len(unassigned)) and not len(multiple)
    if require and unclaimed_only and may_be_other_side:
        # Every unclaimed cell is one the file says something unclear about, rather than one it
        # leaves out: the `False` side of a lone indicator, or a placeholder label. Failing would
        # call the ordinary spelling of a binary split a bug; passing would claim a partition
        # that was never recorded. Each reason states itself, and the column clauses come too --
        # they carry the resolution, and a message that drops what it computed is no use.
        lone = [
            splits[0].name
            for factor, splits in reading.factors
            if factor == "boolean_columns" and len(splits) == 1
        ]
        reasons = []
        if lone:
            reasons.append(
                f"the only declared split is the single indicator {named_values(lone, len(lone))}, "
                "so those cells may be its other side and the file does not record which -- to be "
                "judged either way, add the complementary indicator column "
                "(`split.boolean_columns`) or record the split as a label column (`split.columns`)"
            )
        reasons.extend(clauses)
        return CheckResult(
            PARTITION,
            Status.WARN,
            f"`split.require_partition` is true and {faults[0]}, but their membership is not "
            f"confidently recorded, so this is reported rather than failed ({coverage}): "
            f"{'; '.join(reasons)}",
            details,
        )
    if require and faults:
        return CheckResult(
            PARTITION,
            Status.FAIL,
            f"`split.require_partition` is true, but {' and '.join(faults)} ({coverage}); "
            "give every cell exactly one split, or drop `require_partition`",
            details,
        )
    if len(multiple):
        # Not excused by a missing `require_partition`: a held-out pool is a legitimate reason
        # for an unassigned cell, and nothing makes a cell legitimately both train and test.
        return CheckResult(
            PARTITION,
            Status.WARN,
            f"{' and '.join(faults)} ({coverage}); `split.require_partition` is not set, so this is "
            "reported rather than failed, but no cell belongs in two splits",
            details,
        )
    if len(unassigned):
        held_out = (
            f"{coverage}; {len(unassigned)} cell(s) are in no split, which `split.require_partition` "
            "does not forbid (a held-out pool is legitimate)"
        )
        return CheckResult(
            PARTITION,
            Status.WARN if clauses else Status.PASS,
            f"{held_out}; {'; '.join(clauses)}" if clauses else held_out,
            details,
        )
    status = Status.WARN if clauses else Status.PASS
    message = f"every cell is in exactly one split -- {coverage}"
    return CheckResult(PARTITION, status, f"{message}; {'; '.join(clauses)}" if clauses else message, details)


# ----------------------------------------------------------------------- the group columns


def _group_entry(column: str) -> dict[str, Any]:
    return {
        "column": column,
        "present": False,
        "stored_dtype": None,
        "n_null": None,
        "n_groups": None,
        "problems": [],
        "status": str(Status.FAIL),
    }


def _read_group_column(frame: Any, name: str) -> tuple[dict[str, Any], dict[int, Any]]:
    """One `no_overlap_on` column: which group values each split holds, and how many cells each.

    Nulls are reported as missing and never treated as a value (a `NaN` group would otherwise
    form its own group and look like a clean non-overlap).
    """
    entry = _group_entry(name)
    column, problem = _locate(frame, name)
    if problem is not None:
        entry["problems"] = [problem]
        return entry, {}

    values, is_null, n_null = _decode(column)
    entry.update(present=True, stored_dtype=str(column.dtype), n_null=n_null)
    if not len(values):
        entry["problems"] = [_fail("all_null", n_null=n_null)]
        return entry, {}

    positions = np.flatnonzero(~is_null)
    group_of: dict[int, Any] = {
        int(positions[offset]): _group_key(value) for offset, value in enumerate(values)
    }
    entry["n_groups"] = len(set(group_of.values()))

    problems: list[dict[str, Any]] = []
    if n_null:
        # An unknown group cannot be excluded from either side, so a clean verdict below is a
        # statement about the cells that do carry a group (brief G3).
        problems.append(_warn("nulls", n_null=n_null))
    # Judged on the values as stored, not on `_group_key`'s output: the key deliberately flattens
    # some of the very types that make one id spell two ways, so a guard reading the keys would
    # be blind to exactly the cases it exists to report.
    types = sorted({_type_name(value) for value in values})
    if len(types) > 1:
        problems.append(_warn("mixed_types", types=types))
    not_labels = sorted({value for value in group_of.values() if not is_label_value(value)}, key=repr)
    if not_labels:
        problems.append(
            _warn("not_a_label", n_offending=len(not_labels), offending_values=capped(not_labels))
        )
    entry["problems"] = problems
    entry["status"] = str(Status.WARN if problems else Status.PASS)
    return entry, group_of


def _tally(group_of: Mapping[int, Any], members: np.ndarray) -> dict[Any, int]:
    """How many cells of each group are on one side. Cells with no group are not a group."""
    tally: dict[Any, int] = {}
    for position in np.flatnonzero(members):
        group = group_of.get(int(position), _MISSING)
        if group is not _MISSING:
            tally[group] = tally.get(group, 0) + 1
    return tally


def _straddles(
    reading: _Reading, group_of: Mapping[int, Any]
) -> tuple[dict[Any, list[str]], dict[Any, list[str]]]:
    """Which groups sit on more than one side -- within each factorisation, not across them.

    The cells no split of a factorisation claims are a side here too, named `UNCLAIMED`. A donor
    with cells in `is_train` and cells in no split at all has *not* been shown to sit on one
    side, so reporting it as a clean non-overlap would be the confident pass on real leakage
    this package exists to prevent.

    Note what this does *not* assume: `boolean_columns: ["is_train"]` is **not** read as a
    contract where "not train" means test. The `False` cells are never made a side of their own
    -- with `boolean_columns: ["is_train", "is_val", "is_test"]` that reading is incoherent, and
    the key may not mean one thing with one entry and another with two. That is exactly why the
    unclaimed cells are a side here: a straddle across them is real uncertainty, reported as
    such, not a boundary the file drew.

    It is reported apart from a straddle of two declared splits, because what the unclaimed cells
    are for is recorded nowhere: a held-out pool is legitimate, so the caller warns rather than
    failing, while a group on two declared sides always fails.
    """
    hard: dict[Any, list[str]] = {}
    soft: dict[Any, list[str]] = {}
    for _factor, splits in reading.factors:
        claimed = np.zeros(reading.n_cells, dtype=bool)
        for split in splits:
            claimed |= split.members
        sides: list[tuple[str, np.ndarray]] = [(split.name, split.members) for split in splits]
        if not claimed.all():
            sides.append((UNCLAIMED, ~claimed))

        where: dict[Any, list[str]] = {}
        for side, members in sides:
            for group in _tally(group_of, members):
                where.setdefault(group, []).append(side)
        for group, found in where.items():
            if len(found) < 2:
                continue
            declared = [side for side in found if side != UNCLAIMED]
            target = hard if len(declared) > 1 else soft
            target[group] = sorted(set(target.get(group, [])) | set(found))
    # A group on two declared sides is already the worst finding; do not report it twice.
    soft = {group: sides for group, sides in soft.items() if group not in hard}
    return hard, soft


def _group_problem_text(problem: Mapping[str, Any], *, name: str, available: str) -> str:
    issue = problem["issue"]
    if issue == "malformed_key":
        return f"`split.{problem['key']}` is {problem['value']!r}, but it needs {problem['expected']}"
    if issue == "absent":
        return f"`{name}` is not in obs; obs has {available}"
    if issue == "duplicated_column":
        return f"`{name}` appears {problem['n_occurrences']} times in obs; a name must be unique"
    if issue == "all_null":
        return f"`{name}` is entirely null ({problem['n_null']} cell(s)), so no group could be read"
    if issue == "nulls":
        return (
            f"`{name}` has {problem['n_null']} null value(s), whose group is unknown and so cannot "
            "be shown to be on one side only"
        )
    if issue == "mixed_types":
        return (
            f"`{name}` holds values of more than one type ({', '.join(problem['types'])}); two "
            "spellings of one group id would not be matched to each other"
        )
    if issue == "not_a_label":
        return (
            f"`{name}` holds {problem['n_offending']} value(s) that are not discrete labels: "
            f"{named_values(problem['offending_values'], problem['n_offending'])}"
        )
    return f"{issue} {problem}"  # pragma: no cover - every issue above has a clause


def _group_columns(section: Mapping[str, Any]) -> tuple[list[str], dict[str, Any] | None]:
    """The columns `no_overlap_on` names, in the order the contract wrote them."""
    return _declared_columns(section, "no_overlap_on")


def _unusable_warning(
    check_id: str, reading: _Reading, details: dict[str, Any], clauses: list[str]
) -> CheckResult:
    """What a group check reports when the split itself could not be read.

    `warn`, never `fail`: a fail would claim a finding about the groups that was never measured,
    and `split.partition` already carries the verdict about the column. Never `pass`
    (docs/plan.md: a check that cannot establish its convention reports `skipped` or `warn`).
    """
    if reading.broken:
        return CheckResult(
            check_id,
            Status.WARN,
            "not judged: the declared split column(s) cannot be read as a split, so cells cannot be "
            f"assigned to sides -- see `{PARTITION}` ({'; '.join(clauses)})",
            {**details, "reason": "split_unusable"},
        )
    return CheckResult(
        check_id,
        Status.WARN,
        "not judged: "
        + (
            "no split column is declared"
            if not reading.declared
            else "the declared split column(s) record no split"
        )
        + ", so there are no sides to compare",
        {**details, "reason": "split_absent" if not reading.declared else "no_splits"},
    )


# ----------------------------------------------------------------------- split.no_overlap


def check_split_no_overlap(adata: Any, contract: Contract) -> CheckResult:
    """`split.no_overlap` -- no group id appears on two sides of the split.

    The donor-leakage headline. A non-empty intersection is always a `fail`; it never warns.
    """
    section = contract.section("split")
    if section is None:
        return _skipped(NO_OVERLAP, "no `split:` section in the contract", "section_absent")
    if "no_overlap_on" not in section:
        return _skipped(NO_OVERLAP, "`split.no_overlap_on` is not declared in the contract", "key_absent")

    names, malformed = _group_columns(section)
    reading = _read_split(adata, section)
    details, clauses = _reading_details(reading, adata.obs)
    details["no_overlap_on"] = names

    if malformed is not None:
        return CheckResult(
            NO_OVERLAP,
            Status.FAIL,
            _group_problem_text(malformed, name="no_overlap_on", available=""),
            {**details, "group_columns": []},
        )
    if not names:
        return _skipped(
            NO_OVERLAP, "`split.no_overlap_on` names no column, so no group was checked", "nothing_declared"
        )
    if not reading.usable:
        return _unusable_warning(NO_OVERLAP, reading, details, clauses)

    actual = [str(name) for name in adata.obs.columns]
    available = named_values(actual, len(actual)) if actual else "no columns at all"
    group_entries: list[dict[str, Any]] = []
    overlaps: list[dict[str, Any]] = []
    group_clauses: list[str] = []
    leak_clauses: list[str] = []
    partial_clauses: list[str] = []

    unclaimed: list[dict[str, Any]] = []
    comparable = sum(
        1
        for _factor, splits in reading.factors
        if len(splits) > 1 or not np.logical_or.reduce([split.members for split in splits]).all()
    )
    for name in names:
        entry, group_of = _read_group_column(adata.obs, name)
        group_clauses.extend(
            _group_problem_text(problem, name=name, available=available) for problem in entry["problems"]
        )
        entry.update(n_overlapping=0, overlapping_groups=[], overlaps=[])
        entry.update(n_unclaimed_overlapping=0, unclaimed_overlaps=[])
        if group_of:
            hard, soft = _straddles(reading, group_of)
            cells_of: dict[Any, int] = {}
            for group in group_of.values():
                cells_of[group] = cells_of.get(group, 0) + 1

            straddling = sorted(hard, key=repr)
            entry["n_overlapping"] = len(straddling)
            entry["overlapping_groups"] = capped(straddling)
            entry["overlaps"] = [
                {"group": plain(group), "splits": hard[group], "n_cells": cells_of[group]}
                for group in straddling[:MAX_NAMED_VALUES]
            ]
            if straddling:
                entry["status"] = str(Status.FAIL)
                sides = sorted({side for group in straddling for side in hard[group]})
                leak_clauses.append(
                    f"{named_values(straddling[:MAX_NAMED_VALUES], len(straddling))} in `{name}` "
                    f"appear(s) in more than one split ({', '.join(sides)})"
                )

            partly = sorted(soft, key=repr)
            entry["n_unclaimed_overlapping"] = len(partly)
            entry["unclaimed_overlaps"] = [
                {"group": plain(group), "splits": soft[group], "n_cells": cells_of[group]}
                for group in partly[:MAX_NAMED_VALUES]
            ]
            if partly:
                entry["status"] = str(Status.FAIL if straddling else Status.WARN)
                partial_clauses.append(
                    f"{named_values(partly[:MAX_NAMED_VALUES], len(partly))} in `{name}` have cells "
                    "in a split and cells in no split at all, so "
                    f"{'they have' if len(partly) > 1 else 'it has'} not been shown to be on one "
                    "side only"
                )
        group_entries.append(entry)
        overlaps.extend({**item, "column": name} for item in entry["overlaps"])
        unclaimed.extend({**item, "column": name} for item in entry["unclaimed_overlaps"])

    details["group_columns"] = group_entries
    details["n_overlapping_groups"] = sum(int(entry.get("n_overlapping") or 0) for entry in group_entries)
    details["overlaps"] = overlaps
    details["n_unclaimed_overlapping_groups"] = sum(
        int(entry.get("n_unclaimed_overlapping") or 0) for entry in group_entries
    )
    details["unclaimed_overlaps"] = unclaimed
    details["n_factors"] = len(reading.factors)
    details["splits"] = [
        {"split": split.name, "factor": split.factor, "n_cells": int(split.members.sum())}
        for split in reading.splits
    ]

    leaking = [entry for entry in group_entries if entry.get("n_overlapping")]
    partial = [entry for entry in group_entries if entry.get("n_unclaimed_overlapping")]
    unreadable = [entry for entry in group_entries if any(p["severity"] == "fail" for p in entry["problems"])]
    scope = f"{len(names)} group column(s) over {len(reading.splits)} split(s)"
    if leaking:
        columns = ", ".join(f"`{entry['column']}`" for entry in leaking)
        return CheckResult(
            NO_OVERLAP,
            Status.FAIL,
            "group(s) appear on more than one side of the split: "
            f"{'; '.join([*leak_clauses, *partial_clauses, *group_clauses])} -- "
            f"split on {columns} before splitting on cells, so a group's cells land in one split only",
            details,
        )
    if unreadable:
        return CheckResult(
            NO_OVERLAP,
            Status.FAIL,
            f"not every declared group column could be read, so {scope} was not judged: "
            f"{'; '.join(group_clauses)}",
            details,
        )
    if not comparable:
        # One side cannot intersect anything. Convention D reaches here: a Categorical declaring
        # `[train, test]` with no `test` row round-trips, the rows are counted correctly, and
        # "no group is on two sides" would be true of a file that records no split at all.
        return CheckResult(
            NO_OVERLAP,
            Status.WARN,
            f"not judged: the contract declares one side only ({scope}), and one side cannot "
            f"intersect another -- see `{PARTITION}` for what the split column records",
            {**details, "reason": "single_split"},
        )
    if partial:
        columns = ", ".join(f"`{entry['column']}`" for entry in partial)
        return CheckResult(
            NO_OVERLAP,
            Status.WARN,
            "no group appears in two declared splits, but some are only partly assigned: "
            f"{'; '.join([*partial_clauses, *group_clauses])} -- what the unassigned cells are for "
            "is not recorded, so "
            f"put every cell in a split (`split.require_partition`) to have {columns} judged in full",
            details,
        )
    message = f"no group appears in more than one split ({scope})"
    if group_clauses:
        return CheckResult(NO_OVERLAP, Status.WARN, f"{message}, but {'; '.join(group_clauses)}", details)
    return CheckResult(NO_OVERLAP, Status.PASS, message, details)


# ----------------------------------------------------------------- split.stratum_coverage


def check_split_stratum_coverage(adata: Any, contract: Contract) -> CheckResult:
    """`split.stratum_coverage` -- each split rests on enough distinct groups.

    A test split drawn from one donor is not wrong, it is just not measuring what its owner
    thinks, so this warns and names the thin strata. Counted in rows, never in declared levels
    (docs/plan.md, convention D).
    """
    section = contract.section("split")
    if section is None:
        return _skipped(STRATUM_COVERAGE, "no `split:` section in the contract", "section_absent")
    if "min_groups_per_stratum" not in section:
        return _skipped(
            STRATUM_COVERAGE, "`split.min_groups_per_stratum` is not declared in the contract", "key_absent"
        )
    if "no_overlap_on" not in section:
        return _skipped(
            STRATUM_COVERAGE,
            "`split.no_overlap_on` is not declared, so there is no group column to count per split",
            "key_absent",
        )

    bound = section["min_groups_per_stratum"]
    names, malformed = _group_columns(section)
    reading = _read_split(adata, section)
    details, clauses = _reading_details(reading, adata.obs)
    details.update(no_overlap_on=names, min_groups_per_stratum=plain(bound))

    if not is_integral(bound):
        return CheckResult(
            STRATUM_COVERAGE,
            Status.FAIL,
            f"`split.min_groups_per_stratum` is {plain(bound)!r}, but it needs a whole number",
            {**details, "reason": "malformed_key"},
        )
    if malformed is not None:
        return CheckResult(
            STRATUM_COVERAGE,
            Status.FAIL,
            _group_problem_text(malformed, name="no_overlap_on", available=""),
            {**details, "strata": []},
        )
    if not names:
        return _skipped(
            STRATUM_COVERAGE,
            "`split.no_overlap_on` names no column, so no stratum was counted",
            "nothing_declared",
        )
    if not reading.usable:
        return _unusable_warning(STRATUM_COVERAGE, reading, details, clauses)

    minimum = int(as_real(bound) or 0)
    actual = [str(name) for name in adata.obs.columns]
    available = named_values(actual, len(actual)) if actual else "no columns at all"
    strata: list[dict[str, Any]] = []
    thin: list[dict[str, Any]] = []
    group_clauses: list[str] = []
    unreadable: list[str] = []

    for name in names:
        entry, group_of = _read_group_column(adata.obs, name)
        group_clauses.extend(
            _group_problem_text(problem, name=name, available=available) for problem in entry["problems"]
        )
        if any(problem["severity"] == "fail" for problem in entry["problems"]):
            unreadable.append(name)
            continue
        for split in reading.splits:
            groups = sorted(_tally(group_of, split.members), key=repr)
            record = {
                "split": split.name,
                "column": name,
                "n_groups": len(groups),
                "groups": capped(groups),
                "thin": len(groups) < minimum,
            }
            strata.append(record)
            if record["thin"]:
                thin.append(record)

    details.update(strata=strata, n_strata=len(strata), n_thin=len(thin))
    scope = f"{len(strata)} stratum/strata ({len(names)} group column(s) x {len(reading.splits)} split(s))"

    if unreadable:
        return CheckResult(
            STRATUM_COVERAGE,
            Status.FAIL,
            f"not every declared group column could be read, so {scope} was not counted in full: "
            f"{'; '.join(group_clauses)}",
            details,
        )
    if thin:
        listed = "; ".join(
            f"split {record['split']} has {record['n_groups']} distinct `{record['column']}` value(s)"
            f" ({named_values(record['groups'], record['n_groups'])})"
            for record in thin[:MAX_NAMED_VALUES]
        )
        extra = len(thin) - min(len(thin), MAX_NAMED_VALUES)
        tail = f" (+{extra} more)" if extra > 0 else ""
        return CheckResult(
            STRATUM_COVERAGE,
            Status.WARN,
            f"{len(thin)} of {scope} rest(s) on fewer than `min_groups_per_stratum: {minimum}` "
            f"group(s): {listed}{tail}; a split drawn from that few groups measures those groups, "
            "not the population",
            details,
        )
    message = f"every one of {scope} has at least {minimum} distinct group(s)"
    if group_clauses:
        joined = "; ".join(group_clauses)
        return CheckResult(STRATUM_COVERAGE, Status.WARN, f"{message}, but {joined}", details)
    return CheckResult(STRATUM_COVERAGE, Status.PASS, message, details)


__all__ = [
    "NO_OVERLAP",
    "PARTITION",
    "STRATUM_COVERAGE",
    "check_split_no_overlap",
    "check_split_partition",
    "check_split_stratum_coverage",
]
