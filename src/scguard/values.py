"""How scguard judges one annotation value, and how it reports one.

These predicates were promoted out of `checks/integrity.py` the moment a second check module
needed them, so that two modules cannot drift into judging the same value differently. That is
not tidiness: the split checks and the column checks both have to decide whether a cell holds a
boolean, and if they disagreed, a file could fail one and pass the other while nothing about the
file had changed.

**Two rules hold everything here together.**

*A verdict is about a value, never about a dtype.* Writing an `.h5ad` and reading it back coerces
string-ish columns to `category`, and the two pandas majors in CI spell a pre-write dtype
differently (`str` on 3.1.2, `object` on 2.3.3). `column_values` decodes a column to plain objects
once, and everything downstream asks what those objects *are*.

*A text form of a value is not that value.* `bool("False")` is `True`, because a non-empty string
is truthy (docs/plan.md, convention E). A split column that round-tripped through a CSV therefore
reads as every-cell-is-train, and a partition check that coerced it would return a confident pass
on a split that does not exist. Nothing here accepts text where a boolean or a number is asked
for.
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Sequence
from typing import Any

import numpy as np

#: How many values a message or a `details` list names before it says "+N more". A shared
#: reporting convention: two checks that capped differently would make the same finding look like
#: two findings.
MAX_NAMED_VALUES = 5


def is_boolean_value(value: Any) -> bool:
    """Is this value a boolean? Asked of the value, never of a dtype.

    `np.bool_` is not a `bool` subclass, so both are named. A `"True"` *string* is deliberately
    not a boolean: coercing one returns True for `"False"` as well, which is how a broken split
    passes a partition check (docs/plan.md, convention E).
    """
    return isinstance(value, bool | np.bool_)


def as_real(value: Any) -> float | None:
    """The value as a float, or `None` when it is not a real number.

    Booleans are not numbers here. They convert to 0 and 1 without complaint, and letting them
    through would make `kind: integer` silently true of every flag column.
    """
    if is_boolean_value(value) or isinstance(value, str):
        return None
    if isinstance(value, numbers.Real):
        return float(value)
    return None


def is_integral(value: Any) -> bool:
    """Does this value hold a whole number? `3`, `3.0` and `np.int64(3)` do; `1.5` does not."""
    if is_boolean_value(value) or isinstance(value, str):
        return False
    if isinstance(value, numbers.Integral):
        # Exact for an int of any size, which a float round trip would not be.
        return True
    real = as_real(value)
    return real is not None and math.isfinite(real) and real == math.floor(real)


def is_label_value(value: Any) -> bool:
    """Can this value serve as a discrete label -- a string, a boolean or a whole number?"""
    return isinstance(value, str) or is_boolean_value(value) or is_integral(value)


# Text that stands in for "no value": what `str()` leaves behind when a column held nulls, and
# what a hand-edited or spreadsheet-exported column holds where a cell was left blank. Compared
# after stripping and lowercasing, so `" NaN "` and `"N/A"` are both in.
PLACEHOLDER_TEXT = frozenset({"", "nan", "none", "na", "n/a", "null"})


def is_placeholder_value(value: Any) -> bool:
    """Is this value text that stands in for a missing value rather than naming anything?

    True for a string that is empty, whitespace-only, or one of `PLACEHOLDER_TEXT`, case and
    surrounding space ignored. A real null is not this: it is already absent, and a caller that
    treats the two the same loses the distinction between a value that was never written and one
    that was written as text. Non-strings are never placeholders -- `float("nan")` is a number
    whose nullness pandas already reports.
    """
    return isinstance(value, str) and value.strip().lower() in PLACEHOLDER_TEXT


def is_text_value(value: Any) -> bool:
    """Is the value itself a string?"""
    return isinstance(value, str)


def is_number_value(value: Any) -> bool:
    """Is the value a real number (a boolean is not)?"""
    return as_real(value) is not None


def usable_as_boolean(value: Any) -> bool:
    """True/False, or a number that is exactly 0 or 1.

    Measured (docs/plan.md, convention E): `1.0`/`0.0` coerce to a boolean correctly, while
    `"False"` coerces to True because a non-empty string is truthy. So the text form is not
    usable as a boolean and is not accepted here.
    """
    return is_boolean_value(value) or as_real(value) in (0.0, 1.0)


def plain(value: Any) -> Any:
    """A detail-safe copy of a value: JSON types survive, anything else becomes its text.

    Determinism, not decoration: `repr(np.int64(3))` has changed between numpy majors, so a
    message built from raw values would differ between CI legs for no reason.
    """
    if value is None or isinstance(value, str | float):
        return value
    if is_boolean_value(value):
        return bool(value)
    if isinstance(value, numbers.Integral):
        return int(value)
    if isinstance(value, numbers.Real):
        return float(value)
    return str(value)


def capped(values: Sequence[Any]) -> list[Any]:
    """The first few values, made detail-safe. Order is the caller's; it is never sorted here."""
    return [plain(value) for value in values[:MAX_NAMED_VALUES]]


def named_values(values: Sequence[Any], total: int | None = None) -> str:
    """`'a', 'b' (+3 more)` -- what a message says about a capped list."""
    total = len(values) if total is None else total
    text = ", ".join(repr(plain(value)) for value in values[:MAX_NAMED_VALUES])
    extra = total - min(len(values), MAX_NAMED_VALUES)
    return f"{text} (+{extra} more)" if extra > 0 else text


def column_values(column: Any) -> tuple[np.ndarray, int]:
    """A column's non-null values as plain objects, plus how many nulls it has.

    Everything downstream judges *these*, never the column's dtype. `to_numpy(dtype=object)`
    decodes a pandas Categorical to the labels it stands for, so an object-of-strings column
    and the Categorical the same column becomes after an `.h5ad` round trip arrive here
    identical -- which is what makes the two CI pandas majors unable to change a verdict.
    """
    is_null = np.asarray(column.isna(), dtype=bool)
    objects = np.asarray(column.to_numpy(dtype=object), dtype=object)
    return objects[~is_null], int(is_null.sum())
