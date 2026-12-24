"""Tests for `scguard.values`, the predicates every check module judges a value with.

These were promoted out of the integrity checks so that two modules cannot drift into judging the
same value differently. Pinning them here means a change to one of them shows up as a failure
about *the predicate*, rather than as a puzzling verdict change in whichever check happened to
notice first.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from scguard.values import (
    MAX_NAMED_VALUES,
    as_real,
    capped,
    column_values,
    is_boolean_value,
    is_integral,
    is_label_value,
    is_number_value,
    is_text_value,
    named_values,
    plain,
    usable_as_boolean,
)


class TestConventionE:
    """The one that matters: a text form of a boolean is not a boolean.

    `bool("False")` is `True`, because a non-empty string is truthy. A split column that went
    through a CSV and came back as the strings `"True"`/`"False"` would, under coercion, read as
    every-cell-is-train -- a confident pass on a split that does not exist. Every predicate that
    could be asked about such a column is pinned here.
    """

    @pytest.mark.parametrize("text", ["True", "False", "true", "false", "TRUE", "0", "1", ""])
    def test_text_is_never_a_boolean(self, text: str) -> None:
        assert is_boolean_value(text) is False
        assert usable_as_boolean(text) is False

    @pytest.mark.parametrize("text", ["0", "1", "1.0", "3"])
    def test_numeric_text_is_not_a_number(self, text: str) -> None:
        """A string that looks like a number is still a string: `kind: integer` must not pass it."""
        assert as_real(text) is None
        assert is_integral(text) is False
        assert is_number_value(text) is False

    def test_the_hazard_itself(self) -> None:
        """The coercion these predicates exist to refuse, asserted so the reason stays visible."""
        assert bool("False") is True
        assert usable_as_boolean("False") is False


class TestBooleans:
    @pytest.mark.parametrize("value", [True, False, np.bool_(True), np.bool_(False)])
    def test_real_booleans(self, value: object) -> None:
        """`np.bool_` is not a `bool` subclass, so it has to be named separately."""
        assert is_boolean_value(value) is True
        assert usable_as_boolean(value) is True

    @pytest.mark.parametrize("value", [0, 1, 0.0, 1.0, np.int64(1), np.float32(0.0)])
    def test_exactly_zero_or_one_is_usable(self, value: object) -> None:
        assert usable_as_boolean(value) is True
        assert is_boolean_value(value) is False

    @pytest.mark.parametrize("value", [2, -1, 0.5, 1.0000001])
    def test_other_numbers_are_not(self, value: object) -> None:
        assert usable_as_boolean(value) is False

    def test_a_boolean_is_not_a_number(self) -> None:
        """Otherwise `kind: integer` would be silently true of every flag column."""
        assert as_real(True) is None
        assert is_integral(True) is False
        assert is_number_value(False) is False


class TestIntegrality:
    @pytest.mark.parametrize("value", [3, 3.0, np.int64(3), np.float32(3.0), 0, -7])
    def test_whole_numbers(self, value: object) -> None:
        assert is_integral(value) is True

    @pytest.mark.parametrize("value", [1.5, np.float32(0.25), float("nan"), float("inf")])
    def test_not_whole_numbers(self, value: object) -> None:
        assert is_integral(value) is False

    def test_exact_above_two_to_the_24(self) -> None:
        """float32 counts stay exactly integral above 2^24 (CLAUDE.md): not a precision hazard."""
        big = np.float32(2**25)
        assert is_integral(big) is True
        assert is_integral(np.float32(2**25) + np.float32(0.5)) is True  # unrepresentable, so whole

    def test_a_large_int_is_not_round_tripped_through_float(self) -> None:
        """`10**20 + 1` survives as integral because an Integral is accepted without conversion."""
        assert is_integral(10**20 + 1) is True


class TestLabels:
    @pytest.mark.parametrize("value", ["donor_A", True, 3, np.int64(3), np.bool_(False)])
    def test_usable_as_a_label(self, value: object) -> None:
        assert is_label_value(value) is True

    @pytest.mark.parametrize("value", [1.5, None, float("nan")])
    def test_not_usable_as_a_label(self, value: object) -> None:
        assert is_label_value(value) is False

    def test_text_predicate_asks_only_about_text(self) -> None:
        assert is_text_value("donor_A") is True
        assert is_text_value(3) is False


class TestColumnValues:
    def test_a_categorical_decodes_to_its_labels(self) -> None:
        """Not to its integer codes. An `.h5ad` round trip turns string columns into Categoricals,
        so a check reading codes would judge a different column after a write and a read."""
        column = pd.Series(pd.Categorical(["donor_A", "donor_B", "donor_A"]))
        values, n_null = column_values(column)
        assert sorted(set(values)) == ["donor_A", "donor_B"]
        assert n_null == 0

    def test_nulls_are_removed_and_counted(self) -> None:
        values, n_null = column_values(pd.Series(["a", None, "b", np.nan]))
        assert sorted(values) == ["a", "b"]
        assert n_null == 2

    def test_an_all_null_column_yields_nothing(self) -> None:
        """A check must be able to tell "no usable values" from "values that passed"."""
        values, n_null = column_values(pd.Series([None, None], dtype=object))
        assert len(values) == 0
        assert n_null == 2

    def test_an_object_column_and_its_categorical_twin_agree(self) -> None:
        """The property that makes the two CI pandas majors unable to change a verdict."""
        labels = ["donor_A", "donor_B", "donor_A"]
        plainly, _ = column_values(pd.Series(labels, dtype=object))
        categorically, _ = column_values(pd.Series(pd.Categorical(labels)))
        assert list(plainly) == list(categorically)


class TestReporting:
    @pytest.mark.parametrize(
        ("value", "expected"),
        [(np.int64(3), 3), (np.float32(0.5), 0.5), (np.bool_(True), True), ("a", "a"), (None, None)],
    )
    def test_plain_gives_json_types(self, value: object, expected: object) -> None:
        """`repr(np.int64(3))` has changed between numpy majors; a message built from raw values
        would differ between CI legs for no reason at all."""
        got = plain(value)
        assert got == expected
        assert type(got) is type(expected)

    def test_plain_falls_back_to_text(self) -> None:
        assert plain(object()).startswith("<object object")

    def test_capped_takes_the_first_few_and_does_not_sort(self) -> None:
        values = ["e", "d", "c", "b", "a", "z"]
        assert capped(values) == values[:MAX_NAMED_VALUES]

    def test_named_values_counts_the_remainder(self) -> None:
        assert named_values(["a", "b"]) == "'a', 'b'"
        assert named_values(list("abcdefg")).endswith("(+2 more)")

    def test_named_values_trusts_a_given_total(self) -> None:
        """The caller has usually already capped the list, so the true total is passed in."""
        assert named_values(["a", "b"], 50).endswith("(+48 more)")
