"""The split-hygiene checks: partition, donor overlap and thin strata.

Three things this suite exists to hold honest, beyond "the check works":

* **Convention E, head on.** `bool("False")` is `True`, so a split column that went through a CSV
  and came back as the strings `"True"`/`"False"` would, under coercion, read as
  every-cell-is-train and return a confident pass on a split that does not exist. Those tests
  come first, they use the values a real round trip produces, and they assert that the message
  says so.
* **Donor leakage always fails.** It never warns, it is caught on any of the declared group
  columns rather than only the first, and a split column that cannot be read never lets the
  leakage question read as answered.
* **A verdict never depends on how a column is stored.** The same values are judged as plain
  objects, as a pandas `Categorical`, and after an `.h5ad` round trip, and all three agree.

Everything here is synthetic (`cell_0`, `gene_0`, `donor_A`) and built in `tmp_path`. The checks
are not registered in `scguard.checks` yet -- the planner does that at merge -- so every test
calls a check function directly with a hand-built `Contract`.
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping
from pathlib import Path
from typing import Any, ClassVar

import anndata
import numpy as np
import pandas as pd
import pytest

from scguard.checks import split
from scguard.contract import parse_contract
from scguard.results import Status

PARTITION = "split.partition"
NO_OVERLAP = "split.no_overlap"
STRATUM = "split.stratum_coverage"

CHECKS = {
    PARTITION: split.check_split_partition,
    NO_OVERLAP: split.check_split_no_overlap,
    STRATUM: split.check_split_stratum_coverage,
}


# --------------------------------------------------------------------------- fixtures, local


def _as_series(values: Any, index: pd.Index) -> pd.Series:
    """Build a column with an explicit `index=`.

    An index-less `pd.Series` dropped into a frame with string row labels aligns against its own
    `RangeIndex` and fills the column with `NaN` (CLAUDE.md, fixture hazard).
    """
    if isinstance(values, pd.Series):
        return values.set_axis(index)
    return pd.Series(values, index=index)


def make(obs: Mapping[str, Any], *, n_vars: int = 3) -> anndata.AnnData:
    """A deterministic in-memory AnnData whose cell count follows the obs columns given."""
    n_obs = len(next(iter(obs.values())))
    rows = pd.Index([f"cell_{i}" for i in range(n_obs)], dtype=str)
    cols = pd.Index([f"gene_{j}" for j in range(n_vars)], dtype=str)
    frame = pd.DataFrame(index=rows)
    for name, column in obs.items():
        frame[name] = _as_series(column, rows)
    values = np.arange(n_obs * n_vars, dtype=np.float32).reshape(n_obs, n_vars) + 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return anndata.AnnData(X=values, obs=frame, var=pd.DataFrame(index=cols))


def round_trip(adata: anndata.AnnData, path: Path) -> anndata.AnnData:
    """Write the file and read it back -- the form a real pipeline hands over."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        adata.write_h5ad(path)
    return anndata.read_h5ad(path)


def contract_of(**split_section: Any) -> Any:
    """A contract carrying just a `split:` section (`split=None` omits it entirely)."""
    body: dict[str, Any] = {"version": 1}
    if split_section:
        body["split"] = dict(split_section)
    return parse_contract(body)


def run(check_id: str, adata: Any, **split_section: Any) -> Any:
    result = CHECKS[check_id](adata, contract_of(**split_section))
    assert result.id == check_id
    return result


def clean_donorwise() -> dict[str, list[Any]]:
    """A split that really does separate donors: donors A/B in train, C in test."""
    return {
        "split": ["train", "train", "train", "train", "test", "test"],
        "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        "batch": ["batch_1", "batch_1", "batch_1", "batch_1", "batch_2", "batch_2"],
    }


def leaking() -> dict[str, list[Any]]:
    """The bug: donor_A's cells on both sides."""
    obs = clean_donorwise()
    obs["donor_id"] = ["donor_A", "donor_A", "donor_B", "donor_B", "donor_A", "donor_C"]
    return obs


# ------------------------------------------------------- convention E: a text boolean is a fail


class TestConventionE:
    """`bool("False")` is `True`. A text split column is a hard fail, never a coercion.

    Written first and asserted against the values a real round trip produces: a text boolean
    column comes back from an `.h5ad` as a `category` of `str` (measured), which is exactly the
    form that would read as every-cell-is-train under coercion.
    """

    def test_the_hazard_itself(self) -> None:
        """Asserted here too, so the reason this whole class exists stays visible in the diff."""
        assert bool("False") is True

    @pytest.mark.parametrize(
        "values",
        [
            ["True", "True", "False", "False"],
            ["true", "true", "false", "false"],
            ["TRUE", "TRUE", "FALSE", "FALSE"],
        ],
        ids=["TitleCase", "lowercase", "UPPERCASE"],
    )
    def test_text_booleans_fail(self, values: list[str]) -> None:
        result = run(PARTITION, make({"is_train": values}), boolean_columns=["is_train"])
        assert result.status is Status.FAIL
        assert "is_train" in result.message
        assert "quoted" in result.message, result.message
        assert "CSV" in result.message

    def test_zero_one_strings_fail(self) -> None:
        """The other shape a CSV round trip produces, and the nastier one: `"0"` is truthy too."""
        result = run(PARTITION, make({"is_train": ["1", "1", "0", "0"]}), boolean_columns=["is_train"])
        assert result.status is Status.FAIL
        assert "quoted" in result.message
        entry = next(item for item in result.details["split_columns"] if item["column"] == "is_train")
        assert [problem["issue"] for problem in entry["problems"]] == ["not_boolean"]
        assert problem_of(entry, "not_boolean")["n_text"] == 4

    def test_the_coercion_is_never_reached(self) -> None:
        """No count is reported from an unusable column: the arithmetic must not run on it.

        If it did, every cell would read as assigned and the partition would look complete --
        the exact confident pass this package exists to prevent.
        """
        result = run(
            PARTITION,
            make({"is_train": ["True", "False", "True", "False"]}),
            boolean_columns=["is_train"],
            require_partition=True,
        )
        assert result.status is Status.FAIL
        assert result.details["n_splits"] == 0
        assert result.details["splits"] == []
        assert result.details["n_assigned"] == 0

    def test_a_text_boolean_survives_the_file_format(self, tmp_path: Path) -> None:
        """Measured (brief G1): the text column comes back a `category` of `str`, which is how
        convention E arrives in a real file at all."""
        adata = round_trip(
            make({"is_train": ["True", "True", "False", "False"]}), tmp_path / "text-flag.h5ad"
        )
        assert str(adata.obs["is_train"].dtype) == "category"
        result = run(PARTITION, adata, boolean_columns=["is_train"], require_partition=True)
        assert result.status is Status.FAIL
        assert "quoted" in result.message

    def test_a_real_boolean_still_passes_after_a_round_trip(self, tmp_path: Path) -> None:
        """The other half of G1: anndata itself does not turn a boolean into text."""
        adata = round_trip(
            make({"is_train": [True, True, False, False], "is_test": [False, False, True, True]}),
            tmp_path / "real-flag.h5ad",
        )
        assert str(adata.obs["is_train"].dtype) == "bool"
        result = run(PARTITION, adata, boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.PASS

    def test_a_text_boolean_does_not_let_leakage_read_as_answered(self) -> None:
        """The headline check must not come back green over a split it could not read."""
        obs = leaking()
        obs["is_train"] = ["True", "True", "True", "True", "False", "False"]
        result = run(NO_OVERLAP, make(obs), boolean_columns=["is_train"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert result.details["reason"] == "split_unusable"
        assert PARTITION in result.message


def problem_of(entry: Mapping[str, Any], issue: str) -> Mapping[str, Any]:
    return next(problem for problem in entry["problems"] if problem["issue"] == issue)


def entry_for(result: Any, column: str, key: str = "split_columns") -> dict[str, Any]:
    return next(item for item in result.details[key] if item["column"] == column)


# ------------------------------------------------------------------------ usable split forms


class TestUsableSplitForms:
    def test_a_real_boolean_split_passes(self) -> None:
        result = run(
            PARTITION,
            make({"is_train": [True, True, False, False], "is_test": [False, False, True, True]}),
            boolean_columns=["is_train", "is_test"],
            require_partition=True,
        )
        assert result.status is Status.PASS
        assert result.details["splits"] == [
            {"split": "is_test", "source": "is_test", "form": "boolean_columns", "n_cells": 2},
            {"split": "is_train", "source": "is_train", "form": "boolean_columns", "n_cells": 2},
        ]

    def test_zero_one_integers_pass(self) -> None:
        """`1`/`0` are usable as booleans -- it is only the *text* forms that are not."""
        result = run(
            PARTITION,
            make({"is_train": [1, 1, 0, 0], "is_test": [0, 0, 1, 1]}),
            boolean_columns=["is_train", "is_test"],
            require_partition=True,
        )
        assert result.status is Status.PASS

    def test_zero_one_floats_pass(self) -> None:
        result = run(
            PARTITION,
            make({"is_train": [1.0, 1.0, 0.0, 0.0], "is_test": [0.0, 0.0, 1.0, 1.0]}),
            boolean_columns=["is_train", "is_test"],
            require_partition=True,
        )
        assert result.status is Status.PASS

    def test_a_number_that_is_not_zero_or_one_fails(self) -> None:
        result = run(PARTITION, make({"is_train": [2, 0, 0, 0]}), boolean_columns=["is_train"])
        assert result.status is Status.FAIL
        assert problem_of(entry_for(result, "is_train"), "not_boolean")["n_text"] == 0

    def test_a_label_column_passes_and_names_its_splits(self) -> None:
        result = run(PARTITION, make(clean_donorwise()), columns=["split"], require_partition=True)
        assert result.status is Status.PASS
        assert [entry["split"] for entry in result.details["splits"]] == ["test", "train"]
        assert [entry["n_cells"] for entry in result.details["splits"]] == [2, 4]

    def test_a_label_column_and_a_boolean_column_together(self) -> None:
        """Both spellings may be declared at once; each contributes its own splits."""
        obs = {"split": ["train", "train", "test", "test"], "is_holdout": [False, False, False, True]}
        result = run(PARTITION, make(obs), columns=["split"], boolean_columns=["is_holdout"])
        assert [entry["split"] for entry in result.details["splits"]] == ["is_holdout", "test", "train"]
        assert sorted(result.details["declared_forms"]) == ["boolean_columns", "columns"]

    def test_two_label_columns_qualify_their_labels(self) -> None:
        """With one label column a split is `train`; with two it has to say which column."""
        obs = {"split": ["train", "test"], "fold": ["fold_1", "fold_2"]}
        result = run(PARTITION, make(obs), columns=["split", "fold"])
        assert [entry["split"] for entry in result.details["splits"]] == [
            "fold=fold_1",
            "fold=fold_2",
            "split=test",
            "split=train",
        ]


# ---------------------------------------------------------------------------- the partition


class TestPartition:
    def test_a_cell_in_no_split_fails_when_required(self) -> None:
        obs = {"is_train": [True, True, False], "is_test": [False, False, False]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["n_unassigned"] == 1
        assert result.details["unassigned_cells"] == ["cell_2"]
        assert "cell_2" in result.message
        assert "require_partition" in result.message

    def test_a_cell_in_two_splits_fails_when_required(self) -> None:
        obs = {"is_train": [True, True, False], "is_test": [False, True, True]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["n_multiply_assigned"] == 1
        assert result.details["multiply_assigned_cells"] == ["cell_1"]
        assert "cell_1" in result.message

    def test_an_unassigned_pool_passes_without_require_partition(self) -> None:
        """A held-out pool is legitimate, so coverage is reported and the check passes."""
        obs = {"is_train": [True, True, False, False], "is_test": [False, False, True, False]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"])
        assert result.status is Status.PASS
        assert result.details["n_unassigned"] == 1
        assert result.details["n_assigned"] == 3
        assert result.details["require_partition"] is False
        assert "held-out pool" in result.message

    def test_a_cell_in_two_splits_still_warns_without_require_partition(self) -> None:
        """Nothing makes a cell legitimately both train and test, so this is never a pass."""
        obs = {"is_train": [True, True], "is_test": [False, True]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"])
        assert result.status is Status.WARN
        assert result.details["n_multiply_assigned"] == 1

    def test_require_partition_false_still_reports_coverage(self) -> None:
        obs = {"is_train": [True, False], "is_test": [False, True]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=False)
        assert result.status is Status.PASS
        assert result.details["n_assigned"] == 2

    def test_require_partition_false_does_not_silence_convention_e(self) -> None:
        """The reason this check never skips on `require_partition`: skipping would switch the
        one unforgivable fail off with a contract key."""
        result = run(
            PARTITION,
            make({"is_train": ["True", "False"]}),
            boolean_columns=["is_train"],
            require_partition=False,
        )
        assert result.status is Status.FAIL

    def test_nulls_in_a_boolean_column_are_reported_and_count_as_unassigned(self) -> None:
        obs = {"is_train": pd.Series([True, None, False], dtype=object), "is_test": [False, False, True]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.FAIL
        assert entry_for(result, "is_train")["n_null"] == 1
        assert result.details["n_unassigned"] == 1

    def test_a_split_name_claimed_twice_fails_rather_than_merging(self) -> None:
        """Two splits read as one would hide every overlap between them."""
        obs = {"split": ["is_train", "is_train"], "is_train": [True, False]}
        result = run(PARTITION, make(obs), columns=["split"], boolean_columns=["is_train"])
        assert result.status is Status.FAIL
        assert "already names" in result.message


# ------------------------------------------------------------- split.no_overlap, the headline


class TestNoOverlap:
    def test_donor_leakage_fails_and_names_the_donor(self) -> None:
        result = run(NO_OVERLAP, make(leaking()), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert "donor_A" in result.message
        assert "train" in result.message and "test" in result.message
        assert result.details["n_overlapping_groups"] == 1
        assert result.details["overlaps"] == [
            {"group": "donor_A", "splits": ["test", "train"], "n_cells": 3, "column": "donor_id"}
        ]

    def test_leakage_never_warns(self) -> None:
        """The check the package was pitched on does not have a yellow setting."""
        for require in (True, False):
            result = run(
                NO_OVERLAP,
                make(leaking()),
                columns=["split"],
                no_overlap_on=["donor_id"],
                require_partition=require,
            )
            assert result.status is Status.FAIL

    def test_the_message_names_the_fix(self) -> None:
        result = run(NO_OVERLAP, make(leaking()), columns=["split"], no_overlap_on=["donor_id"])
        assert "before splitting on cells" in result.message
        assert "`donor_id`" in result.message

    def test_a_clean_donorwise_split_passes(self) -> None:
        result = run(
            NO_OVERLAP, make(clean_donorwise()), columns=["split"], no_overlap_on=["donor_id", "batch"]
        )
        assert result.status is Status.PASS
        assert result.details["n_overlapping_groups"] == 0

    def test_leakage_on_the_second_column_is_caught(self) -> None:
        """Not just the first: a check that stopped at `donor_id` would pass this file."""
        obs = clean_donorwise()
        obs["batch"] = ["batch_1", "batch_1", "batch_1", "batch_1", "batch_1", "batch_2"]
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id", "batch"])
        assert result.status is Status.FAIL
        assert "batch_1" in result.message
        assert [overlap["column"] for overlap in result.details["overlaps"]] == ["batch"]
        assert entry_for(result, "donor_id", "group_columns")["n_overlapping"] == 0
        assert entry_for(result, "batch", "group_columns")["n_overlapping"] == 1

    def test_leakage_on_both_columns_is_reported_for_both(self) -> None:
        obs = leaking()
        obs["batch"] = ["batch_1", "batch_1", "batch_1", "batch_1", "batch_1", "batch_2"]
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id", "batch"])
        assert result.status is Status.FAIL
        assert [overlap["column"] for overlap in result.details["overlaps"]] == ["donor_id", "batch"]

    def test_a_cell_in_two_splits_leaks_its_donor(self) -> None:
        """Double membership is leakage by construction, and must not need `require_partition`."""
        obs = {
            "is_train": [True, True, False],
            "is_test": [False, True, True],
            "donor_id": ["donor_A", "donor_B", "donor_C"],
        }
        result = run(
            NO_OVERLAP, make(obs), boolean_columns=["is_train", "is_test"], no_overlap_on=["donor_id"]
        )
        assert result.status is Status.FAIL
        assert result.details["overlaps"][0]["group"] == "donor_B"

    def test_overlap_reporting_is_capped_and_deterministic(self) -> None:
        """Nine leaking donors, named five at a time, the same five both times."""
        donors = [f"donor_{letter}" for letter in "ABCDEFGHI"]
        obs = {
            "split": ["train"] * 9 + ["test"] * 9,
            "donor_id": donors + donors,
        }
        first = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        second = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert first.status is Status.FAIL
        assert first.details == second.details
        assert first.message == second.message
        assert first.details["n_overlapping_groups"] == 9
        assert len(first.details["overlaps"]) == split.MAX_NAMED_VALUES
        assert [overlap["group"] for overlap in first.details["overlaps"]] == donors[:5]
        assert "+4 more" in first.message

    def test_a_null_group_is_reported_missing_not_treated_as_a_group(self) -> None:
        """Brief G3: a `NaN` donor would otherwise form its own group and look like a clean
        non-overlap, while in truth that cell's side cannot be established at all."""
        obs = clean_donorwise()
        obs["donor_id"] = pd.Series(
            ["donor_A", "donor_A", "donor_B", "donor_B", None, "donor_C"], dtype=object
        )
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert entry_for(result, "donor_id", "group_columns")["n_null"] == 1
        assert entry_for(result, "donor_id", "group_columns")["n_groups"] == 3
        assert "unknown" in result.message

    def test_a_null_group_does_not_soften_a_real_leak(self) -> None:
        obs = leaking()
        obs["donor_id"] = pd.Series(
            ["donor_A", "donor_A", None, "donor_B", "donor_A", "donor_C"], dtype=object
        )
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL


# ------------------------------------------------------------- the cells no split claims


def single_indicator() -> dict[str, list[Any]]:
    """The ordinary binary split: one indicator column, "not train" meaning test.

    `donor_A` (cells 0, 2) and `donor_D` (cells 4, 5) each have a cell inside `is_train` and a
    cell outside it, so each genuinely straddles the boundary the file is recording.
    """
    return {
        "is_train": [True, True, False, False, True, False],
        "donor_id": ["donor_A", "donor_B", "donor_A", "donor_C", "donor_D", "donor_D"],
    }


class TestTheUnclaimedSide:
    """A group may not read as clean because the cells that would convict it are in no split.

    `split.no_overlap` compares the sides the contract declares. When some cells are in none of
    them, the comparison is over a subset, and a donor with cells inside a split and cells
    outside every split has not been shown to be on one side -- so it must not come back green.
    What the unclaimed cells are for is recorded nowhere (a held-out pool is legitimate), so this
    is a `warn` that names the donors, not a `fail`.
    """

    def test_a_donor_straddling_the_unclaimed_cells_is_not_a_pass(self) -> None:
        result = run(
            NO_OVERLAP, make(single_indicator()), boolean_columns=["is_train"], no_overlap_on=["donor_id"]
        )
        assert result.status is Status.WARN
        assert [item["group"] for item in result.details["unclaimed_overlaps"]] == ["donor_A", "donor_D"]
        assert result.details["n_unclaimed_overlapping_groups"] == 2
        assert "donor_A" in result.message and "donor_D" in result.message
        assert "donor_B" not in result.message  # wholly inside the split
        assert "donor_C" not in result.message  # wholly outside it
        assert "`split.require_partition`" in result.message

    def test_it_is_still_not_a_pass_when_require_partition_is_set(self) -> None:
        """Users pin CI filters to ids, so the headline id must not go green because another id
        reported the same uncertainty."""
        section = {"boolean_columns": ["is_train"], "no_overlap_on": ["donor_id"], "require_partition": True}
        adata = make(single_indicator())
        assert run(PARTITION, adata, **section).status is Status.WARN
        assert run(NO_OVERLAP, adata, **section).status is Status.WARN

    def test_the_label_spelling_escalates_to_a_hard_failure(self) -> None:
        """The route out: spell the split as a label column and `require_partition` can judge it,
        so a user who wants CI to stop on a partly assigned split has one."""
        obs = dict(single_indicator())
        obs.pop("is_train")
        obs["split"] = pd.Series(["train", "train", None, None, "train", None], dtype=object)
        section = {"columns": ["split"], "no_overlap_on": ["donor_id"], "require_partition": True}
        assert run(PARTITION, make(obs), **section).status is Status.FAIL
        assert run(NO_OVERLAP, make(obs), **section).status is Status.WARN


class TestRequirePartitionOverOneIndicator:
    """`require_partition` judges what the file records, not what a spelling implies.

    `boolean_columns: ["is_train"]` is the ordinary way a binary split is written. Its `False`
    cells are *recorded as* not-train, which is not the same as *not recorded* -- so calling them
    a partition fault would fail a correct file, the false alarm the brief forbids. The code does
    not fix this by reading the complement as a side (incoherent with three indicators, and the
    key may not mean one thing with one entry and another with two); it fixes the confidence.
    """

    def _clean(self) -> dict[str, list[Any]]:
        return {
            "is_train": [True, True, True, True, False, False],
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }

    def test_a_correct_file_is_not_failed(self) -> None:
        result = run(PARTITION, make(self._clean()), boolean_columns=["is_train"], require_partition=True)
        assert result.status is Status.WARN
        assert "may be its other side" in result.message
        assert "is_train" in result.message
        # Both explicit spellings, so the message says how to be judged either way.
        assert "`split.boolean_columns`" in result.message and "`split.columns`" in result.message

    def test_two_or_more_indicators_keep_the_hard_failure(self) -> None:
        """Three sides spelled out: a cell in none of them really is unassigned."""
        obs = {
            "is_train": [True, True, False, False, False, False],
            "is_val": [False, False, True, False, False, False],
            "is_test": [False, False, False, True, False, False],
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }
        result = run(
            PARTITION,
            make(obs),
            boolean_columns=["is_train", "is_val", "is_test"],
            require_partition=True,
        )
        assert result.status is Status.FAIL
        assert result.details["unassigned_cells"] == ["cell_4", "cell_5"]

    def test_two_indicators_covering_every_cell_still_pass(self) -> None:
        obs = {
            "is_train": [True, True, True, True, False, False],
            "is_test": [False, False, False, False, True, True],
        }
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.PASS

    def test_a_cell_in_two_splits_is_still_failed(self) -> None:
        """The softening is about unclaimed cells only; nothing excuses a cell in two splits."""
        obs = {"is_train": [True, True, False], "is_test": [True, False, False]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["multiply_assigned_cells"] == ["cell_0"]

    def test_convention_e_is_not_softened_by_this_path(self) -> None:
        """The whole point of the stage: a text flag fails before any coverage arithmetic."""
        obs = {"is_train": ["True", "False", "True", "False"]}
        result = run(PARTITION, make(obs), boolean_columns=["is_train"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["n_assigned"] == 0

    def test_a_null_in_the_indicator_is_still_a_hard_failure(self) -> None:
        """The distinction the softening rests on: a `False` cell is *recorded as* not-train, a
        null *records nothing*. Only the first can be the other side, so one null keeps the fail
        while the `False` cells beside it stay excused."""
        obs = {"is_train": pd.Series([True, True, False, None], dtype=object)}
        result = run(PARTITION, make(obs), boolean_columns=["is_train"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["unassigned_cells"] == ["cell_2", "cell_3"]
        assert entry_for(result, "is_train")["n_null"] == 1

    def test_a_label_column_is_never_softened(self) -> None:
        """One label is one side too, but a null cell in a label column is genuinely unrecorded:
        there is no complementary reading to be uncertain about."""
        obs = {"split": pd.Series(["train", "train", None, None], dtype=object)}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.FAIL

    def test_a_label_column_whose_other_side_is_null_reaches_the_same_hole(self) -> None:
        obs = dict(single_indicator())
        obs.pop("is_train")
        obs["split"] = pd.Series(["train", "train", None, None, "train", None], dtype=object)
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert [item["group"] for item in result.details["unclaimed_overlaps"]] == ["donor_A", "donor_D"]

    def test_a_clean_held_out_pool_still_passes(self) -> None:
        """The other half: no donor straddles, so the pool is no reason to withhold a pass."""
        obs = {
            "is_train": [True, True, False, False, False, False],
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }
        result = run(NO_OVERLAP, make(obs), boolean_columns=["is_train"], no_overlap_on=["donor_id"])
        assert result.status is Status.PASS
        assert result.details["n_unclaimed_overlapping_groups"] == 0

    def test_a_group_wholly_outside_every_split_is_not_an_overlap(self) -> None:
        obs = {
            "is_train": [True, True, False, False],
            "is_test": [False, False, True, False],
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_C"],
        }
        result = run(
            NO_OVERLAP, make(obs), boolean_columns=["is_train", "is_test"], no_overlap_on=["donor_id"]
        )
        assert result.status is Status.PASS

    def test_a_real_leak_outranks_a_partial_one_and_is_not_counted_twice(self) -> None:
        obs = {
            "is_train": [True, True, False, True, False],
            "is_test": [False, True, False, False, False],  # cell_1 is in both declared splits
            # donor_A straddles train and test; donor_B has one cell in train and one in neither.
            "donor_id": ["donor_A", "donor_A", "donor_X", "donor_B", "donor_B"],
        }
        result = run(
            NO_OVERLAP, make(obs), boolean_columns=["is_train", "is_test"], no_overlap_on=["donor_id"]
        )
        assert result.status is Status.FAIL
        assert [item["group"] for item in result.details["overlaps"]] == ["donor_A"]
        assert [item["group"] for item in result.details["unclaimed_overlaps"]] == ["donor_B"]
        assert result.message.index("more than one split") < result.message.index("no split at all")


class TestPlaceholderLabels:
    """A label column where some cells hold text standing in for a missing value.

    `is_label_value("")` is true, so these became splits of their own: a split named `''`, and --
    the finding -- a confident `pass` from `require_partition` over cells nobody labelled. The
    strings `nan` and `None` reach it too, which is what `df['split'].astype(str)` leaves behind
    when the column held nulls, so it is not a contrived spelling.

    It is a `warn`, not a `fail`, even under `require_partition`. Unlike convention E, the text
    does not contradict the declaration: a label column is where text belongs, and only its
    meaning is unclear. Doubt about the convention is a warn, never a confident fail.
    """

    SPELLINGS: ClassVar[list[str]] = ["", " ", "\t", "nan", "NaN", "None", "none", "na", "N/A", "null"]

    def _column(self, filler: str) -> dict[str, Any]:
        return {"split": pd.Series(["train", "train", "train", filler, filler, filler], dtype=object)}

    @pytest.mark.parametrize("filler", SPELLINGS)
    def test_it_is_never_a_confident_pass(self, filler: str) -> None:
        result = run(PARTITION, make(self._column(filler)), columns=["split"], require_partition=True)
        assert result.status is Status.WARN

    def test_the_placeholder_is_not_made_a_split(self) -> None:
        result = run(PARTITION, make(self._column("")), columns=["split"], require_partition=True)
        assert [split["split"] for split in result.details["splits"]] == ["train"]
        assert result.details["n_splits"] == 1

    def test_it_names_the_values_and_both_readings(self) -> None:
        result = run(PARTITION, make(self._column("nan")), columns=["split"], require_partition=True)
        problem = problem_of(entry_for(result, "split"), "placeholder_labels")
        assert problem["severity"] == "warn"
        assert problem["offending_values"] == ["nan"]
        assert problem["n_cells"] == 3
        assert "genuinely named that" in result.message  # a side really called "nan"
        assert "written as text instead of a null" in result.message  # or unassigned
        assert "`severity:`" in result.message  # and how to make it stop a run

    def test_the_count_is_of_cells_not_of_distinct_values(self) -> None:
        """Three blank cells are one offending value; `n_offending` must agree with what is
        listed, or the message reads `'' (+2 more)` and invents two values nobody wrote."""
        result = run(PARTITION, make(self._column("")), columns=["split"], require_partition=True)
        problem = problem_of(entry_for(result, "split"), "placeholder_labels")
        assert problem["n_offending"] == 1
        assert problem["n_cells"] == 3
        assert "+2 more" not in result.message

    def test_a_real_null_is_still_a_hard_failure(self) -> None:
        """The control, and the distinction the whole fix rests on: a null states nothing, so
        `require_partition` can judge it. Only text written in a null's place is in doubt."""
        obs = {"split": pd.Series(["train", "train", "train", None, None, None], dtype=object)}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.FAIL
        assert result.details["unassigned_cells"] == ["cell_3", "cell_4", "cell_5"]

    def test_a_two_way_split_is_untouched(self) -> None:
        """The other control: nothing about this path touches a column that does partition."""
        obs = {"split": ["train", "train", "train", "test", "test", "test"]}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.PASS

    def test_a_split_genuinely_named_na_is_still_reported_not_lost(self) -> None:
        """The reading this check cannot rule out. The cells are not silently dropped from the
        record: the values are named, so a user whose side really is called `na` can see why."""
        obs = {"split": ["na", "na", "train", "train"]}
        result = run(PARTITION, make(obs), columns=["split"])
        assert result.status is Status.WARN
        assert problem_of(entry_for(result, "split"), "placeholder_labels")["n_cells"] == 2

    def test_every_value_a_placeholder_records_no_split_at_all(self) -> None:
        obs = {"split": ["", "", "nan", "nan"]}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.WARN
        assert result.details["n_splits"] == 0
        assert "no split at all" in result.message

    def test_a_donor_straddling_the_placeholders_is_named_not_a_side(self) -> None:
        """`split.no_overlap` took the same bad reading: `donor_A` in `train` and in `''` read as
        two declared splits, so the message printed an empty side name into a `fail`. The donors
        are still named -- the finding is real under either reading -- but as partly assigned."""
        obs = {
            "split": pd.Series(["train", "", "train", "test", "test", ""], dtype=object),
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL  # donor_B really is in train and test
        assert [item["group"] for item in result.details["overlaps"]] == ["donor_B"]
        assert [item["group"] for item in result.details["unclaimed_overlaps"]] == ["donor_A", "donor_C"]
        assert "''" not in str(result.details["splits"])  # no side was ever named that

    def test_placeholders_alone_do_not_make_a_leak(self) -> None:
        obs = {
            "split": pd.Series(["train", "train", "test", "test", "", ""], dtype=object),
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.PASS


class TestOneSideOnly:
    """One side cannot intersect another, so a clean non-overlap over it says nothing."""

    def test_a_split_column_recording_one_label_is_not_judged(self) -> None:
        obs = {
            "split": ["train"] * 6,
            "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"],
        }
        result = run(
            NO_OVERLAP, make(obs), columns=["split"], require_partition=True, no_overlap_on=["donor_id"]
        )
        assert result.status is Status.WARN
        assert result.details["reason"] == "single_split"
        assert PARTITION in result.message

    def test_a_categorical_whose_second_level_has_no_rows_reaches_it(self) -> None:
        """Convention D: the level survives the round trip, the side does not."""
        column = pd.Series(pd.Categorical(["train"] * 4, categories=["train", "test"]))
        obs = {"split": column, "donor_id": ["donor_A", "donor_A", "donor_B", "donor_B"]}
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert result.details["reason"] == "single_split"

    def test_one_split_plus_unclaimed_cells_is_judged(self) -> None:
        """Not the same case: the cells outside the split are a side to compare against."""
        result = run(
            NO_OVERLAP, make(single_indicator()), boolean_columns=["is_train"], no_overlap_on=["donor_id"]
        )
        assert result.details.get("reason") != "single_split"


class TestNestedFactorisations:
    """Two `columns:` entries factorise the cells twice over; they are not four sides of one split.

    A cell is in `split=train` *and* in `fold=f1`. Comparing across the two would report every
    cell as being in two splits and every donor as straddling, on a file with nothing wrong.
    """

    def _nested(self) -> dict[str, list[Any]]:
        return {
            "split": ["train", "train", "test", "test"],
            "fold": ["f1", "f2", "f1", "f2"],
            "donor_id": ["donor_A", "donor_B", "donor_C", "donor_D"],
        }

    def test_a_clean_nested_design_passes_both_checks(self) -> None:
        obs = self._nested()
        assert run(PARTITION, make(obs), columns=["split", "fold"]).status is Status.PASS
        result = run(NO_OVERLAP, make(obs), columns=["split", "fold"], no_overlap_on=["donor_id"])
        assert result.status is Status.PASS
        assert result.details["n_factors"] == 2

    def test_a_leak_inside_one_factorisation_is_still_caught(self) -> None:
        obs = self._nested()
        obs["donor_id"] = ["donor_A", "donor_B", "donor_A", "donor_D"]
        result = run(NO_OVERLAP, make(obs), columns=["split", "fold"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert result.details["overlaps"][0]["group"] == "donor_A"
        assert result.details["overlaps"][0]["splits"] == ["split=test", "split=train"]
        assert "fold=" not in result.message  # the folds are not the sides it crossed

    def test_a_leak_across_folds_only_is_caught_too(self) -> None:
        obs = self._nested()
        obs["donor_id"] = ["donor_A", "donor_A", "donor_C", "donor_D"]
        result = run(NO_OVERLAP, make(obs), columns=["split", "fold"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert result.details["overlaps"][0]["splits"] == ["fold=f1", "fold=f2"]

    def test_boolean_columns_are_one_factorisation_not_several(self) -> None:
        """The opposite reading: `is_train` and `is_test` are two sides of the same split, so a
        cell in both is in two splits and a donor in both is leaking."""
        obs = {
            "is_train": [True, True],
            "is_test": [False, True],
            "donor_id": ["donor_A", "donor_B"],
        }
        partition = run(PARTITION, make(obs), boolean_columns=["is_train", "is_test"])
        assert partition.status is Status.WARN
        assert partition.details["n_factors"] == 1
        overlap = run(
            NO_OVERLAP, make(obs), boolean_columns=["is_train", "is_test"], no_overlap_on=["donor_id"]
        )
        assert overlap.status is Status.FAIL
        assert overlap.details["overlaps"][0]["group"] == "donor_B"


class TestGroupIdentity:
    """One donor must not split into two group ids, and a value and its numpy twin are one value."""

    def test_bytes_and_text_are_one_group(self) -> None:
        """`plain(b"donor_A")` is `"b'donor_A'"`, a key distinct from `"donor_A"` -- which would
        split one donor in two and report a real straddle as clean. In-memory only: anndata
        refuses to write a bytes obs column (measured)."""
        obs = {
            "split": ["train", "train", "test", "test"],
            "donor_id": pd.Series(["donor_A", "donor_B", b"donor_A", "donor_C"], dtype=object),
        }
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert [item["group"] for item in result.details["overlaps"]] == ["donor_A"]

    def test_a_numpy_string_is_the_same_group_as_its_builtin_twin(self) -> None:
        obs = {
            "split": pd.Series([np.str_("train"), "train", "test", "test"], dtype=object),
            "donor_id": pd.Series([np.str_("donor_A"), "donor_B", "donor_A", "donor_C"], dtype=object),
        }
        assert run(PARTITION, make(obs), columns=["split"], require_partition=True).status is Status.PASS
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert [item["group"] for item in result.details["overlaps"]] == ["donor_A"]
        assert not any(
            problem["issue"] == "mixed_types"
            for problem in entry_for(result, "donor_id", "group_columns")["problems"]
        )

    def test_a_number_written_two_ways_stays_one_group(self) -> None:
        """`3` and `3.0` are one donor written twice. Fusing them is the safe direction for a
        group id -- splitting one donor in two is what hides a leak."""
        obs = {
            "split": ["train", "train", "test", "test"],
            "donor_id": pd.Series([3, 4, 3.0, 5], dtype=object),
        }
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert len(result.details["overlaps"]) == 1


# ------------------------------------------------------------------ split.stratum_coverage


class TestStratumCoverage:
    def test_a_single_donor_test_split_warns_and_names_the_stratum(self) -> None:
        obs = clean_donorwise()
        obs["donor_id"] = ["donor_A", "donor_A", "donor_B", "donor_B", "donor_C", "donor_C"]
        result = run(
            STRATUM, make(obs), columns=["split"], no_overlap_on=["donor_id"], min_groups_per_stratum=2
        )
        assert result.status is Status.WARN
        assert result.details["n_thin"] == 1
        thin = (
            result.details["strata"][0]
            if result.details["strata"][0]["thin"]
            else result.details["strata"][1]
        )
        assert thin == {
            "split": "test",
            "column": "donor_id",
            "n_groups": 1,
            "groups": ["donor_C"],
            "thin": True,
        }
        assert "donor_C" in result.message
        assert "test" in result.message

    def test_a_thin_stratum_is_never_a_fail(self) -> None:
        """A split drawn from one donor is not wrong, only narrower than its owner thinks."""
        obs = {"split": ["train", "train", "test"], "donor_id": ["donor_A", "donor_B", "donor_C"]}
        result = run(
            STRATUM, make(obs), columns=["split"], no_overlap_on=["donor_id"], min_groups_per_stratum=5
        )
        assert result.status is Status.WARN
        assert result.details["n_thin"] == 2

    @pytest.mark.parametrize(("minimum", "expected"), [(1, Status.PASS), (2, Status.PASS), (3, Status.WARN)])
    def test_the_boundary_is_inclusive(self, minimum: int, expected: Status) -> None:
        """Exactly `min_groups_per_stratum` groups is enough; one fewer is not."""
        obs = {
            "split": ["train", "train", "test", "test"],
            "donor_id": ["donor_A", "donor_B", "donor_C", "donor_D"],
        }
        result = run(
            STRATUM, make(obs), columns=["split"], no_overlap_on=["donor_id"], min_groups_per_stratum=minimum
        )
        assert result.status is expected

    def test_every_split_times_every_column_is_counted(self) -> None:
        result = run(
            STRATUM,
            make(clean_donorwise()),
            columns=["split"],
            no_overlap_on=["donor_id", "batch"],
            min_groups_per_stratum=1,
        )
        assert result.status is Status.PASS
        assert result.details["n_strata"] == 4
        assert [(entry["split"], entry["column"]) for entry in result.details["strata"]] == [
            ("test", "donor_id"),
            ("train", "donor_id"),
            ("test", "batch"),
            ("train", "batch"),
        ]

    def test_an_all_false_boolean_split_is_a_stratum_with_no_groups(self) -> None:
        """Convention D, counted in rows: a split that exists only in the contract has zero
        groups, not "no opinion"."""
        obs = {
            "is_train": [True, True],
            "is_test": [False, False],
            "donor_id": ["donor_A", "donor_B"],
        }
        result = run(
            STRATUM,
            make(obs),
            boolean_columns=["is_train", "is_test"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=1,
        )
        assert result.status is Status.WARN
        assert next(item for item in result.details["strata"] if item["split"] == "is_test")["n_groups"] == 0

    def test_a_non_integer_threshold_is_a_fail(self) -> None:
        result = run(
            STRATUM,
            make(clean_donorwise()),
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum="2",
        )
        assert result.status is Status.FAIL
        assert result.details["reason"] == "malformed_key"

    def test_thin_strata_are_capped_deterministically(self) -> None:
        obs = {
            "split": [f"fold_{i}" for i in range(9)],
            "donor_id": [f"donor_{letter}" for letter in "ABCDEFGHI"],
        }
        first = run(
            STRATUM, make(obs), columns=["split"], no_overlap_on=["donor_id"], min_groups_per_stratum=2
        )
        second = run(
            STRATUM, make(obs), columns=["split"], no_overlap_on=["donor_id"], min_groups_per_stratum=2
        )
        assert first.status is Status.WARN
        assert first.message == second.message
        assert first.details == second.details
        assert "+4 more" in first.message


# ------------------------------------------------------------------- absent and unusable keys


class TestSkipsAndAbsentColumns:
    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_no_split_section_is_skipped(self, check_id: str) -> None:
        result = CHECKS[check_id](make(clean_donorwise()), parse_contract({"version": 1}))
        assert result.status is Status.SKIPPED
        assert result.details == {"reason": "section_absent"}

    @pytest.mark.parametrize(
        ("check_id", "section"),
        [
            (PARTITION, {"no_overlap_on": ["donor_id"]}),
            (NO_OVERLAP, {"columns": ["split"]}),
            (STRATUM, {"columns": ["split"], "no_overlap_on": ["donor_id"]}),
            (STRATUM, {"columns": ["split"], "min_groups_per_stratum": 2}),
        ],
    )
    def test_a_missing_key_is_skipped_never_passed(self, check_id: str, section: dict[str, Any]) -> None:
        result = run(check_id, make(clean_donorwise()), **section)
        assert result.status is Status.SKIPPED
        assert result.details["reason"] == "key_absent"

    @pytest.mark.parametrize(
        ("check_id", "section"),
        [
            (PARTITION, {"columns": []}),
            (NO_OVERLAP, {"columns": ["split"], "no_overlap_on": []}),
            (STRATUM, {"columns": ["split"], "no_overlap_on": [], "min_groups_per_stratum": 2}),
        ],
    )
    def test_an_empty_declaration_is_skipped(self, check_id: str, section: dict[str, Any]) -> None:
        result = run(check_id, make(clean_donorwise()), **section)
        assert result.status is Status.SKIPPED
        assert result.details["reason"] == "nothing_declared"

    def test_a_declared_split_column_absent_from_obs_fails(self) -> None:
        result = run(PARTITION, make(clean_donorwise()), columns=["fold"])
        assert result.status is Status.FAIL
        assert "not in obs" in result.message
        assert "'split'" in result.message  # obs's real columns are named
        assert problem_of(entry_for(result, "fold"), "absent")

    def test_an_absent_split_column_leaves_leakage_unjudged(self) -> None:
        result = run(NO_OVERLAP, make(leaking()), columns=["fold"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert result.details["reason"] == "split_unusable"

    def test_an_all_null_split_column_is_not_a_pass(self) -> None:
        obs = {"split": pd.Series([None, None, None], dtype=object), "donor_id": ["a", "b", "c"]}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.FAIL
        assert problem_of(entry_for(result, "split"), "all_null")["n_null"] == 3

    def test_a_group_column_absent_from_obs_fails(self) -> None:
        result = run(NO_OVERLAP, make(clean_donorwise()), columns=["split"], no_overlap_on=["subject"])
        assert result.status is Status.FAIL
        assert "`subject` is not in obs" in result.message
        assert entry_for(result, "subject", "group_columns")["present"] is False

    def test_an_all_null_group_column_fails(self) -> None:
        obs = clean_donorwise()
        obs["donor_id"] = pd.Series([None] * 6, dtype=object)
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.FAIL
        assert "entirely null" in result.message

    def test_a_group_column_that_is_not_a_split_column_is_only_described(self) -> None:
        """Brief G4: nothing in `obs` marks a column as a split column, so naming `n_genes` in
        `no_overlap_on` is a contract mistake this check can describe but not detect. It
        reports what it measured -- here, that every value straddles the split."""
        obs = clean_donorwise()
        obs["n_genes"] = [10, 10, 11, 11, 10, 11]
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["n_genes"])
        assert result.status is Status.FAIL
        assert result.details["n_overlapping_groups"] == 2
        assert [overlap["group"] for overlap in result.details["overlaps"]] == [10, 11]

    def test_a_malformed_key_is_named_rather_than_coerced(self) -> None:
        """`columns: split` instead of `columns: [split]` would otherwise iterate the letters."""
        result = run(PARTITION, make(clean_donorwise()), columns="split")
        assert result.status is Status.FAIL
        assert "needs a list of column names" in result.message

    def test_a_malformed_no_overlap_on_is_named(self) -> None:
        result = run(NO_OVERLAP, make(clean_donorwise()), columns=["split"], no_overlap_on="donor_id")
        assert result.status is Status.FAIL
        assert "needs a list of column names" in result.message


# ----------------------------------------------------------------- storage must not matter


class TestStorageDoesNotChangeTheVerdict:
    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_a_categorical_split_column_behaves_like_plain_objects(self, check_id: str) -> None:
        section = {"columns": ["split"], "no_overlap_on": ["donor_id"], "min_groups_per_stratum": 2}
        obs = clean_donorwise()
        plainly = run(check_id, make(obs), **section)
        categorical = dict(obs)
        categorical["split"] = pd.Series(pd.Categorical(obs["split"]))
        categorical["donor_id"] = pd.Series(pd.Categorical(obs["donor_id"]))
        decoded = run(check_id, make(categorical), **section)
        assert decoded.status is plainly.status
        assert decoded.message == plainly.message

    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_an_h5ad_round_trip_does_not_change_the_verdict(self, check_id: str, tmp_path: Path) -> None:
        """An `obs` string column comes back a `category`; the verdict must not notice."""
        section = {"columns": ["split"], "no_overlap_on": ["donor_id"], "min_groups_per_stratum": 2}
        obs = leaking()
        before = run(check_id, make(obs), **section)
        after = run(check_id, round_trip(make(obs), tmp_path / f"{check_id}.h5ad"), **section)
        assert after.status is before.status
        assert after.message == before.message

    def test_a_categorical_level_with_no_rows_is_not_a_split(self) -> None:
        """Convention D: a declared level survives a round trip with zero rows, so splits are
        read from the rows and never from the dtype's category list."""
        column = pd.Series(pd.Categorical(["train", "train", "test"], categories=["train", "test", "val"]))
        obs = {"split": column, "donor_id": ["donor_A", "donor_B", "donor_C"]}
        result = run(PARTITION, make(obs), columns=["split"], require_partition=True)
        assert result.status is Status.PASS
        assert [entry["split"] for entry in result.details["splits"]] == ["test", "train"]


# ------------------------------------------------------------------------------ mixed types


class TestMixedTypes:
    """Group values of more than one type must not crash the set logic, and the report stays
    sorted the same way twice.

    In-memory only: h5py refuses to write a mixed-type `obs` column at all (measured -- it
    raises `TypeError: Can't implicitly convert non-string objects to strings`), so this shape
    reaches a check from a hand-built AnnData rather than from a file.
    """

    def _mixed(self) -> dict[str, Any]:
        return {
            "split": ["train", "train", "test", "test"],
            "donor_id": pd.Series(["donor_A", 3, "donor_A", 3], dtype=object),
        }

    def test_mixed_group_values_do_not_crash_and_are_reported_sorted(self) -> None:
        first = run(NO_OVERLAP, make(self._mixed()), columns=["split"], no_overlap_on=["donor_id"])
        second = run(NO_OVERLAP, make(self._mixed()), columns=["split"], no_overlap_on=["donor_id"])
        assert first.status is Status.FAIL
        assert first.details == second.details
        assert [overlap["group"] for overlap in first.details["overlaps"]] == ["donor_A", 3]

    def test_mixed_group_types_are_named_as_a_risk(self) -> None:
        obs = {
            "split": ["train", "train", "test", "test"],
            "donor_id": pd.Series(["donor_A", "donor_A", 3, 3], dtype=object),
        }
        result = run(NO_OVERLAP, make(obs), columns=["split"], no_overlap_on=["donor_id"])
        assert result.status is Status.WARN
        assert problem_of(entry_for(result, "donor_id", "group_columns"), "mixed_types")["types"] == [
            "int",
            "str",
        ]
        assert "more than one type" in result.message

    def test_mixed_strata_sort_the_same_way_twice(self) -> None:
        first = run(
            STRATUM,
            make(self._mixed()),
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=3,
        )
        second = run(
            STRATUM,
            make(self._mixed()),
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=3,
        )
        assert first.details["strata"] == second.details["strata"]
        assert first.details["strata"][0]["groups"] == ["donor_A", 3]

    def test_a_split_label_two_types_spell_the_same_way_fails(self) -> None:
        """`3` and `"3"` both display as `3`. Fusing them would make two splits read as one and
        hide every overlap between them."""
        obs = {"split": pd.Series([3, "3", 3, "3"], dtype=object)}
        result = run(PARTITION, make(obs), columns=["split"])
        assert result.status is Status.FAIL
        assert "spell the same way" in result.message

    def test_a_fractional_split_label_fails(self) -> None:
        """Float equality is itself one of the ways group labels silently split."""
        result = run(PARTITION, make({"split": [1.5, 1.5, 2.5]}), columns=["split"])
        assert result.status is Status.FAIL
        assert "not usable as a split label" in result.message


# -------------------------------------------------------------------------------- the rules


class TestTheRules:
    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_no_check_mutates_the_input(self, check_id: str) -> None:
        obs = leaking()
        adata = make(obs)
        before = adata.obs.copy(deep=True)
        run(
            check_id,
            adata,
            columns=["split"],
            boolean_columns=[],
            no_overlap_on=["donor_id", "batch"],
            min_groups_per_stratum=2,
            require_partition=True,
        )
        pd.testing.assert_frame_equal(adata.obs, before)
        assert adata.X is not None

    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_no_matrix_is_read(self, check_id: str, monkeypatch: pytest.MonkeyPatch) -> None:
        """Rule 1: these checks judge `obs` and nothing else. The one check here that touches
        `X` is no check at all, so `scguard.matrix` must never be called."""
        from scguard import matrix

        def explode(*args: Any, **kwargs: Any) -> Any:  # pragma: no cover - must never run
            raise AssertionError("a split check read a matrix")

        for name in [attr for attr in dir(matrix) if not attr.startswith("_")]:
            if callable(getattr(matrix, name)):
                monkeypatch.setattr(matrix, name, explode, raising=False)
        result = run(
            check_id,
            make(leaking()),
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=2,
            require_partition=True,
        )
        assert result.status in (Status.PASS, Status.WARN, Status.FAIL)

    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_one_record_per_id_and_details_are_json_shaped(self, check_id: str) -> None:
        import json

        result = run(
            check_id,
            make(leaking()),
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=2,
            require_partition=True,
        )
        assert json.loads(json.dumps(result.as_dict()))["id"] == check_id

    def test_the_three_ids_are_what_the_module_exports(self) -> None:
        """The planner registers these at merge; this pins the spelling it will register."""
        assert (split.PARTITION, split.NO_OVERLAP, split.STRATUM_COVERAGE) == (
            "split.partition",
            "split.no_overlap",
            "split.stratum_coverage",
        )

    @pytest.mark.parametrize("check_id", list(CHECKS))
    def test_an_empty_file_does_not_crash(self, check_id: str) -> None:
        """Zero cells is `integrity.shape_nonempty`'s finding, not a traceback from here."""
        rows = pd.Index([], dtype=str)
        frame = pd.DataFrame({"split": pd.Series([], dtype=object)}, index=rows)
        frame["donor_id"] = pd.Series([], dtype=object)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            adata = anndata.AnnData(
                X=np.zeros((0, 2), dtype=np.float32),
                obs=frame,
                var=pd.DataFrame(index=pd.Index(["gene_0", "gene_1"], dtype=str)),
            )
        result = run(
            check_id,
            adata,
            columns=["split"],
            no_overlap_on=["donor_id"],
            min_groups_per_stratum=2,
            require_partition=True,
        )
        assert result.status in (Status.PASS, Status.WARN, Status.FAIL)
