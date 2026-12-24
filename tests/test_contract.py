"""The contract loader. Strict: an unknown key is an error that names the key and its path."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from scguard.contract import SUPPORTED_VERSION, Contract, ContractError, load_contract, parse_contract

#: The full v1 contract from docs/plan.md. A contract is written once and must keep loading as
#: later stages land, so the loader knows all of v1, not only the checks that exist today.
PLAN_CONTRACT = """
version: 1

integrity:
  require_unique_obs_index: true
  require_unique_var_index: true
  allow_nan: false
  allow_inf: false
  obs_columns:
    donor_id:   { kind: categorical, min_levels: 2 }
    batch:      { kind: categorical }
    split:      { kind: categorical, values: [train, val, test] }
    n_genes:    { kind: integer, min: 0 }
  var_columns:
    gene_symbol: { kind: text }

representation:
  X: raw_counts
  layers:
    logcounts: log_normalized
  raw_counts:
    max_fractional_entries: 0.0
  log_normalized:
    base: auto
    target: auto
    row_sum_cv_max: 0.01
    value_max: 50
  scaled:
    mean_tolerance_sigmas: 3
    std_tolerance: 0.2
    max_zero_fraction: 0.01

split:
  columns: [split]
  boolean_columns: [is_train, is_test]
  require_partition: true
  no_overlap_on: [donor_id, batch]
  min_groups_per_stratum: 2

diff:
  obs_aggregated_by: null
  min_cell_retention: 0.5
  min_gene_retention: 0.1
  protected_layers: [counts]
  max_density_drop: 0.2

severity: {}
"""


def test_the_plan_contract_loads(write_contract):
    contract = load_contract(write_contract(PLAN_CONTRACT))
    assert contract.version == SUPPORTED_VERSION
    assert contract.section("integrity")["allow_nan"] is False
    assert contract.severity == {}


def test_minimal_contract_loads():
    contract = parse_contract({"version": 1})
    assert isinstance(contract, Contract)
    assert contract.section("integrity") is None


# --- what makes a check skipped ------------------------------------------------------------


def test_absent_section_is_none_not_empty():
    assert parse_contract({"version": 1}).section("integrity") is None


def test_present_but_empty_section_is_an_empty_mapping():
    """`integrity:` with nothing under it parses as null; the section is still present."""
    assert parse_contract({"version": 1, "integrity": None}).section("integrity") == {}


def test_severity_defaults_to_empty():
    assert parse_contract({"version": 1}).severity == {}


def test_severity_is_read_back():
    contract = parse_contract({"version": 1, "severity": {"integrity.obs_index_unique": "warn"}})
    assert contract.severity == {"integrity.obs_index_unique": "warn"}


# --- errors ----------------------------------------------------------------------------------


def test_unknown_top_level_key_names_it():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "integrety": {}})
    assert "integrety" in str(excinfo.value)
    assert excinfo.value.path == "integrety"


def test_unknown_nested_key_names_its_full_path_and_suggests_the_real_one():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "integrity": {"allow_nam": False}})
    message = str(excinfo.value)
    assert "integrity.allow_nam" in message
    assert "allow_nan" in message
    assert excinfo.value.path == "integrity.allow_nam"


def test_unknown_deeply_nested_key_names_its_full_path():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "representation": {"log_normalized": {"bases": "e"}}})
    assert "representation.log_normalized.bases" in str(excinfo.value)


def test_unknown_key_inside_a_user_named_column_names_its_path():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "integrity": {"obs_columns": {"donor_id": {"kinds": "categorical"}}}})
    assert "integrity.obs_columns.donor_id.kinds" in str(excinfo.value)


def test_a_user_named_column_is_not_itself_an_unknown_key():
    contract = parse_contract(
        {"version": 1, "integrity": {"obs_columns": {"whatever_i_called_it": {"kind": "text"}}}}
    )
    assert "whatever_i_called_it" in contract.section("integrity")["obs_columns"]


def test_unknown_severity_id_is_an_error_naming_it():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "severity": {"integrity.obs_index_uniqu": "fail"}})
    message = str(excinfo.value)
    assert "severity.integrity.obs_index_uniqu" in message
    assert "integrity.obs_index_unique" in message  # the suggestion / the known-id list


def test_unknown_severity_value_is_an_error_naming_the_id():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "severity": {"integrity.obs_index_unique": "error"}})
    message = str(excinfo.value)
    assert "severity.integrity.obs_index_unique" in message
    assert "fail, warn, skip" in message


@pytest.mark.parametrize("level", ["fail", "warn", "skip"])
def test_every_documented_severity_is_accepted(level: str):
    assert parse_contract({"version": 1, "severity": {"integrity.obs_index_unique": level}}).severity


def test_missing_version_is_an_error():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"integrity": {}})
    assert "version" in str(excinfo.value)
    assert excinfo.value.path == "version"


@pytest.mark.parametrize("version", [0, 2, "1", 1.5, True, None])
def test_wrong_version_is_an_error(version: object):
    with pytest.raises(ContractError, match="version"):
        parse_contract({"version": version})


@pytest.mark.parametrize("document", ["- a\n- b\n", "just a string\n", "42\n"])
def test_yaml_that_is_not_a_mapping_is_an_error(write_contract, document: str):
    with pytest.raises(ContractError, match="must be a YAML mapping"):
        load_contract(write_contract(document))


def test_empty_yaml_is_a_missing_version(write_contract):
    with pytest.raises(ContractError, match="version"):
        load_contract(write_contract(""))


def test_a_section_that_is_not_a_mapping_is_an_error():
    with pytest.raises(ContractError) as excinfo:
        parse_contract({"version": 1, "integrity": ["require_unique_obs_index"]})
    assert "expected a mapping at integrity" in str(excinfo.value)


def test_unreadable_path_is_an_error_naming_the_file(tmp_path: Path):
    missing = tmp_path / "nope.yaml"
    with pytest.raises(ContractError) as excinfo:
        load_contract(missing)
    assert "nope.yaml" in str(excinfo.value)


def test_invalid_yaml_is_an_error(write_contract):
    with pytest.raises(ContractError, match="not valid YAML"):
        load_contract(write_contract("version: 1\n  bad indent: [\n"))


def test_the_loaded_path_is_remembered(write_contract):
    path = write_contract({"version": 1})
    assert load_contract(path).path == path


# --- the reviewer's loader cases -------------------------------------------------------------


def test_a_repeated_key_is_an_error_not_a_silent_last_one_wins(write_contract):
    """Both keys are known, so key-name strictness alone would never see this."""
    body = "version: 1\nintegrity:\n  require_unique_obs_index: true\n  require_unique_obs_index: false\n"
    with pytest.raises(ContractError) as excinfo:
        load_contract(write_contract(body))
    assert "duplicate key 'require_unique_obs_index'" in str(excinfo.value)


def test_a_repeated_top_level_section_is_an_error(write_contract):
    with pytest.raises(ContractError, match="duplicate key 'integrity'"):
        load_contract(write_contract("version: 1\nintegrity: {}\nintegrity:\n  allow_nan: true\n"))


@pytest.mark.parametrize("value", ['"false"', '"true"', '"no"', "0", "1", "[]", "{}", "null", ""])
def test_a_boolean_key_must_be_a_real_boolean(write_contract, value: str):
    """A quoted `"false"` is truthy and `[]` is falsy; neither may decide whether a check runs.

    Bare `false`/`no`/`off` are real YAML booleans and stay legal -- see the test below.
    """
    pattern = re.escape("expected true or false at integrity.require_unique_obs_index")
    with pytest.raises(ContractError, match=pattern):
        load_contract(write_contract(f"version: 1\nintegrity:\n  require_unique_obs_index: {value}\n"))


@pytest.mark.parametrize(
    ("value", "expected"), [("true", True), ("false", False), ("yes", True), ("off", False)]
)
def test_a_real_yaml_boolean_is_accepted(write_contract, value: str, expected: bool):
    contract = load_contract(write_contract(f"version: 1\nintegrity:\n  require_unique_obs_index: {value}\n"))
    assert contract.section("integrity")["require_unique_obs_index"] is expected


def test_every_boolean_key_in_the_schema_is_typed():
    """A new boolean key added without `_BOOL` would silently accept `"false"`."""
    from scguard.contract import _BOOL, _SCHEMA

    integrity = _SCHEMA.keys["integrity"].keys
    assert all(integrity[key] is _BOOL for key in ("require_unique_obs_index", "allow_nan", "allow_inf"))


# ------------------------------------------------------- integrity.check_orientation (2a)


@pytest.mark.parametrize("value", ['"yes"', '"true"', '"false"', "1", "[]"])
def test_check_orientation_must_be_a_real_boolean(write_contract, value: str):
    """`check_orientation: "yes"` is a *string*, and a string must not switch a check on."""
    pattern = re.escape("expected true or false at integrity.check_orientation")
    with pytest.raises(ContractError, match=pattern):
        load_contract(write_contract(f"version: 1\nintegrity:\n  check_orientation: {value}\n"))


@pytest.mark.parametrize(("value", "expected"), [("true", True), ("false", False)])
def test_check_orientation_accepts_a_real_boolean(write_contract, value: str, expected: bool):
    contract = load_contract(write_contract(f"version: 1\nintegrity:\n  check_orientation: {value}\n"))
    assert contract.section("integrity")["check_orientation"] is expected


def test_check_orientation_is_typed_in_the_schema():
    from scguard.contract import _BOOL, _SCHEMA

    assert _SCHEMA.keys["integrity"].keys["check_orientation"] is _BOOL
