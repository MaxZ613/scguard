"""The result model: statuses, severity resolution, exit codes, the JSON envelope."""

from __future__ import annotations

import json

import pytest

from scguard import __version__
from scguard.checks import CHECK_COMMAND_IDS, CHECK_IDS, DEFAULT_CHECKS
from scguard.results import (
    EXIT_FAIL,
    EXIT_OK,
    SCHEMA_VERSION,
    SEVERITIES,
    STATUS_ORDER,
    CheckResult,
    Status,
    apply_policy,
    build_envelope,
    by_id,
    count_statuses,
    exit_code_for,
    resolve_status,
)

OBS = "integrity.obs_index_unique"
VAR = "integrity.var_index_unique"


def result(check_id: str, status: Status, message: str = "msg", **details: object) -> CheckResult:
    return CheckResult(check_id, status, message, dict(details))


def test_exactly_four_statuses():
    assert [str(status) for status in STATUS_ORDER] == ["pass", "warn", "fail", "skipped"]
    assert {str(status) for status in Status} == {"pass", "warn", "fail", "skipped"}


def test_status_renders_as_its_value():
    assert str(Status.SKIPPED) == "skipped"
    assert json.loads(json.dumps({"s": Status.FAIL}))["s"] == "fail"


def test_check_result_as_dict_copies_details():
    details = {"n_obs": 4}
    record = CheckResult(OBS, Status.PASS, "fine", details)
    payload = record.as_dict()
    assert payload == {"id": OBS, "status": "pass", "message": "fine", "details": {"n_obs": 4}}
    payload["details"]["n_obs"] = 99
    assert details == {"n_obs": 4}


def test_check_result_defaults_to_empty_details():
    assert CheckResult(OBS, Status.WARN, "m").details == {}


# --- severity resolution -------------------------------------------------------------------


@pytest.mark.parametrize("status", list(Status))
def test_no_override_changes_nothing(status: Status):
    assert resolve_status(status, None) is status


def test_override_demotes_a_failure_to_a_warning():
    assert resolve_status(Status.FAIL, "warn") is Status.WARN


def test_override_promotes_a_warning_to_a_failure():
    assert resolve_status(Status.WARN, "fail") is Status.FAIL


@pytest.mark.parametrize("level", SEVERITIES)
def test_a_passing_check_is_never_promoted(level: str):
    expected = Status.SKIPPED if level == "skip" else Status.PASS
    assert resolve_status(Status.PASS, level) is expected


@pytest.mark.parametrize("status", list(Status))
def test_skip_silences_any_outcome(status: Status):
    assert resolve_status(status, "skip") is Status.SKIPPED


@pytest.mark.parametrize("level", ["fail", "warn"])
def test_a_skipped_check_is_never_revived_by_an_override(level: str):
    """An override says how to report what a check found, not that it must run."""
    assert resolve_status(Status.SKIPPED, level) is Status.SKIPPED


def test_unknown_severity_value_is_a_programming_error():
    with pytest.raises(ValueError, match="unknown severity"):
        resolve_status(Status.FAIL, "error")


# --- apply_policy --------------------------------------------------------------------------


def test_apply_policy_sorts_by_id_whatever_the_input_order():
    results = [result(VAR, Status.PASS), result(OBS, Status.FAIL), result("a.b", Status.WARN)]
    assert [item.id for item in apply_policy(results)] == ["a.b", OBS, VAR]


def test_apply_policy_leaves_untouched_results_identical():
    original = result(OBS, Status.PASS)
    (resolved,) = apply_policy([original])
    assert resolved is original


def test_apply_policy_applies_the_override_for_that_id_only():
    results = [result(OBS, Status.FAIL), result(VAR, Status.FAIL)]
    resolved = {item.id: item.status for item in apply_policy(results, {OBS: "warn"})}
    assert resolved == {OBS: Status.WARN, VAR: Status.FAIL}


def test_strict_promotes_a_warning():
    (resolved,) = apply_policy([result(OBS, Status.WARN)], strict=True)
    assert resolved.status is Status.FAIL


def test_strict_promotes_a_warning_a_user_pinned():
    """Documented: --strict is applied after overrides, so a pinned warn is promoted too."""
    (resolved,) = apply_policy([result(OBS, Status.FAIL)], {OBS: "warn"}, strict=True)
    assert resolved.status is Status.FAIL


def test_strict_does_not_resurrect_a_skipped_check():
    (resolved,) = apply_policy([result(OBS, Status.FAIL)], {OBS: "skip"}, strict=True)
    assert resolved.status is Status.SKIPPED


def test_apply_policy_keeps_message_and_details():
    (resolved,) = apply_policy([result(OBS, Status.FAIL, "duplicated", n_obs=4)], {OBS: "warn"})
    assert (resolved.message, resolved.details) == ("duplicated", {"n_obs": 4})


# --- counts and exit codes -----------------------------------------------------------------


def test_counts_always_carry_all_four_statuses():
    assert count_statuses([]) == {"pass": 0, "warn": 0, "fail": 0, "skipped": 0}


def test_counts_add_up():
    results = [
        result(OBS, Status.PASS),
        result(VAR, Status.WARN),
        result("c", Status.SKIPPED),
        result("d", Status.SKIPPED),
    ]
    counts = count_statuses(results)
    assert counts == {"pass": 1, "warn": 1, "fail": 0, "skipped": 2}
    assert sum(counts.values()) == len(results)


@pytest.mark.parametrize(
    ("statuses", "expected"),
    [
        ([], EXIT_OK),
        ([Status.PASS, Status.WARN, Status.SKIPPED], EXIT_OK),
        ([Status.PASS, Status.FAIL], EXIT_FAIL),
        ([Status.FAIL], EXIT_FAIL),
    ],
)
def test_exit_code(statuses: list[Status], expected: int):
    assert exit_code_for([result(f"c{i}", s) for i, s in enumerate(statuses)]) == expected


# --- the JSON envelope ---------------------------------------------------------------------


def test_envelope_has_every_field_and_sorted_checks():
    results = [result(VAR, Status.SKIPPED), result(OBS, Status.FAIL)]
    envelope = build_envelope("some/file.h5ad", results, command="check")
    assert list(envelope) == [
        "schema_version",
        "tool_version",
        "command",
        "target",
        "counts",
        "exit_code",
        "checks",
    ]
    assert envelope["schema_version"] == SCHEMA_VERSION
    assert envelope["tool_version"] == __version__
    assert envelope["target"] == "some/file.h5ad"
    assert envelope["counts"] == {"pass": 0, "warn": 0, "fail": 1, "skipped": 1}
    assert envelope["exit_code"] == EXIT_FAIL
    assert [check["id"] for check in envelope["checks"]] == [OBS, VAR]


def test_envelope_counts_sum_to_the_number_of_checks():
    envelope = build_envelope("f", [result(OBS, Status.PASS), result(VAR, Status.WARN)], command="check")
    assert sum(envelope["counts"].values()) == len(envelope["checks"]) == 2


def test_envelope_accepts_an_explicit_exit_code():
    envelope = build_envelope("f", [result(OBS, Status.PASS)], command="check", exit_code=2)
    assert envelope["exit_code"] == 2


def test_by_id_is_a_stable_sort_on_the_id():
    assert [r.id for r in by_id([result("b", Status.PASS), result("a", Status.PASS)])] == ["a", "b"]
    tied = [result("a", Status.PASS, "second"), result("a", Status.PASS, "first")]
    assert [r.message for r in by_id(tied)] == ["second", "first"]


# --- the registry --------------------------------------------------------------------------


def test_registry_ids_match_the_checks_that_exist():
    # Append-only: the two ids stage 1 shipped keep their place at the front for good, because
    # users pin `severity:` entries and CI filters to them.
    assert CHECK_IDS[:2] == (OBS, VAR)
    assert len(DEFAULT_CHECKS) == len(CHECK_COMMAND_IDS)


def test_registry_ids_are_unique():
    assert len(set(CHECK_IDS)) == len(CHECK_IDS)


def test_the_severity_surface_covers_both_commands_and_the_two_sets_stay_apart():
    """`CHECK_IDS` is every id; `CHECK_COMMAND_IDS` is only what `scguard check` produces.

    Keeping them one tuple is what made the `diff` ids unregisterable: `run_checks` demands that
    every id in the tuple it guards against has actually run, so adding a `diff.*` id to the
    severity surface made every `scguard check` raise `CheckRegistryError`. A user pinning
    `severity: {diff.density: warn}` is naming a real check, so the surface has to hold it while
    the completeness guard must not.
    """
    from scguard.checks.diff import DIFF_CHECK_IDS

    assert CHECK_IDS == CHECK_COMMAND_IDS + DIFF_CHECK_IDS
    assert not set(CHECK_COMMAND_IDS) & set(DIFF_CHECK_IDS)
    # The halves are each other's complement: nothing belongs to neither.
    assert set(CHECK_IDS) == set(CHECK_COMMAND_IDS) | set(DIFF_CHECK_IDS)


def test_every_diff_id_is_pinnable_in_a_contract():
    """The whole point of the split: a `diff.*` severity override parses instead of erroring."""
    from scguard.checks.diff import DIFF_CHECK_IDS
    from scguard.contract import parse_contract

    contract = parse_contract({"version": 1, "severity": {check_id: "warn" for check_id in DIFF_CHECK_IDS}})
    assert {check_id: contract.severity[check_id] for check_id in DIFF_CHECK_IDS} == dict.fromkeys(
        DIFF_CHECK_IDS, "warn"
    )


def test_every_registered_check_reports_its_registered_id(build_adata):
    """The registry and the checks cannot drift apart: ids are a compatibility surface."""
    from scguard.checks import run_checks
    from scguard.contract import parse_contract

    contract = parse_contract({"version": 1, "integrity": {"require_unique_obs_index": True}})
    produced = [item.id for item in run_checks(build_adata(), contract)]
    assert sorted(produced) == sorted(CHECK_COMMAND_IDS)


def test_all_four_statuses_are_reachable_from_real_checks(build_adata):
    from scguard.checks import run_checks
    from scguard.contract import parse_contract

    duplicated = build_adata(obs_names=["cell_0", "cell_0"])
    contract = parse_contract(
        {
            "version": 1,
            "integrity": {"require_unique_obs_index": True, "require_unique_var_index": True},
            "severity": {"integrity.var_index_unique": "skip"},
        }
    )
    measured = run_checks(duplicated, contract)
    # The contract declares the two index keys only, so the four checks that read the matrix and
    # the declared columns skip -- except `shape_nonempty`, which has no key of its own.
    assert {str(item.status) for item in measured} == {"fail", "pass", "skipped"}

    resolved = apply_policy(measured, contract.severity)
    assert {str(item.status) for item in resolved} == {"fail", "pass", "skipped"}
    assert str(next(item.status for item in resolved if item.id == VAR)) == "skipped"

    demoted = apply_policy(measured, {"integrity.obs_index_unique": "warn"})
    assert any(item.status is Status.WARN for item in demoted)


def test_checks_registered_out_of_order_still_render_in_id_order(build_adata):
    from scguard.checks import integrity, run_checks
    from scguard.contract import parse_contract
    from scguard.report import render_human

    contract = parse_contract(
        {"version": 1, "integrity": {"require_unique_obs_index": True, "require_unique_var_index": True}}
    )
    backwards = [integrity.check_var_index_unique, integrity.check_obs_index_unique]
    measured = run_checks(build_adata(), contract, checks=backwards)
    assert [item.id for item in measured] == [VAR, OBS]

    text = render_human("f.h5ad", apply_policy(measured))
    assert text.index(OBS) < text.index(VAR)
    assert [item["id"] for item in build_envelope("f", measured, command="check")["checks"]] == [OBS, VAR]
