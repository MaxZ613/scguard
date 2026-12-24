"""End-to-end CLI behaviour: exit codes, both output modes, and never touching the input."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import summary_line
from scguard.checks import CHECK_COMMAND_IDS
from scguard.cli import main

OBS = "integrity.obs_index_unique"
VAR = "integrity.var_index_unique"

UNIQUE_INDICES = {
    "version": 1,
    "integrity": {"require_unique_obs_index": True, "require_unique_var_index": True},
}


def run(argv: list[str], capsys: pytest.CaptureFixture[str]) -> tuple[int, str, str]:
    code = main(argv)
    captured = capsys.readouterr()
    return code, captured.out, captured.err


# --- exit code 0 ---------------------------------------------------------------------------


def test_clean_file_exits_zero_and_passes(write_h5ad, write_contract, capsys):
    code, out, _ = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES))], capsys
    )
    assert code == 0
    assert summary_line(passed=3) in out


# --- exit code 1 ---------------------------------------------------------------------------


def test_duplicate_obs_index_fails_and_names_the_duplicate(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_1", "cell_0", "cell_3"])
    code, out, _ = run(["check", str(target), "--contract", str(write_contract(UNIQUE_INDICES))], capsys)
    assert code == 1
    assert "FAIL" in out
    assert "'cell_0'" in out
    assert summary_line(failed=1, passed=2) in out


def test_duplicate_var_index_fails(write_h5ad, write_contract, capsys):
    target = write_h5ad(var_names=["gene_0", "gene_0", "gene_2"])
    code, out, _ = run(["check", str(target), "--contract", str(write_contract(UNIQUE_INDICES))], capsys)
    assert code == 1
    assert VAR in out


# --- exit code 2 ---------------------------------------------------------------------------


def test_unknown_contract_key_exits_two_and_names_the_key(write_h5ad, write_contract, capsys):
    contract = write_contract({"version": 1, "integrity": {"allow_nam": False}})
    code, out, err = run(["check", str(write_h5ad()), "--contract", str(contract)], capsys)
    assert code == 2
    assert out == ""
    assert "integrity.allow_nam" in err


def test_missing_target_file_exits_two(write_contract, tmp_path: Path, capsys):
    code, _, err = run(
        ["check", str(tmp_path / "nope.h5ad"), "--contract", str(write_contract(UNIQUE_INDICES))], capsys
    )
    assert code == 2
    assert "nope.h5ad" in err


def test_a_file_that_is_not_h5ad_exits_two(write_contract, tmp_path: Path, capsys):
    bogus = tmp_path / "not-really.h5ad"
    bogus.write_text("this is not HDF5\n", encoding="utf-8")
    code, _, err = run(["check", str(bogus), "--contract", str(write_contract(UNIQUE_INDICES))], capsys)
    assert code == 2
    assert "not-really.h5ad" in err


def test_missing_contract_file_exits_two(write_h5ad, tmp_path: Path, capsys):
    code, _, err = run(["check", str(write_h5ad()), "--contract", str(tmp_path / "absent.yaml")], capsys)
    assert code == 2
    assert "absent.yaml" in err


def test_a_missing_required_argument_exits_two(write_h5ad):
    with pytest.raises(SystemExit) as excinfo:
        main(["check", str(write_h5ad())])
    assert excinfo.value.code == 2


# --- severity and --strict -------------------------------------------------------------------


def test_severity_warn_turns_a_failure_into_a_warning_and_exit_zero(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    contract = write_contract({**UNIQUE_INDICES, "severity": {OBS: "warn"}})
    code, out, _ = run(["check", str(target), "--contract", str(contract)], capsys)
    assert code == 0
    assert "WARN" in out
    assert summary_line(warned=1, passed=2) in out


def test_strict_promotes_that_pinned_warning_back_to_a_failure(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    contract = write_contract({**UNIQUE_INDICES, "severity": {OBS: "warn"}})
    code, out, _ = run(["check", str(target), "--contract", str(contract), "--strict"], capsys)
    assert code == 1
    assert summary_line(failed=1, passed=2) in out


def test_severity_skip_silences_a_failure(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    contract = write_contract({**UNIQUE_INDICES, "severity": {OBS: "skip"}})
    code, out, _ = run(["check", str(target), "--contract", str(contract)], capsys)
    assert code == 0
    assert summary_line(passed=2) in out


def test_severity_fail_does_not_promote_a_passing_check(write_h5ad, write_contract, capsys):
    contract = write_contract({**UNIQUE_INDICES, "severity": {VAR: "fail"}})
    code, out, _ = run(["check", str(write_h5ad()), "--contract", str(contract)], capsys)
    assert code == 0
    assert summary_line(passed=3) in out


# --- skipped -----------------------------------------------------------------------------


def test_no_integrity_section_is_skipped_not_passed(write_h5ad, write_contract, capsys):
    code, out, _ = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract({"version": 1}))], capsys
    )
    assert code == 0
    assert out.count("SKIP") == len(CHECK_COMMAND_IDS)
    assert "PASS" not in out
    assert summary_line() in out
    assert "no `integrity:` section" in out


def test_an_undeclared_key_is_skipped_not_passed(write_h5ad, write_contract, capsys):
    contract = write_contract({"version": 1, "integrity": {"require_unique_obs_index": True}})
    code, out, _ = run(["check", str(write_h5ad()), "--contract", str(contract)], capsys)
    assert code == 0
    assert summary_line(passed=2) in out


def test_a_false_requirement_is_skipped_not_passed(write_h5ad, write_contract, capsys):
    """`require_unique_obs_index: false` means the check did not run -- never that it passed."""
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    contract = write_contract({"version": 1, "integrity": {"require_unique_obs_index": False}})
    code, out, _ = run(["check", str(target), "--contract", str(contract)], capsys)
    assert code == 0
    assert summary_line(passed=1) in out


# --- --json --------------------------------------------------------------------------------


def test_json_envelope_exit_code_matches_the_returned_code(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    code, out, _ = run(
        ["check", str(target), "--contract", str(write_contract(UNIQUE_INDICES)), "--json"], capsys
    )
    payload = json.loads(out)
    assert code == 1
    assert payload["exit_code"] == 1
    assert payload["target"] == str(target)
    assert sum(payload["counts"].values()) == len(payload["checks"]) == len(CHECK_COMMAND_IDS)
    failing = next(check for check in payload["checks"] if check["status"] == "fail")
    assert failing["id"] == OBS
    assert failing["details"]["duplicated_labels"] == ["cell_0"]


def test_json_mode_prints_no_human_summary(write_h5ad, write_contract, capsys):
    _, out, _ = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES)), "--json"], capsys
    )
    assert json.loads(out)["counts"]["pass"] == 3
    assert "passed," not in out


def test_the_same_run_twice_is_byte_identical(write_h5ad, write_contract, capsys):
    argv = ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES)), "--json"]
    _, first, _ = run(argv, capsys)
    _, second, _ = run(argv, capsys)
    assert first == second


# --- the input file is never touched ---------------------------------------------------------


def test_the_input_file_is_unchanged_by_a_run(write_h5ad, write_contract, capsys):
    target = write_h5ad(obs_names=["cell_0", "cell_0"], layers=["counts"])
    before = target.stat()
    digest_before = target.read_bytes()
    run(["check", str(target), "--contract", str(write_contract(UNIQUE_INDICES))], capsys)
    after = target.stat()
    assert (after.st_size, after.st_mtime_ns) == (before.st_size, before.st_mtime_ns)
    assert target.read_bytes() == digest_before


# --- the real process --------------------------------------------------------------------


def test_the_module_entry_point_exits_with_the_envelope_code(write_h5ad, write_contract):
    target = write_h5ad(obs_names=["cell_0", "cell_0"])
    contract = write_contract(UNIQUE_INDICES)
    completed = subprocess.run(
        [sys.executable, "-m", "scguard.cli", "check", str(target), "--contract", str(contract), "--json"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 1, completed.stderr
    assert json.loads(completed.stdout)["exit_code"] == 1


@pytest.mark.parametrize("argv", [["--version"], ["--help"], ["check", "--help"]])
def test_help_and_version_do_not_need_a_file(argv: list[str], capsys):
    with pytest.raises(SystemExit) as excinfo:
        main(argv)
    assert excinfo.value.code == 0
    assert capsys.readouterr().out.strip() != ""


# --- the reviewer's "first real run" cases ---------------------------------------------------


def test_an_h5ad_without_x_is_still_readable(write_h5ad_without_x, write_contract, capsys):
    """Backed mode cannot open an X-less file; scguard must not call a legal file unreadable."""
    code, out, err = run(
        ["check", str(write_h5ad_without_x()), "--contract", str(write_contract(UNIQUE_INDICES))], capsys
    )
    assert code == 0, err
    assert summary_line(passed=3) in out


# This fixture's duplicate `obs_names` are the point of the test, so anndata's notice about
# them is correct and expected. The CLI silences exactly that notice for real users (see
# `cli._read_h5ad`), and this test deliberately calls `anndata.read_h5ad` itself to compare
# against the CLI's backed path, so it opts out here rather than in the suite-wide config --
# a blanket ignore would also hide an unexpected duplicate index in some other test.
@pytest.mark.filterwarnings("ignore:Observation names are not unique")
def test_backed_and_in_memory_agree_on_the_same_file(write_h5ad, write_contract, capsys):
    import anndata

    from scguard.checks import run_checks
    from scguard.contract import load_contract

    target = write_h5ad(obs_names=["cell_0", "cell_0", "cell_2"])
    contract = load_contract(write_contract(UNIQUE_INDICES))
    in_memory = run_checks(anndata.read_h5ad(target), contract)

    _, out, _ = run(
        ["check", str(target), "--contract", str(write_contract(UNIQUE_INDICES)), "--json"], capsys
    )
    backed = json.loads(out)["checks"]
    assert [item.as_dict() for item in sorted(in_memory, key=lambda r: r.id)] == backed


def test_an_exception_inside_a_check_is_exit_two_not_a_verdict(
    write_h5ad, write_contract, monkeypatch, capsys
):
    import scguard.checks as checks_module

    def exploding(adata, contract):
        raise RuntimeError("h5py said no")

    monkeypatch.setattr(checks_module, "DEFAULT_CHECKS", (exploding,))
    code, out, err = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES))], capsys
    )
    assert code == 2
    assert out == ""
    assert "RuntimeError" in err and "h5py said no" in err


def test_a_registered_check_that_does_not_run_is_exit_two(write_h5ad, write_contract, monkeypatch, capsys):
    """A vanished check must never read as a green run: that is the whole thesis of the tool."""
    import scguard.checks as checks_module

    monkeypatch.setattr(checks_module, "DEFAULT_CHECKS", (checks_module.integrity.check_obs_index_unique,))
    code, out, err = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES))], capsys
    )
    assert code == 2
    assert out == ""
    assert VAR in err


def test_json_mode_prints_nothing_on_a_contract_error(write_h5ad, write_contract, capsys):
    """Documented: exit 2 carries no envelope. A consumer keys on the exit code, not on stdout."""
    contract = write_contract({"version": 1, "integrity": {"allow_nam": False}})
    code, out, err = run(["check", str(write_h5ad()), "--contract", str(contract), "--json"], capsys)
    assert (code, out) == (2, "")
    assert "integrity.allow_nam" in err


def test_a_non_ascii_label_does_not_crash_a_legacy_console(write_h5ad, write_contract):
    """Windows redirects stdout as cp1252; an alpha in a cell name must not take the run down."""
    target = write_h5ad(obs_names=["cell_\u03b1", "cell_\u03b1", "cell_\u4e2d"])
    contract = write_contract(UNIQUE_INDICES)
    completed = subprocess.run(
        [sys.executable, "-m", "scguard.cli", "check", str(target), "--contract", str(contract)],
        capture_output=True,
        text=True,
        check=False,
        env={**os.environ, "PYTHONIOENCODING": "cp1252"},
    )
    assert completed.returncode == 1, completed.stderr
    assert "UnicodeEncodeError" not in completed.stderr
    assert summary_line(failed=1, passed=2) in completed.stdout


def test_two_processes_with_different_hash_seeds_agree_byte_for_byte(write_h5ad, write_contract):
    target = write_h5ad(obs_names=["cell_1", "cell_0", "cell_0"])
    contract = write_contract(UNIQUE_INDICES)
    argv = [sys.executable, "-m", "scguard.cli", "check", str(target), "--contract", str(contract), "--json"]
    outputs = [
        subprocess.run(
            argv, capture_output=True, text=True, check=False, env={**os.environ, "PYTHONHASHSEED": seed}
        )
        for seed in ("0", "12345")
    ]
    assert outputs[0].returncode == outputs[1].returncode == 1
    assert outputs[0].stdout == outputs[1].stdout


def test_the_check_command_stamps_its_own_name_in_the_envelope(write_h5ad, write_contract, capsys):
    _, out, _ = run(
        ["check", str(write_h5ad()), "--contract", str(write_contract(UNIQUE_INDICES)), "--json"], capsys
    )
    assert json.loads(out)["command"] == "check"
