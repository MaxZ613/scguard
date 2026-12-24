"""The Mission Control test-run recorder writes two well-formed lines, and obeys its switch.

Each case runs a throwaway pytest in a temp git repo, so nothing touches the real
`.mc/test-runs.jsonl`.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

SAMPLE_TEST = """import pytest


def test_passes():
    assert True


def test_fails():
    assert 1 == 2


@pytest.mark.skip(reason="on purpose")
def test_skipped():
    pass
"""


def _git(args: list[str], cwd: Path) -> None:
    subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.invalid", *args],
        cwd=str(cwd),
        check=True,
        capture_output=True,
        text=True,
        shell=False,
    )


def _make_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "fake_repo"
    (repo / "tests").mkdir(parents=True)
    (repo / "tests" / "test_sample.py").write_text(SAMPLE_TEST, encoding="utf-8")
    _git(["init", "-b", "main", "-q"], repo)
    _git(["add", "-A"], repo)
    _git(["commit", "-q", "-m", "fixture"], repo)
    return repo


def _run_child_pytest(
    repo: Path, switch: str | None, args: tuple[str, ...] = ("tests", "-q")
) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    if switch is None:  # unset -- the default on every real run
        env.pop("MC_TEST_RECORD", None)
    else:
        env["MC_TEST_RECORD"] = switch
    env["PYTHONPATH"] = str(REPO_ROOT)
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-p",
            "tools.test_record_pytest",
            "-p",
            "no:cacheprovider",
            *args,
        ],
        cwd=str(repo),
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
        shell=False,
    )


@pytest.fixture(scope="module")
def have_git() -> None:
    try:
        subprocess.run(["git", "--version"], capture_output=True, timeout=10, shell=False)
    except (OSError, subprocess.SubprocessError):  # pragma: no cover - git is expected here
        pytest.skip("git is not available")


def test_recorder_writes_start_and_end_lines(tmp_path: Path, have_git: None) -> None:
    repo = _make_repo(tmp_path)
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=str(repo), capture_output=True, text=True, shell=False
    ).stdout.strip()

    result = _run_child_pytest(repo, switch="1")
    assert result.returncode == 1, result.stdout[-2000:]

    record = repo / ".mc" / "test-runs.jsonl"
    assert record.is_file(), f"no record file; child output:\n{result.stdout[-2000:]}"

    lines = [json.loads(line) for line in record.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert len(lines) == 2, lines
    start, end = lines

    assert start == {
        "v": 1,
        "suite": "pytest",
        "run": start["run"],
        "event": "start",
        "started_at": start["started_at"],
    }
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", start["started_at"])
    assert re.fullmatch(r"[0-9a-f]{32}", start["run"])

    assert end["event"] == "end"
    assert end["run"] == start["run"]
    assert end["started_at"] == start["started_at"]
    assert (end["v"], end["suite"]) == (1, "pytest")
    assert (end["passed"], end["failed"], end["errors"], end["skipped"]) == (1, 1, 0, 1)
    assert end["exit"] == 1
    assert end["cut_short"] is False
    assert end["full_suite"] is True
    assert end["commit"] == head
    assert isinstance(end["dirty"], bool)
    assert isinstance(end["duration_s"], float)
    assert end["failed_ids"] == ["tests/test_sample.py::test_fails"]

    # Only counts and ids -- no test output or messages leak into the record.
    blob = record.read_text(encoding="utf-8")
    assert "assert 1 == 2" not in blob and "on purpose" not in blob
    for line in record.read_text(encoding="utf-8").splitlines():
        assert len(line.encode("utf-8")) < 8192


def test_recorder_is_off_when_switch_is_zero(tmp_path: Path, have_git: None) -> None:
    repo = _make_repo(tmp_path)
    result = _run_child_pytest(repo, switch="0")
    assert result.returncode == 1, result.stdout[-2000:]
    assert not (repo / ".mc").exists()


def test_recorder_records_when_the_switch_is_unset(tmp_path: Path, have_git: None) -> None:
    """Unset is the default on every real run, so it must behave like "1"."""
    repo = _make_repo(tmp_path)
    _run_child_pytest(repo, None)

    record = repo / ".mc" / "test-runs.jsonl"
    assert record.exists(), "an unset switch must still record"
    lines = record.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 2
    assert json.loads(lines[1])["passed"] == 1


@pytest.mark.parametrize(
    "args",
    [
        ("--help",),
        ("--collect-only", "tests"),
        ("--fixtures",),
        ("--markers",),
    ],
    ids=["help", "collect-only", "fixtures", "markers"],
)
def test_recorder_ignores_invocations_that_run_no_tests(
    tmp_path: Path, have_git: None, args: tuple[str, ...]
) -> None:
    """`--help` once left a start line with no end; `--co` a green zero-count "full suite".

    Either one shows up on the dashboard as a real run and masks the last true one.
    """
    repo = _make_repo(tmp_path)
    _run_child_pytest(repo, "1", args)

    record = repo / ".mc" / "test-runs.jsonl"
    assert not record.exists(), f"{' '.join(args)} is not a test run and must record nothing"


def test_recorder_marks_a_narrowed_run_as_partial(tmp_path: Path, have_git: None) -> None:
    repo = _make_repo(tmp_path)
    _run_child_pytest(repo, "1", ("tests", "-q", "-k", "passes"))

    lines = (repo / ".mc" / "test-runs.jsonl").read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 2
    end = json.loads(lines[1])
    assert end["full_suite"] is False, "-k narrows the run"
    assert end["passed"] == 1
    assert end["failed"] == 0


def test_recorder_hooks_swallow_their_own_errors() -> None:
    """ "Recording never fails a run": a hook that raises must not abort pytest.

    Called with a junk config/report so every hook body raises internally.
    """
    from tools import test_record_pytest as rec

    was_enabled = rec._RECORDER.enabled
    try:
        rec.pytest_configure(object())
        rec.pytest_collectreport(object())
        rec.pytest_runtest_logreport(object())
        rec.pytest_sessionfinish(object(), 0)
    finally:
        rec._RECORDER.enabled = was_enabled
