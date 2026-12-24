"""Append one start line and one end line per pytest run to `.mc/test-runs.jsonl`.

This feeds a local dashboard of the maintainer's. It is optional and entirely local: the
file it writes is git-ignored, nothing in scguard reads it, and `MC_TEST_RECORD=0` turns it off.
Stdlib only, no new dependencies. Recording never fails a run: at most one warning line.
Only counts and test ids are written -- never test output or messages.

Switch (`MC_TEST_RECORD`, read once at the start of the run):
  "1"   record wherever the run is
  "0"   never record
  unset record in the main checkout, not in a linked worktree; if git cannot answer, record
"""

from __future__ import annotations

import json
import os
import subprocess
import time
import uuid
from datetime import UTC, datetime
from pathlib import Path

SUITE = "pytest"
SCHEMA_VERSION = 1
MAX_FAILED_IDS = 50
MAX_LINE_BYTES = 8192
GIT_TIMEOUT_S = 5.0

# Options that narrow a run, so it is not the whole suite.
_NARROWING_OPTIONS = ("keyword", "markexpr", "lf", "stepwise", "deselect", "ignore", "ignore_glob")

# Invocations that are not a test run at all: they must leave no trace in the record.
_NON_RUN_OPTIONS = ("help", "version", "showfixtures", "show_fixtures_per_test", "markers", "collectonly")


def _utc_now_iso() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git(args: list[str], cwd: Path) -> str | None:
    """Run one git command with no shell and a short timeout. None on any trouble."""
    cmd = ["git", "-c", "core.fsmonitor=false", "-c", "core.hooksPath=", *args]
    try:
        done = subprocess.run(
            cmd,
            cwd=str(cwd),
            capture_output=True,
            text=True,
            timeout=GIT_TIMEOUT_S,
            shell=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if done.returncode != 0:
        return None
    return done.stdout.strip()


class _GitFacts:
    """What git can tell us about where the run happened."""

    def __init__(self, cwd: Path) -> None:
        self.answered = False
        self.in_linked_worktree = False
        self.main_checkout: Path | None = None
        self.commit: str | None = None
        self.dirty: bool | None = None

        common = _git(["rev-parse", "--path-format=absolute", "--git-common-dir"], cwd)
        git_dir = _git(["rev-parse", "--path-format=absolute", "--git-dir"], cwd)
        if not common or not git_dir:
            return

        self.answered = True
        common_path = Path(common).resolve()
        self.in_linked_worktree = Path(git_dir).resolve() != common_path
        self.main_checkout = common_path.parent

        head = _git(["rev-parse", "HEAD"], cwd)
        self.commit = head or None
        status = _git(["status", "--porcelain"], cwd)
        self.dirty = bool(status) if status is not None else None


def _should_record(switch: str | None, facts: _GitFacts) -> bool:
    if switch == "1":
        return True
    if switch == "0":
        return False
    if not facts.answered:
        return True
    return not facts.in_linked_worktree


def _is_full_suite(config) -> bool:
    """True only for a whole-suite run: no narrowing option, no narrowing path, all items under tests/."""
    option = config.option
    for name in _NARROWING_OPTIONS:
        if getattr(option, name, None):
            return False

    root = Path(str(config.rootpath)).resolve()
    tests_root = (root / "tests").resolve()
    invocation_dir = Path(str(config.invocation_params.dir))

    # `config.args` holds the positional targets after option parsing (or the testpaths
    # default), so option values such as `-p <name>` are not mistaken for test paths.
    # Only the tests root or the rootdir itself leaves the run whole.
    for arg in config.args:
        if "::" in arg:
            return False
        try:
            resolved = (invocation_dir / arg).resolve()
        except (OSError, ValueError):
            return False
        if resolved not in (tests_root, root):
            return False
    return True


class TestRunRecorder:
    """Collects counts during the run and writes the two JSONL lines."""

    def __init__(self) -> None:
        self.enabled = False
        self.record_path: Path | None = None
        self.run_id = uuid.uuid4().hex
        self.started_at = ""
        self._monotonic_start = 0.0
        self.passed = 0
        self.failed = 0
        self.errors = 0
        self.skipped = 0
        self._failed_ids: list[str] = []
        self.commit: str | None = None
        self.dirty: bool | None = None
        self.full_suite = False
        self._warned = False
        self._all_under_tests = True

    # -- plumbing ---------------------------------------------------------

    def _warn(self, reason: str) -> None:
        if self._warned:
            return
        self._warned = True
        print(f"[test-record] not recording this run: {reason}")

    def _append(self, payload: dict) -> None:
        if not self.enabled or self.record_path is None:
            return
        line = json.dumps(payload, separators=(",", ":"), ensure_ascii=False) + "\n"
        if len(line.encode("utf-8")) > MAX_LINE_BYTES and "failed_ids" in payload:
            payload = dict(payload)
            ids = payload["failed_ids"]
            while (
                ids and len(json.dumps(payload, separators=(",", ":")).encode("utf-8")) + 1 > MAX_LINE_BYTES
            ):
                ids = ids[: len(ids) // 2]
                payload["failed_ids"] = ids
            line = json.dumps(payload, separators=(",", ":"), ensure_ascii=False) + "\n"
        try:
            self.record_path.parent.mkdir(parents=True, exist_ok=True)
            with self.record_path.open("a", encoding="utf-8") as handle:
                handle.write(line)
        except OSError as exc:
            self.enabled = False
            self._warn(f"could not write {self.record_path} ({exc.__class__.__name__})")

    def _note_failure(self, nodeid: str) -> None:
        if nodeid and nodeid not in self._failed_ids and len(self._failed_ids) < MAX_FAILED_IDS:
            self._failed_ids.append(nodeid)

    # -- pytest hooks -----------------------------------------------------

    def on_configure(self, config) -> None:
        if hasattr(config, "workerinput"):  # xdist worker; the controller records
            return
        # `pytest --help` would otherwise leave a start line with no end (read as a
        # cut-short run), and `pytest --co` a green zero-count "full suite" that masks
        # the last real run. Neither is a test run; record nothing and stay silent.
        for _name in _NON_RUN_OPTIONS:
            if getattr(config.option, _name, None):
                return
        switch = os.environ.get("MC_TEST_RECORD")
        rootpath = Path(str(config.rootpath)).resolve()
        try:
            facts = _GitFacts(rootpath)
        except Exception:  # recording never fails a run
            facts = _GitFacts.__new__(_GitFacts)
            facts.answered = False
            facts.in_linked_worktree = False
            facts.main_checkout = None
            facts.commit = None
            facts.dirty = None

        if not _should_record(switch, facts):
            self._warn("MC_TEST_RECORD=0" if switch == "0" else "linked git worktree")
            return

        base = facts.main_checkout or rootpath
        self.record_path = base / ".mc" / "test-runs.jsonl"
        self.commit = facts.commit
        self.dirty = facts.dirty
        try:
            self.full_suite = _is_full_suite(config)
        except Exception:
            self.full_suite = False

        self.enabled = True
        self.started_at = _utc_now_iso()
        self._monotonic_start = time.monotonic()
        self._append(
            {
                "v": SCHEMA_VERSION,
                "suite": SUITE,
                "run": self.run_id,
                "event": "start",
                "started_at": self.started_at,
            }
        )

    def on_collectreport(self, report) -> None:
        if report.failed:
            self.errors += 1
            self._note_failure(getattr(report, "nodeid", ""))

    def on_logreport(self, report) -> None:
        if report.when == "call":
            if report.passed:
                self.passed += 1
            elif report.failed:
                self.failed += 1
                self._note_failure(report.nodeid)
            elif report.skipped:
                self.skipped += 1
        elif report.when in ("setup", "teardown"):
            if report.failed:
                self.errors += 1
                self._note_failure(report.nodeid)
            elif report.when == "setup" and report.skipped:
                self.skipped += 1
        if self.full_suite and not str(report.nodeid).replace("\\", "/").startswith("tests/"):
            self._all_under_tests = False

    def on_sessionfinish(self, exitstatus) -> None:
        if not self.enabled:
            return
        try:
            exit_code = int(exitstatus)
        except (TypeError, ValueError):
            exit_code = int(getattr(exitstatus, "value", 1))
        self._append(
            {
                "v": SCHEMA_VERSION,
                "suite": SUITE,
                "run": self.run_id,
                "event": "end",
                "started_at": self.started_at,
                "duration_s": round(time.monotonic() - self._monotonic_start, 3),
                "passed": self.passed,
                "failed": self.failed,
                "errors": self.errors,
                "skipped": self.skipped,
                "exit": exit_code,
                "cut_short": exit_code in (2, 3),
                "commit": self.commit,
                "dirty": self.dirty,
                "failed_ids": list(self._failed_ids),
                "full_suite": bool(self.full_suite and self._all_under_tests),
            }
        )


_RECORDER = TestRunRecorder()


def pytest_configure(config) -> None:
    try:
        _RECORDER.on_configure(config)
    except Exception:  # recording never fails a run
        _RECORDER.enabled = False


def pytest_collectreport(report) -> None:
    try:
        _RECORDER.on_collectreport(report)
    except Exception:
        _RECORDER.enabled = False


def pytest_runtest_logreport(report) -> None:
    try:
        _RECORDER.on_logreport(report)
    except Exception:
        _RECORDER.enabled = False


def pytest_sessionfinish(session, exitstatus) -> None:
    try:
        _RECORDER.on_sessionfinish(exitstatus)
    except Exception:
        _RECORDER.enabled = False
