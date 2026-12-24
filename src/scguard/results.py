"""Result records, severity resolution, exit codes and the JSON envelope.

Nothing here prints or exits: checks return `CheckResult`s, this module decides what a
collection of them *means*, and `report.py` renders it.

Severity resolution lives here and is applied in exactly one place (`apply_policy`), never
inside a check, so that a check only ever reports what it measured.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Mapping
from enum import StrEnum
from typing import Any

from scguard import __version__

#: Version of the `--json` envelope below. Bumped when its shape changes.
#:
#: 2 added `command`. The rule above says a shape change bumps it and an added key is a
#: shape change, so it bumps -- while the tool is pre-release and there is nothing to
#: break, which is the cheapest time to keep a rule rather than reinterpret it.
SCHEMA_VERSION = 2

EXIT_OK = 0
EXIT_FAIL = 1
EXIT_ERROR = 2


class Status(StrEnum):
    """The four outcomes a check can have.

    `SKIPPED` is the one that matters most: a check whose contract section is absent reports
    `skipped`, never `pass`. Reporting `pass` for a check that never ran is the exact failure
    this tool exists to prevent.
    """

    PASS = "pass"
    WARN = "warn"
    FAIL = "fail"
    SKIPPED = "skipped"


#: Fixed order for the `counts` object; every status is always present, zeros included.
STATUS_ORDER: tuple[Status, ...] = (Status.PASS, Status.WARN, Status.FAIL, Status.SKIPPED)

#: Accepted values of a `severity:` entry.
SEVERITIES: tuple[str, ...] = ("fail", "warn", "skip")


@dataclasses.dataclass(frozen=True, slots=True)
class CheckResult:
    """One check's verdict.

    `id` is a compatibility surface: ids are append-only and never renamed, because users pin
    `severity:` entries and CI filters to them.
    """

    id: str
    status: Status
    message: str
    details: dict[str, Any] = dataclasses.field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        """The record as it appears in the JSON envelope."""
        return {
            "id": self.id,
            "status": str(self.status),
            "message": self.message,
            "details": dict(self.details),
        }


def by_id(results: Iterable[CheckResult]) -> list[CheckResult]:
    """Results sorted by check id -- the only order anything is ever rendered in."""
    return sorted(results, key=lambda result: result.id)


def resolve_status(status: Status, override: str | None) -> Status:
    """Apply one `severity:` override to one status.

    An override changes what a *non-pass* outcome is reported as; it never promotes a check
    that passed. `skip` is the exception: it silences a check whatever it found.
    """
    if override is None:
        return status
    if override not in SEVERITIES:  # pragma: no cover - the contract loader rejects these first
        raise ValueError(f"unknown severity {override!r}; expected one of {', '.join(SEVERITIES)}")
    if override == "skip":
        return Status.SKIPPED
    if status in (Status.PASS, Status.SKIPPED):
        return status
    return Status.FAIL if override == "fail" else Status.WARN


def apply_policy(
    results: Iterable[CheckResult],
    severity: Mapping[str, str] | None = None,
    *,
    strict: bool = False,
) -> list[CheckResult]:
    """Resolve severity overrides, then `--strict`, and sort by check id.

    `--strict` is applied *after* the overrides, so a warn a user deliberately pinned is
    promoted to fail as well. That is intentional: `--strict` is "nothing non-green passes
    today", not "respect my pins".
    """
    overrides = dict(severity or {})
    resolved: list[CheckResult] = []
    for result in results:
        status = resolve_status(result.status, overrides.get(result.id))
        if strict and status is Status.WARN:
            status = Status.FAIL
        resolved.append(result if status is result.status else dataclasses.replace(result, status=status))
    return by_id(resolved)


def count_statuses(results: Iterable[CheckResult]) -> dict[str, int]:
    """Counts of all four statuses, zeros included."""
    counts = {str(status): 0 for status in STATUS_ORDER}
    for result in results:
        counts[str(result.status)] += 1
    return counts


def exit_code_for(results: Iterable[CheckResult]) -> int:
    """`1` if anything failed, else `0`. (`2` is for "scguard could not run" and is the CLI's.)"""
    return EXIT_FAIL if any(result.status is Status.FAIL for result in results) else EXIT_OK


def build_envelope(
    target: object,
    results: Iterable[CheckResult],
    *,
    command: str,
    exit_code: int | None = None,
) -> dict[str, Any]:
    """The `--json` envelope, exactly as docs/plan.md specifies it.

    `command` names the subcommand that produced these records. It is required rather than
    defaulting to `check`, because a default is a guess: the human header carried exactly
    such a default and so announced `scguard check` over a diff's results. A reader of the
    envelope could otherwise only infer the command from the check ids or from the `->` in
    `target`, which is the same guess one layer down.
    """
    ordered = by_id(results)
    code = exit_code_for(ordered) if exit_code is None else exit_code
    return {
        "schema_version": SCHEMA_VERSION,
        "tool_version": __version__,
        "command": command,
        "target": str(target),
        "counts": count_statuses(ordered),
        "exit_code": code,
        "checks": [result.as_dict() for result in ordered],
    }
