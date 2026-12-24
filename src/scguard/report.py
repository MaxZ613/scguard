"""Rendering: the human summary and the `--json` envelope.

Rendering is the only place that formats anything; checks never print. Both renderers sort by
check id, so the same file and contract always produce byte-identical output.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from typing import Any

from scguard.results import CheckResult, Status, by_id, count_statuses

#: Four characters each, so the id column lines up.
STATUS_LABELS: Mapping[Status, str] = {
    Status.PASS: "PASS",
    Status.WARN: "WARN",
    Status.FAIL: "FAIL",
    Status.SKIPPED: "SKIP",
}


def render_human(target: object, results: Iterable[CheckResult], *, strict: bool = False) -> str:
    """The default short summary. Always ends with a newline."""
    ordered = by_id(results)
    counts = count_statuses(ordered)
    lines = [f"scguard check {target}", ""]

    if not ordered:
        lines.append("  no checks ran")
    else:
        width = max(len(result.id) for result in ordered)
        for result in ordered:
            lines.append(f"  {STATUS_LABELS[result.status]}  {result.id.ljust(width)}  {result.message}")

    lines.append("")
    lines.append(
        f"  {counts['fail']} failed, {counts['warn']} warned, "
        f"{counts['pass']} passed, {counts['skipped']} skipped"
    )
    if counts["skipped"]:
        lines.append("  a skipped check did not run; it is not a pass")
    if strict:
        lines.append("  --strict: warnings were promoted to failures")
    return "\n".join(lines) + "\n"


def _json_default(value: Any) -> Any:
    """Last-resort encoder so a detail value can never crash a run.

    numpy scalars (`np.int64`, `np.float32`) are the realistic case; anything else degrades to
    its string form rather than taking the whole report down.
    """
    item = getattr(value, "item", None)
    if callable(item):
        try:
            return item()
        except (TypeError, ValueError):  # pragma: no cover - defensive
            pass
    return str(value)


def render_json(envelope: Mapping[str, Any]) -> str:
    """The envelope as indented JSON. Always ends with a newline."""
    return json.dumps(envelope, indent=2, sort_keys=False, default=_json_default) + "\n"
