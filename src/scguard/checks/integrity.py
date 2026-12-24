"""Integrity checks.

Stage 1 implements obs/var index uniqueness only; shape, dtypes and NaN/Inf land in stage 2a
once `matrix.py` exists (nothing here touches a matrix, so none of it needs that adapter yet).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from scguard.results import CheckResult, Status

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

#: How many duplicated labels a message names before it says "+N more".
MAX_NAMED_DUPLICATES = 5

_AXES = {
    "obs": ("require_unique_obs_index", "rows"),
    "var": ("require_unique_var_index", "columns"),
}


def check_obs_index_unique(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.obs_index_unique` -- every `obs_name` occurs once."""
    return _check_index_unique(adata, contract, axis="obs", check_id="integrity.obs_index_unique")


def check_var_index_unique(adata: Any, contract: Contract) -> CheckResult:
    """`integrity.var_index_unique` -- every `var_name` occurs once."""
    return _check_index_unique(adata, contract, axis="var", check_id="integrity.var_index_unique")


def _check_index_unique(adata: Any, contract: Contract, *, axis: str, check_id: str) -> CheckResult:
    key, noun = _AXES[axis]
    section = contract.section("integrity")

    if section is None:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            "no `integrity:` section in the contract",
            {"reason": "section_absent"},
        )
    if key not in section:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            f"`integrity.{key}` is not declared in the contract",
            {"reason": "key_absent"},
        )
    if not section[key]:
        return CheckResult(
            check_id,
            Status.SKIPPED,
            f"`integrity.{key}` is false, so uniqueness was not checked",
            {"reason": "not_required"},
        )

    index = adata.obs_names if axis == "obs" else adata.var_names
    total = len(index)
    # `.duplicated()` marks the 2nd and later occurrences; `keep=False` marks all of them.
    repeated = sorted({str(label) for label in index[index.duplicated()]})
    affected = int(index.duplicated(keep=False).sum())

    # The same detail keys on both axes, so one consumer parses both; `axis` says which.
    details: dict[str, Any] = {
        "axis": axis,
        "n_labels": total,
        "n_duplicated_labels": len(repeated),
        "n_affected": affected,
        "duplicated_labels": repeated[:MAX_NAMED_DUPLICATES],
    }

    if not repeated:
        return CheckResult(
            check_id,
            Status.PASS,
            f"{axis} index is unique across {total} {noun}",
            details,
        )

    named = ", ".join(repr(label) for label in repeated[:MAX_NAMED_DUPLICATES])
    extra = len(repeated) - MAX_NAMED_DUPLICATES
    if extra > 0:
        named = f"{named} (+{extra} more)"
    return CheckResult(
        check_id,
        Status.FAIL,
        f"{axis} index has {len(repeated)} duplicated label(s) over {affected} of {total} {noun}: {named}",
        details,
    )
