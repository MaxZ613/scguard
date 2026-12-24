"""The check registry.

`CHECK_IDS` is the set of ids a `severity:` entry may name. It is **append-only**: an id is
never renamed or removed, because users pin severities and CI filters to it. Each stage of
docs/plan.md appends its own ids here.

Two tuples, because the two commands run disjoint sets of checks. `CHECK_COMMAND_IDS` is what
`scguard check` produces, and `run_checks` holds itself to producing exactly that -- a check
that silently vanished would read as green. `CHECK_IDS` is every id in the tool, which is what
a `severity:` entry may name; a user pinning `severity: {diff.density: warn}` is naming a real
check even though `scguard check` will never run it. Folding the two together is what made the
diff ids unregisterable: adding them to the one tuple made the completeness guard demand that
`scguard check` run them too.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from typing import TYPE_CHECKING, Any

from scguard.checks import diff, integrity, representation, split
from scguard.results import CheckResult

if TYPE_CHECKING:  # pragma: no cover - typing only
    from scguard.contract import Contract

#: The ids `scguard check` produces, in registration order. Append-only, never renamed.
CHECK_COMMAND_IDS: tuple[str, ...] = (
    "integrity.obs_index_unique",
    "integrity.var_index_unique",
    "integrity.shape_nonempty",
    "integrity.no_nonfinite",
    "integrity.obs_columns_declared",
    "integrity.var_columns_declared",
    "integrity.orientation_plausible",
    "representation.raw_counts",
    "representation.log_normalized",
    "representation.scaled",
    "split.partition",
    "split.no_overlap",
    "split.stratum_coverage",
)

#: Every check id that exists, anywhere in the tool. Append-only, never renamed.
#:
#: The severity surface: this, and not `CHECK_COMMAND_IDS`, is what a `severity:` entry may name.
#: `scguard check` will never run a `diff.*` check, but pinning one is still naming a real check,
#: and one contract is written for both commands.
CHECK_IDS: tuple[str, ...] = CHECK_COMMAND_IDS + diff.DIFF_CHECK_IDS

#: The checks `scguard check` runs. Order here is irrelevant: output is sorted by id.
DEFAULT_CHECKS: tuple[Callable[[Any, Contract], CheckResult], ...] = (
    integrity.check_obs_index_unique,
    integrity.check_var_index_unique,
    integrity.check_shape_nonempty,
    integrity.check_no_nonfinite,
    integrity.check_obs_columns_declared,
    integrity.check_var_columns_declared,
    integrity.check_orientation_plausible,
    representation.check_raw_counts,
    representation.check_log_normalized,
    representation.check_scaled,
    split.check_split_partition,
    split.check_split_no_overlap,
    split.check_split_stratum_coverage,
)


class CheckRegistryError(Exception):
    """A check vanished, appeared twice, or reported an id that is not registered.

    This is a bug in scguard, not in the user's data, and it is raised rather than reported:
    a run that quietly dropped a check would read as green, which is the one outcome this
    tool exists to prevent. The CLI turns it into exit 2.
    """


def run_checks(
    adata: Any,
    contract: Contract,
    checks: Sequence[Callable[[Any, Contract], CheckResult]] | None = None,
) -> list[CheckResult]:
    """Run every check and collect its result. Pure: no printing, no mutation, no exit."""
    selected: Iterable[Callable[[Any, Contract], CheckResult]] = DEFAULT_CHECKS if checks is None else checks
    results = [check(adata, contract) for check in selected]

    produced = [result.id for result in results]
    repeated = sorted({check_id for check_id in produced if produced.count(check_id) > 1})
    if repeated:
        raise CheckRegistryError(f"two checks reported the same id: {', '.join(repeated)}")
    unregistered = sorted(set(produced) - set(CHECK_COMMAND_IDS))
    if unregistered:
        raise CheckRegistryError(f"check id not in the registry: {', '.join(unregistered)}")
    if checks is None:
        missing = [check_id for check_id in CHECK_COMMAND_IDS if check_id not in produced]
        if missing:
            raise CheckRegistryError(f"registered check did not run: {', '.join(missing)}")
    return results


__all__ = [
    "CHECK_COMMAND_IDS",
    "CHECK_IDS",
    "DEFAULT_CHECKS",
    "CheckRegistryError",
    "diff",
    "integrity",
    "representation",
    "run_checks",
    "split",
]
