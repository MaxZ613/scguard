"""Load and strictly validate the YAML contract.

Strict means strict: an unknown key *anywhere* is an error (exit 2), not a warning. A contract
is hand-written YAML, and `log_normalised_max` next to `log_normalized_max` would otherwise read
as all-green with a check silently switched off -- the exact failure scguard exists to prevent.

The schema below covers all of v1 (docs/plan.md), not just the checks that exist today: a
contract is written once and must not have to be rewritten as stages land. A `severity:` entry,
by contrast, may only name an id that really exists -- see `scguard.checks.CHECK_IDS`.
"""

from __future__ import annotations

import dataclasses
import difflib
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import yaml

from scguard.checks import CHECK_IDS
from scguard.checks.representation import KINDS as REPRESENTATION_KINDS
from scguard.results import SEVERITIES

SUPPORTED_VERSION = 1


class ContractError(Exception):
    """The contract could not be read, parsed or validated. The CLI turns this into exit 2."""

    def __init__(self, message: str, *, path: str | None = None) -> None:
        super().__init__(message)
        self.path = path


class _StrictLoader(yaml.SafeLoader):
    """`yaml.safe_load`, except that a repeated key is an error.

    PyYAML silently keeps the last of two identical keys, so a copy-pasted or reordered
    contract can hold `require_unique_obs_index: true` near the top and `: false` further down
    and read as all-green with the check switched off. Both keys are *known*, so key-name
    strictness never sees it.
    """

    def construct_mapping(self, node: yaml.MappingNode, deep: bool = False) -> dict:
        seen: set = set()
        for key_node, _ in node.value:
            key = self.construct_object(key_node, deep=deep)
            try:
                if key in seen:
                    raise ContractError(
                        f"duplicate key {key!r} in the contract (line {key_node.start_mark.line + 1}); "
                        "the second one would silently win"
                    )
                seen.add(key)
            except TypeError:  # pragma: no cover - an unhashable YAML key is its own problem
                pass
        return super().construct_mapping(node, deep=deep)


class _Leaf:
    """A value scguard does not inspect further at load time (a scalar, list or null)."""

    __slots__ = ()


class _Bool:
    """A key that must be a real `true` or `false`.

    A quoted `"false"` is truthy in Python, and an empty list is falsy, so a contract could
    otherwise switch a check on or off by accident with neither reading as an error.
    """

    __slots__ = ()


_LEAF = _Leaf()
_BOOL = _Bool()


@dataclasses.dataclass(frozen=True)
class _Section:
    """A mapping with a fixed, known set of keys."""

    keys: Mapping[str, Any]


@dataclasses.dataclass(frozen=True)
class _FreeSection:
    """A mapping whose keys are the user's own names (column names, layer names)."""

    value: Any


class _Severity:
    """The `severity:` mapping: keys must be real check ids, values real severities."""

    __slots__ = ()


@dataclasses.dataclass(frozen=True)
class _Vocabulary:
    """A leaf whose value must be one of a fixed set of words.

    For `representation:`, the declared kind is not a parameter of the check -- it *selects*
    which check looks at the matrix at all. So a typo does not mis-tune anything; it declares
    no kind, all three checks skip, and the matrix goes unjudged while the run exits 0. The
    representation module says so in its skip message and asks the loader to reject it, which
    is what this does: a contract naming a kind scguard does not know is a broken contract,
    the same as one naming a key scguard does not know.

    Deliberately not applied to a column's `kind:`. That one is a genuine leaf -- the check
    still examines the column and fails loudly with `unknown_kind` -- so a typo there is
    already impossible to mistake for a pass, and promoting it from exit 1 to exit 2 is a
    change to what the exit codes mean rather than a fix to a silent failure.
    """

    options: tuple[str, ...]


_COLUMN_SPEC = _Section(
    {
        "kind": _LEAF,
        "min_levels": _LEAF,
        "max_levels": _LEAF,
        "values": _LEAF,
        "min": _LEAF,
        "max": _LEAF,
    }
)

_SCHEMA = _Section(
    {
        "version": _LEAF,
        "integrity": _Section(
            {
                "require_unique_obs_index": _BOOL,
                "require_unique_var_index": _BOOL,
                "allow_nan": _BOOL,
                "check_orientation": _BOOL,
                "allow_inf": _BOOL,
                "obs_columns": _FreeSection(_COLUMN_SPEC),
                "var_columns": _FreeSection(_COLUMN_SPEC),
            }
        ),
        "representation": _Section(
            {
                "X": _Vocabulary(REPRESENTATION_KINDS),
                "layers": _FreeSection(_Vocabulary(REPRESENTATION_KINDS)),
                "raw_counts": _Section({"max_fractional_entries": _LEAF}),
                "log_normalized": _Section(
                    {
                        "base": _LEAF,
                        "target": _LEAF,
                        "row_sum_cv_max": _LEAF,
                        "value_max": _LEAF,
                    }
                ),
                "scaled": _Section(
                    {
                        "mean_tolerance_sigmas": _LEAF,
                        "std_tolerance": _LEAF,
                        "max_zero_fraction": _LEAF,
                    }
                ),
            }
        ),
        "split": _Section(
            {
                "columns": _LEAF,
                "boolean_columns": _LEAF,
                "require_partition": _BOOL,
                "no_overlap_on": _LEAF,
                "min_groups_per_stratum": _LEAF,
            }
        ),
        "diff": _Section(
            {
                "obs_aggregated_by": _LEAF,
                "min_cell_retention": _LEAF,
                "min_gene_retention": _LEAF,
                "protected_layers": _LEAF,
                "max_density_drop": _LEAF,
            }
        ),
        "severity": _Severity(),
    }
)

#: Every key path a v1 contract may contain, for `--help`-style listings and tests.
SECTIONS: tuple[str, ...] = tuple(key for key in _SCHEMA.keys if key != "version")


@dataclasses.dataclass(frozen=True)
class Contract:
    """A loaded, validated contract."""

    version: int
    data: Mapping[str, Any]
    path: Path | None = None

    def section(self, name: str) -> Mapping[str, Any] | None:
        """The section's mapping, or `None` if the section is absent.

        `None` is what makes a check report `skipped`; an empty mapping (`integrity:` with
        nothing under it) means the section is present but declares nothing.
        """
        if name not in self.data:
            return None
        value = self.data[name]
        return {} if value is None else value

    @property
    def severity(self) -> dict[str, str]:
        """The `severity:` overrides, `{}` when absent."""
        return dict(self.section("severity") or {})


def _suggest(key: str, known: object) -> str:
    candidates = [name for name in known if isinstance(name, str)]
    matches = difflib.get_close_matches(key, candidates, n=1, cutoff=0.6)
    return f" (did you mean {matches[0]!r}?)" if matches else ""


def _join(path: str, key: str) -> str:
    return f"{path}.{key}" if path else key


def _as_mapping(value: Any, path: str) -> Mapping[str, Any]:
    if value is None:
        return {}
    if isinstance(value, Mapping):
        return value
    raise ContractError(
        f"expected a mapping at {path}, got {type(value).__name__}",
        path=path,
    )


def _validate(node: Any, value: Any, path: str) -> None:
    if isinstance(node, _Section):
        for key, child in _as_mapping(value, path).items():
            if not isinstance(key, str):
                raise ContractError(
                    f"keys must be strings, got {key!r} at {path or 'the top level'}", path=path
                )
            where = _join(path, key)
            if key not in node.keys:
                raise ContractError(
                    f"unknown key {key!r} at {where}{_suggest(key, node.keys)}",
                    path=where,
                )
            _validate(node.keys[key], child, where)
    elif isinstance(node, _FreeSection):
        for key, child in _as_mapping(value, path).items():
            _validate(node.value, child, _join(path, str(key)))
    elif isinstance(node, _Bool):
        if not isinstance(value, bool):
            raise ContractError(
                f"expected true or false at {path}, got {value!r}",
                path=path,
            )
    elif isinstance(node, _Vocabulary):
        if value is not None and value not in node.options:
            raise ContractError(
                f"unknown kind {value!r} at {path}{_suggest(str(value), node.options)}; "
                f"expected one of {', '.join(node.options)}",
                path=path,
            )
    elif isinstance(node, _Severity):
        _validate_severity(value, path)
    # _LEAF: the value is the check's business, not the loader's.


def _validate_severity(value: Any, path: str) -> None:
    for key, level in _as_mapping(value, path).items():
        where = _join(path, str(key))
        if key not in CHECK_IDS:
            raise ContractError(
                f"unknown check id {key!r} at {where}{_suggest(str(key), CHECK_IDS)}; "
                f"known ids: {', '.join(CHECK_IDS)}",
                path=where,
            )
        if not isinstance(level, str) or level not in SEVERITIES:
            raise ContractError(
                f"unknown severity {level!r} at {where}; expected one of {', '.join(SEVERITIES)}",
                path=where,
            )


def parse_contract(raw: Any, *, path: Path | None = None) -> Contract:
    """Validate an already-parsed YAML document. Raises `ContractError`."""
    if raw is not None and not isinstance(raw, Mapping):
        raise ContractError(f"the contract must be a YAML mapping, got {type(raw).__name__}")
    data = dict(raw or {})

    if "version" not in data:
        raise ContractError(
            "missing required key 'version' at the top level (expected `version: 1`)", path="version"
        )
    version = data["version"]
    if isinstance(version, bool) or version != SUPPORTED_VERSION:
        raise ContractError(
            f"unsupported contract version {version!r} at version; "
            f"scguard supports version {SUPPORTED_VERSION}",
            path="version",
        )

    _validate(_SCHEMA, data, "")
    return Contract(version=SUPPORTED_VERSION, data=data, path=path)


def load_contract(path: str | Path) -> Contract:
    """Read and validate a contract file. Raises `ContractError`."""
    target = Path(path)
    try:
        text = target.read_text(encoding="utf-8")
    except OSError as exc:
        reason = exc.strerror or str(exc)
        raise ContractError(f"cannot read contract {target}: {reason}") from exc
    except UnicodeDecodeError as exc:
        raise ContractError(f"cannot read contract {target}: it is not UTF-8 text") from exc
    try:
        # Not `safe_load`: _StrictLoader is a SafeLoader subclass that also rejects repeated keys.
        raw = yaml.load(text, Loader=_StrictLoader)
    except yaml.YAMLError as exc:
        raise ContractError(f"contract {target} is not valid YAML: {exc}") from exc
    return parse_contract(raw, path=target)
