"""scguard -- deterministic contract checks for AnnData objects.

See docs/plan.md for the v1 scope.

There is no public Python API yet: this module exports `__version__` and nothing else,
and the names inside the subpackages are not a compatibility surface. Drive the tool
through the `scguard` command and read the `--json` envelope, whose `schema_version` is
the versioned contract. Whether v1 ships an importable API is still open.
"""

__version__ = "0.1.0.dev0"

__all__ = ["__version__"]
