"""scguard -- deterministic contract checks for AnnData objects.

See docs/plan.md for the v1 scope.

v1 ships no public Python API (decided 2026-12-24): this module exports `__version__`
and nothing else, and the names inside the subpackages -- their `__all__` lists included,
which mark what a module's own siblings may use -- are not a compatibility surface. Drive
the tool through the `scguard` command and read the `--json` envelope, whose
`schema_version` is the versioned contract.

The reason is that an importable API would pin the check functions' signatures and the
result records' shape while both are still moving, and the envelope already gives a
consumer everything the checks know. A later version can add one without breaking anybody;
withdrawing one could not.
"""

__version__ = "0.1.0.dev0"

__all__ = ["__version__"]
