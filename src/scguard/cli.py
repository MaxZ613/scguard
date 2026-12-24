"""`scguard` command line.

Two subcommands over the same options: `check` judges one file against a contract, `diff` judges
a step between two of them. The CLI is the only place that prints or decides a process exit code.

`diff` takes its two files in the order the caller gave them and never reorders them: `diff post
pre` is a different question with different answers, and the tool does not quietly ask the easier
one. Both are opened read-only through `open_adata`, backed where that works.
"""

from __future__ import annotations

import argparse
import contextlib
import os
import sys
import warnings
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import anndata

from scguard import __version__
from scguard.checks import run_checks
from scguard.checks.diff import run_diff_checks
from scguard.contract import ContractError, load_contract
from scguard.report import render_human, render_json
from scguard.results import EXIT_ERROR, apply_policy, build_envelope, exit_code_for


class InputError(Exception):
    """The target file could not be read. The CLI turns this into exit 2."""


#: anndata's notice when an index repeats a label, matched on its *message*, not its category.
#: A duplicated index is something scguard reports itself, as a `fail` with the labels named, so
#: the library's version of the same news is noise on a user's stderr. Matching the text keeps it
#: narrow: anything else anndata wants to say about a file still gets through.
_DUPLICATE_NAMES_NOTICE = r".*names are not unique.*"


def _read_h5ad(target: Path, **kwargs: Any) -> Any:
    """`anndata.read_h5ad` with the duplicate-name notice silenced, and nothing else."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=_DUPLICATE_NAMES_NOTICE)
        return anndata.read_h5ad(target, **kwargs)


@contextlib.contextmanager
def open_adata(path: str | Path) -> Iterator[Any]:
    """Open an `.h5ad` read-only and always close it again.

    Tried `backed="r"` first so `X` stays on disk: `check` reads indices and (from stage 2a)
    streams matrices in chunks, and nothing here ever writes -- h5py's "r" mode cannot modify
    the file. Backed mode cannot open every legal `.h5ad` (one written with `X=None`, carrying
    its data in `layers`/`obsm`, raises on the missing `X` dataset), so a failure falls back to
    a plain read rather than calling a valid file unreadable.

    Known limit, for stage 2a to decide: backed mode leaves only `X` on disk. `layers`, `obsm`,
    `obsp`, `varm` are still materialised at open time, so a real multi-GB file with a neighbour
    graph is largely read into memory for a stage that only wants `obs_names` and `var_names`.
    """
    target = Path(path)
    if not target.is_file():
        raise InputError(f"cannot read {target}: no such file")
    try:
        adata = _read_h5ad(target, backed="r")
    except Exception:  # anndata raises OSError, KeyError, ValueError ... depending on the damage
        try:
            adata = _read_h5ad(target)
        except Exception as exc:
            raise InputError(f"cannot read {target} as an .h5ad file: {exc}") from exc
    try:
        yield adata
    finally:
        handle = getattr(adata, "file", None)
        if handle is not None:
            with contextlib.suppress(Exception):
                handle.close()


def build_parser() -> argparse.ArgumentParser:
    """The argument parser. A parent parser carries the options `diff` will share."""
    parser = argparse.ArgumentParser(
        prog="scguard",
        description="Deterministic contract checks for AnnData (.h5ad) objects between pipeline steps.",
    )
    parser.add_argument("--version", action="version", version=f"scguard {__version__}")

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "--contract", required=True, metavar="SPEC.YAML", help="the YAML contract to check against"
    )
    common.add_argument(
        "--json",
        action="store_true",
        dest="as_json",
        help="emit the structured JSON envelope instead of the human summary",
    )
    common.add_argument(
        "--strict",
        action="store_true",
        help="promote every warn to fail, after severity overrides (a pinned warn is promoted too)",
    )

    subcommands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")
    check = subcommands.add_parser(
        "check",
        parents=[common],
        help="check one .h5ad against a contract",
        description="Check one .h5ad against a contract: integrity, representation and split hygiene.",
    )
    check.add_argument("path", metavar="FILE.H5AD", help="the .h5ad file to check")
    check.set_defaults(handler=_cmd_check)

    diff = subcommands.add_parser(
        "diff",
        parents=[common],
        help="compare two .h5ad files: what a pipeline step did or did not preserve",
        description=(
            "Compare two .h5ad files against a contract's `diff:` section: cell and gene "
            "retention, protected layers, density, and whether a declared aggregation "
            "conserved its counts. The two files are judged in the order given and are "
            "never reordered."
        ),
    )
    diff.add_argument("pre", metavar="PRE.H5AD", help="the .h5ad from before the step")
    diff.add_argument("post", metavar="POST.H5AD", help="the .h5ad from after the step")
    diff.set_defaults(handler=_cmd_diff)
    return parser


def _cmd_check(args: argparse.Namespace) -> int:
    contract = load_contract(args.contract)
    with open_adata(args.path) as adata:
        measured = run_checks(adata, contract)
    results = apply_policy(measured, contract.severity, strict=args.strict)
    code = exit_code_for(results)

    if args.as_json:
        output = render_json(build_envelope(args.path, results, command="check", exit_code=code))
    else:
        output = render_human(args.path, results, strict=args.strict)
    _write_out(output)
    return code


def _cmd_diff(args: argparse.Namespace) -> int:
    """`scguard diff PRE.H5AD POST.H5AD --contract spec.yaml`.

    Both files stay open together: every check is a comparison, so neither can be closed before
    the other has been read. Neither is ever written to.
    """
    contract = load_contract(args.contract)
    with open_adata(args.pre) as pre, open_adata(args.post) as post:
        measured = run_diff_checks(pre, post, contract)
    results = apply_policy(measured, contract.severity, strict=args.strict)
    code = exit_code_for(results)

    target = f"{args.pre} -> {args.post}"
    if args.as_json:
        output = render_json(build_envelope(target, results, command="diff", exit_code=code))
    else:
        output = render_human(target, results, strict=args.strict, verb="diff")
    _write_out(output)
    return code


def _write_out(text: str) -> None:
    """Write to stdout, surviving a console that cannot encode a label.

    A non-ASCII `obs_name` plus a redirected stdout is cp1252 on Windows, and the plain write
    raises `UnicodeEncodeError` -- a crash caused by nothing worse than a cell called `cell_a`
    with an alpha in it. Degrade the label instead of the run.
    """
    try:
        sys.stdout.write(text)
    except UnicodeEncodeError:
        buffer = getattr(sys.stdout, "buffer", None)
        if buffer is None:  # pragma: no cover - a captured stdout without a buffer
            sys.stdout.write(text.encode("ascii", errors="backslashreplace").decode("ascii"))
            return
        sys.stdout.flush()
        buffer.write(text.encode(sys.stdout.encoding or "utf-8", errors="backslashreplace"))
        buffer.flush()


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point. Returns the process exit code; never raises for ordinary bad input."""
    args = build_parser().parse_args(argv)
    try:
        return int(args.handler(args))
    except (ContractError, InputError) as exc:
        print(f"scguard: error: {exc}", file=sys.stderr)
        return EXIT_ERROR
    except BrokenPipeError:
        # The consumer closed the pipe (`scguard check --json | head`). Point stdout at the
        # null device so the interpreter does not print its own flush error on the way out.
        with contextlib.suppress(OSError):
            os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return EXIT_ERROR
    except Exception as exc:
        # Exit 2 is "scguard could not run". Anything escaping a check is that, not a verdict:
        # exiting 1 would be indistinguishable in CI from a file that genuinely failed, and
        # with --json it would promise an envelope that stdout does not carry.
        print(f"scguard: internal error: {type(exc).__name__}: {exc}", file=sys.stderr)
        print("scguard: this is a bug in scguard, not a verdict about the file", file=sys.stderr)
        return EXIT_ERROR


if __name__ == "__main__":
    raise SystemExit(main())
