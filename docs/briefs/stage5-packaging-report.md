# Stage 5a report -- README examples, a sample contract, and a wheel that installs

## For the user

The front page no longer says the tool is unbuilt. It now shows three worked examples, copied
word for word from real runs: one file checked against a contract, one pipeline step compared
before and after, and the case this whole project exists for -- a per-donor summary whose totals
are all correct and whose rows are all on the wrong donor. Nothing raised, and the tool caught it
and said why.

There is now a sample contract to copy, `examples/contract.yaml`, commented line by line, with the
thresholds marked as starting points rather than advice.

The packaging held up. I built an installable package, installed it into a fresh, empty Python
outside the project, and confirmed the real program ran from there and not from the source folder.
All three help screens worked, both commands ran end to end, every source file made it in, and the
type marker was there. No packaging defects, and no settings had to change.

Tests: 977 passed, 0 failed. Style checks clean.

Three things want your judgment, listed at the end: whether the package should offer a Python
interface at all in this version, whether the machine-readable output should also appear when the
tool cannot run at all, and the stage marker in the progress file (I do not own that file).

By hand, if you want to see it: build the four small test files with the script at the end of this
report and run the three commands in the README's examples.

## Progress

Done. All six "done when" items in the brief are met.

| # | Done-when | Result |
|---|---|---|
| 1 | Wheel built, installed outside the checkout, `scguard.__file__` shown | yes, see below |
| 2 | `--help` x3 exit 0 from that venv | yes, all `0` |
| 3 | Both commands run end to end from that venv, exit codes recorded | yes, `1` / `0` / `1` / `0` |
| 4 | `examples/contract.yaml` parses, every key real | yes, exit 1 (a verdict), not 2 |
| 5 | README carries no false status claim, no invented example | yes |
| 6 | Full suite green, ruff clean | 977 passed; both ruff legs clean |

## Files changed

- `README.md` -- rewritten (was 56 lines, now 266).
- `examples/contract.yaml` -- new, 103 lines, commented.
- `pyproject.toml` -- **unchanged.** The wheel check turned up nothing that needed a metadata fix.
- `docs/briefs/stage5-packaging-report.md` -- this report.

Not touched: `src/`, `tests/`, `docs/progress.md` (not mine -- see the request below).

## The wheel check

Built from the worktree with `pip wheel --no-deps`, installed into
`<scratchpad>/wheelcheck`, a venv outside the checkout. Every command below was run with the
working directory set outside the checkout, and every import with `-I`, so the checkout's `src/`
was not importable.

**The line that proves the wheel was tested** (`python -I -c "import scguard; print(scguard.__file__)"`,
run from the scratchpad):

```
<scratchpad>\wheelcheck\Lib\site-packages\scguard\__init__.py
<scratchpad>\wheelcheck\Lib\site-packages\scguard\checks\diff.py
```

Both paths are inside the venv's `site-packages`; neither is inside the worktree. The second line
is the `checks` subpackage, which is the one a `packages.find` misconfiguration would have dropped.

| Check | Result |
|---|---|
| `scguard --help` | exit `0` |
| `scguard check --help` | exit `0` |
| `scguard diff --help` | exit `0` |
| `scguard --version` | `scguard 0.1.0.dev0`, exit `0` |
| `py.typed` installed | `True`; present as a real 0-byte file in `site-packages/scguard/` |
| `console_scripts` entry point | `scguard = scguard.cli:main`, resolves |

Wheel contents (`python -I -m zipfile -l scguard-0.1.0.dev0-py3-none-any.whl`), package files only:

```
scguard/__init__.py          scguard/checks/__init__.py
scguard/cli.py               scguard/checks/diff.py
scguard/contract.py          scguard/checks/integrity.py
scguard/matrix.py            scguard/checks/representation.py
scguard/py.typed             scguard/checks/split.py
scguard/report.py
scguard/results.py
scguard/values.py
```

That is **all 13 files** the source tree has under `src/scguard/` -- 8 top-level plus the 5-file
`checks` subpackage. Nothing is missing. `dist-info` also carries `LICENSE`, `METADATA`, `WHEEL`,
`entry_points.txt`, `top_level.txt`, `RECORD`.

End-to-end runs from that venv, against synthetic fixtures in a temp directory and
`examples/contract.yaml`:

| Run | Exit | Headline |
|---|---|---|
| `check cohort.h5ad` (donor on both sides of the split) | `1` | `1 failed, 0 warned, 10 passed, 2 skipped` |
| `diff cohort.h5ad post.h5ad` (filtering step) | `0` | `0 failed, 0 warned, 4 passed, 1 skipped` |
| `diff cohort.h5ad bulk_bad.h5ad` (rows rolled) | `1` | `1 failed, 1 warned, 2 passed, 1 skipped` |
| `diff cohort.h5ad bulk_good.h5ad` (honest sums) | `0` | `0 failed, 1 warned, 3 passed, 1 skipped` |
| `check --json` on the same cohort | `1` | envelope on stdout |
| `check` with a typo'd contract key | `2` | `scguard: error: unknown key 'log_normalised' ...` |
| `check --json` with that same typo'd key | `2` | **0 bytes on stdout**, message on stderr |

No network was needed at runtime; the only network use was `pip wheel` and `pip install`, which
`CLAUDE.md` allows for this stage.

## Which commit the pasted output came from

Worktree `stage5-packaging`, parent commit **`4b08764`** (`git merge-base --is-ancestor d59fcdf HEAD`
passed), plus this step's own uncommitted `examples/contract.yaml`. `src/` is untouched, so every
pasted verdict is the behaviour of `4b08764`'s `src/`.

**The parallel lane matters here.** A lane adding a check id to `scguard diff` will change two of
the README's three examples: both `diff` blocks print one line per registered diff check and end
with a tally line (`0 failed, 0 warned, 4 passed, 1 skipped`), so a sixth diff check changes the
tally and adds a row. The `check` example and the `--json` example are unaffected (no `diff.*`
check runs there). Re-paste recipe is at the end of this report; it is about three minutes.

## Test summary

Full suite, once, through the dashboard queue, on this worktree's own venv:

```
977 passed, 1 warning, exit 0
```

(The log holds 13 x 72 + 41 = 977 dots and no failures. The familiar `977 passed in ...s` line is
absent because `pyproject.toml`'s `addopts = "-q"` plus the brief's own `-q` makes `-qq`, which
suppresses the summary line. The queue runner's exit code was `0`.)

Lint: `ruff check .` -> `All checks passed!`; `ruff format --check .` -> `51 files already
formatted`. Both exit `0`.

The queue printed `[test-record] not recording this run: linked git worktree`, which is the
recorder behaving as designed in a worktree; nothing was written to `.mc/test-runs.jsonl`.

## Deviations from the brief

None material. Two notes:

- The brief said to run each check once. I ran `scguard check` on the cohort fixture **twice**:
  the first fixture's "donor leak" did not actually leak (every multiple of 10 is even, so the
  donor I meant to split across train and test landed entirely in train) and the check correctly
  passed. I fixed the fixture and re-ran. That is fixture iteration, not re-running a check "to be
  sure"; the brief's named checks each ran once.
- Commands were finally re-run from inside the fixture directory so the pasted headers show bare
  filenames (`cohort.h5ad`) that match the commands a reader would copy, rather than
  `readme/cohort.h5ad`. Same wheel, same venv, same verdicts.

## Decisions made

1. **`pip install .`, not `pip install -e ".[dev]"`, in the README's Install section.** The old
   line installed the dev extra and an editable copy, which is a contributor's command, not a
   user's. The README says plainly that the package is not on PyPI yet.
2. **The status line says "working, pre-release"**, names the version, says packaging is being
   finished, and says the public Python API is not settled -- so a reader is told to use the CLI
   and the `--json` envelope rather than import anything. See question 1 below.
3. **`$ echo $?` lines in the examples.** The scguard output is pasted verbatim; the `echo $?`
   line and its value are my annotation of the exit code that run really returned (recorded
   separately, because reading an exit code through a pipe reads the pipe's). The values are real.
4. **The sample contract leaves `representation.scaled` out on purpose**, so every run of it shows
   a real `SKIP` line and the README can point at what a skip means. Same for `var_columns`.
5. **`diff.obs_aggregated_by` is present but commented out** in the sample, since declaring an
   aggregation that did not happen changes the verdicts of three diff checks. The README names the
   uncommented copy `pseudobulk.yaml`.
6. **`target:` under `log_normalized` is omitted** from the sample and explained in a comment: it
   is accepted and reported but not judged on in v1, so putting it in would have added an "this
   was not used as evidence" clause to the README's output for no teaching value.
7. **No `severity:` pins are active** in the sample (`severity: {}`), with two realistic pins shown
   commented. A shipped sample that silences a check by default would be the opposite of the
   project's own rule.
8. **The JSON example is trimmed**, with `[...]` at every cut, and the README says so in the line
   above the block.

## Self-review findings

Re-read the README against the running tool, hunting for anything it claims that the tool does not
do:

- Checked the claims one at a time: 18 check ids (13 `check` + 5 `diff`, from the registry), exit
  code table (matches `results.py` and `cli.py`), `--strict` wording ("after severity overrides"),
  "never written to" (every open goes through `open_adata`, read-only), "sorted by id" (both
  renderers sort), "no envelope on exit 2" (measured: 0 bytes on stdout).
- `README.md` is `pyproject.toml`'s `readme`, so it becomes the package long description. Its
  relative links (`examples/contract.yaml`, `docs/plan.md`, `LICENSE`) resolve on GitHub but would
  not on a package index page. Listed under risks; not worth absolute URLs before the repo has a
  public home.
- The `check` example's contract is the shipped sample verbatim, so the example cannot drift from
  the sample without the sample itself changing.

## Requests (files I do not own)

- **`docs/progress.md` still reads `stage: 4 / stage4-diff / done`,** and the stage table lists
  stage 4 as `reviewing` and stage 5 as `planned`. Mine to report, not to edit. Please move the
  block to stage 5 / `stage5-packaging` and set the state when you merge this.

## For the planner -- three things that are not mine to settle

**1. Should v1 expose a public Python API at all?**
Today `src/scguard/__init__.py` exports only `__version__`, and its docstring still says "Public
API arrives with stage 1" -- which is now wrong whichever way you decide. The README currently says
the API is not settled and tells users to drive the CLI.
*Options:* (a) ship v1 CLI-only and say so permanently -- `__init__` keeps exporting `__version__`
and the stale docstring line gets corrected; (b) export a small, deliberate surface
(`load_contract`, `run_checks`, `run_diff_checks`, `CheckResult`, `Status`, `build_envelope`) and
document it; (c) leave it ambiguous.
*Recommendation:* **(a) for v1.** Everything a caller needs is already in the `--json` envelope,
which is versioned (`schema_version`) and tested; the internal signatures are not frozen and
freezing them now would cost more than it buys. One line of `src/` would change (the docstring),
which is not mine, so it is yours either way. (c) is the one option to avoid: "not settled" in a
shipped README invites someone to import the internals anyway.

**2. Should `--json` emit an envelope on exit 2?**
Measured: it does not. A bad contract prints `scguard: error: ...` on stderr and **0 bytes** on
stdout, even with `--json`. The README describes exactly that, and tells readers to branch on the
exit code before parsing.
*Options:* (a) keep it -- scguard never produced results, so there is nothing truthful to put in
`checks`; (b) emit a minimal error envelope (`schema_version`, `command`, `target`, `exit_code: 2`,
`error`, and `checks: []`).
*Recommendation:* **(a) for v1**, documented as it is now. (b) is attractive for CI consumers that
only parse stdout, but `checks: []` next to `exit_code: 2` is one careless `jq` away from reading
as "nothing failed" -- the all-green-over-nothing failure this project exists to prevent. If you do
want (b) later, it needs a `status: "error"` at the envelope's top level and a `schema_version`
bump, which makes it a stage of its own, not a tweak.

**3. Dependency changes the wheel needs:** **none.** The wheel built, installed and ran with
`anndata`, `numpy`, `scipy`, `pyyaml` only, and nothing in `pyproject.toml` needed touching.

## Risks

- **The two `diff` examples will go stale when the parallel lane lands.** Both show one line per
  registered diff check plus a tally. Re-paste recipe below.
- **Relative links in the README** break if the package is ever rendered on a package index.
- **The sample contract's thresholds will be read as recommendations** by someone who skips the
  comments. Mitigated by saying it twice (the file's header and the README).
- **`row_sum_cv_max: 0.01` is tight.** On real data a pipeline that normalised to a fixed depth
  meets it, but one that normalised by median library size will not, and the sample's comment says
  to loosen it before excusing failures rather than the other way round.

## Re-paste recipe for the planner

The fixtures are purely synthetic (`cell_0`, `gene_0`, `donor_A`), deterministic (seed 0), and
built in a temp directory. No `.h5ad` is committed.

Script, as used:
`<scratchpad>\make_readme_fixtures.py`
(scratchpad; a reboot may clear it, so the full source is below).

```
# 1. fixtures (any venv with anndata; run from outside the checkout)
python -I make_readme_fixtures.py <somewhere>/readme

# 2. contracts, in that same directory
cp examples/contract.yaml <somewhere>/readme/contract.yaml
sed 's|^  # obs_aggregated_by: donor_id|  obs_aggregated_by: donor_id|' examples/contract.yaml \
    > <somewhere>/readme/pseudobulk.yaml

# 3. the four runs, from inside <somewhere>/readme, redirecting to files (never a pipe --
#    $? after a pipe is the pipe's exit code, not scguard's)
scguard check cohort.h5ad --contract contract.yaml              > r_check.txt 2>&1; echo $?
scguard diff  cohort.h5ad post.h5ad --contract contract.yaml    > r_diff.txt  2>&1; echo $?
scguard diff  cohort.h5ad bulk_bad.h5ad  --contract pseudobulk.yaml > r_bad.txt  2>&1; echo $?
scguard diff  cohort.h5ad bulk_good.h5ad --contract pseudobulk.yaml > r_good.txt 2>&1; echo $?
```

`r_check.txt` -> the `scguard check` block; `r_diff.txt` -> the `scguard diff` block; `r_bad.txt`
-> the "bug it exists for" block; `r_good.txt` -> only the parenthesised tally sentence after it.
The `--json` block is `scguard check cohort.h5ad --contract contract.yaml --json`, trimmed.

<details>
<summary><code>make_readme_fixtures.py</code> (full source)</summary>

```python
"""Build the purely synthetic .h5ad fixtures the README's examples are run against.

Usage:  python -I make_readme_fixtures.py <output-directory>

Deterministic (fixed seed), synthetic only (cell_0, gene_0, donor_A), no real data.
Writes: cohort.h5ad, post.h5ad, bulk_good.h5ad, bulk_bad.h5ad
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

N_CELLS, N_GENES, N_DONORS = 300, 200, 10
SEED = 0


def donor_of(i: int) -> str:
    return "donor_" + chr(ord("A") + i % N_DONORS)


def raw_counts() -> np.ndarray:
    rng = np.random.default_rng(SEED)
    base = rng.poisson(0.3, size=(N_CELLS, N_GENES))
    bright = rng.binomial(1, 0.02, size=(N_CELLS, N_GENES)) * 5
    return (base + bright).astype(np.float32)


def log_cp10k(values: np.ndarray) -> np.ndarray:
    totals = values.sum(axis=1, dtype=np.float64)[:, None]
    return np.log1p(values / totals * 1e4).astype(np.float32)


def split_labels() -> list[str]:
    """train/test by donor -- except donor_A, which is in both. That is the leak."""
    labels = []
    for i in range(N_CELLS):
        donor = donor_of(i)
        if donor == "donor_A":
            labels.append("train" if (i // N_DONORS) % 2 == 0 else "test")  # the leak
        elif donor in {"donor_B", "donor_C", "donor_D"}:
            labels.append("test")
        else:
            labels.append("train")
    return labels


def build(values, *, obs_names=None, var_names=None, obs=None, layers=None):
    n_obs, n_vars = values.shape
    rows = list(obs_names) if obs_names is not None else [f"cell_{i}" for i in range(n_obs)]
    cols = list(var_names) if var_names is not None else [f"gene_{j}" for j in range(n_vars)]
    obs_df = pd.DataFrame(index=pd.Index(rows, dtype=object))
    for name, column in (obs or {}).items():
        obs_df[name] = pd.Series(list(column), index=obs_df.index)  # index= always
    adata = anndata.AnnData(
        X=sp.csr_matrix(values),
        obs=obs_df,
        var=pd.DataFrame(index=pd.Index(cols, dtype=object)),
    )
    for name, layer in (layers or {}).items():
        adata.layers[name] = sp.csr_matrix(layer)
    return adata


def write(adata, target: Path) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        adata.write_h5ad(target)
    print(f"wrote {target}  {adata.shape}")


def main() -> int:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)

    values = raw_counts()
    donors = [donor_of(i) for i in range(N_CELLS)]
    cohort = build(
        values,
        obs={"donor_id": donors, "split": split_labels()},
        layers={"counts": values, "logcounts": log_cp10k(values)},
    )
    write(cohort, out / "cohort.h5ad")

    # A filtering step: keep the first 250 cells and the 180 most-expressed genes.
    keep_genes = np.sort(np.argsort(values.sum(axis=0))[-180:])
    kept = values[:250][:, keep_genes]
    post = build(
        kept,
        obs_names=[f"cell_{i}" for i in range(250)],
        var_names=[f"gene_{j}" for j in keep_genes],
        obs={"donor_id": donors[:250], "split": split_labels()[:250]},
        layers={"counts": kept, "logcounts": log_cp10k(kept)},
    )
    write(post, out / "post.h5ad")

    # A pseudobulk step: per-donor sums. The good one puts each donor's total on that
    # donor's own row; the bad one rolls the rows by one, so every group total is right
    # and every row is wrong. Nothing raises.
    names = sorted(set(donors))
    rows = np.zeros((len(names), N_GENES), dtype=np.float32)
    for position, name in enumerate(names):
        mask = np.array([donor == name for donor in donors])
        rows[position] = values[mask].sum(axis=0)
    write(build(rows, obs_names=names, layers={"counts": rows}), out / "bulk_good.h5ad")
    rolled = np.roll(rows, 1, axis=0)
    write(build(rolled, obs_names=names, layers={"counts": rolled}), out / "bulk_bad.h5ad")

    assert np.array_equal(rows.sum(axis=0), rolled.sum(axis=0)), "the roll must preserve the grand total"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

</details>

## Blocked

Nothing.
