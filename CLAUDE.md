# scguard

A small, deterministic Python package and CLI that checks AnnData (`.h5ad`) objects for **silent pipeline bugs**
between single-cell / ML steps — the kind that do not raise, but quietly wreck a downstream model: counts that were
already log-normalised, an `X` full of `NaN`, a `layers["counts"]` overwritten in place, donors leaking across a
train/test split.

It is **not** a portal/ontology curation checker (that is `cellxgene-schema`), it makes no biological-correctness
claims, and it never auto-fixes data. It reads, judges, and reports.

Two commands:

- `scguard check <file.h5ad> --contract <spec.yaml>` — integrity, scale/representation, and split hygiene.
- `scguard diff <pre.h5ad> <post.h5ad>` — what a pipeline step did or did not preserve.

Both print a short human summary by default, emit structured `pass` / `warn` / `fail` records with `--json`, and
exit non-zero on a hard failure.

Scope, stages and design decisions: [docs/plan.md](docs/plan.md).

## Layout

```
src/scguard/        the package (src layout; import as `scguard`)
tests/              pytest suite; synthetic AnnData fixtures only, never real data
docs/plan.md        v1 plan
docs/progress.md    stage progress (Mission Control reads the `progress` block)
docs/briefs/        per-step briefs, reports and reviews
tools/              repo tooling that is not part of the package
```

## Environment

`.venv/` (git-ignored) built from **Python 3.13.17** (`pymanager install 3.13`;
`<python3.13>`). This PC's other Pythons do not work:
3.15 has no `h5py` wheel and 3.9 is end-of-life. Rebuild with
`<python3.13> -m venv .venv` then
`.venv/Scripts/python.exe -m pip install -e ".[dev]"`.

## anndata wrinkles to know (anndata 0.14.0)

- **`adata.layers` iterates `X` as the key `None`.** `list(adata.layers.keys())` on a file with one real layer
  gives `['counts', None]`. Always filter `None` out before treating keys as layer names, or you will report a
  layer that does not exist and crash on `sorted()`.
- **`anndata.__version__` is deprecated.** Use `importlib.metadata.version("anndata")`.
- **Layer key order differs between modes.** In memory you get `['counts', None]`; backed you get
  `[None, 'counts']`. Never depend on the order; filter `None` out and sort.
- **A backed matrix is not a sparse matrix.** `adata.X` in backed mode is a `_CSRDataset`, and
  `.data`, `.nnz`, `.min()`, `.sum()` and `.getnnz()` are all absent from it — only `.shape` and
  `.dtype` survive. Slicing (`X[0:5]`) materialises a real `csr_matrix`. Everything that touches a
  matrix goes through `scguard.matrix`, never straight at `X`, or it will pass in memory and break
  on the first backed file.
- **float32 counts are exact.** Integrality holds even above 2^24; it is not a precision hazard.
  Row *sums* are — accumulate them in float64.
- **There is no `_X` attribute to booby-trap.** A test that proves a check never touches the
  matrix by assigning junk to `adata._X` passes without arming anything: `hasattr(adata, "_X")` is
  `False`, and `adata._X = "boobytrap"` leaves `adata.X` returning the real array. Use a stand-in
  object whose `X` property raises.
- **Fixture hazard: always pass `index=` when building an `obs` column.** A bare
  `pd.Series([...])` dropped into a `DataFrame` with string row labels aligns against its own
  `RangeIndex`, fills the column with `NaN`, and then fails on write with a misleading error about
  converting non-string objects to strings.

## Running the tests

Targeted runs — directly:

```
.venv/Scripts/python.exe -m pytest tests/test_integrity.py -q
```

Full suite — through the dashboard's test queue, so it waits for free cores (one Bash call of its own):

```
cd "<this checkout>" && "<the dashboard's python>" "<the dashboard's test queue>" run --cores 2 -- .venv/Scripts/python.exe -m pytest tests -q > "<scratchpad>/pytest.log" 2>&1
```

Replace `<this checkout>` with the absolute path of the checkout you are in — in a worktree that is
your worktree, not the path above; and `<scratchpad>` with your own scratchpad directory. Keep the
rest of the line character for character, or the machine-wide guard will stop and ask.

Every pytest run appends two lines to `.mc/test-runs.jsonl` (git-ignored, local only) via
`tools/test_record_pytest.py`, loaded from the root `conftest.py`. `MC_TEST_RECORD=0` turns recording off for a run.
Recording never fails a run.

### The pinned-library leg

CI resolves materially different dependency sets per Python version (scipy 1.18 and pandas 3 ship no
cp311 wheel), so a suite that is green here can fail on 3.11. Before a merge to `main`, run the suite
once more against CI's older set, in a throwaway venv built outside the checkout:

```
<python3.13> -m venv <scratch>/pinned
<scratch>/pinned/Scripts/python.exe -m pip install -q "pandas==2.3.3" "anndata==0.12.19" "scipy==1.17.1"
<scratch>/pinned/Scripts/python.exe -m pip install -q -e .
```

It is a 3.13 interpreter holding 3.11's library versions, so it covers the library differences but not
the interpreter's own; the real 3.11 leg is CI's job. Keep it outside the checkout so it is never
mistaken for `.venv`.

## House rules

- **When a step starts, moves to review, finishes or is blocked, update the block in `docs/progress.md`.**
- **Tests use purely synthetic AnnData only** (`cell_0`, `gene_0`, `donor_A`, …), built in temp dirs. Never open real
  or personal data, and never commit `.h5ad` files.
- **Deterministic:** no randomness without a fixed seed, no network, no wall-clock-dependent output. The same file and
  contract always give the same verdict and the same exit code.
- **Checks never mutate the input.** Open `.h5ad` read-only (backed where it helps); never write to the file.
- **Minimal dependencies:** `anndata`, `numpy`, `scipy`, `pyyaml` at runtime, `pytest` for tests. Ask before adding
  any other.
- **Every check is one named, independently testable unit** returning a result record — no check does its own
  printing or `sys.exit`.
- **Check ids are a compatibility surface:** append-only, never renamed. Users pin `severity:`
  entries and CI filters to them.
- **A missing contract section is `skipped`, never `pass`,** and an unknown contract key is an
  error. A check that never ran must never read as green.
- **Lint before reporting:** `.venv/Scripts/python.exe -m ruff check . && .venv/Scripts/python.exe -m ruff format --check .`
  CI runs both on Python 3.11, 3.12 and 3.13.
- **Deterministic:** no randomness without a fixed seed, no network *at runtime*, no
  wall-clock-dependent output. (Installing into a clean venv in stage 5 may use the network.)
- Don't write to `pipeline.log` in this repo for now.
