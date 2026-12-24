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

## Running the tests

Targeted runs — directly:

```
<python3.15> -m pytest tests/test_integrity.py -q
```

Full suite — through the dashboard's test queue, so it waits for free cores (one Bash call of its own):

```
cd "<the main checkout>" && "<the dashboard's python>" "<the dashboard's test queue>" run --cores 2 -- <python3.15> -m pytest tests -q > "<scratchpad>/pytest.log" 2>&1
```

Every pytest run appends two lines to `.mc/test-runs.jsonl` (git-ignored, local only) via
`tools/test_record_pytest.py`, loaded from the root `conftest.py`. `MC_TEST_RECORD=0` turns recording off for a run.
Recording never fails a run.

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
- Don't write to `pipeline.log` in this repo for now.
