# scguard — v1 plan

*Written 2026-12-23. Scope is tentative; stages may be merged or re-cut as we learn.*

## The problem

Between single-cell pipeline steps, the failures that hurt most are the ones that don't raise. A matrix is handed on
already log-normalised and gets log-normalised again. `layers["counts"]` is overwritten in place by a normalisation
step, so the raw counts are gone and nothing says so. A `NaN` from a divide-by-zero in a constant gene quietly turns
into a `NaN` loss. Donors appear in both train and test, so the reported accuracy is wrong by a lot and looks great.

scguard is a gate you put **between** steps: it reads an `.h5ad`, compares it against a written contract, and says
`pass` / `warn` / `fail` per check with a non-zero exit code on hard failures, so it can sit in a Makefile, a
Snakemake rule or CI.

## Shape of the thing

```
src/scguard/
  results.py     CheckResult, Report, severities, exit-code policy
  contract.py    load + validate the YAML contract into a typed object
  matrix.py      sparse/dense-safe helpers: min, max, nnz, integer-likeness, per-feature mean
  checks/
    integrity.py
    representation.py
    split.py
    diff.py
  report.py      human summary and --json rendering
  cli.py         argparse entry point: `check` and `diff`
```

Decisions taken up front:

- **Every check is a pure function** `(adata, contract) -> list[CheckResult]`. No printing, no `sys.exit`, no mutation
  of the input. That is what makes them testable one at a time.
- **One result record:** `id` (stable, e.g. `integrity.obs_index_unique`), `status` (`pass` / `warn` / `fail`),
  `message` (one human line), and `details` (a small JSON-safe dict of the numbers behind the verdict). The exit code
  comes from the report, not from any check.
- **Exit codes:** `0` no failures, `1` at least one `fail`, `2` scguard itself could not run (bad contract, unreadable
  file). `--strict` promotes `warn` to `fail`.
- **Thresholds live in the contract, not in the code.** Every heuristic has a named, documented default that a
  contract can override, so a verdict is always explainable and reproducible.
- **Sparse-safe and memory-light:** work on `.data` of a sparse matrix, never densify an `X`; read `.h5ad` in backed
  mode where a check allows it. Large-file behaviour is a correctness requirement, not an optimisation.
- **Deterministic:** no randomness, no network, no wall-clock in output. Same file + same contract = same verdict.
- **Stdlib `argparse`**, no CLI framework.

## The contract (sketch — stage 1 settles it)

```yaml
version: 1

integrity:
  require_unique_obs_index: true
  require_unique_var_index: true
  allow_nan: false            # in X and in every declared layer
  allow_inf: false
  obs_required_columns: [donor_id, batch, split]
  var_required_columns: [gene_symbol]
  obs_dtypes: { donor_id: category, n_genes: int }

representation:
  X: raw_counts               # raw_counts | log_normalized | scaled
  layers:
    logcounts: log_normalized
  log_normalized_max: 50      # fail above this; a log1p(CP10K) matrix tops out ~12
  integer_tolerance: 0.0      # raw_counts: |x - round(x)| must not exceed this
  scaled_mean_tolerance: 0.1  # scaled: |mean| per feature
  warn_constant_features: true

split:
  column: split
  expected_values: [train, val, test]
  no_overlap_on: [donor_id, batch]
  min_groups_per_stratum: 2   # warn when a split has only one donor/batch
```

Open: whether to also accept splits expressed as boolean columns (`is_train`, `is_test`) instead of one categorical
column. Leaning yes, as a second accepted form in stage 3, because both are common in the wild.

## Stages

Each stage is one brief in `docs/briefs/`, built in its own worktree, reviewed by a fresh reviewer, then merged by the
planner. Tests use purely synthetic AnnData (`cell_0`, `gene_0`, `donor_A`) built in temp dirs — both a passing case
and a targeted failure case for every check.

| Stage | What lands | Done when |
|---|---|---|
| 1 | `results.py`, `contract.py`, `report.py`, `cli.py`; `scguard check` runs end to end with zero checks registered and the right exit codes; `--json` shape fixed | contract round-trips, bad contract exits 2, `--json` validates against the documented shape |
| 2 | `integrity.py` and `representation.py` + `matrix.py` | every check has a pass test and a targeted failure test; sparse and dense both covered; a 3-way scale confusion matrix (raw / log / scaled data against each declared kind) |
| 3 | `split.py` | donor leakage across train/test is caught; degenerate and single-group strata warn; missing split column fails |
| 4 | `scguard diff` | ID retention bounds, protected layers, non-zero-count drop; pre/post fixtures for each |
| 5 | `README.md` with real CLI transcripts, `examples/contract.yaml`, packaging check | `pip install -e .` then `scguard --help` works from a clean venv; full suite green |

## Deliberately out of scope for v1

Portal/ontology curation schemas, biological-correctness checks, plots or HTML reports, a plugin framework, and any
form of auto-fixing data. If a check cannot be stated as a number against a threshold in the contract, it is not a v1
check.

## Risks

- **Scale heuristics are heuristics.** A log-normalised matrix with an odd normalisation target can look `scaled`.
  Mitigation: the thresholds are named and overridable, and `warn` exists precisely for "this looks wrong but I am
  not certain".
- **Integer-likeness on float32.** Counts stored as `float32` above 2^24 are not exactly integral. Mitigation: the
  tolerance is a contract knob and the check reports the worst offender's value.
- **`adata.layers` yields `None` for `X`** (anndata 0.14.0), so any loop over declared layers must filter it out.
  Confirmed by hand on 2026-12-23. A test asserts the filtering, because this is exactly the silent bug scguard
  exists to catch.
- **`anndata` version drift** across the `.h5ad` files people actually have. Mitigation: pin a floor, open read-only,
  and test against the oldest supported version before v1 is called done.
