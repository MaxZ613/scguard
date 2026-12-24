# scguard v1 plan

Revised 2026-12-23 after a methodology audit (two fresh reviewers plus measurements; see
"What the audit changed" at the end).

## The problem

Between two steps of a single-cell / ML pipeline, data breaks in ways that do not raise:

- counts that were already log-normalised get normalised again;
- `X` fills with `NaN` after a divide-by-zero on a constant gene;
- `layers["counts"]` is overwritten in place by a transform meant to write elsewhere;
- a donor appears in both the train and the test split.

Every one of these trains a model that looks fine and is wrong. `scguard` is a gate you can put
between steps: it reads an `.h5ad`, judges it against a written contract, and reports.

It is not a curation checker (`cellxgene-schema` does that), makes no biological-correctness
claims, and never modifies data.

## Modules

```
src/scguard/
  results.py        CheckResult, Status, severity resolution, the JSON envelope
  contract.py       load + validate the YAML contract (strict: unknown keys are an error)
  matrix.py         one chunked read interface over every matrix anndata hands back
  checks/
    integrity.py    shape, indices, dtypes, NaN/Inf
    representation.py  raw_counts / log_normalized / scaled
    split.py        split columns, group overlap, strata
    diff.py         pre/post comparison
  report.py         human summary and --json
  cli.py            argparse: `check` and `diff`
```

## Decisions

**Checks are pure.** Every check is `(adata, contract) -> list[CheckResult]`. No printing, no
`sys.exit`, no mutation of the input. One named, independently testable unit each.

**`CheckResult`** carries `id`, `status`, `message`, `details`. Ids are a compatibility surface:
**append-only, never renamed**, because users pin severities and CI filters to them.

**Four statuses: `pass`, `warn`, `fail`, `skipped`.** The fourth matters more than it looks. A
check whose contract section is absent reports `skipped` — never `pass`. Reporting `pass` for a
check that never ran is the exact failure this tool exists to prevent, and a three-status model
cannot avoid it. The summary prints skipped counts, so "all green" always means "all green and
nothing silently sat out".

**The contract is strict.** An unknown key is an error (exit 2), not a warning. A contract is
hand-written YAML; `log_normalised_max` next to `log_normalized_max` would otherwise read as
all-green, and the user would never know a check was off.

**Severity is per check id.** Thresholds alone cannot express "a constant gene is fatal here, and
noise there". Any check's default status can be overridden:

```yaml
severity:
  representation.x_kind: fail        # default fail
  integrity.var_index_unique: warn   # we know about the duplicates, don't block the pipeline
```
Only `fail`/`warn`/`skip` are accepted, and only for ids that exist (a typo is an error, per above).

**Exit codes.** `0` all checks pass or warn; `1` at least one `fail`; `2` scguard could not run
(unreadable file, invalid contract). `--strict` promotes every `warn` to `fail`.

**Deterministic.** Results are sorted by check id before output, never by iteration order. No
randomness, no wall-clock in output, no network at runtime. Same file + same contract = same
verdict and same exit code, always.

**Never densify.** `matrix.py` is the single read interface over everything anndata returns:
in-memory `ndarray`, `csr_matrix`/`csc_matrix`, backed-mode `_CSRDataset`, raw `h5py.Dataset`. It
yields row chunks and offers `min`, `max`, `nonfinite_count`, `count_nonzero`, `row_sums`,
`column_moments`. Backed matrices expose almost none of the in-memory API (verified: on a backed
`_CSRDataset`, `.data`, `.nnz`, `.min()`, `.sum()` and `.getnnz()` are all absent; only `.shape`
and `.dtype` survive), so every check must go through this adapter or it will work in memory and
break on the first large file. It lands in stage 2a, before any check needs it.

## The contract

```yaml
version: 1

integrity:
  require_unique_obs_index: true
  require_unique_var_index: true
  allow_nan: false            # in X and in every declared layer
  allow_inf: false
  obs_columns:
    donor_id:   { kind: categorical, min_levels: 2 }
    batch:      { kind: categorical }
    split:      { kind: categorical, values: [train, val, test] }
    n_genes:    { kind: integer, min: 0 }
  var_columns:
    gene_symbol: { kind: text }

representation:
  X: raw_counts               # raw_counts | log_normalized | scaled
  layers:
    logcounts: log_normalized
  raw_counts:
    max_fractional_entries: 0.0   # fraction of entries with |x - round(x)| > 0
  log_normalized:
    row_sum_cv_max: 0.01      # primary test; see below
    value_max: 50             # sanity bound only
  scaled:
    mean_tolerance_sigmas: 3  # |mean| < k / sqrt(n_cells)
    std_tolerance: 0.2        # |std - 1|
    max_zero_fraction: 0.01   # fraction of all-zero features

split:
  columns: [split]            # one categorical column ...
  # boolean_columns: [is_train, is_test]   # ... or indicator columns
  require_partition: true     # every cell in exactly one fold
  no_overlap_on: [donor_id, batch]
  min_groups_per_stratum: 2

diff:
  min_cell_retention: 0.5
  min_gene_retention: 0.1
  protected_layers: [counts]
  max_density_drop: 0.2

severity: {}
```

`obs_columns` replaces the old `obs_dtypes`. Declaring a pandas dtype turned out to be useless:
writing an `.h5ad` and reading it back coerces every string-ish column to `category`
(verified — `object`, `str`, `string` and `category` all come back `category`), so
`donor_id: str` can never pass and `donor_id: category` is near-tautological. The semantic
vocabulary (`categorical`, `integer`, `numeric`, `boolean`, `text`) says what the column means and
survives the round trip.

### How `log_normalized` is actually detected

The plan originally compared the maximum value against a bound. Measured, that bound does not
separate the cases it exists for. On the same synthetic matrix:

| matrix | max |
|---|---|
| raw counts | 7.00 |
| `log1p(CP10K)` | 4.31 |
| **`log1p` applied twice** | **1.67** |

With `value_max: 50`, all three pass. The headline bug in the problem statement above — counts
log-normalised twice — is invisible to it.

What does separate them: log-normalised data has (almost exactly) constant row sums by
construction, so `expm1(X)` summed per row has a coefficient of variation near zero.

| matrix | CV of `expm1` row sums |
|---|---|
| raw counts | 0.0742 |
| `log1p(CP10K)` | **0.000000** |
| `log1p` twice | 0.0185 |

This self-calibrates: it reads the normalisation target (10 000, 1e6, whatever) out of the file
instead of comparing against a guess. `value_max` stays as a cheap sanity bound, not the test.

**Known limit, to be documented not hidden:** HVG selection destroys the constancy. Subsetting the
same log-normalised matrix from 2000 genes to 200 moves the CV from `0.000000` to `0.0943` — above
the threshold, so a legitimately subset matrix reports as not-log-normalised. Cell subsetting is
harmless (CV stays `0.000000`). So the check reports `warn`, with the measured CV and the inferred
target in `details`, rather than `fail`, and the message names gene subsetting as the likely
innocent cause. A user who knows their matrix is whole can pin it to `fail` via `severity`.

## Stages

| # | What | Done when |
|---|---|---|
| 1 | `results.py`, `contract.py`, `report.py`, `cli.py`, severity resolution, **one real check** | `scguard check` runs end to end on a synthetic file, both output modes, all four statuses reachable, exit codes right |
| 2a | `matrix.py` + `checks/integrity.py` | every integrity check passes and fails on targeted fixtures, in memory and backed |
| 2b | `checks/representation.py` | raw / log / scaled / double-logged / HVG-subset fixtures each land on the documented verdict |
| 3 | `checks/split.py` | categorical and boolean split forms, partition, donor overlap, single-group strata |
| 4 | `checks/diff.py` + the `diff` CLI | retention, protected layers, density; `--contract` honoured |
| 5 | README examples, sample contract, packaging | `pip install` from a built wheel into a clean offline venv, `scguard --help` works |

Stage 1 builds one real check (not a stub) so the result model, severity resolution and the JSON
envelope are designed against a real payload instead of a placeholder.

The JSON envelope is versioned from the start:

```json
{"schema_version": 1, "tool_version": "0.1.0.dev0", "target": "...", "counts": {"pass": 9, "warn": 1, "fail": 0, "skipped": 2}, "exit_code": 0, "checks": [...]}
```

## `diff`: density, not `nnz`

Comparing absolute non-zero counts flags every legitimate subset. HVG selection on a measured
fixture took non-zeros from 258 848 to 25 756 — a 90% drop — while **density over the retained
cell x gene intersection stayed at 0.2576**. So `diff` compares density over the intersection of
retained ids, not raw `nnz`, and uses `count_nonzero()` rather than `.nnz`: `.nnz` counts *stored*
values, which includes explicit zeros, so a step that writes zeros in place looks like it changed
nothing (verified: stored 2, actually non-zero 1).

`diff` takes `--contract` too, reading the `diff:` section, so its bounds are written down with
everything else rather than passed as flags.

## Out of scope for v1

Portal/ontology curation schemas; biological correctness; plots and HTML reports; a plugin
framework; auto-fixing anything; writing to the input file.

## Threshold calibration status

Every numeric default above is **uncalibrated** and documented as such in the README. That is
acceptable because the checks are structural, not biological: the CV test self-calibrates, the
scaled tolerance is derived (the SD of a mean of n z-scores is 1/sqrt(n)), and the integrality check
reports a fraction rather than enforcing a guessed tolerance. Known gap: pipelines that
legitimately emit fractional counts (alevin/kallisto EM, SoupX, decontX, CellBender) would fail a
`raw_counts` declaration, which is why `max_fractional_entries` is a fraction the user can raise.

What real data would buy, when it is available: confirmation that the three representation kinds
cover what is actually produced (Pearson residuals and SCTransform output are negative-valued and
fit none of them), that `obs` is shaped as assumed, and one end-to-end run on a real file.

## Risks

- **anndata iterates `X` as the layer key `None`.** `list(adata.layers.keys())` returns
  `['counts', None]` in memory and `[None, 'counts']` backed — the order differs too, so anything
  that depends on it is non-deterministic across modes. Filter `None` and sort.
- **Backed matrices have almost no API** (above). Mitigated by `matrix.py` landing first.
- **float32 counts are exact**, contrary to an earlier note here: residuals above 2^24 measured
  as `0.0`. Integrality is not a float-precision hazard. Large *sums* still are — row sums
  accumulate in float64.
- **The CV test misfires on gene-subset data** (above). Reported as `warn` with the numbers shown.
- **Fixture hazard:** building an `obs` column as an index-less `pd.Series` inside a `DataFrame`
  with string row labels silently aligns against a `RangeIndex` and fills the column with `NaN`;
  writing it then raises an unrelated-looking error about converting objects to strings. Always
  build fixture columns with an explicit `index=`.
