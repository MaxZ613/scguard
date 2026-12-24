# scguard

[![tests](https://github.com/MaxZ613/scguard/actions/workflows/tests.yml/badge.svg)](https://github.com/MaxZ613/scguard/actions/workflows/tests.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)](https://www.python.org/downloads/)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-green)](LICENSE)

Deterministic contract checks for AnnData (`.h5ad`) objects, for the gaps **between** single-cell / ML
pipeline steps.

`scguard` looks for the bugs that do not raise: counts that were already log-normalised and got
normalised again, an `X` full of `NaN`, a `layers["counts"]` quietly overwritten in place, donors
leaking across a train/test split, a pseudobulk whose group totals are right and whose rows are
wrong. It reads, judges and reports. It never modifies your data.

It is **not** a portal or ontology curation checker — that is
[`cellxgene-schema`](https://github.com/chanzuckerberg/single-cell-curation) — and it makes no
biological-correctness claims.

> **Status: v1 scope complete, pre-release (`0.1.0.dev0`), not yet on PyPI.** Both commands are
> built and carry 19 checks between them, under a synthetic test suite that runs on every push
> against Python 3.11, 3.12 and 3.13.
>
> **v1 ships no public Python API.** `import scguard` gives you a version number and nothing else;
> the names inside the package are not a compatibility surface. Drive the tool through the
> `scguard` command and read the `--json` envelope, whose `schema_version` is the part that is
> versioned. Check ids are append-only and never renamed, so pinning one in CI is safe.
> [docs/plan.md](docs/plan.md) has the v1 scope and the reasoning behind each decision.

## Install

Not on PyPI yet. From a clone:

```
pip install .
```

That gives you the `scguard` command. Python 3.11 or newer; the only runtime dependencies are
`anndata`, `numpy`, `scipy` and `pyyaml`.

## Use

```
scguard check data.h5ad --contract contract.yaml
scguard diff pre.h5ad post.h5ad --contract contract.yaml
```

Both print a short human summary by default, emit structured `pass` / `warn` / `fail` / `skipped`
records with `--json`, and exit non-zero on a hard failure, so they can gate a pipeline.

### `scguard check` — one file against a contract

Integrity, representation and split hygiene. Here it is on a 300-cell cohort whose train/test
split was made by shuffling cells, so one donor ended up on both sides — the metric-inflating bug
the tool was pitched on:

```
$ scguard check cohort.h5ad --contract contract.yaml
scguard check cohort.h5ad

  PASS  integrity.no_nonfinite           found 0 NaN, 0 +Inf, 0 -Inf; examined X, layers['logcounts']; not examined (undeclared): layers['counts']
  PASS  integrity.obs_columns_declared   all 2 declared obs column(s) fit their spec
  PASS  integrity.obs_index_unique       obs index is unique across 300 rows
  PASS  integrity.orientation_plausible  stored cells x genes: obs (300 of 300 `cell_`/`barcode_`-prefixed) reads as cells, var (200 of 200 `gene_`/`feature_`-prefixed) as genes; shape is 300 x 200, which was not used as evidence
  PASS  integrity.shape_nonempty         shape is 300 x 200; neither axis is empty
  SKIP  integrity.var_columns_declared   `integrity.var_columns` is not declared in the contract
  PASS  integrity.var_index_unique       var index is unique across 200 columns
  PASS  representation.log_normalized    layers['logcounts']: row sums are per-cell constant: CV 0.000000 within `row_sum_cv_max` 0.01 (base e (inferred), recovered depth 10,000)
  PASS  representation.raw_counts        X: 60000 entries are whole and non-negative (min 0)
  SKIP  representation.scaled            no target in the contract is declared `scaled`
  FAIL  split.no_overlap                 group(s) appear on more than one side of the split: 'donor_A' in `donor_id` appear(s) in more than one split (test, train) -- split on `donor_id` before splitting on cells, so a group's cells land in one split only
  PASS  split.partition                  every cell is in exactly one split -- 300 of 300 cell(s) in 2 split(s): test 105, train 195
  PASS  split.stratum_coverage           every one of 2 stratum/strata (1 group column(s) x 2 split(s)) has at least 2 distinct group(s)

  1 failed, 0 warned, 10 passed, 2 skipped
  a skipped check did not run; it is not a pass
$ echo $?
1
```

Two things to read off that output. The failure names the donor and says what to do about it. And
the two `SKIP` lines are checks that **did not run**, because the contract said nothing about a
`scaled` matrix or about `var` columns — a skipped check is never counted as a pass, and the
summary says so on its own line.

### `scguard diff` — what a step did to the data

The same contract's `diff:` section, over a filtering step that kept 250 of 300 cells and 180 of
200 genes:

```
$ scguard diff cohort.h5ad post.h5ad --contract contract.yaml
scguard diff cohort.h5ad -> post.h5ad

  PASS  diff.cell_retention         cell retention 0.8333 (250 of 300 pre.obs_names) is at or above `diff.min_cell_retention` 0.5000
  SKIP  diff.counts_conserved       `diff.obs_aggregated_by` is not declared in the contract
  PASS  diff.density                density 0.2782 -> 0.2782 (+0.0000) over the 250 x 180 intersection of retained ids, within `diff.max_density_drop` 0.2000
  PASS  diff.gene_retention         gene retention 0.9000 (180 of 200 pre.var_names) is at or above `diff.min_gene_retention` 0.1000
  PASS  diff.orientation_plausible  both files read as stored cells x genes, so every axis the other checks measure is the axis they name; `--json` carries the per-axis evidence
  PASS  diff.protected_layers       1 protected layer(s) unchanged in value: counts

  0 failed, 0 warned, 5 passed, 1 skipped
  a skipped check did not run; it is not a pass
$ echo $?
0
```

The two files are judged in the order you give them; `diff post pre` is a different question and
scguard does not quietly ask the easier one.

### The bug it exists for

A pseudobulk step sums each donor's cells into one row. Suppose the sums are computed in one
order and the row labels written in another: every donor's total vector is present and correct,
the grand total over all donors is exactly right, the file is well-formed, nothing raises — and
every row belongs to the wrong donor. Downstream, that is a silently mislabelled dataset.

With `diff.obs_aggregated_by: donor_id` declared in the contract (one commented-out line in
[`examples/contract.yaml`](examples/contract.yaml) -- that contract with the line uncommented is
`pseudobulk.yaml` below), `diff.counts_conserved` compares each group's
per-gene totals in `pre` against **that group's own row** in `post`. It is exact and needs no
threshold:

```
$ scguard diff cohort.h5ad bulk_bad.h5ad --contract pseudobulk.yaml
scguard diff cohort.h5ad -> bulk_bad.h5ad

  PASS  diff.cell_retention         cell retention 1.0000 (10 of 10 levels of pre.obs['donor_id']) is at or above `diff.min_cell_retention` 0.5000
  FAIL  diff.counts_conserved       1 of 1 protected layer(s) did not conserve counts across the declared aggregation (300 of 300 pre cell(s) summed into 10 group(s) by 'donor_id' over 200 shared gene(s)): 'counts' did not conserve its group totals; in 'counts' 10 of 10 group(s) ('donor_A', 'donor_B', 'donor_C', 'donor_D', 'donor_E' (+5 more)) hold a total that pre's cells do not sum to, over 200 of 200 gene(s), largest relative difference 9.090909e-01 -- every gene's total over all 10 group(s) together is unchanged while 10 group(s) hold the wrong total, so the counts reached post under the wrong group label -- which is what a pseudobulk whose rows were summed in one order and labelled in another looks like
  WARN  diff.density                density 0.2739 -> 1.0000 (+0.7261) over each file's own shape (aggregation declared): a rise of 0.7261 is past `diff.max_density_drop` 0.2000, which is a one-sided bound -- expected of an aggregating sum, suspicious of anything else
  PASS  diff.gene_retention         gene retention 1.0000 (200 of 200 pre.var_names) is at or above `diff.min_gene_retention` 0.1000
  PASS  diff.orientation_plausible  both files read as stored cells x genes, so every axis the other checks measure is the axis they name; `--json` carries the per-axis evidence
  SKIP  diff.protected_layers       no cell is shared between the two files, as the declared aggregation implies, so layer 'counts' holds no pair of values to compare

  1 failed, 1 warned, 3 passed, 1 skipped
  a skipped check did not run; it is not a pass
$ echo $?
1
```

The verdict does not just say "different"; it says the grand total is unchanged while every group
holds the wrong one, which is the signature of rows summed in one order and labelled in another.
The honest version of the same step passes the check on the same contract (`0 failed, 1 warned,
4 passed, 1 skipped` — the warn is the density rise, which an aggregating sum is expected to
produce).

### When it cannot tell which axis is which

Every verdict above about "cells" or "genes" rests on one assumption: that each file is stored
cells x genes. `anndata` does not enforce that, and writes a genes-by-cells file without
complaint. So `diff` establishes it first, and the three checks whose claim names an axis stand
down when it does not hold — they report the number they measured, as a warn, with the name
withdrawn:

```
scguard diff cohort_T.h5ad -> post_T.h5ad

  WARN  diff.cell_retention         cell retention 0.9000 (180 of 200 pre.obs_names) is at or above `diff.min_cell_retention` 0.5000, but neither file reads as stored cells x genes, so this was measured over `obs` with nothing establishing that `obs` holds cells: read it as a statement about whatever `obs` carries until `diff.orientation_plausible` in this same run comes back `pass`
  PASS  diff.density                density 0.2782 -> 0.2782 (+0.0000) over the 180 x 250 intersection of retained ids, within `diff.max_density_drop` 0.2000
  WARN  diff.gene_retention         gene retention 0.8333 (250 of 300 pre.var_names) is at or above `diff.min_gene_retention` 0.1000, but [...]
  FAIL  diff.orientation_plausible  neither file reads as stored cells x genes, so any verdict in this run about the cell axis is about the gene axis and the other way round: pre is stored genes x cells [...]
  PASS  diff.protected_layers       1 protected layer(s) unchanged in value: counts

  1 failed, 2 warned, 2 passed, 1 skipped
```

Those two passes are not an oversight. `diff.density` and `diff.protected_layers` intersect both
axes and compare the same entries whichever way round a file is stored — measured, not assumed:
`0.2782 -> 0.2782` either way. Their greens are true here, so warning them would be a false claim
in the other direction. The `warn` carries `details["reason"] == "orientation_unestablished"`, so
a consumer can branch on it without reading prose.

**The case to know about:** a pair whose labels say nothing either way — no recognisable barcodes
or gene identifiers on either axis — is a warn, not a failure, because no evidence is not evidence
of fault. Such a run ends `0 failed, 3 warned` and **exit 0**, with every axis-named number in it
resting on nothing. Ordinary files are fine: 10x barcodes and gene symbols read correctly. But if
you gate CI on the exit code alone and your identifiers are unusual, use `--strict`, or read
`counts.warn` from `--json`.

## `--json`

`--json` replaces the human summary with one envelope on stdout. The run below is the same one as
above; `[...]` marks where records and `details` keys were cut to keep it readable. The real `details`
objects carry every number the message quotes:

```
$ scguard check cohort.h5ad --contract contract.yaml --json
{
  "schema_version": 2,
  "tool_version": "0.1.0.dev0",
  "command": "check",
  "target": "cohort.h5ad",
  "counts": {
    "pass": 10,
    "warn": 0,
    "fail": 1,
    "skipped": 2
  },
  "exit_code": 1,
  "checks": [
    [...]
    {
      "id": "split.no_overlap",
      "status": "fail",
      "message": "group(s) appear on more than one side of the split: 'donor_A' in `donor_id` appear(s) in more than one split (test, train) -- split on `donor_id` before splitting on cells, so a group's cells land in one split only",
      "details": {
        [...]
        "n_cells": 300,
        [...]
        "no_overlap_on": [
          "donor_id"
        ],
        [...]
        "n_overlapping_groups": 1,
        "overlaps": [
          {
            "group": "donor_A",
            "splits": [
              "test",
              "train"
            ],
            "n_cells": 30,
            "column": "donor_id"
          }
        ],
        [...]
      }
    }
    [...]
  ]
}
```

- `schema_version` — the envelope's own shape. Bumped whenever a key is added or changed.
- `tool_version` — the scguard that produced it.
- `command` — `check` or `diff`, so a stored envelope says what was measured rather than leaving
  you to infer it from the ids.
- `target` — the file, or `pre -> post` for a diff.
- `counts` — all four statuses, zeros included, `skipped` always separate from `pass`.
- `exit_code` — the process exit code, in the document.
- `checks` — one record per check, sorted by `id`: `id`, `status`, `message`, and a `details`
  object holding what was measured. Records are always sorted by id, so two runs over the same
  file and contract produce byte-identical output.

There is **no envelope on exit 2**: a contract that could not be loaded produces a message on
stderr and nothing on stdout, because scguard never got far enough to have results. Branch on the
exit code first, parse second.

## Exit codes

| code | meaning |
| ---- | ------- |
| `0`  | nothing failed (warns and skips may still be present) |
| `1`  | at least one check failed |
| `2`  | scguard could not run: bad contract, unreadable file, or a bug in scguard |

Gating CI is just letting the exit code through — `scguard check data.h5ad --contract contract.yaml`
as a build step fails the job on `1` or `2`. Add `--strict` to promote every warn to a failure as
well. One warn worth promoting deliberately: a pair whose axes cannot be read
keeps exit 0 while three checks stand down — see [When it cannot tell which axis is
which](#when-it-cannot-tell-which-axis-is-which).

## Contract

Every threshold lives in the contract, never in the code. Start from
[`examples/contract.yaml`](examples/contract.yaml), which is commented key by key.

A check whose section is absent reports `skipped`, never `pass`. An unknown key is an error
(exit 2), and so is a duplicated key or an unrecognised representation kind:

```
$ scguard check cohort.h5ad --contract bad-contract.yaml
scguard: error: unknown key 'log_normalised' at integrity.log_normalised
$ echo $?
2
```

That is deliberate. `log_normalised` beside `log_normalized` would otherwise leave a check
switched off while the run exits 0 — the all-green report over an unexamined file is the exact
failure this tool exists to prevent.

### Severity overrides

Where your pipeline has a known, accepted exception, pin the check instead of deleting the
section:

```yaml
severity:
  integrity.orientation_plausible: warn
  diff.density: skip
```

Check ids are a compatibility surface: **append-only, never renamed**, so a pin keeps working
across versions. An id scguard does not know is an error, so a pin left behind by a retired check
cannot sit there doing nothing.

## What scguard is not

- **Not a curation schema checker.** It does not validate ontology terms, required portal fields
  or metadata conventions. Use [`cellxgene-schema`](https://github.com/chanzuckerberg/single-cell-curation)
  for that.
- **Not a judge of biology.** No claim about cell types, markers, doublets or batch effects. Every
  verdict is about internal consistency between what the contract declares and what the file holds.
- **Not a fixer.** Files are opened read-only (backed where that helps) and never written to, and
  nothing is ever transposed, renamed or re-normalised for you. A message may say what to do; the
  tool does not do it.
- **Not a replacement for reading the data.** A `pass` means the declared checks found nothing, and
  a `skipped` means nobody looked.

## Licence

MIT — see [LICENSE](LICENSE).
